"""The calibration library: master calibrations and reference solutions under one folder,
found by the keys that decide where they apply.

The library is a folder (``out/calib`` by default) holding the FITS products written by
:mod:`mastpipe.io.products` and an ``index.json`` listing them, one entry per product with
the validity keys that :meth:`CalibLibrary.find` and :meth:`CalibLibrary.find_reference`
match on. The index is the source of truth: a product dropped into the folder by hand is
not seen until it is added. Entries carry the ``camera`` their product belongs to, because
reading a reference back needs the camera's pixel size to rebuild its grating geometry
(:func:`mastpipe.steps.geometry.grating_geometry` from the instrument definition).

References are time-keyed: :meth:`CalibLibrary.find_reference` returns the reference with
the latest ``valid_from`` at or before the requested time (the latest overall without a
time), or the one named by its identifier. Times are compared as parsed timestamps (a
naive time is UTC), never as strings. Adding a product whose file name or identifier is
already indexed replaces that entry and overwrites the file. This is pipeline-layer code:
it reads and writes files.

Several processes may share one library (a quick-look and an ``identify`` run against the
same folder). Products and the index are written atomically, and every change to the
index re-reads it under an exclusive lock on ``index.lock``
(:func:`mastpipe.io.atomic.locked`), so concurrent writers keep each other's entries.
Adding a product writes its file to a temporary name next to it first, without the lock
(a FITS write and a checksum can take a while, and other processes wait for the lock), and
then, under the lock, re-reads and checks the index, moves the file into place and saves
the index. A lock that is not free in time, or an index that cannot be read, fails the
addition before the file is moved, and the temporary is removed: the folder does not gain
a product the index does not list. (Only a failure to save the index itself, after the
move, could leave one.)
Lookups read the index as last loaded or written by this instance, without the lock: an
entry another process added since is not seen until this instance next writes or is
re-created, which is acceptable for finding calibrations.
"""

from __future__ import annotations

import json
import os
from collections.abc import Iterator, Sequence
from contextlib import ExitStack, contextmanager
from pathlib import Path
from typing import Any

import pandas as pd

from mastpipe.core.errors import LibraryBusyError, LibraryInvalidError
from mastpipe.core.model import MasterCalib, ReferenceSolution, readout_key, readout_rate
from mastpipe.core.times import to_utc
from mastpipe.instruments.registry import load_instrument
from mastpipe.io.atomic import atomic_write, locked, staged
from mastpipe.io.ingest import file_checksum
from mastpipe.io.products import (
    product_name,
    read_master,
    read_reference,
    reference_name,
    write_master,
    write_reference,
)
from mastpipe.pipeline.provenance import Provenance
from mastpipe.steps.geometry import GratingGeometry, grating_geometry

INDEX_FILE = "index.json"
LOCK_FILE = "index.lock"
"""The advisory lock file next to the index, taken for every read-modify-write of it."""
REFERENCE_KIND = "reference"
"""The ``kind`` of a reference entry; masters carry their ``MasterCalib.kind``."""
TEMPERATURE_TOLERANCE_C = 2.0
"""Default of :meth:`CalibLibrary.find`'s ``temperature_tolerance``, degrees C."""


def registry_geometry(camera: str) -> Any:
    """A ``geometry_lookup`` for :func:`~mastpipe.io.products.read_reference` through the
    instrument registry, with the pixel size of ``camera``."""

    def lookup(instrument: str, configuration: str) -> GratingGeometry:
        definition = load_instrument(instrument)
        if camera not in definition.cameras:
            raise KeyError(f"unknown camera {camera!r} for {instrument}: {sorted(definition.cameras)}")
        block = definition.configurations[configuration]
        return grating_geometry(block.geometry, definition.cameras[camera].pixel_size_um)

    return lookup


def _entry_readout_key(entry: dict[str, Any]) -> str:
    """An index entry's ``readout_key``, with ``unknown`` for the parts an older version did
    not record: the speed of an entry without ``pixel_readout_time`` (its key has two
    parts), the amplifier too of an entry without a ``readout_key``."""
    key = entry.get("readout_key")
    if key is None:
        return readout_key(entry.get("readout_mode"), None)
    return str(key) if "pixel_readout_time" in entry else f"{key}/{readout_rate(None)}"


class CalibLibrary:
    """Masters and references under ``root``, indexed in ``root/index.json``.

    Constructing one creates ``root`` (with its parents) and its lock file ``index.lock``
    when they are missing, even only to look something up: it needs write access to the
    folder. Code that must not create a library checks that ``root`` is a folder first.
    :class:`~mastpipe.core.errors.LibraryBusyError` when the lock is not free in time
    (here and on every write), :class:`~mastpipe.core.errors.LibraryInvalidError` when
    ``index.json`` is not UTF-8 JSON holding a list of objects (the error names the first
    entry that is not one).
    """

    def __init__(self, root: Path | str) -> None:
        self.root = Path(root)
        # Read under the lock: on Windows ``os.replace`` onto an index another process
        # has open fails, so a reader must not hold it while a writer saves. Readers wait
        # at most one write. The lock helper creates ``root`` and the lock file, so an
        # absent or empty library still opens (with no entries).
        with self._lock():
            self._entries: list[dict[str, Any]] = self._load()
        self._references: dict[str, ReferenceSolution] = {}

    # ------------------------------------------------------------------------ the index

    @contextmanager
    def _lock(self) -> Iterator[None]:
        """Hold the lock on ``index.lock``; :class:`~mastpipe.core.errors.LibraryBusyError`
        when :func:`~mastpipe.io.atomic.locked` cannot take it in time. Only taking the
        lock is translated: an error inside the block propagates as it is."""
        stack = ExitStack()
        try:
            stack.enter_context(locked(self.root / LOCK_FILE))
        except TimeoutError as error:
            raise LibraryBusyError(f"calibration library {self.root} is busy: {error}") from error
        with stack:
            yield

    def _load(self) -> list[dict[str, Any]]:
        path = self.root / INDEX_FILE
        if not path.is_file():
            return []
        try:
            entries = json.loads(path.read_text(encoding="utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as error:
            raise LibraryInvalidError(f"{path}: not a readable UTF-8 JSON index: {error}") from error
        if not isinstance(entries, list):
            raise LibraryInvalidError(f"{path}: the index must be a JSON list of entries")
        for position, entry in enumerate(entries):
            if not isinstance(entry, dict):
                raise LibraryInvalidError(
                    f"{path}: entry {position} of the index is not a JSON object: {json.dumps(entry)[:80]}"
                )
        return entries

    def _save(self) -> None:
        """Write the index atomically; callers hold the lock (see :meth:`_replace_locked`)."""
        text = json.dumps(self._entries, indent=1, sort_keys=True, ensure_ascii=True)
        with atomic_write(self.root / INDEX_FILE) as tmp, tmp.open("w", encoding="utf-8", newline="") as handle:
            handle.write(text + "\n")

    def _replace(self, key: str, value: Any, entry: dict[str, Any]) -> None:
        """:meth:`_replace_locked` under the lock on ``index.lock``;
        :class:`~mastpipe.core.errors.LibraryBusyError` when the lock is not free in time.
        """
        with self._lock():
            self._replace_locked(key, value, entry)

    def _replace_locked(self, key: str, value: Any, entry: dict[str, Any], install: Path | None = None) -> None:
        """Append ``entry``, dropping any entry whose ``key`` already equals ``value``, and
        save the index. The caller holds the lock (which is not re-entrant: never take it
        again here). The index is re-read from disk first, so entries another process added
        since this instance loaded it are kept. With ``install`` (a staged temporary,
        :func:`~mastpipe.io.atomic.staged`), that file is moved onto ``root/entry["path"]``
        after the index was read and checked and before it is saved, so an index that cannot
        be read (:class:`~mastpipe.core.errors.LibraryInvalidError`) stops the addition
        before the product is in place."""
        entries = [e for e in self._load() if e.get(key) != value]
        if install is not None:
            os.replace(install, self.root / entry["path"])
        self._entries = [*entries, entry]
        self._save()

    def list(self, kind: str | None = None) -> list[dict[str, Any]]:
        """Copies of the index entries, those of ``kind`` only when given."""
        return [dict(e) for e in self._entries if kind is None or e.get("kind") == kind]

    # --------------------------------------------------------------------------- masters

    def add(
        self,
        master: MasterCalib,
        prov: Provenance,
        meta_for_name: Any,
        calib_hash: str | None = None,
    ) -> Path:
        """Write ``master`` as ``root/<product_name(meta_for_name, kind)>`` and index it.

        The entry records the master's validity (``camera``, ``binning``, ``readout_mode``,
        ``amplifier``, ``pixel_readout_time``, ``detector_temperature``, ``mid_time``,
        ``exposure_time``), its ``readout_key`` (:func:`~mastpipe.core.model.readout_key` of
        the validity's readout mode, amplifier and pixel readout time, on which :meth:`find`
        and :meth:`find_by_inputs` match), the instrument and
        configuration of ``meta_for_name``, the number of frames, the sorted checksums of
        the frames it was stacked from (``inputs``, from ``prov.inputs``, which the file's
        header carries too), the checksum of the written file (``file_checksum``) and
        ``calib_hash`` (:func:`~mastpipe.config.loader.calib_hash` of the configuration it
        was built under; ``None`` when not given, and such an entry is never reused by
        :meth:`find_by_inputs`). A master of the same file name replaces the earlier entry.

        The file is written to a temporary next to it without the lock; the lock on
        ``index.lock`` is then held only to re-read the index, move the file into place and
        save the index (see the module docstring). A
        :class:`~mastpipe.core.errors.LibraryBusyError` (the lock not free in time) or a
        :class:`~mastpipe.core.errors.LibraryInvalidError` comes before the file is moved:
        neither leaves a file behind.
        """
        name = product_name(meta_for_name, master.kind)
        path = self.root / name
        with staged(path) as tmp:
            write_master(tmp, master, prov)
            validity = master.validity
            binning = validity.get("binning") or meta_for_name.binning
            entry = {
                "kind": master.kind,
                "path": name,
                "instrument": meta_for_name.instrument,
                "configuration": meta_for_name.configuration,
                "camera": validity.get("camera") or meta_for_name.camera,
                "binning": [int(b) for b in binning],
                "readout_mode": validity.get("readout_mode"),
                "amplifier": validity.get("amplifier"),
                "pixel_readout_time": validity.get("pixel_readout_time"),
                "readout_key": readout_key(
                    validity.get("readout_mode"), validity.get("amplifier"), validity.get("pixel_readout_time")
                ),
                "detector_temperature": validity.get("detector_temperature"),
                "mid_time": validity.get("mid_time"),
                "exposure_time": validity.get("exposure_time"),
                "n_frames": int(master.n_frames),
                "inputs": sorted(str(checksum) for checksum in prov.inputs),
                "file_checksum": file_checksum(tmp),
                "calib_hash": calib_hash,
            }
            with self._lock():
                self._replace_locked("path", name, entry, install=tmp)
        return path

    def find(
        self,
        kind: str,
        camera: str,
        binning: tuple[int, int],
        readout_key: str,
        configuration: str | None = None,
        temperature: float | None = None,
        temperature_tolerance: float = TEMPERATURE_TOLERANCE_C,
        near_time: str | None = None,
    ) -> tuple[MasterCalib, Path] | None:
        """The master of ``kind`` that applies, read back, with its path; ``None`` without one.

        ``camera``, ``binning`` and ``readout_key`` (``FrameMeta.readout_key``: readout mode,
        output amplifier and readout speed) must match exactly, for every kind; an entry
        indexed before the speed (or the amplifier) was recorded is keyed with an
        ``unknown`` one, so it never stands for a known speed or amplifier; ``configuration``
        must match when given (a flat belongs to its grating); the entry's temperature must
        be within ``temperature_tolerance`` of ``temperature`` when both are known. Among
        several matches the nearest ``mid_time`` to ``near_time`` wins (an entry without a
        time counts as farthest), the latest ``mid_time`` without ``near_time``. Reads this
        instance's view of the index without the lock; a master another process added
        since may be missed (a stale read is acceptable here).
        """
        matches = []
        for entry in self._entries:
            if entry.get("kind") != kind or entry.get("camera") != camera:
                continue
            if tuple(entry.get("binning") or ()) != tuple(int(b) for b in binning):
                continue
            if _entry_readout_key(entry) != readout_key:
                continue
            if configuration is not None and entry.get("configuration") != configuration:
                continue
            entry_temperature = entry.get("detector_temperature")
            if (
                temperature is not None
                and entry_temperature is not None
                and abs(float(entry_temperature) - float(temperature)) > temperature_tolerance
            ):
                continue
            matches.append(entry)
        if not matches:
            return None
        if near_time is not None:
            target = to_utc(near_time)

            def distance(entry: dict[str, Any]) -> float:
                time = entry.get("mid_time")
                if time is None:
                    return float("inf")
                return abs((to_utc(time) - target).total_seconds())

            chosen = min(matches, key=distance)
        else:
            chosen = max(
                matches,
                key=lambda e: to_utc(e["mid_time"]) if e.get("mid_time") else pd.Timestamp.min.tz_localize("UTC"),
            )
        path = self.root / str(chosen["path"])
        return read_master(path)[0], path

    def find_by_inputs(
        self, kind: str, inputs: Sequence[str], camera: str, calib_hash: str, readout_key: str
    ) -> tuple[MasterCalib, Path] | None:
        """The master of ``kind`` and ``camera`` stacked from exactly the frames whose
        checksums are ``inputs`` (in any order) under the same ``calib_hash`` (stacking
        parameters and detector) and indexed under ``readout_key`` (the frames'
        ``FrameMeta.readout_key``), read back, with its path; ``None`` when the library holds
        none, when ``inputs`` is empty or when the indexed file is gone. An entry indexed
        before inputs or the calib hash were recorded never matches, nor does one indexed
        before the readout speed was, for frames of a known speed (it is built again once,
        and the new master replaces the entry and its file). Reads this instance's view of
        the index without the lock, like :meth:`find`: a master another process added since
        may be missed (it is then built again, which is only slower).
        """
        wanted = sorted(str(checksum) for checksum in inputs)
        if not wanted:
            return None
        for entry in reversed(self._entries):
            if entry.get("kind") != kind or entry.get("camera") != camera:
                continue
            if entry.get("inputs") != wanted or entry.get("calib_hash") != calib_hash:
                continue
            if _entry_readout_key(entry) != readout_key:
                continue
            path = self.root / str(entry["path"])
            if path.is_file():
                return read_master(path)[0], path
        return None

    # ------------------------------------------------------------------------ references

    def add_reference(self, ref: ReferenceSolution, prov: Provenance, camera: str) -> Path:
        """Write ``ref`` as ``root/<identifier>_wref.fits`` and index it with ``camera``.

        A reference of the same identifier (the same instrument, configuration, preset and
        arc time) replaces the earlier entry and file. Like :meth:`add`, the file is written
        to a temporary without the lock and moved into place under it.
        """
        name = reference_name(ref)
        path = self.root / name
        with staged(path) as tmp:
            write_reference(tmp, ref, prov)
            with self._lock():
                self._replace_locked("identifier", ref.identifier, self._reference_entry(ref, name, camera), install=tmp)
                self._references.pop(name, None)
        return path

    @staticmethod
    def _reference_entry(ref: ReferenceSolution, name: str, camera: str) -> dict[str, Any]:
        """The index entry of ``ref`` written as ``name`` for ``camera``."""
        return {
            "kind": REFERENCE_KIND,
            "path": name,
            "identifier": ref.identifier,
            "instrument": ref.instrument,
            "configuration": ref.configuration,
            "fiber_preset": ref.fiber_preset,
            "camera": camera,
            "created": ref.created,
            "valid_from": ref.valid_from,
            "hash": ref.hash,
            "source_checksums": list(ref.source_checksums),
        }

    def _reference_entries(self, instrument: str, configuration: str, fiber_preset: str) -> list[dict[str, Any]]:
        return [
            e
            for e in self._entries
            if e.get("kind") == REFERENCE_KIND
            and e.get("instrument") == instrument
            and e.get("configuration") == configuration
            and e.get("fiber_preset") == fiber_preset
        ]

    def _read_reference(self, entry: dict[str, Any]) -> ReferenceSolution:
        name = str(entry["path"])
        cached = self._references.get(name)
        if cached is None:
            cached, _ = read_reference(self.root / name, registry_geometry(str(entry["camera"])))
            self._references[name] = cached
        return cached

    def find_reference(
        self,
        instrument: str,
        configuration: str,
        fiber_preset: str,
        at_time: str | None = None,
        identifier: str | None = None,
    ) -> ReferenceSolution | None:
        """The reference of ``instrument`` / ``configuration`` / ``fiber_preset`` to use.

        With ``identifier`` that reference (``None`` when the library does not hold it);
        otherwise the one with the latest ``valid_from`` at or before ``at_time``, or the
        latest overall when ``at_time`` is ``None``. ``None`` when no reference qualifies.
        The file is read once per library instance (``ValueError`` from
        :func:`~mastpipe.io.products.read_reference` when it does not verify). Reads this
        instance's view of the index without the lock, like :meth:`find`: a reference
        another process added since is not seen until this instance next writes or is
        re-created.
        """
        entries = self._reference_entries(instrument, configuration, fiber_preset)
        if identifier is not None:
            entries = [e for e in entries if e.get("identifier") == identifier]
        elif at_time is not None:
            limit = to_utc(at_time)
            entries = [e for e in entries if to_utc(str(e["valid_from"])) <= limit]
        if not entries:
            return None
        chosen = max(entries, key=lambda e: (to_utc(str(e["valid_from"])), str(e["identifier"])))
        return self._read_reference(chosen)

    def reference_for_source(
        self, instrument: str, configuration: str, fiber_preset: str, checksum: str
    ) -> dict[str, Any] | None:
        """The index entry of the reference solved from the frame with ``checksum``, if any.

        Reads this instance's view of the index without the lock; a reference another
        process added since may be missed (a stale read is acceptable here).
        """
        for entry in self._reference_entries(instrument, configuration, fiber_preset):
            if checksum in (entry.get("source_checksums") or []):
                return dict(entry)
        return None
