"""The quick-look recipe: a night folder to masters, traces, references, drift models,
wavelength-calibrated and sky-subtracted spectra and per-target combinations, with QC.

:func:`run_quicklook` scans the folder and its subfolders (manifest applied; frames of
another instrument, manifest rows matching no frame and rows naming a file that is not a
FITS file go into ``skipped``), drops the frames whose type is ``unknown`` into
``skipped`` with their classification rule, gives
``options.configuration`` to every frame whose header and manifest name no grating (so its
products, masters and library entries carry that name, and its product's provenance steps
and QC ``configuration_origin`` record where the name came from), and reduces every
``(camera, configuration)`` group in turn (a group of frames with no configuration at all
fails, labelled ``group <camera>/(no configuration)``):

1. **masters** — bias, dark and background frames are stacked (dark and background one
   exposure time at a time, the batch with the most surviving frames serving the night),
   the flats calibrated and stacked (the exposure time with the most frames that survive
   loading and calibration), and every master is added to the calibration library
   (``out/calib`` or ``options.library``) — unless the library already holds one stacked
   from the same frames under the same stacking parameters and detector (``calib_hash``;
   and, for the flat, calibrated with masters of the same content, the hash of their file
   checksums), which is reused rather than rebuilt and overwritten; ``options.force``
   rebuilds. The frames are loaded one at a time: one that
   cannot be read, is not binned as the group's science frames (the
   most common binning among them) or has another shape than the detector's (after crop
   and orientation) is recorded in ``failed`` and left out; one read out otherwise than the
   group (another readout mode, amplifier or speed) is recorded in ``skipped`` and left out,
   while a science, ``light`` or arc frame of another binning or readout fails. A kind the night lacks, or
   none of whose frames survive, is taken from the library when it holds one that
   applies;

   1b. **light frames** — a frame whose header type is the provisional ``light`` (what the
   control software writes for arcs and science frames alike) is calibrated with the
   masters (no cosmic-ray flagging) and resolved from its content
   (:func:`~mastpipe.steps.classify.classify_light`) into an arc or a science frame, its
   ``classification_rule`` set to ``content:arc_like`` or ``content:continuum``, or
   skipped with ``content:no_signal``. This comes before the traces because on a night
   without a flat the full arc is itself a ``light`` frame and is the trace source. A
   manifest row's ``exposure_type`` wins: such a frame is never ``light``. The rule is in
   the QC of every arc and science frame and, when it came from the content, in the
   product's provenance steps;

2. **traces** — found on the flat master, or on a full arc with the percentile collapse
   when there is no flat, matched to the layout preset (``options.layout``, else the
   frames' ``fiber_preset`` from a manifest, else the instrument's default) and keyed by
   the layout's trace id (detections matching no layout row are dropped, logged and
   listed in the trace QC as ``extra``), then written with a QC file; the relative
   throughput comes from the flat (``{}`` without one). Every per-fiber key downstream
   (spectra, reference solutions, drift models, throughput) is that layout id, so a fiber
   missing on one night is simply absent rather than shifting its neighbours' identities;
3. **arcs** — classified by their lit traces when the header does not say which kind they
   are; a **full arc** is re-solved seeded by the latest reference of the configuration
   and preset and added to the library (skipped with "run identify" when there is none,
   and skipped when the library already holds a reference solved from that very frame);
   a **calibration-fiber arc** is taken to its lines on the arc fibers and fitted for its
   drift against the reference valid at its time, kept in memory (tagged with that
   reference, so that only arcs fitted against a frame's own reference are ever paired
   with it) and written as a QC file;
4. **science frames** — calibrated with cosmic rays flagged, extracted, given wavelengths
   by the time policy (``transferred`` through the paired drift arcs, ``reference`` from
   the reference alone, ``nominal`` from the configuration's geometry when there is no
   reference), sky-subtracted, passed through the flux and telluric stages, written with
   their provenance and QC, and combined per target. A fiber whose trace centre sits
   farther than ``trace.layout_tolerance`` from the reference solution's is not given a
   wavelength (a warning, and ``wavelength_skipped`` in the QC); a reference on another
   pixel grid than the frame's is refused with ``ValueError``.

A science product is identified by its idempotence key — the frame's checksum, the
configuration hash (which covers every override, ``options.time_policy`` included), the
reference solution's hash (``MPWREFH``), the sorted drift-arc checksums, the layout preset
and the hash of its CSV file (``MPLAYOUT``, ``MPLAYH``), the hash of the masters' file
checksums (``MPMKH``) and the frame's time zone (``MPTZ``); a product on disk with the same
key is skipped unless ``options.force``. A product whose key changed (a ``reference``
product whose exposure now has a drift arc, a ``nominal`` one once a reference exists, an
edited layout, a reference re-solved under the same identifier, a rebuilt master, another
time policy) is reduced again and listed in ``reduced_again``; one written before a part
of the key existed is reduced again once.

Errors follow ``options.on_error``: with ``"continue"`` a frame's exception is logged and
recorded in ``failed`` and the run goes on, and a failure of the masters or traces aborts
its group with a recorded failure; with ``"raise"`` it propagates. A night folder that is
not a directory raises :class:`~mastpipe.core.errors.InputMissingError` (a
``FileNotFoundError``) before anything is written; one without a readable frame logs one
warning (``frames_scanned`` is then 0); an error in the manifest raises
:class:`~mastpipe.io.ingest.ManifestError` before any frame is reduced. An ``--out``, log
or calibration library that cannot be created raises
:class:`~mastpipe.core.errors.OutputUnwritableError`; a library that is busy or whose index
is invalid raises its own :class:`~mastpipe.core.errors.RunError`. The ``mastpipe`` logger
writes a new log file per run, ``out/logs/quicklook_<UTC stamp>_<6 hex>.log`` (created
exclusively, another random suffix drawn when the name is taken, so two runs started in
the same second never share a file; its path is the summary's ``log`` as soon as it
exists), and the console: ``INFO`` and above, or ``WARNING`` and above with
``options.quiet`` (the file always has ``INFO``); both handlers are removed when the run
ends. An exception that ends the run is written to the log file only (``run failed:
...``, one line for a run error of the result
(:func:`~mastpipe.pipeline.group.stopped_by_run_error`: a ``RunError`` raised before the
calibration library was open), with the traceback for any other exception, a ``RunError``
re-raised after the library opened included; ``run interrupted``, one line without a
traceback, for a ``KeyboardInterrupt``), and the summary handed to :func:`run_quicklook`
keeps what the run gathered, with its ``started`` and ``finished`` times (stamped on
every run, one stopped by an option out of range or a missing night folder included).

The constant ``TIME_POLICIES`` and the classes ``RunOptions``, ``RunSummary``, ``Skipped``
and ``Failure`` (the run's options, its summary and the summary's items) re-exported here
are documented in :mod:`mastpipe.pipeline.group`.
"""

from __future__ import annotations

import logging
import re
import secrets
from collections import defaultdict
from dataclasses import replace
from datetime import UTC, datetime
from pathlib import Path

import numpy as np

from mastpipe.__version__ import __version__
from mastpipe.config.loader import build_effective, calib_hash, config_hash
from mastpipe.config.models import InstrumentConfig
from mastpipe.core.errors import InputMissingError, OutputUnwritableError, RunError
from mastpipe.core.model import FrameRef
from mastpipe.core.times import ASSUMED_UTC
from mastpipe.instruments.registry import layout_hash, load_header_map, load_instrument, load_layout
from mastpipe.io.ingest import FITS_SUFFIXES, apply_manifest, names_non_fits_file, read_manifest, scan_folder
from mastpipe.pipeline.arc_stage import _arcs
from mastpipe.pipeline.callib import CalibLibrary
from mastpipe.pipeline.group import (
    LOG_FOLDER,
    SPEC_FOLDER,
    TIME_POLICIES,
    Failure,
    RunOptions,
    RunSummary,
    Skipped,
    _Group,
    _group_binning,
    _group_readout,
    _per_frame,
    _record_skip,
    _time_key,
    _timezone,
    _unlisted_amplifiers,
    fail,
    log,
    skip,
    stopped_by_run_error,
)
from mastpipe.pipeline.identify import CALIB_FOLDER
from mastpipe.pipeline.masters import _masters
from mastpipe.pipeline.science import _science_frame
from mastpipe.pipeline.traces import _resolve_light, _traces

__all__ = [
    "EARLIER_PRODUCT",
    "TIME_POLICIES",
    "Failure",
    "RunOptions",
    "RunSummary",
    "Skipped",
    "run_quicklook",
]


NO_CONFIGURATION = "(no configuration)"
"""How a group label names the configuration of frames whose header, manifest and run name none."""


# ---------------------------------------------------------------------------- the run


def _utc_now() -> str:
    """The current time in UTC as ``YYYY-MM-DDTHH:MM:SSZ`` (the run summary's stamps)."""
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


LOG_NAME_ATTEMPTS = 100
"""How many random suffixes :func:`_new_log_file` draws before giving up on a log name."""


def _new_log_file(folder: Path) -> tuple[logging.FileHandler, Path]:
    """A handler on a new file ``quicklook_<UTC stamp>_<6 hex>.log`` in ``folder``, and its
    path (under ``folder`` as given), the file created exclusively: a name already taken
    (another run in the same second) draws another suffix, so no two runs ever write into
    one file."""
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%S")
    attempts = LOG_NAME_ATTEMPTS
    while True:
        path = folder / f"quicklook_{stamp}_{secrets.token_hex(3)}.log"
        try:
            handler = logging.FileHandler(path, mode="x", encoding="utf-8")
        except FileExistsError:
            attempts -= 1
            if attempts == 0:
                raise
            continue
        handler.mode = "a"  # should the stream ever be reopened, append to this run's file
        return handler, path


def _start_logging(out_dir: Path, quiet: bool = False) -> tuple[list[logging.Handler], int, Path]:
    """Start the run's log: a new file in ``out_dir/logs`` (:func:`_new_log_file`) at
    ``INFO`` and the console at ``INFO``, or ``WARNING`` when ``quiet``. Returns the
    handlers, the logger's previous level and the log file's path."""
    folder = out_dir / LOG_FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    file_handler, path = _new_log_file(folder)
    file_handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    console = logging.StreamHandler()
    console.setLevel(logging.WARNING if quiet else logging.INFO)
    console.setFormatter(logging.Formatter("%(levelname)s %(message)s"))
    previous = log.level
    log.setLevel(logging.INFO)
    log.addHandler(file_handler)
    log.addHandler(console)
    return [file_handler, console], previous, path


def _run_group(
    refs: list[FrameRef],
    instrument: InstrumentConfig,
    camera: str,
    configuration: str,
    library: CalibLibrary,
    out_dir: Path,
    options: RunOptions,
    summary: RunSummary,
    run_configured: frozenset[tuple[str, int]] = frozenset(),
) -> None:
    presets = {ref.meta.fiber_preset for ref in refs if ref.meta.fiber_preset}
    if options.layout is not None:
        preset = options.layout
    elif len(presets) == 1:
        preset = presets.pop()
    else:
        preset = instrument.default_layout
        if presets:
            log.warning("frames carry presets %s; using the default %s", sorted(presets), preset)
    layout = load_layout(instrument.name, preset)
    overrides = list(options.overrides)
    if options.time_policy is not None:
        # an override like any --set, so that the configuration hash covers it
        overrides.append({"drift": {"time_policy": options.time_policy}})
    effective = build_effective(instrument, configuration, camera, overrides, layout=preset)
    by_type: dict[str, list[FrameRef]] = defaultdict(list)
    for ref in refs:
        by_type[ref.meta.exposure_type].append(ref)
    # binning and the time near which library masters are sought: from the frames that
    # may be science (light ones included, before their content is known)
    candidates = sorted(by_type.get("science", []) + by_type.get("light", []), key=_time_key)
    first = candidates[0].meta if candidates else refs[0].meta
    temperatures = [m.detector_temperature for m in (r.meta for r in refs) if m.detector_temperature is not None]
    readout_key, amplifier = _group_readout(refs)
    group = _Group(
        effective=effective,
        instrument=instrument,
        preset=preset,
        layout=layout,
        library=library,
        out_dir=out_dir,
        options=options,
        summary=summary,
        cfg_hash=config_hash(effective),
        binning=_group_binning(refs),
        readout_key=readout_key,
        amplifier=amplifier,
        temperature=float(np.mean(temperatures)) if temperatures else None,
        near_time=first.mid_time,
        calib_hash=calib_hash(effective),
        timezone=_timezone(ref.meta for ref in refs),
        layout_hash=layout_hash(instrument.name, preset),
        run_configured=run_configured,
    )
    log.info(
        "group %s/%s: %s, layout %s, config %s",
        camera,
        configuration,
        ", ".join(f"{len(v)} {k}" for k, v in sorted(by_type.items())),
        preset,
        group.cfg_hash,
    )
    _masters(group, by_type)
    _resolve_light(group, by_type)
    science = sorted(by_type.get("science", []), key=_time_key)
    _traces(group, by_type)
    _arcs(group, by_type.get("arc", []))
    for ref in science:
        _per_frame(group, ref, _science_frame)


EARLIER_PRODUCT = re.compile(r"_(?:\d{8}T\d{6}|notime)_(?:spec|comb_[A-Za-z0-9_-]*)\.fits$")
"""A science or combined product name without the checksum segment after the stamp (an
earlier version's naming); :func:`~mastpipe.io.products.product_name` always puts a six
character checksum or ``nosum`` there."""


def _warn_earlier_products(spec_dir: Path) -> None:
    """Warn once when ``spec_dir`` holds products named by an earlier version: they are
    never found at their new names, so the run writes new files beside them."""
    if not spec_dir.is_dir():
        return
    earlier = sorted(path.name for path in spec_dir.iterdir() if EARLIER_PRODUCT.search(path.name))
    if earlier:
        log.warning(
            "%s holds %d product file(s) written by an earlier mastpipe version (no checksum in the "
            "name, e.g. %s); they are not replaced and the new products are written beside them: "
            "use a fresh --out, or clear its spec and qa folders",
            spec_dir,
            len(earlier),
            earlier[0],
        )


def _start_output(out_dir: Path, quiet: bool = False) -> tuple[list[logging.Handler], int, Path]:
    """Create ``out_dir`` and start the run's log (:func:`_start_logging`);
    :class:`~mastpipe.core.errors.OutputUnwritableError` for an ``OSError`` doing so."""
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        return _start_logging(out_dir, quiet)
    except OSError as error:
        raise OutputUnwritableError(f"cannot write the output folder {out_dir}: {error}") from error


def _open_library(root: Path) -> CalibLibrary:
    """The calibration library at ``root``. Its own :class:`~mastpipe.core.errors.RunError`
    (busy, invalid index) propagates; any other ``OSError`` is an
    :class:`~mastpipe.core.errors.OutputUnwritableError`."""
    try:
        return CalibLibrary(root)
    except RunError:
        raise
    except OSError as error:
        raise OutputUnwritableError(f"cannot open the calibration library {root}: {error}") from error


def _log_run_failure(handlers: list[logging.Handler], error: BaseException, summary: RunSummary) -> None:
    """Write the exception leaving the run to the log file only: the console handler is
    removed first (stderr is the command layer's). A ``KeyboardInterrupt`` is the one line
    ``run interrupted``, without a traceback; a run error of the result
    (:func:`~mastpipe.pipeline.group.stopped_by_run_error`) the one line
    ``run failed: ...``; anything else, a ``RunError`` re-raised from a group included,
    ``run failed`` with its traceback. Nothing is written when the log has not started."""
    if not handlers:
        return
    for handler in handlers:
        if not isinstance(handler, logging.FileHandler):
            log.removeHandler(handler)
    if isinstance(error, KeyboardInterrupt):
        log.error("run interrupted")
    elif stopped_by_run_error(summary, error):
        log.error("run failed: %s", error)
    else:
        log.exception("run failed", exc_info=error)


def run_quicklook(
    night_dir: Path | str,
    out_dir: Path | str,
    options: RunOptions,
    summary: RunSummary | None = None,
) -> RunSummary:
    """Reduce the night in ``night_dir`` into ``out_dir`` (see the module docstring).

    The run is recorded in ``summary`` (a new :class:`RunSummary` when not given), so a
    caller that hands one in still has what the run gathered when it raises; a handed-in
    summary must be a fresh one (the run adds to its lists and sets its facts, and a used
    one would mix two runs). Every run stamps ``started`` and ``finished``, one that fails
    its precondition checks (an option out of range, a missing night folder) included."""
    night_dir, out_dir = Path(night_dir), Path(out_dir)
    if summary is None:
        summary = RunSummary()
    summary.started = _utc_now()
    handlers: list[logging.Handler] = []
    level = log.level
    try:
        # the precondition checks: nothing is created or logged when one fails, but the
        # run is stamped like any other
        if options.time_policy is not None and options.time_policy not in TIME_POLICIES:
            raise ValueError(f"time_policy must be one of {TIME_POLICIES}, got {options.time_policy!r}")
        if options.on_error not in ("continue", "raise"):
            raise ValueError(f"on_error must be 'continue' or 'raise', got {options.on_error!r}")
        if not night_dir.is_dir():
            raise InputMissingError(f"night folder {night_dir} is not a directory")
        handlers, level, summary.log = _start_output(out_dir, options.quiet)
        log.info("quicklook of %s into %s (mastpipe %s)", night_dir, out_dir, __version__)
        _warn_earlier_products(out_dir / SPEC_FOLDER)
        instrument = load_instrument(options.instrument)
        manifest = read_manifest(options.manifest) if options.manifest is not None else None
        unreadable: list[Path] = []
        other: list[tuple[str, str]] = []
        refs = scan_folder(
            night_dir,
            options.instrument,
            load_header_map(options.instrument),
            unreadable=unreadable,
            skipped=other,
        )
        for path in unreadable:
            fail(summary, "frame", path.relative_to(night_dir).as_posix(), "unreadable FITS file")
        for source, reason in other:
            skip(summary, "frame", source, reason)
        if manifest is not None:
            unmatched: list[str] = []
            refs = apply_manifest(refs, manifest, unmatched)
            for row in unmatched:
                label, _, source = row.partition(": ")  # "manifest row {index}: {source}"
                if names_non_fits_file(night_dir, source):
                    reason = f"not a FITS file ({', '.join(FITS_SUFFIXES)})"
                else:
                    reason = "matches no frame"
                skip(summary, "manifest", source, f"{label}: {reason}")
        summary.frames_scanned = len(refs)
        log.info("scanned %d frames in %s", len(refs), night_dir)
        if any(ref.meta.timezone == ASSUMED_UTC for ref in refs):
            log.warning("frame times carry no time zone; taken as UTC (header map 'assume-utc')")
        unlisted = _unlisted_amplifiers(refs, instrument)
        if unlisted:
            log.warning(
                "no gain and read noise listed for amplifier %s; the camera defaults apply",
                ", ".join(unlisted),
            )
        if not refs:
            log.warning("no frames of %s in %s", options.instrument, night_dir)
        library = _open_library(Path(options.library or out_dir / CALIB_FOLDER))
        summary.library = library.root
        default_conf = options.configuration
        groups: dict[tuple[str, str | None], list[FrameRef]] = defaultdict(list)
        run_configured: set[tuple[str, int]] = set()
        for ref in refs:
            meta = ref.meta
            if meta.exposure_type == "unknown":
                skip(summary, "frame", meta.source, f"exposure type unknown ({meta.classification_rule})")
                continue
            if meta.configuration is None and default_conf is not None:
                # the run's --configuration names the grating of a frame whose header does
                # not, so its products, masters and library entries carry that name too
                ref = replace(ref, meta=replace(meta, configuration=default_conf))
                run_configured.add((meta.source, meta.extension))
            groups[(meta.camera, ref.meta.configuration)].append(ref)
        for (camera, configuration), group_refs in sorted(groups.items(), key=str):
            source = f"{camera}/{NO_CONFIGURATION if configuration is None else configuration}"
            if options.camera is not None and camera != options.camera:
                _record_skip(summary, "group", source, f"not camera {options.camera}", logging.INFO)
                continue
            if configuration is None:
                choices = sorted(instrument.configurations)
                message = f"configuration unknown; pass --configuration one of {choices}"
                fail(summary, "group", source, message, kind="configuration_unknown")
                continue
            try:
                _run_group(
                    group_refs,
                    instrument,
                    camera,
                    configuration,
                    library,
                    out_dir,
                    options,
                    summary,
                    frozenset(run_configured),
                )
            except Exception as error:
                if options.on_error == "raise":
                    raise
                fail(summary, "group", source, error)
        log.info(
            "done: %d products, %d QC files, %d skipped, %d reduced again, %d failed",
            len(summary.products),
            len(summary.qc),
            len(summary.skipped),
            len(summary.reduced_again),
            len(summary.failed),
        )
    except BaseException as error:
        _log_run_failure(handlers, error, summary)
        raise
    finally:
        summary.finished = _utc_now()
        for handler in handlers:
            log.removeHandler(handler)
            handler.close()
        log.setLevel(level)
    return summary
