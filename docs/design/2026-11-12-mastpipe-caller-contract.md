# Quick-look caller contract Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** give a program that starts `mastpipe quicklook` distinct exit codes, an optional
JSON result file, and a log file of its own per run.

**Architecture:** the run keeps returning a `RunSummary`, which now holds structured items
and the run's facts; causes that stop a run become one exception family carrying `kind` and
`retryable`; the command layer alone maps outcome to exit code and writes the result file
through the existing atomic writer. No step function changes.

**Tech Stack:** Python ≥ 3.11, standard library only (`json`, `logging`, `secrets`,
`argparse`); pytest. No new dependency.

**Spec:** `docs/design/2026-11-12-mastpipe-caller-contract-design.md` (read it first; this
plan argues from it).

## Global Constraints

- Branch `caller-contract` off `main`. Commit there; never push, never merge, never touch
  `main`.
- Follow the repository `CLAUDE.md` and `DECISIONS.md`. Do **not** edit `CLAUDE.md`: its
  commands block needs the owner's approval (see "After the last task").
- Privacy: no local absolute paths, usernames, hostnames, e-mails, tokens or personal names
  in any tracked file or commit message. `python scripts/privacy_scan.py` must pass.
- Test-first: write the failing test, see it fail, implement, see it pass.
- Docs in sync: a task that changes behaviour updates, in the same commit, the pages under
  `docs/` and the `README.md` passages that describe it, and adds a line to `CHANGES.md`.
- Layers: `core/` imports no other layer. A stage module imports `pipeline.group`, never
  another stage or `pipeline.runner`.
- Cross-platform: `pathlib`, explicit encodings, forward slashes in every path written to
  JSON.
- Exit codes, verbatim from the spec: 0 `complete` or `empty`; 1 `error`; 2 usage (the
  argument parser's); 3 `partial`; 4 `failed`.
- Run-error kinds, verbatim: `input_missing`, `manifest_missing`, `manifest_invalid`,
  `instrument_unknown`, `library_busy` (the only retryable one), `library_invalid`,
  `output_unwritable`; `unexpected` for exit 1.
- `quicklook` only. `solve`'s "run identify first" exit 2, its docs and its tests stay.
- Checks before the last commit of each task: `ruff format --check . && ruff check .`,
  the focused tests, and once per task `pytest` (the whole suite; it takes several
  minutes). Task 4 also builds the docs:
  `sphinx-build -E -W -D nb_execution_mode=force -b html docs <a temporary folder>`.

## Review Focus

1. **A result path in a folder that does not exist** (`--summary-json new/dir/r.json`): the
   folder is created and the file written. Test in Task 4.
2. **The library outside `--out`** (`--library` elsewhere): a master the run built is listed
   with `root: "library"` and a path relative to the library. Test in Task 4.
3. **The result file cannot be written** (its path is a folder): the exit code of the run
   stands, one line on stderr, no traceback. Test in Task 4.
4. **Sources in subfolders on Windows**: every `source` and `path` in the JSON uses forward
   slashes. Test in Task 4 (a night with a subfolder; CI runs it on Windows).
5. **Interrupting the run** (`KeyboardInterrupt`): it is not turned into exit 1 and no
   result file is written; it propagates. Test in Task 4.

## File structure

| File | Change |
|---|---|
| `src/mastpipe/core/errors.py` | **new**: `RunError` and its subclasses |
| `src/mastpipe/pipeline/group.py` | `Skipped`, `Failure`, new `RunSummary` fields, `_skip` / `_fail` helpers, `RunOptions.quiet` |
| `src/mastpipe/pipeline/runner.py`, `science.py`, `traces.py`, `arc_stage.py` | use the helpers; run-level error handling; the log |
| `src/mastpipe/pipeline/callib.py`, `io/ingest.py`, `instruments/registry.py` | raise the `RunError` subclasses |
| `src/mastpipe/pipeline/summary.py` | **new**: status, exit code, the JSON document |
| `src/mastpipe/pipeline/commands.py` | `--summary-json`, `--quiet`, exit codes, `--set` validation |
| `tests/unit/test_summary.py`, `tests/unit/test_errors.py` | **new** |
| `tests/unit/data/summary_schema_1.json` | **new**: the committed example |
| `docs/running/result-file.md` | **new** page, linked from `docs/running/index.md` |

---

### Task 1: Structured summary items

**Files:**
- Modify: `src/mastpipe/pipeline/group.py` (`RunSummary`, `_skip`, `_per_frame`)
- Modify: every `summary.skipped.append` / `summary.failed.append` site in
  `pipeline/runner.py`, `pipeline/science.py` (find them with
  `grep -n "skipped.append\|failed.append" -r src/mastpipe/pipeline`)
- Modify: `src/mastpipe/pipeline/commands.py` (the printed lines)
- Test: `tests/unit/test_runner.py`, `tests/e2e/test_quicklook.py` (existing assertions on
  `summary.skipped` / `summary.failed`)

**Interfaces:**
- Produces, in `mastpipe.pipeline.group`:

```python
Scope = Literal["frame", "group", "manifest", "run"]

@dataclass(frozen=True)
class Skipped:
    scope: Scope
    source: str | None
    reason: str
    @property
    def label(self) -> str: ...   # see below

@dataclass(frozen=True)
class Failure:
    scope: Scope
    source: str | None
    message: str
    kind: str = "error"
    error_type: str | None = None
    @property
    def label(self) -> str: ...

class RunSummary:   # existing dataclass; changed and new fields
    skipped: list[Skipped]
    failed: list[Failure]
    started: str | None = None        # UTC, "YYYY-MM-DDTHH:MM:SSZ"
    finished: str | None = None
    frames_scanned: int | None = None
    log: Path | None = None
    library: Path | None = None

def _skip(group: _Group, source: str, reason: str) -> None            # scope "frame", unchanged signature
def skip(summary: RunSummary, scope: Scope, source: str | None, reason: str) -> None
def fail(summary: RunSummary, scope: Scope, source: str | None,
         error: BaseException | str, *, prefix: str = "") -> None
```

  `label`: `source` for `frame` and `manifest`; `f"group {source}"` for `group`; `"run"`
  for `run`. `fail` with an exception sets `error_type=type(error).__name__`,
  `message=prefix + str(error)` and `kind="error"` (Task 2 refines `kind`); with a string,
  `message` is the string and `error_type` is `None`. Both helpers also log, as the sites
  do today.

- Scope and source at each existing site:

| Site today | scope | source | text |
|---|---|---|---|
| unreadable FITS file (`runner.py`) | `frame` | the relative path | `unreadable FITS file` |
| frame of another instrument | `frame` | the relative path | as today |
| unmatched manifest row | `manifest` | the row's source cell | `manifest row N: matches no frame` (or the not-a-FITS-file reason) |
| exposure type unknown | `frame` | `meta.source` | as today |
| group, not the requested camera | `group` | `<camera>/<configuration or "(no configuration)">` | `not camera X` |
| group, configuration unknown | `group` | same | as today, and `kind="configuration_unknown"` (pass it through a `kind` keyword on `fail`) |
| a group that raised | `group` | same | the error |
| a frame that raised (`_per_frame`) | `frame` | `meta.source` | the error |
| combine failed (`science.py`) | `frame` | `meta.source` | `prefix=f"combine {target}: "` |
| folder holds no frames (`NO_FRAMES`) | — | — | **no item any more**; `run_quicklook` logs one WARNING line `no frames of <instrument> in <folder>` |

- [ ] **Step 1: Write the failing tests.** In `tests/unit/test_runner.py`:

```python
def test_summary_items_are_structured(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / "junk.fits").write_bytes(b"this is not a FITS file\n" * 200)
    summary = run_quicklook(empty, tmp_path / "out", RunOptions("highspec"))
    assert summary.failed == [Failure("frame", "junk.fits", "unreadable FITS file")]
    assert summary.frames_scanned == 0
    assert summary.started is not None and summary.finished is not None
    assert summary.started.endswith("Z") and summary.started <= summary.finished

def test_empty_folder_has_no_failure(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    summary = run_quicklook(empty, tmp_path / "out", RunOptions("highspec"))
    assert summary.failed == [] and summary.skipped == [] and summary.frames_scanned == 0

def test_item_labels():
    assert Skipped("group", "main/Mg", "not camera x").label == "group main/Mg"
    assert Failure("frame", "a/b.fits", "boom").label == "a/b.fits"
    assert Failure("run", None, "boom").label == "run"
```

- [ ] **Step 2: Run them.** `pytest tests/unit/test_runner.py -k "structured or no_failure or labels" -v`. Expected: FAIL (`Failure` not defined).
- [ ] **Step 3: Implement** the interfaces above; convert every site in the table; set
  `started` at the top of `run_quicklook`, `finished` in its `finally`, `frames_scanned`
  after the manifest is applied, `library` once the library is open. `commands.py` prints
  `  skipped {item.label}: {item.reason}` and `  FAILED {item.label}: {item.message}`, and,
  when `frames_scanned == 0`, the line `no frames of {instrument} in {night_dir}`. Remove
  `NO_FRAMES` if nothing else uses it.
- [ ] **Step 4: Update the existing tests** that compare `summary.skipped` with strings or
  `summary.failed` with pairs (e.g. `summary.failed[0][1]` becomes `.message`). In
  `test_missing_or_empty_night_folder_is_not_a_success` keep the `== 2` assertions for now
  (Task 4 changes exit codes) except the empty-folder ones, which no longer hold: assert
  the printed `no frames of highspec` line instead and leave the exit-code assertion for
  Task 4 with a `# Task 4` comment.
- [ ] **Step 5: Run** `pytest tests/unit/test_runner.py tests/e2e/test_quicklook.py`. Expected: PASS.
- [ ] **Step 6: Commit.** `git commit -m "Run summary: structured skipped and failed items, run facts"`

---

### Task 2: Run errors

**Files:**
- Create: `src/mastpipe/core/errors.py`
- Modify: `src/mastpipe/io/ingest.py` (`ManifestError`, `read_manifest`),
  `src/mastpipe/instruments/registry.py` (`instrument_dir` only),
  `src/mastpipe/pipeline/callib.py` (`__init__`, `_load`, `_replace`),
  `src/mastpipe/pipeline/runner.py` (`run_quicklook`), `src/mastpipe/pipeline/group.py` (`fail`)
- Test: `tests/unit/test_errors.py` (new), `tests/unit/test_callib.py`, `tests/unit/test_runner.py`

**Interfaces:**
- Consumes: `fail`, `RunSummary` from Task 1.
- Produces, in `mastpipe.core.errors`:

```python
class RunError(Exception):
    kind: ClassVar[str] = "unexpected"
    retryable: ClassVar[bool] = False

class InputMissingError(RunError, FileNotFoundError):      kind = "input_missing"
class ManifestMissingError(RunError, FileNotFoundError):   kind = "manifest_missing"
class UnknownInstrumentError(RunError, KeyError):          kind = "instrument_unknown"
class LibraryBusyError(RunError, TimeoutError):            kind = "library_busy"; retryable = True
class LibraryInvalidError(RunError, ValueError):           kind = "library_invalid"
class OutputUnwritableError(RunError, OSError):            kind = "output_unwritable"
```

  and `ManifestError` in `io/ingest.py` becomes `class ManifestError(RunError, ValueError)`
  with `kind = "manifest_invalid"`. Every class keeps its present builtin base, so existing
  `except` clauses and `pytest.raises(FileNotFoundError)` tests still hold.
  `UnknownInstrumentError.__str__` returns the plain message (a `KeyError` would quote it).
- Produces: `run_quicklook(night_dir, out_dir, options, summary: RunSummary | None = None) -> RunSummary`.
  The caller may hand the summary in; whatever the run gathered is in it when
  `run_quicklook` raises.
- `fail(...)`: when `error` is a `RunError`, `kind = error.kind`.

- Where each is raised:
  - `InputMissingError`: `run_quicklook`, night folder not a directory (same message).
  - `ManifestMissingError`: `read_manifest`, file missing.
  - `UnknownInstrumentError`: `instrument_dir` and nowhere else (the registry's `KeyError`s
    for an unknown layout or configuration stay as they are).
  - `LibraryBusyError`: `CalibLibrary`, wrapping the `TimeoutError` of `locked()` in both
    `__init__` and `_replace` (one private context manager).
  - `LibraryInvalidError`: `CalibLibrary._load`, for JSON that does not parse, bytes that
    are not UTF-8, and a document that is not a list; the message names the index file.
  - `OutputUnwritableError`: `run_quicklook`, for any `OSError` that is not already a
    `RunError` raised by creating `--out`, starting the log, or opening the library.
- In `run_quicklook`: a `RunError` raised while opening the library propagates (it is
  outside the per-group handling already). An exception that leaves `run_quicklook` is
  written to the **log file only** before the handlers close: remove the console handler,
  then `log.error("run failed: %s", error)` for a `RunError` or `log.exception("run failed")`
  for anything else. stderr is the command layer's (Task 4).

- [ ] **Step 1: Write the failing tests.** `tests/unit/test_errors.py`:

```python
@pytest.mark.parametrize(("cls", "kind", "retryable", "base"), [
    (InputMissingError, "input_missing", False, FileNotFoundError),
    (ManifestMissingError, "manifest_missing", False, FileNotFoundError),
    (ManifestError, "manifest_invalid", False, ValueError),
    (UnknownInstrumentError, "instrument_unknown", False, KeyError),
    (LibraryBusyError, "library_busy", True, TimeoutError),
    (LibraryInvalidError, "library_invalid", False, ValueError),
    (OutputUnwritableError, "output_unwritable", False, OSError),
])
def test_run_error_family(cls, kind, retryable, base):
    error = cls("the message")
    assert isinstance(error, RunError) and isinstance(error, base)
    assert (error.kind, error.retryable) == (kind, retryable)
    assert str(error) == "the message"

def test_unknown_instrument():
    with pytest.raises(UnknownInstrumentError, match="unknown instrument 'nosuch'"):
        load_instrument("nosuch")

def test_unknown_layout_is_not_a_run_error():
    with pytest.raises(KeyError) as excinfo:
        load_layout("highspec", "nosuch")     # the existing loader the runner uses
    assert not isinstance(excinfo.value, RunError)
```

  `tests/unit/test_callib.py`:

```python
def test_bad_index_is_library_invalid(tmp_path):
    (tmp_path / "index.json").write_text("{not json", encoding="utf-8")
    with pytest.raises(LibraryInvalidError, match="index.json"):
        CalibLibrary(tmp_path)
    (tmp_path / "index.json").write_text('{"a": 1}', encoding="utf-8")
    with pytest.raises(LibraryInvalidError):
        CalibLibrary(tmp_path)

def test_held_lock_is_library_busy(tmp_path, monkeypatch):
    def busy(path, timeout_s=30.0):
        raise TimeoutError(f"could not lock {path}")
    monkeypatch.setattr("mastpipe.pipeline.callib.locked", busy)
    with pytest.raises(LibraryBusyError, match="could not lock"):
        CalibLibrary(tmp_path)
```

  `tests/unit/test_runner.py`:

```python
def test_run_error_leaves_the_summary_and_the_log(tmp_path):
    night = tmp_path / "night"; night.mkdir()
    out = tmp_path / "out"
    (out / "calib").mkdir(parents=True)
    (out / "calib" / "index.json").write_text("{not json", encoding="utf-8")
    summary = RunSummary()
    with pytest.raises(LibraryInvalidError):
        run_quicklook(night, out, RunOptions("highspec"), summary)
    assert summary.frames_scanned == 0 and summary.finished is not None
    (log_file,) = (out / "logs").glob("quicklook_*.log")
    assert "run failed" in log_file.read_text(encoding="utf-8")

def test_out_that_is_a_file_is_output_unwritable(tmp_path):
    night = tmp_path / "night"; night.mkdir()
    (tmp_path / "out").write_text("a file", encoding="utf-8")
    with pytest.raises(OutputUnwritableError):
        run_quicklook(night, tmp_path / "out", RunOptions("highspec"))
```

- [ ] **Step 2: Run them.** `pytest tests/unit/test_errors.py tests/unit/test_callib.py tests/unit/test_runner.py -k "run_error or unknown or library or unwritable" -v`. Expected: FAIL (module `mastpipe.core.errors` missing).
- [ ] **Step 3: Implement** as specified. Add a `DECISIONS.md` bullet: run-stopping causes
  are one exception family in `core/errors.py`, each keeping its builtin base.
- [ ] **Step 4: Run** the same command, then `pytest tests/unit tests/e2e/test_quicklook.py`. Expected: PASS.
- [ ] **Step 5: Commit.** `git commit -m "Run errors: one exception family with kind and retryable"`

---

### Task 3: A log file per run, and `quiet`

**Files:**
- Modify: `src/mastpipe/pipeline/runner.py` (`_start_logging`, `run_quicklook`),
  `src/mastpipe/pipeline/group.py` (`RunOptions`)
- Modify docs: `docs/running/products.md` and `README.md` (the log name in the folder
  listings), `docs/running/quicklook.md`, `CHANGES.md`
- Test: `tests/unit/test_runner.py`

**Interfaces:**
- Produces: `RunOptions.quiet: bool = False`; `RunSummary.log` set to the log file's path as
  soon as it exists; log name `quicklook_<YYYYmmddTHHMMSS>_<6 hex>.log`
  (`secrets.token_hex(3)`), opened with mode `"x"`, a new suffix drawn on `FileExistsError`.
- With `quiet`, the console handler's level is `WARNING`; otherwise `INFO` as today.

- [ ] **Step 1: Write the failing tests.**

```python
def test_two_runs_in_one_second_have_two_logs(tmp_path, monkeypatch):
    night = tmp_path / "night"; night.mkdir()
    fixed = datetime(2026, 1, 2, 3, 4, 5, tzinfo=UTC)
    class Clock(datetime):
        @classmethod
        def now(cls, tz=None):
            return fixed
    monkeypatch.setattr("mastpipe.pipeline.runner.datetime", Clock)
    first = run_quicklook(night, tmp_path / "out", RunOptions("highspec"))
    second = run_quicklook(night, tmp_path / "out", RunOptions("highspec"))
    assert first.log != second.log and first.log.is_file() and second.log.is_file()
    assert re.fullmatch(r"quicklook_20260102T030405_[0-9a-f]{6}\.log", first.log.name)
    assert first.log.parent == tmp_path / "out" / "logs"

def test_quiet_keeps_progress_off_stderr(tmp_path, capsys):
    night = tmp_path / "night"; night.mkdir()
    run_quicklook(night, tmp_path / "out", RunOptions("highspec", quiet=True))
    err = capsys.readouterr().err
    assert "INFO" not in err and "WARNING no frames of highspec" in err
    run_quicklook(night, tmp_path / "out", RunOptions("highspec"))
    assert "INFO quicklook of" in capsys.readouterr().err
```

- [ ] **Step 2: Run them.** `pytest tests/unit/test_runner.py -k "two_logs or quiet" -v`. Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `pytest tests/unit/test_runner.py tests/e2e/test_quicklook.py`. Expected: PASS (fix any test that globs the old log name).
- [ ] **Step 5: Commit.** `git commit -m "Quick-look log: one file per run, quiet console"`

---

### Task 4: Exit codes, the result file, and the options

**Files:**
- Create: `src/mastpipe/pipeline/summary.py`, `tests/unit/test_summary.py`,
  `tests/unit/data/summary_schema_1.json`, `docs/running/result-file.md`
- Modify: `src/mastpipe/pipeline/commands.py` (`register_quicklook`, `quicklook_command`,
  `_add_set`)
- Modify tests: `tests/e2e/test_quicklook.py` — the `quicklook` assertions `== 2` near
  lines 721, 731, 756, 770, 902, 1165 (**not** the `solve` ones near 1214 and 1225)
- Modify docs: `README.md` (the `quicklook` exit-status paragraph near line 267; **not**
  the `solve` sentence near 234), `docs/running/quicklook.md`, `troubleshooting.md`,
  `night-folder.md` (three places), `docs/running/index.md` (link the new page),
  `CHANGES.md` (with an upgrade note: exit 2 no longer means a failed frame), `DECISIONS.md`

**Interfaces:**
- Consumes: `RunSummary`, `Skipped`, `Failure`, `RunOptions` (Tasks 1, 3); `RunError`
  (Task 2); `run_quicklook(..., summary)`; `mastpipe.io.atomic.atomic_write`.
- Produces, in `mastpipe.pipeline.summary`:

```python
SCHEMA = 1
EXIT_OK, EXIT_ERROR, EXIT_PARTIAL, EXIT_FAILED = 0, 1, 3, 4

def outcome(summary: RunSummary, error: BaseException | None) -> tuple[str, int]:
    """("failed", 4) for a RunError; ("error", 1) for any other exception;
    ("partial", 3) when summary.failed; ("empty", 0) when frames_scanned == 0;
    else ("complete", 0)."""

def document(summary: RunSummary, options: RunOptions, night_dir: Path, out_dir: Path,
             overrides: Sequence[str], error: BaseException | None) -> dict[str, Any]:
    """The schema-1 document of the spec, section 2."""

def write(path: Path, doc: Mapping[str, Any]) -> None:
    """JSON, indent 1, sorted keys, ensure_ascii, trailing newline, through atomic_write."""
```

- `document` rules the spec pins: `input`, `out` as given (`str(path)`), `library` =
  `str(summary.library)` or `None`; `log` relative to `out_dir`, POSIX, or `None`;
  a written path under `out_dir` is `{"root": "out", ...}`, otherwise
  `{"root": "library", ...}` relative to `summary.library`, both POSIX; `options` has
  exactly the keys `instrument`, `configuration`, `camera`, `layout`, `time_policy`,
  `force`, `on_error`, `manifest` (string or `None`), `reference`, `set` (`overrides`);
  `run_error` is `None`, or `{"kind", "error_type", "message", "retryable"}` with
  `kind="unexpected"`, `retryable=False` for a non-`RunError`; `counts` are the list
  lengths; `mastpipe_version` is `__version__`; `command` is `"quicklook"`.
- `commands.py`:
  - `--summary-json PATH` (`type=Path`) and `--quiet` (`store_true`) on `quicklook`.
  - `--set` gets an argparse `type` that runs `parse_override` and turns its `ValueError`
    into `argparse.ArgumentTypeError`, returning the text unchanged (so a malformed
    override is the parser's exit 2; `identify` and `solve` share the helper and gain the
    same check).
  - `quicklook_command`: create the `RunSummary`, call `run_quicklook` with it, catch
    `Exception` (not `BaseException`). A `RunError` prints `FAILED: {error}` on stderr. Any
    other exception prints its traceback on stderr. Then print the summary lines as today
    (only when no exception), write the result file when asked — an `OSError` there prints
    `could not write the result file {path}: {error}` on stderr and changes nothing else —
    and return the code from `outcome`.

- [ ] **Step 1: Write the failing unit tests** in `tests/unit/test_summary.py`:

```python
def summary(**changes) -> RunSummary:
    base = RunSummary(started="2026-01-02T03:04:05Z", finished="2026-01-02T03:04:06Z", frames_scanned=3)
    return replace(base, **changes)

@pytest.mark.parametrize(("changes", "error", "expected"), [
    ({}, None, ("complete", 0)),
    ({"frames_scanned": 0}, None, ("empty", 0)),
    ({"failed": [Failure("frame", "a.fits", "boom")]}, None, ("partial", 3)),
    ({"frames_scanned": 0, "failed": [Failure("frame", "a.fits", "unreadable FITS file")]}, None, ("partial", 3)),
    ({}, LibraryBusyError("busy"), ("failed", 4)),
    ({}, RuntimeError("bug"), ("error", 1)),
])
def test_outcome(changes, error, expected):
    assert outcome(summary(**changes), error) == expected

def test_document_matches_the_committed_example(tmp_path):
    out, library = tmp_path / "out", tmp_path / "lib"
    run = summary(
        products=[out / "spec" / "p_spec.fits", library / "m_bias.fits"],
        qc=[out / "qa" / "p.json"],
        skipped=[Skipped("group", "main/Mg", "not camera x")],
        failed=[Failure("frame", "acq/e1.fits", "boom", error_type="ValueError")],
        reduced_again=["acq/e2.fits"],
        log=out / "logs" / "quicklook_20260102T030405_abcdef.log",
        library=library,
    )
    doc = document(run, RunOptions("highspec", force=True), Path("night"), out, ["extract.halfwidth=4"], None)
    doc.update(input="<input>", out="<out>", library="<library>", mastpipe_version="<version>")
    example = json.loads((Path(__file__).parent / "data" / "summary_schema_1.json").read_text(encoding="utf-8"))
    assert doc == example
    assert doc["products"][1] == {"root": "library", "path": "m_bias.fits"}
    assert doc["log"] == "logs/quicklook_20260102T030405_abcdef.log"
    assert doc["status"] == "partial" and doc["exit_code"] == 3 and doc["schema"] == 1

def test_run_error_document():
    doc = document(RunSummary(), RunOptions("highspec"), Path("n"), Path("o"), [], LibraryBusyError("busy"))
    assert doc["run_error"] == {"kind": "library_busy", "error_type": "LibraryBusyError",
                                "message": "busy", "retryable": True}
    assert doc["frames_scanned"] is None and doc["log"] is None and doc["library"] is None
    assert doc["products"] == [] and doc["status"] == "failed" and doc["exit_code"] == 4
    doc = document(RunSummary(), RunOptions("highspec"), Path("n"), Path("o"), [], RuntimeError("bug"))
    assert doc["run_error"]["kind"] == "unexpected" and doc["run_error"]["retryable"] is False
```

  Write `tests/unit/data/summary_schema_1.json` by hand from the spec's example and the
  inputs of the second test (it is the contract; do not generate it from the code).

- [ ] **Step 2: Run them.** `pytest tests/unit/test_summary.py -v`. Expected: FAIL (module missing).
- [ ] **Step 3: Implement `pipeline/summary.py`.** Run the unit tests. Expected: PASS.
- [ ] **Step 4: Write the failing command tests** in `tests/e2e/test_quicklook.py`
  (`base` = `["--out", str(out), "--instrument", "highspec"]`; `read` loads the JSON):

```python
def test_exit_codes_and_result_file(tmp_path, capsys):
    out, result = tmp_path / "out", tmp_path / "new" / "dir" / "r.json"
    base = ["--out", str(out), "--instrument", "highspec", "--summary-json", str(result)]
    nowhere, empty = tmp_path / "nowhere", tmp_path / "empty"
    empty.mkdir()

    assert main(["quicklook", str(nowhere), *base]) == 4
    doc = read(result)
    assert doc["status"] == "failed" and doc["run_error"]["kind"] == "input_missing"
    assert not out.exists() and capsys.readouterr().err.startswith("FAILED: night folder")

    assert main(["quicklook", str(empty), *base]) == 0
    assert read(result)["status"] == "empty"
    assert "no frames of highspec" in capsys.readouterr().out

    (empty / "sub").mkdir()
    (empty / "sub" / "junk.fits").write_bytes(b"this is not a FITS file\n" * 200)
    assert main(["quicklook", str(empty), *base]) == 3
    doc = read(result)
    assert doc["status"] == "partial" and doc["failed"][0]["source"] == "sub/junk.fits"

    assert main(["quicklook", str(empty), *base, "--manifest", str(tmp_path / "missing.csv")]) == 4
    assert read(result)["run_error"]["kind"] == "manifest_missing"

    base[3] = "nosuch"
    assert main(["quicklook", str(empty), *base]) == 4
    assert read(result)["run_error"]["kind"] == "instrument_unknown"

def test_bad_set_is_a_usage_error(tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        main(["quicklook", str(tmp_path), "--out", str(tmp_path / "o"), "--instrument", "highspec", "--set", "novalue"])
    assert excinfo.value.code == 2

def test_unexpected_error_is_exit_1_with_a_result(tmp_path, monkeypatch, capsys):
    def broken(*args, **kwargs):
        raise RuntimeError("a defect")
    monkeypatch.setattr("mastpipe.pipeline.runner.scan_folder", broken)
    night = tmp_path / "night"; night.mkdir()
    result = tmp_path / "r.json"
    argv = ["quicklook", str(night), "--out", str(tmp_path / "out"), "--instrument", "highspec", "--summary-json", str(result)]
    assert main(argv) == 1
    doc = read(result)
    assert doc["status"] == "error" and doc["run_error"]["kind"] == "unexpected" and doc["log"] is not None
    assert "RuntimeError: a defect" in capsys.readouterr().err
    assert "a defect" in (tmp_path / "out" / doc["log"]).read_text(encoding="utf-8")

def test_interrupt_propagates_and_writes_no_result(tmp_path, monkeypatch):
    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt
    monkeypatch.setattr("mastpipe.pipeline.runner.scan_folder", interrupted)
    night = tmp_path / "night"; night.mkdir()
    result = tmp_path / "r.json"
    with pytest.raises(KeyboardInterrupt):
        main(["quicklook", str(night), "--out", str(tmp_path / "out"), "--instrument", "highspec", "--summary-json", str(result)])
    assert not result.exists()

def test_unwritable_result_file_keeps_the_exit_code(tmp_path, capsys):
    night = tmp_path / "night"; night.mkdir()
    blocked = tmp_path / "blocked"; blocked.mkdir()     # the result path is a folder
    argv = ["quicklook", str(night), "--out", str(tmp_path / "out"), "--instrument", "highspec", "--summary-json", str(blocked)]
    assert main(argv) == 0
    err = capsys.readouterr().err
    assert "could not write the result file" in err and "Traceback" not in err

def test_result_file_of_a_full_run(tmp_path, night, survey_layout, mg_lines, identified):
    # reduce the simulated night with the library outside --out, as the existing
    # idempotence test sets a run up; then:
    #   exit code 0, status "complete", counts equal the list lengths,
    #   at least one product with root "library" and one with root "out",
    #   every "path" and "source" free of backslashes,
    #   (out / doc["log"]).is_file()
```

  The last test is given as its assertions; build its run the way
  `test_quicklook_idempotent_then_reduced_again` does, adding `--library` in another folder
  and seeding that library with the reference as that test does.

- [ ] **Step 5: Run them.** `pytest tests/e2e/test_quicklook.py -k "exit_codes or bad_set or unexpected or interrupt or unwritable or result_file" -v`. Expected: FAIL.
- [ ] **Step 6: Implement `commands.py`** as specified. Change the six existing
  `quicklook` assertions from `== 2`: a missing folder, a missing manifest and a manifest
  error are 4; a failed frame or group is 3; the empty folder is 0.
- [ ] **Step 7: Write the docs.** `docs/running/result-file.md`: when the file is written,
  the exit-code table, every field with its meaning, the `kind` lists, the stability rule,
  the note that a caller reusing one path removes the old file first, and the committed
  example included verbatim. Update the other pages listed above; every statement about
  `quicklook`'s exit status must match the table.
- [ ] **Step 8: Run everything.** `pytest`; `ruff format --check . && ruff check .`;
  `python scripts/privacy_scan.py`; the docs build of Global Constraints. Expected: all clean.
- [ ] **Step 9: Commit.** `git commit -m "quicklook: exit codes 3 and 4, --summary-json, --quiet"`

---

## After the last task (the controller, not an implementer)

- Propose to the owner the edit of the commands block in `CLAUDE.md`: the comment
  "quicklook exits 0, or 2 when a frame or group failed; …" becomes the five-code table in
  one line, and the two new options join the `quicklook` lines. Edit only on approval.
- Report what is unproven until pushed: the Windows and macOS CI jobs (exclusive log
  creation, the forward-slash assertions).

## Self-review notes

- Spec coverage: exit codes → Task 4 (`outcome`); run-error kinds → Task 2 and Task 4's
  command tests (`library_busy`, `library_invalid`, `output_unwritable` at the runner
  level in Task 2; `manifest_invalid` through the existing manifest tests moved to 4);
  result file fields and stability rule → Task 4 (the committed example and the docs page);
  per-run log and `--quiet` → Task 3; traceback into the log → Task 2; structured items
  and scopes → Task 1; `--set` usage error → Task 4.
- Not covered by a test, by choice: a lock timeout *inside* a group yielding a `partial`
  run with `kind: library_busy` on the item — the mapping is `fail`'s (Task 2) and a test
  would need a second process; reviewers should read that path.
