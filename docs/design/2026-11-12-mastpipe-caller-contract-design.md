# The quick-look caller contract: a machine-readable result, exit codes, and the log

**Status: approved by the owner, 2026-11-12; not built.** Implementation plan:
`2026-11-12-mastpipe-caller-contract.md`. Drafted against `main` at
`5723f24`. Line numbers are hints; confirm them in the current code.

## Why

The observatory's control software is planned to run `mastpipe quicklook` unattended, as a
separate process per reduction, and to record each run's outcome
([integration sketch](https://github.com/The-MAST-project/mast-claude-config/blob/main/plans/mastpipe-integration-sketch.md),
§2 "What it does not have yet" and open question 10). A program that starts `quicklook`
needs three things it cannot get today:

1. **What happened, in a form it can parse.** `quicklook` prints counts and lines of prose
   (`pipeline/commands.py:112-122`).
2. **An exit code that says which kind of thing happened.** Today 2 means "a frame failed",
   "a group failed", "the folder holds no frames", "the night folder does not exist" and
   "the manifest is bad" alike, and it is also what the argument parser returns for a bad
   command line. A calibration-library lock timeout, an unreadable library index and an
   unknown instrument are not caught at all: they end in a traceback and exit 1
   (`pipeline/runner.py:277`, `:318`, outside the per-group handling).
3. **A log it can find and that is its own.** The log file is named to the second and
   opened in append mode (`pipeline/runner.py:151-164`), so two runs into one `--out` in the
   same second write into one file.

This design covers those three and nothing else.

## Goals

- A caller can tell, from the exit code alone, between: nothing went wrong; the run
  finished but some frames or groups failed; the run could not be done; the command line
  was wrong; mastpipe itself broke.
- A caller can read one JSON file and learn everything the printed summary says, plus why
  a run could not be done and whether trying again later may help.
- Every run has its own log file, and the result names it.
- A person running `quicklook` by hand sees what they see today.

## Non-goals

- The calibration library's naming, stale reads, locking over network shares, and master
  age (the sketch's questions 1 and 2). Separate designs.
- Where masters come from for a single-plan run, and any "fill the library" command.
- Packaging, deployment and versions on the control machine (question 11).
- The same treatment for `identify`, `solve` and `show`. The exit-code table below is
  written so that they can adopt it later; this change touches `quicklook` only.
- Any change to what is reduced, to products, or to provenance.

## Anti-goals

- A caller must never have to parse the log or the printed text to decide what to do next.
- The contract must not be able to drift silently: a field that changes meaning changes the
  schema version.
- No result file may be half-written, and no failure to write it may hide the run's own
  outcome.

## The design

### 1. Exit codes

| Code | Name | Meaning | Result file written? |
|---|---|---|---|
| 0 | `complete` | The run finished and nothing failed. | yes |
| 0 | `empty` | The folder holds no frame of this instrument and nothing failed. Nothing to do. | yes |
| 1 | `error` | An unexpected error: a defect in mastpipe, or `--on-error raise` re-raising a frame's error. Traceback on stderr and in the log (writing it to the log is new: today an error outside the group handling never reaches the log file). | yes |
| 2 | (usage) | The command line was wrong: the argument parser's own code. A malformed `--set` joins it (today a traceback, exit 1). | no |
| 3 | `partial` | The run finished, and at least one frame or group failed. Products of the others are good. | yes |
| 4 | `failed` | The run could not be done for a reason mastpipe recognizes (table below). Nothing was reduced. | yes |

Code 2 is left to the argument parser, which already owns it, and the two meanings it
shares today move to 3 and 4. **This changes documented behaviour** of `quicklook`: each
"exits with status 2" that describes `quicklook` in the README, the pages under
`docs/running/` and the repository's project notes, and each `quicklook` test asserting
`== 2`, moves to 3 or 4. The statements and tests about `solve` (its "run identify first"
exit 2) are out of scope and stay as they are.

Recognized reasons a run cannot be done (code 4), each with a stable `kind`:

| `kind` | Cause today | `retryable` |
|---|---|---|
| `input_missing` | the night folder is not a directory | false |
| `manifest_missing` | `--manifest` names no file | false |
| `manifest_invalid` | a `ManifestError` | false |
| `instrument_unknown` | no such instrument is shipped (raised where the registry looks the instrument's folder up, and only there: its `KeyError`s for an unknown layout or configuration stay group failures) | false |
| `library_busy` | the library's lock was not free in time when the library was opened (`TimeoutError`) | true |
| `library_invalid` | the library index cannot be read as an index | false |
| `output_unwritable` | any `OSError` while creating `--out`, its log folder or the log file, or while creating or locking the library folder when the library is opened (a file system without locks included) | false |

`retryable` is mastpipe's statement that the same command may succeed later with nothing
changed by a person. A lock timeout *inside* a group (while adding a master) stays what it
is today, a group failure, and so yields `partial`; the failure entry carries the same
`library_busy` kind so the caller can still see it. Likewise a product that cannot be
written in the middle of a group stays a frame or group failure, never a run error.

A folder with no frames, in which nothing failed, is `empty`, exit 0 — today it is a
failure. A folder with no usable frame in which something did fail (its only file is an
unreadable FITS file) is `partial`, exit 3, so that a folder of corrupt files is never
passed over as empty. Reason for `empty`: a caller that
reduces every folder it is told about will meet folders of plans that ended before their
first frame, and that is not an error. The printed summary still says so in one line, so a
person who mistyped a path notices.

### 2. The result file

A new option, `--summary-json PATH`. When given, `quicklook` writes one JSON document to
`PATH` as its last act, through the existing atomic writer (`io/atomic.py`), for every
outcome except a usage error. Without the option nothing new is written.

If writing the result file itself fails, the run's exit code stands, one line on stderr
says the result could not be written, and nothing else changes. A caller that asked for
a result and finds none after exit 0, 1, 3 or 4 treats the run as `error`. A caller that
reuses one `PATH` across runs removes the old file first, since a stale one would
otherwise be read as this run's.

Fields (schema version 1):

```json
{
  "schema": 1,
  "command": "quicklook",
  "mastpipe_version": "0.0.1",
  "status": "partial",
  "exit_code": 3,
  "started": "2026-11-12T19:03:11Z",
  "finished": "2026-11-12T19:04:02Z",
  "input": "<night folder as given>",
  "out": "<--out as given>",
  "library": "<the library folder used>",
  "options": {"instrument": "highspec", "configuration": null, "camera": null,
              "layout": null, "time_policy": null, "force": false,
              "on_error": "continue", "manifest": null, "reference": null,
              "set": []},
  "log": "logs/quicklook_20261112T190311_3fa9c1.log",
  "frames_scanned": 42,
  "counts": {"products": 30, "qc": 31, "skipped": 2, "reduced_again": 0, "failed": 1},
  "products": [{"root": "out", "path": "spec/<name>.fits"},
               {"root": "library", "path": "<name>_bias.fits"}],
  "qc": [{"root": "out", "path": "qa/<name>.json"}],
  "skipped": [{"scope": "frame", "source": "acq/exposure-003.fits",
               "reason": "exposure type unknown (...)"}],
  "reduced_again": ["acq/exposure-007.fits"],
  "failed": [{"scope": "frame", "source": "acq/exposure-009.fits",
              "kind": "error", "error_type": "ValueError", "message": "..."}],
  "run_error": null
}
```

- **Paths.** `input`, `out` and `library` are the strings the run used, unresolved.
  Everything the run wrote is given relative to one of two roots, with forward slashes:
  `out` (the `--out` folder) or `library` (the calibration library, which may lie outside
  `--out`). `log` is relative to `out`. Sources are relative to the input folder, as they
  are in the log today.
- **`scope` and `source`**, on every `skipped` and `failed` item. `frame`: `source` is the
  file's path relative to the input folder (a target that could not be combined is a
  `frame` item of its exposure, the target named in the text). `group`: `source` is
  `<camera>/<configuration>`. `manifest`: `source` is the row's own source cell, and the
  text names the row. `run`: `source` is `null` (reserved: nothing uses it yet; an unreadable FITS file is a
  `frame` item, so that its path is kept). No item's `source` is a sentence.
  `options.set` holds the `--set` overrides as given.
- **Always the same fields.** A `failed` or `error` result has every field above. The
  lists hold what the run had gathered when it stopped (products written before an
  `--on-error raise` abort included); `frames_scanned`, `log` and `library` are `null`
  when the run stopped before the scan, the log or the library existed.
- **`failed[].kind`** is `error` unless the cause is
  one a caller may act on; the list of other kinds starts with `library_busy` and
  `configuration_unknown` (a group whose frames name no grating and no `--configuration`
  was passed), and grows only by adding names, never by renaming.
- **`run_error`** is `null`, or for `failed` and `error` runs
  `{"kind": ..., "error_type": ..., "message": ..., "retryable": ...}`; for `error` the
  kind is `unexpected` and `retryable` is false.
- **`status`** is the name in the exit-code table; `exit_code` repeats the process's code
  so that the file alone is enough.
- **Stability rule.** Adding a field, or a new `kind`, does not change `schema`. Removing
  or renaming a field, or changing what a value means, does. Unknown fields are to be
  ignored by readers. The fields and the rule are documented on a user-docs page and
  pinned by a test that compares a run's result with a committed example.

Every count in the printed summary equals the length of the matching list. The lists hold
the same items the printed lines do.

### 3. The log

- **Its own file per run.** The name gains a short random suffix,
  `quicklook_<UTC stamp>_<6 hex>.log`, and the file is created exclusively, so two runs
  never share one. The result file's `log` field names it; nothing should guess the name.
- **`--quiet`.** A new flag that raises the console log handler from INFO to WARNING:
  the per-frame progress lines no longer go to stderr, warnings and errors (per-frame
  tracebacks included) still do, the log file still gets everything, and the printed
  summary with its per-item `FAILED` lines (stdout) and the run-level `FAILED:` line
  (stderr) stay. Without it, the console behaves as today. A caller that redirects both streams to a file does not need
  it; one that reads pipes does.
- stdout stays human-readable text and is not a contract.

### 4. Where the code goes (constraints, not a plan)

- `run_quicklook` keeps returning a `RunSummary` and keeps raising for causes it cannot
  absorb, but what it gathered before raising must reach the command layer (how is the
  builder's choice: the exception carries it, or the caller hands the summary in); the mapping from outcome to exit code and to the result file lives in the
  command layer (`pipeline/commands.py`), so the Python API is not forced through exit
  codes.
- The recognized run-level causes become one exception type carrying `kind` and
  `retryable`, raised where the cause is known (the registry, the manifest reader, the
  library's open), so the command layer has one thing to catch. `ManifestError` and the
  missing-folder `FileNotFoundError` keep working for existing callers.
- `RunSummary` gains what the result file needs and does not have: start and finish times,
  the frame count, the log path, and structured `skipped` / `failed` items in place of the
  joined strings and pairs. It is not a public API yet; change it freely and update the
  tests.
- The library open (`runner.py:318`) is the only place a `library_busy` or
  `library_invalid` run error arises.

## Left to the builder

- The exception type's name and module; how `RunSummary` holds structured items.
- How the six hex characters are drawn.
- Whether the JSON serializer is a method of `RunSummary` or a function beside the command.
- Test layout. Required coverage: one test per exit code and per run-error `kind`; the
  result file for `complete`, `partial`, `empty`, `failed` and `error`; two runs started in
  the same second get two logs; `--quiet` leaves stderr without INFO lines; the committed
  example of the schema.

## Documentation this change carries

`README.md` (the exit-status paragraph and the folder listing), `docs/running/quicklook.md`,
`troubleshooting.md`, `night-folder.md`, `first-reference.md`, `products.md` (log name), a
new page for the result file, `CHANGES.md` (with an upgrade note: exit 2 no longer means a
failed frame), `DECISIONS.md`, and the commands block of the project notes (which
needs the owner's approval to edit).

## Decided by the owner (2026-11-12)

1. **Failures move off exit code 2**: 3 = some failed, 4 = could not run; 2 is the argument
   parser's alone.
2. **An empty folder in which nothing failed is a success** (`empty`, exit 0).
3. **The result file is written only on request** (`--summary-json PATH`).

## Open questions

For the control-software side, before this is frozen as schema 1:

1. Is one file per run, at a path the caller chooses, the right hand-over — and does the
   caller's own job record need anything the fields above lack?
2. Is `retryable` enough to decide between re-queueing and giving up, or does the caller
   want its own policy per `kind`?

## Calls made in the draft (not decisions of the owner)

- The two-root path scheme (`out` / `library`).
- `--quiet` as part of this change rather than a later one.
- A random suffix, rather than the process id or finer time resolution, for the log name.
- `kind` on individual failures, limited to the short list above.
- `quicklook` only; the other commands later (so `solve` keeps exit 2 for "run identify
  first" until it adopts the table).
- No usable frame plus a failure is `partial`, not `empty`.
- A malformed `--set` is a usage error (exit 2).
- `--quiet` keeps warnings and errors on stderr.
- `scope` on skipped items as well as failed ones; a `manifest` scope.
- `failed` and `error` results carry every field, with `null` where the run never got.
