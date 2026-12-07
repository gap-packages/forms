# Benchmarks

A dashboard that compares

* `PreservedForms` of the current working tree (the "branch") with `PreservedForms`
  on the `master` branch (the MeatAxe based code), and
* `MatrixIntertwiners` with `MTX.BasisModuleHomomorphisms`,

and records the steps of the new code: possible scalars, the search for a cyclic
element, Frobenius blocks, number of conditions, how the kernel shrinks, how the
solver finished, and the time spent in every phase.

## Use

```sh
cd benchmarking
./run.py -j 2                          # full grid, new code and master (a few hours)
./run.py -j 2 --versions branch        # only the new code; compare it with master from an earlier run
./run.py --only Sp "S+S" --n 128 256   # some families / cases / sizes (a small run of its own)
./run.py --suite intertwiners          # one suite only
./run.py --ref 8c813d9 --label "before X"   # benchmark an older commit, for the comparison
./run.py --preset quick                # small grid, a few minutes
./run.py --export-only                 # rebuild site/data.js and site/history.js from results/
./run.py --deprecate 20261203-192924 "older grid"   # keep a run, but never pick it by default
```

Then open `site/index.html` in a browser (works from `file://`, no server needed).

**Comparing runs.** Every run is kept as `results/run-<date>.json` and is its own entry on the
site, one per version of the code it ran (a commit, or the working tree with uncommitted `lib/`
changes). Runs are never merged: the selectors at the top of the page pick two entries, and
every comparison uses only the cases both of them measured. By default the newest run of the
new code is compared with master from the same run. `--deprecate STAMP [REASON]` marks an
old run (`results/deprecated.json`): it stays selectable but is never the default, and the
"Compare versions" tab lists it unticked. Names come from `results/labels.json` (edit it, or
pass `--label`). Commit before benchmarking so that each version has a commit to refer to.

Options: `--preset quick|medium|full`, `--reps N`, `--timeout S`, `-j N` (parallel GAP
processes; more is faster but adds noise), `--gap PATH` (default: `gapdev` if found, else
`gap`), `--master-ref REF`, `--label TEXT`.

## Files

| Path | What it is |
|---|---|
| `run.py` | Driver: extracts `master` with `git archive` into `.cache/master/forms`, runs GAP per suite and family, handles timeouts, writes `results/*.json` and `site/data.js`. |
| `gap/common.g` | JSON output, the timing wrappers, and the generators of all benchmark inputs. |
| `gap/main.g` | Runs a list of cases in one GAP process and prints one JSON line per case. |
| `site/` | The dashboard (`index.html`, `app.js`, `charts.js`, `style.css`), the generated `data.js` (the run shown) and `history.js` (all versions, compact, for "Compare versions"). |
| `results/` | `latest.json` (what the dashboard shows), one `run-<date>.json` per run (only what that run measured), `labels.json` (version names), `run.log`. |
| `NOTES.md` | Notes for whoever changes the dashboard next: data flow, what to check first. |

## How phases are measured

`lib/` is not changed. `gap/common.g` replaces some global functions (for example
`FORMS_FindCyclicElement`, `FORMS_NullspaceMat`, `MTX.IsIrreducible`) with wrappers
that time the original and record what it did. The package calls these functions
through global variables, so the unchanged code uses the wrappers. Phase times are
self times, so the phases of one run add up to its total. If a function is renamed
in `lib/`, its phase simply shows up as "other"; add the new name in
`BenchInstrumentBranch`.

## Adding cases

* A group family for `PreservedForms`: add `BenchGroupFamilies.("name")` in
  `gap/common.g` and the name to `PRESERVED_FAMILIES` in `run.py` (and a description
  in `PRES_INFO` in `site/app.js`).
* An input for `MatrixIntertwiners`: add `BenchIntertwinerCases.("name")`, the name
  to `INTERTWINER_CASES` and a description to `INT_INFO`.

## Rebuilding one case in GAP

The case explorer has a "GAP code for this case" button. The snippet uses
`ReadPackage("forms", "benchmarking/gap/common.g")`, so start GAP such that
`LoadPackage("forms")` loads the version you want (for master:
`--packagedirs benchmarking/.cache/master`; `run.py` copies the helpers there).
