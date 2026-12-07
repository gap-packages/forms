# Notes on the benchmark dashboard

Working notes: what is where, how the data flows, and what to look at first
after changing the code. The user-facing description is in `README.md`.

## Data flow

```
run.py ──> GAP processes (gap/main.g + gap/common.g), one per family/case chunk
       <── "@@START {json}" / "@@RESULT {json}" lines on stdout
       ──> results/run-<stamp>.json   (one per run, only what it measured: the history)
           results/latest.json        (meta of the newest run; no longer what the site shows)
           site/data.js               window.BENCH_DATA = full records of every (version, run)
           site/history.js            window.BENCH_VERSIONS (one entry per version and run) + BENCH_RUNS
```

`./run.py --export-only` rebuilds both `.js` files from `results/` without running GAP.
Records carry `commit` and `dirty`. A site entry = one version of the code in one run, id
`<sha12>[-dirty]@<stamp>`; runs are never merged (the user wants comparisons only over cases
both selected runs measured: app.js drops PreservedForms pairs with a missing side, the
Compare tab's pairItems uses shared keys). `results/deprecated.json` (stamp → reason, written by
`--deprecate`) marks runs that are never picked by default and start unticked in Compare. Names: `results/labels.json`
(`<sha12>` or `<sha12>-dirty` → name; `--label` writes it), default branch name / `master`.
`ref` on a PreservedForms record = master time measured in the same run (noise reference;
only for runs that actually ran master, `meta.versions_run`). Run files from before this change
have no `commit` fields; the export falls back to `meta.branch_commit` / `master_commit`.

## Result records (one per case and version)

* `mode` (`preserved` / `intertwiners`), `version` (`branch` / `master`), `family`,
  `param_n`, `param_q` (grid values), `n`, `q` (actual, e.g. SO odd uses n+1, SU uses q = r^2), `seed`.
* `totals_ns`: wall time of every repetition. `run`: the instrumented data of the median
  repetition: `total_ns`, `phases` (raw keys, self time in ns), `counts`, `scalars[]`, `solves[]`
  (one per intertwiner computation: cyclic search, Frobenius blocks, conditions, kernel
  trajectory, early-exit checks, how it finished).
* PreservedForms: `forms` (by type), `nforms`, `forms_valid`, `nforms_per_rep`.
* MatrixIntertwiners: `dim`, `mtx_dim`, `mtx_ns`, `check` / `check_kind`, `irreducible`, `abs_irreducible`.
* Timeouts / crashes: `timeout: true` (and `error`) without timing fields.

Raw phase keys are grouped into dashboard phases by `PH` in `site/app.js`
(`BRANCH_PH`, `MASTER_PH`, `INT_PH`, `MTX_PH`). "other" = total minus the measured phases.
MatrixIntertwiners records also have `mtx_run` (phases of the MeatAxe call, median rep):
"MeatAxe homomorphisms" there = total minus irreducibility tests (for reducible modules
`BasisModuleHomomorphisms` does not go through `MTX.Homomorphisms`).

**Colours (user requirement):** one colour per tracked step, identical in every chart;
the same function measured in several methods shares its colour (scalars, quadratic form,
other); different steps never share one. The 8 categorical hues go to the new code's steps,
the MeatAxe steps use two reds (`--ph-mtx-irr`, `--ph-mtx-hom`) and master's form extraction a
dark neutral (`--ph-extract`), all checked with the dataviz validator against the hues they
appear next to. There is no free hue left: a new phase must reuse a colour of the same step,
or merge with an existing phase.

## Instrumentation (gap/common.g)

`lib/` is never touched. `BenchInstrumentBranch` / `BenchInstrumentMaster` replace global
functions with timing wrappers (`BenchWrapGlobal`, MTX record components via
`BenchWrapComponent`); self time is kept with the `BENCH_CHILD` stack, so phases add up.
**If a FORMS_* function is renamed or inlined, its phase silently becomes "other".**
After changing lib/, check that "other" did not jump (Compare versions → Where the time goes),
and grep `BenchInstrumentBranch` for the old names. On master, reading common.g prints
"unbound global" warnings for the branch-only functions; that is expected.

MeatAxe fallback (lib since 408f60b): when FORMS_FindCyclicElement finds no good element it sets
`cent_rec.use_meataxe` and FORMS_ComputeCentralizingSpaceOp calls MTX.BasisModuleHomomorphisms.
The pre-hook of "space" sets `BENCH_IN_FALLBACK`; while it is true every MTX call (also the
components main.g wraps for the reference, via `BenchMtxKey`) is booked as phase
`meataxe_fallback` (site step "MeatAxe fallback", in BRANCH_PH and INT_PH). The solve record gets
`meataxe_fallback: true` and path "meataxe fallback"; its g/h blocks are those of the best element
tried. Site: exit reason "MeatAxe fallback", block bucket `blkmtx`. Older runs have neither.

MeatAxe baseline (since 4 Dec 2026): the MeatAxe is never timed inside the branch's
MatrixIntertwiners job any more (it ran there after MatrixIntertwiners, in the same process and time
limit, so a MatrixIntertwiners timeout meant no MeatAxe result). Master's intertwiner job times
`MTX.BasisModuleHomomorphisms` alone (`BenchRunMeatAxeOnly`, records `version: "master"`,
`meataxe_only: true`, `totals_ns`/`run`/`dim` = the MeatAxe's; same inputs, seeds and fresh modules
as before). Branch records always get the MeatAxe side copied (`mtx_from`): from master's job of the
same run, else from the newest not deprecated run with MeatAxe results (`mtx_reference`; it takes
one whole run, never per case, so a small master test run would become the reference: deprecate it).
Baseline run: `./run.py -j 2 --versions master` (PreservedForms on master + the MeatAxe), then
`--deprecate` the old baseline runs. At export, branch records whose `mtx_from` run is deprecated are
refilled from the current reference (`collect_versions`), so every comparison moves to the new
baseline; also the inputs that old reference had no result for (no `mtx_from` on the record, the
run's `meta.mtx_from` names the reference). First baseline of this kind: run 20261204-204223
(20261203-222134 deprecated). `--mtx reuse` skips master's MeatAxe job. The Compare tab uses master's own `i|` records
(marked `mtx: 1` by compact_result) instead of building them from branch records.

## Comparing versions (the main workflow)

1. Commit, then `./run.py -j 2 --versions branch` (master and the MeatAxe are reused, so only the new code runs).
   Keep `-j` and the preset the same between versions. Older commits: `--ref <commit>`.
2. "Compare versions" tab ranks all ticked versions (`rankModel` in app.js): everything is
   computed on the cases that *every* ticked version measured (common cases); timing averages
   only use common cases all finished with the same result and ≥ `MIN_MS`. Baseline default:
   the oldest ticked version having the suite. Ranking table (both suites: speed-up vs
   baseline, "same run" = vs master / MeatAxe measured in the version's own run, timeouts,
   fewer forms, wrong), ratio bars, an over-time line chart (versions in run order), heatmap
   version × family / n / q, "Progression per …" small multiples (one line chart per
   family / case / n / q, versions in run order, shared log2 y range; solid = vs baseline on
   the common cases, dashed = `sameRun` vs master / MeatAxe; master runs are not drawn in the line charts (Over time, Progression): they are the baseline, the 1× line — the user found master as a point confusing, 5 Dec 2026),
   absolute and relative time per step per version, differing
   timeouts (counted for the code that ran out of time: a case stopped inside the MeatAxe is
   master's timeout, the branch record gets `mto` instead of `to`), and at the bottom, folded,
   results that differ between versions. The tab tracks progress over many versions; the
   pairwise details / regression lists were removed (the PreservedForms tab covers two versions).
   A version with a small grid shrinks the common set for everyone: untick it.
   Default PreservedForms baseline: the first ticked master run ("baseline (MeatAxe code)");
   Master has no MatrixIntertwiners: at load, app.js gives every master version intertwiner records
   built from the MeatAxe times (`r.m`, not reused: no `r.mf`) of the branch records of the same
   run (marked `mtx: 1`), so master is the baseline of both suites ("baseline (MeatAxe)").
   "Own run" columns: vs master / vs MeatAxe timed in the version's own run (`sameRun`).
   Progression (`progressionSection`, both suites): "Charts by" family / n / q right above the
   charts (`cv.dims`, one or two: chart per value of the first, line per value of the second, n/q
   lines in the sequential --seq ramp). "has timeouts →" on a chart filters the Timeouts card to
   that group (`cv.toFilter`), switches "Rank by" to the suite and scrolls there.
   Re-renders keep the scroll position (`keepScroll`; `overflow-anchor: none` in style.css).
   Only comparable cases are drawn: heatmap columns and progression charts without one are
   left out and named in a note; on the PreservedForms tab, median times, the family
   compare card and the old version's phase charts use comparable cases only, and the
   explorer's time-vs-n/q charts drop the old version where it finds fewer forms.
   Same code in two runs is not 1×: master 3 Dec 19:29 vs 22:21 differs by ~1.4×, so
   prefer the "same run" columns when versions come from different runs.
3. Read in this order:
   * **Different results** card / KPI: forms count or intertwiner dimension changed, or a
     check failed. This is the correctness signal; anything here matters more than timing.
   * **Noise reference**: master (PreservedForms, only if master ran in both runs) and the
     MeatAxe (MatrixIntertwiners, always) are unchanged code, so their change is machine drift.
     A branch-only run has no fresh master, so its PreservedForms changes are uncorrected; rerun
     master now and then (`--versions master`) to keep a reference. The dashboard counts a case
     as a regression / improvement only beyond 1.25× after this correction (`REG` in app.js).
   * **Corrected change** per family, then the regressions list, then the **Per phase** table
     to see which step moved.
4. Timings below 5 ms are left out of all comparisons (timer noise).

## Things that looked odd before and are explained

* **Sp+Sp** (and reducible named groups): master returns no forms (needs an irreducible
  group), so no speed-up exists. Shown as "not comparable" / `n/c` cells, never as timeouts.
* MatrixIntertwiners is slow without cyclic elements: `S+S`, `S^4`, `regular C2^k`.
  That is the algorithm, not a measurement error.
* Scalars (`ClassicalForms_GeneratorsWithBetterScalarsSesquilinear`) take about half of the
  branch time for PreservedForms at small n.
* Large cases (first repetition > 20 s, `BENCH_LONG_NS` in gap/main.g) run only once.

## Grid choices

The user does not want small fields overrepresented: the full preset uses a sparse grid over
a wide range (q up to 65521, n up to 256) with long timeouts (600 s / 300 s). Keep it like
that when adding values; prefer larger, spread-out q over many small ones.

## Site structure (site/app.js)

Tabs → renderers: `renderOverview` (KPIs, then the phase breakdown per family / case for
branch, master, MatrixIntertwiners and the MeatAxe: the user wants this near the top), `renderPresOverview` (summary table with expandable rows,
heatmaps, phase breakdown, scaling exponents, "worth a look" cards), `renderIntOverview`,
`renderExplorer` (single case, GAP snippet via `gapCode`), `renderCases`, `renderTable`,
`renderCompare` (history), `renderMethod`. Charts are hand-written SVG in `charts.js`
(`heatmap`, `lines`, `stack`, `ratioBars`, `spark`). No build step and no server; it opens from file://.

## Two versions everywhere, timeouts

* `site/data.js` holds the full records of every version (`versions`, records with `vid`).
  `app.js` picks NEW and OLD (header selectors, saved in localStorage; default: the most
  recently benchmarked new-code version against the most recent master) and maps them to the
  roles `branch` / `master` in `buildModel()`, so the rest of the code still says branch/master.
  Visible names come from `NEWN` / `OLDN` (`shortName`: short commit, "master " prefix for the
  MeatAxe based code, plus "(newer)"/"(older)" by commit date for two versions of the same role,
  "(later run)"/"(earlier run)" for the same commit twice, nothing for master vs new code: a separate
  baseline run of master usually happens after the new code's run; the full
  `vLabel` is only in the header and picker). Run labels (`runLabel`): the stamp is the END of the
  run, its start is meta.date (`run_date` / BENCH_RUNS), shown as "4 Dec 2026 16:33–17:41"
  (changed 7 Dec 2026: the end time alone read as the start); master-specific explanations are guarded by
  `OLD_IS_MASTER`; the old version's phase set is `OLD_PH`. HTML placeholders: `.v-new`,
  `.v-old`, `.if-old-master`.
* MatrixIntertwiners: when OLD is new code with intertwiner records (`INT_VS_OLD`), NEW's
  MatrixIntertwiners is compared with OLD's (inputs both measured; `x.ref` = old record,
  `x.mtx` = its median, `x.reftimeout`), otherwise with the MeatAxe of NEW's record. Names:
  `INTN` / `REFN`, phases `REF_PH`, shares `refShares`; HTML: `.int-new`, `.int-ref`,
  `.if-int-mtx`, `.if-int-old`. Correctness is always checked against the MeatAxe, plus the
  dimension against OLD when `INT_VS_OLD`.
  A record with `timeout_in.code == "MeatAxe"` has no MatrixIntertwiners time (the MeatAxe ran
  first and used up the limit). With `INT_VS_OLD` such inputs are not a timeout of either
  version: they are left out (`INT_UNMEASURED`, named in the header). Against the MeatAxe,
  `x.reftimeout` also covers a reused MeatAxe result that had timed out (`mtx_timeout_s`, no
  `mtx_ns`).
* `median` averages the two middle values for an even count (it used to take the lower one,
  which made the per-family "median time" columns far too low).
* Timeouts: `gap/main.g` writes `results/progress/<case>.txt` ("MeatAxe 2") before every timed
  call; on a timeout `run.py` stores it as `timeout_in` = {code, rep}. Larger n skipped after a
  timeout are recorded with `not_run`. The overview's timeout card opens the table filtered to
  timeouts, with a "timed out" column. `annotate_timeouts(run file)` adds `timeout_in` to a run
  made before this existed (only right after that run).
* What a killed case leaves behind (since 4 Dec 2026): while a timed run is going, `common.g`
  prints `@@PARTIAL` snapshots (every 2 s, on call entry and exit, once at once, and right after
  the cyclic element is chosen) with the phases so far, including the self time of the calls
  still running (`BENCH_STACK`), the counters and solves (block counts, kernel sizes). `main.g`
  prints `@@REP` after each finished repetition. On a timeout or error `run.py` stores
  `reps_done` and `partial_run` (last snapshot; the time since it is booked to the innermost
  running phase, `snapshot_age_s`). `partial_run` is deliberately not `run`: the overview
  statistics only use finished runs; the case explorer shows it, marked "until stopped".
  - Snapshots before the fix of 4 Dec 2026 (no `self_time: 2`) counted a running call's time again
    in every running call above it (e.g. Sp+Sp: cent_record + minpoly > the limit); the explorer
    says so for such records.
  - `@@REP` carries the whole repetition (phases, counts, solves, scalars); `run.py` keeps the
    last finished one of the code under test as `rep_run` (`reps_done` keeps only the times). The
    explorer shows `rep_run` and `partial_run` as two bars, and the steps of `rep_run` if present.
  - Solves record `g_sizes` / `h_sizes` (Frobenius block sizes `[[size, count], ...]`, largest
    first, from the invariant factors' degrees), and `cand_degs` / `cand_n` (degree of every
    candidate's minimal polynomial in FORMS_FindCyclicElement). During the search, each snapshot
    copies the best element so far from the cent record (`BENCH.cur_cr`, set in the
    FindCyclicElement wrapper) into `g_sizes` / `h_sizes` with `best_g_blocks` / `best_h_blocks`;
    `g_blocks` exists only once FORMS_BuildCentRecord returned. Site helpers: `sizesText`,
    `blocksOf`, `elementText`, `candText`, `finishText`, `runBars`, `stepsOf`.
* Phase shares of a group of cases (`shareStats`, used by `meanShares`, `mtxShares` and the Compare
  tab's share chart) are the MEAN of the per-case shares: every case counts once, like the
  geometric-mean speed-ups and the median times of the tables (decided 4 Dec 2026). Shares of the
  summed time were tried and rejected: a few huge cases (master's MeatAxe takes minutes at n = 256,
  q ≥ 625) dominated them, so they contradicted the speed-ups. Extras on the result (non-enumerable):
  `_n`, `_ms` (sum), `_max`, `_med`, `_sum[k]`. Bars print the median case's time (`rowNote`); the
  tooltip (`sumNote`) gives count, median, longest and the sum. Totals belong to single cases (the
  explorer) and to the Compare tab's explicit "Total time per step" chart. The overview's new/old
  phase charts and the expanded rows' compare card use the SAME cases on both sides (`presBoth`:
  comparable and both finished; `intBoth`: both sides finished).
* Case descriptions (`INT_INFO`, `PRES_INFO`, `NAMED_INFO`) say only how an input is constructed
  (gap/common.g, tst/interesting_groups.g), no claims about its structure (user's wish). What the
  algorithm met is shown in the explorer: `blockCharts` draws two percent charts, g (element for the
  As / of the group) and h (for the Bs / dual side). Bars: the selected run, then each n over all q.
  Segments: share of the computations by number of Frobenius blocks (`BLOCK_BUCKETS`: 1 = cyclic, 2,
  3–4, 5–8, 9–16, more; plus gcd exits and timed-out cases); the tooltip lists the exact shapes
  (`shapeText` from `blockList`: exact sizes from `g_sizes` / `h_sizes` in runs from 4 Dec 2026 on;
  before only the count and, for g, the largest block = `g_mindeg`). `segNote` in charts.js adds a
  per-segment tooltip line.
* "GAP code for this case" (`gapCode`, `GAP_FAMILY`, `GAP_INPUT`) writes the construction out in
  plain GAP, no benchmark helpers. It must make the random calls in the same order as
  BenchPreservedCase / BenchIntertwinerInput: checked in GAP for all 24 cases (snippet = benchmark
  input). If a case generator in gap/common.g changes, change its snippet too. (Variable names: E is
  read-only in GAP.)
* Stacked bar legends: click (or Enter) hides a series in ALL stacked charts (`HIDDEN`, `LIVE` in
  charts.js, `Charts.isHidden`). App side: `visStats(sh)` recomputes the statistics from the per-case
  step times kept on the result (`_cases`, `_keys`) over the visible steps only: the mean shares
  among the visible steps, and the median / longest / summed time printed next to the bars and in
  the tooltips. Totals of non-percent stacks (explorer, Compare totals) are summed over the visible
  segments in charts.js.
* history.js: MatrixIntertwiners records of a run that timed the MeatAxe carry `mph` / `mrt`
  (the MeatAxe's phases / total, µs), so master's bar in the Compare tab's "Where the time goes"
  shows the MeatAxe (it was empty). Older runs: the whole MeatAxe time as `mtx_total`.
* The Compare table's timeouts count only common cases; "(N in all)" adds the run's other
  timeouts (e.g. inputs where MatrixIntertwiners ran out of time before the MeatAxe ran: in the
  loop of gap/main.g MatrixIntertwiners runs first, so master has no record there).
* MeatAxe reuse: with `--versions branch` (or `--mtx reuse`) the intertwiner suite runs without
  the MeatAxe (`BENCH_SKIP_MTX`), checks the result itself (intertwines + independent) and copies
  the MeatAxe side from the newest earlier run on the same inputs (`mtx_from`, dimension check).
* Heatmap cells on the two suite tabs open the slowest case of the cell in the explorer.
* Growth with n: the n^k fits are shown as a short summary (`growthSummary`: typical exponents,
  rows where the new code grows faster, most common bottleneck step); the per-row table
  (`scalingTable`) is folded away below it. The old code's per-phase table was dropped.

## Small conveniences

* Hover explanations: `HELP` / `EXIT_HELP` (labels in the explorer), `PH[k].help` (phases, shown in legends
  and bar tooltips), `title` of summary-table columns. A new tracked number should get an entry.
* Explorer links: `#explore/<suite>/<family>/<n>/<q>`; arrow keys step through n and q.

## Checking the site without a browser

Parse with esprima, check for undeclared identifiers, and run app.js in V8 (py_mini_racer) with a
small fake DOM that clicks every tab and row. Those scripts lived in a session scratch folder and are
gone; rewrite them if needed (the fake DOM needs createElement / createElementNS, getElementById,
querySelectorAll, classList, dataset, addEventListener + fire).

## Different results are never compared (7 Dec 2026, user's request)

A PreservedForms pair whose versions both finished with different results (`p.diff`: status
more / fewer / invalid, e.g. master returns no forms for a reducible group) has no speed-up
(`p.speedup = null`), and the old version's time is not shown as a reference: explorer summary and
tooltips say "not compared (different result)" (`oldTimeText`), the explorer's phase chart leaves
out the old version's bar, the named-groups table shows "–". Only "All results" keeps the raw
times (with the status column). MatrixIntertwiners: an input whose result differs from the
reference (`x.ok === false`) has no speed-up either.

## Timeouts in speed-ups (7 Dec 2026, user's request)

A version that ran out of time counts with its time limit as its time (`limitMs`, history `tl`);
the speed-up is then a bound (`x.bound` ">=" if the old version / reference timed out, "<=" if
the new one did), shown with ≥ / ≤ (`spText`). All speed-up averages use `inSp` (same result, or
one side timed out). Left out: both sides timed out (nothing known), `not_run` (never measured), a
PreservedForms pair where the new version timed out and the old one finished without forms
(e.g. master on a reducible group: different task). Median times and phase charts use finished
cases only (Compare tab: `allFin`). Compare tab: a case is timed if every ticked version finished or
timed out, at least one finished and the finished ones agree; a version and the baseline both timed
out gives no ratio (`ratio` → null). run.py exports `tl` (timeout_s) on history timeout records.

"All results" columns (7 Dec 2026): headers explain themselves on hover (`COL_HELP`, `withColHelp`);
MatrixIntertwiners shows "Frobenius blocks of g / h" (counts) and the sizes of g and of h in words
(`sizesWords`: "128, 128", "64 blocks of size 2"), and marks the MeatAxe fallback.
