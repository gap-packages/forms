#############################################################################
##
##  benchmarking/gap/main.g
##
##  Expects these globals to be set before it is read (run.py does this):
##    BENCH_ROOT     directory of this file (with trailing slash)
##    BENCH_VERSION  "branch" or "master"
##    BENCH_MODE     "preserved" or "intertwiners"
##    BENCH_REPS     number of repetitions per case
##    BENCH_CASES    list of [family, n, q, seed] or ["named", name, 0, seed]
##    BENCH_TST      path of tst/interesting_groups.g
##
##  For every case it prints "@@START <json>" and then "@@RESULT <json>".
##
#############################################################################

SetPrintFormattingStatus("*stdout*", false);
LoadPackage("forms");
Read(Concatenation(BENCH_ROOT, "common.g"));
# a case whose first repetition takes longer than this runs only once
if not IsBound(BENCH_LONG_NS) then BENCH_LONG_NS := 20 * 10^9; fi;
# intertwiners: skip the MeatAxe (it is GAP's code; run.py copies its results from an earlier run
# on the same inputs) and check the result without it
if not IsBound(BENCH_SKIP_MTX) then BENCH_SKIP_MTX := false; fi;
# before every timed call a one-line note goes to <BENCH_PROGRESS_DIR>/<case>.txt, so that after a
# timeout run.py can tell which code was running (new code / old code / MatrixIntertwiners / MeatAxe)
if not IsBound(BENCH_PROGRESS_DIR) then
  BENCH_PROGRESS_DIR := Concatenation(BENCH_ROOT, "../results/progress/");
fi;
BenchProgressFile := function(case)
  local name;
  name := Concatenation(BENCH_MODE, "-", BENCH_VERSION, "-", String(case[1]), "-", String(case[2]), "-", String(case[3]));
  name := List(name, function(c) if IsAlphaChar(c) or IsDigitChar(c) or c = '-' then return c; fi; return '_'; end);
  return Concatenation(BENCH_PROGRESS_DIR, name, ".txt");
end;
BenchProgress := function(case, what, k)
  PrintTo(BenchProgressFile(case), what, " ", k, "\n");
  BENCH_SNAP.rep := k;
  BENCH_SNAP.what := what;
end;
if BENCH_TST <> fail then
  Read(BENCH_TST);
fi;

if BENCH_VERSION = "branch" then
  BenchInstrumentBranch();
else
  BenchInstrumentMaster();
fi;
if BENCH_MODE = "intertwiners" then
  # split the MeatAxe reference into irreducibility tests and the rest (same keys as on master)
  BenchWrapComponent(MTX, "IsIrreducible", BenchMtxKey("mtx_irreducible"));
  BenchWrapComponent(MTX, "IsAbsolutelyIrreducible", BenchMtxKey("mtx_abs_irreducible"));
  BenchWrapComponent(MTX, "Homomorphisms", BenchMtxKey("mtx_homomorphisms"));
fi;

# Run f once with the instrumentation reset; return the record of the run.
BenchTimed := function(f)
  local t, res, r;
  GASMAN("collect");
  BenchResetRun();
  t := BenchNow();
  BENCH_SNAP.start := t; BENCH_SNAP.last := t - BENCH_SNAP.every; BENCH_SNAP.on := true;   # first call: snapshot at once
  res := f();
  BENCH_SNAP.on := false;
  r := rec(total_ns := BenchNow() - t, phases := BENCH.t, counts := BENCH.c,
           solves := BENCH.solves, scalars := BENCH.scalars);
  # a finished repetition: kept by run.py even if a later one times out
  # with its phases, counters and solves: if a later repetition (or the check after it) runs into the time
  # limit, the case still shows the blocks, conditions and phases of a whole repetition
  BenchEmit("REP", rec(rep := BENCH_SNAP.rep, what := BENCH_SNAP.what, total_ns := r.total_ns,
    phases := r.phases, counts := r.counts, solves := r.solves, scalars := r.scalars));
  return [r, res];
end;

BenchFormType := function(f)
  if IsQuadraticForm(f) then return "quadratic"; fi;
  if IsHermitianForm(f) then return "hermitian"; fi;
  return "bilinear";
end;

BenchRunPreserved := function(case)
  local data, out, runs, totals, k, r, forms, G, nonzero, types, ok, f, s;
  if case[1] = "named" then
    data := BenchNamedCase(case[2]);
  else
    data := BenchPreservedCase(case[1], case[2], case[3], case[4]);
  fi;
  if data = fail then return rec(skipped := true); fi;
  out := rec(n := data.n, q := data.q, ngens := Length(data.gens));
  runs := [];
  for k in [1..BENCH_REPS] do
    BenchSeed(case[4] + 1000 * k);
    G := Group(data.gens);
    BenchProgress(case, "PreservedForms", k);
    r := BenchTimed(function() return PreservedForms(G); end);
    Add(runs, r);
    if r[1].total_ns > BENCH_LONG_NS then break; fi;   # large case: one repetition only
  od;
  totals := List(runs, x -> x[1].total_ns);
  out.totals_ns := totals;
  out.run := runs[BenchMedianIndex(totals)][1];
  forms := runs[BenchMedianIndex(totals)][2];
  # result summary (not timed)
  G := Group(data.gens);
  nonzero := Filtered(forms, f -> not IsZero(GramMatrix(f)));
  types := rec(quadratic := 0, bilinear := 0, hermitian := 0);
  ok := true;
  for f in nonzero do
    types.(BenchFormType(f)) := types.(BenchFormType(f)) + 1;
    s := ScalarsOfPreservedForm(G, f);
    if s = false then ok := false; fi;
  od;
  out.forms := types;
  out.nforms := Length(nonzero);
  out.forms_valid := ok;
  # every rep: how many forms were found (randomised code may differ)
  out.nforms_per_rep := List(runs, x -> Number(x[2], f -> not IsZero(GramMatrix(f))));
  return out;
end;

BenchSpanEqual := function(X, Y)
  local fx, fy, r;
  if Length(X) <> Length(Y) then return false; fi;
  if Length(X) = 0 then return true; fi;
  fx := List(X, x -> Concatenation(List(x, List)));
  fy := List(Y, y -> Concatenation(List(y, List)));
  r := RankMat(fx);
  return r = Length(X) and RankMat(Concatenation(fx, fy)) = r;
end;

# every X in Xs satisfies As[i] * X = X * Bs[i]; and (when cheap enough) the Xs are independent
# Every X in Xs satisfies A_i X = X B_i. Large bases: checked on 3 random linear combinations
# (a basis element that does not intertwine makes a random combination fail, except with
# probability 1/q per test), because checking each of up to n matrices of size n x n costs
# 2n matrix products and can take longer than MatrixIntertwiners itself (n = 256 over GF(1024)).
BenchIntertwinesAll := function(Xs, As, Bs)
  local X, i, F, t, c;
  if Length(Xs) = 0 then return true; fi;
  if Length(Xs) <= 8 then
    for X in Xs do
      for i in [1..Length(As)] do
        if As[i] * X <> X * Bs[i] then return false; fi;
      od;
    od;
    return true;
  fi;
  F := DefaultFieldOfMatrix(Xs[1]);
  for t in [1..3] do
    X := ZeroMutable(Xs[1]);
    for c in Xs do X := X + Random(F) * c; od;
    for i in [1..Length(As)] do
      if As[i] * X <> X * Bs[i] then return false; fi;
    od;
  od;
  return true;
end;

# MatrixIntertwiners only. Check: every returned matrix intertwines and (if cheap) they are
# independent; run.py adds that the dimension equals the MeatAxe's from the reference run.
BenchRunIntertwinersOnly := function(case)
  local data, out, runs, k, r, mine, med, flat;
  data := BenchIntertwinerInput(case[1], case[2], case[3], case[4]);
  if data = fail then return rec(skipped := true); fi;
  out := rec(n := data.n, q := data.q, ngens := Length(data.As), mtx_skipped := true);
  runs := [];
  for k in [1..BENCH_REPS] do
    BenchSeed(case[4] + 1000 * k);
    BenchProgress(case, "MatrixIntertwiners", k);
    r := BenchTimed(function() return MatrixIntertwiners(data.As, data.Bs, data.F); end);
    Add(runs, r);
    if r[1].total_ns > BENCH_LONG_NS then break; fi;   # large case: one repetition only
  od;
  out.totals_ns := List(runs, x -> x[1].total_ns);
  med := BenchMedianIndex(out.totals_ns);
  out.run := runs[med][1];
  mine := runs[med][2];
  out.dim := Length(mine);
  out.self_check := BenchIntertwinesAll(mine, data.As, data.Bs);
  if out.self_check and Length(mine) > 0 and Length(mine) * data.n^2 <= 3 * 10^6 then
    flat := List(mine, x -> Concatenation(List(x, List)));
    out.self_check := RankMat(flat) = Length(mine);
    out.self_check_kind := "intertwines + independent";
  else
    out.self_check_kind := "intertwines";
  fi;
  if Length(mine) > 8 then out.self_check_kind := Concatenation(out.self_check_kind, " (3 random combinations)");
  fi;
  return out;
end;

# The MeatAxe alone on a MatrixIntertwiners input (a master run, run.py --versions master): the
# baseline that runs of the new code reuse. Same input, fresh modules and seeds as the reference in
# BenchRunIntertwiners, but in its own process with its own time limit, so it is measured even where
# MatrixIntertwiners times out. totals_ns/run/dim repeat the MeatAxe's (master's way of computing them).
BenchRunMeatAxeOnly := function(case)
  local data, out, mtx, mtxruns, k, r, M1, M2, res2;
  data := BenchIntertwinerInput(case[1], case[2], case[3], case[4]);
  if data = fail then return rec(skipped := true); fi;
  out := rec(n := data.n, q := data.q, ngens := Length(data.As), meataxe_only := true);
  mtx := [];
  mtxruns := [];
  for k in [1..BENCH_REPS] do
    # fresh modules every time, so the MeatAxe cannot reuse cached results
    M1 := GModuleByMats(data.As, data.F);
    M2 := GModuleByMats(data.Bs, data.F);
    BenchSeed(case[4] + 1000 * k);
    BenchProgress(case, "MeatAxe", k);
    r := BenchTimed(function() return MTX.BasisModuleHomomorphisms(M1, M2); end);
    res2 := r[2];
    Add(mtx, r[1].total_ns);
    Add(mtxruns, rec(total_ns := r[1].total_ns, phases := ShallowCopy(r[1].phases)));
    if r[1].total_ns > BENCH_LONG_NS then break; fi;   # large case: one repetition only
  od;
  out.mtx_ns := mtx;
  out.mtx_run := mtxruns[BenchMedianIndex(mtx)];
  out.mtx_dim := Length(res2);
  out.totals_ns := mtx;
  out.run := out.mtx_run;
  out.dim := out.mtx_dim;
  # module structure (cached in M1 by now, not timed)
  out.irreducible := MTX.IsIrreducible(M1);
  if out.irreducible then
    out.abs_irreducible := MTX.IsAbsolutelyIrreducible(M1);
  else
    out.abs_irreducible := false;
  fi;
  return out;
end;

BenchRunIntertwiners := function(case)
  local data, out, runs, mtx, mtxruns, k, r, t, M1, M2, res2, mine, med, irr, absirr;
  if BENCH_SKIP_MTX then return BenchRunIntertwinersOnly(case); fi;
  data := BenchIntertwinerInput(case[1], case[2], case[3], case[4]);
  if data = fail then return rec(skipped := true); fi;
  out := rec(n := data.n, q := data.q, ngens := Length(data.As));
  runs := [];
  mtx := [];
  mtxruns := [];
  for k in [1..BENCH_REPS] do
    BenchSeed(case[4] + 1000 * k);
    BenchProgress(case, "MatrixIntertwiners", k);
    r := BenchTimed(function() return MatrixIntertwiners(data.As, data.Bs, data.F); end);
    Add(runs, r);
    # fresh modules every time, so the MeatAxe cannot reuse cached results
    M1 := GModuleByMats(data.As, data.F);
    M2 := GModuleByMats(data.Bs, data.F);
    BenchSeed(case[4] + 1000 * k);
    GASMAN("collect");
    BenchResetRun();
    BenchProgress(case, "MeatAxe", k);
    t := BenchNow();
    res2 := MTX.BasisModuleHomomorphisms(M1, M2);
    Add(mtx, BenchNow() - t);
    Add(mtxruns, rec(total_ns := mtx[k], phases := ShallowCopy(BENCH.t)));
    BenchResetRun();
    if r[1].total_ns + mtx[k] > BENCH_LONG_NS then break; fi;   # large case: one repetition only
  od;
  out.totals_ns := List(runs, x -> x[1].total_ns);
  out.mtx_ns := mtx;
  out.mtx_run := mtxruns[BenchMedianIndex(mtx)];
  med := BenchMedianIndex(out.totals_ns);
  out.run := runs[med][1];
  mine := runs[med][2];
  out.dim := Length(mine);
  out.mtx_dim := Length(res2);
  # module structure (cached in M1 by now, not timed)
  irr := MTX.IsIrreducible(M1);
  out.irreducible := irr;
  if irr then
    out.abs_irreducible := MTX.IsAbsolutelyIrreducible(M1);
  else
    out.abs_irreducible := false;
  fi;
  if Length(mine) * data.n^2 <= 3 * 10^6 then
    out.check := BenchSpanEqual(mine, res2);
    out.check_kind := "span";
  else
    out.check := Length(mine) = Length(res2);
    out.check_kind := "dimension";
  fi;
  return out;
end;

# Untimed warm-up on a tiny input over the same field, so one-off costs
# (field tables, method selection caches) do not land in the first measurement.
BenchWarmup := function(case)
  local q, F, A;
  if case[1] = "named" then
    q := Size(DefaultFieldOfMatrixGroup(ValueGlobal(case[2])));
  else
    q := case[3];
  fi;
  F := GF(q);
  BenchSeed(1);
  if BENCH_MODE = "preserved" then
    PreservedForms(Group(BenchConjugate(List(GeneratorsOfGroup(Sp(4, q)), g -> BenchImm(F, g)), F)));
    if q > 2 then
      PreservedForms(Group(BenchConjugate(List(GeneratorsOfGroup(SL(3, q)), g -> BenchImm(F, g)), F)));
    fi;
  else
    A := List([1..2], i -> BenchRandMat(6, F));
    if BENCH_VERSION <> "master" then
      MatrixIntertwiners(A, BenchConjugate(A, F), F);
    fi;
    if not BENCH_SKIP_MTX then
      MTX.BasisModuleHomomorphisms(GModuleByMats(A, F), GModuleByMats(BenchConjugate(A, F), F));
    fi;
  fi;
end;

BenchMain := function()
  local case, r, info;
  for case in BENCH_CASES do
    info := rec(family := case[1], n := case[2], q := case[3], seed := case[4]);
    BenchEmit("START", info);
    BenchWarmup(case);
    if BENCH_MODE = "preserved" then
      r := BenchRunPreserved(case);
    elif BENCH_VERSION = "master" then
      r := BenchRunMeatAxeOnly(case);
    else
      r := BenchRunIntertwiners(case);
    fi;
    r.family := case[1];
    r.param_n := case[2];
    r.param_q := case[3];
    r.seed := case[4];
    r.version := BENCH_VERSION;
    BenchEmit("RESULT", r);
  od;
  Print("@@DONE\n");
end;

BenchMain();
QUIT;
