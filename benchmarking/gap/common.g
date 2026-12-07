#############################################################################
##
##  benchmarking/gap/common.g
##
##  Shared helpers for the benchmark runner: JSON output, timing wrappers
##  around package functions, and the generators of all benchmark cases.
##
##  Nothing in lib/ is changed. Phases are measured by replacing global
##  functions with wrappers that time the original and record statistics.
##  Package functions call each other through global variables, so the
##  wrappers are picked up by the existing code.
##
#############################################################################

# ---------------------------------------------------------------------------
# JSON
# ---------------------------------------------------------------------------

BenchJson := function(x)
  local parts, nm, s;
  if x = true then return "true"; fi;
  if x = false then return "false"; fi;
  if x = fail then return "null"; fi;
  if IsInt(x) then return String(x); fi;
  if IsRat(x) then return String(Float(x)); fi;
  if IsFloat(x) then
    s := String(x);
    if s in ["inf", "-inf", "nan", "-nan"] then return "null"; fi;
    return s;
  fi;
  if IsRecord(x) then
    parts := [];
    for nm in RecNames(x) do
      Add(parts, Concatenation("\"", nm, "\":", BenchJson(x.(nm))));
    od;
    return Concatenation("{", JoinStringsWithSeparator(parts, ","), "}");
  fi;
  if IsList(x) and Length(x) = 0 then return "[]"; fi;
  if IsString(x) then
    s := ReplacedString(x, "\\", "\\\\");
    s := ReplacedString(s, "\"", "\\\"");
    s := ReplacedString(s, "\n", " ");
    return Concatenation("\"", s, "\"");
  fi;
  if IsList(x) then
    return Concatenation("[", JoinStringsWithSeparator(List(x, BenchJson), ","), "]");
  fi;
  return BenchJson(String(x));
end;

BenchEmit := function(tag, r)
  Print("@@", tag, " ", BenchJson(r), "\n");
end;

# ---------------------------------------------------------------------------
# Instrumentation state
# ---------------------------------------------------------------------------

BenchNow := NanosecondsSinceEpoch;

# BENCH holds what one call of the benchmarked function recorded.
BENCH := rec();
BENCH_CHILD := [];
BENCH_STACK := [];
BENCH_IN_FALLBACK := false;   # true while the branch's MeatAxe fallback runs (see BenchMtxKey)
BenchResetRun := function()
  BENCH_IN_FALLBACK := false;
  BENCH_CHILD := [];
  BENCH_STACK := [];
  BENCH := rec(
    t := rec(),        # accumulated nanoseconds per phase key
    c := rec(),        # counters
    solves := [],      # one entry per intertwiner computation (cent record)
    scalars := [],     # one entry per scalar computation
    kind := "bilinear",
    # phase times below are self times (see BenchTimedCall)
    in_space := false,
    in_search := false,  # inside FORMS_FindCyclicElement (minimal polynomials there are candidates)
    cur := fail,
    cur_cr := fail       # the cent record of the running search: holds the best element so far
  );
end;
BenchResetRun();

BenchAddT := function(key, ns)
  if IsBound(BENCH.t.(key)) then
    BENCH.t.(key) := BENCH.t.(key) + ns;
  else
    BENCH.t.(key) := ns;
  fi;
end;

# Frobenius block sizes of an element, from its FrobeniusNormalForm [polys, T, starts]:
# [[size, count], ...], largest block first (the sizes are the degrees of the invariant factors).
BenchBlockSizes := function(frob)
  return Reversed(Collected(List(frob[1], Degree)));
end;

# The best element the running search has found so far (FORMS_FindCyclicElement stores it in the
# cent record as soon as it improves), copied into the solve: a run killed during the search, or
# later, still says which element it was working with.
BenchNoteBestElement := function()
  local cr, s;
  cr := BENCH.cur_cr;
  s := BENCH.cur;
  if cr = fail or s = fail or not IsBound(cr.frob_g) or not IsBound(cr.frob_h) then return; fi;
  s.g_sizes := BenchBlockSizes(cr.frob_g);
  s.h_sizes := BenchBlockSizes(cr.frob_h);
  if not IsBound(s.g_blocks) then
    s.best_g_blocks := Length(cr.frob_g[1]);
    s.best_h_blocks := Length(cr.frob_h[1]);
  fi;
end;

BenchInc := function(key)
  if IsBound(BENCH.c.(key)) then
    BENCH.c.(key) := BENCH.c.(key) + 1;
  else
    BENCH.c.(key) := 1;
  fi;
end;

# Phase times are exclusive ("self time"): when a wrapped function calls
# another wrapped function, the inner time is booked to the inner phase only,
# so the phases of one run add up to (at most) its total time.
# BENCH_CHILD is a stack with, for every active wrapped call, the time spent
# in wrapped calls below it; BENCH_STACK holds the phase key and start time of
# the same calls (for snapshots of a run that is still going).
BENCH_CHILD := [];
BENCH_STACK := [];

# Snapshots ("@@PARTIAL" lines): while a timed run is going, the phases so far
# (including the self time of the calls still running), counters and solves
# are printed every BENCH_SNAP.every ns, so a run that is killed at the
# timeout still leaves its data behind. run.py keeps the last one.
BENCH_SNAP := rec(on := false, last := 0, start := 0, rep := 0, what := "", every := 2 * 10^9);
BenchSnapshot := function(force)
  local now, ph, i, f, k, running, inner;
  if not BENCH_SNAP.on then return; fi;
  now := BenchNow();
  if not force and now - BENCH_SNAP.last < BENCH_SNAP.every then return; fi;
  BENCH_SNAP.last := now;
  BenchNoteBestElement();
  ph := ShallowCopy(BENCH.t);
  for i in [1..Length(BENCH_STACK)] do
    f := BENCH_STACK[i];
    # self time so far: minus the finished calls below it (BENCH_CHILD) and minus the call below
    # it that is still running (BENCH_STACK[i+1]), which is booked to its own phase
    if i < Length(BENCH_STACK) then
      inner := now - BENCH_STACK[i + 1].start;
    else
      inner := 0;
    fi;
    k := now - f.start - BENCH_CHILD[i] - inner;
    if IsBound(ph.(f.key)) then ph.(f.key) := ph.(f.key) + k; else ph.(f.key) := k; fi;
  od;
  running := List(BENCH_STACK, f -> f.key);
  # self_time: 2 = the running calls' self times exclude the running call below them (before 4 Dec 2026
  # that call was counted again in every phase above it)
  BenchEmit("PARTIAL", rec(self_time := 2, rep := BENCH_SNAP.rep, what := BENCH_SNAP.what, elapsed_ns := now - BENCH_SNAP.start,
    phases := ph, counts := BENCH.c, solves := BENCH.solves, scalars := BENCH.scalars, running := running));
end;

# Run orig(args) with self-time accounting. key is a phase name, a function
# args -> phase name, or fail (then the call is transparent and books nothing).
BenchTimedCall := function(orig, args, key)
  local t, r, ns, child, k;
  if key = fail then
    t := BenchNow();
    r := CallFuncListWrap(orig, args);
    return [r, BenchNow() - t];
  fi;
  if IsFunction(key) then k := key(args); else k := key; fi;
  Add(BENCH_CHILD, 0);
  t := BenchNow();
  Add(BENCH_STACK, rec(key := k, start := t));
  BenchSnapshot(false);   # also on entry: a run stuck in one long call still says which phase it is in
  r := CallFuncListWrap(orig, args);
  ns := BenchNow() - t;
  Remove(BENCH_STACK);
  child := Remove(BENCH_CHILD);
  if Length(BENCH_CHILD) > 0 then
    BENCH_CHILD[Length(BENCH_CHILD)] := BENCH_CHILD[Length(BENCH_CHILD)] + ns;
  fi;
  BenchAddT(k, ns - child);
  BenchSnapshot(false);
  return [r, ns];
end;

# Replace the global function <name> by a wrapper.
# pre(args) runs before the call, post(args, result, inclusive_ns) after it.
# Either may be fail.
BenchWrapGlobal := function(name, key, pre, post)
  local orig, wrapper;
  if not IsBoundGlobal(name) then
    return false;
  fi;
  orig := ValueGlobal(name);
  if not IsFunction(orig) or IsOperation(orig) then
    return false;
  fi;
  wrapper := function(args...)
    local rr, r;
    if pre <> fail then pre(args); fi;
    rr := BenchTimedCall(orig, args, key);
    r := rr[1];
    if Length(r) = 0 then
      if post <> fail then post(args, fail, rr[2]); fi;
      return;
    fi;
    if post <> fail then post(args, r[1], rr[2]); fi;
    return r[1];
  end;
  if IsReadOnlyGlobal(name) then
    MakeReadWriteGlobal(name);
  fi;
  ASS_GVAR(name, wrapper);
  return true;
end;

# Same for a component of a record such as MTX.
BenchWrapComponent := function(r, comp, key)
  local orig;
  orig := r.(comp);
  r.(comp) := function(args...)
    local rr;
    rr := BenchTimedCall(orig, args, key)[1];
    if Length(rr) = 0 then return; fi;
    return rr[1];
  end;
end;

# The branch's MeatAxe fallback (since 408f60b): while it runs, every MTX call is booked as the
# phase "meataxe_fallback" (also the MTX components wrapped for the reference in main.g).
BenchMtxKey := key -> function(args)
  if BENCH_IN_FALLBACK then return "meataxe_fallback"; fi;
  return key;
end;
BenchWrapFallbackMTX := function()
  local orig;
  orig := MTX.BasisModuleHomomorphisms;
  MTX.BasisModuleHomomorphisms := function(args...)
    local r;
    if BENCH_IN_FALLBACK then
      r := BenchTimedCall(orig, args, "meataxe_fallback")[1];
      if Length(r) = 0 then return; fi;
      return r[1];
    fi;
    return CallFuncList(orig, args);
  end;
end;

# ---------------------------------------------------------------------------
# Instrumentation of the new (formspace branch) code
# ---------------------------------------------------------------------------

BenchInstrumentScalars := function()
  BenchWrapGlobal("ClassicalForms_GeneratorsWithBetterScalarsSesquilinear", "scalars",
    function(args)
      if IsOne(args[2]) then
        BENCH.kind := "bilinear";
      else
        BENCH.kind := "hermitian";
      fi;
    end,
    function(args, res, ns)
      local e;
      e := rec(kind := BENCH.kind, ns := ns, ok := res <> false);
      if res <> false then
        e.per_gen := List(res[2], Length);
        e.combos := Product(e.per_gen);
      else
        e.per_gen := [];
        e.combos := 0;
      fi;
      Add(BENCH.scalars, e);
    end);
  BenchWrapGlobal("ClassicalForms_QuadraticForm", "quadratic", fail, fail);
  BenchWrapGlobal("ClassicalForms_QuadraticForm2", "quadratic", fail, fail);
end;

BenchInstrumentBranch := function()
  local start_mp;
  BenchInstrumentScalars();
  BenchWrapFallbackMTX();

  BenchWrapGlobal("FORMS_BuildCentRecord", "cent_record",
    function(args)
      BENCH.cur := rec(kind := BENCH.kind, n := NrRows(args[1][1]), d := Length(args[1]),
                       find_cyclic_ns := 0, candidates := 0, vectors := 0, conditions := 0,
                       kernel := [], verify := [], cond_ns := 0, nullspace_ns := 0,
                       verify_ns := 0, path := "general", cand_degs := []);
      BENCH.cur_cr := fail;
      Add(BENCH.solves, BENCH.cur);
    end,
    function(args, cr, ns)
      local s;
      s := BENCH.cur;
      s.cent_record_ns := ns;
      s.gcd_exit := cr.exit_early;
      if IsBound(cr.frob_g) then
        s.g_blocks := Length(cr.frob_g[3]);
        s.h_blocks := Length(cr.frob_h[3]);
        s.g_mindeg := Degree(cr.frob_g[1][1]);
        s.g_sizes := BenchBlockSizes(cr.frob_g);
        s.h_sizes := BenchBlockSizes(cr.frob_h);
        Unbind(s.best_g_blocks); Unbind(s.best_h_blocks);   # the final element is known now
        s.cyclic := s.g_blocks = 1 and s.h_blocks = 1;
      else
        s.g_blocks := 0; s.h_blocks := 0; s.g_mindeg := 0; s.cyclic := false;
      fi;
      if cr.d = 1 then
        s.path := "single generator";
      fi;
      # since 408f60b: no good element found -> the solve is handed to MTX.BasisModuleHomomorphisms
      # (the blocks above are then those of the best element tried, not of a used one)
      s.meataxe_fallback := IsBound(cr.use_meataxe) and cr.use_meataxe = true;
      if s.meataxe_fallback then
        s.path := "meataxe fallback";
      fi;
      BenchSnapshot(true);   # the chosen element (blocks) is known now: worth keeping at once
    end);

  BenchWrapGlobal("FORMS_FindCyclicElement", "find_cyclic",
    function(args)
      BENCH.cur_cr := args[1];
      BENCH.in_search := true;
      start_mp := 0;
      if IsBound(BENCH.c.minpoly) then start_mp := BENCH.c.minpoly; fi;
    end,
    function(args, res, ns)
      local now;
      now := 0;
      if IsBound(BENCH.c.minpoly) then now := BENCH.c.minpoly; fi;
      BENCH.in_search := false;
      BENCH.cur.find_cyclic_ns := BENCH.cur.find_cyclic_ns + ns;
      BENCH.cur.candidates := now - start_mp;
    end);

  # the degree of every candidate's minimal polynomial (n = cyclic), in the order they were tried
  BenchWrapGlobal("FORMS_MinimalPolynomial", "minpoly",
    function(args) BenchInc("minpoly"); end,
    function(args, res, ns)
      if BENCH.in_search and BENCH.cur <> fail then
        Add(BENCH.cur.cand_degs, Degree(res[1][1]));
        if not IsBound(BENCH.cur.cand_n) then BENCH.cur.cand_n := NrRows(args[1]); fi;
      fi;
    end);

  BenchWrapGlobal("FORMS_ComputeCentralizingSpaceOp", "space",
    function(args)
      BENCH_IN_FALLBACK := IsBound(args[1].use_meataxe) and args[1].use_meataxe = true;
    end,
    function(args, res, ns)
      BENCH_IN_FALLBACK := false;
      BENCH.cur.space_ns := ns;
      BENCH.cur.dim := Length(res);
    end);

  BenchWrapGlobal("FORMS_ComputeCentralizingSpace", fail,
    function(args) BENCH.in_space := true; end,
    function(args, res, ns) BENCH.in_space := false; end);

  BenchWrapGlobal("FORMS_CentralizerCyclicCase", fail,
    function(args) BENCH.in_space := true; end,
    function(args, res, ns) BENCH.in_space := false; end);

  BenchWrapGlobal("FORMS_ComputeVecEvaluationsForCent", "cond_matrix",
    function(args) BENCH.cur.vectors := BENCH.cur.vectors + 1; end,
    function(args, res, ns) BENCH.cur.cond_ns := BENCH.cur.cond_ns + ns; end);

  BenchWrapGlobal("FORMS_ComputeConditionMatrixForCent", "cond_matrix",
    function(args) BENCH.cur.conditions := BENCH.cur.conditions + 1; end,
    function(args, res, ns) BENCH.cur.cond_ns := BENCH.cur.cond_ns + ns; end);

  BenchWrapGlobal("FORMS_NullspaceMat",
    function(args)
      if BENCH.in_space then return "nullspace"; fi;
      return "nullspace_other";
    end,
    fail,
    function(args, res, ns)
      if BENCH.in_space and BENCH.cur <> fail then
        Add(BENCH.cur.kernel, NrRows(res));
        BENCH.cur.nullspace_ns := BENCH.cur.nullspace_ns + ns;
      fi;
    end);

  BenchWrapGlobal("FORMS_ReturnCent", "build_verify", fail,
    function(args, res, ns)
      local v;
      if res = false then
        v := "rejected";
      elif args[2] then
        v := "verified";
      else
        v := "built";
      fi;
      Add(BENCH.cur.verify, v);
      BENCH.cur.verify_ns := BENCH.cur.verify_ns + ns;
    end);

  BenchWrapGlobal("FORMS_FilterBilinearForms", "filter_bilinear", fail, fail);
  BenchWrapGlobal("FORMS_FilterUnitaryForms", "filter_unitary", fail, fail);
end;

# ---------------------------------------------------------------------------
# Instrumentation of the master (MeatAxe based) code
# ---------------------------------------------------------------------------

BenchInstrumentMaster := function()
  BenchInstrumentScalars();
  BenchWrapGlobal("ClassicalForms_InvariantForms", "invariant_forms", fail, fail);
  BenchWrapComponent(MTX, "IsIrreducible", "mtx_irreducible");
  BenchWrapComponent(MTX, "IsAbsolutelyIrreducible", "mtx_abs_irreducible");
  BenchWrapComponent(MTX, "Homomorphisms", "mtx_homomorphisms");
end;

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------

BenchSeed := function(s)
  Reset(GlobalMersenneTwister, s);
  Reset(GlobalRandomSource, s);
end;

BenchImm := function(F, m)
  return ImmutableMatrix(F, m);
end;

BenchConjugate := function(gens, F)
  local n, P, Pi;
  n := NrRows(gens[1]);
  P := RandomInvertibleMat(n, F);
  Pi := P^-1;
  return List(gens, g -> BenchImm(F, Pi * g * P));
end;

BenchSquareRoot := function(q)
  local r;
  r := RootInt(q, 2);
  if r^2 = q then return r; fi;
  return fail;
end;

BenchIdentity := function(n, F)
  return BenchImm(F, IdentityMat(n, F));
end;

BenchDirectSumGens := function(gens1, gens2, F)
  local I1, I2;
  I1 := IdentityMat(NrRows(gens1[1]), F);
  I2 := IdentityMat(NrRows(gens2[1]), F);
  return Concatenation(List(gens1, g -> BenchImm(F, DirectSumMat(g, I2))),
                       List(gens2, h -> BenchImm(F, DirectSumMat(I1, h))));
end;

# Groups for PreservedForms. Each entry: name -> function(n, q) returning
# rec(gens, F, n) or fail if the parameters do not fit.
BenchGroupFamilies := rec();

BenchGroupFamilies.("Sp") := function(n, q)
  if n mod 2 <> 0 then return fail; fi;
  return GeneratorsOfGroup(Sp(n, q));
end;

BenchGroupFamilies.("SO+") := function(n, q)
  if n mod 2 <> 0 then return fail; fi;
  return GeneratorsOfGroup(SO(1, n, q));
end;

BenchGroupFamilies.("SO-") := function(n, q)
  if n mod 2 <> 0 then return fail; fi;
  return GeneratorsOfGroup(SO(-1, n, q));
end;

BenchGroupFamilies.("SO odd") := function(n, q)
  if n mod 2 = 0 then n := n + 1; fi;
  if q mod 2 = 0 then return fail; fi;
  return GeneratorsOfGroup(SO(n, q));
end;

BenchGroupFamilies.("SU") := function(n, q)
  local r;
  r := BenchSquareRoot(q);
  if r = fail then return fail; fi;
  return GeneratorsOfGroup(SU(n, r));
end;

# conformal symplectic: Sp plus a similitude diag(z*I, I) that scales the form by z
BenchGroupFamilies.("CSp") := function(n, q)
  local F, z, m, D;
  if n mod 2 <> 0 or q = 2 then return fail; fi;
  F := GF(q);
  z := PrimitiveRoot(F);
  m := n / 2;
  D := DiagonalMat(Concatenation(ListWithIdenticalEntries(m, z), ListWithIdenticalEntries(m, One(F))));
  return Concatenation(GeneratorsOfGroup(Sp(n, q)), [D]);
end;

BenchGroupFamilies.("SL") := function(n, q)
  return GeneratorsOfGroup(SL(n, q));
end;

BenchGroupFamilies.("Sp+Sp") := function(n, q)
  local m;
  if n mod 4 <> 0 then return fail; fi;
  m := n / 2;
  return BenchDirectSumGens(GeneratorsOfGroup(Sp(m, q)), GeneratorsOfGroup(Sp(m, q)), GF(q));
end;

BenchGroupFamilies.("Sp2xSp") := function(n, q)
  local m, F, I2, Im;
  if n mod 4 <> 0 then return fail; fi;
  m := n / 2;
  F := GF(q);
  I2 := IdentityMat(2, F);
  Im := IdentityMat(m, F);
  return Concatenation(List(GeneratorsOfGroup(Sp(2, q)), g -> KroneckerProduct(g, Im)),
                       List(GeneratorsOfGroup(Sp(m, q)), h -> KroneckerProduct(I2, h)));
end;

BenchPreservedCase := function(fam, n, q, seed)
  local gens, F;
  F := GF(q);
  BenchSeed(seed);
  gens := BenchGroupFamilies.(fam)(n, q);
  if gens = fail then return fail; fi;
  gens := List(gens, g -> BenchImm(F, g));
  # random basis change, so the forms are not in standard shape
  gens := BenchConjugate(gens, F);
  return rec(gens := gens, F := F, n := NrRows(gens[1]), q := q);
end;

# The fixed groups from tst/interesting_groups.g
BenchNamedGroups := ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9",
                     "G83_1", "G83_2", "GP22", "Gtriv"];

BenchNamedCase := function(name)
  local G, F;
  G := ValueGlobal(name);
  F := DefaultFieldOfMatrixGroup(G);
  return rec(gens := List(GeneratorsOfGroup(G), g -> BenchImm(F, g)), F := F,
             n := NrRows(GeneratorsOfGroup(G)[1]), q := Size(F));
end;

# Inputs for MatrixIntertwiners. Each: function(n, q, F) -> [As, Bs, n] or fail
BenchRandMat := function(n, F)
  return BenchImm(F, RandomInvertibleMat(n, F));
end;

BenchBlock := function(a, x, b, F)
  local m, k, M;
  m := NrRows(a); k := NrRows(b);
  M := NullMat(m + k, m + k, F);
  M{[1..m]}{[1..m]} := List(a, List);
  M{[1..m]}{[m+1..m+k]} := List(x, List);
  M{[m+1..m+k]}{[m+1..m+k]} := List(b, List);
  return BenchImm(F, M);
end;

BenchRegularElAb := function(n, F)
  local k, gens, i;
  k := Log(n, 2);
  if 2^k <> n then return fail; fi;
  gens := [];
  for i in [1..k] do
    Add(gens, PermList(List([0..n-1], function(x)
      if QuoInt(x, 2^(i-1)) mod 2 = 0 then return x + 2^(i-1) + 1; fi;
      return x - 2^(i-1) + 1;
    end)));
  od;
  return List(gens, g -> BenchImm(F, PermutationMat(g, n, F)));
end;

BenchIntertwinerCases := rec();

BenchIntertwinerCases.("random") := function(n, q, F)
  local As;
  As := List([1..2], i -> BenchRandMat(n, F));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("random k=5") := function(n, q, F)
  local As;
  As := List([1..5], i -> BenchRandMat(n, F));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("single") := function(n, q, F)
  local As;
  As := [BenchRandMat(n, F)];
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("non-isomorphic") := function(n, q, F)
  return [List([1..2], i -> BenchRandMat(n, F)), List([1..2], i -> BenchRandMat(n, F))];
end;

BenchIntertwinerCases.("S+T") := function(n, q, F)
  local m, As;
  m := QuoInt(n, 2);
  As := List([1..2], i -> BenchImm(F, DirectSumMat(BenchRandMat(m, F), BenchRandMat(n - m, F))));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("non-split") := function(n, q, F)
  local m, As;
  m := QuoInt(n, 2);
  As := List([1..2], i -> BenchBlock(BenchRandMat(m, F), RandomMat(m, n - m, F), BenchRandMat(n - m, F), F));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("S+S") := function(n, q, F)
  local m, As;
  if n mod 2 <> 0 then return fail; fi;
  m := n / 2;
  As := List([1..2], function(i) local a; a := BenchRandMat(m, F); return BenchImm(F, DirectSumMat(a, a)); end);
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("S^4") := function(n, q, F)
  local m, As;
  if n mod 4 <> 0 then return fail; fi;
  m := n / 4;
  As := List([1..2], function(i) local a; a := BenchRandMat(m, F);
    return BenchImm(F, DirectSumMat(a, a, a, a)); end);
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("regular C2^k") := function(n, q, F)
  local As;
  As := BenchRegularElAb(n, F);
  if As = fail then return fail; fi;
  As := BenchConjugate(As, F);
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("perm S_n") := function(n, q, F)
  local As;
  As := List([(1,2), PermList(Concatenation([2..n], [1]))], g -> BenchImm(F, PermutationMat(g, n, F)));
  As := BenchConjugate(As, F);
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("dihedral") := function(n, q, F)
  local As;
  As := List([PermList(Concatenation([2..n], [1])), PermList(Reversed([1..n]))],
             g -> BenchImm(F, PermutationMat(g, n, F)));
  As := BenchConjugate(As, F);
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("non-abs. irred.") := function(n, q, F)
  local m, E, B, As;
  if n mod 2 <> 0 or q^2 > 2^16 then return fail; fi;
  m := n / 2;
  E := GF(q^2);
  B := Basis(AsVectorSpace(F, E));
  As := List([1..2], i -> BenchImm(F, BlownUpMat(B, RandomInvertibleMat(m, E))));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("tensor 2 x m") := function(n, q, F)
  local m, I2, Im, As;
  if n mod 2 <> 0 then return fail; fi;
  m := n / 2;
  I2 := IdentityMat(2, F);
  Im := IdentityMat(m, F);
  As := Concatenation(List([1..2], i -> BenchImm(F, KroneckerProduct(RandomInvertibleMat(2, F), Im))),
                      List([1..2], i -> BenchImm(F, KroneckerProduct(I2, RandomInvertibleMat(m, F)))));
  return [As, BenchConjugate(As, F)];
end;

BenchIntertwinerCases.("Sp dual") := function(n, q, F)
  local As;
  if n mod 2 <> 0 then return fail; fi;
  As := BenchConjugate(List(GeneratorsOfGroup(Sp(n, q)), g -> BenchImm(F, g)), F);
  return [As, List(As, a -> BenchImm(F, TransposedMat(a^-1)))];
end;

BenchIntertwinerCases.("SL dual") := function(n, q, F)
  local As;
  As := BenchConjugate(List(GeneratorsOfGroup(SL(n, q)), g -> BenchImm(F, g)), F);
  return [As, List(As, a -> BenchImm(F, TransposedMat(a^-1)))];
end;

BenchIntertwinerInput := function(case, n, q, seed)
  local F, r;
  F := GF(q);
  BenchSeed(seed);
  r := BenchIntertwinerCases.(case)(n, q, F);
  if r = fail then return fail; fi;
  return rec(As := r[1], Bs := r[2], F := F, n := NrRows(r[1][1]), q := q);
end;

# ---------------------------------------------------------------------------
# Statistics helpers
# ---------------------------------------------------------------------------

BenchMedian := function(l)
  local s;
  s := SortedList(l);
  return s[QuoInt(Length(s) + 1, 2)];
end;

# position (in l) of the median element
BenchMedianIndex := function(l)
  return Position(l, BenchMedian(l));
end;
