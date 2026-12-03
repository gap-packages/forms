// Benchmark dashboard for the forms package. Reads window.BENCH_DATA (data.js).
"use strict";

(() => {
  const DATA = window.BENCH_DATA || { meta: {}, results: [] };
  const META = DATA.meta || {};
  const css = Charts.cssVar;
  const $ = (id) => (typeof id === "string" ? document.getElementById(id) : id);   // also accepts a node

  // ------------------------------------------------------------------ texts
  const INT_INFO = {
    "random": { tags: ["irreducible", "easy"], text: "Two random invertible matrices against a random conjugate. Irreducible, intertwiners form a 1-dimensional space. The favourable case: a random product is cyclic with high probability, and one or two conditions already leave a 1-dimensional kernel." },
    "random k=5": { tags: ["irreducible", "5 generators"], text: "As above with five generators. More generators give more conditions per random vector, so the kernel shrinks faster, but each condition costs a matrix evaluation." },
    "single": { tags: ["one generator"], text: "A single matrix against a conjugate. The code uses its one-generator formula (no random vectors): the answer is read off the Frobenius normal form. The intertwiner space has dimension at least n." },
    "non-isomorphic": { tags: ["Hom = 0"], text: "Two unrelated random modules: no intertwiners. Often the gcd test on the minimal polynomials of corresponding elements proves this right away. Otherwise the first condition already has a trivial kernel." },
    "S+T": { tags: ["reducible", "Hom dim 2"], text: "Direct sum of two non-isomorphic irreducibles of dimension n/2. Reducible, but cyclic elements still exist, because the two blocks have different characteristic polynomials." },
    "non-split": { tags: ["reducible", "Hom dim 1"], text: "Block upper triangular matrices: a non-split extension of two irreducibles. Reducible but indecomposable. The MeatAxe has to work through the composition series; the cyclic element approach does not care." },
    "S+S": { tags: ["no cyclic element", "Hom dim 4"], text: "S ⊕ S with the same irreducible S. Every group element is diag(x, x), so its minimal polynomial has degree at most n/2: no element is cyclic, and the best one has 2 Frobenius blocks. The endomorphism ring is M₂(F)." },
    "S^4": { tags: ["no cyclic element", "Hom dim 16"], text: "Four copies of the same irreducible of dimension n/4. Every element has at least 4 Frobenius blocks, so the linear systems are 4 times wider." },
    "regular C2^k": { tags: ["worst case", "~n/2 blocks"], text: "The regular representation of the elementary abelian group of order n = 2^k. Every element squares to 1, so its minimal polynomial has degree at most 2 and the best element has about n/2 Frobenius blocks. The linear system then has about n²/2 unknowns, the worst case for the method. The group algebra does contain cyclic elements, but the search only multiplies group elements. Hom has dimension n." },
    "perm S_n": { tags: ["reducible", "Hom dim 2"], text: "The natural permutation module of S_n (a transposition and an n-cycle). Reducible because it fixes the all-ones vector. The n-cycle is cyclic, so this is easy for the new code." },
    "dihedral": { tags: ["many summands", "Hom dim ≈ n/2"], text: "Permutation module of the dihedral group of order 2n. It splits into many small summands, so the intertwiner space is large (about n/2), but the rotation is a cyclic element." },
    "non-abs. irred.": { tags: ["irreducible", "not abs. irreducible"], text: "Random matrices over GF(q²) of size n/2, written over GF(q). Irreducible but not absolutely irreducible: the endomorphism ring is GF(q²), so Hom has dimension 2. The MeatAxe has to handle the splitting field separately." },
    "tensor 2 x m": { tags: ["irreducible", "tensor product"], text: "Generators A⊗I and I⊗B on a 2·(n/2)-dimensional tensor product. Absolutely irreducible but tensor-decomposable. Elements a⊗b are cyclic less often than random matrices." },
    "Sp dual": { tags: ["forms use case", "Hom dim 1"], text: "Generators of Sp(n, q) (in a random basis) against their inverse transposes. This is the system PreservedForms solves: the single intertwiner is the symplectic form." },
    "SL dual": { tags: ["forms use case", "Hom = 0"], text: "SL(n, q) against its dual: no invariant bilinear form exists. The gcd test or the first condition ends the computation." },
  };
  const PRES_INFO = {
    "Sp": { tags: ["symplectic"], text: "Symplectic group Sp(n, q). Preserves one alternating form." },
    "SO+": { tags: ["quadratic", "even n"], text: "Orthogonal group SO⁺(n, q) of plus type. Preserves a quadratic form. In characteristic 2 the quadratic form has to be recovered from the bilinear form." },
    "SO-": { tags: ["quadratic", "even n"], text: "Orthogonal group SO⁻(n, q) of minus type. Preserves a quadratic form." },
    "SO odd": { tags: ["quadratic", "odd q"], text: "Orthogonal group SO(n+1, q) in odd dimension (the row label shows the real n). Only odd q." },
    "SU": { tags: ["hermitian", "q square"], text: "Special unitary group SU(n, √q) over GF(q). Preserves a hermitian form; the bilinear search finds nothing. Only square q." },
    "CSp": { tags: ["scalars ≠ 1"], text: "Sp(n, q) plus the similitude diag(z, …, z, 1, …, 1) with z primitive. The symplectic form is preserved only up to the scalar z, so the scalar step matters." },
    "SL": { tags: ["no form"], text: "SL(n, q) preserves no form. Both versions have to prove that nothing exists." },
    "Sp+Sp": { tags: ["reducible", "2 forms"], text: "Sp(n/2, q) ⊕ Sp(n/2, q), acting on two halves independently. Reducible, with a 2-dimensional space of invariant alternating forms. Master needs an irreducible group and returns nothing here, so its time is not comparable." },
    "Sp2xSp": { tags: ["tensor product", "quadratic"], text: "Sp(2, q) ⊗ Sp(n/2, q). The tensor product of two alternating forms is symmetric, so the group preserves a quadratic form. Tensor-decomposable elements make cyclic elements rarer." },
  };
  const NAMED_INFO = {
    G1: "Subgroup of Sp(10, 5⁴), reducible (2-dimensional form space).",
    G2: "Reducible subgroup of U(4, 5⁴) with a 2-dimensional form space.",
    G3: "Reducible subgroup of Ω(7, 5²) that preserves unitary and bilinear forms.",
    G4: "Subgroup of O⁺(14, 7), irreducible but not absolutely irreducible. Hard to find a cyclic element.",
    G5: "Subgroup of O⁻(14, 11²), irreducible but not absolutely irreducible. Hard to find a cyclic element.",
    G6: "Reducible subgroup of U(10, 2⁸) that can land in the scalar case cA = A* for hermitian forms.",
    G7: "Reducible subgroup of U(10, 2⁸) with several unitary forms.",
    G8: "Like G7: several unitary forms.",
    G9: "Sp(2, 4) ⊕ SO(1, 2, 4), conjugated. In characteristic 2 the quadratic form must be a linear combination of the bilinear forms found, so it depends on the random choices whether it is found.",
    G83_1: "Group from issue #83.",
    G83_2: "Group from issue #83.",
    GP22: "Group from issue #22.",
    Gtriv: "Trivial group over GF(5⁴), n = 10: every form is preserved.",
  };

  // ------------------------------------------------------------------ helpers
  const median = (a) => { const s = [...a].sort((x, y) => x - y); return s[(s.length - 1) >> 1]; };
  const geomean = (a) => a.length ? Math.exp(a.reduce((s, v) => s + Math.log(v), 0) / a.length) : null;
  const sum = (a) => a.reduce((s, v) => s + v, 0);
  const uniq = (a) => [...new Set(a)];
  const byNum = (a, b) => a - b;
  function fmtMs(ms) {
    if (ms == null || !isFinite(ms)) return "–";
    if (ms < 1) return ms.toFixed(2) + " ms";
    if (ms < 10) return ms.toFixed(1) + " ms";
    if (ms < 1000) return Math.round(ms) + " ms";
    if (ms < 60000) return (ms / 1000).toFixed(ms < 10000 ? 2 : 1) + " s";
    return (ms / 60000).toFixed(1) + " min";
  }
  function fmtRatio(r) {
    if (r == null || !isFinite(r)) return "–";
    if (r >= 100) return Math.round(r) + "×";
    if (r >= 10) return r.toFixed(1) + "×";
    return r.toFixed(2) + "×";
  }
  const el = (tag, attrs, children) => {
    const e = document.createElement(tag);
    for (const k in attrs || {}) {
      if (k === "class") e.className = attrs[k];
      else if (k === "text") e.textContent = attrs[k];
      else if (k.startsWith("on")) e.addEventListener(k.slice(2), attrs[k]);
      else e.setAttribute(k, attrs[k]);
    }
    for (const c of [].concat(children || [])) if (c != null) e.appendChild(typeof c === "string" ? document.createTextNode(c) : c);
    return e;
  };
  const msOf = (r) => (r && r.totals_ns && r.totals_ns.length ? median(r.totals_ns) / 1e6 : null);
  const qLabel = (q) => String(q);

  function luminance(hex) {
    const m = hex.replace("#", "").match(/.{2}/g);
    if (!m) return 1;
    const [r, g, b] = m.map((h) => { const c = parseInt(h, 16) / 255; return c <= 0.03928 ? c / 12.92 : Math.pow((c + 0.04045) / 1.055, 2.4); });
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
  }
  const inkOn = (hex) => (luminance(hex) > 0.3 ? "#191919" : "#ffffff");

  function divColor(ratio) {
    if (ratio == null || !isFinite(ratio)) return css("--surface-2");
    const r = ratio >= 1 ? ratio : 1 / ratio;
    const side = ratio >= 1 ? "b" : "r";
    const steps = [1.15, 1.5, 2, 4, 8, 16];
    let k = 0;
    for (let i = 0; i < steps.length; i++) if (r >= steps[i]) k = i + 1;
    if (k === 0) return css("--mid");
    return css(`--div-${side}${k}`);
  }
  function divLegend(container, goodText, badText) {
    Charts.clear(container);
    const row = el("div", { class: "legend" });
    const items = [["1/16", "--div-r6"], ["1/4", "--div-r4"], ["1/2", "--div-r3"], ["≈1", "--mid"], ["2", "--div-b3"], ["4", "--div-b4"], ["16", "--div-b6"]];
    row.appendChild(el("span", { class: "key", text: badText }));
    for (const [lab, v] of items) {
      const i = el("i", { class: "swatch" }); i.style.background = css(v);
      row.appendChild(el("span", { class: "key" }, [i, lab + "×"]));
    }
    row.appendChild(el("span", { class: "key", text: goodText }));
    const h = el("i", { class: "swatch" }); h.style.background = `repeating-linear-gradient(45deg, ${css("--hatch")} 0 2px, ${css("--surface-2")} 2px 5px)`;
    row.appendChild(el("span", { class: "key" }, [h, "timeout / error"]));
    container.appendChild(row);
  }
  function seqColor(v, lo, hi) {
    if (v == null) return css("--surface-2");
    const t = hi > lo ? (Math.log10(v) - Math.log10(lo)) / (Math.log10(hi) - Math.log10(lo)) : 0.5;
    const k = Math.max(1, Math.min(7, 1 + Math.round(t * 6)));
    return css(`--seq-${k}`);
  }

  // ------------------------------------------------------------------ phases
  const g0 = (p, k) => (p && p[k]) || 0;
  // One colour per tracked step, the same in every chart. Steps measured by the same function in several
  // methods share a colour (scalars, quadratic form, other). The 8 categorical hues are used by the new code;
  // everything the MeatAxe does is a shade of red, which no step of the new code uses.
  const PH = {
    scalars: { label: "scalars", color: "--series-1", f: (p) => g0(p, "scalars") , help: "ClassicalForms_GeneratorsWithBetterScalarsSesquilinear: which scalars λ (g·F·gᵀ = λ·F) are possible per generator, from the characteristic polynomials. Same function in both versions." },
    cyclic: { label: "find cyclic element", color: "--series-2", f: (p) => g0(p, "find_cyclic") + g0(p, "minpoly") , help: "FORMS_FindCyclicElement: search for an element g with one Frobenius block, including the minimal polynomials of all candidates." },
    setup: { label: "Frobenius setup", color: "--series-3", f: (p) => g0(p, "cent_record") , help: "Rest of FORMS_BuildCentRecord: Frobenius normal forms of g and h and their transformation matrices." },
    cond: { label: "condition matrices", color: "--series-4", f: (p) => g0(p, "cond_matrix") + g0(p, "space") , help: "Building the condition matrices (FORMS_ComputeVecEvaluationsForCent, FORMS_ComputeConditionMatrixForCent) and the rest of the solver loop." },
    nullspace: { label: "nullspaces", color: "--series-5", f: (p) => g0(p, "nullspace") , help: "FORMS_NullspaceMat inside the solver: solving the conditions collected so far." },
    verify: { label: "build & verify", color: "--series-6", f: (p) => g0(p, "build_verify") , help: "FORMS_ReturnCent: building the intertwiners from the kernel, and checking a candidate after an early exit." },
    filter: { label: "filter & quadratic form", color: "--series-7", f: (p) => g0(p, "filter_bilinear") + g0(p, "filter_unitary") + g0(p, "quadratic") + g0(p, "nullspace_other") , help: "FORMS_FilterBilinearForms / FORMS_FilterUnitaryForms (keeping only symmetric / alternating / hermitian forms) and the quadratic form in characteristic 2." },
    m_irr: { label: "MeatAxe irreducibility tests", color: "--ph-mtx-irr", f: (p) => g0(p, "mtx_irreducible") + g0(p, "mtx_abs_irreducible") , help: "MTX.IsIrreducible and MTX.IsAbsolutelyIrreducible." },
    m_hom: { label: "MeatAxe homomorphisms", color: "--ph-mtx-hom", f: (p) => g0(p, "mtx_homomorphisms") , help: "MTX.Homomorphisms; for MatrixIntertwiners inputs: everything in BasisModuleHomomorphisms except the irreducibility tests." },
    m_inv: { label: "form extraction (master)", color: "--ph-extract", f: (p) => g0(p, "invariant_forms") , help: "The rest of ClassicalForms_InvariantForms on master: turning module homomorphisms into forms." },
    mtx_total: { label: "MeatAxe (not split in this run)", color: "--other", f: () => 0 , help: "This run did not time the MeatAxe steps separately; the bar is the whole MeatAxe call." },
    m_quad: { label: "quadratic form", color: "--series-7", f: (p) => g0(p, "quadratic") , help: "ClassicalForms_QuadraticForm(2): the quadratic form in characteristic 2 (same function as in the new code's filter step)." },
    other: { label: "other", color: "--other", f: () => 0 , help: "Time not inside any measured step: group set-up, building form objects, overhead." },
  };
  const BRANCH_PH = ["scalars", "cyclic", "setup", "cond", "nullspace", "verify", "filter", "other"];
  const MASTER_PH = ["scalars", "m_irr", "m_hom", "m_inv", "m_quad", "other"];
  const INT_PH = ["cyclic", "setup", "cond", "nullspace", "verify", "other"];
  let OLD_PH = MASTER_PH;     // phases of the old version: master's, or the new code's when comparing two new-code versions
  const MTX_PH = ["m_irr", "m_hom", "mtx_total"];
  // MeatAxe side of a MatrixIntertwiners input, in ms: irreducibility tests, and the rest of
  // BasisModuleHomomorphisms as "homomorphisms". Runs made before this split have only the total.
  function mtxPhaseMs(r, totalMs) {
    if (!totalMs) return null;
    if (!r.mtx_run) return { m_irr: 0, m_hom: 0, mtx_total: totalMs };
    const irr = PH.m_irr.f(r.mtx_run.phases) / 1e6;
    const all = r.mtx_run.total_ns / 1e6;
    return { m_irr: irr, m_hom: Math.max(0, all - irr), mtx_total: 0 };
  }
  // phase values in ms for a run; "other" = rest of the total
  function phaseMs(run, keys) {
    const out = {};
    let acc = 0;
    for (const k of keys) {
      if (k === "other") continue;
      out[k] = PH[k].f(run.phases) / 1e6;
      acc += out[k];
    }
    out.other = Math.max(0, run.total_ns / 1e6 - acc);
    return out;
  }
  const segs = (keys) => keys.map((k) => ({ key: k, label: PH[k].label, color: css(PH[k].color), help: PH[k].help }));

  function exitReason(s) {
    if (s.gcd_exit) return "gcd test: none exist";
    if (s.path === "single generator") return "one-generator formula";
    const k = s.kernel || [];
    const last = k.length ? k[k.length - 1] : null;
    if (last === 0) return "kernel became 0";
    if (last === 1) return "kernel dimension 1";
    if ((s.verify || []).includes("verified")) return "early exit, verified";
    return "all n vectors used";
  }
  const EXIT_ORDER = ["gcd test: none exist", "kernel became 0", "kernel dimension 1", "early exit, verified", "all n vectors used", "one-generator formula"];
  const EXIT_COLORS = ["--series-1", "--series-3", "--series-2", "--series-4", "--series-8", "--series-7"];

  // ------------------------------------------------------------------ data model
  // ------------------------------------------------------------------ timeouts
  // which code was running when a case ran out of time (written by gap/main.g, read by run.py)
  const toCode = (r) => (r && r.timeout_in ? r.timeout_in.code : null);
  function toText(r) {
    if (!r) return "–";
    if (r.error) return "error: " + String(r.error).split("\n").slice(-2).join(" ");
    if (r.not_run) return "not run (a smaller n already timed out)";
    if (!r.timeout) return "";
    const lim = r.timeout_s ? ` (> ${r.timeout_s} s)` : "";
    const t = r.timeout_in;
    if (!t) return "timeout" + lim;
    const what = t.code === "PreservedForms" ? "" : ` in ${t.code}`;
    return `timeout${what}, repetition ${t.rep}${lim}`;
  }

  // ------------------------------------------------------------------ versions
  // data.js holds the full records of every benchmarked version of the code. The dashboard compares
  // two of them: NEW (stored under role "branch" below) against OLD (role "master" below).
  // MatrixIntertwiners results come from NEW and are compared with the MeatAxe.
  const VERSIONS = DATA.versions || null;
  let OLDV = null, NEWV = null;
  let NEWN = "new code", OLDN = "master", OLD_IS_MASTER = true;
  // every benchmark run is its own entry (runs are never merged); a run can be marked deprecated
  // (./run.py --deprecate): it stays selectable but is never picked by default
  const runOf = (v) => v.run || v.runs[v.runs.length - 1] || "";
  const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
  const runLabel = (st) => {   // "20261203-222134" -> "3 Dec 2026 22:21"
    const m = /^(\d{4})(\d{2})(\d{2})-(\d{2})(\d{2})/.exec(st || "");
    return m ? `${+m[3]} ${MONTHS[+m[2] - 1]} ${m[1]} ${m[4]}:${m[5]}` : st || "?";
  };
  const vLabel = (v) => (v ? `${v.name} · ${v.commit.slice(0, 7)}${v.dirty ? "+dirty" : ""} · run ${runLabel(runOf(v))}${v.deprecated ? " (deprecated)" : ""}` : "–");
  const lastRun = runOf;
  function pickVersions() {
    if (!VERSIONS || !VERSIONS.length) return;
    const byId = (id) => VERSIONS.find((v) => v.id === id);
    let saved = {};
    try { saved = JSON.parse(localStorage.getItem("forms-bench-versions") || "{}"); } catch (e) { saved = {}; }
    // default: the newest run of the new code against master measured in the same run
    // (else the newest master run); deprecated runs only when there is nothing else
    const live = VERSIONS.filter((v) => !v.deprecated);
    const newest = (role, pool) => pool.filter((v) => v.role === role).sort((a, b) => runOf(a).localeCompare(runOf(b))).pop();
    NEWV = byId(saved.n) || newest("branch", live) || newest("branch", VERSIONS) || VERSIONS[VERSIONS.length - 1];
    OLDV = byId(saved.o) || live.find((v) => v.role === "master" && runOf(v) === runOf(NEWV))
      || newest("master", live) || newest("master", VERSIONS) || VERSIONS.find((v) => v !== NEWV) || null;
    if (OLDV === NEWV) OLDV = VERSIONS.find((v) => v !== NEWV) || null;
    setNames();
  }
  function setNames() {
    if (!NEWV) return;
    const same = OLDV && OLDV.name === NEWV.name;
    NEWN = same ? vLabel(NEWV) : NEWV.name;
    OLDN = OLDV ? (same ? vLabel(OLDV) : OLDV.name) : "–";
    OLD_IS_MASTER = !OLDV || OLDV.role === "master";
    OLD_PH = OLD_IS_MASTER ? MASTER_PH : BRANCH_PH;
  }
  function recordsOfSelection() {
    const all = DATA.results || [];
    if (!VERSIONS) return all;
    const out = [];
    for (const r of all) {
      if (NEWV && r.vid === NEWV.id) out.push(Object.assign({}, r, { version: "branch" }));
      else if (OLDV && r.vid === OLDV.id && r.mode === "preserved") out.push(Object.assign({}, r, { version: "master" }));
    }
    return out;
  }
  let RES = [], PAIRS = [], FAMS = [], NAMED = [], GRID = [], INTS = [], CASES = [], DROPPED = 0;
  function buildModel() {
    RES = recordsOfSelection();
    const presRaw = RES.filter((r) => r.mode === "preserved");
    const intRaw = RES.filter((r) => r.mode === "intertwiners");
    const pairs = {};
    for (const r of presRaw) {
      const key = r.family + "|" + r.param_n + "|" + r.param_q;
      if (!pairs[key]) pairs[key] = { key, fam: r.family, pn: r.param_n, pq: r.param_q };
      pairs[key][r.version] = r;
    }
    PAIRS = Object.values(pairs).map((p) => {
      const b = p.branch, m = p.master;
      p.n = (b && b.n) || (m && m.n) || p.pn;
      p.q = (b && b.q) || (m && m.q) || p.pq;
      p.bms = msOf(b); p.mms = msOf(m);
      p.btimeout = !!(b && (b.timeout || b.error)); p.mtimeout = !!(m && (m.timeout || m.error));
      p.speedup = p.bms && p.mms ? p.mms / p.bms : null;
      p.bforms = b && b.nforms != null ? b.nforms : null;
      p.mforms = m && m.nforms != null ? m.nforms : null;
      p.invalid = (b && b.forms_valid === false) || (m && m.forms_valid === false);
      if (p.btimeout || p.mtimeout) p.status = "timeout";
      else if (!b || !m) p.status = "missing";
      else if (p.invalid) p.status = "invalid";
      else if (p.bforms > p.mforms) p.status = "more";
      else if (p.bforms < p.mforms) p.status = "fewer";
      else p.status = "ok";
      p.comparable = p.status === "ok";
      p.solves = (b && b.run && b.run.solves) || [];
      p.label = p.fam === "named" ? p.pn : `${p.fam}  n=${p.n} q=${p.q}`;
      return p;
    }).filter((p) => !OLDV || (p.branch && p.master));   // only cases both selected runs measured
    DROPPED = Object.keys(pairs).length - PAIRS.length;
    FAMS = uniq(PAIRS.filter((p) => p.fam !== "named").map((p) => p.fam));
    NAMED = PAIRS.filter((p) => p.fam === "named");
    GRID = PAIRS.filter((p) => p.fam !== "named");

    INTS = intRaw.map((r) => {
      const x = { r, case: r.family, pn: r.param_n, pq: r.param_q, n: r.n || r.param_n, q: r.q || r.param_q };
      x.timeout = !!(r.timeout || r.error);
      x.mine = msOf(r);
      x.mtx = r.mtx_ns ? median(r.mtx_ns) / 1e6 : null;
      x.speedup = x.mine && x.mtx ? x.mtx / x.mine : null;
      x.ok = x.timeout || r.check == null ? null : (r.check && (r.mtx_dim == null || r.dim === r.mtx_dim));
      x.solve = r.run && r.run.solves && r.run.solves[0];
      x.label = `${x.case}  n=${x.n} q=${x.q}`;
      return x;
    });
    CASES = uniq(INTS.map((x) => x.case));
  }


  // ------------------------------------------------------------------ state
  const state = {
    tab: "overview",
    x: null,
    sumOpen: {},
    tSuite: "preserved", tFilter: "", tSort: null, tAsc: true, tOnlyTO: false,
  };

  // ------------------------------------------------------------------ header
  function renderHeader() {
    const s = $("subtitle");
    Charts.clear(s);
    if (!RES.length) { s.textContent = "No data yet: run ./run.py first."; return; }
    const parts = [
      NEWV ? el("span", {}, ["New: ", el("b", { text: vLabel(NEWV) }), NEWV.subject ? ` (${NEWV.subject.length > 60 ? NEWV.subject.slice(0, 59) + "…" : NEWV.subject})` : "",
        " · old: ", el("b", { text: vLabel(OLDV) })])
      : el("span", {}, ["Branch ", el("b", { text: `${META.branch || "?"} @ ${(META.branch_commit || "").slice(0, 7)}` }),
        META.branch_dirty ? " (+ uncommitted lib/ changes)" : "",
        " against ", el("b", { text: `${META.master_ref || "master"} @ ${(META.master_commit || "").slice(0, 7)}` })]),
      el("span", { text: ` · GAP ${META.gap || "?"} · median of ${META.reps} runs (one run for cases over 20 s)` }),
      DROPPED ? el("span", { text: ` · PreservedForms: ${PAIRS.length} cases measured in both runs (${DROPPED} measured in only one are left out)` }) : null,
    ].filter(Boolean);
    parts.forEach((p) => s.appendChild(p));
    // the two versions everything is compared on
    if (VERSIONS && VERSIONS.length > 1) {
      for (const [id, cur] of [["v-old", OLDV], ["v-new", NEWV]]) {
        const sel = $(id);
        Charts.clear(sel);
        const opt = (v) => el("option", { value: v.id, text: vLabel(v) + (v.role === "master" ? " (MeatAxe based)" : "") });
        const live = [...VERSIONS].reverse().filter((v) => !v.deprecated), dep = [...VERSIONS].reverse().filter((v) => v.deprecated);
        if (dep.length) {
          sel.appendChild(el("optgroup", { label: "Runs" }, live.map(opt)));
          sel.appendChild(el("optgroup", { label: "Deprecated runs" }, dep.map(opt)));
        } else live.forEach((v) => sel.appendChild(opt(v)));
        if (cur) sel.value = cur.id;
      }
      $("vpick").hidden = false;
    }
    for (const n of document.querySelectorAll(".v-new")) n.textContent = NEWN;
    for (const n of document.querySelectorAll(".v-old")) n.textContent = OLDN;
    for (const n of document.querySelectorAll(".if-old-master")) n.hidden = !OLD_IS_MASTER;
    for (const b of document.querySelectorAll('#tabs button[data-tab="pres"]')) b.textContent = `PreservedForms: ${NEWN} vs ${OLDN}`;
    $("footer").textContent = `Generated by benchmarking/run.py (preset "${META.preset}", ${RES.length} results, ${Math.round((META.duration_s || 0) / 60)} min). ${META.machine ? META.machine.cpu + ", " + META.machine.cores + " cores" : ""}`;
  }

  // ------------------------------------------------------------------ overview
  function kpi(label, value, sub, status) {
    const v = el("div", { class: "value", text: value });
    const card = el("div", { class: "card kpi" }, [el("div", { class: "label", text: label }), v]);
    if (status) card.appendChild(el("div", {}, [statusBadge(status[0], status[1])]));
    if (sub) card.appendChild(el("div", { class: "sub", text: sub }));
    return card;
  }
  function statusBadge(kind, text) {
    const icons = { good: "✓", bad: "✕", warn: "!" };
    return el("span", { class: "status " + kind }, [el("span", { class: "ico", text: icons[kind] }), text]);
  }

  // ------------------------------------------------------------------ summaries over all n, q
  function summaryHeat(id, rowKeys, colKeys, items, rowOf, colOf, colTitle, onRow) {
    Charts.heatmap($(id), {
      rows: rowKeys.map((k) => ({ key: k, label: k })), cols: colKeys.map((c) => ({ key: c, label: String(c) })),
      xTitle: colTitle, left: 118, cellH: 24,
      cell: (r, c) => {
        const ys = items.filter((x) => rowOf(x) === r.key && colOf(x) === c.key);
        if (!ys.length) return null;
        const ok = ys.filter((x) => x.speedup && (x.ok === undefined ? x.comparable : x.ok));
        const g = geomean(ok.map((x) => x.speedup));
        const to = ys.filter((x) => x.timeout || x.status === "timeout").length;
        const tip = { title: `${r.key}, ${colTitle} = ${c.key}`, rows: [
          { label: "speed-up (geo. mean)", value: fmtRatio(g) },
          { label: "range", value: ok.length ? `${fmtRatio(Math.min(...ok.map((x) => x.speedup)))} – ${fmtRatio(Math.max(...ok.map((x) => x.speedup)))}` : "–" },
          { label: "cases", value: `${ok.length} of ${ys.length}` }], note: to ? [`${to} timeout(s)`] : [] };
        const more = ys.filter((x) => x.status === "more");
        if (g == null && !to && more.length) {
          // e.g. Sp+Sp: reducible, master returns no forms, so there is nothing to compare with
          tip.rows = [{ label: `${NEWN} time (median)`, value: fmtMs(median(more.map((x) => x.bms))) },
            { label: `${OLDN} time (median)`, value: fmtMs(median(more.map((x) => x.mms))) }];
          tip.note = [`Not comparable: ${OLDN} returns fewer forms here${OLD_IS_MASTER ? " (reducible group: master needs an irreducible one)" : ""}.`];
          return { fill: css("--mid"), text: "n/c", textColor: css("--text-secondary"), tooltip: tip, onClick: () => onRow(r.key) };
        }
        if (g == null) return { hatch: true, text: to ? "T/O" : "–", tooltip: tip, onClick: () => onRow(r.key) };
        const fill = divColor(g);
        return { fill, text: fmtRatio(g), textColor: inkOn(fill), tooltip: tip, onClick: () => onRow(r.key) };
      },
    });
  }

  // rows can be expanded in place: expand(container, row) fills the detail panel
  function summaryTable(id, cols, rows, expand) {
    const box = $(id);
    const sk = typeof id === "string" ? id : box.dataset.key;
    Charts.clear(box);
    const t = el("table");
    const head = [{ label: "" }].concat(cols);
    t.appendChild(el("thead", {}, el("tr", {}, head.map((c) => {
      const th = el("th", { class: c.num ? "num" : "", text: c.label });
      if (c.title) { th.classList.add("has-help"); th.setAttribute("tabindex", "0"); Charts.attachTooltip(th, () => ({ title: c.label, note: [c.title] })); }
      return th;
    }))));
    const tb = el("tbody");
    const openKey = state.sumOpen[sk];
    for (const r of rows) {
      const arrow = el("span", { class: "mono", text: openKey === r.key ? "▾" : "▸" });
      const tr = el("tr", { class: "clickable", tabindex: 0, "aria-expanded": openKey === r.key ? "true" : "false" }, [el("td", {}, [arrow])].concat(cols.map((c) => {
        const v = c.get(r);
        const td = el("td", { class: c.num ? "num" : "" });
        if (v instanceof Node) td.appendChild(v); else td.textContent = v == null ? "–" : String(v);
        return td;
      })));
      const toggle = () => {
        state.sumOpen[sk] = state.sumOpen[sk] === r.key ? null : r.key;
        summaryTable(id, cols, rows, expand);
      };
      tr.addEventListener("click", toggle);
      tr.addEventListener("keydown", (e) => { if (e.key === "Enter") toggle(); });
      tb.appendChild(tr);
      if (openKey === r.key) {
        const panel = el("div", { class: "expand-panel" });
        const td = el("td", { colspan: String(head.length), class: "expand-cell" }, [panel]);
        tb.appendChild(el("tr", { class: "expand-row" }, [td]));
        // the table can be wider than the screen: pin the panel to the visible width
        setTimeout(() => {
          const w = box.clientWidth || 0;
          if (w) { panel.style.width = (w - 26) + "px"; panel.style.position = "sticky"; panel.style.left = "0"; }
          expand(panel, r);
        }, 0);
      }
    }
    t.appendChild(tb);
    box.appendChild(t);
    box.style.maxHeight = "none";
  }

  // mean of per-run phase shares (every run weighs the same, whatever its size)
  function meanShares(runs, keys) {
    const acc = {};
    for (const k of keys) acc[k] = 0;
    let n = 0;
    for (const run of runs) {
      const ph = phaseMs(run, keys);
      const tot = sum(keys.map((k) => ph[k]));
      if (!(tot > 0)) continue;
      for (const k of keys) acc[k] += ph[k] / tot;
      n++;
    }
    if (n) for (const k of keys) acc[k] /= n;
    return n ? acc : null;
  }

  // mean shares of the MeatAxe steps over MatrixIntertwiners inputs
  function mtxShares(xs) {
    const acc = { m_irr: 0, m_hom: 0, mtx_total: 0 };
    let n = 0;
    for (const x of xs) {
      const ph = mtxPhaseMs(x.r, x.mtx);
      if (!ph) continue;
      const tot = ph.m_irr + ph.m_hom + ph.mtx_total;
      if (!(tot > 0)) continue;
      for (const k in acc) acc[k] += ph[k] / tot;
      n++;
    }
    if (n) for (const k in acc) acc[k] /= n;
    return n ? acc : null;
  }

  // small inline stacked bar of phase shares, with a tooltip listing all phases
  function miniStack(shares, keys, width, height) {
    if (!shares) return "–";
    const NS = "http://www.w3.org/2000/svg";
    const W = width || 150, H = height || 12;
    const svg = document.createElementNS(NS, "svg");
    svg.setAttribute("width", W); svg.setAttribute("height", H);
    svg.setAttribute("role", "img");
    svg.setAttribute("aria-label", keys.map((k) => `${PH[k].label} ${Math.round(100 * shares[k])}%`).join(", "));
    let x = 0;
    const used = keys.filter((k) => shares[k] > 0.001);
    used.forEach((k, i) => {
      const w = shares[k] * W;
      const r = document.createElementNS(NS, "rect");
      r.setAttribute("x", x); r.setAttribute("y", 0); r.setAttribute("height", H);
      r.setAttribute("width", Math.max(0, w - (i < used.length - 1 ? 1.5 : 0)));
      r.setAttribute("rx", i === used.length - 1 ? 3 : 0);
      r.setAttribute("fill", css(PH[k].color));
      svg.appendChild(r);
      x += w;
    });
    const wrap = el("span", { style: "display:inline-block;vertical-align:middle" }, [svg]);
    Charts.attachTooltip(wrap, () => ({
      title: "share of the running time (mean over runs)",
      rows: keys.filter((k) => shares[k] > 0).sort((a, b) => shares[b] - shares[a]).map((k) => ({ label: PH[k].label, value: (100 * shares[k]).toFixed(1) + "%", color: css(PH[k].color) })),
    }));
    return wrap;
  }

  function countBy(list, f) {
    const m = {};
    for (const x of list) { const k = f(x); m[k] = (m[k] || 0) + 1; }
    return Object.entries(m).sort((a, b) => b[1] - a[1]);
  }
  const avg = (a) => (a.length ? sum(a) / a.length : null);
  const fx = (v, d) => (v == null ? "–" : v.toFixed(d == null ? 1 : d));

  // ------------------------------------------------------------------ explanations shown on hover
  const EXIT_HELP = {
    "gcd test: none exist": "the minimal polynomials of g and h are coprime, so the only intertwiner is 0; nothing else is computed",
    "kernel became 0": "after some conditions the solution space was 0, so there is no non-zero intertwiner",
    "kernel dimension 1": "the solution space shrank to dimension 1; its basis vector is built and checked",
    "early exit, verified": "the kernel dimension stopped shrinking, the solver built a candidate answer and the check accepted it",
    "all n vectors used": "the kernel kept shrinking (or checks were rejected) until all n random vectors were used, so no early exit happened",
    "one-generator formula": "with a single generator the intertwiners come from a direct formula, no random vectors needed",
  };
  const HELP = {
    // run summary
    "new version": "Wall time of PreservedForms in the new version: median over the repetitions (each in brackets).",
    "old version": "Wall time of PreservedForms in the old version (master is the MeatAxe based code), median over the repetitions.",
    "speed-up": "Old time / new time. Above 1× the new code is faster. Only meaningful when both return the same result.",
    "n, q, generators": "Matrix dimension, field size, and number of generating matrices of the input.",
    "forms found, new": "Non-zero forms returned by the new version, by type; per run = the count in every repetition (should be equal).",
    "forms found, old": "Non-zero forms returned by the old version. Master needs an irreducible group and returns nothing otherwise.",
    "result": "Whether the new version returns the same number of forms as the old one.",
    "forms valid": "Every returned form is checked with ScalarsOfPreservedForm: the group must preserve it up to scalars.",
    "MatrixIntertwiners": "Wall time of MatrixIntertwiners(As, Bs, F), median over the repetitions.",
    "MeatAxe": "Wall time of MTX.BasisModuleHomomorphisms on fresh modules (includes its irreducibility tests), median over the repetitions.",
    "module": "Structure of the module given by As, as found by the MeatAxe: reducible, irreducible, or absolutely irreducible.",
    "Hom dimension": "Dimension of the space of intertwiners X with X·A_i = B_i·X for all i, from MatrixIntertwiners (and from the MeatAxe for comparison).",
    "check": "Result compared with the MeatAxe: same span when the space is small enough, otherwise the same dimension.",
    // scalars
    "bilinear": "Bilinear case: for every generator g the possible λ with g·F·gᵀ = λ·F, read off the characteristic polynomial. The number of combinations is the product; PreservedFormspace runs once per combination.",
    "hermitian": "Hermitian case: as for bilinear, with g·F·ḡᵀ = λ·F.",
    "scalars (bilinear)": "How often the scalar step found 1, several, or no possible combination of scalars (bilinear case).",
    "scalars (hermitian)": "How often the scalar step found 1, several, or no possible combination of scalars (hermitian case).",
    // one intertwiner computation
    "generators": "Number of matrix pairs (A_i, B_i) the intertwiner has to satisfy.",
    "element search": "The solver looks for an element g of the group generated by the As (and the matching h for the Bs) that is cyclic: its minimal polynomial equals its characteristic polynomial, i.e. one Frobenius block. Candidates = number of elements whose minimal polynomial was computed. If none is cyclic, the best one found (fewest blocks) is used, which makes every condition more expensive.",
    "path": "General path: random vectors are chosen, and each vector together with each generator gives one condition, i.e. linear equations the intertwiner has to satisfy.",
    "finished by": "How the solver stopped. " + Object.entries(EXIT_HELP).map(([k, v]) => `${k}: ${v}.`).join(" "),
    "result dimension": "Dimension of the intertwiner space that was returned.",
    "time": "Time of the steps of this computation. Frobenius setup = Frobenius normal forms of g and h and their transformation matrices; conditions = building the condition matrices; nullspaces = solving them; build & verify = building the result (and checking it after an early exit).",
    // aggregated facts
    "intertwiner computations": "How often the intertwiner solver ran (PreservedForms calls it once per form type and scalar combination).",
    "cyclic element found": "Computations where the element search found a cyclic element (one Frobenius block). The rest worked with several blocks.",
    "gcd early exits": "Computations that ended right away because the minimal polynomials of g and h are coprime (no intertwiner exists).",
    "candidates tried (avg / max)": "Number of group elements whose minimal polynomial was computed while searching for a cyclic element.",
    "Frobenius blocks of g (avg / max)": "Blocks in the Frobenius normal form of the element used; 1 means cyclic. More blocks make every condition matrix wider.",
    "random vectors (avg / max)": "Random vectors the solver used before it stopped.",
    "conditions (avg / max)": "Conditions = random vectors × generators. Each costs a polynomial evaluation and a nullspace computation.",
    "rejected early-exit checks": "After the kernel dimension stopped shrinking, the solver built a candidate and checked it; rejected checks are wasted work and suggest the solver stops too early.",
    // solve table headers
    "kind": "Which form type this intertwiner computation was for (bilinear, hermitian, …).",
    "gens": "Number of generators.",
    "cyclic?": "Whether a cyclic element was found (gcd exit: stopped before, no intertwiner exists).",
    "Frobenius blocks g / h": "Frobenius blocks of the elements g (from the As) and h (from the Bs); 1 / 1 is the cheap cyclic case.",
    "candidates": "Elements tried in the search for a cyclic element.",
    "vectors": "Random vectors used.",
    "conditions": "Conditions used (vectors × generators).",
    "kernel dimensions": "Dimension of the solution space after each condition. It starts large and should drop quickly; a long flat stretch means conditions that add nothing.",
    "dim": "Dimension of the resulting intertwiner space.",
    "find cyclic": "Time spent searching for the cyclic element (minimal polynomials of the candidates).",
    "nullspaces": "Time spent in nullspace computations.",
    "verify": "Time spent building the result and checking it.",
  };
  const helpFor = (label) => HELP[label] || null;
  // label with a dotted underline and an explanation on hover / focus
  function withHelp(node, label) {
    const h = helpFor(label);
    if (!h) return node;
    node.classList.add("has-help");
    node.setAttribute("tabindex", "0");
    node.setAttribute("aria-description", h);
    Charts.attachTooltip(node, () => ({ title: label, note: [h] }));
    return node;
  }

  function kvList(pairs) {
    const dl = el("dl", { class: "kv" });
    for (const [k, v] of pairs) { dl.appendChild(withHelp(el("dt", { text: k }), k)); dl.appendChild(el("dd", {}, [v instanceof Node ? v : String(v)])); }
    return dl;
  }

  function solveFacts(solves) {
    const general = solves.filter((s) => !s.gcd_exit && s.path !== "single generator");
    const exits = countBy(solves, exitReason).map(([k, v]) => `${k}: ${v}`).join(" · ");
    return [
      ["intertwiner computations", String(solves.length)],
      ["cyclic element found", solves.length ? `${solves.filter((s) => s.cyclic).length} of ${solves.length}` : "–"],
      ["gcd early exits", String(solves.filter((s) => s.gcd_exit).length)],
      ["candidates tried (avg / max)", solves.length ? `${fx(avg(solves.map((s) => s.candidates)))} / ${Math.max(...solves.map((s) => s.candidates))}` : "–"],
      ["Frobenius blocks of g (avg / max)", general.length ? `${fx(avg(general.map((s) => s.g_blocks)))} / ${Math.max(...general.map((s) => s.g_blocks))}` : "–"],
      ["random vectors (avg / max)", general.length ? `${fx(avg(general.map((s) => s.vectors)))} / ${Math.max(...general.map((s) => s.vectors))}` : "–"],
      ["conditions (avg / max)", general.length ? `${fx(avg(general.map((s) => s.conditions)))} / ${Math.max(...general.map((s) => s.conditions))}` : "–"],
      ["rejected early-exit checks", String(sum(solves.map((s) => (s.verify || []).filter((v) => v === "rejected").length)))],
      ["finished by", exits || "–"],
    ];
  }

  // stacked share bars, one per value of dim ("pn" or "pq"), mean of shares over the other parameter
  function sharesBy(container, items, dim, runOf, keys, labelPrefix) {
    const vals = uniq(items.map((x) => x[dim])).sort(byNum);
    const cats = vals.map((v) => {
      const runs = items.filter((x) => x[dim] === v).map(runOf).filter(Boolean);
      return { key: v, label: `${labelPrefix} = ${v}`, sh: meanShares(runs, keys), note: `mean over ${runs.length} runs` };
    }).filter((c) => c.sh);
    Charts.stack(container, { categories: cats, segments: segs(keys), value: (c, s) => c.sh[s.key], percent: true, format: (v) => (100 * v).toFixed(1) + "%", left: 70 });
  }

  function expandFamily(panel, r) {
    const f = r.key;
    const ps = GRID.filter((p) => p.fam === f);
    const bRun = (p) => p.branch && p.branch.run, mRun = (p) => p.master && p.master.run;
    const info = PRES_INFO[f];
    panel.appendChild(el("div", { class: "expand-head" }, [
      el("p", { class: "note", text: info ? info.text : "" }),
      el("button", { class: "theme-toggle", type: "button", text: "Open in the case explorer →", onclick: (e) => { e.stopPropagation(); explore("preserved", f); } }),
    ]));
    const g = el("div", { class: "grid cols-2" });
    panel.appendChild(g);
    const card = (title, note) => {
      const c = el("div", { class: "card" }, [el("h3", { text: title })]);
      if (note) c.appendChild(el("p", { class: "note", text: note }));
      const ch = el("div", { class: "chart" });
      c.appendChild(ch);
      g.appendChild(c);
      return ch;
    };
    // branch vs master overall: one compact row per version, bars on a common time scale
    if (r.more && !r.nok) panel.appendChild(el("p", { class: "note", text: `${OLDN} returns fewer forms for this family${OLD_IS_MASTER ? " (the groups are reducible, and master stops after the irreducibility test)" : ""}, so its times below are not comparable.` }));
    g.appendChild(compareCard(`${NEWN} and ${OLDN} compared`, [
      [NEWN, meanShares(ps.map(bRun).filter(Boolean), BRANCH_PH), BRANCH_PH, r.t1],
      [OLDN, meanShares(ps.map(mRun).filter(Boolean), OLD_PH), OLD_PH, r.t2],
    ], g));
    sharesBy(card(`${NEWN}: phases by n`, "Mean over all q."), ps, "pn", bRun, BRANCH_PH, "n");
    sharesBy(card(`${NEWN}: phases by q`, "Mean over all n."), ps, "pq", bRun, BRANCH_PH, "q");
    sharesBy(card(`${OLDN}: phases by n`, "Mean over all q."), ps, "pn", mRun, OLD_PH, "n");
    // facts
    const sc = ps.map(bRun).filter(Boolean).flatMap((run) => run.scalars);
    const facts = el("div", { class: "card" }, [el("h3", { text: `Steps of ${NEWN}` })]);
    const scalarFacts = ["bilinear", "hermitian"].map((k) => {
      const e = sc.filter((x) => x.kind === k);
      if (!e.length) return null;
      const dist = countBy(e, (x) => (x.ok ? x.combos + (x.combos === 1 ? " combination" : " combinations") : "impossible")).map(([a, b]) => `${a}: ${b}`).join(" · ");
      return [`scalars (${k})`, dist];
    }).filter(Boolean);
    facts.appendChild(kvList(scalarFacts.concat(solveFacts(ps.flatMap((p) => p.solves)))));
    g.appendChild(facts);
  }

  // rows: [name, shares, phaseKeys, median ms]; bar length is proportional to the median time
  function compareCard(title, rows, g) {
    const cmp = el("div", { class: "card" }, [el("h3", { text: title }),
      el("p", { class: "note", text: "Bar length: median running time over all n and q. Colours: mean share of each phase. Hover a bar for every phase." })]);
    const top3 = (sh, keys) => keys.filter((k) => sh[k] > 0).sort((a, b) => sh[b] - sh[a]).slice(0, 3)
      .map((k) => `${PH[k].label} ${Math.round(100 * sh[k])}%`).join(" · ");
    const maxW = Math.max(140, Math.min(360, (g.clientWidth || 800) / 2 - 200));
    const tmax = Math.max(...rows.map((x) => x[3] || 0), 1e-9);
    for (const [name, sh, keys, t] of rows) {
      if (!sh || !t) continue;
      cmp.appendChild(el("div", { class: "cmp-row" }, [
        el("div", { class: "cmp-label" }, [el("b", { text: name }), el("span", { class: "meta", text: " " + fmtMs(t) })]),
        miniStack(sh, keys, Math.max(6, (maxW * t) / tmax), 14),
        el("div", { class: "meta", text: keys.length > 1 ? top3(sh, keys) : "" }),
      ]));
    }
    return cmp;
  }

  function expandCase(panel, r) {
    const c = r.key;
    const xs = INTS.filter((x) => x.case === c);
    const info = INT_INFO[c];
    panel.appendChild(el("div", { class: "expand-head" }, [
      el("p", { class: "note", text: info ? info.text : "" }),
      el("button", { class: "theme-toggle", type: "button", text: "Open in the case explorer →", onclick: (e) => { e.stopPropagation(); explore("intertwiners", c); } }),
    ]));
    const g = el("div", { class: "grid cols-2" });
    panel.appendChild(g);
    const card = (title, note) => {
      const cd = el("div", { class: "card" }, [el("h3", { text: title })]);
      if (note) cd.appendChild(el("p", { class: "note", text: note }));
      const ch = el("div", { class: "chart" });
      cd.appendChild(ch);
      g.appendChild(cd);
      return ch;
    };
    g.appendChild(compareCard("MatrixIntertwiners and the MeatAxe compared", [
      ["MatrixIntertwiners", r.shares, INT_PH, r.t1],
      ["MeatAxe", r.mtxShares, MTX_PH, r.t2],
    ], g));
    const runOf = (x) => x.r.run;
    sharesBy(card("Phases by n", "Mean share over all q."), xs, "pn", runOf, INT_PH, "n");
    sharesBy(card("Phases by q", "Mean share over all n."), xs, "pq", runOf, INT_PH, "q");
    // time against MTX by n (medians over q)
    const ns = uniq(xs.map((x) => x.pn)).sort(byNum);
    Charts.lines(card("Median time against n", "Median over all q, log-log scale."), {
      xlog: true, ylog: true, xTitle: "n", yTitle: "time (ms)", tipFormat: fmtMs, endLabels: true,
      series: [
        { name: "MatrixIntertwiners", color: css("--series-1"), points: ns.map((n) => ({ x: n, y: median(xs.filter((x) => x.pn === n && x.mine).map((x) => x.mine)) })).filter((p) => p.y) },
        { name: "MeatAxe", color: css("--series-2"), points: ns.map((n) => ({ x: n, y: median(xs.filter((x) => x.pn === n && x.mtx).map((x) => x.mtx)) })).filter((p) => p.y) },
      ],
    });
    const facts = el("div", { class: "card" }, [el("h3", { text: "Steps of MatrixIntertwiners" })]);
    facts.appendChild(kvList(solveFacts(xs.map((x) => x.solve).filter(Boolean)).concat([
      ["module", countBy(xs.filter((x) => x.r.irreducible != null), (x) => (x.r.irreducible ? (x.r.abs_irreducible ? "abs. irreducible" : "irreducible") : "reducible")).map(([a, b]) => `${a}: ${b}`).join(" · ") || "–"],
    ])));
    g.appendChild(facts);
  }

  function ratioBadge(r) {
    if (r == null) return "–";
    return el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${divColor(r)}` }), fmtRatio(r)]);
  }

  function summaryStats(items, timeKeys) {
    const ok = items.filter((x) => x.speedup && (x.ok === undefined ? x.comparable : x.ok));
    const sp = ok.map((x) => x.speedup);
    const best = ok.length ? ok.reduce((a, b) => (b.speedup > a.speedup ? b : a)) : null;
    const worst = ok.length ? ok.reduce((a, b) => (b.speedup < a.speedup ? b : a)) : null;
    const solves = items.flatMap((x) => (x.solves ? x.solves : x.solve ? [x.solve] : []));
    const general = solves.filter((s) => !s.gcd_exit && s.path !== "single generator");
    return {
      n: items.length, nok: ok.length, g: geomean(sp), med: sp.length ? median(sp) : null,
      wins: ok.filter((x) => x.speedup > 1).length,
      best, worst,
      t1: median(items.map((x) => x[timeKeys[0]]).filter((v) => v)), t2: median(items.map((x) => x[timeKeys[1]]).filter((v) => v)),
      cyc: solves.length ? Math.round((100 * solves.filter((s) => s.cyclic).length) / solves.length) + "%" : "–",
      cond: general.length ? (sum(general.map((s) => s.conditions)) / general.length).toFixed(1) : "–",
      maxCond: general.length ? Math.max(...general.map((s) => s.conditions)) : "–",
      blocks: general.length ? (sum(general.map((s) => s.g_blocks)) / general.length).toFixed(1) : "–",
      gcd: solves.filter((s) => s.gcd_exit).length,
    };
  }
  const where = (x) => (x ? `n=${x.n}, q=${x.q}` : "");

  function renderOverview() {
    const comp = GRID.filter((p) => p.comparable);
    const allComp = PAIRS.filter((p) => p.comparable);
    const pg = geomean(allComp.map((p) => p.speedup));
    const pWins = allComp.filter((p) => p.speedup > 1).length;
    const ints = INTS.filter((x) => x.speedup && x.ok);
    const ig = geomean(ints.map((x) => x.speedup));
    const iWins = ints.filter((x) => x.speedup > 1).length;
    const more = PAIRS.filter((p) => p.status === "more");
    const fewer = PAIRS.filter((p) => p.status === "fewer");
    const invalid = PAIRS.filter((p) => p.status === "invalid");
    const wrongInt = INTS.filter((x) => x.ok === false);
    const tPres = PAIRS.filter((p) => p.status === "timeout");
    const tInt = INTS.filter((x) => x.timeout);

    const k = $("kpis");
    Charts.clear(k);
    k.appendChild(kpi(`PreservedForms speed-up vs ${OLDN}`, pg ? fmtRatio(pg) : "–",
      `geometric mean over ${allComp.length} cases where both return the same forms; ${NEWN} is faster in ${allComp.length ? Math.round(100 * pWins / allComp.length) : 0}% of them`));
    k.appendChild(kpi("MatrixIntertwiners speed-up vs MeatAxe", ig ? fmtRatio(ig) : "–",
      `geometric mean over ${ints.length} inputs; faster in ${ints.length ? Math.round(100 * iWins / ints.length) : 0}% of them`));
    k.appendChild(kpi(`Cases where ${NEWN} finds more forms`, String(more.length),
      `${OLD_IS_MASTER ? "mostly reducible groups, where master returns nothing. " : ""}Fewer forms than ${OLDN}: ${fewer.length}`,
      fewer.length ? ["bad", `${fewer.length} with fewer forms`] : ["good", `never fewer forms than ${OLDN}`]));
    const bad = invalid.length + wrongInt.length;
    k.appendChild(kpi("Correctness checks", bad ? String(bad) + " failed" : "all passed",
      `every returned form is checked with ScalarsOfPreservedForm; every intertwiner basis is compared with the MeatAxe (${INTS.filter((x) => x.r.check_kind === "span").length} by span, the rest by dimension)`,
      bad ? ["bad", `${invalid.length} invalid forms, ${wrongInt.length} wrong intertwiner spaces`] : ["good", "no wrong results"]));
    const toCard = kpi("Timeouts and errors", String(tPres.length + tInt.length),
      `PreservedForms: ${tPres.filter((p) => p.btimeout).length} in ${NEWN}, ${tPres.filter((p) => p.mtimeout).length} in ${OLDN}. MatrixIntertwiners: ${tInt.filter((x) => toCode(x.r) === "MatrixIntertwiners").length} in MatrixIntertwiners, ${tInt.filter((x) => toCode(x.r) === "MeatAxe").length} in the MeatAxe${tInt.some((x) => !toCode(x.r)) ? `, ${tInt.filter((x) => !toCode(x.r)).length} not attributed` : ""}. Limits ${META.timeout_s || "?"} s / ${META.timeout_int_s || "?"} s per case.`,
      tPres.length + tInt.length ? ["warn", "click to list them"] : ["good", "none"]);
    if (tPres.length + tInt.length) {
      toCard.classList.add("clickable");
      toCard.setAttribute("tabindex", "0");
      const open = () => { state.tOnlyTO = true; state.tSuite = tPres.length ? "preserved" : "intertwiners"; go("table"); };
      toCard.addEventListener("click", open);
      toCard.addEventListener("keydown", (e) => { if (e.key === "Enter") open(); });
    }
    k.appendChild(toCard);

    // lead sentence
    const famG = FAMS.map((f) => [f, geomean(comp.filter((p) => p.fam === f).map((p) => p.speedup))]).filter((x) => x[1]);
    famG.sort((a, b) => b[1] - a[1]);
    const caseG = CASES.map((c) => [c, geomean(ints.filter((x) => x.case === c).map((x) => x.speedup))]).filter((x) => x[1]);
    caseG.sort((a, b) => b[1] - a[1]);
    const lead = $("overview-lead");
    lead.textContent = RES.length ? [
      pg ? `On cases where both versions return the same forms, the new PreservedForms is ${pg >= 1 ? fmtRatio(pg) + " faster" : fmtRatio(1 / pg) + " slower"} than ${OLDN} (geometric mean).` : "",
      famG.length ? `Best family: ${famG[0][0]} (${fmtRatio(famG[0][1])}); worst: ${famG[famG.length - 1][0]} (${fmtRatio(famG[famG.length - 1][1])}).` : "",
      ig ? `MatrixIntertwiners is ${ig >= 1 ? fmtRatio(ig) + " faster" : fmtRatio(1 / ig) + " slower"} than MTX.BasisModuleHomomorphisms overall.` : "",
      caseG.length ? `It is fastest relative to the MeatAxe on "${caseG[0][0]}" (${fmtRatio(caseG[0][1])}) and slowest on "${caseG[caseG.length - 1][0]}" (${fmtRatio(caseG[caseG.length - 1][1])}).` : "",
    ].join(" ") : "No results yet.";

    const colors = { colorGood: css("--div-b4"), colorBad: css("--div-r4") };
    const groupBars = (items, keyFn, labelFn, sorter, onClick) => {
      const groups = {};
      for (const it of items) { const k = keyFn(it); (groups[k] = groups[k] || []).push(it.speedup); }
      let keys = Object.keys(groups);
      keys = sorter ? keys.sort(sorter) : keys;
      return keys.map((k) => ({ label: labelFn(k), value: geomean(groups[k]), note: `${groups[k].length} cases`, onClick: onClick ? () => onClick(k) : null }));
    };
    Charts.ratioBars($("ov-p-q"), Object.assign({ items: groupBars(comp, (p) => p.q, (k) => "q = " + k, (a, b) => a - b), goodLabel: `${NEWN} faster →`, badLabel: `← ${OLDN} faster` }, colors));
    Charts.ratioBars($("ov-p-n"), Object.assign({ items: groupBars(comp, (p) => p.pn, (k) => "n = " + k, (a, b) => a - b), goodLabel: `${NEWN} faster →`, badLabel: `← ${OLDN} faster` }, colors));
    Charts.ratioBars($("ov-i-q"), Object.assign({ items: groupBars(ints, (x) => x.q, (k) => "q = " + k, (a, b) => a - b), goodLabel: "MatrixIntertwiners faster →", badLabel: "← MeatAxe faster" }, colors));
    Charts.ratioBars($("ov-i-n"), Object.assign({ items: groupBars(ints, (x) => x.pn, (k) => "n = " + k, (a, b) => a - b), goodLabel: "MatrixIntertwiners faster →", badLabel: "← MeatAxe faster" }, colors));
    Charts.ratioBars($("ov-p-fam"), Object.assign({ left: 80, items: groupBars(comp, (p) => p.fam, (k) => k, (a, b) => FAMS.indexOf(a) - FAMS.indexOf(b), (k) => { state.sumOpen["sum-pres"] = k; go("pres"); }), goodLabel: `${NEWN} faster →`, badLabel: `← ${OLDN} faster` }, colors));
    Charts.ratioBars($("ov-i-case"), Object.assign({ left: 118, items: groupBars(ints, (x) => x.case, (k) => k, (a, b) => CASES.indexOf(a) - CASES.indexOf(b), (k) => { state.sumOpen["sum-int"] = k; go("int"); }), goodLabel: "faster →", badLabel: "← MeatAxe faster" }, colors));

    // phase shares per family / case
    // phase breakdown (also used to be on the suite tabs; kept here, near the top)
    const toPres = (f) => () => { state.sumOpen["sum-pres"] = f; go("pres"); };
    const toInt = (c) => () => { state.sumOpen["sum-int"] = c; go("int"); };
    const presRows = (version) => FAMS.map((f) => ({ key: f, label: f, onClick: toPres(f),
      items: bigOnly(GRID.filter((p) => p.fam === f && (version === "branch" || p.status !== "more")), (p) => p.fam).map((p) => p[version] && p[version].run).filter(Boolean) }));
    phaseBreakdown("ov-phase-branch", presRows("branch"), BRANCH_PH, (runs) => meanShares(runs, BRANCH_PH));
    phaseBreakdown("ov-phase-master", presRows("master"), OLD_PH, (runs) => meanShares(runs, OLD_PH));
    const intRows = CASES.map((c) => ({ key: c, label: c, onClick: toInt(c), items: bigOnly(INTS.filter((x) => x.case === c), (x) => x.case) }));
    phaseBreakdown("ov-phase-int", intRows, INT_PH, (xs) => meanShares(xs.map((x) => x.r.run).filter(Boolean), INT_PH));
    phaseBreakdown("ov-phase-mtx", intRows, MTX_PH, mtxShares);

    // exit reasons
    const exitCats = CASES.map((c) => {
      const cnt = {};
      for (const x of INTS.filter((y) => y.case === c)) for (const s of (x.r.run && x.r.run.solves) || []) cnt[exitReason(s)] = (cnt[exitReason(s)] || 0) + 1;
      return { key: c, label: c, cnt };
    });
    const pc = {};
    for (const p of PAIRS) for (const s of p.solves) pc[exitReason(s)] = (pc[exitReason(s)] || 0) + 1;
    exitCats.push({ key: "pf", label: "in PreservedForms", cnt: pc });
    Charts.stack($("ov-exit"), {
      categories: exitCats.filter((c) => sum(Object.values(c.cnt)) > 0),
      segments: EXIT_ORDER.map((e, i) => ({ key: e, label: e, color: css(EXIT_COLORS[i]) })),
      value: (c, s) => c.cnt[s.key] || 0, percent: true, format: (v) => String(Math.round(v)), left: 118,
    });
  }

  // ------------------------------------------------------------------ shared helpers
  function fillSelect(sel, values, current, labelFn) {
    Charts.clear(sel);
    for (const v of values) sel.appendChild(el("option", { value: String(v), text: labelFn ? labelFn(v) : String(v) }));
    sel.value = String(current);
  }
  function segInit(id, key, rerender) {
    const seg = $(id);
    for (const b of seg.querySelectorAll("button")) {
      b.addEventListener("click", () => {
        state[key] = b.dataset.v;
        for (const c of seg.querySelectorAll("button")) c.classList.toggle("active", c === b);
        rerender();
      });
    }
  }

  function formsText(r) {
    if (!r || !r.forms) return "–";
    const f = r.forms, parts = [];
    if (f.quadratic) parts.push(f.quadratic + " quadratic");
    if (f.bilinear) parts.push(f.bilinear + " bilinear");
    if (f.hermitian) parts.push(f.hermitian + " hermitian");
    return parts.length ? parts.join(", ") : "none";
  }

  function pairTooltip(p) {
    const rows = [
      { label: NEWN, value: p.btimeout ? toText(p.branch) : fmtMs(p.bms), color: css("--series-1") },
      { label: OLDN, value: p.mtimeout ? toText(p.master) : fmtMs(p.mms), color: css("--series-2") },
      { label: "speed-up", value: fmtRatio(p.speedup) },
      { label: `forms (${NEWN})`, value: formsText(p.branch) },
      { label: `forms (${OLDN})`, value: formsText(p.master) },
    ];
    const notes = [];
    if (p.status === "more") notes.push(`${NEWN} finds more forms than ${OLDN}, so the times are not directly comparable.`);
    if (p.status === "fewer") notes.push(`${NEWN} finds FEWER forms than ${OLDN}.`);
    if (p.status === "invalid") notes.push("A returned form failed the check.");
    const s = p.solves[0];
    if (s) notes.push(`${s.cyclic ? "cyclic element found" : "best element: " + s.g_blocks + " Frobenius blocks"} · ${s.conditions} conditions · ${exitReason(s)}`);
    return { title: p.label, rows, note: notes };
  }

  function solveTable(solves, opts) {
    opts = opts || {};
    const head = ["kind", "gens", "cyclic?", "Frobenius blocks g / h", "candidates", "vectors", "conditions", "kernel dimensions", "finished by", "dim", "find cyclic", "conditions", "nullspaces", "verify"];
    const t = el("table");
    const thHelp = (h, i) => (i === 6 ? "Conditions used (vectors × generators)." : i === 11 ? "Time spent building the condition matrices." : helpFor(h));
    t.appendChild(el("thead", {}, el("tr", {}, head.map((h, i) => {
      const th = el("th", { class: i >= 4 && i !== 7 && i !== 8 ? "num" : "", text: h });
      const hh = thHelp(h, i);
      if (hh) { th.classList.add("has-help"); th.setAttribute("tabindex", "0"); Charts.attachTooltip(th, () => ({ title: h, note: [hh] })); }
      return th;
    }))));
    const tb = el("tbody");
    for (const s of solves) {
      const spark = el("span", { title: (s.kernel || []).join(" → ") });
      spark.appendChild(Charts.spark(s.kernel || [], { color: css("--series-1") }));
      const kt = (s.kernel || []).length > 8 ? (s.kernel || []).slice(0, 3).join("→") + "→…→" + s.kernel.slice(-2).join("→") : (s.kernel || []).join("→");
      tb.appendChild(el("tr", {}, [
        el("td", { text: s.kind }), el("td", { text: String(s.d) }),
        el("td", {}, [s.gcd_exit ? statusBadge("good", "gcd exit") : s.cyclic ? statusBadge("good", "yes") : statusBadge("warn", "no")]),
        el("td", { class: "num", text: s.gcd_exit ? "–" : `${s.g_blocks} / ${s.h_blocks}` }),
        el("td", { class: "num", text: String(s.candidates) }),
        el("td", { class: "num", text: String(s.vectors) }),
        el("td", { class: "num", text: String(s.conditions) }),
        el("td", {}, [spark, el("span", { class: "mono", text: " " + kt })]),
        (() => { const td = el("td", { text: exitReason(s) + ((s.verify || []).filter((v) => v === "rejected").length ? ` (${s.verify.filter((v) => v === "rejected").length} rejected checks)` : "") });
          Charts.attachTooltip(td, () => ({ title: exitReason(s), note: [EXIT_HELP[exitReason(s)]] })); return td; })(),
        el("td", { class: "num", text: s.dim != null ? String(s.dim) : "–" }),
        el("td", { class: "num", text: fmtMs(s.find_cyclic_ns / 1e6) }),
        el("td", { class: "num", text: fmtMs(s.cond_ns / 1e6) }),
        el("td", { class: "num", text: fmtMs(s.nullspace_ns / 1e6) }),
        el("td", { class: "num", text: fmtMs(s.verify_ns / 1e6) }),
      ]));
    }
    if (!solves.length) tb.appendChild(el("tr", {}, el("td", { colspan: head.length, class: "empty", text: opts.empty || "No intertwiner computation was needed (the scalar step already ruled out every form)." })));
    t.appendChild(tb);
    return el("div", { class: "table-wrap" }, t);
  }

  function scalarsText(run) {
    if (!run || !run.scalars || !run.scalars.length) return "–";
    return run.scalars.map((s) => s.ok ? `${s.kind}: ${s.per_gen.join("·")} = ${s.combos} combination${s.combos === 1 ? "" : "s"} (${fmtMs(s.ns / 1e6)})` : `${s.kind}: impossible (${fmtMs(s.ns / 1e6)})`).join("; ");
  }

  function intTooltip(x) {
    const rows = [
      { label: "MatrixIntertwiners", value: x.timeout ? "timeout" : fmtMs(x.mine), color: css("--series-1") },
      { label: "MeatAxe", value: fmtMs(x.mtx), color: css("--series-2") },
      { label: "speed-up", value: fmtRatio(x.speedup) },
      { label: "Hom dimension", value: x.r.dim != null ? String(x.r.dim) : "–" },
    ];
    const notes = [];
    if (x.ok === false) notes.push("RESULT DIFFERS FROM THE MEATAXE");
    if (x.timeout) notes.push(`Stopped after ${x.r.timeout_s || "?"} s (all repetitions of both methods together).`);
    const s = x.solve;
    if (s) notes.push(`${s.gcd_exit ? "gcd test" : s.cyclic ? "cyclic element found" : "best element: " + s.g_blocks + " Frobenius blocks"} · ${s.conditions} conditions · ${exitReason(s)}`);
    if (x.r.irreducible != null) notes.push(x.r.irreducible ? (x.r.abs_irreducible ? "absolutely irreducible" : "irreducible, not absolutely") : "reducible");
    return { title: x.label, rows, note: notes };
  }


  // ------------------------------------------------------------------ navigation to the explorer
  // suite: "preserved" | "intertwiners"; fam: family, "named:<G>" or input case
  function explore(suite, fam, pn, pq) {
    state.x = { suite, fam, pn: pn == null ? null : pn, pq: pq == null ? null : pq };
    go("explore");
  }
  const explorePair = (p) => explore("preserved", p.fam === "named" ? "named:" + p.pn : p.fam, p.pn, p.pq);
  const exploreInt = (x) => explore("intertwiners", x.case, x.pn, x.pq);

  // ------------------------------------------------------------------ scaling exponents
  // least squares slope of log y against log x
  function slope(pts) {
    if (pts.length < 3) return null;
    const lx = pts.map((p) => Math.log(p.x)), ly = pts.map((p) => Math.log(p.y));
    const mx = avg(lx), my = avg(ly);
    let num = 0, den = 0;
    for (let i = 0; i < pts.length; i++) { num += (lx[i] - mx) * (ly[i] - my); den += (lx[i] - mx) ** 2; }
    return den > 0 ? num / den : null;
  }
  // items: runs of one family/case; val(item) -> ms or null. Fit per q, median over q.
  // Only the three largest n per q are used: at small n fixed costs dominate and flatten the fit.
  function exponent(items, val) {
    const byQ = {};
    for (const it of items) {
      const y = val(it);
      if (y == null || !(y > 0.3)) continue;
      (byQ[it.pq] = byQ[it.pq] || []).push({ x: it.n, y });
    }
    const perQ = Object.entries(byQ).map(([q, pts]) => {
      const top = pts.sort((a, b) => a.x - b.x).slice(-3);
      return { q: +q, k: slope(top), ns: top.map((p) => p.x) };
    }).filter((x) => x.k != null).sort((a, b) => a.q - b.q);
    const ks = perQ.map((x) => x.k);
    return ks.length ? { k: median(ks), nq: ks.length, perQ } : null;
  }
  // ctx: {title, share (at the largest n), bigN}
  function expCell(e, highlight, ctx) {
    if (!e) return "–";
    const t = e.k.toFixed(1);
    const node = highlight ? el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${css("--critical")}` }), t]) : el("span", { text: t });
    const ks = e.perQ.map((x) => x.k);
    const ns = uniq(e.perQ.flatMap((x) => x.ns)).sort(byNum);
    const rows = [
      { label: "exponent k (median)", value: t },
      { label: "range over q", value: `${Math.min(...ks).toFixed(1)} – ${Math.max(...ks).toFixed(1)}` },
      { label: "field sizes fitted", value: String(e.nq) },
      { label: "n used", value: ns.join(", ") },
    ];
    if (ctx && ctx.share != null) rows.push({ label: `share at n = ${ctx.bigN}`, value: Math.round(100 * ctx.share) + "%" });
    const note = [e.perQ.map((x) => `q=${x.q}: ${x.k.toFixed(1)}`).join(" · ")];
    if (Math.max(...ks) - Math.min(...ks) > 1) note.push("The exponent differs a lot between field sizes: treat the median with care.");
    if (e.k < 1.5) note.push("Below about 2: n is still too small for the asymptotic cost to show, or this time is mostly constant overhead.");
    if (highlight) note.push("Marked: the fastest-growing step among those with at least 5% of the time at the largest n.");
    node.setAttribute("tabindex", "0");
    Charts.attachTooltip(node, () => ({ title: (ctx && ctx.title) || "fitted exponent", rows, note }));
    return node;
  }

  function scalingTable(boxId, rows, phaseKeys, labels) {
    const box = $(boxId);
    Charts.clear(box);
    const t = el("table");
    const hasOld = labels[2] != null;
    const head = (hasOld ? [labels[0], labels[1], labels[2], "ratio of exponents"] : [labels[0], labels[1]]).concat(phaseKeys.map((k) => PH[k].label)).concat(["fastest-growing step"]);
    const verMeaning = (name) => `Exponent k of the total running time of ${name}: time ≈ c·n^k. Least-squares slope of log(time) against log(n) over the three largest n, for every field size; the median over the field sizes is shown. k ≈ 3 is cubic, like Gaussian elimination.`;
    const headHelp = (hasOld ? [`The ${labels[0]}; click a row to open it in the case explorer.`, verMeaning(labels[1]), verMeaning(labels[2]),
      `Difference of the two exponents (${labels[1]} minus ${labels[2]}). More than +0.3: ${labels[1]} grows faster with n and will lose ground for larger n, even if it wins now; below -0.3 it grows slower.`]
      : [`The ${labels[0]}; click a row to open it in the case explorer.`, verMeaning(labels[1])])
      .concat(phaseKeys.map((k) => `Exponent k of the time spent in this step alone, fitted the same way. A step with a larger exponent than the total will take over for larger n. ${PH[k].help || ""}`))
      .concat(["Of the steps that take at least 5% of the time at the largest n, the one with the largest exponent: the likely bottleneck for larger inputs. Its cell is marked in red."]);
    t.appendChild(el("thead", {}, el("tr", {}, head.map((h, i) => {
      const th = el("th", { class: i ? "num has-help" : "has-help", text: h, tabindex: 0 });
      Charts.attachTooltip(th, () => ({ title: h, note: [headHelp[i]] }));
      return th;
    }))));
    const tb = el("tbody");
    for (const r of rows) {
      // only phases that matter at the largest n (>= 5% share) can be "the" fastest-growing step
      const relevant = phaseKeys.filter((k) => r.phase[k] && r.bigShare[k] >= 0.05);
      const top = relevant.length ? relevant.reduce((a, b) => (r.phase[b].k > r.phase[a].k ? b : a)) : null;
      const diff = r.eNew && r.eOld ? r.eNew.k - r.eOld.k : null;
      const first = [el("td", { text: r.key }), el("td", { class: "num" }, [expCell(r.eNew, false, { title: `${r.key}: ${labels[1]}, total time` })])];
      if (hasOld) {
        first.push(el("td", { class: "num" }, [expCell(r.eOld, false, { title: `${r.key}: ${labels[2]}, total time` })]));
        first.push(el("td", { class: "num" }, [diff == null ? "–" : diff > 0.3 ? statusBadge("bad", `new grows faster (+${diff.toFixed(1)})`) : diff < -0.3 ? statusBadge("good", `new grows slower (${diff.toFixed(1)})`) : "similar"]));
      }
      tb.appendChild(el("tr", { class: "clickable", onclick: r.onClick }, first.concat(phaseKeys.map((k) => el("td", { class: "num" }, [expCell(r.phase[k], k === top, { title: `${r.key}: ${PH[k].label}`, share: r.bigShare[k], bigN: r.bigN })])))
        .concat([el("td", { text: top ? `${PH[top].label} (n^${r.phase[top].k.toFixed(1)}, ${Math.round(100 * r.bigShare[top])}% at n = ${r.bigN})` : "–" })])));
    }
    t.appendChild(tb);
    box.appendChild(t);
  }

  // share of each phase at the largest n (mean over q), for the "relevant" test above
  function bigShares(items, runOf, keys) {
    const ns = items.filter((x) => runOf(x)).map((x) => x.pn);
    if (!ns.length) return { n: null, sh: {} };
    const big = Math.max(...ns);
    return { n: items.find((x) => x.pn === big).n, sh: meanShares(items.filter((x) => x.pn === big).map(runOf).filter(Boolean), keys) || {} };
  }

  // ------------------------------------------------------------------ "worth a look" cards
  function findingCard(container, spec) {
    const card = el("div", { class: "card" });
    const head = el("h3", {}, [el("span", { text: spec.title }), spec.count != null ? el("span", { class: "badge", style: "margin-left:8px", text: String(spec.count) }) : null]);
    card.appendChild(head);
    card.appendChild(el("p", { class: "note", text: spec.why }));
    if (!spec.items.length) {
      card.appendChild(spec.emptyGood ? statusBadge("good", spec.emptyText || "none") : el("div", { class: "meta", text: spec.emptyText || "none" }));
    } else {
      const ul = el("ul", { class: "highlight-list" });
      for (const it of spec.items.slice(0, spec.max || 8)) {
        ul.appendChild(el("li", { tabindex: 0, onclick: it.onClick, onkeydown: (e) => { if (e.key === "Enter") it.onClick(); } }, [
          el("div", {}, [el("div", { text: it.title }), el("div", { class: "meta", text: it.meta })]),
          el("div", { class: "pill-ratio", text: it.value || "" }),
        ]));
      }
      card.appendChild(ul);
      if (spec.items.length > (spec.max || 8)) card.appendChild(el("div", { class: "meta", text: `and ${spec.items.length - (spec.max || 8)} more (see All results)` }));
    }
    container.appendChild(card);
  }
  const fasterText = (r) => (r >= 1 ? fmtRatio(r) + " faster" : fmtRatio(1 / r) + " slower");
  const rejectedOf = (s) => (s.verify || []).filter((v) => v === "rejected").length;
  const isGeneral = (s) => !s.gcd_exit && s.path !== "single generator";
  const SOLVER_PH = ["cyclic", "setup", "cond", "nullspace", "verify"];

  // common cards for both suites; items: [{label, run, total, onClick, solves, t: [new ms], speedup}]
  function commonFindings(box, runs, keys, solveItems, newName, oldName) {
    // phase hotspots: for every phase the run where it takes the largest share
    const hot = [];
    for (const k of keys) {
      let best = null;
      for (const r of runs) {
        if (!(r.total >= 5)) continue;
        const ph = phaseMs(r.run, keys);
        const sh = ph[k] / r.total;
        if (!best || sh > best.sh) best = { r, sh, ms: ph[k] };
      }
      if (best && best.sh > 0.02) hot.push({ title: `${PH[k].label}: ${Math.round(100 * best.sh)}% of the time`, meta: `${best.r.label} · ${fmtMs(best.ms)} of ${fmtMs(best.r.total)}`, value: "", onClick: best.r.onClick, sh: best.sh });
    }
    hot.sort((a, b) => b.sh - a.sh);
    findingCard(box, { title: "Phase hotspots", why: `For every step of the ${newName}, the run (≥ 5 ms) where that step takes the largest share of the time. A step that dominates a run is the place to optimise for that kind of input; a large "other" share means time is spent outside the measured steps.`, items: hot, max: keys.length });

    const noCyc = solveItems.filter((x) => isGeneral(x.s) && !x.s.cyclic).sort((a, b) => b.s.find_cyclic_ns - a.s.find_cyclic_ns);
    findingCard(box, {
      title: "No cyclic element found", count: noCyc.length,
      why: "The solver had to work with an element with several Frobenius blocks, which makes every condition matrix wider. Sorted by the time spent searching. If the module allows a cyclic element, the search heuristic missed it; if not (e.g. S+S), the search time is wasted.",
      items: noCyc.map((x) => ({ title: x.label, meta: `g: ${x.s.g_blocks} blocks, h: ${x.s.h_blocks} after ${x.s.candidates} candidates · search ${fmtMs(x.s.find_cyclic_ns / 1e6)} of ${fmtMs(x.total)}`, value: `${x.s.g_blocks} blocks`, onClick: x.onClick })),
      emptyText: "A cyclic element was always found.", emptyGood: true,
    });

    const conds = solveItems.filter((x) => isGeneral(x.s)).sort((a, b) => b.s.conditions - a.s.conditions);
    findingCard(box, {
      title: "Most conditions needed",
      why: "Each condition is one random vector times one generator, and costs a polynomial evaluation and a nullspace computation. Many conditions mean the kernel shrinks slowly; the sparkline-style trajectory shows where it stalls.",
      items: conds.map((x) => {
        const k = x.s.kernel || [];
        const traj = k.length > 6 ? `${k.slice(0, 3).join("→")}→…→${k.slice(-2).join("→")}` : k.join("→");
        return { title: x.label, meta: `${x.s.vectors} vectors · kernel ${traj} · conditions ${fmtMs(x.s.cond_ns / 1e6)}, nullspaces ${fmtMs(x.s.nullspace_ns / 1e6)}`, value: `${x.s.conditions}`, onClick: x.onClick };
      }),
    });

    const rej = solveItems.filter((x) => rejectedOf(x.s) > 0).sort((a, b) => b.s.verify_ns - a.s.verify_ns);
    findingCard(box, {
      title: "Rejected early-exit checks", count: rej.length,
      why: "After the kernel dimension stagnates, the solver builds and checks a candidate answer. A rejected check is wasted work; many of them suggest the stagnation heuristic stops too early for this input.",
      items: rej.map((x) => ({ title: x.label, meta: `${rejectedOf(x.s)} rejected · build & verify ${fmtMs(x.s.verify_ns / 1e6)} of ${fmtMs(x.total)}`, value: `${rejectedOf(x.s)}×`, onClick: x.onClick })),
      emptyText: "No early-exit check was ever rejected.", emptyGood: true,
    });

    const cheap = runs.filter((r) => r.total >= 5).map((r) => {
      const ph = phaseMs(r.run, keys);
      return { r, sh: sum(SOLVER_PH.map((k) => ph[k] || 0)) / r.total };
    }).sort((a, b) => a.sh - b.sh);
    findingCard(box, {
      title: "Solver is cheap, the rest is not",
      why: `Runs (≥ 5 ms) where the intertwiner solver itself (cyclic element, Frobenius setup, conditions, nullspaces, verify) takes the smallest share. Here the solver is already fast and the remaining time goes elsewhere (${keys.includes("scalars") ? "scalars, filtering, " : ""}overhead).`,
      items: cheap.map((x) => ({ title: x.r.label, meta: `solver ${Math.round(100 * x.sh)}% of ${fmtMs(x.r.total)}`, value: `${Math.round(100 * x.sh)}%`, onClick: x.r.onClick })),
      max: 6,
    });

    const unstable = runs.filter((r) => r.reps && r.reps.length > 1 && r.total >= 5).map((r) => ({ r, ratio: Math.max(...r.reps) / Math.min(...r.reps) })).filter((x) => x.ratio > 1.5).sort((a, b) => b.ratio - a.ratio);
    findingCard(box, {
      title: "Unstable running time", count: unstable.length,
      why: `The repetitions of the ${newName} differ by more than 1.5×. The code is randomised (element search, random vectors), so this shows inputs where a bad random choice is expensive.`,
      items: unstable.map((x) => ({ title: x.r.label, meta: `runs: ${x.r.reps.map((t) => fmtMs(t)).join(", ")}`, value: `${x.ratio.toFixed(1)}×`, onClick: x.r.onClick })),
      emptyText: "All repetitions took about the same time.", emptyGood: true,
    });
  }


  // one percent-stacked bar per row plus an "all" row; rows: [{key, label, items, onClick}], shares(items) -> shares or null
  function phaseBreakdown(id, rows, keys, shares) {
    const cats = rows.map((r) => ({ key: r.key, label: r.label, sh: shares(r.items), onClick: r.onClick })).filter((c) => c.sh);
    const allSh = shares(rows.flatMap((r) => r.items));
    if (allSh) cats.push({ key: "__all", label: "all", sh: allSh });
    const used = keys.filter((k) => cats.some((c) => c.sh[k] > 0));
    Charts.stack($(id), { categories: cats, segments: segs(used), value: (c, sg) => c.sh[sg.key], percent: true, format: (v) => (100 * v).toFixed(1) + "%", left: 118 });
  }
  // only the two largest n of a family / case (the phase mix changes with n)
  function bigOnly(list, groupOf) {
    if (!state.phBig) return list;
    const top = {};
    for (const x of list) { const g = groupOf(x); (top[g] = top[g] || new Set()).add(x.pn); }
    for (const g in top) top[g] = [...top[g]].sort(byNum).slice(-2);
    return list.filter((x) => top[groupOf(x)].includes(x.pn));
  }

  // ------------------------------------------------------------------ PreservedForms overview tab
  function renderPresOverview() {
    const openRow = (f) => { state.sumOpen["sum-pres"] = f; renderPresOverview(); };
    const pRows = FAMS.map((f) => {
      const ps = GRID.filter((p) => p.fam === f);
      return Object.assign({ key: f, more: ps.filter((p) => p.status === "more").length, fewer: ps.filter((p) => p.status === "fewer").length,
        to: ps.filter((p) => p.status === "timeout").length,
        tmin: Math.min(...ps.map((p) => p.bms).filter((v) => v)), tmax: Math.max(...ps.map((p) => p.bms).filter((v) => v)),
        shares: meanShares(ps.map((p) => p.branch && p.branch.run).filter(Boolean), BRANCH_PH) }, summaryStats(ps, ["bms", "mms"]));
    });
    summaryTable("sum-pres", [
      { label: "family", get: (r) => r.key },
      { label: "geo. mean", num: true, get: (r) => (r.nok || !r.more ? ratioBadge(r.g) : el("span", { class: "meta", text: "not comparable", title: `${OLDN} returns fewer forms for these groups, so no speed-up is computed` })), title: `Geometric mean of ${OLDN} time / ${NEWN} time over comparable cases.` },
      { label: `time per phase (${NEWN})`, get: (r) => miniStack(r.shares, BRANCH_PH), title: "mean share of the running time per algorithm step; hover for numbers, click the row for more" },
      { label: "median", num: true, get: (r) => fmtRatio(r.med) },
      { label: `${NEWN} faster`, num: true, get: (r) => r.nok ? `${r.wins} of ${r.nok}` : "–" },
      { label: "best", get: (r) => r.best ? `${fmtRatio(r.best.speedup)} (${where(r.best)})` : (r.more && !r.nok ? `${OLDN} finds fewer forms${OLD_IS_MASTER ? " (reducible)" : ""}` : "–") },
      { label: "worst", get: (r) => r.worst ? `${fmtRatio(r.worst.speedup)} (${where(r.worst)})` : (r.more && !r.nok ? `${NEWN}: ${fmtMs(r.tmin)} – ${fmtMs(r.tmax)}` : "–") },
      { label: `median time ${NEWN}`, num: true, get: (r) => fmtMs(r.t1) },
      { label: `median time ${OLDN}`, num: true, get: (r) => (r.more && !r.nok && OLD_IS_MASTER ? fmtMs(r.t2) + " (stops early)" : fmtMs(r.t2)) },
      { label: "cyclic found", num: true, get: (r) => r.cyc, title: "share of intertwiner computations that found a cyclic element" },
      { label: "avg conditions", num: true, get: (r) => r.cond },
      { label: "more / fewer forms", num: true, get: (r) => (r.fewer ? statusBadge("bad", `${r.more} / ${r.fewer}`) : `${r.more} / ${r.fewer}`), title: `Cases where ${NEWN} returns more / fewer forms than ${OLDN}.` },
      { label: "timeouts", num: true, get: (r) => String(r.to), title: `Cases where ${NEWN} or ${OLDN} ran out of time (or was not run because a smaller n already had).` },
    ], pRows, expandFamily);
    const pNs = uniq(GRID.map((p) => p.pn)).sort(byNum), pQs = uniq(GRID.map((p) => p.pq)).sort(byNum);
    summaryHeat("sum-pres-n", FAMS, pNs, GRID, (p) => p.fam, (p) => p.pn, "n", openRow);
    summaryHeat("sum-pres-q", FAMS, pQs, GRID, (p) => p.fam, (p) => p.pq, "q", openRow);
    divLegend($("pres-legend"), `${NEWN} faster`, `${OLDN} faster`);

    // scaling
    const bR = (p) => p.branch && p.branch.run;
    scalingTable("pres-scaling", FAMS.map((f) => {
      const ps = GRID.filter((p) => p.fam === f);
      const phase = {};
      for (const k of BRANCH_PH.filter((k) => k !== "other")) phase[k] = exponent(ps, (p) => (bR(p) ? phaseMs(bR(p), BRANCH_PH)[k] : null));
      const big = bigShares(ps, bR, BRANCH_PH);
      return { key: f, eNew: exponent(ps, (p) => p.bms), eOld: exponent(ps, (p) => p.mms), phase, bigShare: big.sh, bigN: big.n, onClick: () => explore("preserved", f) };
    }), BRANCH_PH.filter((k) => k !== "other"), ["family", NEWN, OLDN]);
    const mR = (p) => p.master && p.master.run;
    scalingTable("pres-scaling-master", FAMS.map((f) => {
      const ps = GRID.filter((p) => p.fam === f && p.status !== "more");
      const phase = {};
      for (const k of OLD_PH.filter((k) => k !== "other")) phase[k] = exponent(ps, (p) => (mR(p) ? phaseMs(mR(p), OLD_PH)[k] : null));
      const big = bigShares(ps, mR, OLD_PH);
      return { key: f, eNew: exponent(ps, (p) => p.mms), phase, bigShare: big.sh, bigN: big.n, onClick: () => explore("preserved", f) };
    }), OLD_PH.filter((k) => k !== "other"), ["family", `${OLDN} total`, null]);

    // findings
    const box = $("pres-findings");
    Charts.clear(box);
    const comp = PAIRS.filter((p) => p.comparable && p.bms + p.mms > 2);
    findingCard(box, {
      title: `Slowest against ${OLDN}`, why: `Comparable runs where ${OLDN} is faster, worst first. Open one to see which step costs the time.`,
      items: [...comp].sort((a, b) => a.speedup - b.speedup).filter((p) => p.speedup < 1).map((p) => ({ title: p.label, meta: `${NEWN} ${fmtMs(p.bms)} · ${OLDN} ${fmtMs(p.mms)}`, value: fasterText(p.speedup), onClick: () => explorePair(p) })),
      emptyText: `${NEWN} is never slower.`, emptyGood: true,
    });
    findingCard(box, {
      title: "Largest speed-ups", why: `Comparable runs where ${NEWN} gains the most.`,
      items: [...comp].sort((a, b) => b.speedup - a.speedup).filter((p) => p.speedup > 1).map((p) => ({ title: p.label, meta: `${NEWN} ${fmtMs(p.bms)} · ${OLDN} ${fmtMs(p.mms)}`, value: fasterText(p.speedup), onClick: () => explorePair(p) })),
    });
    const fewer = PAIRS.filter((p) => p.status === "fewer" || p.status === "invalid");
    findingCard(box, {
      title: `Fewer forms than ${OLDN}, or invalid forms`, count: fewer.length,
      why: `${NEWN} should find at least what ${OLDN} finds${OLD_IS_MASTER ? " (master only handles irreducible groups)" : ""}, and every returned form must be preserved.`,
      items: fewer.map((p) => ({ title: p.label, meta: `${NEWN}: ${formsText(p.branch)} · ${OLDN}: ${formsText(p.master)}${p.invalid ? " · INVALID FORM" : ""}`, value: p.status, onClick: () => explorePair(p) })),
      emptyText: `Never fewer forms than ${OLDN}, all forms valid.`, emptyGood: true,
    });
    const flaky = PAIRS.filter((p) => p.branch && p.branch.nforms_per_rep && uniq(p.branch.nforms_per_rep).length > 1);
    findingCard(box, {
      title: "Result differs between repetitions", count: flaky.length,
      why: "The same group, different random seeds, a different number of forms. The algorithm is randomised, but the result should not be: this points at a bug or a case that is only found with luck (like G9 in characteristic 2).",
      items: flaky.map((p) => ({ title: p.label, meta: `forms per run: ${p.branch.nforms_per_rep.join(", ")}`, value: "", onClick: () => explorePair(p) })),
      emptyText: "Every repetition returned the same number of forms.", emptyGood: true,
    });
    const combos = PAIRS.filter((p) => bR(p) && bR(p).scalars.some((s) => s.combos > 1)).map((p) => ({ p, c: Math.max(...bR(p).scalars.map((s) => s.combos)) })).sort((a, b) => b.c - a.c);
    findingCard(box, {
      title: "Several scalar combinations", count: combos.length,
      why: "When the scalar step cannot pin down one scalar per generator, PreservedFormspace runs once per combination. The cost multiplies with the number of combinations.",
      items: combos.map((x) => ({ title: x.p.label, meta: `${scalarsText(bR(x.p))} · ${x.p.solves.length} intertwiner computations · ${fmtMs(x.p.bms)}`, value: `${x.c}`, onClick: () => explorePair(x.p) })),
      emptyText: "Always one combination.",
    });
    const runs = PAIRS.filter((p) => bR(p)).map((p) => ({ label: p.label, run: bR(p), total: p.bms, reps: (p.branch.totals_ns || []).map((t) => t / 1e6), onClick: () => explorePair(p) }));
    const solveItems = PAIRS.flatMap((p) => p.solves.map((s) => ({ s, label: `${p.label} (${s.kind})`, total: p.bms, onClick: () => explorePair(p) })));
    commonFindings(box, runs, BRANCH_PH, solveItems, NEWN, OLDN);
    const to = PAIRS.filter((p) => p.status === "timeout");
    findingCard(box, {
      title: "Timeouts and errors", count: to.length,
      why: `Runs that took longer than ${META.timeout_s || "?"} s for all repetitions, or crashed.`,
      items: to.map((p) => ({ title: p.label, meta: `${NEWN}: ${p.btimeout ? toText(p.branch) : fmtMs(p.bms)} · ${OLDN}: ${p.mtimeout ? toText(p.master) : fmtMs(p.mms)}`, value: p.btimeout && p.mtimeout ? "both" : p.btimeout ? NEWN : OLDN, onClick: () => explorePair(p) })),
      emptyText: "None.", emptyGood: true,
    });
  }

  // ------------------------------------------------------------------ MatrixIntertwiners overview tab
  function renderIntOverview() {
    const openRow = (c) => { state.sumOpen["sum-int"] = c; renderIntOverview(); };
    const iRows = CASES.map((c) => {
      const xs = INTS.filter((x) => x.case === c);
      return Object.assign({ key: c, to: xs.filter((x) => x.timeout).length, wrong: xs.filter((x) => x.ok === false).length,
        dim: uniq(xs.map((x) => x.r.dim).filter((d) => d != null)).sort(byNum),
        shares: meanShares(xs.map((x) => x.r.run).filter(Boolean), INT_PH), mtxShares: mtxShares(xs) }, summaryStats(xs, ["mine", "mtx"]));
    });
    summaryTable("sum-int", [
      { label: "case", get: (r) => r.key },
      { label: "geo. mean", num: true, get: (r) => ratioBadge(r.g) },
      { label: "time per phase", get: (r) => miniStack(r.shares, INT_PH), title: "mean share of the running time per algorithm step; hover for numbers, click the row for more" },
      { label: "median", num: true, get: (r) => fmtRatio(r.med) },
      { label: "faster than MTX", num: true, get: (r) => r.nok ? `${r.wins} of ${r.nok}` : "–" },
      { label: "best", get: (r) => r.best ? `${fmtRatio(r.best.speedup)} (${where(r.best)})` : "–" },
      { label: "worst", get: (r) => r.worst ? `${fmtRatio(r.worst.speedup)} (${where(r.worst)})` : "–" },
      { label: "median time", num: true, get: (r) => fmtMs(r.t1) },
      { label: "median MTX", num: true, get: (r) => fmtMs(r.t2) },
      { label: "Hom dim", get: (r) => (r.dim.length > 4 ? `${r.dim[0]} … ${r.dim[r.dim.length - 1]}` : r.dim.join(", ")) },
      { label: "cyclic found", num: true, get: (r) => r.cyc },
      { label: "avg blocks", num: true, get: (r) => r.blocks, title: "average number of Frobenius blocks of the element used" },
      { label: "avg / max conditions", num: true, get: (r) => `${r.cond} / ${r.maxCond}` },
      { label: "gcd exits", num: true, get: (r) => String(r.gcd) },
      { label: "timeouts", num: true, get: (r) => String(r.to) },
      { label: "check", get: (r) => (r.wrong ? statusBadge("bad", `${r.wrong} wrong`) : statusBadge("good", "ok")) },
    ], iRows, expandCase);
    const iNs = uniq(INTS.map((x) => x.pn)).sort(byNum), iQs = uniq(INTS.map((x) => x.pq)).sort(byNum);
    summaryHeat("sum-int-n", CASES, iNs, INTS, (x) => x.case, (x) => x.pn, "n", openRow);
    summaryHeat("sum-int-q", CASES, iQs, INTS, (x) => x.case, (x) => x.pq, "q", openRow);
    divLegend($("int-legend"), "MatrixIntertwiners faster", "MeatAxe faster");

    const rOf = (x) => x.r.run;
    scalingTable("int-scaling", CASES.map((c) => {
      const xs = INTS.filter((x) => x.case === c);
      const phase = {};
      for (const k of INT_PH.filter((k) => k !== "other")) phase[k] = exponent(xs, (x) => (rOf(x) ? phaseMs(rOf(x), INT_PH)[k] : null));
      const big = bigShares(xs, rOf, INT_PH);
      return { key: c, eNew: exponent(xs, (x) => x.mine), eOld: exponent(xs, (x) => x.mtx), phase, bigShare: big.sh, bigN: big.n, onClick: () => explore("intertwiners", c) };
    }), INT_PH.filter((k) => k !== "other"), ["case", "MatrixIntertwiners", "MeatAxe"]);

    const box = $("int-findings");
    Charts.clear(box);
    const ok = INTS.filter((x) => x.speedup && x.ok && x.mine + x.mtx > 2);
    findingCard(box, {
      title: "Slowest against the MeatAxe", why: "Inputs where the MeatAxe wins, worst first. Usually inputs without cyclic elements; open one to see which step costs the time.",
      items: [...ok].sort((a, b) => a.speedup - b.speedup).filter((x) => x.speedup < 1).map((x) => ({ title: x.label, meta: `MatrixIntertwiners ${fmtMs(x.mine)} · MeatAxe ${fmtMs(x.mtx)}${x.solve ? ` · ${x.solve.g_blocks} blocks, ${x.solve.conditions} conditions` : ""}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
      emptyText: "Never slower than the MeatAxe.", emptyGood: true,
    });
    findingCard(box, {
      title: "Largest speed-ups", why: "Inputs where MatrixIntertwiners gains the most.",
      items: [...ok].sort((a, b) => b.speedup - a.speedup).filter((x) => x.speedup > 1).map((x) => ({ title: x.label, meta: `MatrixIntertwiners ${fmtMs(x.mine)} · MeatAxe ${fmtMs(x.mtx)}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
    });
    const wrong = INTS.filter((x) => x.ok === false);
    findingCard(box, {
      title: "Results that differ from the MeatAxe", count: wrong.length,
      why: "Dimension or span of the intertwiner space differs from MTX.BasisModuleHomomorphisms.",
      items: wrong.map((x) => ({ title: x.label, meta: `dim ${x.r.dim} vs MeatAxe ${x.r.mtx_dim} (${x.r.check_kind})`, value: "", onClick: () => exploreInt(x) })),
      emptyText: "Every result matches the MeatAxe.", emptyGood: true,
    });
    const early = INTS.filter((x) => x.solve && x.speedup && (x.solve.gcd_exit || (x.solve.kernel || [])[0] === 0)).sort((a, b) => b.speedup - a.speedup);
    findingCard(box, {
      title: "Hom = 0 detected early", count: early.length,
      why: "The gcd test on minimal polynomials, or the first condition, already proved that no intertwiner exists. These are the cheapest possible runs; inputs with Hom = 0 that are not in this list needed more work.",
      items: early.map((x) => ({ title: x.label, meta: `${x.solve.gcd_exit ? "gcd test" : "first kernel was 0"} · ${fmtMs(x.mine)} vs MeatAxe ${fmtMs(x.mtx)}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
      max: 6,
    });
    const runs = INTS.filter((x) => x.r.run).map((x) => ({ label: x.label, run: x.r.run, total: x.mine, reps: (x.r.totals_ns || []).map((t) => t / 1e6), onClick: () => exploreInt(x) }));
    const solveItems = INTS.filter((x) => x.solve).map((x) => ({ s: x.solve, label: x.label, total: x.mine, onClick: () => exploreInt(x) }));
    commonFindings(box, runs, INT_PH, solveItems, "MatrixIntertwiners", "MeatAxe");
    const to = INTS.filter((x) => x.timeout);
    findingCard(box, {
      title: "Timeouts and errors", count: to.length,
      why: `Inputs where all repetitions of both methods together took longer than ${META.timeout_int_s || "?"} s, or GAP stopped with an error. Larger n for the same case and q were skipped.`,
      items: to.map((x) => ({ title: x.label, meta: toText(x.r), value: toCode(x.r) || "", onClick: () => exploreInt(x) })),
      emptyText: "None.", emptyGood: true,
    });
  }

  // ------------------------------------------------------------------ case explorer
  function exItems() {
    const x = state.x;
    if (x.suite === "preserved") {
      if (x.fam.startsWith("named:")) return NAMED;
      return GRID.filter((p) => p.fam === x.fam);
    }
    return INTS.filter((y) => y.case === x.fam);
  }
  function exCurrent(items) {
    const x = state.x;
    if (x.suite === "preserved" && x.fam.startsWith("named:")) return NAMED.find((p) => p.pn === x.fam.slice(6));
    return items.find((it) => it.pn === x.pn && it.pq === x.pq);
  }

  function renderExplorer() {
    if (!state.x) state.x = { suite: "preserved", fam: FAMS[0] || (CASES[0] ? CASES[0] : ""), pn: null, pq: null };
    const x = state.x;
    if (x.suite === "intertwiners" && !CASES.includes(x.fam)) x.fam = CASES[0];
    if (x.suite === "preserved" && !FAMS.includes(x.fam) && !x.fam.startsWith("named:")) x.fam = FAMS[0];
    for (const b of $("x-suite").querySelectorAll("button")) b.classList.toggle("active", b.dataset.v === x.suite);
    const named = x.suite === "preserved" && x.fam.startsWith("named:");
    // family / case select
    const sel = $("x-fam");
    Charts.clear(sel);
    if (x.suite === "preserved") {
      const g1 = el("optgroup", { label: "group families" });
      FAMS.forEach((f) => g1.appendChild(el("option", { value: f, text: f })));
      const g2 = el("optgroup", { label: "groups from tst/interesting_groups.g" });
      NAMED.forEach((p) => g2.appendChild(el("option", { value: "named:" + p.pn, text: p.pn })));
      sel.appendChild(g1); sel.appendChild(g2);
    } else {
      CASES.forEach((c) => sel.appendChild(el("option", { value: c, text: c })));
    }
    sel.value = x.fam;
    $("x-fam-label").textContent = x.suite === "preserved" ? "Group" : "Input case";
    const items = exItems();
    const ns = uniq(items.map((it) => it.pn)).sort(byNum), qs = uniq(items.map((it) => it.pq)).sort(byNum);
    if (!named) {
      if (!items.some((it) => it.pn === x.pn && it.pq === x.pq)) {
        // default: q = 9 if present, largest n that finished
        const q0 = qs.includes(x.pq) ? x.pq : qs.includes(9) ? 9 : qs[0];
        const done = items.filter((it) => it.pq === q0 && !(it.timeout || it.status === "timeout"));
        x.pq = q0;
        x.pn = ns.includes(x.pn) && items.some((it) => it.pn === x.pn && it.pq === q0) ? x.pn : done.length ? Math.max(...done.map((it) => it.pn)) : ns[0];
      }
      fillSelect($("x-n"), ns, x.pn, (n) => String((items.find((it) => it.pn === n) || {}).n || n));
      fillSelect($("x-q"), qs, x.pq);
    }
    $("x-n").disabled = named; $("x-q").disabled = named;
    if (named) { Charts.clear($("x-n")); Charts.clear($("x-q")); }
    const cur = exCurrent(items);
    const info = x.suite === "preserved" ? (named ? { text: NAMED_INFO[x.fam.slice(6)] } : PRES_INFO[x.fam]) : INT_INFO[x.fam];
    $("x-desc").textContent = info ? info.text : "";

    // navigator
    if (named) {
      $("x-nav-note").textContent = `The fixed groups from tst/interesting_groups.g. Colour: speed-up against ${OLDN}.`;
      Charts.heatmap($("x-nav"), {
        rows: NAMED.map((p) => ({ key: p.pn, label: p.pn })), cols: [{ key: "s", label: "speed-up" }], left: 70, cellH: 24, maxCellW: 120,
        cell: (r) => {
          const p = NAMED.find((y) => y.pn === r.key);
          const fill = divColor(p.speedup);
          return { fill, text: fmtRatio(p.speedup), textColor: inkOn(fill), tooltip: pairTooltip(p), selected: cur === p, outline: p.status === "more" || p.status === "fewer", outlineColor: inkOn(fill), onClick: () => explorePair(p) };
        },
      });
    } else {
      $("x-nav-note").textContent = `Every (n, q) that was run for ${x.fam}. Colour: speed-up against ${x.suite === "preserved" ? OLDN : "the MeatAxe"}; the selected run has a dark frame. Click a cell to switch, or use the arrow keys (← → n, ↑ ↓ q). The address bar links to this run.`;
      Charts.heatmap($("x-nav"), {
        rows: ns.map((n) => ({ key: n, label: "n = " + ((items.find((it) => it.pn === n) || {}).n || n) })), cols: qs.map((q) => ({ key: q, label: String(q) })), xTitle: "field size q", left: 74, cellH: 26,
        cell: (r, c) => {
          const it = items.find((y) => y.pn === r.key && y.pq === c.key);
          if (!it) return null;
          const tip = x.suite === "preserved" ? pairTooltip(it) : intTooltip(it);
          const click = () => { x.pn = it.pn; x.pq = it.pq; renderExplorer(); };
          if (it.timeout || it.status === "timeout") return { hatch: true, text: "T/O", tooltip: tip, onClick: click, selected: it === cur };
          const fill = divColor(it.speedup);
          return { fill, text: fmtRatio(it.speedup), textColor: inkOn(fill), tooltip: tip, onClick: click, selected: it === cur,
            outline: it.status === "more" || it.status === "fewer" || it.ok === false, outlineColor: it.status === "more" ? inkOn(fill) : css("--critical") };
        },
      });
    }
    divLegend($("x-nav-legend"), `${x.suite === "preserved" ? NEWN : "MatrixIntertwiners"} faster`, x.suite === "preserved" ? `${OLDN} faster` : "MeatAxe faster");

    $("x-gap-code").textContent = gapCode(cur);
    if (state.tab === "explore") navHash("#" + ["explore", x.suite, x.fam].concat(named ? [] : [x.pn, x.pq]).map((v) => encodeURIComponent(String(v))).join("/"));
    if (x.suite === "preserved") renderExPair(cur); else renderExInt(cur);
    renderExContext(items, cur, named);
  }

  // GAP code that rebuilds the input of the selected run with the benchmark's own generators and seed
  function gapCode(cur) {
    const x = state.x;
    const pres = x.suite === "preserved";
    const rec = cur ? (pres ? cur.branch || cur.master : cur.r) : null;
    const seed = rec && rec.seed != null ? rec.seed : null;
    const named = pres && x.fam.startsWith("named:");
    const lines = [
      "# Start GAP so that LoadPackage(\"forms\") loads the version to test, e.g.",
      `#   ${NEWN}: gap --packagedirs <directory containing that version of forms/>`,
    ];
    if (pres) lines.push(OLD_IS_MASTER ? `#   ${OLDN}: gap --packagedirs benchmarking/.cache/master   (created by run.py)` : `#   ${OLDN}: gap --packagedirs <directory containing that version of forms/> (run.py --ref extracts it to benchmarking/.cache/ref-<commit>)`);
    lines.push("LoadPackage(\"forms\");;");
    lines.push("ReadPackage(\"forms\", \"benchmarking/gap/common.g\");;   # BenchSeed and the case generators");
    if (!cur) return lines.concat(["# no run selected"]).join("\n");
    if (named) {
      lines.push("ReadPackage(\"forms\", \"tst/interesting_groups.g\");;");
      lines.push(`G := ${x.fam.slice(6)};;`);
      lines.push("F := DefaultFieldOfMatrixGroup(G);;");
    } else if (pres) {
      lines.push(`data := BenchPreservedCase("${x.fam}", ${cur.pn}, ${cur.pq}, ${seed});;   # n = ${cur.n}, random basis change`);
      lines.push("G := Group(data.gens);; F := data.F;;");
    } else {
      lines.push(`data := BenchIntertwinerInput("${x.fam}", ${cur.pn}, ${cur.pq}, ${seed});;`);
      lines.push("As := data.As;; Bs := data.Bs;; F := data.F;;");
    }
    if (seed != null) lines.push(`BenchSeed(${seed} + 1000);;   # random state of the first timed repetition`);
    if (pres) {
      lines.push("forms := PreservedForms(G);");
      lines.push("List(forms, f -> ScalarsOfPreservedForm(G, f));   # check");
    } else {
      lines.push("C := MatrixIntertwiners(As, Bs, F);; Length(C);");
      lines.push("H := MTX.BasisModuleHomomorphisms(GModuleByMats(As, F), GModuleByMats(Bs, F));; Length(H);");
    }
    return lines.join("\n");
  }

  function copyText(text, btn) {
    const done = () => { btn.textContent = "Copied"; setTimeout(() => { btn.textContent = "Copy"; }, 1500); };
    const fallback = () => {
      const ta = el("textarea", { style: "position:fixed;opacity:0" });
      ta.value = text;
      document.body.appendChild(ta);
      ta.select();
      try { document.execCommand("copy"); done(); } catch (e) { btn.textContent = "Select the text and copy"; }
      ta.remove();
    };
    if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(done, fallback);
    else fallback();
  }

  function exSummaryCard(title, pairs) {
    const box = $("x-summary");
    Charts.clear(box);
    box.appendChild(el("h3", { text: title }));
    box.appendChild(kvList(pairs));
  }

  function renderExPair(p) {
    if (!p) { exSummaryCard("No run selected", []); return; }
    const bRun = p.branch && p.branch.run, mRun = p.master && p.master.run;
    const reps = (r) => (r && r.totals_ns ? ` (runs: ${r.totals_ns.map((t) => fmtMs(t / 1e6)).join(", ")})` : "");
    exSummaryCard(p.label, [
      ["new version", el("span", {}, [el("b", { text: NEWN + ": " }), p.btimeout ? toText(p.branch) : fmtMs(p.bms) + reps(p.branch)])],
      ["old version", el("span", {}, [el("b", { text: OLDN + ": " }), p.mtimeout ? toText(p.master) : fmtMs(p.mms) + reps(p.master)])],
      ["speed-up", p.speedup ? (p.comparable ? ratioBadge(p.speedup) : fmtRatio(p.speedup) + " (not comparable: different results)") : "–"],
      ["n, q, generators", `${p.n}, ${p.q}, ${(p.branch || p.master || {}).ngens || "?"}`],
      ["forms found, new", formsText(p.branch) + (p.branch && p.branch.nforms_per_rep ? ` (per run: ${p.branch.nforms_per_rep.join(", ")})` : "")],
      ["forms found, old", formsText(p.master)],
      ["result", p.status === "fewer" ? statusBadge("bad", `${NEWN} finds fewer forms`) : p.status === "more" ? statusBadge("warn", `${NEWN} finds more forms`) : p.status === "ok" ? statusBadge("good", "same number of forms") : p.status],
      ["forms valid", p.invalid ? statusBadge("bad", "a form failed the check") : statusBadge("good", "all returned forms are preserved")],
    ]);
    // phases
    $("x-phase-note").textContent = "Time per phase on the same scale. Hover a segment for its time and share.";
    const cats = [];
    if (bRun) cats.push({ key: "b", label: NEWN, ph: phaseMs(bRun, BRANCH_PH) });
    if (mRun) cats.push({ key: "m", label: OLDN, ph: phaseMs(mRun, OLD_PH) });
    const allKeys = uniq([...BRANCH_PH.filter((k) => k !== "other"), ...OLD_PH.filter((k) => k !== "other"), "other"]);
    Charts.stack($("x-phases"), { categories: cats, segments: segs(allKeys), value: (c, s) => c.ph[s.key] || 0, format: fmtMs, left: 70 });
    // steps
    const box = $("x-steps");
    Charts.clear(box);
    if ((p.branch && p.branch.provisional) || (p.master && p.master.provisional)) {
      box.appendChild(el("div", { class: "empty", text: "Provisional data: the run is still going, so only the median time of this case is known. Phases, steps and per-run times appear once the run has finished." }));
      if (!bRun) return;
    }
    const g = el("div", { class: "grid cols-2" });
    box.appendChild(g);
    const sc = el("div", { class: "card" }, [el("h3", { text: "Scalars" }),
      el("p", { class: "note", text: "Possible scalars per generator from the characteristic polynomials; PreservedFormspace runs once per combination." })]);
    sc.appendChild(kvList(bRun ? bRun.scalars.map((s) => [s.kind, s.ok ? `${s.per_gen.join(" · ")} per generator = ${s.combos} combination${s.combos === 1 ? "" : "s"}, ${fmtMs(s.ns / 1e6)}` : `no scalar possible (${fmtMs(s.ns / 1e6)})`]) : [["–", "no data"]]));
    g.appendChild(sc);
    exSolveCards(g, p.solves);
    box.appendChild(el("div", { style: "margin-top:14px" }, [solveTable(p.solves)]));
  }

  function renderExInt(xi) {
    if (!xi) { exSummaryCard("No run selected", []); return; }
    const r = xi.r;
    const reps = (arr) => (arr ? ` (runs: ${arr.map((t) => fmtMs(t / 1e6)).join(", ")})` : "");
    exSummaryCard(xi.label, [
      ["MatrixIntertwiners", xi.timeout ? toText(r) : fmtMs(xi.mine) + reps(r.totals_ns)],
      ["MeatAxe", (xi.mtx ? fmtMs(xi.mtx) + reps(r.mtx_ns) : r.mtx_timeout_s ? `timeout (> ${r.mtx_timeout_s} s)` : "–") + (r.mtx_from ? ` · not rerun: GAP's code, result from run ${runLabel(r.mtx_from)} on the same input` : "")],
      ["speed-up", xi.speedup ? ratioBadge(xi.speedup) : "–"],
      ["n, q, generators", `${xi.n}, ${xi.q}, ${r.ngens || "?"}`],
      ["module", r.irreducible == null ? "–" : r.irreducible ? (r.abs_irreducible ? "absolutely irreducible" : "irreducible, not absolutely irreducible") : "reducible"],
      ["Hom dimension", r.dim != null ? `${r.dim} (MeatAxe: ${r.mtx_dim})` : "–"],
      ["check", xi.ok == null ? "–" : xi.ok ? statusBadge("good", `same space as the MeatAxe (compared by ${r.check_kind})`) : statusBadge("bad", "differs from the MeatAxe")],
    ]);
    $("x-phase-note").textContent = "Time per phase of MatrixIntertwiners against the MeatAxe, on the same scale.";
    const cats = [];
    if (r.run) cats.push({ key: "mine", label: "MatrixIntertwiners", ph: phaseMs(r.run, INT_PH) });
    if (xi.mtx) cats.push({ key: "mtx", label: "MeatAxe", ph: mtxPhaseMs(r, xi.mtx) });
    Charts.stack($("x-phases"), { categories: cats, segments: segs([...INT_PH, ...MTX_PH.filter((k) => cats.some((c) => c.ph[k] > 0))]), value: (c, s) => c.ph[s.key] || 0, format: fmtMs, left: 130 });
    const box = $("x-steps");
    Charts.clear(box);
    const g = el("div", { class: "grid cols-2" });
    box.appendChild(g);
    const solves = (r.run && r.run.solves) || [];
    exSolveCards(g, solves);
    if (!solves.length) box.appendChild(el("div", { class: "empty", text: xi.timeout ? "The run timed out, so no steps were recorded." : "No steps recorded." }));
  }

  // one card per intertwiner computation, with its kernel trajectory
  function exSolveCards(g, solves) {
    solves.slice(0, 6).forEach((s, i) => {
      const card = el("div", { class: "card" }, [el("h3", { text: `Intertwiner computation ${solves.length > 1 ? i + 1 + " of " + solves.length + " " : ""}(${s.kind})` })]);
      card.appendChild(kvList([
        ["generators", String(s.d)],
        ["element search", s.gcd_exit ? statusBadge("good", "gcd test: no intertwiner exists") : `${s.cyclic ? "cyclic element found" : "no cyclic element: g has " + s.g_blocks + " blocks, h has " + s.h_blocks} after ${s.candidates} candidates (${fmtMs(s.find_cyclic_ns / 1e6)})`],
        ["path", s.path === "single generator" ? "one-generator formula (no random vectors)" : `${s.vectors} random vectors, ${s.conditions} conditions`],
        ["finished by", exitReason(s) + (rejectedOf(s) ? ` after ${rejectedOf(s)} rejected checks` : "")],
        ["result dimension", s.dim != null ? String(s.dim) : "–"],
        ["time", `Frobenius setup ${fmtMs((s.cent_record_ns - s.find_cyclic_ns) / 1e6)} · conditions ${fmtMs(s.cond_ns / 1e6)} · nullspaces ${fmtMs(s.nullspace_ns / 1e6)} · build & verify ${fmtMs(s.verify_ns / 1e6)}`],
      ]));
      const k = s.kernel || [];
      if (k.length > 1) {
        const ch = el("div", { class: "chart", style: "margin-top:10px" });
        card.appendChild(el("p", { class: "note", style: "margin:10px 0 0", text: "Kernel dimension after each condition" }));
        card.appendChild(ch);
        g.appendChild(card);
        Charts.lines(ch, { xTitle: "condition", yTitle: "kernel dim.", height: 170, yMin: 0, series: [{ name: "kernel dimension", color: css("--series-1"), points: k.map((v, j) => ({ x: j + 1, y: v })) }], tipFormat: (v) => String(v), xFormat: (v) => String(v) });
      } else {
        if (k.length === 1) card.appendChild(el("p", { class: "note", style: "margin-top:8px", text: `One condition was enough: kernel dimension ${k[0]}.` }));
        g.appendChild(card);
      }
    });
    if (solves.length > 6) g.appendChild(el("div", { class: "card" }, [el("p", { class: "note", text: `${solves.length - 6} more computations: see the table below.` })]));
  }

  function renderExContext(items, cur, named) {
    const x = state.x;
    const nBox = $("x-ctx-n"), qBox = $("x-ctx-q");
    if (named || !cur) {
      Charts.clear(nBox); Charts.clear(qBox);
      nBox.appendChild(el("div", { class: "empty", text: "Not available for a fixed group." }));
      return;
    }
    const pres = x.suite === "preserved";
    const newOf = (it) => (pres ? it.bms : it.mine), oldOf = (it) => (pres ? it.mms : it.mtx);
    const toNew = (it) => (pres ? it.btimeout : it.timeout);
    const names = pres ? [NEWN, OLDN] : ["MatrixIntertwiners", "MeatAxe"];
    const atQ = items.filter((it) => it.pq === cur.pq), atN = items.filter((it) => it.pn === cur.pn);
    $("x-ctx-n-title").textContent = `Time against n at q = ${cur.q}`;
    $("x-ctx-q-title").textContent = `Time against q at n = ${cur.n}`;
    const mk = (list, xOf) => [
      { name: names[0], color: css("--series-1"), points: list.map((it) => ({ x: xOf(it), y: newOf(it), timeout: toNew(it) })).filter((p) => p.y || p.timeout) },
      { name: names[1], color: css("--series-2"), points: list.map((it) => ({ x: xOf(it), y: oldOf(it) })).filter((p) => p.y) },
    ];
    Charts.lines(nBox, { xlog: true, ylog: true, xTitle: "n", yTitle: "time (ms)", tipFormat: fmtMs, endLabels: true, markX: cur.n, series: mk(atQ, (it) => it.n),
      onClickX: (n) => { const it = atQ.find((y) => y.n === n); if (it) { x.pn = it.pn; renderExplorer(); } } });
    Charts.lines(qBox, { xlog: true, ylog: true, xTitle: "q", yTitle: "time (ms)", tipFormat: fmtMs, endLabels: true, markX: cur.q, series: mk(atN, (it) => it.q),
      onClickX: (q) => { const it = atN.find((y) => y.q === q); if (it) { x.pq = it.pq; renderExplorer(); } } });
  }

  // ------------------------------------------------------------------ cases tab
  function renderCases() {
    const ci = $("cases-int");
    Charts.clear(ci);
    for (const c of CASES) {
      const xs = INTS.filter((x) => x.case === c);
      const ok = xs.filter((x) => x.speedup && x.ok);
      const g = geomean(ok.map((x) => x.speedup));
      const solves = xs.map((x) => x.solve).filter(Boolean);
      const cyc = solves.filter((s) => s.cyclic).length;
      const conds = solves.filter((s) => !s.gcd_exit && s.path !== "single generator").map((s) => s.conditions);
      const info = INT_INFO[c] || { tags: [], text: "" };
      const card = el("div", { class: "card case-card", style: "cursor:pointer", onclick: () => explore("intertwiners", c) }, [
        el("h3", {}, [el("span", { text: c }), el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${divColor(g)}` }), g ? fmtRatio(g) + " vs MeatAxe" : "–"])]),
        el("div", { class: "tag", text: info.tags.join(" · ") }),
        el("p", { text: info.text }),
        el("div", { class: "facts" }, [
          el("span", { class: "badge", text: `cyclic element found in ${solves.length ? Math.round(100 * cyc / solves.length) : 0}% of runs` }),
          conds.length ? el("span", { class: "badge", text: `${(sum(conds) / conds.length).toFixed(1)} conditions on average` }) : null,
          el("span", { class: "badge", text: `${xs.filter((x) => x.timeout).length} timeouts` }),
          xs.some((x) => x.ok === false) ? statusBadge("bad", "wrong results") : null,
        ]),
      ]);
      ci.appendChild(card);
    }
    const cp = $("cases-pres");
    Charts.clear(cp);
    for (const f of FAMS) {
      const ps = GRID.filter((p) => p.fam === f);
      const g = geomean(ps.filter((p) => p.comparable).map((p) => p.speedup));
      const more = ps.filter((p) => p.status === "more").length;
      const solves = ps.flatMap((p) => p.solves);
      const cyc = solves.filter((s) => s.cyclic).length;
      const info = PRES_INFO[f] || { tags: [], text: "" };
      cp.appendChild(el("div", { class: "card case-card", style: "cursor:pointer", onclick: () => explore("preserved", f) }, [
        el("h3", {}, [el("span", { text: f }), el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${divColor(g)}` }), g ? fmtRatio(g) + ` vs ${OLDN}` : "not comparable"])]),
        el("div", { class: "tag", text: info.tags.join(" · ") }),
        el("p", { text: info.text }),
        el("div", { class: "facts" }, [
          el("span", { class: "badge", text: `cyclic element found in ${solves.length ? Math.round(100 * cyc / solves.length) : 0}% of solves` }),
          more ? el("span", { class: "badge", text: `${NEWN} finds more forms in ${more} cases` }) : null,
          ps.some((p) => p.status === "fewer") ? statusBadge("bad", `fewer forms than ${OLDN}`) : null,
        ]),
      ]));
    }
    const nb = $("cases-named");
    Charts.clear(nb);
    const t = el("table");
    const head = ["group", "n", "q", "what it is", NEWN, OLDN, `forms ${NEWN}`, `forms ${OLDN}`, "cyclic?", "conditions", "check"];
    t.appendChild(el("thead", {}, el("tr", {}, head.map((h) => el("th", { text: h })))));
    const tb = el("tbody");
    for (const p of NAMED) {
      const s = p.solves[0];
      const diff = p.status === "more" ? statusBadge("warn", formsText(p.branch)) : p.status === "fewer" ? statusBadge("bad", formsText(p.branch)) : formsText(p.branch);
      tb.appendChild(el("tr", { class: "clickable", onclick: () => explorePair(p) }, [
        el("td", { text: p.pn }), el("td", { class: "num", text: String(p.n) }), el("td", { class: "num", text: String(p.q) }),
        el("td", { text: NAMED_INFO[p.pn] || "", style: "white-space:normal;min-width:260px" }),
        el("td", { class: "num", text: p.btimeout ? "timeout" : fmtMs(p.bms) }), el("td", { class: "num", text: p.mtimeout ? "timeout" : fmtMs(p.mms) }),
        el("td", {}, [diff]), el("td", { text: formsText(p.master) }),
        el("td", { text: p.solves.length ? p.solves.map((x) => (x.gcd_exit ? "gcd" : x.cyclic ? "yes" : `no (${x.g_blocks} blocks)`)).join(", ") : "–" }),
        el("td", { class: "num", text: p.solves.length ? p.solves.map((x) => x.conditions).join(", ") : "–" }),
        el("td", {}, [p.invalid ? statusBadge("bad", "invalid form") : statusBadge("good", "valid")]),
      ]));
    }
    t.appendChild(tb);
    nb.appendChild(t);
  }

  // ------------------------------------------------------------------ all results table
  function tableRows() {
    if (state.tSuite === "preserved") {
      const cols = ["family", "n", "q", `${NEWN} ms`, `${OLDN} ms`, "speed-up", "status", "timed out", `forms ${NEWN}`, `forms ${OLDN}`, "scalar combos", "solves", "cyclic", "conditions", "finished by"];
      const list = state.tOnlyTO ? PAIRS.filter((p) => p.btimeout || p.mtimeout) : PAIRS;
      const rows = list.map((p) => [
        p.fam === "named" ? "named:" + p.pn : p.fam, p.n, p.q,
        p.btimeout ? "timeout" : p.bms, p.mtimeout ? "timeout" : p.mms, p.speedup, p.status,
        p.btimeout && p.mtimeout ? `both (${toText(p.branch)} / ${toText(p.master)})` : p.btimeout ? `${NEWN}: ${toText(p.branch)}` : p.mtimeout ? `${OLDN}: ${toText(p.master)}` : "",
        formsText(p.branch), formsText(p.master),
        p.branch && p.branch.run ? p.branch.run.scalars.map((s) => s.kind[0] + ":" + s.combos).join(" ") : "",
        p.solves.length, p.solves.map((s) => (s.gcd_exit ? "gcd" : s.cyclic ? "yes" : "no")).join(" "),
        p.solves.map((s) => s.conditions).join(" "), p.solves.map(exitReason).join("; "),
      ]);
      return { cols, rows, num: [1, 2, 3, 4, 5, 11], ms: [3, 4], ratio: [5], click: (i) => explorePair(list[i]) };
    }
    const cols = ["case", "n", "q", "MatrixIntertwiners ms", "MeatAxe ms", "speed-up", "timed out", "Hom dim", "module", "cyclic", "blocks g", "candidates", "vectors", "conditions", "finished by", "check"];
    const list = state.tOnlyTO ? INTS.filter((x) => x.timeout) : INTS;
    const rows = list.map((x) => {
      const s = x.solve, r = x.r;
      return [x.case, x.n, x.q, x.timeout ? "timeout" : x.mine, x.mtx, x.speedup, x.timeout ? toText(r) : "", r.dim, r.irreducible == null ? "" : r.irreducible ? (r.abs_irreducible ? "abs. irred." : "irred.") : "reducible",
        s ? (s.gcd_exit ? "gcd" : s.cyclic ? "yes" : "no") : "", s ? s.g_blocks : "", s ? s.candidates : "", s ? s.vectors : "", s ? s.conditions : "", s ? exitReason(s) : "",
        x.ok == null ? "" : x.ok ? "ok" : "WRONG"];
    });
    return { cols, rows, num: [1, 2, 3, 4, 5, 7, 10, 11, 12, 13], ms: [3, 4], ratio: [5], click: (i) => exploreInt(list[i]) };
  }

  function renderTable() {
    const box = $("t-table");
    Charts.clear(box);
    $("t-to").checked = state.tOnlyTO;
    for (const b of $("t-suite").querySelectorAll("button")) b.classList.toggle("active", b.dataset.v === state.tSuite);
    const T = tableRows();
    let idx = T.rows.map((_, i) => i);
    const f = state.tFilter.trim().toLowerCase();
    if (f) {
      const terms = f.split(/\s+/);
      idx = idx.filter((i) => {
        const r = T.rows[i];
        const hay = T.cols.map((c, j) => `${c}=${r[j]}`).join(" ").toLowerCase() + " " + r.join(" ").toLowerCase();
        return terms.every((t) => hay.includes(t));
      });
    }
    if (state.tSort != null && state.tSort < T.cols.length) {
      const j = state.tSort;
      idx.sort((a, b) => {
        let x = T.rows[a][j], y = T.rows[b][j];
        const nx = typeof x === "number", ny = typeof y === "number";
        let c;
        if (nx && ny) c = x - y; else if (nx) c = -1; else if (ny) c = 1; else c = String(x).localeCompare(String(y));
        return state.tAsc ? c : -c;
      });
    }
    const t = el("table");
    t.appendChild(el("thead", {}, el("tr", {}, T.cols.map((c, j) => el("th", {
      class: (T.num.includes(j) ? "num " : "") + (state.tSort === j ? "sorted" + (state.tAsc ? " asc" : "") : ""), text: c,
      onclick: () => { if (state.tSort === j) state.tAsc = !state.tAsc; else { state.tSort = j; state.tAsc = true; } renderTable(); },
    })))));
    const tb = el("tbody");
    for (const i of idx.slice(0, 2000)) {
      const r = T.rows[i];
      tb.appendChild(el("tr", { class: "clickable", onclick: () => T.click(i) }, r.map((v, j) => {
        let txt = v == null ? "–" : String(v);
        if (T.ms.includes(j) && typeof v === "number") txt = fmtMs(v);
        if (T.ratio.includes(j)) txt = typeof v === "number" ? fmtRatio(v) : "–";
        const td = el("td", { class: T.num.includes(j) ? "num" : "", text: txt });
        if (T.ratio.includes(j) && typeof v === "number") { Charts.clear(td); td.appendChild(el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${divColor(v)}` }), txt])); }
        if (v === "WRONG" || v === "fewer" || v === "invalid") { Charts.clear(td); td.appendChild(statusBadge("bad", String(v))); }
        return td;
      })));
    }
    t.appendChild(tb);
    box.appendChild(t);
    if (idx.length > 2000) box.appendChild(el("div", { class: "empty", text: `${idx.length - 2000} more rows hidden; use the filter.` }));
  }

  function downloadCsv() {
    const T = tableRows();
    const esc = (v) => { const s = v == null ? "" : String(v); return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s; };
    const lines = [T.cols.map(esc).join(","), ...T.rows.map((r) => r.map(esc).join(","))];
    const blob = new Blob([lines.join("\n")], { type: "text/csv" });
    const a = el("a", { href: URL.createObjectURL(blob), download: `forms-bench-${state.tSuite}.csv` });
    document.body.appendChild(a); a.click(); a.remove();
  }

  // ------------------------------------------------------------------ method tab
  function renderMethod() {
    const m = $("method");
    Charts.clear(m);
    const P = (t) => el("p", { text: t });
    const H = (t) => el("h3", { text: t });
    const ul = (items) => el("ul", {}, items.map((i) => el("li", {}, typeof i === "string" ? [i] : i)));
    const code = (t) => el("code", { text: t });
    m.appendChild(el("h2", { text: "How the numbers are made" }));
    m.appendChild(P(`Each suite runs in fresh GAP processes (${META.gap || "GAP"}) started by benchmarking/run.py, up to ${META.jobs || "?"} in parallel. Every run measures the working tree (or a commit given with --ref) and, unless left out, master (extracted with git archive into benchmarking/.cache/master). Every run is kept on its own and never merged with other runs (older ones can be marked deprecated with ./run.py --deprecate); the selectors at the top pick the two runs this page compares, and only cases measured in both are shown (now ${NEWV ? vLabel(NEWV) : "the branch"} against ${OLDV ? vLabel(OLDV) : "master"}). MatrixIntertwiners results always come from the new version and are compared with the MeatAxe.`));
    m.appendChild(H("Timing"));
    m.appendChild(ul([
      `Every case runs ${META.reps || "?"} times and the median is shown; a case whose first repetition takes longer than 20 s runs only once (so a large case is one measurement, and the "unstable running time" check cannot see it). Each repetition uses a different, fixed random seed, the same for both versions, and a freshly built group object, so no cached attributes are reused.`,
      "Before each case an untimed warm-up runs over the same field, so one-off costs (field tables, method selection) are not measured.",
      "Times are wall-clock times (NanosecondsSinceEpoch), measured after a full garbage collection.",
      `A case whose repetitions together run longer than ${META.timeout_s || "?"} s (PreservedForms, per version) or ${META.timeout_int_s || "?"} s (MatrixIntertwiners, both methods together) is stopped and shown as a timeout; larger n for the same case and q are then skipped.`,
    ]));
    m.appendChild(H("Inputs"));
    m.appendChild(ul([
      "PreservedForms: the standard generators of each group, conjugated by a random invertible matrix and stored as compressed matrices (ImmutableMatrix). The same matrices go to both versions.",
      ["MatrixIntertwiners: As and Bs as described on the Interesting cases tab. The MeatAxe side is timed as one call of ", code("MTX.BasisModuleHomomorphisms(GModuleByMats(As, F), GModuleByMats(Bs, F))"), " on fresh modules, which includes its irreducibility tests."],
    ]));
    m.appendChild(H("Phases"));
    m.appendChild(P("The package code is not changed. benchmarking/gap/common.g replaces some global functions with wrappers that time the original and record what it did. Package functions call each other through global variables, so the wrappers are used by the unchanged code. Phase times are self times: time spent in a nested wrapped call counts only for the inner phase, so the phases of one run add up to its total. The wrappers add a little overhead to every wrapped call."));
    m.appendChild(ul([
      ["scalars: ", code("ClassicalForms_GeneratorsWithBetterScalarsSesquilinear"), " (same function in both versions); the dashboard shows how many scalars were possible per generator and how many combinations had to be tried."],
      ["find cyclic element: ", code("FORMS_FindCyclicElement"), " and the ", code("FORMS_MinimalPolynomial"), " calls in it; candidates = number of minimal polynomials computed."],
      ["Frobenius setup: the rest of ", code("FORMS_BuildCentRecord"), " (Frobenius normal forms and their inverses)."],
      ["condition matrices: ", code("FORMS_ComputeVecEvaluationsForCent"), ", ", code("FORMS_ComputeConditionMatrixForCent"), " and the remaining time in the solver (for one generator: evaluating the polynomials)."],
      ["nullspaces: ", code("FORMS_NullspaceMat"), " inside the solver; the kernel dimension after each call is recorded (the sparklines)."],
      ["build & verify: ", code("FORMS_ReturnCent"), " (spinning up the result, and checking it after an early exit)."],
      ["filter & quadratic: ", code("FORMS_FilterBilinearForms"), ", ", code("FORMS_FilterUnitaryForms"), ", ", code("ClassicalForms_QuadraticForm(2)"), "."],
      ["master: ", code("MTX.IsIrreducible"), ", ", code("MTX.IsAbsolutelyIrreducible"), ", ", code("MTX.Homomorphisms"), ", the rest of ", code("ClassicalForms_InvariantForms"), " (form extraction) and the quadratic form functions."],
      "other: the rest of the total (group set-up, building form objects, ...).",
    ]));
    m.appendChild(H("Checks"));
    m.appendChild(ul([
      ["Every non-zero form either version returns is checked with ", code("ScalarsOfPreservedForm"), ". Master returns a zero form when there is none; zero forms are not counted."],
      "The two versions can legitimately return different numbers of forms: master needs an irreducible group and returns nothing otherwise (Sp+Sp, some named groups). Such cases are marked n/c (not comparable) in the heatmaps and left out of all speed-up averages.",
      "For MatrixIntertwiners the result is compared with the MeatAxe: same dimension and same span (by rank of the flattened matrices) when the result is small enough, otherwise same dimension only.",
    ]));
    m.appendChild(H("Reproduce"));
    m.appendChild(el("pre", { class: "mono", style: "background:var(--surface-2);padding:10px;border-radius:8px;overflow:auto" }, [
      "cd benchmarking\n./run.py -j 2                      # full grid, new code and master, as on this page\n# ... change lib/, commit ...\n./run.py -j 2 --versions branch    # only the new code; then open Compare versions\n./run.py --only Sp \"S+S\" --n 256   # some families / sizes, merged into this page\n./run.py --ref <commit>            # add an older version to the comparison\nxdg-open site/index.html",
    ]));
    m.appendChild(H("Grids of this run"));
    m.appendChild(P(Object.entries(META.grids || {}).map(([k, v]) => `${k}: ${v.join(", ")}`).join(" · ")));
  }

  // ------------------------------------------------------------------ routing
  // ------------------------------------------------------------------ compare versions (site/history.js)
  // A version is one state of the code: a commit (named in results/labels.json), or one run of a dirty
  // working tree. Every run adds one entry per version it ran; runs are never merged.
  // Change against the baseline = baseline time / version time, so > 1 means the version is faster.
  const VERS = window.BENCH_VERSIONS || [];
  const REG = 1.25;           // a change by more than this factor counts as a regression / improvement
  const MIN_MS = 5;           // ignore cases faster than this in both versions (timer noise)
  const vName = vLabel;
  const vShort = (v) => `${v.name.length > 14 ? v.name.slice(0, 13) + "…" : v.name} ${v.commit.slice(0, 7)}${v.dirty ? "+" : ""} ${runLabel(runOf(v)).replace(/^(\d+ \w+) \d{4}/, "$1")}${v.deprecated ? " (depr.)" : ""}`;
  const phUs = (ph) => { const o = {}; for (const k in ph || {}) o[k] = ph[k] * 1e3; return o; };   // µs -> ns for PH[k].f
  const SHORT = { scalars: "scalars", cyclic: "cyclic el.", setup: "Frobenius", cond: "conditions", nullspace: "nullspaces", verify: "verify", filter: "filter", m_irr: "MTX irred.", m_hom: "MTX hom.", m_inv: "extraction", m_quad: "quadratic", other: "other" };
  const resMap = (v) => v._map || (v._map = new Map(v.results.map((r) => [r.k, r])));
  const famOfKey = (k) => k.split("|")[1];

  // cases of one suite measured in both versions; fields used by summaryHeat / lists
  function pairItems(A, B, pre) {
    const ma = resMap(A), out = [];
    for (const [k, b] of resMap(B)) {
      if (!k.startsWith(pre + "|")) continue;
      const a = ma.get(k);
      if (!a) continue;
      const [, fam, pn, pq] = k.split("|");
      const isNamed = fam === "named";
      const it = { k, a, b, fam: isNamed ? "named:" + pn : fam, isNamed, pn: isNamed ? pn : +pn, pq: +pq, n: b.n || a.n, q: b.q || a.q,
        ta: a.t, tb: b.t, toA: !!a.to, toB: !!b.to, to: !!(a.to || b.to),
        resultChanged: !a.to && !b.to && a.f !== b.f, badB: !!b.bad && !a.bad };
      it.label = isNamed ? `${pn} (named group)` : `${fam}  n=${it.n} q=${it.q}`;
      if (it.ta && it.tb) it.change = it.ta / it.tb;
      // noise reference: master (same run) for PreservedForms, the MeatAxe for MatrixIntertwiners
      const ra = pre === "p" ? a.ref : a.m, rb = pre === "p" ? b.ref : b.m;
      if (ra && rb && a.run !== b.run) it.ref = ra / rb;
      it.big = it.ta != null && it.tb != null && Math.max(it.ta, it.tb) >= MIN_MS;
      it.speedup = it.big ? it.change : null; it.ok = it.big && !it.to; it.timeout = it.to;
      out.push(it);
    }
    return out;
  }
  const corrOf = (x) => (x.ref ? x.change / x.ref : x.change);

  function renderCompare() {
    const box = $("cmp-body");
    Charts.clear(box);
    for (const id of ["cmp-base", "cmp-detail"]) Charts.clear($(id));
    if (VERS.length < 2) {
      box.appendChild(el("div", { class: "card prose" }, [
        el("p", { text: `${VERS.length === 1 ? "Only one run of one version of the code exists" : "Nothing has been benchmarked"} so far. Every ./run.py adds one entry per version it ran (a commit, or a working tree with uncommitted lib/ changes).` }),
        el("p", { text: "Typical use: commit, ./run.py --versions branch (master is reused), and repeat after every change. Older commits can be added with ./run.py --ref <commit>." }),
      ]));
      return;
    }
    const pres = (state.cmpSuite || "preserved") === "preserved", pre = pres ? "p" : "i";
    const inSuite = VERS.filter((v) => v.results.some((r) => r.k.startsWith(pre + "|")));
    if (!state.cv) {
      const live = VERS.filter((v) => !v.deprecated);
      const pool = live.length ? live : VERS;
      const branches = pool.filter((v) => v.role === "branch");
      const det = branches[branches.length - 1] || pool[pool.length - 1];
      const base = pool.find((v) => v.role === "master" && runOf(v) === runOf(det)) || pool.find((v) => v.role === "master") || VERS[0];
      const hide = {};
      for (const v of VERS) if (v.deprecated) hide[v.id] = true;   // deprecated runs: listed, unticked
      state.cv = { base: base.id, detail: det.id, hide, dim: "family" };
    }
    const cv = state.cv;
    const byId = (id) => VERS.find((v) => v.id === id);
    let base = byId(cv.base);
    if (!base || !inSuite.includes(base)) base = inSuite[0];
    if (!base) { box.appendChild(el("p", { class: "lead", text: "No version has results for this suite." })); return; }
    cv.base = base.id;
    const shown = inSuite.filter((v) => !cv.hide[v.id]);
    let det = byId(cv.detail);
    if (!det || det === base || !inSuite.includes(det)) det = shown.filter((v) => v !== base).pop() || inSuite.find((v) => v !== base);
    if (det) cv.detail = det.id;
    for (const v of inSuite) {
      $("cmp-base").appendChild(el("option", { value: v.id, text: vName(v) }));
      if (v !== base) $("cmp-detail").appendChild(el("option", { value: v.id, text: vName(v) }));
    }
    $("cmp-base").value = base.id; if (det) $("cmp-detail").value = det.id;

    // ---- the versions
    box.appendChild(el("h2", { text: "Versions" }));
    box.appendChild(el("p", { class: "lead", text: "One row per benchmark run of a version of the code, oldest run first; runs are never merged. Every comparison uses only the cases both runs measured. Deprecated runs (./run.py --deprecate) start unticked. Names come from results/labels.json (./run.py --label sets them)." }));
    const vt = el("table");
    const vhead = [["show", "Include this version in the charts."], ["version", "Name and commit. +dirty: a run of the working tree with uncommitted lib/ changes; every such run is its own version."],
      ["commit date", ""], ["commit message", ""], ["cases", "Cases of this suite measured for this version."], ["vs baseline", "Geometric mean of baseline time / version time over the cases both have (≥ 5 ms, no timeout). Above 1× the version is faster."], ["run", "The benchmark run (results/run-<date>.json). Deprecated runs are kept for reference only."]];
    vt.appendChild(el("thead", {}, el("tr", {}, vhead.map(([h, help], i) => {
      const th = el("th", { class: i === 4 || i === 5 ? "num" : "", text: h });
      if (help) { th.classList.add("has-help"); th.setAttribute("tabindex", "0"); Charts.attachTooltip(th, () => ({ title: h, note: [help] })); }
      return th;
    }))));
    const vtb = el("tbody");
    const overall = {};
    for (const v of inSuite) {
      const xs = v === base ? [] : pairItems(base, v, pre).filter((x) => x.ok);
      overall[v.id] = { g: geomean(xs.map((x) => x.change)), n: xs.length };
      const cb = el("input", { type: "checkbox" });
      cb.checked = !cv.hide[v.id];
      cb.addEventListener("change", () => { cv.hide[v.id] = !cb.checked; renderCompare(); });
      vtb.appendChild(el("tr", {}, [
        el("td", {}, [cb]),
        el("td", {}, [el("b", { text: v.name }), el("span", { class: "mono", text: ` ${v.commit.slice(0, 7)}${v.dirty ? "+dirty" : ""}` }), v === base ? el("span", { class: "badge", style: "margin-left:6px", text: "baseline" }) : null]),
        el("td", { text: (v.commit_date || "").slice(0, 10) }),
        el("td", { text: (v.subject || "").length > 70 ? v.subject.slice(0, 69) + "…" : v.subject || "", title: v.subject || "" }),
        el("td", { class: "num", text: String(v.results.filter((r) => r.k.startsWith(pre + "|")).length) }),
        el("td", { class: "num" }, [v === base ? "–" : overall[v.id].g ? ratioBadge(overall[v.id].g) : "–"]),
        el("td", {}, [el("span", { class: "mono", text: runLabel(runOf(v)) }), v.deprecated ? el("span", { class: "badge", style: "margin-left:6px", title: v.deprecated, text: "deprecated" }) : null]),
      ]));
    }
    vt.appendChild(vtb);
    box.appendChild(el("div", { class: "table-wrap" }, [vt]));
    const others = shown.filter((v) => v !== base);
    if (!others.length) {
      box.appendChild(el("p", { class: "lead", text: inSuite.length < 2 ? `Only one version has ${pres ? "PreservedForms" : "MatrixIntertwiners"} results so far; the next ./run.py of another version adds a second.` : "Tick at least one version besides the baseline." }));
      return;
    }

    // ---- overall
    box.appendChild(el("h2", { text: `Against the baseline (${vName(base)})` }));
    const grid = el("div", { class: "grid cols-2" });
    box.appendChild(grid);
    const card = (title, note) => { const ch = el("div", { class: "chart" }); grid.appendChild(el("div", { class: "card" }, [el("h3", { text: title }), note ? el("p", { class: "note", text: note }) : null, ch])); return ch; };
    Charts.ratioBars(card("All cases", "Geometric mean of baseline time / version time over the cases both versions have. Click a bar for the details below."), {
      items: others.map((v) => ({ label: vShort(v), value: overall[v.id].g, note: `${overall[v.id].n} cases`, onClick: () => { cv.detail = v.id; renderCompare(); } })),
      goodLabel: "faster than baseline →", badLabel: "← slower", colorGood: css("--div-b4"), colorBad: css("--div-r4"), left: 150,
    });
    // phases: summed time per phase over the cases both have, baseline / version
    const keys = pres ? uniq([...BRANCH_PH, ...MASTER_PH]) : INT_PH;
    const phaseTot = (A, B) => {
      const xs = pairItems(A, B, pre).filter((x) => x.ok && x.a.ph && x.b.ph);
      const tot = (side) => {
        const o = {}; let all = 0;
        for (const k of keys) o[k] = 0;
        for (const x of xs) {
          const ph = phUs(x[side].ph);
          for (const k of keys) if (k !== "other") o[k] += PH[k].f(ph) / 1e6;
          all += x[side].rt / 1e3;
        }
        o.other = Math.max(0, all - sum(keys.filter((k) => k !== "other").map((k) => o[k])));
        o.all = all;
        return o;
      };
      return { a: tot("a"), b: tot("b"), n: xs.length };
    };
    const pts = {};
    for (const v of others) pts[v.id] = phaseTot(base, v);
    const usedKeys = keys.filter((k) => others.some((v) => pts[v.id].a[k] > 0.05 || pts[v.id].b[k] > 0.05));
    Charts.heatmap(card("Per phase", "Summed time of each step over the cases both versions have, baseline / version. Grey: the step does not exist in one of the two versions (e.g. master against the new code)."), {
      rows: others.map((v) => ({ key: v.id, label: vShort(v) })), cols: usedKeys.map((k) => ({ key: k, label: SHORT[k] || k })), left: 150, cellH: 24, maxCellW: 80,
      cell: (r, c) => {
        const P = pts[r.key], a = P.a[c.key], b = P.b[c.key];
        const tip = { title: `${PH[c.key].label}: ${vName(byId(r.key))}`, rows: [{ label: "baseline", value: fmtMs(a) + ` (${(100 * a / (P.a.all || 1)).toFixed(0)}%)` }, { label: "this version", value: fmtMs(b) + ` (${(100 * b / (P.b.all || 1)).toFixed(0)}%)` }, { label: "cases", value: String(P.n) }], note: [PH[c.key].help || ""] };
        if (!(a > 0.05) || !(b > 0.05)) return { fill: css("--mid"), text: "–", textColor: css("--text-secondary"), tooltip: tip };
        const g = a / b, fill = divColor(g);
        return { fill, text: fmtRatio(g), textColor: inkOn(fill), tooltip: tip, onClick: () => { cv.detail = r.key; renderCompare(); } };
      },
    });
    const lg = el("div", { style: "margin-top:8px" });
    box.appendChild(lg);
    divLegend(lg, "faster than baseline", "slower than baseline");

    // ---- breakdown by family / n / q
    const dims = { family: ["family", (x) => (x.isNamed ? "named" : x.fam)], n: ["n", (x) => (x.isNamed ? null : x.pn)], q: ["q", (x) => (x.isNamed ? null : x.pq)] };
    const [dimName, dimOf] = dims[cv.dim] || dims.family;
    const seg = el("span", { class: "seg" }, Object.keys(dims).map((d) => el("button", { type: "button", class: d === cv.dim ? "active" : "", text: d === "family" ? (pres ? "group family" : "input case") : d, onclick: () => { cv.dim = d; renderCompare(); } })));
    box.appendChild(el("h2", {}, ["By ", seg]));
    box.appendChild(el("p", { class: "lead", text: "Each cell: geometric mean of baseline time / version time over the cases of that column both versions have. Hover for the number of cases and the noise reference, click to open the details." }));
    const perV = {};
    for (const v of others) perV[v.id] = pairItems(base, v, pre).filter((x) => dimOf(x) != null);
    const colKeys = uniq(others.flatMap((v) => perV[v.id].map(dimOf)));
    if (cv.dim === "family") colKeys.sort((a, b) => (pres ? FAMS : CASES).indexOf(a) - (pres ? FAMS : CASES).indexOf(b)); else colKeys.sort(byNum);
    const hmBox = el("div", { class: "card" }, [el("div", { class: "chart" })]);
    box.appendChild(hmBox);
    Charts.heatmap(hmBox.firstChild, {
      rows: others.map((v) => ({ key: v.id, label: vShort(v) })), cols: colKeys.map((c) => ({ key: c, label: String(c) })), left: 150, cellH: 26, xTitle: dimName,
      cell: (r, c) => {
        const xs = perV[r.key].filter((x) => dimOf(x) === c);
        if (!xs.length) return null;
        const ok = xs.filter((x) => x.ok), g = geomean(ok.map((x) => x.change));
        const refs = ok.filter((x) => x.ref), gr = geomean(refs.map((x) => x.ref));
        const diff = xs.filter((x) => x.resultChanged || x.badB).length;
        const tip = { title: `${vName(byId(r.key))}, ${dimName} = ${c}`, rows: [
          { label: "change (geo. mean)", value: fmtRatio(g) },
          { label: "cases", value: `${ok.length} of ${xs.length}` },
          { label: "noise reference", value: gr ? fmtRatio(gr) + ` (${pres ? "master" : "MeatAxe"}, ${refs.length} cases)` : "–" },
          { label: "slower / faster > 1.25×", value: `${ok.filter((x) => corrOf(x) < 1 / REG).length} / ${ok.filter((x) => corrOf(x) > REG).length}` },
        ], note: [].concat(diff ? [`${diff} case(s) with a different result`] : [], gr ? ["Noise reference: the same change for code that did not change, measured in the same runs. Far from 1× means the runs differ in speed, not the code."] : []) };
        const onClick = () => { cv.detail = r.key; renderCompare(); };
        if (g == null) return { hatch: true, text: xs.some((x) => x.to) ? "T/O" : "–", tooltip: tip, onClick };
        const fill = divColor(g);
        return { fill, text: fmtRatio(g), textColor: inkOn(fill), tooltip: tip, onClick, outline: diff > 0, outlineColor: css("--critical") };
      },
    });
    const lg2 = el("div", { style: "margin-top:8px" });
    box.appendChild(lg2);
    divLegend(lg2, "faster than baseline", "slower than baseline");

    // ---- results that differ from the baseline
    const diffs = others.flatMap((v) => perV[v.id].length ? pairItems(base, v, pre).filter((x) => x.resultChanged || x.badB).map((x) => ({ v, x })) : []);
    const fb = el("div", { class: "grid cols-2", style: "margin-top:14px" });
    box.appendChild(fb);
    findingCard(fb, { title: "Different results than the baseline", count: diffs.length,
      why: pres ? "Number of forms differs from the baseline, or a form failed the check. Between master and the new code this is expected for reducible groups (master finds nothing); between two versions of the new code it is a bug or a randomised result." : "Dimension of the intertwiner space differs from the baseline, or the check against the MeatAxe failed.",
      items: diffs.map(({ v, x }) => ({ title: `${x.label}`, meta: `${vName(v)}: ${pres ? "forms" : "dim"} ${x.a.f} → ${x.b.f}${x.badB ? " · CHECK FAILED" : ""}`, value: "", onClick: () => (x.isNamed ? explore("preserved", x.fam) : explore(pres ? "preserved" : "intertwiners", x.fam, x.pn, x.pq)) })),
      emptyText: "All shown versions return the same results as the baseline.", emptyGood: true, max: 12 });

    // ---- detail: baseline against one version
    if (det) renderCompareDetail(box, base, det, pres, pre);
  }

  function renderCompareDetail(box, A, B, pres, pre) {
    const refName = pres ? "master" : "MeatAxe";
    box.appendChild(el("h2", { text: `Details: ${vName(A)} → ${vName(B)}` }));
    box.appendChild(el("p", { class: "lead", text: "Pick the version with \"Details for\" above, or click a bar or cell. Corrected = change divided by the noise reference of the same case (only when both were measured in different runs that also measured the reference)." }));
    const items = pairItems(A, B, pre);
    if (!items.length) { box.appendChild(el("p", { class: "lead", text: "These two versions have no cases in common for this suite." })); return; }
    const timed = items.filter((x) => x.ok);
    const gC = geomean(timed.map((x) => x.change));
    const refs = timed.filter((x) => x.ref), gR = geomean(refs.map((x) => x.ref));
    const regs = timed.filter((x) => corrOf(x) < 1 / REG).sort((a, b) => corrOf(a) - corrOf(b));
    const imps = timed.filter((x) => corrOf(x) > REG).sort((a, b) => corrOf(b) - corrOf(a));
    const changed = items.filter((x) => x.resultChanged || x.badB);
    const toNew = items.filter((x) => x.toB && !x.toA), toGone = items.filter((x) => x.toA && !x.toB);
    const k = el("div", { class: "grid kpis" });
    box.appendChild(k);
    k.appendChild(kpi("Cases in both", String(items.length), `${timed.length} take ≥ ${MIN_MS} ms and finished in both; only these enter the averages`));
    k.appendChild(kpi("Change", gC ? fmtRatio(gC) : "–", "geometric mean of baseline time / version time"));
    k.appendChild(kpi(`Noise reference (${refName})`, gR ? fmtRatio(gR) : "–", refs.length ? `the same ratio for ${refName}, ${refs.length} cases` : `no ${refName} measurements from the runs of both versions`));
    k.appendChild(kpi("Regressions / improvements", `${regs.length} / ${imps.length}`, `cases more than ${REG}× slower / faster (corrected where possible)`, regs.length ? ["warn", `${regs.length} slower`] : ["good", "no regressions"]));
    k.appendChild(kpi("Different results", String(changed.length), pres ? "number of forms changed, or a form failed the check" : "intertwiner dimension changed, or the check failed", changed.length ? ["bad", "check these"] : ["good", "same results"]));

    const groups = uniq(items.map((x) => (x.isNamed ? "named" : x.fam)));
    const rows = groups.map((g) => {
      const xs = items.filter((x) => (x.isNamed ? "named" : x.fam) === g), t = xs.filter((x) => x.ok);
      return { key: g, xs, n: xs.length, nt: t.length, g: geomean(t.map((x) => x.change)), r: geomean(t.filter((x) => x.ref).map((x) => x.ref)),
        reg: t.filter((x) => corrOf(x) < 1 / REG).length, imp: t.filter((x) => corrOf(x) > REG).length, diff: xs.filter((x) => x.resultChanged || x.badB).length,
        to: `${xs.filter((x) => x.toA).length} → ${xs.filter((x) => x.toB).length}` };
    });
    const tw = el("div", { class: "table-wrap", style: "margin-top:14px" });
    tw.dataset.key = "cmp-table";
    box.appendChild(tw);
    summaryTable(tw, [
      { label: pres ? "family" : "case", get: (r) => r.key },
      { label: "change", num: true, get: (r) => ratioBadge(r.g), title: "Geometric mean of baseline time / version time." },
      { label: `${refName} change`, num: true, get: (r) => fmtRatio(r.r), title: "The same ratio for the reference code, measured in the same runs: noise." },
      { label: "cases", num: true, get: (r) => `${r.nt} of ${r.n}`, title: "Timed cases (≥ 5 ms, no timeout) of all common cases." },
      { label: "faster / slower", num: true, get: (r) => (r.reg ? statusBadge("warn", `${r.imp} / ${r.reg}`) : `${r.imp} / ${r.reg}`), title: `Cases more than ${REG}× faster / slower (corrected where possible).` },
      { label: "different results", num: true, get: (r) => (r.diff ? statusBadge("bad", String(r.diff)) : "0"), title: "Cases whose result (forms / dimension) differs." },
      { label: "timeouts", num: true, get: (r) => r.to, title: "Timeouts in the baseline → in this version." },
    ], rows, (panel, r) => {
      const ul = el("ul", { class: "highlight-list" });
      for (const x of [...r.xs].sort((a, b) => (corrOf(a) || 1) - (corrOf(b) || 1))) {
        ul.appendChild(el("li", { tabindex: 0, onclick: () => (x.isNamed ? explore("preserved", x.fam) : explore(pres ? "preserved" : "intertwiners", x.fam, x.pn, x.pq)) }, [
          el("div", {}, [el("div", { text: x.label }), el("div", { class: "meta", text: `${fmtMs(x.ta)} → ${fmtMs(x.tb)}${x.ref ? ` · ${refName} ${fmtRatio(x.ref)}` : ""}${x.resultChanged ? ` · result ${x.a.f} → ${x.b.f}` : ""}${x.to ? " · timeout" : ""}` })]),
          el("div", { class: "pill-ratio", text: x.ok ? fasterText(corrOf(x)) : "" }),
        ]));
      }
      panel.appendChild(ul);
    });
    const fb = el("div", { class: "grid cols-2", style: "margin-top:14px" });
    box.appendChild(fb);
    const go2 = (x) => () => (x.isNamed ? explore("preserved", x.fam) : explore(pres ? "preserved" : "intertwiners", x.fam, x.pn, x.pq));
    const line = (x) => ({ title: x.label, meta: `${fmtMs(x.ta)} → ${fmtMs(x.tb)}${x.ref ? ` · ${refName} ${fmtRatio(x.ref)}` : ""}`, value: fasterText(corrOf(x)), onClick: go2(x) });
    findingCard(fb, { title: "Largest regressions", count: regs.length, why: `Cases more than ${REG}× slower than the baseline. Click to open the case in the explorer (which shows the current dashboard run).`, items: regs.map(line), emptyText: "No case got slower.", emptyGood: true });
    findingCard(fb, { title: "Largest improvements", count: imps.length, why: `Cases more than ${REG}× faster than the baseline.`, items: imps.map(line), emptyText: "No case got clearly faster." });
    findingCard(fb, { title: "Timeouts gained or lost", count: toNew.length + toGone.length, why: "Cases that timed out for only one of the two versions. Check the timeouts of the runs before reading too much into it.",
      items: toNew.map((x) => ({ title: x.label, meta: `baseline ${fmtMs(x.ta)}, now timeout`, value: "new", onClick: go2(x) })).concat(toGone.map((x) => ({ title: x.label, meta: `timeout before, now ${fmtMs(x.tb)}`, value: "fixed", onClick: go2(x) }))),
      emptyText: "The same cases time out in both.", emptyGood: true });
  }

  const renderers = { overview: renderOverview, pres: renderPresOverview, int: renderIntOverview, explore: renderExplorer, cases: renderCases, table: renderTable, compare: renderCompare, method: renderMethod };
  // browser history: every tab switch and every case opened in the explorer is one entry, so the
  // back button returns to the previous tab or case. While restoring an entry nothing is pushed.
  let restoring = false, firstNav = true;
  function navHash(h) {
    if (location.hash === h) return;
    if (restoring || firstNav) history.replaceState(null, "", h);
    else history.pushState(null, "", h);
  }
  function stateFromHash() {
    const parts = location.hash.replace("#", "").split("/").map(decodeURIComponent);
    if (parts[0] === "explore" && parts.length >= 3) state.x = { suite: parts[1], fam: parts[2], pn: parts[3] ? (isNaN(+parts[3]) ? parts[3] : +parts[3]) : null, pq: parts[4] ? +parts[4] : null };
    return renderers[parts[0]] ? parts[0] : "overview";
  }
  function go(tab) {
    state.tab = tab;
    for (const b of document.querySelectorAll("#tabs button")) b.classList.toggle("active", b.dataset.tab === tab);
    for (const s of document.querySelectorAll("section.tab")) s.classList.toggle("active", s.id === "tab-" + tab);
    // the explorer writes its own entry with the case in it (renderExplorer)
    if (tab !== "explore") navHash("#" + tab);
    Charts.tooltip.hide();
    renderers[tab]();
    window.scrollTo({ top: 0 });
  }

  function init() {
    // theme
    const saved = localStorage.getItem("forms-bench-theme");
    const dark = saved ? saved === "dark" : window.matchMedia("(prefers-color-scheme: dark)").matches;
    document.documentElement.dataset.theme = dark ? "dark" : "light";
    $("theme-toggle").addEventListener("click", () => {
      const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
      document.documentElement.dataset.theme = next;
      localStorage.setItem("forms-bench-theme", next);
      renderers[state.tab]();
    });
    pickVersions();
    buildModel();
    renderHeader();
    // which two versions the whole dashboard compares
    const pickChanged = () => {
      const byId = (id) => VERSIONS.find((v) => v.id === id);
      NEWV = byId($("v-new").value) || NEWV;
      OLDV = byId($("v-old").value) || OLDV;
      try { localStorage.setItem("forms-bench-versions", JSON.stringify({ n: NEWV.id, o: OLDV && OLDV.id })); } catch (e) { /* file:// may forbid it */ }
      setNames();
      buildModel();
      state.x = null;
      state.sumOpen = {};
      renderHeader();
      renderers[state.tab]();
    };
    if (VERSIONS && VERSIONS.length > 1) {
      $("v-new").addEventListener("change", pickChanged);
      $("v-old").addEventListener("change", pickChanged);
      $("v-swap").addEventListener("click", () => { const a = $("v-new").value; $("v-new").value = $("v-old").value; $("v-old").value = a; pickChanged(); });
    }
    $("t-to").addEventListener("change", (e) => { state.tOnlyTO = e.target.checked; renderTable(); });
    for (const b of document.querySelectorAll("#tabs button")) b.addEventListener("click", () => go(b.dataset.tab));
    $("x-gap-toggle").addEventListener("click", () => {
      const box = $("x-gap");
      box.hidden = !box.hidden;
      $("x-gap-toggle").setAttribute("aria-expanded", box.hidden ? "false" : "true");
    });
    for (const cb of document.querySelectorAll(".ph-big")) {
      cb.addEventListener("change", (e) => {
        state.phBig = e.target.checked;
        for (const c of document.querySelectorAll(".ph-big")) c.checked = state.phBig;
        renderers[state.tab]();
      });
    }
    $("x-gap-copy").addEventListener("click", () => copyText($("x-gap-code").textContent, $("x-gap-copy")));
    $("x-fam").addEventListener("change", (e) => { state.x.fam = e.target.value; renderExplorer(); });
    $("x-n").addEventListener("change", (e) => { state.x.pn = +e.target.value; renderExplorer(); });
    $("x-q").addEventListener("change", (e) => { state.x.pq = +e.target.value; renderExplorer(); });
    for (const b of $("x-suite").querySelectorAll("button")) {
      b.addEventListener("click", () => {
        if (state.x.suite === b.dataset.v) return;
        state.x = { suite: b.dataset.v, fam: b.dataset.v === "preserved" ? FAMS[0] : CASES[0], pn: null, pq: null };
        renderExplorer();
      });
    }
    segInit("cmp-suite", "cmpSuite", () => renderCompare());
    $("cmp-base").addEventListener("change", (e) => { if (state.cv) { state.cv.base = e.target.value; renderCompare(); } });
    $("cmp-detail").addEventListener("change", (e) => { if (state.cv) { state.cv.detail = e.target.value; renderCompare(); } });
    segInit("t-suite", "tSuite", () => { state.tSort = null; renderTable(); });
    $("t-filter").addEventListener("input", (e) => { state.tFilter = e.target.value; renderTable(); });
    $("t-csv").addEventListener("click", downloadCsv);
    let rt = null;
    window.addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(() => renderers[state.tab](), 150); });
    // #explore/<suite>/<family or case>/<n>/<q> opens one run directly (links can be shared)
    go(stateFromHash());
    firstNav = false;
    window.addEventListener("popstate", () => {
      restoring = true;
      try { go(stateFromHash()); } finally { restoring = false; }
    });
    // explorer: arrow keys step through n (left / right) and q (up / down)
    document.addEventListener("keydown", (e) => {
      if (state.tab !== "explore" || !state.x || e.altKey || e.ctrlKey || e.metaKey) return;
      const t = e.target && e.target.tagName;
      if (t === "INPUT" || t === "SELECT" || t === "TEXTAREA") return;
      const dim = e.key === "ArrowLeft" || e.key === "ArrowRight" ? "pn" : e.key === "ArrowUp" || e.key === "ArrowDown" ? "pq" : null;
      if (!dim || (state.x.fam || "").startsWith("named:")) return;
      const items = exItems();
      const other = dim === "pn" ? "pq" : "pn";
      const vals = uniq(items.filter((it) => it[other] === state.x[other]).map((it) => it[dim])).sort(byNum);
      const i = vals.indexOf(state.x[dim]);
      const j = i + (e.key === "ArrowRight" || e.key === "ArrowDown" ? 1 : -1);
      if (i < 0 || j < 0 || j >= vals.length) return;
      e.preventDefault();
      state.x[dim] = vals[j];
      renderExplorer();
    });
  }
  init();
})();
