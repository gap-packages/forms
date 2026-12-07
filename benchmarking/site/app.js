// Benchmark dashboard for the forms package. Reads window.BENCH_DATA (data.js).
"use strict";

(() => {
  const DATA = window.BENCH_DATA || { meta: {}, results: [] };
  const META = DATA.meta || {};
  const css = Charts.cssVar;
  const $ = (id) => (typeof id === "string" ? document.getElementById(id) : id);   // also accepts a node

  // ------------------------------------------------------------------ texts
  // How each input is constructed (gap/common.g). Only the construction: what the algorithm meets on it
  // (Frobenius blocks of the element it used) is shown in the explorer (blockCharts).
  const CONJ = "Bs: the As conjugated by one random invertible matrix.";
  const INT_INFO = {
    "random": { tags: ["2 generators", "Bs conjugate"], text: `As: 2 random invertible n×n matrices over GF(q). ${CONJ}` },
    "random k=5": { tags: ["5 generators", "Bs conjugate"], text: `As: 5 random invertible n×n matrices over GF(q). ${CONJ}` },
    "single": { tags: ["1 generator", "Bs conjugate"], text: `As: 1 random invertible n×n matrix over GF(q). ${CONJ}` },
    "non-isomorphic": { tags: ["2 generators", "Bs independent"], text: "As: 2 random invertible n×n matrices over GF(q). Bs: 2 further random invertible n×n matrices, chosen independently of the As." },
    "S+T": { tags: ["2 generators", "Bs conjugate"], text: `As: 2 matrices diag(X, Y), with X, Y random invertible (n/2)×(n/2) matrices, new ones for each generator. ${CONJ}` },
    "non-split": { tags: ["2 generators", "Bs conjugate"], text: `As: 2 block upper triangular matrices [[X, Z], [0, Y]], with X, Y random invertible (n/2)×(n/2) matrices and Z a random (n/2)×(n/2) matrix, new ones for each generator. ${CONJ}` },
    "S+S": { tags: ["2 generators", "Bs conjugate", "even n"], text: `As: 2 matrices diag(X, X), with X a random invertible (n/2)×(n/2) matrix, a new one for each generator. ${CONJ}` },
    "S^4": { tags: ["2 generators", "Bs conjugate", "n divisible by 4"], text: `As: 2 matrices diag(X, X, X, X), with X a random invertible (n/4)×(n/4) matrix, a new one for each generator. ${CONJ}` },
    "regular C2^k": { tags: ["k = log₂ n generators", "Bs conjugate", "n a power of 2"], text: `As: the permutation matrices of the k = log₂ n permutations x ↦ x XOR 2^(i−1) (i = 1, …, k) of {0, …, n−1}, conjugated by a random invertible matrix. ${CONJ}` },
    "perm S_n": { tags: ["2 generators", "Bs conjugate"], text: `As: the permutation matrices of (1,2) and of the n-cycle (1,2,…,n), conjugated by a random invertible matrix. ${CONJ}` },
    "dihedral": { tags: ["2 generators", "Bs conjugate"], text: `As: the permutation matrices of the n-cycle (1,2,…,n) and of the reflection i ↦ n+1−i, conjugated by a random invertible matrix. ${CONJ}` },
    "non-abs. irred.": { tags: ["2 generators", "Bs conjugate", "even n, q² ≤ 2¹⁶"], text: `As: 2 random invertible (n/2)×(n/2) matrices over GF(q²), each written as an n×n matrix over GF(q) (BlownUpMat with respect to a basis of GF(q²) over GF(q)). ${CONJ}` },
    "tensor 2 x m": { tags: ["4 generators", "Bs conjugate", "even n"], text: `As: A⊗I for 2 random invertible 2×2 matrices A, and I⊗B for 2 random invertible (n/2)×(n/2) matrices B (Kronecker products). ${CONJ}` },
    "Sp dual": { tags: ["GAP's generators", "Bs inverse transposes", "even n"], text: "As: GAP's generators of Sp(n, q), conjugated by a random invertible matrix. Bs: the inverse transposes of the As." },
    "SL dual": { tags: ["GAP's generators", "Bs inverse transposes"], text: "As: GAP's generators of SL(n, q), conjugated by a random invertible matrix. Bs: the inverse transposes of the As." },
  };
  const PCONJ = "All generators are conjugated by one random invertible matrix.";
  const PRES_INFO = {
    "Sp": { tags: ["GAP's Sp(n, q)", "even n"], text: `GAP's generators of Sp(n, q). ${PCONJ}` },
    "SO+": { tags: ["GAP's SO(1, n, q)", "even n"], text: `GAP's generators of SO(1, n, q) (plus type). ${PCONJ}` },
    "SO-": { tags: ["GAP's SO(-1, n, q)", "even n"], text: `GAP's generators of SO(-1, n, q) (minus type). ${PCONJ}` },
    "SO odd": { tags: ["GAP's SO(n+1, q)", "odd q"], text: `GAP's generators of SO(n+1, q) for even grid value n, so the dimension is odd (the row label shows the real dimension). Only odd q. ${PCONJ}` },
    "SU": { tags: ["GAP's SU(n, √q)", "square q"], text: `GAP's generators of SU(n, √q), matrices over GF(q). Only square q. ${PCONJ}` },
    "CSp": { tags: ["Sp(n, q) + 1 diagonal matrix", "even n, q > 2"], text: `GAP's generators of Sp(n, q) and the diagonal matrix diag(z, …, z, 1, …, 1) with n/2 entries z, a primitive element of GF(q), and n/2 entries 1. ${PCONJ}` },
    "SL": { tags: ["GAP's SL(n, q)"], text: `GAP's generators of SL(n, q). ${PCONJ}` },
    "Sp+Sp": { tags: ["2 × Sp(n/2, q)", "n divisible by 4"], text: `The matrices diag(g, I) and diag(I, h), with g and h GAP's generators of Sp(n/2, q) and I the identity of size n/2. ${PCONJ}` },
    "Sp2xSp": { tags: ["Sp(2, q) and Sp(n/2, q)", "n divisible by 4"], text: `The Kronecker products g⊗I and I⊗h, with g GAP's generators of Sp(2, q), h GAP's generators of Sp(n/2, q) and I identity matrices. ${PCONJ}` },
  };
  const NAMED_INFO = {
    G1: "Explicit generators in tst/interesting_groups.g: a subgroup of Sp(10, 5⁴).",
    G2: "Explicit generators in tst/interesting_groups.g: a subgroup of U(4, 5⁴).",
    G3: "Explicit generators in tst/interesting_groups.g: a subgroup of Ω(7, 5²).",
    G4: "Explicit generators in tst/interesting_groups.g: a subgroup of O⁺(14, 7).",
    G5: "Explicit generators in tst/interesting_groups.g: a subgroup of O⁻(14, 11²).",
    G6: "Explicit generators in tst/interesting_groups.g: a subgroup of U(10, 2⁸).",
    G7: "Explicit generators in tst/interesting_groups.g: a subgroup of U(10, 2⁸).",
    G8: "Explicit generators in tst/interesting_groups.g: a subgroup of U(10, 2⁸).",
    G9: "The matrices diag(g, I) for g in GAP's generators of Sp(2, 4) and diag(I, h) for h in GAP's generators of SO(1, 2, 4), all conjugated by a fixed 4×4 matrix (tst/interesting_groups.g).",
    G83_1: "Explicit generators from issue #83 (tst/interesting_groups.g).",
    G83_2: "Explicit generators from issue #83 (tst/interesting_groups.g).",
    GP22: "Explicit generators from issue #22 (tst/interesting_groups.g).",
    Gtriv: "The group generated by the 10×10 identity matrix over GF(5⁴) (tst/interesting_groups.g).",
  };

  // ------------------------------------------------------------------ helpers
  const median = (a) => { if (!a.length) return undefined; const s = [...a].sort((x, y) => x - y), h = s.length >> 1; return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2; };
  const geomean = (a) => a.length ? Math.exp(a.reduce((s, v) => s + Math.log(v), 0) / a.length) : null;
  const sum = (a) => a.reduce((s, v) => s + v, 0);
  const uniq = (a) => [...new Set(a)];
  const byNum = (a, b) => a - b;
  function fmtMs(ms) {
    if (ms == null || !isFinite(ms)) return "–";
    if (ms === 0) return "0";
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
  // Timeouts in speed-ups (7 Dec 2026): a version that ran out of time counts with the time limit as
  // its time, a bound on the true time, so the speed-up is a bound too (bound ">=": the old version /
  // the reference timed out, the true speed-up is at least this; "<=": the new version timed out).
  // Cases where both sides timed out say nothing and stay out, as do cases skipped after a smaller n
  // timed out (not_run: never measured).
  const limitMs = (r) => (r && r.timeout && !r.not_run && r.timeout_s ? r.timeout_s * 1000 : null);
  const boundMark = (x) => (x && x.bound === ">=" ? "≥ " : x && x.bound === "<=" ? "≤ " : "");
  const spText = (x) => (x && x.speedup ? boundMark(x) + fmtRatio(x.speedup) : "–");
  const inSp = (x) => !!(x.inSp);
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
    fallback: { label: "MeatAxe fallback", color: "--series-8", f: (p) => g0(p, "meataxe_fallback") , help: "MTX.BasisModuleHomomorphisms, called by the new code (since 408f60b) when FORMS_FindCyclicElement found no good enough element." },
    m_irr: { label: "MeatAxe irreducibility tests", color: "--ph-mtx-irr", f: (p) => g0(p, "mtx_irreducible") + g0(p, "mtx_abs_irreducible") , help: "MTX.IsIrreducible and MTX.IsAbsolutelyIrreducible." },
    m_hom: { label: "MeatAxe homomorphisms", color: "--ph-mtx-hom", f: (p) => g0(p, "mtx_homomorphisms") , help: "MTX.Homomorphisms; for MatrixIntertwiners inputs: everything in BasisModuleHomomorphisms except the irreducibility tests." },
    m_inv: { label: "form extraction (master)", color: "--ph-extract", f: (p) => g0(p, "invariant_forms") , help: "The rest of ClassicalForms_InvariantForms on master: turning module homomorphisms into forms." },
    mtx_total: { label: "MeatAxe (not split in this run)", color: "--other", f: () => 0 , help: "This run did not time the MeatAxe steps separately; the bar is the whole MeatAxe call." },
    m_quad: { label: "quadratic form", color: "--series-7", f: (p) => g0(p, "quadratic") , help: "ClassicalForms_QuadraticForm(2): the quadratic form in characteristic 2 (same function as in the new code's filter step)." },
    other: { label: "other", color: "--other", f: () => 0 , help: "Time not inside any measured step: group set-up, building form objects, overhead." },
  };
  const BRANCH_PH = ["scalars", "cyclic", "setup", "cond", "nullspace", "verify", "fallback", "filter", "other"];
  const MASTER_PH = ["scalars", "m_irr", "m_hom", "m_inv", "m_quad", "other"];
  const INT_PH = ["cyclic", "setup", "cond", "nullspace", "verify", "fallback", "other"];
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
  // left margin of a bar chart that fits its longest category label (12px font)
  const labelLeft = (cats, min = 70) => Math.max(min, Math.min(300, 16 + 6.8 * Math.max(0, ...cats.map((c) => String(c.label).length))));
  const segs = (keys) => keys.map((k) => ({ key: k, label: PH[k].label, color: css(PH[k].color), help: PH[k].help }));

  // Frobenius block sizes [[size, count], ...] (largest first) as "33 + 31×1"; runs before 4 Dec 2026 have no sizes
  const sizesText = (sz) => (sz && sz.length ? sz.map(([d, c]) => (c === 1 ? String(d) : `${c}×${d}`)).join(" + ") : "");
  // the same in words, for tables: "128, 128" / "64 blocks of size 2" / "33, 31 blocks of size 1"
  const sizesWords = (sz) => (sz && sz.length ? sz.map(([d, c]) => (c <= 2 ? Array(c).fill(String(d)).join(", ") : `${c} blocks of size ${d}`)).join(", ") : "");
  const blocksOf = (n, sz) => (n == null ? "?" : n + (sz && sz.length && !(n === 1) ? ` (${sizesText(sz)})` : ""));
  // The Frobenius block sizes of an element, as far as the run recorded them: { sizes: [...], rest: null |
  // {count, total} }. Runs from 4 Dec 2026 on store all sizes (g_sizes); before, only the number of
  // blocks and the largest one (the minimal polynomial's degree): then the sizes are still known when
  // all blocks are equal or there are two; otherwise the other blocks are only known together.
  function blockList(n, blocks, largest, sizes) {
    if (sizes && sizes.length) return { sizes: sizes.flatMap(([d, c]) => Array(c).fill(d)).sort((x, y) => y - x), rest: null };
    if (!blocks || !n) return null;
    if (blocks === 1) return { sizes: [n], rest: null };
    if (!largest) return { sizes: [], rest: { count: blocks, total: n } };
    if (blocks * largest === n) return { sizes: Array(blocks).fill(largest), rest: null };
    if (blocks === 2) return { sizes: [largest, n - largest], rest: null };
    return { sizes: [largest], rest: { count: blocks - 1, total: n - largest } };
  }
  // shape of an element's Frobenius blocks as text, e.g. "2 blocks of 32", "2 blocks: 255 + 1", "3 + 31 blocks of together 61"
  function shapeText(bl) {
    if (!bl) return "?";
    const sz = bl.sizes;
    if (!sz.length && bl.rest) return `${bl.rest.count} blocks (sizes not recorded in this run)`;
    const known = sz.length === 0 ? "" : sz.every((d) => d === sz[0]) && sz.length > 1 ? `${sz.length} blocks of ${sz[0]}` : sz.length === 1 ? (bl.rest ? `largest ${sz[0]}` : `1 block (cyclic)`) : `${sz.length} blocks: ${sz.join(" + ")}`;
    return bl.rest ? `${sz.length + bl.rest.count} blocks: ${known}, the other ${bl.rest.count} together ${bl.rest.total}` : known;
  }
  // number of Frobenius blocks -> one of a few buckets (segments of the block charts)
  const BLOCK_BUCKETS = [
    { key: "blk1", label: "1 block (cyclic)", test: (b) => b === 1, color: "--seq-7" },
    { key: "blk2", label: "2 blocks", test: (b) => b === 2, color: "--seq-5" },
    { key: "blk4", label: "3–4 blocks", test: (b) => b >= 3 && b <= 4, color: "--seq-4" },
    { key: "blk8", label: "5–8 blocks", test: (b) => b >= 5 && b <= 8, color: "--seq-3" },
    { key: "blk16", label: "9–16 blocks", test: (b) => b >= 9 && b <= 16, color: "--seq-2" },
    { key: "blkmany", label: "more than 16 blocks", test: (b) => b > 16, color: "--seq-1" },
    { key: "blkmtx", label: "MeatAxe fallback", color: "--ph-mtx-irr", help: "No good enough element was found; the MeatAxe computed the space. Hover for the best element that was tried." },
    { key: "blkgcd", label: "no element (gcd test)", color: "--other", help: "The gcd test on the minimal polynomials ended the computation before an element was needed." },
    { key: "blkto", label: "timed out", color: "--hatch", help: "The case ran out of time; no finished computation." },
  ];
  // the element a solve used for the As (side "g") or the Bs (side "h"): { blocks, shape } or a bucket key
  function sideElement(s, side) {
    if (s.gcd_exit) return { bucket: "blkgcd", shape: "no element needed (gcd test)" };
    const b = side === "g" ? s.g_blocks : s.h_blocks;
    if (s.meataxe_fallback && (b == null || b === 0)) return { bucket: "blkmtx", shape: "no element tried" };
    if (b == null || b === 0) return null;
    // h: runs before 4 Dec 2026 kept only its number of blocks (no largest block), later runs all sizes
    const bl = side === "g" ? blockList(s.n, b, s.g_mindeg, s.g_sizes) : blockList(s.n, b, null, s.h_sizes);
    if (s.meataxe_fallback) return { bucket: "blkmtx", shape: "best tried: " + shapeText(bl) };
    return { bucket: BLOCK_BUCKETS.find((k) => k.test && k.test(b)).key, shape: shapeText(bl) };
  }
  // percent bars of the element shapes over the computations of the selected run and of each n (all q)
  function blockCharts(box, items, cur, solvesOf, labels) {
    const card = el("div", { class: "card", style: "margin-top:14px" }, [el("h3", { text: "Frobenius blocks of the elements used" }),
      el("p", { class: "note", text: "Share of the intertwiner computations by the number of Frobenius blocks of the element they used: first for the selected run, then over all q for each n. Hover a segment for the exact block sizes." })]);
    const grid = el("div", { class: "grid cols-2" });
    card.appendChild(grid);
    box.appendChild(card);
    const ns = uniq(items.map((it) => it.n)).filter((n) => n != null).sort(byNum);
    for (const side of ["g", "h"]) {
      const holder = el("div", {}, [el("h3", { text: labels[side] })]);
      const ch = el("div", { class: "chart" });
      holder.appendChild(ch);
      grid.appendChild(holder);
      const catOf = (key, label, its) => {
        const cnt = {}, shapes = {};
        let total = 0;
        for (const it of its) {
          const sv = solvesOf(it);
          const list = sv === null ? [{ bucket: "blkto", shape: "timed out" }] : sv.map((s) => sideElement(s, side)).filter(Boolean);
          for (const e of list) {
            cnt[e.bucket] = (cnt[e.bucket] || 0) + 1;
            (shapes[e.bucket] = shapes[e.bucket] || {})[e.shape] = ((shapes[e.bucket] || {})[e.shape] || 0) + 1;
            total++;
          }
        }
        return total ? { key, label, cnt, shapes, total } : null;
      };
      const cats = [cur ? catOf("__cur", `this run (n = ${cur.n}, q = ${cur.q})`, [cur]) : null]
        .concat(ns.map((n) => catOf("n" + n, `n = ${n}, all q`, items.filter((it) => it.n === n)))).filter(Boolean);
      Charts.stack(ch, {
        categories: cats, segments: BLOCK_BUCKETS.map((k) => ({ key: k.key, label: k.label, color: css(k.color), help: k.help })),
        value: (c, sg) => c.cnt[sg.key] || 0, percent: true, hideValue: true, shareLabel: "share", left: 170,
        segNote: (c, sg) => [sg.key === "blkto" ? `${c.cnt[sg.key]} ${c.cnt[sg.key] === 1 ? "case" : "cases"} ran out of time without a finished computation.`
          : `${c.cnt[sg.key]} of ${c.total - (c.cnt.blkto || 0)} computations: ` + Object.entries(c.shapes[sg.key] || {}).sort((x, y) => y[1] - x[1]).map(([t, k]) => `${t} (${k}×)`).join(", ")],
        rowNote: (c) => { const to = c.cnt.blkto || 0, k = c.total - to; return [k ? `${k} ${k === 1 ? "computation" : "computations"}` : "", to ? `${to} timed out` : ""].filter(Boolean).join(", "); }, rowNoteW: 170,
      });
    }
  }
  // degrees of the candidates' minimal polynomials (n = the candidate is cyclic)
  function candText(s) {
    const d = s.cand_degs || [];
    if (!d.length) return "";
    const cnt = {};
    for (const x of d) cnt[x] = (cnt[x] || 0) + 1;
    const top = Object.entries(cnt).sort((a, b) => b[1] - a[1]).slice(0, 3).map(([deg, c]) => `${deg} (${c}×)`).join(", ");
    return `minimal polynomials of the ${d.length} candidates: degree ≤ ${Math.max(...d)} of n = ${s.cand_n || s.n}; most often ${top}`;
  }
  // the element a computation used, or for a computation stopped during the search the best one so far
  function elementText(s) {
    if (s.gcd_exit) return "gcd test: no intertwiner exists";
    const tried = s.candidates || (s.cand_degs || []).length;
    if (s.g_blocks == null) {
      // still searching when the snapshot was taken (s.minpolys: the run's count, for snapshots without cand_degs)
      const best = s.g_sizes ? `best element so far: g has ${blocksOf(s.best_g_blocks, s.g_sizes)} blocks, h has ${blocksOf(s.best_h_blocks, s.h_sizes)}`
        : s.cand_degs ? "no element accepted yet" : "the best element so far was not recorded in runs before 4 Dec 2026";
      const n = s.cand_degs ? `${tried} minimal polynomials of candidates computed` : s.minpolys ? `${s.minpolys} minimal polynomials computed` : "";
      return `search still running when stopped${n ? ", " + n : ""}: ${best}`;
    }
    if (s.cyclic) return `cyclic element found after ${tried} candidates`;
    return `no cyclic element: g has ${blocksOf(s.g_blocks, s.g_sizes)} blocks, h has ${blocksOf(s.h_blocks, s.h_sizes)}, after ${tried} candidates`;
  }
  // how a computation ended; unfinished: the last computation of a stopped repetition
  const finishText = (s, unfinished) => (!unfinished || s.gcd_exit ? exitReason(s)
    : s.g_blocks == null ? "did not finish (stopped during the element search)"
    : `did not finish (stopped after ${(s.kernel || []).length} kernel computations${(s.kernel || []).length ? ", kernel dimension " + s.kernel[s.kernel.length - 1] : ""})`);
  function exitReason(s) {
    if (s.gcd_exit) return "gcd test: none exist";
    if (s.meataxe_fallback) return "MeatAxe fallback";
    if (s.path === "single generator") return "one-generator formula";
    const k = s.kernel || [];
    const last = k.length ? k[k.length - 1] : null;
    if (last === 0) return "kernel became 0";
    if (last === 1) return "kernel dimension 1";
    if ((s.verify || []).includes("verified")) return "early exit, verified";
    return "all n vectors used";
  }
  const EXIT_ORDER = ["gcd test: none exist", "kernel became 0", "kernel dimension 1", "early exit, verified", "all n vectors used", "one-generator formula", "MeatAxe fallback"];
  const EXIT_COLORS = ["--series-1", "--series-3", "--series-2", "--series-4", "--series-8", "--series-7", "--ph-mtx-irr"];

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
    let out = `timeout${what}, repetition ${t.rep}${lim}`;
    // what a killed case left behind (runs from 4 Dec 2026 on): finished repetitions, phases until the kill
    const done = (r.reps_done || []).filter((x) => x.what !== "MeatAxe");
    if (done.length) out += ` · finished repetition${done.length > 1 ? "s" : ""}: ${done.map((x) => fmtMs(x.total_ns / 1e6)).join(", ")}`;
    const pr = r.partial_run;
    if (pr && pr.running && pr.running.length) out += ` · was in ${phaseName(pr.running[pr.running.length - 1])} when stopped`;
    return out;
  }
  // a run's record, or for a case that was stopped the phases recorded until then
  const runOrPartial = (r) => (r ? r.run || r.rep_run || r.partial_run || null : null);
  // phase bars of a record: its run, or for a stopped case the last finished repetition (rep_run, runs from
  // 4 Dec 2026 on) and the repetition that was stopped (partial_run)
  function runBars(r, name, keys) {
    if (!r) return [];
    if (r.run) return [{ key: name, label: name, ph: phaseMs(r.run, keys) }];
    const out = [];
    if (r.rep_run) out.push({ key: name + "-rep", label: `${name} (rep. ${r.rep_run.rep}, finished)`, ph: phaseMs(r.rep_run, keys) });
    if (r.partial_run) out.push({ key: name + "-part", label: `${name} (rep. ${r.partial_run.rep}, until stopped)`, ph: phaseMs(r.partial_run, keys) });
    return out;
  }
  // the steps to show for a record: a finished run's, else those of the last finished repetition, else what
  // the stopped repetition recorded; with a note saying which
  function stepsOf(r, name) {
    if (!r) return { solves: [], note: "" };
    if (r.run) return { solves: r.run.solves || [], note: "" };
    // the computation that was running: in snapshots without cand_degs (before 4 Dec 2026) the number of
    // minimal polynomials since the earlier computations is the only trace of its search
    const stoppedSolves = (pr) => {
      const sv = pr.solves || [];
      return sv.map((x, i) => (i === sv.length - 1 && x.g_blocks == null && !x.cand_degs && pr.counts && pr.counts.minpoly
        ? Object.assign({}, x, { minpolys: pr.counts.minpoly - sum(sv.slice(0, -1).map((y) => y.candidates || 0)) }) : x));
    };
    const pr = r.partial_run;
    const old = pr && !pr.self_time && (pr.running || []).length > 1
      ? " Its phase times are too large for the calls that were still running when it was stopped (counted once per enclosing call in runs before 4 Dec 2026)." : "";
    if (r.rep_run) return { solves: r.rep_run.solves || [], stopped: false, note: `${name} finished repetition ${r.rep_run.rep} (${fmtMs(r.rep_run.total_ns / 1e6)}) and was stopped later${pr ? ` in repetition ${pr.rep}` : " (in the check after it)"}. The steps below are those of the finished repetition.${old}` };
    if (pr) return { solves: stoppedSolves(pr), stopped: true, note: `${name} was stopped in repetition ${pr.rep}; the steps below are what it recorded until then: the element it worked with (or the best one so far, if it was still searching), the kernel sizes so far.${old}` };
    return { solves: [], note: "" };
  }
  function phaseName(key) {
    for (const k of [...BRANCH_PH, ...MASTER_PH]) if (k !== "other" && PH[k].f({ [key]: 1 }) > 0) return PH[k].label;
    return key.replace(/_/g, " ");
  }

  // ------------------------------------------------------------------ versions
  // data.js holds the full records of every benchmarked version of the code. The dashboard compares
  // two of them: NEW (stored under role "branch" below) against OLD (role "master" below).
  // MatrixIntertwiners results come from NEW and are compared with the MeatAxe.
  const VERSIONS = DATA.versions || null;
  let OLDV = null, NEWV = null;
  let NEWN = "new code", OLDN = "master", OLD_IS_MASTER = true;
  let INT_VS_OLD = false, INTN = "MatrixIntertwiners", REFN = "MeatAxe", REF_PH = MTX_PH;
  // every benchmark run is its own entry (runs are never merged); a run can be marked deprecated
  // (./run.py --deprecate): it stays selectable but is never picked by default
  const runOf = (v) => v.run || v.runs[v.runs.length - 1] || "";
  const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
  // A run's stamp (results/run-STAMP.json) is taken when the run ENDS; its start is meta.date
  // (run_date of its versions, date in BENCH_RUNS). Labels show both: "4 Dec 2026 16:34–17:41".
  let RUN_START = null;
  const runStart = (st) => {
    if (!RUN_START) {
      RUN_START = {};
      for (const r of window.BENCH_RUNS || []) if (r.date) RUN_START[r.id] = r.date;
      for (const v of VERSIONS || []) if (v.run && v.run_date) RUN_START[v.run] = v.run_date;
    }
    return RUN_START[st] || null;
  };
  const runLabel = (st) => {   // "20261203-222134" (end) -> "3 Dec 2026 19:58–22:21"
    const m = /^(\d{4})(\d{2})(\d{2})-(\d{2})(\d{2})/.exec(st || "");
    if (!m) return st || "?";
    const end = `${m[4]}:${m[5]}`;
    const s = /^(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2})/.exec(runStart(st) || "");
    if (!s) return `${+m[3]} ${MONTHS[+m[2] - 1]} ${m[1]}, ended ${end}`;
    const sameDay = s[1] === m[1] && s[2] === m[2] && s[3] === m[3];
    return `${+s[3]} ${MONTHS[+s[2] - 1]} ${s[1]} ${s[4]}:${s[5]}–${sameDay ? "" : `${+m[3]} ${MONTHS[+m[2] - 1]} `}${end}`;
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
    if (OLDV === NEWV && !(saved.o && saved.o === saved.n)) OLDV = VERSIONS.find((v) => v !== NEWV) || null;
    setNames();
  }
  // short names for charts, columns and texts: the commit, "master" for the MeatAxe based code, and
  // (old)/(new) by the time of the run when the two runs differ; the full label stays in the header
  const shortName = (v) => (v ? (v.role === "master" ? "master " : "") + v.commit.slice(0, 7) + (v.dirty ? "+" : "") : "–");
  function setNames() {
    if (!NEWV) return;
    NEWN = shortName(NEWV);
    OLDN = shortName(OLDV);
    if (OLDV === NEWV) OLDN += " (same run)";
    else if (OLDV && OLDV.role === NEWV.role) {
      // two versions of the same code line: newer/older by the code (commit date); the same commit
      // twice: by the run. Master vs the new code needs no suffix (a separate baseline run of master
      // often happens after the new code's run, and "master (newer)" read as newer code).
      if (OLDV.commit === NEWV.commit) {
        const later = runOf(NEWV) >= runOf(OLDV);
        NEWN += later ? " (later run)" : " (earlier run)";
        OLDN += later ? " (earlier run)" : " (later run)";
      } else {
        const age = (v) => (v.commit_date || "") + "|" + runOf(v);
        const newer = age(NEWV) >= age(OLDV);
        NEWN += newer ? " (newer)" : " (older)";
        OLDN += newer ? " (older)" : " (newer)";
      }
    }
    OLD_IS_MASTER = !OLDV || OLDV.role === "master";
    OLD_PH = OLD_IS_MASTER ? MASTER_PH : BRANCH_PH;
    // MatrixIntertwiners: against the old version's MatrixIntertwiners when that is new code with intertwiner
    // results, else against the MeatAxe (measured in the same run as NEW)
    INT_VS_OLD = !!(OLDV && !OLD_IS_MASTER && (DATA.results || []).some((r) => r.vid === OLDV.id && r.mode === "intertwiners"));
    INTN = INT_VS_OLD ? NEWN : "MatrixIntertwiners";
    REFN = INT_VS_OLD ? OLDN : "MeatAxe";
    REF_PH = INT_VS_OLD ? INT_PH : MTX_PH;
  }
  function recordsOfSelection() {
    const all = DATA.results || [];
    if (!VERSIONS) return all;
    const out = [];
    for (const r of all) {
      // both sides may be the same run (a sanity check: every ratio is 1)
      if (NEWV && r.vid === NEWV.id) out.push(Object.assign({}, r, { version: "branch" }));
      if (OLDV && r.vid === OLDV.id && (r.mode === "preserved" || INT_VS_OLD)) out.push(Object.assign({}, r, { version: "master" }));
    }
    return out;
  }
  let RES = [], PAIRS = [], FAMS = [], NAMED = [], GRID = [], INTS = [], CASES = [], DROPPED = 0, INT_UNMEASURED = [];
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
      // both finished, but with different results (e.g. master returns no forms for a reducible group):
      // the old version's time measures a different task, so it is never compared or shown as a reference
      p.diff = ["more", "fewer", "invalid"].includes(p.status);
      p.speedup = p.comparable && p.bms && p.mms ? p.mms / p.bms : null;
      if (p.status === "timeout" && p.btimeout !== p.mtimeout) {
        // one side ran out of time: its limit as its time. If the old version finished, it must have
        // found forms (a finished master with no forms, e.g. on a reducible group, is a different result)
        const bt = p.btimeout ? limitMs(b) : p.bms, mt = p.mtimeout ? limitMs(m) : p.mms;
        if (bt && mt && (p.mtimeout || (p.mforms || 0) > 0)) { p.speedup = mt / bt; p.bound = p.mtimeout ? ">=" : "<="; }
      }
      p.inSp = !!p.speedup && (p.comparable || !!p.bound);
      p.solves = (b && b.run && b.run.solves) || [];
      p.label = p.fam === "named" ? p.pn : `${p.fam}  n=${p.n} q=${p.q}`;
      return p;
    }).filter((p) => !OLDV || (p.branch && p.master));   // only cases both selected runs measured
    DROPPED = Object.keys(pairs).length - PAIRS.length;
    FAMS = uniq(PAIRS.filter((p) => p.fam !== "named").map((p) => p.fam));
    NAMED = PAIRS.filter((p) => p.fam === "named");
    GRID = PAIRS.filter((p) => p.fam !== "named");

    // x.mtx / x.reftimeout: time of the reference (the MeatAxe, or OLD's MatrixIntertwiners when INT_VS_OLD)
    const ikey = (r) => r.family + "|" + r.param_n + "|" + r.param_q;
    const oldInt = {};
    for (const r of intRaw) if (r.version === "master") oldInt[ikey(r)] = r;
    // a run that also timed the MeatAxe never measured MatrixIntertwiners where the MeatAxe ran out of time first
    // (timeout_in "MeatAxe", no times): when two versions of MatrixIntertwiners are compared, that is no timeout of
    // either version, so such cases are left out (and counted)
    const unmeasured = (r) => toCode(r) === "MeatAxe";
    INT_UNMEASURED = INT_VS_OLD ? intRaw.filter((r) => r.version !== "master" && oldInt[ikey(r)] && (unmeasured(r) || unmeasured(oldInt[ikey(r)])))
      .map((r) => ({ r, old: unmeasured(oldInt[ikey(r)]), cur: unmeasured(r) })) : [];
    INTS = intRaw.filter((r) => r.version !== "master" && (!INT_VS_OLD || (oldInt[ikey(r)] && !unmeasured(r) && !unmeasured(oldInt[ikey(r)])))).map((r) => {
      const x = { r, case: r.family, pn: r.param_n, pq: r.param_q, n: r.n || r.param_n, q: r.q || r.param_q };
      x.timeout = !!(r.timeout || r.error);
      x.mine = msOf(r);
      if (INT_VS_OLD) {
        const o = x.ref = oldInt[ikey(r)];
        x.mtx = msOf(o);
        x.reftimeout = !!(o.timeout || o.error);
      } else {
        x.mtx = r.mtx_ns ? median(r.mtx_ns) / 1e6 : null;
        // also a MeatAxe result reused from an earlier run (mtx_from) in which it timed out
        x.reftimeout = toCode(r) === "MeatAxe" || (!r.mtx_ns && !!r.mtx_timeout_s);
      }
      x.speedup = x.mine && x.mtx ? x.mtx / x.mine : null;
      x.ok = x.timeout || r.check == null ? null : (r.check && (r.mtx_dim == null || r.dim === r.mtx_dim));
      if (INT_VS_OLD && x.ok !== false && !x.timeout && !x.reftimeout && x.ref.dim != null && r.dim != null && x.ref.dim !== r.dim) x.ok = false;
      if (x.ok === false) x.speedup = null;   // a different (wrong) result is not timed against the reference
      if (!x.speedup && x.ok !== false && x.timeout !== x.reftimeout) {
        // one side ran out of time: its limit as its time (see limitMs)
        const refLim = INT_VS_OLD ? limitMs(x.ref) : r.mtx_timeout_s ? r.mtx_timeout_s * 1000 : toCode(r) === "MeatAxe" ? limitMs(r) : null;
        const a = x.timeout ? (toCode(r) === "MeatAxe" ? null : limitMs(r)) : x.mine, b = x.reftimeout ? refLim : x.mtx;
        if (a && b) { x.speedup = b / a; x.bound = x.reftimeout ? ">=" : "<="; }
      }
      x.inSp = !!x.speedup && (x.ok === true || !!x.bound);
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
  const tagOf = (name) => { const m = / \((newer|older|same run)\)$/.exec(name); return m ? m[0] : ""; };
  function renderHeader() {
    const s = $("subtitle");
    Charts.clear(s);
    if (!RES.length) { s.textContent = "No data yet: run ./run.py first."; return; }
    const parts = [
      NEWV ? el("span", {}, ["New: ", el("b", { text: vLabel(NEWV) + tagOf(NEWN) }), NEWV.subject ? ` (${NEWV.subject.length > 60 ? NEWV.subject.slice(0, 59) + "…" : NEWV.subject})` : "",
        " · old: ", el("b", { text: vLabel(OLDV) + tagOf(OLDN) })])
      : el("span", {}, ["Branch ", el("b", { text: `${META.branch || "?"} @ ${(META.branch_commit || "").slice(0, 7)}` }),
        META.branch_dirty ? " (+ uncommitted lib/ changes)" : "",
        " against ", el("b", { text: `${META.master_ref || "master"} @ ${(META.master_commit || "").slice(0, 7)}` })]),
      el("span", { text: ` · GAP ${META.gap || "?"} · median of ${META.reps} runs (one run for cases over 20 s)` }),
      DROPPED ? el("span", { text: ` · PreservedForms: ${PAIRS.length} cases measured in both runs (${DROPPED} measured in only one are left out)` }) : null,
      INT_UNMEASURED.length ? el("span", { text: ` · MatrixIntertwiners: ${INT_UNMEASURED.length} inputs left out, not measured in ${[INT_UNMEASURED.some((u) => u.cur) ? NEWN : null, INT_UNMEASURED.some((u) => u.old) ? OLDN : null].filter(Boolean).join(" / ")} (the MeatAxe timed out first in that run)` }) : null,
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
    for (const n of document.querySelectorAll(".int-new")) n.textContent = INTN;
    for (const n of document.querySelectorAll(".int-ref")) n.textContent = REFN;
    for (const n of document.querySelectorAll(".if-int-mtx")) n.hidden = INT_VS_OLD;
    for (const n of document.querySelectorAll(".if-int-old")) n.hidden = !INT_VS_OLD;
    for (const b of document.querySelectorAll('#tabs button[data-tab="pres"]')) b.textContent = `PreservedForms: ${NEWN} vs ${OLDN}`;
    for (const b of document.querySelectorAll('#tabs button[data-tab="int"]')) b.textContent = INT_VS_OLD ? `MatrixIntertwiners: ${NEWN} vs ${OLDN}` : "MatrixIntertwiners vs MeatAxe";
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
        const ok = ys.filter(inSp);
        const g = geomean(ok.map((x) => x.speedup));
        const to = ys.filter((x) => x.timeout || x.status === "timeout").length;
        // click: open the slowest case of the cell (a timeout counts as slowest) in the case explorer
        const slow = (x) => (x.timeout || x.btimeout || x.status === "timeout" ? Infinity : x.bms != null ? x.bms : x.mine != null ? x.mine : 0);
        const pick = ys.reduce((a, x) => (slow(x) > slow(a) ? x : a), ys[0]);
        const open = () => (pick.case !== undefined ? exploreInt(pick) : explorePair(pick));
        const tip = { title: `${r.key}, ${colTitle} = ${c.key}`, rows: [
          { label: "speed-up (geo. mean)", value: fmtRatio(g) },
          { label: "range", value: ok.length ? `${fmtRatio(Math.min(...ok.map((x) => x.speedup)))} – ${fmtRatio(Math.max(...ok.map((x) => x.speedup)))}` : "–" },
          { label: "cases", value: `${ok.length} of ${ys.length}${ok.some((x) => x.bound) ? ` (${ok.filter((x) => x.bound).length} with a timeout, counted with the time limit)` : ""}` }],
          note: (to ? [`${to} timeout(s)`] : []).concat([`Click: open the slowest case here (${pick.label.replace(/\s+/g, " ")}) in the case explorer.`]) };
        const more = ys.filter((x) => x.status === "more");
        if (g == null && !to && more.length) {
          // e.g. Sp+Sp: reducible, master returns no forms, so there is nothing to compare with
          tip.rows = [{ label: `${NEWN} time (median)`, value: fmtMs(median(more.map((x) => x.bms))) },
            { label: `${OLDN} time (median)`, value: fmtMs(median(more.map((x) => x.mms))) }];
          tip.note = [`Not comparable: ${OLDN} returns fewer forms here${OLD_IS_MASTER ? " (reducible group: master needs an irreducible one)" : ""}.`];
          return { fill: css("--mid"), text: "n/c", textColor: css("--text-secondary"), tooltip: tip, onClick: open };
        }
        if (g == null) return { hatch: true, text: to ? "T/O" : "–", tooltip: tip, onClick: open };
        const fill = divColor(g);
        return { fill, text: fmtRatio(g), textColor: inkOn(fill), tooltip: tip, onClick: open };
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

  // Phase shares of a group of cases: the MEAN of the per-case shares, so every case counts once, as in
  // the geometric-mean speed-ups and the median times of the tables (shares of the summed time were
  // dominated by the few largest cases). Non-enumerable extras: _n cases, _ms summed time, _max longest
  // case, _med median case, _sum[k] summed time of step k.
  function shareStats(phs, keys) {
    const acc = {}, tsum = {};
    for (const k of keys) { acc[k] = 0; tsum[k] = 0; }
    const tots = [], cases = [];
    for (const ph of phs) {
      const tot = sum(keys.map((k) => ph[k] || 0));
      if (!(tot > 0)) continue;
      for (const k of keys) { acc[k] += (ph[k] || 0) / tot; tsum[k] += ph[k] || 0; }
      tots.push(tot);
      cases.push(ph);
    }
    const n = tots.length;
    if (!n) return null;
    for (const k of keys) acc[k] /= n;
    Object.defineProperty(acc, "_ms", { value: sum(tots) });
    Object.defineProperty(acc, "_n", { value: n });
    Object.defineProperty(acc, "_max", { value: Math.max(...tots) });
    Object.defineProperty(acc, "_med", { value: median(tots) });
    Object.defineProperty(acc, "_sum", { value: tsum });
    Object.defineProperty(acc, "_cases", { value: cases });
    Object.defineProperty(acc, "_keys", { value: keys });
    return acc;
  }
  // the same statistics over the steps not hidden in the chart legends (Charts.isHidden): shares among
  // the visible steps per case, then averaged; times (median, longest, sum) of the visible steps only
  function visStats(sh) {
    if (!sh || !sh._cases) return sh;
    const vis = sh._keys.filter((k) => !Charts.isHidden(k));
    const tag = vis.join("|");
    if (sh._vis && sh._vis.tag === tag) return sh._vis.st;
    const st = vis.length === sh._keys.length ? sh : shareStats(sh._cases.map((ph) => { const o = {}; for (const k of vis) o[k] = ph[k] || 0; return o; }), vis)
      || Object.assign({}, { _n: 0, _ms: 0, _max: 0, _med: 0 });
    if (st !== sh) Object.defineProperty(st, "_partial", { value: true });
    Object.defineProperty(sh, "_vis", { value: { tag, st }, configurable: true, writable: true });
    return st;
  }
  const meanShares = (runs, keys) => shareStats(runs.map((run) => phaseMs(run, keys)), keys);

  // tooltip note of a share bar
  const sumNote = (sh) => sh._n ? `Mean share over ${sh._n} ${sh._n === 1 ? "case" : "cases"} (each case counts once). Median case ${fmtMs(sh._med)}, longest ${fmtMs(sh._max)}, all together ${fmtMs(sh._ms)}${sh._partial ? " (hidden steps not counted)" : ""}.` : "Only hidden steps.";
  // MatrixIntertwiners inputs both sides finished (phase charts of the two sides cover the same inputs)
  const intBoth = (x) => !!(x.r.run && (INT_VS_OLD ? x.ref && x.ref.run : mtxPhaseMs(x.r, x.mtx)));

  // phase shares of the MatrixIntertwiners reference: OLD's MatrixIntertwiners, or the MeatAxe
  function refShares(xs) {
    // finished runs only, like NEW's side (a stopped run's phases are not a whole run)
    return INT_VS_OLD ? meanShares(xs.map((x) => x.ref && x.ref.run).filter(Boolean), INT_PH) : mtxShares(xs);
  }
  // mean shares of the MeatAxe steps over MatrixIntertwiners inputs
  const mtxShares = (xs) => shareStats(xs.map((x) => mtxPhaseMs(x.r, x.mtx)).filter(Boolean), MTX_PH);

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
      title: shares._n ? `mean share over ${shares._n} ${shares._n === 1 ? "case" : "cases"} (each case counts once); median case ${fmtMs(shares._med)}` : "share",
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
    "MeatAxe fallback": "no good enough element was found, so the space was computed by MTX.BasisModuleHomomorphisms instead of the solver",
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
      const sh = meanShares(runs, keys);
      return { key: v, label: `${labelPrefix} = ${v}`, sh, note: () => sumNote(visStats(sh)) };
    }).filter((c) => c.sh);
    Charts.stack(container, { categories: cats, segments: segs(keys), value: (c, s) => (Charts.isHidden(s.key) ? c.sh[s.key] : visStats(c.sh)[s.key]), percent: true, hideValue: true, shareLabel: "mean share", left: 70,
      rowNote: (c) => `median ${fmtMs(visStats(c.sh)._med)}`, rowNoteW: 110 });
  }

  function expandFamily(panel, r) {
    const f = r.key;
    const all = GRID.filter((p) => p.fam === f);
    const ps = all.filter((p) => p.comparable);   // charts comparing the two versions: comparable cases only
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
    if (all.length > ps.length) panel.appendChild(el("p", { class: "note", text: ps.length
      ? `${all.length - ps.length} of ${all.length} cases are left out of the comparison: different numbers of forms, timeouts or errors.`
      : `No comparable case: ${OLDN} returns fewer forms for this family${OLD_IS_MASTER ? " (the groups are reducible, and master stops after the irreducibility test)" : ""}. Only ${NEWN} is shown.` }));
    if (ps.length) g.appendChild(compareCard(`${NEWN} and ${OLDN} compared`, [
      [NEWN, meanShares(ps.map(bRun).filter(Boolean), BRANCH_PH), BRANCH_PH, r.t1],
      [OLDN, meanShares(ps.map(mRun).filter(Boolean), OLD_PH), OLD_PH, r.t2],
    ], g));
    const c1 = card(`${NEWN}: phases by n`, "Mean share over all q (each case counts once)."), c2 = card(`${NEWN}: phases by q`, "Mean share over all n (each case counts once).");
    const c3 = ps.length ? card(`${OLDN}: phases by n`, "Mean share over all q (each case counts once), comparable cases only.") : null;
    sharesBy(c1, all, "pn", bRun, BRANCH_PH, "n");
    sharesBy(c2, all, "pq", bRun, BRANCH_PH, "q");
    if (c3) sharesBy(c3, ps, "pn", mRun, OLD_PH, "n");
    // facts
    const sc = all.map(bRun).filter(Boolean).flatMap((run) => run.scalars);
    const facts = el("div", { class: "card" }, [el("h3", { text: `Steps of ${NEWN}` })]);
    const scalarFacts = ["bilinear", "hermitian"].map((k) => {
      const e = sc.filter((x) => x.kind === k);
      if (!e.length) return null;
      const dist = countBy(e, (x) => (x.ok ? x.combos + (x.combos === 1 ? " combination" : " combinations") : "impossible")).map(([a, b]) => `${a}: ${b}`).join(" · ");
      return [`scalars (${k})`, dist];
    }).filter(Boolean);
    facts.appendChild(kvList(scalarFacts.concat(solveFacts(all.flatMap((p) => p.solves)))));
    g.appendChild(facts);
  }

  // rows: [name, shares, phaseKeys, median ms]; bar length is the median time, colours the mean shares
  function compareCard(title, rows, g) {
    const cmp = el("div", { class: "card" }, [el("h3", { text: title }),
      el("p", { class: "note", text: "Comparable cases only, the same ones for both. Bar length: time of the median case. Colours: mean share of each phase over these cases (each case counts once). Hover a bar for every phase." })]);
    const top3 = (sh, keys) => keys.filter((k) => sh[k] > 0).sort((a, b) => sh[b] - sh[a]).slice(0, 3)
      .map((k) => `${PH[k].label} ${Math.round(100 * sh[k])}%`).join(" · ");
    const maxW = Math.max(140, Math.min(360, (g.clientWidth || 800) / 2 - 200));
    const tmax = Math.max(...rows.map((x) => x[3] || 0), 1e-9);
    for (const [name, sh, keys, t] of rows) {
      if (!sh || !t) continue;
      cmp.appendChild(el("div", { class: "cmp-row" }, [
        el("div", { class: "cmp-label" }, [el("b", { text: name }), el("div", { class: "meta", text: `median ${fmtMs(t)}` })]),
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
    g.appendChild(compareCard(`${INTN} and ${REFN} compared`, [
      [INTN, r.pairShares, INT_PH, r.t1],
      [REFN, r.mtxShares, REF_PH, r.t2],
    ], g));
    const runOf = (x) => x.r.run;
    sharesBy(card("Phases by n", "Mean share over all q (each case counts once)."), xs, "pn", runOf, INT_PH, "n");
    sharesBy(card("Phases by q", "Mean share over all n (each case counts once)."), xs, "pq", runOf, INT_PH, "q");
    // time against MTX by n (medians over q)
    const ns = uniq(xs.map((x) => x.pn)).sort(byNum);
    Charts.lines(card("Median time against n", "Median over all q, log-log scale."), {
      xlog: true, ylog: true, xTitle: "n", yTitle: "time (ms)", tipFormat: fmtMs, endLabels: true,
      series: [
        { name: INTN, color: css("--series-1"), points: ns.map((n) => ({ x: n, y: median(xs.filter((x) => x.pn === n && x.mine).map((x) => x.mine)) })).filter((p) => p.y) },
        { name: REFN, color: css("--series-2"), points: ns.map((n) => ({ x: n, y: median(xs.filter((x) => x.pn === n && x.mtx).map((x) => x.mtx)) })).filter((p) => p.y) },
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
    const ok = items.filter(inSp);
    const sp = ok.map((x) => x.speedup);
    const best = ok.length ? ok.reduce((a, b) => (b.speedup > a.speedup ? b : a)) : null;
    const worst = ok.length ? ok.reduce((a, b) => (b.speedup < a.speedup ? b : a)) : null;
    const solves = items.flatMap((x) => (x.solves ? x.solves : x.solve ? [x.solve] : []));
    const general = solves.filter((s) => !s.gcd_exit && s.path !== "single generator");
    return {
      n: items.length, nok: ok.length, g: geomean(sp), med: sp.length ? median(sp) : null,
      wins: ok.filter((x) => x.speedup > 1).length,
      best, worst,
      // median times over the comparable cases only (a version that finds fewer forms is not timed against the other)
      // (finished cases only: a timeout has no time)
      t1: median(ok.filter((x) => !x.bound).map((x) => x[timeKeys[0]]).filter((v) => v)), t2: median(ok.filter((x) => !x.bound).map((x) => x[timeKeys[1]]).filter((v) => v)),
      nBound: ok.filter((x) => x.bound).length,
      cyc: solves.length ? Math.round((100 * solves.filter((s) => s.cyclic).length) / solves.length) + "%" : "–",
      cond: general.length ? (sum(general.map((s) => s.conditions)) / general.length).toFixed(1) : "–",
      maxCond: general.length ? Math.max(...general.map((s) => s.conditions)) : "–",
      blocks: general.length ? (sum(general.map((s) => s.g_blocks)) / general.length).toFixed(1) : "–",
      gcd: solves.filter((s) => s.gcd_exit).length,
    };
  }
  const where = (x) => (x ? `n=${x.n}, q=${x.q}` : "");

  function renderOverview() {
    const comp = GRID.filter(inSp);   // speed-ups: same result, or one side timed out (bound)
    const allComp = PAIRS.filter(inSp);
    const pg = geomean(allComp.map((p) => p.speedup));
    const pWins = allComp.filter((p) => p.speedup > 1).length;
    const ints = INTS.filter(inSp);
    const ig = geomean(ints.map((x) => x.speedup));
    const iWins = ints.filter((x) => x.speedup > 1).length;
    const more = PAIRS.filter((p) => p.status === "more");
    const fewer = PAIRS.filter((p) => p.status === "fewer");
    const invalid = PAIRS.filter((p) => p.status === "invalid");
    const wrongInt = INTS.filter((x) => x.ok === false);
    const tPres = PAIRS.filter((p) => p.status === "timeout");
    const tInt = INTS.filter((x) => x.timeout);
    const tIntAll = INTS.filter((x) => x.timeout || x.reftimeout);   // the card counts cases, like tPres
    // split into disjoint parts, so that the numbers add up to the card's count
    const mineTO = (x) => (INT_VS_OLD ? x.timeout : toCode(x.r) === "MatrixIntertwiners");
    const notRun = tIntAll.filter((x) => !mineTO(x) && !x.reftimeout && x.r.not_run);
    const unattr = tIntAll.filter((x) => !mineTO(x) && !x.reftimeout && !x.r.not_run);
    const bothTO = tIntAll.filter((x) => mineTO(x) && x.reftimeout);
    const intToText = [
      tIntAll.some(mineTO) ? `${tIntAll.filter(mineTO).length} timed out in ${INT_VS_OLD ? NEWN : "MatrixIntertwiners"}${bothTO.length ? ` (${bothTO.length === tIntAll.filter(mineTO).length ? "all" : bothTO.length + " of them"} in ${INT_VS_OLD ? OLDN : "the MeatAxe"} too)` : ""}` : "",
      tIntAll.some((x) => x.reftimeout && !mineTO(x)) ? `${tIntAll.filter((x) => x.reftimeout && !mineTO(x)).length} only in ${INT_VS_OLD ? OLDN : "the MeatAxe"}` : "",
      notRun.length ? `${notRun.length} not run (a smaller n already timed out)` : "",
      unattr.length ? `${unattr.length} not attributed` : "",
    ].filter(Boolean).join(", ");

    const k = $("kpis");
    Charts.clear(k);
    k.appendChild(kpi(`PreservedForms speed-up vs ${OLDN}`, pg ? fmtRatio(pg) : "–",
      `geometric mean over ${allComp.length} cases where both return the same forms${allComp.some((p) => p.bound) ? ` (${allComp.filter((p) => p.bound).length} where one ran out of time, counted with the time limit)` : ""}; ${NEWN} is faster in ${allComp.length ? Math.round(100 * pWins / allComp.length) : 0}% of them`));
    k.appendChild(kpi(INT_VS_OLD ? `MatrixIntertwiners speed-up vs ${OLDN}` : "MatrixIntertwiners speed-up vs MeatAxe", ig ? fmtRatio(ig) : "–",
      `geometric mean over ${ints.length} inputs${ints.some((x) => x.bound) ? ` (${ints.filter((x) => x.bound).length} where one side ran out of time, counted with the time limit)` : ""}; faster in ${ints.length ? Math.round(100 * iWins / ints.length) : 0}% of them`));
    k.appendChild(kpi(`Cases where ${NEWN} finds more forms`, String(more.length),
      `${OLD_IS_MASTER ? "mostly reducible groups, where master returns nothing. " : ""}Fewer forms than ${OLDN}: ${fewer.length}`,
      fewer.length ? ["bad", `${fewer.length} with fewer forms`] : ["good", `never fewer forms than ${OLDN}`]));
    const bad = invalid.length + wrongInt.length;
    // how the intertwiner bases were checked (check_kind is written by run.py)
    const ck = (x) => x.r.check_kind || "";
    const nSpan = INTS.filter((x) => ck(x) === "span").length;
    const nDim = INTS.filter((x) => ck(x) && ck(x) !== "span" && !/not compared/.test(ck(x))).length;
    const nIndep = INTS.filter((x) => ck(x) !== "span" && !/not compared/.test(ck(x)) && /independent/.test(ck(x))).length;
    const nNot = INTS.filter((x) => /not compared/.test(ck(x))).length;
    const intCheckText = [
      nSpan ? `${nSpan} have the same span as the MeatAxe's basis` : "",
      nDim ? `${nDim} were checked to intertwine${nIndep ? ` (${nIndep} of them also to be linearly independent)` : ""} and have the dimension the MeatAxe finds` : "",
      nNot ? `${nNot} were checked to intertwine, but not compared, because the MeatAxe timed out` : "",
    ].filter(Boolean).join("; ") || "none checked";
    k.appendChild(kpi("Correctness checks", bad ? String(bad) + " failed" : "all passed",
      `every returned form is checked with ScalarsOfPreservedForm. Intertwiner bases: ${intCheckText}${INT_VS_OLD ? `; the dimension is also compared with ${OLDN}` : ""}.`,
      bad ? ["bad", `${invalid.length} invalid forms, ${wrongInt.length} wrong intertwiner spaces`] : ["good", "no wrong results"]));
    const toCard = kpi("Timeouts and errors", String(tPres.length + tIntAll.length),
      `PreservedForms: ${tPres.length} ${tPres.length === 1 ? "case" : "cases"} (${tPres.filter((p) => p.btimeout).length} in ${NEWN}, ${tPres.filter((p) => p.mtimeout).length} in ${OLDN}). MatrixIntertwiners: ${tIntAll.length} inputs, each counted once: ${intToText}${INT_UNMEASURED.length ? ` (${INT_UNMEASURED.length} more inputs were not measured in one run because the MeatAxe timed out first; they are left out)` : ""}. Limits ${META.timeout_s || "?"} s / ${META.timeout_int_s || "?"} s per case.`,
      tPres.length + tIntAll.length ? ["warn", "click to list them"] : ["good", "none"]);
    if (tPres.length + tIntAll.length) {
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
      ig ? `MatrixIntertwiners is ${ig >= 1 ? fmtRatio(ig) + " faster" : fmtRatio(1 / ig) + " slower"} than ${INT_VS_OLD ? `in ${OLDN}` : "MTX.BasisModuleHomomorphisms"} overall.` : "",
      caseG.length ? `It is fastest relative to ${INT_VS_OLD ? OLDN : "the MeatAxe"} on "${caseG[0][0]}" (${fmtRatio(caseG[0][1])}) and slowest on "${caseG[caseG.length - 1][0]}" (${fmtRatio(caseG[caseG.length - 1][1])}).` : "",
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
    Charts.ratioBars($("ov-i-q"), Object.assign({ items: groupBars(ints, (x) => x.q, (k) => "q = " + k, (a, b) => a - b), goodLabel: `${INTN} faster →`, badLabel: `← ${REFN} faster` }, colors));
    Charts.ratioBars($("ov-i-n"), Object.assign({ items: groupBars(ints, (x) => x.pn, (k) => "n = " + k, (a, b) => a - b), goodLabel: `${INTN} faster →`, badLabel: `← ${REFN} faster` }, colors));
    Charts.ratioBars($("ov-p-fam"), Object.assign({ left: 80, items: groupBars(comp, (p) => p.fam, (k) => k, (a, b) => FAMS.indexOf(a) - FAMS.indexOf(b), (k) => { state.sumOpen["sum-pres"] = k; go("pres"); }), goodLabel: `${NEWN} faster →`, badLabel: `← ${OLDN} faster` }, colors));
    Charts.ratioBars($("ov-i-case"), Object.assign({ left: 118, items: groupBars(ints, (x) => x.case, (k) => k, (a, b) => CASES.indexOf(a) - CASES.indexOf(b), (k) => { state.sumOpen["sum-int"] = k; go("int"); }), goodLabel: `${INTN} faster →`, badLabel: `← ${REFN} faster` }, colors));

    // phase shares per family / case
    // phase breakdown (also used to be on the suite tabs; kept here, near the top)
    const toPres = (f) => () => { state.sumOpen["sum-pres"] = f; go("pres"); };
    const toInt = (c) => () => { state.sumOpen["sum-int"] = c; go("int"); };
    // both charts of a suite cover the same cases (both finished, same result), so their sums can be compared
    const presBoth = (p) => p.comparable && p.branch && p.branch.run && p.master && p.master.run;
    const presRows = (version) => FAMS.map((f) => ({ key: f, label: f, onClick: toPres(f),
      items: bigOnly(GRID.filter((p) => p.fam === f && presBoth(p)), (p) => p.fam).map((p) => p[version].run) }));
    phaseBreakdown("ov-phase-branch", presRows("branch"), BRANCH_PH, (runs) => meanShares(runs, BRANCH_PH));
    phaseBreakdown("ov-phase-master", presRows("master"), OLD_PH, (runs) => meanShares(runs, OLD_PH));
    const intRows = CASES.map((c) => ({ key: c, label: c, onClick: toInt(c), items: bigOnly(INTS.filter((x) => x.case === c && intBoth(x)), (x) => x.case) }));
    phaseBreakdown("ov-phase-int", intRows, INT_PH, (xs) => meanShares(xs.map((x) => x.r.run).filter(Boolean), INT_PH));
    phaseBreakdown("ov-phase-mtx", intRows, REF_PH, refShares);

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
      value: (c, s) => c.cnt[s.key] || 0, percent: true, valueLabel: "computations", format: (v) => String(Math.round(v)), left: 118,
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

  // the old version's time of a pair as shown next to the new one's: not for a different result
  const oldTimeText = (p, extra) => (p.mtimeout ? toText(p.master) : p.diff ? "not compared (different result)" : fmtMs(p.mms) + (extra || ""));
  function pairTooltip(p) {
    const rows = [
      { label: NEWN, value: p.btimeout ? toText(p.branch) : fmtMs(p.bms), color: css("--series-1") },
      { label: OLDN, value: oldTimeText(p), color: css("--series-2") },
      { label: "speed-up", value: spText(p) + (p.bound ? " (a timeout counted with the time limit)" : "") },
      { label: `forms (${NEWN})`, value: formsText(p.branch) },
      { label: `forms (${OLDN})`, value: formsText(p.master) },
    ];
    const notes = [];
    if (p.status === "more") notes.push(`${NEWN} finds more forms than ${OLDN}, so the times are not directly comparable.`);
    if (p.status === "fewer") notes.push(`${NEWN} finds FEWER forms than ${OLDN}.`);
    if (p.status === "invalid") notes.push("A returned form failed the check.");
    const s = p.solves[0];
    if (s) notes.push(`${s.cyclic ? "cyclic element found" : "best element: " + blocksOf(s.g_blocks, s.g_sizes) + " Frobenius blocks"} · ${s.conditions} conditions · ${exitReason(s)}`);
    return { title: p.label, rows, note: notes };
  }

  function solveTable(solves, opts) {
    opts = opts || {};
    const last = solves[solves.length - 1];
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
        el("td", {}, [s.gcd_exit ? statusBadge("good", "gcd exit") : s.cyclic ? statusBadge("good", "yes") : s.g_blocks == null ? statusBadge("warn", "still searching") : statusBadge("warn", "no")]),
        el("td", { class: "num", text: s.gcd_exit ? "–" : s.g_blocks == null ? (s.g_sizes ? `(so far) ${blocksOf(s.best_g_blocks, s.g_sizes)} / ${blocksOf(s.best_h_blocks, s.h_sizes)}` : "searching") : `${blocksOf(s.g_blocks, s.g_sizes)} / ${blocksOf(s.h_blocks, s.h_sizes)}`, title: candText(s) }),
        el("td", { class: "num", text: String(s.candidates || (s.cand_degs || []).length) }),
        el("td", { class: "num", text: String(s.vectors) }),
        el("td", { class: "num", text: String(s.conditions) }),
        el("td", {}, [spark, el("span", { class: "mono", text: " " + kt })]),
        (() => { const td = el("td", { text: opts.stopped && s === last ? finishText(s, true) : exitReason(s) + ((s.verify || []).filter((v) => v === "rejected").length ? ` (${s.verify.filter((v) => v === "rejected").length} rejected checks)` : "") });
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
      { label: INTN, value: x.timeout ? "timeout" : fmtMs(x.mine), color: css("--series-1") },
      { label: REFN, value: x.reftimeout ? "timeout" : fmtMs(x.mtx), color: css("--series-2") },
      { label: "speed-up", value: spText(x) + (x.bound ? " (a timeout counted with the time limit)" : "") },
      { label: "Hom dimension", value: x.r.dim != null ? String(x.r.dim) : "–" },
    ];
    const notes = [];
    if (x.ok === false) notes.push("RESULT DIFFERS FROM THE MEATAXE");
    if (x.timeout) notes.push(`Stopped after ${x.r.timeout_s || "?"} s (all repetitions of both methods together).`);
    const s = x.solve;
    if (s) notes.push(`${s.gcd_exit ? "gcd test" : s.cyclic ? "cyclic element found" : "best element: " + blocksOf(s.g_blocks, s.g_sizes) + " Frobenius blocks"} · ${s.conditions} conditions · ${exitReason(s)}`);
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

  // the step that grows fastest among those with at least 5% of the time at the largest n
  const topStep = (r, phaseKeys) => {
    const relevant = phaseKeys.filter((k) => r.phase[k] && r.bigShare[k] >= 0.05);
    return relevant.length ? relevant.reduce((a, b) => (r.phase[b].k > r.phase[a].k ? b : a)) : null;
  };
  // A few lines instead of the full table: typical exponents, where the new code grows faster than
  // the old one, and the step most often limiting for larger n. labels: [row kind, new, old].
  function growthSummary(boxId, rows, phaseKeys, labels) {
    const box = $(boxId);
    Charts.clear(box);
    const kOf = (e) => (e ? e.k : null);
    const fmtK = (k) => (k == null ? "–" : "n^" + k.toFixed(1));
    const kn = rows.map((r) => kOf(r.eNew)).filter((k) => k != null), ko = rows.map((r) => kOf(r.eOld)).filter((k) => k != null);
    const diffs = rows.filter((r) => r.eNew && r.eOld).map((r) => ({ r, d: r.eNew.k - r.eOld.k }));
    const faster = diffs.filter((x) => x.d > 0.3).sort((a, b) => b.d - a.d);
    const slower = diffs.filter((x) => x.d < -0.3);
    const tops = {};
    for (const r of rows) { const t = topStep(r, phaseKeys); if (t) (tops[t] = tops[t] || []).push(r.key); }
    const topList = Object.entries(tops).sort((a, b) => b[1].length - a[1].length);
    const many = labels[0] === "family" ? "families" : labels[0] + "s";
    const chip = (x) => {
      const b = el("button", { class: "chip", type: "button", text: `${x.r.key} ${fmtK(x.r.eNew.k)} vs ${fmtK(x.r.eOld.k)}` });
      b.addEventListener("click", x.r.onClick);
      return b;
    };
    const items = [
      ["typical growth", `${labels[1]} ≈ ${fmtK(kn.length ? median(kn) : null)}` + (labels[2] ? `, ${labels[2]} ≈ ${fmtK(ko.length ? median(ko) : null)}` : "") + ` (median over ${kn.length} ${many})`],
    ];
    if (labels[2]) {
      items.push([`grows faster than ${labels[2]}`, faster.length ? el("span", { class: "chips" }, faster.map(chip)) : statusBadge("good", "none")]);
      items.push([`grows slower than ${labels[2]}`, `${slower.length} of ${diffs.length} ${many}`]);
    }
    items.push(["likely bottleneck at larger n", topList.length ? topList.map(([k, fs]) => `${PH[k].label} (${fs.length})`).join(", ") : "–"]);
    const help = {
      "typical growth": "Fitted exponent k in time ≈ c·n^k: least-squares slope of log(time) against log(n) over the three largest n of each field size, median over field sizes, then the median over all rows. Below about 2, n is still too small for the asymptotic cost to show.",
      "likely bottleneck at larger n": "For each row: of the steps with at least 5% of the time at the largest n, the one with the largest exponent. Counted over the rows; the full table below has the numbers.",
    };
    help[`grows faster than ${labels[2]}`] = `Rows where the exponent of ${labels[1]} is more than 0.3 above that of ${labels[2]}: ${labels[1]} loses ground for larger n there, even if it wins now. Click to open it in the case explorer.`;
    help[`grows slower than ${labels[2]}`] = `Rows where the exponent of ${labels[1]} is more than 0.3 below that of ${labels[2]}.`;
    Object.assign(HELP, help);   // kvList shows HELP[label] on hover
    box.appendChild(kvList(items));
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
      const top = topStep(r, phaseKeys);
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
    return card;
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
      items: noCyc.map((x) => ({ title: x.label, meta: `g: ${blocksOf(x.s.g_blocks, x.s.g_sizes)} blocks, h: ${blocksOf(x.s.h_blocks, x.s.h_sizes)} after ${x.s.candidates} candidates · search ${fmtMs(x.s.find_cyclic_ns / 1e6)} of ${fmtMs(x.total)}`, value: `${x.s.g_blocks} blocks`, onClick: x.onClick })),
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
    for (const c of cats) c.note = () => sumNote(visStats(c.sh));
    const used = keys.filter((k) => cats.some((c) => c.sh[k] > 0));
    Charts.stack($(id), { categories: cats, segments: segs(used), value: (c, sg) => (Charts.isHidden(sg.key) ? c.sh[sg.key] : visStats(c.sh)[sg.key]), percent: true, hideValue: true, shareLabel: "mean share", left: 118,
      rowNote: (c) => `median ${fmtMs(visStats(c.sh)._med)}`, rowNoteW: 110 });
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
      { label: `time per phase (${NEWN})`, get: (r) => miniStack(r.shares, BRANCH_PH), title: "mean share of each algorithm step over the cases (each case counts once); hover for numbers, click the row for more" },
      { label: "median", num: true, get: (r) => fmtRatio(r.med) },
      { label: `${NEWN} faster`, num: true, get: (r) => r.nok ? `${r.wins} of ${r.nok}` : "–" },
      { label: "best", get: (r) => r.best ? `${spText(r.best)} (${where(r.best)})` : (r.more && !r.nok ? `${OLDN} finds fewer forms${OLD_IS_MASTER ? " (reducible)" : ""}` : "–") },
      { label: "worst", get: (r) => r.worst ? `${spText(r.worst)} (${where(r.worst)})` : (r.more && !r.nok ? `${NEWN}: ${fmtMs(r.tmin)} – ${fmtMs(r.tmax)}` : "–") },
      { label: `median time ${NEWN}`, num: true, get: (r) => fmtMs(r.t1), title: "median over the comparable cases (same forms in both versions)" },
      { label: `median time ${OLDN}`, num: true, get: (r) => (!r.nok ? "not comparable" : fmtMs(r.t2)), title: "median over the comparable cases (same forms in both versions)" },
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
    const presRows = FAMS.map((f) => {
      const ps = GRID.filter((p) => p.fam === f);
      const phase = {};
      for (const k of BRANCH_PH.filter((k) => k !== "other")) phase[k] = exponent(ps, (p) => (bR(p) ? phaseMs(bR(p), BRANCH_PH)[k] : null));
      const big = bigShares(ps, bR, BRANCH_PH);
      // the old version's exponent only where it returns the same forms (master gives up on reducible groups)
      const same = ps.filter((p) => p.status !== "more");
      return { key: f, eNew: exponent(ps, (p) => p.bms), eOld: same.length ? exponent(same, (p) => p.mms) : null, phase, bigShare: big.sh, bigN: big.n, onClick: () => explore("preserved", f) };
    });
    growthSummary("pres-growth", presRows, BRANCH_PH.filter((k) => k !== "other"), ["family", NEWN, OLDN]);
    scalingTable("pres-scaling", presRows, BRANCH_PH.filter((k) => k !== "other"), ["family", NEWN, OLDN]);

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
        shares: meanShares(xs.map((x) => x.r.run).filter(Boolean), INT_PH),
        pairShares: meanShares(xs.filter(intBoth).map((x) => x.r.run), INT_PH), mtxShares: refShares(xs.filter(intBoth)) }, summaryStats(xs, ["mine", "mtx"]));
    });
    summaryTable("sum-int", [
      { label: "case", get: (r) => r.key },
      { label: "geo. mean", num: true, get: (r) => ratioBadge(r.g) },
      { label: "time per phase", get: (r) => miniStack(r.shares, INT_PH), title: "mean share of each algorithm step over the cases (each case counts once); hover for numbers, click the row for more" },
      { label: "median", num: true, get: (r) => fmtRatio(r.med) },
      { label: `faster than ${INT_VS_OLD ? OLDN : "MTX"}`, num: true, get: (r) => r.nok ? `${r.wins} of ${r.nok}` : "–" },
      { label: "best", get: (r) => r.best ? `${spText(r.best)} (${where(r.best)})` : "–" },
      { label: "worst", get: (r) => r.worst ? `${spText(r.worst)} (${where(r.worst)})` : "–" },
      { label: "median time", num: true, get: (r) => fmtMs(r.t1) },
      { label: `median ${INT_VS_OLD ? OLDN : "MTX"}`, num: true, get: (r) => fmtMs(r.t2) },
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
    divLegend($("int-legend"), `${INTN} faster`, `${REFN} faster`);

    const rOf = (x) => x.r.run;
    const intRows = CASES.map((c) => {
      const xs = INTS.filter((x) => x.case === c);
      const phase = {};
      for (const k of INT_PH.filter((k) => k !== "other")) phase[k] = exponent(xs, (x) => (rOf(x) ? phaseMs(rOf(x), INT_PH)[k] : null));
      const big = bigShares(xs, rOf, INT_PH);
      return { key: c, eNew: exponent(xs, (x) => x.mine), eOld: exponent(xs, (x) => x.mtx), phase, bigShare: big.sh, bigN: big.n, onClick: () => explore("intertwiners", c) };
    });
    growthSummary("int-growth", intRows, INT_PH.filter((k) => k !== "other"), ["case", INTN, REFN]);
    scalingTable("int-scaling", intRows, INT_PH.filter((k) => k !== "other"), ["case", INTN, REFN]);

    const box = $("int-findings");
    Charts.clear(box);
    const ok = INTS.filter((x) => x.speedup && x.ok && x.mine + x.mtx > 2);
    findingCard(box, {
      title: `Slowest against ${INT_VS_OLD ? OLDN : "the MeatAxe"}`, why: INT_VS_OLD ? `Inputs where ${OLDN} was faster, worst first; open one to compare the steps.` : "Inputs where the MeatAxe wins, worst first. Usually inputs without cyclic elements; open one to see which step costs the time.",
      items: [...ok].sort((a, b) => a.speedup - b.speedup).filter((x) => x.speedup < 1).map((x) => ({ title: x.label, meta: `${INTN} ${fmtMs(x.mine)} · ${REFN} ${fmtMs(x.mtx)}${x.solve ? ` · ${blocksOf(x.solve.g_blocks, x.solve.g_sizes)} blocks, ${x.solve.conditions} conditions` : ""}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
      emptyText: `Never slower than ${INT_VS_OLD ? OLDN : "the MeatAxe"}.`, emptyGood: true,
    });
    findingCard(box, {
      title: "Largest speed-ups", why: `Inputs where ${INTN} gains the most.`,
      items: [...ok].sort((a, b) => b.speedup - a.speedup).filter((x) => x.speedup > 1).map((x) => ({ title: x.label, meta: `${INTN} ${fmtMs(x.mine)} · ${REFN} ${fmtMs(x.mtx)}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
    });
    const wrong = INTS.filter((x) => x.ok === false);
    findingCard(box, {
      title: INT_VS_OLD ? `Results that differ from the MeatAxe or ${OLDN}` : "Results that differ from the MeatAxe", count: wrong.length,
      why: `Dimension or span of the intertwiner space differs from MTX.BasisModuleHomomorphisms${INT_VS_OLD ? `, or the dimension differs from ${OLDN}` : ""}.`,
      items: wrong.map((x) => ({ title: x.label, meta: `dim ${x.r.dim} vs MeatAxe ${x.r.mtx_dim} (${x.r.check_kind})${INT_VS_OLD ? ` · ${OLDN}: ${x.ref.dim}` : ""}`, value: "", onClick: () => exploreInt(x) })),
      emptyText: INT_VS_OLD ? `Every result matches the MeatAxe and ${OLDN}.` : "Every result matches the MeatAxe.", emptyGood: true,
    });
    const early = INTS.filter((x) => x.solve && x.speedup && (x.solve.gcd_exit || (x.solve.kernel || [])[0] === 0)).sort((a, b) => b.speedup - a.speedup);
    findingCard(box, {
      title: "Hom = 0 detected early", count: early.length,
      why: "The gcd test on minimal polynomials, or the first condition, already proved that no intertwiner exists. These are the cheapest possible runs; inputs with Hom = 0 that are not in this list needed more work.",
      items: early.map((x) => ({ title: x.label, meta: `${x.solve.gcd_exit ? "gcd test" : "first kernel was 0"} · ${fmtMs(x.mine)} vs ${REFN} ${fmtMs(x.mtx)}`, value: fasterText(x.speedup), onClick: () => exploreInt(x) })),
      max: 6,
    });
    const runs = INTS.filter((x) => x.r.run).map((x) => ({ label: x.label, run: x.r.run, total: x.mine, reps: (x.r.totals_ns || []).map((t) => t / 1e6), onClick: () => exploreInt(x) }));
    const solveItems = INTS.filter((x) => x.solve).map((x) => ({ s: x.solve, label: x.label, total: x.mine, onClick: () => exploreInt(x) }));
    commonFindings(box, runs, INT_PH, solveItems, INTN, REFN);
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
    if (!state.x) state.x = { suite: FAMS.length || !CASES.length ? "preserved" : "intertwiners", fam: FAMS[0] || CASES[0] || "", pn: null, pq: null };
    const x = state.x;
    // a selection without PreservedForms cases (e.g. a master run of the MeatAxe baseline only)
    if (x.suite === "preserved" && !FAMS.length && !NAMED.length && CASES.length) x.suite = "intertwiners";
    if (x.suite === "intertwiners" && !CASES.includes(x.fam)) x.fam = CASES[0] || "";
    if (x.suite === "preserved" && !FAMS.includes(x.fam) && !(x.fam || "").startsWith("named:")) x.fam = FAMS[0] || "";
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
          return { fill, text: spText(p), textColor: inkOn(fill), tooltip: pairTooltip(p), selected: cur === p, outline: p.status === "more" || p.status === "fewer", outlineColor: inkOn(fill), onClick: () => explorePair(p) };
        },
      });
    } else {
      $("x-nav-note").textContent = `Every (n, q) that was run for ${x.fam}. Colour: speed-up against ${x.suite === "preserved" ? OLDN : INT_VS_OLD ? OLDN : "the MeatAxe"}; the selected run has a dark frame. Click a cell to switch, or use the arrow keys (← → n, ↑ ↓ q). The address bar links to this run.`;
      Charts.heatmap($("x-nav"), {
        rows: ns.map((n) => ({ key: n, label: "n = " + ((items.find((it) => it.pn === n) || {}).n || n) })), cols: qs.map((q) => ({ key: q, label: String(q) })), xTitle: "field size q", left: 74, cellH: 26,
        cell: (r, c) => {
          const it = items.find((y) => y.pn === r.key && y.pq === c.key);
          if (!it) return null;
          const tip = x.suite === "preserved" ? pairTooltip(it) : intTooltip(it);
          const click = () => { x.pn = it.pn; x.pq = it.pq; renderExplorer(); };
          if (it.timeout || it.status === "timeout") return { hatch: true, text: "T/O", tooltip: tip, onClick: click, selected: it === cur };
          const fill = divColor(it.speedup);
          return { fill, text: spText(it), textColor: inkOn(fill), tooltip: tip, onClick: click, selected: it === cur,
            outline: it.status === "more" || it.status === "fewer" || it.ok === false, outlineColor: it.status === "more" ? inkOn(fill) : css("--critical") };
        },
      });
    }
    divLegend($("x-nav-legend"), `${x.suite === "preserved" ? NEWN : INTN} faster`, `${x.suite === "preserved" ? OLDN : REFN} faster`);

    $("x-gap-code").textContent = gapCode(cur);
    if (state.tab === "explore") navHash("#" + ["explore", x.suite, x.fam].concat(named ? [] : [x.pn, x.pq]).map((v) => encodeURIComponent(String(v))).join("/"));
    if (x.suite === "preserved") renderExPair(cur); else renderExInt(cur);
    renderExContext(items, cur, named);
  }

  // GAP code that rebuilds the input of the selected run, written out in plain GAP (no benchmark helper
  // functions). The random calls are made in the same order as in gap/common.g (BenchPreservedCase,
  // BenchIntertwinerInput), so with the same seed the snippet builds exactly the benchmark's input.
  const GAP_FAMILY = {
    "Sp": ["gens := GeneratorsOfGroup(Sp(n, q));;"],
    "SO+": ["gens := GeneratorsOfGroup(SO(1, n, q));;   # plus type"],
    "SO-": ["gens := GeneratorsOfGroup(SO(-1, n, q));;   # minus type"],
    "SO odd": ["gens := GeneratorsOfGroup(SO(n, q));;   # odd dimension n"],
    "SU": ["gens := GeneratorsOfGroup(SU(n, r));;   # matrices over GF(r^2) = GF(q)"],
    "CSp": [
      "z := PrimitiveRoot(F);;",
      "D := DiagonalMat(Concatenation(ListWithIdenticalEntries(n/2, z), ListWithIdenticalEntries(n/2, One(F))));;",
      "gens := Concatenation(GeneratorsOfGroup(Sp(n, q)), [D]);;",
    ],
    "SL": ["gens := GeneratorsOfGroup(SL(n, q));;"],
    "Sp+Sp": [
      "m := n/2;; I := IdentityMat(m, F);;",
      "gens := Concatenation(List(GeneratorsOfGroup(Sp(m, q)), g -> DirectSumMat(g, I)),",
      "                      List(GeneratorsOfGroup(Sp(m, q)), h -> DirectSumMat(I, h)));;",
    ],
    "Sp2xSp": [
      "m := n/2;;",
      "gens := Concatenation(List(GeneratorsOfGroup(Sp(2, q)), g -> KroneckerProduct(g, IdentityMat(m, F))),",
      "                      List(GeneratorsOfGroup(Sp(m, q)), h -> KroneckerProduct(IdentityMat(2, F), h)));;",
    ],
  };
  const CONJ_GAP = [
    "P := RandomInvertibleMat(n, F);;                # Bs: the As in a random basis",
    "Bs := List(As, a -> P^-1 * a * P);;",
  ];
  const GAP_INPUT = {
    "random": ["As := List([1..2], i -> RandomInvertibleMat(n, F));;", ...CONJ_GAP],
    "random k=5": ["As := List([1..5], i -> RandomInvertibleMat(n, F));;", ...CONJ_GAP],
    "single": ["As := [RandomInvertibleMat(n, F)];;", ...CONJ_GAP],
    "non-isomorphic": [
      "As := List([1..2], i -> RandomInvertibleMat(n, F));;",
      "Bs := List([1..2], i -> RandomInvertibleMat(n, F));;",
    ],
    "S+T": [
      "m := QuoInt(n, 2);;",
      "As := List([1..2], i -> DirectSumMat(RandomInvertibleMat(m, F), RandomInvertibleMat(n - m, F)));;",
      ...CONJ_GAP,
    ],
    "non-split": [
      "m := QuoInt(n, 2);;",
      "BlockUpper := function(X, Z, Y)   # the matrix [[X, Z], [0, Y]]",
      "  local M;",
      "  M := NullMat(n, n, F);",
      "  M{[1..m]}{[1..m]} := X;  M{[1..m]}{[m+1..n]} := Z;  M{[m+1..n]}{[m+1..n]} := Y;",
      "  return M;",
      "end;;",
      "As := List([1..2], i -> BlockUpper(RandomInvertibleMat(m, F), RandomMat(m, n - m, F), RandomInvertibleMat(n - m, F)));;",
      ...CONJ_GAP,
    ],
    "S+S": [
      "m := n/2;;",
      "As := List([1..2], function(i) local X; X := RandomInvertibleMat(m, F); return DirectSumMat(X, X); end);;",
      ...CONJ_GAP,
    ],
    "S^4": [
      "m := n/4;;",
      "As := List([1..2], function(i) local X; X := RandomInvertibleMat(m, F); return DirectSumMat(X, X, X, X); end);;",
      ...CONJ_GAP,
    ],
    "regular C2^k": [
      "k := Log(n, 2);;",
      "# the permutation x -> x XOR 2^i of {0, ..., n-1}, shifted to {1, ..., n}",
      "flip := i -> PermList(List([0..n-1], function(x) if QuoInt(x, 2^i) mod 2 = 0 then return x + 2^i + 1; else return x - 2^i + 1; fi; end));;",
      "As := List([0..k-1], i -> PermutationMat(flip(i), n, F));;",
      "P := RandomInvertibleMat(n, F);; As := List(As, a -> P^-1 * a * P);;   # random basis",
      ...CONJ_GAP,
    ],
    "perm S_n": [
      "As := List([(1,2), PermList(Concatenation([2..n], [1]))], g -> PermutationMat(g, n, F));;   # (1,2) and the n-cycle",
      "P := RandomInvertibleMat(n, F);; As := List(As, a -> P^-1 * a * P);;   # random basis",
      ...CONJ_GAP,
    ],
    "dihedral": [
      "As := List([PermList(Concatenation([2..n], [1])), PermList(Reversed([1..n]))], g -> PermutationMat(g, n, F));;   # n-cycle and reflection",
      "P := RandomInvertibleMat(n, F);; As := List(As, a -> P^-1 * a * P);;   # random basis",
      ...CONJ_GAP,
    ],
    "non-abs. irred.": [
      "m := n/2;; K := GF(q^2);;",
      "B := Basis(AsVectorSpace(F, K));;                # GF(q^2) as a vector space over GF(q)",
      "As := List([1..2], i -> BlownUpMat(B, RandomInvertibleMat(m, K)));;",
      ...CONJ_GAP,
    ],
    "tensor 2 x m": [
      "m := n/2;;",
      "As := Concatenation(List([1..2], i -> KroneckerProduct(RandomInvertibleMat(2, F), IdentityMat(m, F))),",
      "                    List([1..2], i -> KroneckerProduct(IdentityMat(2, F), RandomInvertibleMat(m, F))));;",
      ...CONJ_GAP,
    ],
    "Sp dual": [
      "As := GeneratorsOfGroup(Sp(n, q));;",
      "P := RandomInvertibleMat(n, F);; As := List(As, a -> P^-1 * a * P);;   # random basis",
      "Bs := List(As, a -> TransposedMat(a^-1));;",
    ],
    "SL dual": [
      "As := GeneratorsOfGroup(SL(n, q));;",
      "P := RandomInvertibleMat(n, F);; As := List(As, a -> P^-1 * a * P);;   # random basis",
      "Bs := List(As, a -> TransposedMat(a^-1));;",
    ],
  };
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
    if (!cur) return lines.concat(["# no run selected"]).join("\n");
    const seedLines = (s, what) => [`Reset(GlobalMersenneTwister, ${s});; Reset(GlobalRandomSource, ${s});;   # ${what}`];
    if (named) {
      lines.push("ReadPackage(\"forms\", \"tst/interesting_groups.g\");;");
      lines.push(`G := ${x.fam.slice(6)};;`);
      lines.push("F := DefaultFieldOfMatrixGroup(G);;");
    } else {
      const body = pres ? GAP_FAMILY[x.fam] : GAP_INPUT[x.fam];
      if (!body) return lines.concat([`# no GAP code for "${x.fam}"`]).join("\n");
      lines.push("");
      lines.push(`n := ${cur.n};; q := ${cur.pq};; F := GF(q);;`);
      if (pres && x.fam === "SU") lines.push(`r := ${Math.round(Math.sqrt(cur.pq))};;`);
      if (seed != null) lines.push(...seedLines(seed, "the random state the benchmark used for this input"));
      lines.push(...body);
      if (pres) {
        lines.push("P := RandomInvertibleMat(n, F);;                # random basis change");
        lines.push("G := Group(List(gens, g -> ImmutableMatrix(F, P^-1 * g * P)));;");
      } else {
        lines.push("As := List(As, a -> ImmutableMatrix(F, a));; Bs := List(Bs, b -> ImmutableMatrix(F, b));;");
      }
    }
    lines.push("");
    if (seed != null) lines.push(...seedLines(`${seed} + 1000`, "random state of the first timed repetition"));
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
    const bRun = runOrPartial(p.branch), mRun = runOrPartial(p.master);
    const bPr = p.branch && !p.branch.run && p.branch.partial_run, mPr = p.master && !p.master.run && p.master.partial_run;
    const bPart = !!bPr, mPart = !!mPr;
    const reps = (r) => (r && r.totals_ns ? ` (runs: ${r.totals_ns.map((t) => fmtMs(t / 1e6)).join(", ")})` : "");
    exSummaryCard(p.label, [
      ["new version", el("span", {}, [el("b", { text: NEWN + ": " }), p.btimeout ? toText(p.branch) : fmtMs(p.bms) + reps(p.branch)])],
      ["old version", el("span", {}, [el("b", { text: OLDN + ": " }), oldTimeText(p, reps(p.master))])],
      ["speed-up", p.speedup ? (p.bound ? `${spText(p)} (${p.mtimeout ? OLDN : NEWN} ran out of time; counted with the time limit)` : ratioBadge(p.speedup)) : p.diff ? "– (different results: not comparable)" : "–"],
      ["n, q, generators", `${p.n}, ${p.q}, ${(p.branch || p.master || {}).ngens || "?"}`],
      ["forms found, new", formsText(p.branch) + (p.branch && p.branch.nforms_per_rep ? ` (per run: ${p.branch.nforms_per_rep.join(", ")})` : "")],
      ["forms found, old", formsText(p.master)],
      ["result", p.status === "fewer" ? statusBadge("bad", `${NEWN} finds fewer forms`) : p.status === "more" ? statusBadge("warn", `${NEWN} finds more forms`) : p.status === "ok" ? statusBadge("good", "same number of forms") : p.status],
      ["forms valid", p.invalid ? statusBadge("bad", "a form failed the check") : statusBadge("good", "all returned forms are preserved")],
    ]);
    // phases
    $("x-phase-note").textContent = "Time per phase on the same scale. Hover a segment for its time and share." +
      (p.diff ? ` ${OLDN} is not shown: it returns a different result here, so its time is not comparable.` : "") +
      (bPart || mPart ? ` A bar marked "until stopped" is the repetition that ran into the time limit: its phases up to the kill (the last ${Math.max(bPart ? bPr.snapshot_age_s || 0 : 0, mPart ? mPr.snapshot_age_s || 0 : 0)} s booked to the phase that was running then).` : "");
    // the old version's bar only where it computed the same thing
    const cats = [...runBars(p.branch, NEWN, BRANCH_PH), ...(p.diff ? [] : runBars(p.master, OLDN, OLD_PH))];
    const allKeys = uniq([...BRANCH_PH.filter((k) => k !== "other"), ...OLD_PH.filter((k) => k !== "other"), "other"]);
    Charts.stack($("x-phases"), { categories: cats, segments: segs(allKeys), value: (c, s) => c.ph[s.key] || 0, format: fmtMs, left: labelLeft(cats) });
    // steps
    const box = $("x-steps");
    Charts.clear(box);
    if ((p.branch && p.branch.provisional) || (p.master && p.master.provisional)) {
      box.appendChild(el("div", { class: "empty", text: "Provisional data: the run is still going, so only the median time of this case is known. Phases, steps and per-run times appear once the run has finished." }));
      if (!bRun) return;
    }
    const st = stepsOf(p.branch, NEWN);
    if (st.note) box.appendChild(el("p", { class: "note", text: st.note }));
    const g = el("div", { class: "grid cols-2" });
    box.appendChild(g);
    const sc = el("div", { class: "card" }, [el("h3", { text: "Scalars" }),
      el("p", { class: "note", text: "Possible scalars per generator from the characteristic polynomials; PreservedFormspace runs once per combination." })]);
    sc.appendChild(kvList(bRun ? bRun.scalars.map((s) => [s.kind, s.ok ? `${s.per_gen.join(" · ")} per generator = ${s.combos} combination${s.combos === 1 ? "" : "s"}, ${fmtMs(s.ns / 1e6)}` : `no scalar possible (${fmtMs(s.ns / 1e6)})`]) : [["–", "no data"]]));
    g.appendChild(sc);
    const fromRun = p.solves.length > 0;
    const solves = fromRun ? p.solves : st.solves;
    exSolveCards(g, solves, !fromRun && st.stopped);
    blockCharts(box, exItems(), p, (it) => (it.branch && it.branch.run ? it.branch.run.solves || [] : it.btimeout ? null : []),
      { g: "g: element of the group", h: "h: the matching element on the dual side" });
    box.appendChild(el("div", { style: "margin-top:14px" }, [solveTable(solves, { stopped: !fromRun && st.stopped })]));
  }

  function renderExInt(xi) {
    if (!xi) { exSummaryCard("No run selected", []); return; }
    const r = xi.r;
    const reps = (arr) => (arr ? ` (runs: ${arr.map((t) => fmtMs(t / 1e6)).join(", ")})` : "");
    const o = xi.ref;
    exSummaryCard(xi.label, [
      [INTN, xi.timeout ? toText(r) : fmtMs(xi.mine) + reps(r.totals_ns)],
      INT_VS_OLD ? [OLDN, xi.reftimeout ? toText(o) : fmtMs(xi.mtx) + reps(o.totals_ns)] : null,
      [INT_VS_OLD ? "MeatAxe (check only)" : "MeatAxe", (xi.mtx ? fmtMs(xi.mtx) + reps(r.mtx_ns) : r.mtx_timeout_s ? `timeout (> ${r.mtx_timeout_s} s)` : "–") + (r.mtx_from ? ` · not rerun: GAP's code, result from run ${runLabel(r.mtx_from)} on the same input` : "")],
      ["speed-up", xi.speedup ? (xi.bound ? `${spText(xi)} (${xi.reftimeout ? REFN : INTN} ran out of time; counted with the time limit)` : ratioBadge(xi.speedup)) : "–"],
      ["n, q, generators", `${xi.n}, ${xi.q}, ${r.ngens || "?"}`],
      ["module", r.irreducible == null ? "–" : r.irreducible ? (r.abs_irreducible ? "absolutely irreducible" : "irreducible, not absolutely irreducible") : "reducible"],
      ["Hom dimension", r.dim != null ? `${r.dim} (MeatAxe: ${r.mtx_dim}${INT_VS_OLD ? `, ${OLDN}: ${o.dim != null ? o.dim : "–"}` : ""})` : "–"],
      ["check", xi.ok == null ? "–" : xi.ok ? statusBadge("good", r.check_kind === "span" ? "same space as the MeatAxe's" : `passed: ${r.check_kind}`) : statusBadge("bad", "differs from the MeatAxe")],
    ].filter(Boolean));
    $("x-phase-note").textContent = `Time per phase of ${INTN} against ${INT_VS_OLD ? OLDN : "the MeatAxe"}, on the same scale.`;
    const cats = runBars(r, INTN, INT_PH);
    if (INT_VS_OLD) {
      cats.push(...runBars(o, OLDN, INT_PH));
    } else if (xi.mtx) cats.push({ key: "mtx", label: "MeatAxe", ph: mtxPhaseMs(r, xi.mtx) });
    Charts.stack($("x-phases"), { categories: cats, segments: segs([...INT_PH, ...MTX_PH.filter((k) => cats.some((c) => c.ph[k] > 0))]), value: (c, s) => c.ph[s.key] || 0, format: fmtMs, left: labelLeft(cats) });
    const box = $("x-steps");
    Charts.clear(box);
    const st = stepsOf(r, INTN);
    if (st.note) box.appendChild(el("p", { class: "note", text: st.note }));
    const g = el("div", { class: "grid cols-2" });
    box.appendChild(g);
    const solves = st.solves;
    exSolveCards(g, solves, st.stopped);
    blockCharts(box, exItems().filter((it) => !it.r.not_run), xi, (it) => (it.r.run ? it.r.run.solves || [] : it.timeout ? null : []),
      { g: "g: element for the As", h: "h: element for the Bs" });
    if (!solves.length) box.appendChild(el("div", { class: "empty", text: xi.timeout ? "The run timed out before it recorded any step (runs before 4 Dec 2026 also kept no steps of a finished repetition)." : "No steps recorded." }));
  }

  // one card per intertwiner computation, with its kernel trajectory
  function exSolveCards(g, solves, stopped) {
    const unf = (i) => !!stopped && i === solves.length - 1;
    solves.slice(0, 6).forEach((s, i) => {
      const card = el("div", { class: "card" }, [el("h3", { text: `Intertwiner computation ${solves.length > 1 ? i + 1 + " of " + solves.length + " " : ""}(${s.kind})` })]);
      card.appendChild(kvList([
        ["generators", String(s.d)],
        ["element search", s.gcd_exit ? statusBadge("good", "gcd test: no intertwiner exists") : `${elementText(s)}${s.find_cyclic_ns ? ` (${fmtMs(s.find_cyclic_ns / 1e6)})` : ""}`],
        candText(s) ? ["candidates", candText(s)] : null,
        ["path", s.path === "single generator" ? "one-generator formula (no random vectors)" : `${s.vectors} random vectors, ${s.conditions} conditions`],
        ["finished by", unf(i) ? finishText(s, true) : exitReason(s) + (rejectedOf(s) ? ` after ${rejectedOf(s)} rejected checks` : "")],
        ["result dimension", s.dim != null ? String(s.dim) : "–"],
        ["time", s.cent_record_ns == null ? (s.find_cyclic_ns ? `element search so far ${fmtMs(s.find_cyclic_ns / 1e6)}` : "see the phases above") : `Frobenius setup ${fmtMs((s.cent_record_ns - s.find_cyclic_ns) / 1e6)} · conditions ${fmtMs(s.cond_ns / 1e6)} · nullspaces ${fmtMs(s.nullspace_ns / 1e6)} · build & verify ${fmtMs(s.verify_ns / 1e6)}`],
      ].filter(Boolean)));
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
    const names = pres ? [NEWN, OLDN] : [INTN, REFN];
    const atQ = items.filter((it) => it.pq === cur.pq), atN = items.filter((it) => it.pn === cur.pn);
    $("x-ctx-n-title").textContent = `Time against n at q = ${cur.q}`;
    $("x-ctx-q-title").textContent = `Time against q at n = ${cur.n}`;
    const mk = (list, xOf) => [
      { name: names[0], color: css("--series-1"), points: list.map((it) => ({ x: xOf(it), y: newOf(it), timeout: toNew(it) })).filter((p) => p.y || p.timeout) },
      // the old version only where it returns the same result (master on a reducible group is fast because it finds nothing)
      { name: names[1], color: css("--series-2"), points: list.filter((it) => !pres || it.comparable).map((it) => ({ x: xOf(it), y: oldOf(it) })).filter((p) => p.y) },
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
      const ok = xs.filter(inSp);
      const g = geomean(ok.map((x) => x.speedup));
      const solves = xs.map((x) => x.solve).filter(Boolean);
      const cyc = solves.filter((s) => s.cyclic).length;
      const conds = solves.filter((s) => !s.gcd_exit && s.path !== "single generator").map((s) => s.conditions);
      const info = INT_INFO[c] || { tags: [], text: "" };
      const card = el("div", { class: "card case-card", style: "cursor:pointer", onclick: () => explore("intertwiners", c) }, [
        el("h3", {}, [el("span", { text: c }), el("span", { class: "badge" }, [el("i", { class: "dot", style: `background:${divColor(g)}` }), g ? fmtRatio(g) + " vs " + REFN : "–"])]),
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
      const g = geomean(ps.filter(inSp).map((p) => p.speedup));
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
        el("td", { class: "num", text: p.btimeout ? "timeout" : fmtMs(p.bms) }), el("td", { class: "num", text: p.mtimeout ? "timeout" : p.diff ? "–" : fmtMs(p.mms), title: p.diff ? "different result: not compared" : "" }),
        el("td", {}, [diff]), el("td", { text: formsText(p.master) }),
        el("td", { text: p.solves.length ? p.solves.map((x) => (x.gcd_exit ? "gcd" : x.cyclic ? "yes" : `no (${blocksOf(x.g_blocks, x.g_sizes)} blocks)`)).join(", ") : "–" }),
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
      const cols = ["family", "n", "q", `${NEWN} ms`, `${OLDN} ms`, "speed-up", "status", "timed out", `forms ${NEWN}`, `forms ${OLDN}`, "scalar combinations", "intertwiner computations", "cyclic element found", "conditions", "finished by"];
      const list = state.tOnlyTO ? PAIRS.filter((p) => p.btimeout || p.mtimeout) : PAIRS;
      const rows = list.map((p) => [
        p.fam === "named" ? "named:" + p.pn : p.fam, p.n, p.q,
        p.btimeout ? "timeout" : p.bms, p.mtimeout ? "timeout" : p.mms, p.speedup, p.status,
        p.btimeout && p.mtimeout ? `both (${toText(p.branch)} / ${toText(p.master)})` : p.btimeout ? `${NEWN}: ${toText(p.branch)}` : p.mtimeout ? `${OLDN}: ${toText(p.master)}` : "",
        formsText(p.branch), formsText(p.master),
        p.branch && p.branch.run ? p.branch.run.scalars.map((s) => s.kind[0] + ":" + s.combos).join(" ") : "",
        p.solves.length, p.solves.map((s) => (s.gcd_exit ? "gcd test" : s.cyclic ? "yes" : s.meataxe_fallback ? "no (MeatAxe)" : "no")).join(", "),
        p.solves.map((s) => s.conditions).join(" "), p.solves.map(exitReason).join("; "),
      ]);
      return { cols, rows, num: [1, 2, 3, 4, 5, 11], ms: [3, 4], ratio: [5], click: (i) => explorePair(list[i]) };
    }
    const cols = ["case", "n", "q", INTN + " ms", REFN + " ms", "speed-up", "timed out", "Hom dim", "module", "cyclic element found", "Frobenius blocks of g / h", "block sizes of g", "block sizes of h", "candidates", "vectors", "conditions", "finished by", "check"];
    const list = state.tOnlyTO ? INTS.filter((x) => x.timeout || x.reftimeout) : INTS;
    const rows = list.map((x) => {
      // a stopped case: the element of its last finished repetition, else what the stopped one recorded
      const r = x.r, s = x.solve || ((r.rep_run || r.partial_run || {}).solves || [])[0];
      // the reference's timeout only counts separately when it is another version (else it is the MeatAxe part of r)
      const refTO = INT_VS_OLD && x.reftimeout;
      return [x.case, x.n, x.q, x.timeout ? "timeout" : x.mine, x.reftimeout ? "timeout" : x.mtx, x.speedup,
        x.timeout && refTO ? `both (${toText(r)} / ${toText(x.ref)})` : x.timeout ? (INT_VS_OLD ? `${NEWN}: ` : "") + toText(r) : refTO ? `${OLDN}: ${toText(x.ref)}` : "", r.dim, r.irreducible == null ? "" : r.irreducible ? (r.abs_irreducible ? "abs. irred." : "irred.") : "reducible",
        s ? (s.gcd_exit ? "no element needed (gcd test)" : s.cyclic ? "yes" : s.g_blocks == null ? "still searching" : s.meataxe_fallback ? "no (MeatAxe fallback)" : "no") : "",
        s ? (s.g_blocks != null ? `${s.g_blocks} / ${s.h_blocks}` : s.best_g_blocks != null ? `${s.best_g_blocks} / ${s.best_h_blocks != null ? s.best_h_blocks : "?"} (best so far)` : "") : "",
        s && s.g_sizes ? sizesWords(s.g_sizes) + (s.g_blocks == null ? " (so far)" : "") : "",
        s && s.h_sizes ? sizesWords(s.h_sizes) + (s.g_blocks == null ? " (so far)" : "") : "",
        s ? s.candidates || (s.cand_degs || []).length : "", s ? s.vectors : "", s ? s.conditions : "", s ? (s.g_blocks == null && !s.gcd_exit ? "did not finish" : exitReason(s)) : "",
        x.ok == null ? "" : x.ok ? "ok" : "WRONG"];
    });
    return { cols, rows, num: [1, 2, 3, 4, 5, 7, 13, 14, 15], ms: [3, 4], ratio: [5], click: (i) => exploreInt(list[i]) };
  }

  // explanations of the "All results" columns (hover a header); version-named columns by their ending
  const COL_HELP = {
    "case": "The MatrixIntertwiners input family (see the Cases tab for how it is built).",
    "family": "The group family (see the Cases tab for how it is built); named:… are fixed groups.",
    "n": "Matrix dimension.", "q": "Field size.",
    "speed-up": "Old (or reference) time / new time; above 1× the new code is faster. ≥ / ≤: one side ran out of time and counts with the time limit. Empty when the two return different results.",
    "status": "ok: same forms; more / fewer: the new version finds more / fewer forms; timeout; invalid: a returned form failed the check.",
    "timed out": "Which side ran out of time (or crashed), and in which code.",
    "Hom dim": "Dimension of the intertwiner space Hom(As, Bs) that MatrixIntertwiners returned.",
    "module": "Structure of the module of the As, as found by the MeatAxe (irreducible, absolutely irreducible, reducible).",
    "cyclic element found": "Whether the search found an element whose Frobenius normal form has one block on both sides (the cheap case). In PreservedForms one entry per intertwiner computation.",
    "Frobenius blocks of g / h": "Number of blocks in the Frobenius normal form of the element g the solver used for the As, and of the matching element h for the Bs. 1 / 1 = cyclic, the cheap case; more blocks make every condition wider. With the MeatAxe fallback: the best element that was tried.",
    "block sizes of g": "Sizes of the Frobenius blocks of g (they add up to n). The largest is the degree of g's minimal polynomial. \"64 blocks of size 2\" means 64 blocks, each of size 2.",
    "block sizes of h": "The same for h, the element used for the Bs.",
    "candidates": "Elements tried (minimal polynomial computed) while searching for g and h.",
    "vectors": "Random vectors the solver used before it stopped.",
    "conditions": "Conditions = random vectors × generators: each is a polynomial evaluation and part of a nullspace computation. In PreservedForms one entry per intertwiner computation.",
    "finished by": "How the solver stopped (hover a row's value in the case explorer for details).",
    "check": "ok: the result intertwines and has the dimension the MeatAxe finds.",
    "scalar combinations": "Possible scalar combinations per form kind (b: bilinear, h: hermitian); PreservedFormspace runs once per combination.",
    "intertwiner computations": "How many intertwiner spaces PreservedForms computed for this group.",
  };
  function withColHelp(node, label) {
    const h = COL_HELP[label] || (/ ms$/.test(label) ? `Median time of ${label.slice(0, -3)} in ms.` : /^forms /.test(label) ? `Forms ${label.slice(6)} returned.` : null);
    if (!h) return node;
    node.classList.add("has-help");
    node.setAttribute("aria-description", h);
    Charts.attachTooltip(node, () => ({ title: label, note: [h] }));
    return node;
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
    t.appendChild(el("thead", {}, el("tr", {}, T.cols.map((c, j) => withColHelp(el("th", {
      class: (T.num.includes(j) ? "num " : "") + (state.tSort === j ? "sorted" + (state.tAsc ? " asc" : "") : ""), text: c,
      onclick: () => { if (state.tSort === j) state.tAsc = !state.tAsc; else { state.tSort = j; state.tAsc = true; } renderTable(); },
    }), c)))));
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
    m.appendChild(P(`Each suite runs in fresh GAP processes (${META.gap || "GAP"}) started by benchmarking/run.py, up to ${META.jobs || "?"} in parallel. Every run measures the working tree (or a commit given with --ref) and, unless left out, master (extracted with git archive into benchmarking/.cache/master). Every run is kept on its own and never merged with other runs (older ones can be marked deprecated with ./run.py --deprecate); the selectors at the top pick the two runs this page compares, and only cases measured in both are shown (now ${NEWV ? vLabel(NEWV) : "the branch"} against ${OLDV ? vLabel(OLDV) : "master"}). MatrixIntertwiners of the new version is compared with the old version's MatrixIntertwiners when the old version is new code with intertwiner results, otherwise with the MeatAxe (now ${INT_VS_OLD ? OLDN : "the MeatAxe"}).`));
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
      ["MatrixIntertwiners: As and Bs as described on the Cases tab. The MeatAxe side is timed as one call of ", code("MTX.BasisModuleHomomorphisms(GModuleByMats(As, F), GModuleByMats(Bs, F))"), " on fresh modules, which includes its irreducibility tests."],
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
  // master has no MatrixIntertwiners; its way of computing intertwiners is the MeatAxe. A full run times
  // MTX.BasisModuleHomomorphisms on every intertwiner input, so those times (measured in master's run,
  // not reused from an earlier one) become master's MatrixIntertwiners results: master is then the baseline
  // of both suites.
  // a MatrixIntertwiners case that ran out of time while the MeatAxe was running is the MeatAxe's timeout
  // (master's, below), not the new code's: for the new code it is simply not measured
  for (const v of VERS) for (const r of v.results) if (v.role !== "master" && r.k.startsWith("i|") && r.to && r.tin === "MeatAxe") { r.to = 0; r.mto = 1; }
  for (const v of VERS) {
    if (v.role !== "master" || v.results.some((r) => r.k.startsWith("i|"))) continue;
    for (const w of VERS) {
      if (w.role === "master" || w.run !== v.run) continue;
      for (const r of w.results) {
        if (!r.k.startsWith("i|")) continue;
        if (r.m && !r.mf) v.results.push({ k: r.k, n: r.n, q: r.q, t: r.m, f: r.bad ? null : r.f, run: v.run, mtx: 1, ph: r.mph, rt: r.mrt });
        else if (r.mto) v.results.push({ k: r.k, n: r.n, q: r.q, to: 1, tin: "MeatAxe", run: v.run, mtx: 1 });
      }
    }
  }
  const MIN_MS = 5;           // ignore cases faster than this in both versions (timer noise)
  // a history record's time for speed-ups: its median, or for a timeout its time limit (tl, s)
  const effT = (r) => (!r ? null : r.to ? (r.tl && !r.nr ? r.tl * 1000 : null) : r.t != null ? r.t : null);
  const vName = vLabel;
  const vShort = (v) => `${v.name.length > 14 ? v.name.slice(0, 13) + "…" : v.name} ${v.commit.slice(0, 7)}${v.dirty ? "+" : ""} ${runLabel(runOf(v)).replace(/^(\d+ \w+) \d{4}/, "$1")}${v.deprecated ? " (depr.)" : ""}`;
  const phUs = (ph) => { const o = {}; for (const k in ph || {}) o[k] = ph[k] * 1e3; return o; };   // µs -> ns for PH[k].f
  const SHORT = { scalars: "scalars", cyclic: "cyclic el.", setup: "Frobenius", cond: "conditions", nullspace: "nullspaces", verify: "verify", filter: "filter", fallback: "MTX fallback", m_irr: "MTX irred.", m_hom: "MTX hom.", m_inv: "extraction", m_quad: "quadratic", other: "other" };
  const resMap = (v) => v._map || (v._map = new Map(v.results.map((r) => [r.k, r])));
  const famOfKey = (k) => k.split("|")[1];


  // ---- ranking of several versions
  // Everything below is computed on the cases that every ticked version of the suite measured
  // ("common cases"), so all versions are judged on the same inputs. Timing averages use the
  // common cases that all of them finished with the same result (same number of forms / same
  // dimension) and that take ≥ MIN_MS somewhere: like the overview, which only averages cases
  // where both versions agree.
  // speed-up of a version against the reference code measured in its own run, per case key:
  // master's PreservedForms (only where master returns the same forms) or the MeatAxe
  function sameRun(v, pre) {
    const memo = v._sr || (v._sr = {});
    if (memo[pre]) return memo[pre];
    const out = new Map();
    if (v.role !== "master") {
      const m = pre === "p" ? VERS.find((w) => w.role === "master" && w.run === v.run) : null;
      for (const [k, r] of resMap(v)) {
        if (!k.startsWith(pre + "|") || r.to || !r.t) continue;
        if (pre === "p") {
          const mr = m && resMap(m).get(k);
          if (r.ref && mr && !mr.to && mr.f === r.f && Math.max(r.ref, r.t) >= MIN_MS) out.set(k, r.ref / r.t);
        } else if (r.m && !r.mf && Math.max(r.m, r.t) >= MIN_MS) out.set(k, r.m / r.t);
      }
    }
    return (memo[pre] = out);
  }

  // PreservedForms: speed-up = baseline version's time / version's time.
  // MatrixIntertwiners: speed-up = MeatAxe time / version's time, with the MeatAxe time stored with that
  // version's result (measured in its run, or reused from an earlier run on the same input: r.mf).
  function rankModel(vs, pre, base) {
    const mtx = false;   // both suites: baseline time / version time (master's intertwiner times are the MeatAxe's)
    const keySets = vs.map((v) => new Set([...resMap(v)].filter(([k, r]) => k.startsWith(pre + "|") && !r.nr).map(([k]) => k)));
    const common = keySets.length ? [...keySets[0]].filter((k) => keySets.every((s) => s.has(k))) : [];
    const cases = common.map((k) => {
      const recs = vs.map((v) => resMap(v).get(k));
      const [, fam, pn, pq] = k.split("|");
      const isNamed = fam === "named";
      const fs = recs.filter((r) => !r.to && r.f != null).map((r) => r.f);
      const maxF = fs.length ? Math.max(...fs) : null;
      // timed: every version finished or ran out of time (counted with its time limit, see limitMs), at
      // least one finished, and the finished ones agree; with a timeout, a finished PreservedForms version
      // must have found forms (no forms, e.g. master on a reducible group, is a different result)
      const fin = recs.filter((r) => !r.to && r.t != null);
      const anyTO = recs.some((r) => r.to);
      const timed = fin.length > 0 && recs.every((r) => effT(r) != null) && new Set(fin.map((r) => r.f)).size === 1 &&
        (!anyTO || pre !== "p" || fin.every((r) => r.f > 0)) && Math.max(...recs.map((r) => effT(r))) >= MIN_MS;
      const r0 = recs.find((r) => r.n != null && r.q != null);   // timeout records may lack n, q
      const n = r0 ? r0.n : +pn, q = r0 ? r0.q : +pq;
      // allFin: every version finished (phase charts: a timeout has no phases)
      return { k, recs, fam: isNamed ? "named" : fam, isNamed, pn: isNamed ? pn : +pn, pq: +pq, n, q, timed, allFin: timed && !anyTO, maxF,
        label: isNamed ? `${pn} (named group)` : `${fam}  n=${n} q=${q}` };
    });
    const bi = vs.indexOf(base);
    // null where both this version and the baseline ran out of time (nothing known)
    const ratio = (c, i) => (c.recs[bi].to && c.recs[i].to && i !== bi ? null : effT(c.recs[bi]) / effT(c.recs[i]));
    const stats = vs.map((v, i) => {
      const timed = cases.filter((c) => c.timed);
      const ratios = timed.map((c) => ratio(c, i)).filter((x) => x != null);
      const nBound = timed.filter((c) => ratio(c, i) != null && (c.recs[i].to || c.recs[bi].to)).length;
      const reused = mtx ? cases.filter((c) => c.recs[i].mf).length : 0;
      // the reference measured in the same run as this version: master's PreservedForms (only where it
      // returns the same forms) or the MeatAxe; free of machine drift between runs
      const rs = [...sameRun(v, pre).values()];
      const refG = geomean(rs), refN = rs.length;
      const recs = cases.map((c) => c.recs[i]);
      return { v, g: !mtx && i === bi ? 1 : geomean(ratios), ratios, nTimed: timed.length, nBound, reused,
        mfFrom: mtx ? uniq(cases.map((c) => c.recs[i].mf).filter(Boolean)) : [],
        to: recs.filter((r) => r.to).length, bad: recs.filter((r) => r.bad).length,
        // all timeouts of this version in the suite, also on inputs another ticked version did not measure
        toAll: [...resMap(v)].filter(([k, r]) => k.startsWith(pre + "|") && r.to).length,
        fewer: cases.filter((c) => !c.recs[i].to && c.maxF != null && c.recs[i].f != null && c.recs[i].f < c.maxF).length,
        measured: [...resMap(v).keys()].filter((k) => k.startsWith(pre + "|")).length, refG, refN };
    });
    // base: the version the speed-ups are taken against (PreservedForms only); pairBase: first side of the details
    return { vs, cases, stats, mtx, ratio, base: mtx ? null : base, pairBase: base, refName: mtx ? "the MeatAxe" : vShort(base),
      common: common.length, timed: cases.filter((c) => c.timed).length };
  }

  // ---- progression charts: x = versions in run order, y = speed-up against the baseline
  // dims: one or two of "family", "n", "q". One: a chart per value (solid: vs baseline, dashed: vs the
  // reference of the version's own run). Two: a chart per value of the first, one line per value of the
  // second (n and q are magnitudes, so their lines use one sequential hue, light = small).
  const DIM_ORDER = ["family", "n", "q"];
  function seqColors(k) {
    const stops = [2, 3, 4, 5, 6, 7].map((i) => css("--seq-" + i));
    if (k <= stops.length) return stops.slice(stops.length - k);
    const hex = (h) => [1, 3, 5].map((j) => parseInt(h.trim().slice(j, j + 2), 16));
    return Array.from({ length: k }, (_, i) => {
      const t = (i / (k - 1)) * (stops.length - 1), a = Math.floor(t), b = Math.min(a + 1, stops.length - 1), f = t - a;
      const A = hex(stops[a]), B = hex(stops[b]);
      return "#" + A.map((v, j) => Math.round(v + (B[j] - v) * f).toString(16).padStart(2, "0")).join("");
    });
  }
  function progressionSection(box, R, pre, suiteName, dimsSel, cv) {
    const pres = pre === "p";
    const dimDefs = { family: [pres ? "family" : "input case", (c) => c.fam], n: ["n", (c) => (c.isNamed ? null : c.pn)], q: ["q", (c) => (c.isNamed ? null : c.pq)] };
    const dims = DIM_ORDER.filter((d) => dimsSel.includes(d));
    const [main, sub] = dims;
    const [mainName, mainOf] = dimDefs[main], subDef = sub ? dimDefs[sub] : null;
    const famSort = (a, b) => { const L = pres ? FAMS : CASES; const ia = L.indexOf(a), ib = L.indexOf(b); return (ia < 0 ? 99 : ia) - (ib < 0 ? 99 : ib); };
    const sortVals = (d, vals) => (d === "family" ? vals.sort(famSort) : vals.sort(byNum));
    const bi = R.vs.indexOf(R.pairBase);
    // the line charts show the new-code versions only: master is the baseline (the 1× line), not a run
    // of the code being tracked; vi = their indices in R.vs, a point's x is its position in vi
    const vi = R.vs.map((_, i) => i).filter((i) => R.vs[i].role !== "master");
    const geo = (xs, i) => geomean(xs.filter((x) => x.timed).map((x) => R.ratio(x, i)).filter((y) => y != null));
    const allMain = sortVals(main, uniq(R.cases.map(mainOf).filter((c) => c != null)));
    // only values with comparable cases (all ticked versions finished with the same result)
    const mains = allMain.filter((c) => R.cases.some((x) => mainOf(x) === c && x.timed));
    const skipped = allMain.filter((c) => !mains.includes(c)).map((c) => {
      const xs = R.cases.filter((x) => mainOf(x) === c);
      const why = xs.some((x) => new Set(x.recs.filter((r) => !r.to).map((r) => r.f)).size > 1) ? "different results" : xs.some((x) => x.recs.some((r) => r.to)) ? "timeouts" : `under ${MIN_MS} ms`;
      return `${main === "family" ? c : mainName + " = " + c} (${why})`;
    });
    const subs = sub ? sortVals(sub, uniq(R.cases.filter((x) => x.timed).map(subDef[1]).filter((c) => c != null))) : [];
    const subColor = sub ? (sub === "family" ? Object.fromEntries(subs.map((s, i) => [s, css("--series-" + ((i % 8) + 1))])) : Object.fromEntries(seqColors(subs.length).map((c, i) => [subs[i], c]))) : null;

    const charts = mains.map((c) => {
      const xs = R.cases.filter((x) => mainOf(x) === c);
      const ts = xs.filter((x) => x.timed);
      const toCnt = (i) => xs.filter((x) => x.recs[i].to).length;
      let series;
      if (!sub) {
        const pts = vi.map((i, x) => {
          const sr = sameRun(R.vs[i], pre), rr = xs.map((c) => sr.get(c.k)).filter((y) => y != null);
          return { x, g: geo(xs, i), ref: geomean(rr), nRef: rr.length, to: toCnt(i) };
        });
        series = [
          { name: `vs ${vShort(R.base)}`, color: css("--series-1"),
            points: pts.map((q) => ({ x: q.x, y: q.g, timeout: q.to > 0 && q.g == null, note: q.to ? `${q.to} timeout(s) among this version's cases` : null })).filter((q) => q.y || q.timeout) },
          { name: `vs ${pres ? "master" : "MeatAxe"}, own run`, color: css("--series-1"), dash: true,
            points: pts.filter((q) => q.ref).map((q) => ({ x: q.x, y: q.ref, note: `own run: ${q.nRef} cases` })) },
        ];
      } else {
        series = subs.map((sv) => {
          const ys = xs.filter((x) => subDef[1](x) === sv);
          return { name: `${sub === "family" ? "" : subDef[0] + " = "}${sv}`, color: subColor[sv],
            points: vi.map((i, x) => ({ x, y: geo(ys, i) })).filter((p) => p.y) };
        }).filter((s) => s.points.length);
      }
      return { c, n: xs.length, nt: ts.length, series, timeouts: vi.some((i) => toCnt(i) > 0) };
    }).filter((ch) => ch.series.some((s) => s.points.length));   // e.g. named groups have no n or q
    const allY = charts.flatMap((ch) => ch.series.flatMap((s) => s.points.map((p) => p.y))).filter((y) => y && isFinite(y));
    const lo = Math.min(1, ...allY), hi = Math.max(1, ...allY);
    const e0 = Math.floor(Math.log2(lo)), e1 = Math.ceil(Math.log2(hi));
    const yMin = Math.pow(2, e0 === Math.log2(lo) ? e0 - 0.25 : e0), yMax = Math.pow(2, e1 === Math.log2(hi) ? e1 + 0.25 : e1);
    const step = e1 - e0 > 6 ? 2 : 1;   // a wide range: every second power of 2, always including 1×
    const yTicks = []; for (let e = e0; e <= e1; e++) if (e % step === 0) yTicks.push(Math.pow(2, e));

    box.appendChild(el("h3", { class: "section-sub", text: `${suiteName}: by ${dims.map((d) => dimDefs[d][0]).join(" and ")}` }));
    box.appendChild(el("p", { class: "lead", text: `Speed-up against the baseline ${vShort(R.base)}${pres ? "" : " (for master: its MeatAxe times)"}, versions in the order of the runs, all charts on the same scale. ${sub
      ? `One chart per ${mainName}, one line per ${subDef[0]}${sub === "family" ? "" : " (light: small, dark: large)"}.`
      : `Solid: against the baseline. Dashed: against ${pres ? "master" : "the MeatAxe"} timed in the version's own run (not affected by the machine's speed on the day; missing for --versions branch runs).`} Geometric means over the cases every ticked version finished with the same result. Only the new-code versions are drawn; the baseline is the 1× line. Hover for the numbers.` }));
    const lg = el("div");
    box.appendChild(lg);
    Charts.legend(lg, sub ? subs.map((sv) => ({ label: `${sub === "family" ? "" : subDef[0] + " = "}${sv}`, color: subColor[sv], shape: "line" }))
      : [{ label: `against the baseline ${vShort(R.base)}`, color: css("--series-1"), shape: "line" }, { label: `against ${pres ? "master" : "the MeatAxe"} of the version's own run`, color: css("--series-1"), shape: "dash" }]);
    if (skipped.length) box.appendChild(el("p", { class: "note", text: `Left out, no comparable case: ${skipped.join(", ")}.${skipped.some((x) => x.includes("different results")) && R.vs.some((v) => v.role === "master") ? " Master returns no forms for reducible groups; untick master to compare the new-code versions there." : ""}` }));
    const grid = el("div", { class: "grid cols-3" });
    box.appendChild(grid);
    const boxes = charts.map((ch) => {
      const holder = el("div", { class: "chart" });
      grid.appendChild(el("div", { class: "card" }, [
        el("h3", {}, [el("span", { text: main === "family" ? String(ch.c) : `${mainName} = ${ch.c}` }), ch.timeouts ? el("button", {
          type: "button", class: "badge badge-link", style: "margin-left:8px", text: "has timeouts →", title: "List these timeouts",
          onclick: () => {   // list the timeouts of this group (switches "Rank by" to this suite if needed)
            state.cmpSuite = pres ? "preserved" : "intertwiners";
            cv.toFilter = { pre, dim: main, value: ch.c, label: main === "family" ? String(ch.c) : `${mainName} = ${ch.c}` };
            renderCompare();
            const t = document.getElementById("cmp-timeouts");
            if (t) t.scrollIntoView({ behavior: "smooth", block: "start" });
          } }) : null]),
        el("p", { class: "note", text: `${ch.nt} comparable case${ch.nt === 1 ? "" : "s"}${ch.nt < ch.n ? ` of ${ch.n}` : ""}` }), holder]));
      return holder;
    });
    charts.forEach((ch, j) => Charts.lines(boxes[j], {
      ylog: true, height: 190, yMin, yMax, yTicks, yFormat: fmtRatio, tipFormat: fmtRatio, refY: 1, noLegend: true, emptyText: "No comparable case.",
      xValues: vi.map((_, x) => x), xFormat: (x) => (R.vs[vi[x]] ? R.vs[vi[x]].commit.slice(0, 7) : ""),
      tipTitle: (x) => (R.vs[vi[x]] ? vName(R.vs[vi[x]]) : ""), series: ch.series,
    }));
  }

  function renderCompare() {
    const box = $("cmp-body");
    Charts.clear(box);
    Charts.clear($("cmp-base"));
    if (VERS.length < 2) {
      box.appendChild(el("div", { class: "card prose" }, [
        el("p", { text: `${VERS.length === 1 ? "Only one run of one version of the code exists" : "Nothing has been benchmarked"} so far. Every ./run.py adds one entry per version it ran (a commit, or a working tree with uncommitted lib/ changes).` }),
        el("p", { text: "Typical use: commit, ./run.py --versions branch (master is reused), and repeat after every change. Older commits can be added with ./run.py --ref <commit>." }),
      ]));
      return;
    }
    if (!state.cv) {
      const hide = {};
      for (const v of VERS) if (v.deprecated) hide[v.id] = true;   // deprecated runs: listed, unticked
      state.cv = { base: null, detail: null, hide, dim: "family" };
    }
    const cv = state.cv;
    const byId = (id) => VERS.find((v) => v.id === id);
    const shown = VERS.filter((v) => !cv.hide[v.id]);
    const SUITES = [["p", "PreservedForms"], ["i", "MatrixIntertwiners"]];
    const has = (v, pre) => v.results.some((r) => r.k.startsWith(pre + "|"));
    // baseline: chosen, else the first ticked run of master (the MeatAxe based code), else the oldest
    // ticked version having the suite
    const baseFor = (pre) => {
      const pool = shown.filter((v) => has(v, pre));
      const b = byId(cv.base);
      return b && pool.includes(b) ? b : pool.find((v) => v.role === "master") || pool[0] || null;
    };
    const M = {};
    for (const [pre] of SUITES) {
      const vs = shown.filter((v) => has(v, pre)), b = baseFor(pre);
      M[pre] = vs.length && b ? rankModel(vs, pre, b) : null;
    }
    const pres = (state.cmpSuite || "preserved") === "preserved", pre = pres ? "p" : "i";
    for (const bt of $("cmp-suite").children) bt.classList.toggle("active", bt.dataset.v === (state.cmpSuite || "preserved"));
    const R = M[pre];
    const statOf = (pre2, v) => (M[pre2] ? M[pre2].stats.find((s) => s.v === v) : null);

    // baseline selector: all shown versions
    for (const v of shown) $("cmp-base").appendChild(el("option", { value: v.id, text: vName(v) }));
    const base = R ? R.pairBase : shown[0];
    const shownBase = (M.p && M.p.base) || base;   // the selector is the PreservedForms baseline
    if (shownBase) $("cmp-base").value = shownBase.id;

    // ---- ranking table
    box.appendChild(el("h2", { text: "Ranking" }));
    box.appendChild(el("p", { class: "lead", text: `Ranked by ${pres ? "PreservedForms" : "MatrixIntertwiners"} (switch with "Rank by"). Speed-up = baseline time / version time (baseline: the selector above, by default the first ticked run of master). For master, the MatrixIntertwiners columns are the MeatAxe (MTX.BasisModuleHomomorphisms) timed in that run, so the master baseline is the MeatAxe there. Geometric means over the cases every ticked version measured, finished and agreed on${R ? ` (${pres ? "PreservedForms" : "MatrixIntertwiners"}: ${R.timed} of ${R.common} common cases)` : ""}; untick a version that covers only a few cases to widen the common set.` }));
    box.appendChild(el("p", { class: "note", text: "Why the \"own run\" columns: the same code runs faster or slower on different days (other load, power settings; master itself differs by up to 2× between the two runs of 3 Dec). A full ./run.py also times master and the MeatAxe on the same inputs in the same session, so new code / master (or / MeatAxe) from one run is free of that drift. Runs made with --versions branch have neither, so these columns are empty for them." }));
    const rankStats = R ? [...R.stats].sort((a, b) => (b.g || 0) - (a.g || 0)) : [];
    const order = [...rankStats.map((s) => s.v), ...VERS.filter((v) => !rankStats.some((s) => s.v === v)).reverse()];
    const help = (th, h, txt) => { if (txt) { th.classList.add("has-help"); th.setAttribute("tabindex", "0"); Charts.attachTooltip(th, () => ({ title: h, note: [txt] })); } return th; };
    const t = el("table");
    const h1 = [["", 1, ""], ["", 1, ""], ["version", 1, ""], ["PreservedForms", 5, ""], ["MatrixIntertwiners (master: the MeatAxe)", 4, ""], ["run", 1, ""]];
    t.appendChild(el("thead", {}, [
      el("tr", {}, h1.map(([h, span]) => el("th", { colspan: String(span), class: span > 1 ? "group" : "", text: h }))),
      el("tr", {}, [["show", "Include this version in the ranking and the charts."], ["#", "Rank by the selected suite."], ["", "Name, commit, commit message. +dirty: uncommitted lib/ changes."],
        ["vs baseline", "Baseline time / version time, geometric mean over the common cases. A timeout counts with the time limit as its time (a bound)."],
        ["vs master, own run", "Against master timed in the same benchmark run as this version, on the cases where master returns the same forms. Not affected by the machine being faster or slower on another day. Empty for runs made with --versions branch (no master in them)."],
        ["timeouts", "Timeouts or errors among the common cases; in brackets, if different, among all cases of this run."], ["fewer", "Common cases where this version returns fewer forms than another ticked version. Master returns nothing for reducible groups."], ["wrong", "Failed correctness checks among the common cases."],
        ["vs baseline", "Baseline time / version time over the common cases. With master as baseline this is the MeatAxe time of master's run / MatrixIntertwiners time."],
        ["vs MeatAxe, own run", "Against the MeatAxe timed in the same benchmark run as this version, on the same inputs (as on the overview). Not affected by the machine being faster or slower on another day. Empty for runs made with --versions branch, which reuse older MeatAxe times."],
        ["timeouts", "Timeouts or errors among the common cases; in brackets, if different, among all cases of this run."], ["wrong", "Results that differ from the MeatAxe, among the common cases. (The intertwiner space is unique, so any difference between versions is an error and shows up here.)"],
        ["", "Benchmark run of this version."]].map(([h, txt], i) => help(el("th", { class: i >= 3 && i <= 11 ? "num" : "", text: h }), h, txt))),
    ]));
    const tb = el("tbody");
    order.forEach((v) => {
      const on = !cv.hide[v.id];
      const cb = el("input", { type: "checkbox" });
      cb.checked = on;
      cb.addEventListener("change", () => { cv.hide[v.id] = !cb.checked; renderCompare(); });
      const cells = (pre2) => {
        const s = on ? statOf(pre2, v) : null, m = M[pre2];
        const ncol = pre2 === "p" ? 5 : 4;
        if (!s) return Array.from({ length: ncol }, () => el("td", { class: "num", text: "–" }));
        const isBase = s.v === m.base;
        const first = [
          el("td", { class: "num" }, [isBase ? el("span", { class: "badge", title: v.role === "master" ? `speed-ups are taken against this run of master${pre2 === "i" ? " (its MeatAxe times)" : " (MeatAxe based)"}` : "", text: v.role === "master" ? (pre2 === "i" ? "baseline (MeatAxe)" : "baseline (MeatAxe code)") : "baseline" }) : s.g ? ratioBadge(s.g) : "–"]),
          el("td", { class: "num", title: s.refN ? `${s.refN} cases` : "", text: s.refG ? fmtRatio(s.refG) : "–" }),
        ];
        return [
          ...first,
          el("td", { class: "num", title: s.toAll !== s.to ? `${s.to} among the common cases, ${s.toAll} among all ${s.measured} cases this run measured (the others are inputs that not every ticked version has, e.g. ones the MeatAxe never reached; inputs not run because a smaller n already timed out count as timeouts)` : "" },
            [s.to ? statusBadge("warn", String(s.to)) : "0", s.toAll !== s.to ? el("span", { class: "meta", text: ` (${s.toAll} in all)` }) : ""]),
          pre2 === "p" ? el("td", { class: "num", text: String(s.fewer) }) : null,
          el("td", { class: "num" }, [s.bad ? statusBadge("bad", String(s.bad)) : "0"]),
        ];
      };
      const rank = on && R ? rankStats.findIndex((s) => s.v === v) : -1;
      tb.appendChild(el("tr", { class: on ? "" : "muted", style: on ? "" : "opacity:0.55" }, [
        el("td", {}, [cb]),
        el("td", { class: "num", text: rank >= 0 ? String(rank + 1) : "" }),
        el("td", { title: v.subject || "" }, [el("b", { text: v.name }), el("span", { class: "mono", text: ` ${v.commit.slice(0, 7)}${v.dirty ? "+dirty" : ""}` }),
          el("div", { class: "meta", text: (v.subject || "").length > 60 ? v.subject.slice(0, 59) + "…" : v.subject || "" })]),
        ...cells("p"), ...cells("i"),
        el("td", {}, [el("span", { class: "mono", text: runLabel(runOf(v)) }), v.deprecated ? el("span", { class: "badge", style: "margin-left:6px", title: v.deprecated, text: "deprecated" }) : null]),
      ]));
    });
    t.appendChild(tb);
    box.appendChild(el("div", { class: "table-wrap" }, [t]));
    if (!R || R.stats.length < 2) {
      box.appendChild(el("p", { class: "lead", text: `Tick at least two versions with ${pres ? "PreservedForms" : "MatrixIntertwiners"} results.` }));
      return;
    }
    if (!R.timed) box.appendChild(el("p", { class: "lead", text: "The ticked versions have no finished common cases; untick a version to widen the common set." }));

    // ---- at a glance: speed-up per version, and over time
    const grid = el("div", { class: "grid cols-2", style: "margin-top:14px" });
    box.appendChild(grid);
    const card = (title, note, parent) => { const ch = el("div", { class: "chart" }); (parent || grid).appendChild(el("div", { class: "card" }, [el("h3", { text: title }), note ? el("p", { class: "note", text: note }) : null, ch])); return ch; };
    // create both cards before drawing: .grid.cols-2 is auto-fit, so a lone card spans the full width
    const barBox = card(`${pres ? "PreservedForms" : "MatrixIntertwiners"}: speed-up against ${R.refName}`, `Best first. Geometric mean over ${R.timed} common cases; a version that ran out of time counts with the time limit (a bound), cases where both it and the baseline ran out are left out. `);
    const timeBox = card("Over time", `Speed-up of each version in the order of the runs against the baseline ${R.base ? vShort(R.base) : ""} (solid; for MatrixIntertwiners master's MeatAxe), and against master / the MeatAxe of the version's own run (dashed). The baseline is the 1× line.`);
    Charts.ratioBars(barBox, {
      items: rankStats.filter((s) => s.v !== R.base).map((s) => ({ label: vShort(s.v) + (s.reused ? " *" : ""), value: s.g, note: `${s.ratios.length} cases${s.reused ? "; MeatAxe reused from an earlier run" : ""}` })),
      goodLabel: R.mtx ? "faster than the MeatAxe →" : "faster than baseline →", badLabel: "← slower", colorGood: css("--div-b4"), colorBad: css("--div-r4"), left: 215,
    });
    // over time: one point per version in the order the runs happened, both suites
    const chrono = shown.filter((v) => v.role !== "master");   // master is the baseline (1×), not a point
    const series = SUITES.map(([p2, nm], j) => ({ name: nm, color: css(j ? "--series-2" : "--series-1"),
      points: chrono.map((v, i) => { const s = statOf(p2, v); return s && s.g ? { x: i, y: s.g, hollow: !!s.reused } : null; }).filter(Boolean) }));
    series[0].name = "PreservedForms vs baseline"; series[1].name = "MatrixIntertwiners vs baseline";
    const refSeries = SUITES.map(([p2], j) => ({ name: p2 === "p" ? "PreservedForms vs master, own run" : "MatrixIntertwiners vs MeatAxe, own run", color: css(j ? "--series-2" : "--series-1"), dash: true,
      points: chrono.map((v, i) => { const s = statOf(p2, v); return s && s.refG ? { x: i, y: s.refG } : null; }).filter(Boolean) }));
    Charts.lines(timeBox, {
      ylog: true, xTitle: "version (oldest run first)", yTitle: "speed-up", series: [...series, ...refSeries], xValues: chrono.map((_, i) => i),
      xFormat: (i) => (chrono[i] ? chrono[i].commit.slice(0, 7) : ""), tipTitle: (i) => (chrono[i] ? vName(chrono[i]) : ""),
      tipFormat: fmtRatio, yFormat: fmtRatio, refY: 1, refLabel: "1×",
    });

    // ---- progression of both suites, by the dimensions picked at the top ("Progression by")
    // the choice sits right above the charts and only affects them: one or two of family / n / q,
    // a third click replaces the older choice
    if (!cv.dims || !cv.dims.length) cv.dims = ["family"];
    const pickDim = (d) => {
      const cur = cv.dims.filter((x) => x !== d);
      if (cur.length === cv.dims.length) { cur.push(d); while (cur.length > 2) cur.shift(); }
      cv.dims = cur.length ? cur : [d];
      renderCompare();
    };
    box.appendChild(el("h2", { text: "Progression" }));
    box.appendChild(el("div", { class: "filters" }, [el("label", { title: "Pick one, or two for a chart per value of the first with one line per value of the second" }, ["Charts by ",
      el("span", { class: "seg" }, DIM_ORDER.map((d) => el("button", { type: "button", class: cv.dims.includes(d) ? "active" : "", text: d, onclick: () => pickDim(d) }))),
      el("span", { class: "note", style: "margin-left:8px", text: "one or two" })])]));
    for (const [p2, nm] of SUITES) if (M[p2] && M[p2].stats.length >= 2) progressionSection(box, M[p2], p2, nm, cv.dims, cv);

    // ---- where the time goes, per version (absolute, so a shrinking step shows)
    box.appendChild(el("h2", { text: "Where the time goes" }));
    const keys = pres ? uniq([...BRANCH_PH, ...MASTER_PH]) : uniq([...INT_PH, "m_irr", "m_hom", "mtx_total"]);
    const tg = el("div", { class: "grid cols-2" });
    box.appendChild(tg);
    // per case: the time of each step (ms); the totals chart sums them, the share chart averages the
    // per-case shares (each case counts once, like the speed-ups)
    const casePh = (r) => {
      const o = {};
      for (const k of keys) o[k] = 0;
      if (r.mtx && !r.ph) { o.mtx_total = r.t; return o; }   // runs before the MeatAxe steps were kept
      const ph = phUs(r.ph), all = r.rt / 1e3;
      if (r.mtx) {   // master's MatrixIntertwiners side is the MeatAxe: irreducibility tests and the rest (as in mtxPhaseMs)
        o.m_irr = PH.m_irr.f(ph) / 1e6; o.m_hom = Math.max(0, all - o.m_irr);
      } else {
        for (const k of keys) if (k !== "other") o[k] = PH[k].f(ph) / 1e6;
        o.other = Math.max(0, all - sum(keys.filter((k) => k !== "other").map((k) => o[k])));
      }
      return o;
    };
    const phCats = R.vs.map((v, i) => {
      const phs = R.cases.filter((c) => c.allFin && (c.recs[i].ph || c.recs[i].mtx)).map((c) => casePh(c.recs[i]));
      const o = {};
      for (const k of keys) o[k] = sum(phs.map((ph) => ph[k]));
      const sh = shareStats(phs, keys);
      return { key: v.id, label: vShort(v), ph: o, all: sum(keys.map((k) => o[k])), sh, note: () => (sh ? sumNote(visStats(sh)) : "") };
    });
    const totBox = card("Total time per step", `Summed over the ${R.cases.filter((c) => c.allFin).length} common cases all versions finished, in the order of the runs, so the largest cases dominate. Hover a bar for the numbers.`, tg);
    const shareBox = card("Share per step", "Mean of the per-case shares (each case counts once, like the speed-ups); after the bar: the median case's time.", tg);
    Charts.stack(totBox, {
      categories: phCats, segments: segs(keys), value: (c, s) => c.ph[s.key] || 0, timeLabel: "summed time", format: fmtMs, left: 215 });
    Charts.stack(shareBox, {
      categories: phCats.filter((c) => c.sh), segments: segs(keys), value: (c, s) => (Charts.isHidden(s.key) ? c.sh[s.key] || 0 : visStats(c.sh)[s.key] || 0), percent: true, hideValue: true, shareLabel: "mean share", left: 215,
      rowNote: (c) => `median ${fmtMs(visStats(c.sh)._med)}`, rowNoteW: 110 });

    // ---- timeouts: counted for the code that ran out of time
    const fb = el("div", { class: "grid cols-2", style: "margin-top:14px" });
    box.appendChild(fb);
    const openCase = (c) => () => (c.isNamed ? explore("preserved", "named:" + c.pn) : explore(pres ? "preserved" : "intertwiners", c.fam, c.pn, c.pq));
    const DIMF = { family: (c) => c.fam, n: (c) => (c.isNamed ? null : c.pn), q: (c) => (c.isNamed ? null : c.pq) };
    const tf = cv.toFilter && cv.toFilter.pre === pre ? cv.toFilter : null;
    const tos = R.cases.filter((c) => c.recs.some((r) => r.to) && (!tf || DIMF[tf.dim](c) === tf.value));
    const codeName = (v) => (v.role === "master" && !pres ? `${vShort(v)} (MeatAxe)` : vShort(v));
    const toCard = findingCard(fb, { title: `${pres ? "PreservedForms" : "MatrixIntertwiners"} timeouts${tf ? ": " + tf.label : ""}`, count: tos.length, max: tf ? 100 : 12,
      why: `Common cases${tf ? " of " + tf.label : ""} where the code of a ticked version ran out of time or crashed. A timeout counts for the code that was running: a case that stopped inside the MeatAxe counts for master (the MeatAxe), not for the new code.`,
      items: tos.map((c) => {
        const out = R.vs.filter((v, i) => c.recs[i].to), fine = R.vs.map((v, i) => [v, c.recs[i]]).filter(([, r]) => !r.to && r.t);
        return { title: c.label, meta: `timed out: ${out.map(codeName).join(", ")}${fine.length ? " · finished: " + fine.map(([v, r]) => `${codeName(v)} ${fmtMs(r.t)}`).join(", ") : ""}`,
          value: `${out.length} of ${R.vs.length}`, onClick: openCase(c) };
      }),
      emptyText: "No ticked version timed out on a common case.", emptyGood: true });
    toCard.id = "cmp-timeouts";
    if (tf) toCard.appendChild(el("button", { type: "button", class: "theme-toggle", style: "margin-top:8px", text: "Show all timeouts", onclick: () => { cv.toFilter = null; renderCompare(); } }));

    // ---- results that differ between versions: rarely interesting, folded away at the bottom
    const diffs = R.cases.filter((c) => new Set(c.recs.filter((r) => !r.to).map((r) => r.f)).size > 1 || c.recs.some((r) => r.bad));
    const fold = el("details", { class: "fold", style: "margin-top:18px" }, [el("summary", { text: `Results that differ between versions (${diffs.length})` })]);
    box.appendChild(fold);
    const fd = el("div", { class: "grid cols-2" });
    fold.appendChild(fd);
    findingCard(fd, { title: "Results that differ between versions", count: diffs.length,
      why: pres ? "Common cases where the ticked versions return different numbers of forms, or a form failed the check. Between master and the new code this is expected for reducible groups (master finds nothing); between versions of the new code it is a bug or a randomised result." : "Common cases where the intertwiner dimension differs between the ticked versions, or the check against the MeatAxe failed.",
      items: diffs.map((c) => ({ title: c.label, meta: R.vs.map((v, i) => `${vShort(v)}: ${c.recs[i].to ? "timeout" : c.recs[i].f}${c.recs[i].bad ? " (CHECK FAILED)" : ""}`).join(" · "), value: "", onClick: openCase(c) })),
      emptyText: "All ticked versions return the same results.", emptyGood: true, max: 50 });

  }

  const renderers = { overview: renderOverview, pres: renderPresOverview, int: renderIntOverview, explore: renderExplorer, cases: renderCases, table: renderTable, compare: renderCompare, method: renderMethod };
  // re-rendering clears the tab first; the page gets shorter for a moment and the browser would clamp the
  // scroll position, so every render restores it (go() scrolls to the top afterwards on a tab switch)
  const keepScroll = (fn) => function () {
    const y = window.scrollY || 0;
    const r = fn.apply(this, arguments);
    if (window.scrollY !== y) window.scrollTo(0, y);
    return r;
  };
  renderCompare = keepScroll(renderCompare); renderPresOverview = keepScroll(renderPresOverview); renderIntOverview = keepScroll(renderIntOverview);
  renderExplorer = keepScroll(renderExplorer); renderTable = keepScroll(renderTable); renderOverview = keepScroll(renderOverview);
  for (const k in renderers) renderers[k] = keepScroll(renderers[k]);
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
