// Small dependency-free SVG chart helpers for the benchmark dashboard.
// All labels are inserted with textContent (data is treated as untrusted).
"use strict";

const Charts = (() => {
  const NS = "http://www.w3.org/2000/svg";

  function svgEl(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs || {}) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function text(parent, x, y, str, attrs) {
    const t = svgEl("text", Object.assign({ x, y }, attrs || {}), parent);
    t.textContent = str;
    return t;
  }
  function clear(el) { while (el.firstChild) el.removeChild(el.firstChild); }
  function cssVar(name) {
    return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  }

  // ---------------------------------------------------------------- tooltip
  const tooltip = {
    el: null,
    ensure() {
      if (!this.el) {
        this.el = document.createElement("div");
        this.el.id = "tooltip";
        document.body.appendChild(this.el);
      }
      return this.el;
    },
    // spec: {title, rows: [{label, value, color}], note}
    show(evt, spec) {
      const el = this.ensure();
      clear(el);
      if (spec.title) {
        const d = document.createElement("div");
        d.className = "tt-title";
        d.textContent = spec.title;
        el.appendChild(d);
      }
      for (const r of spec.rows || []) {
        const row = document.createElement("div");
        row.className = "tt-row";
        const k = document.createElement("span");
        k.className = "k";
        if (r.color) {
          const key = document.createElement("i");
          key.className = "tt-key";
          key.style.background = r.color;
          k.appendChild(key);
        }
        k.appendChild(document.createTextNode(r.label));
        const v = document.createElement("span");
        v.className = "v";
        v.textContent = r.value;
        row.appendChild(k);
        row.appendChild(v);
        el.appendChild(row);
      }
      for (const n of [].concat(spec.note || [])) {
        const d = document.createElement("div");
        d.className = "tt-note";
        d.textContent = n;
        el.appendChild(d);
      }
      el.classList.add("show");
      this.move(evt);
    },
    move(evt) {
      const el = this.ensure();
      const pad = 14;
      let x = evt.clientX + pad, y = evt.clientY + pad;
      const w = el.offsetWidth, h = el.offsetHeight;
      if (x + w > window.innerWidth - 8) x = evt.clientX - w - pad;
      if (y + h > window.innerHeight - 8) y = evt.clientY - h - pad;
      el.style.left = Math.max(4, x) + "px";
      el.style.top = Math.max(4, y) + "px";
    },
    hide() { if (this.el) this.el.classList.remove("show"); },
  };

  function attachTooltip(node, specFn) {
    node.addEventListener("pointermove", (e) => tooltip.show(e, specFn()));
    node.addEventListener("pointerleave", () => tooltip.hide());
    node.addEventListener("focus", () => {
      const r = node.getBoundingClientRect();
      tooltip.show({ clientX: r.right, clientY: r.top }, specFn());
    });
    node.addEventListener("blur", () => tooltip.hide());
  }

  // ---------------------------------------------------------------- legend
  function legend(el, items) {
    const lg = document.createElement("div");
    lg.className = "legend";
    for (const it of items) {
      const s = document.createElement("span");
      s.className = "key";
      const i = document.createElement("i");
      i.className = it.shape || "swatch";
      if (it.shape === "dash") i.style.borderColor = it.color;
      else i.style.background = it.color;
      s.appendChild(i);
      s.appendChild(document.createTextNode(it.label));
      if (it.help) {
        // explanation on hover / keyboard focus
        s.classList.add("has-help");
        s.setAttribute("tabindex", "0");
        s.setAttribute("aria-description", it.help);
        attachTooltip(s, () => ({ title: it.label, note: [it.help] }));
      }
      if (it.onToggle) {
        // click (or Enter) hides / shows this series
        s.classList.add("toggle");
        if (it.off) s.classList.add("off");
        s.setAttribute("role", "button");
        s.setAttribute("tabindex", "0");
        s.setAttribute("aria-pressed", it.off ? "false" : "true");
        s.addEventListener("click", it.onToggle);
        s.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); it.onToggle(); } });
      }
      lg.appendChild(s);
    }
    el.appendChild(lg);
    return lg;
  }

  // Steps hidden by clicking the legend of a stacked bar chart. Shared by all stacked bar charts (hiding
  // "scalars" hides it in every chart, so two charts stay comparable); percent bars are then the shares
  // among the steps still shown.
  const HIDDEN = new Set();
  const LIVE = new Map();   // chart element -> its spec, to redraw after a toggle
  function toggleHidden(key) {
    if (HIDDEN.has(key)) HIDDEN.delete(key); else HIDDEN.add(key);
    tooltip.hide();
    for (const [node, spec] of [...LIVE]) {
      if (!node.isConnected) { LIVE.delete(node); continue; }
      stack(node, spec);
    }
  }

  // ---------------------------------------------------------------- scales
  function linScale(d0, d1, r0, r1) {
    const f = (v) => r0 + ((v - d0) / (d1 - d0 || 1)) * (r1 - r0);
    f.domain = [d0, d1];
    return f;
  }
  function logScale(d0, d1, r0, r1) {
    const l0 = Math.log10(d0), l1 = Math.log10(d1);
    const f = (v) => r0 + ((Math.log10(v) - l0) / (l1 - l0 || 1)) * (r1 - r0);
    f.domain = [d0, d1];
    return f;
  }
  function logTicks(lo, hi) {
    const ticks = [];
    const e0 = Math.floor(Math.log10(lo)), e1 = Math.ceil(Math.log10(hi));
    const span = e1 - e0;
    const mult = span <= 1 ? [1, 2, 5] : span <= 3 ? [1, 3] : [1];
    for (let e = e0; e <= e1; e++) {
      for (const m of mult) {
        const v = m * Math.pow(10, e);
        if (v >= lo * 0.999 && v <= hi * 1.001) ticks.push(v);
      }
    }
    return ticks;
  }
  function niceLinTicks(lo, hi, count) {
    const span = hi - lo || 1;
    const step0 = span / (count || 5);
    const mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= step0);
    const ticks = [];
    for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) ticks.push(+v.toFixed(10));
    return ticks;
  }
  function fmtNum(v) {
    if (v >= 1e6) return (v / 1e6).toFixed(v % 1e6 ? 1 : 0) + "M";
    if (v >= 1e4) return (v / 1e3).toFixed(0) + "K";
    if (v >= 1000) return v.toLocaleString("en-US");
    if (v >= 1) return String(+v.toFixed(2));
    return String(+v.toPrecision(2));
  }

  // ---------------------------------------------------------------- heatmap
  // spec: {rows:[{key,label}], cols:[{key,label}], cell(row, col) -> null |
  //   {fill, text, textColor, tooltip: {...}, onClick, hatch, selected, outline}}
  //   xTitle, yTitle, cellH}
  function heatmap(el, spec) {
    clear(el);
    const W = Math.max(320, el.clientWidth || 600);
    const left = spec.left || 70, top = 8, bottom = 40;
    const cellH = spec.cellH || 30;
    const H = top + spec.rows.length * cellH + bottom;
    const cw = Math.min(spec.maxCellW || 92, (W - left - 8) / Math.max(1, spec.cols.length));
    const svg = svgEl("svg", { width: W, height: H, role: "img", "aria-label": spec.ariaLabel || "heatmap" }, el);
    const defs = svgEl("defs", {}, svg);
    const patId = "hatch-" + (heatmap.counter = (heatmap.counter || 0) + 1);
    const pat = svgEl("pattern", { id: patId,
      patternUnits: "userSpaceOnUse", width: 6, height: 6, patternTransform: "rotate(45)" }, defs);
    svgEl("rect", { width: 6, height: 6, fill: cssVar("--surface-2") }, pat);
    svgEl("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: cssVar("--hatch"), "stroke-width": 2 }, pat);
    const hatchUrl = "url(#" + patId + ")";

    spec.rows.forEach((r, i) => {
      text(svg, left - 10, top + i * cellH + cellH / 2 + 4, r.label, { "text-anchor": "end" });
    });
    spec.cols.forEach((c, j) => {
      text(svg, left + j * cw + cw / 2, top + spec.rows.length * cellH + 16, c.label, { "text-anchor": "middle" });
    });
    if (spec.xTitle) text(svg, left + (spec.cols.length * cw) / 2, H - 4, spec.xTitle, { "text-anchor": "middle" });
    if (spec.yTitle) {
      const t = text(svg, 12, top + (spec.rows.length * cellH) / 2, spec.yTitle, { "text-anchor": "middle" });
      t.setAttribute("transform", `rotate(-90 12 ${top + (spec.rows.length * cellH) / 2})`);
    }
    spec.rows.forEach((r, i) => {
      spec.cols.forEach((c, j) => {
        const v = spec.cell(r, c);
        const x = left + j * cw, y = top + i * cellH;
        if (!v) {
          svgEl("rect", { x: x + 1, y: y + 1, width: cw - 2, height: cellH - 2, rx: 4,
            fill: "none", stroke: cssVar("--grid"), "stroke-dasharray": "0" }, svg);
          return;
        }
        const g = svgEl("g", { class: "cell" + (v.selected ? " selected-cell" : ""), tabindex: 0 }, svg);
        svgEl("rect", { class: "bg", x: x + 1, y: y + 1, width: cw - 2, height: cellH - 2, rx: 4,
          fill: v.hatch ? hatchUrl : v.fill }, g);
        if (v.outline) {
          svgEl("rect", { x: x + 3.5, y: y + 3.5, width: cw - 7, height: cellH - 7, rx: 3, fill: "none",
            stroke: v.outlineColor || cssVar("--text-primary"), "stroke-width": 1.5, "stroke-dasharray": "3 2" }, g);
        }
        if (v.text && cw > 26) {
          text(g, x + cw / 2, y + cellH / 2 + 4, v.text, { "text-anchor": "middle", style: `fill:${v.textColor || cssVar("--text-primary")}` });
        }
        if (v.tooltip) attachTooltip(g, () => v.tooltip);
        if (v.onClick) {
          g.addEventListener("click", v.onClick);
          g.addEventListener("keydown", (e) => { if (e.key === "Enter") v.onClick(); });
        }
      });
    });
    return svg;
  }

  // ---------------------------------------------------------------- lines
  // spec: {series:[{name,color,dash,points:[{x,y,note}]}], xlog, ylog, xTitle, yTitle,
  //        xFormat, yFormat, height, xValues (optional explicit tick list), band}
  function lines(el, spec) {
    clear(el);
    const series = spec.series.filter((s) => s.points.length);
    if (!series.length) {
      const d = document.createElement("div");
      d.className = "empty";
      d.textContent = spec.emptyText || "No data for this selection.";
      el.appendChild(d);
      return;
    }
    if ((series.length > 1 || spec.forceLegend) && !spec.noLegend) {
      legend(el, series.map((s) => ({ label: s.name, color: s.color, shape: s.dash ? "dash" : "line" })));
    }
    const holder = document.createElement("div");
    el.appendChild(holder);
    const W = Math.max(320, el.clientWidth || 600), H = spec.height || 260;
    const m = { l: 58, r: 16, t: 10, b: 42 };
    const all = series.flatMap((s) => s.points);
    let xs = all.map((p) => p.x), ys = all.map((p) => p.y).filter((v) => v != null && isFinite(v) && (!spec.ylog || v > 0));
    if (!ys.length) {
      const d = document.createElement("div");
      d.className = "empty";
      d.textContent = spec.emptyText || "No finished runs for this selection.";
      el.appendChild(d);
      return;
    }
    let x0 = Math.min(...xs), x1 = Math.max(...xs);
    let y0 = Math.min(...ys), y1 = Math.max(...ys);
    if (spec.ylog) { y0 = Math.max(y0, 1e-3); y0 = Math.pow(10, Math.floor(Math.log10(y0) * 2) / 2); y1 = Math.pow(10, Math.ceil(Math.log10(y1) * 2) / 2); }
    else { y0 = Math.min(0, y0); y1 = y1 * 1.08 || 1; }
    if (spec.yMin != null) y0 = spec.yMin;
    if (spec.yMax != null) y1 = spec.yMax;   // e.g. a shared range for small multiples
    if (x0 === x1) { x0 = spec.xlog ? x0 / 2 : x0 - 1; x1 = spec.xlog ? x1 * 2 : x1 + 1; }
    const sx = (spec.xlog ? logScale : linScale)(x0, x1, m.l, W - m.r);
    const sy = (spec.ylog ? logScale : linScale)(y0, y1, H - m.b, m.t);
    const svg = svgEl("svg", { width: W, height: H, role: "img", "aria-label": spec.ariaLabel || "line chart" }, holder);

    const yt = spec.yTicks ? spec.yTicks.filter((v) => v >= y0 * 0.999 && v <= y1 * 1.001) : spec.ylog ? logTicks(y0, y1) : niceLinTicks(y0, y1, 5);
    const yf = spec.yFormat || fmtNum;
    for (const v of yt) {
      svgEl("line", { class: "gridline", x1: m.l, x2: W - m.r, y1: sy(v), y2: sy(v) }, svg);
      text(svg, m.l - 8, sy(v) + 4, yf(v), { "text-anchor": "end" });
    }
    const xv = spec.xValues || [...new Set(xs)].sort((a, b) => a - b);
    const xf = spec.xFormat || fmtNum;
    let lastX = -1e9;
    for (const v of xv) {
      const px = sx(v);
      if (px - lastX < 26) continue;
      lastX = px;
      text(svg, px, H - m.b + 16, xf(v), { "text-anchor": "middle" });
    }
    svgEl("line", { class: "axisline", x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b }, svg);
    if (spec.xTitle) text(svg, (m.l + W - m.r) / 2, H - 6, spec.xTitle, { "text-anchor": "middle" });
    if (spec.yTitle) {
      const t = text(svg, 12, (m.t + H - m.b) / 2, spec.yTitle, { "text-anchor": "middle" });
      t.setAttribute("transform", `rotate(-90 12 ${(m.t + H - m.b) / 2})`);
    }
    if (spec.markX != null && spec.markX >= Math.min(x0, x1) && spec.markX <= Math.max(x0, x1)) {
      svgEl("line", { x1: sx(spec.markX), x2: sx(spec.markX), y1: m.t, y2: H - m.b, stroke: cssVar("--text-secondary"), "stroke-width": 1, "stroke-dasharray": "3 3" }, svg);
      text(svg, sx(spec.markX) + 4, m.t + 10, "this run", { class: "title-ink" });
    }
    if (spec.refY != null && spec.refY >= y0 && spec.refY <= y1) {
      svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(spec.refY), y2: sy(spec.refY), stroke: cssVar("--axis"), "stroke-width": 1.5 }, svg);
      if (spec.refLabel) text(svg, W - m.r, sy(spec.refY) - 5, spec.refLabel, { "text-anchor": "end" });
    }
    const surface = cssVar("--surface-1");
    for (const s of series) {
      const pts = s.points.filter((p) => p.y != null && isFinite(p.y)).sort((a, b) => a.x - b.x);
      const d = pts.map((p, i) => (i ? "L" : "M") + sx(p.x).toFixed(1) + "," + sy(p.y).toFixed(1)).join("");
      svgEl("path", { d, fill: "none", stroke: s.color, "stroke-width": 2, "stroke-linejoin": "round",
        "stroke-linecap": "round", "stroke-dasharray": s.dash ? "5 4" : "none" }, svg);
      for (const p of pts) {
        svgEl("circle", { cx: sx(p.x), cy: sy(p.y), r: 4, fill: p.hollow ? surface : s.color,
          stroke: p.hollow ? s.color : surface, "stroke-width": 2 }, svg);
      }
      // timeouts: open marker at the top
      for (const p of s.points.filter((p) => p.timeout)) {
        svgEl("path", { d: `M${sx(p.x) - 5},${m.t + 2}L${sx(p.x) + 5},${m.t + 2}L${sx(p.x)},${m.t + 10}Z`,
          fill: "none", stroke: s.color, "stroke-width": 2 }, svg);
      }
      if (spec.endLabels && pts.length && series.length <= 4) {
        const last = pts[pts.length - 1];
        text(svg, sx(last.x) - 6, sy(last.y) - 9, s.name, { "text-anchor": "end", class: "title-ink" });
      }
    }
    // crosshair + tooltip
    const cross = svgEl("line", { x1: 0, x2: 0, y1: m.t, y2: H - m.b, stroke: cssVar("--axis"), "stroke-width": 1, visibility: "hidden" }, svg);
    const hit = svgEl("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "transparent" }, svg);
    const xsSorted = [...new Set(xs)].sort((a, b) => a - b);
    hit.addEventListener("pointermove", (e) => {
      const r = svg.getBoundingClientRect();
      const px = e.clientX - r.left;
      let best = xsSorted[0], bd = 1e9;
      for (const v of xsSorted) { const d = Math.abs(sx(v) - px); if (d < bd) { bd = d; best = v; } }
      cross.setAttribute("x1", sx(best)); cross.setAttribute("x2", sx(best));
      cross.setAttribute("visibility", "visible");
      const rows = [], notes = [];
      for (const s of series) {
        const p = s.points.find((q) => q.x === best);
        if (!p) continue;
        rows.push({ label: s.name, value: p.timeout ? "timeout" : (spec.tipFormat || yf)(p.y), color: s.color });
        if (p.note) notes.push(p.note);
      }
      tooltip.show(e, { title: spec.tipTitle ? spec.tipTitle(best) : (spec.xTitle ? spec.xTitle + " = " : "") + xf(best), rows, note: notes });
    });
    hit.addEventListener("pointerleave", () => { cross.setAttribute("visibility", "hidden"); tooltip.hide(); });
    hit.addEventListener("click", (e) => {
      if (!spec.onClickX) return;
      const r = svg.getBoundingClientRect();
      const px = e.clientX - r.left;
      let best = xsSorted[0], bd = 1e9;
      for (const v of xsSorted) { const d = Math.abs(sx(v) - px); if (d < bd) { bd = d; best = v; } }
      spec.onClickX(best);
    });
  }

  // ---------------------------------------------------------------- stacked bars (horizontal)
  // spec: {categories:[{key,label,total?,onClick?}], segments:[{key,label,color}], value(cat, seg),
  //        percent, format, barH}
  function stack(el, spec) {
    clear(el);
    if (!spec.categories.length) {
      const d = document.createElement("div");
      d.className = "empty";
      d.textContent = "No data for this selection.";
      el.appendChild(d);
      return;
    }
    LIVE.set(el, spec);
    const present = spec.segments.filter((s) => spec.categories.some((c) => (spec.value(c, s) || 0) > 0));
    legend(el, present.map((s) => ({ label: s.label, color: s.color, help: s.help ? s.help + " Click to hide or show it." : "Click to hide or show it.",
      off: HIDDEN.has(s.key), onToggle: () => toggleHidden(s.key) })));
    const used = present.filter((s) => !HIDDEN.has(s.key));
    if (used.length < present.length) {
      const d = document.createElement("div");
      d.className = "note hidden-note";
      d.textContent = `Hidden: ${present.filter((s) => HIDDEN.has(s.key)).map((s) => s.label).join(", ")}${spec.percent ? " (the shares are among those shown)" : ""}; the times count only what is shown. Click the legend to show again.`;
      el.appendChild(d);
    }
    const holder = document.createElement("div");
    el.appendChild(holder);
    const W = Math.max(320, el.clientWidth || 600);
    const barH = Math.min(24, spec.barH || 20), gap = 10;
    // percent charts may put a short text after each bar (spec.rowNote(cat), e.g. the time behind 100%)
    const left = spec.left || 110, right = spec.percent ? (spec.rowNote ? (spec.rowNoteW || 96) : 16) : 78, top = 4;
    const H = top + spec.categories.length * (barH + gap) + 26;
    const svg = svgEl("svg", { width: W, height: H, role: "img", "aria-label": spec.ariaLabel || "stacked bars" }, holder);
    const totals = spec.categories.map((c) => used.reduce((a, s) => a + (spec.value(c, s) || 0), 0));
    const maxT = spec.percent ? 1 : Math.max(...totals, 1e-9);
    const sx = linScale(0, maxT, left, W - right);
    const ticks = spec.percent ? [0, 0.25, 0.5, 0.75, 1] : niceLinTicks(0, maxT, 4);
    for (const v of ticks) {
      if (v > maxT * 1.0001) continue;
      svgEl("line", { class: "gridline", x1: sx(v), x2: sx(v), y1: top, y2: H - 22 }, svg);
      text(svg, sx(v), H - 6, spec.percent ? Math.round(v * 100) + "%" : (spec.format || fmtNum)(v), { "text-anchor": "middle" });
    }
    const surface = cssVar("--surface-1");
    spec.categories.forEach((c, i) => {
      const y = top + i * (barH + gap);
      const lbl = text(svg, left - 10, y + barH / 2 + 4, c.label, { "text-anchor": "end" });
      if (c.onClick) { lbl.style.cursor = "pointer"; lbl.addEventListener("click", c.onClick); }
      const tot = totals[i];
      let acc = 0;
      const segs = used.map((s) => ({ s, v: spec.value(c, s) || 0 })).filter((o) => o.v > 0);
      segs.forEach((o, k) => {
        const frac = spec.percent ? o.v / (tot || 1) : o.v;
        const x = sx(acc), w = Math.max(0, sx(acc + frac) - sx(acc));
        acc += frac;
        const isLast = k === segs.length - 1;
        const g = svgEl("g", { class: "mark", tabindex: 0 }, svg);
        // 4px rounded data-end only on the last segment; 2px surface gap between segments
        const wd = Math.max(0, w - (isLast ? 0 : 2));
        if (isLast && wd > 4) {
          svgEl("path", { d: `M${x},${y}h${wd - 4}a4,4 0 0 1 4,4v${barH - 8}a4,4 0 0 1 -4,4h${-(wd - 4)}Z`, fill: o.s.color }, g);
        } else {
          svgEl("rect", { x, y, width: wd, height: barH, fill: o.s.color }, g);
        }
        attachTooltip(g, () => ({
          title: c.label + " · " + o.s.label,
          // percent charts: the value is a share; spec.timeOf gives the time behind it (if known)
          rows: [
            spec.percent && spec.hideValue ? null : spec.percent ? (spec.timeOf ? (isFinite(spec.timeOf(c, o.s)) ? { label: spec.timeLabel || "time", value: (spec.format || fmtNum)(spec.timeOf(c, o.s)), color: o.s.color } : null)
              : { label: spec.valueLabel || "value", value: (spec.format || fmtNum)(o.v), color: o.s.color })
              : { label: spec.timeLabel || "time", value: (spec.format || fmtNum)(o.v), color: o.s.color },
            { label: spec.shareLabel || "share", value: (100 * o.v / (tot || 1)).toFixed(1) + "%", color: spec.percent ? o.s.color : undefined },
          ].filter(Boolean),
          note: [].concat(spec.segNote ? spec.segNote(c, o.s) || [] : [], (typeof c.note === "function" ? c.note() : c.note) || [], o.s.help ? [o.s.help] : []),
        }));
        if (c.onClick) g.addEventListener("click", c.onClick);
      });
      if (!spec.percent) text(svg, sx(tot) + 6, y + barH / 2 + 4, (spec.format || fmtNum)(tot), { class: "title-ink" });
      else if (spec.rowNote) text(svg, sx(1) + 6, y + barH / 2 + 4, spec.rowNote(c) || "", { class: "title-ink" });
    });
    void surface;
  }

  // ---------------------------------------------------------------- diverging ratio bars
  // spec: {items:[{label, value (ratio > 0), note, onClick}], goodLabel, badLabel, colorGood, colorBad}
  function ratioBars(el, spec) {
    clear(el);
    const items = spec.items.filter((i) => i.value && isFinite(i.value));
    if (!items.length) {
      const d = document.createElement("div");
      d.className = "empty"; d.textContent = "No data."; el.appendChild(d); return;
    }
    const W = Math.max(320, el.clientWidth || 600);
    const barH = 18, gap = 9, left = spec.left || 92, right = 54, top = 22;
    const H = top + items.length * (barH + gap) + 24;
    const svg = svgEl("svg", { width: W, height: H, role: "img", "aria-label": spec.ariaLabel || "ratio bars" }, el);
    const lv = items.map((i) => Math.log2(i.value));
    const ext = Math.max(1, Math.ceil(Math.max(...lv.map(Math.abs))));
    const sx = linScale(-ext, ext, left, W - right);
    for (let e = -ext; e <= ext; e++) {
      svgEl("line", { class: e === 0 ? "axisline" : "gridline", x1: sx(e), x2: sx(e), y1: top - 4, y2: H - 22 }, svg);
      const v = Math.pow(2, e);
      text(svg, sx(e), H - 6, (v >= 1 ? v : "1/" + 1 / v) + "×", { "text-anchor": "middle" });
    }
    text(svg, sx(ext * 0.5), 12, spec.goodLabel || "faster →", { "text-anchor": "middle" });
    text(svg, sx(-ext * 0.5), 12, spec.badLabel || "← slower", { "text-anchor": "middle" });
    items.forEach((it, i) => {
      const y = top + i * (barH + gap);
      const v = Math.log2(it.value);
      text(svg, left - 10, y + barH / 2 + 4, it.label, { "text-anchor": "end" });
      const x0 = sx(0), x1 = sx(Math.max(-ext, Math.min(ext, v)));
      const g = svgEl("g", { class: "mark", tabindex: 0 }, svg);
      const color = v >= 0 ? spec.colorGood : spec.colorBad;
      const w = Math.abs(x1 - x0);
      if (w > 4) {
        const d = v >= 0
          ? `M${x0},${y}h${w - 4}a4,4 0 0 1 4,4v${barH - 8}a4,4 0 0 1 -4,4h${-(w - 4)}Z`
          : `M${x0},${y}h${-(w - 4)}a4,4 0 0 0 -4,4v${barH - 8}a4,4 0 0 0 4,4h${w - 4}Z`;
        svgEl("path", { d, fill: color }, g);
      } else {
        svgEl("rect", { x: Math.min(x0, x1), y, width: Math.max(w, 1.5), height: barH, fill: color }, g);
      }
      svgEl("rect", { x: left, y: y - 3, width: W - left - right, height: barH + 6, fill: "transparent" }, g);
      const lab = it.value >= 1 ? it.value.toFixed(2) + "×" : (1 / it.value).toFixed(2) + "× slower";
      text(svg, v >= 0 ? x1 + 6 : x0 + 6, y + barH / 2 + 4, it.value >= 1 ? lab : (it.value).toFixed(2) + "×", { class: "title-ink" });
      attachTooltip(g, () => ({ title: it.label, rows: [{ label: spec.valueLabel || "speed-up", value: it.value.toFixed(2) + "×", color }], note: it.note }));
      if (it.onClick) g.addEventListener("click", it.onClick);
    });
  }

  // ---------------------------------------------------------------- sparkline (kernel trajectory)
  function spark(values, opts) {
    opts = opts || {};
    const w = opts.width || 90, h = opts.height || 22;
    const svg = svgEl("svg", { width: w, height: h, role: "img", "aria-label": "kernel dimensions " + values.join(", ") });
    if (!values.length) return svg;
    const mx = Math.max(...values, 1);
    const sx = (i) => 2 + (values.length === 1 ? (w - 4) / 2 : (i * (w - 4)) / (values.length - 1));
    const sy = (v) => h - 3 - (Math.log2(v + 1) / Math.log2(mx + 1)) * (h - 6);
    const d = values.map((v, i) => (i ? "L" : "M") + sx(i).toFixed(1) + "," + sy(v).toFixed(1)).join("");
    svgEl("path", { d, fill: "none", stroke: opts.color || cssVar("--series-1"), "stroke-width": 1.6, "stroke-linejoin": "round" }, svg);
    const last = values.length - 1;
    svgEl("circle", { cx: sx(last), cy: sy(values[last]), r: 2.6, fill: opts.color || cssVar("--series-1") }, svg);
    return svg;
  }

  return { isHidden: (k) => HIDDEN.has(k), heatmap, lines, stack, ratioBars, spark, legend, tooltip, attachTooltip, cssVar, fmtNum, clear };
})();
