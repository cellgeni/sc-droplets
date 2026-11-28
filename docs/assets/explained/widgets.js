/* Interactive figures of the Explained pages: plain JavaScript and SVG, no libraries.
 *
 * A page places   <div class="scd-widget" data-widget="chord|cobweb|views" data-pbmc="..." data-nuclei="..."></div>
 * and loads this file. The data files (docs/assets/explained/curves/*.json, written by
 * docs/_scripts/explained.py) hold each sample's totals, sorted and run-length coded.
 *
 * These widgets illustrate; they are not the methods. The chord and cobweb widgets compute the knee
 * from the identity the pages derive (on the cumulative curve, the farthest point from a chord is
 * the last barcode above the window's mean), which tests/test_explained.py checks against the
 * methods' own code. The page gives the package's own numbers beside them.
 */
(function () {
  "use strict";

  var SVGNS = "http://www.w3.org/2000/svg";
  var C = { blue: "#0072B2", vermillion: "#D55E00", green: "#009E73", purple: "#CC79A7", orange: "#E69F00", sky: "#56B4E9", grey: "#8c8c8c", light: "#d9d9d9", ink: "#27262b" };

  var STYLE = [
    ".scd-widget{border:1px solid #e6e1e8;border-radius:6px;padding:12px 14px;margin:1.2em 0;background:#fbfafc;font-size:14px;line-height:1.4}",
    ".scd-widget svg{display:block;width:100%;height:auto;overflow:visible}",
    ".scd-widget .scd-controls{display:flex;flex-wrap:wrap;gap:6px 16px;align-items:center;margin-bottom:8px}",
    ".scd-widget .scd-controls label{display:flex;flex-wrap:wrap;align-items:center;gap:2px 6px;max-width:100%}",
    ".scd-widget input[type=range]{width:140px;max-width:45vw}",
    ".scd-widget .scd-buttons{display:flex;flex-wrap:wrap;gap:4px}",
    ".scd-widget button{font:inherit;font-size:13px;padding:2px 8px;border:1px solid #cfc8d4;border-radius:4px;background:#fff;color:" + C.ink + ";cursor:pointer}",
    ".scd-widget button[aria-pressed=true]{background:#e9e4f2;border-color:#7253ed}",
    ".scd-widget .scd-readout{margin-top:6px;font-size:13px;color:#4a4a4a}",
    ".scd-widget .scd-readout b{color:" + C.ink + "}",
    ".scd-widget text{font-size:11px;fill:#4a4a4a}",
    ".scd-widget .scd-title{font-size:12px;fill:" + C.ink + "}",
    ".scd-widget .scd-views{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:4px 16px}",
    ".scd-widget .scd-view-title{font-size:13px;color:#4a4a4a;margin:6px 0 0 4px}",
    ".scd-widget .scd-legend{display:flex;flex-wrap:wrap;align-items:center;gap:2px 4px;font-size:13px;color:#4a4a4a}",
    ".scd-widget .scd-legend .scd-swatch{display:inline-block;width:10px;height:10px;border-radius:2px;margin:0 2px 0 10px}",
  ].join("\n");

  function injectStyle() {
    if (document.getElementById("scd-widget-style")) return;
    var style = document.createElement("style");
    style.id = "scd-widget-style";
    style.textContent = STYLE;
    document.head.appendChild(style);
  }

  // -------------------------------------------------------------------------
  // Small helpers
  // -------------------------------------------------------------------------

  function svgEl(tag, attrs, parent) {
    var node = document.createElementNS(SVGNS, tag);
    for (var key in attrs) node.setAttribute(key, attrs[key]);
    if (parent) parent.appendChild(node);
    return node;
  }

  function htmlEl(tag, attrs, parent, text) {
    var node = document.createElement(tag);
    for (var key in attrs) node.setAttribute(key, attrs[key]);
    if (text !== undefined) node.textContent = text;
    if (parent) parent.appendChild(node);
    return node;
  }

  function fmt(x) {
    if (!isFinite(x)) return String(x);
    if (Math.abs(x) >= 100) return Math.round(x).toLocaleString("en-GB");
    if (Math.abs(x) >= 10) return x.toFixed(1);
    return x.toFixed(2);
  }

  function scale(d0, d1, r0, r1, log) {
    var f = log ? Math.log10 : function (v) { return v; };
    var a = f(d0), b = f(d1);
    var s = function (v) { return r0 + ((f(v) - a) / (b - a || 1)) * (r1 - r0); };
    s.d0 = d0; s.d1 = d1; s.r0 = r0; s.r1 = r1; s.log = log;
    return s;
  }

  function ticks(s) {
    var lo = Math.min(s.d0, s.d1), hi = Math.max(s.d0, s.d1), out = [];
    if (s.log) {
      for (var e = Math.ceil(Math.log10(lo) - 1e-9); e <= Math.floor(Math.log10(hi) + 1e-9); e++) out.push(Math.pow(10, e));
      return out;
    }
    var span = hi - lo, step = Math.pow(10, Math.floor(Math.log10(span / 4)));
    if (span / step > 10) step *= 5; else if (span / step > 5) step *= 2;
    for (var t = Math.ceil(lo / step) * step; t <= hi + step * 1e-9; t += step) out.push(t);
    return out;
  }

  function tickLabel(v, log) {
    if (log) {
      var e = Math.round(Math.log10(v));
      return e <= 4 ? Math.pow(10, e).toLocaleString("en-GB") : "1e" + e;
    }
    if (Math.abs(v) >= 1e6) return (v / 1e6).toLocaleString("en-GB") + "M";
    if (Math.abs(v) >= 1e4) return (v / 1e3).toLocaleString("en-GB") + "k";
    return v.toLocaleString("en-GB");
  }

  /** Axes with ticks and labels inside the box [x0, x1] x [y0, y1] (screen coordinates). */
  function drawAxes(g, sx, sy, xlabel, ylabel) {
    var x0 = Math.min(sx.r0, sx.r1), y1 = Math.max(sy.r0, sy.r1);
    svgEl("line", { x1: x0, x2: Math.max(sx.r0, sx.r1), y1: y1, y2: y1, stroke: "#999" }, g);
    svgEl("line", { x1: x0, x2: x0, y1: Math.min(sy.r0, sy.r1), y2: y1, stroke: "#999" }, g);
    ticks(sx).forEach(function (t) {
      var x = sx(t);
      svgEl("line", { x1: x, x2: x, y1: y1, y2: y1 + 4, stroke: "#999" }, g);
      svgEl("text", { x: x, y: y1 + 16, "text-anchor": "middle" }, g).textContent = tickLabel(t, sx.log);
    });
    ticks(sy).forEach(function (t) {
      var y = sy(t);
      svgEl("line", { x1: x0 - 4, x2: x0, y1: y, y2: y, stroke: "#999" }, g);
      svgEl("text", { x: x0 - 7, y: y + 4, "text-anchor": "end" }, g).textContent = tickLabel(t, sy.log);
    });
    svgEl("text", { x: (sx.r0 + sx.r1) / 2, y: y1 + 32, "text-anchor": "middle" }, g).textContent = xlabel;
    var yl = svgEl("text", { x: 0, y: 0, "text-anchor": "middle", transform: "translate(" + (x0 - 46) + "," + (sy.r0 + sy.r1) / 2 + ") rotate(-90)" }, g);
    yl.textContent = ylabel;
  }

  function polyline(points, attrs, parent) {
    var d = points.map(function (p) { return p[0].toFixed(1) + "," + p[1].toFixed(1); }).join(" ");
    var a = { points: d, fill: "none" };
    for (var key in attrs) a[key] = attrs[key];
    return svgEl("polyline", a, parent);
  }

  function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); }

  function slider(parent, label, min, max, step, value, onInput) {
    var wrap = htmlEl("label", {}, parent);
    htmlEl("span", {}, wrap, label);
    var input = htmlEl("input", { type: "range", min: min, max: max, step: step, value: value }, wrap);
    var out = htmlEl("span", { "class": "scd-value" }, wrap);
    input.addEventListener("input", function () { onInput(+input.value); });
    return { input: input, out: out };
  }

  function buttons(parent, items, onPick) {
    var row = htmlEl("span", { "class": "scd-buttons", role: "group" }, parent);
    var list = items.map(function (item) {
      var b = htmlEl("button", { type: "button", "aria-pressed": "false" }, row, item.label);
      b.addEventListener("click", function () { onPick(item.value); });
      return { button: b, value: item.value };
    });
    return function select(value) {
      list.forEach(function (it) { it.button.setAttribute("aria-pressed", String(it.value === value)); });
    };
  }

  var cache = {};
  function load(url) {
    if (!cache[url]) cache[url] = fetch(url).then(function (r) { return r.json(); }).then(curve);
    return cache[url];
  }

  // -------------------------------------------------------------------------
  // A sample's sorted totals, from runs of equal counts
  // -------------------------------------------------------------------------

  function curve(data) {
    var nRuns = data.values.length, start = new Float64Array(nRuns + 1), before = new Float64Array(nRuns + 1);
    for (var j = 0; j < nRuns; j++) {
      start[j + 1] = start[j] + data.runs[j];
      before[j + 1] = before[j] + data.runs[j] * data.values[j];
    }
    var n = start[nRuns];
    function runOf(i) { // the run holding 0-based index i
      var lo = 0, hi = nRuns - 1;
      while (lo < hi) { var mid = (lo + hi + 1) >> 1; if (start[mid] <= i) lo = mid; else hi = mid - 1; }
      return lo;
    }
    function value(i) { return data.values[runOf(i)]; }
    function cum(i) { var j = runOf(i); return before[j] + (i - start[j] + 1) * data.values[j]; }
    /** The first 0-based index whose count is at most t (n if none). */
    function firstAtMost(t) {
      var lo = 0, hi = nRuns;
      while (lo < hi) { var mid = (lo + hi) >> 1; if (data.values[mid] <= t) hi = mid; else lo = mid + 1; }
      return lo < nRuns ? start[lo] : n;
    }
    /** UMI-tools' knee on the first m points, by the identity: barcodes 1..m-1 above their mean. */
    function knee(m) {
      if (m < 3) return 0;
      var mean = (cum(m - 1) - cum(0)) / (m - 1);
      return Math.max(0, Math.min(firstAtMost(mean), m) - 1);
    }
    /** Indices where the curve can turn: every run's first and last barcode, within [a, b]. */
    function corners(a, b) {
      var out = [a];
      for (var j = runOf(a); j < nRuns && start[j] <= b; j++) {
        if (start[j] > a) out.push(start[j]);
        var last = start[j + 1] - 1;
        if (last > a && last < b) out.push(last);
      }
      if (b > a) out.push(b);
      return out;
    }
    return { data: data, n: n, value: value, cum: cum, knee: knee, firstAtMost: firstAtMost, corners: corners };
  }

  // -------------------------------------------------------------------------
  // A: the chord
  // -------------------------------------------------------------------------

  function chordWidget(root) {
    var urls = { pbmc: root.dataset.pbmc, nuclei: root.dataset.nuclei };
    var state = { sample: "pbmc", view: "cumulative", a: 1, b: null, stretch: 1, curve: null };
    var controls = htmlEl("div", { "class": "scd-controls" }, root);
    var pickSample = buttons(controls, [{ label: "PBMC 1k", value: "pbmc" }, { label: "spinal cord nuclei", value: "nuclei" }], function (v) { state.sample = v; state.curve = null; state.b = null; refresh(); });
    var pickView = buttons(controls, [{ label: "UMIs vs rank", value: "linear" }, { label: "log-log", value: "loglog" }, { label: "cumulative", value: "cumulative" }], function (v) { state.view = v; draw(); });
    var windows = htmlEl("div", { "class": "scd-controls" }, root);
    htmlEl("span", {}, windows, "The curve is drawn over:");
    var pickWindow = buttons(windows, [
      { label: "every barcode", value: "all" },
      { label: "the top 15,000 (dropbead)", value: "top15000" },
      { label: "≥ 1,000 UMIs (Kneedle)", value: "1000" },
      { label: "≥ 100 UMIs (zUMIs)", value: "100" },
    ], function (v) { setWindow(v); });
    var sliders = htmlEl("div", { "class": "scd-controls" }, root);
    var endA = slider(sliders, "first rank", 0, 1000, 1, 0, function (v) { if (!state.curve) return; state.a = toRank(v); if (state.a > state.b - 3) state.a = Math.max(1, state.b - 3); pickWindow(null); draw(); });
    var endB = slider(sliders, "last rank", 0, 1000, 1, 1000, function (v) { if (!state.curve) return; state.b = toRank(v); if (state.b < state.a + 3) state.b = state.a + 3; pickWindow(null); draw(); });
    var stretch = slider(sliders, "stretch the y axis", -1, 1, 0.01, 0, function (v) { state.stretch = Math.pow(2.5, v); draw(); });
    var svg = svgEl("svg", { viewBox: "0 0 640 360", role: "img", "aria-label": "A rank curve, a chord between two of its points, and the point farthest from the chord" }, root);
    var readout = htmlEl("div", { "class": "scd-readout", "aria-live": "polite" }, root);

    function toRank(v) { return Math.max(1, Math.round(Math.pow(10, (v / 1000) * Math.log10(state.curve.n)))); }
    function toSlider(r) { return Math.round((Math.log10(r) / Math.log10(state.curve.n)) * 1000); }

    function setWindow(kind) {
      var cv = state.curve;
      if (!cv) return; // the selected sample is still loading
      state.a = 1;
      if (kind === "all") state.b = cv.n;
      else if (kind === "top15000") state.b = Math.min(15000, cv.n);
      else state.b = Math.max(4, cv.firstAtMost(+kind - 1)); // barcodes with at least that many UMIs
      pickWindow(kind);
      draw();
    }

    function refresh() {
      var wanted = state.sample;
      pickSample(wanted);
      load(urls[wanted]).then(function (cv) {
        if (state.sample !== wanted) return; // another sample was picked while this one loaded
        state.curve = cv;
        setWindow("all");
      });
    }

    function coords(i) {
      var cv = state.curve, r = i + 1, c = cv.value(i);
      if (state.view === "linear") return [r, c];
      if (state.view === "loglog") return [Math.log10(r), Math.log10(c)];
      return [r, cv.cum(i)];
    }

    function draw() {
      var cv = state.curve;
      if (!cv) return;
      pickView(state.view);
      endA.input.value = toSlider(state.a); endB.input.value = toSlider(state.b);
      endA.out.textContent = state.a.toLocaleString("en-GB"); endB.out.textContent = state.b.toLocaleString("en-GB");
      stretch.out.textContent = "×" + state.stretch.toFixed(2);
      var a = state.a - 1, b = state.b - 1;
      var idx = cv.corners(a, b), pts = idx.map(coords);
      var xs = pts.map(function (p) { return p[0]; }), ys = pts.map(function (p) { return p[1]; });
      var xmin = Math.min.apply(null, xs), xmax = Math.max.apply(null, xs), ymin = Math.min.apply(null, ys), ymax = Math.max.apply(null, ys);
      var W = 640, left = 70, right = 620, top = 16, h = Math.round(260 * state.stretch), H = top + h + 44;
      svg.setAttribute("viewBox", "0 0 " + W + " " + H);
      var sx = scale(xmin, xmax, left, right, false), sy = scale(ymin, ymax, top + h, top, false);
      clear(svg);
      var g = svgEl("g", {}, svg);
      var labels = { linear: ["rank", "UMIs"], loglog: ["log10 rank", "log10 UMIs"], cumulative: ["rank", "cumulative UMIs"] }[state.view];
      drawAxes(g, sx, sy, labels[0], labels[1]);
      var screen = pts.map(function (p) { return [sx(p[0]), sy(p[1])]; });
      var A = screen[0], B = screen[screen.length - 1];
      // the farthest point, measured on the screen: stretching cannot move it
      var best = 0, at = 0;
      for (var i = 0; i < screen.length; i++) {
        var area = Math.abs((B[0] - A[0]) * (screen[i][1] - A[1]) - (B[1] - A[1]) * (screen[i][0] - A[0]));
        if (area > best + 1e-9) { best = area; at = i; }
      }
      var P = screen[at];
      svgEl("polygon", { points: [A, B, P].map(function (p) { return p.join(","); }).join(" "), fill: C.sky, "fill-opacity": 0.18 }, g);
      polyline(screen, { stroke: C.grey, "stroke-width": 1.8 }, g);
      svgEl("line", { x1: A[0], y1: A[1], x2: B[0], y2: B[1], stroke: C.ink, "stroke-dasharray": "5 4" }, g);
      var ux = B[0] - A[0], uy = B[1] - A[1], len = Math.sqrt(ux * ux + uy * uy);
      ux /= len; uy /= len;
      var along = (P[0] - A[0]) * ux + (P[1] - A[1]) * uy, foot = [A[0] + along * ux, A[1] + along * uy];
      svgEl("line", { x1: P[0], y1: P[1], x2: foot[0], y2: foot[1], stroke: C.vermillion, "stroke-dasharray": "2 3" }, g);
      svgEl("line", { x1: P[0] - 90 * ux, y1: P[1] - 90 * uy, x2: P[0] + 90 * ux, y2: P[1] + 90 * uy, stroke: C.vermillion, "stroke-width": 1.5 }, g);
      svgEl("circle", { cx: P[0], cy: P[1], r: 5, fill: C.vermillion }, g);
      var rank = idx[at] + 1, text = "Farthest from the chord: <b>rank " + rank.toLocaleString("en-GB") + "</b> (" + cv.value(idx[at]).toLocaleString("en-GB") + " UMIs). 10x called " + cv.data.tenx.toLocaleString("en-GB") + ".";
      if (state.view === "cumulative") {
        var mean = (cv.cum(b) - cv.cum(a)) / (b - a), last = cv.firstAtMost(mean) - 1;
        text += " The chord's slope is the mean count of ranks " + (state.a + 1).toLocaleString("en-GB") + "–" + state.b.toLocaleString("en-GB") + ": <b>" + fmt(mean) + " UMIs</b>; the last barcode above it is rank " + (last + 1).toLocaleString("en-GB") + ".";
      }
      readout.innerHTML = text;
    }

    pickView(state.view);
    refresh();
  }

  // -------------------------------------------------------------------------
  // B: the refit loop as a map
  // -------------------------------------------------------------------------

  function cobwebWidget(root) {
    var urls = { pbmc: root.dataset.pbmc, nuclei: root.dataset.nuclei };
    var state = { sample: root.dataset.sample || "nuclei", multiplier: 3, start: null, curve: null };
    var controls = htmlEl("div", { "class": "scd-controls" }, root);
    var pickSample = buttons(controls, [{ label: "PBMC 1k", value: "pbmc" }, { label: "spinal cord nuclei", value: "nuclei" }], function (v) { state.sample = v; state.start = null; state.curve = null; refresh(); });
    var mult = slider(controls, "window = k ×", 2, 8, 0.1, 3, function (v) { state.multiplier = v; draw(); });
    var starts = htmlEl("div", { "class": "scd-controls" }, root);
    var first = slider(starts, "first knee", 0, 1000, 1, 1000, function (v) { if (!state.curve) return; state.start = Math.max(2, Math.round(Math.pow(10, 1 + (v / 1000) * (Math.log10(state.curve.n) - 1)))); draw(); });
    var reset = htmlEl("button", { type: "button" }, starts, "from every barcode");
    reset.addEventListener("click", function () { state.start = null; draw(); });
    var svg = svgEl("svg", { viewBox: "0 0 640 400", role: "img", "aria-label": "The map from one knee to the next, the diagonal, and the passes drawn as a cobweb" }, root);
    var readout = htmlEl("div", { "class": "scd-readout", "aria-live": "polite" }, root);

    function refresh() {
      var wanted = state.sample;
      pickSample(wanted);
      load(urls[wanted]).then(function (cv) {
        if (state.sample !== wanted) return; // another sample was picked while this one loaded
        state.curve = cv;
        draw();
      });
    }

    function draw() {
      var cv = state.curve;
      if (!cv) return;
      var c = state.multiplier, n = cv.n;
      mult.out.textContent = c.toFixed(1);
      function next(k) { return cv.knee(Math.min(Math.floor(c * k), n)); }
      var k0 = state.start === null ? cv.knee(n) : state.start;
      first.input.value = Math.round(((Math.log10(Math.max(10, k0)) - 1) / (Math.log10(n) - 1)) * 1000);
      first.out.textContent = k0.toLocaleString("en-GB");
      var lo = 10, hi = n;
      var W = 640, left = 70, right = 620, top = 12, bottom = 350;
      var sx = scale(lo, hi, left, right, true), sy = scale(lo, hi, bottom, top, true);
      clear(svg);
      var g = svgEl("g", {}, svg);
      drawAxes(g, sx, sy, "knee k (log)", "next knee (log)");
      var grid = [], map = [];
      for (var i = 0; i <= 400; i++) {
        var k = Math.round(Math.pow(10, Math.log10(lo) + (i / 400) * (Math.log10(hi) - Math.log10(lo))));
        if (grid.length && k === grid[grid.length - 1]) continue;
        grid.push(k); map.push(next(k));
      }
      svgEl("line", { x1: sx(lo), y1: sy(lo), x2: sx(hi), y2: sy(hi), stroke: C.ink, "stroke-dasharray": "5 4", "stroke-width": 0.8 }, g);
      polyline(grid.map(function (k, j) { return [sx(k), sy(Math.max(lo, map[j]))]; }), { stroke: C.grey, "stroke-width": 2 }, g);
      var tenx = cv.data.tenx;
      svgEl("line", { x1: sx(tenx), x2: sx(tenx), y1: top, y2: bottom, stroke: C.blue, "stroke-dasharray": "2 3" }, g);
      svgEl("text", { x: sx(tenx) + 4, y: top + 10, fill: C.blue }, g).textContent = "10x";
      // fixed points on the grid
      var fixed = [];
      for (var j = 1; j < grid.length; j++) {
        var before = Math.sign(map[j - 1] - grid[j - 1]), after = Math.sign(map[j] - grid[j]);
        if (before !== after && before !== 0 && grid[j] >= 500) fixed.push({ k: grid[j], stable: before > 0 });
      }
      fixed.forEach(function (f) {
        svgEl("circle", { cx: sx(f.k), cy: sy(f.k), r: 5.5, fill: f.stable ? C.ink : "#fff", stroke: C.ink, "stroke-width": 1.5 }, g);
      });
      // the passes
      var path = [[k0, k0]], k = k0, passes = 1, collapsed = false;
      for (var p = 0; p < 200; p++) {
        var nk = next(k);
        if (nk < 1) { collapsed = true; break; }
        path.push([k, nk], [nk, nk]);
        passes++;
        if (nk === k) break;
        k = nk;
      }
      polyline(path.map(function (q) { return [sx(Math.max(lo, q[0])), sy(Math.max(lo, q[1]))]; }), { stroke: C.vermillion, "stroke-width": 1.5 }, g);
      svgEl("circle", { cx: sx(Math.max(lo, k0)), cy: sy(Math.max(lo, k0)), r: 4, fill: "#fff", stroke: C.vermillion, "stroke-width": 1.5 }, g);
      var stable = fixed.filter(function (f) { return f.stable; }).length;
      var text = collapsed
        ? "With a window of k × " + c.toFixed(1) + " the knee shrinks pass after pass until no barcode is left: <b>the loop collapses</b>."
        : "After " + passes + " passes the loop settles at <b>" + (k + 1).toLocaleString("en-GB") + " cells</b>.";
      text += " The map crosses the diagonal at " + fixed.length + " point" + (fixed.length === 1 ? "" : "s") + " (" + stable + " stable, filled). 10x called " + tenx.toLocaleString("en-GB") + ".";
      readout.innerHTML = text;
    }

    refresh();
  }

  // -------------------------------------------------------------------------
  // C: the four drawings of the rank curve at once
  // -------------------------------------------------------------------------

  function mulberry32(seed) {
    return function () {
      seed |= 0; seed = (seed + 0x6D2B79F5) | 0;
      var t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function lognormals(n, median, sigma, seed) {
    var rand = mulberry32(seed), out = new Float64Array(n), mu = Math.log(median);
    for (var i = 0; i < n; i++) {
      var u = 1 - rand(), v = rand();
      var z = Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
      out[i] = Math.max(1, Math.round(Math.exp(mu + sigma * z)));
    }
    return out;
  }

  // The defaults are the page's simulated figures: docs/_scripts/explained.py's TOY.
  var PRESETS = {
    cells: { cells: 1500, cellSize: 3000, empty: 8000, emptySize: 15 },
    nuclei: { cells: 15000, cellSize: 2000, empty: 150000, emptySize: 200 },
  };

  /** The four drawings of the rank curve at once, on a simulation the sliders change. */
  function viewsWidget(root) {
    var state = {};
    for (var key in PRESETS.cells) state[key] = PRESETS.cells[key];
    var controls = htmlEl("div", { "class": "scd-controls" }, root);
    var pickPreset = buttons(controls, [{ label: "whole cells", value: "cells" }, { label: "nuclei-like", value: "nuclei" }], function (name) {
      for (var key in PRESETS[name]) state[key] = PRESETS[name][key];
      all.forEach(function (s) { s.input.value = Math.log10(state[s.key]); });
      pickPreset(name);
      schedule();
    });
    pickPreset("cells");
    function logSlider(label, key, min, max) {
      var s = slider(controls, label, Math.log10(min), Math.log10(max), 0.01, Math.log10(state[key]), function (v) {
        state[key] = Math.round(Math.pow(10, v)); pickPreset(null); schedule();
      });
      s.key = key;
      return s;
    }
    var all = [logSlider("cells", "cells", 100, 20000), logSlider("UMIs per cell (median)", "cellSize", 200, 30000),
               logSlider("empty droplets", "empty", 1000, 200000), logSlider("UMIs per empty droplet", "emptySize", 2, 1000)];
    var legend = htmlEl("div", { "class": "scd-legend" }, root);
    var KINDS = [{ colour: C.blue, label: "cells" }, { colour: C.orange, label: "empty droplets" }, { colour: C.grey, label: "stray barcodes" }];
    KINDS.forEach(function (kind) {
      htmlEl("span", { "class": "scd-swatch", style: "background:" + kind.colour }, legend);
      htmlEl("span", {}, legend, kind.label);
    });
    var grid = htmlEl("div", { "class": "scd-views" }, root);
    var NAMES = ["linear axes", "log-log axes", "the cumulative curve", "the histogram of log totals"];
    var svgs = NAMES.map(function (name) {
      var cell = htmlEl("div", {}, grid);
      htmlEl("div", { "class": "scd-view-title" }, cell, name);
      return svgEl("svg", { viewBox: "0 0 300 222", role: "img", "aria-label": "The simulated curve drawn on " + name }, cell);
    });
    var readout = htmlEl("div", { "class": "scd-readout", "aria-live": "polite" }, root);
    var pending = false;
    function schedule() { if (!pending) { pending = true; requestAnimationFrame(function () { pending = false; draw(); }); } }

    function draw() {
      all.forEach(function (s) { s.out.textContent = state[s.key].toLocaleString("en-GB"); });
      var groups = [
        lognormals(state.cells, state.cellSize, 0.6, 1),
        lognormals(state.empty, state.emptySize, 0.5, 2),
        lognormals(30000, 2, 0.8, 3),
      ];
      var total = groups.reduce(function (s, g) { return s + g.length; }, 0);
      var values = new Float64Array(total), kinds = new Uint8Array(total), at = 0;
      groups.forEach(function (g, kind) { for (var i = 0; i < g.length; i++) { values[at] = g[i]; kinds[at] = kind; at++; } });
      var order = new Uint32Array(total);
      for (var i = 0; i < total; i++) order[i] = i;
      order.sort(function (x, y) { return values[y] - values[x]; });  // by count, decreasing, carrying the kind along
      var c = new Float64Array(total), k = new Uint8Array(total), share = new Float64Array(total), sum = 0;
      for (var r = 0; r < total; r++) { c[r] = values[order[r]]; k[r] = kinds[order[r]]; sum += c[r]; share[r] = sum; }
      for (var q = 0; q < total; q++) share[q] /= sum;
      var logPicks = picks(total, true), linearPicks = picks(total, false);
      svgs.forEach(clear);
      drawPoints(svgs[0], c, k, linearPicks, scale(1, total, 52, 290, false), scale(0, c[0] * 1.05, 180, 10, false), "rank", "UMIs");
      drawPoints(svgs[1], c, k, logPicks, scale(1, total, 52, 290, true), scale(1, c[0] * 1.2, 180, 10, true), "rank (log)", "UMIs (log)");
      drawPoints(svgs[2], share, k, logPicks, scale(1, total, 52, 290, true), scale(0, 1, 180, 10, false), "rank (log)", "share of all UMIs");
      drawHistogram(svgs[3], c, k, total);
      readout.innerHTML = summary(groups);
    }

    /** About 1,600 ranks to draw: spread evenly in log rank, or (on linear axes) every one of the top
     *  ranks and an even spread over the rest. */
    function picks(total, log) {
      var out = {};
      for (var p = 0; p <= 1600; p++) {
        var r = log ? Math.round(Math.pow(10, (p / 1600) * Math.log10(total))) - 1 : Math.round((p / 1600) * (total - 1));
        out[Math.min(total - 1, Math.max(0, r))] = true;
      }
      if (!log) for (var t = 0; t < Math.min(total, 1600); t++) out[t] = true;
      return Object.keys(out).map(Number);
    }

    function drawPoints(svg, y, k, ranks, sx, sy, xlabel, ylabel) {
      var g = svgEl("g", {}, svg);
      drawAxes(g, sx, sy, xlabel, ylabel);
      ranks.forEach(function (r) {
        svgEl("circle", { cx: sx(r + 1), cy: sy(Math.max(sy.log ? 1 : 0, y[r])), r: 1.5, fill: KINDS[k[r]].colour }, g);
      });
    }

    function drawHistogram(svg, c, k, total) {
      var g = svgEl("g", {}, svg);
      var bins = 50, top = Math.log10(c[0]) + 0.05, counts = [new Float64Array(bins), new Float64Array(bins), new Float64Array(bins)];
      for (var j = 0; j < total; j++) counts[k[j]][Math.min(bins - 1, Math.floor((Math.log10(c[j]) / top) * bins))]++;
      var hmax = 1;
      for (var b = 0; b < bins; b++) hmax = Math.max(hmax, counts[0][b] + counts[1][b] + counts[2][b]);
      var hx = scale(0, top, 52, 290, false), hy = scale(1, hmax * 1.3, 180, 10, true);
      drawAxes(g, hx, hy, "UMIs (log10)", "barcodes (log)");
      var width = (hx(top) - hx(0)) / bins;
      for (var bin = 0; bin < bins; bin++) {
        var base = 0;
        [2, 1, 0].forEach(function (kind) {
          var v = counts[kind][bin];
          if (!v) return;
          var y0 = base ? hy(base) : 180, y1 = hy(base + v);
          svgEl("rect", { x: hx((bin / bins) * top), y: y1, width: Math.max(0.5, width - 0.6), height: Math.max(0.5, y0 - y1), fill: KINDS[kind].colour }, g);
          base += v;
        });
      }
    }

    function summary(groups) {
      var cells = Float64Array.from(groups[0]).sort(), empty = Float64Array.from(groups[1]).sort();
      var lowCell = cells[0], topEmpty = empty[empty.length - 1], ratio = state.cellSize / state.emptySize;
      var text = "Cells hold <b>" + (ratio >= 10 ? Math.round(ratio).toLocaleString("en-GB") : ratio.toFixed(1)) + "×</b> the UMIs of an empty droplet (medians). ";
      if (topEmpty < lowCell) {
        return text + "The largest empty droplet holds <b>" + fmt(topEmpty) + "</b> UMIs and the smallest cell <b>" + fmt(lowCell) +
          "</b>: a gap of " + Math.log10(lowCell / topEmpty).toFixed(2) + " decades, so the curve drops straight down at rank " +
          state.cells.toLocaleString("en-GB") + ".";
      }
      return text + "The largest empty droplets hold more than the smallest cells: there is no gap, and the cliff becomes a bend.";
    }

    draw();
  }

  // -------------------------------------------------------------------------

  var WIDGETS = { chord: chordWidget, cobweb: cobwebWidget, views: viewsWidget };

  function start() {
    injectStyle();
    var nodes = document.querySelectorAll(".scd-widget[data-widget]");
    for (var i = 0; i < nodes.length; i++) {
      var make = WIDGETS[nodes[i].dataset.widget];
      if (make && !nodes[i].dataset.ready) {
        nodes[i].dataset.ready = "1";
        make(nodes[i]);
      }
    }
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
  else start();
})();
