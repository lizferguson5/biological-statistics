/*
 * Statistics for Biologists — interactive figures
 * Plain JavaScript + SVG, no external libraries, so every widget works offline.
 * Each widget is placed in a chapter with:   <div class="ix" data-ix="NAME"></div>
 */
(function () {
  "use strict";

  /* ------------------------------------------------------------------ */
  /* Colors                                                             */
  /* ------------------------------------------------------------------ */
  const C = {
    blue: "#257de0", orange: "#f47230", aqua: "#00b894", violet: "#6a4ce2",
    red: "#ec4647", ink: "#191919", ink2: "#666666", grid: "#e6e6e6",
    light: "#cce3fd", pale: "#eef4fd",
  };
  const GROUP = [C.blue, C.orange, C.aqua];

  /* ------------------------------------------------------------------ */
  /* Math helpers                                                       */
  /* ------------------------------------------------------------------ */
  const sum = (a) => a.reduce((s, v) => s + v, 0);
  const mean = (a) => sum(a) / a.length;
  const variance = (a) => { const m = mean(a); return sum(a.map((v) => (v - m) ** 2)) / (a.length - 1); };
  const sd = (a) => Math.sqrt(variance(a));
  const quantile = (a, q) => {
    const s = [...a].sort((x, y) => x - y); const pos = (s.length - 1) * q;
    const lo = Math.floor(pos), hi = Math.ceil(pos);
    return s[lo] + (s[hi] - s[lo]) * (pos - lo);
  };
  const median = (a) => quantile(a, 0.5);

  function rnorm(mu = 0, s = 1) {
    let u = 0, v = 0;
    while (u === 0) u = Math.random();
    while (v === 0) v = Math.random();
    return mu + s * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  function lgamma(x) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5; tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }

  // regularized incomplete beta I_x(a,b)
  function betacf(a, b, x) {
    const MAXIT = 200, EPS = 3e-14, FPMIN = 1e-300;
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function ibeta(x, a, b) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  // regularized lower incomplete gamma P(a,x)
  function gammap(a, x) {
    if (x <= 0) return 0;
    if (x < a + 1) {
      let ap = a, s = 1 / a, del = s;
      for (let n = 0; n < 500; n++) { ap++; del *= x / ap; s += del; if (Math.abs(del) < Math.abs(s) * 3e-14) break; }
      return s * Math.exp(-x + a * Math.log(x) - lgamma(a));
    }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 500; i++) {
      const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const del = d * c; h *= del;
      if (Math.abs(del - 1) < 3e-14) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }

  const normPdf = (x, m = 0, s = 1) => Math.exp(-0.5 * ((x - m) / s) ** 2) / (s * Math.sqrt(2 * Math.PI));
  function normCdf(x) { // via erf (Abramowitz–Stegun 7.1.26 refined with series)
    const t = 1 / (1 + 0.2316419 * Math.abs(x));
    const d = 0.3989422804014327 * Math.exp(-x * x / 2);
    const p = d * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    return x > 0 ? 1 - p : p;
  }
  const tPdf = (x, df) => Math.exp(lgamma((df + 1) / 2) - lgamma(df / 2)) / Math.sqrt(df * Math.PI) * (1 + x * x / df) ** (-(df + 1) / 2);
  const tTwoTail = (t, df) => ibeta(df / (df + t * t), df / 2, 0.5);           // P(|T| > t)
  const fUpper = (f, d1, d2) => f <= 0 ? 1 : ibeta(d2 / (d2 + d1 * f), d2 / 2, d1 / 2); // P(F > f)
  const chiUpper = (x, df) => 1 - gammap(df / 2, x / 2);
  function tCrit(p2, df) { // two-tailed critical value by bisection
    let lo = 0, hi = 100;
    for (let i = 0; i < 80; i++) { const mid = (lo + hi) / 2; (tTwoTail(mid, df) > p2) ? lo = mid : hi = mid; }
    return (lo + hi) / 2;
  }
  function logFact(n) { return lgamma(n + 1); }
  function fisherExact(a, b, c, d) {
    const r1 = a + b, r2 = c + d, c1 = a + c, n = r1 + r2;
    const lp = (x) => logFact(r1) + logFact(r2) + logFact(c1) + logFact(n - c1) - logFact(n)
      - logFact(x) - logFact(r1 - x) - logFact(c1 - x) - logFact(r2 - c1 + x);
    const pObs = lp(a); let p = 0;
    for (let x = Math.max(0, c1 - r2); x <= Math.min(r1, c1); x++) { const v = lp(x); if (v <= pObs + 1e-7) p += Math.exp(v); }
    return Math.min(1, p);
  }

  /* ------------------------------------------------------------------ */
  /* Formatting                                                         */
  /* ------------------------------------------------------------------ */
  const f = (v, d = 2) => (Number.isFinite(v) ? v.toFixed(d) : "—");
  function fp(p) {
    if (!Number.isFinite(p)) return "—";
    if (p < 0.001) return "P < 0.001";
    return "P = " + (p < 0.01 ? p.toFixed(3) : p.toFixed(3).replace(/0$/, ""));
  }
  const verdict = (p, a = 0.05) => p < a
    ? `<span class="ix-sig">Significant (reject H₀)</span>`
    : `<span class="ix-ns">Not significant (fail to reject H₀)</span>`;

  /* ------------------------------------------------------------------ */
  /* DOM + SVG helpers                                                  */
  /* ------------------------------------------------------------------ */
  const NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs = {}, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function txt(parent, x, y, s, attrs = {}) {
    const t = el("text", Object.assign({ x, y, "font-size": 12, fill: C.ink2 }, attrs), parent);
    t.textContent = s; return t;
  }
  function html(tag, cls, parent, inner) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (inner !== undefined) e.innerHTML = inner;
    if (parent) parent.appendChild(e);
    return e;
  }
  function frame(root, title, hint) {
    html("div", "ix-title", root, title);
    if (hint) html("div", "ix-hint", root, hint);
    const controls = html("div", "ix-controls", root);
    const svgWrap = html("div", "ix-plot", root);
    const svg = el("svg", { viewBox: "0 0 640 306", role: "img" }, svgWrap);
    const out = html("div", "ix-readout", root);
    return { controls, svg, out };
  }
  function slider(parent, label, min, max, step, value, fmt = (v) => v) {
    const w = html("label", "ix-slider", parent);
    const top = html("span", "ix-slider-label", w);
    const input = html("input", null, w);
    Object.assign(input, { type: "range", min, max, step, value });
    const show = () => (top.innerHTML = `${label}: <b>${fmt(+input.value)}</b>`);
    input.addEventListener("input", show); show();
    return input;
  }
  function button(parent, label) { const b = html("button", "ix-btn", parent, label); b.type = "button"; return b; }
  function select(parent, label, options, value) {
    const w = html("label", "ix-slider", parent);
    html("span", "ix-slider-label", w, label);
    const s = html("select", null, w);
    options.forEach(([v, t]) => { const o = html("option", null, s, t); o.value = v; });
    s.value = value; return s;
  }
  function clear(svg) { while (svg.firstChild) svg.removeChild(svg.firstChild); }
  function scale(d0, d1, r0, r1) { return (v) => r0 + (v - d0) / (d1 - d0) * (r1 - r0); }
  function niceTicks(lo, hi, n = 6) {
    const span = hi - lo, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0));
    const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n) || 10 * mag;
    const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  }
  function xAxis(svg, sx, lo, hi, y, label, opts = {}) {
    el("line", { x1: sx(lo), x2: sx(hi), y1: y, y2: y, stroke: C.ink2 }, svg);
    niceTicks(lo, hi, opts.n || 6).forEach((t) => {
      el("line", { x1: sx(t), x2: sx(t), y1: y, y2: y + 4, stroke: C.ink2 }, svg);
      txt(svg, sx(t), y + 16, opts.fmt ? opts.fmt(t) : t, { "text-anchor": "middle", "font-size": 11 });
    });
    if (label) txt(svg, (sx(lo) + sx(hi)) / 2, y + 32, label, { "text-anchor": "middle", fill: C.ink });
  }
  function yAxis(svg, sy, lo, hi, x, label, opts = {}) {
    niceTicks(lo, hi, opts.n || 5).forEach((t) => {
      el("line", { x1: x, x2: opts.x2 || 630, y1: sy(t), y2: sy(t), stroke: C.grid }, svg);
      txt(svg, x - 6, sy(t) + 4, opts.fmt ? opts.fmt(t) : t, { "text-anchor": "end", "font-size": 11 });
    });
    if (label) txt(svg, 14, (sy(lo) + sy(hi)) / 2, label, { "text-anchor": "middle", fill: C.ink, transform: `rotate(-90 14 ${(sy(lo) + sy(hi)) / 2})` });
  }
  function curve(svg, fn, x0, x1, sx, sy, attrs) {
    let d = ""; const N = 200;
    for (let i = 0; i <= N; i++) { const x = x0 + (x1 - x0) * i / N; d += (i ? "L" : "M") + sx(x).toFixed(1) + "," + sy(fn(x)).toFixed(1); }
    return el("path", Object.assign({ d, fill: "none" }, attrs), svg);
  }
  function area(svg, fn, x0, x1, sx, sy, attrs) {
    let d = `M${sx(x0)},${sy(0)}`; const N = 120;
    for (let i = 0; i <= N; i++) { const x = x0 + (x1 - x0) * i / N; d += `L${sx(x).toFixed(1)},${sy(fn(x)).toFixed(1)}`; }
    d += `L${sx(x1)},${sy(0)}Z`;
    return el("path", Object.assign({ d }, attrs), svg);
  }

  /* ================================================================== */
  /* WIDGETS                                                            */
  /* ================================================================== */
  const W = {};

  /* 1. Mean vs median ------------------------------------------------- */
  W["mean-median"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Mean vs. median: drag the longest hospital stay",
      "Eleven patients' hospital stays (days). Move the slider to change the longest stay and watch what happens to each summary.");
    const base = [2, 3, 3, 4, 4, 5, 5, 5, 6, 7];
    const s = slider(controls, "Longest stay (days)", 8, 60, 1, 9, (v) => v + " days");
    function draw() {
      clear(svg);
      const d = [...base, +s.value], m = mean(d), md = median(d);
      const q1 = quantile(d, 0.25), q3 = quantile(d, 0.75);
      const sx = scale(0, 62, 40, 620);
      xAxis(svg, sx, 0, 60, 230, "Length of hospital stay (days)");
      const counts = {};
      d.forEach((v) => {
        counts[v] = (counts[v] || 0) + 1;
        el("circle", { cx: sx(v), cy: 222 - (counts[v] - 1) * 15, r: 6.5, fill: v === +s.value ? C.orange : C.blue, stroke: "white", "stroke-width": 1.5 }, svg);
      });
      const mark = (v, col, lab, y, dash) => {
        el("line", { x1: sx(v), x2: sx(v), y1: 60, y2: 230, stroke: col, "stroke-width": 2.5, "stroke-dasharray": dash || "" }, svg);
        txt(svg, sx(v) + 5, y, `${lab} = ${f(v, 1)}`, { fill: C.ink, "font-weight": 600 });
      };
      mark(md, C.aqua, "median", 50, "6 4");
      mark(m, C.violet, "mean", 30);
      out.innerHTML = `<b>Mean</b> ${f(m, 1)} d &nbsp;·&nbsp; <b>Median</b> ${f(md, 1)} d &nbsp;·&nbsp; <b>SD</b> ${f(sd(d), 1)} &nbsp;·&nbsp; <b>IQR</b> ${f(q3 - q1, 1)}
        <br><span class="ix-note">The mean and SD chase the extreme value; the median and IQR barely move. That's why skewed data are summarized with the median and IQR.</span>`;
    }
    s.addEventListener("input", draw); draw();
  };

  /* 2. Sampling: sample size and the reliability of estimates ---------- */
  W["sampling"] = function (root) {
    const { controls, svg, out } = frame(root,
      "How sample size affects your estimate",
      "A lake holds thousands of trout with a true mean length of 32 cm (SD 6 cm). Each click nets a new random sample and plots its mean. Compare small and large samples.");
    const n = slider(controls, "Fish per sample (n)", 2, 100, 1, 5);
    const b1 = button(controls, "Take 1 sample"), b20 = button(controls, "Take 20 samples"), br = button(controls, "Clear");
    let means = []; let last = [];
    const MU = 32, SD = 6;
    function take(k) {
      for (let i = 0; i < k; i++) { last = Array.from({ length: +n.value }, () => rnorm(MU, SD)); means.push({ m: mean(last), n: +n.value }); }
      draw();
    }
    function draw() {
      clear(svg);
      const sx = scale(14, 50, 50, 620);
      xAxis(svg, sx, 14, 50, 268, "Trout length (cm)");
      txt(svg, 50, 22, "Latest sample (individual fish)", { fill: C.ink, "font-weight": 600 });
      last.forEach((v) => el("circle", { cx: sx(Math.max(14, Math.min(50, v))), cy: 45 + Math.random() * 30, r: 4, fill: C.blue, opacity: 0.7 }, svg));
      txt(svg, 50, 112, "Sample means (one dot per sample; color = sample size)", { fill: C.ink, "font-weight": 600 });
      el("line", { x1: sx(MU), x2: sx(MU), y1: 30, y2: 268, stroke: C.ink, "stroke-dasharray": "5 4" }, svg);
      txt(svg, sx(MU) + 4, 258, "true mean μ = 32", { fill: C.ink });
      const bins = {};
      means.slice(-150).forEach(({ m, n: nn }) => {
        const k = Math.round(m * 2) / 2; bins[k] = (bins[k] || 0) + 1;
        el("circle", { cx: sx(k), cy: 245 - (bins[k] - 1) * 7, r: 3.4, fill: nn >= 30 ? C.aqua : nn >= 10 ? C.blue : C.orange }, svg);
      });
      [[C.orange, "n < 10"], [C.blue, "10–29"], [C.aqua, "n ≥ 30"]].forEach(([c, l], i) => {
        el("circle", { cx: 470 + i * 58, cy: 108, r: 5, fill: c }, svg); txt(svg, 478 + i * 58, 112, l, { "font-size": 11 });
      });
      const se = SD / Math.sqrt(+n.value);
      out.innerHTML = last.length
        ? `Latest sample: n = ${last.length}, mean = <b>${f(mean(last), 1)} cm</b> (off by ${f(Math.abs(mean(last) - MU), 1)} cm). Expected typical error for this n (standard error) ≈ <b>${f(se, 1)} cm</b>.
           <br><span class="ix-note">Small samples (orange) scatter widely around the true mean; large samples (green) cluster tightly. Bigger samples give more reliable estimates, but the gain shrinks: to halve the error you need four times as many fish.</span>`
        : "Click a button to take a sample.";
    }
    b1.onclick = () => take(1); b20.onclick = () => take(20); br.onclick = () => { means = []; last = []; draw(); };
    draw();
  };

  /* 3. Confidence-interval simulator ---------------------------------- */
  W["ci-sim"] = function (root) {
    const { controls, svg, out } = frame(root,
      "What does “95% confidence” mean?",
      "Each line is one study: a random sample of patients' systolic blood pressure, with its confidence interval. The true population mean is 120 mmHg. Red intervals missed it.");
    const n = slider(controls, "Patients per study (n)", 3, 100, 1, 12);
    const lev = select(controls, "Confidence level", [["0.90", "90%"], ["0.95", "95%"], ["0.99", "99%"]], "0.95");
    const b1 = button(controls, "Run 1 study"), b20 = button(controls, "Run 20 studies"), br = button(controls, "Clear");
    let studies = [];
    const MU = 120, SD = 15;
    function run(k) {
      for (let i = 0; i < k; i++) {
        const nn = +n.value, x = Array.from({ length: nn }, () => rnorm(MU, SD)), m = mean(x);
        const h = tCrit(1 - +lev.value, nn - 1) * sd(x) / Math.sqrt(nn);
        studies.push({ m, lo: m - h, hi: m + h, hit: m - h <= MU && MU <= m + h });
      }
      draw();
    }
    function draw() {
      clear(svg);
      const show = studies.slice(-40), sx = scale(90, 150, 40, 620);
      xAxis(svg, sx, 90, 150, 270, "Systolic blood pressure (mmHg)");
      el("line", { x1: sx(MU), x2: sx(MU), y1: 8, y2: 270, stroke: C.ink, "stroke-dasharray": "5 4" }, svg);
      const step = Math.min(14, 250 / Math.max(1, show.length));
      show.forEach((s, i) => {
        const y = 258 - i * step, col = s.hit ? C.blue : C.red;
        el("line", { x1: sx(Math.max(90, s.lo)), x2: sx(Math.min(150, s.hi)), y1: y, y2: y, stroke: col, "stroke-width": 2.5, "stroke-linecap": "round" }, svg);
        el("circle", { cx: sx(s.m), cy: y, r: 3.5, fill: col }, svg);
      });
      const hits = studies.filter((s) => s.hit).length;
      out.innerHTML = studies.length
        ? `<b>${hits} of ${studies.length}</b> intervals (${f(100 * hits / studies.length, 0)}%) captured the true mean. Target: ${Math.round(+lev.value * 100)}%.
           <br><span class="ix-note">Try: raise n and the intervals get narrower, but the capture rate stays about the same. Switch to 99% and the intervals get wider, so fewer miss.</span>`
        : "Click a button to run studies.";
    }
    b1.onclick = () => run(1); b20.onclick = () => run(20); br.onclick = () => { studies = []; draw(); };
    n.addEventListener("change", () => { studies = []; draw(); });
    lev.addEventListener("change", () => { studies = []; draw(); });
    draw();
  };

  /* 4. Normal distribution + z-scores (+ t overlay) ------------------- */
  W["normal"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Explore the normal curve and z-scores",
      "Adult resting heart rate is roughly normal. Set the population mean and SD, then pick a heart rate to see its z-score and how unusual it is.");
    const mu = slider(controls, "Mean (μ)", 60, 80, 1, 70, (v) => v + " bpm");
    const s = slider(controls, "SD (σ)", 4, 15, 0.5, 9, (v) => v + " bpm");
    const x = slider(controls, "Heart rate to check (x)", 35, 110, 1, 88, (v) => v + " bpm");
    const df = select(controls, "Compare with t-distribution", [["0", "off"], ["2", "df = 2"], ["5", "df = 5"], ["15", "df = 15"]], "0");
    function draw() {
      clear(svg);
      const M = +mu.value, S = +s.value, X = +x.value, z = (X - M) / S, D = +df.value;
      const sx = scale(30, 115, 40, 620), peak = normPdf(M, M, S), sy = scale(0, peak * 1.15, 262, 20);
      [[3, "#e3eefc"], [2, "#b6d5f8"], [1, "#6aabf1"]].forEach(([k, col]) =>
        area(svg, (v) => normPdf(v, M, S), Math.max(30, M - k * S), Math.min(115, M + k * S), sx, sy, { fill: col }));
      const tail = z >= 0 ? [X, 115] : [30, X];
      area(svg, (v) => normPdf(v, M, S), tail[0], tail[1], sx, sy, { fill: C.orange, opacity: 0.75 });
      if (D > 0) curve(svg, (v) => tPdf((v - M) / S, D) / S, 30, 115, sx, sy, { stroke: C.violet, "stroke-width": 2, "stroke-dasharray": "6 4" });
      curve(svg, (v) => normPdf(v, M, S), 30, 115, sx, sy, { stroke: C.ink, "stroke-width": 2 });
      el("line", { x1: sx(X), x2: sx(X), y1: 30, y2: 262, stroke: C.orange, "stroke-width": 2.5 }, svg);
      txt(svg, sx(X) + (z >= 0 ? 5 : -5), 40, `x = ${X}, z = ${f(z, 2)}`, { fill: C.ink, "font-weight": 600, "text-anchor": z >= 0 ? "start" : "end" });
      xAxis(svg, sx, 30, 115, 262, "Resting heart rate (bpm)");
      const tailP = z >= 0 ? 1 - normCdf(z) : normCdf(z);
      const pct = 100 * normCdf(z);
      out.innerHTML = `z = (x − μ) / σ = (${X} − ${M}) / ${S} = <b>${f(z, 2)}</b>.
        This heart rate is higher than <b>${f(pct, 1)}%</b> of the population. Orange tail area = ${f(tailP, 4)} (${f(100 * tailP, 1)}%).
        ${Math.abs(z) > 1.96 ? "<br><span class='ix-sig'>Beyond ±1.96 SD: in the most extreme 5% of values.</span>" : ""}
        ${D > 0 ? `<br><span class="ix-note">Dashed violet: t-distribution with df = ${D}, which has fatter tails. Extreme values are more likely under t, so small-sample tests need bigger test statistics to be significant.</span>` : ""}`;
    }
    [mu, s, x].forEach((i) => i.addEventListener("input", draw)); df.addEventListener("change", draw); draw();
  };

  /* 5. Two-sample t-test: signal vs noise ----------------------------- */
  W["two-sample"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Signal vs. noise in a two-sample t-test",
      "Fertilized vs. control tomato plants (fruit mass, g). Change the true difference, the spread within groups, and the sample size, then draw a new experiment.");
    const diff = slider(controls, "True difference in means", 0, 40, 1, 15, (v) => v + " g");
    const spr = slider(controls, "SD within groups", 5, 40, 1, 20, (v) => v + " g");
    const n = slider(controls, "Plants per group (n)", 3, 50, 1, 10);
    const b = button(controls, "New experiment");
    let A = [], B = [];
    function sample() {
      A = Array.from({ length: +n.value }, () => rnorm(150, +spr.value));
      B = Array.from({ length: +n.value }, () => rnorm(150 + +diff.value, +spr.value));
      draw();
    }
    function draw() {
      clear(svg);
      const all = [...A, ...B], lo = Math.min(60, ...all), hi = Math.max(250, ...all);
      const sx = scale(lo, hi, 140, 620);
      xAxis(svg, sx, lo, hi, 262, "Fruit mass (g)");
      [[A, "Control", C.blue, 85], [B, "Fertilized", C.orange, 185]].forEach(([d, lab, col, y]) => {
        txt(svg, 20, y + 4, lab, { fill: C.ink, "font-weight": 600 });
        d.forEach((v) => el("circle", { cx: sx(v), cy: y + (Math.random() - 0.5) * 30, r: 4.5, fill: col, opacity: 0.75 }, svg));
        const m = mean(d); el("line", { x1: sx(m), x2: sx(m), y1: y - 28, y2: y + 28, stroke: C.ink, "stroke-width": 3 }, svg);
      });
      const n1 = A.length, n2 = B.length, mA = mean(A), mB = mean(B);
      const sp2 = ((n1 - 1) * variance(A) + (n2 - 1) * variance(B)) / (n1 + n2 - 2);
      const se = Math.sqrt(sp2 * (1 / n1 + 1 / n2)), t = (mB - mA) / se, dfv = n1 + n2 - 2, p = tTwoTail(Math.abs(t), dfv);
      out.innerHTML = `Signal (difference in sample means) = <b>${f(mB - mA, 1)} g</b> &nbsp;÷&nbsp; Noise (standard error) = <b>${f(se, 1)} g</b>
        &nbsp;→&nbsp; <b>t = ${f(t, 2)}</b>, df = ${dfv}, ${fp(p)} &nbsp; ${verdict(p)}
        <br><span class="ix-note">Bigger differences, less spread, or larger samples all make t larger. Set the true difference to 0 and click "New experiment" many times: about 1 in 20 will still come out significant. Those are type I errors.</span>`;
    }
    [diff, spr, n].forEach((i) => i.addEventListener("change", sample)); b.onclick = sample; sample();
  };

  /* 6. ANOVA: between vs within --------------------------------------- */
  W["anova"] = function (root) {
    const { controls, svg, out } = frame(root,
      "ANOVA: between-group vs. within-group variation",
      "Days to clear an infection under three antibiotics. Spread the group means apart or add more patient-to-patient noise, and watch the F-ratio.");
    const sep = slider(controls, "Distance between group means", 0, 5, 0.25, 2, (v) => v + " days");
    const noise = slider(controls, "SD within groups", 0.5, 4, 0.25, 1.5, (v) => v + " days");
    const n = slider(controls, "Patients per group", 3, 20, 1, 6);
    const b = button(controls, "New patients");
    let G = [];
    const names = ["Drug A", "Drug B", "Drug C"];
    function sample() {
      const base = [10, 10 - +sep.value, 10 + +sep.value * 0.5];
      G = base.map((m) => Array.from({ length: +n.value }, () => rnorm(m, +noise.value)));
      draw();
    }
    function draw() {
      clear(svg);
      const all = G.flat(), gm = mean(all), lo = Math.floor(Math.min(...all, 2)), hi = Math.ceil(Math.max(...all, 18));
      const sy = scale(lo, hi, 262, 20);
      yAxis(svg, sy, lo, hi, 50, "Days to clear infection", { x2: 620 });
      el("line", { x1: 60, x2: 620, y1: sy(gm), y2: sy(gm), stroke: C.ink2, "stroke-dasharray": "5 4" }, svg);
      txt(svg, 618, sy(gm) - 5, "grand mean", { "text-anchor": "end", "font-size": 11 });
      G.forEach((g, i) => {
        const cx = 160 + i * 170, m = mean(g);
        g.forEach((v, j) => {
          const x = cx - 40 + (j / Math.max(1, g.length - 1)) * 80;
          el("line", { x1: x, x2: x, y1: sy(m), y2: sy(v), stroke: GROUP[i], opacity: 0.45 }, svg);
          el("circle", { cx: x, cy: sy(v), r: 4, fill: GROUP[i] }, svg);
        });
        el("line", { x1: cx - 50, x2: cx + 50, y1: sy(m), y2: sy(m), stroke: GROUP[i], "stroke-width": 3 }, svg);
        txt(svg, cx, 290, names[i], { "text-anchor": "middle", fill: C.ink, "font-weight": 600 });
      });
      const k = G.length, N = all.length;
      const ssb = sum(G.map((g) => g.length * (mean(g) - gm) ** 2));
      const ssw = sum(G.map((g) => sum(g.map((v) => (v - mean(g)) ** 2))));
      const msb = ssb / (k - 1), msw = ssw / (N - k), F = msb / msw, p = fUpper(F, k - 1, N - k);
      out.innerHTML = `<table class="ix-table"><tr><th>Source</th><th>df</th><th>SS</th><th>MS</th><th>F</th><th>P</th></tr>
        <tr><td>Between groups</td><td>${k - 1}</td><td>${f(ssb, 1)}</td><td>${f(msb, 2)}</td><td><b>${f(F, 2)}</b></td><td>${fp(p).replace("P = ", "").replace("P ", "")}</td></tr>
        <tr><td>Within groups</td><td>${N - k}</td><td>${f(ssw, 1)}</td><td>${f(msw, 2)}</td><td></td><td></td></tr></table>
        ${verdict(p)} &nbsp; R² = ${f(ssb / (ssb + ssw), 2)}
        <br><span class="ix-note">F compares how far the group means sit from the grand mean (between) with how far patients sit from their own group's mean (the thin lines, within). For the full guided version, open the ANOVA Explorer app.</span>`;
    }
    [sep, noise, n].forEach((i) => i.addEventListener("change", sample)); b.onclick = sample; sample();
  };

  /* 7. Correlation ---------------------------------------------------- */
  W["correlation"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Build a correlation",
      "Set the true correlation and sample size, then generate data. Try adding an outlier to see how much one point can change Pearson's r.");
    const r = slider(controls, "True correlation (ρ)", -1, 1, 0.05, 0.6, (v) => v.toFixed(2));
    const n = slider(controls, "Sample size (n)", 5, 200, 1, 30);
    const out1 = select(controls, "Outlier", [["0", "none"], ["1", "add one outlier"]], "0");
    const b = button(controls, "New sample");
    let X = [], Y = [];
    function sample() {
      const rho = Math.max(-0.999, Math.min(0.999, +r.value));
      X = []; Y = [];
      for (let i = 0; i < +n.value; i++) { const a = rnorm(), e = rnorm(); X.push(a); Y.push(rho * a + Math.sqrt(1 - rho * rho) * e); }
      if (out1.value === "1") { X.push(4.2); Y.push(rho >= 0 ? -3.8 : 3.8); }
      draw();
    }
    function draw() {
      clear(svg);
      const sx = scale(-4.5, 4.5, 200, 520), sy = scale(-4.5, 4.5, 280, 10);
      el("rect", { x: 200, y: 10, width: 320, height: 270, fill: "none", stroke: C.grid }, svg);
      txt(svg, 360, 297, "Coral cover (standardized)", { "text-anchor": "middle", fill: C.ink });
      txt(svg, 186, 145, "Fish species (std.)", { "text-anchor": "middle", fill: C.ink, transform: "rotate(-90 186 145)" });
      X.forEach((v, i) => el("circle", { cx: sx(Math.max(-4.4, Math.min(4.4, v))), cy: sy(Math.max(-4.4, Math.min(4.4, Y[i]))), r: out1.value === "1" && i === X.length - 1 ? 7 : 3.8, fill: out1.value === "1" && i === X.length - 1 ? C.orange : C.blue, opacity: 0.8 }, svg));
      const mx = mean(X), my = mean(Y);
      const rr = sum(X.map((v, i) => (v - mx) * (Y[i] - my))) / Math.sqrt(sum(X.map((v) => (v - mx) ** 2)) * sum(Y.map((v) => (v - my) ** 2)));
      const dfv = X.length - 2, t = rr * Math.sqrt(dfv / (1 - rr * rr)), p = tTwoTail(Math.abs(t), dfv);
      out.innerHTML = `Pearson <b>r = ${f(rr, 2)}</b>, r² = ${f(rr * rr, 2)} (${f(100 * rr * rr, 0)}% shared variation), df = ${dfv}, ${fp(p)} &nbsp; ${verdict(p)}
        <br><span class="ix-note">Try ρ = 0.15 with n = 200: significant, but r² is tiny. Then try ρ = 0.6 with n = 6: a strong relationship that often isn't significant. P depends on sample size; r² tells you strength.</span>`;
    }
    r.addEventListener("change", sample); n.addEventListener("change", sample); out1.addEventListener("change", sample); b.onclick = sample; sample();
  };

  /* 9. 2 x 2 contingency table calculator ----------------------------- */
  W["contingency"] = function (root) {
    const { controls, svg, out } = frame(root,
      "2 × 2 contingency table calculator",
      "Enter counts for any 2 × 2 study. Defaults are the sea star wasting survey. Try the antibiotic-resistance numbers (7, 3, 2, 10) to see when Fisher's exact test is needed.");
    const g = html("div", "ix-grid", controls);
    const head = ["", "Outcome yes", "Outcome no"];
    head.forEach((h) => html("div", "ix-gh", g, h));
    const cells = [];
    [["Group 1", 18, 32], ["Group 2", 6, 44]].forEach(([lab, y, nn]) => {
      html("div", "ix-gh", g, lab);
      [y, nn].forEach((v) => { const i = html("input", null, g); i.type = "number"; i.min = 0; i.value = v; cells.push(i); });
    });
    const presets = html("div", "ix-inputs", controls);
    const p1 = button(presets, "Sea stars (18, 32, 6, 44)"), p2 = button(presets, "MRSA isolates (7, 3, 2, 10)");
    const setv = (v) => { cells.forEach((c, i) => (c.value = v[i])); draw(); };
    p1.onclick = () => setv([18, 32, 6, 44]); p2.onclick = () => setv([7, 3, 2, 10]);
    function draw() {
      clear(svg); svg.setAttribute("viewBox", "0 0 640 150");
      const [a, b, c, d] = cells.map((i) => Math.max(0, Math.round(+i.value || 0)));
      const r1 = a + b, r2 = c + d, c1 = a + c, c2 = b + d, n = r1 + r2;
      if (!r1 || !r2 || !c1 || !c2) { out.innerHTML = "Every row and column needs at least one count."; return; }
      const E = [r1 * c1 / n, r1 * c2 / n, r2 * c1 / n, r2 * c2 / n], O = [a, b, c, d];
      const X2 = sum(O.map((o, i) => (o - E[i]) ** 2 / E[i])), pc = chiUpper(X2, 1), pf = fisherExact(a, b, c, d);
      const rk1 = a / r1, rk2 = c / r2, RR = rk1 / rk2, OR = (a * d) / (b * c), phi = Math.sqrt(X2 / n);
      const small = E.filter((e) => e < 5).length;
      [[rk1, "Group 1", 30], [rk2, "Group 2", 85]].forEach(([p, lab, y]) => {
        const sx = scale(0, 1, 110, 620);
        txt(svg, 100, y + 22, lab, { "text-anchor": "end", fill: C.ink, "font-weight": 600 });
        el("rect", { x: sx(0), y, width: sx(p) - sx(0), height: 36, fill: C.orange, rx: 3 }, svg);
        el("rect", { x: sx(p) + 2, y, width: Math.max(0, sx(1) - sx(p) - 2), height: 36, fill: C.light, rx: 3 }, svg);
        txt(svg, sx(0) + 6, y + 23, `yes ${f(100 * p, 0)}%`, { fill: C.ink, "font-size": 12 });
      });
      out.innerHTML = `<table class="ix-table"><tr><th></th><th>Outcome yes</th><th>Outcome no</th></tr>
        <tr><td>Group 1 expected</td><td>${f(E[0], 1)}</td><td>${f(E[1], 1)}</td></tr>
        <tr><td>Group 2 expected</td><td>${f(E[2], 1)}</td><td>${f(E[3], 1)}</td></tr></table>
        <b>Chi-square:</b> χ² = ${f(X2, 2)}, df = 1, ${fp(pc)} &nbsp; | &nbsp; <b>Fisher's exact:</b> ${fp(pf)}
        <br><b>Relative risk</b> = ${f(RR, 2)} &nbsp;·&nbsp; <b>Odds ratio</b> = ${Number.isFinite(OR) ? f(OR, 2) : "∞ (a zero cell)"} &nbsp;·&nbsp; <b>φ</b> = ${f(phi, 2)}
        <br>${small ? `<span class="ix-sig">${small} of 4 expected counts are below 5, so use Fisher's exact test.</span>` : `<span class="ix-ok">All expected counts ≥ 5, so chi-square is fine.</span>`}`;
    }
    cells.forEach((c) => c.addEventListener("input", draw)); draw();
  };

  /* ================================================================== */
  /* Extra distribution helpers                                         */
  /* ================================================================== */
  const tCdf = (t, df) => { const p = 0.5 * ibeta(df / (df + t * t), df / 2, 0.5); return t >= 0 ? 1 - p : p; };
  const chiCdf = (x, df) => (x <= 0 ? 0 : gammap(df / 2, x / 2));
  const fCdf = (x, d1, d2) => (x <= 0 ? 0 : 1 - fUpper(x, d1, d2));
  const chiPdf = (x, k) => x <= 0 ? 0 : Math.exp((k / 2 - 1) * Math.log(x) - x / 2 - (k / 2) * Math.log(2) - lgamma(k / 2));
  const fPdf = (x, d1, d2) => x <= 0 ? 0 : Math.exp(0.5 * (d1 * Math.log(d1 * x) + d2 * Math.log(d2) - (d1 + d2) * Math.log(d1 * x + d2)) - Math.log(x) - (lgamma(d1 / 2) + lgamma(d2 / 2) - lgamma((d1 + d2) / 2)));
  const binomPmf = (k, n, p) => Math.exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + k * Math.log(p) + (n - k) * Math.log(1 - p));
  const poisPmf = (k, l) => Math.exp(k * Math.log(l) - l - lgamma(k + 1));
  function invert(cdf, prob, lo, hi) { // find x with cdf(x) = prob
    for (let i = 0; i < 100; i++) { const mid = (lo + hi) / 2; cdf(mid) < prob ? (lo = mid) : (hi = mid); }
    return (lo + hi) / 2;
  }
  function histogram(svg, values, lo, hi, nb, sx, sy0, col) {
    const w = (hi - lo) / nb, counts = new Array(nb).fill(0);
    values.forEach((v) => { const i = Math.floor((v - lo) / w); if (i >= 0 && i < nb) counts[i]++; });
    return { counts, w };
  }

  /* 10. Distribution explorer ----------------------------------------- */
  W["dist-explorer"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Distribution explorer",
      "Pick a distribution, change its parameters, and move the cut-off to find the probability below it (orange).");
    const D = {
      binomial: { name: "Binomial", discrete: true, ex: "Number of female chicks in a brood of n, when each chick has probability p of being female.",
        params: [["n (trials)", 1, 40, 1, 10], ["p (probability of success)", 0.05, 0.95, 0.05, 0.5]],
        range: (a) => [0, a[0]], pmf: (k, a) => binomPmf(k, a[0], a[1]), mean: (a) => a[0] * a[1], vari: (a) => a[0] * a[1] * (1 - a[1]),
        note: "Two outcomes per trial, fixed n, independent trials. Symmetric when p = 0.5, skewed otherwise." },
      poisson: { name: "Poisson", discrete: true, ex: "Number of parasites per fish, colonies per plate, or mutations per genome when events are random and independent.",
        params: [["λ (mean count)", 0.2, 20, 0.1, 3]], range: (a) => [0, Math.ceil(a[0] + 5 * Math.sqrt(a[0]) + 3)],
        pmf: (k, a) => poisPmf(k, a[0]), mean: (a) => a[0], vari: (a) => a[0],
        note: "Mean = variance. Right-skewed when λ is small; looks increasingly normal as λ grows." },
      normal: { name: "Normal", ex: "Adult body length, blood pressure, enzyme activity in replicate assays.",
        params: [["μ (mean)", -5, 5, 0.5, 0], ["σ (standard deviation)", 0.5, 3, 0.1, 1]],
        range: (a) => [a[0] - 4 * a[1], a[0] + 4 * a[1]], pdf: (x, a) => normPdf(x, a[0], a[1]), cdf: (x, a) => normCdf((x - a[0]) / a[1]),
        mean: (a) => a[0], vari: (a) => a[1] ** 2, note: "Symmetric bell curve described completely by μ and σ. With μ = 0 and σ = 1 it is the standard normal (z) distribution." },
      t: { name: "t", ex: "The distribution of a sample mean (standardized) when σ is estimated from a small sample. Used in t-tests and CIs.",
        params: [["df (degrees of freedom)", 1, 60, 1, 5]], range: () => [-5, 5], pdf: (x, a) => tPdf(x, a[0]), cdf: (x, a) => tCdf(x, a[0]),
        mean: (a) => (a[0] > 1 ? 0 : NaN), vari: (a) => (a[0] > 2 ? a[0] / (a[0] - 2) : NaN), note: "Like the standard normal but with fatter tails. As df increases it approaches the normal." },
      chisq: { name: "Chi-square (χ²)", ex: "The reference distribution for chi-square tests of counts (goodness of fit, contingency tables).",
        params: [["df (degrees of freedom)", 1, 30, 1, 3]], range: (a) => [0, Math.max(10, a[0] + 5 * Math.sqrt(2 * a[0]))], pdf: (x, a) => chiPdf(x, a[0]), cdf: (x, a) => chiCdf(x, a[0]),
        mean: (a) => a[0], vari: (a) => 2 * a[0], note: "Always ≥ 0 and right-skewed. Its mean equals its df." },
      f: { name: "F", ex: "The reference distribution for ANOVA (the ratio of two variances).",
        params: [["df₁ (between groups)", 1, 20, 1, 2], ["df₂ (within groups)", 2, 60, 1, 12]], range: () => [0, 6],
        pdf: (x, a) => fPdf(x, a[0], a[1]), cdf: (x, a) => fCdf(x, a[0], a[1]),
        mean: (a) => (a[1] > 2 ? a[1] / (a[1] - 2) : NaN), vari: () => NaN, note: "A ratio of variances, so always ≥ 0 and right-skewed. Values near 1 mean the two variances are similar." },
      exponential: { name: "Exponential", ex: "Waiting time until the next event: time between nerve impulses, survival time of a radioactive tracer, time to next mutation.",
        params: [["rate (events per unit time)", 0.2, 3, 0.1, 1]], range: (a) => [0, 6 / a[0]],
        pdf: (x, a) => (x < 0 ? 0 : a[0] * Math.exp(-a[0] * x)), cdf: (x, a) => (x < 0 ? 0 : 1 - Math.exp(-a[0] * x)),
        mean: (a) => 1 / a[0], vari: (a) => 1 / a[0] ** 2, note: "Strongly right-skewed. Most waits are short; a few are very long." },
      uniform: { name: "Uniform (rectangular)", ex: "A null hypothesis that every value is equally likely, e.g., births equally likely in every month.",
        params: [["lower limit a", 0, 5, 0.5, 0], ["width (b − a)", 1, 10, 0.5, 5]], range: (a) => [a[0] - 1, a[0] + a[1] + 1],
        pdf: (x, a) => (x >= a[0] && x <= a[0] + a[1] ? 1 / a[1] : 0), cdf: (x, a) => Math.min(1, Math.max(0, (x - a[0]) / a[1])),
        mean: (a) => a[0] + a[1] / 2, vari: (a) => a[1] ** 2 / 12, note: "Flat: every value between a and b is equally likely." },
    };
    const pick = select(controls, "Distribution", Object.entries(D).map(([k, v]) => [k, v.name]), "normal");
    const pbox = html("div", "ix-inputs", controls);
    let sliders = [], cut;
    function build() {
      pbox.innerHTML = ""; const d = D[pick.value];
      sliders = d.params.map(([lab, mn, mx, st, v]) => slider(pbox, lab, mn, mx, st, v, (x) => (st < 1 ? (+x).toFixed(st < 0.1 ? 2 : 1) : x)));
      cut = slider(pbox, "Cut-off x", 0, 1000, 1, 500, () => "");
      sliders.concat([cut]).forEach((s) => s.addEventListener("input", draw));
      draw();
    }
    function draw() {
      clear(svg); const d = D[pick.value], a = sliders.map((s) => +s.value);
      const [lo, hi] = d.range(a), sx = scale(lo, hi, 50, 620);
      let x = lo + (hi - lo) * (+cut.value) / 1000;
      if (d.discrete) x = Math.round(x);
      cut.previousSibling.innerHTML = `Cut-off x: <b>${d.discrete ? x : f(x, 2)}</b>`;
      let ymax = 0, below = 0;
      if (d.discrete) {
        for (let k = lo; k <= hi; k++) { const p = d.pmf(k, a); ymax = Math.max(ymax, p); if (k <= x) below += p; }
        const sy = scale(0, ymax * 1.15, 262, 20), bw = Math.max(2, (sx(1) - sx(0)) * 0.7);
        yAxis(svg, sy, 0, ymax * 1.15, 50, "Probability", { x2: 625, fmt: (v) => v.toFixed(2) });
        for (let k = lo; k <= hi; k++) { const p = d.pmf(k, a); el("rect", { x: sx(k) - bw / 2, y: sy(p), width: bw, height: 262 - sy(p), fill: k <= x ? C.orange : C.blue, rx: 2 }, svg); }
        xAxis(svg, sx, lo, hi, 262, "Count (k)", { n: Math.min(10, hi - lo) });
      } else {
        const N = 300; for (let i = 0; i <= N; i++) { const v = d.pdf(lo + (hi - lo) * i / N, a); if (Number.isFinite(v)) ymax = Math.max(ymax, v); }
        ymax = Math.min(ymax, pick.value === "f" || pick.value === "chisq" ? Math.min(ymax, 1.2) : ymax);
        const sy = scale(0, ymax * 1.15, 262, 20), pdfc = (v) => Math.min(ymax * 1.15, d.pdf(v, a));
        yAxis(svg, sy, 0, ymax * 1.15, 50, "Density", { x2: 625, fmt: (v) => v.toFixed(2) });
        area(svg, pdfc, lo, Math.max(lo, Math.min(hi, x)), sx, sy, { fill: C.orange, opacity: 0.7 });
        curve(svg, pdfc, lo, hi, sx, sy, { stroke: C.ink, "stroke-width": 2 });
        el("line", { x1: sx(x), x2: sx(x), y1: 20, y2: 262, stroke: C.orange, "stroke-width": 2 }, svg);
        xAxis(svg, sx, lo, hi, 262, "x");
        below = d.cdf(x, a);
      }
      const m = d.mean(a), v = d.vari(a);
      out.innerHTML = `<b>${d.name}</b>: ${d.ex}<br>
        P(X ≤ ${d.discrete ? x : f(x, 2)}) = <b>${f(below, 4)}</b> &nbsp;·&nbsp; P(X > ${d.discrete ? x : f(x, 2)}) = <b>${f(1 - below, 4)}</b>
        &nbsp;·&nbsp; mean = ${f(m, 2)} &nbsp;·&nbsp; variance = ${Number.isFinite(v) ? f(v, 2) : "—"}
        <br><span class="ix-note">${d.note}</span>`;
    }
    pick.addEventListener("change", build); build();
  };

  /* 11. Central limit theorem ----------------------------------------- */
  W["clt"] = function (root) {
    const { controls, svg, out } = frame(root,
      "The central limit theorem in action",
      "Choose the shape of the population, then draw 2,000 random samples of size n. The histogram shows the 2,000 sample means. Watch it become bell-shaped as n grows, whatever the population looks like.");
    const POP = {
      skew: { name: "Right-skewed (parasites per host)", gen: () => -4 * Math.log(Math.random()), mu: 4, sd: 4, lo: 0, hi: 20 },
      uniform: { name: "Uniform (flat)", gen: () => Math.random() * 10, mu: 5, sd: 10 / Math.sqrt(12), lo: 0, hi: 10 },
      bimodal: { name: "Bimodal (two species mixed)", gen: () => (Math.random() < 0.5 ? rnorm(3, 1) : rnorm(9, 1)), mu: 6, sd: Math.sqrt(1 + 9), lo: -1, hi: 13 },
      normal: { name: "Normal", gen: () => rnorm(6, 2), mu: 6, sd: 2, lo: -1, hi: 13 },
    };
    const pop = select(controls, "Population shape", Object.entries(POP).map(([k, v]) => [k, v.name]), "skew");
    const n = slider(controls, "Sample size (n)", 1, 50, 1, 2);
    function draw() {
      clear(svg); const P = POP[pop.value], nn = +n.value;
      const indiv = Array.from({ length: 4000 }, P.gen), means = Array.from({ length: 2000 }, () => { let s = 0; for (let i = 0; i < nn; i++) s += P.gen(); return s / nn; });
      const sxL = scale(P.lo, P.hi, 40, 300), sxR = scale(P.lo, P.hi, 350, 625);
      const nb = 40;
      const draws = [[indiv, sxL, "Population (individuals)", C.light], [means, sxR, `Means of 2,000 samples (n = ${nn})`, C.blue]];
      draws.forEach(([vals, sx, title, col]) => {
        const { counts, w } = histogram(svg, vals, P.lo, P.hi, nb); const mx = Math.max(...counts);
        const sy = scale(0, mx * 1.1, 262, 40);
        counts.forEach((c, i) => el("rect", { x: sx(P.lo + i * w) + 0.5, y: sy(c), width: Math.max(1, sx(P.lo + (i + 1) * w) - sx(P.lo + i * w) - 1), height: 262 - sy(c), fill: col }, svg));
        xAxis(svg, sx, P.lo, P.hi, 262, "", { n: 4 });
        txt(svg, (sx(P.lo) + sx(P.hi)) / 2, 25, title, { "text-anchor": "middle", fill: C.ink, "font-weight": 600 });
        if (vals === means) {
          const se = P.sd / Math.sqrt(nn), area_ = vals.length * w;
          curve(svg, (v) => area_ * normPdf(v, P.mu, se), P.lo, P.hi, sx, (c) => sy(Math.min(c, mx * 1.1)), { stroke: C.orange, "stroke-width": 2 });
        }
      });
      const sdm = sd(means);
      out.innerHTML = `Mean of the sample means = <b>${f(mean(means), 2)}</b> (population mean μ = ${f(P.mu, 2)}).
        SD of the sample means = <b>${f(sdm, 2)}</b>; theory says σ/√n = ${f(P.sd, 2)}/√${nn} = <b>${f(P.sd / Math.sqrt(nn), 2)}</b>. That is the <b>standard error</b>.
        <br><span class="ix-note">Orange curve: the normal distribution the central limit theorem predicts. With n = 1 the means just copy the population. By n ≈ 30 they are close to normal even for the skewed and bimodal populations.</span>`;
    }
    pop.addEventListener("change", draw); n.addEventListener("change", draw); draw();
  };

  /* 12. Standard deviation step by step ------------------------------- */
  W["sd-steps"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Standard deviation, step by step",
      "Type in your own numbers separated by commas (default: heights of 6 bean seedlings in cm). The table shows every step of the calculation.");
    svg.parentNode.style.display = "none";
    const w = html("label", "ix-num", controls, "Data: ");
    const inp = html("input", null, w); inp.type = "text"; inp.value = "12.1, 14.3, 11.8, 15.0, 13.2, 12.6"; inp.style.width = "330px";
    function draw() {
      const x = inp.value.split(/[,\s;]+/).map(Number).filter((v) => Number.isFinite(v) && inp.value.trim() !== "");
      if (x.length < 2) { out.innerHTML = "Enter at least two numbers."; return; }
      const n = x.length, m = mean(x), dev = x.map((v) => v - m), sq = dev.map((d) => d * d), ss = sum(sq), s2 = ss / (n - 1), s = Math.sqrt(s2);
      const rows = x.map((v, i) => `<tr><td>${i + 1}</td><td>${v}</td><td>${f(dev[i], 3)}</td><td>${f(sq[i], 3)}</td></tr>`).join("");
      out.innerHTML = `<table class="ix-table"><tr><th>i</th><th>xᵢ</th><th>xᵢ − x̄</th><th>(xᵢ − x̄)²</th></tr>${rows}
        <tr><td><b>Σ</b></td><td><b>${f(sum(x), 2)}</b></td><td><b>${f(sum(dev), 3)}</b></td><td><b>${f(ss, 3)}</b></td></tr></table>
        <ol class="ix-steps">
        <li><b>Mean:</b> x̄ = Σx / n = ${f(sum(x), 2)} / ${n} = <b>${f(m, 3)}</b></li>
        <li><b>Deviations</b> from the mean always add to 0 (column 3), so we square them (column 4).</li>
        <li><b>Sum of squares:</b> SS = Σ(xᵢ − x̄)² = <b>${f(ss, 3)}</b></li>
        <li><b>Variance:</b> s² = SS / (n − 1) = ${f(ss, 3)} / ${n - 1} = <b>${f(s2, 3)}</b> <span class="ix-note">(divide by n − 1, the degrees of freedom, not n)</span></li>
        <li><b>Standard deviation:</b> s = √s² = <b>${f(s, 3)}</b></li>
        <li><b>Standard error:</b> SE = s / √n = ${f(s, 3)} / √${n} = <b>${f(s / Math.sqrt(n), 3)}</b></li>
        <li><b>Coefficient of variation:</b> CV = 100 × s / x̄ = <b>${f(100 * s / m, 1)}%</b></li></ol>`;
    }
    inp.addEventListener("input", draw); draw();
  };

  /* 13. Power and effect size ----------------------------------------- */
  W["power"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Power: will your study detect a real effect?",
      "Two groups of mice on different diets; the response is body mass gain (g). Gray curve: where the difference in sample means falls if there's no real effect (H₀). Blue curve: where it falls if the true effect is real. Power is the blue area beyond the critical lines.");
    const eff = slider(controls, "True difference (δ)", 0, 10, 0.5, 3, (v) => v + " g");
    const sdv = slider(controls, "SD within groups (σ)", 1, 12, 0.5, 5, (v) => v + " g");
    const n = slider(controls, "Mice per group (n)", 2, 100, 1, 15);
    const al = select(controls, "α", [["0.10", "0.10"], ["0.05", "0.05"], ["0.01", "0.01"]], "0.05");
    function draw() {
      clear(svg);
      const d = +eff.value, s = +sdv.value, nn = +n.value, a = +al.value;
      const se = s * Math.sqrt(2 / nn), zc = invert(normCdf, 1 - a / 2, 0, 6), crit = zc * se;
      const power = 1 - normCdf((crit - d) / se) + normCdf((-crit - d) / se);
      const lo = -4 * se, hi = Math.max(4 * se, d + 4 * se), sx = scale(lo, hi, 40, 620), top = normPdf(0, 0, se) * 1.15, sy = scale(0, top, 262, 20);
      area(svg, (v) => normPdf(v, d, se), crit, hi, sx, sy, { fill: C.blue, opacity: 0.35 });
      area(svg, (v) => normPdf(v, d, se), lo, -crit, sx, sy, { fill: C.blue, opacity: 0.35 });
      area(svg, (v) => normPdf(v, 0, se), crit, hi, sx, sy, { fill: C.red, opacity: 0.55 });
      area(svg, (v) => normPdf(v, 0, se), lo, -crit, sx, sy, { fill: C.red, opacity: 0.55 });
      curve(svg, (v) => normPdf(v, 0, se), lo, hi, sx, sy, { stroke: C.ink2, "stroke-width": 2 });
      curve(svg, (v) => normPdf(v, d, se), lo, hi, sx, sy, { stroke: C.blue, "stroke-width": 2.5 });
      [crit, -crit].forEach((c) => el("line", { x1: sx(c), x2: sx(c), y1: 20, y2: 262, stroke: C.ink, "stroke-dasharray": "5 4" }, svg));
      xAxis(svg, sx, lo, hi, 262, "Difference between sample means (g)");
      txt(svg, sx(0), 34, "H₀ true", { "text-anchor": "middle", fill: C.ink2, "font-weight": 600 });
      if (d > 0) txt(svg, sx(d), 50, "effect real", { "text-anchor": "middle", fill: C.blue, "font-weight": 600 });
      let need = null; for (let k = 2; k <= 2000; k++) { const se2 = s * Math.sqrt(2 / k), c2 = zc * se2; if (1 - normCdf((c2 - d) / se2) > 0.8) { need = k; break; } }
      out.innerHTML = `Effect size (Cohen's d) = δ / σ = ${f(d, 1)} / ${f(s, 1)} = <b>${f(d / s, 2)}</b>
        ${d / s >= 0.8 ? "(large)" : d / s >= 0.5 ? "(medium)" : d / s >= 0.2 ? "(small)" : "(very small)"} &nbsp;·&nbsp;
        <b>Power = ${f(100 * power, 0)}%</b> &nbsp;·&nbsp; type II error rate β = ${f(100 * (1 - power), 0)}% &nbsp;·&nbsp; type I error rate α = ${a}
        <br>${d > 0 ? (need ? `To reach 80% power you'd need about <b>${need} mice per group</b>.` : "80% power needs more than 2,000 per group.") : "With no real effect, the only 'significant' results are type I errors (red)."}
        <br><span class="ix-note">Red = α (false positives if H₀ is true). Blue shaded = power. Power rises with a bigger effect, less variation, a bigger sample, or a larger α. (Normal approximation.)</span>`;
    }
    [eff, sdv, n].forEach((i) => i.addEventListener("input", draw)); al.addEventListener("change", draw); draw();
  };

  /* 14. Test mechanics / table look-up --------------------------------- */
  W["test-mechanics"] = function (root) {
    const { controls, svg, out } = frame(root,
      "How a test turns a statistic into a P-value",
      "Choose the test distribution, its degrees of freedom, and your calculated test statistic. The plot shows the critical region (red) and your P-value (orange). This works as an exact replacement for a printed table.");
    const dist = select(controls, "Distribution", [["z", "z (standard normal)"], ["t", "t"], ["chisq", "χ² (chi-square)"], ["f", "F"]], "t");
    const tails = select(controls, "Tails", [["2", "two-tailed"], ["1", "one-tailed (upper)"]], "2");
    const al = select(controls, "α", [["0.10", "0.10"], ["0.05", "0.05"], ["0.01", "0.01"], ["0.001", "0.001"]], "0.05");
    const w2 = html("div", "ix-inputs", controls);
    const mk = (lab, v, step) => { const l = html("label", "ix-num", w2, lab + " "); const i = html("input", null, l); i.type = "number"; i.step = step; i.value = v; return [l, i]; };
    const [lstat, stat] = mk("Test statistic:", 2.31, "0.01"), [ldf1, df1] = mk("df:", 8, "1"), [ldf2, df2] = mk("df₂:", 12, "1");
    function draw() {
      clear(svg);
      const D = dist.value, a = +al.value, x = +stat.value, v1 = Math.max(1, Math.round(+df1.value || 1)), v2 = Math.max(1, Math.round(+df2.value || 1));
      const sym = D === "t" || D === "z";
      ldf1.style.display = D === "z" ? "none" : ""; ldf2.style.display = D === "f" ? "" : "none";
      ldf1.firstChild.textContent = D === "f" ? "df₁: " : "df: ";
      tails.disabled = !sym; if (!sym) tails.value = "1";
      const two = sym && tails.value === "2";
      const cdf = D === "z" ? normCdf : D === "t" ? (u) => tCdf(u, v1) : D === "chisq" ? (u) => chiCdf(u, v1) : (u) => fCdf(u, v1, v2);
      const pdf = D === "z" ? (u) => normPdf(u) : D === "t" ? (u) => tPdf(u, v1) : D === "chisq" ? (u) => chiPdf(u, v1) : (u) => fPdf(u, v1, v2);
      const crit = invert(cdf, 1 - (two ? a / 2 : a), sym ? 0 : 0, sym ? 60 : 500);
      const p = two ? 2 * (1 - cdf(Math.abs(x))) : 1 - cdf(x);
      const lo = sym ? -Math.max(4.5, Math.abs(x) + 0.5) : 0, hi = sym ? -lo : Math.max(crit * 1.6, x * 1.15, 5);
      const sx = scale(lo, hi, 45, 625);
      let ymax = 0; for (let i = 0; i <= 200; i++) { const v = pdf(lo + (hi - lo) * (i + 0.5) / 201); if (Number.isFinite(v)) ymax = Math.max(ymax, v); }
      ymax = Math.min(ymax, 1.2); const sy = scale(0, ymax * 1.15, 262, 20), pc = (u) => Math.min(ymax * 1.15, pdf(u));
      area(svg, pc, crit, hi, sx, sy, { fill: C.red, opacity: 0.35 }); if (two) area(svg, pc, lo, -crit, sx, sy, { fill: C.red, opacity: 0.35 });
      const ax = Math.abs(x);
      if (two) { area(svg, pc, ax, hi, sx, sy, { fill: C.orange, opacity: 0.8 }); area(svg, pc, lo, -ax, sx, sy, { fill: C.orange, opacity: 0.8 }); }
      else area(svg, pc, Math.max(lo, x), hi, sx, sy, { fill: C.orange, opacity: 0.8 });
      curve(svg, pc, lo + 1e-6, hi, sx, sy, { stroke: C.ink, "stroke-width": 2 });
      [crit].concat(two ? [-crit] : []).forEach((c) => el("line", { x1: sx(c), x2: sx(c), y1: 20, y2: 262, stroke: C.red, "stroke-dasharray": "5 4", "stroke-width": 1.5 }, svg));
      el("line", { x1: sx(x), x2: sx(x), y1: 20, y2: 262, stroke: C.orange, "stroke-width": 2.5 }, svg);
      txt(svg, sx(x) + (sx(x) > 470 ? -5 : 5), 32, `your statistic = ${x}`, { fill: C.ink, "font-weight": 600, "text-anchor": sx(x) > 470 ? "end" : "start" });
      xAxis(svg, sx, lo, hi, 262, D === "z" ? "z" : D === "t" ? "t" : D === "chisq" ? "χ²" : "F");
      const name = D === "z" ? "z" : D === "t" ? "t" : D === "chisq" ? "χ²" : "F";
      const dfTxt = D === "z" ? "" : D === "f" ? ` with df = (${v1}, ${v2})` : ` with df = ${v1}`;
      const beyond = two ? Math.abs(x) >= crit : x >= crit;
      out.innerHTML = `<b>Critical value</b> (α = ${a}, ${two ? "two-tailed" : "one-tailed"})${dfTxt}: ${name}<sub>crit</sub> = <b>${two ? "±" : ""}${f(crit, 3)}</b>
        &nbsp;·&nbsp; <b>Exact ${fp(p)}</b> &nbsp; ${verdict(p, a)}
        <br><span class="ix-note">Two equivalent ways to decide: (1) Is |${name}| beyond the critical value? ${beyond ? "Yes" : "No"}. (2) Is P smaller than α? ${p < a ? "Yes" : "No"}.
        A printed table only gives critical values, so with a table you'd conclude "P ${p < a ? "<" : ">"} ${a}"; software reports the exact P.</span>`;
    }
    [dist, tails, al].forEach((i) => i.addEventListener("change", draw)); [stat, df1, df2].forEach((i) => i.addEventListener("input", draw)); draw();
  };

  /* 15. Chi-square goodness of fit (k categories) --------------------- */
  W["chisq-gof"] = function (root) {
    const { controls, svg, out } = frame(root,
      "Chi-square goodness of fit",
      "Load an example or type your own categories, observed counts, and expected ratio (ratios don't need to add to anything: 3 and 1 means 3:1).");
    const PRE = {
      mendel: ["Mendel's peas (3:1)", [["Round", 5474, 3], ["Wrinkled", 1850, 1]]],
      dihybrid: ["Sweet pea F₂ (9:3:3:1)", [["Purple, long", 284, 9], ["Purple, round", 21, 3], ["Red, long", 21, 3], ["Red, round", 55, 1]]],
      candy: ["Candy colors in one bag (equal)", [["Red", 9, 1], ["Orange", 14, 1], ["Yellow", 8, 1], ["Green", 12, 1], ["Blue", 17, 1], ["Brown", 6, 1]]],
      sex: ["Sex ratio in a litter survey (1:1)", [["Female", 58, 1], ["Male", 42, 1]]],
    };
    const ps = select(controls, "Example", Object.entries(PRE).map(([k, v]) => [k, v[0]]), "mendel");
    const g = html("div", "ix-grid ix-grid3", controls);
    ["Category", "Observed", "Expected ratio"].forEach((h) => html("div", "ix-gh", g, h));
    const rows = [];
    for (let i = 0; i < 6; i++) {
      const r = [html("input", null, g), html("input", null, g), html("input", null, g)];
      r[0].type = "text"; r[1].type = "number"; r[2].type = "number"; r[1].min = 0; r[2].min = 0; r[2].step = "any";
      r.forEach((e) => e.addEventListener("input", draw)); rows.push(r);
    }
    function load() { const d = PRE[ps.value][1]; rows.forEach((r, i) => { const v = d[i] || ["", "", ""]; r[0].value = v[0]; r[1].value = v[1]; r[2].value = v[2]; }); draw(); }
    function draw() {
      clear(svg);
      const data = rows.map((r) => [r[0].value || "?", +r[1].value, +r[2].value]).filter((r) => r[1] > 0 || r[2] > 0);
      if (data.length < 2) { out.innerHTML = "Enter at least two categories."; return; }
      const N = sum(data.map((r) => r[1])), R = sum(data.map((r) => r[2]));
      if (!N || !R) { out.innerHTML = "Enter counts and ratios."; return; }
      const E = data.map((r) => N * r[2] / R), parts = data.map((r, i) => (r[1] - E[i]) ** 2 / E[i]);
      const X2 = sum(parts), df = data.length - 1, p = chiUpper(X2, df);
      const top = Math.max(...data.map((r) => r[1]), ...E) * 1.15, sy = scale(0, top, 250, 20), k = data.length, slot = 540 / k;
      yAxis(svg, sy, 0, top, 60, "Count", { x2: 620 });
      data.forEach((r, i) => {
        const cx = 85 + slot * (i + 0.5), bw = Math.min(40, slot * 0.36);
        el("rect", { x: cx - bw - 2, y: sy(E[i]), width: bw, height: 250 - sy(E[i]), fill: C.light, stroke: C.blue, "stroke-width": 1.5, rx: 3 }, svg);
        el("rect", { x: cx + 2, y: sy(r[1]), width: bw, height: 250 - sy(r[1]), fill: C.blue, rx: 3 }, svg);
        txt(svg, cx, 268, r[0].length > 14 ? r[0].slice(0, 13) + "…" : r[0], { "text-anchor": "middle", fill: C.ink, "font-size": 11 });
      });
      el("rect", { x: 480, y: 14, width: 12, height: 12, fill: C.light, stroke: C.blue }, svg); txt(svg, 498, 24, "Expected");
      el("rect", { x: 560, y: 14, width: 12, height: 12, fill: C.blue }, svg); txt(svg, 578, 24, "Observed");
      const minE = Math.min(...E), small = E.filter((e) => e < 5).length;
      out.innerHTML = `<table class="ix-table"><tr><th>Category</th><th>O</th><th>E</th><th>(O − E)² / E</th></tr>
        ${data.map((r, i) => `<tr><td>${r[0]}</td><td>${r[1]}</td><td>${f(E[i], 1)}</td><td>${f(parts[i], 3)}</td></tr>`).join("")}
        <tr><td><b>Total</b></td><td><b>${N}</b></td><td><b>${f(sum(E), 1)}</b></td><td><b>χ² = ${f(X2, 3)}</b></td></tr></table>
        df = ${data.length} categories − 1 = <b>${df}</b> &nbsp;·&nbsp; <b>${fp(p)}</b> &nbsp; ${verdict(p)}
        ${minE < 1 || small / data.length > 0.2 ? "<br><span class='ix-sig'>Expected counts are too small (some below 5). Combine categories or use an exact test.</span>" : ""}
        <br><span class="ix-note">Each row's (O − E)²/E shows how much that category contributes. Try doubling every observed count: the proportions don't change, but χ² doubles. That's why the test must use raw counts, never percentages.</span>`;
    }
    ps.addEventListener("change", load); load();
  };

  /* 16. Build-a-key test chooser -------------------------------------- */
  W["test-chooser"] = function (root) {
    const NODES = {
      goal: { q: "What is the goal of the analysis?", opts: [["describe", "Describe or summarize data (no hypothesis)"], ["diff", "Test for a difference (between groups, or vs. a value or theory)"], ["rel", "Test for a relationship or association between two variables"]] },
      describe: { q: "What kind of variable are you summarizing?", opts: [["R_desc_num", "A measurement (continuous or discrete numbers)"], ["R_desc_cat", "Categories (counts)"]] },
      diff: { q: "What kind of response data do you have?", opts: [["counts", "Counts of individuals in categories (frequencies)"], ["groups", "A measurement on each individual"]] },
      counts: { q: "What are the counts being compared with?", opts: [["R_gof", "An expected ratio or theory (e.g., 3:1, equal proportions)"], ["R_assoc_redirect", "The categories of a second variable (a two-way table)"]] },
      groups: { q: "How many groups (samples) are you comparing?", opts: [["one", "One sample vs. a known/reference value"], ["two", "Two groups"], ["three", "Three or more groups"]] },
      one: { q: "Are the data roughly normal (or n is large)?", opts: [["R_one_t", "Yes"], ["R_one_w", "No / unsure, small sample"]] },
      two: { q: "Are the two samples paired (the same individuals or matched units measured twice)?", opts: [["paired", "Yes, paired"], ["indep", "No, independent groups"]] },
      paired: { q: "Are the differences within pairs roughly normal?", opts: [["R_paired_t", "Yes"], ["R_wilcoxon", "No / unsure"]] },
      indep: { q: "Are both groups roughly normal?", opts: [["equalvar", "Yes"], ["R_mw", "No / unsure"]] },
      equalvar: { q: "Do the groups have similar variances (Levene's P > 0.05)?", opts: [["R_t", "Yes"], ["R_welch", "No"]] },
      three: { q: "Are the groups roughly normal with similar variances?", opts: [["R_anova", "Yes"], ["R_kw", "No / unsure"]] },
      rel: { q: "What kind of variables are they?", opts: [["cat2", "Both categorical (counts in a two-way table)"], ["num2", "Both measurements"]] },
      cat2: { q: "Are all expected counts large enough (none < 1, no more than 20% < 5)?", opts: [["R_chiassoc", "Yes"], ["R_fisher", "No"]] },
      num2: { q: "Is one variable a cause (often set by the researcher) and do you want to predict the other?", opts: [["R_reg", "Yes: predict y from x"], ["corr", "No: just measure association"]] },
      corr: { q: "Are both variables roughly normal with a linear relationship?", opts: [["R_pearson", "Yes"], ["R_spearman", "No / ranked / unsure"]] },
    };
    const R = {
      R_desc_num: ["Mean & SD (or median & IQR if skewed); histogram or box plot", "02-descriptive-statistics.html"],
      R_desc_cat: ["Counts & percentages; bar chart (or pie chart if unordered)", "05-graphical-summaries.html"],
      R_gof: ["Chi-square goodness-of-fit test (exact binomial test if small n, 2 categories)", "16-chi-square-gof.html"],
      R_assoc_redirect: ["Chi-square test of association (this is really a relationship question!)", "17-contingency-tables.html"],
      R_one_t: ["One-sample t-test", "10-how-tests-work.html"],
      R_one_w: ["Wilcoxon signed-rank test (one-sample) or sign test", "12-transformations-nonparametrics.html"],
      R_paired_t: ["Paired t-test", "11-two-sample-t-tests.html"],
      R_wilcoxon: ["Wilcoxon signed-rank test", "12-transformations-nonparametrics.html"],
      R_t: ["Independent-samples (Student's) t-test", "11-two-sample-t-tests.html"],
      R_welch: ["Welch's t-test", "11-two-sample-t-tests.html"],
      R_mw: ["Mann–Whitney U test (or a randomization test)", "12-transformations-nonparametrics.html"],
      R_anova: ["One-way ANOVA, then a post hoc test (e.g., Tukey) if significant", "13-one-way-anova.html"],
      R_kw: ["Kruskal–Wallis test, then Dunn's test if significant", "12-transformations-nonparametrics.html"],
      R_chiassoc: ["Chi-square test of association (+ Cramér's V or φ)", "17-contingency-tables.html"],
      R_fisher: ["Fisher's exact test", "17-contingency-tables.html"],
      R_reg: ["Simple linear regression (check residuals)", "15-linear-regression.html"],
      R_pearson: ["Pearson correlation", "14-correlation.html"],
      R_spearman: ["Spearman rank correlation (or Kendall's τ)", "14-correlation.html"],
    };
    const SC = [
      ["Body temperature was measured in 12 healthy adults (roughly normal). Is the mean different from 37.0 °C?", "R_one_t"],
      ["Resting heart rate of 15 patients was measured before and after a 6-week exercise program. The differences look normal.", "R_paired_t"],
      ["Wing length (normal, similar variances) was measured in 30 male and 30 female moths. Do the sexes differ?", "R_t"],
      ["Tumor volume was measured in treated and untreated mice. Both groups are strongly right-skewed with a few huge tumors.", "R_mw"],
      ["Grain mass was measured in five crop cultivars, 10 plants each. Data are normal with equal variances.", "R_anova"],
      ["Days to recovery were recorded for patients on three antibiotics. The data are skewed and one group is much more variable.", "R_kw"],
      ["An F₂ pea cross produced 705 purple- and 224 white-flowered plants. Does this fit Mendel's 3:1 ratio?", "R_gof"],
      ["Sea stars at warm and cool sites were scored as wasting or healthy (100 animals, all expected counts > 5).", "R_chiassoc"],
      ["Hospital vs. community bacterial isolates were scored resistant or susceptible: only 22 isolates in total, several expected counts < 5.", "R_fisher"],
      ["Researchers set water temperature at six levels and measured Daphnia heart rate, to predict heart rate from temperature.", "R_reg"],
      ["Leg-bone length was measured in both members of six penguin pairs (both normal). Is the size of partners associated?", "R_pearson"],
      ["Two judges ranked 10 dog-show entrants. Do the judges' rankings agree?", "R_spearman"],
      ["Mean blood glucose of 40 people was measured with two meters, each person tested with both. Differences are skewed with outliers.", "R_wilcoxon"],
      ["Body mass of 8 lizards from an island and 25 from the mainland: both normal, but the island group is far more variable (Levene's P = 0.002).", "R_welch"],
      ["You want to summarize the lengths of 200 trout for the first figure of your poster. The data are roughly symmetric.", "R_desc_num"],
      ["Coral cover (%) and fish species richness were recorded at 40 reef sites. Coral cover is very skewed. Are they associated?", "R_spearman"],
    ];
    // path to each result
    function pathTo(target) {
      const walk = (id, trail) => {
        if (id === target) return trail; if (!NODES[id]) return null;
        for (const [nx] of NODES[id].opts) { const r = walk(nx, trail.concat([[id, nx]])); if (r) return r; }
        return null;
      };
      return walk("goal", []);
    }
    html("div", "ix-title", root, "Build your own decision key");
    html("div", "ix-hint", root, "Work through the questions one at a time to build the branch of the key that fits a study. In <b>Practice</b> mode you get a biology scenario and feedback on each choice. In <b>My data</b> mode, answer the questions for your own project.");
    const controls = html("div", "ix-controls", root);
    const mode = select(controls, "Mode", [["practice", "Practice with scenarios"], ["free", "My data (free explore)"]], "practice");
    const nextB = button(controls, "New scenario"), resetB = button(controls, "Start over");
    const score = html("span", "ix-note", controls, "");
    const scen = html("div", "ix-scenario", root);
    const tree = html("div", "ix-tree", root);
    const qbox = html("div", "ix-qbox", root);
    let cur, trail, scIdx = -1, correctPath, mistakes, done = 0, firstTry = 0;
    function newScenario() {
      let i; do { i = Math.floor(Math.random() * SC.length); } while (i === scIdx && SC.length > 1); scIdx = i;
      correctPath = pathTo(SC[i][1]); reset();
    }
    function reset() { cur = "goal"; trail = []; mistakes = 0; render(); }
    function render() {
      const practice = mode.value === "practice";
      nextB.style.display = practice ? "" : "none";
      scen.innerHTML = practice ? `<b>Scenario:</b> ${SC[scIdx][0]}` : "<b>Your study:</b> answer each question for your own data.";
      tree.innerHTML = trail.length ? trail.map(([id, ch], k) => `<div class="ix-node" style="margin-left:${k * 18}px"><span class="ix-q">${NODES[id].q}</span><br><span class="ix-a">→ ${NODES[id].opts.find((o) => o[0] === ch)[1]}</span></div>`).join("") : "<span class='ix-note'>Your branch of the key will grow here.</span>";
      qbox.innerHTML = "";
      if (R[cur]) {
        const [name, href] = R[cur];
        html("div", "ix-result", qbox, `<span class="ix-ok">✔ Test:</span> <b>${name}</b> &nbsp; <a href="${href}">Read the chapter →</a>
          ${practice ? `<br><span class="ix-note">${mistakes === 0 ? "Perfect, no wrong turns!" : `${mistakes} wrong turn${mistakes > 1 ? "s" : ""} along the way.`} Click "New scenario" for another.</span>` : ""}`);
        return;
      }
      const node = NODES[cur];
      html("div", "ix-qtext", qbox, `<b>Q${trail.length + 1}.</b> ${node.q}`);
      const fb = html("div", "ix-feedback", qbox, "");
      const opts = html("div", "ix-opts", qbox);
      node.opts.forEach(([nx, label]) => {
        const b = button(opts, label); b.classList.add("ix-opt");
        b.onclick = () => {
          if (practice) {
            const want = correctPath[trail.length][1];
            if (nx !== want) { mistakes++; b.classList.add("ix-wrong"); fb.innerHTML = `<span class="ix-sig">Not quite.</span> Re-read the scenario: ${hint(cur)}`; return; }
          }
          trail.push([cur, nx]); cur = nx;
          if (practice && R[cur]) { done++; if (mistakes === 0) firstTry++; score.textContent = `Scenarios solved: ${done} (${firstTry} with no wrong turns)`; }
          render();
        };
      });
    }
    function hint(id) {
      return {
        goal: "is the question about a difference, a relationship, or just describing?",
        diff: "is each individual measured, or just counted into a category?",
        counts: "where do the expected values come from?",
        groups: "count the groups being compared.",
        one: "what does the scenario say about the shape of the data?",
        two: "are the same individuals (or matched units) measured twice?",
        paired: "look at what the scenario says about the differences.",
        indep: "look for words like normal, skewed, or outliers.",
        equalvar: "what does the scenario say about variability?",
        three: "check the scenario for normality and variance clues.",
        rel: "are the variables categories or measurements?",
        cat2: "check the expected counts mentioned.",
        num2: "did the researcher set one variable, and is prediction the goal?",
        corr: "ranks, skew, or outliers point away from Pearson.",
        describe: "is the variable measured or categorical?",
      }[id] || "think about the design.";
    }
    nextB.onclick = newScenario; resetB.onclick = reset;
    mode.addEventListener("change", () => (mode.value === "practice" ? newScenario() : reset()));
    newScenario();
  };

  /* 17. Degrees of freedom: the "locked value" demo ------------------- */
  W["df-demo"] = function (root) {
    html("div", "ix-title", root, "Feel the degrees of freedom");
    html("div", "ix-hint", root, "Choose a constraint. You can change the white boxes freely; the gray boxes are <b>locked</b> because the constraint forces their values. The number of boxes you're free to choose is the degrees of freedom.");
    const controls = html("div", "ix-controls", root);
    const mode = select(controls, "Constraint", [["mean", "A sample mean is fixed (one-sample t)"], ["table", "A contingency table's row and column totals are fixed (chi-square)"]], "mean");
    const nSel = select(controls, "Sample size n", [["3", "3"], ["4", "4"], ["5", "5"], ["6", "6"]], "4");
    const tSel = select(controls, "Table size", [["2x2", "2 × 2"], ["2x3", "2 × 3"], ["2x4", "2 × 4"], ["3x3", "3 × 3"]], "2x3");
    const body = html("div", "ix-dfbody", root);
    const out = html("div", "ix-readout", root);
    function drawMean() {
      nSel.parentNode.style.display = ""; tSel.parentNode.style.display = "none";
      const n = +nSel.value, M = 10;
      body.innerHTML = `<div class="ix-note" style="margin:.3rem 0">Seedling heights (cm). The sample mean must stay at <b>x̄ = ${M} cm</b>, so the heights must add up to ${n} × ${M} = <b>${n * M} cm</b>.</div>`;
      const row = html("div", "ix-dfrow", body);
      const ins = [];
      for (let i = 0; i < n; i++) {
        const cell = html("label", "ix-dfcell", row, `<span>Seedling ${i + 1}</span>`);
        const inp = html("input", null, cell); inp.type = "number"; inp.step = "0.5";
        if (i < n - 1) { inp.value = [8, 11, 12, 9, 10.5][i]; inp.addEventListener("input", update); }
        else { inp.readOnly = true; inp.className = "ix-locked"; }
        ins.push(inp);
      }
      function update() {
        const free = ins.slice(0, n - 1).map((i) => +i.value || 0), last = n * M - sum(free);
        ins[n - 1].value = +last.toFixed(2);
        out.innerHTML = `You chose ${n - 1} values freely. Seedling ${n} is forced to be <b>${f(last, 1)} cm</b> (${n * M} − ${f(sum(free), 1)}).
          <br><b>Free values = n − 1 = ${n} − 1 = ${n - 1} degrees of freedom.</b> Estimating the mean from the data used up one of them.
          ${last < 0 ? "<br><span class='ix-sig'>A negative height! The constraint still forces the value, even if it isn't biologically possible.</span>" : ""}`;
      }
      update();
    }
    function drawTable() {
      nSel.parentNode.style.display = "none"; tSel.parentNode.style.display = "";
      const [r, c] = tSel.value.split("x").map(Number);
      const rowT = { 2: [30, 20], 3: [20, 20, 20] }[r], colT = { 2: [25, 25], 3: { 2: [20, 15, 15], 3: [25, 15, 20] }[r] || [20, 15, 15], 4: [15, 10, 15, 10] }[c];
      const colTot = c === 3 && r === 3 ? [25, 15, 20] : colT;
      const start = [[9, 6, 8, 4], [7, 5, 6, 5], [6, 3, 5, 4]];
      body.innerHTML = `<div class="ix-note" style="margin:.3rem 0">Counts of sea stars by site (rows) and condition (columns). The <b>row totals and column totals are fixed</b> by the data, just as they are when chi-square calculates expected counts.</div>`;
      const tbl = html("table", "ix-dftable", body);
      const cells = [];
      const hdr = html("tr", null, tbl); html("th", null, hdr, "");
      for (let j = 0; j < c; j++) html("th", null, hdr, `Cond. ${j + 1}`); html("th", null, hdr, "Row total");
      for (let i = 0; i < r; i++) {
        const tr = html("tr", null, tbl); html("th", null, tr, `Site ${i + 1}`); cells.push([]);
        for (let j = 0; j < c; j++) {
          const td = html("td", null, tr), inp = html("input", null, td); inp.type = "number"; inp.min = 0;
          if (i < r - 1 && j < c - 1) { inp.value = start[i][j]; inp.addEventListener("input", update); }
          else { inp.readOnly = true; inp.className = "ix-locked"; }
          cells[i].push(inp);
        }
        html("td", "ix-tot", tr, rowT[i]);
      }
      const ft = html("tr", null, tbl); html("th", null, ft, "Column total");
      colTot.forEach((v) => html("td", "ix-tot", ft, v)); html("td", "ix-tot", ft, sum(rowT));
      function update() {
        let neg = false;
        for (let i = 0; i < r - 1; i++) { const free = sum(cells[i].slice(0, c - 1).map((x) => +x.value || 0)); cells[i][c - 1].value = rowT[i] - free; if (rowT[i] - free < 0) neg = true; }
        for (let j = 0; j < c; j++) { const above = sum(cells.slice(0, r - 1).map((row) => +row[j].value || 0)); cells[r - 1][j].value = colTot[j] - above; if (colTot[j] - above < 0) neg = true; }
        const df = (r - 1) * (c - 1);
        out.innerHTML = `You can choose ${(r - 1)} × ${(c - 1)} = ${df} cell${df > 1 ? "s" : ""} freely; every gray cell is then forced by the totals.
          <br><b>df = (rows − 1) × (columns − 1) = (${r} − 1) × (${c} − 1) = ${df}.</b> Note that df depends on the size of the table, not on how many sea stars were counted.
          ${neg ? "<br><span class='ix-sig'>A negative count: those free choices aren't compatible with the totals. Try smaller numbers.</span>" : ""}`;
      }
      update();
    }
    function draw() { mode.value === "mean" ? drawMean() : drawTable(); }
    mode.addEventListener("change", draw); nSel.addEventListener("change", draw); tSel.addEventListener("change", draw); draw();
  };

  /* 18. Degrees of freedom practice ----------------------------------- */
  W["df-practice"] = function (root) {
    const Q = [
      ["One-sample t-test: the body temperatures of 12 adults are compared with 37.0 °C.", [11], "df = n − 1 = 12 − 1 = 11."],
      ["Paired t-test: 15 patients have resting heart rate measured before and after an exercise program (30 measurements in total).", [14], "Paired tests use the number of PAIRS: df = 15 − 1 = 14, not 30 − 1."],
      ["Independent-samples (Student's) t-test: 10 control and 12 fertilized tomato plants.", [20], "df = n₁ + n₂ − 2 = 10 + 12 − 2 = 20 (one mean estimated per group)."],
      ["One-way ANOVA: 4 antibiotics, 6 patients each. What is the BETWEEN-groups df?", [3], "Between-groups df = k − 1 = 4 − 1 = 3."],
      ["One-way ANOVA: 4 antibiotics, 6 patients each. What is the WITHIN-groups (residual) df?", [20], "Within-groups df = N − k = 24 − 4 = 20."],
      ["One-way ANOVA: 3 cultivars with 5, 6, and 7 plants. What is the TOTAL df?", [17], "Total df = N − 1 = 18 − 1 = 17 (and it equals between 2 + within 15)."],
      ["Pearson correlation: leg-bone length in both members of 9 penguin pairs.", [7], "Correlation uses the number of pairs: df = n − 2 = 9 − 2 = 7."],
      ["Simple linear regression: heart rate measured in 30 Daphnia at set temperatures. What is the residual df?", [28], "Residual df = n − 2 = 30 − 2 = 28 (the line estimates an intercept and a slope)."],
      ["Chi-square goodness of fit: 929 F₂ pea plants classified into 2 phenotypes (testing 3:1).", [1], "GOF df = number of categories − 1 = 2 − 1 = 1. The 929 plants don't matter for df."],
      ["Chi-square goodness of fit: candy colors in 6 categories, compared with the company's stated proportions.", [5], "df = 6 − 1 = 5."],
      ["Chi-square goodness of fit: lice counts in 5 categories (0, 1, 2, 3, 4+), compared with a Poisson whose mean was estimated from the same data.", [3], "df = categories − 1 − parameters estimated = 5 − 1 − 1 = 3."],
      ["Chi-square test of association: 3 habitats × 4 bird species (a 3 × 4 table).", [6], "df = (rows − 1)(columns − 1) = 2 × 3 = 6."],
      ["Chi-square test of association: vaccinated / not vaccinated × infected / not infected, 500 people.", [1], "A 2 × 2 table always has df = (2 − 1)(2 − 1) = 1, however many people were counted."],
      ["Kruskal–Wallis test: 5 groups of skewed data, 8 per group.", [4], "Kruskal–Wallis is compared with χ² on k − 1 = 5 − 1 = 4 df."],
    ];
    html("div", "ix-title", root, "Practice: which degrees of freedom?");
    html("div", "ix-hint", root, "Read the study, type the degrees of freedom, and check your answer.");
    const box = html("div", "ix-qbox", root);
    const controls = html("div", "ix-controls", root);
    const nextB = button(controls, "Next question");
    const sc = html("span", "ix-note", controls, "");
    let i = -1, right = 0, tried = 0, order = [];
    function next() {
      if (!order.length) order = Q.map((_, k) => k).sort(() => Math.random() - 0.5);
      i = order.pop(); const [q] = Q[i];
      box.innerHTML = "";
      html("div", "ix-qtext", box, `<b>Study:</b> ${q}`);
      const row = html("div", "ix-inputs", box);
      const l = html("label", "ix-num", row, "df = "); const inp = html("input", null, l); inp.type = "number"; inp.min = 0;
      const chk = button(row, "Check");
      const fb = html("div", "ix-feedback", box, "");
      let done = false;
      const check = () => {
        if (inp.value === "") return;
        const ok = Q[i][1].includes(+inp.value);
        if (!done) { tried++; if (ok) right++; done = true; }
        fb.innerHTML = ok ? `<span class="ix-ok">✔ Correct.</span> ${Q[i][2]}` : `<span class="ix-sig">Not quite.</span> ${Q[i][2]}`;
        sc.textContent = `Score: ${right} / ${tried}`;
      };
      chk.onclick = check; inp.addEventListener("keydown", (e) => { if (e.key === "Enter") check(); });
    }
    nextB.onclick = next; next();
  };

  /* ------------------------------------------------------------------ */
  function init() {
    document.querySelectorAll(".ix[data-ix]").forEach((root) => {
      const fn = W[root.dataset.ix];
      if (fn && !root.dataset.ready) { root.dataset.ready = "1"; try { fn(root); } catch (e) { root.textContent = "Interactive failed to load: " + e.message; } }
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
  window.BIOSTATS = { tTwoTail, fUpper, chiUpper, tCrit, fisherExact, normCdf, tCdf, chiCdf, fCdf, chiPdf, fPdf, binomPmf, poisPmf, invert }; // exposed for testing
})();
