// Small SVG chart helpers: one tooltip, columns, segmented bar, stick spectrum, meter.
// Colours come from CSS custom properties so the palette lives in one place (style.css).
(() => {
const NS = "http://www.w3.org/2000/svg";
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const fmt = (n) => (n >= 10000 ? (n / 1000).toFixed(n >= 100000 ? 0 : 1) + "K" : n.toLocaleString());

const Tip = (() => {
  const el = document.createElement("div");
  el.className = "tip";
  el.setAttribute("role", "status");
  document.body.appendChild(el);
  return {
    show(html, x, y) {
      el.innerHTML = html;
      el.style.opacity = 1;
      const r = el.getBoundingClientRect();
      const left = Math.min(window.innerWidth - r.width - 12, Math.max(12, x - r.width / 2));
      el.style.transform = `translate(${left}px, ${Math.max(12, y - r.height - 14)}px)`;
    },
    hide() { el.style.opacity = 0; },
  };
})();

function svg(w, h, cls) {
  const s = document.createElementNS(NS, "svg");
  s.setAttribute("viewBox", `0 0 ${w} ${h}`);
  s.setAttribute("width", "100%");
  s.setAttribute("height", h);
  s.setAttribute("preserveAspectRatio", "none");
  if (cls) s.setAttribute("class", cls);
  return s;
}
function el(tag, attrs, parent) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (parent) parent.appendChild(e);
  return e;
}
// rect with 4px rounded top, square at the baseline
function colPath(x, y, w, h, r = 4) {
  r = Math.min(r, w / 2, h);
  return `M${x},${y + h}V${y + r}Q${x},${y} ${x + r},${y}H${x + w - r}Q${x + w},${y} ${x + w},${y + r}V${y + h}Z`;
}
function bindTip(node, html) {
  node.setAttribute("tabindex", "0");
  const on = (e) => {
    const r = node.getBoundingClientRect();
    Tip.show(html, e.clientX ?? r.left + r.width / 2, e.clientY ?? r.top);
    node.classList.add("hot");
  };
  node.addEventListener("pointermove", on);
  node.addEventListener("focus", () => { const r = node.getBoundingClientRect(); Tip.show(html, r.left + r.width / 2, r.top); node.classList.add("hot"); });
  const off = () => { Tip.hide(); node.classList.remove("hot"); };
  node.addEventListener("pointerleave", off);
  node.addEventListener("blur", off);
}

// Columns: [{label, value, tip}] -> single-series histogram with a hairline baseline.
function columns(host, data, { height = 120, unit = "" } = {}) {
  host.innerHTML = "";
  const W = host.clientWidth || 300, padB = 18, padT = 14;
  const s = svg(W, height, "chart");
  const max = Math.max(1, ...data.map((d) => d.value));
  const band = W / data.length, bw = Math.min(24, band - 2);
  el("line", { x1: 0, x2: W, y1: height - padB + 0.5, y2: height - padB + 0.5, class: "axis" }, s);
  data.forEach((d, i) => {
    const h = (d.value / max) * (height - padB - padT);
    const x = i * band + (band - bw) / 2, y = height - padB - h;
    const g = el("g", { class: "mark" }, s);
    el("rect", { x: i * band, y: 0, width: band, height: height - padB, fill: "transparent" }, g);
    if (h > 0) el("path", { d: colPath(x, y, bw, h), fill: css("--series-1") }, g);
    bindTip(g, d.tip || `<b>${d.label}</b><span>${fmt(d.value)}${unit}</span>`);
    g.setAttribute("aria-label", `${d.label}: ${d.value}${unit}`);
  });
  // first / middle / last tick labels only
  [0, Math.floor(data.length / 2), data.length - 1].forEach((i) => {
    const t = el("text", { x: i * band + band / 2, y: height - 4, class: "tick", "text-anchor": "middle" }, s);
    t.textContent = data[i].label;
  });
  // label the tallest column
  const top = data.reduce((a, d, i) => (d.value > data[a].value ? i : a), 0);
  const tl = el("text", { x: top * band + band / 2, y: height - padB - (data[top].value / max) * (height - padB - padT) - 4, class: "val", "text-anchor": "middle" }, s);
  tl.textContent = fmt(data[top].value);
  host.appendChild(s);
}

// Segmented bar: [{label, value, color, onClick?}] with 2px surface gaps and a legend underneath.
function segbar(host, parts, { height = 14 } = {}) {
  host.innerHTML = "";
  const total = parts.reduce((a, p) => a + p.value, 0) || 1;
  const bar = document.createElement("div");
  bar.className = "segbar";
  bar.style.height = height + "px";
  parts.filter((p) => p.value > 0).forEach((p) => {
    const seg = document.createElement("div");
    seg.className = "seg";
    seg.style.flex = p.value;
    seg.style.background = p.color;
    bindTip(seg, `<b>${p.label}</b><span>${fmt(p.value)} · ${Math.round((100 * p.value) / total)}%</span>`);
    if (p.onClick) { seg.style.cursor = "pointer"; seg.onclick = p.onClick; }
    bar.appendChild(seg);
  });
  const legend = document.createElement("div");
  legend.className = "legend";
  legend.innerHTML = parts.map((p) => `<span><i style="background:${p.color}"></i>${p.icon || ""}${p.label} <b>${fmt(p.value)}</b></span>`).join("");
  host.append(bar, legend);
}

// Stick spectrum: peaks [{mz, int}] -> 2px sticks from a baseline; top-k labelled; hover syncs via onHover(k).
function sticks(host, peaks, { height = 220, labelTop = 5, onHover } = {}) {
  host.innerHTML = "";
  if (!peaks.length) { host.innerHTML = '<div class="empty small">No peaks to plot</div>'; return { highlight() {} }; }
  const W = host.clientWidth || 600, padL = 34, padR = 12, padT = 22, padB = 24;
  const s = svg(W, height, "chart");
  const lo = Math.min(...peaks.map((p) => p.mz)), hi = Math.max(...peaks.map((p) => p.mz));
  const span = Math.max(1, hi - lo), x0 = lo - span * 0.04, x1 = hi + span * 0.04;
  const X = (mz) => padL + ((mz - x0) / (x1 - x0)) * (W - padL - padR);
  const Y = (v) => height - padB - v * (height - padB - padT);
  [0, 0.5, 1].forEach((v) => {
    el("line", { x1: padL, x2: W - padR, y1: Y(v) + 0.5, y2: Y(v) + 0.5, class: v ? "grid" : "axis" }, s);
    const t = el("text", { x: padL - 6, y: Y(v) + 3, class: "tick", "text-anchor": "end" }, s);
    t.textContent = Math.round(v * 100);
  });
  const step = niceStep(x1 - x0);
  for (let m = Math.ceil(x0 / step) * step; m <= x1; m += step) {
    const t = el("text", { x: X(m), y: height - 6, class: "tick", "text-anchor": "middle" }, s);
    t.textContent = m;
  }
  const lines = peaks.map((p, k) => {
    const g = el("g", { class: "stick" }, s);
    el("rect", { x: X(p.mz) - 5, y: padT - 8, width: 10, height: height - padB - padT + 8, fill: "transparent" }, g);
    const ln = el("line", { x1: X(p.mz), x2: X(p.mz), y1: Y(0), y2: Y(p.int), stroke: css("--series-1"), "stroke-width": 2, "stroke-linecap": "round" }, g);
    const dot = el("circle", { cx: X(p.mz), cy: Y(p.int), r: 4, fill: css("--series-1"), stroke: css("--surface"), "stroke-width": 2, opacity: 0 }, g);
    g.addEventListener("pointerenter", () => onHover && onHover(k));
    g.addEventListener("pointerleave", () => onHover && onHover(-1));
    bindTip(g, `<b>m/z ${p.mz.toFixed(4)}</b><span>intensity ${(p.int * 100).toFixed(1)}%</span>`);
    return { ln, dot };
  });
  // direct labels on the tallest few, skipping ones that would collide
  const placed = [];
  [...peaks.keys()].sort((a, b) => peaks[b].int - peaks[a].int).slice(0, labelTop).forEach((k) => {
    const x = X(peaks[k].mz);
    if (placed.some((px) => Math.abs(px - x) < 48)) return;
    placed.push(x);
    const t = el("text", { x, y: Y(peaks[k].int) - 7, class: "val", "text-anchor": "middle" }, s);
    t.textContent = peaks[k].mz.toFixed(2);
  });
  host.appendChild(s);
  return {
    highlight(k) {
      lines.forEach(({ ln, dot }, i) => {
        ln.setAttribute("stroke", i === k ? css("--series-1-strong") : css("--series-1"));
        ln.setAttribute("opacity", k < 0 || i === k ? 1 : 0.35);
        dot.setAttribute("opacity", i === k ? 1 : 0);
      });
    },
  };
}
function niceStep(range) {
  const raw = range / 6, p = Math.pow(10, Math.floor(Math.log10(raw)));
  return [1, 2, 5, 10].map((m) => m * p).find((s) => s >= raw);
}

// Meter: value 0..1 in a series colour, track a lighter step of the same hue.
function meter(value, color, track, width) {
  const w = width ? `width:${width}px;` : "";
  return `<span class="meter${width ? " inline" : ""}" style="${w}background:${track}"><span style="width:${Math.max(2, value * 100)}%;background:${color}"></span></span>`;
}

// Arc gauge (240° sweep): fraction 0..1, single hue, track a lighter step of the same hue.
function gauge(fraction, { size = 112, label = "", sub = "" } = {}) {
  const r = size / 2 - 9, cx = size / 2, cy = size / 2 + 4, a0 = 150, sweep = 240;
  const pt = (deg) => [cx + r * Math.cos((deg * Math.PI) / 180), cy + r * Math.sin((deg * Math.PI) / 180)];
  const arc = (from, to) => {
    const [x1, y1] = pt(from), [x2, y2] = pt(to);
    return `M${x1},${y1} A${r},${r} 0 ${to - from > 180 ? 1 : 0} 1 ${x2},${y2}`;
  };
  const f = Math.max(0, Math.min(1, fraction));
  const [kx, ky] = pt(a0 + sweep * f);
  return `<svg class="gauge" width="${size}" height="${size}" viewBox="0 0 ${size} ${size}" role="img" aria-label="${label} ${sub}">
    <path d="${arc(a0, a0 + sweep)}" stroke="var(--series-1-track)" stroke-width="8" fill="none" stroke-linecap="round"/>
    ${f > 0.005 ? `<path d="${arc(a0, a0 + sweep * f)}" stroke="var(--series-1)" stroke-width="8" fill="none" stroke-linecap="round" style="filter:drop-shadow(0 0 6px rgba(51,140,237,.7))"/>` : ""}
    <circle cx="${kx}" cy="${ky}" r="6" fill="#fff" stroke="var(--surface)" stroke-width="2"/>
    <text x="${cx}" y="${cy + 6}" text-anchor="middle">${label}</text>
    <text class="gsub" x="${cx}" y="${cy + 24}" text-anchor="middle">${sub}</text>
  </svg>`;
}

window.Charts = { Tip, columns, segbar, sticks, meter, gauge, fmt };
})();
