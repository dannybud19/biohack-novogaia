// SVG plots for spectra, drawn from real values only, with eased motion.
// Ink: read from the image. Violet: Library 1 (measured). Orange: Library 2 (predicted).
(() => {
  const INK = "#1a1714", GRAPHITE = "#44403b", ASH = "#a59f97", STONE = "#ebe8e4", VIOLET = "#0447ff", EMBER = "#ff4704";
  const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

  function niceStep(range) {
    const raw = range / 6, p = Math.pow(10, Math.floor(Math.log10(raw || 1)));
    return [1, 2, 5, 10].map((m) => m * p).find((s) => s >= raw);
  }
  function xScale(mzs, W, padL, padR) {
    const lo = Math.min(...mzs), hi = Math.max(...mzs), span = Math.max(1, hi - lo);
    const x0 = lo - span * 0.05, x1 = hi + span * 0.05;
    return { X: (m) => padL + ((m - x0) / (x1 - x0)) * (W - padL - padR), x0, x1 };
  }
  function ticks(sc, y) {
    const step = niceStep(sc.x1 - sc.x0);
    let s = "";
    for (let m = Math.ceil(sc.x0 / step) * step; m <= sc.x1; m += step)
      s += `<text x="${sc.X(m).toFixed(1)}" y="${y}" text-anchor="middle" class="tick">${+m.toFixed(4)}</text>`;
    return s;
  }
  // a stick that grows from y0 to y1 when animated
  const stick = (x, y0, y1, color, w, delay, title) =>
    `<line x1="${x}" x2="${x}" y1="${y0}" y2="${y0}" data-to="${y1.toFixed(1)}" data-delay="${delay}" stroke="${color}" stroke-width="${w}" stroke-linecap="round"><title>${title}</title></line>`;

  function spectrum(peaks, { width = 760, height = 260, label = 5, color = INK } = {}) {
    if (!peaks.length) return `<div class="empty-plot">No peaks in this spectrum</div>`;
    const padL = 34, padR = 12, padT = 22, padB = 26, base = height - padB;
    const sc = xScale(peaks.map((p) => p[0]), width, padL, padR);
    const Y = (v) => base - v * (base - padT);
    const order = peaks.map((_, i) => i).sort((a, b) => peaks[a][0] - peaks[b][0]);
    // label the tallest peaks, skipping any whose label would collide with a taller neighbour's
    const top = new Set(), placed = [];
    for (const i of [...peaks.keys()].sort((a, b) => peaks[b][1] - peaks[a][1])) {
      if (top.size >= label) break;
      const x = sc.X(peaks[i][0]), y = Y(peaks[i][1]);
      if (placed.some(([px, py]) => Math.abs(px - x) < 46 && Math.abs(py - y) < 16)) continue;
      top.add(i); placed.push([x, y]);
    }
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" role="img" aria-label="Spectrum with ${peaks.length} peaks">`;
    [0.5, 1].forEach((v) => (s += `<line x1="${padL}" x2="${width - padR}" y1="${Y(v)}" y2="${Y(v)}" stroke="${STONE}"/>`));
    s += `<line x1="${padL}" x2="${width - padR}" y1="${base + 0.5}" y2="${base + 0.5}" stroke="#d8d3cd"/>`;
    s += `<text x="${padL - 8}" y="${Y(1) + 4}" text-anchor="end" class="tick">100</text><text x="${padL - 8}" y="${Y(0.5) + 4}" text-anchor="end" class="tick">50</text>`;
    order.forEach((i, rank) => {
      const [mz, it] = peaks[i], x = sc.X(mz).toFixed(1);
      s += stick(x, base, Y(it), color, 2, rank * 18, `m/z ${mz.toFixed(4)}, ${(it * 100).toFixed(1)}%`);
      if (top.has(i)) s += `<text x="${x}" y="${(Y(it) - 8).toFixed(1)}" text-anchor="middle" class="val" data-fade data-delay="${400 + rank * 18}">${mz.toFixed(2)}</text>`;
    });
    return s + ticks(sc, height - 6) + `</svg>`;
  }

  function mirror(query, ref, pairs, { width = 760, height = 320, topLabel = "Read from the image", bottomLabel = "Library spectrum" } = {}) {
    const padL = 34, padR = 12, mid = (height - 18) / 2, half = mid - 30;     // room at the foot for the m/z axis
    const sc = xScale([...query.map((p) => p[0]), ...ref.mz], width, padL, padR);
    const pq = new Set(pairs.map((p) => p[0])), pr = new Set(pairs.map((p) => p[1]));
    const maxR = Math.max(...ref.int, 1e-9);
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" role="img" aria-label="${pairs.length} matched peaks">`;
    s += `<text x="${padL}" y="14" class="cap">${esc(topLabel)}</text><text x="${padL}" y="${height - 26}" class="cap">${esc(bottomLabel)}</text>`;
    s += `<line x1="${padL}" x2="${width - padR}" y1="${mid}" y2="${mid}" stroke="#d8d3cd"/>` + ticks(sc, height - 4);
    query.forEach(([mz, it], i) => (s += stick(sc.X(mz).toFixed(1), mid, mid - it * half, pq.has(i) ? INK : ASH, 2, i * 25, `m/z ${mz.toFixed(4)}`)));
    ref.mz.forEach((mz, j) => (s += stick(sc.X(mz).toFixed(1), mid, mid + (ref.int[j] / maxR) * half, pr.has(j) ? VIOLET : "#c9c2f5", 2, 150 + j * 25, `library m/z ${mz.toFixed(4)}`)));
    pairs.forEach(([qi, rj], k) => {
      const x = ((sc.X(query[qi][0]) + sc.X(ref.mz[rj])) / 2).toFixed(1);
      s += `<circle cx="${x}" cy="${mid}" r="0" data-r="4" data-delay="${700 + k * 120}" fill="${VIOLET}" stroke="#fdfcfc" stroke-width="2"/>`;
    });
    return s + `</svg>`;
  }

  function fragments(observed, predicted, matchedMz, { width = 760, height = 280, plain = false } = {}) {
    // observed peaks above the line, predicted fragments as ticks below it, then the m/z axis, then the caption
    const padL = 34, padR = 12, mid = height * 0.6, half = mid - 26, H = mid + 80;
    const all = [...observed.map((p) => p[0]), ...predicted];
    if (!all.length) return `<div class="empty-plot">Nothing to draw</div>`;
    const sc = xScale(all, width, padL, padR);
    const hit = new Set(matchedMz.map((m) => m.toFixed(4)));
    let s = `<svg class="plot" viewBox="0 0 ${width} ${H}" role="img" aria-label="Observed peaks above, predicted fragments below">`;
    s += `<text x="${padL}" y="14" class="cap">Observed</text><text x="${padL}" y="${H - 4}" class="cap">Predicted fragments below the line</text>`;
    s += `<line x1="${padL}" x2="${width - padR}" y1="${mid}" y2="${mid}" stroke="#d8d3cd"/>`;
    observed.forEach(([mz, it], i) => {
      const explained = hit.has(mz.toFixed(4)), x = sc.X(mz).toFixed(1);
      s += stick(x, mid, mid - it * half, plain || explained ? INK : ASH, 2, i * 25, `observed m/z ${mz.toFixed(4)}${explained ? ", explained by a predicted fragment" : ""}`);
      if (plain && explained) s += `<circle cx="${x}" cy="${(mid - it * half).toFixed(1)}" r="0" data-r="4.5" data-delay="${700 + i * 25}" fill="${EMBER}" stroke="#fdfcfc" stroke-width="2"/>`;
    });
    predicted.forEach((mz, k) => (s += stick(sc.X(mz).toFixed(1), mid + 6, mid + 34, EMBER, 1.5, 300 + k * 12, `predicted m/z ${mz.toFixed(4)}`)));
    return s + ticks(sc, mid + 54) + `</svg>`;
  }

  // 2D skeletal formula from RDKit layout coordinates; bonds draw themselves in, heteroatoms labelled
  function molecule2d(m, { width = 420, height = 340, delay = 0 } = {}) {
    const xs = m.atoms.map((a) => a[0]), ys = m.atoms.map((a) => a[1]);
    const minx = Math.min(...xs), maxx = Math.max(...xs), miny = Math.min(...ys), maxy = Math.max(...ys);
    const k = Math.min((width - 60) / Math.max(1, maxx - minx), (height - 60) / Math.max(1, maxy - miny), 46);
    const X = (x) => width / 2 + (x - (minx + maxx) / 2) * k, Y = (y) => height / 2 - (y - (miny + maxy) / 2) * k;
    const label = (i) => m.atoms[i][2] !== "C";
    const COL = { N: VIOLET, O: EMBER, S: "#f2a600" };
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" role="img" aria-label="Structure of ${esc(m.formula)}">`;
    m.bonds.forEach(([a, b, order], i) => {
      let x1 = X(m.atoms[a][0]), y1 = Y(m.atoms[a][1]), x2 = X(m.atoms[b][0]), y2 = Y(m.atoms[b][1]);
      const len = Math.hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / len, uy = (y2 - y1) / len;
      if (label(a)) { x1 += ux * 11; y1 += uy * 11; }          // stop short of a label
      if (label(b)) { x2 -= ux * 11; y2 -= uy * 11; }
      const offs = order === 2 ? [-3, 3] : order === 3 ? [-4.5, 0, 4.5] : [0];
      offs.forEach((o) => {
        s += `<line x1="${(x1 - uy * o).toFixed(1)}" y1="${(y1 + ux * o).toFixed(1)}" x2="${(x2 - uy * o).toFixed(1)}" y2="${(y2 + ux * o).toFixed(1)}" stroke="${INK}" stroke-width="2" stroke-linecap="round" data-dash data-delay="${delay + i * 55}"/>`;
      });
    });
    m.atoms.forEach(([x, y, el], i) => {
      if (label(i)) s += `<text x="${X(x).toFixed(1)}" y="${(Y(y) + 6).toFixed(1)}" text-anchor="middle" class="atom" fill="${COL[el] || GRAPHITE}" data-fade data-delay="${delay + m.bonds.length * 55}">${esc(el)}</text>`;
    });
    return s + `</svg>`;
  }

  // tiny spectrum for the triage grid
  function mini(ctx, peaks, x, y, w, h, color) {
    if (!peaks.length) return;
    let lo = Infinity, hi = -Infinity;
    for (const p of peaks) { if (p[0] < lo) lo = p[0]; if (p[0] > hi) hi = p[0]; }
    const span = Math.max(1, hi - lo);
    ctx.strokeStyle = color; ctx.lineWidth = 1.5; ctx.lineCap = "round";
    ctx.beginPath();
    for (const [mz, it] of peaks) {
      const px = Math.round(x + 6 + ((mz - lo) / span) * (w - 12)) + 0.5;
      ctx.moveTo(px, y + h); ctx.lineTo(px, y + h - Math.max(1.5, it * (h - 4)));
    }
    ctx.stroke();
  }

  // ---- motion: one rAF loop eases every [data-to], [data-r], [data-w], [data-count] and [data-fade] into place
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const easeOut = (t) => 1 - Math.pow(1 - t, 3);
  function animate(root) {
    const items = [];
    const t0 = performance.now();
    root.querySelectorAll("[data-to]:not([data-done])").forEach((el) => items.push({ el, kind: "y2", from: +el.getAttribute("y1"), to: +el.dataset.to, d: 650 }));
    root.querySelectorAll("[data-r]:not([data-done])").forEach((el) => items.push({ el, kind: "r", from: 0, to: +el.dataset.r, d: 380 }));
    root.querySelectorAll("[data-w]:not([data-done])").forEach((el) => items.push({ el, kind: "w", from: 0, to: +el.dataset.w, d: 900 }));
    root.querySelectorAll("[data-count]:not([data-done])").forEach((el) => items.push({ el, kind: "count", from: 0, to: +el.dataset.count, d: 1100, dp: +(el.dataset.dp || 0) }));
    root.querySelectorAll("[data-fade]:not([data-done])").forEach((el) => { el.style.opacity = 0; items.push({ el, kind: "fade", from: 0, to: 1, d: 400 }); });
    root.querySelectorAll("[data-dash]:not([data-done])").forEach((el) => {
      const L = el.getTotalLength ? el.getTotalLength() : 0;
      el.style.strokeDasharray = L; el.style.strokeDashoffset = L;
      items.push({ el, kind: "dash", from: L, to: 0, d: 420 });
    });
    items.forEach((it) => it.el.setAttribute("data-done", ""));
    const set = (it, v) => {
      if (it.kind === "y2") it.el.setAttribute("y2", v.toFixed(1));
      else if (it.kind === "r") it.el.setAttribute("r", v.toFixed(2));
      else if (it.kind === "w") it.el.style.width = `${v}%`;
      else if (it.kind === "fade") it.el.style.opacity = v;
      else if (it.kind === "dash") it.el.style.strokeDashoffset = v;
      else it.el.textContent = v.toLocaleString("en-GB", { minimumFractionDigits: it.dp, maximumFractionDigits: it.dp });
    };
    if (reduce) { items.forEach((it) => set(it, it.to)); return; }
    const step = () => {
      const now = performance.now();
      let live = false;
      for (const it of items) {
        const t = (now - t0 - (+it.el.dataset.delay || 0)) / it.d;
        if (t < 1) live = true;
        set(it, it.from + (it.to - it.from) * easeOut(Math.max(0, Math.min(1, t))));
      }
      if (live) requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
  }

  window.Plots = { spectrum, mirror, fragments, molecule2d, mini, animate, esc };
})();
