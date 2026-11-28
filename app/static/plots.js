// SVG plots for spectra. Every mark is drawn from a value passed in; nothing here is random.
// Greyscale only, per docs/DESIGN.md: ink for data, mid grey for the comparison side.
(() => {
  const INK = "#0C0C0C", MUTED = "#8A8C8F", RULE = "#E2E3E5", FAINT = "#D4D5D7";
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
  function ticks(sc, y, W) {
    const step = niceStep(sc.x1 - sc.x0);
    let s = "";
    for (let m = Math.ceil(sc.x0 / step) * step; m <= sc.x1; m += step) {
      s += `<text x="${sc.X(m).toFixed(1)}" y="${y}" text-anchor="middle" class="tick">${+m.toFixed(4)}</text>`;
    }
    return s;
  }

  // One spectrum. opts.reveal staggers the sticks in m/z order, the order a bar-by-bar reader meets them.
  function spectrum(peaks, { width = 720, height = 260, reveal = false, label = true, highlight = null } = {}) {
    if (!peaks.length) return `<p class="data muted">No peaks in this spectrum.</p>`;
    const padL = 36, padR = 12, padT = 20, padB = 26, base = height - padB;
    const sc = xScale(peaks.map((p) => p[0]), width, padL, padR);
    const Y = (v) => base - v * (base - padT);
    const order = peaks.map((p, i) => i).sort((a, b) => peaks[a][0] - peaks[b][0]);
    const top = [...peaks.keys()].sort((a, b) => peaks[b][1] - peaks[a][1]).slice(0, 5);
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" width="100%" role="img" aria-label="Spectrum with ${peaks.length} peaks">`;
    s += `<line x1="${padL}" x2="${width - padR}" y1="${base + 0.5}" y2="${base + 0.5}" stroke="${RULE}"/>`;
    s += `<text x="${padL - 6}" y="${Y(1) + 4}" text-anchor="end" class="tick">100</text><text x="${padL - 6}" y="${base + 4}" text-anchor="end" class="tick">0</text>`;
    order.forEach((i, rank) => {
      const [mz, it] = peaks[i], x = sc.X(mz).toFixed(1);
      const seq = reveal ? ` class="seq" data-delay="${rank * 70}"` : "";
      s += `<g${seq}><line x1="${x}" x2="${x}" y1="${base}" y2="${Y(it).toFixed(1)}" stroke="${highlight === i ? INK : INK}" stroke-width="${highlight === i ? 3 : 1.5}"/>`;
      if (label && top.includes(i)) s += `<text x="${x}" y="${(Y(it) - 6).toFixed(1)}" text-anchor="middle" class="val">${mz.toFixed(2)}</text>`;
      s += `<title>m/z ${mz.toFixed(4)}, intensity ${(it * 100).toFixed(1)}%</title></g>`;
    });
    s += ticks(sc, height - 6, width) + `</svg>`;
    return s;
  }

  // Query above the axis, reference mirrored below. pairs = [[queryIndex, refIndex], ...] tie together in turn.
  function mirror(query, ref, pairs, { width = 720, height = 340, topLabel = "query", bottomLabel = "reference" } = {}) {
    const padL = 36, padR = 12, mid = height / 2, half = mid - 24;
    const sc = xScale([...query.map((p) => p[0]), ...ref.mz], width, padL, padR);
    const pairedQ = new Map(pairs.map(([q, r], k) => [q, k])), pairedR = new Map(pairs.map(([q, r], k) => [r, k]));
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" width="100%" role="img" aria-label="Query spectrum above, reference below, ${pairs.length} matched peaks">`;
    s += `<line x1="${padL}" x2="${width - padR}" y1="${mid}" y2="${mid}" stroke="${RULE}"/>`;
    s += `<text x="${padL}" y="12" class="tick">${esc(topLabel)}</text><text x="${padL}" y="${height - 4}" class="tick">${esc(bottomLabel)}</text>`;
    const maxR = Math.max(...ref.int, 1e-9);
    query.forEach(([mz, it], i) => {
      const x = sc.X(mz).toFixed(1), k = pairedQ.get(i);
      s += `<line x1="${x}" x2="${x}" y1="${mid}" y2="${(mid - it * half).toFixed(1)}" stroke="${k === undefined ? MUTED : INK}" stroke-width="1.5" ${k !== undefined ? `class="seq" data-delay="${400 + k * 140}"` : ""}><title>query m/z ${mz.toFixed(4)}</title></line>`;
    });
    ref.mz.forEach((mz, j) => {
      const x = sc.X(mz).toFixed(1), k = pairedR.get(j), v = ref.int[j] / maxR;
      s += `<line x1="${x}" x2="${x}" y1="${mid}" y2="${(mid + v * half).toFixed(1)}" stroke="${k === undefined ? FAINT : MUTED}" stroke-width="1.5"><title>reference m/z ${mz.toFixed(4)}</title></line>`;
    });
    pairs.forEach(([qi, rj], k) => {      // the tie: a dot on the axis where the two meet
      const x = ((sc.X(query[qi][0]) + sc.X(ref.mz[rj])) / 2).toFixed(1);
      s += `<circle cx="${x}" cy="${mid}" r="3" fill="${INK}" class="seq" data-delay="${400 + k * 140}"/>`;
    });
    s += ticks(sc, height - 16, width).replace(/class="tick"/g, 'class="tick" dy="0"');
    return s + `</svg>`;
  }

  // Observed above, predicted fragments below as ticks; matched fragments drawn in ink.
  function fragments(observed, predicted, matchedMz, { width = 720, height = 300 } = {}) {
    const padL = 36, padR = 12, mid = height * 0.62, half = mid - 22;
    const all = [...observed.map((p) => p[0]), ...predicted];
    if (!all.length) return `<p class="data muted">Nothing to draw.</p>`;
    const sc = xScale(all, width, padL, padR);
    const matched = new Set(matchedMz.map((m) => m.toFixed(4)));
    let s = `<svg class="plot" viewBox="0 0 ${width} ${height}" width="100%" role="img" aria-label="Observed peaks above, ${predicted.length} predicted fragments below">`;
    s += `<line x1="${padL}" x2="${width - padR}" y1="${mid}" y2="${mid}" stroke="${RULE}"/>`;
    s += `<text x="${padL}" y="12" class="tick">observed</text><text x="${padL}" y="${height - 22}" class="tick">predicted fragments</text>`;
    observed.forEach(([mz, it]) => {
      const x = sc.X(mz).toFixed(1), hit = matched.has(mz.toFixed(4));
      s += `<line x1="${x}" x2="${x}" y1="${mid}" y2="${(mid - it * half).toFixed(1)}" stroke="${hit ? INK : MUTED}" stroke-width="1.5"><title>observed m/z ${mz.toFixed(4)}${hit ? ", explained" : ""}</title></line>`;
    });
    predicted.forEach((mz, k) => {
      const x = sc.X(mz).toFixed(1);
      s += `<line x1="${x}" x2="${x}" y1="${mid + 4}" y2="${mid + 26}" stroke="${MUTED}" stroke-width="1" class="seq" data-delay="${k * 25}"><title>predicted m/z ${mz.toFixed(4)}</title></line>`;
    });
    s += ticks(sc, height - 6, width);
    return s + `</svg>`;
  }

  // Tiny spectrum for grids: plain canvas, drawn from the peak list.
  function mini(ctx, peaks, x, y, w, h, color) {
    ctx.strokeStyle = color; ctx.lineWidth = 1;
    if (!peaks.length) return;
    let lo = Infinity, hi = -Infinity;
    for (const p of peaks) { if (p[0] < lo) lo = p[0]; if (p[0] > hi) hi = p[0]; }
    const span = Math.max(1, hi - lo);
    ctx.beginPath();
    for (const [mz, it] of peaks) {
      const px = Math.round(x + 2 + ((mz - lo) / span) * (w - 4)) + 0.5;
      ctx.moveTo(px, y + h); ctx.lineTo(px, y + h - Math.max(1, it * (h - 2)));
    }
    ctx.stroke();
  }

  // Halftone form behind a screen, built from real spectra: the outline at each angle is the
  // summed intensity of the peaks whose m/z maps to that angle. Pale, bleeding off the right edge.
  function halftone(spectra, { size = 900, cell = 14 } = {}) {
    const bins = new Array(72).fill(0);
    const all = spectra.flat();
    if (!all.length) return "";
    const lo = Math.min(...all.map((p) => p[0])), hi = Math.max(...all.map((p) => p[0])), span = Math.max(1, hi - lo);
    for (const [mz, it] of all) bins[Math.min(71, Math.floor(((mz - lo) / span) * 72))] += it;
    const sm = bins.map((_, i) => [-2, -1, 0, 1, 2].reduce((a, d) => a + bins[(i + d + 72) % 72], 0));
    const max = Math.max(...sm, 1e-9);
    const R = size / 2, c = size / 2;
    let s = `<svg class="halftone" viewBox="0 0 ${size} ${size}" aria-hidden="true">`;
    for (let gy = cell / 2; gy < size; gy += cell) for (let gx = cell / 2; gx < size; gx += cell) {
      const dx = gx - c, dy = gy - c, r = Math.hypot(dx, dy);
      const a = (Math.atan2(dy, dx) + Math.PI) / (2 * Math.PI);
      const edge = R * (0.45 + 0.5 * sm[Math.min(71, Math.floor(a * 72))] / max);
      const t = 1 - r / edge;
      if (t <= 0) continue;
      s += `<circle cx="${gx}" cy="${gy}" r="${(Math.min(1, t * 1.6) * cell * 0.45).toFixed(2)}"/>`;
    }
    return s + `</svg>`;
  }

  window.Plots = { spectrum, mirror, fragments, mini, halftone, esc };
})();
