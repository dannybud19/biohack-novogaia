// Pointillist hero: one set of dots that morphs between an orb, a spectrum and a molecule.
// Shape changes glitch (sliced horizontal offsets + a colour split) before the dots settle.
// The pointer pushes dots away and tilts the shape. No dependencies.
//
//   const d = Dots(canvas, { width, height, points });
//   d.shape("sphere" | "spectrum" | "molecule");
//   d.set({ sparkV: 0..1, sparkO: 0..1, scan: false, grey: false });
//   d.destroy();
(() => {
  const TAU = Math.PI * 2;
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const INK = "26,23,20", VIOLET = "4,71,255", EMBER = "255,71,4", ASH = "165,159,151";

  function rng(seed) {                      // mulberry32: same shapes every load
    return () => {
      seed |= 0; seed = (seed + 0x6d2b79f5) | 0;
      let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  const gauss = (r) => Math.sqrt(-2 * Math.log(r() || 1e-9)) * Math.cos(TAU * r());

  // share n points between parts in proportion to their weights
  function allot(n, weights) {
    const total = weights.reduce((a, b) => a + b, 0);
    const out = weights.map((w) => Math.floor((n * w) / total));
    let left = n - out.reduce((a, b) => a + b, 0);
    for (let i = 0; left > 0; i = (i + 1) % out.length, left--) out[i]++;
    return out;
  }

  // ---- spectrum: dotted sticks on a dotted grid. x in [-1, 1], y down, baseline at +0.55
  function spectrumPoints(n) {
    const r = rng(7), pts = [], base = 0.55, top = -0.55;
    const peaks = [[-0.82, 0.18], [-0.7, 0.42], [-0.61, 0.12], [-0.48, 0.66], [-0.4, 0.22], [-0.27, 1.0], [-0.18, 0.3],
                   [-0.05, 0.14], [0.06, 0.55], [0.15, 0.26], [0.29, 0.8], [0.37, 0.1], [0.5, 0.36], [0.63, 0.2], [0.74, 0.47], [0.88, 0.16]];
    const [nGrid, nAxis, nSticks] = allot(n, [12, 10, 78]);
    for (let i = 0; i < nGrid; i++) {
      const vertical = i % 3 === 0;
      if (vertical) pts.push({ x: -0.6 + 0.4 * (i % 4) + (r() - 0.5) * 0.003, y: top + r() * (base - top), kind: "grid" });
      else pts.push({ x: -1 + r() * 2, y: base - (base - top) * (0.25 * (1 + (i % 4))), kind: "grid" });
    }
    for (let i = 0; i < nAxis; i++) {
      if (i % 3 === 0) pts.push({ x: -1, y: top + r() * (base - top), kind: "axis" });
      else pts.push({ x: -1 + r() * 2, y: base, kind: "axis" });
    }
    const counts = allot(nSticks, peaks.map((p) => p[1] + 0.08));
    peaks.forEach(([px, h], k) => {
      for (let i = 0; i < counts[k]; i++) {
        const t = i < 6 ? 1 : r();                         // a little cap of dots at each tip
        pts.push({ x: px + (r() - 0.5) * 0.008, y: base - t * h * (base - top) + (i < 6 ? (r() - 0.5) * 0.02 : 0), kind: "stick" });
      }
    });
    return pts;
  }

  // ---- molecule: caffeine, 2D skeleton in bond-length units, y up
  const ATOMS = {
    C4: [0, -0.5, "C"], C5: [0, 0.5, "C"], C6: [-0.866, 1, "C"], N1: [-1.732, 0.5, "N"], C2: [-1.732, -0.5, "C"], N3: [-0.866, -1, "N"],
    N7: [0.951, 0.809, "N"], C8: [1.539, 0, "C"], N9: [0.951, -0.809, "N"],
    O6: [-0.866, 2, "O"], O2: [-2.598, -1, "O"], M1: [-2.598, 1, "C"], M3: [-0.866, -2, "C"], M7: [1.26, 1.76, "C"],
  };
  const BONDS = [["C4", "C5", 2], ["C5", "C6", 1], ["C6", "N1", 1], ["N1", "C2", 1], ["C2", "N3", 1], ["N3", "C4", 1],
                 ["C5", "N7", 1], ["N7", "C8", 1], ["C8", "N9", 2], ["N9", "C4", 1],
                 ["C6", "O6", 2], ["C2", "O2", 2], ["N1", "M1", 1], ["N3", "M3", 1], ["N7", "M7", 1]];
  function moleculePoints(n) {
    const r = rng(11), pts = [], cx = -0.53, s = 1 / 2.3;
    const P = (x, y) => [(x - cx) * s, -y * s];
    const names = Object.keys(ATOMS);
    const [nAtoms, nBonds] = allot(n, [34, 66]);
    const ac = allot(nAtoms, names.map((k) => (ATOMS[k][2] === "C" ? 1 : 1.5)));
    names.forEach((k, j) => {
      const [x, y, el] = ATOMS[k];
      for (let i = 0; i < ac[j]; i++) {
        const [px, py] = P(x + gauss(r) * 0.11, y + gauss(r) * 0.11);
        pts.push({ x: px, y: py, kind: el });
      }
    });
    const bc = allot(nBonds, BONDS.map((b) => b[2]));
    BONDS.forEach(([a, b, order], j) => {
      const [x1, y1] = ATOMS[a], [x2, y2] = ATOMS[b];
      const len = Math.hypot(x2 - x1, y2 - y1), nx = -(y2 - y1) / len, ny = (x2 - x1) / len;
      for (let i = 0; i < bc[j]; i++) {
        const t = 0.16 + r() * 0.68, off = order === 2 ? (i % 2 ? 0.1 : -0.1) : 0;
        const [px, py] = P(x1 + (x2 - x1) * t + nx * off + (r() - 0.5) * 0.03, y1 + (y2 - y1) * t + ny * off + (r() - 0.5) * 0.03);
        pts.push({ x: px, y: py, kind: "bond" });
      }
    });
    return pts;
  }

  function Dots(canvas, { width = 880, height = 420, points = 3200 } = {}) {
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    canvas.width = width * dpr; canvas.height = height * dpr;
    canvas.style.width = width + "px"; canvas.style.height = height + "px";
    canvas.style.maxWidth = "100%";
    const g = canvas.getContext("2d");
    const r = rng(3);
    const spec = spectrumPoints(points), mol = moleculePoints(points);
    const golden = Math.PI * (3 - Math.sqrt(5));
    const P = Array.from({ length: points }, (_, i) => {
      const y = 1 - (i / (points - 1)) * 2, rr = Math.sqrt(1 - y * y), th = golden * i;
      const inner = r() < 0.12, rad = inner ? 0.45 + r() * 0.5 : 1 + (r() - 0.5) * 0.06;
      return { sx: Math.cos(th) * rr * rad, sy: y * rad, sz: Math.sin(th) * rr * rad, u: r(), s: 0.55 + r() * 0.9,
               k: 0.06 + r() * 0.07, x: width / 2, y: height / 2, spec: spec[i], mol: mol[i] };
    });
    const st = { shape: "sphere", sparkV: 0, sparkO: 0, scan: false, grey: false, glitchUntil: 0, bands: [] };
    const ptr = { x: -1e4, y: -1e4, nx: 0, ny: 0, inside: false };
    const shown = { v: 0, o: 0 };
    let raf = 0, t0 = performance.now(), last = t0, yaw = 0, pitch = 0;

    const onMove = (e) => {
      const b = canvas.getBoundingClientRect(), sx = width / b.width;
      ptr.x = (e.clientX - b.left) * sx; ptr.y = (e.clientY - b.top) * sx;
      ptr.nx = (ptr.x / width) * 2 - 1; ptr.ny = (ptr.y / height) * 2 - 1; ptr.inside = true;
    };
    const onLeave = () => { ptr.x = ptr.y = -1e4; ptr.nx = ptr.ny = 0; ptr.inside = false; };
    canvas.addEventListener("pointermove", onMove);
    canvas.addEventListener("pointerleave", onLeave);

    function glitch() {
      st.glitchUntil = performance.now() + (reduce ? 0 : 520);
      st.bands = Array.from({ length: 7 }, () => {
        const y0 = r() * height, h = 6 + r() * 38;
        return { y0, y1: y0 + h, dx: (r() - 0.5) * 120 };
      });
    }

    function frame() {
      const now = performance.now();               // one clock for frames and glitches
      const dt = Math.min(0.5, (now - last) / 1000); last = now;
      const ease = (k) => 1 - Math.pow(1 - k, dt * 60);   // frame-rate independent
      const t = (now - t0) / 1000;
      const R = Math.min(width, height) * 0.42;
      const cx = width / 2, cy = height / 2;
      yaw += ((ptr.inside ? ptr.nx * 0.45 : Math.sin(t * 0.4) * 0.12) - yaw) * ease(0.05);
      pitch += ((ptr.inside ? ptr.ny * 0.25 : 0) - pitch) * ease(0.05);
      const spin = reduce ? 0.6 : t * 0.35 + yaw * 1.2;
      const ca = Math.cos(spin), sa = Math.sin(spin), ct = Math.cos(0.38 + pitch), stt = Math.sin(0.38 + pitch);
      const cyw = Math.cos(yaw), syw = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
      shown.v += (st.sparkV - shown.v) * ease(0.05);
      shown.o += (st.sparkO - shown.o) * ease(0.05);
      const glitching = now < st.glitchUntil, gk = glitching ? Math.min(1, Math.max(0, (st.glitchUntil - now) / 520)) : 0;
      const scanX = st.scan ? cx + (((t * 0.45) % 1) * 2 - 1) * width * 0.42 : null;

      g.setTransform(dpr, 0, 0, dpr, 0, 0);
      g.clearRect(0, 0, width, height);
      for (const p of P) {
        // target for the current shape, with depth z in [-1, 1]
        let tx, ty, z, kind = "dot";
        if (st.shape === "sphere") {
          const x1 = p.sx * ca + p.sz * sa, z1 = -p.sx * sa + p.sz * ca;
          const y2 = p.sy * ct - z1 * stt; z = p.sy * stt + z1 * ct;
          const persp = 3 / (3 - z);
          tx = cx + x1 * R * persp; ty = cy + y2 * R * persp;
        } else {
          const q = st.shape === "spectrum" ? p.spec : p.mol;
          kind = q.kind;
          const W = st.shape === "spectrum" ? width * 0.42 : R * 1.05, H = st.shape === "spectrum" ? height * 0.78 : R * 1.05;
          const x0 = q.x * W, y0 = q.y * H, zf = (p.u - 0.5) * 0.03;      // nearly flat: depth only tilts the plane
          const x1 = x0 * cyw - zf * W * syw, z1 = x0 * syw + zf * W * cyw;
          const y1 = y0 * cp - z1 * sp, z2 = y0 * sp + z1 * cp;
          const persp = 1600 / (1600 - z2);
          tx = cx + x1 * persp; ty = cy + y1 * persp; z = Math.max(-1, Math.min(1, z2 / (W * 0.4) + (p.u - 0.5)));
        }
        // ease toward the target; the pointer pushes dots away
        const e = ease(p.k);
        p.x += (tx - p.x) * e; p.y += (ty - p.y) * e;
        const dx = p.x - ptr.x, dy = p.y - ptr.y, d2 = dx * dx + dy * dy;
        if (d2 < 6400) { const d = Math.sqrt(d2) || 1, f = (1 - d / 80) * 7; p.x += (dx / d) * f; p.y += (dy / d) * f; }

        const depth = (z + 1) / 2;
        let alpha = 0.14 + 0.74 * depth * depth, rad = (0.4 + 0.75 * depth) * p.s, color = INK;
        if (kind === "grid") { alpha *= 0.28; rad *= 0.8; }
        else if (kind === "axis") { alpha = Math.max(alpha, 0.5); }
        else if (kind === "N") { color = VIOLET; alpha = Math.min(1, alpha + 0.2); }
        else if (kind === "O") { color = EMBER; alpha = Math.min(1, alpha + 0.2); }
        if (kind === "dot" || kind === "stick" || kind === "bond" || kind === "C") {
          if (p.u < shown.v) { color = VIOLET; alpha = Math.min(1, alpha + 0.25); rad *= 1.2; }
          else if (p.u > 1 - shown.o) { color = EMBER; alpha = Math.min(1, alpha + 0.25); rad *= 1.2; }
        }
        if (scanX !== null) {
          const d = Math.abs(p.x - scanX);
          if (d < 14) { alpha = Math.min(1, alpha + 0.55 * (1 - d / 14)); rad *= 1.5; }
        }
        if (st.grey) color = ASH;
        let x = p.x;
        if (glitching) {
          for (const b of st.bands) if (p.y >= b.y0 && p.y < b.y1) { x += b.dx * gk; break; }
          if (p.u < 0.05 * gk * 4) {                      // colour split on a few dots
            g.fillStyle = `rgba(${p.u < 0.1 * gk ? VIOLET : EMBER},${(0.6 * gk).toFixed(3)})`;
            g.fillRect(x + 4 * gk, p.y, rad * 1.6, rad * 1.6);
          }
        }
        g.fillStyle = `rgba(${color},${alpha.toFixed(3)})`;
        g.beginPath(); g.arc(x, p.y, rad, 0, TAU); g.fill();
      }
      raf = requestAnimationFrame(frame);
    }
    raf = requestAnimationFrame(frame);
    return {
      shape(name) { if (name !== st.shape) { st.shape = name; glitch(); } },
      get current() { return st.shape; },
      set(next) { Object.assign(st, next); },
      destroy() { cancelAnimationFrame(raf); canvas.removeEventListener("pointermove", onMove); canvas.removeEventListener("pointerleave", onLeave); },
    };
  }
  window.Dots = Dots;
})();
