// 3D structures with 3Dmol.js (vendored, BSD-3, see vendor/3Dmol-LICENSE.txt). Every file comes from this app.
//   const p = await Mol3D.protein(el, summary, { compact, interactive, onPick })
//   p.setColour("position" | "ss" | "chain"); p.setStyle("cartoon" | "surface" | "sticks");
//   p.focusPocket(); p.focusResidue(chain, resi); p.reset(); p.pause(); p.resume(); p.stats()
//   Mol3D.molecule(el, sdfText, { spin, scale })
(() => {
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  // a soft ramp along each chain, N to C: lavender, sand, peach
  const RAMP = [[185, 192, 239], [232, 220, 198], [244, 185, 161]];
  const SS = { h: "#eba58c", s: "#97b9d3", c: "#d9d3cc" };
  const CHAINS = ["#b9c0ef", "#f4b9a1", "#a9cbb7", "#e8d49a", "#d3b5e5", "#9fc7d8"];
  const POCKET = "#ff6a3d";
  const POCKET_STICKS = { prop: "elem", map: { C: "#e0571f", N: "#4057d6", O: "#c41f1f", S: "#d4a20a" } };
  const ELEM = { prop: "elem", map: { C: "#3a3632", N: "#4a63e8", O: "#ff5a1f", S: "#e0a80a", P: "#e0a80a", F: "#2fb36b", Cl: "#2fb36b", Br: "#8a4b2a", I: "#6a4ce2", H: "#ffffff" } };
  const hex = (c) => "#" + c.map((v) => Math.round(v).toString(16).padStart(2, "0")).join("");
  const ramp = (t) => {
    const k = Math.min(1, Math.max(0, t)) * (RAMP.length - 1), i = Math.min(RAMP.length - 2, Math.floor(k)), f = k - i;
    return hex(RAMP[i].map((v, j) => v + (RAMP[i + 1][j] - v) * f));
  };

  // nomouse: a viewer that should not steal the page's scroll wheel (thumbnails, the hero)
  const viewer = (el, nomouse = false) => window.$3Dmol.createViewer(el, { backgroundColor: "white", backgroundAlpha: 0, antialias: true, nomouse });

  async function protein(el, s, { compact = false, interactive = false, onPick = null } = {}) {
    const res = await fetch(`/api/protein/${s.target}.pdb`);
    if (!res.ok) { el.innerHTML = `<div class="empty-plot">No structure file</div>`; return null; }
    const v = viewer(el, compact);                       // thumbnails: no wheel zoom, the click opens the explorer
    const model = v.addModel(await res.text(), "pdb");
    const atoms = model.selectedAtoms({});
    const span = {};                                     // residue range per chain, for the ramp
    atoms.forEach((a) => { const r = span[a.chain] || (span[a.chain] = [a.resi, a.resi]); r[0] = Math.min(r[0], a.resi); r[1] = Math.max(r[1], a.resi); });
    const chainIx = Object.fromEntries(Object.keys(span).map((c, i) => [c, i]));
    const pocketSet = new Set((s.pocket_residues || []).map(([c, r]) => `${c}:${r}`));
    const inPocket = (a) => pocketSet.has(`${(a.chain || "").trim()}:${a.resi}`) || pocketSet.has(`:${a.resi}`);
    const pocketSel = { model, predicate: inPocket };
    const all = { model };
    let colour = "position", style = "cartoon", label = null, spinning = false;

    const colourOf = (a) => {
      if (colour === "ss") return SS[a.ss] || SS.c;
      if (colour === "chain") return CHAINS[chainIx[a.chain] % CHAINS.length];
      const [lo, hi] = span[a.chain];
      return ramp((a.resi - lo) / Math.max(1, hi - lo));
    };
    const paint = () => {
      v.removeAllSurfaces();
      v.setStyle(all, {});
      if (style === "sticks") v.setStyle(all, { stick: { radius: 0.14, colorfunc: colourOf } });
      else v.setStyle(all, { cartoon: { colorfunc: colourOf, thickness: compact ? 0.55 : 0.45, arrows: true } });
      if (pocketSet.size) {
        v.setStyle(pocketSel, style === "sticks" ? { stick: { radius: 0.2, colorscheme: POCKET_STICKS } } : { cartoon: { color: POCKET, thickness: 0.6, arrows: true } });
        if (!compact) v.addStyle({ ...pocketSel, not: { atom: ["N", "C", "O"] } }, { stick: { radius: 0.16, colorscheme: POCKET_STICKS } });
      }
      if (style === "surface") {
        v.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.92, colorfunc: colourOf }, all);
      } else if (!compact && pocketSet.size) {
        v.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.32, color: POCKET }, pocketSel);
      }
      if (style === "surface" && pocketSet.size) v.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.95, color: POCKET }, pocketSel);
      v.render();
    };
    if (s.pocket && s.pocket.centre.every((x) => x != null) && !compact) {
      const [x, y, z] = s.pocket.centre, [w, h, d] = s.pocket.size;
      v.addBox({ center: { x, y, z }, dimensions: { w, h, d }, color: "#c9c2b8", wireframe: true, opacity: 0.5 });
    }
    if (s.pose) {
      const pose = await fetch(`/api/pose/${s.target}.sdf`);
      if (pose.ok) {
        const m = v.addModel(await pose.text(), "sdf");
        v.setStyle({ model: m }, { stick: { radius: 0.22, colorscheme: ELEM }, sphere: { scale: 0.25, colorscheme: ELEM } });
      }
    }
    paint();

    if (interactive) {
      v.setHoverable({ model }, true, (a) => {
        if (label) v.removeLabel(label);
        label = v.addLabel(`${a.resn} ${a.resi}${a.chain && a.chain.trim() ? `, chain ${a.chain}` : ""}${inPocket(a) ? ", pocket" : ""}`,
          { position: a, backgroundColor: "#1a1714", backgroundOpacity: 0.82, fontColor: "#ffffff", fontSize: 12, borderThickness: 0, inFront: true, showBackground: true });
        v.render();
      }, () => { if (label) { v.removeLabel(label); label = null; v.render(); } });
      v.setHoverDuration(60);
      if (onPick) v.setClickable({ model }, true, (a) => onPick({ chain: (a.chain || "").trim(), resi: a.resi, resn: a.resn, pocket: inPocket(a) }));
    }

    const ctl = {
      viewer: v,
      setColour(c) { colour = c; paint(); },
      setStyle(st) { style = st; paint(); },
      focusPocket() { if (pocketSet.size) { v.zoomTo(pocketSel, 600); } },
      focusResidue(chain, resi) {
        const sel = chain ? { chain, resi } : { resi };
        v.zoomTo(sel, 600);
        if (label) v.removeLabel(label);
        const a = model.selectedAtoms({ ...sel, atom: "CA" })[0];
        if (a) label = v.addLabel(`${a.resn} ${a.resi}`, { position: a, backgroundColor: "#1a1714", backgroundOpacity: 0.85, fontColor: "#fff", fontSize: 12, inFront: true });
        v.render();
      },
      reset() { v.zoomTo(all, 600); },
      pause() { if (spinning) { v.spin(false); spinning = false; } },
      resume() { if (!reduce && !spinning) { v.spin("y", compact ? 0.35 : 0.2); spinning = true; } },
      stats() {
        const ca = model.selectedAtoms({ atom: "CA" });
        const h = ca.filter((a) => a.ss === "h").length, sh = ca.filter((a) => a.ss === "s").length;
        return { residues: ca.length, helix: ca.length ? h / ca.length : 0, sheet: ca.length ? sh / ca.length : 0, chains: Object.keys(span).length };
      },
    };
    v.zoomTo(all);
    v.render();
    ctl.resume();
    return ctl;
  }

  function molecule(el, sdf, { spin = true, scale = 1 } = {}) {
    const v = viewer(el);
    v.addModel(sdf, "sdf");
    v.setStyle({}, { stick: { radius: 0.17 * scale, colorscheme: ELEM }, sphere: { scale: 0.27 * scale, colorscheme: ELEM } });
    v.zoomTo();
    v.render();
    if (spin && !reduce) v.spin("y", 0.6);
    return { viewer: v, pause() { v.spin(false); }, resume() { if (!reduce) v.spin("y", 0.6); } };
  }


  // the start-page protein: a translucent surface washed yellow to green to blue, loops drawn through it
  const WASH = [[255, 222, 84], [250, 240, 112], [204, 232, 118], [136, 208, 140], [124, 190, 242]];
  const wash = (t) => {
    const k = Math.min(1, Math.max(0, t)) * (WASH.length - 1), i = Math.min(WASH.length - 2, Math.floor(k)), f = k - i;
    return hex(WASH[i].map((v, j) => v + (WASH[i + 1][j] - v) * f));
  };
  // the start page's protein. Every structure is centred on the origin as it loads, so one can refold
  // into the next in the same space: morphTo() hands the ribbons over to a tube along the backbone, moves
  // the tube's atoms from this protein's backbone to the next one's (twisting as it goes), then hands back.
  async function hero(el, url) {
    const v = viewer(el, true);
    v.enableFog(false);                                        // fog fades the far side to white
    v.setViewStyle({ style: "outline", color: "#6f7d4a", width: 0.02 });
    let cur = null, lig = null;
    const tween = (dur, fn, ease = "easeInOut") => (window.Motion && !reduce
      ? window.Motion.animate(0, 1, { duration: dur, ease, onUpdate: fn }).finished : (fn(1), Promise.resolve()));
    // add a structure, centred, with its colour wash worked out; drawn only when shown
    const prepare = async (u) => {
      const res = await fetch(u);
      if (!res.ok) return null;
      const model = v.addModel(await res.text(), "pdb");
      const atoms = model.selectedAtoms({});
      const c = atoms.reduce((m, a) => ({ x: m.x + a.x / atoms.length, y: m.y + a.y / atoms.length, z: m.z + a.z / atoms.length }), { x: 0, y: 0, z: 0 });
      atoms.forEach((a) => { a.x -= c.x; a.y -= c.y; a.z -= c.z; });
      const R = Math.max(...atoms.map((a) => Math.hypot(a.x, a.y, a.z)));
      // a smooth field fixed to the molecule: warm yellow on one side, through green, to blue on the far lobes
      const axis = [0.55, 0.62, 0.56];
      const tone = (a) => {
        const r = Math.hypot(a.x, a.y, a.z) / R, side = ((a.x * axis[0] + a.y * axis[1] + a.z * axis[2]) / R + 1) / 2;
        return wash(0.08 + 0.7 * Math.pow(side, 1.6) + 0.3 * Math.pow(r, 3));
      };
      const map = {};                                          // an explicit colour per atom: surfaces honour a map, not a function
      atoms.forEach((a) => (map[a.serial] = tone(a)));
      const ca = model.selectedAtoms({ atom: "CA" });
      return { model, offset: c, scheme: { prop: "serial", map }, ca: ca.map((a) => [a.x, a.y, a.z, (a.chain || "").trim(), map[a.serial]]) };
    };
    const ribbons = (m, opacity = 1) => v.setStyle({ model: m.model }, { cartoon: { colorscheme: m.scheme, thickness: 0.55, width: 1.6, opacity } });
    const haze = (m) => v.addSurface(window.$3Dmol.SurfaceType.SES, { opacity: 0.38, colorscheme: m.scheme }, { model: m.model });
    const show = (m) => { ribbons(m); haze(m); };

    cur = await prepare(url);
    if (!cur) return null;
    show(cur);
    v.zoomTo({ model: cur.model });
    v.zoom(1.08);
    v.render();
    // drag to turn; the wheel stays with the page
    let drag = null, spinning = false;
    const spin = (on) => { if (reduce) return; if (on !== spinning) { v.spin(on ? "y" : false, 0.12); spinning = on; } };
    el.addEventListener("pointerdown", (e) => { drag = [e.clientX, e.clientY]; spin(false); el.setPointerCapture(e.pointerId); });
    el.addEventListener("pointermove", (e) => {
      if (!drag) return;
      v.rotate((e.clientX - drag[0]) * 0.45, "y"); v.rotate((e.clientY - drag[1]) * 0.45, "x");
      drag = [e.clientX, e.clientY]; v.render();
    });
    const up = () => { if (drag) { drag = null; spin(true); } };
    el.addEventListener("pointerup", up); el.addEventListener("pointercancel", up);
    spin(true);

    // both backbones resampled to the same number of points, so point i of one becomes point i of the other
    const N = 520;
    const resample = (ca) => {
      const n = ca.length, gap = ca.slice(1).map((q, k) => q[3] !== ca[k][3] || Math.hypot(q[0] - ca[k][0], q[1] - ca[k][1], q[2] - ca[k][2]) > 4.6);
      const pts = [], cols = [], gaps = [];
      for (let i = 0; i < N; i++) {
        const f = (i * (n - 1)) / (N - 1), k = Math.min(n - 2, Math.floor(f)), r = f - k;
        // Catmull-Rom through the CA atoms, so the tube curves like the ribbon instead of kinking at each residue
        const p0 = ca[Math.max(0, k - 1)], p1 = ca[k], p2 = ca[k + 1], p3 = ca[Math.min(n - 1, k + 2)], r2 = r * r, r3 = r2 * r;
        pts.push([0, 1, 2].map((j) => 0.5 * (2 * p1[j] + (p2[j] - p0[j]) * r + (2 * p0[j] - 5 * p1[j] + 4 * p2[j] - p3[j]) * r2 + (3 * p1[j] - p0[j] - 3 * p2[j] + p3[j]) * r3)));
        cols.push(ca[r < 0.5 ? k : k + 1][4]);
        if (i < N - 1) { const f2 = ((i + 1) * (n - 1)) / (N - 1); let g = false; for (let q = Math.floor(f); q < Math.ceil(f2); q++) if (gap[q]) g = true; gaps.push(g); }
      }
      return { pts, cols, gaps };
    };
    const mix = (h1, h2, t) => { const a = parseInt(h1.slice(1), 16), b = parseInt(h2.slice(1), 16); return hex([16, 8, 0].map((s) => ((a >> s) & 255) + ((((b >> s) & 255) - ((a >> s) & 255)) * t))); };
    // a CA-only model for the tube: a new chain wherever either backbone breaks, so the tube breaks there too
    const tubeModel = (A, B) => {
      let chain = 0;
      const lines = A.pts.map((q, i) => {
        if (i && (A.gaps[i - 1] || B.gaps[i - 1])) chain++;
        const ch = String.fromCharCode(65 + (chain % 26));
        return `ATOM  ${String(i + 1).padStart(5)}  CA  ALA ${ch}${String(i + 1).padStart(4)}    ${q.map((x) => x.toFixed(3).padStart(8)).join("")}  1.00  0.00           C`;
      });
      return v.addModel(lines.join("\n") + "\nEND\n", "pdb");
    };
    const shape = (A, B, e) => {
      const lift = Math.sin(Math.PI * e), sc = 1 + 0.08 * lift;
      return A.pts.map((q, i) => {
        const u = i / (N - 1), th = lift * (0.6 + 0.9 * u) * 1.1, c = Math.cos(th), s = Math.sin(th);   // a twist that runs along the chain
        const x = q[0] + (B.pts[i][0] - q[0]) * e, y = q[1] + (B.pts[i][1] - q[1]) * e, z = q[2] + (B.pts[i][2] - q[2]) * e;
        return [sc * (x * c + z * s), sc * y, sc * (-x * s + z * c)];
      });
    };
    const drawTube = (T, A, B, e, opacity) => {
      const at = T.selectedAtoms({}), pts = shape(A, B, e), cols = A.cols.map((c, i) => mix(c, B.cols[i], e));
      at.forEach((a, i) => { a.x = pts[i][0]; a.y = pts[i][1]; a.z = pts[i][2]; });
      v.setStyle({ model: T }, { cartoon: { style: "trace", thickness: 0.65, colorfunc: (a) => cols[a.serial - 1], opacity } });
      v.render();
    };

    const ctl = {
      viewer: v, pause() { spin(false); }, resume() { spin(true); },
      // where a point of the crystal structure lands on screen, in window coordinates
      screenOf([x, y, z]) { const o = cur.offset, p = v.modelToScreen({ x: x - o.x, y: y - o.y, z: z - o.z }); return { x: p.x, y: p.y }; },
      // where the protein's backbone lands on screen, for keeping labels clear of it
      outline() { return cur.model.selectedAtoms({ atom: "CA" }).map((a) => v.modelToScreen({ x: a.x, y: a.y, z: a.z })); },
      showLigand(sdf, pocket) {
        const keys = new Set(pocket.map(([c, r]) => `${c}:${r}`)), inP = (a) => keys.has(`${(a.chain || "").trim()}:${a.resi}`);
        v.setStyle({ model: cur.model, predicate: inP }, { cartoon: { color: POCKET, thickness: 0.7, width: 1.8 } });
        v.addStyle({ model: cur.model, predicate: inP, not: { atom: ["N", "C", "O"] } }, { stick: { radius: 0.18, colorscheme: POCKET_STICKS } });
        lig = v.addModel(sdf, "sdf");
        const o = cur.offset;
        lig.selectedAtoms({}).forEach((a) => { a.x -= o.x; a.y -= o.y; a.z -= o.z; });
        v.setStyle({ model: lig }, { stick: { radius: 0.3, colorscheme: ELEM }, sphere: { scale: 0.34, colorscheme: ELEM } });
        v.render();
      },
      clearLigand() { if (lig) { v.removeModel(lig); lig = null; } ribbons(cur); v.render(); },
      // refold into the structure at u. hold (0 to 1) freezes the refold at that point instead, for screenshots
      async morphTo(u, { hold = null } = {}) {
        const next = await prepare(u);
        if (!next) return false;
        v.setStyle({ model: next.model }, {});
        const A = resample(cur.ca), B = resample(next.ca), T = tubeModel(A, B);
        if (hold != null) {
          v.removeAllSurfaces(); v.setStyle({ model: cur.model }, {});
          drawTube(T, A, B, hold, 1);
          return true;
        }
        v.removeAllSurfaces();
        await tween(0.5, (t) => { ribbons(cur, Math.max(0.01, 1 - t)); drawTube(T, A, B, 0, Math.max(0.01, t)); });
        v.setStyle({ model: cur.model }, {});
        v.zoomTo({ model: next.model }, 2200);                // the camera eases to the new size as the chain refolds
        await tween(2.2, (e) => drawTube(T, A, B, e, 1), [0.65, 0, 0.35, 1]);
        await tween(0.6, (t) => { ribbons(next, Math.max(0.01, t)); drawTube(T, A, B, 1, Math.max(0.01, 1 - t)); }, "easeOut");
        v.removeModel(T); v.removeModel(cur.model);
        cur = next;
        show(cur);
        v.render();
        return true;
      },
    };
    return ctl;
  }

  function dispose(c) { try { (c && (c.viewer || c)).clear(); } catch (e) { /* already gone */ } }
  window.Mol3D = { protein, molecule, hero, dispose, RAMP: RAMP.map(hex), SS, POCKET };
})();
