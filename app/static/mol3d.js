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

  const viewer = (el) => window.$3Dmol.createViewer(el, { backgroundColor: "white", backgroundAlpha: 0, antialias: true });

  async function protein(el, s, { compact = false, interactive = false, onPick = null } = {}) {
    const res = await fetch(`/api/protein/${s.target}.pdb`);
    if (!res.ok) { el.innerHTML = `<div class="empty-plot">No structure file</div>`; return null; }
    const v = viewer(el);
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

  function dispose(c) { try { (c && (c.viewer || c)).clear(); } catch (e) { /* already gone */ } }
  window.Mol3D = { protein, molecule, dispose, RAMP: RAMP.map(hex), SS, POCKET };
})();
