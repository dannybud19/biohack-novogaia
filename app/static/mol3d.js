// 3D structures with 3Dmol.js (vendored, BSD-3, see vendor/3Dmol-LICENSE.txt). No network: every file comes from this app.
//   Mol3D.protein(el, summary, { compact })   cartoon by secondary structure, pocket residues violet with side chains, pocket box, docked pose
//   Mol3D.molecule(el, sdfText, { spin })      ball and stick
(() => {
  const ELEM = { prop: "elem", map: { C: "#2b2724", N: "#0447ff", O: "#ff4704", S: "#f2a600", P: "#f2a600", F: "#0aac23", Cl: "#0aac23", Br: "#8a4b2a", I: "#6a4ce2", H: "#ffffff" } };
  const POCKET = { prop: "elem", map: { C: "#5b82ff", N: "#0033cc", O: "#ff4704", S: "#f2a600" } };
  const SS = { prop: "ss", map: { h: "#2b2724", s: "#6f6860", c: "#bdb5ab", "": "#bdb5ab" } };
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  function viewer(el) {
    return window.$3Dmol.createViewer(el, { backgroundColor: "white", backgroundAlpha: 0, antialias: true, disableFog: false });
  }

  async function protein(el, s, { compact = false } = {}) {
    const res = await fetch(`/api/protein/${s.target}.pdb`);
    if (!res.ok) { el.innerHTML = `<div class="empty-plot">No structure file</div>`; return null; }
    const v = viewer(el);
    v.addModel(await res.text(), "pdb");
    v.setStyle({}, { cartoon: { colorscheme: SS, thickness: compact ? 0.5 : 0.4, arrows: true, opacity: 1 } });
    const pocket = s.pocket_residues || [];
    if (pocket.length) {
      const byChain = {};
      pocket.forEach(([c, r]) => (byChain[c] = byChain[c] || []).push(r));
      Object.entries(byChain).forEach(([chain, resi]) => {
        const sel = chain ? { chain, resi } : { resi };
        v.setStyle(sel, { cartoon: { color: "#0447ff", thickness: 0.5, arrows: true } });
        if (!compact) v.addStyle({ ...sel, not: { atom: ["N", "C", "O"] } }, { stick: { radius: 0.16, colorscheme: POCKET } });
      });
    }
    if (s.pocket && s.pocket.centre.every((x) => x != null)) {
      const [x, y, z] = s.pocket.centre, [w, h, d] = s.pocket.size;
      v.addBox({ center: { x, y, z }, dimensions: { w, h, d }, color: "#0447ff", wireframe: true, opacity: 0.6 });
    }
    if (s.pose) {
      const pose = await fetch(`/api/pose/${s.target}.sdf`);
      if (pose.ok) {
        const m = v.addModel(await pose.text(), "sdf");
        v.setStyle({ model: m }, { stick: { radius: 0.22, color: "#ff4704" }, sphere: { scale: 0.25, color: "#ff4704" } });
      }
    }
    v.zoomTo();
    if (!compact && pocket.length) v.zoom(1.15);
    v.render();
    if (!reduce) v.spin("y", compact ? 0.35 : 0.25);
    return v;
  }

  function molecule(el, sdf, { spin = true, scale = 1 } = {}) {
    const v = viewer(el);
    v.addModel(sdf, "sdf");
    v.setStyle({}, { stick: { radius: 0.17 * scale, colorscheme: ELEM }, sphere: { scale: 0.27 * scale, colorscheme: ELEM } });
    v.zoomTo();
    v.render();
    if (spin && !reduce) v.spin("y", 0.6);
    return v;
  }

  function dispose(v) { try { v && v.clear(); } catch (e) { /* already gone */ } }
  window.Mol3D = { protein, molecule, dispose };
})();
