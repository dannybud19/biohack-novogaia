// Pointillist 3D viewer for proteins and ligands. Canvas 2D, no libraries.
//   const v = Viz3D(canvas, { width, height, stride, spin });
//   v.protein(data)                     data from /api/protein/<target>: atoms [[x,y,z,el,inPocket]], pocket {centre,size}, pose
//   v.ligand(data, { frame: "protein" | "own" })   atoms [[x,y,z,el]], bonds [[i,j,order]]
//   v.destroy()
// Drag to turn, scroll to zoom, double-click to reset. Pauses when off screen.
(() => {
  const TAU = Math.PI * 2;
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const EL = ["26,23,20", "4,71,255", "255,71,4", "242,166,0", "119,113,105"];   // C N O S other
  const ease = (t) => 1 - Math.pow(1 - Math.min(1, Math.max(0, t)), 3);

  function Viz3D(canvas, { width = 520, height = 380, stride = 1, spin = 0.25 } = {}) {
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    canvas.width = width * dpr; canvas.height = height * dpr;
    canvas.style.width = "100%"; canvas.style.maxWidth = width + "px"; canvas.style.aspectRatio = `${width} / ${height}`;
    canvas.style.touchAction = "none"; canvas.style.cursor = "grab";
    const g = canvas.getContext("2d");
    let pts = [], lig = null, box = null, centre = [0, 0, 0], radius = 1, mode = "protein";
    let yaw = 0.6, pitch = -0.25, zoom = 1, born = performance.now(), last = born, raf = 0, visible = true;
    let drag = null, idleSince = 0;

    function fit(coords) {
      const n = coords.length || 1;
      centre = [0, 1, 2].map((k) => coords.reduce((a, p) => a + p[k], 0) / n);
      const d = coords.map((p) => Math.hypot(p[0] - centre[0], p[1] - centre[1], p[2] - centre[2])).sort((a, b) => a - b);
      radius = Math.max(1, d[Math.floor(d.length * 0.92)] || 1);      // fit the bulk, not the farthest atom
    }

    function frame() {
      const now = performance.now();          // one clock for birth time and frames
      raf = requestAnimationFrame(frame);
      if (!visible) return;
      const dt = Math.min(0.1, (now - last) / 1000); last = now;
      if (!drag && !reduce && now - idleSince > 1200) yaw += dt * spin;
      const grow = reduce ? 1 : ease((now - born) / 1300);
      const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
      const S = (Math.min(width, height) * 0.42 * zoom) / radius;
      const project = (x, y, z, k = 1) => {
        x = (x - centre[0]) * k; y = (y - centre[1]) * k; z = (z - centre[2]) * k;
        const x1 = x * cy + z * sy, z1 = -x * sy + z * cy;
        const y1 = y * cp - z1 * sp, z2 = y * sp + z1 * cp;
        const persp = 4 / (4 - z2 / radius);
        return [width / 2 + x1 * S * persp, height / 2 - y1 * S * persp, z2 / radius];
      };
      g.setTransform(dpr, 0, 0, dpr, 0, 0);
      g.clearRect(0, 0, width, height);

      // pocket box, drawn as a faint dotted wireframe
      if (box) {
        const [c, s] = [box.centre, box.size];
        const corner = (i) => [c[0] + (i & 1 ? 1 : -1) * s[0] / 2, c[1] + (i & 2 ? 1 : -1) * s[1] / 2, c[2] + (i & 4 ? 1 : -1) * s[2] / 2];
        g.fillStyle = `rgba(4,71,255,${0.35 * grow})`;
        for (const [a, b] of [[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[4,6],[5,7],[0,4],[1,5],[2,6],[3,7]]) {
          const A = corner(a), B = corner(b);
          for (let t = 0; t <= 1; t += 0.05) {
            const P = project(A[0] + (B[0] - A[0]) * t, A[1] + (B[1] - A[1]) * t, A[2] + (B[2] - A[2]) * t, grow);
            g.fillRect(P[0] - 0.6, P[1] - 0.6, 1.2, 1.2);
          }
        }
      }
      // atoms, far to near
      const proj = pts.map((p) => { const P = project(p[0], p[1], p[2], grow); return [P[0], P[1], P[2], p[3], p[4]]; });
      proj.sort((a, b) => a[2] - b[2]);
      for (const [x, y, z, el, pocket] of proj) {
        const d = (z + 1) / 2;
        if (mode === "protein") {
          const a = (pocket ? 0.6 : 0.16) + (pocket ? 0.4 : 0.62) * d * d;
          const r = (pocket ? 1.8 : 1.1) + 1.4 * d;
          g.fillStyle = pocket ? `rgba(4,71,255,${a.toFixed(3)})` : `rgba(68,64,59,${a.toFixed(3)})`;
          g.fillRect(x - r / 2, y - r / 2, r, r);
        }
      }
      // ligand: bonds then atoms
      if (lig) {
        const P = lig.atoms.map((a) => project(a[0], a[1], a[2], lig.own ? grow : 1));
        const show = lig.own ? 1 : ease((now - born - 900) / 700);
        g.lineCap = "round";
        for (const [i, j, order] of lig.bonds) {
          const d = ((P[i][2] + P[j][2]) / 2 + 1) / 2;
          g.strokeStyle = lig.own ? `rgba(68,64,59,${(0.35 + 0.6 * d) * show})` : `rgba(255,71,4,${(0.5 + 0.5 * d) * show})`;
          g.lineWidth = lig.own ? (order > 1 ? 3 : 1.6) : 2;
          g.beginPath(); g.moveTo(P[i][0], P[i][1]); g.lineTo(P[j][0], P[j][1]); g.stroke();
        }
        lig.atoms.map((a, i) => [P[i], a[3]]).sort((a, b) => a[0][2] - b[0][2]).forEach(([p, el]) => {
          const d = (p[2] + 1) / 2, r = lig.own ? 5 + 5 * d : 2.5 + 1.5 * d;
          g.fillStyle = lig.own ? `rgba(${EL[el]},${(0.55 + 0.45 * d) * show})` : `rgba(255,71,4,${show})`;
          g.beginPath(); g.arc(p[0], p[1], r, 0, TAU); g.fill();
          if (lig.own) { g.strokeStyle = "rgba(253,252,252,.9)"; g.lineWidth = 1.5; g.stroke(); }
        });
      }
    }

    const down = (e) => { drag = { x: e.clientX, y: e.clientY, yaw, pitch }; canvas.setPointerCapture(e.pointerId); canvas.style.cursor = "grabbing"; };
    const move = (e) => {
      if (!drag) return;
      yaw = drag.yaw + (e.clientX - drag.x) * 0.01;
      pitch = Math.max(-1.4, Math.min(1.4, drag.pitch + (e.clientY - drag.y) * 0.01));
    };
    const up = () => { drag = null; idleSince = performance.now(); canvas.style.cursor = "grab"; };
    const wheel = (e) => { e.preventDefault(); zoom = Math.max(0.6, Math.min(3, zoom * (e.deltaY < 0 ? 1.08 : 0.93))); };
    const reset = () => { yaw = 0.6; pitch = -0.25; zoom = 1; };
    canvas.addEventListener("pointerdown", down);
    canvas.addEventListener("pointermove", move);
    canvas.addEventListener("pointerup", up);
    canvas.addEventListener("pointercancel", up);
    canvas.addEventListener("wheel", wheel, { passive: false });
    canvas.addEventListener("dblclick", reset);
    const io = new IntersectionObserver(([e]) => { visible = e.isIntersecting; });
    io.observe(canvas);
    raf = requestAnimationFrame(frame);

    return {
      protein(data) {
        mode = "protein";
        pts = data.atoms.filter((a, i) => a[4] || i % stride === 0);
        box = data.pocket && data.pocket.centre.every((v) => v != null) ? data.pocket : null;
        fit(data.atoms);
        if (data.pose) lig = { ...data.pose, own: false };
        born = performance.now();
      },
      ligand(data) {                      // a molecule on its own, centred in its own frame
        mode = "ligand"; pts = []; box = null;
        lig = { ...data, own: true };
        fit(data.atoms.map((a) => a.slice(0, 3)));
        radius *= 1.25;
        born = performance.now();
      },
      destroy() { cancelAnimationFrame(raf); io.disconnect(); },
    };
  }
  window.Viz3D = Viz3D;
})();
