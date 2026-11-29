// Spectra front end. Plain JS, no build step, nothing leaves this machine.
const $view = document.getElementById("view");
const { spectrum, mirror, fragments, animate, esc } = window.Plots;
const api = async (path, body) => {
  const r = await fetch(path, body !== undefined ? { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {});
  return r.json();
};
const n = (x) => (x == null ? "" : Number(x).toLocaleString("en-GB"));
const pc = (x) => (x == null ? "" : Math.round(x * 100));
let cleanup = [];
let viewerViews = [], views3d = [];
const onLeave = (f) => cleanup.push(f);
const REDUCE = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
let animQueued = false;
new MutationObserver(() => {
  if (animQueued) return;
  animQueued = true;
  requestAnimationFrame(() => { animQueued = false; animate($view); });
}).observe($view, { childList: true, subtree: true });

function chrome({ example = false, synthetic = false, here = "" } = {}) {
  document.title = example ? "Example run, invented data. Spectra" : synthetic ? "Synthetic placeholder. Spectra" : "Spectra";
  document.getElementById("banner").innerHTML = example ? `<div class="example"><b>Example run.</b> Invented data from the organisers' example set, not a real result.</div>`
    : synthetic ? `<div class="example synthetic"><b>Synthetic placeholder.</b> Made-up spectra and molecules on public PDB structures, standing in until the real results land.</div>` : "";
  document.getElementById("tabs").innerHTML = [["run", "Run"], ["results", "Results"], ["triage", "Triage"]]
    .map(([k, l]) => `<a href="#/${k}" class="${here === k ? "on" : ""}">${l}</a>`).join("");
}
const STATE_LABEL = { hit: "Hit", unsure: "Model unsure", no_signal: "No signal" };
const REVIEW_LABEL = { not_reviewed: "Not reviewed", confirmed: "Confirmed", rejected: "Rejected", unsure: "Unsure" };
const rule = (k) => `<div class="rule sp64"><span>${k}</span></div>`;
const SRC_DOT = { "Library 1": "d-l1", "Library 2": "d-l2", "Answer key": "d-key" };
const kcal = (x) => (x == null ? "" : x.toFixed(1).replace("-", "\u2212"));
// which library the merge took the submitted structure from; example runs have no merge, so their best candidate
const via = (m) => (m.merge === "library2" ? "Library 2" : m.merge ? "Library 1" : m.candidates[0].source);
const MERGE_SHORT = { library1: "Library 1", library2: "Library 2", library1_guess: "Library 1, below threshold" };

// ------------------------------------------------------------------ start: a protein in contour rings, from a public PDB entry
function rings(cv) {
  // dashed contour lines that breathe around the protein
  const g = cv.getContext("2d"), dpr = window.devicePixelRatio || 1;
  let raf = 0, W = 0, H = 0;
  const size = () => { W = cv.clientWidth; H = cv.clientHeight; cv.width = W * dpr; cv.height = H * dpr; };
  const frame = (now) => {
    const t = now / 1000;
    g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
    const cx = W / 2, cy = H * 0.56, m = Math.min(W * 0.6, H), N = 52, M = 180;
    g.lineWidth = 0.8; g.setLineDash([1.6, 3.2]);
    for (let k = 0; k < N; k++) {
      const u = k / (N - 1), base = m * (0.2 + 0.52 * u);
      g.strokeStyle = `rgba(64,66,54,${(0.34 * Math.pow(1 - u, 0.7)).toFixed(3)})`;
      g.beginPath();
      for (let j = 0; j <= M; j++) {
        const th = (j / M) * Math.PI * 2;
        const w = 0.05 * Math.sin(3 * th + 1.3 + t * 0.22 + u * 2.2) + 0.034 * Math.sin(5 * th - 0.7 - t * 0.16 + u * 3.1) + 0.016 * Math.sin(8 * th + t * 0.3 + u);
        const r = base * (1 + w * (0.35 + u));
        const x = cx + r * Math.cos(th) * 1.12, y = cy + r * Math.sin(th) * 0.9;
        j ? g.lineTo(x, y) : g.moveTo(x, y);
      }
      g.stroke();
    }
    if (!REDUCE) raf = requestAnimationFrame(frame);
  };
  size(); frame(performance.now());
  window.addEventListener("resize", size);
  return () => { cancelAnimationFrame(raf); window.removeEventListener("resize", size); };
}

// the start page's story, on a 14 s loop: peaks rise from a spectrum, their tops gather into the molecule,
// and the molecule flies into its protein's pocket. Each loop moves on to the next public complex
// (trypsin, streptavidin, carbonic anhydrase, HIV protease), so every pocket shown is a real one.
const STORY_T = 14;
function story(hero, svg, box, beats, cap, first, ctl) {
  const NS = "http://www.w3.org/2000/svg";
  const mk = (tag, attrs, parent = svg) => { const e = document.createElementNS(NS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); parent.appendChild(e); return e; };
  const ease = (x) => { x = Math.min(1, Math.max(0, x)); return x < 0.5 ? 4 * x * x * x : 1 - Math.pow(-2 * x + 2, 3) / 2; };
  const clamp = (x) => Math.min(1, Math.max(0, x));
  const lerp = (a, b, f) => a + (b - a) * f;
  const M = window.Motion, molEl = document.getElementById("heroMol");
  svg.innerHTML = "";
  const axis = mk("line", { class: "s-axis" });
  const scan = mk("line", { class: "s-scan" });
  const lead = mk("polyline", { class: "s-lead", pathLength: 1 });
  const halo = mk("circle", { class: "s-halo", r: 20 });
  const dot = mk("circle", { class: "s-dot", r: 4.5 });
  const g = mk("g", {});                                  // everything that depends on the molecule
  const formula = mk("text", { class: "s-formula" });
  const label = document.createElement("div");
  label.className = "callout";
  hero.appendChild(label);
  const lis = [...beats.children];

  // per molecule: bars, peak labels, atoms, bonds, the label text
  let d, bars, top3, labels, bonds, atoms, mx, my, bw, bh, lo, hi;
  const build = (x) => {
    d = x;
    g.innerHTML = "";
    g.style.visibility = "hidden";                      // until the first frame places everything
    bars = d.peaks.map(() => mk("line", { class: "s-bar" }, g));
    top3 = [...d.peaks.keys()].sort((a, b) => d.peaks[b][1] - d.peaks[a][1]).slice(0, 3);
    labels = top3.map((i) => { const t = mk("text", { class: "s-mz" }, g); t.textContent = d.peaks[i][0].toFixed(2); return t; });
    bonds = d.bonds.map(([, , o]) => [mk("line", { class: "s-bond" }, g), o === 2 ? mk("line", { class: "s-bond" }, g) : null]);
    atoms = d.atoms.map(([, , el]) => {
      const a = mk("g", {}, g);
      mk("circle", { class: el === "C" ? "s-c" : "s-het", r: el === "C" ? 3.2 : 9 }, a);
      if (el !== "C") { const t = mk("text", { class: "s-el" }, a); t.textContent = el; }
      return a;
    });
    const xs = d.atoms.map((a) => a[0]), ys = d.atoms.map((a) => a[1]);
    bw = Math.max(...xs) - Math.min(...xs) || 1; bh = Math.max(...ys) - Math.min(...ys) || 1;
    mx = (Math.max(...xs) + Math.min(...xs)) / 2; my = (Math.max(...ys) + Math.min(...ys)) / 2;
    const mzs = d.peaks.map((p) => p[0]);
    lo = Math.max(0, Math.min(...mzs) - 0.08 * (Math.max(...mzs) - Math.min(...mzs)) - 10); hi = Math.max(...mzs) * 1.04 + 10;
    formula.textContent = `${d.formula}, ${d.name}`;
    const chains = new Set(d.pocket.map((r) => r[0])).size > 1;
    const near = d.pocket.slice(0, 3).map((r) => `${r[2]}${r[1]}${chains ? r[0] : ""}`);
    label.innerHTML = `<span class="tag">Binding site</span><b>Seated in ${esc(d.protein)}'s pocket</b>
      <span>Lined by ${near.slice(0, -1).join(", ")} and ${near[near.length - 1]}, ${d.pocket.length} residues within 4.5 Å. Crystal pose from PDB ${esc(d.pdb)}.</span>`;
    cap.textContent = `Illustration: ${d.name} in ${d.protein}, PDB ${d.pdb}, public domain`;
  };
  build(first);

  let L = null;
  const layout = () => {
    const hr = hero.getBoundingClientRect(), br = box.getBoundingClientRect();
    L = { x: br.left - hr.left, y: br.top - hr.top, w: br.width, h: br.height, hw: hr.width, hh: hr.height, left: hr.left, top: hr.top };
    svg.setAttribute("width", hr.width); svg.setAttribute("height", hr.height);
  };
  layout();

  // the callout: a dot on the pocket, an orange leader out to a spot the protein doesn't cover
  let calloutOn = false, breathe = null;
  const place = () => {
    const pts = ctl.outline().map((q) => [q.x - L.left, q.y - L.top]);
    const w = label.offsetWidth || 300, h = label.offsetHeight || 140, pad = 18;
    const right = (L.hw + Math.min(L.hw, 1280)) / 2 - 48;
    const clear = (x, y) => x >= 0 && y >= 0 && x + w <= L.hw && y + h <= L.hh && !pts.some(([px, py]) => px > x - pad && px < x + w + pad && py > y - pad && py < y + h + pad);
    const spots = [[right - w, 232], [right - w, P[1] - h / 2], [right - w, L.hh - h - 60], [L.x, L.y], [L.x, L.y + 40]];
    for (let yy = 232; yy < L.hh - h; yy += 24) spots.push([right - w, yy]);
    const [lx, ly] = spots.find(([x, y]) => clear(x, y)) || [L.x, L.y];
    return [lx, ly, w];
  };
  const callout = (on, instant) => {
    if (on === calloutOn) return;
    calloutOn = on;
    if (breathe) { breathe.stop(); breathe = null; }
    if (on) {
      const [lx, ly, w] = place();
      const t = label.querySelector("b"), mid = ly + t.offsetTop + Math.min(t.offsetHeight, 32) / 2;
      const toRight = lx > P[0], ex = toRight ? lx - 14 : lx + w + 14;
      lead.setAttribute("points", `${P[0]},${P[1]} ${ex + (toRight ? -42 : 42)},${mid} ${ex},${mid}`);
      label.style.left = `${lx}px`; label.style.top = `${ly}px`;
      [halo, dot].forEach((c) => { c.setAttribute("cx", P[0]); c.setAttribute("cy", P[1]); });
    }
    if (instant || !M || REDUCE) {
      dot.style.transform = halo.style.transform = on ? "scale(1)" : "scale(0)";
      halo.style.opacity = on ? 0.3 : 0; dot.style.opacity = on ? 1 : 0;
      lead.style.strokeDashoffset = on ? 0 : 1;
      [...label.children].forEach((x) => { x.style.opacity = on ? 1 : 0; x.style.transform = "none"; });
      return;
    }
    if (on) {
      M.animate(dot, { scale: [0, 1], opacity: [0, 1] }, { type: "spring", bounce: 0.45, duration: 0.6 });
      M.animate(halo, { scale: [0, 1], opacity: [0, 0.3] }, { type: "spring", bounce: 0.2, duration: 0.9 });
      M.animate(lead, { strokeDashoffset: [1, 0] }, { duration: 0.7, delay: 0.25, ease: [0.22, 1, 0.36, 1] });
      M.animate([...label.children], { opacity: [0, 1], y: [10, 0] }, { type: "spring", bounce: 0.15, duration: 0.7, delay: M.stagger(0.08, { startDelay: 0.6 }) });
      setTimeout(() => { if (calloutOn) breathe = M.animate(halo, { scale: [1, 1.4, 1], opacity: [0.3, 0.12, 0.3] }, { duration: 2.6, repeat: Infinity, ease: "easeInOut" }); }, 900);
    } else {
      M.animate([...label.children], { opacity: 0, y: -6 }, { duration: 0.3, ease: "easeIn" });
      M.animate(lead, { strokeDashoffset: 1 }, { duration: 0.45, ease: [0.64, 0, 0.78, 0] });
      M.animate([dot, halo], { scale: 0, opacity: 0 }, { duration: 0.35, delay: 0.2, ease: "easeIn" });
    }
  };

  let P = null, shown = false, raf = 0, t0 = performance.now(), busy = false, alive = true;
  // between loops: the protein fades out, the next one swaps in and fades up
  const next = async () => {
    busy = true;
    const nd = await api(`/api/hero/story?i=${(d.i + 1) % d.n}`);
    if (!alive) return;
    callout(false, true); P = null;
    if (shown) { ctl.clearLigand(); shown = false; }
    const fade = (from, to, duration, ease) => (M && !REDUCE    // driven per frame, so it never waits on the compositor
      ? M.animate(from, to, { duration, ease, onUpdate: (o) => (molEl.style.opacity = o) }).finished : ((molEl.style.opacity = to), Promise.resolve()));
    await fade(1, 0, 0.45, "easeIn");
    await ctl.swap(`/api/hero.pdb?id=${nd.pdb}`);
    if (!alive) return;
    build(nd);
    fade(0, 1, 0.6, "easeOut");
    t0 = performance.now(); busy = false;
  };
  const frame = (now, fixed) => {
    if (!alive) return;
    if (busy && fixed == null) { raf = requestAnimationFrame(frame); return; }
    const T = fixed != null ? fixed : (now - t0) / 1000;
    g.style.visibility = "visible";
    if (T >= STORY_T && fixed == null) { next(); raf = requestAnimationFrame(frame); return; }
    const x0 = L.x + 8, x1 = L.x + L.w - 8, base = L.y + L.h - 22, H = L.h - 56;
    const sx = (mz) => lerp(x0, x1, (mz - lo) / (hi - lo));
    const tops = d.peaks.map(([mz, h], i) => [sx(mz), base - h * H * ease((T - 0.3 - i * 0.28) / 0.6)]);
    // 1. read: bars rise, a scan line passes
    const off = 1 - ease((T - 4.2) / 1.8);                                  // how much is still a spectrum
    axis.setAttribute("x1", x0 - 4); axis.setAttribute("x2", x1 + 4); axis.setAttribute("y1", base); axis.setAttribute("y2", base);
    axis.style.opacity = clamp(T / 0.4) * off;
    const sc = clamp((T - 0.3) / 2.6);
    scan.setAttribute("x1", lerp(x0, x1, sc)); scan.setAttribute("x2", lerp(x0, x1, sc)); scan.setAttribute("y1", base - H - 6); scan.setAttribute("y2", base);
    scan.style.opacity = T > 0.3 && T < 3.1 ? 0.6 : 0;
    bars.forEach((b, i) => {
      const [x, y] = tops[i];
      b.setAttribute("x1", x); b.setAttribute("x2", x); b.setAttribute("y1", base); b.setAttribute("y2", lerp(base, y, off));
      b.style.opacity = off;
    });
    labels.forEach((t, k) => { const [x, y] = tops[top3[k]]; t.setAttribute("x", x); t.setAttribute("y", y - 8); t.style.opacity = clamp((T - 2.6) / 0.5) * off; });
    // 2. identify: tops travel to atom positions; bonds draw in
    const s = Math.min((L.w - 90) / bw, (L.h - 80) / bh, 40), C = [L.x + L.w / 2, L.y + L.h / 2 - 8];
    let f = 0;
    if (T >= 8.2) {
      if (!P) { ctl.pause(); const r = ctl.screenOf(d.centre); P = [r.x - L.left, r.y - L.top]; }   // 3Dmol answers in window coordinates
      f = ease((T - 8.2) / 1.7);
    }
    const shrink = 1 - 0.7 * f, cx = P ? lerp(C[0], P[0], f) : C[0], cy = P ? lerp(C[1], P[1], f) - Math.sin(f * Math.PI) * 60 : C[1];
    const pos = d.atoms.map(([ax, ay], i) => {
      const A = [cx + (ax - mx) * s * shrink, cy - (ay - my) * s * shrink];
      const m = ease((T - 4.2 - (i * 0.6) / d.atoms.length) / 1.6);
      const [bx, by] = tops[i % tops.length];
      return [lerp(bx, A[0], m), lerp(by, A[1], m), m];
    });
    const molFade = (1 - clamp((f - 0.72) / 0.28)) * clamp((T - 3.9) / 0.3);
    const atomScale = Math.min(1, s / 26);
    atoms.forEach((a, i) => {
      const [x, y, m] = pos[i];
      a.setAttribute("transform", `translate(${x},${y}) scale(${lerp(0.7, 1, m) * (0.55 + 0.45 * shrink) * atomScale})`);
      a.style.opacity = molFade;
    });
    const k = ease((T - 6.0) / 0.9);
    bonds.forEach(([l1, l2], j) => {
      const [a, b] = d.bonds[j], [ax, ay] = pos[a], [bx2, by2] = pos[b];
      const len = Math.hypot(bx2 - ax, by2 - ay) || 1, gap = 3.2 * shrink * atomScale, nx = -(by2 - ay) / len * gap, ny = (bx2 - ax) / len * gap;
      [[l1, 0], [l2, 1]].forEach(([l, o]) => {
        if (!l) return;
        l.setAttribute("x1", ax + nx * o); l.setAttribute("y1", ay + ny * o); l.setAttribute("x2", lerp(ax, bx2, k) + nx * o); l.setAttribute("y2", lerp(ay, by2, k) + ny * o);
        l.style.opacity = k > 0 ? molFade : 0;
      });
    });
    formula.setAttribute("x", C[0]); formula.setAttribute("y", L.y + L.h + 4);
    formula.style.opacity = clamp((T - 6.6) / 0.5) * (1 - clamp((T - 8.2) / 0.4));
    // 3. bind: the molecule settles into the pocket, which answers with a callout
    if (P) {
      if (f > 0.82 && !shown) { ctl.showLigand(d.sdf, d.pocket); shown = true; }
      if (f >= 1 && T < 12.9) callout(true, fixed != null);
      if (T >= 12.9) callout(false, fixed != null);
    }
    const beat = T < 4 ? 0 : T < 8.2 ? 1 : 2;
    lis.forEach((li, i) => { li.classList.toggle("on", i === beat); li.querySelector("s").style.width = i === beat ? `${100 * clamp(beat === 0 ? T / 4 : beat === 1 ? (T - 4) / 4.2 : (T - 8.2) / 5.8)}%` : "0"; });
    if (fixed == null) raf = requestAnimationFrame(frame);
  };
  const still = parseFloat((location.hash.match(/story=([\d.]+)/) || [])[1]);   // #/?story=11&s=2 holds one moment of one complex, for screenshots
  const held = REDUCE || !isNaN(still) ? (isNaN(still) ? 11 : still) : null;
  const onResize = () => { layout(); P = null; callout(false, true); if (held != null) frame(0, held); };
  window.addEventListener("resize", onResize);
  if (held != null) frame(0, held); else raf = requestAnimationFrame(frame);
  return () => { alive = false; cancelAnimationFrame(raf); window.removeEventListener("resize", onResize); if (breathe) breathe.stop(); label.remove(); };
}

async function viewStart() {
  const s = await api("/api/state");
  if (s.run_state === "running") { location.hash = "#/run"; return; }
  chrome({ here: "" });
  const kind = (x) => (x.kind === "real" ? "Real" : x.kind === "synthetic" ? "Synthetic" : "Example");
  $view.innerHTML = `
    <section class="hero3">
      <canvas class="rings" id="rings"></canvas>
      <div class="hero-mol" id="heroMol" title="Drag to turn"></div>
      <div class="hero-in">
        <div class="hero-top">
          <h1 class="display xl">From spectrum to molecule,<br>and what it binds</h1>
          <p class="aside">Reads every peak, matches two libraries, docks the binders. Runs on this machine.</p>
        </div>
        <div class="row sp32">
          <button class="btn fill lg" id="add">Add images</button>
          ${s.project.exists ? `<button class="btn lg" id="project">Project data, ${n(s.project.n)} images</button>` : ""}
          ${s.example.n ? `<button class="btn ghost lg" id="example">Try the example</button>` : ""}
        </div>
        <p class="tiny sp16" id="note">${s.tesseract ? "" : "Tesseract isn't installed, so real runs stop at reading"}</p>
        <div class="story-box" id="storyBox"></div>
        <ol class="beats" id="beats">${["Read the peaks", "Name the molecule", "Find what it binds"].map((t, i) => `<li><b>0${i + 1}</b>${t}<i><s></s></i></li>`).join("")}</ol>
      </div>
      <svg class="story" id="story" aria-hidden="true"></svg>
      <span class="hero-cap tiny" id="heroCap"></span>
    </section>
    ${s.runs.length ? `${rule(1)}<div class="row between sp24"><h2 class="heading">Open a run</h2><span class="tag">${n(s.runs.length)} on this machine</span></div>
      <div class="runs sp24">${s.runs.slice(0, 6).map((x) => `<button class="run" data-run="${esc(x.name)}"><span class="tag ${x.kind}">${kind(x)}</span>
        <span class="big-n">${n(x.images)}</span><span class="small">images</span><span class="tiny">${esc(x.name.slice(6, 8))}/${esc(x.name.slice(4, 6))} ${esc(x.name.slice(9, 11))}:${esc(x.name.slice(11, 13))}</span></button>`).join("")}</div>` : ""}`;
  onLeave(rings(document.getElementById("rings")));
  const molEl = document.getElementById("heroMol");
  const first = +((location.hash.match(/[?&]s=(\d+)/) || [])[1] || 0);
  api(`/api/hero/story?i=${first}`).then(async (d) => {
    const h = await window.Mol3D.hero(molEl, `/api/hero.pdb?id=${d.pdb}`);
    if (!h) return;
    if (!document.body.contains(molEl)) return window.Mol3D.dispose(h);
    onLeave(() => window.Mol3D.dispose(h));
    onLeave(story(molEl.parentElement, document.getElementById("story"), document.getElementById("storyBox"), document.getElementById("beats"), document.getElementById("heroCap"), d, h));
  });

  const note = (t) => (document.getElementById("note").textContent = t);
  const go = async (body) => {
    const r = await api("/api/source", body);
    if (!r.n_images) return note("No PNG or JPG images found there.");
    const run = await api("/api/run", {});
    if (run.ok === false) return note(run.error || "Couldn't start the run.");
    location.hash = "#/run";
  };
  document.getElementById("add").onclick = () => document.getElementById("picker").click();
  document.getElementById("picker").onchange = async (e) => {
    const files = [...e.target.files].filter((f) => /\.(png|jpe?g)$/i.test(f.name));
    e.target.value = "";
    if (!files.length) return note("That folder has no PNG or JPG images.");
    const batch = new Date().toISOString().replace(/\D/g, "").slice(0, 14), btn = document.getElementById("add");
    btn.disabled = true;
    for (let k = 0; k < files.length; k++) {
      btn.textContent = `Adding ${k + 1} of ${files.length}`;
      await fetch(`/api/upload?batch=${batch}&name=${encodeURIComponent(files[k].name)}`, { method: "POST", body: files[k] });
    }
    go({ kind: "upload", batch });
  };
  const bind = (id, f) => { const el = document.getElementById(id); if (el) el.onclick = (e) => { e.preventDefault(); f(); }; };
  bind("project", () => go({ kind: "project" }));
  bind("example", () => go({ kind: "example" }));
  document.querySelectorAll("[data-run]").forEach((b) => (b.onclick = async () => { await api("/api/source", { kind: "run", name: b.dataset.run }); location.hash = "#/results"; }));
}

// ------------------------------------------------------------------ run
const STAGE_TITLE = { read: "Reading images", lib1: "Matching Library 1", lib2: "Matching Library 2" };
const STAGE_SUB = { read: "Axes, ticks, every bar, the printed header", lib1: "Against measured spectra of known molecules", lib2: "Exact mass, then predicted fragments" };
async function viewRun() {
  const want = (location.hash.match(/stage=(read|lib1|lib2)/) || [])[1];
  const wantId = decodeURIComponent((location.hash.match(/[?&]id=([^&]+)/) || [])[1] || "");
  $view.innerHTML = `<nav class="steps sp16" id="stepper" aria-label="Pipeline stages"></nav><div id="stage" class="sp56"></div>
    <div class="rule sp64" style="background-size:6px 4px"></div><details id="logbox" class="logbox sp24"><summary>Process log</summary><div class="log sp16" id="log"></div></details>`;
  let timer = 0, shown = "";
  onLeave(() => clearTimeout(timer));
  const tick = async () => {
    const r = await api("/api/run");
    chrome({ example: r.example, synthetic: r.synthetic, here: "run" });
    if (r.state === "idle" && !r.run_dir) {
      $view.innerHTML = `<div class="card sp40" style="text-align:center;padding:64px"><h2 class="heading">Nothing has run yet</h2><p class="sp24"><a class="btn fill" href="#/">Start a run</a></p></div>`;
      return;
    }
    const cur = Math.max(0, r.stage), st = r.stages[cur] || {};
    const key = want || (r.state === "done" ? "read" : st.key || "read");
    // the step track: number, name, state, and a thin line that fills as the stage runs
    const steps = [...r.stages.map((x) => ({ ...x, title: STAGE_TITLE[x.key] })), { key: "results", title: "Results", status: r.state === "done" ? "done" : "pending" }];
    document.getElementById("stepper").innerHTML = steps.map((x, i) => {
      const frac = x.status === "done" ? 1 : x.status === "running" && x.total ? Math.min(1, x.done / x.total) : 0;
      const state = x.status === "done" ? "Done" : x.status === "skipped" ? "Skipped" : x.status === "failed" ? "Failed"
        : x.status === "running" ? (x.total ? `${n(x.done)} of ${n(x.total)}` : "Running") : "Waiting";
      const on = x.key === "results" ? false : key === x.key;
      const inner = `<b>0${i + 1}</b><span class="nm">${x.title}</span><span class="st">${state}</span><i class="${x.status === "skipped" ? "skip" : ""}"><s style="width:${frac * 100}%"></s></i>`;
      const href = x.key === "results" ? "#/results" : `#/run?stage=${x.key}`;
      const live = x.status === "done" || x.status === "skipped" || x.status === "failed" || x.status === "running";
      return live ? `<a class="step2 ${x.status} ${on ? "on" : ""}" href="${href}">${inner}</a>` : `<span class="step2 ${x.status}">${inner}</span>`;
    }).join("");
    const log = document.getElementById("log");
    log.textContent = r.log.join("\n") || "No output yet.";
    log.scrollTop = log.scrollHeight;
    const skipped = (r.stages.find((s) => s.key === key) || {}).status === "skipped";
    const v = skipped ? { reason: (r.stages.find((s) => s.key === key) || {}).detail } : await api(`/api/stage/${key}${wantId ? `?id=${encodeURIComponent(wantId)}` : ""}`);
    const sig = key + ":" + (v.id || v.reason) + ":" + r.state;
    if (sig !== shown) { shown = sig; document.getElementById("stage").innerHTML = stageView(key, v, r); }
    if (r.state === "failed" && !document.getElementById("failnote")) {
      document.getElementById("stage").insertAdjacentHTML("afterbegin", `<div class="warn sp8" id="failnote" style="max-width:720px;margin:0 auto 24px"><span class="dot" style="background:var(--critical);margin-top:6px"></span><span>${esc(r.error)}</span></div>`);
    }
    if (r.state === "running") timer = setTimeout(tick, 900);
    else if (r.state === "done" && !want && shown && !sessionStorage.getItem("sawResults:" + r.run_dir)) {
      sessionStorage.setItem("sawResults:" + r.run_dir, "1");
      timer = setTimeout(() => { if (location.hash.startsWith("#/run")) location.hash = "#/results"; }, 2400);
    }
  };
  tick();
}

function stageNav(key, v) {
  if (!v.ids || !v.ids.length || !v.id) return "";
  const i = v.ids.indexOf(v.id);
  const go = (j, l, label) => (j >= 0 && j < v.ids.length ? `<a href="#/run?stage=${key}&id=${encodeURIComponent(v.ids[j])}" aria-label="${label}">${l}</a>` : `<span aria-disabled="true">${l}</span>`);
  return `<div class="row"><div class="pager">${go(i - 1, "←", "Previous")}<span class="pos"><b>${n(i + 1)}</b> of ${n(v.ids.length)}</span>${go(i + 1, "→", "Next")}</div>
    <a class="btn sm" href="#/spectrum/${encodeURIComponent(v.id)}">Open ${esc(v.id)} <span aria-hidden="true">↗</span></a></div>`;
}

function stageView(key, v, r) {
  const head = `<div class="row between" style="align-items:flex-end"><div><h2 class="heading">${STAGE_TITLE[key]}</h2><p class="small sp8">${STAGE_SUB[key]}</p></div>${stageNav(key, v)}</div>`;
  if (!v.id) {
    const skipped = (r.stages.find((x) => x.key === key) || {}).status === "skipped";
    return `${head}<div class="note sp32"><span class="tag">${skipped ? "Skipped" : "Nothing yet"}</span><p>${esc(v.reason || "Nothing to show yet.")}</p></div>`;
  }
  const s = r.stats, done = r.state === "done", sofar = done ? "" : " so far";
  const tile = (k, val, sub = "") => `<div class="card stat"><div class="k">${k}</div><div class="v">${val}</div>${sub ? `<div class="s">${sub}</div>` : ""}</div>`;
  if (key === "read") {
    const hdr = Object.entries(v.header);
    return `${head}<div class="grid3 sp32">
        ${tile("Peaks in this spectrum", `<span data-count="${v.peaks.length}">0</span>`)}
        ${tile(`Spectra read${sofar}`, `<span data-count="${Math.max(s.spectra, (v.ids || []).length)}">0</span>`, s.images ? `${n(s.images)} images, ${n(s.stacked)} stacked` : "")}
        ${tile("Header fields read", `<span data-count="${hdr.length}">0</span><small> of 7</small>`, hdr.length ? "printed on the image" : "no header printed")}
      </div>
      <div class="card white sp16 split"><div><div class="row between"><span class="title mono">${esc(v.id)}</span><span class="small">${esc(v.image)}${v.n_panels > 1 ? `, panel ${"abcdefgh"[v.panel]}` : ""}</span></div>
        <div class="sp16">${spectrum(v.peaks)}</div></div>
        <aside><span class="small">Header read</span><div class="facts sp16">${hdr.length ? hdr.map(([k, val]) => `<span class="k">${k}</span><span class="mono">${esc(val)}</span>`).join("") : `<span class="k">none printed</span><span></span>`}</div></aside></div>`;
  }
  if (key === "lib1") {
    return `${head}<div class="grid3 sp32">
        ${tile(`<span class="dot d-l1"></span>Cosine similarity`, v.score == null ? "n/a" : `<span data-count="${v.score}" data-dp="2">0.00</span>`, "1.00 is identical")}
        ${tile("Peaks matched", `<span data-count="${(v.pairs || []).length}">0</span><small> of ${v.query.length}</small>`, "within 0.07 m/z")}
        ${tile(`Named by Library 1${sofar}`, `<span data-count="${s.lib1}">0</span>`, `of ${n(s.spectra)} spectra`)}
      </div>
      <div class="card white sp16">${v.library ? mirror(v.query, v.library, v.pairs || [], { width: 1100, height: 360, topLabel: `${v.id}, read from the image`, bottomLabel: `Library spectrum, ${v.library.name || v.inchikey14}` }) : spectrum(v.query, { width: 1100 })}
        <div class="legend sp16"><span><i style="background:var(--ink)"></i>Read from the image</span><span><i style="background:var(--violet)"></i>Measured library spectrum</span><span><span class="dot d-l1"></span>Matched peak</span></div>
        ${v.library ? "" : `<p class="small sp16">${esc(v.reason)}</p>`}</div>`;
  }
  const L = v.ladder || [], top = (v.ranked || [])[0], all = L.length ? L[0].n : 0;
  return `${head}<div class="grid3 sp32">
      ${tile(`<span class="dot d-l2"></span>Survive at 10 ppm`, `<span data-count="${L.length ? L[L.length - 1].n : 0}">0</span><small> of ${n(all)}</small>`, "candidates with the right mass")}
      ${top ? tile("Intensity explained", `<span data-count="${pc(top.explained)}">0</span><small>%</small>`, `${top.matched} observed ${top.matched === 1 ? "peak" : "peaks"} explained by predicted fragments`) : tile("Intensity explained", "n/a", "no candidate survives 10 ppm")}
      ${tile(`Named by Library 2${sofar}`, `<span data-count="${s.lib2}">0</span>`, `of ${n(s.spectra)} spectra`)}
    </div>
    <div class="grid-l2 sp16">
      <div class="card white"><div class="title">Candidates that fit the precursor${v.observed_mz ? `, m/z <span class="mono">${v.observed_mz}</span>` : ""}</div>
        <div class="ladder sp24">${L.map((x, i) => `<span class="lb">${x.ppm == null ? "All candidates" : `within ${n(x.ppm)} ppm`}</span><div class="track"><div class="fill" data-w="${all ? Math.max(1.5, (100 * x.n) / all) : 0}" data-delay="${i * 260}" style="${x.ppm == null ? "background:var(--ash)" : ""}"></div></div><span class="n" data-count="${x.n}" data-delay="${i * 260}">0</span>`).join("")}</div></div>
      ${top ? `<div class="card white"><div class="row between"><span class="title">Best candidate <span class="mono">${esc(top.candidate_id)}</span>, ${esc(top.formula)}</span><span class="small">as ${esc(top.adduct)}</span></div>
        <div class="sp16">${fragments(v.observed, top.predicted, top.matched_mz, { width: 680, height: 240 })}</div>
        <div class="legend sp8"><span><i style="background:var(--ink)"></i>Explained peak</span><span><i style="background:var(--ash)"></i>Unexplained</span><span><i style="background:var(--ember)"></i>Predicted fragment</span></div></div>` : `<div class="note"><span class="tag">No candidate</span><p>Nothing in the candidate list has this precursor mass within 10 ppm.</p></div>`}
    </div>`;
}

// ------------------------------------------------------------------ results
async function viewResults() {
  const r = await api("/api/results");
  chrome({ example: r.example, synthetic: r.synthetic, here: "results" });
  if (!r.run_dir) { $view.innerHTML = `<div class="card sp40" style="text-align:center;padding:64px"><h2 class="heading">No run yet</h2><p class="sp24"><a class="btn fill" href="#/">Start a run</a></p></div>`; return; }
  const s = r.stats, a = r.accuracy, e = a && a.extraction;
  const subm = r.molecules.filter((m) => m.submitted), named = subm.length;
  const l1 = subm.filter((m) => via(m) === "Library 1").length, l2 = named - l1, guess = subm.filter((m) => m.merge === "library1_guess").length;
  const ev = r.evaluation || {}, B = r.binding;
  const withGuess = r.binding.targets.filter((t) => t.picks.length).length;
  $view.innerHTML = `
    <span class="tag sp16">Results</span>
    <h1 class="display sp24"><span class="fig">${n(s.spectra)}</span> spectra read,<br><span class="fig">${n(named)}</span> molecules named</h1>
    <div class="grid4 sp40">
      <div class="card stat"><div class="k">Spectra read</div><div class="v" data-count="${s.spectra}">0</div><div class="s">${n(s.images)} images, ${n(s.stacked)} stacked</div></div>
      <div class="card stat"><div class="k">Molecules named</div><div class="v" data-count="${named}">0</div>
        ${r.example ? `<div class="s">from the example's answer key</div>` : `<div class="bar"><span style="flex:${l1 || 0.0001};background:var(--violet)"></span><span style="flex:${l2 || 0.0001};background:var(--ember)"></span></div><div class="legend sp8"><span><span class="dot d-l1"></span><b>${n(l1)}</b>&nbsp;Library 1</span><span><span class="dot d-l2"></span><b>${n(l2)}</b>&nbsp;Library 2</span></div>${guess ? `<div class="s">${n(guess)} of Library 1's below the merge threshold</div>` : ""}`}</div>
      <div class="card stat"><div class="k">Proteins with a binder</div><div class="v"><span data-count="${withGuess}">0</span> <small>of 5</small></div><div class="s">${B.docked ? `${n(s.docked_molecules)} molecules docked into each pocket` : B.has_rows ? "ranked picks, no docking scores" : "no docking yet"}${B.manual ? `, ${B.manual} picked by hand` : ""}</div></div>
      <div class="card stat"><div class="k">Peak recall</div><div class="v">${e ? `<span data-count="${pc(e.recall)}">0</span><small>%</small>` : `<small>not measured</small>`}</div>
        <div class="s">${e ? `${pc(e.precision)}% precision on ${n(e.n_charts)} test charts` : ""}</div></div>
    </div>
    ${e ? `<details class="logbox sp24" id="acc"><summary>Accuracy by image style</summary>
      <div class="card sp16"><p class="small" style="margin:0 0 20px">Measured on ${n(e.n_charts)} test charts drawn from made-up spectra, median m/z error ${e.mz_med}.
        ${a.extractor_now && !a.extractor_now.startsWith(e.commit) ? `Extractor ${esc(e.commit)} at the time, ${esc(a.extractor_now)} now.` : ""} ${a.top1 ? "" : "Molecule top-1 accuracy not measured yet."}</p>${styleBars(a.styles)}</div></details>` : ""}

    ${rule(1)}<div class="row between sp24"><h2 class="heading">Binders</h2><span class="tag">Click a protein to explore it</span></div>
    <div class="proteins sp24" id="proteins">${r.binding.targets.map((t, i) => `
      <button class="pcard" data-t="${t.id}" aria-label="Explore protein ${t.id.replace("target_", "")}"><div class="pview" id="pc${i}"></div><span class="explore">Explore</span><div class="pn">Protein <span class="fig">${t.id.replace("target_", "")}</span>${r.proteins_from && r.proteins_from[t.id] ? `<span class="tiny" style="display:block;letter-spacing:0">stand-in, PDB ${esc(r.proteins_from[t.id])}</span>` : ""}</div>
        ${t.picks.length ? t.picks.map((p) => { const m = r.molecules.find((x) => x.id === p.spectrum_id); const c = m && m.candidates[0];
          return `<div class="pick"><span class="r">${esc(p.rank)}</span>${c ? `<span class="dot ${SRC_DOT[c.source]}"></span>` : ""}<b>${esc(p.spectrum_id)}</b>${p.manual ? `<span class="hand" title="${esc(p.reason || "Picked by hand")}">hand</span>` : ""}<span class="f">${c ? esc(c.formula) : ""}</span>${p.score != null ? `<span class="kc">${kcal(p.score)}</span>` : ""}</div>`; }).join("") : `<div class="pick"><span class="f" style="margin:0">No guess yet</span></div>`}
        ${t.scored ? `<div class="pmeta">Best of ${n(t.scored)} docked <span class="kc">${kcal(t.best)}</span></div>` : ""}
      </button>`).join("")}</div>

    ${rule(2)}<div class="row between sp24"><h2 class="heading">Molecules</h2><a class="btn sm" href="#/triage">Review all ${n(s.spectra)}</a></div>
    ${named ? `<div class="card white sp24" style="padding:12px 24px"><table><tbody>${subm.map((m) => { const c = m.candidates[0]; return `<tr>
        <td style="width:110px"><a class="mono" href="#/spectrum/${encodeURIComponent(m.id)}">${esc(m.id)}</a></td>
        <td style="width:150px" class="mono">${esc(c.formula)}</td>
        <td><span class="src"><span class="dot ${SRC_DOT[c.source]}"></span>${esc(MERGE_SHORT[m.merge] || c.source)}</span></td>
        <td class="small" style="text-align:right">${c.source === "Library 1" && c.score != null ? `cosine ${c.score.toFixed(2)}` : c.source === "Library 2" ? [c.candidate_id && esc(c.candidate_id), c.n_window != null && `${n(c.n_window)} in mass window`, c.score != null && `score ${c.score.toFixed(2)}`].filter(Boolean).join(", ") : ""}</td></tr>`; }).join("")}</tbody></table></div>`
      : `<div class="card sp24" style="text-align:center;padding:48px"><p class="small">No library results yet</p></div>`}

    ${rule(3)}<div class="row between sp24"><h2 class="heading">Submission</h2></div>
    <div class="grid4 sp24">${r.checks.map((c) => `<div class="card"><div class="row"><span class="dot" style="background:var(--${c.ok ? "good" : "neutral"})"></span><span class="mono">${esc(c.name)}</span></div><div class="small sp8">${esc(c.detail)}</div></div>`).join("")}</div>
    ${ev.ran ? `<details class="logbox sp24"><summary>Evaluator${Object.keys(ev.audit).length ? `: ${Object.entries(ev.audit).map(([k, v]) => `${v} ${k}`).join(", ")} of ${Object.values(ev.audit).reduce((a, b) => a + b, 0)} picks traced` : ""}${ev.reasons.length ? ` (${esc(ev.reasons.join("; "))})` : ""}</summary>
      <pre class="sp16">${ev.report.map(esc).join("\n")}</pre></details>` : ""}
    <p class="tiny sp16">Rebuilt by the pipeline, never edited here. This run is in ${esc(r.run_dir)}/</p>`;

  // 3D protein thumbnails: pause on hover, click to explore
  views3d = [];
  r.binding.targets.forEach(async (t, i) => {
    const d = await api(`/api/protein/${t.id}`), el = document.getElementById(`pc${i}`);
    if (!el) return;
    if (d.error) { el.innerHTML = `<div class="empty-plot">No structure file</div>`; return; }
    views3d[i] = await window.Mol3D.protein(el, d, { compact: true });
  });
  onLeave(() => { closeExplorer(); views3d.forEach((v) => window.Mol3D.dispose(v)); views3d = []; });
  $view.querySelectorAll(".pcard").forEach((b, i) => {
    b.onmouseenter = () => views3d[i] && views3d[i].pause();
    b.onmouseleave = () => views3d[i] && views3d[i].resume();
    b.onclick = () => openExplorer(r, b.dataset.t);
  });
  const deep = decodeURIComponent((location.hash.match(/protein=([^&]+)/) || [])[1] || "");
  if (deep) openExplorer(r, deep, decodeURIComponent((location.hash.match(/[?&]id=([^&]+)/) || [])[1] || ""));
}

function styleBars(styles) {
  return `<div style="display:grid;grid-template-columns:200px 1fr 60px;gap:8px 16px;align-items:center">${styles.map((x) => `
    <span class="small mono" style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap">${esc(x.style)}</span>
    <div class="track" style="height:8px;border-radius:9999px;background:var(--stone);overflow:hidden"><div data-w="${pc(x.recall) || 0.5}" style="height:100%;width:0;border-radius:9999px;background:${x.recall >= 0.95 ? "var(--ink)" : "var(--critical)"}"></div></div>
    <span class="mono" style="text-align:right">${x.recall == null ? "" : pc(x.recall) + "%"}</span>`).join("")}</div>
    <p class="tiny sp16">Peak recall per style, hardest first, on charts drawn from made-up spectra so every answer is known. From docs/extractor/TEST_REPORT.md.</p>`;
}

// the explorer: one protein full screen, with its pocket, controls and the evidence for its binders
let explorer = null;
function closeExplorer() {
  if (!explorer) return;
  viewerViews.forEach((v) => window.Mol3D.dispose(v)); viewerViews = [];
  explorer.el.remove(); document.removeEventListener("keydown", explorer.keys);
  document.body.style.overflow = ""; explorer = null;
  views3d.forEach((v) => v && v.resume());
}
async function openExplorer(r, target, pickId) {
  closeExplorer();
  views3d.forEach((v) => v && v.pause());
  const t = r.binding.targets.find((x) => x.id === target);
  const sid = pickId || (t.picks[0] && t.picks[0].spectrum_id);
  const el = document.createElement("div");
  el.className = "explorer"; el.setAttribute("role", "dialog"); el.setAttribute("aria-label", `Protein ${target.replace("target_", "")}`);
  el.innerHTML = `
    <div class="ex-stage"><div id="ex3d" class="ex3d"></div>
      <div class="ex-controls">
        <div class="seg" data-g="style">${[["cartoon", "Cartoon"], ["surface", "Surface"], ["sticks", "Sticks"]].map(([k, l]) => `<button data-v="${k}" class="${k === "cartoon" ? "on" : ""}">${l}</button>`).join("")}</div>
        <div class="seg" data-g="colour">${[["wash", "Overview"], ["position", "Chain position"], ["ss", "Secondary structure"], ["chain", "Chain"]].map(([k, l]) => `<button data-v="${k}" class="${k === "wash" ? "on" : ""}">${l}</button>`).join("")}</div>
        <button class="btn sm" id="exPocket">Focus pocket</button><button class="btn sm ghost" id="exReset">Reset view</button>
      </div>
      <div class="ex-legend" id="exLegend"></div>
      <p class="ex-hint tiny">Drag to turn, scroll to zoom, hover a residue for its name, click one to inspect it</p>
    </div>
    <aside class="ex-panel">
      <div class="row between"><h2 class="heading">Protein <span class="fig">${target.replace("target_", "")}</span></h2><button class="btn sm ghost" id="exClose" aria-label="Close">Close <kbd>esc</kbd></button></div>
      <div class="grid2 sp24" id="exStats"></div>
      <div class="sp24"><div class="row between"><span class="title">Pocket</span><span class="tiny" id="exPocketMeta"></span></div><div class="row sp16" id="exResidues"></div></div>
      <div class="card sp24" id="exPicked" hidden></div>
      <div class="sp40"><span class="title">Binders</span>
        ${t.picks.length ? `<div class="row sp16">${t.picks.map((p) => `<button class="chip ${p.spectrum_id === sid ? "on" : ""}" data-pick="${esc(p.spectrum_id)}">#${esc(p.rank)} ${esc(p.spectrum_id)}</button>`).join("")}</div><div id="evbody" class="sp24"></div>`
          : `<p class="small sp16">No binder guess for this protein yet.</p>`}</div>
      ${t.shortlist.length ? `<div class="sp40"><div class="row between"><span class="title">Docking shortlist</span><span class="tiny">top ${t.shortlist.length} of ${n(t.scored)} scored${t.failed ? `, ${t.failed} failed` : ""}</span></div>
        <table class="sp16 shortlist"><tbody>${t.shortlist.map((x) => { const pk = t.picks.find((p) => p.spectrum_id === x.spectrum_id); return `<tr class="${pk ? "on" : ""}">
          <td class="mono tiny">${x.position}</td><td class="mono">${esc(x.spectrum_id)}</td><td class="tiny">${x.weight != null ? `${x.weight.toFixed(0)} Da` : ""}</td>
          <td class="tiny">${pk ? `pick ${esc(pk.rank)}` : ""}</td><td class="mono" style="text-align:right">${kcal(x.score)}</td></tr>`; }).join("")}</tbody></table>
        <p class="tiny sp8">Vina score in kcal/mol, lower binds tighter</p></div>` : ""}
    </aside>`;
  document.body.appendChild(el);
  document.body.style.overflow = "hidden";
  const keys = (e) => { if (e.key === "Escape") closeExplorer(); };
  document.addEventListener("keydown", keys);
  explorer = { el, keys };
  el.querySelector("#exClose").onclick = closeExplorer;
  el.querySelectorAll("[data-pick]").forEach((b) => (b.onclick = () => {
    el.querySelectorAll("[data-pick]").forEach((x) => x.classList.toggle("on", x === b));
    showEvidence(target, b.dataset.pick);
    if (explorer && explorer.ctl) explorer.ctl.showPose(b.dataset.pick);
  }));

  const d = await api(`/api/protein/${target}${sid ? `?id=${encodeURIComponent(sid)}` : ""}`);
  const stage = el.querySelector("#ex3d");
  if (d.error) { stage.innerHTML = `<div class="empty-plot">${esc(d.error)}</div>`; return; }
  const picked = el.querySelector("#exPicked");
  const ctl = await window.Mol3D.protein(stage, d, {
    interactive: true,
    onPick: (a) => {
      const near = d.pocket_detail.find((x) => x[1] === a.resi && (x[0] === a.chain || !x[0]));
      picked.hidden = false;
      picked.innerHTML = `<div class="row between"><span class="title mono">${esc(a.resn)} ${a.resi}</span><span class="small">${a.chain ? `chain ${esc(a.chain)}` : ""}</span></div>
        <p class="small sp8">${near ? `Pocket residue, ${near[3]} Å from the pocket centre` : "Outside the pocket"}</p>`;
    },
  });
  if (!ctl) return;
  viewerViews.push(ctl);
  explorer.ctl = ctl;
  const st = ctl.stats();
  el.querySelector("#exStats").innerHTML = [
    ["Residues", n(st.residues)], ["Chains", st.chains],
    ["Helix", `${Math.round(st.helix * 100)}<small>%</small>`], ["Sheet", `${Math.round(st.sheet * 100)}<small>%</small>`],
  ].map(([k, v]) => `<div class="card stat" style="padding:18px"><div class="k">${k}</div><div class="v" style="font-size:32px">${v}</div></div>`).join("");
  el.querySelector("#exPocketMeta").textContent = `${d.pocket_detail.length} residues within ${d.pocket_radius} Å of the centre`;
  el.querySelector("#exResidues").innerHTML = d.pocket_detail.length
    ? d.pocket_detail.map(([c, r, resn, dist]) => `<button class="chip" data-res="${esc(c)}|${r}" title="${dist} Å from the centre"><span class="dot" style="background:${window.Mol3D.POCKET}"></span>${esc(resn)} ${r}${d.chains.length > 1 && c ? ` ${esc(c)}` : ""}</button>`).join("")
    : `<span class="small">No pocket recorded for this protein</span>`;
  el.querySelectorAll("[data-res]").forEach((b) => (b.onclick = () => { const [c, r] = b.dataset.res.split("|"); ctl.pause(); ctl.focusResidue(c, +r); }));
  el.querySelector("#exPocket").onclick = () => { ctl.pause(); ctl.focusPocket(); };
  el.querySelector("#exReset").onclick = () => { ctl.reset(); ctl.resume(); };
  const legend = () => {
    const on = (g) => el.querySelector(`[data-g="${g}"] .on`).dataset.v;
    const c = on("colour");
    el.querySelector("#exLegend").innerHTML = (c === "wash" ? `<span>Shaded by region, as on the start page</span>`
      : c === "position"
      ? `<span>Start of chain</span><span class="ramp" style="background:linear-gradient(90deg,${window.Mol3D.RAMP.join(",")})"></span><span>End</span>`
      : c === "ss" ? `<span><i style="background:${window.Mol3D.SS.h}"></i>Helix</span><span><i style="background:${window.Mol3D.SS.s}"></i>Sheet</span><span><i style="background:${window.Mol3D.SS.c}"></i>Loop</span>`
      : `<span>One colour per chain</span>`) + `<span><i style="background:${window.Mol3D.POCKET}"></i>Pocket</span>${d.pose ? `<span><i style="background:#3a3632"></i>Docked binder</span>` : ""}`;
  };
  el.querySelectorAll(".seg").forEach((seg) => seg.querySelectorAll("button").forEach((b) => (b.onclick = () => {
    seg.querySelectorAll("button").forEach((x) => x.classList.toggle("on", x === b));
    if (seg.dataset.g === "style") ctl.setStyle(b.dataset.v); else ctl.setColour(b.dataset.v);
    legend();
  })));
  legend();
  if (sid) showEvidence(target, sid);
}

async function showEvidence(target, sid) {
  const body = document.getElementById("evbody");
  if (!body) return;
  body.innerHTML = `<p class="small">Loading</p>`;
  const e = await api(`/api/evidence?target=${encodeURIComponent(target)}&id=${encodeURIComponent(sid)}`);
  if (e.error) { body.innerHTML = `<p class="small">${esc(e.error)}</p>`; return; }
  const m = e.molecule;
  let chart = "", fact = "";
  if (e.lib1 && e.lib1.library) {
    chart = mirror(e.lib1.query, e.lib1.library, e.lib1.pairs, { height: 220, topLabel: "Read from the image", bottomLabel: "Measured library spectrum" });
    fact = `<span class="k">Cosine</span><span class="mono">${e.lib1.score == null ? "n/a" : e.lib1.score.toFixed(2)}</span><span class="k">Matched</span><span class="mono">${e.lib1.pairs.length} of ${e.lib1.query.length} peaks</span>`;
  } else if (e.lib2 && e.lib2.ranked && e.lib2.ranked.length) {
    const top = e.lib2.ranked[0];
    chart = fragments(e.lib2.observed, top.predicted, top.matched_mz, { height: 200 });
    fact = `<span class="k">Mass window</span><span class="mono">${e.lib2.ladder[e.lib2.ladder.length - 1].n} of ${n(e.lib2.ladder[0].n)}</span><span class="k">Explained</span><span class="mono">${pc(top.explained)}% of intensity</span>`;
  }
  body.innerHTML = `
    ${m && m.source === "Library 2" ? `<div class="warn"><span class="dot d-l2" style="margin-top:5px"></span><span><b>Weaker evidence.</b> Named from predicted fragments, not a measured spectrum.</span></div>` : ""}
    <div class="row between sp16"><div><div class="title mono">${m ? esc(m.formula) : "Not named"}</div><div class="small sp8">${m ? `<span class="src"><span class="dot ${SRC_DOT[m.source]}"></span>${esc(m.source)}</span>` : ""}</div></div>
      <a class="btn sm" href="#/spectrum/${encodeURIComponent(sid)}">Spectrum ${esc(sid)}</a></div>
    ${e.manual ? `<div class="warn sp16"><span class="dot" style="background:var(--ember);margin-top:5px"></span><span><b>Picked by hand.</b> ${esc(e.reason || "No reason given.")}</span></div>` : ""}
    ${m ? `<div class="evrow sp16"><div class="lig3d" id="lig3d"></div><div class="facts" style="flex:1">${fact}
      ${e.merge && e.merge.label ? `<span class="k">Merge</span><span>${esc(e.merge.label)}</span>` : ""}
      <span class="k">Docking</span><span>${e.docking && e.docking.score != null ? `<span class="mono">${kcal(e.docking.score)}</span> kcal/mol` : `<span class="tiny">${e.docking && e.docking.error ? "failed" : "no docking yet"}</span>`}</span>
      ${e.docking && e.docking.score != null ? `<span class="k">In this pocket</span><span>${n(e.docking.position)} of ${n(e.scored_in_pocket)} docked${e.rank ? `, submitted as pick ${esc(e.rank)}` : ""}</span>
        <span class="k">Runs</span><span class="tiny">${e.docking.fast != null ? `fast ${kcal(e.docking.fast)}` : ""}${e.docking.refined != null ? `, refined ${kcal(e.docking.refined)}` : ""}${e.docking.exhaustiveness ? ` (exhaustiveness ${e.docking.exhaustiveness})` : ""}</span>
        ${e.docking.spectra.length > 1 ? `<span class="k">Same molecule</span><span class="mono tiny">${e.docking.spectra.map(esc).join(", ")}</span>` : ""}
        <span class="k">Pose</span><span class="tiny">${e.has_pose ? "shown in the pocket" : "not kept"}</span>` : ""}
      ${e.audit ? `<span class="k">Evaluator</span><span class="tiny">${esc(e.audit.status)}${e.audit.reason ? `: ${esc(e.audit.reason)}` : ""}</span>` : ""}
      </div></div>` : ""}
    ${chart ? `<div class="sp16">${chart}</div>` : ""}
    ${e.alternatives.length ? `<details class="sp16"><summary>Other candidates (${e.alternatives.length})</summary><ul class="unknowns sp16">${e.alternatives.map((c) => `<li><span class="mono">${esc(c.formula)}</span>, ${esc(c.source)}${c.score != null ? `, score ${c.score.toFixed(2)}` : ""}${c.candidate_id ? `, ${esc(c.candidate_id)}` : ""}</li>`).join("")}</ul></details>` : ""}
    <details class="sp16"><summary>What we don't know (${e.unknown.length})</summary><ul class="unknowns sp16">${e.unknown.map((u) => `<li>${esc(u)}</li>`).join("")}</ul></details>`;
  if (m) {
    const res = await fetch(`/api/ligand.sdf?smiles=${encodeURIComponent(m.smiles)}`), el = document.getElementById("lig3d");
    if (el && res.ok) viewerViews.push(window.Mol3D.molecule(el, await res.text()));
  }
}

// ------------------------------------------------------------------ triage
const T = JSON.parse(sessionStorage.getItem("triage") || "null") || { state: "all", layout: "all", format: "all", header: "all", review: "all" };
async function viewTriage() {
  const [rows, run] = await Promise.all([api("/api/panels"), api("/api/run")]);
  chrome({ example: run.example, synthetic: run.synthetic, here: "triage" });
  if (!rows.length) { $view.innerHTML = `<div class="card sp40" style="text-align:center;padding:64px"><h2 class="heading">Nothing to review yet</h2><p class="sp24"><a class="btn fill" href="#/">Start a run</a></p></div>`; return; }
  const list = rows.filter((x) => ["state", "layout", "format", "header", "review"].every((k) => T[k] === "all" || x[k] === T[k]));
  sessionStorage.setItem("order", JSON.stringify(list.map((x) => x.id)));
  const reviewed = rows.filter((x) => x.review !== "not_reviewed").length;
  const count = (st) => rows.filter((x) => x.state === st).length;
  const sel = (k, vals) => `<select data-k="${k}">${[["all", `Any ${k}`], ...vals].map(([v, l]) => `<option value="${v}" ${T[k] === v ? "selected" : ""}>${l}</option>`).join("")}</select>`;
  $view.innerHTML = `
    <div class="row between sp16"><h1 class="display">Triage</h1>
      <div class="stat" style="text-align:right"><div class="k" style="justify-content:flex-end">Reviewed</div><div class="v"><span data-count="${reviewed}">0</span> <small>of ${n(rows.length)}</small></div>
        <div class="bar" style="width:220px;margin-left:auto"><span style="width:${(100 * reviewed) / rows.length}%;background:var(--ink)"></span></div></div></div>
    <div class="row between sp24">
      <div class="row">${[["all", "All", rows.length], ["hit", "Hit", count("hit")], ["unsure", "Model unsure", count("unsure")], ["no_signal", "No signal", count("no_signal")]]
        .map(([k, l, c]) => `<button class="chip ${T.state === k ? "on" : ""}" data-state="${k}">${k === "all" ? "" : `<span class="dot d-${k}"></span>`}${l} <b>${n(c)}</b></button>`).join("")}</div>
      <div class="row">${sel("layout", [["single", "Single"], ["stacked", "Stacked"]])}${sel("format", [...new Set(rows.map((x) => x.format))].sort().map((f) => [f, f]))}${sel("header", [["printed", "Header printed"], ["none", "No header"]])}${sel("review", [["not_reviewed", "Not reviewed"], ["confirmed", "Confirmed"], ["rejected", "Rejected"]])}</div>
    </div>
    <p class="tiny sp16">Hit: named by a measured spectrum. Model unsure: predicted fragments only, unnamed, or a reader warning. No signal: no peaks. ${n(list.length)} shown.</p>
    <div id="grid" class="sp16" style="position:relative"></div>`;
  $view.querySelectorAll("[data-state]").forEach((b) => (b.onclick = () => { T.state = b.dataset.state; sessionStorage.setItem("triage", JSON.stringify(T)); viewTriage(); }));
  $view.querySelectorAll("select[data-k]").forEach((s) => (s.onchange = () => { T[s.dataset.k] = s.value; sessionStorage.setItem("triage", JSON.stringify(T)); viewTriage(); }));
  const INKS = { hit: "#1a1714", unsure: "#8a837a", no_signal: "#cfcac3" };
  const grid = document.getElementById("grid"), CW = 172, CH = 104, GAP = 12;
  let cols = 1, drawn = "";
  const layout = () => { cols = Math.max(1, Math.floor((grid.clientWidth + GAP) / (CW + GAP))); grid.style.height = `${Math.ceil(list.length / cols) * (CH + GAP)}px`; drawn = ""; paint(); };
  const paint = () => {
    const top = grid.getBoundingClientRect().top + window.scrollY;
    const first = Math.max(0, Math.floor((window.scrollY - top) / (CH + GAP)) - 2);
    const last = Math.min(Math.ceil(list.length / cols), Math.ceil((window.scrollY - top + window.innerHeight) / (CH + GAP)) + 2);
    if (`${first}:${last}:${cols}` === drawn) return;
    drawn = `${first}:${last}:${cols}`;
    const frag = document.createDocumentFragment();
    for (let row = first; row < last; row++) for (let c = 0; c < cols; c++) {
      const x = list[row * cols + c];
      if (!x) break;
      const a = document.createElement("a");
      a.className = "tcell"; a.href = `#/spectrum/${encodeURIComponent(x.id)}`; a.title = `${x.id}: ${STATE_LABEL[x.state]}, ${x.why}`;
      a.style.cssText = `left:${c * (CW + GAP)}px;top:${row * (CH + GAP)}px;width:${CW}px;height:${CH}px`;
      const cv = document.createElement("canvas"); cv.width = (CW - 20) * 2; cv.height = 120;
      const g = cv.getContext("2d"); g.scale(2, 2);
      window.Plots.mini(g, x.peaks, 0, 0, CW - 20, 58, INKS[x.state]);
      const cap = document.createElement("div"); cap.className = "cap";
      cap.innerHTML = `<b>${esc(x.id)}</b><span class="src"><span class="dot d-${x.state}"></span>${x.review === "not_reviewed" ? "" : esc(REVIEW_LABEL[x.review])}</span>`;
      a.append(cv, cap); frag.appendChild(a);
    }
    grid.replaceChildren(frag);
  };
  const onScroll = () => requestAnimationFrame(paint);
  window.addEventListener("scroll", onScroll, { passive: true });
  window.addEventListener("resize", layout);
  onLeave(() => { window.removeEventListener("scroll", onScroll); window.removeEventListener("resize", layout); });
  layout();
}

// ------------------------------------------------------------------ spectrum detail
const fmtErr = (e) => (e >= 0.01 ? e.toFixed(2) : e.toFixed(Math.min(8, Math.ceil(-Math.log10(e)) + 1)).replace(/0+$/, ""));
function reviewControls(state) {
  return `<span class="small">Your call</span><span class="chip ${state === "confirmed" ? "on" : ""}" data-review="confirmed"><span class="dot d-hit"></span>Confirm <kbd>C</kbd></span>
    <span class="chip ${state === "rejected" ? "on" : ""}" data-review="rejected"><span class="dot" style="background:var(--critical)"></span>Reject <kbd>R</kbd></span>
    ${state !== "not_reviewed" ? `<button class="btn sm ghost" data-review="not_reviewed">Clear</button>` : ""}`;
}
async function viewSpectrum(id) {
  const [d, r] = await Promise.all([api(`/api/spectrum/${encodeURIComponent(id)}`), api("/api/run")]);
  chrome({ example: r.example, synthetic: r.synthetic, here: "triage" });
  if (d.error) { $view.innerHTML = `<div class="card sp40" style="text-align:center;padding:64px"><h2 class="heading">${r.run_dir ? `${esc(id)} isn't in this run` : "No run is open"}</h2><p class="sp24"><a class="btn fill" href="#/${r.run_dir ? "triage" : ""}">${r.run_dir ? "Back to triage" : "Start a run"}</a></p></div>`; return; }
  let order = JSON.parse(sessionStorage.getItem("order") || "[]");
  if (!order.includes(d.id)) { order = (await api("/api/panels")).map((x) => x.id); sessionStorage.setItem("order", JSON.stringify(order)); }
  const at = order.indexOf(d.id), prev = order[at - 1], next = order[at + 1];
  const hasBoxes = !!d.plot_box_px && d.peaks.some((p) => p.px), c = d.calibration;
  const mol = (await api("/api/results")).molecules.find((m) => m.id === d.id);
  $view.innerHTML = `
    <div class="row between sp16"><div><p class="small"><a href="#/triage">Triage</a>, ${esc(d.image)}${d.n_panels > 1 ? `, panel ${"abcdefgh"[d.panel]} of ${d.n_panels}` : ""}</p>
      <h1 class="display mono sp8" style="font-family:var(--mono);font-weight:300">${esc(d.id)}</h1></div>
      <div class="row">${prev ? `<a class="btn sm" href="#/spectrum/${encodeURIComponent(prev)}">← <kbd>K</kbd></a>` : ""}<span class="mono" style="color:var(--smoke)">${n(at + 1)} / ${n(order.length)}</span>${next ? `<a class="btn sm" href="#/spectrum/${encodeURIComponent(next)}"><kbd>J</kbd> →</a>` : ""}</div></div>
    <div class="row sp16"><span class="chip"><span class="dot d-${d.state}"></span>${STATE_LABEL[d.state] || ""}</span><span class="small">${esc(d.why || "")}</span></div>
    <div class="detail sp24">
      <div style="display:grid;gap:16px">
        ${d.has_image ? `<div class="card white imgcard"><canvas id="cv"></canvas>
          <div class="row between sp16">${hasBoxes ? `<label class="toggle"><input type="checkbox" id="det" checked> Detections <kbd>space</kbd></label><span class="tiny">A ring marks each bar found. No ring, missed.</span>` : `<span class="tiny">No detection positions in this run${r.example ? " (example replay)" : ""}</span>`}</div></div>` : ""}
        <div class="card white"><div class="row between"><span class="title">Extracted spectrum</span><span class="small">what goes into spectra.mgf</span></div><div class="sp16">${spectrum(d.peaks.map((p) => [p.mz, p.int]))}</div></div>
      </div>
      <div style="display:grid;gap:16px">
        <div class="card"><div class="row" id="review">${reviewControls(d.review)}</div></div>
        ${mol ? `<div class="card"><div class="row between"><span class="title mono">${esc(mol.candidates[0].formula)}</span><span class="src"><span class="dot ${SRC_DOT[mol.candidates[0].source]}"></span>${esc(mol.candidates[0].source)}</span></div><div class="lig3d wide sp16" id="lig3d"></div></div>` : ""}
        <div class="card"><div class="row between"><span class="title">Peaks</span><span class="small">${d.peaks.length}</span></div>
          <p class="tiny sp8">${c ? `1 pixel = ${c.mz_per_px.toFixed(3)} m/z, axis ${c.axis_from.toFixed(0)} to ${c.axis_to == null ? "?" : c.axis_to.toFixed(0)}. ` : ""}${d.sources_recorded ? "" : "Label or bar not recorded yet, so errors are the bar bound."}</p>
          <div class="scroll sp8"><table class="peaks"><thead><tr><th>m/z</th><th>from</th><th>±</th><th>int</th></tr></thead><tbody>
          ${d.peaks.map((p, k) => `<tr data-k="${k}"><td class="mono">${p.mz.toFixed(4)}</td><td class="small">${p.source === "label" ? "label" : p.source === "bar" ? "bar" : "?"}</td><td class="mono">${p.error == null ? "?" : fmtErr(p.error)}</td><td class="mono">${(p.int * 100).toFixed(0)}%</td></tr>`).join("") || `<tr><td>No peaks</td></tr>`}</tbody></table></div></div>
        <div class="card"><div class="title">Header</div><p class="tiny sp8">Read from the printed text</p><div class="facts sp16">${d.header.map((h) => `<span class="k mono">${h.key}</span><span class="${h.value ? "mono" : "tiny"}">${h.value ? esc(h.value) : "not printed"}</span>`).join("")}</div></div>
      </div>
    </div>`;
  const box = document.getElementById("review");
  box.onclick = async (ev) => { const b = ev.target.closest("[data-review]"); if (!b) return; await api("/api/review", { id: d.id, status: b.dataset.review }); box.innerHTML = reviewControls(b.dataset.review); };
  const views = [];
  if (mol) fetch(`/api/ligand.sdf?smiles=${encodeURIComponent(mol.candidates[0].smiles)}`).then(async (res) => {
    const el = document.getElementById("lig3d");
    if (el && res.ok) views.push(window.Mol3D.molecule(el, await res.text()));
  });
  onLeave(() => views.forEach((v) => window.Mol3D.dispose(v)));
  const keys = async (ev) => {
    if (ev.target.closest("input:not([type=checkbox]), select, textarea")) return;
    const k = ev.key.toLowerCase();
    if (k === "j" && next) location.hash = `#/spectrum/${encodeURIComponent(next)}`;
    else if (k === "k" && prev) location.hash = `#/spectrum/${encodeURIComponent(prev)}`;
    else if (k === "c" || k === "r") { const st = k === "c" ? "confirmed" : "rejected"; await api("/api/review", { id: d.id, status: st }); box.innerHTML = reviewControls(st); }
    else if (ev.key === " ") { const det = document.getElementById("det"); if (det) { ev.preventDefault(); det.checked = !det.checked; draw(); } }
  };
  document.addEventListener("keydown", keys);
  onLeave(() => document.removeEventListener("keydown", keys));
  if (!d.has_image) return;
  const img = new Image(), cv = document.getElementById("cv");
  img.src = `/img/${encodeURIComponent(d.image)}`;
  let hl = -1;
  const draw = () => {
    if (!img.naturalWidth) return;
    const b = d.plot_box_px;
    let y0 = 0, y1 = img.naturalHeight;
    if (d.n_panels > 1 && b) { const h = b[3] - b[1]; y0 = Math.max(0, b[1] - 0.35 * h); y1 = Math.min(img.naturalHeight, b[3] + 0.3 * h); }
    const W = cv.parentElement.clientWidth - 28, sc = W / img.naturalWidth;
    cv.width = W * 2; cv.height = Math.round((y1 - y0) * sc) * 2;
    cv.style.height = `${Math.round((y1 - y0) * sc)}px`;
    const g = cv.getContext("2d"); g.scale(2, 2);
    g.drawImage(img, 0, y0, img.naturalWidth, y1 - y0, 0, 0, W, (y1 - y0) * sc);
    const det = document.getElementById("det");
    if (!hasBoxes || (det && !det.checked)) return;
    g.translate(0, -y0 * sc);
    g.strokeStyle = "rgba(4,71,255,.55)"; g.lineWidth = 1; g.setLineDash([5, 4]);
    g.strokeRect(b[0] * sc, b[1] * sc, (b[2] - b[0]) * sc, (b[3] - b[1]) * sc); g.setLineDash([]);
    d.peaks.forEach((p, k) => {
      if (!p.px) return;
      const x = p.px[0] * sc, y = p.px[1] * sc, rad = k === hl ? 7 : 4.5;
      g.fillStyle = k === hl ? "#ff4704" : "#0447ff"; g.strokeStyle = "#fff"; g.lineWidth = 2;
      g.beginPath(); g.arc(x, y, rad, 0, 7); g.fill(); g.stroke();
      if (k === hl) { g.strokeStyle = "#ff4704"; g.beginPath(); g.moveTo(x, y + rad); g.lineTo(x, b[3] * sc); g.stroke(); }
    });
  };
  img.onload = draw;
  const det = document.getElementById("det");
  if (det) det.onchange = draw;
  $view.querySelectorAll(".peaks tr[data-k]").forEach((tr) => {
    tr.onmouseenter = () => { hl = +tr.dataset.k; tr.classList.add("sel"); draw(); };
    tr.onmouseleave = () => { hl = -1; tr.classList.remove("sel"); draw(); };
  });
  window.addEventListener("resize", draw);
  onLeave(() => window.removeEventListener("resize", draw));
}

// ------------------------------------------------------------------ router
function route() {
  cleanup.forEach((f) => f()); cleanup = [];
  viewerViews.forEach((v) => window.Mol3D.dispose(v)); viewerViews = [];
  const [, rawPage, arg] = (location.hash || "#/").split("/");
  const page = (rawPage || "").split("?")[0];
  ({ "": viewStart, run: viewRun, results: viewResults, triage: viewTriage, spectrum: () => viewSpectrum(decodeURIComponent((arg || "").split("?")[0])) }[page] || viewStart)();
  window.scrollTo(0, 0);
}
window.addEventListener("hashchange", route);
route();
