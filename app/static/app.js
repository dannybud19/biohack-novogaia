// Spectra: add images -> read -> Library 1 -> Library 2 -> results. Plain JS, no build step.
const $view = document.getElementById("view");
const { Tip, columns, segbar, sticks, meter, fmt } = window.Charts;
const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const api = async (path, body) => {
  const r = await fetch(path, body !== undefined ? { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {});
  return r.json();
};
const v = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const LIB = { "Library 1": ["--series-1", "--series-1-track"], "Library 2": ["--series-2", "--series-2-track"] };
const CONF_LABEL = { high: "High confidence", medium: "Medium confidence", low: "Low confidence" };
let cleanup = [];
const onLeave = (f) => cleanup.push(f);

// ------------------------------------------------------------------ 1. landing
async function viewLanding() {
  const s = await api("/api/state");
  if (s.run_state === "running") { location.hash = "#/run"; return; }
  $view.innerHTML = `
    <section class="hero"><div>
      <canvas class="hero-dots" id="dots" aria-label="Dots forming an orb, a spectrum and a molecule. Click to switch."></canvas>
      <div class="shapes" id="shapes">${[["sphere", "Extract"], ["spectrum", "Spectrum"], ["molecule", "Molecule"]].map(([k, l]) => `<button class="shape-tab" data-k="${k}"><i></i>${l}</button>`).join('<span class="arrow">→</span>')}</div>
      <h1 class="display">Turn pictures of spectra<br>into molecules</h1>
      <p class="lede">Add a folder of mass spectrum images. We read every peak, match each spectrum against two libraries, and tell you which molecule it is.</p>
      <div class="actions">
        <button class="btn fill lg" id="add">Add files</button>
        ${s.project.exists ? `<button class="btn lg" id="project">Use project data · ${fmt(s.project.n)} images</button>` : ""}
        <button class="btn ghost lg" id="example">Try the example</button>
      </div>
      <p class="caption foot" id="foot">Images are read with our own code on this machine. Nothing is uploaded anywhere.
        ${s.last_run ? ` · <button class="link" id="last">Open the last run</button>` : ""}</p>
    </div></section>`;
  const canvas = document.getElementById("dots");
  const dots = window.Dots(canvas, { width: Math.min(960, window.innerWidth - 48), height: 400, points: 3600 });
  const ORDER = ["sphere", "spectrum", "molecule"];
  let idx = 0, pausedUntil = 0;
  const show = (k) => {
    idx = ORDER.indexOf(k); dots.shape(k);
    document.querySelectorAll(".shape-tab").forEach((b) => b.classList.toggle("on", b.dataset.k === k));
  };
  const pinned = (location.hash.match(/shape=(sphere|spectrum|molecule)/) || [])[1];   // e.g. #/?shape=molecule holds one shape
  show(pinned || "sphere");
  if (pinned) pausedUntil = Infinity;
  const cycle = setInterval(() => { if (Date.now() > pausedUntil) show(ORDER[(idx + 1) % ORDER.length]); }, 4200);
  document.querySelectorAll(".shape-tab").forEach((b) => b.onclick = () => { pausedUntil = Date.now() + 12000; show(b.dataset.k); });
  canvas.onclick = () => { pausedUntil = Date.now() + 12000; show(ORDER[(idx + 1) % ORDER.length]); };
  onLeave(() => { clearInterval(cycle); dots.destroy(); });
  const go = async (body) => {
    const r = await api("/api/source", body);
    if (!r.n_images) { document.getElementById("foot").textContent = "No PNG or JPG images found there."; return; }
    const run = await api("/api/run", {});
    if (run.ok === false) { document.getElementById("foot").textContent = run.error || "Couldn't start."; return; }
    location.hash = "#/run";
  };
  document.getElementById("add").onclick = () => document.getElementById("picker").click();
  document.getElementById("picker").onchange = async (e) => {
    const files = [...e.target.files].filter((f) => /\.(png|jpe?g)$/i.test(f.name));
    e.target.value = "";
    if (!files.length) { document.getElementById("foot").textContent = "That folder has no PNG or JPG images."; return; }
    const batch = new Date().toISOString().replace(/\D/g, "").slice(0, 14);
    const btn = document.getElementById("add");
    btn.disabled = true;
    for (let i = 0; i < files.length; i++) {
      btn.textContent = `Adding ${i + 1} of ${files.length}…`;
      await fetch(`/api/upload?batch=${batch}&name=${encodeURIComponent(files[i].name)}`, { method: "POST", body: files[i] });
    }
    go({ kind: "upload", batch });
  };
  const p = document.getElementById("project");
  if (p) p.onclick = () => go({ kind: "project" });
  document.getElementById("example").onclick = () => go({ kind: "example" });
  const last = document.getElementById("last");
  if (last) last.onclick = async () => { await api("/api/source", { kind: "last" }); location.hash = "#/results"; };
}

// ------------------------------------------------------------------ 2–4. running stages
const STAGE_COPY = {
  read: { title: "Reading images", line: "Finding axes, calibrating ticks, measuring every bar and reading the printed header." },
  lib1: { title: "Matching Library 1", line: "Comparing each spectrum with measured reference spectra of known molecules." },
  lib2: { title: "Matching Library 2", line: "For molecules with no reference spectrum: filtering candidates by exact mass, then predicting how each would break apart." },
};
async function viewRun() {
  $view.innerHTML = `
    <div class="stepper" id="stepper"></div>
    <section class="stage">
      <canvas class="hero-dots" id="dots"></canvas>
      <h2 class="heading" id="title">Starting…</h2>
      <p class="body" id="line" style="max-width:560px;margin:10px auto 0"></p>
      <div class="progress" id="bar"><span style="width:0"></span></div>
      <div class="mono" id="count" style="color:var(--smoke)"></div>
      <div class="actions" id="actions"><button class="btn" id="toggle">Show process</button></div>
      <div class="process" id="process" hidden></div>
    </section>`;
  const dots = window.Dots(document.getElementById("dots"), { width: Math.min(820, window.innerWidth - 48), height: 380, points: 3400 });
  onLeave(() => dots.destroy());
  // reading draws the spectrum with a scan line; the library steps fill the orb with matches; done shows the molecule
  const scene = (mode, frac = 0) => {
    if (mode === "read") { dots.shape("spectrum"); dots.set({ scan: true, sparkV: 0, sparkO: 0, grey: false }); }
    else if (mode === "lib1") { dots.shape("sphere"); dots.set({ scan: false, sparkV: 0.03 + 0.17 * frac, sparkO: 0, grey: false }); }
    else if (mode === "lib2") { dots.shape("sphere"); dots.set({ scan: false, sparkV: 0.2, sparkO: 0.03 + 0.17 * frac, grey: false }); }
    else if (mode === "done") { dots.shape("molecule"); dots.set({ scan: false, sparkV: 0, sparkO: 0, grey: false }); }
    else if (mode === "error") { dots.shape("sphere"); dots.set({ scan: false, sparkV: 0, sparkO: 0, grey: true }); }
  };
  let open = sessionStorage.getItem("process") === "open" || location.hash.includes("process"), timer = 0, lastStage = -2;
  const toggle = document.getElementById("toggle");
  const setOpen = () => { document.getElementById("process").hidden = !open; toggle.textContent = open ? "Hide process" : "Show process"; };
  toggle.onclick = () => { open = !open; sessionStorage.setItem("process", open ? "open" : ""); setOpen(); };
  setOpen();
  onLeave(() => clearTimeout(timer));

  const tick = async () => {
    const r = await api("/api/run");
    if (r.state === "idle") { location.hash = "#/"; return; }
    const i = Math.max(0, r.stage), st = r.stages[i], key = st.key;
    const finished = r.state === "done";
    // stepper
    document.getElementById("stepper").innerHTML = r.stages.map((s, k) =>
      `<span class="step ${s.status === "done" || s.status === "skipped" ? "done" : ""} ${k === i && !finished && s.status !== "done" ? "active " + s.key : ""} ${s.status === "failed" ? "failed" : ""}"><i></i>${esc(s.key === "read" ? "Reading" : s.name.replace("Matching ", ""))}</span>`).join("") +
      `<span class="step ${finished ? "active" : ""}"><i></i>Results</span>`;
    // headline + orb
    const frac = st.total ? Math.min(1, st.done / st.total) : 0;
    if (r.state === "failed") {
      scene("error");
      document.getElementById("title").textContent = `Couldn't finish: ${STAGE_COPY[key].title.toLowerCase()}`;
      document.getElementById("line").innerHTML = `<span class="error-note">${esc(r.error)}</span>`;
      document.getElementById("bar").style.visibility = "hidden";
      document.getElementById("count").textContent = "";
      document.getElementById("actions").innerHTML = `<a class="btn fill" href="#/">Back</a><button class="btn" id="toggle2">${open ? "Hide process" : "Show process"}</button>`;
      document.getElementById("toggle2").onclick = () => { open = !open; setOpen(); document.getElementById("toggle2").textContent = open ? "Hide process" : "Show process"; };
    } else if (finished) {
      scene("done");
      document.getElementById("title").textContent = "Done";
      document.getElementById("line").textContent = `${r.stats.spectra} spectra read, ${r.stats.lib1 + r.stats.lib2} molecules named.`;
      document.getElementById("bar").firstElementChild.style.width = "100%";
      document.getElementById("count").textContent = "";
      setTimeout(() => { if (location.hash.startsWith("#/run")) location.hash = "#/results"; }, 2600);
    } else {
      scene(key, frac);
      document.getElementById("title").textContent = STAGE_COPY[key].title + "…";
      document.getElementById("line").textContent = STAGE_COPY[key].line;
      const bar = document.getElementById("bar");
      bar.classList.toggle("indeterminate", !st.total || (key !== "read" && !r.demo));
      bar.firstElementChild.style.width = `${frac * 100}%`;
      document.getElementById("count").textContent = st.total ? `${fmt(st.done)} of ${fmt(st.total)} ${st.unit}` : "";
    }
    renderProcess(r, key, i !== lastStage);
    lastStage = i;
    if (r.state === "running") timer = setTimeout(tick, 700);
  };
  tick();
}

function renderProcess(r, key, fresh) {
  const box = document.getElementById("process");
  const s = r.stats;
  const logTail = esc(r.log.slice(-14).join("\n")) || "Waiting for output…";
  if (key === "read") {
    box.innerHTML = `
      <div class="card">
        <div class="cardhead"><h3>Reading images</h3><span class="caption">updates live</span></div>
        <div class="stats">
          <div class="stat"><div class="k">Spectra found</div><div class="v">${fmt(s.spectra)}</div><div class="s">from ${fmt(s.images)} images</div></div>
          <div class="stat"><div class="k">Stacked images</div><div class="v">${fmt(s.stacked)}</div><div class="s">split into a, b, c</div></div>
          <div class="stat"><div class="k">Peaks read</div><div class="v">${fmt(s.peaks)}</div><div class="s">across all spectra</div></div>
        </div>
        <div class="sp24"><div class="cardhead" style="margin-bottom:10px"><span class="caption">How sure the reader is</span></div><div id="confbar"></div></div>
        ${s.recent.length ? `<div class="sp24"><div class="caption" style="margin-bottom:10px">Just read</div><div class="thumbs">${s.recent.map((n) => `<div><img src="/img/${encodeURIComponent(n)}" alt=""></div>`).join("")}</div></div>` : ""}
        <div class="sp24"><div class="caption" style="margin-bottom:10px">Log</div><div class="log" id="log">${logTail}</div></div>
      </div>`;
    segbar(document.getElementById("confbar"), [
      { label: "High", value: s.confidence.high, color: v("--good") },
      { label: "Medium", value: s.confidence.medium, color: v("--warning") },
      { label: "Low", value: s.confidence.low, color: v("--critical") },
    ], { height: 6 });
  } else {
    const n = key === "lib1" ? s.lib1 : s.lib2;
    box.innerHTML = `
      <div class="card">
        <div class="cardhead"><h3>${esc(STAGE_COPY[key].title)}</h3><span class="caption">${key === "lib1" ? "fingerprint match against measured spectra" : "exact-mass filter + predicted fragments"}</span></div>
        <div class="stats">
          <div class="stat"><div class="k">Spectra to match</div><div class="v">${fmt(s.spectra)}</div></div>
          <div class="stat"><div class="k">Library 1 matches</div><div class="v">${fmt(s.lib1)}</div></div>
          <div class="stat"><div class="k">Library 2 matches</div><div class="v">${fmt(s.lib2)}</div></div>
        </div>
        <div class="sp24"><div class="caption" style="margin-bottom:10px">Matched so far</div><div id="libbar"></div></div>
        <div class="sp24"><div class="caption" style="margin-bottom:10px">Log</div><div class="log" id="log">${logTail}</div></div>
      </div>`;
    segbar(document.getElementById("libbar"), [
      { label: "Library 1", value: s.lib1, color: v("--series-1") },
      { label: "Library 2", value: s.lib2, color: v("--series-2") },
      { label: "Not matched yet", value: Math.max(0, s.spectra - s.lib1 - s.lib2), color: v("--neutral") },
    ], { height: 6 });
  }
  const log = document.getElementById("log");
  if (log) log.scrollTop = log.scrollHeight;
}

// ------------------------------------------------------------------ 5. results
async function viewResults() {
  const r = await api("/api/results");
  if (!r.run_dir) { location.hash = "#/"; return; }
  const named = r.molecules.length, s = r.stats;
  const byId = Object.fromEntries(r.molecules.map((m) => [m.id, m.candidates[0]]));
  const proteinsWithPicks = r.binding.targets.filter((t) => t.picks.length).length;
  $view.innerHTML = `
    <div class="results-head">
      <div><p class="eyebrow">Results ${r.demo ? '<span class="tag">Example replay · invented data</span>' : ""}</p>
        <h1 class="display">${fmt(s.spectra)} spectra read,<br>${fmt(named)} molecules named</h1></div>
      <div class="row" style="display:flex;gap:10px"><a class="btn" href="#/">Start again</a></div>
    </div>

    <div class="grid3 sp40">
      <div class="card"><div class="stat"><div class="k">Spectra read</div><div class="v">${fmt(s.spectra)}</div><div class="s">from ${fmt(s.images)} images · ${s.stacked} stacked</div></div></div>
      <div class="card"><div class="stat"><div class="k">Molecules named</div><div class="v">${fmt(named)}</div><div class="s">${fmt(Math.max(0, s.spectra - named))} spectra still unnamed</div></div><div class="sp16" id="libsplit"></div></div>
      <div class="card"><div class="stat"><div class="k">Proteins with a binder guess</div><div class="v">${proteinsWithPicks} <span style="font-size:20px;color:var(--ash)">of 5</span></div><div class="s">up to three ranked spectra each</div></div></div>
    </div>

    <div class="section-title"><h2 class="heading-sm">Binders</h2><span class="caption">which spectrum holds the molecule that binds each protein</span></div>
    <div class="proteins">${r.binding.targets.map((t) => `
      <div class="card white protein"><div class="pname">Protein ${esc(t.id.replace("target_", ""))}</div>
        ${t.picks.length ? t.picks.map((p) => `<a class="pick" href="#/spectrum/${encodeURIComponent(p.spectrum_id)}"><span class="rk">${esc(p.rank)}</span><span class="pid">${esc(p.spectrum_id)}</span>${byId[p.spectrum_id] ? `<span class="pm">${esc(byId[p.spectrum_id].formula || "named")}</span>` : ""}</a>`).join("") : `<p class="caption" style="margin:0">No guess yet</p>`}
      </div>`).join("")}</div>
    <p class="caption sp16">From ${esc(r.binding.source)}. Docking runs as its own step; this view reads its output.</p>

    <div class="section-title"><h2 class="heading-sm">Molecules</h2><span class="caption">best candidate for each spectrum</span></div>
    ${named ? `<div class="card" style="padding:24px 32px"><table><thead><tr><th>Spectrum</th><th>Formula</th><th>Structure (SMILES)</th><th>Library</th><th>Score</th><th>Evidence</th><th></th></tr></thead><tbody>
      ${r.molecules.map((m) => { const c = m.candidates[0]; return `<tr>
        <td class="mono" style="font-weight:500">${esc(m.id)}</td><td class="mono">${esc(c.formula)}</td>
        <td class="smiles mono" title="${esc(c.smiles)}">${esc(c.smiles)}</td>
        <td><span class="lib"><i style="background:${v(LIB[c.library][0])}"></i>${esc(c.library)}</span></td>
        <td>${c.score == null ? '<span class="caption">—</span>' : `<span class="score">${meter(c.score, v(LIB[c.library][0]), v(LIB[c.library][1]), 80)}<span class="mono">${c.score.toFixed(2)}</span></span>`}</td>
        <td class="caption">${esc(c.detail)}</td>
        <td><a class="link" href="#/spectrum/${encodeURIComponent(m.id)}">View</a></td></tr>`; }).join("")}
    </tbody></table></div>` : `<div class="card empty">No molecules named yet.</div>`}

    <div class="section-title"><h2 class="heading-sm">Reading quality</h2><span class="caption">how sure the image reader is · hover for values</span></div>
    <div class="grid2">
      <div class="card"><div class="cardhead"><h3>Confidence</h3><span class="caption">start reviewing with the low ones</span></div><div id="conf"></div>
        <div class="sp24">${r.spectra.filter((p) => p.confidence === "low").slice(0, 8).map((p) => `<a class="tag" style="margin:0 6px 6px 0;text-decoration:none" href="#/spectrum/${encodeURIComponent(p.id)}"><span class="sd low"></span>${esc(p.id)}</a>`).join("") || '<span class="caption">No low-confidence spectra.</span>'}</div></div>
      <div class="card"><div class="cardhead"><h3>Peaks per spectrum</h3></div><div id="hist"></div></div>
    </div>

    <div class="section-title"><h2 class="heading-sm">Files</h2><span class="caption">the submission is always rebuilt by the pipeline, never edited by hand</span></div>
    <div class="grid2">
      <div class="card"><div class="cardhead"><h3>submission_files/</h3></div>${r.checks.map((c) => `<div class="check"><span class="ico ${c.ok ? "ok" : "bad"}">${c.ok ? "✓" : "✕"}</span><span class="mono">${esc(c.name)}</span><span class="caption">${esc(c.detail)}</span></div>`).join("")}</div>
      <div class="card"><div class="cardhead"><h3>This run</h3></div><p class="caption mono" style="margin:0 0 14px;word-break:break-all">${esc(r.run_dir)}/</p>
        <code class="block">uv run python -m biohack.extract
uv run python -m biohack.run_library1
uv run python -m biohack.library2</code></div>
    </div>`;
  segbar(document.getElementById("libsplit"), [
    { label: "Library 1", value: s.lib1, color: v("--series-1") },
    { label: "Library 2", value: s.lib2, color: v("--series-2") },
  ], { height: 6 });
  segbar(document.getElementById("conf"), [
    { label: "High", value: s.confidence.high, color: v("--good") },
    { label: "Medium", value: s.confidence.medium, color: v("--warning") },
    { label: "Low", value: s.confidence.low, color: v("--critical") },
  ], { height: 8 });
  if (r.spectra.length) {
    const maxPk = Math.max(...r.spectra.map((p) => p.n_peaks));
    const w = Math.max(1, Math.ceil((maxPk + 1) / 14));
    columns(document.getElementById("hist"), Array.from({ length: Math.ceil((maxPk + 1) / w) }, (_, i) => {
      const lo = i * w, hi = lo + w - 1, n = r.spectra.filter((p) => p.n_peaks >= lo && p.n_peaks <= hi).length;
      const label = w === 1 ? `${lo}` : `${lo}–${hi}`;
      return { label, value: n, tip: `<b>${label} peaks</b><span>${n} spectra</span>` };
    }), { height: 140 });
  }
}

// ------------------------------------------------------------------ spectrum detail
async function viewSpectrum(id) {
  const d = await api(`/api/spectrum/${encodeURIComponent(id)}`);
  if (d.error) { $view.innerHTML = `<div class="card empty sp40">Spectrum ${esc(id)} isn't in this run. <a class="link" href="#/results">Back to results</a></div>`; return; }
  const status = d.review.status || "confirmed";
  const printed = d.header.filter((h) => h.value).length;
  const top = d.molecules[0];
  $view.innerHTML = `
    <div class="results-head" style="padding-top:28px">
      <div><p class="eyebrow"><a class="link" href="#/results">Results</a> / ${esc(d.image)}${d.n_panels > 1 ? ` · panel ${"abcdefgh"[d.panel]} of ${d.n_panels}` : ""}</p>
        <h1 class="display mono" style="font-family:var(--mono);font-weight:300">${esc(d.id)}</h1></div>
      <span class="tag"><span class="sd ${d.confidence}"></span>${CONF_LABEL[d.confidence]}${d.why ? " · " + esc(d.why) : ""}</span>
    </div>
    <div class="detail">
      <div style="display:grid;gap:16px;align-content:start">
        <div class="card white imgcard"><canvas id="cv"></canvas>
          <div style="display:flex;justify-content:space-between;align-items:center;padding:12px 4px 0">
            ${d.plot_box_px ? `<label class="toggle"><input type="checkbox" id="det" checked> Show what the reader found</label>` : `<span class="caption">No detection overlay for this run</span>`}
            <span class="caption" id="dims"></span></div></div>
        <div class="card"><div class="cardhead"><h3>Extracted spectrum</h3><span class="caption">what goes into spectra.mgf · hover a peak</span></div><div id="sticks"></div></div>
      </div>
      <div style="display:grid;gap:16px;align-content:start">
        <div class="card" style="padding:24px">
          <div class="cardhead"><h3>Molecule</h3>${top ? `<span class="lib"><i style="background:${v(LIB[top.library][0])}"></i>${esc(top.library)}</span>` : ""}</div>
          ${top ? `<div class="heading-sm mono" style="font-family:var(--mono);font-size:24px">${esc(top.formula || "—")}</div><p class="caption mono" style="word-break:break-all;margin:8px 0 0">${esc(top.smiles)}</p>` : `<p class="caption" style="margin:0">Not named yet.</p>`}
        </div>
        <div class="card" style="padding:24px"><div class="cardhead"><h3>Peaks</h3><span class="caption">${d.peaks.length} found</span></div>
          <div class="scroll"><table class="peaks"><tbody>${d.peaks.map((p, k) => `<tr data-k="${k}"><td class="mono">${p.mz.toFixed(4)}</td><td class="mono" style="color:var(--smoke)">${(p.int * 100).toFixed(1)}%</td><td>${meter(p.int, v("--series-1"), v("--series-1-track"), 60)}</td></tr>`).join("") || '<tr><td class="caption">No peaks found</td></tr>'}</tbody></table></div></div>
        <div class="card" style="padding:24px"><div class="cardhead"><h3>Header</h3><span class="caption">${printed} of ${d.header.length} printed</span></div>
          <div class="hdr">${d.header.map((h) => `<span class="k">${h.key}</span><span class="${h.value ? "mono" : "missing"}">${h.value ? esc(h.value) : "not on image"}</span>`).join("")}</div></div>
        <div class="card" style="padding:24px"><div class="cardhead"><h3>Your call</h3><span class="caption"><kbd>c</kbd> <kbd>n</kbd> <kbd>r</kbd></span></div>
          <div class="decide">${[["confirmed", "Looks right"], ["look_again", "Needs another look"], ["rejected", "Wrong"]].map(([val, l]) => `<label><input type="radio" name="st" value="${val}" ${status === val ? "checked" : ""}><span class="pill"><span class="sd ${val}"></span>${l}</span></label>`).join("")}</div>
          <input class="note sp16" id="note" placeholder="What's wrong? (optional)" value="${esc(d.review.note || "")}">
          <div style="display:flex;justify-content:space-between;align-items:center" class="sp16"><span class="caption">Saved as a bug report, never an edit</span><button class="btn fill" id="save">Save</button></div></div>
      </div>
    </div>`;

  const img = new Image(), cv = document.getElementById("cv");
  img.src = `/img/${encodeURIComponent(d.image)}`;
  let hl = -1, plot;
  const draw = () => {
    if (!img.naturalWidth) return;
    let y0 = 0, y1 = img.naturalHeight;
    const b = d.plot_box_px;
    if (d.n_panels > 1 && b) { const h = b[3] - b[1]; y0 = Math.max(0, b[1] - 0.3 * h); y1 = Math.min(img.naturalHeight, b[3] + 0.25 * h); }
    const W = cv.parentElement.clientWidth - 28, sc = W / img.naturalWidth;
    cv.width = W; cv.height = (y1 - y0) * sc;
    const g = cv.getContext("2d");
    g.drawImage(img, 0, y0, img.naturalWidth, y1 - y0, 0, 0, W, cv.height);
    document.getElementById("dims").textContent = `${img.naturalWidth} × ${img.naturalHeight} ${d.image.split(".").pop().toUpperCase()}`;
    const det = document.getElementById("det");
    if (!b || (det && !det.checked)) return;
    g.save(); g.translate(0, -y0 * sc);
    g.strokeStyle = "rgba(0,0,0,.55)"; g.lineWidth = 1; g.setLineDash([4, 4]);
    g.strokeRect(b[0] * sc, b[1] * sc, (b[2] - b[0]) * sc, (b[3] - b[1]) * sc); g.setLineDash([]);
    d.peaks.forEach((p, k) => {
      if (!p.px) return;
      const x = p.px[0] * sc, y = p.px[1] * sc;
      g.fillStyle = k === hl ? v("--series-2") : v("--series-1"); g.strokeStyle = "#fff"; g.lineWidth = 2;
      g.beginPath(); g.arc(x, y, k === hl ? 6 : 4, 0, 7); g.fill(); g.stroke();
    });
    g.restore();
  };
  const rows = [...$view.querySelectorAll(".peaks tr[data-k]")];
  const highlight = (k) => { hl = k; draw(); plot && plot.highlight(k); rows.forEach((r) => r.classList.toggle("hl", +r.dataset.k === k)); };
  plot = sticks(document.getElementById("sticks"), d.peaks, { height: 200, onHover: highlight });
  img.onload = draw;
  const det = document.getElementById("det");
  if (det) det.onchange = draw;
  rows.forEach((tr) => { tr.onmouseenter = () => highlight(+tr.dataset.k); tr.onmouseleave = () => highlight(-1); });
  const onResize = () => { draw(); plot = sticks(document.getElementById("sticks"), d.peaks, { height: 200, onHover: highlight }); };
  window.addEventListener("resize", onResize);
  onLeave(() => window.removeEventListener("resize", onResize));
  const save = async () => {
    await api("/api/review", { id: d.id, status: $view.querySelector("input[name=st]:checked").value, note: document.getElementById("note").value });
    document.getElementById("save").textContent = "Saved ✓";
  };
  document.getElementById("save").onclick = save;
  const keys = (e) => {
    if (e.target.id === "note") return;
    const pick = { c: "confirmed", n: "look_again", r: "rejected" }[e.key];
    if (pick) $view.querySelector(`input[value=${pick}]`).checked = true;
  };
  document.addEventListener("keydown", keys);
  onLeave(() => document.removeEventListener("keydown", keys));
}

// ------------------------------------------------------------------ router
function route() {
  cleanup.forEach((f) => f()); cleanup = [];
  Tip.hide();
  const [, rawPage, arg] = (location.hash || "#/").split("/");
  const page = (rawPage || "").split("?")[0];
  ({ "": viewLanding, run: viewRun, results: viewResults, spectrum: () => viewSpectrum(decodeURIComponent(arg || "")) }[page || ""] || viewLanding)();
  window.scrollTo(0, 0);
}
window.addEventListener("hashchange", route);
route();
