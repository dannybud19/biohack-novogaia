// Spectra front end. Plain JS, no build step, no network beyond this machine's server.
const $view = document.getElementById("view");
const { spectrum, mirror, fragments, halftone, esc } = window.Plots;
const api = async (path, body) => {
  const r = await fetch(path, body !== undefined ? { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {});
  return r.json();
};
const n = (x) => (x == null ? "" : Number(x).toLocaleString("en-GB"));
let cleanup = [];
const onLeave = (f) => cleanup.push(f);

function chrome({ example = false, here = "" } = {}) {
  document.title = example ? "Example run, invented data. Spectra" : "Spectra";
  document.getElementById("banner").innerHTML = example
    ? `<div class="example-banner">Example run: invented data from the organisers' example set. <span>Nothing on these screens is a real result.</span></div>` : "";
  const links = [["", "Start"], ["run", "Run"], ["results", "Results"], ["triage", "Triage"]];
  document.getElementById("nav").innerHTML = `<a class="name" href="#/">Spectra</a>` +
    links.slice(1).map(([k, l]) => `<a href="#/${k}" class="${here === k ? "here" : ""}">${l}</a>`).join("");
}
function background(spectra) {
  document.getElementById("bg").innerHTML = spectra && spectra.length ? halftone(spectra) : "";
}

// ------------------------------------------------------------------ start
async function viewStart() {
  const s = await api("/api/state");
  if (s.run_state === "running") { location.hash = "#/run"; return; }
  chrome();
  background(s.example.peaks);          // the halftone is built from the example set's peak lists
  $view.innerHTML = `
    <h1>Spectra</h1>
    <p class="prose gap">Turns pictures of mass spectra into peak lists, matches each spectrum against two libraries, and names the molecule. Everything runs on this machine.</p>
    <div class="actions gap2">
      <button class="action" id="add">Add a folder of images</button>
      ${s.project.exists ? `<button class="link" id="project">Run on the project data, ${n(s.project.n)} images</button>` : ""}
      ${s.example.n ? `<button class="link" id="example">Run the example, invented data</button>` : ""}
      ${s.last_run ? `<button class="link" id="last">Open the last run</button>` : ""}
    </div>
    <p class="data muted gap" id="note">${s.tesseract ? "" : `Tesseract isn't installed on this account, so real runs stop at reading images.${s.example.n ? " The example still runs." : ""}`}</p>`;
  const note = (t) => { document.getElementById("note").textContent = t; };
  const go = async (body) => {
    const r = await api("/api/source", body);
    if (!r.n_images) { note("No PNG or JPG images found there."); return; }
    const run = await api("/api/run", {});
    if (run.ok === false) { note(run.error || "Couldn't start the run."); return; }
    location.hash = "#/run";
  };
  document.getElementById("add").onclick = () => document.getElementById("picker").click();
  document.getElementById("picker").onchange = async (e) => {
    const files = [...e.target.files].filter((f) => /\.(png|jpe?g)$/i.test(f.name));
    e.target.value = "";
    if (!files.length) { note("That folder has no PNG or JPG images."); return; }
    const batch = new Date().toISOString().replace(/\D/g, "").slice(0, 14);
    for (let i = 0; i < files.length; i++) {
      note(`Copying ${i + 1} of ${files.length} into outputs/uploads/`);
      await fetch(`/api/upload?batch=${batch}&name=${encodeURIComponent(files[i].name)}`, { method: "POST", body: files[i] });
    }
    go({ kind: "upload", batch });
  };
  const bind = (id, f) => { const el = document.getElementById(id); if (el) el.onclick = f; };
  bind("project", () => go({ kind: "project" }));
  bind("example", () => go({ kind: "example" }));
  bind("last", async () => { await api("/api/source", { kind: "last" }); location.hash = "#/results"; });
}

// ------------------------------------------------------------------ run: live view of the real work
const STAGE_LINE = {
  read: "Finding the axes, calibrating the ticks, measuring each bar and reading the printed header.",
  lib1: "Comparing each spectrum with measured spectra of known molecules.",
  lib2: "For molecules with no measured spectrum: keeping candidates whose exact mass fits, then predicting how each breaks apart.",
};
async function viewRun() {
  $view.innerHTML = `<div class="stages" id="stages"></div><div class="progress gap"><span id="bar" style="width:0"></span></div>
    <p class="data muted gap" id="count"></p><div class="section" id="stage"></div>
    <p class="gap2"><button class="link" id="logbtn">Show the log</button></p><div class="log" id="log" hidden></div>`;
  let timer = 0, shown = "", logOpen = false;
  onLeave(() => clearTimeout(timer));
  document.getElementById("logbtn").onclick = () => {
    logOpen = !logOpen;
    document.getElementById("log").hidden = !logOpen;
    document.getElementById("logbtn").textContent = logOpen ? "Hide the log" : "Show the log";
  };
  const want = (location.hash.match(/stage=(read|lib1|lib2)/) || [])[1];
  const wantId = decodeURIComponent((location.hash.match(/[?&]id=([^&]+)/) || [])[1] || "");
  const tick = async () => {
    const r = await api("/api/run");
    chrome({ example: r.example, here: "run" });
    if (r.state === "idle" && !r.run_dir) {
      $view.innerHTML = `<h1>Run</h1><p class="prose gap">Nothing has run yet. <a href="#/">Start a run</a>.</p>`;
      return;
    }
    const cur = Math.max(0, r.stage), st = r.stages[cur] || {};
    document.getElementById("stages").innerHTML = r.stages.map((s, i) => {
      const state = s.status === "running" ? "running" : s.status === "waiting" ? "waiting" : s.status;
      const count = s.total ? `, ${n(s.done)} of ${n(s.total)} ${s.unit}` : "";
      const open = s.status === "done" || (s.status === "skipped" && s.key === "read") || (i < cur && s.status !== "waiting");
      const name = open || (s.status === "failed") ? `<a href="#/run?stage=${s.key}">${s.name}</a>` : s.name;
      return `<span class="n">${i + 1}</span><span class="${(want || (r.state === "running" ? STAGES_KEYS[cur] : "")) === s.key ? "on" : s.status === "waiting" ? "off" : ""}">${name}</span><span class="${s.status === "waiting" ? "off" : ""}">${state}${s.status === "running" ? count : ""}${s.detail ? `. ${esc(s.detail)}` : ""}</span>`;
    }).join("") + `<span class="n">4</span><span class="${r.state === "done" ? (want ? "" : "on") : "off"}">${r.state === "done" ? `<a href="#/results">Results</a>` : "Results"}</span><span class="${r.state === "done" ? "" : "off"}">${r.state === "done" ? `<a href="#/results">ready</a>` : r.state === "failed" ? "not reached" : "waiting"}</span>`;
    const frac = st.total ? Math.min(1, st.done / st.total) : 0;
    document.getElementById("bar").style.width = `${(r.state === "done" ? 1 : frac) * 100}%`;
    document.getElementById("count").textContent = r.state === "failed" ? r.error : `${n(r.stats.spectra)} spectra read so far, ${n(r.stats.lib1)} named by Library 1, ${n(r.stats.lib2)} by Library 2.`;
    const log = document.getElementById("log");
    log.textContent = r.log.join("\n") || "No output yet.";
    log.scrollTop = log.scrollHeight;
    // the stage visual: the newest real thing this stage produced
    const key = want || (r.state === "done" ? "read" : st.key || "read");
    const v = await api(`/api/stage/${key}${wantId ? `?id=${encodeURIComponent(wantId)}` : ""}`);
    const sig = key + ":" + (v.id || v.reason);
    if (sig !== shown) { shown = sig; document.getElementById("stage").innerHTML = stageNav(key, v, !!want) + stageView(key, v, STAGE_LINE[key]); }
    if (r.state === "running") timer = setTimeout(tick, 900);
  };
  tick();
}

const STAGES_KEYS = ["read", "lib1", "lib2"];
// previous and next through everything a stage produced
function stageNav(key, v, browsing) {
  if (!v.ids || !v.ids.length || !v.id) return "";
  const i = v.ids.indexOf(v.id);
  const link = (j, label) => (j >= 0 && j < v.ids.length ? `<a href="#/run?stage=${key}&id=${encodeURIComponent(v.ids[j])}">${label}</a>` : `<span class="muted">${label}</span>`);
  return `<p class="data gap">${browsing ? "" : "Newest shown. "}Spectrum ${n(i + 1)} of ${n(v.ids.length)} from this stage. ${link(i - 1, "Previous")}, ${link(i + 1, "next")}${v.id ? `, <a href="#/spectrum/${encodeURIComponent(v.id)}">open ${esc(v.id)}</a>` : ""}.</p>`;
}
function stageView(key, v, line) {
  const head = `<p class="prose muted">${line}</p>`;
  if (!v.id) return `${head}<p class="gap">${esc(v.reason || "Nothing to show yet.")}</p>`;
  if (key === "read") {
    const hdr = Object.entries(v.header).map(([k, val]) => `${k} ${esc(val)}`).join(", ");
    return `${head}<h2 class="gap2">${esc(v.id)}</h2>
      <p class="data muted gap">${esc(v.image)}${v.n_panels > 1 ? `, panel ${"abcdefgh"[v.panel]} of ${v.n_panels}` : ""}, ${v.peaks.length} peaks found</p>
      <div class="gap">${spectrum(v.peaks, { reveal: true })}</div>
      <p class="data gap">${hdr ? `Header read: ${esc(hdr)}` : "No header fields read."}</p>
      ${v.notes ? `<p class="data muted">Reader note: ${esc(v.notes)}</p>` : ""}`;
  }
  if (key === "lib1") {
    const pairs = v.pairs || [];
    return `${head}<h2 class="gap2">${esc(v.id)}</h2>
      ${v.library ? `<div class="gap">${mirror(v.query, v.library, pairs, { topLabel: `${v.id}, read from the image`, bottomLabel: `library spectrum, ${v.library.name || v.inchikey14}` })}</div>` : `<div class="gap">${spectrum(v.query)}</div><p class="data gap">${esc(v.reason)}</p>`}
      <p class="gap">Cosine similarity <span class="counter" data-to="${v.score ?? ""}">${v.score == null ? "not reported" : "0.00"}</span>, ${n(v.n_matched)} query peaks matched within ${0.07} m/z.</p>
      <p class="data muted">Matched molecule ${esc(v.smiles)}</p>`;
  }
  const ladder = (v.ladder || []).map((s, i) => `<div class="row"><span class="seq" data-delay="${i * 450}">${s.ppm == null ? "All candidates" : `Within ${n(s.ppm)} ppm`}</span><span class="counter seq" data-delay="${i * 450}">${n(s.n)}</span><span class="seq" data-delay="${i * 450}"><span class="bar" style="display:block;width:${Math.max(0.3, (100 * s.n) / Math.max(1, v.ladder[0].n))}%"></span></span></div>`).join("");
  const top = (v.ranked || [])[0];
  return `${head}<h2 class="gap2">${esc(v.id)}</h2>
    <p class="data muted gap">Observed precursor m/z ${v.observed_mz ?? "not read"}${v.status && v.status !== "applied" ? `. Mass screen ${esc(v.status)}: ${esc(v.status_reason)}` : ""}</p>
    <div class="ladder gap2">${ladder}</div>
    ${top ? `<h3 class="section">Best candidate ${esc(top.candidate_id)}, ${esc(top.formula)}, as ${esc(top.adduct)}</h3>
      <div class="gap seq" data-delay="${v.ladder.length * 450}">${fragments(v.observed, top.predicted, top.matched_mz)}</div>
      <p class="gap">${top.matched} observed ${top.matched === 1 ? "peak" : "peaks"} explained by predicted fragments, ${Math.round(top.explained * 100)} per cent of observed intensity.</p>`
      : `<p class="section">No candidate survives the 10 ppm window.</p>`}`;
}

// count a labelled score up to its real value once it is on screen
function runCounters() {
  document.querySelectorAll(".counter[data-to]").forEach((el) => {
    const to = parseFloat(el.dataset.to);
    if (isNaN(to)) return;
    const t0 = performance.now();
    const step = (t) => {
      const f = Math.min(1, (t - t0) / 1400);
      el.textContent = (to * f).toFixed(2);
      if (f < 1) requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
    delete el.dataset.to;
  });
}
// reveal [data-delay] marks in order; with reduced motion everything shows at once
const REDUCE = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
function sequence() {
  document.querySelectorAll(".seq:not(.queued)").forEach((el) => {
    el.classList.add("queued");
    setTimeout(() => el.classList.add("in"), REDUCE ? 0 : +el.dataset.delay || 0);
  });
}
new MutationObserver(() => { runCounters(); sequence(); }).observe(document.getElementById("view"), { childList: true, subtree: true });

// ------------------------------------------------------------------ results
async function viewResults() {
  const r = await api("/api/results");
  chrome({ example: r.example, here: "results" });
  if (!r.run_dir) { $view.innerHTML = `<h1>Results</h1><p class="prose gap">No run yet. <a href="#/">Start a run</a>.</p>`; return; }
  const s = r.stats;
  $view.innerHTML = `
    <h1>Results</h1>
    <p class="prose gap">${n(s.spectra)} spectra read from ${n(s.images)} images, ${n(s.with_peaks)} with peaks. ${r.example ? `${n(r.molecules.length)} molecules from the answer key.` : `${n(s.lib1)} named by Library 1, ${n(s.lib2)} by Library 2.`}</p>
    ${accuracyLine(r.accuracy)}
    <p class="gap"><a href="#/triage">Review all ${n(s.spectra)} spectra</a></p>
    <section class="section"><h2>Binders</h2>
      ${r.binding.has_rows ? `<table class="gap"><thead><tr><th>Protein</th><th>Rank 1</th><th>Rank 2</th><th>Rank 3</th></tr></thead><tbody>
        ${r.binding.targets.map((t) => `<tr><td>${esc(t.id.replace("target_", "Protein "))}</td>${[0, 1, 2].map((k) => `<td>${t.picks[k] ? `<button class="link" data-ev="${esc(t.id)}|${esc(t.picks[k].spectrum_id)}">${esc(t.picks[k].spectrum_id)}${molOf(r, t.picks[k].spectrum_id)}</button>` : `<span class="muted">none</span>`}</td>`).join("")}</tr>`).join("")}
      </tbody></table><p class="data muted gap">Choose a spectrum to see why it was picked.</p><div id="evidence"></div>` : `<p class="gap">No docking yet, so no binder guesses.</p>`}
    </section>
    <section class="section"><h2>Molecules</h2>
      ${r.molecules.length ? `<table class="data gap"><thead><tr><th>Spectrum</th><th>Formula</th><th>SMILES</th><th>Source</th></tr></thead><tbody>
        ${r.molecules.map((m) => { const c = m.candidates[0]; return `<tr><td><a href="#/spectrum/${encodeURIComponent(m.id)}">${esc(m.id)}</a></td><td>${esc(c.formula)}</td><td>${esc(c.smiles)}</td><td>${esc(c.source)}</td></tr>`; }).join("")}
      </tbody></table>` : `<p class="gap">No library results yet.</p>`}
    </section>
    <section class="section"><h2>Submission files</h2>
      <table class="data gap"><tbody>${r.checks.map((c) => `<tr><td>${c.ok ? "ok" : "not ready"}</td><td>${esc(c.name)}</td><td class="muted">${esc(c.detail)}</td></tr>`).join("")}</tbody></table>
      <p class="data muted gap">This run is in ${esc(r.run_dir)}/. The submission is always rebuilt by the pipeline, never edited here.</p>
    </section>`;
  const deep = decodeURIComponent((location.hash.match(/evidence=([^&]+)/) || [])[1] || "");
  if (deep.includes("|") && r.binding.has_rows) showEvidence(...deep.split("|"));
}

const molOf = (r, sid) => { const m = r.molecules.find((x) => x.id === sid); return m && m.candidates[0].formula ? `, ${esc(m.candidates[0].formula)}` : ""; };

// why this molecule: the evidence for one binder, opened in place
async function showEvidence(target, sid) {
  const box = document.getElementById("evidence");
  box.innerHTML = `<p class="gap2 muted">Gathering the evidence for ${esc(sid)}</p>`;
  const e = await api(`/api/evidence?target=${encodeURIComponent(target)}&id=${encodeURIComponent(sid)}`);
  if (e.error) { box.innerHTML = `<p class="gap2">${esc(e.error)}</p>`; return; }
  const m = e.molecule;
  const weak = m && m.source === "Library 2";
  let match = "";
  if (e.lib1 && e.lib1.library) match = `${mirror(e.lib1.query, e.lib1.library, e.lib1.pairs, { height: 280, topLabel: `${sid}, read from the image`, bottomLabel: `measured library spectrum, ${e.lib1.library.name || m.inchikey14}` })}
      <p class="gap">Library 1: cosine similarity ${e.lib1.score == null ? "not reported" : e.lib1.score.toFixed(2)}, ${e.lib1.pairs.length} of ${e.lib1.query.length} peaks matched within 0.07 m/z.</p>`;
  else if (e.lib2 && e.lib2.ranked && e.lib2.ranked.length) {
    const top = e.lib2.ranked[0];
    match = `${fragments(e.lib2.observed, top.predicted, top.matched_mz, { height: 240 })}
      <p class="gap">Library 2: ${n(e.lib2.ladder[e.lib2.ladder.length - 1].n)} of ${n(e.lib2.ladder[0].n)} candidates fit the precursor mass within 10 ppm. Predicted fragments of ${esc(top.candidate_id)} explain ${top.matched} observed ${top.matched === 1 ? "peak" : "peaks"}, ${Math.round(top.explained * 100)} per cent of the observed intensity.</p>`;
  } else if (e.lib1 || e.lib2) match = `<p class="gap">${esc((e.lib1 || e.lib2).reason || "The match can't be drawn.")}</p>`;
  box.innerHTML = `<div class="section" style="border-top:1px solid var(--ink);padding-top:24px">
    <h2>Why ${esc(sid)} for ${esc(target.replace("target_", "protein "))}</h2>
    ${weak ? `<p class="gap"><strong>Weaker evidence.</strong> This molecule was named by Library 2, from predicted fragments. No measured spectrum of it was compared, so treat it as a candidate, not an identification.</p>` : ""}
    <div class="two gap2">
      <div>${match || `<p>No library match to show.</p>`}</div>
      <div>
        ${m ? `<img alt="Structure of ${esc(m.formula)}" src="/api/structure.svg?smiles=${encodeURIComponent(m.smiles)}" width="360" height="260">
          <table class="data gap"><tbody>
            <tr><td>Formula</td><td>${esc(m.formula)}</td></tr>
            <tr><td>SMILES</td><td style="word-break:break-all">${esc(m.smiles)}</td></tr>
            <tr><td>Named by</td><td>${esc(m.source)}${m.source === "Library 1" ? ", a measured spectrum" : m.source === "Library 2" ? ", predicted fragments" : ""}</td></tr>
            <tr><td>Spectrum</td><td><a href="#/spectrum/${encodeURIComponent(sid)}">${esc(sid)}</a>${e.image ? `, from ${esc(e.image)}` : ""}, ${e.n_peaks} peaks</td></tr>
            <tr><td>Docking score</td><td>${e.docking ? `${e.docking.score} from ${esc(e.docking.source)}` : `<span class="muted">no docking yet</span>`}</td></tr>
          </tbody></table>` : `<p>No molecule named for this spectrum.</p>`}
      </div>
    </div>
    <h3 class="section">What we don't know</h3>
    <ul class="data gap" style="max-width:560px;padding-left:18px">${e.unknown.map((u) => `<li style="margin-bottom:8px">${esc(u)}</li>`).join("")}</ul>
  </div>`;
  box.scrollIntoView({ block: "start", behavior: REDUCE ? "auto" : "smooth" });
}
document.addEventListener("click", (e) => {
  const b = e.target.closest("[data-ev]");
  if (b) { const [t, sid] = b.dataset.ev.split("|"); showEvidence(t, sid); }
});

// how much to trust a result: measured numbers only, with where they came from
const pc = (x) => (x == null ? "not measured" : `${(x * 100).toFixed(1)} per cent`);
function accuracyLine(a) {
  if (!a || !a.extraction) return `<p class="data muted gap">No accuracy measurements found. The extractor's test report records them in docs/extractor/TEST_REPORT.md.</p>`;
  const e = a.extraction, stale = a.extractor_now && e.commit && !a.extractor_now.startsWith(e.commit);
  return `<p class="data gap">Reading accuracy, measured on ${n(e.n_charts)} charts with known answers in ${e.n_styles} styles: recall ${pc(e.recall)}, precision ${pc(e.precision)}, median m/z error ${e.mz_med ?? "not measured"}. ${e.below_line} styles fall below the 95 per cent line. Molecule top-1 ${a.top1 ? `${pc(a.top1.value)} on ${esc(a.top1.label || "the test set")}` : "not measured yet"}.</p>
    <p class="data muted">Measured on extractor ${esc(e.commit)}, ${esc(e.date)}${stale ? `. The extractor has changed since (now ${esc(a.extractor_now)}), so these numbers may be out of date` : ""}. <button class="link" id="bystyle">Accuracy by image style</button></p>
    <div id="styles" hidden class="gap">
      <table class="data"><thead><tr><th>Style, hardest first</th><th>recall</th><th>precision</th><th>median m/z error</th><th>95th percentile m/z error</th></tr></thead><tbody>
      ${a.styles.map((x) => `<tr><td>${esc(x.style)}</td><td>${pc(x.recall)}</td><td>${pc(x.precision)}</td><td>${x.mz_med ?? "none found"}</td><td>${x.mz_p95 ?? "none found"}</td></tr>`).join("")}
      </tbody></table>
      <p class="data muted gap">Charts drawn from made-up spectra so every true value is known. Source: ${a.sources.map(esc).join(", ")}.</p>
    </div>`;
}
document.addEventListener("click", (e) => {
  if (e.target.id === "bystyle") { const t = document.getElementById("styles"); t.hidden = !t.hidden; e.target.textContent = t.hidden ? "Accuracy by image style" : "Hide accuracy by image style"; }
});

function reviewControls(state) {
  return `<span>Your call: <strong>${REVIEW_LABEL[state] || REVIEW_LABEL.not_reviewed}</strong></span>
    <button class="action" data-review="confirmed">Confirm</button>
    <button class="link" data-review="rejected">Reject</button>
    ${state !== "not_reviewed" ? `<button class="link" data-review="not_reviewed">Clear</button>` : ""}`;
}
function bindReview(id) {
  const box = document.getElementById("review");
  box.onclick = async (e) => {
    const b = e.target.closest("[data-review]");
    if (!b) return;
    await api("/api/review", { id, status: b.dataset.review });
    box.innerHTML = reviewControls(b.dataset.review);
  };
}
const fmtErr = (e) => (e >= 0.01 ? e.toFixed(2) : e >= 0.0001 ? e.toFixed(4) : e.toExponential(0));
function provenanceNote(d) {
  const c = d.calibration;
  const scale = c ? `One pixel on this panel spans ${c.mz_per_px.toFixed(3)} m/z${c.axis_to != null ? `: the axis runs ${c.axis_from.toFixed(1)} to ${c.axis_to.toFixed(1)} m/z across a plot box ${Math.round(c.plot_width_px)} pixels wide` : ""}, fitted from ${c.n_points} bar positions. An m/z read from a bar can't be closer than that. One read from a printed label is as good as the label's last digit.`
    : "This panel has no bar positions, so the pixel scale is unknown.";
  const src = d.sources_recorded ? "" : " The extractor doesn't yet record which peaks came from a printed label, so the error shown is the bar-position bound.";
  return `<p class="data gap" style="max-width:560px">${scale}${src}</p>`;
}

// ------------------------------------------------------------------ spectrum detail: the image and what was found on it
async function viewSpectrum(id) {
  const [d, r] = await Promise.all([api(`/api/spectrum/${encodeURIComponent(id)}`), api("/api/run")]);
  chrome({ example: r.example, here: "results" });
  if (d.error) { $view.innerHTML = r.run_dir ? `<p class="prose">Spectrum ${esc(id)} isn't in this run. <a href="#/triage">See every spectrum in the run</a></p>` : `<p class="prose">No run is open. <a href="#/">Start a run</a> or open the last one.</p>`; return; }
  const hasBoxes = !!d.plot_box_px && d.peaks.some((p) => p.px);
  $view.innerHTML = `<p class="data muted"><a href="#/results">Results</a>, <a href="#/triage">Triage</a>, <a href="#/run?stage=read&id=${encodeURIComponent(d.id)}">as read during the run</a></p>
    <h1 class="gap">${esc(d.id)}</h1>
    <p class="data muted gap">${esc(d.image)}${d.n_panels > 1 ? `, panel ${"abcdefgh"[d.panel]} of ${d.n_panels}` : ""}, ${d.peaks.length} peaks found</p>
    <p class="gap">Model: ${STATE_LABEL[d.state] || "unknown"}, ${esc(d.why || "")}.</p>
    <div class="actions gap" id="review">${reviewControls(d.review)}</div>
    <p class="data muted gap" id="keys"></p>
    <div class="two gap2">
      <div>
        ${d.has_image ? `<div class="imgwrap"><canvas id="cv"></canvas></div>
          <p class="data gap">${hasBoxes ? `<label><input type="checkbox" id="det" checked> Show detections</label> <span class="muted">A ring marks the top of each bar the reader found. A bar with no ring was missed.</span>`
            : `<span class="muted">This run has no detection positions for this panel${r.example ? ", because the example replay uses the example's own peak lists" : ""}.</span>`}</p>`
          : `<p class="muted">The original image isn't available to this app.</p>`}
        <div class="section">${spectrum(d.peaks.map((p) => [p.mz, p.int]))}</div>
      </div>
      <div>
        <h2>Peaks</h2>
        ${provenanceNote(d)}
        <table class="data gap peaks"><thead><tr><th>m/z</th><th>read from</th><th>error</th><th>intensity</th></tr></thead><tbody>
          ${d.peaks.map((p, k) => `<tr data-k="${k}"><td class="mono-num">${p.mz.toFixed(4)}</td><td>${p.source === "label" ? "printed label" : p.source === "bar" ? "bar position" : `<span class="muted">not recorded</span>`}</td><td class="mono-num">${p.error == null ? `<span class="muted">unknown</span>` : `${p.source ? "" : "up to "}±${fmtErr(p.error)}`}</td><td class="mono-num">${(p.int * 100).toFixed(1)}%</td></tr>`).join("") || `<tr><td>No peaks found.</td></tr>`}
        </tbody></table>
        <p class="data muted gap">Intensity is each bar's height over the tallest bar in the panel.</p>
        <h2 class="section">Header</h2>
        <p class="data muted gap">Read by OCR from the text printed on the image. Fields not printed are left out of the MGF.</p>
        <table class="data gap"><tbody>${d.header.map((h) => `<tr><td>${h.key}</td><td class="${h.value ? "" : "muted"}">${h.value ? esc(h.value) : "not on the image"}</td></tr>`).join("")}</tbody></table>
        ${d.notes ? `<p class="data muted gap">Reader note: ${esc(d.notes)}</p>` : ""}
      </div>
    </div>`;
  bindReview(d.id);
  // keyboard: J next, K previous, C confirm, R reject, space toggles the detections
  let order = JSON.parse(sessionStorage.getItem("order") || "[]");
  if (!order.includes(d.id)) { order = (await api("/api/panels")).map((x) => x.id); sessionStorage.setItem("order", JSON.stringify(order)); }
  const at = order.indexOf(d.id);
  document.getElementById("keys").innerHTML = `${n(at + 1)} of ${n(order.length)} in the triage order. ${at > 0 ? `<a href="#/spectrum/${encodeURIComponent(order[at - 1])}">Previous</a>` : `<span class="muted">Previous</span>`}, ${at < order.length - 1 ? `<a href="#/spectrum/${encodeURIComponent(order[at + 1])}">next</a>` : `<span class="muted">next</span>`}. J and K move, C confirms, R rejects, space shows or hides the detections.`;
  const keys = async (e) => {
    if (e.target.closest("input, select, textarea") && e.key !== " ") return;
    const k = e.key.toLowerCase();
    if (k === "j" && at < order.length - 1) location.hash = `#/spectrum/${encodeURIComponent(order[at + 1])}`;
    else if (k === "k" && at > 0) location.hash = `#/spectrum/${encodeURIComponent(order[at - 1])}`;
    else if (k === "c" || k === "r") {
      const status = k === "c" ? "confirmed" : "rejected";
      await api("/api/review", { id: d.id, status });
      document.getElementById("review").innerHTML = reviewControls(status);
    } else if (e.key === " ") {
      const det = document.getElementById("det");
      if (det) { e.preventDefault(); det.checked = !det.checked; det.dispatchEvent(new Event("change")); }
    }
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
    const W = Math.min(960, cv.parentElement.clientWidth), sc = W / img.naturalWidth;
    cv.width = W; cv.height = Math.round((y1 - y0) * sc);
    const g = cv.getContext("2d");
    g.drawImage(img, 0, y0, img.naturalWidth, y1 - y0, 0, 0, W, cv.height);
    const det = document.getElementById("det");
    if (!hasBoxes || (det && !det.checked)) return;
    g.save(); g.translate(0, -y0 * sc);
    g.strokeStyle = "#0C0C0C"; g.lineWidth = 1; g.setLineDash([4, 3]);
    g.strokeRect(b[0] * sc + 0.5, b[1] * sc + 0.5, (b[2] - b[0]) * sc, (b[3] - b[1]) * sc);
    g.setLineDash([]);
    d.peaks.forEach((p, k) => {
      if (!p.px) return;
      const x = p.px[0] * sc, y = p.px[1] * sc, rad = k === hl ? 7 : 4;
      g.lineWidth = 3; g.strokeStyle = "#F6F7F8"; g.beginPath(); g.arc(x, y, rad, 0, 7); g.stroke();   // halo so the ring reads on any colour
      g.lineWidth = k === hl ? 2 : 1.25; g.strokeStyle = "#0C0C0C"; g.beginPath(); g.arc(x, y, rad, 0, 7); g.stroke();
      if (k === hl) { g.beginPath(); g.moveTo(x, y + rad); g.lineTo(x, b[3] * sc); g.stroke(); }
    });
    g.restore();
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

// ------------------------------------------------------------------ triage: every panel at once, virtualised
const STATE_LABEL = { hit: "Hit", unsure: "Model unsure", no_signal: "No signal" };
const STATE_INK = { hit: "#0C0C0C", unsure: "#8A8C8F", no_signal: "#D4D5D7" };
const REVIEW_LABEL = { not_reviewed: "Not reviewed", confirmed: "Confirmed", rejected: "Rejected", unsure: "Marked unsure" };
const T = JSON.parse(sessionStorage.getItem("triage") || "null") || { state: "all", layout: "all", format: "all", header: "all", review: "all" };
function triageFilter(rows) {
  return rows.filter((r) => (T.state === "all" || r.state === T.state) && (T.layout === "all" || r.layout === T.layout) &&
    (T.format === "all" || r.format === T.format) && (T.header === "all" || r.header === T.header) && (T.review === "all" || r.review === T.review));
}
async function viewTriage() {
  const [rows, run] = await Promise.all([api("/api/panels"), api("/api/run")]);
  chrome({ example: run.example, here: "triage" });
  if (!rows.length) { $view.innerHTML = `<h1>Triage</h1><p class="prose gap">No extracted files yet, so nothing to review. <a href="#/">Start a run</a>.</p>`; return; }
  const count = (k, v) => rows.filter((r) => r[k] === v).length;
  const opt = (k, vals, labels) => `<select data-k="${k}">${[["all", "any"], ...vals.map((v, i) => [v, labels ? labels[i] : v])].map(([v, l]) => `<option value="${v}" ${T[k] === v ? "selected" : ""}>${l}</option>`).join("")}</select>`;
  const list = triageFilter(rows);
  sessionStorage.setItem("order", JSON.stringify(list.map((r) => r.id)));
  const reviewed = rows.filter((r) => r.review !== "not_reviewed").length;
  $view.innerHTML = `<h1>Triage</h1>
    <p class="gap"><span class="mono-num">${n(reviewed)}</span> of ${n(rows.length)} spectra reviewed.</p>
    <p class="data gap">${["all", "hit", "unsure", "no_signal"].map((k) => k === T.state
        ? `<strong>${k === "all" ? "All" : STATE_LABEL[k]} ${n(k === "all" ? rows.length : count("state", k))}</strong>`
        : `<button class="link" data-state="${k}">${k === "all" ? "All" : STATE_LABEL[k]} ${n(k === "all" ? rows.length : count("state", k))}</button>`).join(", ")}</p>
    <p class="data gap">Layout ${opt("layout", ["single", "stacked"])}, format ${opt("format", [...new Set(rows.map((r) => r.format))].sort())}, header ${opt("header", ["printed", "none"], ["printed", "not printed"])}, review ${opt("review", ["not_reviewed", "confirmed", "rejected"], ["not reviewed", "confirmed", "rejected"])}</p>
    <p class="data muted gap">Hit: peaks read and named by a measured spectrum. Model unsure: named only from predicted fragments, not named, or the reader left a warning. No signal: no peaks read. Showing ${n(list.length)}.</p>
    <div id="grid" class="gap2" style="position:relative"></div>`;
  $view.querySelectorAll("[data-state]").forEach((b) => b.onclick = () => { T.state = b.dataset.state; sessionStorage.setItem("triage", JSON.stringify(T)); viewTriage(); });
  $view.querySelectorAll("select[data-k]").forEach((sel) => sel.onchange = () => { T[sel.dataset.k] = sel.value; sessionStorage.setItem("triage", JSON.stringify(T)); viewTriage(); });

  // virtual grid: fixed cells, only the rows near the viewport exist in the DOM
  const grid = document.getElementById("grid"), CW = 168, CH = 92, GAP = 12;
  let cols = 1, drawn = "";
  const layout = () => {
    cols = Math.max(1, Math.floor((grid.clientWidth + GAP) / (CW + GAP)));
    grid.style.height = `${Math.ceil(list.length / cols) * (CH + GAP)}px`;
    drawn = ""; paint();
  };
  const paint = () => {
    const top = grid.getBoundingClientRect().top + window.scrollY;
    const first = Math.max(0, Math.floor((window.scrollY - top) / (CH + GAP)) - 2);
    const last = Math.min(Math.ceil(list.length / cols), Math.ceil((window.scrollY - top + window.innerHeight) / (CH + GAP)) + 2);
    const key = `${first}:${last}:${cols}`;
    if (key === drawn) return;
    drawn = key;
    const frag = document.createDocumentFragment();
    for (let row = first; row < last; row++) for (let c = 0; c < cols; c++) {
      const r = list[row * cols + c];
      if (!r) break;
      const a = document.createElement("a");
      a.href = `#/spectrum/${encodeURIComponent(r.id)}`;
      a.title = `${r.id}: ${STATE_LABEL[r.state]}, ${r.why}`;
      a.style.cssText = `position:absolute;left:${c * (CW + GAP)}px;top:${row * (CH + GAP)}px;width:${CW}px;height:${CH}px;text-decoration:none`;
      const cv = document.createElement("canvas");
      cv.width = CW; cv.height = 64;
      cv.style.cssText = `display:block;border-bottom:1px solid ${STATE_INK[r.state]};background:${r.state === "no_signal" ? "#EEEFF0" : "transparent"}`;
      window.Plots.mini(cv.getContext("2d"), r.peaks, 0, 0, CW, 63, STATE_INK[r.state]);
      const cap = document.createElement("div");
      cap.className = "data";
      cap.style.cssText = "display:flex;justify-content:space-between;padding-top:6px";
      cap.innerHTML = `<span>${esc(r.id)}</span><span class="muted">${r.review === "not_reviewed" ? STATE_LABEL[r.state].toLowerCase() : REVIEW_LABEL[r.review].toLowerCase()}</span>`;
      a.append(cv, cap);
      frag.appendChild(a);
    }
    grid.replaceChildren(frag);
  };
  const onScroll = () => requestAnimationFrame(paint);
  window.addEventListener("scroll", onScroll, { passive: true });
  window.addEventListener("resize", layout);
  onLeave(() => { window.removeEventListener("scroll", onScroll); window.removeEventListener("resize", layout); });
  layout();
}

// ------------------------------------------------------------------ router
function route() {
  cleanup.forEach((f) => f()); cleanup = [];
  background(null);
  const [, rawPage, arg] = (location.hash || "#/").split("/");
  const page = (rawPage || "").split("?")[0];
  ({ "": viewStart, run: viewRun, results: viewResults, triage: viewTriage, spectrum: () => viewSpectrum(decodeURIComponent(arg || "")) }[page] || viewStart)();
  window.scrollTo(0, 0);
}
window.addEventListener("hashchange", route);
route();
