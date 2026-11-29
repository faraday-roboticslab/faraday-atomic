/* Faraday Atomic front-end. Same API as the public API; shared links use read-only endpoints. */
"use strict";
const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => [...r.querySelectorAll(s)];
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const LS = { get(k) { try { return localStorage.getItem(k); } catch (e) { return null; } }, set(k, v) { try { localStorage.setItem(k, v); } catch (e) { } } };
const KJ = 4.184;
const COLORS = { C: 0xc8ccd8, H: 0xffffff, O: 0xff4d4d, N: 0x5b8cff, S: 0xf2c94c, P: 0xff9f43, F: 0x7ed957, Cl: 0x39c06b, Br: 0xa0522d, I: 0x7d3c98, B: 0xffb5b5, Si: 0xb0b0c0 };
const OVERLAY = [0xffb020, 0x20d3a0, 0xff5fa2, 0x4cc9f0, 0xb8f200, 0xff7a45];
const S = {
  key: LS.get("atomic.key"), shared: null, batch: null, run: null, molId: null, aligned: null,
  sel: 0, overlay: new Set(), overlayOn: false, showH: true, ballStick: true, measure: false, picks: [], unit: "kcal",
  staged: null, filter: "all", search: "", poll: null, propTab: "details", vibMode: null, vibTimer: null,
  lang: LS.get("atomic.lang") || ((navigator.language || "en").toLowerCase().startsWith("fr") ? "fr" : "en"), tourStep: -1, tourDone: LS.get("atomic.tour") === "1", options: {}, protocolId: null,
};
let V = null; // 3Dmol viewer

/* ------------------------------------------------------------------ API */
const sharedBase = () => `/api/shared/${S.shared}`;
async function api(path, opt = {}) {
  const headers = { ...(opt.headers || {}) };
  if (S.key) headers["X-Project-Key"] = S.key;
  if (opt.json !== undefined) { headers["Content-Type"] = "application/json"; opt.body = JSON.stringify(opt.json); }
  const r = await fetch(path, { method: opt.method || "GET", headers, body: opt.body });
  if (r.status === 401 && !S.shared) { await newProject(); return api(path, opt); }
  const ct = r.headers.get("content-type") || "";
  const data = ct.includes("json") ? await r.json() : await r.text();
  if (!r.ok) throw new Error((data && data.detail) ? (typeof data.detail === "string" ? data.detail : JSON.stringify(data.detail)) : r.statusText);
  return data;
}
async function newProject() {
  const p = await fetch("/api/projects", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ name: "My private project" }) }).then(r => r.json());
  S.key = p.key; LS.set("atomic.key", p.key);
}
const A = {
  batch: id => S.shared ? api(sharedBase()) : api(`/api/batches/${id}`),
  run: id => S.shared ? api(`${sharedBase()}/runs/${id}`) : api(`/api/runs/${id}`),
  aligned: id => S.shared ? api(`${sharedBase()}/runs/${id}/aligned`) : api(`/api/runs/${id}/aligned`),
  depict: mid => window.ATOMIC_DEMO ? window.ATOMIC_DEMO.depict[mid] : S.shared ? `${sharedBase()}/molecules/${mid}/depict.svg` : `/api/molecules/${mid}/depict.svg?key=${encodeURIComponent(S.key)}`,
  dl: path => `${path}${path.includes("?") ? "&" : "?"}key=${encodeURIComponent(S.key || "")}`,
};
function toast(msg, ms = 4200) {
  const t = $("#toast"); t.textContent = msg; t.hidden = false; clearTimeout(toast.t); toast.t = setTimeout(() => t.hidden = true, ms);
}

/* ------------------------------------------------------------------ viewer */
function initViewer() {
  V = $3Dmol.createViewer($("#viewer"), { backgroundColor: "#0e1020", antialias: true });
  window.addEventListener("resize", () => { V.resize(); V.render(); });
  try { new ResizeObserver(() => { V.resize(); V.render(); }).observe($("#viewer-wrap")); } catch (e) { }
}
function fit() { V.zoomTo(); V.zoom(0.95); }
const confs = () => (S.run && S.run.result) ? S.run.result.conformers : [];
const syms = () => S.run.result.symbols;
function xyzOf(coords) { return `${coords.length}\n\n` + coords.map((c, i) => `${syms()[i]} ${c[0]} ${c[1]} ${c[2]}`).join("\n"); }
const alignedCoords = k => S.aligned ? S.aligned[k].coords_A : confs()[k].coords_A;
function styleFor(color) {
  const cs = color ? { color } : { colorscheme: { prop: "elem", map: COLORS } };
  return S.ballStick ? { stick: { radius: 0.14, ...cs }, sphere: { scale: 0.26, ...cs } } : { stick: { radius: 0.2, ...cs } };
}
function drawViewer(keepView) {
  if (!V) return;
  V.removeAllLabels(); V.removeAllShapes(); V.clear();
  const has = confs().length > 0;
  $("#empty").hidden = has; $("#vtools").hidden = !has;
  if (!has) { V.render(); return; }
  stopVib();
  const show = [S.sel]; let list = [];
  if (S.overlayOn) { S.overlay.forEach(k => { if (k !== S.sel) list.push(k); }); }
  V.addModel(xyzOf(alignedCoords(S.sel)), "xyz");
  const sty = (m, color) => {
    V.setStyle({ model: m }, styleFor(color));
    if (!S.showH) V.setStyle({ model: m, elem: "H" }, {});
  };
  sty(0, null);
  list.forEach((k, i) => { V.addModel(xyzOf(alignedCoords(k)), "xyz"); sty(i + 1, OVERLAY[i % OVERLAY.length]); });
  V.setClickable({}, true, onAtomClick);
  if (!keepView) fit();
  V.render();
  $("#vlabel").hidden = false;
  const c = confs()[S.sel];
  $("#vlabel").textContent = `Form #${S.sel + 1} · ${S.run.result.method_label || S.run.result.protocol.method}` + (S.overlayOn && list.length ? ` · +${list.length} superposed` : "");
  if (S.molId) { const img = $("#inset2d"); img.innerHTML = `<img alt="2D drawing" src="${A.depict(S.molId)}">`; }
  redrawMeasure();
}
function onAtomClick(atom) {
  const p = { x: atom.x, y: atom.y, z: atom.z, elem: atom.elem, idx: atom.index };
  if (!S.measure) {
    V.removeAllLabels();
    V.addLabel(`${atom.elem}${atom.index + 1}`, { position: p, fontSize: 12, backgroundColor: "#6c4dff", fontColor: "#fff", backgroundOpacity: 0.9 });
    V.render();
    return;
  }
  if (S.picks.length >= 4) S.picks = [];
  S.picks.push(p); redrawMeasure();
}
const dist = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
function angle(a, b, c) {
  const u = [a.x - b.x, a.y - b.y, a.z - b.z], v = [c.x - b.x, c.y - b.y, c.z - b.z];
  const d = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  return Math.acos(Math.max(-1, Math.min(1, d / (Math.hypot(...u) * Math.hypot(...v))))) * 180 / Math.PI;
}
function dihedral(a, b, c, d) {
  const sub = (p, q) => [p.x - q.x, p.y - q.y, p.z - q.z], cr = (u, v) => [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  const b1 = sub(b, a), b2 = sub(c, b), b3 = sub(d, c), n1 = cr(b1, b2), n2 = cr(b2, b3);
  const m1 = cr(n1, b2.map(x => x / Math.hypot(...b2)));
  return Math.atan2(dot(m1, n2), dot(n1, n2)) * 180 / Math.PI;
}
function redrawMeasure() {
  if (!V) return;
  V.removeAllLabels(); V.removeAllShapes();
  const P = S.picks, R = $("#readout");
  if (!S.measure || !P.length) { R.hidden = !S.measure; R.textContent = S.measure ? "Measure: click 2 atoms (distance), 3 (angle) or 4 (dihedral)" : ""; V.render(); return; }
  P.forEach(p => V.addSphere({ center: p, radius: 0.32, color: "#ffd166", alpha: 0.55 }));
  for (let i = 0; i < P.length - 1; i++) V.addLine({ start: P[i], end: P[i + 1], dashed: true, color: "#ffd166" });
  const lab = (t, pos) => V.addLabel(t, { position: pos, fontSize: 13, backgroundColor: "#ffd166", fontColor: "#14162a", backgroundOpacity: 0.95 });
  const mid = (a, b) => ({ x: (a.x + b.x) / 2, y: (a.y + b.y) / 2, z: (a.z + b.z) / 2 });
  const names = P.map(p => `${p.elem}${p.idx + 1}`).join("–");
  let txt = `${names}: `;
  if (P.length >= 2) { const d = dist(P[0], P[1]); lab(`${d.toFixed(3)} Å`, mid(P[0], P[1])); txt += `d = ${d.toFixed(3)} Å`; }
  if (P.length >= 3) { const a = angle(P[0], P[1], P[2]); lab(`${a.toFixed(1)}°`, P[1]); txt += `  ∠ = ${a.toFixed(1)}°`; }
  if (P.length === 4) { const t = dihedral(...P); txt += `  τ = ${t.toFixed(1)}°`; }
  R.hidden = false; R.textContent = txt + "  (measured on the xTB-optimized geometry)";
  V.render();
}

/* ------------------------------------------------------------------ vibrations */
function stopVib() { if (S.vibTimer) { clearInterval(S.vibTimer); S.vibTimer = null; } }
function playMode(k) {
  const v = S.run.result.vibrations; if (!v || !v.modes_displacement) return;
  stopVib(); S.vibMode = k;
  const base = alignedCoords(0), mode = v.modes_displacement[k], N = 24, amp = 0.35;
  let frames = "";
  for (let f = 0; f < N; f++) {
    const s = Math.sin(2 * Math.PI * f / N) * amp;
    frames += `${base.length}\nmode\n` + base.map((c, i) => `${syms()[i]} ${c[0] + s * mode[i][0]} ${c[1] + s * mode[i][1]} ${c[2] + s * mode[i][2]}`).join("\n") + "\n";
  }
  V.removeAllLabels(); V.removeAllShapes(); V.clear();
  V.addModelsAsFrames(frames, "xyz");
  V.setStyle({}, styleFor(null)); if (!S.showH) V.setStyle({ elem: "H" }, {});
  fit(); V.render();
  let i = 0; S.vibTimer = setInterval(() => { V.setFrame(i++ % N); V.render(); }, 45);
  $("#vlabel").textContent = `Vibration ${v.frequencies_cm1[k].toFixed(0)} cm⁻¹ (form #1)`;
  renderProps();
}

/* ------------------------------------------------------------------ rendering */
const fmtE = c => S.unit === "kcal" ? `${c.rel_energy_kcal_mol.toFixed(2)} kcal/mol` : `${c.rel_energy_kj_mol.toFixed(2)} kJ/mol`;
const relVal = c => S.unit === "kcal" ? c.rel_energy_kcal_mol : c.rel_energy_kj_mol;
function renderProject() {
  const el = $("#proj");
  if (S.shared) { el.textContent = "Shared read-only view"; return; }
  api("/api/project").then(p => { el.textContent = `🔒 Private · ${Math.round(p.compute_budget_s.used)}/${p.compute_budget_s.limit} s compute`; }).catch(() => { });
}
function renderAnswer() {
  const el = $("#answer");
  const b = S.batch, r = S.run;
  let h = "";
  if (S.scopeMsg) { el.innerHTML = `<div class="scope"><b>Outside what Atomic can answer yet.</b><p>${esc(S.scopeMsg)}</p></div>`; return; }
  if (S.exercise) h += `<div class="exercise card" style="margin-bottom:10px"><b>Exercise</b><p>${esc(S.exercise)}</p></div>`;
  if (!b) { el.innerHTML = `<div class="answer-empty"><b>Your answer appears here.</b><p class="note">Import a structure, or try an example. Atomic picks a protocol, runs xTB and shows what it found.</p></div>`; return; }
  const L = x => (S.lang === "fr" && x && x.fr) ? { ...x, ...x.fr } : x;
  const badge = b.demo ? `<span class="badge ex">Demo data</span><span class="badge live">precomputed with GFN2-xTB</span>` : b.is_example ? `<span class="badge ex">Example input</span><span class="badge live">computed live</span>` : "";
  if (S.shared) h += `<span class="badge">read-only</span>`;
  if (b.molecules.length > 1) {
    h += `${badge}<h2>${esc(L(b.answer).headline)}</h2><p class="sub">${esc(L(b.answer).details.join(" "))}</p>`;
  }
  if (r && r.status === "done" && r.answer) {
    if (b.molecules.length > 1) h += `<hr style="border:0;border-top:1px solid var(--line);margin:10px 0">`;
    const ra = L(r.answer);
    h += `${b.molecules.length === 1 ? badge : ""}<div class="note">${esc(r.molecule.name)}</div><h2>${esc(ra.headline)}</h2>`;
    ra.details.forEach(d => h += `<p>${esc(d)}</p>`);
    if (r.answer.llm_explanation) h += `<p><span class="badge llm">Claude</span>${esc(r.answer.llm_explanation)}</p>`;
    h += `<div class="cav">${ra.caveats.map(esc).join("<br>")}</div>`;
    const issues = r.molecule.info.issues.filter(i => i.level !== "info");
    issues.forEach(i => h += `<div class="issue ${i.level}">${esc(i.message)}</div>`);
  } else if (r && ["pending", "running"].includes(r.status)) {
    const pr = r.progress; const pct = pr && pr.total ? Math.round(100 * pr.done / pr.total) : 4;
    h += `${badge}<h2>${r.status === "running" ? "Computing…" : "Queued"}</h2><p class="sub">${esc(r.molecule ? r.molecule.name : "")} ${pr ? `· ${esc(pr.stage)} ${pr.done}/${pr.total}` : ""}</p><div class="progress"><i style="width:${pct}%"></i></div>`;
  } else if (r && ["blocked", "cancelled"].includes(r.status)) {
    h += `<h2>${r.status === "blocked" ? "This input could not be computed" : "Cancelled"}</h2><p>${esc(r.reason || "")}</p>`;
  } else if (b.molecules.length === 1) {
    const m = b.molecules[0];
    if (m.status === "blocked") h += `${badge}<h2>This input could not be computed</h2><p>${esc(m.run ? m.run.reason : m.block_reason)}</p>`;
    else h += `${badge}<h2>Working…</h2>`;
  } else h += `<p class="note">Select a molecule in the table to open it.</p>`;
  el.innerHTML = h;
}
function renderRanking() {
  const cs = confs();
  const show = cs.length > 0;
  $("#rank-card").hidden = !show; $("#chart-card").hidden = !show; $("#props-card").hidden = !show; $("#out-card").hidden = !(show || S.batch);
  if (!show) return;
  const max = Math.max(...cs.map(relVal), 0.0001);
  $("#ranking").innerHTML = cs.map((c, i) => `<div class="row ${i === S.sel ? "sel" : ""}" data-i="${i}">
    <div class="rk">${i + 1}</div>
    <div><div class="de">${i === 0 ? "Most stable form found" : "+" + fmtE(c)}</div>
      <div class="bar"><i style="width:${Math.max(2, 100 * relVal(c) / max)}%"></i></div>
      <div class="sub">${(c.population_298K * 100).toFixed(0)}% at 298 K${c.xtb_rank != null ? ` · xTB #${c.xtb_rank + 1}${c.rank_change > 0 ? " ▲" : c.rank_change < 0 ? " ▼" : ""}` : ""}${c.duplicates.length ? ` · ${c.duplicates.length} duplicate${c.duplicates.length > 1 ? "s" : ""} merged` : ""}</div></div>
    <div class="sub">${c.rel_energy_eh === 0 ? "" : ""}</div>
    <button class="ov ${S.overlay.has(i) ? "on" : ""}" data-ov="${i}" title="Add to superposition" aria-label="Add form ${i + 1} to superposition">⊕</button></div>`).join("");
  $$("#ranking .row").forEach(r => r.onclick = e => { if (e.target.closest("[data-ov]")) return; selectForm(+r.dataset.i); });
  $$("#ranking [data-ov]").forEach(b => b.onclick = () => toggleOverlay(+b.dataset.ov));
  renderChart(); renderGap();
}
function renderChart() {
  const cs = confs(); const W = 360, H = 165, L = 38, R = 12, T = 12, B = 40;
  const max = Math.max(...cs.map(relVal), 0.0001);
  const x = i => cs.length === 1 ? (L + W - R) / 2 : L + (W - L - R) * i / (cs.length - 1);
  const y = v => H - B - (H - B - T) * v / max;
  let g = `<line x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}" stroke="#d9d6cc"/><line x1="${L}" y1="${T}" x2="${L}" y2="${H - B}" stroke="#d9d6cc"/>`;
  g += `<text x="${L - 5}" y="${H - B + 3}" text-anchor="end">0</text><text x="${L - 5}" y="${T + 4}" text-anchor="end">${max.toFixed(1)}</text>`;
  g += `<text x="${(L + W) / 2}" y="${H - 4}" text-anchor="middle">form # (most stable first) · ΔE in ${S.unit === "kcal" ? "kcal/mol" : "kJ/mol"}</text>`;
  cs.forEach((c, i) => {
    const sel = i === S.sel, ov = S.overlay.has(i);
    g += `<g data-i="${i}" style="cursor:pointer"><title>#${i + 1}: ${i === 0 ? "most stable found" : "+" + fmtE(c)}</title>
      <line x1="${x(i)}" y1="${H - B}" x2="${x(i)}" y2="${y(relVal(c))}" stroke="${sel ? "#6c4dff" : "#bdb6e8"}" stroke-width="${sel ? 3 : 2}"/>
      <circle cx="${x(i)}" cy="${y(relVal(c))}" r="${sel ? 8 : 6}" fill="${sel ? "#6c4dff" : "#fff"}" stroke="#6c4dff" stroke-width="2" ${ov ? 'stroke-dasharray="3 2"' : ""}/>
      <text x="${x(i)}" y="${H - B + 12}" text-anchor="middle" style="fill:${sel ? "#6c4dff" : "#6a6d80"};font-weight:${sel ? 700 : 400}">${i + 1}</text>
      <rect x="${x(i) - 14}" y="${T}" width="28" height="${H - B - T + 14}" fill="transparent"/></g>`;
  });
  $("#chart").innerHTML = g;
  $$("#chart g").forEach(el => el.onclick = () => selectForm(+el.dataset.i));
}
function renderGap() {
  const cs = confs(); const set = [...S.overlay].sort((a, b) => a - b);
  let t = "";
  if (cs.length > 1) {
    const a = cs[S.sel];
    if (set.length && !(set.length === 1 && set[0] === S.sel)) {
      const other = set.find(k => k !== S.sel); const b = cs[other];
      const d = Math.abs(a.rel_energy_kcal_mol - b.rel_energy_kcal_mol);
      t = `Gap between #${S.sel + 1} and #${other + 1}: <b>${d.toFixed(2)} kcal/mol</b> (${(d * KJ).toFixed(2)} kJ/mol)`;
    } else t = `Selected #${S.sel + 1}: ${S.sel === 0 ? "the most stable form found" : "<b>+" + fmtE(a) + "</b> above the most stable form found"}`;
  }
  $("#gap").innerHTML = t;
}
function renderProps() {
  const r = S.run, el = $("#props"); if (!r || !r.result) return;
  const c = confs()[S.sel], v = r.result.vibrations;
  const hasVib = v && v.frequencies_cm1;
  $$("#prop-tabs button").forEach(b => {
    b.classList.toggle("on", b.dataset.t === S.propTab);
    if (b.dataset.t === "vib") { b.disabled = !hasVib; b.title = hasVib ? "" : "Not computed yet: enable vibrations in Method & files"; }
    if (b.dataset.t === "spec") { b.disabled = !hasVib; b.title = hasVib ? "" : "Needs a vibrations calculation"; }
    if (b.dataset.t === "ana") { const isD = r.result.protocol.workflow === "dft_refine"; b.disabled = isD; b.title = isD ? "Open the xTB result to run analyses (the DFT result reuses its geometries)" : ""; }
    if (b.dataset.t === "orb") { b.disabled = c.homo_ev == null; b.title = c.homo_ev == null ? "No closed-shell orbital data" : ""; }
  });
  if (S.propTab === "details") {
    el.innerHTML = `<dl class="kv">
      <dt>Total energy (xTB)</dt><dd>${c.energy_eh.toFixed(8)} Eh</dd>
      <dt>Relative energy</dt><dd>${c.rel_energy_kcal_mol.toFixed(3)} kcal/mol · ${c.rel_energy_kj_mol.toFixed(3)} kJ/mol</dd>
      <dt>Convergence</dt><dd>${c.fmax_final_eV_A == null ? "single point on the xTB geometry (not re-optimised)" : (c.converged ? "converged" : "not converged") + " · " + c.opt_steps + " steps · max force " + c.fmax_final_eV_A.toFixed(4) + " eV/Å"}</dd>
      <dt>Heavy-atom RMSD to #1</dt><dd>${c.heavy_atom_rmsd_to_best_A == null ? "not computed" : c.heavy_atom_rmsd_to_best_A.toFixed(3) + " Å"}</dd>
      <dt>Dipole</dt><dd>${c.dipole_debye == null ? "not computed" : c.dipole_debye.toFixed(2) + " D"}</dd>
      <dt>Boltzmann weight, 298 K</dt><dd>${(c.population_298K * 100).toFixed(1)} %</dd></dl>
      <p class="note">Total energies are never compared between different molecules.</p>`;
  } else if (S.propTab === "orb") {
    el.innerHTML = c.homo_ev == null ? "<p class='note'>No orbital data for this form.</p>" : `<dl class="kv"><dt>HOMO</dt><dd>${c.homo_ev.toFixed(3)} eV</dd><dt>LUMO</dt><dd>${c.lumo_ev.toFixed(3)} eV</dd><dt>HOMO–LUMO gap</dt><dd>${c.homo_lumo_gap_ev.toFixed(3)} eV</dd></dl>
      <p class="note">The energies above come from xTB. Orbital surfaces are computed on request with DFT (PBE0/def2-SVP) at this xTB geometry.</p>
      <div class="row" style="gap:8px;flex-wrap:wrap"><button class="btn small" id="orb-homo">Show HOMO</button><button class="btn small" id="orb-lumo">Show LUMO</button><button class="btn small ghost" id="orb-off">Hide</button></div><div id="orb-msg" class="sub" style="margin-top:6px"></div>`;
    if (window.bindOrbitals) window.bindOrbitals();
  } else if (S.propTab === "vib" && hasVib) {
    el.innerHTML = `<p class="note">Harmonic frequencies of form #1 (unscaled). Click a mode to animate it on the structure.${v.n_imaginary ? ` <b>${v.n_imaginary} imaginary mode(s): not a true minimum.</b>` : ""}</p>
      <div style="max-height:190px;overflow:auto"><table class="mini">${v.frequencies_cm1.map((f, i) => `<tr class="mrow ${S.vibMode === i ? "cur" : ""}" data-m="${i}"><td>${i + 1}</td><td>${f.toFixed(1)} cm⁻¹</td><td>${(v.relative_intensity[i] * 100).toFixed(0)}% rel. int.</td></tr>`).join("")}</table></div>
      <button class="btn small" id="vib-stop">Stop animation</button>`;
    $$("#props tr.mrow").forEach(t => t.onclick = () => playMode(+t.dataset.m));
    $("#vib-stop").onclick = () => { stopVib(); S.vibMode = null; drawViewer(true); renderProps(); };
  } else if (S.propTab === "ana" && window.renderAnalyses) {
    window.renderAnalyses(el, r, c);
  } else if (S.propTab === "spec" && hasVib) {
    const f = v.frequencies_cm1, I = v.relative_intensity, W = 360, H = 140, L = 10, R = 10;
    const lo = 0, hi = Math.max(...f) + 200; const x = nu => L + (W - L - R) * (hi - nu) / (hi - lo); // IR convention: high wavenumber left
    const pts = []; for (let nu = hi; nu >= lo; nu -= 8) { let s = 0; f.forEach((fi, i) => { s += I[i] * Math.exp(-Math.pow(nu - fi, 2) / (2 * 25 * 25)); }); pts.push([x(nu), s]); }
    const mx = Math.max(...pts.map(p => p[1]), 1e-9);
    const path = pts.map((p, i) => `${i ? "L" : "M"}${p[0].toFixed(1)},${(H - 24 - (H - 40) * p[1] / mx).toFixed(1)}`).join(" ");
    let sticks = f.map((fi, i) => `<line x1="${x(fi)}" x2="${x(fi)}" y1="${H - 24}" y2="${H - 24 - (H - 40) * I[i]}" stroke="#bdb6e8"/>`).join("");
    let ticks = [500, 1000, 1500, 2000, 2500, 3000, 3500].filter(t => t < hi).map(t => `<text x="${x(t)}" y="${H - 8}" text-anchor="middle">${t}</text>`).join("");
    el.innerHTML = `<div class="spec"><svg viewBox="0 0 ${W} ${H}">${sticks}<path d="${path}" fill="none" stroke="#6c4dff" stroke-width="2"/>${ticks}<text x="${W / 2}" y="${H}" text-anchor="middle"></text></svg></div>
      <p class="note">Computed IR-like spectrum of form #1: harmonic xTB frequencies, relative intensities from dipole derivatives, 25 cm⁻¹ Gaussian broadening, wavenumber in cm⁻¹. Not scaled; not for quantitative comparison with experiment.</p>`;
  }
}
function renderTable() {
  const b = S.batch; const wrap = $("#table-wrap");
  if (!b || b.molecules.length < 2) { wrap.hidden = true; $("#viewer-wrap").style.minHeight = ""; return; }
  wrap.hidden = false;
  const order = ["all", "pending", "running", "done", "blocked"];
  const cnt = s => s === "all" ? b.molecules.length : b.molecules.filter(m => m.status === s).length;
  const lbl = { all: "All", pending: "Waiting", running: "Running", done: "Done", blocked: "Blocked" };
  $("#filters").innerHTML = order.map(s => `<button class="fchip ${S.filter === s ? "on" : ""}" data-f="${s}">${lbl[s]} ${cnt(s)}</button>`).join("");
  $$("#filters .fchip").forEach(x => x.onclick = () => { S.filter = x.dataset.f; renderTable(); });
  const rows = b.molecules.filter(m => (S.filter === "all" || m.status === S.filter || (S.filter === "blocked" && m.status === "cancelled")) && m.name.toLowerCase().includes(S.search.toLowerCase()));
  $("#mol-table").innerHTML = `<tr><th>Molecule</th><th>Status</th><th>Forms</th><th>Next form above best</th><th>Notes</th><th></th></tr>` + rows.map(m => {
    const s = m.run && m.run.summary, r = m.run;
    const note = m.status === "blocked" || m.status === "cancelled" ? (r ? r.reason : m.block_reason) : (m.info.issues.filter(i => i.level === "warning").map(i => i.message)[0] || "");
    const pr = r && r.progress && m.status === "running" ? ` ${r.progress.done}/${r.progress.total}` : "";
    return `<tr class="mrow ${m.molecule_id === S.molId ? "cur" : ""}" data-m="${m.molecule_id}" data-r="${r ? r.id : ""}" data-s="${m.status}">
      <td><b>${esc(m.name)}</b> <span class="tag">${esc(m.format)}</span></td><td><span class="st ${m.status}">${m.status === "pending" ? "waiting" : m.status}${pr}</span></td>
      <td>${s ? s.n_unique : "–"}</td><td>${s && s.gap_to_second_kcal_mol != null ? "+" + s.gap_to_second_kcal_mol.toFixed(2) + " kcal/mol" : "–"}</td>
      <td class="reason">${esc(note || "")}</td>
      <td>${S.shared ? "" : ["pending", "running"].includes(m.status) ? `<button class="btn small" data-act="cancel">Cancel</button>` : ["blocked", "cancelled"].includes(m.status) && r && !(r.error && String(r.error.code).startsWith("input_")) ? `<button class="btn small" data-act="resume">Resume</button>` : ""}</td></tr>`;
  }).join("");
  $$("#mol-table tr.mrow").forEach(tr => tr.onclick = async e => {
    const act = e.target.dataset.act;
    if (act) { e.stopPropagation(); try { await api(`/api/runs/${tr.dataset.r}/${act}`, { method: "POST" }); startPolling(); } catch (ex) { toast(ex.message); } return; }
    if (tr.dataset.r) openMolecule(tr.dataset.m, tr.dataset.r);
  });
}

/* ------------------------------------------------------------------ actions */
function selectForm(i) {
  S.sel = i; S.picks = []; stopVib(); S.vibMode = null;
  drawViewer(true); renderRanking(); renderProps(); tourEvent("select");
}
function toggleOverlay(i) {
  S.overlay.has(i) ? S.overlay.delete(i) : S.overlay.add(i);
  if (S.overlay.size && !S.overlayOn) { S.overlayOn = true; $("#t-over").classList.add("on"); }
  drawViewer(true); renderRanking(); tourEvent("overlay");
}
async function openMolecule(mid, rid) {
  S.molId = mid; S.sel = 0; S.overlay = new Set(); S.overlayOn = false; S.aligned = null; S.picks = []; S.propTab = "details";
  $("#t-over").classList.remove("on");
  try {
    S.run = await A.run(rid);
    if (S.run.result) { const al = await (S.shared ? api(`${sharedBase()}/runs/${rid}/aligned`) : api(`/api/runs/${rid}/aligned`)); S.aligned = al.conformers; }
  } catch (ex) { toast(ex.message); return; }
  renderAll(); drawViewer(false);
}
function renderAll() { renderAnswer(); renderRanking(); renderProps(); renderTable(); renderStatus(); }
function renderStatus() {
  const b = S.batch; const st = $("#status");
  if (!b) { st.hidden = true; return; }
  const act = b.counts.pending + b.counts.running;
  st.hidden = !act; st.textContent = act ? `${b.counts.running} running · ${b.counts.pending} waiting · ${b.counts.done} done` : "";
}
async function loadBatch(bid, openFirst) {
  S.batch = await A.batch(bid);
  if (S.shared) S.exercise = S.batch.exercise_prompt || "Pick the two most different forms, superpose them (⊕ then Superpose) and explain the energy gap between them.";
  const cur = S.batch.molecules.find(m => m.molecule_id === S.molId);
  if (openFirst || !cur) {
    const first = S.batch.molecules.find(m => m.status === "done") || S.batch.molecules[0];
    if (first && first.run && first.status === "done") await openMolecule(first.molecule_id, first.run.id);
    else if (first) { S.molId = first.molecule_id; S.run = first.run ? { ...first.run, molecule: { name: first.name, info: first.info } } : null; }
  } else if (cur && cur.run && (!S.run || S.run.id !== cur.run.id || (S.run.status !== cur.run.status))) {
    if (cur.status === "done") await openMolecule(cur.molecule_id, cur.run.id);
    else S.run = { ...cur.run, molecule: { name: cur.name, info: cur.info } };
  } else if (cur && S.run && S.run.status !== "done") S.run = { ...cur.run, molecule: { name: cur.name, info: cur.info } };
  renderAll();
  return S.batch;
}
function startPolling() {
  clearInterval(S.poll);
  S.poll = setInterval(async () => {
    if (!S.batch) return;
    try {
      const wasDone = S.run && S.run.status === "done";
      const b = await loadBatch(S.batch.id, false);
      if (!b.molecules.some(m => ["pending", "running"].includes(m.status))) { clearInterval(S.poll); renderProject(); tourEvent("done"); }
    } catch (ex) { }
  }, 700);
}
async function ask(extra = {}) {
  const question = $("#question").value.trim();
  let text = extra.text, example = extra.example, hint = null;
  if (!text && !example && S.staged) { text = S.staged.text; hint = S.staged.hint; }
  if (!text && !example) { toast("Import a structure first, or try an example."); openImport(); return; }
  S.scopeMsg = null; S.exercise = null;
  $("#btn-ask").disabled = true;
  try {
    const body = { text: text || "", format: hint, question: question || undefined, options: S.options, protocol_id: S.protocolId || undefined, example };
    const r = await api("/api/submissions", { method: "POST", json: body });
    if (!r.supported) { S.scopeMsg = r.message; S.batch = null; S.run = null; renderAll(); drawViewer(); return; }
    S.batch = r.batch; S.run = null; S.molId = null; S.overlay = new Set(); S.filter = "all";
    S.staged = null; renderStaged();
    if (S.tourStep < 0 && !$("#tour").hidden) { $("#tour").hidden = true; LS.set("atomic.tour", "1"); }
    try { history.replaceState(null, "", "/"); } catch (e) { }
    renderAll(); drawViewer();
    await loadBatch(S.batch.id, true); startPolling(); renderProject(); tourEvent("submitted");
  } catch (ex) { toast(ex.message); } finally { $("#btn-ask").disabled = false; }
}
function renderStaged() {
  const el = $("#staged");
  if (!S.staged) { el.hidden = true; return; }
  el.hidden = false; el.textContent = `${S.staged.count} structure${S.staged.count > 1 ? "s" : ""} ready ✕`;
  el.onclick = () => { S.staged = null; renderStaged(); };
}

/* ------------------------------------------------------------------ import modal */
let vTimer = null;
function openImport(prefill) {
  const m = $("#modal"), c = $("#modal-card"); m.hidden = false;
  c.innerHTML = `<h3>Import structure</h3>
    <p class="note">SMILES (one per line, optional name after a space), SDF, MOL or XYZ. One molecule or a batch. Originals are kept as imported; files are parsed as data and never executed.</p>
    <textarea id="imp-text" spellcheck="false" placeholder="OCCCO propane-1,3-diol&#10;CCCCC n-pentane"></textarea>
    <div class="row" style="margin:8px 0;align-items:center"><input type="file" id="imp-file" multiple accept=".smi,.smiles,.sdf,.mol,.xyz,.txt">
      <select id="imp-proto" title="Replay an existing protocol"><option value="">Protocol: automatic</option></select></div>
    <label class="note"><input type="checkbox" id="imp-vib"> Also compute vibrations of the most stable form (adds time)</label>
    <div id="imp-report"></div>
    <div class="row" style="justify-content:flex-end;margin-top:12px"><button class="btn" id="imp-cancel">Cancel</button><button class="btn primary" id="imp-ok">Use this structure</button></div>`;
  const ta = $("#imp-text"); if (prefill) ta.value = prefill;
  api("/api/protocols").then(ps => ps.forEach(p => $("#imp-proto").insertAdjacentHTML("beforeend", `<option value="${p.id}">Replay ${esc(p.name)} v${p.version} (${esc(p.config.method)}, ${p.config.max_conformers} conformers)</option>`))).catch(() => { });
  const validate = () => {
    clearTimeout(vTimer); vTimer = setTimeout(async () => {
      const t = ta.value.trim(); if (!t) { $("#imp-report").innerHTML = ""; return; }
      try {
        const r = await api("/api/validate", { method: "POST", json: { text: t } });
        $("#imp-report").innerHTML = r.entries.map(e => `<div class="entry"><b>${esc(e.name)}</b><span class="tag">${esc(e.format)}</span><span class="tag">bonds ${esc(e.bond_source)}</span><span class="tag">charge ${e.charge >= 0 ? "+" : ""}${e.charge}</span><span class="tag">mult ${e.multiplicity}</span><span class="tag">${e.n_atoms} atoms</span>
          <span class="tag" style="background:${e.status === "ok" ? "#dff5ea" : "#fde8ec"}">${e.status === "ok" ? "valid" : esc(e.status)}</span>
          ${e.issues.map(i => `<div class="issue ${i.level}">${esc(i.message)}</div>`).join("")}</div>`).join("") + (r.over_limit ? `<div class="issue error">Too many structures for one batch.</div>` : "");
      } catch (ex) { $("#imp-report").innerHTML = `<div class="issue error">${esc(ex.message)}</div>`; }
    }, 350);
  };
  ta.oninput = validate; if (prefill) validate();
  $("#imp-file").onchange = async e => { ta.value = await readFiles([...e.target.files]); validate(); };
  $("#imp-cancel").onclick = () => m.hidden = true;
  $("#imp-ok").onclick = () => {
    const t = ta.value.trim(); if (!t) { toast("Paste a structure or choose a file."); return; }
    S.options = { vibrations: $("#imp-vib").checked }; S.protocolId = $("#imp-proto").value || null;
    const n = (t.match(/\$\$\$\$/g) || []).length || (/^\d+\s*$/m.test(t.split("\n")[0]) ? (t.match(/^\d+\s*$/gm) || [1]).length : t.split("\n").filter(l => l.trim() && !l.startsWith("#")).length) || 1;
    S.staged = { text: t, hint: null, count: n }; renderStaged(); m.hidden = true; $("#question").focus(); tourEvent("imported");
  };
  m.onclick = e => { if (e.target === m) m.hidden = true; };
}
async function readFiles(files) {
  const parts = [];
  for (const f of files) {
    if (f.size > 1_000_000) { toast(`${f.name} is larger than 1 MB.`); continue; }
    let t = await f.text();
    if (/\.sdf$/i.test(f.name) && !t.includes("$$$$")) t += "\n$$$$\n";
    parts.push(t.replace(/\s+$/, ""));
  }
  return parts.join("\n");
}

/* ------------------------------------------------------------------ Method & files drawer */
async function engines() {
  if (!S.engines) { try { S.engines = await api("/api/engines"); } catch (e) { S.engines = { xtb: { solvents: [] }, search: { crest: { available: false } }, dft: { pyscf: { available: false }, orca: { available: false }, gaussian: { available: false }, functionals: [], basis_sets: [], dispersion: [] } }; } }
  return S.engines;
}
async function openDrawer(tab) {
  if (!S.run) { toast("Open a finished result first."); return; }
  S.drawerTab = tab || S.drawerTab || "method"; $("#drawer").hidden = false;
  $$("#drawer-tabs button").forEach(b => b.classList.toggle("on", b.dataset.t === S.drawerTab));
  const el = $("#drawer-body"), r = S.run;
  if (S.drawerTab === "method") {
    const res = r.result, p = r.protocol;
    const u = res ? res.units : {};
    el.innerHTML = `<h4>${esc(p.name)} v${p.version}</h4><table class="mini">${Object.entries(p.config).map(([k, v]) => `<tr><td>${esc(k)}</td><td><code>${esc(JSON.stringify(v))}</code></td></tr>`).join("")}</table>
      <h4>Units</h4><table class="mini">${Object.entries(u).map(([k, v]) => `<tr><td>${esc(k)}</td><td>${esc(v)}</td></tr>`).join("")}</table>
      <h4>Engine versions</h4><table class="mini">${res ? Object.entries(res.versions).map(([k, v]) => `<tr><td>${esc(k)}</td><td>${esc(v)}</td></tr>`).join("") : ""}</table>
      <h4>Attempts</h4><table class="mini">${r.attempts_log.map(a => `<tr><td>#${a.n}</td><td>${esc(a.outcome)}</td><td>${a.wall_s ? a.wall_s.toFixed(1) + " s" : ""}</td><td>${esc(JSON.stringify(a.params || {}))}</td><td>${a.error ? esc(a.error.code) : ""}</td></tr>`).join("")}</table>
      ${res ? `<h4>Counts</h4><table class="mini">${Object.entries(res.counts).map(([k, v]) => `<tr><td>${esc(k)}</td><td>${v}</td></tr>`).join("")}</table>
      <p class="note">${res.notes.map(esc).join("<br>")}</p>` : ""}`;
  } else if (S.drawerTab === "files") {
    const files = S.shared ? [] : await api(`/api/runs/${r.id}/files`);
    el.innerHTML = `<p class="note">Raw inputs and outputs of this exact run.</p><table class="mini">${files.map(f => `<tr><td><a href="#" data-f="${esc(f.name)}">${esc(f.name)}</a></td><td>${f.role}</td><td>${f.bytes} B</td><td><a href="${A.dl(`/api/runs/${r.id}/files/${encodeURIComponent(f.name)}`)}" download>download</a></td></tr>`).join("")}</table><pre class="code" id="file-view" hidden></pre>
      <p><a href="${A.dl(`/api/runs/${r.id}/bundle.zip`)}">Download reproducible bundle (.zip)</a></p>`;
    $$("#drawer-body a[data-f]").forEach(a => a.onclick = async e => {
      e.preventDefault(); const t = await api(`/api/runs/${r.id}/files/${encodeURIComponent(a.dataset.f)}`);
      const pv = $("#file-view"); pv.hidden = false; pv.textContent = typeof t === "string" ? t.slice(0, 60000) : JSON.stringify(t, null, 1).slice(0, 60000);
    });
  } else if (S.drawerTab === "edit") {
    const c = r.protocol.config; const eng = await engines();
    el.innerHTML = `<p class="note">Changing the method or parameters creates a <b>new, separate result</b> linked to this one. The original result is never overwritten. Limits of the project apply.</p>
      <div class="form-grid">
        <label>Method<select id="e-method"><option ${c.method === "GFN2-xTB" ? "selected" : ""}>GFN2-xTB</option><option ${c.method === "GFN1-xTB" ? "selected" : ""}>GFN1-xTB</option></select></label>
        <label>Search engine<select id="e-engine"><option value="builtin" ${c.search_engine !== "crest" ? "selected" : ""}>Built-in (RDKit + xTB)</option><option value="crest" ${c.search_engine === "crest" ? "selected" : ""} ${eng.search.crest.available ? "" : "disabled"}>CREST (metadynamics)${eng.search.crest.available ? "" : " · not installed"}</option></select></label>
        <label>Solvent<select id="e-solv"><option value="">Gas phase</option>${(eng.xtb.solvents || []).map(v => `<option ${c.solvent === v ? "selected" : ""}>${v}</option>`).join("")}</select></label>
        <label>Max conformers<input id="e-nconf" type="number" min="1" max="50" value="${c.max_conformers}"></label>
        <label>Embedding seed<input id="e-seed" type="number" value="${c.embed_seed}"></label>
        <label>Opt. force threshold (eV/Å)<input id="e-fmax" type="number" step="0.001" value="${c.opt_fmax_eV_per_A}"></label>
        <label>Max optimizer steps<input id="e-steps" type="number" value="${c.opt_max_steps}"></label>
        <label>Duplicate RMSD (Å)<input id="e-rmsd" type="number" step="0.01" value="${c.dedupe_rmsd_A}"></label>
        <label>Duplicate ΔE (kcal/mol)<input id="e-de" type="number" step="0.01" value="${c.dedupe_energy_kcal_mol}"></label>
        <label>Vibrations of best form<select id="e-vib"><option value="false" ${!c.vibrations ? "selected" : ""}>off</option><option value="true" ${c.vibrations ? "selected" : ""}>on</option></select></label></div>
      <div class="row" style="margin-top:12px"><button class="btn primary" id="e-one">Replay on this molecule</button><button class="btn" id="e-all">Replay on the whole batch</button></div>`;
    const ov = () => ({ search_engine: $("#e-engine").value, solvent: $("#e-solv").value || null, method: $("#e-method").value, max_conformers: +$("#e-nconf").value, embed_seed: +$("#e-seed").value, opt_fmax_eV_per_A: +$("#e-fmax").value, opt_max_steps: +$("#e-steps").value, dedupe_rmsd_A: +$("#e-rmsd").value, dedupe_energy_kcal_mol: +$("#e-de").value, vibrations: $("#e-vib").value === "true" });
    $("#e-one").onclick = async () => { try { await api(`/api/molecules/${S.molId}/runs`, { method: "POST", json: { overrides: ov() } }); toast("New result queued."); await afterNewRun(); } catch (ex) { toast(ex.message); } };
    $("#e-all").onclick = async () => { try { await api(`/api/batches/${S.batch.id}/replay`, { method: "POST", json: { overrides: ov() } }); toast("New results queued for the batch."); await afterNewRun(); } catch (ex) { toast(ex.message); } };
  } else if (S.drawerTab === "versions") {
    const m = await api(`/api/molecules/${S.molId}`);
    el.innerHTML = `<p class="note">Every result for this molecule, newest last. Pick two finished results to compare them.</p>
      <table class="mini"><tr><th></th><th>Protocol</th><th>Status</th><th>Created</th><th>Linked to</th><th></th></tr>${m.runs.map(x => `<tr><td><input type="checkbox" data-c="${x.id}" ${x.status === "done" ? "" : "disabled"}></td><td>${esc(x.protocol)}</td><td>${esc(x.status)}</td><td>${new Date(x.created * 1000).toLocaleTimeString()}</td><td>${esc(x.parent_run_id || "")}</td><td>${x.status === "done" ? `<button class="btn small" data-open="${x.id}">Open</button>` : ""}</td></tr>`).join("")}</table>
      <button class="btn" id="cmp">Compare selected</button><div id="cmp-out"></div>`;
    $$("#drawer-body [data-open]").forEach(b => b.onclick = async () => { $("#drawer").hidden = true; await openMolecule(S.molId, b.dataset.open); });
    $("#cmp").onclick = async () => {
      const ids = $$("#drawer-body [data-c]:checked").map(x => x.dataset.c); if (ids.length !== 2) { toast("Select exactly two results."); return; }
      try {
        const d = await api(`/api/compare?a=${ids[0]}&b=${ids[1]}`);
        $("#cmp-out").innerHTML = `<h4>Protocol differences</h4><table class="mini">${Object.entries(d.protocol_diff).map(([k, v]) => `<tr><td>${esc(k)}</td><td>${esc(JSON.stringify(v.a))}</td><td>${esc(JSON.stringify(v.b))}</td></tr>`).join("") || "<tr><td>identical</td></tr>"}</table>
          <h4>Forms matched by geometry (heavy-atom RMSD ≤ 0.3 Å)</h4><table class="mini"><tr><th>A #</th><th>A ΔE</th><th>B #</th><th>B ΔE</th><th>RMSD</th></tr>${d.matched_forms.map(x => `<tr><td>${x.a_rank}</td><td>${x.a_rel_kcal_mol.toFixed(2)}</td><td>${x.b_rank ?? "–"}</td><td>${x.b_rel_kcal_mol != null ? x.b_rel_kcal_mol.toFixed(2) : "–"}</td><td>${x.heavy_atom_rmsd_A != null ? x.heavy_atom_rmsd_A.toFixed(2) : ""}</td></tr>`).join("")}</table><p class="note">${esc(d.note)} ΔE in kcal/mol.</p>`;
      } catch (ex) { toast(ex.message); }
    };
  }
}
async function afterNewRun() {
  $("#drawer").hidden = true; await loadBatch(S.batch.id, false); const m = await api(`/api/molecules/${S.molId}`);
  const last = m.runs[m.runs.length - 1]; S.run = { ...last, molecule: { name: m.name, info: m.info } }; renderAll(); startPolling();
}

/* ------------------------------------------------------------------ export / share / history */
function exportMenu() {
  const m = $("#export-menu"); const r = S.run, b = S.batch; if (!b) return;
  const items = [];
  if (!S.shared) {
    items.push([`Batch CSV`, A.dl(`/api/batches/${b.id}/export.csv`)], [`Batch JSON`, A.dl(`/api/batches/${b.id}/export.json`)], [`Batch reproducible folder (.zip)`, A.dl(`/api/batches/${b.id}/bundle.zip`)]);
    if (r && r.result) items.push([`Selected form (XYZ)`, A.dl(`/api/runs/${r.id}/geometry?conf=${S.sel}&fmt=xyz`)], [`Selected form (SDF)`, A.dl(`/api/runs/${r.id}/geometry?conf=${S.sel}&fmt=sdf`)], [`This molecule, reproducible (.zip)`, A.dl(`/api/runs/${r.id}/bundle.zip`)]);
  }
  m.innerHTML = items.map(([t, u]) => `<a href="${u}" download><button>${t}</button></a>`).join("") || "<small style='padding:8px;display:block'>Exports are available to the project owner.</small>";
  m.hidden = !m.hidden;
}
async function share() {
  if (!S.batch) return;
  const prompt = window.prompt("Optional exercise instruction for students (leave empty for the default):", "Pick the two most different forms, superpose them, and explain the energy gap.");
  if (prompt === null) return;
  const r = await api(`/api/batches/${S.batch.id}/share`, { method: "POST", json: { prompt } });
  const url = location.origin + r.path;
  try { await navigator.clipboard.writeText(url); } catch (e) { }
  toast(`Read-only exercise link copied: ${url}`, 9000);
}
async function openHistory() {
  const bs = await api("/api/batches"); const m = $("#modal"), c = $("#modal-card"); m.hidden = false;
  c.innerHTML = `<h3>Batches in this private project</h3>${bs.length ? bs.map(b => `<div class="entry"><a href="#" data-b="${b.id}"><b>${esc(b.names.join(", "))}${b.n_molecules > 3 ? "…" : ""}</b></a> <span class="tag">${b.n_molecules} molecule${b.n_molecules > 1 ? "s" : ""}</span> ${b.is_example ? '<span class="tag">example</span>' : ""}<div class="sub">${new Date(b.created * 1000).toLocaleString()} · done ${b.counts.done}, blocked ${b.counts.blocked}</div></div>`).join("") : "<p class='note'>Nothing yet.</p>"}
    <div class="row" style="justify-content:flex-end"><button class="btn" id="h-close">Close</button></div>
    <p class="note">Your project key is stored in this browser only. Keep it to reopen the project elsewhere: <code>${esc(S.key)}</code></p>`;
  $("#h-close").onclick = () => m.hidden = true; m.onclick = e => { if (e.target === m) m.hidden = true; };
  $$("#modal-card a[data-b]").forEach(a => a.onclick = async e => { e.preventDefault(); m.hidden = true; S.run = null; S.molId = null; await loadBatch(a.dataset.b, true); drawViewer(); });
}

/* ------------------------------------------------------------------ tutorial (same screens, real calculation) */
const STEPS = [
  { sel: "#btn-example", title: "1 · Load an example", text: "Click “Try an example”, then the flexible molecule. Atomic runs a real xTB search in a few seconds.", wait: "submitted" },
  { sel: "#ranking", title: "2 · Choose two forms", text: "Each row is a shape the molecule can take. Click form #1, then press ⊕ on another form to add it.", wait: "overlay" },
  { sel: "#t-over", title: "3 · Superpose them", text: "Press Superpose: the forms are aligned on the heavy atoms so you can see how they differ.", wait: "overlay2" },
  { sel: "#gap", title: "4 · Read the energy gap", text: () => `The gap between your two forms is shown here, with units. Lower energy means more stable among the forms found.`, wait: null },
];
function tourStart() { S.tourStep = 0; LS.set("atomic.tour", "1"); tourRender(); }
function tourRender() {
  const el = $("#tour"); $$(".spot").forEach(e => e.classList.remove("spot"));
  if (S.tourStep < 0) { el.hidden = true; return; }
  if (S.tourStep >= STEPS.length) {
    el.hidden = false; el.innerHTML = `<h4>You're set 🎉</h4><p>You can replay this tour from the “Tour” button at any time.</p><div class="row"><span></span><button class="btn primary" id="tour-x">Done</button></div>`;
    $("#tour-x").onclick = () => { S.tourStep = -1; tourRender(); }; return;
  }
  const s = STEPS[S.tourStep]; el.hidden = false;
  el.innerHTML = `<h4>${s.title}</h4><p>${typeof s.text === "function" ? s.text() : s.text}</p><div class="row"><span class="dots">${STEPS.map((_, i) => `<i class="${i === S.tourStep ? "on" : ""}"></i>`).join("")}</span><span><button class="btn" id="tour-skip">Skip tour</button> <button class="btn primary" id="tour-next">${S.tourStep === 0 && !S.batch ? "Run it for me" : "Next"}</button></span></div>`;
  const tgt = $(s.sel); if (tgt) tgt.classList.add("spot");
  $("#tour-skip").onclick = () => { S.tourStep = -1; tourRender(); };
  $("#tour-next").onclick = async () => {
    if (S.tourStep === 0 && !S.batch) { await ask({ example: "flexible" }); return; }
    if (S.tourStep === 1 && S.run && S.run.result && !S.overlay.size) { selectForm(0); toggleOverlay(Math.min(2, confs().length - 1)); }
    if (S.tourStep === 2 && !S.overlayOn) { S.overlayOn = true; $("#t-over").classList.add("on"); drawViewer(true); }
    S.tourStep++; tourRender();
  };
}
function tourEvent(ev) {
  if (S.tourStep < 0 || S.tourStep >= STEPS.length) return;
  const w = STEPS[S.tourStep].wait;
  if (ev === "done" && S.tourStep === 0 && S.batch) { S.tourStep = 1; tourRender(); return; }
  if (w === "overlay2" && ev === "overlay") return;
  if (w === ev && ev === "overlay") { S.tourStep = 2; tourRender(); }
}

/* ------------------------------------------------------------------ wiring */
async function init() {
  const m = location.pathname.match(/^\/s\/(.+)$/);
  initViewer();
  if (m) {
    S.shared = m[1]; document.body.classList.add("shared");
    $("#actions").hidden = true; $("#ask").hidden = true; $("#btn-tour").hidden = true; $("#btn-history").hidden = true;
    ["#btn-share", "#btn-method", "#btn-export"].forEach(s => $(s).hidden = true);
    try { await loadBatch(null, true); } catch (ex) { $("#answer").innerHTML = `<div class="scope">${esc(ex.message)}</div>`; }
    drawViewer(); renderProject(); return;
  }
  if (!S.key) await newProject();
  renderProject(); renderAll();
  const ex = await api("/api/examples");
  $("#example-menu").innerHTML = Object.entries(ex).map(([k, v]) => `<button data-ex="${k}">${esc(v.label)}<small>Example input · computed live with xTB</small></button>`).join("");
  $$("[data-ex]").forEach(b => b.onclick = () => { $("#example-menu").hidden = true; $("#question").value = ""; ask({ example: b.dataset.ex }); });
  $("#btn-example").onclick = e => { e.stopPropagation(); $("#example-menu").hidden = !$("#example-menu").hidden; tourEvent("menu"); };
  document.addEventListener("click", e => { if (!e.target.closest(".menu-wrap")) { $("#example-menu").hidden = true; $("#export-menu").hidden = true; } });
  $("#btn-import").onclick = () => openImport();
  $("#ask").onsubmit = e => { e.preventDefault(); ask(); };
  $("#btn-history").onclick = openHistory; $("#btn-tour").onclick = tourStart;
  $("#btn-method").onclick = () => openDrawer("method"); $("#drawer-close").onclick = () => $("#drawer").hidden = true;
  $$("#drawer-tabs button").forEach(b => b.onclick = () => openDrawer(b.dataset.t));
  $("#btn-export").onclick = e => { e.stopPropagation(); exportMenu(); }; $("#btn-share").onclick = share;
  $$(".units button").forEach(b => b.onclick = () => { S.unit = b.dataset.u; $$(".units button").forEach(x => x.classList.toggle("on", x === b)); renderRanking(); renderProps(); });
  $$("#prop-tabs button").forEach(b => b.onclick = () => { if (b.disabled) return; S.propTab = b.dataset.t; stopVib(); if (S.vibMode != null) { S.vibMode = null; drawViewer(true); } renderProps(); });
  $("#t-h").onclick = e => { S.showH = !S.showH; e.target.classList.toggle("on", S.showH); drawViewer(true); };
  $("#t-style").onclick = () => { S.ballStick = !S.ballStick; drawViewer(true); };
  $("#t-measure").onclick = e => { S.measure = !S.measure; S.picks = []; e.target.classList.toggle("on", S.measure); redrawMeasure(); };
  $("#t-over").onclick = e => { S.overlayOn = !S.overlayOn; e.target.classList.toggle("on", S.overlayOn); if (S.overlayOn && !S.overlay.size && confs().length > 1) S.overlay.add(S.sel === 0 ? 1 : 0); drawViewer(true); renderRanking(); tourEvent("overlay2"); if (S.tourStep === 2 && S.overlayOn) { S.tourStep = 3; tourRender(); } };
  $("#t-2d").onclick = e => { const x = $("#inset2d"); x.hidden = !x.hidden; e.target.classList.toggle("on", !x.hidden); };
  $("#t-reset").onclick = () => { fit(); V.render(); };
  $("#tsearch").oninput = e => { S.search = e.target.value; renderTable(); };
  $("#bulk-cancel").onclick = async () => { await api(`/api/batches/${S.batch.id}/cancel`, { method: "POST" }); startPolling(); };
  $("#bulk-resume").onclick = async () => { const r = await api(`/api/batches/${S.batch.id}/resume`, { method: "POST" }); if (r.skipped.length) toast(`${r.skipped.length} could not be resumed (invalid inputs or limits).`); startPolling(); };
  // drag & drop import
  let dc = 0; const veil = $("#dropveil");
  window.addEventListener("dragenter", e => { e.preventDefault(); dc++; veil.hidden = false; });
  window.addEventListener("dragleave", () => { if (--dc <= 0) { dc = 0; veil.hidden = true; } });
  window.addEventListener("dragover", e => e.preventDefault());
  window.addEventListener("drop", async e => { e.preventDefault(); dc = 0; veil.hidden = true; const t = await readFiles([...e.dataTransfer.files]); if (t) openImport(t); });
  if (!S.tourDone) { setTimeout(() => { if (!S.batch && S.tourStep < 0) { S.tourStep = -1; $("#tour").hidden = false; $("#tour").innerHTML = `<h4>New here?</h4><p>A 90-second tour: run a real example, pick two forms, superpose them and read the energy gap.</p><div class="row"><button class="btn" id="tour-no">Not now</button><button class="btn primary" id="tour-go">Start the tour</button></div>`; $("#tour-no").onclick = () => { LS.set("atomic.tour", "1"); $("#tour").hidden = true; }; $("#tour-go").onclick = tourStart; } }, 800); }
  $$("#empty [data-ex]").forEach(b => b.onclick = () => ask({ example: b.dataset.ex }));
  // restore latest batch
  try { const bs = await api("/api/batches"); if (bs.length) { await loadBatch(bs[0].id, true); drawViewer(); if (bs[0].counts.pending + bs[0].counts.running) startPolling(); } } catch (e) { }
}
window.addEventListener("DOMContentLoaded", init);
window.__atomic = S; // exposed for automated browser checks
