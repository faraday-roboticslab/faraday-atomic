/* Release 3 UI: Engines status panel + "Analyses" tab (Gibbs, torsion scan, charges, IP and reactive sites, input export).
   All numbers are returned by the server (tblite / PySCF); this file only draws them. Bilingual EN/FR. */
(function () {
  const T = (en, fr) => (S.lang === "fr" ? fr : en);
  const DEMO = !!window.ATOMIC_DEMO;
  const FR = {
    "PBE0/def2-SVP delta-SCF, vertical (gas phase, no solvent)": "PBE0/def2-SVP ΔSCF, vertical (phase gazeuse, sans solvant)",
    "Rotational symmetry numbers are not applied: this shifts all forms alike unless their symmetry differs.": "Les nombres de symétrie de rotation ne sont pas appliqués : cela décale toutes les formes pareillement, sauf si leur symétrie diffère.",
    "The barrier is the highest scan point above the lowest one, not a transition-state search.": "La barrière est le point le plus haut du scan au-dessus du plus bas, pas une recherche d'état de transition.",
    "GFN-xTB atomic charges are Mulliken-type and method dependent, not observables.": "Les charges GFN-xTB sont de type Mulliken et dépendent de la méthode : ce ne sont pas des observables.",
    "Atomic charges are GFN-xTB (Mulliken-type, self-consistent). They depend on the method and are not observables.": "Charges atomiques GFN-xTB (type Mulliken, auto-cohérentes). Elles dépendent de la méthode et ne sont pas des observables.",
    "Fukui functions come from GFN2-xTB charges of the neutral, cation and anion at the neutral geometry: they rank sites, they are qualitative.": "Les fonctions de Fukui viennent des charges GFN2-xTB du neutre, du cation et de l'anion à la géométrie du neutre : elles classent les sites, elles sont qualitatives.",
  };
  const tr = x => (S.lang === "fr" && FR[x]) || x;
  const f1 = (x, d = 2) => (x == null ? "–" : Number(x).toFixed(d));
  const A_ = { sub: "gibbs", busy: false };

  /* ============================================================ engines panel */
  async function recheck() { S.engines = null; const e = await engines(); paintPill(e); return e; }
  function paintPill(e) {
    const b = document.getElementById("btn-engines"); if (!b) return;
    const ok = e && e.search && e.search.crest.available;
    const busy = e && e.install && Object.values(e.install.jobs || {}).some(j => j.state === "running");
    b.innerHTML = `⚙️ ${T("Engines", "Moteurs")} <span class="dot ${busy ? "busy" : ok ? "ok" : "no"}" title="CREST ${ok ? T("connected", "connecté") : T("not connected", "non connecté")}"></span>`;
  }
  async function openEngines() {
    const e = await recheck(), cr = e.search.crest, d = e.dft;
    const canIns = !!(e.install && e.install.allowed) || DEMO, jobs = (e.install && e.install.jobs) || {};
    const insBtn = k => canIns ? `<span class="ins-wrap" id="ins-${k}">${jobs[k] && jobs[k].state === "running" ? `<span class="ibar"><i></i></span>` : `<button class="btn small primary ins" data-ins="${k}">⬇ ${T("Install", "Installer")}</button>`}</span>` : "";
    const row = (ok, name, sub, extra = "") => `<div class="eng ${ok ? "ok" : "no"}"><span>${ok ? "✅" : "❌"}</span><b>${name}</b><span class="sub">${sub}</span>${extra}</div>`;
    const m = document.getElementById("modal"), c = document.getElementById("modal-card"); m.hidden = false; c.dataset.kind = "engines"; c.style.width = "";
    c.innerHTML = `<div class="l-head"><h3>${T("Engines and connections", "Moteurs et connexions")}</h3><button class="btn ghost" id="en-close">${T("Close", "Fermer")}</button></div>
      <p class="note">${T("What this server can really run right now. Nothing is shown as available unless it was detected.", "Ce que ce serveur peut réellement lancer maintenant. Rien n'est affiché comme disponible sans avoir été détecté.")}</p>
      <div class="engs">
        ${row(true, "xTB (tblite)", e.xtb.version ? "v" + e.xtb.version : T("built in", "intégré"))}
        ${row(true, T("Built-in search", "Recherche intégrée"), "RDKit + xTB")}
        ${row(cr.available, "CREST", cr.available ? (cr.version || "") + (cr.path ? " · " + cr.path : "") : T("not connected", "non connecté"), cr.available ? "" : insBtn("crest"))}
        ${row(d.pyscf.available, "PySCF (DFT)", d.pyscf.available ? "v" + d.pyscf.version : T("not installed", "non installé"), d.pyscf.available ? "" : insBtn("pyscf"))}
        ${row(!!(d.opt && d.opt.ok), T("DFT geometry optimisation", "Optimisation de géométrie DFT"), d.opt && d.opt.ok ? "geomeTRIC v" + d.opt.geometric : T("needs geomeTRIC", "nécessite geomeTRIC"), d.opt && d.opt.ok ? "" : insBtn("pyscf"))}
        ${row(!!(e.advanced && e.advanced.ml.ok), "ANI-2x (ML)", e.advanced && e.advanced.ml.ok ? "TorchANI v" + e.advanced.ml.torchani : T("not installed (PyTorch + weights)", "non installé (PyTorch + poids)"), e.advanced && e.advanced.ml.ok ? "" : insBtn("ml"))}
        ${row(!!(e.advanced && e.advanced.dock.ok), "AutoDock Vina", e.advanced && e.advanced.dock.ok ? "v" + e.advanced.dock.vina + " · Meeko v" + e.advanced.dock.meeko : T("not installed", "non installé"), e.advanced && e.advanced.dock.ok ? "" : insBtn("dock"))}
        ${row(!!(e.advanced && e.advanced.pka.ok), "pKa", T("xTB + calibration (built in)", "xTB + calibrage (intégré)"))}
        ${row(!!(e.advanced && e.advanced.fep.ok), T("Free energy (OpenMM, FEP)", "Énergie libre (OpenMM, FEP)"), e.advanced && e.advanced.fep.ok ? "OpenMM " + esc(e.advanced.fep.openmm) + " · openmmtools " + esc(e.advanced.fep.openmmtools) : T("about 4 GB, one click", "environ 4 Go, en un clic"), e.advanced && e.advanced.fep.ok ? "" : insBtn("fep"))}
        ${row(!!(e.advanced && e.advanced.fold.ok), T("Protein folding (ESMFold)", "Repliement (ESMFold)"), e.advanced && e.advanced.fold.ok ? T("weights ready", "poids prêts") : T("needs 2.6 GB of weights from Hugging Face", "nécessite 2,6 Go de poids depuis Hugging Face"), e.advanced && e.advanced.fold.ok ? "" : insBtn("fold"))}
        ${row(!!(d.gpu && d.gpu.available), T("GPU acceleration", "Accélération GPU"), d.gpu && d.gpu.available ? esc(d.gpu.device) + " · gpu4pyscf " + esc(d.gpu.gpu4pyscf) : T("no GPU: ", "pas de GPU : ") + esc(tr((d.gpu || {}).reason || "")))}
        ${row(d.psi4.available, "Psi4", d.psi4.available ? T("connected, energies and geometry optimisation", "connecté, énergies et optimisation de géométrie") : T("open source, one click", "libre, en un clic"), d.psi4.available ? "" : insBtn("psi4"))}
        ${row(d.orca.available, "ORCA", d.orca.available ? T("connected, energies and geometry optimisation", "connecté, énergies et optimisation de géométrie") + (d.orca.path ? " · " + esc(d.orca.path) : "") : T("licensed software: install your own and set ORCA_PATH, Atomic then runs it", "logiciel sous licence : installez le vôtre et définissez ORCA_PATH, Atomic le lance ensuite"))}
        ${row(d.gaussian.available, "Gaussian", d.gaussian.available ? T("connected, energies and geometry optimisation", "connecté, énergies et optimisation de géométrie") + (d.gaussian.path ? " · " + esc(d.gaussian.path) : "") : T("commercial software Atomic never ships: install your own g16/g09 and set GAUSSIAN_PATH, Atomic then runs it", "logiciel commercial qu'Atomic ne fournit jamais : installez votre g16/g09 et définissez GAUSSIAN_PATH, Atomic le lance ensuite"))}
      </div>
      ${cr.available ? "" : `<div class="issue warning">${T("CREST is not connected. Atomic then uses its built-in search; asking for CREST gives a clear error, never a silent fallback.", "CREST n'est pas connecté. Atomic utilise alors sa recherche intégrée ; demander CREST donne une erreur claire, jamais un repli silencieux.")}</div>
      <p class="note">${T("Automatic install at launch", "Installation automatique au lancement")} : <b>${cr.auto_install ? T("on", "activée") : T("off", "désactivée")}</b>. ${T("./start.sh runs tools/install_crest.sh once (conda-forge, then the official release). Set ATOMIC_AUTO_CREST=0 to disable, or CREST_PATH to use your own binary.", "./start.sh lance tools/install_crest.sh une fois (conda-forge, puis la release officielle). ATOMIC_AUTO_CREST=0 pour désactiver, CREST_PATH pour utiliser votre binaire.")}</p>
      ${cr.install_log ? `<pre class="code" style="max-height:130px;overflow:auto">${esc(cr.install_log)}</pre>` : ""}`}
      ${DEMO ? `<p class="note">${T("Demo mode: this panel shows the real status of the server the demo was built on.", "Mode démo : ce panneau montre l'état réel du serveur sur lequel la démo a été construite.")}</p>` : ""}
      <div id="ins-log" class="sub" style="margin-top:8px"></div>
      <div class="row" style="justify-content:flex-end;margin-top:12px;gap:8px">${canIns && missing(e).length ? `<button class="btn primary" id="en-all">⬇ ${T("Install everything missing", "Tout installer")}</button>` : ""}<button class="btn" id="en-re">${T("Check again", "Re-vérifier")}</button></div>`;
    const close = () => { m.hidden = true; c.dataset.kind = ""; };
    document.getElementById("en-close").onclick = close; m.onclick = ev => { if (ev.target === m) close(); };
    document.getElementById("en-re").onclick = async () => { await openEngines(); toast(T("Engines checked.", "Moteurs re-vérifiés."), 1600); };
    c.querySelectorAll("[data-ins]").forEach(b => b.onclick = () => installOne(b.dataset.ins));
    const all = document.getElementById("en-all"); if (all) all.onclick = async () => { for (const k of missing(e)) await installOne(k, true); await openEngines(); };
    Object.keys(jobs).filter(k => jobs[k].state === "running").forEach(k => installOne(k, false, true));
  }
  const NAMES = { crest: "CREST", pyscf: "PySCF + geomeTRIC", psi4: "Psi4", ml: "ANI-2x", dock: "AutoDock Vina",
                  fep: "OpenMM + OpenFF", fold: "ESMFold" };
  const isOk = (e, k) => k === "crest" ? e.search.crest.available : k === "psi4" ? e.dft.psi4.available
    : k === "pyscf" ? !!(e.dft.pyscf.available && e.dft.opt && e.dft.opt.ok)
    : !!(e.advanced && e.advanced[k] && e.advanced[k].ok);
  // "fep" and "fold" are big downloads, so they are never part of "install everything"
  const missing = e => ["pyscf", "crest", "psi4", "dock", "ml"].filter(k => !isOk(e, k));
  const installable = e => missing(e).concat(["fep", "fold"].filter(k => !isOk(e, k)));
  async function installOne(k, quiet, resume) {
    const slot = document.getElementById("ins-" + k), log = document.getElementById("ins-log"), name = NAMES[k];
    if (slot) slot.innerHTML = `<span class="ibar"><i></i></span>`;
    paintPill({ ...(S.engines || {}), install: { jobs: { [k]: { state: "running" } } }, search: (S.engines || { search: { crest: {} } }).search });
    try {
      if (!resume) await api("/api/engines/install", { method: "POST", json: { engine: k } });
      for (let i = 0; i < 900; i++) {
        await new Promise(r => setTimeout(r, 1500));
        const st = await api("/api/engines/install"), j = st.jobs[k];
        if (log) log.textContent = `${name} · ${(j.log || "").split("\n").filter(Boolean).slice(-1)[0] || T("working…", "en cours…")}`;
        if (j.state !== "running") break;
      }
      const e = await recheck(), ok = isOk(e, k);
      toast(ok ? `${name} ${T("installed and connected", "installé et connecté")} ✅` : `${name} ${T("could not be installed here, see the log", "n'a pas pu être installé ici, voir le journal")} ❌`, 5000);
      if (!quiet) await openEngines();
      if (!ok && log) { const st = await api("/api/engines/install"); log.innerHTML = `<pre class="code" style="max-height:120px;overflow:auto">${esc(st.jobs[k].log || "")}</pre>`; }
    } catch (ex) {
      if (slot) slot.innerHTML = `<button class="btn small primary ins" data-ins="${k}">⬇ ${T("Install", "Installer")}</button>`;
      toast(ex.message, 7000); paintPill(S.engines || null);
      const b = document.querySelector(`[data-ins="${k}"]`); if (b) b.onclick = () => installOne(k);
    }
  }

  /* ============================================================ analyses tab */
  const SUBS = () => [["gibbs", T("Free energy", "Énergie libre")], ["scan", T("Torsion scan", "Scan de torsion")], ["charges", T("Charges", "Charges")], ["react", T("IP and sites", "IP et sites")], ["dftopt", T("DFT optimisation", "Optim. DFT")], ["ml", T("ML potential", "Potentiel ML")], ["pka", "pKa"],
    ["taut", T("Tautomers", "Tautomères")], ["bde", T("Bond strength", "Force de liaison")], ["redox", T("Redox", "Redox")],
    ["adme", "ADME-Tox"], ["dock", "Docking"], ["screen", T("Screening", "Criblage")],
    ["freeE", T("Free energy", "Énergie libre")], ["fold", T("Protein folding", "Repliement")], ["export", T("Export inputs", "Exporter les inputs")]];
  window.renderAnalyses = function (el, r, c) {
    const rid = r.id;
    el.innerHTML = `<div class="sk-grp ana-sub">${SUBS().map(([k, n]) => `<button data-s="${k}" class="${A_.sub === k ? "on" : ""}">${n}</button>`).join("")}</div><div id="ana-body" style="margin-top:10px"></div>`;
    el.querySelectorAll("[data-s]").forEach(b => b.onclick = () => { A_.sub = b.dataset.s; window.renderAnalyses(el, r, c); });
    const body = el.querySelector("#ana-body");
    const run = async (path, opt, draw) => {
      body.innerHTML = `<p class="note">⏳ ${T("Calculating on the server…", "Calcul en cours sur le serveur…")}</p>`;
      try { draw(await api(path, opt)); } catch (e) { body.innerHTML = `<div class="issue error">${esc(e.message)}</div>`; }
    };
    ({ gibbs, scan, charges, react, dftopt, ml, pka, taut, bde, redox, adme, dock, screen, freeE, fold,
       export: exp })[A_.sub](body, rid, c);
  };

  function gibbs(body, rid) {
    run_(body, `/api/runs/${rid}/analysis/thermo?top_n=8`, { method: "POST" }, d => {
      const ok = d.forms.filter(x => x.n_imaginary === 0).sort((a, b) => a.g_rank - b.g_rank);
      const best = d.forms.find(x => x.id === d.best_g_id), eBest = d.forms[0];
      body.innerHTML = `<p class="note">${T("Free energy G at 298.15 K from xTB frequencies (quasi-RRHO). It adds zero-point energy, thermal energy and entropy to the electronic energy.", "Énergie libre G à 298,15 K à partir des fréquences xTB (quasi-RRHO). Elle ajoute énergie de point zéro, énergie thermique et entropie à l'énergie électronique.")}</p>
      <div class="issue ${d.same_best_form ? "info" : "warning"}">${d.same_best_form ? T("Same most stable form by energy and by free energy.", "Même forme la plus stable en énergie et en énergie libre.")
          : T(`Free energy changes the winner: form ${esc(best.id)} becomes the most stable (it was #${best.xtb_rank + 1} by energy).`, `L'énergie libre change le gagnant : la forme ${esc(best.id)} devient la plus stable (elle était n°${best.xtb_rank + 1} en énergie).`)}</div>
      <table class="mini"><tr><th>${T("Form", "Forme")}</th><th>ΔE</th><th>ΔG</th><th>${T("Pop. G", "Pop. G")}</th><th>${T("Rank", "Rang")}</th></tr>
      ${ok.map(x => `<tr><td>#${x.xtb_rank + 1}</td><td>${f1(x.rel_e_kcal_mol)}</td><td><b>${f1(x.rel_g_kcal_mol)}</b></td><td>${f1(x.population_G_298K * 100, 0)} %</td><td>${x.g_rank + 1} ${x.rank_change > 0 ? "▲" + x.rank_change : x.rank_change < 0 ? "▼" + -x.rank_change : ""}</td></tr>`).join("")}</table>
      <p class="sub">${T("kcal/mol. Form number = rank by xTB energy.", "kcal/mol. Numéro de forme = rang en énergie xTB.")}${d.forms_with_imaginary.length ? " " + T("Excluded (imaginary mode, not a minimum): ", "Exclue(s) (mode imaginaire, pas un minimum) : ") + d.forms_with_imaginary.join(", ") : ""}</p>
      <p class="note">${esc(tr(d.notes[1]))}</p>`;
    });
  }

  function scan(body, rid, c) {
    run_(body, `/api/runs/${rid}/analysis/rotatable?conf=0`, {}, d => {
      if (!d.bonds.length) { body.innerHTML = `<p class="note">${T("No rotatable bond in this molecule.", "Aucune liaison rotative dans cette molécule.")}</p>`; return; }
      body.innerHTML = `<p class="note">${T("Rotates one bond in steps and relaxes everything else at each angle (xTB). Gives the energy profile and the barrier between forms.", "Fait tourner une liaison par pas et relaxe tout le reste à chaque angle (xTB). Donne le profil d'énergie et la barrière entre formes.")}</p>
        <div class="row" style="gap:8px;flex-wrap:wrap"><select id="sc-b">${d.bonds.map((b, k) => `<option value="${k}">${esc(b.label)}</option>`).join("")}</select>
        <select id="sc-s"><option value="15">15°</option><option value="30">30°</option></select><button class="btn primary small" id="sc-go">${T("Run scan", "Lancer le scan")}</button></div><div id="sc-out"></div>`;
      const go = async () => {
        const b = d.bonds[+document.getElementById("sc-b").value], out = document.getElementById("sc-out");
        out.innerHTML = `<p class="note">⏳ ${T("Scanning…", "Scan en cours…")}</p>`;
        try {
          const s = await api(`/api/runs/${rid}/analysis/scan`, { method: "POST", json: { conf: 0, atoms: [b.i, b.j, b.k, b.l], step: +document.getElementById("sc-s").value } });
          const W = 380, H = 150, P = s.points, mx = Math.max(...P.map(p => p.rel_kcal_mol), 0.5);
          const x = a => 30 + (W - 40) * (a - P[0].angle_deg) / (P[P.length - 1].angle_deg - P[0].angle_deg), y = v => H - 24 - (H - 44) * v / mx;
          const path = P.map((p, i) => `${i ? "L" : "M"}${x(p.angle_deg).toFixed(1)},${y(p.rel_kcal_mol).toFixed(1)}`).join(" ");
          out.innerHTML = `<div class="spec"><svg viewBox="0 0 ${W} ${H}"><line x1="30" x2="${W - 10}" y1="${H - 24}" y2="${H - 24}" stroke="#d9d6ee"/><path d="${path}" fill="none" stroke="#6c4dff" stroke-width="2"/>
            ${P.map(p => `<circle cx="${x(p.angle_deg)}" cy="${y(p.rel_kcal_mol)}" r="2.6" fill="#6c4dff"/>`).join("")}
            <text x="30" y="${H - 8}" font-size="10">${f1(P[0].angle_deg, 0)}°</text><text x="${W - 10}" y="${H - 8}" font-size="10" text-anchor="end">${f1(P[P.length - 1].angle_deg, 0)}°</text><text x="4" y="14" font-size="10">${f1(mx, 1)}</text></svg></div>
            <p><b>${T("Barrier", "Barrière")} ${f1(s.barrier_kcal_mol, 1)} kcal/mol</b> · ${T("dihedral", "dièdre")} ${esc(b.label)}</p>
            ${s.start_above_scan_min_kcal_mol > 0.1 ? `<div class="issue warning">${T(`The scan found a form ${f1(s.start_above_scan_min_kcal_mol)} kcal/mol below the starting one.`, `Le scan a trouvé une forme ${f1(s.start_above_scan_min_kcal_mol)} kcal/mol sous la forme de départ.`)}</div>` : ""}
            <p class="sub">${esc(tr(s.notes[1]))}</p><button class="btn small" id="sc-dl">${T("Download scan (XYZ)", "Télécharger le scan (XYZ)")}</button>`;
          document.getElementById("sc-dl").onclick = () => {
            const sy = S.run.result.symbols, txt = P.map(p => `${sy.length}\nangle=${p.angle_deg} rel=${p.rel_kcal_mol.toFixed(3)} kcal/mol\n` + p.coords_A.map((q, i) => `${sy[i]} ${q[0]} ${q[1]} ${q[2]}`).join("\n")).join("\n");
            const l = document.createElement("a"); l.href = URL.createObjectURL(new Blob([txt])); l.download = "torsion_scan.xyz"; document.body.appendChild(l); l.click(); l.remove();
          };
        } catch (e) { out.innerHTML = `<div class="issue error">${esc(e.message)}</div>`; }
      };
      document.getElementById("sc-go").onclick = go;
    });
  }

  function chargeHex(q) { const t = Math.max(-1, Math.min(1, q / 0.6)), mix = (a, b, u) => Math.round(a + (b - a) * u); const w = [245, 245, 250], r = [226, 64, 80], bl = [64, 100, 230], tgt = t < 0 ? r : bl, u = Math.abs(t); return (mix(w[0], tgt[0], u) << 16) | (mix(w[1], tgt[1], u) << 8) | mix(w[2], tgt[2], u); }
  function charges(body, rid, c) {
    run_(body, `/api/runs/${rid}/analysis/charges`, { method: "POST" }, d => {
      const f = d.forms.find(x => x.id === c.id) || d.forms[0], sy = d.symbols;
      body.innerHTML = `<p class="note">${T("GFN2-xTB atomic charges of the selected form. Red = electron rich, blue = electron poor.", "Charges atomiques GFN2-xTB de la forme sélectionnée. Rouge = riche en électrons, bleu = pauvre.")}</p>
        <button class="btn small" id="ch-col">${T("Colour the 3D structure", "Colorer la structure 3D")}</button> <button class="btn small ghost" id="ch-off">${T("Reset colours", "Réinitialiser")}</button>
        <div style="max-height:170px;overflow:auto;margin-top:8px"><table class="mini">${sy.map((s, i) => s === "H" ? "" : `<tr><td>${s}${i + 1}</td><td style="width:60%"><span class="qbar" style="width:${Math.min(100, Math.abs(f.charges[i]) / 0.8 * 100)}%;background:#${chargeHex(f.charges[i]).toString(16).padStart(6, "0")}"></span></td><td>${f.charges[i] > 0 ? "+" : ""}${f1(f.charges[i], 3)}</td></tr>`).join("")}</table></div>
        <p class="sub">${esc(tr(d.notes[0]))}</p>`;
      document.getElementById("ch-col").onclick = () => { drawViewer(true); f.charges.forEach((q, i) => V.setStyle({ index: i }, styleFor(chargeHex(q)))); if (!S.showH) V.setStyle({ elem: "H" }, {}); V.render(); };
      document.getElementById("ch-off").onclick = () => drawViewer(true);
    });
  }

  function react(body, rid, c) {
    run_(body, `/api/runs/${rid}/analysis/reactivity?conf=0`, { method: "POST" }, d => {
      const heavy = d.atoms.filter(a => a.el !== "H"), mx = Math.max(...heavy.map(a => Math.max(Math.abs(a.f_plus), Math.abs(a.f_minus))), 0.01);
      const nm = i => d.atoms[i].el + (i + 1);
      body.innerHTML = `<div class="kpi"><div><span class="sub">${T("Vertical ionisation potential", "Potentiel d'ionisation vertical")}</span><b>${d.vertical_ip_eV == null ? "–" : f1(d.vertical_ip_eV, 2) + " eV"}</b></div></div>
        <p class="sub">${d.ip_method ? esc(tr(d.ip_method)) : esc(d.ip_note || "")}</p>
        <p><b>${T("Likely sites", "Sites probables")}</b> · ${T("electron-rich (attacked by electrophiles)", "riches en électrons (attaqués par des électrophiles)")}: ${d.electrophilic_attack_sites.map(nm).join(", ")} · ${T("electron-poor (attacked by nucleophiles)", "pauvres en électrons (attaqués par des nucléophiles)")}: ${d.nucleophilic_attack_sites.map(nm).join(", ")}</p>
        <table class="mini"><tr><th></th><th>f⁻ (${T("electrophile", "électrophile")})</th><th>f⁺ (${T("nucleophile", "nucléophile")})</th></tr>${heavy.map(a => `<tr><td>${nm(a.i)}</td><td><span class="qbar" style="width:${Math.max(2, Math.abs(a.f_minus) / mx * 100)}%;background:#e24050"></span> ${f1(a.f_minus, 3)}</td><td><span class="qbar" style="width:${Math.max(2, Math.abs(a.f_plus) / mx * 100)}%;background:#4064e6"></span> ${f1(a.f_plus, 3)}</td></tr>`).join("")}</table>
        <p class="sub">${esc(tr(d.notes[0]))}</p>`;
    });
  }

  function exp(body, rid) {
    const opt = (id, arr, lab) => `<label>${lab}<select id="${id}">${arr.map(x => `<option value="${x[0]}">${x[1]}</option>`).join("")}</select></label>`;
    body.innerHTML = `<p class="note">${T("Creates ready-to-run input files from the xTB geometries, to compute them in your own copy of ORCA, Gaussian or Psi4. Atomic does not run them.", "Crée des fichiers d'entrée prêts à lancer à partir des géométries xTB, pour les calculer dans votre propre ORCA, Gaussian ou Psi4. Atomic ne les lance pas.")}</p>
      <div class="form-grid">${opt("ex-p", [["orca", "ORCA"], ["gaussian", "Gaussian"], ["psi4", "Psi4"], ["xtb", "xTB (XYZ)"]], T("Program", "Programme"))}
      ${opt("ex-t", [["sp", T("Single point", "Point simple")], ["opt", T("Optimisation", "Optimisation")], ["freq", T("Frequencies", "Fréquences")]], T("Task", "Tâche"))}
      ${opt("ex-f", ["PBE0", "B3LYP", "PBE", "TPSS"].map(x => [x, x]), T("Functional", "Fonctionnelle"))}
      ${opt("ex-b", ["def2-SVP", "def2-TZVP", "6-31G*", "cc-pVDZ"].map(x => [x, x]), T("Basis", "Base"))}</div>
      <div class="row" style="margin-top:10px;gap:8px"><button class="btn primary small" id="ex-go">${T("Download inputs (.zip)", "Télécharger les inputs (.zip)")}</button><button class="btn small" id="ex-pv">${T("Preview form 1", "Aperçu forme 1")}</button></div><pre class="code" id="ex-out" hidden style="max-height:190px;overflow:auto"></pre>`;
    const q = () => `program=${v("ex-p")}&task=${v("ex-t")}&functional=${v("ex-f")}&basis=${encodeURIComponent(v("ex-b"))}`, v = id => document.getElementById(id).value;
    document.getElementById("ex-go").onclick = () => { const l = document.createElement("a"); l.href = A.dl(`/api/runs/${rid}/inputs.zip?${q()}`); l.download = ""; document.body.appendChild(l); l.click(); l.remove(); };
    document.getElementById("ex-pv").onclick = async () => {
      const o = document.getElementById("ex-out"); o.hidden = false;
      try { o.textContent = await api(`/api/runs/${rid}/inputs.zip?${q()}&preview=true`); } catch (e) { o.textContent = e.message; }
    };
  }

  /* ====================================================== background jobs (DFT opt, ML, pKa, docking) */
  const JOBS = {};  // rid:kind -> tag, so a panel reopened later finds a finished job again
  async function job(body, rid, kind, payload, draw, label) {
    const prog = document.createElement("div");
    prog.innerHTML = `<p class="note">⏳ ${esc(label)} <span class="ibar"><i></i></span></p><div class="sub" id="jb-msg"></div>`;
    body.appendChild(prog);
    const msg = prog.querySelector("#jb-msg");
    try {
      let s = await api(`/api/runs/${rid}/job/${kind}`, { method: "POST", json: payload || {} });
      JOBS[rid + ":" + kind] = s.tag;
      for (let i = 0; i < 700 && s.state === "running"; i++) {
        await new Promise(r => setTimeout(r, 2000));
        s = await api(`/api/runs/${rid}/job/${kind}/${s.tag}`);
        if (s.progress) msg.textContent = `${T("step", "étape")} ${s.progress.step || "?"}${s.progress.total ? "/" + s.progress.total : ""} · ${s.progress.msg || ""} · ${s.elapsed_s || 0} s`;
      }
      prog.remove();
      if (s.state === "done") draw(s.result);
      else throw new Error(s.error || T("the job failed", "le calcul a échoué"));
    } catch (e) {
      prog.remove();
      const d = document.createElement("div"); d.className = "issue error"; d.textContent = e.message; body.appendChild(d);
    }
  }
  function jobStart(body, rid, kind, head, btn, payload, draw) {
    body.innerHTML = `${head}<div class="row" style="gap:8px;flex-wrap:wrap;margin-top:8px" id="jb-ctl"></div><div id="jb-out"></div>`;
    const ctl = body.querySelector("#jb-ctl"), out = body.querySelector("#jb-out");
    const b = document.createElement("button"); b.className = "btn primary small"; b.textContent = btn;
    ctl.appendChild(b);
    b.onclick = () => { out.innerHTML = ""; job(out, rid, kind, payload(), r => draw(out, r), btn); };
    return { ctl, out, b };
  }
  function engOk(kind) { const e = S.engines; if (!e) return true; return kind === "dft_opt" ? !!(e.dft.opt && e.dft.opt.ok) : !!(e.advanced && e.advanced[kind] && e.advanced[kind].ok); }
  function needEngine(body, kind, name) {
    body.innerHTML = `<div class="issue warning">${T(`${esc(name)} is not installed on this server.`, `${esc(name)} n'est pas installé sur ce serveur.`)} ${DEMO ? T("The demo cannot install anything: it is a static page.", "La démo ne peut rien installer : c'est une page statique.") : ""}</div>
      <button class="btn primary small" id="jb-eng">⚙️ ${T("Open the Engines panel", "Ouvrir le panneau Moteurs")}</button>`;
    document.getElementById("jb-eng").onclick = openEngines;
  }

  function dftopt(body, rid, c) {
    const opt = (S.engines && S.engines.dft && S.engines.dft.opt) || {};
    const ENGS = opt.engines || [];
    if (!ENGS.length) return needEngine(body, "dft_opt", "PySCF + geomeTRIC");
    const nAt = (S.run && S.run.result && S.run.result.symbols.length) || 0;
    const lims = opt.max_atoms || {}, lim = Math.max(...ENGS.map(e => lims[e] || 0));
    const head = `<p class="note">${T(`Optimises the geometry at the DFT level, starting from the selected xTB form. This is a real DFT relaxation, not a single point: every atom moves until the forces vanish. This molecule has ${nAt} atoms; the limit is ${lim} here (${ENGS.map(e => e + ": " + (lims[e] || "?")).join(", ")}), because the cost grows steeply with size.`, `Optimise la géométrie au niveau DFT, en partant de la forme xTB sélectionnée. C'est une vraie relaxation DFT, pas un point simple : chaque atome bouge jusqu'à annuler les forces. Cette molécule a ${nAt} atomes ; la limite est ${lim} ici (${ENGS.map(e => e + " : " + (lims[e] || "?")).join(", ")}), car le coût grimpe vite avec la taille.`)}</p>
      ${ENGS.length === 1 && ENGS[0] === "pyscf" ? `<p class="sub">${T("Only the bundled PySCF is available. Install your own ORCA or Gaussian (Engines panel) to optimise bigger molecules much faster.", "Seul PySCF intégré est disponible. Installez votre propre ORCA ou Gaussian (panneau Moteurs) pour optimiser de plus grosses molécules bien plus vite.")}</p>` : ""}
      <div class="form-grid">${ENGS.length > 1 ? `<label>${T("Engine", "Moteur")}<select id="do-e">${ENGS.map(x => `<option value="${x}">${x === "pyscf" ? "PySCF (" + T("built in", "intégré") + ")" : x.toUpperCase()}</option>`).join("")}</select></label>` : ""}
      <label>${T("Functional", "Fonctionnelle")}<select id="do-f">${["PBE0", "B3LYP", "PBE", "TPSS"].map(x => `<option>${x}</option>`).join("")}</select></label>
      <label>${T("Basis", "Base")}<select id="do-b">${["def2-SVP", "def2-TZVP", "6-31G*", "cc-pVDZ"].map(x => `<option>${x}</option>`).join("")}</select></label>
      <label>${T("Dispersion", "Dispersion")}<select id="do-d"><option value="d3bj">D3(BJ)</option><option value="">${T("none", "aucune")}</option></select></label></div>`;
    jobStart(body, rid, "dft_opt", head, T("Optimise this form (DFT)", "Optimiser cette forme (DFT)"),
      () => ({ conf: S.sel, engine: document.getElementById("do-e") ? v("do-e") : ENGS[0], functional: v("do-f"), basis: v("do-b"), dispersion: v("do-d") || null }),
      (out, d) => {
        const tr_ = d.trajectory || [], W = 360, H = 120;
        const hasTraj = tr_.length > 1;
        const e0 = hasTraj ? Math.min(...tr_.map(p => p.energy_eh)) : 0;
        const mx = Math.max(...tr_.map(p => (p.energy_eh - e0) * 627.5095), 0.01);
        const X = i => 30 + (W - 40) * i / Math.max(1, tr_.length - 1), Y = v2 => H - 20 - (H - 36) * v2 / mx;
        out.innerHTML = `<div class="kpi">${d.relaxation_kcal_mol == null ? `<div><span class="sub">${T("DFT energy", "Énergie DFT")}</span><b>${f1(d.energy_eh, 6)} Eh</b></div>` : `<div><span class="sub">${T("Energy gained by relaxing", "Énergie gagnée en relaxant")}</span><b>${f1(d.relaxation_kcal_mol, 2)} kcal/mol</b></div>`}
            <div><span class="sub">${T("Movement vs xTB (heavy atoms)", "Déplacement vs xTB (atomes lourds)")}</span><b>${f1(d.heavy_atom_rmsd_to_xtb_A, 3)} Å</b></div>
            ${d.steps == null ? "" : `<div><span class="sub">${T("Steps", "Pas")}</span><b>${d.steps}</b></div>`}</div>
          <p class="sub">${esc(d.method)} · ${esc((d.engine || "pyscf").toUpperCase())} · ${d.converged ? T("converged", "convergé") : `<b>${T("NOT converged", "NON convergé")}</b>`} · ${d.wall_s} s · ${Object.entries(d.programs).map(([k, v2]) => esc(k) + " " + esc(v2 || "")).join(" + ")}</p>
          ${!hasTraj ? "" : `<div class="spec"><svg viewBox="0 0 ${W} ${H}"><line x1="30" x2="${W - 10}" y1="${H - 20}" y2="${H - 20}" stroke="#d9d6ee"/>
            <path d="${tr_.map((p, i) => `${i ? "L" : "M"}${X(i).toFixed(1)},${Y((p.energy_eh - e0) * 627.5095).toFixed(1)}`).join(" ")}" fill="none" stroke="#6c4dff" stroke-width="2"/>
            ${tr_.map((p, i) => `<circle cx="${X(i)}" cy="${Y((p.energy_eh - e0) * 627.5095)}" r="2.4" fill="#6c4dff"/>`).join("")}
            <text x="4" y="13" font-size="10">${f1(mx, 1)} kcal/mol</text><text x="${W - 10}" y="${H - 6}" font-size="10" text-anchor="end">${T("step", "pas")} ${tr_.length}</text></svg></div>`}
          <div class="row" style="gap:8px;flex-wrap:wrap"><button class="btn small" id="do-show">${T("Show the DFT geometry in 3D", "Voir la géométrie DFT en 3D")}</button>
            <button class="btn small ghost" id="do-back">${T("Back to xTB", "Revenir à xTB")}</button>
            <button class="btn small" id="do-dl">${T("Download (XYZ)", "Télécharger (XYZ)")}</button></div>
          ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
        document.getElementById("do-show").onclick = () => {
          V.removeAllShapes(); V.clear(); V.addModel(xyzOf(d.coords_A), "xyz"); V.setStyle({}, styleFor(null));
          if (!S.showH) V.setStyle({ elem: "H" }, {}); V.zoomTo(); V.render();
        };
        document.getElementById("do-back").onclick = () => drawViewer(true);
        document.getElementById("do-dl").onclick = () => {
          const t = `${d.symbols.length}\n${d.method} optimised, E=${d.energy_eh} Eh\n` + d.coords_A.map((q, i) => `${d.symbols[i]} ${q[0]} ${q[1]} ${q[2]}`).join("\n");
          const l = document.createElement("a"); l.href = URL.createObjectURL(new Blob([t])); l.download = "dft_optimised.xyz"; document.body.appendChild(l); l.click(); l.remove();
        };
      });
  }

  function ml(body, rid) {
    if (!engOk("ml")) return needEngine(body, "ml", "ANI-2x (TorchANI + PyTorch)");
    const av = (S.engines && S.engines.advanced && S.engines.advanced.ml) || {};
    const have = av.models || ["ANI-2x"], cat = av.catalogue || {};
    const head = `${have.length > 1 ? `<div class="form-grid"><label>${T("Model", "Modèle")}<select id="ml-m">${have.map(m => `<option value="${esc(m)}">${esc(m)} · ${esc((cat[m] || {}).target || "")}</option>`).join("")}</select></label></div>` : ""}<p class="note">${T("Re-ranks the forms with ANI-2x, a neural network trained on wB97X/6-31G(d) data. It is about as fast as xTB but closer to DFT, and it tells you when a molecule is outside its training data (ensemble spread).", "Reclasse les formes avec ANI-2x, un réseau de neurones entraîné sur des données wB97X/6-31G(d). Aussi rapide que xTB mais plus proche de la DFT, et il signale quand une molécule sort de ses données d'entraînement (dispersion de l'ensemble).")}</p>`;
    jobStart(body, rid, "ml", head, T("Re-rank with the ML potential", "Reclasser avec le potentiel ML"),
      () => ({ model: document.getElementById("ml-m") ? v("ml-m") : have[0] }), (out, d) => {
      const F = d.forms, mx = Math.max(...F.map(f => Math.max(f.xtb_rel_kcal, f.ani_opt_rel_kcal)), 1);
      out.innerHTML = `<div class="kpi"><div><span class="sub">${T("Agreement with xTB (rank correlation)", "Accord avec xTB (corrélation de rang)")}</span><b>${d.spearman_xtb_vs_ani == null ? "–" : f1(d.spearman_xtb_vs_ani, 2)}</b></div>
          <div><span class="sub">${T("Most stable form", "Forme la plus stable")}</span><b>ANI ${esc(d.best_form_ani)}${d.best_form_ani === d.best_form_xtb ? " = xTB" : " ≠ xTB " + esc(d.best_form_xtb)}</b></div></div>
        ${d.best_form_ani === d.best_form_xtb ? `<div class="issue info">${T("The two methods agree on the most stable form.", "Les deux méthodes s'accordent sur la forme la plus stable.")}</div>`
          : `<div class="issue warning">${T("ANI-2x and xTB disagree on the winner: worth a DFT check.", "ANI-2x et xTB ne s'accordent pas sur le gagnant : une vérification DFT s'impose.")}</div>`}
        ${d.out_of_domain.length ? `<div class="issue warning">${T("Outside the training data (spread above ", "Hors des données d'entraînement (dispersion au-dessus de ")}${d.qbc_limit_kcal} kcal/mol) : ${d.out_of_domain.map(esc).join(", ")}</div>` : ""}
        <table class="mini"><tr><th>${T("Form", "Forme")}</th><th>ΔE xTB</th><th>ΔE ANI<br><span class="sub">${T("single point", "point simple")}</span></th><th>ΔE ANI<br><span class="sub">${T("relaxed", "relaxée")}</span></th><th>${T("Spread", "Dispersion")}</th></tr>
        ${F.map(f => `<tr><td>${esc(f.id)}</td><td>${f1(f.xtb_rel_kcal)}</td><td>${f1(f.ani_sp_rel_kcal)}</td><td><b>${f1(f.ani_opt_rel_kcal)}</b></td><td class="${f.qbc_kcal > d.qbc_limit_kcal ? "bad" : ""}">${f1(f.qbc_kcal, 2)}</td></tr>`).join("")}</table>
        <p class="sub">kcal/mol · ${esc(d.model)} · TorchANI ${esc(d.programs.torchani)} / PyTorch ${esc(d.programs.torch)}</p>
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  function pka(body, rid) {
    if (!engOk("pka")) return needEngine(body, "pka", "pKa");
    const head = `<p class="note">${T("Predicts the aqueous pKa of each acidic or basic site: xTB computes the energy of losing or gaining a proton in implicit water, then a line fitted on reference molecules converts it into a pKa. The error shown is measured by leave-one-out on that reference set.", "Prédit le pKa en solution aqueuse de chaque site acide ou basique : xTB calcule l'énergie de perte ou de gain d'un proton dans l'eau implicite, puis une droite ajustée sur des molécules de référence la convertit en pKa. L'erreur affichée est mesurée par validation croisée sur ces références.")}</p>`;
    jobStart(body, rid, "pka", head, T("Predict pKa", "Prédire le pKa"), () => ({}), (out, d) => {
      if (!d.sites.length) { out.innerHTML = `<div class="issue info">${T("No O-H, S-H or basic nitrogen site in this molecule.", "Aucun site O-H, S-H ou azote basique dans cette molécule.")}</div>`; return; }
      const FAM = { carboxylic: T("carboxylic acid", "acide carboxylique"), phenol: T("phenol", "phénol"), alcohol: T("alcohol", "alcool"), thiol: T("thiol", "thiol"), amine: T("amine", "amine"), aniline: T("aniline", "aniline"), aromatic_N: T("aromatic N", "N aromatique") };
      out.innerHTML = `<table class="mini"><tr><th>${T("Site", "Site")}</th><th>${T("Type", "Type")}</th><th>pKa</th><th>± ${T("error", "erreur")}</th><th>ΔE</th></tr>
        ${d.sites.map(s => `<tr><td><b>${esc(s.label)}</b></td><td>${s.kind === "acid" ? "🔴 " + T("acid", "acide") : "🔵 " + T("base (pKaH)", "base (pKaH)")} · ${esc(FAM[s.family] || s.family)}</td><td><b>${f1(s.pKa, 1)}</b></td><td>${f1(s.loo_mae, 2)}</td><td>${f1(s.dE_kcal_mol, 1)}</td>${s.in_range ? "" : `<td title="${T("outside the calibration range", "hors de la plage de calibrage")}">⚠️</td>`}</tr>`).join("")}</table>
        ${spec(d)}
        <p class="sub">${T("Calibration", "Calibrage")}: ${T("acids", "acides")} ${d.calibration.acid.n} ${T("references", "références")}, ${T("mean error", "erreur moyenne")} ${d.calibration.acid.loo_mae} · ${T("bases", "bases")} ${d.calibration.base.n} ${T("references", "références")}, ${d.calibration.base.loo_mae}</p>
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  /* ====================================================== catalogue: tautomers, BDE, redox, screening */
  function taut(body, rid) {
    const head = `<p class="note">${T("Lists the tautomers of this molecule (the same atoms with a hydrogen and a double bond moved) and ranks them by xTB energy. Which tautomer dominates decides how the molecule reacts, and drawings often show the wrong one.", "Liste les tautomères de cette molécule (les mêmes atomes avec un hydrogène et une double liaison déplacés) et les classe par énergie xTB. Le tautomère dominant décide de la réactivité, et les schémas montrent souvent le mauvais.")}</p>`;
    jobStart(body, rid, "tautomers", head, T("Find the tautomers", "Chercher les tautomères"), () => ({}), (out, d) => {
      if (!d.forms.length) { out.innerHTML = `<div class="issue info">${T("RDKit found no alternative tautomer for this molecule.", "RDKit n'a trouvé aucun autre tautomère pour cette molécule.")}</div>`; return; }
      const dom = d.forms[0];
      out.innerHTML = `<div class="issue ${dom.is_rdkit_canonical ? "info" : "warning"}">${dom.is_rdkit_canonical
          ? T("The most stable form is also the one RDKit picks by default.", "La forme la plus stable est aussi celle que RDKit choisit par défaut.")
          : T("The most stable form is NOT the one RDKit picks by default: the usual drawing of this molecule is the minor tautomer.", "La forme la plus stable n'est PAS celle que RDKit choisit par défaut : le dessin habituel de cette molécule est le tautomère minoritaire.")}</div>
        <table class="mini"><tr><th>${T("Form", "Forme")}</th><th>ΔE</th><th>${T("Population", "Population")}</th></tr>
        ${d.forms.map(f => `<tr><td><code style="font-size:11px">${esc(f.smiles)}</code>${f.is_rdkit_canonical ? " ⭐" : ""}</td><td>${f1(f.rel_kcal_mol)}</td><td>${f1(f.population_298K * 100, 1)} %</td></tr>`).join("")}</table>
        <p class="sub">kcal/mol · ${d.n_enumerated} ${T("enumerated", "énumérés")}, ${d.forms.length} ${T("computed", "calculés")} · ${esc(d.method)}${d.solvent ? " · " + esc(d.solvent) : " · " + T("gas phase", "phase gazeuse")} · ${d.wall_s} s</p>
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  function bde(body, rid) {
    const head = `<p class="note">${T("Breaks each single bond in turn and computes how much energy it costs. The weakest bond is where the molecule degrades, oxidises or is attacked first.", "Casse chaque liaison simple à tour de rôle et calcule ce que cela coûte en énergie. La liaison la plus faible est l'endroit où la molécule se dégrade, s'oxyde ou est attaquée en premier.")}</p>`;
    jobStart(body, rid, "bde", head, T("Compute bond strengths", "Calculer la force des liaisons"), () => ({}), (out, d) => {
      const ok = d.bonds.filter(b => b.bde_kcal_mol != null), mx = Math.max(...ok.map(b => b.bde_kcal_mol), 1);
      out.innerHTML = `<div class="kpi"><div><span class="sub">${T("Weakest bond", "Liaison la plus faible")}</span><b>${esc(d.weakest_bond)}</b></div>
          <div><span class="sub">${T("Its energy", "Son énergie")}</span><b>${f1(d.weakest_bde_kcal_mol, 1)} kcal/mol</b></div></div>
        ${d.dft ? "" : `<div class="issue warning">${T("No DFT here: these xTB values are a rough screen and can put the bonds in the wrong order. Install PySCF from the Engines panel.", "Pas de DFT ici : ces valeurs xTB sont un tri grossier et peuvent classer les liaisons dans le mauvais ordre. Installez PySCF depuis le panneau Moteurs.")}</div>`}
        <table class="mini">${ok.map(b => `<tr><td>${esc(b.label)}</td><td style="width:55%"><span class="qbar" style="width:${Math.max(3, b.bde_kcal_mol / mx * 100)}%;background:${b.label === d.weakest_bond ? "#e2504f" : "#6c4dff"}"></span></td><td>${f1(b.bde_kcal_mol, 1)}</td></tr>`).join("")}</table>
        ${d.bonds.filter(b => b.bde_kcal_mol == null).length ? `<p class="sub">${T("Not computed", "Non calculées")}: ${d.bonds.filter(b => b.bde_kcal_mol == null).map(b => esc(b.label)).join(", ")}</p>` : ""}
        <p class="sub">kcal/mol · ${esc(d.method)} · ${d.wall_s} s</p>
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  function redox(body, rid) {
    const head = `<p class="note">${T("How easily the molecule gives up an electron (oxidation) or takes one on (reduction), as a potential against the standard hydrogen electrode. Each charge state is relaxed on its own and the ion is solvated.", "Avec quelle facilité la molécule cède un électron (oxydation) ou en capte un (réduction), en potentiel contre l'électrode standard à hydrogène. Chaque état de charge est relaxé séparément et l'ion est solvaté.")}</p>`;
    jobStart(body, rid, "redox", head, T("Compute redox potentials", "Calculer les potentiels redox"), () => ({}), (out, d) => {
      const bad = d.outside_window || [];
      const W = 300, H = 70, V = v2 => 20 + (W - 40) * (v2 + 4) / 8;
      out.innerHTML = `<div class="kpi">
          <div><span class="sub">${T("Oxidation", "Oxydation")} E°</span><b>${bad.includes("oxidation") ? "⚠️ " : ""}${f1(d.oxidation_potential_V_SHE, 2)} V</b></div>
          <div><span class="sub">${T("Reduction", "Réduction")} E°</span><b>${bad.includes("reduction") ? "⚠️ " : ""}${f1(d.reduction_potential_V_SHE, 2)} V</b></div>
          <div><span class="sub">${T("Window", "Fenêtre")}</span><b>${f1(d.electrochemical_window_V, 2)} V</b></div></div>
        <div class="spec"><svg viewBox="0 0 ${W} ${H}"><line x1="20" x2="${W - 20}" y1="40" y2="40" stroke="#d9d6ee" stroke-width="2"/>
          ${[-4, -2, 0, 2, 4].map(v2 => `<line x1="${V(v2)}" x2="${V(v2)}" y1="36" y2="44" stroke="#b9b3dd"/><text x="${V(v2)}" y="58" font-size="9" text-anchor="middle">${v2}</text>`).join("")}
          ${Math.abs(d.reduction_potential_V_SHE) <= 4 ? `<circle cx="${V(d.reduction_potential_V_SHE)}" cy="40" r="5" fill="#3b6dff"/><text x="${V(d.reduction_potential_V_SHE)}" y="22" font-size="9" text-anchor="middle" fill="#3b6dff">red</text>` : ""}
          ${Math.abs(d.oxidation_potential_V_SHE) <= 4 ? `<circle cx="${V(d.oxidation_potential_V_SHE)}" cy="40" r="5" fill="#e2504f"/><text x="${V(d.oxidation_potential_V_SHE)}" y="22" font-size="9" text-anchor="middle" fill="#e2504f">ox</text>` : ""}
          <text x="${W - 20}" y="12" font-size="9" text-anchor="end">V vs SHE</text></svg></div>
        <p class="sub">IP ${f1(d.adiabatic_ip_eV, 2)} eV · EA ${f1(d.adiabatic_ea_eV, 2)} eV · ${esc(d.method)}${d.solvent ? " · " + esc(d.solvent) : ""}</p>
        ${d.dft_note ? `<div class="issue warning">${esc(d.dft_note)}</div>` : ""}
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  function screen(body, rid) {
    if (!engOk("screen")) return needEngine(body, "screen", "AutoDock Vina + Meeko");
    const recs = (S.engines && S.engines.advanced && S.engines.advanced.dock.receptors) || ["1iep"];
    const mx = (S.engines && S.engines.advanced && S.engines.advanced.screen && S.engines.advanced.screen.max_ligands) || 50;
    const head = `<p class="note">${T(`Docks a list of molecules into the same pocket and ranks them, to shortlist candidates. Up to ${mx} ligands, one SMILES per line.`, `Place une liste de molécules dans la même poche et les classe, pour présélectionner des candidats. Jusqu'à ${mx} ligands, un SMILES par ligne.`)}</p>
      <div class="form-grid"><label>${T("Receptor", "Récepteur")}<select id="sc-r">${recs.map(r => `<option value="${esc(r)}">${r === "1iep" ? T("Example: ABL kinase (1IEP)", "Exemple : kinase ABL (1IEP)") : esc(r)}</option>`).join("")}</select></label>
      <label>${T("Search effort", "Effort de recherche")}<select id="sc-e"><option value="4">${T("fast (4)", "rapide (4)")}</option><option value="8" selected>${T("normal (8)", "normal (8)")}</option><option value="16">${T("careful (16)", "soigné (16)")}</option></select></label></div>
      <textarea id="sc-l" rows="5" style="width:100%;margin-top:8px;font-family:ui-monospace,monospace;font-size:12px" placeholder="CCO&#10;c1ccccc1O&#10;CC(=O)Oc1ccccc1C(=O)O"></textarea>`;
    jobStart(body, rid, "screen", head, T("Screen the library", "Cribler la bibliothèque"),
      () => ({ receptor: v("sc-r"), exhaustiveness: +v("sc-e"), ligands: v("sc-l").split(/[\n,;]+/).map(x => x.trim()).filter(Boolean) }),
      (out, d) => {
        const best = Math.min(...d.hits.map(h => h.score_kcal_mol));
        out.innerHTML = `<div class="kpi"><div><span class="sub">${T("Docked", "Placés")}</span><b>${d.n_docked}/${d.n_requested}</b></div>
            <div><span class="sub">${T("Best score", "Meilleur score")}</span><b>${f1(d.best_score)} kcal/mol</b></div></div>
          <table class="mini"><tr><th>#</th><th>${T("Ligand", "Ligand")}</th><th>${T("Score", "Score")}</th></tr>
          ${d.hits.map(h => `<tr><td>${h.rank}</td><td><code style="font-size:11px">${esc(h.smiles)}</code></td><td style="white-space:nowrap"><span class="qbar" style="width:${Math.max(4, h.score_kcal_mol / best * 60)}px;background:#6c4dff"></span> ${f1(h.score_kcal_mol)}</td></tr>`).join("")}</table>
          ${d.failed.length ? `<p class="sub">${T("Failed", "Échecs")}: ${d.failed.map(f => esc(f.smiles) + " (" + esc(f.error || "") + ")").join(", ")}</p>` : ""}
          <p class="sub">${esc(d.receptor)} · ${d.wall_s} s · Vina ${esc(d.programs.vina)}</p>
          ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
      });
  }

  /* ====================================================== ADME-Tox, free energy, protein folding */
  function adme(body, rid) {
    const head = `<p class="note">${T("Drug-likeness, solubility, absorption and structural alerts. These are published empirical models computed from the molecular graph, not quantum calculations: a triage, with about one log unit of error on logP and solubility.", "Caractère médicament, solubilité, absorption et alertes structurales. Ce sont des modèles empiriques publiés calculés sur le graphe moléculaire, pas des calculs quantiques : un tri, avec environ une unité log d'erreur sur le logP et la solubilité.")}</p>`;
    jobStart(body, rid, "adme", head, T("Profile this molecule", "Profiler cette molécule"), () => ({}), (out, d) => {
      const p = d.physchem, s2 = d.solubility, dl = d.drug_likeness, ab = d.absorption;
      const yn = v2 => v2 ? "✅" : "❌";
      out.innerHTML = `<div class="kpi"><div><span class="sub">QED</span><b>${f1(dl.qed, 2)}</b></div>
          <div><span class="sub">${T("Filters passed", "Filtres passés")}</span><b>${esc(dl.rules_passed)}</b></div>
          <div><span class="sub">${T("Alerts", "Alertes")}</span><b>${d.n_alerts}</b></div></div>
        <div class="issue ${d.n_alerts || dl.qed < 0.5 ? "warning" : "info"}">${esc(tr(d.verdict))}</div>
        <table class="mini"><tr><th colspan="2">${T("Physico-chemical", "Physico-chimie")}</th></tr>
          <tr><td>${T("Molecular weight", "Masse molaire")}</td><td>${f1(p.molecular_weight, 1)} g/mol</td></tr>
          <tr><td>logP (Crippen)</td><td>${f1(p.logP_crippen, 2)}</td></tr>
          <tr><td>TPSA</td><td>${f1(p.tpsa_A2, 1)} Å²</td></tr>
          <tr><td>${T("H-bond donors / acceptors", "Donneurs / accepteurs H")}</td><td>${p.h_bond_donors} / ${p.h_bond_acceptors}</td></tr>
          <tr><td>${T("Rotatable bonds", "Liaisons rotatives")}</td><td>${p.rotatable_bonds}</td></tr>
          <tr><td>${T("Fraction sp3", "Fraction sp3")}</td><td>${f1(p.fraction_sp3, 2)}</td></tr></table>
        <table class="mini"><tr><th colspan="2">${T("Solubility and absorption", "Solubilité et absorption")}</th></tr>
          <tr><td>log S (ESOL)</td><td>${f1(s2.log_s_esol, 2)} · ${esc(tr(s2.class))}</td></tr>
          <tr><td>${T("Solubility", "Solubilité")}</td><td>${s2.mg_per_L >= 0.01 ? f1(s2.mg_per_L, 2) + " mg/L" : s2.mg_per_L.toExponential(2) + " mg/L"}</td></tr>
          <tr><td>${T("Gut absorption", "Absorption intestinale")}</td><td>${yn(ab.gi_absorption)}</td></tr>
          <tr><td>${T("Crosses into the brain", "Passe dans le cerveau")}</td><td>${yn(ab.bbb_permeant)}</td></tr>
          <tr><td>${T("Ease of synthesis (1 easy, 10 hard)", "Facilité de synthèse (1 facile, 10 dur)")}</td><td>${d.synthesis.accessibility_1_to_10 == null ? "–" : f1(d.synthesis.accessibility_1_to_10, 1)}</td></tr></table>
        <table class="mini"><tr><th>${T("Filter", "Filtre")}</th><th></th></tr>
          ${dl.rules.map(r => `<tr><td>${esc(r.name)}</td><td>${yn(r.pass)}${r.pass ? "" : " <span class='sub'>" + r.violations.map(esc).join(", ") + "</span>"}</td></tr>`).join("")}</table>
        ${d.alerts.length ? `<table class="mini"><tr><th>${T("Structural alerts", "Alertes structurales")}</th><th></th></tr>${d.alerts.map(a => `<tr><td>${esc(a.catalog)}</td><td>${esc(a.alert)}</td></tr>`).join("")}</table>` : ""}
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
    });
  }

  function freeE(body, rid) {
    const fe = (S.engines && S.engines.advanced && S.engines.advanced.fep) || {};
    if (!fe.ok) return needEngine(body, "fep", T("the free energy environment (OpenMM, OpenFF, openmmtools)", "l'environnement d'énergie libre (OpenMM, OpenFF, openmmtools)"));
    const gpu = fe.gpu;
    const head = `<p class="note">${T("Binding energy, two ways. MM-GBSA rescores a docked pose in minutes: an interaction energy with no entropy, good for ranking. Free energy perturbation runs real molecular dynamics at a ladder of coupling values and gives a free energy with its own error bar: hours, and the honest answer.", "L'énergie de liaison, par deux voies. Le MM-GBSA renote une pose en quelques minutes : une énergie d'interaction sans entropie, bonne pour classer. La perturbation d'énergie libre fait tourner une vraie dynamique moléculaire sur une échelle de couplage et donne une énergie libre avec sa barre d'erreur : des heures, et la réponse honnête.")}</p>
      ${gpu ? "" : `<div class="issue warning">${T("No GPU on this server: molecular dynamics runs on the CPU, so use the quick preset first and expect hours for the longer ones.", "Pas de GPU sur ce serveur : la dynamique tourne sur le processeur, commencez par le réglage rapide et comptez des heures pour les autres.")}</div>`}
      <div class="form-grid"><label>${T("Calculation", "Calcul")}<select id="fe-k">
          <option value="mmgbsa">${T("MM-GBSA rescoring of a docked pose (minutes)", "MM-GBSA sur une pose docquée (minutes)")}</option>
          <option value="hydration">${T("Hydration free energy (FEP)", "Énergie libre d'hydratation (FEP)")}</option>
          <option value="abfe">${T("Absolute binding free energy (FEP)", "Énergie libre de liaison absolue (FEP)")}</option>
          <option value="rbfe">${T("Relative binding, this vs another ligand (FEP)", "Liaison relative, ce ligand contre un autre (FEP)")}</option></select></label>
        <label>${T("Sampling", "Échantillonnage")}<select id="fe-p">${(fe.presets || ["quick"]).map(x => `<option value="${esc(x)}"${x === "quick" ? " selected" : ""}>${esc({ quick: T("quick", "rapide"), standard: T("standard", "standard"), thorough: T("thorough", "approfondi") }[x] || x)}</option>`).join("")}</select></label></div>
      <div id="fe-rec" class="form-grid"><label>${T("Receptor", "Récepteur")}<select id="fe-r">${((S.engines.advanced.dock || {}).receptors || []).map(r => `<option value="${esc(r)}">${esc(r)}</option>`).join("")}</select></label></div>
      <div id="fe-b" hidden><label class="sub">${T("Second ligand (SMILES)", "Second ligand (SMILES)")}</label><input id="fe-s2" style="width:100%" placeholder="CC(=O)Oc1ccccc1C(=O)O"></div>`;
    const ui = jobStart(body, rid, "mmgbsa", head, T("Run", "Lancer"), () => ({
      preset: v("fe-p"), receptor: v("fe-r"), smiles_b: document.getElementById("fe-s2").value.trim() || null, pose: 1, n_frames: 1,
    }), (out, d) => drawFreeE(out, d));
    const sel = document.getElementById("fe-k");
    sel.onchange = () => {
      document.getElementById("fe-b").hidden = sel.value !== "rbfe";
      document.getElementById("fe-rec").hidden = sel.value === "hydration";
      ui.b.onclick = () => { ui.out.innerHTML = ""; job(ui.out, rid, sel.value, {
        preset: v("fe-p"), receptor: v("fe-r"), smiles_b: document.getElementById("fe-s2").value.trim() || null,
        pose: 1, n_frames: 1 }, r => drawFreeE(ui.out, r), T("Run", "Lancer")); };
    };
    sel.onchange();
  }

  function drawFreeE(out, d) {
    if (d.kind === "mmgbsa") {
      out.innerHTML = `<div class="kpi"><div><span class="sub">${T("Interaction energy", "Énergie d'interaction")}</span><b>${f1(d.binding_energy_kcal_mol, 1)} kcal/mol</b></div>
          ${d.n_frames > 1 ? `<div><span class="sub">${T("Spread", "Dispersion")}</span><b>± ${f1(d.std_dev_kcal_mol, 1)}</b></div>` : ""}
          <div><span class="sub">${T("Atoms", "Atomes")}</span><b>${d.n_atoms.complex}</b></div></div>
        <p class="sub">${esc(d.method)} · ${d.wall_s} s</p>${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
      return;
    }
    const val = d.kind === "hydration" ? d.hydration_free_energy_kcal_mol
      : d.kind === "abfe" ? d.binding_free_energy_kcal_mol : d.ddG_bind_kcal_mol;
    const label = d.kind === "hydration" ? T("Hydration free energy", "Énergie libre d'hydratation")
      : d.kind === "abfe" ? T("Binding free energy", "Énergie libre de liaison") : "ΔΔG";
    const ov = d.kind === "hydration" ? d.min_neighbour_overlap
      : (d.complex_leg || (d.a && d.a.complex_leg) || {}).min_neighbour_overlap;
    out.innerHTML = `<div class="kpi"><div><span class="sub">${label}</span><b>${f1(val, 2)} ± ${f1(d.uncertainty_kcal_mol, 2)} kcal/mol</b></div>
        ${d.kind === "rbfe" ? `<div><span class="sub">${T("Binds better", "Se lie mieux")}</span><b><code style="font-size:11px">${esc(d.better_binder)}</code></b></div>` : ""}
        ${d.total_simulation_ns ? `<div><span class="sub">${T("Simulated", "Simulé")}</span><b>${f1(d.total_simulation_ns, 2)} ns</b></div>` : ""}</div>
      ${ov != null && ov < 0.03 ? `<div class="issue error">${T("The lambda windows barely overlap (" + ov + "): the ladder is too coarse here and this number should not be used. Use a finer preset.", "Les fenêtres lambda se recouvrent à peine (" + ov + ") : l'échelle est trop grossière et ce nombre ne doit pas être utilisé. Prenez un réglage plus fin.")}</div>`
        : ov != null ? `<div class="issue info">${T("Window overlap", "Recouvrement des fenêtres")} ${f1(ov, 3)} ${T("(above 0.03 is usable)", "(au-dessus de 0,03 c'est exploitable)")}</div>` : ""}
      ${d.kind === "rbfe" ? `<p class="sub">1.4 kcal/mol ≈ ${T("one order of magnitude in affinity", "un ordre de grandeur d'affinité")}</p>` : ""}
      <p class="sub">${esc(d.preset || "")} · ${d.wall_s} s</p>${(d.notes || []).map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
  }

  function fold(body, rid) {
    const fv = (S.engines && S.engines.advanced && S.engines.advanced.fold) || {};
    if (!fv.ok) {
      body.innerHTML = `<div class="issue warning">${T("Protein folding is not ready: ", "Le repliement n'est pas prêt : ")}${esc(tr(fv.reason || "missing"))}. ${T("ESMFold needs its 2.6 GB of weights, which Atomic does not ship.", "ESMFold a besoin de ses 2,6 Go de poids, qu'Atomic ne fournit pas.")}</div>
        <button class="btn primary small" id="jb-eng">⚙️ ${T("Open the Engines panel", "Ouvrir le panneau Moteurs")}</button>`;
      document.getElementById("jb-eng").onclick = openEngines;
      return;
    }
    const head = `<p class="note">${T(`Predicts the 3D structure of a protein from its sequence alone with ESMFold, up to ${fv.max_residues} residues. No alignment of related sequences is used, which makes it fast but a little less accurate than AlphaFold on well-studied proteins.`, `Prédit la structure 3D d'une protéine à partir de sa seule séquence avec ESMFold, jusqu'à ${fv.max_residues} résidus. Aucun alignement de séquences apparentées n'est utilisé, ce qui le rend rapide mais un peu moins exact qu'AlphaFold sur les protéines bien étudiées.`)}</p>
      <textarea id="fo-s" rows="4" style="width:100%;font-family:ui-monospace,monospace;font-size:12px" placeholder="MLSDEDFKAVFGMTRSAFANLPLWKQQNLKKEKGLF"></textarea>`;
    jobStart(body, rid, "fold", head, T("Predict the structure", "Prédire la structure"),
      () => ({ sequence: v("fo-s") }), (out, d) => {
        const col = p => p >= 90 ? "#1f6feb" : p >= 70 ? "#3fb950" : p >= 50 ? "#e3b341" : "#e2504f";
        out.innerHTML = `<div class="kpi"><div><span class="sub">${T("Mean confidence (pLDDT)", "Confiance moyenne (pLDDT)")}</span><b style="color:${col(d.mean_plddt)}">${f1(d.mean_plddt, 1)}</b></div>
            <div><span class="sub">${T("Verdict", "Verdict")}</span><b>${esc(tr(d.confidence))}</b></div>
            <div><span class="sub">${T("Residues", "Résidus")}</span><b>${d.n_residues}</b></div></div>
          <div class="spec"><svg viewBox="0 0 400 60">${d.plddt_per_residue.map((p, i) => {
            const w = 390 / d.plddt_per_residue.length;
            return `<rect x="${(5 + i * w).toFixed(2)}" y="${(50 - p * 0.42).toFixed(1)}" width="${Math.max(w - 0.3, 0.6).toFixed(2)}" height="${(p * 0.42).toFixed(1)}" fill="${col(p)}"/>`;
          }).join("")}<text x="5" y="59" font-size="8">1</text><text x="395" y="59" font-size="8" text-anchor="end">${d.n_residues}</text></svg></div>
          <p class="sub">${T("Confidence per residue", "Confiance par résidu")} · ${f1(d.fraction_confident * 100, 0)} % ${T("above 70", "au-dessus de 70")}${d.ptm != null ? " · pTM " + f1(d.ptm, 2) : ""} · ${esc(d.device)} · ${d.wall_s} s</p>
          <div class="row" style="gap:8px;flex-wrap:wrap"><button class="btn small" id="fo-v">${T("Show the structure", "Voir la structure")}</button>
            <button class="btn small ghost" id="fo-d">${T("Download (PDB)", "Télécharger (PDB)")}</button></div>
          ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
        document.getElementById("fo-v").onclick = () => {
          V.removeAllShapes(); V.clear(); V.addModel(d.pdb, "pdb");
          V.setStyle({}, { cartoon: { colorfunc: a => col(a.b) } });
          V.zoomTo(); V.render();
          toast(T("Coloured by confidence: blue is high, red is low.", "Coloré par confiance : bleu élevé, rouge faible."), 4000);
        };
        document.getElementById("fo-d").onclick = () => {
          const l = document.createElement("a"); l.href = URL.createObjectURL(new Blob([d.pdb]));
          l.download = "predicted.pdb"; document.body.appendChild(l); l.click(); l.remove();
        };
      });
  }

  const SPEC_COL = ["#6c4dff", "#e2504f", "#1f9d6b", "#e08b1f", "#3b6dff", "#8e44ad"];
  function spec(d) {
    const sp = d.speciation;
    if (!sp || sp.species.length < 2) return "";
    const W = 420, H = 190, L = 38, B = 26;
    const x = ph => L + (W - L - 10) * ph / 14, y = f => H - B - (H - B - 14) * f;
    const paths = sp.species.map((s, i) => `<path d="${s.fraction.map((f, k) => `${k ? "L" : "M"}${x(sp.ph[k]).toFixed(1)},${y(f).toFixed(1)}`).join(" ")}" fill="none" stroke="${SPEC_COL[i % SPEC_COL.length]}" stroke-width="2"/>`).join("");
    const dom = sp.species.find(s => s.charge === sp.dominant_at_ph74);
    return `<h4 style="margin:12px 0 4px">${T("Which form exists at which pH", "Quelle forme existe à quel pH")}</h4>
      <div class="spec"><svg viewBox="0 0 ${W} ${H}">
        ${[0, 0.5, 1].map(f => `<line x1="${L}" x2="${W - 10}" y1="${y(f)}" y2="${y(f)}" stroke="#eceaf6"/><text x="4" y="${y(f) + 3}" font-size="9">${f * 100}%</text>`).join("")}
        <line x1="${x(7.4)}" x2="${x(7.4)}" y1="14" y2="${H - B}" stroke="#b9b3dd" stroke-dasharray="3 3"/>
        <text x="${x(7.4) + 3}" y="24" font-size="9" fill="#6b6590">pH 7.4</text>
        ${paths}
        ${[0, 2, 4, 6, 8, 10, 12, 14].map(p => `<text x="${x(p)}" y="${H - 10}" font-size="9" text-anchor="middle">${p}</text>`).join("")}
        <text x="${W - 10}" y="${H - 1}" font-size="9" text-anchor="end">pH</text></svg></div>
      <p class="sub">${sp.species.map((s, i) => `<span style="color:${SPEC_COL[i % SPEC_COL.length]};font-weight:600">■ ${s.label === "neutral" ? T("neutral", "neutre") : s.label}</span>`).join(" · ")}</p>
      <div class="issue info">${T(`At blood pH (7.4) the molecule is mostly ${dom.label === "neutral" ? "neutral" : "charged " + dom.label} (${Math.round(sp.fraction_at_ph74 * 100)}%).`, `Au pH du sang (7,4) la molécule est surtout ${dom.label === "neutral" ? "neutre" : "chargée " + dom.label} (${Math.round(sp.fraction_at_ph74 * 100)} %).`)}</div>`;
  }

  function dock(body, rid) {
    if (!engOk("dock")) return needEngine(body, "dock", "AutoDock Vina + Meeko");
    const recs = (S.engines && S.engines.advanced && S.engines.advanced.dock.receptors) || ["1iep"];
    const head = `<p class="note">${T("Docks this molecule into a protein pocket with AutoDock Vina: it searches poses and scores them. The bundled example is the imatinib site of ABL kinase (PDB 1IEP), where the crystal ligand is known, so the RMSD to the real pose is shown as a check. You can also upload your own receptor.", "Place cette molécule dans une poche de protéine avec AutoDock Vina : il cherche des poses et les note. L'exemple intégré est le site de l'imatinib de la kinase ABL (PDB 1IEP), où le ligand cristallographique est connu : le RMSD à la vraie pose est donc affiché comme contrôle. Vous pouvez aussi charger votre propre récepteur.")}</p>
      <div class="form-grid"><label>${T("Receptor", "Récepteur")}<select id="dk-r">${recs.map(r => `<option value="${esc(r)}">${r === "1iep" ? T("Example: ABL kinase (1IEP)", "Exemple : kinase ABL (1IEP)") : esc(r)}</option>`).join("")}<option value="_up">${T("My own file (PDB / PDBQT)…", "Mon fichier (PDB / PDBQT)…")}</option></select></label>
      <label>${T("Search effort", "Effort de recherche")}<select id="dk-e"><option value="8">${T("normal (8)", "normal (8)")}</option><option value="16">${T("careful (16)", "soigné (16)")}</option><option value="32">${T("thorough (32)", "approfondi (32)")}</option></select></label></div>
      <div id="dk-up" hidden><input type="file" id="dk-f" accept=".pdb,.pdbqt"><p class="sub">${T("The file is read as data only (never executed). If it still contains its ligand, the box is placed on it; otherwise give the centre below.", "Le fichier est lu comme donnée uniquement (jamais exécuté). S'il contient encore son ligand, la boîte est placée dessus ; sinon indiquez le centre ci-dessous.")}</p>
        <div class="form-grid"><label>x<input id="dk-x" type="number" step="0.1"></label><label>y<input id="dk-y" type="number" step="0.1"></label><label>z<input id="dk-z" type="number" step="0.1"></label></div></div>`;
    let text = null, name = null;
    const { out } = jobStart(body, rid, "dock", head, T("Dock this molecule", "Placer cette molécule"), () => {
      const up = v("dk-r") === "_up", ctr = ["dk-x", "dk-y", "dk-z"].map(i => document.getElementById(i).value);
      return { receptor: up ? null : v("dk-r"), receptor_text: up ? text : null, receptor_name: up ? name : null,
               center: up && ctr.every(x => x !== "") ? ctr.map(Number) : null, exhaustiveness: +v("dk-e") };
    }, (o, d) => {
      const best = d.poses[0], ref = d.poses.some(p => p.rmsd_to_crystal_A != null);
      o.innerHTML = `<div class="kpi"><div><span class="sub">${T("Best score", "Meilleur score")}</span><b>${f1(best.score_kcal_mol)} kcal/mol</b></div>
          ${ref ? `<div><span class="sub">${T("Distance to the crystal pose", "Distance à la pose cristallographique")}</span><b>${f1(best.rmsd_to_crystal_A, 2)} Å</b></div>` : ""}
          <div><span class="sub">${T("Poses", "Poses")}</span><b>${d.poses.length}</b></div></div>
        ${ref ? (best.rmsd_to_crystal_A <= 2 ? `<div class="issue info">${T("Under 2 Å: Vina reproduced the crystal pose, the usual success criterion.", "Sous 2 Å : Vina a reproduit la pose cristallographique, le critère de réussite habituel.")}</div>` : `<div class="issue warning">${T("Above 2 Å from the crystal pose.", "Au-delà de 2 Å de la pose cristallographique.")}</div>`) : ""}
        <table class="mini"><tr><th>${T("Pose", "Pose")}</th><th>${T("Score", "Score")}</th>${ref ? `<th>RMSD</th>` : ""}<th></th></tr>
        ${d.poses.map((p, i) => `<tr><td>${p.pose}</td><td>${f1(p.score_kcal_mol)}</td>${ref ? `<td>${p.rmsd_to_crystal_A == null ? "–" : f1(p.rmsd_to_crystal_A, 2)}</td>` : ""}<td><button class="btn small ghost dk-v" data-i="${i}">${T("View", "Voir")}</button></td></tr>`).join("")}</table>
        <p class="sub">${esc(d.receptor)} · ${T("box", "boîte")} ${d.size.map(x => f1(x, 0)).join("×")} Å · ${d.wall_s} s · Vina ${esc(d.programs.vina)} / Meeko ${esc(d.programs.meeko)}</p>
        ${d.notes.map(n => `<p class="sub">${esc(tr(n))}</p>`).join("")}`;
      o.querySelectorAll(".dk-v").forEach(b => b.onclick = () => {
        const p = d.poses[+b.dataset.i];
        V.removeAllShapes(); V.clear();
        if (d.pocket_pdb) { V.addModel(d.pocket_pdb, "pdb"); V.setStyle({ model: 0 }, { cartoon: { color: "#c9c4e8", opacity: 0.55 }, stick: { radius: 0.06, opacity: 0.4 } }); }
        V.addModel(p.molblock, "sdf"); V.setStyle({ model: d.pocket_pdb ? 1 : 0 }, { stick: { radius: 0.17 }, sphere: { scale: 0.22 } });
        V.zoomTo({ model: d.pocket_pdb ? 1 : 0 }); V.render();
      });
    });
    document.getElementById("dk-r").onchange = e2 => { document.getElementById("dk-up").hidden = e2.target.value !== "_up"; };
    document.getElementById("dk-f").onchange = async e2 => {
      const f = e2.target.files[0]; if (!f) return;
      if (f.size > 4e6) { toast(T("File larger than 4 MB.", "Fichier de plus de 4 Mo."), 4000); e2.target.value = ""; return; }
      text = await f.text(); name = f.name; toast(`${esc(f.name)} ${T("loaded", "chargé")} (${Math.round(f.size / 1024)} ko)`, 2500);
    };
  }
  const v = id => document.getElementById(id).value;

  async function run_(body, path, opt, draw) {
    body.innerHTML = `<p class="note">⏳ ${T("Calculating on the server…", "Calcul en cours sur le serveur…")}</p>`;
    try { draw(await api(path, opt)); } catch (e) { body.innerHTML = `<div class="issue error">${esc(e.message)}</div>`; }
  }

  /* ============================================================ orbital surfaces */
  function cubeText(d, sy) {
    const pt = { H: 1, B: 5, C: 6, N: 7, O: 8, F: 9, Si: 14, P: 15, S: 16, Cl: 17, Br: 35, I: 53 };
    const bin = atob(d.values_b64), buf = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) buf[i] = bin.charCodeAt(i);
    const v = new Float32Array(buf.buffer), B = 1 / 0.529177210903, xyz = confs()[S.sel].coords_A;
    let t = `Atomic orbital
${d.which}
${String(sy.length).padStart(5)} ${d.origin_bohr.map(x => x.toFixed(6).padStart(12)).join("")}
`;
    t += d.n.map((n, k) => `${String(n).padStart(5)} ${[0, 1, 2].map(j => (j === k ? d.step_bohr[k] : 0).toFixed(6).padStart(12)).join("")}
`).join("");
    sy.forEach((s, i) => { t += `${String(pt[s]).padStart(5)} ${(0).toFixed(6).padStart(12)} ${xyz[i].map(x => (x * B).toFixed(6).padStart(12)).join(" ")}\n`.replace("\\n", "\n"); });
    let line = []; for (let i = 0; i < v.length; i++) { line.push(v[i].toExponential(5)); if (line.length === 6 || i === v.length - 1) { t += line.join(" ") + "\n"; line = []; } }
    return t;
  }
  window.bindOrbitals = function () {
    const msg = document.getElementById("orb-msg");
    const go = async which => {
      msg.textContent = "⏳ " + T("DFT orbital calculation…", "Calcul d'orbitale en DFT…");
      try {
        const d = await api(`/api/runs/${S.run.id}/analysis/orbital?conf=${S.sel}&which=${which}`, { method: "POST" });
        const sy = S.run.result.symbols;
        V.removeAllShapes(); V.clear(); V.addModel(xyzOf(confs()[S.sel].coords_A), "xyz"); V.setStyle({}, styleFor(null)); if (!S.showH) V.setStyle({ elem: "H" }, {});
        const vol = new $3Dmol.VolumeData(cubeText(d, sy), "cube");
        V.addIsosurface(vol, { isoval: 0.04, color: "#3b6dff", opacity: 0.78, smoothness: 4 });
        V.addIsosurface(vol, { isoval: -0.04, color: "#ff4d4d", opacity: 0.78, smoothness: 4 });
        V.render();
        msg.textContent = `${which.toUpperCase()} · ${f1(d.energy_ev, 2)} eV · ${d.method}`;
      } catch (e) { msg.textContent = e.message; }
    };
    document.getElementById("orb-homo").onclick = () => go("homo");
    document.getElementById("orb-lumo").onclick = () => go("lumo");
    document.getElementById("orb-off").onclick = () => { drawViewer(true); msg.textContent = ""; };
  };

  window.addEventListener("DOMContentLoaded", () => {
    const b = document.createElement("button"); b.id = "btn-engines"; b.className = "btn";
    const dr = document.getElementById("btn-draw") || document.getElementById("btn-import"); dr.parentNode.insertBefore(b, dr.nextSibling);
    b.onclick = openEngines; paintPill(null);
    engines().then(e => {
      paintPill(e);
      let seen = null; try { seen = localStorage.getItem("atomic.engines.seen"); } catch (x) { }
      if (!DEMO && !seen && e.install && e.install.allowed && missing(e).length) { try { localStorage.setItem("atomic.engines.seen", "1"); } catch (x) { } openEngines(); }
    }).catch(() => { });
    let last = S.lang; new MutationObserver(() => { if (S.lang !== last) { last = S.lang; paintPill(S.engines || null); } }).observe(document.documentElement, { attributes: true, attributeFilter: ["lang"] });
  });
})();
