/*
 * Live browser mode: the same API surface the server exposes, answered by the engine running in
 * this tab. The interface is the real one, unchanged; only its backend moves into the browser.
 *
 * The project rule holds here: anything this tab cannot compute is refused with a reason and a
 * pointer to ./start.sh. Nothing is replayed, approximated or stood in for.
 */
(function () {
  const A = window.AtomicLocal;
  if (!A) return;

  const J = (o, status = 200) => new Response(JSON.stringify(o), { status, headers: { "content-type": "application/json" } });
  const NEEDS_SERVER = what => J({ detail:
    `${what} needs the full Atomic on a machine: run ./start.sh from the repository. This page computes GFN2-xTB and ADME-Tox in your browser and refuses the rest rather than approximating it.` }, 422);

  const S = { batches: {}, molecules: {}, runs: {}, adme: {} };
  const id = p => p + "_" + Math.random().toString(16).slice(2, 12);
  const now = () => Date.now() / 1000;

  function banner() {
    if (document.getElementById("live-banner")) return;
    const b = document.createElement("div");
    b.id = "live-banner";
    b.style.cssText = "position:sticky;top:0;z-index:9999;background:#e4f7ec;color:#15724a;border-bottom:1px solid #9fd9ba;" +
                      "padding:6px 12px;font:13px/1.4 system-ui,sans-serif;text-align:center";
    b.textContent = "Calcul réel dans votre navigateur : GFN2-xTB en WebAssembly, rien n'est envoyé à un serveur. " +
                    "Conformères et ADME-Tox seulement ; le reste demande ./start.sh.";
    document.body.prepend(b);
  }
  if (document.body) banner(); else document.addEventListener("DOMContentLoaded", banner);

  /** One line of the input box: "name = SMILES", "name: SMILES", or a bare SMILES. */
  function parseLine(line) {
    const m = line.match(/^\s*([^=:]+?)\s*[=:]\s*(\S.*)$/);
    return m ? { name: m[1].trim(), smiles: m[2].trim() } : { name: null, smiles: line.trim() };
  }

  async function describe(entry) {
    const info = await A.describe(entry.smiles);
    return { name: entry.name || info.canonical_smiles, format: "smiles", status: info.status,
             issues: info.issues, charge: 0, multiplicity: 1, bond_source: "provided",
             canonical_smiles: info.canonical_smiles, formula: info.formula, n_atoms: info.n_atoms,
             n_rotatable_bonds: info.n_rotatable_bonds, has_input_geometry: false };
  }

  const CONFIG = {
    dedupe_energy_kcal_mol: 0.05, dedupe_rmsd_A: 0.05, dft_basis: null, dft_dispersion: null,
    dft_engine: null, dft_functional: null, dft_top_n: null, embed_seed: 20260101,
    energy_window_kcal_mol: 6, max_conformers: 10, method: "GFN2-xTB",
    opt_fmax_eV_per_A: 5e-4, opt_max_steps: 300, search_engine: "builtin-wasm",
  };

  /** Turn a browser conformer search into the run object the interface reads. */
  function toRun(info, local, molId) {
    const cs = local.conformers;
    const best = cs[0];
    // Superposed here as well as on the aligned endpoint, so the per-form detail panel can show
    // the distance to the most stable form rather than leaving it blank.
    const fitted = A.superpose(cs.map(c => c.coords_A), local.symbols);
    const rmsd = fitted.map((c, i) => i === 0 ? 0 : +A.rmsdAfterFit(fitted[0], c, local.symbols).toFixed(3));
    const conformers = cs.map(c => ({
      rank: c.rank, id: c.id, energy_eh: c.energy_eh,
      rel_energy_eh: c.energy_eh - best.energy_eh,
      rel_energy_kcal_mol: c.rel_energy_kcal_mol,
      rel_energy_kj_mol: +(c.rel_energy_kcal_mol * 4.184).toFixed(3),
      population_298K: c.population, in_window: c.rel_energy_kcal_mol <= CONFIG.energy_window_kcal_mol,
      converged: c.converged, opt_steps: c.cycles, fmax_final_eV_A: null,
      // These come from the server's post-processing of the wavefunction, which this build does not run.
      homo_ev: null, lumo_ev: null, homo_lumo_gap_ev: null, dipole_au: null, dipole_debye: null,
      heavy_atom_rmsd_to_best_A: rmsd[cs.indexOf(c)], duplicates: [], times_found: c.times_found,
      coords_A: c.coords_A,
    }));
    const gap = cs.length > 1 ? cs[1].rel_energy_kcal_mol : null;
    const counts = { requested: CONFIG.max_conformers, candidates: local.counts.generated,
                     stereo_filtered: 0, converged: local.counts.relaxed, not_converged: 0,
                     discarded: 0, duplicates_removed: local.counts.generated - local.counts.kept,
                     unique: local.counts.kept };
    const headline = `${cs.length} forme(s) distincte(s) trouvée(s). La plus stable est la n°1.`;
    return {
      id: id("run"), molecule_id: molId, protocol_id: "pro_browser", kind: "conformers",
      status: "done", reason: null, attempts: 1, parent_run_id: null,
      created: now(), started: now(), finished: now(), cpu_s: local.wall_s,
      progress: { stage: "done", done: cs.length, total: cs.length },
      summary: { n_unique: cs.length, best_id: best.id, best_energy_eh: best.energy_eh,
                 gap_to_second_kcal_mol: gap, counts, formula: info.formula },
      error: null,
      molecule: { id: molId, name: info.name, info, format: "smiles" },
      protocol: { id: "pro_browser", name: "Browser GFN2-xTB", version: 1, parent_id: null, config: CONFIG },
      attempts_log: [{ n: 1, status: "done" }],
      result: { status: "ok", molecule: info, symbols: local.symbols, protocol: CONFIG,
                attempt: { n: 1 }, versions: local.versions, method_label: local.method_label,
                counts, conformers, not_converged: [], discarded: [], vibrations: null,
                wall_s: local.wall_s, units: { energy: "Eh", length: "A" }, notes: local.notes },
      answer: { headline, details: local.notes, caveats: [], text: headline, interpreter: "browser",
                fr: { headline, details: local.notes, caveats: [] } },
    };
  }

  const server = window.fetch.bind(window);

  window.fetch = async (url, opt = {}) => {
    url = typeof url === "string" ? url : url.url;
    if (!url.startsWith("/api/")) return server(url, opt);
    const path = url.split("?")[0], m = (opt.method || "GET").toUpperCase();
    let body = {}; try { body = opt.body ? JSON.parse(opt.body) : {}; } catch { }
    let g;

    if (path === "/api/projects") return J({ id: "browser", key: "browser" });
    if (path === "/api/project") return J({ id: "browser", name: "In your browser", private: true,
      compute_budget_s: { used: 0, limit: null }, runs: {}, limits: {} });
    if (path === "/api/limits") return J({ limits: { max_upload_bytes: 0, max_molecules_per_batch: 8,
      max_atoms: 60, max_conformers: 20 } });
    if (path === "/api/protocols") return J([{ id: "pro_browser", name: "Browser GFN2-xTB", version: 1, config: CONFIG }]);
    if (path === "/api/batches") return J(Object.values(S.batches));
    if (path === "/api/examples") return J([
      { key: "diol", label: "propane-1,3-diol", text: "propane-1,3-diol = OCCCO" },
      { key: "aspirin", label: "aspirine", text: "aspirine = CC(=O)Oc1ccccc1C(=O)O" },
      { key: "caffeine", label: "caféine", text: "caféine = Cn1cnc2c1c(=O)n(C)c(=O)n2C" },
    ]);
    if (path === "/api/engines") {
      const cap = A.capabilities();
      return J({ install: { allowed: false, jobs: {} },
        xtb: { available: true, engine: "occjs (WebAssembly, in your browser)", version: "0.9.7",
               methods: ["GFN2-xTB"], solvents: [],
               note: `${cap.lanes} engine instance(s) in parallel on ${cap.cores} cores` },
        search: { builtin: { available: true }, crest: { available: false, reason: "needs the server" } },
        dft: { available: false, reason: "needs the server" },
        ml: { available: false, reason: "needs the server" },
        dock: { available: false, reason: "needs the server" },
        fep: { available: false, reason: "needs the server" },
        fold: { available: false, reason: "needs the server" } });
    }

    if (path === "/api/validate" && m === "POST") {
      const lines = String(body.text || "").split("\n").map(s => s.trim()).filter(Boolean);
      const entries = [];
      for (const line of lines) {
        const e = parseLine(line);
        try { entries.push(await describe(e)); }
        catch (error) {
          entries.push({ name: e.name || e.smiles, format: "smiles", status: "error",
                         issues: [String(error.message || error)], charge: 0, multiplicity: 1,
                         canonical_smiles: null, formula: null, n_atoms: null,
                         n_rotatable_bonds: null, has_input_geometry: false });
        }
      }
      return J({ entries, over_limit: entries.length > 8 });
    }

    if (path === "/api/submissions" && m === "POST") {
      // The interface's two example buttons send a key rather than text. Small molecules here,
      // because every geometry is relaxed with GFN2 in this tab rather than on a server.
      const EXAMPLES = {
        flexible: "propane-1,3-diol = OCCCO",
        batch: "éthanol = CCO\npropane-1,3-diol = OCCCO\naspirine = CC(=O)Oc1ccccc1C(=O)O",
      };
      const text = String(body.example ? EXAMPLES[body.example] || "" : body.text || "").trim();
      if (!text) return J({ detail: "Type a molecule first." }, 400);
      const lines = text.split("\n").map(s => s.trim()).filter(Boolean).slice(0, 8);
      const bid = id("bat");
      const items = [];
      for (const line of lines) {
        const e = parseLine(line);
        const molId = id("mol");
        let info;
        try { info = await describe(e); } catch (error) {
          items.push({ molecule_id: molId, name: e.name || e.smiles, format: "smiles",
                       input_status: "error", info: { name: e.name || e.smiles, issues: [] },
                       status: "blocked", block_reason: String(error.message || error), run: null });
          continue;
        }
        S.molecules[molId] = { id: molId, name: info.name, info, format: "smiles" };
        try {
          const local = await A.conformerSearch(info.canonical_smiles, { max_conformers: 10 });
          const run = toRun(info, local, molId);
          S.runs[run.id] = run;
          items.push({ molecule_id: molId, name: info.name, format: "smiles", input_status: "ok",
                       info, status: "done", run });
        } catch (error) {
          // "blocked" is the word the interface counts, filters and explains; a status of its own
          // would be silently dropped from every count and the failure would read as nothing at all.
          items.push({ molecule_id: molId, name: info.name, format: "smiles", input_status: "ok",
                       info, status: "blocked", block_reason: String(error.message || error), run: null });
        }
      }
      const done = items.filter(i => i.status === "done").length;
      const blocked = items.length - done;
      const batch = { id: bid, question: body.question || "", plan: { workflow: "conformer_search", config: CONFIG },
        source: "browser", is_example: false, created: now(),
        counts: { total: items.length, pending: 0, running: 0, done, blocked, cancelled: 0 },
        molecules: items,
        answer: { headline: done
                    ? `${done} molécule(s) sur ${items.length} terminée(s) dans votre navigateur.`
                    : `Aucune molécule n'a pu être calculée. ${items[0] && items[0].block_reason || ""}`,
                  details: done
                    ? ["Les formes sont classées à l'intérieur de chaque molécule ; les énergies totales de molécules différentes ne sont jamais comparées."]
                    : ["Le moteur n'a pas pu démarrer. Si cette page est ouverte comme artefact, son bac à sable interdit de télécharger le moteur depuis un CDN ; ouvrez la version web du dépôt."],
                  caveats: [] },
        live_browser: true };
      S.batches[bid] = batch;
      return J({ supported: true, batch });
    }

    if ((g = path.match(/^\/api\/batches\/([^/]+)$/))) return S.batches[g[1]] ? J(S.batches[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/molecules\/([^/]+)$/))) return S.molecules[g[1]] ? J(S.molecules[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/runs\/([^/]+)$/)) && m === "GET") return S.runs[g[1]] ? J(S.runs[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/files$/))) return J([]);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/aligned$/))) {
      const run = S.runs[g[1]];
      if (!run) return J({ detail: "not found" }, 404);
      const elements = run.result.symbols;
      const fitted = A.superpose(run.result.conformers.map(c => c.coords_A), elements);
      return J({ conformers: fitted.map((coords_A, i) => ({
        id: run.result.conformers[i].id, coords_A,
        heavy_atom_rmsd_to_best_A: i === 0 ? 0 : +A.rmsdAfterFit(fitted[0], coords_A, elements).toFixed(3),
      })) });
    }

    if ((g = path.match(/^\/api\/runs\/([^/]+)\/job\/adme$/)) && m === "POST") {
      const run = S.runs[g[1]];
      if (!run) return J({ detail: "not found" }, 404);
      try {
        const result = await A.adme(run.molecule.info.canonical_smiles);
        S.adme[g[1]] = result;
        return J({ state: "done", tag: "browser", result });
      } catch (error) { return J({ detail: String(error.message || error) }, 422); }
    }
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/job\/adme\/([^/]+)$/)))
      return S.adme[g[1]] ? J({ state: "done", tag: g[2], result: S.adme[g[1]] }) : J({ state: "none" });

    if (path.match(/^\/api\/runs\/[^/]+\/analysis\//)) return NEEDS_SERVER("This analysis");
    if (path.match(/^\/api\/runs\/[^/]+\/job\//)) return NEEDS_SERVER("This calculation");
    if (path === "/api/sketch/depict") return NEEDS_SERVER("The structure editor");
    if (path === "/api/compare") return NEEDS_SERVER("Comparing runs");
    return NEEDS_SERVER("This endpoint");
  };
})();
