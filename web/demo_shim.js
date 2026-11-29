/* Demo mode: serves PRECOMPUTED results (captured from a real run of the server) through the same API paths. */
(function () {
  const D = window.ATOMIC_DEMO; if (!D) return;
  // Persistent notice: this page replays results precomputed with GFN2-xTB, it does not compute anything.
  const bar = () => {
    if (document.getElementById("demo-banner")) return;
    const b = document.createElement("div"); b.id = "demo-banner";
    b.style.cssText = "position:sticky;top:0;z-index:9999;background:#fff3cd;color:#664d03;border-bottom:1px solid #e0c36a;padding:6px 12px;font:13px/1.4 system-ui,sans-serif;text-align:center";
    b.textContent = "DÉMO : résultats PRÉCALCULÉS (GFN2-xTB) sur des molécules d'exemple, aucun calcul n'est lancé dans cette page. Pour calculer vos propres molécules : ./start.sh (serveur complet) ou local.html (calcul réel dans le navigateur).";
    document.body.prepend(b);
  };
  if (document.body) bar(); else document.addEventListener("DOMContentLoaded", bar);
  const J = (o, status = 200) => new Response(JSON.stringify(o), { status, headers: { "content-type": "application/json" } });
  const NO = () => J({ detail: "Demo mode: this action needs the live server (./start.sh)." }, 403);
  const OOS = [[/pka|acidity|protonat/i, "pka"], [/dock|binding|affinity|protein|ligand/i, "dock"], [/reaction|barrier|transition|mechanism/i, "reaction"], [/solub|solvation|logp|toxic/i, "solub"], [/\bnmr\b|\buv\b|excited/i, "nmr"]];
  const SUP = /conform|shape|form\b|forms\b|formes?|stable|stabilit|geometr|minim|optimi|3d|structure|vibrat|frequenc|\bir\b|spectr/i;
  window.fetch = async (url, opt = {}) => {
    url = typeof url === "string" ? url : url.url;
    const path = url.split("?")[0], qs = new URLSearchParams(url.split("?")[1] || ""), m = (opt.method || "GET").toUpperCase();
    let body = {}; try { body = opt.body ? JSON.parse(opt.body) : {}; } catch (e) { }
    let g;
    if (path === "/api/projects") return J({ id: "demo", key: "demo" });
    if (path === "/api/project") return J({ id: "demo", name: "Demo project", private: true, compute_budget_s: { used: D.budget_used, limit: 3600 }, runs: {}, limits: {} });
    if (path === "/api/examples") return J(D.examples);
    if (path === "/api/limits") return J(D.limits);
    if (path === "/api/engines") return J(D.engines);
    if (path === "/api/sketch/depict") { const mb = (D.sketch || {})[(body.smiles || "").trim()]; return mb ? J({ molblock: mb }) : J({ detail: "Demo mode: only the demo molecules can be reopened in the editor." }, 422); }
    if (path === "/api/protocols") return J(D.protocols);
    if (path === "/api/batches") return J(D.batch_list);
    if (path === "/api/validate") return J((body.text || "").trim() === D.sample_text.trim() ? D.validate : { entries: [], over_limit: false });
    if (path === "/api/submissions" && m === "POST") {
      const q = body.question || "";
      if (q && !SUP.test(q)) { for (const [re, k] of OOS) if (re.test(q)) return J({ supported: false, message: D.scope[k] }); }
      if (body.example === "flexible") return J({ supported: true, batch: D.batches[D.flex_id] });
      if (body.example === "batch") return J({ supported: true, batch: D.batches[D.batch_id] });
      const t = (body.text || "").trim();
      if (t === D.sample_text.trim()) return J({ supported: true, batch: D.batches[D.batch_id] });
      if (t === D.flex_text.trim()) return J({ supported: true, batch: D.batches[D.flex_id] });
      return J({ detail: "Demo mode: only the sample structures are replayed here. Run ./start.sh to compute your own." }, 400);
    }
    if ((g = path.match(/^\/api\/batches\/([^/]+)$/))) return D.batches[g[1]] ? J(D.batches[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/molecules\/([^/]+)$/))) return D.molecules[g[1]] ? J(D.molecules[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/aligned$/))) return J(D.aligned[g[1]]);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/files$/))) return J(D.files_list[g[1]] || []);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/files\/(.+)$/))) { const t = ((D.files[g[1]] || {})[decodeURIComponent(g[2])]); return new Response(t || "(this raw file is not embedded in the demo; it is on disk when you run the server)", { headers: { "content-type": "text/plain" } }); }
    if ((g = path.match(/^\/api\/runs\/([^/]+)$/)) && m === "GET") return D.runs[g[1]] ? J(D.runs[g[1]]) : J({ detail: "not found" }, 404);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/analysis\/(thermo|charges|reactivity|rotatable|scan)$/))) {
      const an = (D.analysis || {})[g[1]]; if (!an) return J({ detail: "Demo mode: analyses are precomputed for the xTB results only." }, 422);
      if (g[2] === "scan") { const k = (body.atoms || []).join("-") + "_" + Math.round(body.step || 15), sc = an.scans[k]; return sc ? J(sc) : J({ detail: "Demo mode: this scan is not precomputed." }, 422); }
      return an[g[2]] ? J(an[g[2]]) : J({ detail: "Demo mode: not precomputed." }, 422);
    }
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/analysis\/orbital$/))) {
      const an = (D.analysis || {})[g[1]], o = an && an["orbital_" + qs.get("which")];
      return o && +(qs.get("conf") || 0) === 0 ? J(o) : J({ detail: "Demo mode: orbital surfaces are precomputed for the most stable form (form 1) of the xTB results." }, 422);
    }
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/inputs\.zip$/)) && qs.get("preview")) { const t = ((D.analysis || {})[g[1]] || { inputs: {} }).inputs[qs.get("program")]; return new Response((t || "") + "\n(demo: preview of form 1 with the default options PBE0 / def2-SVP / single point; the live server applies your choices)", { headers: { "content-type": "text/plain" } }); }
    if (path === "/api/compare") return J(D.compare);
    // background jobs: the demo replays the real ones captured at build time, and says so for anything else
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/job\/(dft_opt|ml|pka|dock|tautomers|bde|redox|screen|adme)$/)) && m === "POST") {
      const j = ((D.jobs || {})[g[1]] || {})[g[2]];
      if (!j) return J({ detail: "Demo mode: this calculation is precomputed only for the molecules shown here. Run ./start.sh to compute your own." }, 422);
      if (g[2] === "dft_opt" && (body.conf || 0) !== 0) return J({ detail: "Demo mode: the DFT optimisation is precomputed for the most stable form (form 1)." }, 422);
      if (g[2] === "dft_opt" && (body.functional !== "PBE0" || body.basis !== "def2-SVP" || body.dispersion !== "d3bj"))
        return J({ detail: "Demo mode: the precomputed DFT optimisation uses PBE0-D3(BJ)/def2-SVP. The live server runs the options you pick." }, 422);
      if (g[2] === "dock" && body.receptor_text) return J({ detail: "Demo mode: your own receptor can only be docked by the live server." }, 422);
      if (g[2] === "screen") return J({ state: "done", tag: j.tag, result: j.result, demo_note: 1 });
      return J({ state: "done", tag: j.tag, result: j.result });
    }
    // the free energy and folding jobs need a real server with their engines installed
    if (path.match(/^\/api\/runs\/[^/]+\/job\/(mmgbsa|hydration|abfe|rbfe|fold)/) && m === "POST")
      return J({ detail: "Demo mode: free energy and protein folding need the live server with those engines installed. Run ./start.sh." }, 422);
    if ((g = path.match(/^\/api\/runs\/([^/]+)\/job\/(dft_opt|ml|pka|dock|tautomers|bde|redox|screen|adme)\/([^/]+)$/))) {
      const j = ((D.jobs || {})[g[1]] || {})[g[2]];
      return j ? J({ state: "done", tag: g[3], result: j.result }) : J({ state: "none" });
    }
    return NO();
  };
  // downloads are rebuilt in the browser from the embedded real results
  document.addEventListener("click", e => {
    const a = e.target.closest("a[download], a[href*='/api/']"); if (!a) return;
    const href = a.getAttribute("href") || ""; if (!href.startsWith("/api/")) return;
    e.preventDefault(); e.stopPropagation();
    const path = href.split("?")[0], qs = new URLSearchParams(href.split("?")[1] || ""); let g, name, data;
    if ((g = path.match(/^\/api\/batches\/([^/]+)\/export\.csv$/))) { name = "atomic_demo.csv"; data = D.csv[g[1]]; }
    else if ((g = path.match(/^\/api\/batches\/([^/]+)\/export\.json$/))) { name = "atomic_demo.json"; data = JSON.stringify({ demo: true, batch: D.batches[g[1]] }, null, 1); }
    else if ((g = path.match(/^\/api\/runs\/([^/]+)\/geometry$/)) && (qs.get("fmt") || "xyz") === "xyz") {
      const r = D.runs[g[1]].result, c = r.conformers[+qs.get("conf") || 0];
      name = `${D.runs[g[1]].molecule.name}_${c.rank + 1}.xyz`;
      data = `${r.symbols.length}\nrank=${c.rank + 1} E=${c.energy_eh.toFixed(10)} Eh rel=${c.rel_energy_kcal_mol.toFixed(4)} kcal/mol ${r.protocol.method}\n` + r.symbols.map((s, i) => `${s.padEnd(2)} ${c.coords_A[i].map(v => v.toFixed(8)).join(" ")}`).join("\n") + "\n";
    } else if ((g = path.match(/^\/api\/runs\/([^/]+)\/files\/(.+)$/))) { name = decodeURIComponent(g[2]); data = (D.files[g[1]] || {})[name]; }
    if (data == null) { const t = document.getElementById("toast"); t.textContent = "Demo mode: this export (SDF, zip bundle) is produced by the live server."; t.hidden = false; setTimeout(() => t.hidden = true, 4000); return; }
    const url = URL.createObjectURL(new Blob([data], { type: "text/plain" })); const l = document.createElement("a"); l.href = url; l.download = name; document.body.appendChild(l); l.click(); l.remove();
  }, true);
  window.addEventListener("DOMContentLoaded", () => {
    const b = document.createElement("div"); b.id = "demo-banner";
    b.textContent = "Demo mode: this page replays results precomputed with xTB. Live import and calculation need the server (./start.sh).";
    b.style.cssText = "background:#fff7e6;color:#5f4300;padding:6px 16px;font-size:12.5px;border-bottom:1px solid #f1d9a1;flex:0 0 auto";
    document.getElementById("top").after(b);
  });
})();
