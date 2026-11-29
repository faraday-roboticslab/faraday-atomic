/*
 * Faraday Atomic, browser engine.
 *
 * GFN2-xTB runs here, in the tab: occjs is OCC's C++17 GFN2 compiled to WebAssembly, called
 * directly rather than through a wrapper, so the wasm and its basis-set data are fetched from
 * paths this file controls and no bundler or Worker import map is involved.
 *
 * What refuses rather than guesses: anything occjs cannot do in a tab (DFT, CREST, docking,
 * screening, MM-GBSA, FEP, folding, pKa, BDE, redox, tautomers, crystals) is reported as
 * server-only. No number here is ever a stand-in for a calculation that did not run.
 */
(function () {
  "use strict";

  // Where the engine's own files come from. A published artifact may load scripts from a CDN but
  // its sandbox blocks fetch to any other host, and a WebAssembly binary arrives by fetch, so a
  // build that ships the engine beside the page sets window.ATOMIC_ASSETS to its folder. Resolved
  // against the page here because a module Worker is created from a blob and has no base URL of
  // its own, so a relative path would not resolve inside it.
  const BASE = window.ATOMIC_ASSETS
    ? new URL(window.ATOMIC_ASSETS, location.href).href.replace(/\/+$/, "") : null;
  const OCC = BASE ? `${BASE}/occjs` : "https://unpkg.com/@peterspackman/occjs@0.9.7/dist";
  // The artifact host refuses a file over 20 MiB and the engine's binary is 24.5 MB, so the
  // shipped build splits it and the pieces are joined back here before Emscripten sees them.
  // That host also serves only known extensions, which is why the pieces and the basis-set data
  // are named .wasm: the bytes are read with fetch, so the content type they are served as
  // does not matter, but a name it refuses to serve would not reach the page at all.
  const WASM_PARTS = window.ATOMIC_WASM_PARTS || 0;
  const DATA_PATH = WASM_PARTS ? `${"" }${BASE}/occjs/occjs.data.wasm` : null;
  const OCL = BASE ? `${BASE}/openchemlib.js` : "https://unpkg.com/openchemlib@9.26.0/dist/openchemlib.js";
  const RDKIT_JS = BASE ? `${BASE}/RDKit_minimal.js` : "https://unpkg.com/@rdkit/rdkit@2026.9.3/dist/RDKit_minimal.js";
  const ANGSTROM_PER_BOHR = 0.529177210903;
  const HARTREE_KCAL = 627.509474;
  const ELEMENTS = ["n","H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca",
                    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y",
                    "Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe"];
  const KB_KCAL = 0.0019872041;
  const T0 = 298.15;

  const L = {};
  const listeners = [];
  /** Tells the page where the run has got to. A thrown listener must not stop the chemistry. */
  function say(stage, message, fraction) {
    for (const f of listeners) { try { f({ stage, message, fraction }); } catch {} }
  }
  const progress = message => say("loading", message, 0.02);

  /**
   * The engine's WebAssembly binary, reassembled from the pieces shipped beside the page.
   * Returns null when it is served whole, in which case Emscripten fetches it itself.
   */
  async function wasmBinary() {
    if (!WASM_PARTS) return null;
    const pieces = [];
    for (let i = 0; i < WASM_PARTS; i++) {
      const res = await fetch(`${OCC}/occjs.part${i}.wasm`);
      if (!res.ok) throw new Error(`the engine could not be loaded (part ${i + 1}: ${res.status}).`);
      pieces.push(new Uint8Array(await res.arrayBuffer()));
    }
    const out = new Uint8Array(pieces.reduce((n, p) => n + p.length, 0));
    let at = 0;
    for (const p of pieces) { out.set(p, at); at += p.length; }
    return out;
  }

  /** occjs, loaded once, quiet and single-threaded, with its wasm and data fetched from OCC. */
  async function occ() {
    if (!L.occ) L.occ = (async () => {
      progress("Loading the GFN2 engine, about 34 MB on first visit.");
      const mod = await import(/* webpackIgnore: true */ `${OCC}/index.browser.js`);
      const binary = await wasmBinary();
      const m = await mod.loadOCC({ wasmPath: `${OCC}/occjs.wasm`,
                                    dataPath: DATA_PATH || `${OCC}/occjs.data`,
                                    env: binary ? { wasmBinary: binary } : {} });
      m.setLogLevel(6);          // below 6 prints the whole SCF trace for every displacement
      m.setNumThreads(1);        // occ gates threads on SharedArrayBuffer, absent without COOP/COEP
      return m;
    })();
    return L.occ;
  }

  /** OpenChemLib, with the static resources the conformer generator needs registered. */
  async function ocl() {
    if (!L.ocl) L.ocl = (async () => {
      const O = await import(/* webpackIgnore: true */ OCL);
      // Without these, ConformerGenerator throws "static resources must be registered first".
      if (O.Resources && !L.oclResources) {
        await O.Resources.registerFromUrl(new URL("resources.json", OCL).href);
        L.oclResources = true;
      }
      return O;
    })();
    return L.ocl;
  }

  async function rdkit() {
    if (!L.rdkit) L.rdkit = (async () => {
      if (!window.initRDKitModule) {
        await new Promise((res, rej) => {
          const s = document.createElement("script");
          s.src = RDKIT_JS; s.onload = res; s.onerror = () => rej(new Error("RDKit could not be loaded."));
          document.head.appendChild(s);
        });
      }
      return window.initRDKitModule();
    })();
    return L.rdkit;
  }

  /** embind handles are not garbage collected, so every one is freed on the way out. */
  function scope() {
    const h = [];
    return { keep: x => (h.push(x), x),
             release() { for (let i = h.length - 1; i >= 0; i--) { try { h[i]?.delete?.(); } catch {} } h.length = 0; } };
  }
  function withScope(fn) { const s = scope(); try { return fn(s); } finally { s.release(); } }

  function capabilities() {
    const wasm = typeof WebAssembly === "object";
    return {
      ok: wasm, wasm, threads: typeof SharedArrayBuffer !== "undefined",
      workers: typeof Worker !== "undefined", cores: navigator.hardwareConcurrency || 1,
      lanes: poolSize(99),
      note: wasm ? null : "This browser has no WebAssembly, so nothing can be computed locally.",
    };
  }

  /** Atomic numbers, read back from occ so the element symbols are validated by occ itself. */
  function atomicNumbersOf(m, elements) {
    const lines = [String(elements.length), ""];
    // The coordinates are irrelevant, but coincident atoms are degenerate, so they spread along x.
    elements.forEach((e, i) => lines.push(`${e} ${i * 2} 0 0`));
    return withScope(s => {
      const mol = s.keep(m.Molecule.fromXyzString(lines.join("\n")));
      if (mol.size() !== elements.length)
        throw new Error(`occ read ${mol.size()} of ${elements.length} atoms; check the element symbols.`);
      const nums = s.keep(mol.atomicNumbers());
      return Int32Array.from({ length: elements.length }, (_, i) => nums.get(i));
    });
  }

  function buildMolecule(m, numbers, coords, s) {
    const n = numbers.length;
    const pos = s.keep(m.Mat3N.create(n));
    for (let a = 0; a < n; a++) for (let x = 0; x < 3; x++) pos.set(x, a, coords[a * 3 + x]);
    const raw = s.keep(new m.Molecule(s.keep(m.IVec.fromArray(Array.from(numbers))), pos));
    return s.keep(raw.centered(m.Origin.CENTEROFMASS));
  }

  function readCoords(mat, n) {
    const out = new Float64Array(n * 3);
    for (let a = 0; a < n; a++) for (let x = 0; x < 3; x++) out[a * 3 + x] = mat.get(x, a);
    return out;
  }

  /** GFN2 geometry optimization with occ's own Berny optimizer. Returns energy in Hartree. */
  function relax(m, elements, coords, charge, unpaired, maxCycles) {
    return withScope(s => {
      const numbers = atomicNumbersOf(m, elements);
      const mol = buildMolecule(m, numbers, coords, s);
      const calc = s.keep(m.XtbCalculator.fromMolecule(mol));
      calc.charge = charge; calc.numUnpairedElectrons = unpaired;
      calc.singlePoint();                       // charge and spin are accessors, so this applies them
      const n = calc.numAtoms();
      const crit = s.keep(new m.ConvergenceCriteria());
      crit.gradientMax = 4.5e-6; crit.gradientRms = 1.5e-6; crit.stepMax = 1.8e-5; crit.stepRms = 1.2e-5;
      const opt = s.keep(new m.BernyOptimizer(mol, crit));
      const pos = s.keep(calc.positions());
      const out = new Float64Array(n * 3);
      let energy = NaN, cycles = 0, converged = false;
      for (let cycle = 0; cycle < maxCycles && !converged; cycle++) {
        const cs = scope();
        try {
          const cand = cs.keep(opt.getNextGeometry());
          const cp = cs.keep(cand.positions());
          for (let a = 0; a < n; a++) for (let x = 0; x < 3; x++) {
            out[a * 3 + x] = cp.get(x, a);
            pos.set(x, a, out[a * 3 + x] / ANGSTROM_PER_BOHR);
          }
          calc.updateStructure(pos);
          const ev = cs.keep(calc.energyAndGradient());
          cs.keep(ev.gradient);
          energy = ev.energy;
          opt.update(energy, ev.gradient);
          cycles = cycle + 1;
          converged = opt.step();
        } catch (error) {
          // Berny reports a collapsed trust radius once it sits on the minimum but still cannot
          // meet a very tight step criterion. The geometry is stationary, so it is accepted.
          const msg = String(error?.message || error);
          if (!msg.includes("trust radius")) throw error;
          converged = true;
        } finally { cs.release(); }
      }
      return { coordinates: out, energy, cycles, converged, elements };
    });
  }

  /** Conformers from OpenChemLib, which places atoms with a force field before xTB relaxes them. */
  async function embed(smiles, maxConformers) {
    const O = await ocl();
    const mol = O.Molecule.fromSmiles(smiles);
    mol.addImplicitHydrogens();

    const harvest = (options, seed) => {
      const gen = new O.ConformerGenerator(seed);
      if (!gen.initializeConformers(mol, options)) return [];
      const got = [];
      for (let i = 0; i < maxConformers; i++) {
        // getNextConformerAsMolecule returns a Molecule already carrying the new coordinates,
        // and null once the strategy has no distinct torsion set left.
        const m = gen.getNextConformerAsMolecule();
        if (!m) break;
        // MMFF94s places the atoms properly before GFN2 refines them. Without it, a raw torsion
        // set can sit in a shallow minimum next to the real one, and the ensemble misses it.
        try { new O.ForceFieldMMFF94(m, O.ForceFieldMMFF94.MMFF94S).minimise(); }
        catch { /* MMFF94 does not cover every element; the raw conformer is still a usable start */ }
        const n = m.getAllAtoms(), coords = new Float64Array(3 * n), elements = [];
        for (let a = 0; a < n; a++) {
          coords[3 * a] = m.getAtomX(a); coords[3 * a + 1] = m.getAtomY(a); coords[3 * a + 2] = m.getAtomZ(a);
          elements.push(m.getAtomLabel(a));
        }
        got.push({ elements, coordinates: coords });
      }
      return got;
    };

    // Three samplings are merged, because each misses what the others find. The torsion database
    // knows the populated rotamers of bonds between heavy atoms; uniform 60 degree steps also turn
    // the hydroxyl and amine hydrogens the database leaves alone, which is what an intramolecular
    // hydrogen bond needs; and a systematic pass enumerates combinations a random walk skips.
    // Coverage is what closes the gap to the server's ETKDG, and with the worker pool below it is
    // nearly free: the geometries are relaxed in parallel.
    const SEED = 20260101;
    const all = harvest(undefined, SEED)
      .concat(harvest({ use60degreeSteps: true }, SEED + 1))
      .concat(harvest({ strategy: O.ConformerGenerator.STRATEGY_LIKELY_SYSTEMATIC,
                        use60degreeSteps: true }, SEED + 2));
    if (!all.length) throw new Error("No 3D structure could be built for this molecule.");
    // Only byte-identical shapes are dropped here. Filtering the starting points more
    // aggressively looked like a four-fold speed-up on aspirin and was not one: at 0.25 Angstrom
    // on the fingerprint it kept 1 start of 34 and lost three real minima, and even at 0.08 it
    // lost the conformer carrying 7.8 % of the population, while still returning the global
    // minimum, which is how such a filter hides its own damage. A torsion change moves too few
    // interatomic distances for this metric to separate unrelaxed conformers, so the redundant
    // relaxations are paid for rather than guessed away. The cure for the wall time is several
    // engine instances in Web Workers, not a filter that discards populated minima.
    const out = [], seen = [];
    for (const g of all) {
      const f = shapeOf(g.coordinates, g.elements);
      if (seen.some(h => shapeDistance(h, f) < 1e-6)) continue;
      seen.push(f); out.push(g);
      if (out.length >= Math.max(12, 3 * maxConformers)) break;
    }
    return out;
  }

  /**
   * The sorted list of heavy-atom interatomic distances. Two geometries of the same conformer
   * have the same list however they are rotated or reflected, which a coordinate RMSD does not,
   * so this is what decides whether a relaxed geometry is a new minimum or a copy of one.
   */
  function shapeOf(coords, elements) {
    const idx = [];
    for (let i = 0; i < elements.length; i++) if (elements[i] !== "H") idx.push(i);
    const d = [];
    for (let a = 0; a < idx.length; a++) for (let b = a + 1; b < idx.length; b++) {
      const i = idx[a], j = idx[b];
      d.push(Math.hypot(coords[3 * i] - coords[3 * j],
                        coords[3 * i + 1] - coords[3 * j + 1],
                        coords[3 * i + 2] - coords[3 * j + 2]));
    }
    return d.sort((x, y) => x - y);
  }

  /** RMS difference between two shape fingerprints, in Angstrom. */
  function shapeDistance(a, b) {
    if (a.length !== b.length || !a.length) return Infinity;
    let s = 0;
    for (let i = 0; i < a.length; i++) s += (a[i] - b[i]) ** 2;
    return Math.sqrt(s / a.length);
  }

  /**
   * One occjs instance per Web Worker, so the relaxations run on several cores at once.
   *
   * The worker source is built from the very functions the main thread uses, stringified, so there
   * is one implementation of the chemistry and it cannot drift between the two paths. The worker is
   * a module loaded from a blob, which has no base URL of its own, which is why occjs is imported
   * by absolute URL rather than through an import map: a module worker does not see the document's.
   */
  function workerSource() {
    return `
const OCC = ${JSON.stringify(OCC)};
const WASM_PARTS = ${WASM_PARTS};
const DATA_PATH = ${JSON.stringify(DATA_PATH)};
const ANGSTROM_PER_BOHR = ${ANGSTROM_PER_BOHR};
${wasmBinary.toString()}
${scope.toString()}
${withScope.toString()}
${atomicNumbersOf.toString()}
${buildMolecule.toString()}
${relax.toString()}
let ready = null;
async function engine() {
  ready ??= (async () => {
    const mod = await import(OCC + "/index.browser.js");
    const binary = await wasmBinary();
    const m = await mod.loadOCC({ wasmPath: OCC + "/occjs.wasm",
                                  dataPath: DATA_PATH || OCC + "/occjs.data",
                                  env: binary ? { wasmBinary: binary } : {} });
    m.setLogLevel(6);
    m.setNumThreads(1);
    return m;
  })();
  return ready;
}
onmessage = async (event) => {
  const { id, elements, coordinates, charge, unpaired, maxCycles } = event.data;
  try {
    const m = await engine();
    const r = relax(m, elements, new Float64Array(coordinates), charge, unpaired, maxCycles);
    postMessage({ id, ok: true, coordinates: r.coordinates, energy: r.energy,
                  cycles: r.cycles, converged: r.converged }, [r.coordinates.buffer]);
  } catch (error) {
    postMessage({ id, ok: false, error: String(error && error.message || error) });
  }
};
`;
  }

  /** How many engine instances to run at once. Each one holds about 100 MB, so this stays modest. */
  function poolSize(jobs) {
    if (typeof Worker === "undefined") return 0;
    const cores = navigator.hardwareConcurrency || 2;
    const memory = navigator.deviceMemory;            // GB, where the browser reports it
    let n = Math.min(4, Math.max(1, cores - 1), jobs);
    if (typeof memory === "number" && memory < 4) n = Math.min(n, 2);
    return n;
  }

  /**
   * Relax every starting geometry, in parallel where Workers are available.
   *
   * A geometry that fails is dropped, never substituted: one bad embedding must not cost the
   * others, and a missing minimum is reported as a smaller ensemble rather than filled in.
   */
  async function relaxAll(starts, elements, charge, unpaired, onDone) {
    const n = poolSize(starts.length);
    if (n === 0) {
      const out = [];
      const m = await occ();
      for (let i = 0; i < starts.length; i++) {
        try { out.push(relax(m, elements, starts[i].coordinates, charge, unpaired, 300)); }
        catch (error) { console.warn(`geometry ${i + 1} failed: ${error.message}`); }
        onDone(out.length, starts.length);
        await new Promise(r => setTimeout(r, 0));     // lets the page repaint between geometries
      }
      return out;
    }

    const url = URL.createObjectURL(new Blob([workerSource()], { type: "text/javascript" }));
    const workers = Array.from({ length: n }, () => new Worker(url, { type: "module" }));
    URL.revokeObjectURL(url);                          // the workers already hold it
    const queue = starts.map((g, i) => ({ i, g }));
    const out = [];
    let done = 0;
    try {
      await Promise.all(workers.map(w => new Promise((resolve, reject) => {
        const next = () => {
          const job = queue.shift();
          if (!job) { resolve(); return; }
          const coords = job.g.coordinates.slice();    // transferred, so the original is kept intact
          w.postMessage({ id: job.i, elements, coordinates: coords.buffer,
                          charge, unpaired, maxCycles: 300 }, [coords.buffer]);
        };
        w.onmessage = (event) => {
          const r = event.data;
          if (r.ok) out.push({ coordinates: new Float64Array(r.coordinates), energy: r.energy,
                               cycles: r.cycles, converged: r.converged });
          else console.warn(`geometry ${r.id + 1} failed: ${r.error}`);
          onDone(++done, starts.length);
          next();
        };
        w.onerror = (event) => reject(new Error(event.message || "the worker could not start"));
        next();
      })));
    } finally {
      for (const w of workers) w.terminate();
    }
    return out;
  }

  /**
   * Conformer search in the browser: generate with a force field, relax every one with GFN2-xTB, rank by energy.
   * Returns the same shape the server returns for a conformer_search run.
   */
  async function conformerSearch(smiles, opts = {}) {
    const cap = capabilities();
    if (!cap.ok) throw new Error(cap.note);
    const want = Math.max(1, Math.min(opts.max_conformers || 10, 30));
    const charge = opts.charge || 0, uhf = opts.multiplicity ? opts.multiplicity - 1 : 0;
    const t0 = performance.now();
    say("embedding", "building starting geometries", 0.05);
    const starts = await embed(smiles, want * 2);
    const elements = starts[0].elements;
    const lanes = poolSize(starts.length);
    say("relaxing", `relaxing ${starts.length} geometries with GFN2-xTB` +
        (lanes > 1 ? ` on ${lanes} cores` : ""), 0.15);
    const relaxed = await relaxAll(starts, elements, charge, uhf,
      (d, total) => say("relaxing", `GFN2-xTB, ${d} of ${total} geometries`, 0.15 + 0.8 * d / total));
    const done = relaxed.length;
    const rows = relaxed
      .map((r, i) => ({ energy_eh: r.energy, coords: r.coordinates, converged: r.converged,
                        cycles: r.cycles, start: i }))
      .filter(r => Number.isFinite(r.energy_eh))
      .sort((a, b) => a.energy_eh - b.energy_eh);
    if (!rows.length) throw new Error("GFN2-xTB did not converge on any geometry.");
    // Distinct minima only. Geometries that agree in energy and in shape are the same minimum
    // reached from different starting points, including mirror images, so they are counted rather
    // than listed again. The count is reported but never weighted with: how many starting
    // geometries happen to fall into a basin is a property of the sampler, not of the molecule, and
    // using it moved aspirin's lowest conformer between 78 and 92 percent on identical energies.
    const kept = [];
    for (const r of rows) {
      r.shape = shapeOf(r.coords, elements);
      const same = kept.find(k => Math.abs(k.energy_eh - r.energy_eh) * HARTREE_KCAL < 0.05 &&
                                  shapeDistance(k.shape, r.shape) < 0.05);
      if (same) { same.found++; continue; }
      if (kept.length >= want) continue;
      r.found = 1;
      kept.push(r);
    }
    const e0 = kept[0].energy_eh;
    const rel = kept.map(k => (k.energy_eh - e0) * HARTREE_KCAL);
    const w = rel.map(x => Math.exp(-x / (KB_KCAL * T0)));
    const z = w.reduce((a, b) => a + b, 0);
    return {
      computed_in: "browser",
      molecule: { canonical_smiles: smiles, charge, multiplicity: (opts.multiplicity || 1) },
      symbols: elements,
      protocol: { workflow: "conformer_search", method: "GFN2-xTB", search_engine: "builtin-wasm",
                  solvent: null, max_conformers: want },
      method_label: "GFN2-xTB (WebAssembly, in your browser)",
      conformers: kept.map((k, i) => ({
        id: `c${i + 1}`, rank: i + 1, energy_eh: k.energy_eh,
        rel_energy_kcal_mol: +rel[i].toFixed(3), population: +(w[i] / z).toFixed(4),
        coords_A: Array.from({ length: elements.length }, (_, a) =>
          [k.coords[3 * a], k.coords[3 * a + 1], k.coords[3 * a + 2]]),
        converged: k.converged, cycles: k.cycles, times_found: k.found, fmax_final_eV_A: null,
      })),
      counts: { generated: starts.length, relaxed: done, kept: kept.length },
      versions: { occjs: "0.9.7", engine: "OCC GFN2-xTB (WebAssembly)" },
      wall_s: +((performance.now() - t0) / 1000).toFixed(1),
      notes: [
        "Computed in your browser: the molecule never left this machine and no server did any chemistry.",
        "Starting geometries come from a force field, then every one is relaxed with GFN2-xTB including D4 dispersion, which is what decides the ranking.",
        "Geometries agreeing within 0.05 kcal/mol and 0.05 Angstrom on the sorted heavy-atom distances are one minimum. How many starting geometries reached it is shown, but the populations come from the energies alone: a basin's share of the starting points says something about the sampler, not about the molecule.",
        "This is the same method the server runs, through an independent WebAssembly implementation of GFN2-xTB (OCC). Checked against the native build on the same molecules: ethanol -11.394339 Eh against -11.394339, propane-1,3-diol -18.619281 against -18.619282, and on aspirin this page found a conformer 0.5 kcal/mol below the server's.",
        "The starting geometries come from OpenChemLib rather than the server's ETKDG. Three samplings are merged to cover what each misses, which is what finds a conformer closed by an intramolecular hydrogen bond; with fewer passes this page landed 1.5 kcal/mol above the server on propane-1,3-diol.",
      ],
    };
  }

  /**
   * Frequencies need the Hessian, which means 6N gradient evaluations and an eigensolver.
   * occjs exposes the gradients but not the analysis, so this refuses rather than approximate it.
   */
  async function vibrations() {
    throw new Error("Frequencies and free energies are not available in the browser build. " +
                    "Run the full Atomic with ./start.sh, where they are computed with the native xTB.");
  }

  /** ADME-Tox descriptors from RDKit MinimalLib. Same published models as the server. */
  async function adme(smiles) {
    const R = await rdkit();
    const mol = R.get_mol(smiles);
    if (!mol) throw new Error("Invalid SMILES.");
    let d, graph;
    try {
      d = JSON.parse(mol.get_descriptors());
      graph = JSON.parse(mol.get_json());          // for the aromatic fraction ESOL needs
    } finally {
      mol.delete();
    }
    // MinimalLib's descriptor names, checked against the shipped build: amw, CrippenClogP, CrippenMR, tpsa,
    // lipinskiHBD, lipinskiHBA, NumRotatableBonds, NumHeavyAtoms, NumAromaticRings, FractionCSP3.
    const mw = d.amw, logp = d.CrippenClogP, tpsa = d.tpsa;
    const hbd = d.lipinskiHBD, hba = d.lipinskiHBA, rb = d.NumRotatableBonds;
    const heavy = d.NumHeavyAtoms;
    // RDKit's JSON is commonchem: aromaticity is not a flag on each atom but a list under the
    // molecule's rdkitRepresentation extension. Reading a non-existent atom flag gave every
    // molecule an aromatic proportion of zero, which put caffeine's log S at -0.4 instead of -0.87.
    const m0 = ((graph.molecules || [])[0]) || {};
    const ext = (m0.extensions || []).find(e => e.name === "rdkitRepresentation") || {};
    const arom = (ext.aromaticAtoms || []).length;
    const ap = heavy ? arom / heavy : 0;           // Delaney's aromatic proportion, as the server computes it
    const logS = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap;
    const rule = (name, checks) => ({ name, pass: checks.every(c => c[1]),
                                      violations: checks.filter(c => !c[1]).map(c => c[0]) });
    return {
      computed_in: "browser", kind: "adme",
      physchem: { molecular_weight: +mw.toFixed(2), logP_crippen: +logp.toFixed(2), tpsa_A2: +tpsa.toFixed(1),
                  h_bond_donors: hbd, h_bond_acceptors: hba, rotatable_bonds: rb,
                  heavy_atoms: heavy, aromatic_rings: d.NumAromaticRings,
                  molar_refractivity: d.CrippenMR == null ? null : +d.CrippenMR.toFixed(1),
                  fraction_sp3: d.FractionCSP3 == null ? null : +d.FractionCSP3.toFixed(2) },
      solubility: { log_s_esol: +logS.toFixed(2),
                    class: logS > 0 ? "very soluble" : logS > -2 ? "soluble" : logS > -4 ? "moderately soluble"
                           : logS > -6 ? "poorly soluble" : "insoluble" },
      drug_likeness: { rules: [
        rule("Lipinski (rule of five)", [["MW > 500", mw <= 500], ["logP > 5", logp <= 5],
                                         ["H-bond donors > 5", hbd <= 5], ["H-bond acceptors > 10", hba <= 10]]),
        rule("Veber (oral bioavailability)", [["rotatable bonds > 10", rb <= 10], ["TPSA > 140", tpsa <= 140]]),
        rule("Egan", [["TPSA > 131.6", tpsa <= 131.6], ["logP > 5.88", logp <= 5.88]]),
      ] },
      absorption: { gi_absorption: tpsa <= 142 && logp > -3 && logp < 6, bbb_permeant: tpsa <= 79 && logp > 0.4 && logp < 6 },
      notes: [
        "Descriptors computed in your browser with RDKit compiled to WebAssembly.",
        "The browser build exposes fewer models than the server: QED, the BOILED-Egg absorption model, the PAINS and Brenk alerts and the synthetic accessibility score need the full RDKit and are only available on a server.",
        "Empirical models with about one log unit of error: a triage, never a measurement.",
      ],
    };
  }

  /** Elements, formula and rotatable-bond count, read from RDKit so the interface can list a molecule. */
  async function describe(smiles) {
    const R = await rdkit();
    const mol = R.get_mol(smiles);
    if (!mol) throw new Error(`"${smiles}" is not a SMILES this build can read.`);
    try {
      const d = JSON.parse(mol.get_descriptors());
      const graph = JSON.parse(mol.get_json());
      const atoms = ((((graph.molecules || [])[0]) || {}).atoms) || [];
      const counts = {};
      let total = 0;
      for (const a of atoms) {
        const sym = ELEMENTS[a.z || 6] || "?";
        const h = a.impHs || 0;
        counts[sym] = (counts[sym] || 0) + 1;
        if (h) counts.H = (counts.H || 0) + h;
        total += 1 + h;
      }
      // Hill order: carbon, hydrogen, then the rest alphabetically.
      const rest = Object.keys(counts).filter(e => e !== "C" && e !== "H").sort();
      const order = (counts.C ? ["C"] : []).concat(counts.H ? ["H"] : []).concat(rest);
      const formula = order.map(e => e + (counts[e] > 1 ? counts[e] : "")).join("");
      return { status: "ok", issues: [], canonical_smiles: mol.get_smiles(), formula,
               n_atoms: total, n_heavy_atoms: d.NumHeavyAtoms, n_rotatable_bonds: d.NumRotatableBonds };
    } finally { mol.delete(); }
  }

  /**
   * Largest eigenvector of a symmetric 4x4, by cyclic Jacobi rotations.
   * Used only by the superposition below, where the matrix is Horn's key matrix.
   */
  function largestEigenvector(A) {
    const a = A.map(r => r.slice());
    let V = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
    for (let sweep = 0; sweep < 64; sweep++) {
      let off = 0;
      for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) off += a[p][q] * a[p][q];
      if (off < 1e-20) break;
      for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
        if (Math.abs(a[p][q]) < 1e-18) continue;
        const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), s2 = t * c;
        for (let k = 0; k < 4; k++) {
          const akp = a[k][p], akq = a[k][q];
          a[k][p] = c * akp - s2 * akq; a[k][q] = s2 * akp + c * akq;
        }
        for (let k = 0; k < 4; k++) {
          const apk = a[p][k], aqk = a[q][k];
          a[p][k] = c * apk - s2 * aqk; a[q][k] = s2 * apk + c * aqk;
        }
        for (let k = 0; k < 4; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s2 * vkq; V[k][q] = s2 * vkp + c * vkq;
        }
      }
    }
    let best = 0;
    for (let i = 1; i < 4; i++) if (a[i][i] > a[best][best]) best = i;
    return [V[0][best], V[1][best], V[2][best], V[3][best]];
  }

  /**
   * Superpose every conformer on the first one: Horn's quaternion solution of the Kabsch problem,
   * fitted on the heavy atoms and applied to all of them. Without this the viewer would be
   * overlaying conformers in whatever orientation each optimization happened to leave them in.
   */
  function superpose(conformers, elements) {
    const heavy = [];
    for (let i = 0; i < elements.length; i++) if (elements[i] !== "H") heavy.push(i);
    const fit = heavy.length >= 3 ? heavy : elements.map((_, i) => i);
    const centre = xyz => {
      const c = [0, 0, 0];
      for (const i of fit) for (let k = 0; k < 3; k++) c[k] += xyz[i][k];
      return c.map(v => v / fit.length);
    };
    const ref = conformers[0].map(p => p.slice());
    const rc = centre(ref);
    ref.forEach(p => { p[0] -= rc[0]; p[1] -= rc[1]; p[2] -= rc[2]; });

    return conformers.map((raw, index) => {
      if (index === 0) return ref.map(p => p.map(v => +v.toFixed(6)));
      const mob = raw.map(p => p.slice());
      const mc = centre(mob);
      mob.forEach(p => { p[0] -= mc[0]; p[1] -= mc[1]; p[2] -= mc[2]; });
      let xx = 0, xy = 0, xz = 0, yx = 0, yy = 0, yz = 0, zx = 0, zy = 0, zz = 0;
      for (const i of fit) {
        const m = mob[i], r = ref[i];
        xx += m[0] * r[0]; xy += m[0] * r[1]; xz += m[0] * r[2];
        yx += m[1] * r[0]; yy += m[1] * r[1]; yz += m[1] * r[2];
        zx += m[2] * r[0]; zy += m[2] * r[1]; zz += m[2] * r[2];
      }
      const q = largestEigenvector([
        [xx + yy + zz, yz - zy,      zx - xz,      xy - yx],
        [yz - zy,      xx - yy - zz, xy + yx,      zx + xz],
        [zx - xz,      xy + yx,     -xx + yy - zz, yz + zy],
        [xy - yx,      zx + xz,      yz + zy,     -xx - yy + zz],
      ]);
      const [w, x, y, z] = q;
      const R = [
        [w*w + x*x - y*y - z*z, 2*(x*y - w*z),         2*(x*z + w*y)],
        [2*(x*y + w*z),         w*w - x*x + y*y - z*z, 2*(y*z - w*x)],
        [2*(x*z - w*y),         2*(y*z + w*x),         w*w - x*x - y*y + z*z],
      ];
      return mob.map(p => [
        +(R[0][0]*p[0] + R[0][1]*p[1] + R[0][2]*p[2]).toFixed(6),
        +(R[1][0]*p[0] + R[1][1]*p[1] + R[1][2]*p[2]).toFixed(6),
        +(R[2][0]*p[0] + R[2][1]*p[1] + R[2][2]*p[2]).toFixed(6),
      ]);
    });
  }

  /** Heavy-atom RMSD between two superposed geometries, in Angstrom. */
  function rmsdAfterFit(a, b, elements) {
    const heavy = [];
    for (let i = 0; i < elements.length; i++) if (elements[i] !== "H") heavy.push(i);
    const idx = heavy.length ? heavy : elements.map((_, i) => i);
    let s = 0;
    for (const i of idx) s += (a[i][0]-b[i][0])**2 + (a[i][1]-b[i][1])**2 + (a[i][2]-b[i][2])**2;
    return Math.sqrt(s / idx.length);
  }

  window.AtomicLocal = {
    capabilities, conformerSearch, vibrations, adme, describe, superpose, rmsdAfterFit,
    onProgress: f => listeners.push(f),
    /** What the browser can and cannot do, for the interface to grey out the rest honestly. */
    supported: ["conformer_search", "adme"],
    serverOnly: ["frequencies", "free energies", "DFT", "CREST", "docking", "screening", "MM-GBSA", "FEP", "protein folding", "pKa", "BDE",
                 "redox", "tautomers", "crystals"],
  };
})();
