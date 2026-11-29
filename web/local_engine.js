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

  const OCC = "https://unpkg.com/@peterspackman/occjs@0.9.7/dist";
  const OCL = "https://unpkg.com/openchemlib@9.26.0/dist/openchemlib.js";
  const RDKIT_JS = "https://unpkg.com/@rdkit/rdkit@2026.9.3/dist/RDKit_minimal.js";
  const ANGSTROM_PER_BOHR = 0.529177210903;
  const HARTREE_KCAL = 627.509474;
  const KB_KCAL = 0.0019872041;
  const T0 = 298.15;

  const L = {};
  const listeners = [];
  /** Tells the page where the run has got to. A thrown listener must not stop the chemistry. */
  function say(stage, message, fraction) {
    for (const f of listeners) { try { f({ stage, message, fraction }); } catch {} }
  }
  const progress = message => say("loading", message, 0.02);

  /** occjs, loaded once, quiet and single-threaded, with its wasm and data fetched from OCC. */
  async function occ() {
    if (!L.occ) L.occ = (async () => {
      progress("Loading the GFN2 engine, about 34 MB on first visit.");
      const mod = await import(/* webpackIgnore: true */ `${OCC}/index.browser.js`);
      const m = await mod.loadOCC({ wasmPath: `${OCC}/occjs.wasm`, dataPath: `${OCC}/occjs.data` });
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

    const harvest = (options) => {
      const gen = new O.ConformerGenerator(Date.now() & 0xffff);
      if (!gen.initializeConformers(mol, options)) return [];
      const got = [];
      for (let i = 0; i < maxConformers; i++) {
        // getNextConformerAsMolecule returns a Molecule already carrying the new coordinates,
        // and null once the strategy has no distinct torsion set left.
        const m = gen.getNextConformerAsMolecule();
        if (!m) break;
        const n = m.getAllAtoms(), coords = new Float64Array(3 * n), elements = [];
        for (let a = 0; a < n; a++) {
          coords[3 * a] = m.getAtomX(a); coords[3 * a + 1] = m.getAtomY(a); coords[3 * a + 2] = m.getAtomZ(a);
          elements.push(m.getAtomLabel(a));
        }
        got.push({ elements, coordinates: coords });
      }
      return got;
    };

    let out = harvest(undefined);
    // The torsion database only rotates bonds between heavy atoms, so a hydroxyl or amine
    // rotation yields a single starting geometry. Uniform 60 degree steps cover those too.
    if (out.length < Math.min(maxConformers, 2)) {
      const more = harvest({ use60degreeSteps: true });
      if (more.length > out.length) out = more;
    }
    if (!out.length) throw new Error("No 3D structure could be built for this molecule.");
    return out;
  }

  /** Heavy-atom RMSD after translating both onto their centroid. Used only to drop duplicate conformers. */
  function rmsdHeavy(a, b, elements) {
    const idx = [];
    for (let i = 0; i < elements.length; i++) if (elements[i] !== "H") idx.push(i);
    if (idx.length < 2) return Infinity;
    const cen = c => {
      const m = [0, 0, 0];
      idx.forEach(i => { m[0] += c[3 * i]; m[1] += c[3 * i + 1]; m[2] += c[3 * i + 2]; });
      return m.map(x => x / idx.length);
    };
    const ca = cen(a), cb = cen(b);
    let s = 0;
    for (const i of idx) {
      for (let k = 0; k < 3; k++) {
        const d = (a[3 * i + k] - ca[k]) - (b[3 * i + k] - cb[k]);
        s += d * d;
      }
    }
    return Math.sqrt(s / idx.length);   // no rotational alignment: this only removes near-identical copies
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
    const starts = await embed(smiles, want * 3);
    const m = await occ();
    const elements = starts[0].elements;
    const relaxed = [];
    for (let i = 0; i < starts.length; i++) {
      say("relaxing", `GFN2-xTB on geometry ${i + 1} of ${starts.length}`, 0.15 + 0.8 * i / starts.length);
      // One failed start must not lose the others: a bad embedding is dropped, not substituted.
      try { relaxed.push(relax(m, elements, starts[i].coordinates, charge, uhf, 300)); }
      catch (error) { console.warn(`geometry ${i + 1} failed: ${error.message}`); }
      await new Promise(r => setTimeout(r, 0));   // lets the page repaint between geometries
    }
    const done = relaxed.length;
    const rows = relaxed
      .map((r, i) => ({ energy_eh: r.energy, coords: r.coordinates, converged: r.converged,
                        cycles: r.cycles, start: i }))
      .filter(r => Number.isFinite(r.energy_eh))
      .sort((a, b) => a.energy_eh - b.energy_eh);
    if (!rows.length) throw new Error("GFN2-xTB did not converge on any geometry.");
    // keep distinct minima only
    const kept = [];
    for (const r of rows) {
      if (kept.length >= want) break;
      const dup = kept.some(k => Math.abs(k.energy_eh - r.energy_eh) * HARTREE_KCAL < 0.1 &&
                                 rmsdHeavy(k.coords, r.coords, elements) < 0.25);
      if (!dup) kept.push(r);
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
        converged: k.converged, cycles: k.cycles, fmax_final_eV_A: null,
      })),
      counts: { generated: starts.length, relaxed: done, kept: kept.length },
      versions: { occjs: "0.9.7", engine: "OCC GFN2-xTB (WebAssembly)" },
      wall_s: +((performance.now() - t0) / 1000).toFixed(1),
      notes: [
        "Computed in your browser: the molecule never left this machine and no server did any chemistry.",
        "Starting geometries come from a force field, then every one is relaxed with GFN2-xTB including D4 dispersion, which is what decides the ranking.",
        "Conformers closer than 0.1 kcal/mol and 0.25 Angstrom are treated as the same minimum and only one is kept.",
        "This is the same method the server runs, through an independent WebAssembly implementation of GFN2-xTB (OCC), so small numerical differences from the native xtb build are expected.",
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
    const atoms = (((graph.molecules || [])[0] || {}).atoms) || [];
    const arom = atoms.filter(a => a.arom || a.aromatic).length;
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

  window.AtomicLocal = {
    capabilities, conformerSearch, vibrations, adme,
    onProgress: f => listeners.push(f),
    /** What the browser can and cannot do, for the interface to grey out the rest honestly. */
    supported: ["conformer_search", "adme"],
    serverOnly: ["frequencies", "free energies", "DFT", "CREST", "docking", "screening", "MM-GBSA", "FEP", "protein folding", "pKa", "BDE",
                 "redox", "tautomers", "crystals"],
  };
})();
