/* Faraday Atomic, browser engine.
 *
 * Runs the core of Atomic on the visitor's own machine, with no server doing any chemistry. Two WebAssembly
 * libraries do the work, both fetched from a CDN on first use and then kept in the browser cache:
 *
 *   xtb-wasm      GFN2-xTB through OCC compiled to WebAssembly (GPL-3.0-or-later, cheminfo). Geometry
 *                 optimisation, energies with D4 dispersion, harmonic frequencies and RRHO thermochemistry.
 *   openchemlib   conformer generation and molecule handling (BSD-3). It ships inside xtb-wasm's dependencies.
 *   RDKit MinimalLib  the descriptors behind ADME-Tox (BSD-3).
 *
 * What this cannot do, and says so rather than approximating: DFT, CREST metadynamics, docking, free energy
 * perturbation and protein folding. Those need a real machine; the interface marks them as server-only.
 *
 * The result objects are shaped exactly like the server's, so the rest of the interface does not know or care
 * which side computed them. Every result carries `computed_in: "browser"`.
 */
(() => {
  "use strict";
  const CDN = (window.ATOMIC_CDN || "https://esm.sh");
  const XTB = `${CDN}/xtb-wasm@2.0.0`;
  const RDKIT_JS = "https://unpkg.com/@rdkit/rdkit@2026.9.3/dist/RDKit_minimal.js";
  const HARTREE_KCAL = 627.5094740631;
  const KB_KCAL = 0.0019872041, T0 = 298.15;

  const L = { xtb: null, ocl: null, rdkit: null };
  const listeners = [];
  const say = (stage, message, fraction) => listeners.forEach(f => f({ stage, message, fraction }));

  async function xtb() {
    if (!L.xtb) {
      say("loading", "downloading the GFN2-xTB engine (about 25 MB, cached afterwards)");
      L.xtb = await import(/* webpackIgnore: true */ XTB);
    }
    return L.xtb;
  }
  async function ocl() {
    // xtb-wasm's own loader: it registers OpenChemLib's static resources, without which the conformer
    // generator throws "static resources must be registered first". Importing openchemlib directly skips that.
    if (!L.ocl) L.ocl = await (await xtb()).getOcl();
    return L.ocl;
  }
  async function rdkit() {
    if (!L.rdkit) {
      say("loading", "downloading the descriptor library");
      if (!window.initRDKitModule) {
        await new Promise((res, rej) => {
          const s = document.createElement("script");
          s.src = RDKIT_JS; s.onload = res; s.onerror = () => rej(new Error("could not load RDKit"));
          document.head.appendChild(s);
        });
      }
      L.rdkit = await window.initRDKitModule();
    }
    return L.rdkit;
  }

  /** Is the browser able to run this at all? WebAssembly is the hard requirement. */
  function capabilities() {
    const wasm = typeof WebAssembly === "object" && typeof WebAssembly.instantiate === "function";
    const threads = typeof SharedArrayBuffer !== "undefined";   // needs cross-origin isolation to be useful
    return {
      ok: wasm, wasm, threads, workers: typeof Worker !== "undefined",
      cores: navigator.hardwareConcurrency || 1,
      note: wasm ? null : "This browser has no WebAssembly, so nothing can be computed locally.",
    };
  }

  /** Conformers from OpenChemLib, which places atoms with a force field before xTB relaxes them. */
  async function embed(smiles, maxConformers) {
    const O = await ocl();
    const mol = O.Molecule.fromSmiles(smiles);
    mol.addImplicitHydrogens();
    const gen = new O.ConformerGenerator(Date.now() & 0xffff);
    gen.initializeConformers(mol);
    const out = [];
    for (let i = 0; i < maxConformers; i++) {
      // getNextConformerAsMolecule returns a Molecule already carrying the new coordinates.
      const m = gen.getNextConformerAsMolecule();
      if (!m) break;
      const n = m.getAllAtoms(), coords = new Float64Array(3 * n), elements = [];
      for (let a = 0; a < n; a++) {
        coords[3 * a] = m.getAtomX(a); coords[3 * a + 1] = m.getAtomY(a); coords[3 * a + 2] = m.getAtomZ(a);
        elements.push(m.getAtomLabel(a));
      }
      out.push({ elements, coordinates: coords });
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
    const { relaxGeometries } = await xtb();
    say("relaxing", `relaxing ${starts.length} geometries with GFN2-xTB`, 0.15);
    let done = 0;
    const relaxed = await relaxGeometries(
      starts.map(g => ({ geometry: g, settings: { method: "GFN2", charge, unpairedElectrons: uhf } })),
      { onCycle: () => { } });
    done = relaxed.length;
    const elements = starts[0].elements;
    const rows = relaxed
      .map((r, i) => ({ energy_eh: r.energy.total, coords: r.coordinates, converged: r.converged,
                        cycles: r.cycles, dispersion_eh: r.energy.dispersion, start: i }))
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
      versions: { "xtb-wasm": "2.0.0", engine: "OCC GFN2-xTB (WebAssembly)" },
      wall_s: +((performance.now() - t0) / 1000).toFixed(1),
      notes: [
        "Computed in your browser: the molecule never left this machine and no server did any chemistry.",
        "Starting geometries come from a force field, then every one is relaxed with GFN2-xTB including D4 dispersion, which is what decides the ranking.",
        "Conformers closer than 0.1 kcal/mol and 0.25 Angstrom are treated as the same minimum and only one is kept.",
        "This is the same method the server runs, through an independent WebAssembly implementation of GFN2-xTB (OCC), so small numerical differences from the native xtb build are expected.",
      ],
    };
  }

  /** Harmonic frequencies and RRHO free energy of one geometry, in the browser. */
  async function vibrations(geometry, opts = {}) {
    const m = await xtb();
    m.installVibrationalAnalyser();
    const req = {
      molecule: { ...geometry, id: "local", label: opts.label || "molecule" },
      settings: { ...m.DEFAULT_SETTINGS, charge: opts.charge || 0,
                  unpairedElectrons: opts.multiplicity ? opts.multiplicity - 1 : 0 },
      outputs: m.DEFAULT_OUTPUTS,
    };
    const refusals = m.occjsEngine.validate ? m.occjsEngine.validate(req) : [];
    if (refusals && refusals.length) throw new Error(refusals.join(" "));
    const r = await m.occjsEngine.compute(req, {
      onProgress: p => say(p.stage, p.message, p.fraction),
    });
    const imag = r.modes.filter(x => x.wavenumber < 0).length;
    return {
      computed_in: "browser", kind: "vibrations",
      energy_eh: r.energy.total,
      modes: r.modes.map(x => ({ wavenumber_cm1: +x.wavenumber.toFixed(1),
                                 ir_km_mol: x.irIntensity == null ? null : +x.irIntensity.toFixed(2),
                                 raman: x.ramanActivity == null ? null : +x.ramanActivity.toFixed(2) })),
      n_imaginary: imag,
      thermochemistry: r.thermochemistry ? {
        free_energy_eh: r.thermochemistry.totalFreeEnergy,
        enthalpy_eh: r.thermochemistry.totalEnthalpy ?? null,
        entropy: r.thermochemistry.totalEntropy ?? null,
      } : null,
      notes: [
        "Harmonic frequencies and rigid-rotor harmonic-oscillator thermochemistry at 298.15 K, computed in your browser.",
        imag ? `${imag} imaginary frequency: this geometry is a saddle point, not a minimum.`
             : "No imaginary frequency: this geometry is a genuine minimum.",
      ],
    };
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
    supported: ["conformer_search", "vibrations", "gibbs", "adme"],
    serverOnly: ["DFT", "CREST", "docking", "screening", "MM-GBSA", "FEP", "protein folding", "pKa", "BDE",
                 "redox", "tautomers", "crystals"],
  };
})();
