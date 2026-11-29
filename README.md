# Faraday Atomic

A molecular computation workbench that runs in a browser. You type a molecule, it computes real chemistry with
real engines, and it tells you how far to trust each number.

**Licence: AGPL-3.0.** If you run a modified Atomic as a network service, you must publish your changes. See
LICENSE, and NOTICE for the third-party code and for the licences of the engines Atomic drives.

## What it does

Conformer search (xTB and CREST), DFT energies and geometry optimisation (PySCF, Psi4, and your own ORCA or
Gaussian), a machine-learned potential (ANI), free energy, torsion scans, charges and reactive sites, ionisation
potential, orbital surfaces, pKa with the species-versus-pH curve, tautomers, bond dissociation energies, redox
potentials, crystals, transition metals, ADME-Tox, docking and virtual screening (AutoDock Vina), MM-GBSA, and
alchemical free energy with MBAR (hydration, absolute and relative binding). Batches, a REST API, versioned
protocols, and a built-in tutorial in French and English.

## The rule this project is built on

**Never simulate success.** If an engine is missing, the run is refused with a clear reason; it is never replaced
by a fallback number. Every result carries the method that produced it and, where it was measured, its error
against experiment. Imported files are read as data and never executed.

The release notes below record what was validated against experimental values, and which bugs that validation
caught. They are the honest record of the project, not a changelog of features.

## Zero-cost version, with no server at all

`web/live.html` is **the full Atomic interface with no backend**: the same page the server serves, with the
API answered in the tab by `live_shim.js` on top of occjs, an independent C++17 implementation of GFN2
compiled to WebAssembly, plus RDKit and OpenChemLib from a public CDN. The molecule never leaves the machine.

Conformer search with Boltzmann populations, the 3D viewer, superposition, measurement, the energy chart,
export and the ADME-Tox descriptors all work. Everything else refuses with a reason and points at
`./start.sh`, exactly as the server refuses a missing engine. Nothing is replayed or approximated.

`web/local.html` is the same engine behind a single form, for a lighter page. `tools/build_demo.py` builds a
third page that replays precomputed results and computes nothing; it exists to show the interface without any
download, and says so on every screen.

Measured against the native build on the same molecules:

| | browser (occjs/WASM) | native (tblite) |
|---|---|---|
| ethanol, lowest | -11.394339 Eh | -11.394339 Eh |
| aspirin, lowest | -39.631858 Eh | -39.631029 Eh |
| propane-1,3-diol, lowest | -18.619281 Eh | -18.619282 Eh |
| caffeine, log S (ESOL) | -0.87 | -0.87 (experiment -0.88) |

The physics is the same once a starting geometry exists. The difference is where those come from: OpenChemLib's
torsion generator rather than the server's ETKDG. Three samplings are merged, random, 60-degree and systematic,
because each misses what the others find; with only two, propane-1,3-diol came back 1.5 kcal/mol high because the
hydrogen-bonded conformer was never generated. Aspirin went the other way and found a conformer 0.5 kcal/mol
below the server's.

Populations come from the relative energies alone. How many starting geometries reached each minimum is
reported, never weighted with: that number describes the sampler, not the molecule, and weighting by it moved
aspirin's lowest conformer between 78 and 92 percent on an identical set of minima.

Relaxations run on up to four occjs instances in Web Workers. Wall time with the engine cached: ethanol 1.9 s,
propane-1,3-diol 1.7 s, aspirin 26.8 s for the full 34-geometry ensemble, against 82 s before the pool.

Serving it costs nothing: push it to GitHub Pages (`.github/workflows/pages.yml` does this on every push to
`main`, once Pages is set to deploy from GitHub Actions), or open the file locally with
`python -m http.server --directory web 8080`.

## Quick start

```bash
./start.sh                 # installs what it needs, then serves on http://127.0.0.1:8000
```

Heavier engines (CREST, Psi4, the free energy stack, ESMFold weights) install in one click from the Engines panel,
or with the scripts in `tools/`. Size limits are environment variables, not hard limits: see `app/config.py`.

## Tests

```bash
python -m pytest tests -q
```

The suite checks physics against known values: the enol of acetylacetone, the bond energies of ethanol, the
oxidation potential of anthracene, the density of diamond and rock salt, the crystal pose of imatinib, the pKa of
pyridine and dopamine, the hydration free energy of methane and ethanol, the solubility of caffeine.

---

## Release 2: editor, DFT, CREST, solvent

- **Draw / edit**: 2D sketcher in the browser (atoms, bonds, rings, charges, undo), live formula and SMILES. "Edit structure" reopens the current molecule.
- **Solvent**: ALPB implicit solvent (14 solvents) through tblite. Real, tested.
- **DFT//xTB**: single points with PySCF (PBE0/B3LYP/PBE/TPSS, def2-SVP/TZVP, D3(BJ)) on the xTB geometries; compares the DFT ranking with the xTB ranking. Real, tested. No DFT geometry optimisation. Limits: 30 atoms, 10 forms.
- **CREST**: optional search engine (`CREST_PATH` or `crest` in PATH). Atomic re-optimises and re-scores CREST geometries with xTB. Not installed in the dev sandbox: tested for command building, parsing and plumbing with a stub only. Missing CREST gives `engine_unavailable`, never a fallback.
- **ORCA**: optional DFT engine (`ORCA_PATH`). Input writer and output parser tested; not run against a real ORCA.
- **Gaussian**: not integrated (commercial licence).
- `GET /api/engines` reports what is really available. Install CREST in the Docker image with conda-forge (`conda install -c conda-forge crest`).


## Release 3: engines panel, CREST auto-install, analyses

- **Engines panel** (header, "Engines"): live status of xTB, CREST, PySCF, ORCA, Gaussian. Red dot = CREST not connected. "Check again" re-detects.
- **CREST at launch**: `./start.sh` runs `tools/install_crest.sh` once (conda-forge, then the official release; `CREST_SHA256` pins the archive; `ATOMIC_AUTO_CREST=0` disables). Non-fatal. The Docker build runs it too. NOT exercised end to end in the dev sandbox (GitHub was blocked there): only the dry run and the shell syntax were checked.
- **Analyses tab** (all real, tested): free energy G (quasi-RRHO), relaxed torsion scan, GFN2 charges, condensed Fukui sites, vertical IP (PBE0/def2-SVP delta-SCF; water gives 12.30 eV vs 12.62 experimental), export of ORCA / Gaussian / Psi4 / xtb inputs (generated, never run).
- GFN2-xTB delta-SCF ionisation potentials were rejected: on water they are off by about 6 eV. Electron affinity is not offered for the same reason.

## Release 5

Four things changed in this release. Everything below was run on this build; what was not verified is named as such.

### Bigger molecules
`max_atoms` goes from 80 to **150**, and the xTB analyses (charges, Fukui sites, free energy, torsion scans) from 40
to **100 atoms**. These numbers come from measurement on this machine, not from a guess: one GFN2-xTB single point on a
95-atom molecule takes about 0.1-0.3 s, so charges and reactive sites stay instant. Frequencies cost roughly 6N single
points per form, so the free energy now works to a time budget (`ATOMIC_ANALYSIS_WALL_S`, 900 s): it returns the forms
it really computed and lists the ones it skipped in `skipped_forms`, instead of failing or inventing them.

DFT is limited separately, because it is far more expensive: a single PySCF point on caffeine (24 atoms, 246 basis
functions) took 75 s here. So DFT single points and orbitals stop at 40 atoms, and DFT geometry optimisation at
**20 atoms with the bundled PySCF**, or **120 atoms with your own ORCA or Gaussian**, which run on your hardware.

### ORCA and Gaussian are really run
Atomic now launches both, for single-point refinement **and** for full geometry optimisation, and reads the final
energy and geometry back. Neither program is shipped: ORCA is licensed (install it yourself, set `ORCA_PATH`) and
Gaussian is commercial (install your licensed g16/g09, set `GAUSSIAN_PATH`). Atomic writes the input from a fixed
template, so no user text reaches a command line.

**Not verified:** no real ORCA or Gaussian binary could be installed in the build environment. The whole chain is
tested against stand-ins in `tests/fake_engines/` that emit output in each program's own layout
(`tests/test_external_engines.py`, 9 tests). That proves Atomic writes valid input, launches the program, parses the
energy, the version and the optimised geometry, and reports a crash instead of guessing. It does not prove
compatibility with a real build. Writing those stand-ins did catch one real bug: the Gaussian geometry block has two
rulers before the atoms, and the first parser read the column headers as coordinates.

### pKa with the species-versus-pH curve
Each acidic or basic site gets a pKa from a GFN2-xTB/ALPB(water) deprotonation energy mapped through a calibration
fitted on 35 reference molecules (`tools/calibrate_pka.py`, one shared slope and one intercept per chemical family).
Leave-one-out error: **0.53 pKa units for acids** (18 references), **0.73 for bases** (17). That error is printed next
to every predicted value. From the site pKa values Atomic now also draws the fraction of each charge state against pH
and names the dominant form at pH 7.4. Dopamine comes out as the +1 cation at 98 % there, which is correct.
The curve assumes the sites protonate independently; strongly coupled sites are not modelled.

### CREST really installed and really run
`tools/install_crest.sh` now bootstraps micromamba from conda-forge when no conda is present, then installs
CREST from conda-forge (with xtb and its libraries), and falls back to the pinned GitHub release. On this build it
installed **CREST 3.0.2 in 18 s** and ran a real iMTD-GC metadynamics search: 20 conformers of propane-1,3-diol in
water in 166 s, against 8 from the built-in search.

While wiring this up, a silent fallback was found and fixed: the planner dropped `search_engine` and `solvent` from a
submission, so asking for CREST in water quietly ran the built-in search in gas phase. Choosing an engine or a solvent
now always reaches the protocol, or the request is rejected (`tests/test_engines.py`).

## Release 6

The catalogue. Eight property workflows on top of the engines, plus transition metals, crystals and Psi4.
Every number below was produced on this build and checked against an experimental or textbook value.

| Workflow | Checked against | Result |
|---|---|---|
| Tautomers | acetylacetone: the enol is the stable gas-phase form | enol favoured by 3.0 kcal/mol (experiment: 2 to 3) |
| Bond dissociation | ethanol BDEs, experimental C-C 88, C-O 92, C-H 96/101, O-H 105 | DFT//xTB within ~6 kcal/mol, weakest bond correct |
| Redox potentials | anthracene oxidation, ~+1.2 V vs SHE in MeCN | +1.31 V |
| Crystals | NaCl density 2.16, diamond 3.51 g/cm3 | 2.146 and 3.512 |
| Screening | aspirin vs phenol vs ethanol in the ABL pocket | ranked -7.2, -5.4, -2.6 kcal/mol |
| Transition metals | ferrocene, Ni(CO)4 | converge, HOMO-LUMO gaps 2.0 and 3.3 eV |
| Psi4 | water PBE0-D3(BJ)/def2-SVP | -76.2765 Eh, optimisation converges in 5 s |

**Bond dissociation needs DFT.** Raw GFN2-xTB is 25 to 30 kcal/mol too high on ethanol and puts the C-O bond in the
wrong place. DFT single points on the xTB geometries fix both, so DFT is the default whenever PySCF is installed and
the xTB-only mode is labelled a fast screen in the interface.

**Redox needs the solvation cycle.** Gas-phase DFT energies gave potentials one to two volts off, because the ion was
not solvated. The energies are now DFT in the gas phase plus the xTB implicit-solvation correction. Measured error
after that: 0.1 V on the oxidation of anthracene and the reduction of benzoquinone, 0.7 V on nitrobenzene. A value
further than about 4 V from the standard hydrogen electrode is flagged as out of reach rather than served as a
potential, which is what ethanol gets.

**Elements**: 63 are accepted now, including the 29 transition metals GFN2-xTB is parameterised for. A metal complex
that does not converge raises a clear error; it is never replaced by a fallback number.

**Still missing against Rowan**: binding affinity by free-energy perturbation, ADME-Tox, protein folding and
GPU-accelerated DFT. Those are not small additions and none of them is faked here.

## Release 7

The four features that were listed as missing against Rowan. Three run here and are validated below; one is
implemented and could not be tested in this environment, and that is said plainly rather than glossed over.

### ADME-Tox
Drug-likeness, solubility, absorption and structural alerts, from published empirical models computed with RDKit:
Crippen logP, Ertl TPSA, Delaney ESOL, the Lipinski, Veber, Ghose, Egan and Muegge filters, the Daina and Zoete
BOILED-Egg, Bickerton QED, PAINS and Brenk alerts, Ertl synthetic accessibility. Checked against known values:

| Molecule | Checked | Atomic | Experiment |
|---|---|---|---|
| Caffeine | aqueous solubility | log S -0.87 | -0.88 |
| Aspirin | logP, solubility, gut absorption | 1.31, -1.99, yes | 1.19, -1.72, yes |
| Atorvastatin | brain penetration, filters | no, 0 of 5 passed | does not cross the blood-brain barrier |

These are statistical models, not calculations: about one log unit of error on logP and on solubility. No metabolism
prediction is offered, because CYP inhibition needs trained models Atomic does not ship and a guess would be worse
than nothing.

### Binding free energy: MM-GBSA and FEP
A second Python environment (`.engines/fep`, installed on demand) carries OpenMM, OpenFF, openmmtools, pymbar and
PDBFixer, with AM1-BCC charges from OpenFF's NAGL graph network so no AmberTools install is needed.

**MM-GBSA** rescores a docked pose in minutes: an interaction energy with implicit solvent and no entropy term.
**FEP** is the real thing: molecular dynamics at a ladder of coupling values, analysed with MBAR, reporting its own
statistical uncertainty and the overlap between neighbouring windows. Three results come out of it: hydration free
energy, absolute binding free energy (the complex leg minus the solvent leg) and the relative binding free energy
between two ligands, which is what medicinal chemistry actually uses.

Validated against experimental hydration free energies on this build, on two CPU cores:

| Molecule | Atomic | Experiment | Sampling |
|---|---|---|---|
| Methane | +1.42 ± 0.32 kcal/mol | +2.00 | 0.25 ns |
| Ethanol | -3.77 ± 0.32 kcal/mol | -5.00 | 0.70 ns |

Writing those tests caught a real physics bug. The first version annihilated the ligand's electrostatics, which
also switches off its *internal* charges and adds a gas-phase self-energy that has to be corrected in a separate
leg. Methane, which has almost no charges, looked fine at +1.4; ethanol came out at -9.0 instead of -5.0. Switching
from annihilation to decoupling fixed it. The window overlap is reported with every result and a run whose overlap
falls below 0.03 is marked unusable rather than quoted.

### Protein folding
ESMFold v1 through Hugging Face transformers: structure from a single sequence, no alignment, with the model's own
pLDDT confidence per residue and a structure coloured by it.

**Not verified.** The 2.6 GB of weights could not be downloaded here, because huggingface.co is not reachable from
this workspace. The adapter, the sequence validation, the confidence reporting and the refusal path are written and
tested; the prediction itself has never run. On a machine with normal network access the weights download on first
use, or set `ATOMIC_ESMFOLD_DIR` to a folder you fetched yourself.

### GPU-accelerated DFT
A gpu4pyscf path that runs the same PySCF calculations on an NVIDIA card, and an OpenMM platform that picks CUDA
when one is present. **Not verified either**: this machine has no GPU. The detection reports exactly what it found
and `pyscf_energy_gpu` raises rather than quietly falling back to the CPU, because someone who asked for the GPU
needs to know they did not get it.
