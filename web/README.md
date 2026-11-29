# The browser build

`local.html` is Faraday Atomic with no server at all. It loads GFN2-xTB compiled to WebAssembly and runs the
chemistry on the machine the page is open on, so hosting it costs nothing and no molecule is ever uploaded.

Open it from a local server (a `file://` page cannot load WebAssembly modules):

```bash
python -m http.server --directory web 8080   # then open http://localhost:8080/local.html
```

The first run downloads about 25 MB of WebAssembly from a CDN and caches it.

## What runs in the browser

Conformer search (force field placement, then GFN2-xTB relaxation with D4 dispersion), harmonic frequencies, IR
and Raman, RRHO free energy, and ADME-Tox descriptors.

## What does not, and why

DFT, CREST, docking, screening, MM-GBSA, free energy perturbation, protein folding, pKa, bond dissociation,
redox, tautomers and crystals all stay on the server. They need either a large program that has no WebAssembly
build, or minutes to hours of real compute. The page says so instead of approximating them.

## Engines

| | |
|---|---|
| [xtb-wasm](https://github.com/cheminfo/xtb-wasm) | GFN2-xTB through OCC, GPL-3.0-or-later |
| [OpenChemLib](https://github.com/cheminfo/openchemlib-js) | conformer generation, BSD-3 |
| [RDKit MinimalLib](https://github.com/rdkit/rdkit) | descriptors, BSD-3 |
| [3Dmol.js](https://3dmol.csb.pitt.edu/) | the 3D viewer, BSD-3 |
