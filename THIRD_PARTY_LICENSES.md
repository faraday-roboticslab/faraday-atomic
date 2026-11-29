# Third-party components and licenses

| Component | Version | License | Role |
|---|---|---|---|
| tblite (Grimme group) | 0.8.0 | LGPL-3.0-or-later | **GFN1/GFN2-xTB engine** (energies, gradients, orbitals, dipoles). Used as a library, unmodified, installed from PyPI. |
| ASE | 3.30.0 | LGPL-2.1-or-later | LBFGS geometry optimiser |
| RDKit | 2026.9.2 | BSD-3-Clause | parsing, validation, conformer embedding (ETKDGv3), 2D depiction, duplicate RMSD |
| NumPy | 2.5.3 | BSD-3-Clause (+ bundled permissive) | arrays, Kabsch alignment, Hessian |
| FastAPI / Starlette / Pydantic | 0.165.0 / 1.7.0 / 2.13.5 | MIT / BSD-3 / MIT | API server |
| Uvicorn | 0.54.0 | BSD-3-Clause | ASGI server |
| httpx | 0.29.0 | BSD-3-Clause | optional Claude API client |
| python-multipart | 0.0.32 | Apache-2.0 | file uploads |
| 3Dmol.js | 2.5.5 | BSD-3-Clause | 3D viewer (vendored in `web/vendor/`, licence file alongside) |

Notes
- The engine is **tblite**, the Grimme-group library implementing GFN1-xTB and GFN2-xTB. It is not the `xtb` command-line program.
- LGPL components are dynamically used as unmodified libraries; replace them by installing another version from PyPI.
- Methods: C. Bannwarth, S. Ehlert, S. Grimme, *J. Chem. Theory Comput.* 2019, 15, 1652 (GFN2-xTB);
  S. Grimme, C. Bannwarth, P. Shushkov, *J. Chem. Theory Comput.* 2017, 13, 1989 (GFN1-xTB);
  S. Riniker, G. Landrum, *J. Chem. Inf. Model.* 2015, 55, 2562 (ETKDG).
- Re-check licences before redistributing a modified or commercial build.
