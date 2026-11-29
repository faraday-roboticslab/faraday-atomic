# Faraday Atomic API

The web app calls exactly these endpoints, so everything the UI can do, the API can do (same workflows, same limits, same controls).
Interactive reference: `GET /docs` (OpenAPI). All energies come from the xTB engine. Energies are in **Hartree (Eh)**; relative energies are also given in kcal/mol and kJ/mol; geometries in Å.

## Authentication and privacy

Every project is private. Create one (no account needed for the demo), keep the returned key, send it as `X-Project-Key`.
Downloads opened from a browser may pass `?key=…` on GET requests instead. Projects cannot read each other's data (every query is scoped by project).

```bash
curl -s -X POST localhost:8000/api/projects -H 'content-type: application/json' -d '{"name":"my lab"}'
# {"id":"prj_…","key":"atk_…", ...}
export K=atk_…
```

## Submit

`POST /api/submissions` JSON: `{ "text": "...", "format": null|"smiles"|"sdf"|"mol"|"xyz", "question": "...", "protocol_id": null, "options": {"max_conformers": 20, "method": "GFN2-xTB", "vibrations": false}, "example": null|"flexible"|"batch" }`

```bash
curl -s -X POST localhost:8000/api/submissions -H "X-Project-Key: $K" -H 'content-type: application/json' \
  -d '{"text":"OCCCO propane-1,3-diol\nCCCCC n-pentane","question":"What shapes can it take, and which are the most stable?"}'
```

* The format is auto-detected. SMILES: one per line, optional name after a space. SDF: records separated by `$$$$`. XYZ: multi-frame allowed; put `charge=… mult=…` on the comment line.
* Returns `{"supported": true, "batch": {...}}`, or `{"supported": false, "message": "..."}` when the question is out of scope (nothing is queued).
* Invalid or non-computable entries do not block the batch: each becomes a `blocked` molecule with the reason.
* `POST /api/submissions/upload` (multipart `files[]`, `question`, `options` JSON string) does the same for files (`.smi .sdf .mol .xyz`).
* `POST /api/validate` same body, validates only: charge, spin, bond provenance (`provided` vs `inferred`), stereo ambiguities. Nothing is computed.

## Follow

| Endpoint | Purpose |
|---|---|
| `GET /api/batches` | batches of the project |
| `GET /api/batches/{id}` | molecules with `status` ∈ `pending, running, done, blocked, cancelled`, run summary, progress, reason |
| `GET /api/molecules/{id}` | original input, validation report, all runs (versions) |
| `GET /api/runs/{id}` | full run: protocol, attempts (retries), engine versions, `result`, plain-language `answer` |
| `POST /api/runs/{id}/cancel`, `/resume` | targeted cancel and resume |
| `POST /api/batches/{id}/cancel?molecule_ids=…`, `/resume` | batch-wide or targeted |

Poll `GET /api/batches/{id}` until no molecule is `pending` or `running`.

## Retrieve

| Endpoint | Content |
|---|---|
| `GET /api/runs/{id}/geometry?conf=0&fmt=xyz|sdf` | optimized geometry of form `conf` (0 = most stable found) |
| `GET /api/runs/{id}/aligned` | all forms rigidly superposed on the best one (heavy atoms) |
| `GET /api/runs/{id}/files`, `/files/{name}` | raw inputs/outputs: `result.json`, `engine.log`, `conformers_initial.xyz`, `conformers_optimized.xyz`, `job.json`, `protocol.json`, `input.original.*` |
| `GET /api/runs/{id}/bundle.zip` | reproducible folder: inputs, outputs, protocol, units, versions, attempts, failures |
| `GET /api/batches/{id}/export.csv` | one row per form (failures included with their reason) |
| `GET /api/batches/{id}/export.json` | everything, machine readable |
| `GET /api/batches/{id}/bundle.zip` | one reproducible folder per molecule + summary |
| `GET /api/molecules/{id}/depict.svg` | 2D drawing |

Result schema (`result.json`): `conformers[]` sorted by energy with `energy_eh`, `rel_energy_kcal_mol`, `rel_energy_kj_mol`, `rel_energy_eh`, `population_298K`, `converged`, `opt_steps`, `fmax_final_eV_A`, `homo_lumo_gap_ev`, `dipole_debye`, `heavy_atom_rmsd_to_best_A`, `coords_A`; `counts` (requested, candidates, converged, not_converged, duplicates_removed, stereo_filtered, discarded, unique); `versions`; `units`; optional `vibrations` (`frequencies_cm1`, `relative_intensity`, `modes_displacement`).

## Protocols, versions, replay

A protocol is an immutable, versioned configuration. Changing any parameter or the method creates a **new version and a new, separate result** linked to the previous run (`parent_run_id`); nothing is overwritten.

| Endpoint | Purpose |
|---|---|
| `GET /api/protocols`, `POST /api/protocols` `{parent_id, overrides}` | list / create a version |
| `POST /api/molecules/{id}/runs` `{protocol_id | overrides}` | replay on one molecule |
| `POST /api/batches/{id}/replay` `{protocol_id | overrides, molecule_ids?}` | replay on a batch |
| `POST /api/submissions` with `protocol_id` | replay an existing protocol on **another** batch |
| `GET /api/compare?a=run&b=run` | protocol/version differences and forms matched by geometry (relative energies only) |

Parameters (`overrides`): `method` (`GFN2-xTB`, `GFN1-xTB`), `max_conformers` (1–50), `embed_seed`, `opt_fmax_eV_per_A` (0.001–0.1), `opt_max_steps`, `dedupe_rmsd_A`, `dedupe_energy_kcal_mol`, `energy_window_kcal_mol`, `vibrations`. Gas phase only (`solvent` must be null).

## Retries and limits

Recoverable failures are retried automatically, never changing the method: `no_converged_geometry` (optimizer step limit ×2, ×4) and `engine_error` (new embedding seed), at most `max_attempts` (3) attempts. Retries consume the same per-project compute budget as first attempts. Anything else is `blocked` with a reason and can be resumed manually (bounded) or replayed with a changed protocol.

`GET /api/limits` returns the active limits: upload size (1 MB), molecules per batch (50), atoms per molecule (80), conformers (50), per-run wall time (300 s), CPU time (600 s), memory (3 GB), output size (20 MB), concurrent runs per project (2), global workers, project compute budget (3600 s), attempts (3). HTTP 413 = input over limit, 422 = invalid parameter, 429 = project-creation rate.

## Sharing (read-only exercise links)

`POST /api/batches/{id}/share` `{ "prompt": "optional instruction for students" }` → `{ "path": "/s/shr_…" }`. Anyone with the link sees that batch read-only (3D, ranking, energies, 2D), no exports, no project access. `DELETE /api/batches/{id}/share` revokes all links of the batch.

## Claude (optional)

If `ANTHROPIC_API_KEY` is set on the server, Claude (a) maps free-text questions to a **closed list of workflows** with bounded parameters, validated server-side, and (b) may add a short explanation of the structured engine output. Claude has no shell or file access; only the question text, and for explanations only anonymised engine numbers (no names, SMILES or coordinates), leave the server; explanations containing any number not present in the engine output are discarded. Without a key, a deterministic path handles conformer search.
