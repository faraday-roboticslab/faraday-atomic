"""CSV / JSON / geometry exports and reproducible bundles."""
from __future__ import annotations

import csv
import io
import json
import time
import zipfile
from pathlib import Path

CSV_COLUMNS = [
    "batch_id", "molecule_id", "molecule_name", "input_status", "run_id", "run_status", "protocol",
    "method", "conformer_rank", "conformer_id", "total_energy_Eh", "rel_energy_kcal_mol", "rel_energy_kJ_mol",
    "rel_energy_Eh", "boltzmann_population_298K", "converged", "opt_steps", "final_fmax_eV_per_A",
    "homo_lumo_gap_eV", "dipole_debye", "heavy_atom_rmsd_to_best_A", "note",
]


def batch_rows(batch, molecules, runs_by_mol, load_result, proto_label):
    rows = []
    for m in molecules:
        run = runs_by_mol.get(m["id"])
        base = {"batch_id": batch["id"], "molecule_id": m["id"], "molecule_name": m["name"],
                "input_status": m["input_status"]}
        if not run:
            rows.append({**base, "run_status": "none", "note": m.get("block_reason") or ""})
            continue
        base.update({"run_id": run["id"], "run_status": run["status"], "protocol": proto_label(run["protocol_id"])})
        res = load_result(run) if run["status"] == "done" else None
        if not res:
            rows.append({**base, "note": run.get("reason") or m.get("block_reason") or ""})
            continue
        for c in res["conformers"]:
            rows.append({**base, "method": res["protocol"]["method"], "conformer_rank": c["rank"] + 1,
                         "conformer_id": c["id"], "total_energy_Eh": f"{c['energy_eh']:.10f}",
                         "rel_energy_kcal_mol": f"{c['rel_energy_kcal_mol']:.6f}",
                         "rel_energy_kJ_mol": f"{c['rel_energy_kj_mol']:.6f}",
                         "rel_energy_Eh": f"{c['rel_energy_eh']:.10f}",
                         "boltzmann_population_298K": f"{c['population_298K']:.6f}", "converged": c["converged"],
                         "opt_steps": c["opt_steps"], "final_fmax_eV_per_A": (f"{c['fmax_final_eV_A']:.5f}" if c.get("fmax_final_eV_A") is not None else ""),
                         "homo_lumo_gap_eV": "" if c["homo_lumo_gap_ev"] is None else f"{c['homo_lumo_gap_ev']:.4f}",
                         "dipole_debye": f"{c['dipole_debye']:.4f}",
                         "heavy_atom_rmsd_to_best_A": f"{c['heavy_atom_rmsd_to_best_A']:.4f}", "note": ""})
    return rows


def to_csv(rows) -> str:
    buf = io.StringIO()
    buf.write("# Atomic export. Energies in Hartree (Eh); relative energies only comparable within one molecule.\n")
    w = csv.DictWriter(buf, fieldnames=CSV_COLUMNS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def xyz_of(symbols, coords, comment):
    out = [str(len(symbols)), comment]
    out += [f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}" for s, c in zip(symbols, coords)]
    return "\n".join(out) + "\n"


def sdf_of(res, conf, mol_name):
    """SDF with bonds as known to the import step (RDKit), coordinates from the xTB geometry."""
    from rdkit import Chem
    from . import chem
    ent = chem.parse_text(res["__original"], hint=res["molecule"]["format"])[0]
    m = chem._single(ent.mol, conf["coords_A"])
    m.SetProp("_Name", mol_name)
    m.SetProp("xtb_energy_Eh", f"{conf['energy_eh']:.10f}")
    m.SetProp("rel_energy_kcal_mol", f"{conf['rel_energy_kcal_mol']:.6f}")
    m.SetProp("method", res["protocol"]["method"])
    return Chem.MolToMolBlock(m) + ">  <xtb_energy_Eh>\n" + f"{conf['energy_eh']:.10f}\n\n$$$$\n"


README = """# Atomic reproducible bundle

Generated {ts}.

Contents
- inputs/        original structure exactly as imported
- protocol.json  exact configuration (method, seeds, thresholds, units)
- versions.json  engine and library versions used
- result.json    full machine-readable results (energies in Eh, geometry in Angstrom)
- conformers_*.xyz, engine.log  raw engine outputs
- attempts.json  every attempt, retries and failures
- job.json       the exact job given to the worker

Reproduce (needs the Atomic source tree and the versions in versions.json):
    python tools/replay_bundle.py <this bundle>.zip
The script re-runs the worker on job.json and checks that every energy matches result.json.
Relative energies are only comparable between forms of the same molecule.
"""


def run_bundle(rd: Path, run: dict, protocol: dict, molecule: dict) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("README.md", README.format(ts=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())))
        for p in sorted(rd.iterdir()):
            if p.is_file() and p.name not in ("worker.stderr",) and not p.name.endswith(".tmp"):
                arc = f"inputs/{p.name}" if p.name.startswith("input.original") else p.name
                z.write(p, arc)
        z.writestr("attempts.json", json.dumps(run["attempts"], indent=1))
        res = rd / "result.json"
        if res.exists():
            z.writestr("versions.json", json.dumps(json.loads(res.read_text()).get("versions", {}), indent=1))
        z.writestr("run.json", json.dumps({"run": {k: run[k] for k in ("id", "status", "reason", "created", "parent_run_id")},
                                          "protocol_id": protocol["id"], "protocol_name": protocol["name"],
                                          "protocol_version": protocol["version"], "molecule": molecule["name"]}, indent=1))
        err = rd / "worker.stderr"
        if err.exists() and err.stat().st_size:
            z.writestr("failures/worker.stderr.txt", err.read_text()[-20000:])
    return buf.getvalue()
