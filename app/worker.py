"""Isolated worker: executes ONE run in its own process (resource limits are set by the scheduler).

Usage: python -I app/worker.py <run_dir>
Reads  <run_dir>/job.json ; writes result.json, progress.json, engine.log, *.xyz in <run_dir>.
The worker never executes imported content and never reads secrets (the scheduler passes a scrubbed env).
"""
import json
import math
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np  # noqa: E402

from app import chem, crest, dft, engine  # noqa: E402
from app.config import HARTREE_TO_KCAL, HARTREE_TO_KJ, LIMITS  # noqa: E402

KB_KCAL = 0.0019872041  # kcal/(mol K)


def write_json(path, obj):
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1))
    tmp.replace(path)


def xyz_block(symbols, coords, comment):
    lines = [str(len(symbols)), comment]
    for s, c in zip(symbols, coords):
        lines.append(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}")
    return "\n".join(lines) + "\n"


def main(run_dir: Path):
    t0 = time.time()
    job = json.loads((run_dir / "job.json").read_text())
    proto, ent, att = job["protocol"], job["entry"], job["attempt"]
    max_steps = att.get("opt_max_steps", proto["opt_max_steps"])
    seed = att.get("embed_seed", proto["embed_seed"])
    log = open(run_dir / "engine.log", "w")

    def L(msg):
        log.write(f"[{time.time() - t0:7.2f}s] {msg}\n")
        log.flush()

    def progress(stage, done, total):
        write_json(run_dir / "progress.json", {"stage": stage, "done": done, "total": total})

    def fail(code, message, recoverable):
        L(f"FAILED {code}: {message}")
        write_json(run_dir / "result.json", {
            "status": "failed", "error": {"code": code, "message": message, "recoverable": recoverable},
            "versions": engine.versions(), "wall_s": time.time() - t0})
        sys.exit(0)

    if proto.get("workflow") == "dft_refine":
        return main_dft(run_dir, job, t0, log, L, progress, fail)
    entries = chem.parse_text(ent["original"], hint=ent["fmt"])
    e = entries[0]
    e.charge, e.mult = ent["charge"], ent["mult"]
    if e.status != "ok":
        fail("input_not_computable", "; ".join(i["message"] for i in e.issues), False)
    L(f"engine={proto['method']} versions={json.dumps(engine.versions())}")
    L(f"molecule={e.name} formula={e.formula} charge={e.charge} mult={e.mult} atoms={e.natoms} seed={seed}")
    try:
        mol, cands, info = chem.generate_candidates(e, proto["max_conformers"], seed)
    except RuntimeError as ex:
        fail("embed_failed", "No 3D geometry could be generated for this topology.", False)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    numbers = [a.GetAtomicNum() for a in mol.GetAtoms()]
    uhf = e.mult - 1
    search_versions = {}
    if proto.get("search_engine") == "crest":
        progress("crest", 0, 1)
        try:
            start = engine.optimize(symbols, cands[0][1], proto["method"], e.charge, uhf,
                                    proto["opt_fmax_eV_per_A"], max_steps, solvent=proto.get("solvent"))
            ens, tail = crest.run(symbols, start["coords_A"], proto["method"], e.charge, uhf,
                                  proto["energy_window_kcal_mol"], proto.get("solvent"), run_dir,
                                  LIMITS["crest_run_wall_seconds"])
        except RuntimeError as ex:
            code, msg = ex.args if len(ex.args) == 2 else ("crest_failed", str(ex))
            fail(code, msg, False)
        cands = [(f"crest_{k + 1}", c["coords_A"]) for k, c in enumerate(ens[:proto["max_conformers"]])]
        search_versions = {"search_engine": "crest", "crest": crest.version()}
        L(f"crest: {len(ens)} ensemble members, using {len(cands)}; {crest.KB_NOTE}")
    L(f"candidates={len(cands)} requested={info['requested']} stereo_filtered={info['stereo_filtered']}")
    (run_dir / "conformers_initial.xyz").write_text("".join(
        xyz_block(symbols, xyz, f"{label} (initial, Angstrom)") for label, xyz in cands))

    optimized, nonconv, discarded = [], [], []
    for k, (label, xyz) in enumerate(cands):
        progress("optimizing", k, len(cands))
        try:
            r = engine.optimize(symbols, xyz, proto["method"], e.charge, uhf,
                                proto["opt_fmax_eV_per_A"], max_steps, solvent=proto.get("solvent"))
        except Exception as ex:
            L(f"{label}: engine error {ex}")
            discarded.append({"id": label, "reason": f"engine_error: {ex}"})
            continue
        L(f"{label}: E={r['energy_eh']:.8f} Eh steps={r['steps']} fmax={r['fmax_final_eV_A']:.4f} eV/A "
          f"converged={r['converged']}")
        item = {"id": label, "energy_eh": r["energy_eh"], "steps": r["steps"],
                "fmax_final_eV_A": r["fmax_final_eV_A"], "coords_A": r["coords_A"].tolist(),
                "homo_ev": r["homo_ev"], "lumo_ev": r["lumo_ev"], "dipole_au": r["dipole"].tolist()}
        if not r["converged"]:
            nonconv.append(item)
            continue
        if chem.geometry_bonds(symbols, r["coords_A"]) != chem.geometry_bonds(symbols, xyz):
            discarded.append({"id": label, "reason": "topology_changed (bond rearrangement during optimization)"})
            L(f"{label}: discarded, topology changed")
            continue
        if chem.stereo_key(chem._single(mol, r["coords_A"]), 0) != info["stereo_reference"]:
            discarded.append({"id": label, "reason": "stereo_changed (configuration changed during optimization)"})
            L(f"{label}: discarded, stereo changed")
            continue
        optimized.append(item)
    progress("ranking", len(cands), len(cands))

    if not optimized:
        if nonconv:
            fail("no_converged_geometry", f"None of {len(nonconv)} optimizations converged in {max_steps} steps.", True)
        if discarded and all(d["reason"].startswith("engine_error") for d in discarded):
            fail("engine_error", "The xTB engine failed on every candidate (e.g. SCF did not converge): "
                 + discarded[0]["reason"], True)
        fail("no_valid_geometry", "No valid geometry survived optimization (topology/stereo changes or engine errors).", False)

    optimized.sort(key=lambda d: d["energy_eh"])
    unique = []
    n_dup = 0
    for it in optimized:
        dup_of = None
        for u in unique:
            dE = abs(it["energy_eh"] - u["energy_eh"]) * HARTREE_TO_KCAL
            if dE <= proto["dedupe_energy_kcal_mol"] and \
                    chem.heavy_rmsd(mol, it["coords_A"], u["coords_A"]) <= proto["dedupe_rmsd_A"]:
                dup_of = u
                break
        if dup_of is None:
            it["duplicates"] = []
            unique.append(it)
        else:
            dup_of["duplicates"].append(it["id"])
            n_dup += 1
    e0 = unique[0]["energy_eh"]
    heavy_mask = np.array([s != "H" for s in symbols])
    rel = [(u["energy_eh"] - e0) for u in unique]
    w = [math.exp(-r * HARTREE_TO_KCAL / (KB_KCAL * 298.15)) for r in rel]
    Z = sum(w)
    confs = []
    for rank, (u, r_eh, wi) in enumerate(zip(unique, rel, w)):
        _, rmsd = chem.kabsch_align(unique[0]["coords_A"], u["coords_A"], heavy_mask)
        gap = None if u["homo_ev"] is None else u["lumo_ev"] - u["homo_ev"]
        confs.append({
            "rank": rank, "id": u["id"], "energy_eh": u["energy_eh"],
            "rel_energy_eh": r_eh, "rel_energy_kcal_mol": r_eh * HARTREE_TO_KCAL,
            "rel_energy_kj_mol": r_eh * HARTREE_TO_KJ, "population_298K": wi / Z,
            "in_window": r_eh * HARTREE_TO_KCAL <= proto["energy_window_kcal_mol"],
            "converged": True, "opt_steps": u["steps"], "fmax_final_eV_A": u["fmax_final_eV_A"],
            "homo_ev": u["homo_ev"], "lumo_ev": u["lumo_ev"], "homo_lumo_gap_ev": gap,
            "dipole_au": u["dipole_au"], "dipole_debye": float(np.linalg.norm(u["dipole_au"]) * 2.541746),
            "heavy_atom_rmsd_to_best_A": rmsd, "duplicates": u["duplicates"], "coords_A": u["coords_A"],
        })
    (run_dir / "conformers_optimized.xyz").write_text("".join(
        xyz_block(symbols, c["coords_A"],
                  f"rank={c['rank']} id={c['id']} E={c['energy_eh']:.10f} Eh rel={c['rel_energy_kcal_mol']:.4f} kcal/mol "
                  f"method={proto['method']}") for c in confs))

    vib = None
    if proto.get("vibrations"):
        if len(symbols) > 40:
            L("vibrations skipped: more than 40 atoms")
            vib = {"skipped": "more than 40 atoms (project limit for finite-difference frequencies)"}
        else:
            progress("vibrations", len(cands), len(cands))
            vib = engine.harmonic_analysis(symbols, confs[0]["coords_A"], proto["method"], e.charge, uhf, solvent=proto.get("solvent"))
            vib["conformer_rank"] = 0
            L(f"vibrations: {len(vib['frequencies_cm1'])} modes, imaginary={vib['n_imaginary']}")

    result = {
        "status": "done", "molecule": e.public(), "symbols": symbols, "protocol": proto,
        "attempt": att, "versions": {**engine.versions(), **search_versions},
        "method_label": proto["method"] + (f" · ALPB {proto['solvent']}" if proto.get("solvent") else ""),
        "counts": {"requested": info["requested"], "candidates": len(cands),
                   "stereo_filtered": info["stereo_filtered"], "converged": len(optimized),
                   "not_converged": len(nonconv), "discarded": len(discarded),
                   "duplicates_removed": n_dup, "unique": len(unique)},
        "conformers": confs, "not_converged": nonconv, "discarded": discarded,
        "vibrations": vib, "wall_s": time.time() - t0,
        "units": {"energy_total": "Eh (Hartree)", "energy_relative": "kcal/mol and kJ/mol (and Eh)",
                  "geometry": "Angstrom", "force": "eV/Angstrom", "frequency": "cm^-1",
                  "dipole": "a.u. (e*Bohr) and Debye", "orbital_energy": "eV"},
        "notes": [("Implicit solvent (ALPB, " + proto["solvent"] + ")" if proto.get("solvent") else "Gas phase")
                  + ", electronic energies only (no thermal or entropy corrections).",
                  "Populations are Boltzmann weights at 298.15 K over the unique converged forms found.",
                  "Relative energies are only meaningful between forms of the same molecule."],
    }
    write_json(run_dir / "result.json", result)
    L(f"done: unique={len(unique)} best={confs[0]['id']} E={confs[0]['energy_eh']:.8f} Eh")
    log.close()


def main_dft(run_dir, job, t0, log, L, progress, fail):
    """DFT single points on the xTB geometries of a finished run, then a DFT ranking compared with xTB's."""
    proto, ent = job["protocol"], job["entry"]
    src = job.get("source")
    if not src:
        fail("source_missing", "The finished conformer run this refinement is based on could not be found.", False)
    symbols = src["symbols"]
    fn, basis, disp = proto["dft_functional"], proto["dft_basis"], proto["dft_dispersion"]
    eng, top_n = proto["dft_engine"], proto["dft_top_n"]
    uhf = ent["mult"] - 1
    if len(symbols) > LIMITS["dft_max_atoms"]:
        fail("too_large_for_dft", f"{len(symbols)} atoms: the DFT limit of this project is {LIMITS['dft_max_atoms']}.", False)
    if eng == "orca" and not dft.orca_path():
        fail("engine_unavailable", "ORCA is not installed on this server (set ORCA_PATH). Choose PySCF or install ORCA.", False)
    if eng == "psi4" and not dft.psi4_path():
        fail("engine_unavailable", "Psi4 is not installed on this server (install it from the Engines panel).", False)
    if eng == "gaussian" and not dft.gaussian_path():
        fail("engine_unavailable", "Gaussian is not installed on this server (set GAUSSIAN_PATH to your licensed "
                                   "g16/g09). Atomic never ships Gaussian.", False)
    if eng == "pyscf" and not dft.pyscf_version():
        fail("engine_unavailable", "PySCF is not installed on this server (pip install pyscf pyscf-dispersion).", False)
    label = dft.method_label(fn, basis, disp, src["method"])
    L(f"dft_refine engine={eng} {label} forms={min(top_n, len(src['conformers']))} atoms={len(symbols)}")
    chosen = src["conformers"][:top_n]
    rows, ver = [], {}
    for k, c in enumerate(chosen):
        progress("dft", k, len(chosen))
        t1 = time.time()
        try:
            if eng == "pyscf":
                r = dft.pyscf_energy(symbols, c["coords_A"], ent["charge"], uhf, fn, basis, disp)
                ver["pyscf"] = r["pyscf"]
            elif eng == "psi4":
                r = dft.psi4_run(symbols, c["coords_A"], ent["charge"], uhf, fn, basis, disp, run_dir,
                                 f"form{k + 1}", LIMITS["dft_run_wall_seconds"], "sp")
                ver["psi4"] = r["psi4"]
            elif eng == "orca":
                r = dft.orca_run(symbols, c["coords_A"], ent["charge"], uhf, fn, basis, disp, run_dir,
                                 f"form{k + 1}", LIMITS["dft_run_wall_seconds"], "sp")
                ver["orca"] = r["orca"]
            else:
                r = dft.gaussian_run(symbols, c["coords_A"], ent["charge"], uhf, fn, basis, disp, run_dir,
                                     f"form{k + 1}", LIMITS["dft_run_wall_seconds"], "sp")
                ver["gaussian"] = r["gaussian"]
        except Exception as ex:
            fail("dft_failed", f"DFT failed on form #{c['rank'] + 1}: {ex}", False)
        L(f"xTB form #{c['rank'] + 1}: DFT E={r['energy_eh']:.8f} Eh ({time.time() - t1:.1f}s)")
        rows.append({"src": c, "energy_eh": r["energy_eh"]})
    progress("ranking", len(chosen), len(chosen))
    order = sorted(range(len(rows)), key=lambda i: rows[i]["energy_eh"])
    e0 = rows[order[0]]["energy_eh"]
    w = [math.exp(-(rows[i]["energy_eh"] - e0) * HARTREE_TO_KCAL / (KB_KCAL * 298.15)) for i in order]
    Z = sum(w)
    heavy_mask = np.array([s != "H" for s in symbols])
    best_xyz = rows[order[0]]["src"]["coords_A"]
    confs = []
    for rank, (i, wi) in enumerate(zip(order, w)):
        r_, c = rows[i], rows[i]["src"]
        rel = r_["energy_eh"] - e0
        _, rmsd = chem.kabsch_align(best_xyz, c["coords_A"], heavy_mask)
        confs.append({
            "rank": rank, "id": c["id"], "energy_eh": r_["energy_eh"], "rel_energy_eh": rel,
            "rel_energy_kcal_mol": rel * HARTREE_TO_KCAL, "rel_energy_kj_mol": rel * HARTREE_TO_KJ,
            "population_298K": wi / Z, "in_window": True, "converged": True, "opt_steps": None,
            "fmax_final_eV_A": None, "homo_ev": None, "lumo_ev": None, "homo_lumo_gap_ev": None,
            "dipole_au": c.get("dipole_au"), "dipole_debye": c.get("dipole_debye"),
            "heavy_atom_rmsd_to_best_A": rmsd, "duplicates": c.get("duplicates", []), "coords_A": c["coords_A"],
            "xtb_rank": c["rank"], "xtb_rel_energy_kcal_mol": c["rel_energy_kcal_mol"],
            "rank_change": c["rank"] - rank, "delta_vs_xtb_kcal_mol": rel * HARTREE_TO_KCAL - c["rel_energy_kcal_mol"],
        })
    n = len(confs)
    d2 = sum((c["rank"] - c["xtb_rank"]) ** 2 for c in confs)
    spearman = 1 - 6 * d2 / (n * (n * n - 1)) if n > 2 else None
    moved = sum(1 for c in confs if c["rank_change"] != 0)
    refine = {"engine": eng, "functional": fn, "basis": basis, "dispersion": disp, "geometry_method": src["method"],
              "energy_level": f"{fn}{'-D3(BJ)' if disp else ''}/{basis} single point",
              "geometry_level": f"{src['method']} optimised geometry (NOT re-optimised at DFT level)",
              "source_run_id": src["run_id"], "forms_refined": n, "forms_in_source": len(src["conformers"]),
              "spearman_rank_correlation": spearman, "forms_whose_rank_changed": moved,
              "same_best_form": confs[0]["xtb_rank"] == 0,
              "max_abs_diff_vs_xtb_kcal_mol": max(abs(c["delta_vs_xtb_kcal_mol"]) for c in confs)}
    (run_dir / "conformers_dft_ranked.xyz").write_text("".join(
        xyz_block(symbols, c["coords_A"], f"dft_rank={c['rank'] + 1} xtb_rank={c['xtb_rank'] + 1} E={c['energy_eh']:.10f} Eh "
                  f"rel={c['rel_energy_kcal_mol']:.4f} kcal/mol {label}") for c in confs))
    result = {
        "status": "done", "molecule": src["molecule"], "symbols": symbols, "protocol": proto, "attempt": job["attempt"],
        "versions": {**engine.versions(), **ver}, "method_label": label,
        "counts": {"requested": len(chosen), "candidates": len(chosen), "stereo_filtered": 0, "converged": n,
                   "not_converged": 0, "discarded": 0, "duplicates_removed": 0, "unique": n},
        "conformers": confs, "not_converged": [], "discarded": [], "vibrations": None, "refine": refine,
        "wall_s": time.time() - t0,
        "units": {"energy_total": "Eh (Hartree)", "energy_relative": "kcal/mol and kJ/mol (and Eh)",
                  "geometry": "Angstrom", "frequency": "cm^-1", "dipole": "a.u. (e*Bohr) and Debye"},
        "notes": [f"DFT single points ({label}): energies at fixed xTB geometries, no DFT geometry optimisation.",
                  "Electronic energies only (no thermal or entropy corrections). Gas phase.",
                  "Relative energies are only meaningful between forms of the same molecule."],
    }
    write_json(run_dir / "result.json", result)
    L(f"done: {n} forms, best=xTB #{confs[0]['xtb_rank'] + 1}, spearman={spearman}")
    log.close()


if __name__ == "__main__":
    rd = Path(sys.argv[1])
    try:
        main(rd)
    except SystemExit:
        raise
    except MemoryError:
        write_json(rd / "result.json", {"status": "failed", "error": {
            "code": "out_of_memory", "message": "Memory limit reached.", "recoverable": False}})
    except Exception as ex:
        write_json(rd / "result.json", {"status": "failed", "error": {
            "code": "worker_exception", "message": f"{type(ex).__name__}: {ex}",
            "trace": traceback.format_exc()[-1500:], "recoverable": False}})
