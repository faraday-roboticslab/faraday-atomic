"""Binding free energy: MM-GBSA rescoring and alchemical free energy perturbation.

Both run in the separate Python environment at .engines/fep, which carries OpenMM, OpenFF, openmmtools and pymbar.
That environment is installed on demand (Engines panel), because it is large and most users never need it.

What each one is, so nobody mistakes one for the other:

  MM-GBSA   minutes. An interaction energy with implicit solvent, no entropy. Ranks poses and close analogues.
            Absolute values are far too negative. Never a Kd.
  FEP       hours. A real free energy from molecular dynamics at a ladder of lambda values, analysed with MBAR.
            Reports its own statistical uncertainty and the overlap between neighbouring windows, which is what
            tells you whether the number can be trusted.

ABFE  = dG(decouple in complex) - dG(decouple in water), the absolute binding free energy of one ligand.
RBFE  = ABFE(B) - ABFE(A), which is what medicinal chemistry actually uses, since systematic errors cancel.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FEP_PYTHON = ROOT / ".engines" / "fep" / "bin" / "python"
WORKERS = {"fep": ROOT / "tools" / "fep_worker.py", "mmgbsa": ROOT / "tools" / "mmgbsa_worker.py"}
FOLD_WORKER = ROOT / "tools" / "fold_worker.py"

# Sampling presets. "quick" is for a first look on a couple of cores; "standard" is the smallest protocol worth
# quoting; "thorough" is what a real campaign would use and needs a machine to match.
PRESETS = {
    "quick":     {"n_lambda_elec": 3, "n_lambda_vdw": 6, "equilibration_steps": 1250, "production_steps": 5000},
    "standard":  {"n_lambda_elec": 5, "n_lambda_vdw": 8, "equilibration_steps": 2500, "production_steps": 25000},
    "thorough":  {"n_lambda_elec": 8, "n_lambda_vdw": 12, "equilibration_steps": 25000, "production_steps": 250000},
}
# Measured on this build: about 11 s of wall time per 1000 MD steps on two CPU cores for a 1300-atom water box.
SEC_PER_1000_STEPS_PER_1000_ATOMS = 8.5


class FreeEnergyError(Exception):
    def __init__(self, code, msg):
        super().__init__(msg)
        self.code, self.msg = code, msg


def available() -> dict:
    ok = FEP_PYTHON.is_file() and os.access(FEP_PYTHON, os.X_OK)
    info = {"ok": ok, "python": str(FEP_PYTHON) if ok else None, "presets": sorted(PRESETS)}
    if ok:
        try:
            out = subprocess.run([str(FEP_PYTHON), "-c",
                                  "import openmm,openmmtools,pymbar,openff.toolkit as t;"
                                  "print(openmm.__version__,openmmtools.__version__,pymbar.__version__,t.__version__);"
                                  "import openmm as m;print(','.join(m.Platform.getPlatform(i).getName() "
                                  "for i in range(m.Platform.getNumPlatforms())))"],
                                 capture_output=True, text=True, timeout=120)
            v, plats = out.stdout.strip().splitlines()[:2]
            o, t_, p, f = v.split()
            info.update(openmm=o, openmmtools=t_, pymbar=p, openff=f, platforms=plats.split(","),
                        gpu="CUDA" in plats or "OpenCL" in plats or "HIP" in plats)
        except Exception as ex:
            info.update(ok=False, error=str(ex)[:200])
    return info


def estimate_seconds(n_atoms, n_states, steps_per_state):
    return int(n_states * steps_per_state / 1000 * (n_atoms / 1000) * SEC_PER_1000_STEPS_PER_1000_ATOMS)


def _run_worker(kind, payload, workdir: Path, tag: str, timeout_s: int, prog_path=None):
    if not available()["ok"]:
        raise FreeEnergyError("engine_unavailable",
                              "The free energy environment is not installed (Engines panel > Free energy).")
    wd = Path(workdir) / kind / tag
    wd.mkdir(parents=True, exist_ok=True)
    inp, outp = wd / "in.json", wd / "out.json"
    inp.write_text(json.dumps(payload))
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(wd), "LANG": "C.UTF-8",
           "OPENMM_CPU_THREADS": str(payload.get("threads", 2))}
    try:
        p = subprocess.run([str(FEP_PYTHON), str(WORKERS[kind]), str(inp), str(outp),
                            str(prog_path) if prog_path else str(wd / "progress.json")],
                           cwd=str(wd), env=env, capture_output=True, text=True, timeout=timeout_s)
    except subprocess.TimeoutExpired:
        raise FreeEnergyError("timeout", f"Stopped after {timeout_s} s. Use a smaller preset or raise the limit.")
    if outp.exists():
        return json.loads(outp.read_text())
    err = outp.with_suffix(".err")
    msg = json.loads(err.read_text())["msg"] if err.exists() else (p.stderr or "").strip().splitlines()[-1:] or ["failed"]
    raise FreeEnergyError("failed", msg if isinstance(msg, str) else msg[0])


def mmgbsa(receptor_pdb, ligand_sdf, workdir, tag="pose", n_frames=1, min_steps=500, threads=2, wall_s=1800,
           prog=None):
    return _run_worker("mmgbsa", {"receptor_pdb": receptor_pdb, "ligand_sdf": ligand_sdf, "n_frames": int(n_frames),
                                  "min_steps": int(min_steps), "threads": int(threads)},
                       Path(workdir), tag, wall_s, prog)


def leg(ligand_smiles, workdir, which="solvent", receptor_pdb=None, preset="quick", tag=None, threads=2,
        wall_s=7200, prog=None):
    if which == "complex" and not receptor_pdb:
        raise FreeEnergyError("bad_input", "The complex leg needs a receptor.")
    payload = {"leg": which, "ligand_smiles": ligand_smiles, "threads": int(threads),
               **PRESETS.get(preset, PRESETS["quick"])}
    if receptor_pdb:
        payload["receptor_pdb"] = receptor_pdb
    return _run_worker("fep", payload, Path(workdir), tag or f"{which}_{preset}", wall_s, prog)


def hydration(ligand_smiles, workdir, preset="quick", **kw):
    """Hydration free energy: the opposite of the free energy of decoupling the ligand from water."""
    r = leg(ligand_smiles, workdir, "solvent", preset=preset, **kw)
    return {**r, "kind": "hydration",
            "notes": ["Hydration free energy from alchemical decoupling in explicit TIP3P water, analysed with MBAR.",
                      "The uncertainty quoted is statistical. A short run can still carry a systematic error from "
                      "the force field itself, which no amount of sampling removes.",
                      "Check min_neighbour_overlap: below about 0.03 the lambda ladder is too coarse and the "
                      "number should not be used."]}


def binding(ligand_smiles, receptor_pdb, workdir, preset="quick", threads=2, wall_s=7200, prog=None):
    """Absolute binding free energy: the two legs, complex minus solvent."""
    t0 = time.time()
    sol = leg(ligand_smiles, workdir, "solvent", preset=preset, tag="abfe_solvent", threads=threads,
              wall_s=wall_s, prog=prog)
    cpx = leg(ligand_smiles, workdir, "complex", receptor_pdb=receptor_pdb, preset=preset, tag="abfe_complex",
              threads=threads, wall_s=wall_s, prog=prog)
    dg = cpx["decoupling_dG_kcal_mol"] - sol["decoupling_dG_kcal_mol"]
    err = (cpx["uncertainty_kcal_mol"] ** 2 + sol["uncertainty_kcal_mol"] ** 2) ** 0.5
    return {"kind": "abfe", "ligand_smiles": ligand_smiles,
            "binding_free_energy_kcal_mol": round(dg, 2), "uncertainty_kcal_mol": round(err, 2),
            "solvent_leg": sol, "complex_leg": cpx, "preset": preset,
            "total_simulation_ns": round(sol["total_simulation_ns"] + cpx["total_simulation_ns"], 3),
            "wall_s": round(time.time() - t0, 1),
            "notes": ["Absolute binding free energy: decoupling the ligand inside the site, minus decoupling it in "
                      "water. A flat-bottom restraint keeps the decoupled ligand in the pocket; it costs no free "
                      "energy while the ligand stays inside it, and no standard-state correction is applied.",
                      "Absolute binding free energies are hard: a difference between two ligands (RBFE below) is "
                      "far more reliable than either absolute number, because the systematic errors cancel.",
                      "With a short preset on a couple of cores, treat the result as a sanity check, not a "
                      "prediction. The uncertainty printed is statistical only."]}


def relative(smiles_a, smiles_b, receptor_pdb, workdir, preset="quick", threads=2, wall_s=14400, prog=None):
    """RBFE: the difference in binding free energy between two ligands, through their two absolute cycles."""
    a = binding(smiles_a, receptor_pdb, Path(workdir) / "A", preset, threads, wall_s, prog)
    b = binding(smiles_b, receptor_pdb, Path(workdir) / "B", preset, threads, wall_s, prog)
    ddg = b["binding_free_energy_kcal_mol"] - a["binding_free_energy_kcal_mol"]
    err = (a["uncertainty_kcal_mol"] ** 2 + b["uncertainty_kcal_mol"] ** 2) ** 0.5
    return {"kind": "rbfe", "ligand_a": smiles_a, "ligand_b": smiles_b,
            "ddG_bind_kcal_mol": round(ddg, 2), "uncertainty_kcal_mol": round(err, 2),
            "better_binder": smiles_b if ddg < 0 else smiles_a, "a": a, "b": b, "preset": preset,
            "notes": ["Relative binding free energy as the difference of two absolute cycles. A negative value "
                      "means B binds more tightly than A.",
                      "Production RBFE normally transforms A into B directly in one simulation, which cancels more "
                      "error than taking two absolute cycles apart. This route is simpler and needs no atom "
                      "mapping, but it is noisier: read the uncertainty.",
                      "1.4 kcal/mol is one order of magnitude in affinity at room temperature."]}


# --------------------------------------------------------------------------- protein structure prediction
def fold_available() -> dict:
    """ESMFold needs transformers, torch and the 2.6 GB weights. Atomic ships none of them."""
    import importlib.metadata as md
    weights = Path(os.environ.get("ATOMIC_ESMFOLD_DIR") or (ROOT / ".engines" / "esmfold"))
    def ver(p):
        try:
            return md.version(p)
        except Exception:
            return None
    have = bool(ver("transformers") and ver("torch"))
    ready = (weights / "config.json").is_file()
    return {"ok": have and ready, "transformers": ver("transformers"), "torch": ver("torch"),
            "weights_dir": str(weights), "weights_present": ready,
            "model": "ESMFold v1", "max_residues": int(os.environ.get("ATOMIC_FOLD_MAX_RESIDUES", 300)),
            "reason": None if (have and ready) else
                      ("transformers or torch is missing" if not have else
                       "the weights are not downloaded (Engines panel, or set ATOMIC_ESMFOLD_DIR)")}


def fold(sequence, workdir, threads=2, wall_s=7200, prog=None):
    av = fold_available()
    if not av["ok"]:
        raise FreeEnergyError("engine_unavailable", f"Protein folding is not ready: {av['reason']}.")
    wd = Path(workdir) / "fold"
    wd.mkdir(parents=True, exist_ok=True)
    inp, outp = wd / "in.json", wd / "out.json"
    inp.write_text(json.dumps({"sequence": sequence, "threads": int(threads)}))
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(wd), "LANG": "C.UTF-8",
           "ATOMIC_ESMFOLD_DIR": av["weights_dir"], "OMP_NUM_THREADS": str(threads)}
    try:
        p = subprocess.run([sys.executable, str(FOLD_WORKER), str(inp), str(outp),
                            str(prog) if prog else str(wd / "progress.json")],
                           cwd=str(wd), env=env, capture_output=True, text=True, timeout=wall_s)
    except subprocess.TimeoutExpired:
        raise FreeEnergyError("timeout", f"Folding did not finish within {wall_s} s.")
    if outp.exists():
        return json.loads(outp.read_text())
    err = outp.with_suffix(".err")
    raise FreeEnergyError("failed", json.loads(err.read_text())["msg"] if err.exists()
                          else (p.stderr or "folding failed").strip().splitlines()[-1][:300])
