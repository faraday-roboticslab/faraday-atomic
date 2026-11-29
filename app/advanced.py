"""Long analyses that run as background jobs (separate process, wall-time limit, progress file):

- dft_opt  : DFT geometry optimisation (PySCF Kohn-Sham + geomeTRIC), starting from an xTB conformer
- ml       : ANI-2x machine-learned potential (TorchANI): re-ranking of the xTB forms, ML relaxation, ensemble spread
- pka      : aqueous pKa, calibrated GFN2-xTB/ALPB(water) deprotonation energies (see app/pka.py)
- dock     : AutoDock Vina docking into a receptor (bundled 1IEP example or the user's PDB / PDBQT)

Every number comes from these programs. When one is missing the job is refused with `engine_unavailable`.
Imported receptor files are parsed as data only (Meeko / Vina readers), never executed.
"""
from __future__ import annotations

import importlib.metadata as md
import json
import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
ENGINES = ROOT / ".engines"
RECEPTORS = Path(__file__).resolve().parent / "receptors"
ANI_SHA256 = "ad5c45c9722d32d07fe19894d931bc1e4c64dacaeb4090129e4363614ba98bf9"
ANI_URL = "https://github.com/roitberg-group/torchani_model_zoo/releases/download/v0.1/ani2x_state_dict.pt"
ANI_ELEMENTS = {"H", "C", "N", "O", "F", "S", "Cl"}
# The ANI family, with what each one was trained on. ANI-1x and ANI-1ccx cover only H C N O; ANI-1ccx is transfer
# learned to CCSD(T)/CBS, so it is the accurate one on the elements it knows.
ML_MODELS = {
    "ANI-2x": {"fn": "ANI2x", "file": "ani2x_state_dict.pt", "elements": ANI_ELEMENTS,
               "target": "wB97X/6-31G(d)", "note": "the general-purpose choice: seven elements"},
    "ANI-1ccx": {"fn": "ANI1ccx", "file": "ani1ccx_state_dict.pt", "elements": {"H", "C", "N", "O"},
                 "target": "CCSD(T)/CBS (transfer learning)", "note": "the most accurate, but H C N O only"},
    "ANI-1x": {"fn": "ANI1x", "file": "ani1x_state_dict.pt", "elements": {"H", "C", "N", "O"},
               "target": "wB97X/6-31G(d)", "note": "H C N O only; superseded by ANI-2x"},
}
EV_PER_EH = 27.211386245988
KCAL_PER_EH = 627.5094740631
from .config import LIMITS

DFT_OPT_MAX_ATOMS = LIMITS["dft_opt_max_atoms_pyscf"]          # with the bundled PySCF
DFT_OPT_MAX_ATOMS_EXT = LIMITS["dft_opt_max_atoms_external"]   # with the user's own ORCA or Gaussian
WALL = {"dft_opt": LIMITS["dft_opt_wall_seconds"], "ml": 600, "pka": 1200, "dock": 900, "screen": 3000,
        "tautomers": 900, "bde": 1800, "redox": 1800, "periodic": 600, "adme": 120,
        "mmgbsa": int(os.environ.get("ATOMIC_MMGBSA_WALL_S", 3600)),
        "hydration": int(os.environ.get("ATOMIC_FEP_WALL_S", 14400)),
        "abfe": int(os.environ.get("ATOMIC_FEP_WALL_S", 14400)),
        "rbfe": int(os.environ.get("ATOMIC_RBFE_WALL_S", 28800)),
        "fold": int(os.environ.get("ATOMIC_FOLD_WALL_S", 7200))}
MAX_SCREEN_LIGANDS = int(os.environ.get("ATOMIC_MAX_SCREEN_LIGANDS", 50))


def opt_max_atoms(eng):
    """PySCF runs in-process and is the slow one here; Psi4, ORCA and Gaussian are compiled programs."""
    return DFT_OPT_MAX_ATOMS if eng == "pyscf" else DFT_OPT_MAX_ATOMS_EXT
MAX_RECEPTOR_BYTES = 4_000_000


class JobError(Exception):
    def __init__(self, code, msg):
        super().__init__(msg)
        self.code, self.msg = code, msg


# ------------------------------------------------------------------ availability
def _ver(p):
    try:
        return md.version(p)
    except Exception:
        return None


def ani_weights(model="ANI-2x") -> Path:
    return ENGINES / "torchani" / "StateDicts" / ML_MODELS[model]["file"]


def ml_models_installed() -> list[str]:
    return [k for k, v in ML_MODELS.items() if (ENGINES / "torchani" / "StateDicts" / v["file"]).exists()]


def dft_engines() -> list[str]:
    """DFT engines that can really run a geometry optimisation here, in the order they are offered."""
    from . import dft
    out = []
    if _ver("pyscf") and _ver("geometric"):
        out.append("pyscf")
    if dft.psi4_path():
        out.append("psi4")
    if dft.orca_path():
        out.append("orca")
    if dft.gaussian_path():
        out.append("gaussian")
    return out


def _fe_av():
    from . import freeenergy as F
    return F.available()


def _fold_av():
    from . import freeenergy as F
    return F.fold_available()


def _gpu_av():
    from . import dft as D
    return {**D.gpu_info(), "ok": D.gpu_info()["available"]}


def availability() -> dict:
    w = ani_weights()
    return {
        "dft_opt": {"ok": bool(_ver("pyscf") and _ver("geometric")), "pyscf": _ver("pyscf"), "geometric": _ver("geometric"),
                    "engines": dft_engines(), "max_atoms": {"pyscf": DFT_OPT_MAX_ATOMS, "psi4": DFT_OPT_MAX_ATOMS_EXT,
                                                            "orca": DFT_OPT_MAX_ATOMS_EXT,
                                                            "gaussian": DFT_OPT_MAX_ATOMS_EXT}},
        "ml": {"ok": bool(_ver("torch") and _ver("torchani") and w.exists()), "torch": _ver("torch"),
               "torchani": _ver("torchani"), "weights": w.exists(), "model": "ANI-2x",
               "models": ml_models_installed(),
               "catalogue": {k: {"target": v["target"], "elements": sorted(v["elements"]), "note": v["note"]}
                             for k, v in ML_MODELS.items()}},
        "pka": {"ok": (Path(__file__).with_name("pka_calibration.json")).exists()},
        "dock": {"ok": bool(_ver("vina") and _ver("meeko")), "vina": _ver("vina"), "meeko": _ver("meeko"),
                 "receptors": sorted(p.stem for p in RECEPTORS.glob("*.json"))},
        "screen": {"ok": bool(_ver("vina") and _ver("meeko")), "max_ligands": MAX_SCREEN_LIGANDS},
        "adme": {"ok": True},
        "fep": _fe_av(), "mmgbsa": _fe_av(), "hydration": _fe_av(), "abfe": _fe_av(), "rbfe": _fe_av(),
        "gpu": _gpu_av(), "fold": _fold_av(),
        "tautomers": {"ok": True}, "bde": {"ok": True, "dft": bool(_ver("pyscf"))},
        "redox": {"ok": True, "dft": bool(_ver("pyscf"))}, "periodic": {"ok": True},
    }


# ------------------------------------------------------------------ job registry
_jobs: dict[str, dict] = {}
_lock = threading.Lock()


def job_key(run_id, kind, tag):
    return f"{run_id}:{kind}:{tag}"


def status(run_dir: Path, key: str, tag_file: str):
    out = run_dir / f"job_{tag_file}.json"
    with _lock:
        j = dict(_jobs.get(key) or {})
    if out.exists() and j.get("state") in (None, "done"):
        try:
            return {"state": "done", "result": json.loads(out.read_text())}
        except Exception:
            pass
    if not j:
        return {"state": "none"}
    prog = run_dir / f"job_{tag_file}.progress"
    if prog.exists():
        try:
            j["progress"] = json.loads(prog.read_text())
        except Exception:
            pass
    j["elapsed_s"] = round(time.time() - j.get("t0", time.time()), 1)
    j.pop("t0", None)
    return j


def start(run_dir: Path, key: str, tag_file: str, kind: str, payload: dict):
    with _lock:
        if (_jobs.get(key) or {}).get("state") == "running":
            return {"state": "running"}
        _jobs[key] = {"state": "running", "kind": kind, "t0": time.time()}
    inp = run_dir / f"job_{tag_file}.in.json"
    inp.write_text(json.dumps(payload))
    threading.Thread(target=_run, args=(run_dir, key, tag_file, kind, inp), daemon=True).start()
    return {"state": "running"}


def _run(run_dir, key, tag_file, kind, inp):
    out, err, prog = (run_dir / f"job_{tag_file}.json", run_dir / f"job_{tag_file}.err",
                      run_dir / f"job_{tag_file}.progress")
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(run_dir), "OMP_NUM_THREADS": "2",
           "TORCHANI_NO_WARN_EXTENSIONS": "1", "PYTHONPATH": str(ROOT)}
    # the user's own licensed engines live outside Atomic: pass through what they need to start
    for k in ("ORCA_PATH", "GAUSSIAN_PATH", "g16root", "g09root", "GAUSS_EXEDIR", "LD_LIBRARY_PATH",
              "ATOMIC_DATA_DIR", "ATOMIC_DFT_OPT_WALL_S"):
        if os.environ.get(k):
            env[k] = os.environ[k]
    cmd = [sys.executable, "-m", "app.advanced", kind, str(inp), str(out), str(prog)]
    state, msg = "failed", None
    try:
        p = subprocess.run(cmd, cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=WALL[kind])
        if p.returncode == 0 and out.exists():
            state = "done"
        else:
            try:
                msg = json.loads(err.read_text())["msg"]
            except Exception:
                msg = (p.stderr or "job failed").strip().splitlines()[-1][:300] if p.stderr else "job failed"
    except subprocess.TimeoutExpired:
        msg = f"Stopped after the {WALL[kind]} s limit."
    with _lock:
        _jobs[key].update(state=state, error=msg)


def _progress(path, **kw):
    if path:
        Path(path).write_text(json.dumps(kw))


# ------------------------------------------------------------------ DFT geometry optimisation
def dft_opt(job, prog=None):
    eng = job.get("engine", "pyscf")
    if eng in ("orca", "gaussian", "psi4"):
        return _dft_opt_external(job, eng, prog)
    return _dft_opt_pyscf(job, prog)


def _dft_opt_external(job, eng, prog=None):
    """Geometry optimisation run by the user's own ORCA or Gaussian. Atomic writes the input from a fixed template
    (no user text reaches the command line), launches the program, and reads the final geometry and energy back."""
    from . import dft as D
    sym, xyz0 = job["symbols"], np.asarray(job["coords_A"], float)
    if len(sym) > DFT_OPT_MAX_ATOMS_EXT:
        raise JobError("too_large", f"This optimisation is limited to {DFT_OPT_MAX_ATOMS_EXT} atoms.")
    fn, basis, disp = job.get("functional", "PBE0"), job.get("basis", "def2-SVP"), job.get("dispersion", "d3bj")
    run = {"orca": D.orca_run, "gaussian": D.gaussian_run, "psi4": D.psi4_run}[eng]
    _progress(prog, step=0, msg=f"{eng} optimisation running")
    t = time.time()
    try:
        r = run(sym, xyz0, int(job["charge"]), int(job["uhf"]), fn, basis, disp,
                Path(job.get("workdir") or ROOT / "data"), f"opt_{job['conformer_id']}", WALL["dft_opt"] - 30, "opt")
    except FileNotFoundError:
        raise JobError("engine_unavailable", f"{eng.upper()} is not installed on this server.")
    except subprocess.TimeoutExpired:
        raise JobError("timeout", f"{eng.upper()} did not finish within {WALL['dft_opt']} s.")
    except Exception as ex:
        raise JobError("failed", f"{eng.upper()}: {str(ex)[:300]}")
    xyz = np.asarray(r["coords_A"], float)
    if len(xyz) != len(sym):
        raise JobError("failed", f"{eng.upper()} returned {len(xyz)} atoms for a molecule of {len(sym)}.")
    from .chem import kabsch_align
    heavy = np.array([s != "H" for s in sym])
    _, rmsd = kabsch_align(xyz0, xyz, heavy if heavy.sum() >= 3 else np.ones(len(sym), bool))
    label = f"{fn}{'-D3(BJ)' if disp else ''}/{basis}"
    return {"kind": "dft_opt", "conformer_id": job["conformer_id"], "method": label, "engine": eng,
            "converged": bool(r.get("converged")), "steps": None, "energy_eh": r["energy_eh"],
            "energy_start_eh": None, "relaxation_kcal_mol": None,
            "heavy_atom_rmsd_to_xtb_A": round(float(rmsd), 3), "symbols": sym, "coords_A": xyz.tolist(),
            "trajectory": [], "wall_s": round(time.time() - t, 1),
            "programs": {eng: r.get(eng)},
            "notes": [f"Full geometry optimisation at {label}, run by your own {eng.upper()} install.",
                      "Atomic wrote the input from a fixed template and read the final geometry back; it does not control what your build of the program does internally.",
                      "Gas phase unless your install applies its own defaults. Energies are electronic energies."]}


def _dft_opt_pyscf(job, prog=None):
    from pyscf import dft, gto, lib
    from pyscf.geomopt.geometric_solver import kernel as geo_kernel
    import logging
    logging.getLogger("geometric").setLevel(logging.ERROR)
    lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", 2)))
    sym, xyz0 = job["symbols"], np.asarray(job["coords_A"], float)
    if len(sym) > DFT_OPT_MAX_ATOMS:
        raise JobError("too_large", f"With the bundled PySCF, DFT geometry optimisation is limited to "
                                    f"{DFT_OPT_MAX_ATOMS} atoms (measured: it gets impractically slow above that). "
                                    f"With your own ORCA or Gaussian the limit is {DFT_OPT_MAX_ATOMS_EXT}.")
    fn, basis, disp = job.get("functional", "PBE0"), job.get("basis", "def2-SVP"), job.get("dispersion", "d3bj")
    mol = gto.M(atom=[(s, tuple(c)) for s, c in zip(sym, xyz0)], basis=basis, charge=int(job["charge"]),
                spin=int(job["uhf"]), unit="Angstrom", verbose=0)
    mf = (dft.RKS(mol) if job["uhf"] == 0 else dft.UKS(mol)).density_fit()
    mf.xc = fn
    if disp:
        mf.disp = disp
    mf.conv_tol = 1e-9
    traj = []

    def cb(env):
        e = float(env["energy"])
        g = np.asarray(env.get("gradients", np.zeros(1)))
        traj.append({"step": len(traj) + 1, "energy_eh": e, "grad_max_eh_bohr": float(np.abs(g).max())})
        _progress(prog, step=len(traj), energy_eh=e, msg=f"step {len(traj)}")

    _progress(prog, step=0, msg="first SCF")
    t = time.time()
    conv, mol_eq = geo_kernel(mf, maxsteps=int(job.get("max_steps", 60)), callback=cb)
    xyz = mol_eq.atom_coords(unit="Angstrom")
    mf2 = (dft.RKS(mol_eq) if job["uhf"] == 0 else dft.UKS(mol_eq)).density_fit()
    mf2.xc = fn
    if disp:
        mf2.disp = disp
    e_final = float(mf2.kernel())
    from .chem import kabsch_align
    heavy = np.array([s != "H" for s in sym])
    _, rmsd = kabsch_align(xyz0, xyz, heavy if heavy.sum() >= 3 else np.ones(len(sym), bool))
    label = f"{fn}{'-D3(BJ)' if disp else ''}/{basis}"
    return {"kind": "dft_opt", "conformer_id": job["conformer_id"], "method": label, "engine": "pyscf", "converged": bool(conv),
            "steps": len(traj), "energy_eh": e_final, "energy_start_eh": traj[0]["energy_eh"] if traj else None,
            "relaxation_kcal_mol": (traj[0]["energy_eh"] - e_final) * KCAL_PER_EH if traj else None,
            "heavy_atom_rmsd_to_xtb_A": round(rmsd, 3), "symbols": sym, "coords_A": xyz.tolist(),
            "trajectory": traj, "wall_s": round(time.time() - t, 1),
            "programs": {"pyscf": _ver("pyscf"), "geometric": _ver("geometric")},
            "notes": [f"Full geometry optimisation at {label} with geomeTRIC (default convergence criteria).",
                      "Gas phase. Energies are electronic energies (no zero-point or thermal corrections).",
                      "Compare with the xTB geometry by the heavy-atom RMSD shown."]}


# ------------------------------------------------------------------ ANI-2x
def _ani(model="ANI-2x"):
    import torchani
    import torchani.paths as P
    if model not in ML_MODELS:
        raise JobError("unsupported", f"Unknown model. Installed: {ml_models_installed() or 'none'}.")
    P.set_data_dir(str(ENGINES / "torchani"))
    if not ani_weights(model).exists():
        raise JobError("engine_unavailable", f"{model} weights are not installed (Engines panel > Install).")
    return getattr(torchani.models, ML_MODELS[model]["fn"])()


def ml(job, prog=None):
    import torch
    from ase import Atoms
    from ase.optimize import LBFGS
    name = job.get("model", "ANI-2x")
    spec = ML_MODELS.get(name) or ML_MODELS["ANI-2x"]
    bad = sorted(set(job["symbols"]) - spec["elements"])
    if bad:
        raise JobError("unsupported", f"{name} covers {', '.join(sorted(spec['elements']))} only "
                                      f"(found {', '.join(bad)}).")
    if job["charge"] != 0 or job["uhf"] != 0:
        raise JobError("unsupported", f"{name} is trained on neutral closed-shell molecules.")
    model = _ani(name)
    calc = model.ase()
    sym = job["symbols"]
    nums = torch.tensor([[Atoms(sym).numbers[i] for i in range(len(sym))]])
    rows = []
    for k, c in enumerate(job["conformers"]):
        _progress(prog, step=k + 1, total=len(job["conformers"]), msg=f"form {k + 1}")
        x = torch.tensor([c["coords_A"]], dtype=torch.float32)
        out = model.energies_qbcs((nums, x))
        e_sp = float(out.energies[0]) ; qbc = float(out.qbcs[0])
        at = Atoms(sym, positions=c["coords_A"]); at.calc = calc
        LBFGS(at, logfile=None, maxstep=0.1).run(fmax=0.01, steps=300)
        e_opt = float(at.get_potential_energy()) / EV_PER_EH
        rows.append({"id": c["id"], "xtb_rel_kcal": c["rel_energy_kcal_mol"], "ani_sp_eh": e_sp, "ani_opt_eh": e_opt,
                     "qbc_kcal": qbc * KCAL_PER_EH, "coords_A": at.get_positions().tolist()})
    e0s, e0o = min(r["ani_sp_eh"] for r in rows), min(r["ani_opt_eh"] for r in rows)
    for r in rows:
        r["ani_sp_rel_kcal"] = round((r["ani_sp_eh"] - e0s) * KCAL_PER_EH, 2)
        r["ani_opt_rel_kcal"] = round((r["ani_opt_eh"] - e0o) * KCAL_PER_EH, 2)
        r["qbc_kcal"] = round(r["qbc_kcal"], 3)
    a = np.array([r["xtb_rel_kcal"] for r in rows]); b = np.array([r["ani_opt_rel_kcal"] for r in rows])
    rho = None
    if len(rows) >= 3:
        ra, rb = a.argsort().argsort(), b.argsort().argsort()
        rho = float(np.corrcoef(ra, rb)[0, 1])
    rho_lim = 0.23 * np.sqrt(len(sym))  # ANI-1x query-by-committee criterion, kcal/mol
    flagged = [r["id"] for r in rows if r["qbc_kcal"] > rho_lim]
    best = min(rows, key=lambda r: r["ani_opt_rel_kcal"])
    return {"kind": "ml", "model": f"{name} (network ensemble, trained on {spec['target']})", "model_name": name,
            "programs": {"torch": _ver("torch"), "torchani": _ver("torchani")}, "forms": rows,
            "spearman_xtb_vs_ani": rho, "best_form_ani": best["id"], "best_form_xtb": rows[0]["id"],
            "qbc_limit_kcal": round(float(rho_lim), 2), "out_of_domain": flagged,
            "notes": ["ANI-2x energies on the xTB geometries (single point) and after relaxation with ANI-2x forces.",
                      "Ensemble spread (QBC) above 0.23 kcal/mol x sqrt(atoms) means the molecule is outside the training data: trust that form less.",
                      "Gas phase, neutral molecules, elements H C N O F S Cl."]}


# ------------------------------------------------------------------ ADME-Tox, free energy
def adme_job(job, prog=None):
    from . import adme as A
    try:
        return A.profile(job["smiles"])
    except A.AdmeError as ex:
        raise JobError(ex.code, ex.msg)


def _fe(kind):
    def run(job, prog=None):
        from . import freeenergy as F
        try:
            if kind == "mmgbsa":
                return F.mmgbsa(job["receptor_pdb"], job["ligand_sdf"], job["workdir"], job.get("tag", "pose"),
                                job.get("n_frames", 1), prog=prog)
            if kind == "hydration":
                return F.hydration(job["smiles"], job["workdir"], job.get("preset", "quick"), prog=prog)
            if kind == "abfe":
                return F.binding(job["smiles"], job["receptor_pdb"], job["workdir"], job.get("preset", "quick"),
                                 prog=prog)
            if kind == "fold":
                return F.fold(job["sequence"], job["workdir"], prog=prog)
            return F.relative(job["smiles"], job["smiles_b"], job["receptor_pdb"], job["workdir"],
                              job.get("preset", "quick"), prog=prog)
        except F.FreeEnergyError as ex:
            raise JobError(ex.code, ex.msg)
    return run


# ------------------------------------------------------------------ catalogue workflows (tautomers, BDE, redox)
def _catalog(kind):
    def run(job, prog=None):
        from . import catalog as C
        _progress(prog, step=1, msg=kind)
        try:
            return getattr(C, {"tautomers": "tautomers", "bde": "bde", "redox": "redox"}[kind])(**job)
        except C.CatalogError as ex:
            raise JobError(ex.code, ex.msg)
    return run


# ------------------------------------------------------------------ pKa
def pka_job(job, prog=None):
    from . import pka
    _progress(prog, step=1, msg="neutral and ionised forms")
    try:
        return pka.predict(job["smiles"])
    except ValueError as ex:
        raise JobError("unsupported", str(ex))


# ------------------------------------------------------------------ docking
def _box_from_hetatm(pdb_text):
    pts = []
    for ln in pdb_text.splitlines():
        if ln.startswith("HETATM") and ln[17:20].strip() not in ("HOH", "WAT", "NA", "CL", "K", "MG", "ZN", "CA", "SO4", "PO4", "GOL", "EDO"):
            try:
                pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            except ValueError:
                pass
    if len(pts) < 6:
        return None
    p = np.array(pts)
    return p.mean(0).tolist(), np.clip(p.max(0) - p.min(0) + 10.0, 16, 30).tolist()


def prepare_receptor(text, name):
    """PDB or PDBQT text -> rigid PDBQT text. PDB is parsed by Meeko (hydrogens recommended)."""
    if len(text.encode()) > MAX_RECEPTOR_BYTES:
        raise JobError("too_large", "Receptor file is larger than 4 MB.")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not any(ln.startswith(("ATOM", "HETATM")) for ln in lines):
        raise JobError("bad_input", "No ATOM records: the receptor must be a PDB or PDBQT file.")
    if name.lower().endswith(".pdbqt"):
        keep = [ln for ln in lines if ln.startswith(("ATOM", "HETATM", "TER", "REMARK", "ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF", "END"))]
        return "\n".join(keep) + "\n", None
    box = _box_from_hetatm(text)
    protein = "\n".join(ln for ln in lines if ln.startswith(("ATOM", "TER", "END")))
    from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer, ResidueChemTemplates
    try:
        poly = Polymer.from_pdb_string(protein, ResidueChemTemplates.create_from_defaults(), MoleculePreparation(), allow_bad_res=True)
        rigid, _ = PDBQTWriterLegacy.write_from_polymer(poly)
    except Exception as ex:
        raise JobError("bad_input", f"Meeko could not prepare the receptor: {str(ex)[:200]}. Add hydrogens (e.g. with PDBFixer or reduce) or upload a PDBQT.")
    return rigid, box


def dock(job, prog=None):
    from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign
    from vina import Vina
    wd = Path(job["workdir"])
    ref = None
    if job.get("receptor") in [p.stem for p in RECEPTORS.glob("*.json")]:
        meta = json.loads((RECEPTORS / f"{job['receptor']}.json").read_text())
        rec_pdbqt = (RECEPTORS / meta["pdbqt"]).read_text()
        center, size = job.get("center") or meta["center"], job.get("size") or meta["size"]
        if meta.get("ligand_sdf"):
            ref = Chem.MolFromMolFile(str(RECEPTORS / meta["ligand_sdf"]), removeHs=False)
        rec_label = meta["label"]
    else:
        _progress(prog, step=1, msg="preparing receptor")
        rec_pdbqt, auto_box = prepare_receptor(job["receptor_text"], job.get("receptor_name", "receptor.pdb"))
        center = job.get("center") or (auto_box[0] if auto_box else None)
        size = job.get("size") or (auto_box[1] if auto_box else [22, 22, 22])
        if center is None:
            raise JobError("bad_input", "Give the box centre (x, y, z in Angstrom) or upload a PDB that still contains its ligand (HETATM).")
        rec_label = job.get("receptor_name", "uploaded receptor")
    (wd / "receptor.pdbqt").write_text(rec_pdbqt)
    mol = Chem.MolFromSmiles(job["smiles"])
    if mol is None or mol.GetNumHeavyAtoms() > 60:
        raise JobError("bad_input", "Ligand must be a valid molecule with at most 60 heavy atoms.")
    mh = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mh, randomSeed=int(job.get("seed", 42))) != 0:
        raise JobError("bad_input", "Could not build a 3D ligand.")
    AllChem.MMFFOptimizeMolecule(mh)
    setup = MoleculePreparation().prepare(mh)[0]
    lig, ok, err = PDBQTWriterLegacy.write_string(setup)
    if not ok:
        raise JobError("bad_input", f"Ligand preparation failed: {err}")
    _progress(prog, step=2, msg="Vina maps and search")
    v = Vina(sf_name="vina", cpu=int(os.environ.get("OMP_NUM_THREADS", 2)), seed=int(job.get("seed", 42)), verbosity=0)
    v.set_receptor(str(wd / "receptor.pdbqt"))
    v.set_ligand_from_string(lig)
    v.compute_vina_maps(center=[float(c) for c in center], box_size=[float(s) for s in size])
    t = time.time()
    v.dock(exhaustiveness=int(job.get("exhaustiveness", 8)), n_poses=9)
    en = v.energies(n_poses=9)
    pdbqt = v.poses(n_poses=9)
    (wd / "docked_poses.pdbqt").write_text(pdbqt)
    poses = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(pdbqt, is_dlg=False, skip_typing=True))[0]
    out = []
    for k in range(poses.GetNumConformers()):
        rms = None
        if ref is not None:
            try:
                rms = round(float(rdMolAlign.CalcRMS(Chem.RemoveHs(poses), Chem.RemoveHs(ref), prbId=k)), 2)
            except Exception:
                rms = None
        xyz = poses.GetConformer(k).GetPositions()
        out.append({"pose": k + 1, "score_kcal_mol": round(float(en[k][0]), 2), "rmsd_to_crystal_A": rms,
                    "molblock": Chem.MolToMolBlock(poses, confId=k)})
    pocket = []
    cen = np.array(center, float)
    for ln in rec_pdbqt.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            try:
                p = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            except ValueError:
                continue
            if np.linalg.norm(p - cen) < max(size) * 0.75:
                pocket.append(ln[:66])
    return {"kind": "dock", "receptor": rec_label, "ligand_smiles": Chem.MolToSmiles(mol), "center": list(map(float, center)),
            "size": list(map(float, size)), "exhaustiveness": int(job.get("exhaustiveness", 8)), "poses": out,
            "pocket_pdb": "\n".join(pocket[:4000]), "wall_s": round(time.time() - t, 1),
            "programs": {"vina": _ver("vina"), "meeko": _ver("meeko")},
            "notes": ["AutoDock Vina score (kcal/mol): a ranking score, not a binding free energy.",
                      "Rigid receptor, flexible ligand, protonation as drawn (neutral SMILES unless charged in the input).",
                      "RMSD to the crystal ligand is shown only for the bundled example receptor."]}


# ------------------------------------------------------------------ virtual screening (batch docking)
def screen(job, prog=None):
    """Docks a library of ligands into one receptor and ranks them. Same Vina setup as a single docking run."""
    smis = [s.strip() for s in job["ligands"] if s.strip()][:MAX_SCREEN_LIGANDS]
    if len(smis) < 2:
        raise JobError("bad_input", "Give at least two ligands to screen.")
    rows, t0 = [], time.time()
    budget = WALL["screen"] - 60
    for k, smi in enumerate(smis):
        if time.time() - t0 > budget:
            rows.append({"smiles": smi, "score_kcal_mol": None, "error": "time budget reached"})
            continue
        _progress(prog, step=k + 1, total=len(smis), msg=smi[:40])
        try:
            one = dock({**job, "smiles": smi, "exhaustiveness": job.get("exhaustiveness", 8)}, None)
            best = one["poses"][0]
            rows.append({"smiles": one["ligand_smiles"], "score_kcal_mol": best["score_kcal_mol"],
                         "rmsd_to_crystal_A": best["rmsd_to_crystal_A"], "n_poses": len(one["poses"]),
                         "molblock": best["molblock"]})
        except JobError as ex:
            rows.append({"smiles": smi, "score_kcal_mol": None, "error": ex.msg})
        except Exception as ex:
            rows.append({"smiles": smi, "score_kcal_mol": None, "error": str(ex)[:150]})
    ok = [r for r in rows if r["score_kcal_mol"] is not None]
    if not ok:
        raise JobError("failed", "No ligand could be docked.")
    ok.sort(key=lambda r: r["score_kcal_mol"])
    for rank, r in enumerate(ok, 1):
        r["rank"] = rank
    failed = [r for r in rows if r["score_kcal_mol"] is None]
    return {"kind": "screen", "receptor": job.get("receptor") or job.get("receptor_name", "uploaded receptor"),
            "n_requested": len(smis), "n_docked": len(ok), "hits": ok, "failed": failed,
            "best": ok[0]["smiles"], "best_score": ok[0]["score_kcal_mol"], "wall_s": round(time.time() - t0, 1),
            "programs": {"vina": _ver("vina"), "meeko": _ver("meeko")},
            "notes": ["Every ligand is docked separately with the same box and settings, then ranked by its best score.",
                      "Vina scores rank poses of one ligand well; comparing different ligands by score is a rough "
                      "screen, not an affinity prediction. Larger molecules tend to score better for their size.",
                      "Use it to shortlist, then look at the poses and run real experiments on the shortlist."]}


KINDS = {"dft_opt": dft_opt, "ml": ml, "pka": pka_job, "dock": dock, "screen": screen,
         "tautomers": _catalog("tautomers"), "bde": _catalog("bde"), "redox": _catalog("redox"),
         "adme": adme_job, "mmgbsa": _fe("mmgbsa"), "hydration": _fe("hydration"), "abfe": _fe("abfe"),
         "rbfe": _fe("rbfe"), "fold": _fe("fold")}

if __name__ == "__main__":
    kind, inp, outp, prog = sys.argv[1:5]
    err = Path(outp).with_suffix(".err")
    try:
        res = KINDS[kind](json.loads(Path(inp).read_text()), prog)
        Path(outp).write_text(json.dumps(res))
    except JobError as ex:
        err.write_text(json.dumps({"code": ex.code, "msg": ex.msg}))
        sys.exit(2)
    except Exception as ex:  # report, never fake a result
        err.write_text(json.dumps({"code": "failed", "msg": f"{type(ex).__name__}: {str(ex)[:300]}"}))
        sys.exit(3)
