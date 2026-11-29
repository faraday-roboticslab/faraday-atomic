"""Faraday Atomic API + web app. The UI and the API call exactly the same functions."""
from __future__ import annotations

import io
import json
import os
import time
import zipfile
from contextlib import asynccontextmanager

import numpy as np
from fastapi import Depends, FastAPI, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

from . import advanced, analysis, chem, installer, crest, dft, engine, exports, explain, planner, scheduler, store
from .config import (ALLOWED_ELEMENTS, DEFAULT_PROTOCOL, DFT_BASIS, DFT_DISPERSION, DFT_ENGINES, DFT_FUNCTIONALS, LIMITS,
                     METHODS, SEARCH_ENGINES, SOLVENTS, WEB_DIR, WORKFLOWS)

EXAMPLES = {
    "flexible": {
        "label": "Propane-1,3-diol (flexible, intramolecular H-bond)",
        "text": "OCCCO propane-1,3-diol",
        "question": planner.DEFAULT_QUESTION,
    },
    "batch": {
        "label": "Batch of 6 inputs (includes an invalid SMILES and a salt)",
        "text": "CCCCC n-pentane\nOCCCO propane-1,3-diol\nCOCCOC 1,2-dimethoxyethane\n"
                "CC(=O)NCC N-ethylacetamide\nC1CC(C broken-smiles\n[Na+].[Cl-] sodium-chloride",
        "question": planner.DEFAULT_QUESTION,
    },
}


@asynccontextmanager
async def lifespan(app):
    store.init()
    scheduler.start()
    yield
    scheduler.stop()


app = FastAPI(title="Faraday Atomic API", version="1.0.0", lifespan=lifespan,
              description="Drop a molecule. Ask a question. Explore the answer in 3D.")


# ------------------------------------------------------------------------ auth
def project_ctx(request: Request):
    key = request.headers.get("x-project-key") or (request.query_params.get("key") if request.method == "GET" else None)
    p = store.project_by_key(key)
    if not p:
        raise HTTPException(401, "Missing or invalid project key (header X-Project-Key).")
    return p


# ------------------------------------------------------------------------ models
class ProjectIn(BaseModel):
    name: str | None = None


class SubmissionIn(BaseModel):
    text: str
    format: str | None = None
    question: str | None = None
    protocol_id: str | None = None
    options: dict | None = None
    example: str | None = None


class ProtocolIn(BaseModel):
    parent_id: str | None = None
    overrides: dict = {}
    name: str | None = None


class ReplayIn(BaseModel):
    protocol_id: str | None = None
    overrides: dict | None = None
    molecule_ids: list[str] | None = None


# ------------------------------------------------------------------------ helpers
def validate_protocol(cfg: dict) -> dict:
    c = {**DEFAULT_PROTOCOL, **cfg}
    unknown = set(c) - set(DEFAULT_PROTOCOL)
    if unknown:
        raise HTTPException(422, f"Unknown protocol parameter(s): {sorted(unknown)}")

    def rng(k, lo, hi, typ=float):
        try:
            v = typ(c[k])
        except Exception:
            raise HTTPException(422, f"{k} must be a number")
        if not lo <= v <= hi:
            raise HTTPException(422, f"{k} must be between {lo} and {hi}")
        c[k] = v

    if c["workflow"] not in WORKFLOWS:
        raise HTTPException(422, f"Unsupported workflow (supported: {WORKFLOWS})")
    if c["method"] not in METHODS:
        raise HTTPException(422, f"method must be one of {METHODS}")
    if c["solvent"] is not None and c["solvent"] not in SOLVENTS:
        raise HTTPException(422, f"solvent must be null (gas phase) or one of {SOLVENTS}")
    if c["search_engine"] not in SEARCH_ENGINES:
        raise HTTPException(422, f"search_engine must be one of {SEARCH_ENGINES}")
    if c["workflow"] == "dft_refine":
        if c["dft_engine"] not in DFT_ENGINES:
            raise HTTPException(422, f"dft_engine must be one of {DFT_ENGINES}")
        try:
            dft.validate(c["dft_engine"], c["dft_functional"], c["dft_basis"], c["dft_dispersion"])
        except ValueError as ex:
            raise HTTPException(422, str(ex))
        rng("dft_top_n", 1, LIMITS["dft_max_conformers"], int)  # a rigid molecule has a single form to refine
    else:
        for k in ("dft_engine", "dft_functional", "dft_basis", "dft_dispersion", "dft_top_n"):
            if c[k] is not None:
                raise HTTPException(422, f"{k} only applies to the dft_refine workflow")
    rng("max_conformers", 1, LIMITS["max_conformers"], int)
    rng("embed_seed", 0, 2 ** 31 - 1, int)
    rng("opt_fmax_eV_per_A", 0.001, 0.1)
    rng("opt_max_steps", 20, 2000, int)
    rng("dedupe_rmsd_A", 0.01, 1.0)
    rng("dedupe_energy_kcal_mol", 0.0, 5.0)
    rng("energy_window_kcal_mol", 0.5, 100.0)
    c["vibrations"] = bool(c["vibrations"])
    return c


def proto_label(pid, prid):
    p = store.get_protocol(pid, prid)
    return f"{p['name']} v{p['version']}" if p else prid


def load_result(run):
    f = scheduler.run_dir(run["project_id"], run["id"]) / "result.json"
    if f.exists():
        try:
            return json.loads(f.read_text())
        except Exception:
            return None
    return None


def run_public(r, light=True):
    return {"id": r["id"], "molecule_id": r["molecule_id"], "protocol_id": r["protocol_id"], "kind": r["kind"],
            "status": r["status"], "reason": r["reason"], "attempts": len(r["attempts"]),
            "parent_run_id": r["parent_run_id"], "created": r["created"], "started": r["started"],
            "finished": r["finished"], "cpu_s": r["cpu_s"], "progress": r["progress"], "summary": r["summary"],
            "error": r["error"]}


def latest_runs(pid, bid):
    by = {}
    for r in store.batch_runs(pid, bid):
        by[r["molecule_id"]] = r  # ordered by created: last wins
    return by


def batch_view(pid, bid):
    b = store.get_batch(pid, bid)
    if not b:
        raise HTTPException(404, "Batch not found")
    mols = store.batch_molecules(pid, bid)
    by = latest_runs(pid, bid)
    rows = []
    for m in mols:
        r = by.get(m["id"])
        rows.append({"molecule_id": m["id"], "name": m["name"], "format": m["fmt"], "input_status": m["input_status"],
                     "info": m["info"], "status": r["status"] if r else "blocked",
                     "run": run_public(r) if r else None,
                     "protocol": proto_label(pid, r["protocol_id"]) if r else None,
                     "block_reason": m["block_reason"]})
    counts = {s: sum(1 for x in rows if x["status"] == s) for s in ("pending", "running", "done", "blocked", "cancelled")}
    return {"id": b["id"], "question": b["question"], "plan": b["plan"], "source": b["source"],
            "is_example": bool(b["is_example"]), "created": b["created"], "counts": counts, "molecules": rows,
            "answer": explain.batch_answer(rows)}


def submit(pid, text, hint, question, options, protocol_id, source, is_example):
    if len(text.encode()) > LIMITS["max_upload_bytes"]:
        raise HTTPException(413, f"Input larger than {LIMITS['max_upload_bytes']} bytes.")
    entries = chem.parse_text(text, hint)
    if len(entries) > LIMITS["max_molecules_per_batch"]:
        raise HTTPException(413, f"{len(entries)} structures exceed the batch limit of "
                                 f"{LIMITS['max_molecules_per_batch']}. Split the file.")
    plan = planner.plan(question, options)
    if not plan["supported"]:
        return {"supported": False, "message": plan["message"], "plan": plan}
    if protocol_id:
        proto = store.get_protocol(pid, protocol_id)
        if not proto:
            raise HTTPException(404, "Protocol not found in this project")
    else:
        cfg = validate_protocol({**DEFAULT_PROTOCOL, **plan["params"]})
        proto = store.find_protocol_by_config(pid, cfg) or store.create_protocol(pid, "Conformer search", cfg)
    bid = store.create_batch(pid, question or planner.DEFAULT_QUESTION, plan, source, is_example)
    for i, e in enumerate(entries):
        mid = store.add_molecule(pid, bid, i, e)
        rid = store.create_run(pid, mid, proto["id"], status="pending" if e.status == "ok" else "blocked",
                               seed=proto["config"]["embed_seed"])
        mol = store.get_molecule(pid, mid)
        scheduler.prepare_run(store.get_run(pid, rid), mol, proto["config"])
        if e.status != "ok":
            err = next(i for i in e.issues if i["level"] == "error")
            store.update_run(rid, reason=err["message"], finished=time.time(),
                             error={"code": f"input_{err['code']}", "recoverable": False, "message": err["message"]})
    return {"supported": True, "batch": batch_view(pid, bid)}


# ------------------------------------------------------------------------ public/meta
@app.get("/api/health")
def health():
    return {"ok": True, "time": time.time()}


@app.get("/api/limits")
def limits():
    return {"limits": LIMITS, "supported_elements": sorted(ALLOWED_ELEMENTS), "methods": METHODS,
            "default_protocol": DEFAULT_PROTOCOL, "versions": engine.versions(),
            "llm_configured": bool(planner.LLM["api_key"])}


class InstallIn(BaseModel):
    engine: str


@app.get("/api/engines/install")
def install_status(request: Request):
    return {"allowed": installer.allowed(request.client.host if request.client else None), "jobs": installer.status()}


@app.post("/api/engines/install")
def install_engine(body: InstallIn, request: Request):
    if not installer.allowed(request.client.host if request.client else None):
        raise HTTPException(403, "Installation from the interface is only allowed from the server machine itself. "
                                 "Set ATOMIC_ALLOW_INSTALL=1 or install the engine at build time.")
    if body.engine not in installer.COMMANDS:
        raise HTTPException(422, "Only crest, pyscf, psi4, dock and ml can be installed here (ORCA and Gaussian are licensed).")
    return installer.start(body.engine)


@app.get("/api/engines")
def engines(request: Request):
    """What this server can really run. Nothing is advertised that is not installed."""
    cv = crest.version() if crest.path() else None
    return {
        "install": {"allowed": installer.allowed(request.client.host if request.client else None), "jobs": installer.status()},
        "xtb": {"available": True, "engine": "tblite", "version": engine.versions().get("tblite_python"), "methods": METHODS, "solvents": SOLVENTS},
        "search": {"builtin": {"available": True}, "crest": {"available": bool(crest.path()), "version": cv,
                   "hint": None if crest.path() else "Install CREST and set CREST_PATH (or put `crest` on the PATH).",
                   "path": crest.path(), "auto_install": os.environ.get("ATOMIC_AUTO_CREST", "1") != "0",
                   "install_log": crest.install_log()}},
        "dft": {"pyscf": {"available": bool(dft.pyscf_version()), "version": dft.pyscf_version()},
                "orca": {"available": bool(dft.orca_path()),
                         "hint": None if dft.orca_path() else "ORCA is licensed software: install it yourself and set ORCA_PATH."},
                "gpu": dft.gpu_info(),
                "psi4": {"available": bool(dft.psi4_path()), "path": dft.psi4_path(),
                         "hint": None if dft.psi4_path() else "Open source: install it from the Engines panel."},
                "gaussian": {"available": bool(dft.gaussian_path()), "path": dft.gaussian_path(),
                             "inputs_only": not dft.gaussian_path(),
                             "hint": None if dft.gaussian_path() else "Gaussian is commercial software Atomic never ships. Install your own licensed g16/g09 and set GAUSSIAN_PATH; Atomic then runs it."},
                "functionals": DFT_FUNCTIONALS, "basis_sets": DFT_BASIS, "dispersion": DFT_DISPERSION,
                "max_atoms": LIMITS["dft_max_atoms"], "max_forms": LIMITS["dft_max_conformers"],
                "opt": advanced.availability()["dft_opt"], "opt_max_atoms": advanced.DFT_OPT_MAX_ATOMS},
        "advanced": advanced.availability(),
    }


class RefineIn(BaseModel):
    engine: str = "pyscf"
    functional: str = "PBE0"
    basis: str = "def2-SVP"
    dispersion: str | None = "d3bj"
    top_n: int = 6


@app.post("/api/runs/{rid}/refine")
def refine_run(rid: str, body: RefineIn, p=Depends(project_ctx)):
    """DFT single points on the xTB geometries of a finished run: a new, linked, versioned result."""
    src = store.get_run(p["id"], rid)
    if not src:
        raise HTTPException(404, "Run not found")
    res = load_result(src)
    if src["status"] != "done" or not res or res.get("status") != "done":
        raise HTTPException(409, "Only a finished conformer search can be refined.")
    if res["protocol"].get("workflow") != "conformer_search":
        raise HTTPException(409, "Refine the xTB conformer search, not an existing DFT refinement.")
    if len(res["symbols"]) > LIMITS["dft_max_atoms"]:
        raise HTTPException(422, f"{len(res['symbols'])} atoms: the DFT limit of this project is {LIMITS['dft_max_atoms']}.")
    m = store.get_molecule(p["id"], src["molecule_id"])
    cfg = validate_protocol({**res["protocol"], "workflow": "dft_refine", "dft_engine": body.engine,
                             "dft_functional": body.functional, "dft_basis": body.basis,
                             "dft_dispersion": body.dispersion, "dft_top_n": min(body.top_n, len(res["conformers"]))})
    if body.engine == "orca" and not dft.orca_path():
        raise HTTPException(422, "ORCA is not installed on this server (set ORCA_PATH).")
    if body.engine == "psi4" and not dft.psi4_path():
        raise HTTPException(422, "Psi4 is not installed on this server (install it from the Engines panel).")
    if body.engine == "gaussian" and not dft.gaussian_path():
        raise HTTPException(422, "Gaussian is not installed on this server (set GAUSSIAN_PATH to your licensed g16/g09).")
    if body.engine == "pyscf" and not dft.pyscf_version():
        raise HTTPException(422, "PySCF is not installed on this server.")
    found = store.find_protocol_by_config(p["id"], cfg)
    proto = found or store.create_protocol(p["id"], "DFT refinement", cfg)
    return _new_run(p["id"], m, proto, src)


class SketchIn(BaseModel):
    smiles: str


@app.post("/api/sketch/depict")
def sketch_depict(body: SketchIn, p=Depends(project_ctx)):
    """2D coordinates (MOL block) of a SMILES, to open it in the molecule editor."""
    if len(body.smiles) > 2000:
        raise HTTPException(422, "SMILES too long")
    mol = Chem.MolFromSmiles(body.smiles.strip().split()[0] if body.smiles.strip() else "")
    if mol is None:
        raise HTTPException(422, "Invalid SMILES")
    AllChem.Compute2DCoords(mol)
    return {"molblock": Chem.MolToMolBlock(mol)}


# ---------------------------------------------------------------- on-demand analyses (real tblite calculations)
def _done_result(pid, rid):
    r = _own_run(pid, rid)
    res = load_result(r)
    if r["status"] != "done" or not res or res.get("status") != "done" or not res.get("conformers"):
        raise HTTPException(409, "Open a finished result first.")
    if res["protocol"].get("workflow") != "conformer_search":
        raise HTTPException(409, "Run analyses on the xTB conformer search (the DFT result keeps its xTB geometries).")
    m = res["molecule"]
    return r, res, {"charge": m["charge"], "mult": m["multiplicity"]}


def _cached(r, name, fn):
    f = scheduler.run_dir(r["project_id"], r["id"]) / f"analysis_{name}.json"
    if f.exists():
        try:
            return json.loads(f.read_text())
        except Exception:
            pass
    try:
        out = fn()
    except analysis.AnalysisError as ex:
        raise HTTPException(422, ex.msg)
    f.write_text(json.dumps(out))
    return out


# ---------------------------------------------------------------- background jobs: DFT optimisation, ML, pKa, docking
class JobIn(BaseModel):
    conf: int = 0
    engine: str = "pyscf"
    functional: str = "PBE0"
    basis: str = "def2-SVP"
    dispersion: str | None = "d3bj"
    receptor: str | None = "1iep"
    receptor_text: str | None = None
    receptor_name: str | None = None
    center: list[float] | None = None
    size: list[float] | None = None
    exhaustiveness: int = 8
    model: str = "ANI-2x"
    ligands: list[str] | None = None
    preset: str = "quick"
    smiles_b: str | None = None
    pose: int = 1
    n_frames: int = 1
    sequence: str | None = None


def _job_spec(kind, body: JobIn, res, ent, run_dir):
    if kind == "dft_opt":
        if body.engine not in advanced.dft_engines():
            raise HTTPException(422, f"engine_unavailable: {body.engine} cannot run a geometry optimisation here. "
                                     f"Available: {advanced.dft_engines() or 'none'}.")
        dft.validate(body.engine, body.functional, body.basis, body.dispersion)
        lim = advanced.opt_max_atoms(body.engine)
        if len(res["symbols"]) > lim:
            raise HTTPException(422, f"{len(res['symbols'])} atoms: the limit for {body.engine} is {lim}.")
        if body.conf >= len(res["conformers"]):
            raise HTTPException(422, "Conformer not found.")
        c = res["conformers"][body.conf]
        tag = f"dft_opt_{body.engine}_{body.conf}_{body.functional}_{body.basis}_{body.dispersion}".replace("*", "s").replace("-", "")
        return tag, {"symbols": res["symbols"], "coords_A": c["coords_A"], "conformer_id": c["id"], "charge": ent["charge"],
                     "uhf": ent["mult"] - 1, "functional": body.functional, "basis": body.basis,
                     "dispersion": body.dispersion, "engine": body.engine, "workdir": str(run_dir)}
    if kind == "ml":
        if body.model not in advanced.ML_MODELS:
            raise HTTPException(422, f"model must be one of {sorted(advanced.ML_MODELS)}")
        forms = [{"id": c["id"], "coords_A": c["coords_A"], "rel_energy_kcal_mol": c["rel_energy_kcal_mol"]}
                 for c in res["conformers"][:20]]
        return f"ml_{body.model.replace('-', '')}", {"symbols": res["symbols"], "conformers": forms,
                                                     "charge": ent["charge"], "uhf": ent["mult"] - 1,
                                                     "model": body.model}
    if kind in ("tautomers", "bde", "redox"):
        smi = res["molecule"]["canonical_smiles"]
        if not smi:
            raise HTTPException(422, "This workflow needs a molecule with a valid structure.")
        spec = {"smiles": smi, "method": res["protocol"]["method"]}
        if kind != "redox":
            spec["solvent"] = res["protocol"].get("solvent")
        else:
            spec["solvent"] = res["protocol"].get("solvent") or "acetonitrile"
        return kind, spec
    if kind == "adme":
        smi = res["molecule"]["canonical_smiles"]
        if not smi:
            raise HTTPException(422, "This workflow needs a molecule with a valid structure.")
        return "adme", {"smiles": smi}
    if kind == "fold":
        from . import freeenergy as F
        seq = "".join((body.sequence or "").split()).upper()
        av = F.fold_available()
        if not av["ok"]:
            raise HTTPException(422, f"engine_unavailable: {av['reason']}.")
        if not 8 <= len(seq) <= av["max_residues"]:
            raise HTTPException(422, f"sequence must be 8 to {av['max_residues']} residues")
        if set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
            raise HTTPException(422, "sequence must be one-letter amino acids")
        import hashlib
        return f"fold_{hashlib.sha256(seq.encode()).hexdigest()[:10]}", {"sequence": seq, "workdir": str(run_dir)}
    if kind in ("mmgbsa", "hydration", "abfe", "rbfe"):
        from . import freeenergy as F
        if not F.available()["ok"]:
            raise HTTPException(422, "engine_unavailable: the free energy environment is not installed "
                                     "(Engines panel > Free energy).")
        if body.preset not in F.PRESETS:
            raise HTTPException(422, f"preset must be one of {sorted(F.PRESETS)}")
        smi = res["molecule"]["canonical_smiles"]
        spec = {"smiles": smi, "workdir": str(run_dir), "preset": body.preset}
        if kind == "hydration":
            return f"hydration_{body.preset}", spec
        rec = _receptor_for(body)
        spec["receptor_pdb"] = rec["pdb"]
        if kind == "mmgbsa":
            sdf = _pose_sdf(run_dir, body)
            return f"mmgbsa_{body.pose}_{body.n_frames}", {"receptor_pdb": rec["pdb"], "ligand_sdf": sdf,
                                                           "workdir": str(run_dir), "tag": f"pose{body.pose}",
                                                           "n_frames": max(1, min(int(body.n_frames), 20))}
        if kind == "rbfe":
            from rdkit import Chem
            if not body.smiles_b or Chem.MolFromSmiles(body.smiles_b) is None:
                raise HTTPException(422, "rbfe needs a second ligand (smiles_b).")
            spec["smiles_b"] = Chem.MolToSmiles(Chem.MolFromSmiles(body.smiles_b))
            import hashlib
            return f"rbfe_{hashlib.sha256(spec['smiles_b'].encode()).hexdigest()[:8]}_{body.preset}", spec
        return f"abfe_{body.receptor}_{body.preset}", spec
    if kind == "screen":
        lig = [x.strip() for x in (body.ligands or []) if x.strip()]
        if not 2 <= len(lig) <= advanced.MAX_SCREEN_LIGANDS:
            raise HTTPException(422, f"Give between 2 and {advanced.MAX_SCREEN_LIGANDS} ligands (SMILES).")
        if any(len(x) > 400 for x in lig):
            raise HTTPException(422, "A SMILES is longer than 400 characters.")
        if body.receptor_text:
            if len(body.receptor_text) > advanced.MAX_RECEPTOR_BYTES:
                raise HTTPException(413, "Receptor file is larger than 4 MB.")
            rec = None
        else:
            if body.receptor not in advanced.availability()["dock"]["receptors"]:
                raise HTTPException(422, "Unknown bundled receptor.")
            rec = body.receptor
        import hashlib
        h = hashlib.sha256(("|".join(lig) + str(rec) + str(body.center)).encode()).hexdigest()[:10]
        return f"screen_{h}", {"ligands": lig, "receptor": rec, "receptor_text": body.receptor_text,
                               "receptor_name": body.receptor_name or "receptor.pdb", "center": body.center,
                               "size": body.size, "exhaustiveness": body.exhaustiveness, "workdir": str(run_dir)}
    if kind == "pka":
        return "pka", {"smiles": res["molecule"]["canonical_smiles"]}
    if kind == "dock":
        if not 1 <= body.exhaustiveness <= 32:
            raise HTTPException(422, "exhaustiveness must be between 1 and 32")
        for v, n in ((body.center, 3), (body.size, 3)):
            if v is not None and (len(v) != n or not all(abs(x) < 1e4 for x in v)):
                raise HTTPException(422, "center and size need three numbers (Angstrom)")
        if body.size and not all(6 <= x <= 40 for x in body.size):
            raise HTTPException(422, "box size must be between 6 and 40 Angstrom per side")
        if body.receptor_text:
            if len(body.receptor_text) > advanced.MAX_RECEPTOR_BYTES:
                raise HTTPException(413, "Receptor file is larger than 4 MB.")
            import hashlib
            h = hashlib.sha256((body.receptor_text + str(body.center) + str(body.size)).encode()).hexdigest()[:10]
            tag = f"dock_u{h}_{body.exhaustiveness}"
            rec = None
        else:
            if body.receptor not in advanced.availability()["dock"]["receptors"]:
                raise HTTPException(422, "Unknown bundled receptor.")
            tag, rec = f"dock_{body.receptor}_{body.exhaustiveness}", body.receptor
        return tag, {"smiles": res["molecule"]["canonical_smiles"], "receptor": rec, "receptor_text": body.receptor_text,
                     "receptor_name": body.receptor_name or "receptor.pdb", "center": body.center, "size": body.size,
                     "exhaustiveness": body.exhaustiveness, "workdir": str(run_dir)}
    raise HTTPException(404, "Unknown job")


def _receptor_for(body: "JobIn"):
    """The receptor for a free energy job: a bundled one, or the PDB the user uploaded."""
    if body.receptor_text:
        if len(body.receptor_text) > advanced.MAX_RECEPTOR_BYTES:
            raise HTTPException(413, "Receptor file is larger than 4 MB.")
        if "ATOM" not in body.receptor_text:
            raise HTTPException(422, "No ATOM records: the receptor must be a PDB file.")
        return {"pdb": body.receptor_text, "label": body.receptor_name or "uploaded receptor"}
    if body.receptor not in advanced.availability()["dock"]["receptors"]:
        raise HTTPException(422, "Unknown bundled receptor.")
    import json as _json
    meta = _json.loads((advanced.RECEPTORS / f"{body.receptor}.json").read_text())
    src = advanced.RECEPTORS / meta.get("pdb", "")
    if not src.is_file():
        raise HTTPException(422, "This bundled receptor has no PDB file: free energy needs full atoms, so "
                                 "upload the protein as a PDB.")
    return {"pdb": src.read_text(), "label": meta["label"]}


def _pose_sdf(run_dir, body: "JobIn"):
    """The docked pose to rescore, taken from a docking job already run on this molecule."""
    import glob
    cand = sorted(glob.glob(str(run_dir / "job_dock*.json")))
    if not cand:
        raise HTTPException(422, "Run a docking first: MM-GBSA rescores a pose that already exists.")
    import json as _json
    poses = _json.loads(Path(cand[-1]).read_text()).get("poses", [])
    if not 1 <= body.pose <= len(poses):
        raise HTTPException(422, f"pose must be between 1 and {len(poses)}")
    return poses[body.pose - 1]["molblock"]


@app.post("/api/runs/{rid}/job/{kind}")
def start_job(rid: str, kind: str, body: JobIn, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    if kind not in advanced.KINDS:
        raise HTTPException(404, "Unknown job")
    av = advanced.availability()[kind]
    if kind == "dft_opt" and advanced.dft_engines():
        av = {"ok": True}
    if not av["ok"]:
        raise HTTPException(422, "engine_unavailable: this engine is not installed (open the Engines panel to install it).")
    rd = scheduler.run_dir(r["project_id"], r["id"])
    tag, spec = _job_spec(kind, body, res, ent, rd)
    key = advanced.job_key(r["id"], kind, tag)
    st = advanced.status(rd, key, tag)
    if st["state"] in ("done", "running"):
        return {**st, "tag": tag}
    return {**advanced.start(rd, key, tag, kind, spec), "tag": tag}


@app.get("/api/runs/{rid}/job/{kind}/{tag}")
def job_status(rid: str, kind: str, tag: str, p=Depends(project_ctx)):
    r = _own_run(p["id"], rid)
    if kind not in advanced.KINDS or not tag.replace("_", "").isalnum():
        raise HTTPException(404, "Unknown job")
    rd = scheduler.run_dir(r["project_id"], r["id"])
    return {**advanced.status(rd, advanced.job_key(r["id"], kind, tag), tag), "tag": tag}


@app.post("/api/runs/{rid}/analysis/thermo")
def analysis_thermo(rid: str, top_n: int = 8, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    return _cached(r, f"thermo_{top_n}", lambda: analysis.thermo_gibbs(res, ent, top_n))


@app.post("/api/runs/{rid}/analysis/charges")
def analysis_charges(rid: str, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    return _cached(r, "charges", lambda: analysis.charges(res, ent))


@app.post("/api/runs/{rid}/analysis/reactivity")
def analysis_reactivity(rid: str, conf: int = 0, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    return _cached(r, f"reactivity_{conf}", lambda: analysis.reactivity(res, ent, conf))


@app.post("/api/runs/{rid}/analysis/orbital")
def analysis_orbital(rid: str, conf: int = 0, which: str = "homo", p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    return _cached(r, f"orbital_{conf}_{which}", lambda: analysis.orbital(res, ent, conf, which))


@app.get("/api/runs/{rid}/analysis/rotatable")
def analysis_rotatable(rid: str, conf: int = 0, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    if conf >= len(res["conformers"]):
        raise HTTPException(404, "Conformer not found")
    return {"bonds": analysis.rotatable(res, conf)}


class ScanIn(BaseModel):
    conf: int = 0
    atoms: list[int]
    step: float = 15.0


@app.post("/api/runs/{rid}/analysis/scan")
def analysis_scan(rid: str, body: ScanIn, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    if len(body.atoms) != 4 or body.conf >= len(res["conformers"]):
        raise HTTPException(422, "Give 4 atom indices and an existing conformer.")
    key = f"scan_{body.conf}_{'-'.join(map(str, body.atoms))}_{int(body.step)}"
    return _cached(r, key, lambda: analysis.torsion_scan(res, ent, body.conf, *body.atoms, step=body.step))


@app.get("/api/runs/{rid}/inputs.zip")
def inputs_zip(rid: str, program: str = "orca", task: str = "sp", functional: str = "PBE0", basis: str = "def2-SVP",
               dispersion: bool = True, preview: bool = False, p=Depends(project_ctx)):
    r, res, ent = _done_result(p["id"], rid)
    mol = store.get_molecule(p["id"], r["molecule_id"])
    try:
        data = analysis.inputs_zip(res, ent, mol["name"], program, task, functional, basis, dispersion)
    except analysis.AnalysisError as ex:
        raise HTTPException(422, ex.msg)
    if preview:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            first = next(n for n in z.namelist() if n != "README.txt")
            return Response(z.read(first).decode(), media_type="text/plain")
    return Response(data, media_type="application/zip",
                    headers={"Content-Disposition": f'attachment; filename="{program}_inputs.zip"'})


@app.get("/api/examples")
def examples():
    return {k: {"label": v["label"], "question": v["question"]} for k, v in EXAMPLES.items()}


@app.post("/api/projects")
def create_project(body: ProjectIn, request: Request):
    ip = request.client.host if request.client else "unknown"
    if store.count_recent_projects(ip, time.time() - 3600) >= LIMITS["max_projects_per_hour"]:
        raise HTTPException(429, "Too many projects created from this address. Try again later.")
    p = store.create_project(body.name or "Private project", ip)
    return {**p, "private": True, "note": "Keep this key: it is the only way to open this project."}


@app.get("/api/project")
def project_info(p=Depends(project_ctx)):
    runs = store.q("SELECT status, COUNT(*) c FROM runs WHERE project_id=? GROUP BY status", (p["id"],))
    return {"id": p["id"], "name": p["name"], "private": True,
            "compute_budget_s": {"used": p["cpu_used_s"], "limit": p["cpu_limit_s"]},
            "runs": {r["status"]: r["c"] for r in runs}, "limits": LIMITS}


# ------------------------------------------------------------------------ submissions
@app.post("/api/submissions")
def post_submission(body: SubmissionIn, p=Depends(project_ctx)):
    text, question, source, is_ex = body.text, body.question, "api", False
    if body.example:
        ex = EXAMPLES.get(body.example)
        if not ex:
            raise HTTPException(404, "Unknown example")
        text, question, source, is_ex = ex["text"], question or ex["question"], "example", True
    return submit(p["id"], text, body.format, question, body.options, body.protocol_id, source, is_ex)


@app.post("/api/submissions/upload")
async def post_upload(files: list[UploadFile] = File(...), question: str | None = Form(None),
                      options: str | None = Form(None), p=Depends(project_ctx)):
    texts = []
    for f in files:
        data = await f.read(LIMITS["max_upload_bytes"] + 1)
        if len(data) > LIMITS["max_upload_bytes"]:
            raise HTTPException(413, f"{f.filename}: larger than {LIMITS['max_upload_bytes']} bytes.")
        try:
            texts.append(data.decode("utf-8"))
        except UnicodeDecodeError:
            raise HTTPException(422, f"{f.filename}: not a text file.")
    hint = None
    name = (files[0].filename or "").lower()
    for ext, fmt in ((".sdf", "sdf"), (".mol", "mol"), (".xyz", "xyz"), (".smi", "smiles"), (".smiles", "smiles")):
        if name.endswith(ext):
            hint = fmt
    return submit(p["id"], "\n".join(texts) if hint != "sdf" else "$$$$\n".join(texts), hint, question,
                  json.loads(options) if options else None, None, "upload", False)


@app.post("/api/validate")
def validate_only(body: SubmissionIn, p=Depends(project_ctx)):
    """Dry-run import: validation report without computing anything."""
    ents = chem.parse_text(body.text, body.format)
    return {"entries": [e.public() for e in ents][: LIMITS["max_molecules_per_batch"] + 1],
            "over_limit": len(ents) > LIMITS["max_molecules_per_batch"]}


@app.get("/api/batches")
def list_batches(p=Depends(project_ctx)):
    out = []
    for b in store.list_batches(p["id"]):
        v = batch_view(p["id"], b["id"])
        out.append({"id": b["id"], "created": b["created"], "question": b["question"], "is_example": v["is_example"],
                    "n_molecules": len(v["molecules"]), "counts": v["counts"],
                    "names": [m["name"] for m in v["molecules"]][:3]})
    return out


@app.get("/api/batches/{bid}")
def get_batch(bid: str, p=Depends(project_ctx)):
    return batch_view(p["id"], bid)


@app.post("/api/batches/{bid}/cancel")
def cancel_batch(bid: str, molecule_ids: list[str] | None = None, p=Depends(project_ctx)):
    by = latest_runs(p["id"], bid)
    n = 0
    for mid, r in by.items():
        if (molecule_ids is None or mid in molecule_ids) and r["status"] in ("pending", "running"):
            scheduler.cancel(p["id"], r["id"])
            n += 1
    return {"cancelled": n}


@app.post("/api/batches/{bid}/resume")
def resume_batch(bid: str, molecule_ids: list[str] | None = None, p=Depends(project_ctx)):
    by = latest_runs(p["id"], bid)
    n, skipped = 0, []
    for mid, r in by.items():
        if (molecule_ids is None or mid in molecule_ids) and r["status"] in ("cancelled", "blocked"):
            try:
                scheduler.resume(p["id"], r["id"])
                n += 1
            except ValueError as ex:
                skipped.append({"molecule_id": mid, "reason": str(ex)})
    return {"resumed": n, "skipped": skipped}


@app.post("/api/batches/{bid}/replay")
def replay_batch(bid: str, body: ReplayIn, p=Depends(project_ctx)):
    """Replay a protocol (existing or modified) on the molecules of this batch. Creates new, linked runs."""
    pid = p["id"]
    if not store.get_batch(pid, bid):
        raise HTTPException(404, "Batch not found")
    by = latest_runs(pid, bid)
    new = []
    for m in store.batch_molecules(pid, bid):
        if body.molecule_ids and m["id"] not in body.molecule_ids:
            continue
        prev = by.get(m["id"])
        proto = _protocol_for(pid, body, prev)
        new.append(_new_run(pid, m, proto, prev))
    return {"runs": new}


@app.post("/api/molecules/{mid}/runs")
def rerun_molecule(mid: str, body: ReplayIn, p=Depends(project_ctx)):
    m = store.get_molecule(p["id"], mid)
    if not m:
        raise HTTPException(404, "Molecule not found")
    prev = (store.molecule_runs(p["id"], mid) or [None])[-1]
    proto = _protocol_for(p["id"], body, prev)
    return _new_run(p["id"], m, proto, prev)


def _protocol_for(pid, body, prev):
    if body.protocol_id:
        proto = store.get_protocol(pid, body.protocol_id)
        if not proto:
            raise HTTPException(404, "Protocol not found")
        return proto
    base = store.get_protocol(pid, prev["protocol_id"]) if prev else None
    cfg = validate_protocol({**(base["config"] if base else DEFAULT_PROTOCOL), **(body.overrides or {})})
    found = store.find_protocol_by_config(pid, cfg)
    if found:
        return found
    return store.create_protocol(pid, "Conformer search", cfg, parent_id=base["id"] if base else None)


def _new_run(pid, m, proto, prev):
    if m["input_status"] != "ok":
        raise HTTPException(422, "This input is not computable: " + (m["block_reason"] or m["input_status"]))
    rid = store.create_run(pid, m["id"], proto["id"], parent=prev["id"] if prev else None,
                           seed=proto["config"]["embed_seed"],
                           reason="New result: protocol changed" if prev and prev["protocol_id"] != proto["id"] else None)
    scheduler.prepare_run(store.get_run(pid, rid), m, proto["config"])
    return run_public(store.get_run(pid, rid))


# ------------------------------------------------------------------------ protocols
@app.get("/api/protocols")
def protocols(p=Depends(project_ctx)):
    return store.list_protocols(p["id"])


@app.post("/api/protocols")
def create_protocol(body: ProtocolIn, p=Depends(project_ctx)):
    base = store.get_protocol(p["id"], body.parent_id) if body.parent_id else None
    if body.parent_id and not base:
        raise HTTPException(404, "Parent protocol not found")
    cfg = validate_protocol({**(base["config"] if base else DEFAULT_PROTOCOL), **body.overrides})
    return store.create_protocol(p["id"], body.name or "Conformer search", cfg, parent_id=body.parent_id)


@app.get("/api/compare")
def compare(a: str, b: str, p=Depends(project_ctx)):
    pid = p["id"]
    ra, rb = store.get_run(pid, a), store.get_run(pid, b)
    if not ra or not rb:
        raise HTTPException(404, "Run not found")
    if ra["molecule_id"] != rb["molecule_id"]:
        raise HTTPException(422, "Compare versions of the same molecule only.")
    A, B = load_result(ra), load_result(rb)
    if not A or not B:
        raise HTTPException(422, "Both runs must be done.")
    pa, pb = A["protocol"], B["protocol"]
    diff = {k: {"a": pa.get(k), "b": pb.get(k)} for k in sorted(set(pa) | set(pb)) if pa.get(k) != pb.get(k)}
    vdiff = {k: {"a": A["versions"].get(k), "b": B["versions"].get(k)}
             for k in A["versions"] if A["versions"].get(k) != B["versions"].get(k)}
    mol = store.get_molecule(pid, ra["molecule_id"])
    ent = chem.parse_text(mol["original"], mol["fmt"])[0]
    matches = []
    for ca in A["conformers"]:
        best = None
        for cb in B["conformers"]:
            r = chem.heavy_rmsd(ent.mol, ca["coords_A"], cb["coords_A"])
            if best is None or r < best[0]:
                best = (r, cb)
        matched = best and best[0] <= 0.3
        matches.append({"a_rank": ca["rank"] + 1, "a_rel_kcal_mol": ca["rel_energy_kcal_mol"],
                        "b_rank": best[1]["rank"] + 1 if matched else None,
                        "b_rel_kcal_mol": best[1]["rel_energy_kcal_mol"] if matched else None,
                        "heavy_atom_rmsd_A": best[0] if best else None})
    return {"a": a, "b": b, "protocol_diff": diff, "version_diff": vdiff,
            "n_forms": {"a": len(A["conformers"]), "b": len(B["conformers"])},
            "matched_forms": matches,
            "note": "Compared by relative energies within each run; total energies of different methods are not comparable."}


# ------------------------------------------------------------------------ molecules / runs
def _own_run(pid, rid):
    r = store.get_run(pid, rid)
    if not r:
        raise HTTPException(404, "Run not found")
    return r


@app.get("/api/molecules/{mid}")
def get_molecule(mid: str, p=Depends(project_ctx)):
    m = store.get_molecule(p["id"], mid)
    if not m:
        raise HTTPException(404, "Molecule not found")
    runs = store.molecule_runs(p["id"], mid)
    return {"id": m["id"], "name": m["name"], "format": m["fmt"], "info": m["info"],
            "original": m["original"], "input_status": m["input_status"], "block_reason": m["block_reason"],
            "runs": [{**run_public(r), "protocol": proto_label(p["id"], r["protocol_id"])} for r in runs]}


@app.get("/api/molecules/{mid}/depict.svg")
def depict(mid: str, p=Depends(project_ctx)):
    m = store.get_molecule(p["id"], mid)
    if not m:
        raise HTTPException(404, "Molecule not found")
    return Response(_depict(m), media_type="image/svg+xml")


def _depict(m):
    ent = chem.parse_text(m["original"], m["fmt"])[0]
    if ent.mol is None:
        return ('<svg xmlns="http://www.w3.org/2000/svg" width="300" height="200"><text x="10" y="100" '
                'font-family="sans-serif" font-size="13">No 2D depiction (structure not readable)</text></svg>')
    mm = Chem.RemoveHs(ent.mol)
    AllChem.Compute2DCoords(mm)
    d = rdMolDraw2D.MolDraw2DSVG(320, 240)
    d.drawOptions().setBackgroundColour((1, 1, 1, 0))
    d.DrawMolecule(mm)
    d.FinishDrawing()
    return d.GetDrawingText()


def run_detail(pid, rid, shared=False):
    r = _own_run(pid, rid)
    mol = store.get_molecule(pid, r["molecule_id"])
    proto = store.get_protocol(pid, r["protocol_id"])
    out = {**run_public(r), "molecule": {"id": mol["id"], "name": mol["name"], "info": mol["info"],
                                         "format": mol["fmt"]},
           "protocol": {"id": proto["id"], "name": proto["name"], "version": proto["version"],
                        "parent_id": proto["parent_id"], "config": proto["config"]},
           "attempts_log": r["attempts"]}
    res = load_result(r) if r["status"] == "done" else None
    if res:
        out["result"] = res
        out["answer"] = explain.run_answer(res, mol["name"])
        llm = _llm_text(pid, rid, res)
        if llm:
            out["answer"]["llm_explanation"] = llm
    return out


def _llm_text(pid, rid, res):
    f = scheduler.run_dir(pid, rid) / "explanation.llm.txt"
    if f.exists():
        return f.read_text()
    txt = planner.explain_with_llm(explain.anonymised_summary(res))
    if txt:
        f.write_text(txt)
    return txt


@app.get("/api/runs/{rid}")
def get_run(rid: str, p=Depends(project_ctx)):
    return run_detail(p["id"], rid)


@app.post("/api/runs/{rid}/cancel")
def cancel_run(rid: str, p=Depends(project_ctx)):
    _own_run(p["id"], rid)
    scheduler.cancel(p["id"], rid)
    return {"ok": True}


@app.post("/api/runs/{rid}/resume")
def resume_run(rid: str, p=Depends(project_ctx)):
    _own_run(p["id"], rid)
    try:
        scheduler.resume(p["id"], rid)
    except ValueError as ex:
        raise HTTPException(409, str(ex))
    return {"ok": True}


def _files(pid, rid):
    rd = scheduler.run_dir(pid, rid)
    out = []
    if rd.exists():
        for f in sorted(rd.iterdir()):
            if f.is_file() and not f.name.endswith(".tmp"):
                out.append({"name": f.name, "bytes": f.stat().st_size,
                            "role": "input" if f.name.startswith(("input", "job", "protocol")) else "output"})
    return out


@app.get("/api/runs/{rid}/files")
def list_files(rid: str, p=Depends(project_ctx)):
    _own_run(p["id"], rid)
    return _files(p["id"], rid)


@app.get("/api/runs/{rid}/files/{name}")
def get_file(rid: str, name: str, p=Depends(project_ctx)):
    _own_run(p["id"], rid)
    if name not in {f["name"] for f in _files(p["id"], rid)}:
        raise HTTPException(404, "File not found")
    return FileResponse(scheduler.run_dir(p["id"], rid) / name, media_type="text/plain",
                        headers={"Content-Disposition": f'inline; filename="{name}"'})


def aligned_payload(pid, rid, ref=0):
    r = _own_run(pid, rid)
    res = load_result(r)
    if not res:
        raise HTTPException(409, "Run has no result")
    mask = np.array([s != "H" for s in res["symbols"]])
    refc = np.array(res["conformers"][ref]["coords_A"])
    out = []
    for c in res["conformers"]:
        xyz, rmsd = chem.kabsch_align(refc, np.array(c["coords_A"]), mask)
        out.append({"rank": c["rank"], "coords_A": xyz.tolist(), "heavy_atom_rmsd_A": rmsd})
    return {"reference_rank": ref, "alignment": "rigid Kabsch fit on heavy atoms (same atom order)", "conformers": out}


@app.get("/api/runs/{rid}/aligned")
def aligned(rid: str, ref: int = 0, p=Depends(project_ctx)):
    return aligned_payload(p["id"], rid, ref)


@app.get("/api/runs/{rid}/geometry")
def geometry(rid: str, conf: int = 0, fmt: str = "xyz", p=Depends(project_ctx)):
    r = _own_run(p["id"], rid)
    res = load_result(r)
    if not res or conf >= len(res["conformers"]):
        raise HTTPException(404, "Conformer not found")
    mol = store.get_molecule(p["id"], r["molecule_id"])
    c = res["conformers"][conf]
    if fmt == "sdf":
        res["__original"] = mol["original"]
        body = exports.sdf_of(res, c, mol["name"])
        return Response(body, media_type="chemical/x-mdl-sdfile",
                        headers={"Content-Disposition": f'attachment; filename="{mol["name"]}_{conf + 1}.sdf"'})
    body = exports.xyz_of(res["symbols"], c["coords_A"],
                          f"{mol['name']} rank={c['rank'] + 1} E={c['energy_eh']:.10f} Eh "
                          f"rel={c['rel_energy_kcal_mol']:.4f} kcal/mol {res['protocol']['method']}")
    return Response(body, media_type="chemical/x-xyz",
                    headers={"Content-Disposition": f'attachment; filename="{mol["name"]}_{conf + 1}.xyz"'})


@app.get("/api/runs/{rid}/bundle.zip")
def run_bundle(rid: str, p=Depends(project_ctx)):
    r = _own_run(p["id"], rid)
    mol = store.get_molecule(p["id"], r["molecule_id"])
    proto = store.get_protocol(p["id"], r["protocol_id"])
    data = exports.run_bundle(scheduler.run_dir(p["id"], rid), r, proto, mol)
    return Response(data, media_type="application/zip",
                    headers={"Content-Disposition": f'attachment; filename="atomic_{rid}.zip"'})


# ------------------------------------------------------------------------ batch exports
def _batch_rows(pid, bid):
    b = store.get_batch(pid, bid)
    if not b:
        raise HTTPException(404, "Batch not found")
    mols = store.batch_molecules(pid, bid)
    by = latest_runs(pid, bid)
    return b, mols, by, exports.batch_rows(b, mols, by, load_result, lambda x: proto_label(pid, x))


@app.get("/api/batches/{bid}/export.csv")
def export_csv(bid: str, p=Depends(project_ctx)):
    _, _, _, rows = _batch_rows(p["id"], bid)
    return Response(exports.to_csv(rows), media_type="text/csv",
                    headers={"Content-Disposition": f'attachment; filename="atomic_{bid}.csv"'})


@app.get("/api/batches/{bid}/export.json")
def export_json(bid: str, p=Depends(project_ctx)):
    b, mols, by, _ = _batch_rows(p["id"], bid)
    data = {"batch": {"id": b["id"], "question": b["question"], "plan": b["plan"], "created": b["created"]},
            "versions": engine.versions(), "molecules": []}
    for m in mols:
        r = by.get(m["id"])
        data["molecules"].append({"id": m["id"], "name": m["name"], "info": m["info"], "original": m["original"],
                                  "run": run_public(r) if r else None,
                                  "protocol": store.get_protocol(p["id"], r["protocol_id"]) if r else None,
                                  "result": load_result(r) if r and r["status"] == "done" else None})
    return Response(json.dumps(data, indent=1), media_type="application/json",
                    headers={"Content-Disposition": f'attachment; filename="atomic_{bid}.json"'})


@app.get("/api/batches/{bid}/bundle.zip")
def batch_bundle(bid: str, p=Depends(project_ctx)):
    b, mols, by, rows = _batch_rows(p["id"], bid)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("summary.csv", exports.to_csv(rows))
        z.writestr("batch.json", json.dumps({"id": b["id"], "question": b["question"], "plan": b["plan"],
                                             "versions": engine.versions()}, indent=1))
        for m in mols:
            r = by.get(m["id"])
            folder = f"{m['idx'] + 1:03d}_{''.join(ch if ch.isalnum() or ch in '-_' else '_' for ch in m['name'])}"
            z.writestr(f"{folder}/input.original.txt", m["original"])
            if r:
                proto = store.get_protocol(p["id"], r["protocol_id"])
                inner = exports.run_bundle(scheduler.run_dir(p["id"], r["id"]), r, proto, m)
                with zipfile.ZipFile(io.BytesIO(inner)) as zi:
                    for n in zi.namelist():
                        z.writestr(f"{folder}/{n}", zi.read(n))
            if m["input_status"] != "ok":
                z.writestr(f"{folder}/failure.json", json.dumps({"input_status": m["input_status"],
                                                                 "reason": m["block_reason"], "issues": m["info"]["issues"]}, indent=1))
    return Response(buf.getvalue(), media_type="application/zip",
                    headers={"Content-Disposition": f'attachment; filename="atomic_{bid}_reproducible.zip"'})


# ------------------------------------------------------------------------ sharing (read-only exercise links)
class ShareIn(BaseModel):
    prompt: str | None = None


@app.post("/api/batches/{bid}/share")
def share(bid: str, body: ShareIn | None = None, p=Depends(project_ctx)):
    if not store.get_batch(p["id"], bid):
        raise HTTPException(404, "Batch not found")
    tok = store.create_share(p["id"], bid, body.prompt if body else None)
    return {"token": tok, "path": f"/s/{tok}", "read_only": True,
            "note": "Anyone with this link can view this batch's results (read-only). Revoke it any time."}


@app.delete("/api/batches/{bid}/share")
def unshare(bid: str, p=Depends(project_ctx)):
    store.revoke_shares(p["id"], bid)
    return {"revoked": True}


def _share(tok):
    s = store.get_share(tok)
    if not s:
        raise HTTPException(404, "This link does not exist or was revoked.")
    return s


@app.get("/api/shared/{tok}")
def shared_batch(tok: str):
    s = _share(tok)
    v = batch_view(s["project_id"], s["batch_id"])
    v["read_only"] = True
    v["exercise_prompt"] = s.get("prompt") or ""
    return v


@app.get("/api/shared/{tok}/runs/{rid}")
def shared_run(tok: str, rid: str):
    s = _share(tok)
    r = _own_run(s["project_id"], rid)
    mol = store.get_molecule(s["project_id"], r["molecule_id"])
    if mol["batch_id"] != s["batch_id"]:
        raise HTTPException(404, "Run not found")
    return run_detail(s["project_id"], rid)


@app.get("/api/shared/{tok}/runs/{rid}/aligned")
def shared_aligned(tok: str, rid: str, ref: int = 0):
    s = _share(tok)
    shared_run(tok, rid)
    return aligned_payload(s["project_id"], rid, ref)


@app.get("/api/shared/{tok}/molecules/{mid}/depict.svg")
def shared_depict(tok: str, mid: str):
    s = _share(tok)
    m = store.get_molecule(s["project_id"], mid)
    if not m or m["batch_id"] != s["batch_id"]:
        raise HTTPException(404, "Molecule not found")
    return Response(_depict(m), media_type="image/svg+xml")


# ------------------------------------------------------------------------ web app
@app.get("/s/{tok}")
def shared_page(tok: str):
    return FileResponse(WEB_DIR / "index.html")


@app.get("/")
def index():
    return FileResponse(WEB_DIR / "index.html")


app.mount("/static", StaticFiles(directory=str(WEB_DIR)), name="static")
