"""Job scheduler: runs each calculation in an isolated, resource-limited worker process.

Retry rules (bounded, never change the method):
  no_converged_geometry -> retry with the optimiser step limit x2 (then x4)
  engine_error          -> retry with a different embedding seed
  anything else         -> blocked (user can resume or change the protocol, which creates a new result)
Every retry counts against the project's compute budget and the per-run attempt limit.
"""
from __future__ import annotations

import json
import os
import resource
import shutil
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

from . import store
from .config import DATA_DIR, LIMITS

WORKER = Path(__file__).resolve().parent / "worker.py"
RECOVERABLE = {"no_converged_geometry", "engine_error"}
_procs: dict[str, dict] = {}
_stop = threading.Event()
_thread = None


def run_dir(pid, rid) -> Path:
    return DATA_DIR / "projects" / pid / "runs" / rid


def wall_limit(proto) -> int:
    """Wall-time limit of one run, by workflow (DFT and CREST need more than a plain xTB search)."""
    if proto.get("workflow") == "dft_refine":
        return LIMITS["dft_run_wall_seconds"]
    if proto.get("search_engine") == "crest":
        return LIMITS["run_wall_seconds"] + LIMITS["crest_run_wall_seconds"]
    return LIMITS["run_wall_seconds"]


def _limits(wall):
    mem = LIMITS["run_memory_mb"] * 1024 * 1024
    cpu = max(LIMITS["run_cpu_seconds"], int(wall * 1.5))
    fsz = LIMITS["run_output_mb"] * 1024 * 1024

    def fn():
        os.setsid()
        resource.setrlimit(resource.RLIMIT_AS, (mem, mem))
        resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu + 5))
        resource.setrlimit(resource.RLIMIT_FSIZE, (fsz, fsz))
        resource.setrlimit(resource.RLIMIT_NOFILE, (256, 256))
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    return fn


def prepare_run(run, mol, protocol_cfg):
    """Write inputs for the run directory (originals are preserved verbatim)."""
    rd = run_dir(run["project_id"], run["id"])
    rd.mkdir(parents=True, exist_ok=True)
    ext = {"smiles": "smi", "sdf": "sdf", "mol": "mol", "xyz": "xyz"}.get(mol["fmt"], "txt")
    (rd / f"input.original.{ext}").write_text(mol["original"])
    (rd / "protocol.json").write_text(json.dumps(protocol_cfg, indent=1, sort_keys=True))
    return rd


def _write_job(run, mol, proto, attempt):
    rd = run_dir(run["project_id"], run["id"])
    info = mol["info"]
    source = None
    if proto.get("workflow") == "dft_refine" and run.get("parent_run_id"):
        pr = run_dir(run["project_id"], run["parent_run_id"]) / "result.json"
        if pr.exists():
            r0 = json.loads(pr.read_text())
            if r0.get("status") == "done":
                source = {"run_id": run["parent_run_id"], "symbols": r0["symbols"], "molecule": r0["molecule"],
                          "method": r0["protocol"]["method"],
                          "conformers": [{k: c.get(k) for k in ("id", "rank", "energy_eh", "rel_energy_kcal_mol", "coords_A",
                                                                "dipole_au", "dipole_debye", "duplicates")}
                                         for c in r0["conformers"]]}
    job = {"run_id": run["id"], "protocol": proto, "source": source,
           "entry": {"name": mol["name"], "fmt": mol["fmt"], "original": mol["original"],
                     "charge": info["charge"], "mult": info["multiplicity"]},
           "attempt": attempt}
    (rd / "job.json").write_text(json.dumps(job, indent=1))
    for f in ("result.json", "progress.json"):
        p = rd / f
        if p.exists():
            p.unlink()
    return rd


def _start(run):
    pid = run["project_id"]
    mol = store.get_molecule(pid, run["molecule_id"])
    proto = store.get_protocol(pid, run["protocol_id"])["config"]
    attempts = run["attempts"]
    n = len(attempts) + 1
    attempt = {"n": n}
    if attempts:
        last = attempts[-1]
        code = (last.get("error") or {}).get("code")
        if code == "no_converged_geometry":
            attempt["opt_max_steps"] = proto["opt_max_steps"] * (2 ** min(n - 1, 2))
        elif code == "engine_error":
            attempt["embed_seed"] = proto["embed_seed"] + n - 1
        elif last.get("outcome") == "cancelled":
            pass
    rd = _write_job(run, mol, proto, attempt)
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(rd), "OMP_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1",
           "LANG": "C.UTF-8"}  # scrubbed: no API keys reach the worker
    # Allowed through: only what the user's own licensed engines (ORCA, Gaussian, CREST) need in order to start.
    for k in ("ORCA_PATH", "GAUSSIAN_PATH", "CREST_PATH", "g16root", "g09root", "GAUSS_EXEDIR", "LD_LIBRARY_PATH"):
        if os.environ.get(k):
            env[k] = os.environ[k]
    err = open(rd / "worker.stderr", "a")
    p = subprocess.Popen([sys.executable, "-I", str(WORKER), str(rd)], cwd=str(rd), env=env,
                         stdout=subprocess.DEVNULL, stderr=err, preexec_fn=_limits(wall_limit(proto)), close_fds=True)
    attempts.append({"n": n, "started": time.time(), "params": {k: v for k, v in attempt.items() if k != "n"},
                     "outcome": "running"})
    store.update_run(run["id"], status="running", started=time.time(), attempts=attempts, reason=None)
    _procs[run["id"]] = {"p": p, "t0": time.time(), "pid": pid, "attempt": attempt, "err": err, "wall": wall_limit(proto)}


def _finish(rid, info, rc, killed_reason=None):
    pid = info["pid"]
    run = store.get_run(pid, rid)
    rd = run_dir(pid, rid)
    info["err"].close()
    elapsed = time.time() - info["t0"]
    store.add_cpu(pid, elapsed)
    attempts = run["attempts"]
    att = attempts[-1]
    att["finished"] = time.time()
    att["wall_s"] = elapsed
    res = None
    if (rd / "result.json").exists():
        try:
            res = json.loads((rd / "result.json").read_text())
        except Exception:
            res = None
    cpu_total = (run["cpu_s"] or 0) + elapsed
    if killed_reason == "cancelled":
        att["outcome"] = "cancelled"
        store.update_run(rid, status="cancelled", finished=time.time(), attempts=attempts, cpu_s=cpu_total,
                         reason="Cancelled by user (can be resumed).")
        return
    if res and res.get("status") == "done":
        att["outcome"] = "done"
        best = res["conformers"][0]
        summ = {"n_unique": len(res["conformers"]), "best_id": best["id"], "best_energy_eh": best["energy_eh"],
                "gap_to_second_kcal_mol": (res["conformers"][1]["rel_energy_kcal_mol"]
                                           if len(res["conformers"]) > 1 else None),
                "counts": res["counts"], "formula": res["molecule"]["formula"]}
        store.update_run(rid, status="done", finished=time.time(), attempts=attempts, cpu_s=cpu_total,
                         error=None, summary=summ, reason=None)
        return
    if res and res.get("status") == "failed":
        err = res["error"]
    elif killed_reason:
        err = {"code": killed_reason, "recoverable": False, "message": {
            "wall_timeout": f"Exceeded the wall-time limit ({info.get('wall', LIMITS['run_wall_seconds'])} s). "
                            "Reduce the number of conformers or the molecule size.",
            "cpu_limit": "CPU-time limit reached."}.get(killed_reason, killed_reason)}
    else:
        sig = -rc if rc is not None and rc < 0 else None
        code = {int(signal.SIGXCPU): "cpu_limit", int(signal.SIGKILL): "worker_killed",
                int(signal.SIGXFSZ): "output_limit"}.get(sig, "worker_crash")
        err = {"code": code, "recoverable": False,
               "message": f"Worker ended unexpectedly (exit code {rc}). A resource limit may have been hit."}
    att["outcome"] = "failed"
    att["error"] = err
    over_budget = store.project(pid)["cpu_used_s"] >= store.project(pid)["cpu_limit_s"]
    n_att = len(attempts)
    if err.get("code") in RECOVERABLE and n_att < LIMITS["max_attempts"] and not over_budget:
        store.update_run(rid, status="pending", attempts=attempts, cpu_s=cpu_total,
                         reason=f"Automatic retry {n_att}/{LIMITS['max_attempts'] - 1} after {err['code']}.",
                         error=err)
        return
    reason = err["message"]
    if err.get("code") in RECOVERABLE and over_budget:
        reason += " Automatic retry skipped: the project's compute budget is exhausted."
    elif err.get("code") in RECOVERABLE:
        reason += f" Automatic retries exhausted ({n_att} attempts)."
    store.update_run(rid, status="blocked", finished=time.time(), attempts=attempts, cpu_s=cpu_total,
                     error=err, reason=reason)


def _loop():
    while not _stop.is_set():
        try:
            tick()
        except Exception as ex:  # keep the scheduler alive
            print("scheduler error:", ex, file=sys.stderr)
        time.sleep(0.25)


def tick():
    # 1. poll running workers
    for rid, info in list(_procs.items()):
        p = info["p"]
        run = store.get_run(info["pid"], rid)
        rc = p.poll()
        killed = None
        if rc is None:
            if run and run["cancel_requested"]:
                killed = "cancelled"
            elif time.time() - info["t0"] > info["wall"]:
                killed = "wall_timeout"
            if killed:
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                p.wait()
                rc = p.returncode
            else:
                pf = run_dir(info["pid"], rid) / "progress.json"
                if pf.exists():
                    try:
                        store.update_run(rid, progress=json.loads(pf.read_text()))
                    except Exception:
                        pass
                continue
        del _procs[rid]
        _finish(rid, info, rc, killed)
    # 2. start pending runs
    free = LIMITS["global_workers"] - len(_procs)
    if free <= 0:
        return
    for run in store.runs_with_status("pending"):
        if free <= 0:
            break
        pid = run["project_id"]
        proj = store.project(pid)
        if proj["cpu_used_s"] >= proj["cpu_limit_s"]:
            store.update_run(run["id"], status="blocked", finished=time.time(),
                             reason="Project compute budget exhausted (limit applies to retries too).",
                             error={"code": "budget_exhausted", "recoverable": False,
                                    "message": "Project compute budget exhausted."})
            continue
        if sum(1 for i in _procs.values() if i["pid"] == pid) >= LIMITS["project_concurrency"]:
            continue
        _start(run)
        free -= 1


def start():
    global _thread
    # runs interrupted by a restart go back to the queue
    for r in store.runs_with_status("running"):
        store.update_run(r["id"], status="pending", reason="Resumed after server restart.")
    _stop.clear()
    _thread = threading.Thread(target=_loop, name="atomic-scheduler", daemon=True)
    _thread.start()


def stop():
    _stop.set()
    for rid, info in list(_procs.items()):
        try:
            os.killpg(info["p"].pid, signal.SIGKILL)
        except Exception:
            pass
    _procs.clear()


def cancel(pid, rid):
    run = store.get_run(pid, rid)
    if run["status"] == "pending":
        store.update_run(rid, status="cancelled", finished=time.time(), reason="Cancelled before start.")
    elif run["status"] == "running":
        store.update_run(rid, cancel_requested=1)


def resume(pid, rid):
    run = store.get_run(pid, rid)
    if run["status"] not in ("cancelled", "blocked"):
        raise ValueError("Only cancelled or blocked runs can be resumed.")
    err = run.get("error") or {}
    if err.get("code", "").startswith("input_"):
        raise ValueError("This input cannot be computed; fix the structure and resubmit it.")
    if len(run["attempts"]) >= LIMITS["max_attempts"] * 2:
        raise ValueError("Attempt limit reached for this run; change the protocol to create a new result.")
    proj = store.project(pid)
    if proj["cpu_used_s"] >= proj["cpu_limit_s"]:
        raise ValueError("Project compute budget exhausted.")
    store.update_run(rid, status="pending", cancel_requested=0, reason="Resumed by user.", error=None,
                     finished=None)
