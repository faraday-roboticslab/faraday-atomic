"""One-click installation of optional engines from the UI. Fixed commands only: no user input reaches a shell.

Allowed when the request comes from the machine itself (loopback) or when ATOMIC_ALLOW_INSTALL=1.
A shared multi-user deployment should leave it off and install engines at build time.
"""
from __future__ import annotations

import importlib
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LOOPBACK = {"127.0.0.1", "::1", "localhost"}
_jobs: dict[str, dict] = {}
_lock = threading.Lock()

COMMANDS = {
    "crest": (["bash", str(ROOT / "tools" / "install_crest.sh")], {"ATOMIC_AUTO_CREST": "1"}),
    "pyscf": ([sys.executable, "-m", "pip", "install", "--disable-pip-version-check", "pyscf==2.15.1", "pyscf-dispersion==1.7.0",
               "geometric==1.1.1"], {}),
    "dock": ([sys.executable, "-m", "pip", "install", "--disable-pip-version-check", "vina==1.2.7", "meeko==0.8.0", "gemmi"], {}),
    "ml": ([sys.executable, "-m", "app.install_models"], {}),
    "psi4": (["bash", str(ROOT / "tools" / "install_psi4.sh")], {}),
    "fep": (["bash", str(ROOT / "tools" / "install_fep.sh")], {}),
    "fold": (["bash", str(ROOT / "tools" / "install_esmfold.sh")], {}),
}


def allowed(client_host: str | None) -> bool:
    return os.environ.get("ATOMIC_ALLOW_INSTALL") == "1" or (client_host or "") in LOOPBACK


def _log_path(engine):
    base = Path(os.environ.get("ATOMIC_DATA_DIR") or ROOT / "data")
    base.mkdir(parents=True, exist_ok=True)
    return base / f"install_{engine}.log"


def _run(engine):
    cmd, extra = COMMANDS[engine]
    log = _log_path(engine)
    try:
        with open(log, "w") as f:
            f.write(f"$ {' '.join(cmd)}\n")
            f.flush()
            p = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env={**os.environ, **extra}, timeout=1500)
        importlib.invalidate_caches()
        rc = p.returncode
    except Exception as ex:  # timeout, missing bash...
        rc = -1
        with open(log, "a") as f:
            f.write(f"\n{type(ex).__name__}: {ex}\n")
    with _lock:
        _jobs[engine].update(state="done" if rc == 0 else "failed", returncode=rc, finished=time.time())


def start(engine: str) -> dict:
    if engine not in COMMANDS:
        raise ValueError("Unknown engine")
    with _lock:
        if _jobs.get(engine, {}).get("state") == "running":
            return dict(_jobs[engine])
        _jobs[engine] = {"state": "running", "started": time.time(), "finished": None, "returncode": None}
    threading.Thread(target=_run, args=(engine,), daemon=True).start()
    return dict(_jobs[engine])


def status() -> dict:
    out = {}
    for e in COMMANDS:
        j = dict(_jobs.get(e, {"state": "idle"}))
        try:
            j["log"] = "\n".join(_log_path(e).read_text().splitlines()[-8:])
        except Exception:
            j["log"] = ""
        out[e] = j
    return out
