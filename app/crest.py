"""CREST adapter (Grimme group, iMTD-GC metadynamics conformer search).

CREST is an external program: Atomic never bundles or fakes it. `available()` reports whether a `crest`
executable is installed (PATH or $CREST_PATH). When it is not, a protocol that asks for it is BLOCKED with the
code `engine_unavailable`; there is no silent fallback to another search.

Atomic only generates the input file and the command line (no user text reaches a shell, no shell is used).
Geometries returned by CREST are re-optimised and re-scored with the same tblite calls as every other
candidate, so all energies in a result come from one engine and one version.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

from .config import HARTREE_TO_KCAL

KB_NOTE = "CREST proposes geometries; Atomic re-optimises and re-scores them with tblite."


def path() -> str | None:
    local = Path(__file__).resolve().parent.parent / ".engines" / "bin" / "crest"  # tools/install_crest.sh
    for p in (os.environ.get("CREST_PATH"), shutil.which("crest"), str(local)):
        if p and os.access(p, os.X_OK):
            return p
    return None


def _path_env(exe: str) -> str:
    """CREST calls `xtb` for some steps: put the conda env and the install folder first on its PATH."""
    root = Path(__file__).resolve().parent.parent / ".engines"
    extra = [str(Path(exe).resolve().parent), str(root / "env" / "bin"), str(root / "bin")]
    return os.pathsep.join(extra + [os.environ.get("PATH", "/usr/bin:/bin")])


def install_log(lines: int = 12) -> str:
    base = Path(os.environ.get("ATOMIC_DATA_DIR") or Path(__file__).resolve().parent.parent / "data")
    f = base / "crest_install.log"
    try:
        return "\n".join(f.read_text().splitlines()[-lines:])
    except Exception:
        return ""


def version() -> str | None:
    exe = path()
    if not exe:
        return None
    try:
        out = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=20,
                             env={"PATH": _path_env(exe), "OMP_NUM_THREADS": "1"})
        txt = (out.stdout + out.stderr)
        for line in txt.splitlines():
            if "version" in line.lower():
                return line.strip()[:120]
        return txt.strip().splitlines()[0][:120] if txt.strip() else "unknown"
    except Exception:
        return "unknown"


def build_command(exe: str, method: str, ewin_kcal: float, charge: int, uhf: int, solvent: str | None) -> list[str]:
    gfn = {"GFN2-xTB": "-gfn2", "GFN1-xTB": "-gfn1"}[method]
    cmd = [exe, "input.xyz", gfn, "-ewin", f"{ewin_kcal:g}", "-chrg", str(int(charge)), "-uhf", str(int(uhf)),
           "-T", "1"]
    if solvent:
        cmd += ["-alpb", solvent]
    return cmd


def parse_ensemble(text: str) -> list[dict]:
    """Multi-XYZ written by CREST. The comment line starts with the energy in Eh."""
    lines = text.splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        comment = lines[i + 1].split()
        energy = float(comment[0]) if comment else None
        sym, xyz = [], []
        for ln in lines[i + 2:i + 2 + n]:
            p = ln.split()
            sym.append(p[0].capitalize())
            xyz.append([float(p[1]), float(p[2]), float(p[3])])
        out.append({"symbols": sym, "coords_A": xyz, "energy_eh": energy})
        i += 2 + n
    return out


def run(symbols, coords_A, method, charge, uhf, ewin_kcal, solvent, workdir: Path, timeout_s: int):
    """Returns (ensemble, log_tail). Raises RuntimeError('engine_unavailable'|'crest_failed', message)."""
    exe = path()
    if not exe:
        raise RuntimeError("engine_unavailable", "CREST is not installed on this server (set CREST_PATH or put "
                           "`crest` on the PATH). Choose the built-in search or install CREST.")
    wd = Path(workdir) / "crest"
    wd.mkdir(parents=True, exist_ok=True)
    lines = [str(len(symbols)), "input for CREST (Angstrom)"]
    for s, c in zip(symbols, coords_A):
        lines.append(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}")
    (wd / "input.xyz").write_text("\n".join(lines) + "\n")
    env = {"PATH": _path_env(exe), "HOME": str(wd), "OMP_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "OMP_STACKSIZE": "1G", "LANG": "C.UTF-8"}
    cmd = build_command(exe, method, ewin_kcal, charge, uhf, solvent)
    try:
        p = subprocess.run(cmd, cwd=str(wd), env=env, capture_output=True, text=True, timeout=timeout_s)
    except subprocess.TimeoutExpired:
        raise RuntimeError("crest_failed", f"CREST exceeded the time limit ({timeout_s} s).")
    (wd / "crest.stdout.log").write_text(p.stdout)
    out = wd / "crest_conformers.xyz"
    if p.returncode != 0 or not out.exists():
        raise RuntimeError("crest_failed", f"CREST ended with exit code {p.returncode} and produced no ensemble. "
                           "See crest/crest.stdout.log.")
    ens = parse_ensemble(out.read_text())
    if not ens:
        raise RuntimeError("crest_failed", "CREST wrote an empty ensemble.")
    return ens, p.stdout[-600:]
