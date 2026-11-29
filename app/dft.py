"""DFT single points on xTB geometries ("DFT//xTB"): PySCF (bundled, open source) and ORCA (bring your own install).

* PySCF: real Kohn-Sham DFT, density fitting, optional D3(BJ) dispersion. Runs in the isolated worker.
* ORCA: used only if an `orca` executable is installed (set ORCA_PATH). ORCA is licensed software that Atomic cannot
  redistribute. Atomic writes the input from a fixed template (no user text) and parses `FINAL SINGLE POINT ENERGY`.
* Gaussian is not integrated (commercial licence, cannot be shipped or tested here).
Energies are electronic energies in Hartree. Geometries are never re-optimised at the DFT level in this release.
"""
from __future__ import annotations

import importlib.metadata as md
import os
import re
import shutil
import subprocess
from pathlib import Path

from .config import DFT_BASIS, DFT_DISPERSION, DFT_FUNCTIONALS

HEAVY_ECP_Z = 36  # def2 ECPs start after Kr


def pyscf_version() -> str | None:
    try:
        return md.version("pyscf")
    except Exception:
        return None


def orca_path() -> str | None:
    p = os.environ.get("ORCA_PATH") or shutil.which("orca")
    return p if p and os.access(p, os.X_OK) else None


def method_label(fn, basis, disp, geom_method) -> str:
    d = "-D3(BJ)" if disp else ""
    return f"{fn}{d}/{basis}//{geom_method}"


def pyscf_energy(symbols, coords_A, charge, uhf, functional, basis, dispersion) -> dict:
    import pyscf
    from pyscf import dft, gto, lib
    lib.num_threads(1)
    zs = [gto.charge(s) for s in symbols]
    kw = {"ecp": basis} if max(zs) > HEAVY_ECP_Z else {}
    mol = gto.M(atom=[(s, tuple(map(float, c))) for s, c in zip(symbols, coords_A)], basis=basis,
                charge=int(charge), spin=int(uhf), unit="Angstrom", verbose=0, **kw)
    mf = (dft.RKS(mol) if uhf == 0 else dft.UKS(mol)).density_fit()
    mf.xc = functional
    if dispersion:
        mf.disp = dispersion
    mf.conv_tol = 1e-8
    mf.max_cycle = 150
    e = mf.kernel()
    if not mf.converged:
        raise RuntimeError("SCF did not converge")
    return {"energy_eh": float(e), "n_basis": int(mol.nao), "pyscf": pyscf.__version__}


def orca_input(symbols, coords_A, charge, uhf, functional, basis, dispersion) -> str:
    kw = f"! {functional} {'D3BJ ' if dispersion else ''}{basis} TightSCF"
    body = "\n".join(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}" for s, c in zip(symbols, coords_A))
    return f"{kw}\n%pal nprocs 1 end\n* xyz {int(charge)} {int(uhf) + 1}\n{body}\n*\n"


_ORCA_E = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")


def parse_orca_output(text: str) -> float:
    m = _ORCA_E.findall(text)
    if not m or "ORCA TERMINATED NORMALLY" not in text:
        raise RuntimeError("ORCA did not terminate normally")
    return float(m[-1])


def orca_energy(symbols, coords_A, charge, uhf, functional, basis, dispersion, workdir: Path, tag: str, timeout_s: int):
    exe = orca_path()
    if not exe:
        raise RuntimeError("ORCA is not installed on this server (set ORCA_PATH).")
    wd = Path(workdir) / "orca" / tag
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "job.inp").write_text(orca_input(symbols, coords_A, charge, uhf, functional, basis, dispersion))
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(wd), "OMP_NUM_THREADS": "1", "LANG": "C.UTF-8"}
    p = subprocess.run([exe, "job.inp"], cwd=str(wd), env=env, capture_output=True, text=True, timeout=timeout_s)
    (wd / "job.out").write_text(p.stdout)
    return {"energy_eh": parse_orca_output(p.stdout), "orca": (re.search(r"Program Version\s+(\S+)", p.stdout) or [None, None])[1]}


def validate(engine, functional, basis, dispersion):
    if functional not in DFT_FUNCTIONALS:
        raise ValueError(f"dft_functional must be one of {DFT_FUNCTIONALS}")
    if basis not in DFT_BASIS:
        raise ValueError(f"dft_basis must be one of {DFT_BASIS}")
    if dispersion not in DFT_DISPERSION:
        raise ValueError(f"dft_dispersion must be one of {DFT_DISPERSION}")


# --------------------------------------------------------------------------- GPU acceleration
def gpu_info() -> dict:
    """What GPU acceleration is available for DFT here. gpu4pyscf runs the same PySCF calculations on an NVIDIA
    card, typically ten to a hundred times faster than the CPU build on the same molecule."""
    info = {"available": False, "device": None, "gpu4pyscf": None, "reason": None}
    try:
        import gpu4pyscf
        info["gpu4pyscf"] = getattr(gpu4pyscf, "__version__", "installed")
    except ImportError:
        info["reason"] = "gpu4pyscf is not installed"
    try:
        import cupy
        n = cupy.cuda.runtime.getDeviceCount()
        if n:
            props = cupy.cuda.runtime.getDeviceProperties(0)
            info["device"] = props["name"].decode() if isinstance(props["name"], bytes) else str(props["name"])
            info["n_devices"] = n
    except Exception as ex:
        info["reason"] = info["reason"] or f"no CUDA device visible ({type(ex).__name__})"
    info["available"] = bool(info["gpu4pyscf"] and info["device"])
    if not info["available"] and not info["reason"]:
        info["reason"] = "gpu4pyscf is installed but no CUDA device is visible"
    return info


def pyscf_energy_gpu(symbols, coords_A, charge, uhf, functional, basis, dispersion):
    """Same single point as pyscf_energy, run on the GPU. Raises if no GPU build is present: it never silently
    falls back to the CPU, because a user who asked for the GPU needs to know they did not get it."""
    g = gpu_info()
    if not g["available"]:
        raise RuntimeError(f"No GPU DFT here: {g['reason']}.")
    from gpu4pyscf import dft as gdft
    from pyscf import gto
    mol = gto.M(atom=[(s, tuple(c)) for s, c in zip(symbols, coords_A)], basis=basis, charge=int(charge),
                spin=int(uhf), unit="Angstrom", verbose=0)
    mf = (gdft.RKS(mol) if uhf == 0 else gdft.UKS(mol)).density_fit()
    mf.xc = functional
    if dispersion:
        mf.disp = dispersion
    e = float(mf.kernel())
    return {"energy_eh": e, "n_basis": int(mol.nao), "engine": "gpu4pyscf", "device": g["device"],
            "homo_ev": None, "lumo_ev": None}


# --------------------------------------------------------------------------- Psi4 (open source, optional)
PSI4_FUNCTIONALS = {"PBE0": "PBE0", "B3LYP": "B3LYP", "PBE": "PBE", "TPSS": "TPSS"}


def psi4_path() -> str | None:
    p = os.environ.get("PSI4_PATH")
    if p and os.access(p, os.X_OK):
        return p
    local = Path(__file__).resolve().parent.parent / ".engines" / "psi4" / "bin" / "psi4"
    if local.is_file() and os.access(local, os.X_OK):
        return str(local)
    return shutil.which("psi4")


def psi4_input(symbols, coords_A, charge, uhf, functional, basis, dispersion, task="sp", mem_mb=2000) -> str:
    body = "\n".join(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}" for s, c in zip(symbols, coords_A))
    fn = PSI4_FUNCTIONALS[functional] + ("-D3BJ" if dispersion else "")
    verb = {"sp": "energy", "opt": "optimize", "freq": "frequency"}[task]
    return (f"memory {int(mem_mb)} MB\n\nmolecule {{\n{int(charge)} {int(uhf) + 1}\n{body}\n}}\n\n"
            f"set basis {basis}\nset reference {'rks' if uhf == 0 else 'uks'}\nset scf_type df\n\n"
            f"e = {verb}('{fn}')\nprint_variables()\n")


_P4_E = re.compile(r"Total Energy\s*=\s*(-?\d+\.\d+)")
_P4_VER = re.compile(r"Psi4:? ?(?:version )?(\d+\.\d+(?:\.\d+)?)")


def parse_psi4_output(text: str, want_geometry=False) -> dict:
    es = _P4_E.findall(text)
    if "Psi4 exiting successfully" not in text or not es:
        bad = [l for l in text.splitlines() if "Error" in l or "Fatal" in l]
        raise RuntimeError(f"Psi4 did not finish: {(bad[-1] if bad else 'no total energy found')[:200]}")
    out = {"energy_eh": float(es[-1]), "psi4": (_P4_VER.search(text) or [None, None])[1]}
    if want_geometry:
        # the block under "Final optimized geometry" is the one that matters; fall back to the last geometry printed
        tail = text[text.rindex("Final optimized geometry"):] if "Final optimized geometry" in text else text
        blocks = re.findall(r"Geometry \(in Angstrom\)[^\n]*\n\n(.*?)\n\s*\n", tail, re.S)
        if not blocks:
            raise RuntimeError("Psi4 output has no geometry block")
        sym, xyz = [], []
        for ln in blocks[-1].splitlines():
            f = ln.split()
            if len(f) >= 4 and f[0].isalpha():
                try:
                    xyz.append([float(f[1]), float(f[2]), float(f[3])])
                    sym.append(f[0])
                except ValueError:
                    continue
        out.update(symbols=sym, coords_A=xyz,
                   converged=("Final optimized geometry" in text or "Optimization is complete" in text))
    return out


def psi4_run(symbols, coords_A, charge, uhf, functional, basis, dispersion, workdir: Path, tag: str,
             timeout_s: int, task="sp"):
    exe = psi4_path()
    if not exe:
        raise RuntimeError("Psi4 is not installed on this server (install it from the Engines panel).")
    wd = Path(workdir) / "psi4" / tag
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "job.in").write_text(psi4_input(symbols, coords_A, charge, uhf, functional, basis, dispersion, task))
    env = {"PATH": str(Path(exe).parent) + os.pathsep + os.environ.get("PATH", "/usr/bin:/bin"),
           "HOME": str(wd), "OMP_NUM_THREADS": "1", "LANG": "C.UTF-8", "PSI_SCRATCH": str(wd)}
    p = subprocess.run([exe, "job.in", "job.out", "-n", "1"], cwd=str(wd), env=env, capture_output=True,
                       text=True, timeout=timeout_s)
    log = wd / "job.out"
    return parse_psi4_output(log.read_text(errors="replace") if log.exists() else p.stdout + p.stderr,
                             want_geometry=(task == "opt"))


# --------------------------------------------------------------------------- Gaussian (g16 / g09)
GAUSSIAN_FUNCTIONALS = {"PBE0": "PBE1PBE", "B3LYP": "B3LYP", "PBE": "PBEPBE", "TPSS": "TPSSTPSS"}
GAUSSIAN_BASIS = {"def2-SVP": "Def2SVP", "def2-TZVP": "Def2TZVP", "6-31G*": "6-31G(d)", "cc-pVDZ": "cc-pVDZ"}


def gaussian_path() -> str | None:
    """A Gaussian executable, only if the user installed their own licensed copy (never shipped by Atomic)."""
    p = os.environ.get("GAUSSIAN_PATH")
    if p and os.access(p, os.X_OK):
        return p
    for name in ("g16", "g09"):
        w = shutil.which(name)
        if w:
            return w
    return None


def gaussian_input(symbols, coords_A, charge, uhf, functional, basis, dispersion, task="sp", nproc=1, mem_mb=1500) -> str:
    fn, bs = GAUSSIAN_FUNCTIONALS[functional], GAUSSIAN_BASIS[basis]
    kw = {"sp": "SP", "opt": "Opt", "freq": "Freq"}[task]
    disp = " EmpiricalDispersion=GD3BJ" if dispersion else ""
    body = "\n".join(f"{s:<2} {c[0]:14.8f} {c[1]:14.8f} {c[2]:14.8f}" for s, c in zip(symbols, coords_A))
    return (f"%NProcShared={int(nproc)}\n%Mem={int(mem_mb)}MB\n#p {fn}/{bs}{disp} {kw} SCF=Tight\n\n"
            f"Atomic generated input\n\n{int(charge)} {int(uhf) + 1}\n{body}\n\n")


_G_E = re.compile(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)")
_G_OK = re.compile(r"Normal termination of Gaussian")
_G_VER = re.compile(r"Gaussian (\d\d):\s*\S+")
# Gaussian's orientation block has TWO rulers before the atoms (title, ruler, two header lines, ruler, atoms, ruler).
_G_ORIENT = re.compile(r"(?:Standard|Input) orientation:\s*\n\s*-{20,}\n.*?\n\s*-{20,}\n(.*?)\n\s*-{20,}", re.S)
_G_ERR = re.compile(r"^\s*(Error termination.*|.*QPErr.*)$", re.M)


def parse_gaussian_output(text: str, want_geometry=False) -> dict:
    """Last SCF energy (and the final geometry for an Opt). Raises unless Gaussian terminated normally."""
    es = _G_E.findall(text)
    if not _G_OK.search(text) or not es:
        err = (_G_ERR.search(text) or [None, "no SCF energy found"])[1]
        raise RuntimeError(f"Gaussian did not terminate normally: {str(err).strip()[:200]}")
    out = {"energy_eh": float(es[-1]), "n_scf": len(es),
           "gaussian": (_G_VER.search(text) or [None, None])[1]}
    if want_geometry:
        blocks = _G_ORIENT.findall(text)
        if not blocks:
            raise RuntimeError("Gaussian output has no geometry block")
        pt = {}
        coords = []
        for ln in blocks[-1].splitlines():
            f = ln.split()
            if len(f) < 6:
                continue
            try:  # the block starts with column headers; only numeric rows are atoms
                center, z, xyz = int(f[0]), int(f[1]), [float(f[3]), float(f[4]), float(f[5])]
            except ValueError:
                continue
            pt[len(coords)] = z
            coords.append(xyz)
        out["coords_A"] = coords
        out["atomic_numbers"] = [pt[i] for i in range(len(coords))]
        out["converged"] = "Optimization completed" in text
    return out


def gaussian_run(symbols, coords_A, charge, uhf, functional, basis, dispersion, workdir: Path, tag: str,
                 timeout_s: int, task="sp"):
    exe = gaussian_path()
    if not exe:
        raise RuntimeError("Gaussian is not installed on this server (set GAUSSIAN_PATH to your licensed g16/g09).")
    wd = Path(workdir) / "gaussian" / tag
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "job.gjf").write_text(gaussian_input(symbols, coords_A, charge, uhf, functional, basis, dispersion, task))
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(wd), "GAUSS_SCRDIR": str(wd),
           "OMP_NUM_THREADS": "1", "LANG": "C.UTF-8"}
    for k in ("g16root", "g09root", "GAUSS_EXEDIR", "LD_LIBRARY_PATH"):  # the user's own Gaussian environment
        if os.environ.get(k):
            env[k] = os.environ[k]
    p = subprocess.run([exe, "job.gjf", "job.log"], cwd=str(wd), env=env, capture_output=True, text=True, timeout=timeout_s)
    log = wd / "job.log"
    text = log.read_text(errors="replace") if log.exists() else (p.stdout + p.stderr)
    return parse_gaussian_output(text, want_geometry=(task == "opt"))


# --------------------------------------------------------------------------- ORCA geometry optimisation
_O_OPT_OK = re.compile(r"THE OPTIMIZATION HAS CONVERGED")
_O_XYZ = re.compile(r"CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\n(.*?)\n\s*\n", re.S)


def parse_orca_geometry(text: str) -> dict:
    blocks = _O_XYZ.findall(text)
    if not blocks:
        raise RuntimeError("ORCA output has no Cartesian coordinates block")
    sym, coords = [], []
    for ln in blocks[-1].splitlines():
        f = ln.split()
        if len(f) == 4:
            sym.append(f[0])
            coords.append([float(f[1]), float(f[2]), float(f[3])])
    return {"symbols": sym, "coords_A": coords, "converged": bool(_O_OPT_OK.search(text))}


def orca_run(symbols, coords_A, charge, uhf, functional, basis, dispersion, workdir: Path, tag: str,
             timeout_s: int, task="sp"):
    """Runs the user's own ORCA. task='sp' for an energy, 'opt' for a full geometry optimisation."""
    exe = orca_path()
    if not exe:
        raise RuntimeError("ORCA is not installed on this server (set ORCA_PATH).")
    wd = Path(workdir) / "orca" / tag
    wd.mkdir(parents=True, exist_ok=True)
    kw = {"sp": "", "opt": " Opt", "freq": " Freq"}[task]
    inp = orca_input(symbols, coords_A, charge, uhf, functional, basis, dispersion).replace(" TightSCF", kw + " TightSCF")
    (wd / "job.inp").write_text(inp)
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "HOME": str(wd), "OMP_NUM_THREADS": "1", "LANG": "C.UTF-8"}
    if os.environ.get("LD_LIBRARY_PATH"):
        env["LD_LIBRARY_PATH"] = os.environ["LD_LIBRARY_PATH"]
    p = subprocess.run([exe, "job.inp"], cwd=str(wd), env=env, capture_output=True, text=True, timeout=timeout_s)
    (wd / "job.out").write_text(p.stdout)
    out = {"energy_eh": parse_orca_output(p.stdout),
           "orca": (re.search(r"Program Version\s+(\S+)", p.stdout) or [None, None])[1]}
    if task == "opt":
        out.update(parse_orca_geometry(p.stdout))
    return out
