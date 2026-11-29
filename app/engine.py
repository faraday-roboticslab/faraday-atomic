"""Scientific engine: GFN-xTB through tblite (Grimme group), geometry optimisation with ASE LBFGS.

Every energy, gradient and orbital value in Atomic comes from this module's calls into tblite.
Units: energies Hartree (Eh), lengths Angstrom, forces eV/Angstrom (ASE convention) internally.
"""
from __future__ import annotations

import importlib.metadata as md
import platform
import sys

import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.optimize import LBFGS
from rdkit import Chem
from tblite.interface import Calculator as TBCalculator

from .config import HARTREE_TO_EV

BOHR = 0.529177210903  # Angstrom per Bohr (CODATA 2018)
ATOMIC_MASS = {  # most abundant isotope masses (u), RDKit periodic table; GFN2-xTB covers Z = 1 to 86
    1: 1.007825, 3: 7.0160045, 4: 9.0121822, 5: 11.0093054, 6: 12.0, 7: 14.003074,
    8: 15.9949146, 9: 18.9984032, 11: 22.9897693, 12: 23.9850417, 13: 26.9815386, 14: 27.9769265,
    15: 30.9737616, 16: 31.972071, 17: 34.9688527, 19: 38.9637067, 20: 39.962591, 21: 44.9559119,
    22: 47.9479463, 23: 50.9439595, 24: 51.9405075, 25: 54.9380451, 26: 55.9349375, 27: 58.933195,
    28: 57.9353429, 29: 62.9295975, 30: 63.9291422, 31: 68.9255736, 32: 73.9211778, 33: 74.9215965,
    34: 79.9165213, 35: 78.9183371, 37: 84.9117897, 38: 87.9056121, 39: 88.9058483, 40: 89.9047044,
    41: 92.9063781, 42: 97.9054082, 43: 96.906365, 44: 101.9043493, 45: 102.905504, 46: 105.903486,
    47: 106.905097, 48: 113.9033585, 49: 114.903878, 50: 119.9021947, 51: 120.9038157, 52: 129.9062244,
    53: 126.904473, 55: 132.9054519, 56: 137.9052472, 72: 179.94655, 73: 180.9479958, 74: 183.9509312,
    75: 186.9557531, 76: 191.9614807, 77: 192.9629264, 78: 194.9647911, 79: 196.9665687, 80: 201.970643,
    81: 204.9744275, 82: 207.9766521, 83: 208.9803987,
}



def versions() -> dict:
    def v(p):
        try:
            return md.version(p)
        except Exception:
            return None
    try:
        from tblite.interface import library
        lib = ".".join(map(str, library.get_version()))
    except Exception:
        lib = None
    return {
        "engine": "tblite (GFN-xTB)", "tblite_python": v("tblite"), "tblite_library": lib,
        "ase": v("ase"), "rdkit": v("rdkit"), "numpy": v("numpy"),
        "python": sys.version.split()[0], "platform": platform.platform(),
    }


def _tb(method, numbers, pos_bohr, charge, uhf, solvent=None):
    calc = TBCalculator(method, np.asarray(numbers), pos_bohr, charge=float(charge), uhf=int(uhf))
    calc.set("verbosity", 0)
    if solvent:
        calc.add("alpb-solvation", solvent)  # implicit solvent (ALPB), same model in every call of a run
    return calc


class XTBCalc(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, method="GFN2-xTB", charge=0, uhf=0, solvent=None, **kw):
        super().__init__(**kw)
        self.method, self.charge, self.uhf, self.solvent = method, charge, uhf, solvent

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        calc = _tb(self.method, atoms.get_atomic_numbers(), atoms.get_positions() / BOHR, self.charge, self.uhf, self.solvent)
        res = calc.singlepoint()
        self.results["energy"] = float(res.get("energy")) * HARTREE_TO_EV
        self.results["forces"] = -np.asarray(res.get("gradient")) * HARTREE_TO_EV / BOHR


def single_point(numbers, coords_A, method, charge, uhf, solvent=None):
    """Authoritative single point. Returns energy (Eh), gradient (Eh/Bohr), dipole, orbital data."""
    calc = _tb(method, numbers, np.asarray(coords_A, float) / BOHR, charge, uhf, solvent)
    r = calc.singlepoint()
    e_orb = np.asarray(r.get("orbital-energies"))
    occ = np.asarray(r.get("orbital-occupations"))
    homo = lumo = None
    if uhf == 0:
        occupied = np.where(occ > 1.0)[0]
        if len(occupied) and occupied[-1] + 1 < len(e_orb):
            homo, lumo = float(e_orb[occupied[-1]]), float(e_orb[occupied[-1] + 1])
    return {
        "energy_eh": float(r.get("energy")),
        "gradient": np.asarray(r.get("gradient")),
        "dipole": np.asarray(r.get("dipole")),
        "homo_ev": None if homo is None else homo * HARTREE_TO_EV,
        "lumo_ev": None if lumo is None else lumo * HARTREE_TO_EV,
    }


def optimize(symbols, coords_A, method, charge, uhf, fmax_eV_A, max_steps, solvent=None):
    numbers = [Chem.GetPeriodicTable().GetAtomicNumber(s) for s in symbols]
    at = Atoms(numbers=numbers, positions=np.asarray(coords_A, float))
    at.calc = XTBCalc(method=method, charge=charge, uhf=uhf, solvent=solvent)
    opt = LBFGS(at, logfile=None, maxstep=0.2)
    converged = bool(opt.run(fmax=fmax_eV_A, steps=max_steps))
    forces = at.get_forces()
    fmax_final = float(np.max(np.linalg.norm(forces, axis=1)))
    final = single_point(numbers, at.get_positions(), method, charge, uhf, solvent)
    return {
        "coords_A": at.get_positions(), "converged": converged, "steps": int(opt.get_number_of_steps()),
        "fmax_final_eV_A": fmax_final, **final,
    }


def harmonic_analysis(symbols, coords_A, method, charge, uhf, delta_A=0.005, solvent=None):
    """Finite-difference Hessian from analytic xTB gradients (two-point), plus dipole derivatives.

    Returns frequencies (cm^-1, negative = imaginary), relative IR intensities and mass-weighted
    normal-mode displacement vectors. The structure should be a minimum (use after optimize()).
    """
    numbers = np.array([Chem.GetPeriodicTable().GetAtomicNumber(s) for s in symbols])
    x0 = np.asarray(coords_A, float)
    n = len(numbers)

    def grad_dip(x):
        res = _tb(method, numbers, x / BOHR, charge, uhf, solvent).singlepoint()
        return np.asarray(res.get("gradient")).reshape(-1) / BOHR, np.asarray(res.get("dipole"))  # Eh/Bohr -> Eh/A

    H = np.zeros((3 * n, 3 * n))
    dmu = np.zeros((3 * n, 3))
    for i in range(n):
        for k in range(3):
            xp, xm = x0.copy(), x0.copy()
            xp[i, k] += delta_A
            xm[i, k] -= delta_A
            gp, dp = grad_dip(xp)
            gm, dm = grad_dip(xm)
            H[3 * i + k] = (gp - gm) / (2 * delta_A)  # Eh / A^2
            dmu[3 * i + k] = (dp - dm) / (2 * delta_A)  # (e*Bohr) / A
    H = 0.5 * (H + H.T)
    m = np.repeat([ATOMIC_MASS[int(z)] for z in numbers], 3)
    Hm = H / np.sqrt(np.outer(m, m))
    # sqrt(Eh/(u Bohr^2)) = 5140.4871 cm^-1 ; our Hessian is per Angstrom^2, so scale by sqrt(BOHR^2)=BOHR
    factor = 5140.4871 * BOHR
    # Translations and rotations are projected out explicitly (mass-weighted Cartesian space) BEFORE the
    # diagonalisation, so a genuine low-frequency vibration is never discarded by mistake and the 5/6 rigid
    # modes do not contaminate the spectrum (the Hessian is only approximately invariant at a numerical minimum).
    masses = m[::3]
    com = np.average(x0, axis=0, weights=masses)
    xc = x0 - com
    rigid = []
    for k in range(3):
        t = np.zeros((n, 3))
        t[:, k] = np.sqrt(masses)
        rigid.append(t.reshape(-1))
        e = np.zeros(3)
        e[k] = 1.0
        rigid.append((np.cross(e, xc) * np.sqrt(masses)[:, None]).reshape(-1))
    U_r, S_r, _ = np.linalg.svd(np.array(rigid).T, full_matrices=False)
    sx = np.linalg.svd(xc, compute_uv=False)
    linear = n > 1 and sx[1] < 1e-3 * sx[0]  # tolerance absorbs a near-linear optimised geometry (e.g. CO2)
    n_rigid = 3 if n == 1 else (5 if linear else 6)
    D = U_r[:, :n_rigid]
    # orthonormal basis of the internal-motion subspace
    Qfull, _ = np.linalg.qr(np.hstack([D, np.eye(3 * n)]))
    Q = Qfull[:, D.shape[1]:3 * n]
    w2, Uq = np.linalg.eigh(Q.T @ Hm @ Q)
    V = Q @ Uq
    freq = np.sign(w2) * np.sqrt(np.abs(w2)) * factor
    modes, freqs, ints = [], [], []
    for idx in range(V.shape[1]):
        q = V[:, idx]
        disp = (q / np.sqrt(m)).reshape(n, 3)
        disp = disp / np.max(np.linalg.norm(disp, axis=1))
        d = (q / np.sqrt(m)) @ dmu
        ints.append(float(np.dot(d, d)))
        freqs.append(float(freq[idx]))
        modes.append(disp.tolist())
    order2 = np.argsort(freqs)
    freqs = [freqs[i] for i in order2]
    ints = [ints[i] for i in order2]
    modes = [modes[i] for i in order2]
    imax = max(ints) if ints and max(ints) > 0 else 1.0
    return {
        "frequencies_cm1": freqs,
        "relative_intensity": [i / imax for i in ints],
        "modes_displacement": modes,
        "n_imaginary": int(sum(1 for f in freqs if f < -20)),
        "method_note": "Harmonic, unscaled, finite-difference Hessian of analytic xTB gradients, translations and rotations projected out "
                       f"(step {delta_A} A). Intensities are relative (dipole derivatives, arbitrary scale).",
    }


def _numbers_of(symbols):
    """Atomic numbers for a list of element symbols (used by the periodic and analysis code paths)."""
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetAtomicNumber(s) for s in symbols])
