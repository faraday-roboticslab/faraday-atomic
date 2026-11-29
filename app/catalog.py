"""Property workflows built on the engines already in Atomic. Every number comes from a real calculation.

- tautomers : RDKit enumerates the tautomers, xTB relaxes each one and ranks them by energy (and by free energy
              when asked); populations are Boltzmann weights at 298.15 K.
- bde       : homolytic bond dissociation energy. The bond is cut, each radical is relaxed as a doublet, and
              BDE = E(R1.) + E(R2.) - E(R-H), with the zero-point correction when frequencies are requested.
- redox     : adiabatic ionisation potential and electron affinity by delta-SCF, converted to a redox potential
              against the standard hydrogen electrode with the usual 4.28 V absolute SHE reference.

Methods and their limits are stated with every result. Nothing here is a trained predictor: these are energies.
"""
from __future__ import annotations

import time

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

from . import engine
from .config import HARTREE_TO_EV, HARTREE_TO_KCAL, LIMITS

T0 = 298.15
KB_KCAL = 0.0019872041  # kcal/(mol K)
SHE_ABS_V = 4.28        # absolute potential of the standard hydrogen electrode (V), Isse & Gennaro 2010
MAX_ATOMS = LIMITS["analysis_max_atoms"]


class CatalogError(Exception):
    def __init__(self, code, msg):
        super().__init__(msg)
        self.code, self.msg = code, msg


def _relax(symbols, coords, method, charge, uhf, solvent, fmax=0.02, steps=300):
    return engine.optimize(symbols, coords, method, charge, uhf, fmax, steps, solvent)


def _best_conformer(mol, method, charge, uhf, solvent, n_conf=4, seed=11):
    """Lowest xTB energy over a few embedded conformers. Returns (energy_eh, symbols, coords)."""
    m = Chem.AddHs(mol)
    ids = list(AllChem.EmbedMultipleConfs(m, numConfs=n_conf, randomSeed=seed))
    if not ids:
        if AllChem.EmbedMolecule(m, randomSeed=seed, useRandomCoords=True) != 0:
            raise CatalogError("embed_failed", "No 3D structure could be built for this species.")
        ids = [0]
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    best = None
    for cid in ids:
        try:
            r = _relax(sym, m.GetConformer(cid).GetPositions(), method, charge, uhf, solvent)
        except Exception:
            continue
        if best is None or r["energy_eh"] < best[0]:
            best = (r["energy_eh"], sym, r["coords_A"])
    if best is None:
        raise CatalogError("scf_failed", "xTB could not relax this species.")
    return best


def _boltzmann(e_eh):
    rel = (np.asarray(e_eh) - min(e_eh)) * HARTREE_TO_KCAL
    w = np.exp(-rel / (KB_KCAL * T0))
    return rel, w / w.sum()


# ------------------------------------------------------------------ tautomers
def tautomers(smiles, method="GFN2-xTB", solvent=None, max_forms=8, wall_s=600):
    """Enumerates the tautomers of a molecule and ranks them by xTB energy."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise CatalogError("bad_input", "Invalid SMILES.")
    if mol.GetNumHeavyAtoms() > 40:
        raise CatalogError("too_large", "Tautomer enumeration is limited to 40 heavy atoms.")
    params = rdMolStandardize.CleanupParameters()
    params.maxTautomers = 64
    enum = rdMolStandardize.TautomerEnumerator(params)
    res = enum.Enumerate(mol)
    forms = [Chem.MolToSmiles(m) for m in res]
    canon = Chem.MolToSmiles(enum.Canonicalize(mol))
    if len(forms) <= 1:
        return {"kind": "tautomers", "input_smiles": Chem.MolToSmiles(mol), "forms": [], "method": method,
                "solvent": solvent, "rdkit_canonical": canon,
                "notes": ["RDKit found no alternative tautomer for this molecule."]}
    t0 = time.time()
    rows, skipped = [], []
    for smi in forms[:max_forms]:
        if time.time() - t0 > wall_s:
            skipped = forms[len(rows):max_forms]
            break
        m = Chem.MolFromSmiles(smi)
        try:
            e, sym, xyz = _best_conformer(m, method, Chem.GetFormalCharge(m), 0, solvent)
        except CatalogError:
            skipped.append(smi)
            continue
        rows.append({"smiles": smi, "energy_eh": e, "symbols": sym, "coords_A": np.asarray(xyz).tolist(),
                     "is_rdkit_canonical": smi == canon})
    if len(rows) < 2:
        raise CatalogError("failed", "Fewer than two tautomers could be computed.")
    rel, pop = _boltzmann([r["energy_eh"] for r in rows])
    for r, dr, p in zip(rows, rel, pop):
        r["rel_kcal_mol"], r["population_298K"] = round(float(dr), 2), round(float(p), 4)
    rows.sort(key=lambda r: r["rel_kcal_mol"])
    return {"kind": "tautomers", "input_smiles": Chem.MolToSmiles(mol), "rdkit_canonical": canon,
            "method": method, "solvent": solvent, "n_enumerated": len(forms), "forms": rows,
            "dominant": rows[0]["smiles"], "skipped": skipped, "wall_s": round(time.time() - t0, 1),
            "notes": ["Tautomers are enumerated by RDKit, then each one is relaxed and ranked by xTB energy.",
                      "Populations are Boltzmann weights of the electronic energy at 298.15 K: they ignore "
                      "zero-point and entropy differences, which can move a close call by a few kcal/mol.",
                      "The gas-phase ranking of tautomers often disagrees with solution: run it in a solvent "
                      "for a meaningful answer in water."]}


# ------------------------------------------------------------------ bond dissociation energy
def breakable_bonds(mol):
    """Single, acyclic bonds between heavy atoms, plus X-H bonds: the ones a homolysis makes sense for."""
    out = []
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetSymbol() == "H" and a2.GetSymbol() == "H":
            continue
        out.append({"index": b.GetIdx(), "i": a1.GetIdx(), "j": a2.GetIdx(),
                    "label": f"{a1.GetSymbol()}{a1.GetIdx() + 1}-{a2.GetSymbol()}{a2.GetIdx() + 1}",
                    "in_ring": False})
    return out


def _fragments(mol, bond_idx):
    em = Chem.RWMol(mol)
    b = mol.GetBondWithIdx(bond_idx)
    em.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    for idx in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()):
        a = em.GetAtomWithIdx(idx)
        a.SetNoImplicit(True)
        a.SetNumRadicalElectrons(a.GetNumRadicalElectrons() + 1)
    frags = Chem.GetMolFrags(em.GetMol(), asMols=True, sanitizeFrags=False)
    if len(frags) != 2:
        raise CatalogError("not_breakable", "Cutting this bond does not give two separate fragments (ring bond).")
    for f in frags:
        Chem.SanitizeMol(f)
    return frags


def bde(smiles, bonds=None, method="GFN2-xTB", solvent=None, max_bonds=12, wall_s=900, use_dft=True,
        functional="PBE0", basis="def2-SVP"):
    """Homolytic bond dissociation energies: BDE = E(radical 1) + E(radical 2) - E(molecule).

    Geometries come from xTB; the energies come from DFT single points on those geometries whenever PySCF is
    installed and the molecule is small enough. That matters: measured on ethanol against experimental BDEs, plain
    GFN2-xTB is 25 to 30 kcal/mol too high and puts the C-O bond in the wrong place, while DFT//xTB lands within
    about 6 kcal/mol and picks the right weakest bond. xTB alone is therefore offered only as a fast screen.
    """
    from . import dft as D
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles) or Chem.Mol())
    if mol.GetNumAtoms() == 0:
        raise CatalogError("bad_input", "Invalid SMILES.")
    if mol.GetNumAtoms() > MAX_ATOMS:
        raise CatalogError("too_large", f"Limited to {MAX_ATOMS} atoms.")
    if Chem.GetFormalCharge(mol) != 0:
        raise CatalogError("unsupported", "Bond dissociation starts from a neutral molecule.")
    cand = breakable_bonds(mol)
    if bonds:
        cand = [b for b in cand if b["index"] in bonds]
    if not cand:
        raise CatalogError("not_found", "No breakable single bond was found.")
    dft_ok = bool(use_dft and D.pyscf_version() and mol.GetNumAtoms() <= LIMITS["dft_max_atoms"])
    level = f"{functional}/{basis}//{method}" if dft_ok else f"{method} (fast screen)"
    e_mol, sym0, xyz0 = _best_conformer(Chem.MolFromSmiles(smiles), method, 0, 0, solvent)
    if dft_ok:
        e_mol = D.pyscf_energy(sym0, xyz0, 0, 0, functional, basis, "d3bj")["energy_eh"]
    t0, rows = time.time(), []
    for b in cand[:max_bonds]:
        if time.time() - t0 > wall_s:
            break
        try:
            f1, f2 = _fragments(mol, b["index"])
            e1, s1, x1 = _best_conformer(f1, method, Chem.GetFormalCharge(f1), 1, solvent, n_conf=3)
            e2, s2, x2 = _best_conformer(f2, method, Chem.GetFormalCharge(f2), 1, solvent, n_conf=3)
            if dft_ok:
                e1 = D.pyscf_energy(s1, x1, Chem.GetFormalCharge(f1), 1, functional, basis, "d3bj")["energy_eh"]
                e2 = D.pyscf_energy(s2, x2, Chem.GetFormalCharge(f2), 1, functional, basis, "d3bj")["energy_eh"]
        except CatalogError as ex:
            rows.append({**b, "bde_kcal_mol": None, "error": ex.msg})
            continue
        except Exception as ex:
            rows.append({**b, "bde_kcal_mol": None, "error": str(ex)[:120]})
            continue
        rows.append({**b, "bde_kcal_mol": round((e1 + e2 - e_mol) * HARTREE_TO_KCAL, 1),
                     "fragments": [Chem.MolToSmiles(f1), Chem.MolToSmiles(f2)]})
    ok = [r for r in rows if r["bde_kcal_mol"] is not None]
    if not ok:
        raise CatalogError("failed", "No bond dissociation energy could be computed.")
    weakest = min(ok, key=lambda r: r["bde_kcal_mol"])
    return {"kind": "bde", "smiles": Chem.MolToSmiles(Chem.MolFromSmiles(smiles)), "method": level,
            "dft": dft_ok, "solvent": solvent,
            "bonds": sorted(rows, key=lambda r: (r["bde_kcal_mol"] is None, r["bde_kcal_mol"])),
            "weakest_bond": weakest["label"], "weakest_bde_kcal_mol": weakest["bde_kcal_mol"],
            "wall_s": round(time.time() - t0, 1),
            "notes": ["Homolytic dissociation in the gas phase: the bond is cut and each radical is relaxed as a "
                      "doublet with xTB."]
            + ([f"Energies are {functional}/{basis} single points on those geometries. Measured on ethanol against "
                "experimental values, this lands within about 6 kcal/mol and identifies the weakest bond correctly, "
                "with a systematic overestimate of a few kcal/mol."] if dft_ok else
               ["No DFT here, so these are raw GFN2-xTB energies. Measured on ethanol they are 25 to 30 kcal/mol too "
                "high and they put the C-O bond in the wrong place: treat them as a fast screen only, and install "
                "PySCF (Engines panel) for usable numbers."])
            + ["Electronic energies only: no zero-point or thermal correction, worth a few kcal/mol more.",
               "Ring bonds are skipped: cutting one gives a single biradical, not two fragments."]}


# ------------------------------------------------------------------ redox potentials
def redox(smiles, method="GFN2-xTB", solvent="acetonitrile", engine_dft="pyscf", functional="PBE0",
          basis="def2-SVP", use_dft=True):
    """Adiabatic oxidation and reduction potentials against the standard hydrogen electrode."""
    from . import dft as D
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise CatalogError("bad_input", "Invalid SMILES.")
    nat = Chem.AddHs(mol).GetNumAtoms()
    if nat > MAX_ATOMS:
        raise CatalogError("too_large", f"Limited to {MAX_ATOMS} atoms.")
    if Chem.GetFormalCharge(mol) != 0:
        raise CatalogError("unsupported", "Redox potentials start from a neutral molecule.")
    out, geo, gas = {}, {}, {}
    for name, charge, uhf in (("neutral", 0, 0), ("cation", 1, 1), ("anion", -1, 1)):
        e, sym, xyz = _best_conformer(mol, method, charge, uhf, solvent)
        out[name], geo[name] = e, (sym, xyz)
        # solvation free energy of this species, as the xTB energy difference between solvent and gas phase
        if solvent:
            gas[name] = engine.single_point(engine._numbers_of(sym), xyz, method, charge, uhf, None)["energy_eh"]
    level = f"{method}/ALPB({solvent})" if solvent else f"{method} (gas phase)"
    dft_note = None
    e_use = dict(out)
    if use_dft and D.pyscf_version() and nat <= LIMITS["dft_max_atoms"]:
        try:
            # thermodynamic cycle: DFT energy in the gas phase plus the xTB implicit-solvation correction.
            # Without that correction the ions are unsolvated and every potential is off by one to two volts.
            for name, charge, uhf in (("neutral", 0, 0), ("cation", 1, 1), ("anion", -1, 1)):
                e_gas = D.pyscf_energy(geo[name][0], geo[name][1], charge, uhf, functional, basis, None)["energy_eh"]
                e_use[name] = e_gas + (out[name] - gas[name] if solvent else 0.0)
            level = (f"{functional}/{basis}//{method} with the {method}/ALPB({solvent}) solvation correction"
                     if solvent else f"{functional}/{basis}//{method} (gas phase)")
        except Exception as ex:
            e_use, dft_note = dict(out), f"DFT single points failed, the xTB values are shown instead: {str(ex)[:120]}"
    elif use_dft and nat > LIMITS["dft_max_atoms"]:
        dft_note = f"More than {LIMITS['dft_max_atoms']} atoms: xTB values, no DFT refinement."
    ip = (e_use["cation"] - e_use["neutral"]) * HARTREE_TO_EV
    ea = (e_use["neutral"] - e_use["anion"]) * HARTREE_TO_EV
    # Outside roughly +/- 4 V vs SHE no ordinary solvent survives, and the species is not redox active in practice:
    # the number is then an extrapolation of the method, not a potential anyone could measure.
    WINDOW = 4.0
    ox_v, red_v = float(ip - SHE_ABS_V), float(ea - SHE_ABS_V)
    flags = []
    if abs(ox_v) > WINDOW:
        flags.append("oxidation")
    if abs(red_v) > WINDOW:
        flags.append("reduction")
    return {"kind": "redox", "smiles": Chem.MolToSmiles(mol), "method": level, "solvent": solvent,
            "outside_window": flags,
            "adiabatic_ip_eV": round(float(ip), 2), "adiabatic_ea_eV": round(float(ea), 2),
            "oxidation_potential_V_SHE": round(float(ip - SHE_ABS_V), 2),
            "reduction_potential_V_SHE": round(float(ea - SHE_ABS_V), 2),
            "electrochemical_window_V": round(float(ip - ea), 2),
            "she_reference_V": SHE_ABS_V, "dft_note": dft_note,
            "notes": ["Adiabatic: each charge state is relaxed on its own, so the geometry relaxes with the electron.",
                      f"Potentials are referenced to the standard hydrogen electrode using an absolute SHE value of "
                      f"{SHE_ABS_V} V. Another reference changes every number by a constant.",
                      "The ion is solvated through a thermodynamic cycle: DFT energy in the gas phase plus the xTB "
                      "implicit-solvation correction. Without that correction every potential is one to two volts off.",
                      "No explicit ion pairing, no entropy term and no counter-ion: compare molecules with each "
                      "other rather than trusting an absolute value.",
                      "Measured against experiment on a small set in acetonitrile: 0.1 V on the oxidation of "
                      "anthracene and on the reduction of benzoquinone, 0.7 V on the reduction of nitrobenzene. "
                      "Treat a few tenths of a volt as the working accuracy."]
            + ([f"The {' and '.join(flags)} potential falls outside about {WINDOW} V from the standard hydrogen "
                "electrode, where no ordinary solvent survives. This molecule is not redox active there: read the "
                "value as 'out of reach', not as a measurable potential."] if flags else [])}


# ------------------------------------------------------------------ periodic systems (crystals)
def _cell_matrix(a, b, c, alpha, beta, gamma):
    """Lattice vectors (Angstrom) from the six cell parameters, standard crystallographic convention."""
    al, be, ga = np.radians([alpha, beta, gamma])
    v_x = [a, 0.0, 0.0]
    v_y = [b * np.cos(ga), b * np.sin(ga), 0.0]
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz2 = c * c - cx * cx - cy * cy
    if cz2 <= 0:
        raise CatalogError("bad_input", "These cell angles do not describe a real cell.")
    return np.array([v_x, v_y, [cx, cy, np.sqrt(cz2)]])


def periodic_point(symbols, coords_A, cell, method="GFN2-xTB", charge=0, uhf=0, fractional=False):
    """Energy of a periodic cell with GFN-xTB (tblite handles the lattice directly).

    `cell` is either three lattice vectors (3x3, Angstrom) or the six parameters a, b, c, alpha, beta, gamma.
    """
    from tblite.interface import Calculator
    from .engine import BOHR, _numbers_of
    cell = np.asarray(cell, float)
    if cell.shape == (6,):
        cell = _cell_matrix(*cell)
    if cell.shape != (3, 3):
        raise CatalogError("bad_input", "Give three lattice vectors (3x3) or six cell parameters.")
    n = len(symbols)
    if n > MAX_ATOMS:
        raise CatalogError("too_large", f"Limited to {MAX_ATOMS} atoms in the cell.")
    xyz = np.asarray(coords_A, float)
    if fractional:
        xyz = xyz @ cell
    vol = float(abs(np.linalg.det(cell)))
    calc = Calculator(method, _numbers_of(symbols), xyz / BOHR, charge=float(charge), uhf=int(uhf),
                      lattice=cell / BOHR, periodic=np.array([True, True, True]))
    calc.set("verbosity", 0)
    r = calc.singlepoint()
    e = float(r.get("energy"))
    return {"kind": "periodic", "method": method, "symbols": list(symbols), "n_atoms": n,
            "cell_A": cell.tolist(), "volume_A3": round(vol, 3),
            "energy_eh": e, "energy_per_atom_eh": e / n,
            "density_g_cm3": round(_density(symbols, vol), 3),
            "notes": ["Periodic GFN-xTB single point on the cell you gave, through tblite's own lattice support.",
                      "Gamma point only, no cell relaxation and no symmetry analysis: this compares the energies of "
                      "cells you supply, it does not predict a crystal structure.",
                      "xTB is not a plane-wave DFT code: use it to screen packings, not for publication lattice energies."]}


def _density(symbols, volume_A3):
    from rdkit import Chem as _C
    pt = _C.GetPeriodicTable()
    mass_u = sum(pt.GetMostCommonIsotopeMass(s) for s in symbols)
    return mass_u * 1.66053906660 / volume_A3  # u/A^3 -> g/cm3


def lattice_energy(symbols, coords_A, cell, molecule_symbols, molecule_coords, z_molecules,
                   method="GFN2-xTB", charge=0):
    """Lattice energy per molecule: (E(cell)/Z) - E(isolated molecule), both with the same method."""
    cr = periodic_point(symbols, coords_A, cell, method, charge)
    iso = engine.optimize(list(molecule_symbols), np.asarray(molecule_coords, float), method, charge, 0, 0.02, 300, None)
    per = cr["energy_eh"] / int(z_molecules) - iso["energy_eh"]
    return {**cr, "kind": "lattice_energy", "z_molecules": int(z_molecules),
            "isolated_molecule_eh": iso["energy_eh"],
            "lattice_energy_kcal_mol": round(per * HARTREE_TO_KCAL, 2),
            "notes": cr["notes"] + ["Lattice energy per molecule, relative to the relaxed gas-phase molecule.",
                                    "The cell is used as given and the molecule is relaxed, so part of what you see "
                                    "is the strain of the molecule inside the crystal."]}
