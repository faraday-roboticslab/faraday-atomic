"""Aqueous pKa by calibrated xTB deprotonation energies.

Physics part: GFN2-xTB with ALPB(water) implicit solvent. For each site the lowest energy of the acid form HA and of the
conjugate base A- (or B and BH+ for bases) is found by relaxing several RDKit conformers of each species with xTB.
dE = E(A-) - E(HA)  (acids)   or   dE = E(B) - E(BH+)  (bases), in kcal/mol.

Statistical part: pKa = slope * dE + intercept, one line for acids and one for bases, fitted by
tools/calibrate_pka.py on a fixed list of reference molecules with standard aqueous pKa values. The fit, the list and
the leave-one-out error are stored in app/pka_calibration.json and returned with every prediction.
This is an empirical model: its error bar is the leave-one-out error of the fit, not a physical uncertainty.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import engine
from .config import HARTREE_TO_KCAL

CAL_FILE = Path(__file__).with_name("pka_calibration.json")
METHOD, SOLVENT = "GFN2-xTB", "water"
MAX_HEAVY = 45


def calibration():
    try:
        return json.loads(CAL_FILE.read_text())
    except Exception:
        return None


def _amide_like(atom):
    for nb in atom.GetNeighbors():
        if nb.GetSymbol() in ("C", "S", "P"):
            for b in nb.GetBonds():
                o = b.GetOtherAtom(nb)
                if o.GetIdx() != atom.GetIdx() and o.GetSymbol() in ("O", "S") and b.GetBondTypeAsDouble() == 2:
                    return True
    return False


def sites(mol):
    """Candidate sites on a molecule with explicit hydrogens. Returns [{'kind','atom','label'}], one per symmetry class."""
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    seen, out = set(), []
    for a in mol.GetAtoms():
        el, i = a.GetSymbol(), a.GetIdx()
        if a.GetFormalCharge() != 0 or el not in ("O", "S", "N"):
            continue
        nh = sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "H")
        if nh and el in ("O", "S"):
            kind = "acid"
        elif el == "N" and not _amide_like(a) and not any(n.GetFormalCharge() for n in a.GetNeighbors()):
            if a.GetIsAromatic() and nh:
                continue  # pyrrole-type N-H: neither a usable acid nor base here
            single = all(b.GetBondTypeAsDouble() == 1 for b in a.GetBonds())
            if (a.GetIsAromatic() and a.GetDegree() == 2) or (not a.GetIsAromatic() and single):
                kind = "base"
            else:
                continue
        else:
            continue
        key = (kind, ranks[i])
        if key in seen:
            continue
        seen.add(key)
        out.append({"kind": kind, "family": family(a, kind), "atom": i, "label": f"{el}{i + 1}"})
    return out


def family(a, kind):
    """Chemical family of a site: the calibration has one shared slope and one intercept per family."""
    heavy = [n for n in a.GetNeighbors() if n.GetSymbol() != "H"]
    if kind == "acid":
        if a.GetSymbol() == "S":
            return "thiol"
        c = heavy[0] if heavy else None
        if c is not None and _amide_like(a):
            return "carboxylic"
        if c is not None and c.GetIsAromatic():
            return "phenol"
        return "alcohol"
    if a.GetIsAromatic():
        return "aromatic_N"
    if any(n.GetIsAromatic() for n in heavy):
        return "aniline"
    return "amine"


def _species(mol, atom, kind):
    rw = Chem.RWMol(mol)
    a = rw.GetAtomWithIdx(atom)
    if kind == "acid":
        h = next(n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "H")
        rw.RemoveAtom(h)
        rw.GetAtomWithIdx(atom if h > atom else atom - 1).SetFormalCharge(-1)
    else:
        a.SetFormalCharge(1)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        hi = rw.AddAtom(Chem.Atom(1))
        rw.AddBond(atom, hi, Chem.BondType.SINGLE)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


def lowest_energy(mol, n_conf=6, seed=7):
    """Lowest GFN2-xTB/ALPB(water) energy (Eh) over n_conf relaxed RDKit conformers."""
    m = Chem.AddHs(mol, addCoords=True) if any(a.GetNumImplicitHs() for a in mol.GetAtoms()) else Chem.Mol(mol)
    ids = list(AllChem.EmbedMultipleConfs(m, numConfs=n_conf, randomSeed=seed))
    if not ids:
        raise RuntimeError("could not embed")
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    q = Chem.GetFormalCharge(m)
    best = None
    for cid in ids:
        r = engine.optimize(sym, m.GetConformer(cid).GetPositions(), METHOD, q, 0, 0.02, 300, SOLVENT)
        if best is None or r["energy_eh"] < best[0]:
            best = (r["energy_eh"], r["coords_A"])
    return best[0], sym, best[1]


def delta_e(mol, atom, kind, n_conf=6):
    e_neutral, _, _ = lowest_energy(mol, n_conf)
    e_ion, _, _ = lowest_energy(_species(mol, atom, kind), n_conf)
    d = (e_ion - e_neutral) if kind == "acid" else (e_neutral - e_ion)
    return d * HARTREE_TO_KCAL


def predict(smiles: str, n_conf=6):
    cal = calibration()
    if not cal:
        raise RuntimeError("pKa model is not calibrated (run tools/calibrate_pka.py).")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("invalid SMILES")
    if mol.GetNumHeavyAtoms() > MAX_HEAVY:
        raise ValueError(f"pKa is limited to {MAX_HEAVY} heavy atoms.")
    if Chem.GetFormalCharge(mol) != 0:
        raise ValueError("pKa prediction starts from a neutral molecule.")
    mh = Chem.AddHs(mol)
    found = sites(mh)
    out = []
    e_neutral = None
    for s in found:
        fit = cal[s["kind"]]
        if e_neutral is None:
            e_neutral = lowest_energy(mh, n_conf)[0]
        e_ion = lowest_energy(_species(mh, s["atom"], s["kind"]), n_conf)[0]
        d = ((e_ion - e_neutral) if s["kind"] == "acid" else (e_neutral - e_ion)) * HARTREE_TO_KCAL
        if s["family"] not in fit["intercepts"]:
            continue
        pk = fit["slope"] * d + fit["intercepts"][s["family"]]
        out.append({**s, "element": mh.GetAtomWithIdx(s["atom"]).GetSymbol(), "dE_kcal_mol": round(d, 2),
                    "pKa": round(pk, 1), "loo_mae": fit["loo_mae"], "family_refs": fit.get("family_n", {}).get(s["family"], 0), "in_range": fit["pka_min"] - 2 <= pk <= fit["pka_max"] + 2})
    out.sort(key=lambda x: x["pKa"])
    curve = speciation(out)
    return {"kind": "pka", "smiles": Chem.MolToSmiles(mol), "sites": out, **curve, "method": f"{METHOD}/ALPB(water), linear calibration",
            "calibration": {k: {kk: cal[k][kk] for kk in ("slope", "intercepts", "loo_mae", "n", "r2")} for k in ("acid", "base")},
            "notes": ["Empirical model: dE from GFN2-xTB with implicit water, mapped to pKa by a shared slope and one intercept per family (carboxylic acid, phenol, alcohol, thiol, amine, aniline, aromatic N), fitted on reference molecules.",
                      "The error shown is the leave-one-out mean absolute error of that line on the reference set.",
                      "Values outside the range of the reference set, carbon acids, tautomers and zwitterions are not covered."]
            + (["The curve assumes the sites protonate independently; strongly coupled sites (close together, or on the same group) are not modelled."] if len(out) > 1 else [])
            + ([] if out else ["No O-H, S-H or basic nitrogen site was found."])}


def speciation(sites, lo=0.0, hi=14.0, step=0.25):
    """Fraction of each charge state against pH, from the site pKa values (independent-site model).

    Each acid site is neutral below its pKa and negative above it; each base site is positive below its pKaH and
    neutral above. Species are grouped by total charge, which is what a chemist reads off the curve.
    """
    if not sites:
        return {"speciation": None}
    import itertools
    n = len(sites)
    phs = [round(lo + i * step, 2) for i in range(int((hi - lo) / step) + 1)]
    labels, series = {}, {}
    for ph in phs:
        # probability that each site is in its protonated form
        p_prot = [1.0 / (1.0 + 10 ** (ph - s["pKa"])) for s in sites]
        for mask in itertools.product((0, 1), repeat=n):   # 1 = protonated
            w = 1.0
            for k, m in enumerate(mask):
                w *= p_prot[k] if m else (1 - p_prot[k])
            if w < 1e-12:
                continue
            q = sum((0 if m else -1) if sites[k]["kind"] == "acid" else (1 if m else 0) for k, m in enumerate(mask))
            series.setdefault(q, {}).setdefault(ph, 0.0)
            series[q][ph] += w
    charges_ = sorted(series)
    for q in charges_:
        labels[q] = ("neutral" if q == 0 else (f"{q:+d}"))
    out = [{"charge": q, "label": labels[q], "fraction": [round(series[q].get(ph, 0.0), 5) for ph in phs]}
           for q in charges_]
    i74 = min(range(len(phs)), key=lambda i: abs(phs[i] - 7.4))
    dom = max(out, key=lambda s: s["fraction"][i74])
    return {"speciation": {"ph": phs, "species": out, "dominant_at_ph74": dom["charge"],
                           "fraction_at_ph74": dom["fraction"][i74]}}
