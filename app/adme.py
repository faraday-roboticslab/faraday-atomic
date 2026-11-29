"""ADME-Tox: absorption, distribution, metabolism, excretion and toxicity alerts.

Unlike the rest of Atomic these are not quantum calculations. They are published empirical models and rule sets,
computed from the molecular graph with RDKit. Each one is named with its source so the number can be checked:

- Crippen logP and molar refractivity (Wildman & Crippen, J. Chem. Inf. Comput. Sci. 1999)
- TPSA (Ertl, Rohde & Selzer, J. Med. Chem. 2000)
- ESOL aqueous solubility (Delaney, J. Chem. Inf. Comput. Sci. 2004)
- Lipinski rule of five (Adv. Drug Deliv. Rev. 1997), Veber oral bioavailability (J. Med. Chem. 2002),
  Ghose, Egan and Muegge filters
- BOILED-Egg absorption and brain penetration (Daina & Zoete, ChemMedChem 2016)
- QED drug-likeness (Bickerton et al., Nature Chemistry 2012)
- PAINS and Brenk structural alerts (RDKit FilterCatalog)
- Synthetic accessibility (Ertl & Schuffenhauer, J. Cheminform. 2009)

These are statistical models fitted to drug-like molecules: they are screens, not measurements, and they say
nothing useful about a molecule far from the chemical space they were fitted on.
"""
from __future__ import annotations

import math

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, QED, rdMolDescriptors


class AdmeError(Exception):
    def __init__(self, code, msg):
        super().__init__(msg)
        self.code, self.msg = code, msg


def _sa_score(mol):
    """Synthetic accessibility, 1 (easy) to 10 (hard). RDKit ships Ertl's implementation as a contrib script."""
    try:
        from rdkit.Chem import RDConfig
        import os
        import sys
        p = os.path.join(RDConfig.RDContribDir, "SA_Score")
        if p not in sys.path:
            sys.path.append(p)
        import sascorer
        return round(float(sascorer.calculateScore(mol)), 2)
    except Exception:
        return None


def _esol(mol, logp, mw):
    """Delaney's ESOL: log S = 0.16 - 0.63 clogP - 0.0062 MW + 0.066 RB - 0.74 AP (log mol/L)."""
    rb = Descriptors.NumRotatableBonds(mol)
    heavy = mol.GetNumHeavyAtoms()
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    ap = arom / heavy if heavy else 0.0
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap


def _boiled_egg(tpsa, logp):
    """Daina & Zoete's two ellipses in the TPSA / WLOGP plane: the white is gut absorption, the yolk is the brain."""
    def inside(cx, cy, a, b, ang_deg):
        ang = math.radians(ang_deg)
        dx, dy = tpsa - cx, logp - cy
        u = dx * math.cos(ang) + dy * math.sin(ang)
        v = -dx * math.sin(ang) + dy * math.cos(ang)
        return (u / a) ** 2 + (v / b) ** 2 <= 1.0
    return {"gi_absorption": inside(71.051, 2.292, 142.081, 8.740, -1.031) and tpsa <= 142,
            "bbb_permeant": inside(38.117, 3.177, 82.061, 8.740, -0.171) and tpsa <= 79}


def _alerts(mol):
    out = []
    for name, cat in (("PAINS", FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS),
                      ("Brenk", FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)):
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(cat)
        for m in FilterCatalog.FilterCatalog(params).GetMatches(mol):
            out.append({"catalog": name, "alert": m.GetDescription()})
    return out


def profile(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise AdmeError("bad_input", "Invalid SMILES.")
    if mol.GetNumHeavyAtoms() > 150:
        raise AdmeError("too_large", "ADME-Tox descriptors are meant for small molecules (150 heavy atoms).")
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = Descriptors.TPSA(mol)
    hbd, hba = rdMolDescriptors.CalcNumHBD(mol), rdMolDescriptors.CalcNumHBA(mol)
    rb = Descriptors.NumRotatableBonds(mol)
    heavy, rings = mol.GetNumHeavyAtoms(), rdMolDescriptors.CalcNumRings(mol)
    mr = Crippen.MolMR(mol)
    logs = _esol(mol, logp, mw)

    def rule(name, checks):
        broken = [c for c, ok in checks if not ok]
        return {"name": name, "pass": not broken, "violations": broken}

    rules = [
        rule("Lipinski (rule of five)", [("MW > 500", mw <= 500), ("logP > 5", logp <= 5),
                                         ("H-bond donors > 5", hbd <= 5), ("H-bond acceptors > 10", hba <= 10)]),
        rule("Veber (oral bioavailability)", [("rotatable bonds > 10", rb <= 10), ("TPSA > 140", tpsa <= 140)]),
        rule("Ghose", [("MW outside 160-480", 160 <= mw <= 480), ("logP outside -0.4-5.6", -0.4 <= logp <= 5.6),
                       ("atoms outside 20-70", 20 <= mol.GetNumAtoms() <= 70),
                       ("molar refractivity outside 40-130", 40 <= mr <= 130)]),
        rule("Egan", [("TPSA > 131.6", tpsa <= 131.6), ("logP > 5.88", logp <= 5.88)]),
        rule("Muegge", [("MW outside 200-600", 200 <= mw <= 600), ("logP outside -2-5", -2 <= logp <= 5),
                        ("TPSA > 150", tpsa <= 150), ("rings > 7", rings <= 7),
                        ("rotatable bonds > 15", rb <= 15), ("H-bond acceptors > 10", hba <= 10),
                        ("H-bond donors > 5", hbd <= 5)]),
    ]
    egg = _boiled_egg(tpsa, logp)
    alerts = _alerts(mol)
    qed = QED.qed(mol)
    passed = sum(1 for r in rules if r["pass"])
    return {
        "kind": "adme", "smiles": Chem.MolToSmiles(mol),
        "physchem": {"molecular_weight": round(mw, 2), "heavy_atoms": heavy, "logP_crippen": round(logp, 2),
                     "tpsa_A2": round(tpsa, 1), "h_bond_donors": hbd, "h_bond_acceptors": hba,
                     "rotatable_bonds": rb, "rings": rings, "molar_refractivity": round(mr, 1),
                     "fraction_sp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 2),
                     "formal_charge": Chem.GetFormalCharge(mol)},
        "solubility": {"log_s_esol": round(logs, 2), "mg_per_L": round(10 ** logs * mw * 1000, 2),
                       "class": ("very soluble" if logs > 0 else "soluble" if logs > -2 else
                                 "moderately soluble" if logs > -4 else "poorly soluble" if logs > -6 else
                                 "insoluble")},
        "absorption": {**egg, "note": "BOILED-Egg: gut absorption and brain penetration from TPSA and lipophilicity."},
        "drug_likeness": {"qed": round(qed, 3), "rules_passed": f"{passed}/{len(rules)}", "rules": rules},
        "synthesis": {"accessibility_1_to_10": _sa_score(mol)},
        "alerts": alerts, "n_alerts": len(alerts),
        "verdict": _verdict(passed, len(rules), egg, alerts, qed),
        "notes": ["Empirical models computed from the molecular graph, not quantum calculations: Crippen logP, "
                  "Ertl TPSA, Delaney ESOL solubility, Daina and Zoete BOILED-Egg, Bickerton QED, RDKit PAINS and "
                  "Brenk alerts, Ertl synthetic accessibility.",
                  "They are screens fitted to drug-like molecules. Typical error on logP is about one log unit and "
                  "on ESOL solubility about one log unit too, so use them to triage, never as measurements.",
                  "No metabolism prediction here: CYP inhibition and clearance need trained models Atomic does not "
                  "ship, and a guess would be worse than nothing."]}


def _verdict(passed, total, egg, alerts, qed):
    if passed == total and egg["gi_absorption"] and not alerts and qed > 0.5:
        return "Drug-like on every filter used here."
    bits = []
    if passed < total:
        bits.append(f"fails {total - passed} of {total} drug-likeness filters")
    if not egg["gi_absorption"]:
        bits.append("predicted to be poorly absorbed in the gut")
    if alerts:
        bits.append(f"{len(alerts)} structural alert(s)")
    if qed <= 0.5:
        bits.append(f"low QED ({qed:.2f})")
    return "Worth a look: " + ", ".join(bits) + "."
