"""Deterministic, engine-sourced answer text. No LLM, no invented numbers."""
from __future__ import annotations


def run_answer(res: dict, mol_name: str | None = None) -> dict:
    confs = res["conformers"]
    c = res["counts"]
    best = confs[0]
    name = mol_name or res["molecule"].get("formula") or "this molecule"
    method = res.get("method_label") or res["protocol"]["method"]
    rf = res.get("refine")
    lines = []
    if len(confs) == 1:
        head = f"Only one distinct low-energy form was found for {name}."
    else:
        head = f"Found {len(confs)} distinct forms of {name}. The most stable form found is #1."
    lines.append(head)
    if len(confs) > 1:
        sec = confs[1]
        lines.append(f"The next form (#2) lies {sec['rel_energy_kcal_mol']:.2f} kcal/mol "
                     f"({sec['rel_energy_kj_mol']:.2f} kJ/mol) above it.")
        n1 = sum(1 for x in confs if x["rel_energy_kcal_mol"] <= 1.0)
        lines.append(f"{n1} form{'s' if n1 != 1 else ''} lie within 1 kcal/mol of the best; "
                     f"the highest found is +{confs[-1]['rel_energy_kcal_mol']:.2f} kcal/mol.")
        p = best["population_298K"]
        lines.append(f"Boltzmann weight of #1 at 298.15 K among the forms found: {p * 100:.0f}% (electronic energies only).")
    caveats = [f"{method}, " + ("gas phase" if not res["protocol"].get("solvent") else f"implicit solvent ({res['protocol']['solvent']})")
               + ". Energies are relative within this molecule only; a different search or method can reveal other forms."]
    if rf:
        lines.append(_refine_line_en(rf, confs))
        caveats = [f"DFT single points at fixed xTB geometries ({method}); no DFT geometry optimisation, electronic energies only. "
                   "Relative energies are only meaningful within this molecule."]
    if c["not_converged"]:
        caveats.append(f"{c['not_converged']} optimization(s) did not converge and are excluded from the ranking.")
    if c["stereo_filtered"]:
        caveats.append(f"{c['stereo_filtered']} geometr{'y' if c['stereo_filtered'] == 1 else 'ies'} of a different "
                       "stereoisomer were discarded (stereochemistry was not fully specified).")
    if c["discarded"]:
        caveats.append(f"{c['discarded']} geometr{'y' if c['discarded'] == 1 else 'ies'} discarded "
                       "(rearrangement or engine error); see Method & files.")
    if c["duplicates_removed"]:
        caveats.append(f"{c['duplicates_removed']} duplicate geometr{'y' if c['duplicates_removed'] == 1 else 'ies'} merged.")
    fr = _run_answer_fr(res, name, confs, c, best, method)
    if rf:
        fr["details"].append(_refine_line_fr(rf, confs))
        fr["caveats"] = [f"Points simples DFT sur géométries xTB figées ({method}) ; pas d'optimisation DFT, énergies électroniques seulement. "
                         "Les énergies relatives n'ont de sens qu'au sein de cette molécule."]
    return {"headline": lines[0], "details": lines[1:], "caveats": caveats,
            "text": " ".join(lines), "interpreter": "engine", "fr": fr}


def _refine_line_en(rf, confs):
    same = "The most stable form is the same as with xTB" if rf["same_best_form"] else \
        f"DFT puts xTB form #{confs[0]['xtb_rank'] + 1} first, not xTB's #1"
    rho = rf["spearman_rank_correlation"]
    tail = f" Rank correlation with xTB: {rho:.2f}." if rho is not None else ""
    return (f"{same}. {rf['forms_whose_rank_changed']} of {rf['forms_refined']} forms changed rank; the largest "
            f"difference from xTB relative energies is {rf['max_abs_diff_vs_xtb_kcal_mol']:.2f} kcal/mol.{tail}")


def _refine_line_fr(rf, confs):
    same = "La forme la plus stable est la même qu'avec xTB" if rf["same_best_form"] else \
        f"La DFT place en premier la forme n°{confs[0]['xtb_rank'] + 1} d'xTB, et non la n°1"
    rho = rf["spearman_rank_correlation"]
    tail = f" Corrélation de rang avec xTB : {rho:.2f}." if rho is not None else ""
    return (f"{same}. {rf['forms_whose_rank_changed']} forme(s) sur {rf['forms_refined']} ont changé de rang ; "
            f"l'écart maximal avec les énergies relatives xTB est de {rf['max_abs_diff_vs_xtb_kcal_mol']:.2f} kcal/mol.{tail}")


def _run_answer_fr(res, name, confs, c, best, method):
    pl = lambda n, a, b: a if n == 1 else b
    out = []
    if len(confs) == 1:
        out.append(f"Une seule forme de basse énergie a été trouvée pour {name}.")
    else:
        out.append(f"{len(confs)} formes distinctes trouvées pour {name}. La forme la plus stable trouvée est la n°1.")
        sec = confs[1]
        out.append(f"La forme suivante (n°2) se situe {sec['rel_energy_kcal_mol']:.2f} kcal/mol "
                   f"({sec['rel_energy_kj_mol']:.2f} kJ/mol) au-dessus.")
        n1 = sum(1 for x in confs if x["rel_energy_kcal_mol"] <= 1.0)
        out.append(f"{n1} {pl(n1, 'forme est', 'formes sont')} à moins de 1 kcal/mol de la meilleure ; "
                   f"la plus haute trouvée est à +{confs[-1]['rel_energy_kcal_mol']:.2f} kcal/mol.")
        out.append(f"Poids de Boltzmann de la n°1 à 298,15 K parmi les formes trouvées : "
                   f"{best['population_298K'] * 100:.0f} % (énergies électroniques seulement).")
    cav = [f"{method}, " + ("phase gaz" if not res["protocol"].get("solvent") else f"solvant implicite ({res['protocol']['solvent']})")
           + ". Énergies relatives au sein de cette molécule uniquement ; une autre recherche "
           "ou une autre méthode peut révéler d'autres formes."]
    if c["not_converged"]:
        cav.append(f"{c['not_converged']} optimisation(s) n'ont pas convergé et sont exclues du classement.")
    if c["stereo_filtered"]:
        cav.append(f"{c['stereo_filtered']} géométrie(s) d'un autre stéréoisomère écartée(s) "
                   "(stéréochimie non entièrement spécifiée).")
    if c["discarded"]:
        cav.append(f"{c['discarded']} géométrie(s) écartée(s) (réarrangement ou erreur moteur) ; voir Méthode et fichiers.")
    if c["duplicates_removed"]:
        cav.append(f"{c['duplicates_removed']} géométrie(s) en double fusionnée(s).")
    return {"headline": out[0], "details": out[1:], "caveats": cav}


def anonymised_summary(res: dict) -> dict:
    """What may be sent to an LLM for explanation: engine numbers only (no name, SMILES or coordinates)."""
    confs = res["conformers"]
    return {
        "method": res["protocol"]["method"], "n_forms": len(confs),
        "relative_energies_kcal_mol": [round(c["rel_energy_kcal_mol"], 2) for c in confs[:6]],
        "boltzmann_percent_best": round(confs[0]["population_298K"] * 100),
        "not_converged": res["counts"]["not_converged"],
    }


def batch_answer(rows: list) -> dict:
    n = len(rows)
    done = [r for r in rows if r["status"] == "done"]
    blocked = [r for r in rows if r["status"] == "blocked"]
    active = [r for r in rows if r["status"] in ("pending", "running")]
    parts = [f"{len(done)} of {n} molecule{'s' if n != 1 else ''} finished"]
    if active:
        parts.append(f"{len(active)} still in the queue")
    if blocked:
        parts.append(f"{len(blocked)} blocked (see the reason in the table)")
    fr = [f"{len(done)} molécule(s) sur {n} terminée(s)"]
    if active:
        fr.append(f"{len(active)} encore dans la file")
    if blocked:
        fr.append(f"{len(blocked)} bloquée(s) (raison dans le tableau)")
    return {"headline": ", ".join(parts) + ".",
            "details": ["Forms are ranked inside each molecule only; total energies of different molecules are never compared."],
            "fr": {"headline": ", ".join(fr) + ".",
                   "details": ["Les formes sont classées à l'intérieur de chaque molécule ; les énergies totales de molécules différentes ne sont jamais comparées."]}}
