"""Fits the pKa lines stored in app/pka_calibration.json. Run: python tools/calibrate_pka.py

Reference values: standard aqueous pKa at 25 C as tabulated in common compilations (CRC Handbook, IUPAC/Perrin data).
For bases the value is the pKa of the conjugate acid (pKaH). The site used is the first site found by app.pka.sites().
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from rdkit import Chem  # noqa: E402

from app import pka  # noqa: E402

ACIDS = [("formic acid", "O=CO", 3.75), ("acetic acid", "CC(=O)O", 4.76), ("propanoic acid", "CCC(=O)O", 4.87),
         ("benzoic acid", "OC(=O)c1ccccc1", 4.20), ("chloroacetic acid", "OC(=O)CCl", 2.87),
         ("dichloroacetic acid", "OC(=O)C(Cl)Cl", 1.35), ("trifluoroacetic acid", "OC(=O)C(F)(F)F", 0.52),
         ("phenol", "Oc1ccccc1", 9.99), ("4-nitrophenol", "Oc1ccc(cc1)[N+](=O)[O-]", 7.15),
         ("4-methylphenol", "Cc1ccc(O)cc1", 10.26), ("4-chlorophenol", "Oc1ccc(Cl)cc1", 9.41),
         ("methanol", "CO", 15.5), ("ethanol", "CCO", 15.9), ("2,2,2-trifluoroethanol", "OCC(F)(F)F", 12.4),
         ("thiophenol", "Sc1ccccc1", 6.62), ("ethanethiol", "CCS", 10.6),
         ("methanethiol", "CS", 10.33), ("2-chloroethanol", "OCCCl", 14.31)]
BASES = [("ammonia", "N", 9.25), ("methylamine", "CN", 10.64), ("ethylamine", "CCN", 10.67),
         ("dimethylamine", "CNC", 10.73), ("trimethylamine", "CN(C)C", 9.80), ("triethylamine", "CCN(CC)CC", 10.75),
         ("piperidine", "C1CCNCC1", 11.12), ("morpholine", "C1COCCN1", 8.36), ("benzylamine", "NCc1ccccc1", 9.34),
         ("aniline", "Nc1ccccc1", 4.60), ("pyridine", "c1ccncc1", 5.23), ("4-methylpyridine", "Cc1ccncc1", 6.02),
         ("imidazole", "c1c[nH]cn1", 6.95),
         ("4-methylaniline", "Cc1ccc(N)cc1", 5.08), ("4-chloroaniline", "Nc1ccc(Cl)cc1", 3.98),
         ("N-methylaniline", "CNc1ccccc1", 4.85), ("3-nitroaniline", "Nc1cccc(c1)[N+](=O)[O-]", 2.47)]


def _lsq(x, fam, y, fams):
    A = np.zeros((len(x), 1 + len(fams))); A[:, 0] = x
    for i, f in enumerate(fam):
        A[i, 1 + fams.index(f)] = 1.0
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, A


def fit(rows):
    """Shared slope, one intercept per family. Leave-one-out keeps a family only if it still has a point."""
    x = np.array([r["dE"] for r in rows]); y = np.array([r["exp"] for r in rows]); fam = [r["family"] for r in rows]
    fams = sorted(set(fam))
    c, A = _lsq(x, fam, y, fams)
    pred = A @ c
    r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    loo = []
    for i in range(len(x)):
        m = np.ones(len(x), bool); m[i] = False
        sub = [f for j, f in enumerate(fam) if m[j]]
        if fam[i] not in sub:
            loo.append(np.nan); continue
        fs = sorted(set(sub))
        ci, _ = _lsq(x[m], sub, y[m], fs)
        loo.append(abs(ci[0] * x[i] + ci[1 + fs.index(fam[i])] - y[i]))
    for r, p, e in zip(rows, pred, loo):
        r["fit"] = round(float(p), 2); r["loo_err"] = None if np.isnan(e) else round(float(e), 2)
    loo = np.array(loo)
    return {"slope": float(c[0]), "intercepts": {f: float(c[1 + k]) for k, f in enumerate(fams)},
            "family_n": {f: fam.count(f) for f in fams}, "r2": round(float(r2), 3), "loo_mae": round(float(np.nanmean(loo)), 2),
            "loo_max": round(float(np.nanmax(loo)), 2), "n": len(rows), "pka_min": float(y.min()), "pka_max": float(y.max()),
            "reference": rows}


CACHE = Path(__file__).resolve().parent.parent / "data" / "pka_dE_cache.json"


def main():
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    out = {"method": f"{pka.METHOD}/ALPB({pka.SOLVENT})", "source": "standard aqueous pKa, 25 C (CRC / IUPAC compilations)"}
    for kind, data in (("acid", ACIDS), ("base", BASES)):
        rows = []
        for name, smi, exp in data:
            m = Chem.AddHs(Chem.MolFromSmiles(smi))
            s = next(s for s in pka.sites(m) if s["kind"] == kind)
            key = f"{kind}:{smi}"
            if key not in cache:
                cache[key] = pka.delta_e(m, s["atom"], kind)
                CACHE.parent.mkdir(exist_ok=True); CACHE.write_text(json.dumps(cache))
            d = cache[key]
            rows.append({"name": name, "smiles": smi, "family": s["family"], "exp": exp, "dE": round(d, 3)})
            print(kind, name, round(d, 2), exp, flush=True)
        out[kind] = fit(rows)
        print(kind, {k: out[kind][k] for k in ("slope", "intercepts", "r2", "loo_mae", "loo_max")}, flush=True)
    pka.CAL_FILE.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
