"""Quantitative accuracy checks of the xTB engine against experimental reference values.

Unlike the plausibility tests in test_catalog.py, these pin measured errors: GFN2-xTB geometries of small
closed-shell molecules against experimental equilibrium structures, and a harmonic-frequency check of water.
Tolerances are set just above the errors measured with tblite (see docs/BENCHMARK.md), so a regression shows up.
Experimental values: NIST CCCBDB / Herzberg (r_e, equilibrium geometries; water harmonic omega_e).
"""
import numpy as np
import pytest

pytest.importorskip("tblite")
pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from app import engine as E  # noqa: E402


def _opt(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=11)
    sy = [a.GetSymbol() for a in m.GetAtoms()]
    o = E.optimize(sy, m.GetConformer().GetPositions(), "GFN2-xTB", 0, 0, fmax_eV_A=0.001, max_steps=800)
    return sy, o["coords_A"]


def _d(X, i, j):
    return float(np.linalg.norm(X[i] - X[j]))


def _ang(X, i, j, k):
    a, b = X[i] - X[j], X[k] - X[j]
    return float(np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))))


BONDS = [  # smiles, atom i, atom j, experimental r_e (Angstrom)
    ("O", 0, 1, 0.9572), ("C", 0, 1, 1.087), ("N", 0, 1, 1.012), ("O=C=O", 0, 1, 1.162),
    ("C=C", 0, 1, 1.339), ("C#C", 0, 1, 1.203), ("CC", 0, 1, 1.535), ("C=O", 0, 1, 1.203),
    ("C#N", 0, 1, 1.153), ("c1ccccc1", 0, 1, 1.397),
]
ANGLES = [("O", 1, 0, 2, 104.52), ("N", 1, 0, 2, 106.7)]


def test_bond_lengths_against_experiment():
    err = []
    for smi, i, j, ref in BONDS:
        _, X = _opt(smi)
        err.append(abs(_d(X, i, j) - ref))
    assert np.mean(err) < 0.015, f"MAE {np.mean(err):.4f} A"   # measured 0.011 A
    assert max(err) < 0.03, f"max {max(err):.4f} A"            # measured 0.023 A (C=C in ethylene)


def test_bond_angles_against_experiment():
    err = []
    for smi, i, j, k, ref in ANGLES:
        _, X = _opt(smi)
        err.append(abs(_ang(X, i, j, k) - ref))
    assert max(err) < 3.5, f"max {max(err):.2f} deg"           # measured 2.7 deg (water HOH)


def test_water_harmonic_frequencies_and_rigid_mode_projection():
    sy, X = _opt("O")
    h = E.harmonic_analysis(sy, X, "GFN2-xTB", 0, 0)
    f = h["frequencies_cm1"]
    assert len(f) == 3 and h["n_imaginary"] == 0               # 3N-6 modes, none spurious
    for calc, exp in zip(f, (1648.0, 3832.0, 3943.0)):         # experimental harmonic omega_e
        assert abs(calc - exp) / exp < 0.09, (calc, exp)       # measured -4.9 % to -7.4 %


def test_mode_count_linear_and_nonlinear():
    sy, X = _opt("O=C=O")
    assert len(E.harmonic_analysis(sy, X, "GFN2-xTB", 0, 0)["frequencies_cm1"]) == 4   # 3N-5 for a linear molecule
    sy, X = _opt("CCO")
    h = E.harmonic_analysis(sy, X, "GFN2-xTB", 0, 0)
    assert len(h["frequencies_cm1"]) == 3 * len(sy) - 6 and h["n_imaginary"] == 0
