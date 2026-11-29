"""Release 6 catalogue: tautomers, bond dissociation energies, redox potentials, crystals, screening.

Every expected value below is an experimental or textbook number, so a regression in the physics fails the test.
"""
import pytest

from app import catalog as C
from app.config import ALLOWED_ELEMENTS, TRANSITION_METALS


def test_transition_metals_are_allowed():
    assert {"Fe", "Cu", "Zn", "Pd", "Ru", "Pt"} <= ALLOWED_ELEMENTS
    assert TRANSITION_METALS <= ALLOWED_ELEMENTS and len(TRANSITION_METALS) >= 29


def test_real_metal_complexes_converge():
    """Ferrocene and Ni(CO)4: two textbook complexes GFN2-xTB must handle, with a sensible HOMO-LUMO gap."""
    import numpy as np
    from app import engine
    dirs = np.array([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], float)
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    sym, xyz = ["Ni"], [[0, 0, 0]]
    for v in dirs:                                       # tetrahedral Ni(CO)4
        sym += ["C", "O"]
        xyz += [(v * 1.84).tolist(), (v * 3.0).tolist()]
    r = engine.single_point(engine._numbers_of(sym), xyz, "GFN2-xTB", 0, 0)
    assert r["energy_eh"] < 0 and 0.5 < (r["lumo_ev"] - r["homo_ev"]) < 10

    sym, xyz = ["Fe"], [[0, 0, 0]]                       # ferrocene, two eclipsed Cp rings
    for z in (1.66, -1.66):
        off = 0.0 if z > 0 else np.pi / 5
        for rad, el in ((1.21, "C"), (2.25, "H")):
            for k in range(5):
                a = 2 * np.pi * k / 5 + off
                sym += [el]
                xyz += [[rad * np.cos(a), rad * np.sin(a), z]]
    r = engine.single_point(engine._numbers_of(sym), xyz, "GFN2-xTB", 0, 0)
    assert r["energy_eh"] < 0 and 0.5 < (r["lumo_ev"] - r["homo_ev"]) < 10


def test_a_metal_that_does_not_converge_is_reported():
    """A bare metal atom with two distant oxygens has no sensible closed shell: xTB must raise, not invent."""
    from app import engine
    with pytest.raises(Exception) as ex:
        engine.single_point(engine._numbers_of(["Fe", "O", "O"]),
                            [[0, 0, 0], [3.5, 0, 0], [-3.5, 0, 0]], "GFN2-xTB", 0, 0)
    assert "converge" in str(ex.value).lower()


def test_acetylacetone_prefers_its_enol():
    """The enol of acetylacetone is the stable form in the gas phase, by a few kcal/mol. A classic."""
    d = C.tautomers("CC(=O)CC(=O)C")
    assert d["n_enumerated"] >= 4 and len(d["forms"]) >= 2
    best = d["forms"][0]
    assert "O" in best["smiles"] and best["rel_kcal_mol"] == 0
    assert "=C" in best["smiles"].replace("C=O", "")      # an enol C=C, not only the ketone C=O
    diketone = next(f for f in d["forms"] if f["smiles"] == "CC(=O)CC(C)=O")
    assert 0.5 < diketone["rel_kcal_mol"] < 8             # experiment puts the gap near 2-3 kcal/mol
    assert abs(sum(f["population_298K"] for f in d["forms"]) - 1) < 0.02


def test_a_molecule_without_tautomers_says_so():
    d = C.tautomers("CCO")
    assert d["forms"] == [] and "no alternative tautomer" in " ".join(d["notes"]).lower()


def test_ethanol_bond_strengths_match_experiment():
    """Experimental BDEs of ethanol (kcal/mol): C-C 88, C-O 92, C-H alpha 96, C-H methyl 101, O-H 105."""
    d = C.bde("CCO")
    if not d["dft"]:
        pytest.skip("PySCF not installed: xTB alone is a screen, not a measurement")
    by = {b["label"]: b["bde_kcal_mol"] for b in d["bonds"] if b["bde_kcal_mol"] is not None}
    assert d["weakest_bond"] == "C1-C2"                   # the C-C bond is the weakest, as in experiment
    assert 85 < by["C1-C2"] < 100
    assert 95 < by["O3-H9"] < 115
    assert by["C1-C2"] < by["C1-H4"]                      # C-C easier to break than a methyl C-H
    assert all(60 < v < 140 for v in by.values())


def test_ring_bonds_are_refused_not_guessed():
    from rdkit import Chem
    mol = Chem.AddHs(Chem.MolFromSmiles("C1CCCCC1"))
    assert all(not b["in_ring"] for b in C.breakable_bonds(mol))
    ring = next(b for b in mol.GetBonds() if b.IsInRing())
    with pytest.raises(C.CatalogError) as ex:
        C._fragments(mol, ring.GetIdx())
    assert ex.value.code == "not_breakable"


def test_anthracene_oxidation_potential():
    """Anthracene oxidises near +1.2 V vs SHE in acetonitrile."""
    d = C.redox("c1ccc2cc3ccccc3cc2c1")
    assert abs(d["oxidation_potential_V_SHE"] - 1.2) < 0.6, d["oxidation_potential_V_SHE"]
    assert d["adiabatic_ip_eV"] > d["adiabatic_ea_eV"]
    assert d["electrochemical_window_V"] > 0
    assert "oxidation" not in d["outside_window"]


def test_an_unreachable_potential_is_flagged():
    """Ethanol is not redox active: the value must be marked as out of reach, not served as a potential."""
    d = C.redox("CCO")
    assert d["outside_window"], d["oxidation_potential_V_SHE"]
    assert any("out of reach" in n for n in d["notes"])


def test_crystal_cells_give_the_right_density():
    """Checks the cell maths against two textbook crystals: NaCl 2.16 and diamond 3.51 g/cm3."""
    a = 5.64
    frac = [[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5], [.5, 0, 0], [0, .5, 0], [0, 0, .5], [.5, .5, .5]]
    d = C.periodic_point(["Na"] * 4 + ["Cl"] * 4, frac, [a, a, a, 90, 90, 90], fractional=True)
    assert abs(d["density_g_cm3"] - 2.16) < 0.05
    assert d["energy_eh"] < 0 and d["volume_A3"] == pytest.approx(a ** 3, rel=1e-6)
    a = 3.567
    fr = [[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0], [.25, .25, .25], [.25, .75, .75], [.75, .25, .75], [.75, .75, .25]]
    d2 = C.periodic_point(["C"] * 8, fr, [a, a, a, 90, 90, 90], fractional=True)
    assert abs(d2["density_g_cm3"] - 3.51) < 0.05


def test_a_broken_cell_is_refused():
    with pytest.raises(C.CatalogError):
        C.periodic_point(["C"], [[0, 0, 0]], [3, 3, 3, 170, 170, 170])
    with pytest.raises(C.CatalogError):
        C.periodic_point(["C"], [[0, 0, 0]], [[1, 0, 0], [0, 1, 0]])


def test_screening_ranks_a_small_library():
    from app import advanced
    import tempfile
    if not advanced.availability()["screen"]["ok"]:
        pytest.skip("Vina not installed")
    d = advanced.screen({"ligands": ["CCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O"], "receptor": "1iep",
                         "exhaustiveness": 4, "workdir": tempfile.mkdtemp(), "smiles": "CCO"})
    assert d["n_docked"] == 3
    scores = [h["score_kcal_mol"] for h in d["hits"]]
    assert scores == sorted(scores)                      # ranked best first
    assert d["best_score"] < -4                          # the biggest ligand binds the pocket better than ethanol
    assert d["hits"][-1]["smiles"] == "CCO"


def test_screening_refuses_a_single_ligand():
    from app import advanced
    with pytest.raises(advanced.JobError):
        advanced.screen({"ligands": ["CCO"], "receptor": "1iep", "workdir": "/tmp"})


def test_psi4_runs_when_installed():
    from app import dft
    import tempfile
    from pathlib import Path
    if not dft.psi4_path():
        pytest.skip("Psi4 not installed")
    sym, xyz = ["O", "H", "H"], [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]]
    r = dft.psi4_run(sym, xyz, 0, 0, "PBE0", "def2-SVP", "d3bj", Path(tempfile.mkdtemp()), "t", 600, "sp")
    assert -76.6 < r["energy_eh"] < -76.0                # PBE0/def2-SVP water is about -76.28 Eh
    o = dft.psi4_run(sym, xyz, 0, 0, "PBE0", "def2-SVP", "d3bj", Path(tempfile.mkdtemp()), "o", 900, "opt")
    assert o["converged"] and len(o["coords_A"]) == 3
    assert o["energy_eh"] <= r["energy_eh"] + 1e-6       # relaxing cannot raise the energy
