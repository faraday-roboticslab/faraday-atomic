"""Release 7: ADME-Tox, binding free energy, protein folding, GPU detection.

The ADME numbers are checked against published experimental values for well-known drugs. The free energy tests
check the machinery and the honesty of the reporting; the physics itself was validated separately against
experimental hydration free energies, which takes too long to run in a test suite.
"""
import pytest

from app import adme


def test_known_drugs_get_the_right_numbers():
    """logP, solubility and brain penetration for three drugs whose values are in every textbook."""
    a = adme.profile("CC(=O)Oc1ccccc1C(=O)O")          # aspirin: logP 1.19, log S -1.72
    assert abs(a["physchem"]["logP_crippen"] - 1.19) < 1.0
    assert abs(a["solubility"]["log_s_esol"] + 1.72) < 1.0
    assert a["absorption"]["gi_absorption"] is True

    c = adme.profile("Cn1cnc2c1c(=O)n(C)c(=O)n2C")      # caffeine: log S -0.88, crosses into the brain
    assert abs(c["solubility"]["log_s_esol"] + 0.88) < 0.7
    assert c["absorption"]["bbb_permeant"] is True

    s = adme.profile("CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O")
    assert s["physchem"]["molecular_weight"] > 550      # atorvastatin is a big, greasy, insoluble molecule
    assert s["solubility"]["log_s_esol"] < -5
    assert s["absorption"]["bbb_permeant"] is False     # statins do not cross, which is the point of them
    assert s["drug_likeness"]["rules_passed"].startswith("0/")


def test_lipinski_counts_the_right_violations():
    d = adme.profile("CCCCCCCCCCCCCCCCCCCCCCCC")       # a long alkane: far too greasy
    lip = next(r for r in d["drug_likeness"]["rules"] if r["name"].startswith("Lipinski"))
    assert not lip["pass"] and any("logP" in v for v in lip["violations"])
    aspirin = next(r for r in adme.profile("CC(=O)Oc1ccccc1C(=O)O")["drug_likeness"]["rules"]
                   if r["name"].startswith("Lipinski"))
    assert aspirin["pass"] and aspirin["violations"] == []


def test_structural_alerts_are_found():
    """A catechol is a classic PAINS motif; a plain benzene is not."""
    assert adme.profile("Oc1ccccc1O")["n_alerts"] >= 1
    assert adme.profile("c1ccccc1")["n_alerts"] == 0


def test_bad_input_is_refused():
    with pytest.raises(adme.AdmeError) as ex:
        adme.profile("not a molecule")
    assert ex.value.code == "bad_input"


def test_free_energy_environment_reports_itself_honestly():
    from app import freeenergy as F
    av = F.available()
    assert set(av) >= {"ok", "presets"}
    if av["ok"]:
        assert av["openmm"] and av["openmmtools"] and av["pymbar"]
        assert "CPU" in av["platforms"]
        assert isinstance(av["gpu"], bool)
    else:
        assert av.get("python") is None or av.get("error")


def test_free_energy_refuses_rather_than_guessing_when_not_installed(monkeypatch):
    from app import freeenergy as F
    monkeypatch.setattr(F, "FEP_PYTHON", F.ROOT / "nope" / "python")
    assert F.available()["ok"] is False
    with pytest.raises(F.FreeEnergyError) as ex:
        F.hydration("CCO", "/tmp")
    assert ex.value.code == "engine_unavailable"


def test_the_presets_are_ordered_by_how_much_they_sample():
    from app import freeenergy as F
    q, s, t = (F.PRESETS[k] for k in ("quick", "standard", "thorough"))
    for a, b in ((q, s), (s, t)):
        assert a["n_lambda_elec"] <= b["n_lambda_elec"] and a["n_lambda_vdw"] <= b["n_lambda_vdw"]
        assert a["production_steps"] < b["production_steps"]
    assert F.estimate_seconds(1300, 14, 12500) > 0


def test_folding_says_what_is_missing():
    from app import freeenergy as F
    av = F.fold_available()
    assert set(av) >= {"ok", "weights_present", "max_residues", "model"}
    if not av["ok"]:
        assert av["reason"]
        with pytest.raises(F.FreeEnergyError) as ex:
            F.fold("MLSDEDFKAVFGMTRSAFANLPLWKQQNLKKEKGLF", "/tmp")
        assert ex.value.code == "engine_unavailable"


def test_gpu_detection_never_claims_a_gpu_it_cannot_see():
    from app import dft
    g = dft.gpu_info()
    assert set(g) >= {"available", "device", "gpu4pyscf", "reason"}
    if not g["available"]:
        assert g["reason"] and (g["device"] is None or g["gpu4pyscf"] is None)
        with pytest.raises(RuntimeError) as ex:
            dft.pyscf_energy_gpu(["O", "H", "H"], [[0, 0, 0.1], [0, 0.8, -0.5], [0, -0.8, -0.5]],
                                 0, 0, "PBE0", "def2-SVP", None)
        assert "No GPU DFT here" in str(ex.value)   # it refuses instead of quietly using the CPU


def test_every_workflow_is_registered_and_has_a_time_limit():
    from app import advanced
    expected = {"dft_opt", "ml", "pka", "dock", "screen", "tautomers", "bde", "redox",
                "adme", "mmgbsa", "hydration", "abfe", "rbfe", "fold"}
    assert expected <= set(advanced.KINDS)
    assert expected <= set(advanced.WALL)
    av = advanced.availability()
    assert expected <= set(av) and all("ok" in av[k] for k in expected)
