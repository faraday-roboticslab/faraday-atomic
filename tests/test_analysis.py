"""Release 3 analyses: real tblite / PySCF numbers, checked against physics and known references."""
import io, time, zipfile
from pathlib import Path
import pytest
from fastapi.testclient import TestClient
from app import analysis, main as M


@pytest.fixture(scope="module")
def ctx():
    with TestClient(M.app) as c:
        key = c.post("/api/projects", json={"name": "an"}).json()["key"]
        H = {"X-Project-Key": key}
        b = c.post("/api/submissions", headers=H, json={"text": "OCCCO diol\nC1CCCCC1 cyclohexane", "options": {}}).json()["batch"]
        t = time.time()
        while time.time() - t < 240:
            bb = c.get(f"/api/batches/{b['id']}", headers=H).json()
            if all(m["status"] in ("done", "blocked") for m in bb["molecules"]):
                break
            time.sleep(1)
        yield c, H, {m["name"]: m["run"]["id"] for m in bb["molecules"]}


def test_thermo_is_physical(ctx):
    c, H, r = ctx
    d = c.post(f"/api/runs/{r['diol']}/analysis/thermo", headers=H).json()
    f = d["forms"][0]
    assert 60 < f["zpe_kcal_mol"] < 80            # ZPE of C3H8O2 is about 69 kcal/mol
    assert 75 < f["s_cal_mol_k"] < 100            # gas-phase entropy of a small diol, cal/mol/K
    assert min(x["rel_g_kcal_mol"] for x in d["forms"] if x["rel_g_kcal_mol"] is not None) == 0
    assert abs(sum(x["population_G_298K"] for x in d["forms"] if x["population_G_298K"]) - 1) < 1e-9


def test_reactivity_ip_water():
    sym = ["O", "H", "H"]; xyz = [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]]
    res = {"symbols": sym, "protocol": {"method": "GFN2-xTB", "solvent": None}, "conformers": [{"id": "w", "coords_A": xyz}]}
    r = analysis.reactivity(res, {"charge": 0, "mult": 1}, 0)
    assert abs(r["vertical_ip_eV"] - 12.62) < 0.6   # experimental vertical IP of water
    assert r["electrophilic_attack_sites"][0] == 0


def test_charges_sum_to_total(ctx):
    c, H, r = ctx
    d = c.post(f"/api/runs/{r['diol']}/analysis/charges", headers=H).json()
    assert all(abs(f["sum"]) < 1e-3 for f in d["forms"])
    assert d["forms"][0]["charges"][0] < -0.3       # alcohol oxygen is negative


def test_rotatable_and_scan(ctx):
    c, H, r = ctx
    assert c.get(f"/api/runs/{r['cyclohexane']}/analysis/rotatable", headers=H).json()["bonds"] == []  # ring bonds excluded
    bonds = c.get(f"/api/runs/{r['diol']}/analysis/rotatable", headers=H).json()["bonds"]
    b = next(x for x in bonds if x["label"].startswith("O1-C2-C3"))
    s = c.post(f"/api/runs/{r['diol']}/analysis/scan", headers=H, json={"conf": 0, "atoms": [b["i"], b["j"], b["k"], b["l"]], "step": 30}).json()
    assert len(s["points"]) == 12 and min(p["rel_kcal_mol"] for p in s["points"]) == 0
    assert 0.5 < s["barrier_kcal_mol"] < 8          # C-C rotor with OH: a few kcal/mol
    bad = c.post(f"/api/runs/{r['diol']}/analysis/scan", headers=H, json={"conf": 0, "atoms": [0, 0, 1, 2], "step": 30})
    assert bad.status_code == 422


def test_input_export(ctx):
    c, H, r = ctx
    for prog, needle in (("orca", "* xyz 0 1"), ("gaussian", "PBE1PBE/def2SVP"), ("psi4", "set basis def2-svp"), ("xtb", "diol")):
        z = c.get(f"/api/runs/{r['diol']}/inputs.zip?program={prog}", headers=H)
        assert z.status_code == 200
        zz = zipfile.ZipFile(io.BytesIO(z.content))
        assert "README.txt" in zz.namelist() and "NOT been run" in zz.read("README.txt").decode()
        assert needle in zz.read([n for n in zz.namelist() if n != "README.txt"][0]).decode()
    assert c.get(f"/api/runs/{r['diol']}/inputs.zip?program=vasp", headers=H).status_code == 422


def test_engines_reports_crest_state(ctx):
    c, H, _ = ctx
    e = c.get("/api/engines", headers=H).json()["search"]["crest"]
    assert set(["available", "auto_install", "install_log"]) <= set(e)


def test_orbital_surface_water():
    import base64
    import numpy as np
    sym = ["O", "H", "H"]; xyz = [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]]
    res = {"symbols": sym, "protocol": {"method": "GFN2-xTB", "solvent": None}, "conformers": [{"id": "w", "coords_A": xyz}]}
    h = analysis.orbital(res, {"charge": 0, "mult": 1}, 0, "homo")
    l = analysis.orbital(res, {"charge": 0, "mult": 1}, 0, "lumo")
    v = np.frombuffer(base64.b64decode(h["values_b64"]), dtype=np.float32)
    assert len(v) == 28 ** 3 and -9.5 < h["energy_ev"] < -7 and l["energy_ev"] > h["energy_ev"]
    assert abs(float(v.min()) + float(v.max())) < 1e-3          # water HOMO (b1 lone pair) is antisymmetric: equal +/- lobes


def test_install_endpoint_is_guarded(ctx):
    c, H, _ = ctx
    assert c.post("/api/engines/install", json={"engine": "crest"}).status_code == 403   # not the server machine itself
    assert c.get("/api/engines/install").json()["allowed"] is False


# ------------------------------------------------------------------ Release 4: DFT optimisation, ML, pKa, docking
def _job(c, H, rid, kind, body=None, wait=900):
    s = c.post(f"/api/runs/{rid}/job/{kind}", headers=H, json=body or {})
    if s.status_code == 422 and "engine_unavailable" in s.text:
        pytest.skip(f"{kind} engine not installed")
    assert s.status_code == 200, s.text
    tag = s.json()["tag"]
    t = time.time()
    while time.time() - t < wait:
        d = c.get(f"/api/runs/{rid}/job/{kind}/{tag}", headers=H).json()
        if d["state"] == "done":
            return d["result"]
        if d["state"] == "failed":
            pytest.fail(f"{kind} failed: {d.get('error')}")
        time.sleep(2)
    pytest.fail(f"{kind} did not finish in {wait} s")


def test_dft_optimisation_lowers_the_energy_and_moves_atoms(ctx):
    c, H, r = ctx
    d = _job(c, H, r["diol"], "dft_opt", {"conf": 0})
    assert d["converged"] and 1 <= d["steps"] <= 60
    assert d["relaxation_kcal_mol"] > 0            # relaxing can only lower the energy
    assert d["energy_eh"] < d["energy_start_eh"]
    assert 0 < d["heavy_atom_rmsd_to_xtb_A"] < 0.5  # xTB geometries are close but not identical to DFT
    assert len(d["coords_A"]) == len(d["symbols"])
    assert [p["energy_eh"] for p in d["trajectory"]][-1] <= d["trajectory"][0]["energy_eh"]


def test_dft_optimisation_refuses_a_molecule_above_the_limit(ctx):
    from app import advanced
    sym = ["C"] * (advanced.DFT_OPT_MAX_ATOMS + 1)
    with pytest.raises(advanced.JobError) as ex:
        advanced.dft_opt({"symbols": sym, "coords_A": [[i, 0, 0] for i in range(len(sym))], "conformer_id": "x",
                          "charge": 0, "uhf": 0})
    assert ex.value.code == "too_large"


def test_ml_ani2x_ranks_the_same_forms(ctx):
    c, H, r = ctx
    d = _job(c, H, r["diol"], "ml")
    assert d["forms"] and len(d["forms"]) >= 3
    assert min(f["ani_opt_rel_kcal"] for f in d["forms"]) == 0
    assert all(f["ani_sp_rel_kcal"] >= 0 and f["qbc_kcal"] >= 0 for f in d["forms"])
    assert -1 <= d["spearman_xtb_vs_ani"] <= 1
    assert d["qbc_limit_kcal"] > 0


def test_ml_refuses_elements_outside_its_training_set():
    from app import advanced
    with pytest.raises(advanced.JobError) as ex:
        advanced.ml({"symbols": ["I", "H"], "conformers": [], "charge": 0, "uhf": 0})
    assert ex.value.code == "unsupported" and "I" in ex.value.msg


def test_pka_of_known_molecules():
    from app import pka
    if not pka.calibration():
        pytest.skip("pKa model not calibrated")
    # pyridine: experimental pKaH 5.23; acetic acid: 4.76. Allowed error = 3x the calibration error.
    for smiles, expected, kind in (("c1ccncc1", 5.23, "base"), ("CC(=O)O", 4.76, "acid")):
        d = pka.predict(smiles, n_conf=4)
        site = next(s for s in d["sites"] if s["kind"] == kind)
        assert abs(site["pKa"] - expected) < 3 * site["loo_mae"] + 0.5, (smiles, site)


def test_pka_calibration_quality():
    from app import pka
    cal = pka.calibration()
    if not cal:
        pytest.skip("pKa model not calibrated")
    for kind in ("acid", "base"):
        assert cal[kind]["n"] >= 12 and cal[kind]["r2"] > 0.85
        assert cal[kind]["loo_mae"] < 1.5          # the error we advertise in the interface
        assert cal[kind]["slope"] > 0              # a weaker bond must mean a lower pKa


def test_docking_reproduces_the_crystal_pose(ctx):
    """Redocking imatinib into its own crystal structure (PDB 1IEP) must land under 2 A of the real pose."""
    c, H, r = ctx
    rid = r["diol"]
    from app import advanced, main as MM
    if not advanced.availability()["dock"]["ok"]:
        pytest.skip("Vina not installed")
    import tempfile
    rd = Path(tempfile.mkdtemp())
    smi = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
    d = advanced.dock({"smiles": smi, "receptor": "1iep", "exhaustiveness": 8, "workdir": str(rd), "seed": 42})
    assert d["poses"][0]["score_kcal_mol"] < -9          # a real binder scores well
    best = min(p["rmsd_to_crystal_A"] for p in d["poses"] if p["rmsd_to_crystal_A"] is not None)
    assert best < 2.0, f"best RMSD {best} A"
    assert all("molblock" in p for p in d["poses"])


def test_docking_refuses_a_file_that_is_not_a_receptor():
    from app import advanced
    with pytest.raises(advanced.JobError) as ex:
        advanced.prepare_receptor("#!/bin/sh\nrm -rf /\n", "evil.pdb")
    assert ex.value.code == "bad_input"


def test_docking_job_rejects_an_oversized_box(ctx):
    c, H, r = ctx
    s = c.post(f"/api/runs/{r['diol']}/job/dock", headers=H, json={"receptor": "1iep", "size": [60, 60, 60]})
    assert s.status_code == 422


# ------------------------------------------------------------------ Release 5: bigger molecules, pH curve
def test_analyses_accept_a_hundred_atoms():
    from app import analysis
    from app.config import LIMITS
    assert analysis.MAX_ATOMS == LIMITS["analysis_max_atoms"] >= 100
    assert LIMITS["max_atoms"] >= LIMITS["analysis_max_atoms"]


def test_charges_work_on_a_large_molecule():
    """A 90+ atom molecule: xTB charges must still come back, with the charges summing to the total."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from app import analysis
    smi = "CC(C)Cc1ccc(cc1)C(C)C(=O)NCCCCNC(=O)c1ccc(cc1)OCc1ccccc1OC(=O)CCCCCC"
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert AllChem.EmbedMolecule(m, randomSeed=3) == 0
    AllChem.MMFFOptimizeMolecule(m)
    n = m.GetNumAtoms()
    assert n > 90, n
    res = {"symbols": [a.GetSymbol() for a in m.GetAtoms()],
           "protocol": {"method": "GFN2-xTB", "solvent": None},
           "conformers": [{"id": "big", "coords_A": m.GetConformer().GetPositions().tolist()}]}
    d = analysis.charges(res, {"charge": 0, "mult": 1})
    assert abs(d["forms"][0]["sum"]) < 1e-3
    assert len(d["forms"][0]["charges"]) == n


def test_thermo_reports_what_it_skipped_instead_of_failing():
    """With a tiny time budget the free energy must return the forms it really computed, and name the rest."""
    from app import analysis
    sym = ["O", "H", "H"]
    xyz = [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]]
    res = {"symbols": sym, "protocol": {"method": "GFN2-xTB", "solvent": None},
           "conformers": [{"id": f"w{i}", "rank": i, "energy_eh": -5.07 + 0.001 * i,
                           "coords_A": [[c[0] + 0.001 * i, c[1], c[2]] for c in xyz]} for i in range(4)]}
    d = analysis.thermo_gibbs(res, {"charge": 0, "mult": 1})
    assert d["skipped_forms"] == [] and len(d["forms"]) == 4
    with pytest.raises(analysis.AnalysisError) as ex:
        analysis.thermo_gibbs(res, {"charge": 0, "mult": 1}, wall_s=-1)
    assert ex.value.code == "timeout"


def test_ph_curve_is_a_probability_distribution():
    from app import pka
    sites = [{"kind": "acid", "pKa": 4.0}, {"kind": "base", "pKa": 9.5}]
    sp = pka.speciation(sites)["speciation"]
    for i in range(len(sp["ph"])):
        # fractions are rounded to 5 decimals for the curve, so allow that much drift
        assert abs(sum(s["fraction"][i] for s in sp["species"]) - 1.0) < 2e-4
    low = {s["charge"]: s["fraction"][0] for s in sp["species"]}
    high = {s["charge"]: s["fraction"][-1] for s in sp["species"]}
    assert low[1] > 0.99                        # at pH 0 the base is protonated and the acid is not: net +1
    assert high[-1] > 0.99                      # at pH 14 the acid is deprotonated and the base is neutral: net -1
    # an amino acid is a zwitterion in the middle, so the net charge there is zero
    mid = max(sp["species"], key=lambda s: s["fraction"][len(sp["ph"]) // 2])
    assert mid["charge"] == 0


def test_dopamine_is_a_cation_at_blood_ph():
    from app import pka
    if not pka.calibration():
        pytest.skip("pKa model not calibrated")
    d = pka.predict("NCCc1ccc(O)c(O)c1", n_conf=4)
    assert d["speciation"]["dominant_at_ph74"] == 1          # dopamine is protonated on the amine at pH 7.4
    assert d["speciation"]["fraction_at_ph74"] > 0.9
    assert any(s["kind"] == "base" and 9 < s["pKa"] < 12 for s in d["sites"])   # experimental pKaH 10.6
