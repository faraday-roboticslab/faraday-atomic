"""Engines added in release 2: DFT refinement (real PySCF), ALPB solvent, CREST/ORCA adapters, sketch endpoint.
CREST and ORCA are NOT installed in the test environment: their adapters are tested for parsing, command building and
for the honest 'engine_unavailable' failure. No CREST or ORCA result is ever claimed from these tests."""
import os
import stat
import time
from pathlib import Path

import pytest

from tests.conftest import wait_batch
from app import crest, dft


def submit(client, H, text, **kw):
    r = client.post("/api/submissions", headers=H, json={"text": text, **kw})
    assert r.status_code == 200, r.text
    return r.json()["batch"]


def wait_run(client, H, rid, timeout=600):
    t0 = time.time()
    while time.time() - t0 < timeout:
        r = client.get(f"/api/runs/{rid}", headers=H).json()
        if r["status"] in ("done", "blocked", "cancelled"):
            return r
        time.sleep(1)
    raise TimeoutError("run did not finish")


def test_engines_endpoint_is_honest(client, project):
    e = client.get("/api/engines", headers=project["H"]).json()
    assert e["xtb"]["available"] and e["dft"]["pyscf"]["available"]
    assert e["dft"]["gaussian"]["available"] is False
    assert e["search"]["crest"]["available"] == bool(crest.path())
    assert e["dft"]["orca"]["available"] == bool(dft.orca_path())


def test_dft_refine_real_pyscf(client, project):
    H = project["H"]
    b = submit(client, H, "OCCCO diol")
    b = wait_batch(client, H, b["id"])
    run = b["molecules"][0]["run"]
    assert run["status"] == "done"
    r = client.post(f"/api/runs/{run['id']}/refine", headers=H,
                    json={"engine": "pyscf", "functional": "PBE0", "basis": "def2-SVP", "dispersion": "d3bj", "top_n": 3})
    assert r.status_code == 200, r.text
    new = wait_run(client, H, r.json()["id"])
    assert new["status"] == "done", new
    res = new["result"]
    assert res["protocol"]["workflow"] == "dft_refine"
    assert res["method_label"] == "PBE0-D3(BJ)/def2-SVP//GFN2-xTB"
    cf = res["conformers"]
    assert len(cf) == 3 and cf[0]["rel_energy_kcal_mol"] == 0
    assert all("xtb_rank" in c for c in cf)
    assert res["refine"]["forms_refined"] == 3 and res["versions"]["pyscf"]
    # DFT total energy is a real number far from the xTB one (different method), proving it is not a copy
    src = client.get(f"/api/runs/{run['id']}", headers=H).json()["result"]["conformers"][0]["energy_eh"]
    assert abs(cf[0]["energy_eh"] - src) > 10
    # linked and versioned: parent is the xTB run, which is untouched
    assert new["parent_run_id"] == run["id"]
    assert client.get(f"/api/runs/{run['id']}", headers=H).json()["status"] == "done"


def test_refine_rejects_bad_input(client, project):
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "CCO")["id"])
    rid = b["molecules"][0]["run"]["id"]
    assert client.post(f"/api/runs/{rid}/refine", headers=H, json={"engine": "pyscf", "functional": "nope"}).status_code == 422
    assert client.post(f"/api/runs/{rid}/refine", headers=H, json={"engine": "orca"}).status_code == 422  # not installed here


def test_solvent_changes_energy(client, project):
    H = project["H"]
    gas = wait_batch(client, H, submit(client, H, "OCCCO d")["id"])["molecules"][0]["run"]["id"]
    mid = client.get(f"/api/runs/{gas}", headers=H).json()["molecule_id"]
    r = client.post(f"/api/molecules/{mid}/runs", headers=H, json={"overrides": {"solvent": "water"}})
    assert r.status_code == 200, r.text
    w = wait_run(client, H, r.json()["id"])
    g = client.get(f"/api/runs/{gas}", headers=H).json()
    assert w["status"] == "done" and "ALPB water" in w["result"]["method_label"]
    assert w["result"]["conformers"][0]["energy_eh"] < g["result"]["conformers"][0]["energy_eh"]  # solvation stabilises
    assert client.post(f"/api/molecules/{mid}/runs", headers=H, json={"overrides": {"solvent": "lava"}}).status_code == 422


def test_crest_unavailable_blocks_cleanly(client, project, monkeypatch):
    if crest.path():
        pytest.skip("CREST is installed here")
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "OCCCO d")["id"])
    mid = b["molecules"][0]["molecule_id"]
    r = client.post(f"/api/molecules/{mid}/runs", headers=H, json={"overrides": {"search_engine": "crest"}})
    new = wait_run(client, H, r.json()["id"])
    assert new["status"] == "blocked" and new["error"]["code"] == "engine_unavailable"


def test_crest_parser_and_command():
    txt = "3\n -11.5 !CONF1\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.9 0.0 -0.2\n3\n -11.4\nO 0 0 0\nH 0 0 1\nH 1 0 0\n"
    ens = crest.parse_ensemble(txt)
    assert len(ens) == 2 and ens[0]["energy_eh"] == -11.5 and ens[1]["symbols"] == ["O", "H", "H"]
    cmd = crest.build_command("/x/crest", "GFN2-xTB", 6.0, 0, 0, "water")
    assert cmd[:2] == ["/x/crest", "input.xyz"] and "-alpb" in cmd and "-gfn2" in cmd


def test_crest_adapter_with_stub_executable(tmp_path, monkeypatch):
    """Plumbing test with a STUB executable (not CREST): checks file hand-off, parsing and failure paths."""
    (tmp_path / "bin").mkdir()
    stub = tmp_path / "bin" / "crest"
    stub.write_text("#!/bin/sh\nprintf '2\\n -1.0\\nH 0 0 0\\nH 0 0 0.74\\n' > crest_conformers.xyz\n")
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("CREST_PATH", str(stub))
    ens, _ = crest.run(["H", "H"], [[0, 0, 0], [0, 0, .74]], "GFN2-xTB", 0, 0, 6.0, None, tmp_path, 30)
    assert len(ens) == 1 and ens[0]["energy_eh"] == -1.0
    bad = tmp_path / "bin" / "crest_bad"
    bad.write_text("#!/bin/sh\nexit 3\n"); bad.chmod(bad.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("CREST_PATH", str(bad))
    with pytest.raises(RuntimeError) as ei:
        crest.run(["H", "H"], [[0, 0, 0], [0, 0, .74]], "GFN2-xTB", 0, 0, 6.0, None, tmp_path, 30)
    assert ei.value.args[0] == "crest_failed"


def test_orca_input_and_parser():
    inp = dft.orca_input(["O", "H", "H"], [[0, 0, 0], [0, 0, .96], [.9, 0, -.2]], 0, 0, "PBE0", "def2-SVP", "d3bj")
    assert inp.startswith("! PBE0 D3BJ def2-SVP TightSCF") and "* xyz 0 1" in inp
    out = "FINAL SINGLE POINT ENERGY      -76.123456789012\n****ORCA TERMINATED NORMALLY****\n"
    assert dft.parse_orca_output(out) == -76.123456789012
    with pytest.raises(RuntimeError):
        dft.parse_orca_output("FINAL SINGLE POINT ENERGY -1.0\n")


def test_sketch_depict(client, project):
    r = client.post("/api/sketch/depict", headers=project["H"], json={"smiles": "OCCCO"})
    assert r.status_code == 200 and "V2000" in r.json()["molblock"]
    assert client.post("/api/sketch/depict", headers=project["H"], json={"smiles": "C1CC(C"}).status_code == 422


def test_user_choices_are_never_dropped():
    """A chosen search engine or solvent must reach the protocol. Dropping it would silently run something else."""
    from app import planner
    p = planner.plan_deterministic(None, {"search_engine": "crest", "solvent": "water"})["params"]
    assert p["search_engine"] == "crest" and p["solvent"] == "water"
    q = planner.plan_deterministic("find the conformers of this", {"solvent": "dmso", "max_conformers": 7})["params"]
    assert q["solvent"] == "dmso" and q["max_conformers"] == 7
    # an unknown option is not smuggled into the protocol
    assert "nonsense" not in planner.plan_deterministic(None, {"nonsense": 1})["params"]
