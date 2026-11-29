"""Batches, retries, limits, cancel/resume, versions, planner, reproducibility. Real engine throughout."""
import io
import json
import subprocess
import sys
import threading
import time
import zipfile
from pathlib import Path

import pytest

from conftest import wait_batch
from app import chem, planner
from app.config import LIMITS

ROOT = Path(__file__).resolve().parent.parent


def submit(client, H, text, **kw):
    r = client.post("/api/submissions", headers=H, json={"text": text, **kw})
    assert r.status_code == 200, r.text
    return r.json()["batch"]


def proto(client, H, **ov):
    r = client.post("/api/protocols", headers=H, json={"overrides": ov})
    assert r.status_code == 200, r.text
    return r.json()


def test_retry_rule_raises_step_limit_then_succeeds(client, project):
    H = project["H"]
    p = proto(client, H, opt_max_steps=20)
    b = submit(client, H, "OCCCO diol", protocol_id=p["id"])
    b = wait_batch(client, H, b["id"])
    run = client.get(f"/api/runs/{b['molecules'][0]['run']['id']}", headers=H).json()
    att = run["attempts_log"]
    assert att[0]["outcome"] == "failed" and att[0]["error"]["code"] == "no_converged_geometry"
    assert att[1]["params"]["opt_max_steps"] == 40
    assert run["status"] == "done" and len(att) >= 2          # recovered by a bounded retry
    assert len(att) <= LIMITS["max_attempts"]


def test_retries_are_bounded_and_blocked_with_reason(client, project):
    H = project["H"]
    p = proto(client, H, opt_max_steps=20, opt_fmax_eV_per_A=0.001)
    b = wait_batch(client, H, submit(client, H, "COCCOC dme", protocol_id=p["id"])["id"])
    m = b["molecules"][0]
    assert m["status"] == "blocked" and m["run"]["attempts"] == LIMITS["max_attempts"]
    assert "retries exhausted" in m["run"]["reason"]


def test_retries_count_against_project_budget(client, project):
    from app import store
    H = project["H"]
    store.x("UPDATE projects SET cpu_limit_s=? WHERE id=?", (0.01, project["id"]))
    p = proto(client, H, opt_max_steps=20, opt_fmax_eV_per_A=0.001)
    b = wait_batch(client, H, submit(client, H, "COCCOC dme", protocol_id=p["id"])["id"])
    m = b["molecules"][0]
    assert m["status"] == "blocked" and m["run"]["attempts"] == 1          # no retry once budget is gone
    assert "budget" in m["run"]["reason"]
    b2 = wait_batch(client, H, submit(client, H, "CCCC butane")["id"])    # new work is refused too
    assert b2["molecules"][0]["status"] == "blocked" and "budget" in b2["molecules"][0]["run"]["reason"]
    info = client.get("/api/project", headers=H).json()
    assert info["compute_budget_s"]["used"] > 0


def test_per_project_concurrency_limit(client, project):
    H = project["H"]
    old = LIMITS["project_concurrency"]
    LIMITS["project_concurrency"] = 1
    try:
        b = submit(client, H, "CCCCC a\nCCCCCC b\nCCCCCCC c\nOCCO d")
        peak, t0 = 0, time.time()
        while time.time() - t0 < 200:
            v = client.get(f"/api/batches/{b['id']}", headers=H).json()
            peak = max(peak, v["counts"]["running"])
            if v["counts"]["pending"] + v["counts"]["running"] == 0:
                break
            time.sleep(0.05)
        assert peak == 1 and v["counts"]["done"] == 4
    finally:
        LIMITS["project_concurrency"] = old


def test_wall_time_and_memory_limits_are_enforced(client, project):
    H = project["H"]
    old = LIMITS["run_wall_seconds"]
    LIMITS["run_wall_seconds"] = 1
    try:
        p = proto(client, H, max_conformers=50)
        b = wait_batch(client, H, submit(client, H, "CCCCCCCCCCCC dodecane", protocol_id=p["id"])["id"])
        m = b["molecules"][0]
        assert m["status"] == "blocked" and "wall-time" in m["run"]["reason"]
    finally:
        LIMITS["run_wall_seconds"] = old
    oldm = LIMITS["run_memory_mb"]
    LIMITS["run_memory_mb"] = 60
    try:
        b = wait_batch(client, H, submit(client, H, "CCO ethanol")["id"])
        assert b["molecules"][0]["status"] == "blocked"
    finally:
        LIMITS["run_memory_mb"] = oldm


def test_targeted_cancel_and_resume(client, project):
    H = project["H"]
    old = LIMITS["project_concurrency"]
    LIMITS["project_concurrency"] = 1
    try:
        p = proto(client, H, max_conformers=40)
        b = submit(client, H, "CCCCCCC a\nCOCCOCCOC b\nCCCCCC c", protocol_id=p["id"])
        mols = b["molecules"]
        t0 = time.time()
        while time.time() - t0 < 60:                       # wait until the first one is running
            v = client.get(f"/api/batches/{b['id']}", headers=H).json()
            if v["molecules"][0]["status"] == "running":
                break
            time.sleep(0.05)
        target = mols[1]                                    # cancel only #2 (still queued)
        client.post(f"/api/runs/{target['run']['id']}/cancel", headers=H)
        v = wait_batch(client, H, b["id"])
        st = {m["name"]: m["status"] for m in v["molecules"]}
        assert st["b"] == "cancelled" and st["a"] == "done" and st["c"] == "done"
        client.post(f"/api/runs/{target['run']['id']}/resume", headers=H)
        v = wait_batch(client, H, b["id"])
        assert {m["name"]: m["status"] for m in v["molecules"]}["b"] == "done"
        # cancel a running run
        b2 = submit(client, H, "COCCOCCOCCOC long", protocol_id=p["id"])
        t0 = time.time()
        while time.time() - t0 < 30 and client.get(f"/api/batches/{b2['id']}", headers=H).json()["molecules"][0]["status"] != "running":
            time.sleep(0.05)
        client.post(f"/api/batches/{b2['id']}/cancel", headers=H)
        v = wait_batch(client, H, b2["id"])
        assert v["molecules"][0]["status"] in ("cancelled", "done")
    finally:
        LIMITS["project_concurrency"] = old


def test_invalid_inputs_cannot_be_resumed(client, project):
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "C1CC(C bad\nCCO ethanol")["id"])
    bad = next(m for m in b["molecules"] if m["name"] == "bad")
    assert client.post(f"/api/runs/{bad['run']['id']}/resume", headers=H).status_code == 409
    assert client.post(f"/api/molecules/{bad['molecule_id']}/runs", headers=H, json={}).status_code == 422


def test_method_change_creates_distinct_traceable_result(client, project):
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "OCCCO diol")["id"])
    m = b["molecules"][0]
    r1 = m["run"]["id"]
    new = client.post(f"/api/molecules/{m['molecule_id']}/runs", headers=H, json={"overrides": {"method": "GFN1-xTB"}}).json()
    assert new["id"] != r1 and new["parent_run_id"] == r1 and new["protocol_id"] != m["run"]["protocol_id"]
    wait_batch(client, H, b["id"])
    a = client.get(f"/api/runs/{r1}", headers=H).json()
    c = client.get(f"/api/runs/{new['id']}", headers=H).json()
    assert a["status"] == "done" and c["status"] == "done"                      # original untouched
    assert a["protocol"]["config"]["method"] == "GFN2-xTB" and c["protocol"]["config"]["method"] == "GFN1-xTB"
    assert c["protocol"]["version"] == a["protocol"]["version"] + 1 and c["protocol"]["parent_id"] == a["protocol"]["id"]
    assert a["result"]["conformers"][0]["energy_eh"] != c["result"]["conformers"][0]["energy_eh"]
    cmp = client.get(f"/api/compare?a={r1}&b={new['id']}", headers=H).json()
    assert cmp["protocol_diff"]["method"] == {"a": "GFN2-xTB", "b": "GFN1-xTB"}
    assert any(x["b_rank"] for x in cmp["matched_forms"])
    # same-protocol replay reuses the protocol version (no spurious new version)
    again = client.post(f"/api/molecules/{m['molecule_id']}/runs", headers=H, json={"protocol_id": a["protocol"]["id"]}).json()
    assert again["protocol_id"] == a["protocol"]["id"]
    # replay a protocol on ANOTHER batch
    b2 = submit(client, H, "CCCCC pentane", protocol_id=c["protocol"]["id"])
    assert b2["molecules"][0]["run"]["protocol_id"] == c["protocol"]["id"]


def test_bundle_is_reproducible_with_replay_tool(client, project, tmp_path):
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "OCCCO diol")["id"])
    rid = b["molecules"][0]["run"]["id"]
    data = client.get(f"/api/runs/{rid}/bundle.zip", headers=H).content
    zp = tmp_path / "b.zip"
    zp.write_bytes(data)
    names = zipfile.ZipFile(zp).namelist()
    for need in ("README.md", "protocol.json", "versions.json", "result.json", "job.json", "attempts.json", "engine.log",
                 "conformers_optimized.xyz", "inputs/input.original.smi"):
        assert need in names, need
    out = subprocess.run([sys.executable, str(ROOT / "tools" / "replay_bundle.py"), str(zp)], capture_output=True, text=True)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "Reproduced" in out.stdout


def test_stereo_unspecified_keeps_one_stereoisomer_and_charge_is_used(client, project):
    H = project["H"]
    b = wait_batch(client, H, submit(client, H, "CC(O)C(C)O diol\nC[NH3+] methylammonium\nC[C@H](O)CC butan2ol")["id"])
    assert all(m["status"] == "done" for m in b["molecules"])
    d = client.get(f"/api/runs/{b['molecules'][0]['run']['id']}", headers=H).json()
    assert any(i["code"] == "stereo_unspecified" for i in d["molecule"]["info"]["issues"])
    assert "stereoisomer" in " ".join(d["answer"]["caveats"]) or d["result"]["counts"]["stereo_filtered"] == 0
    ion = client.get(f"/api/runs/{b['molecules'][1]['run']['id']}", headers=H).json()
    assert ion["molecule"]["info"]["charge"] == 1
    assert ion["result"]["conformers"][0]["energy_eh"] < -5


def test_xyz_and_sdf_inputs_compute(client, project):
    H = project["H"]
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("OCCO"))
    AllChem.EmbedMolecule(m, randomSeed=3)
    xyz = Chem.MolToXYZBlock(m).replace("\n\n", "\ncharge=0 mult=1\n", 1)
    sdf = Chem.MolToMolBlock(m) + "$$$$\n"
    b = wait_batch(client, H, submit(client, H, xyz)["id"])
    assert b["molecules"][0]["status"] == "done" and b["molecules"][0]["info"]["bond_source"] == "inferred"
    r = client.get(f"/api/runs/{b['molecules'][0]['run']['id']}", headers=H).json()
    assert r["result"]["conformers"][0]["id"] in ("input",) or len(r["result"]["conformers"]) >= 1
    b = wait_batch(client, H, submit(client, H, sdf)["id"])
    assert b["molecules"][0]["status"] == "done" and b["molecules"][0]["info"]["bond_source"] == "provided"
    sdf_dl = client.get(f"/api/runs/{b['molecules'][0]['run']['id']}/geometry?conf=0&fmt=sdf", headers=H).text
    assert "xtb_energy_Eh" in sdf_dl and "M  END" in sdf_dl


def test_upload_endpoint_multi_files(client, project):
    H = project["H"]
    files = [("files", ("a.smi", b"CCCC butane\n", "text/plain")), ("files", ("b.smi", b"OCCO glycol\n", "text/plain"))]
    r = client.post("/api/submissions/upload", headers=H, files=files, data={"question": "conformers please"})
    assert r.status_code == 200 and len(r.json()["batch"]["molecules"]) == 2
    bad = client.post("/api/submissions/upload", headers=H, files=[("files", ("x.bin", b"\xff\xfe\x00", "application/octet-stream"))])
    assert bad.status_code == 422


# ------------------------------------------------------------------ planner / LLM guardrails
def test_deterministic_planner_without_llm():
    assert planner.plan_deterministic("")["supported"]
    assert planner.plan_deterministic("Quelles formes cette molécule peut-elle prendre ?")["supported"] is True
    assert planner.plan_deterministic("what conformers are most stable?")["workflow"] == "conformer_search"
    assert planner.plan_deterministic("show me IR frequencies")["params"].get("vibrations") is True
    for q in ("predict the pKa", "dock this into a protein", "find the transition state barrier", "what is its solubility"):
        r = planner.plan_deterministic(q)
        assert r["supported"] is False and r["message"]


def test_llm_choices_are_validated_server_side():
    ok = lambda body: '{"workflow":"conformer_search","max_conformers":9999,"vibrations":true,"method":"GFN1-xTB","reason":"x"}'
    p = planner.plan("tell me about shapes", client=ok)
    assert p["interpreter"] == "claude" and p["params"]["max_conformers"] == LIMITS["max_conformers"] and p["params"]["method"] == "GFN1-xTB"
    evil = lambda body: '{"workflow":"run_shell","cmd":"rm -rf /"}'
    p = planner.plan("shapes", client=evil)
    assert p["workflow"] == "conformer_search" and p["interpreter"] == "deterministic"
    junk = lambda body: "I think so!"
    assert planner.plan("shapes", client=junk)["interpreter"] == "deterministic"
    badmethod = lambda body: '{"workflow":"conformer_search","method":"DFT-B3LYP"}'
    assert "method" not in planner.plan("shapes", client=badmethod)["params"]


def test_llm_never_receives_structures_and_cannot_invent_numbers():
    seen = []

    def spy(body):
        seen.append(json.dumps(body))
        return '{"workflow":"conformer_search"}'
    planner.plan("conformers of OCCCO propane-1,3-diol?", client=spy)   # only the question text leaves the server
    assert "OCCCO" in seen[0]                                              # (the user typed it in the question itself)
    from app import explain
    res = {"protocol": {"method": "GFN2-xTB"}, "conformers": [{"rel_energy_kcal_mol": 0.0, "population_298K": 0.5},
                                                                  {"rel_energy_kcal_mol": 0.16, "population_298K": 0.3}],
           "counts": {"not_converged": 0}}
    summ = explain.anonymised_summary(res)
    assert set(summ) == {"method", "n_forms", "relative_energies_kcal_mol", "boltzmann_percent_best", "not_converged"}
    good = planner.explain_with_llm(summ, client=lambda b: "Two forms, the second is 0.16 kcal/mol above; the best carries 50 percent.")
    assert good and "0.16" in good
    assert planner.explain_with_llm(summ, client=lambda b: "The gap is 3.7 kcal/mol.") is None     # invented number rejected
    bodies = []
    planner.explain_with_llm(summ, client=lambda b: bodies.append(json.dumps(b)) or "ok")
    assert "OCCCO" not in bodies[0] and "coords" not in bodies[0]
