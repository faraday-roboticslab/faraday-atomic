"""End-to-end tests against the REAL xTB engine (no mocks, no canned results)."""
import csv
import io
import json
import zipfile

import numpy as np
import pytest

from conftest import wait_batch

HARTREE_TO_KCAL = 627.5094740631


def test_single_flexible_molecule_real_compute(client, project):
    H = project["H"]
    r = client.post("/api/submissions", headers=H, json={"text": "OCCCO propane-1,3-diol"})
    assert r.status_code == 200 and r.json()["supported"]
    bid = r.json()["batch"]["id"]
    b = wait_batch(client, H, bid)
    m = b["molecules"][0]
    assert m["status"] == "done", m
    run = client.get(f"/api/runs/{m['run']['id']}", headers=H).json()
    res = run["result"]
    confs = res["conformers"]
    assert len(confs) >= 3
    assert confs[0]["rel_energy_kcal_mol"] == 0.0
    assert all(c["converged"] for c in confs)
    es = [c["energy_eh"] for c in confs]
    assert es == sorted(es)
    assert res["versions"]["tblite_python"] and res["protocol"]["method"] == "GFN2-xTB"
    # displayed geometry == engine geometry: recompute energy from the served XYZ with the engine
    from app import engine
    for k in (0, min(2, len(confs) - 1)):
        xyz = client.get(f"/api/runs/{run['id']}/geometry?conf={k}", headers=H).text.splitlines()
        syms = [ln.split()[0] for ln in xyz[2:]]
        coords = [[float(v) for v in ln.split()[1:4]] for ln in xyz[2:]]
        e = engine.single_point([{"H": 1, "C": 6, "O": 8}[s] for s in syms], coords, "GFN2-xTB", 0, 0)["energy_eh"]
        assert abs(e - confs[k]["energy_eh"]) < 2e-7, (e, confs[k]["energy_eh"])
    # export CSV matches engine output
    rows = list(csv.DictReader(l for l in client.get(f"/api/batches/{bid}/export.csv", headers=H).text.splitlines()
                               if not l.startswith("#")))
    assert len(rows) == len(confs)
    for row, c in zip(rows, confs):
        assert abs(float(row["total_energy_Eh"]) - c["energy_eh"]) < 1e-9
        assert abs(float(row["rel_energy_kcal_mol"]) - c["rel_energy_kcal_mol"]) < 1e-5
        assert abs(float(row["rel_energy_Eh"]) * HARTREE_TO_KCAL - c["rel_energy_kcal_mol"]) < 1e-4
    # raw files exposed
    names = {f["name"] for f in client.get(f"/api/runs/{run['id']}/files", headers=H).json()}
    assert {"result.json", "engine.log", "conformers_optimized.xyz", "job.json", "protocol.json"} <= names
    # alignment returns superposed geometries
    al = client.get(f"/api/runs/{run['id']}/aligned", headers=H).json()
    assert al["conformers"][0]["heavy_atom_rmsd_A"] < 1e-8


def test_batch_with_invalid_and_blocked_input(client, project):
    H = project["H"]
    r = client.post("/api/submissions", headers=H, json={"text": "", "example": "batch"}).json()
    bid = r["batch"]["id"]
    b = wait_batch(client, H, bid)
    st = {m["name"]: m["status"] for m in b["molecules"]}
    assert st["broken-smiles"] == "blocked" and st["sodium-chloride"] == "blocked"
    assert st["n-pentane"] == st["propane-1,3-diol"] == st["1,2-dimethoxyethane"] == st["N-ethylacetamide"] == "done"
    inv = next(m for m in b["molecules"] if m["name"] == "broken-smiles")
    assert "Invalid SMILES" in inv["run"]["reason"]
    salt = next(m for m in b["molecules"] if m["name"] == "sodium-chloride")
    assert "component" in salt["run"]["reason"] or "Unsupported" in salt["run"]["reason"]
    # exports keep the failures
    csv_text = client.get(f"/api/batches/{bid}/export.csv", headers=H).text
    assert "broken-smiles" in csv_text and "Invalid SMILES" in csv_text
    z = zipfile.ZipFile(io.BytesIO(client.get(f"/api/batches/{bid}/bundle.zip", headers=H).content))
    assert any(n.endswith("failure.json") for n in z.namelist())
    assert any(n.endswith("versions.json") for n in z.namelist())


def test_project_isolation(client, project):
    H = project["H"]
    bid = client.post("/api/submissions", headers=H, json={"text": "CCCC butane"}).json()["batch"]["id"]
    b = wait_batch(client, H, bid)
    rid = b["molecules"][0]["run"]["id"]
    mid = b["molecules"][0]["molecule_id"]
    other = client.post("/api/projects", json={"name": "other"}).json()
    H2 = {"X-Project-Key": other["key"]}
    for url in (f"/api/batches/{bid}", f"/api/runs/{rid}", f"/api/runs/{rid}/files", f"/api/molecules/{mid}",
                f"/api/runs/{rid}/bundle.zip", f"/api/batches/{bid}/export.csv", f"/api/runs/{rid}/geometry"):
        assert client.get(url, headers=H2).status_code == 404, url
    assert client.post(f"/api/runs/{rid}/cancel", headers=H2).status_code == 404
    assert client.get(f"/api/batches/{bid}").status_code == 401
    assert client.get(f"/api/batches/{bid}", headers={"X-Project-Key": "atk_wrong"}).status_code == 401
    assert client.get("/api/batches", headers=H2).json() == []
    # a private project can't be reached through a share of another project
    tok = client.post(f"/api/batches/{bid}/share", headers=H).json()["token"]
    assert client.get(f"/api/shared/{tok}").status_code == 200
    assert client.get(f"/api/shared/{tok}/runs/{rid}").status_code == 200
    other_bid = client.post("/api/submissions", headers=H2, json={"text": "CCO ethanol"}).json()["batch"]["id"]
    ob = wait_batch(client, H2, other_bid)
    assert client.get(f"/api/shared/{tok}/runs/{ob['molecules'][0]['run']['id']}").status_code == 404
    client.delete(f"/api/batches/{bid}/share", headers=H)
    assert client.get(f"/api/shared/{tok}").status_code == 404


def test_out_of_scope_question_is_explained(client, project):
    r = client.post("/api/submissions", headers=project["H"],
                    json={"text": "CCO", "question": "What is the pKa of this molecule?"}).json()
    assert r["supported"] is False and "pKa" in r["message"]
    assert client.get("/api/batches", headers=project["H"]).json() == []  # nothing queued


def test_xyz_import_inferred_bonds_and_ambiguity(client, project):
    H = project["H"]
    v = client.post("/api/validate", headers=H, json={"text": (
        "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n")}).json()["entries"][0]
    assert v["bond_source"] == "inferred" and v["status"] == "ok"
    assert any(i["code"] == "charge_spin_assumed" for i in v["issues"])
    rad = client.post("/api/validate", headers=H, json={"text": "2\nOH\nO 0 0 0\nH 0 0 0.97\n"}).json()["entries"][0]
    assert rad["status"] == "blocked" and any(i["code"] == "spin_ambiguous" for i in rad["issues"])
    st = client.post("/api/validate", headers=H, json={"text": "CC(O)CC"}).json()["entries"][0]
    assert any(i["code"] == "stereo_unspecified" for i in st["issues"])
    sdf = client.post("/api/validate", headers=H, json={"text": "CCO\n  RDKit          2D\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.2000    0.0000    0.0000 C   0  0\n    2.4000    0.0000    0.0000 O   0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n$$$$\n"}).json()["entries"][0]
    assert sdf["status"] == "ok" and sdf["bond_source"] == "provided"


def test_limits_enforced(client, project):
    H = project["H"]
    big = "\n".join(["C"] * 51)
    assert client.post("/api/submissions", headers=H, json={"text": big}).status_code == 413
    from app.config import LIMITS
    huge_mol = "C" * LIMITS["max_atoms"]  # a chain of n carbons carries about 2n+2 atoms, so this is over the limit
    r = client.post("/api/validate", headers=H, json={"text": huge_mol}).json()["entries"][0]
    assert r["status"] == "blocked" and any(i["code"] == "too_large" for i in r["issues"])
    assert client.post("/api/submissions", headers=H, json={"text": "C" * 2_000_000}).status_code == 413
    assert client.post("/api/protocols", headers=H, json={"overrides": {"max_conformers": 5000}}).status_code == 422
    assert client.post("/api/protocols", headers=H, json={"overrides": {"nope": 1}}).status_code == 422
