"""ORCA and Gaussian: Atomic really launches them and reads their output back.

Neither program can be shipped or installed here (ORCA is licensed, Gaussian is commercial), so these tests run
against stand-ins in tests/fake_engines/ that print output in the real programs' layout. They prove that Atomic
writes a valid input, starts the program, parses the energy and the optimised geometry, and reports failures
honestly. They do NOT prove compatibility with a real ORCA or Gaussian build: only the user's own install can.
"""
import os
import tempfile
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

FAKE = Path(__file__).parent / "fake_engines"


@pytest.fixture(scope="module")
def ext():
    os.environ["ORCA_PATH"] = str((FAKE / "orca").resolve())
    os.environ["GAUSSIAN_PATH"] = str((FAKE / "gaussian").resolve())
    from app import advanced, dft
    yield dft, advanced
    for k in ("ORCA_PATH", "GAUSSIAN_PATH"):
        os.environ.pop(k, None)


SYM = ["O", "H", "H"]
XYZ = [[0, 0, 0.1173], [0, 0.7572, -0.4692], [0, -0.7572, -0.4692]]


def test_both_engines_are_detected(ext):
    dft, advanced = ext
    assert dft.orca_path() and dft.gaussian_path()
    assert advanced.dft_engines() == ["pyscf", "orca", "gaussian"]


@pytest.mark.parametrize("eng", ["orca", "gaussian"])
def test_single_point_energy_is_read_back(ext, eng):
    dft, _ = ext
    run = dft.orca_run if eng == "orca" else dft.gaussian_run
    r = run(SYM, XYZ, 0, 0, "PBE0", "def2-SVP", "d3bj", Path(tempfile.mkdtemp()), "sp", 60, "sp")
    assert isinstance(r["energy_eh"], float) and r["energy_eh"] < 0
    assert r[eng]  # the program version was parsed out of its own output


@pytest.mark.parametrize("eng", ["orca", "gaussian"])
def test_geometry_optimisation_returns_moved_atoms(ext, eng):
    dft, _ = ext
    run = dft.orca_run if eng == "orca" else dft.gaussian_run
    wd = Path(tempfile.mkdtemp())
    r = run(SYM, XYZ, 0, 0, "PBE0", "def2-SVP", "d3bj", wd, "opt", 60, "opt")
    assert r["converged"] is True
    assert len(r["coords_A"]) == len(SYM)
    assert r["coords_A"] != XYZ               # the optimised geometry is the final one, not the input echoed back
    sp = run(SYM, XYZ, 0, 0, "PBE0", "def2-SVP", "d3bj", wd, "sp2", 60, "sp")
    assert r["energy_eh"] < sp["energy_eh"]   # relaxing lowers the energy


def test_inputs_are_written_in_each_program_s_own_syntax(ext):
    dft, _ = ext
    o = dft.orca_input(SYM, XYZ, -1, 1, "PBE0", "def2-TZVP", "d3bj")
    assert o.startswith("! PBE0 D3BJ def2-TZVP") and "* xyz -1 2" in o
    g = dft.gaussian_input(SYM, XYZ, -1, 1, "PBE0", "def2-TZVP", "d3bj", task="opt")
    assert "#p PBE1PBE/Def2TZVP EmpiricalDispersion=GD3BJ Opt" in g and "\n-1 2\n" in g


def test_a_crashed_run_is_reported_not_guessed(ext):
    dft, _ = ext
    with pytest.raises(RuntimeError) as ex:
        dft.parse_gaussian_output(" SCF Done:  E(RPBE1PBE) =  -76.1 A.U.\n Error termination via Lnk1e.\n")
    assert "did not terminate normally" in str(ex.value)
    with pytest.raises(RuntimeError):
        dft.parse_orca_output("FINAL SINGLE POINT ENERGY   -76.1\n(no termination line)")


def test_missing_engine_gives_a_clear_message():
    from app import dft
    saved = {k: os.environ.pop(k, None) for k in ("ORCA_PATH", "GAUSSIAN_PATH")}
    if not dft.orca_path():
        with pytest.raises(RuntimeError) as ex:
            dft.orca_run(SYM, XYZ, 0, 0, "PBE0", "def2-SVP", None, Path(tempfile.mkdtemp()), "x", 10)
        assert "ORCA_PATH" in str(ex.value)
    if not dft.gaussian_path():
        with pytest.raises(RuntimeError) as ex:
            dft.gaussian_run(SYM, XYZ, 0, 0, "PBE0", "def2-SVP", None, Path(tempfile.mkdtemp()), "x", 10)
        assert "GAUSSIAN_PATH" in str(ex.value)
    os.environ.update({k: v for k, v in saved.items() if v})


def test_the_whole_dft_workflow_runs_through_both_engines(ext):
    """End to end through the API: refine and geometry optimisation on a real xTB result.

    Uses the session's own data directory (set by conftest). The engines are found through the environment at call
    time, so nothing here needs reloading: reloading app modules would break the other tests sharing this process.
    """
    from app import main as M
    with TestClient(M.app) as c:
        key = c.post("/api/projects", json={"name": "ext"}).json()["key"]
        H = {"X-Project-Key": key}
        b = c.post("/api/submissions", headers=H, json={"text": "CCO ethanol", "options": {}}).json()["batch"]
        t = time.time()
        while time.time() - t < 180:
            bb = c.get(f"/api/batches/{b['id']}", headers=H).json()
            if all(m["status"] in ("done", "blocked") for m in bb["molecules"]):
                break
            time.sleep(1)
        rid = bb["molecules"][0]["run"]["id"]
        assert c.get("/api/engines").json()["dft"]["gaussian"]["available"] is True
        for eng in ("orca", "gaussian"):
            s = c.post(f"/api/runs/{rid}/job/dft_opt", headers=H, json={"conf": 0, "engine": eng}).json()
            t = time.time()
            while time.time() - t < 120:
                d = c.get(f"/api/runs/{rid}/job/dft_opt/{s['tag']}", headers=H).json()
                if d["state"] in ("done", "failed"):
                    break
                time.sleep(1)
            assert d["state"] == "done", (eng, d.get("error"))
            assert d["result"]["engine"] == eng and d["result"]["converged"]
            rf = c.post(f"/api/runs/{rid}/refine", headers=H,
                        json={"engine": eng, "functional": "PBE0", "basis": "def2-SVP", "dispersion": "d3bj", "top_n": 3})
            assert rf.status_code == 200, rf.text
            t = time.time()
            while time.time() - t < 180:
                st = c.get(f"/api/runs/{rf.json()['id']}", headers=H).json()
                if st["status"] in ("done", "blocked", "failed"):
                    break
                time.sleep(1)
            assert st["status"] == "done", (eng, st)
            assert st["result"]["versions"][eng]
