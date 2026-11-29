import os
import sys
import tempfile
import time
from pathlib import Path

import pytest

TMP = tempfile.mkdtemp(prefix="atomic_test_")
os.environ["ATOMIC_DATA_DIR"] = TMP
os.environ["ATOMIC_PROJECT_CPU_S"] = "3600"
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))


@pytest.fixture(scope="session")
def client():
    from fastapi.testclient import TestClient
    from app.main import app
    with TestClient(app) as c:
        yield c


@pytest.fixture()
def project(client):
    r = client.post("/api/projects", json={"name": "t"})
    assert r.status_code == 200
    key = r.json()["key"]
    return {"H": {"X-Project-Key": key}, "id": r.json()["id"], "key": key}


def wait_batch(client, H, bid, timeout=240):
    t0 = time.time()
    while time.time() - t0 < timeout:
        b = client.get(f"/api/batches/{bid}", headers=H).json()
        if not any(m["status"] in ("pending", "running") for m in b["molecules"]):
            return b
        time.sleep(0.5)
    raise TimeoutError("batch did not finish")
