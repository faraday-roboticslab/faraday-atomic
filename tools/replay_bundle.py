#!/usr/bin/env python3
"""Replay a reproducible Atomic bundle (.zip from the UI/API) and verify the results.

Usage: python tools/replay_bundle.py atomic_run_xxx.zip [--tol 1e-7]
Re-runs the isolated worker on the bundle's job.json with the same protocol and seed, then checks
that every conformer energy (Eh) matches the bundled result.json. Exit code 0 = reproduced.
"""
import argparse
import json
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bundle")
    ap.add_argument("--tol", type=float, default=1e-7, help="max |dE| in Hartree")
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        zipfile.ZipFile(a.bundle).extractall(td / "orig")
        orig = json.loads((td / "orig" / "result.json").read_text())
        (td / "re").mkdir()
        (td / "re" / "job.json").write_text((td / "orig" / "job.json").read_text())
        subprocess.run([sys.executable, "-I", str(ROOT / "app" / "worker.py"), str(td / "re")], check=True)
        new = json.loads((td / "re" / "result.json").read_text())
        if new["status"] != "done":
            print("replay failed:", new.get("error"))
            return 2
        ov, nv = orig["versions"], new["versions"]
        for k in ("tblite_python", "tblite_library", "ase", "rdkit", "numpy"):
            if ov.get(k) != nv.get(k):
                print(f"warning: version differs for {k}: bundle={ov.get(k)} here={nv.get(k)}")
        oe = [c["energy_eh"] for c in orig["conformers"]]
        ne = [c["energy_eh"] for c in new["conformers"]]
        if len(oe) != len(ne):
            print(f"MISMATCH: {len(oe)} forms in bundle, {len(ne)} on replay")
            return 1
        worst = max(abs(x - y) for x, y in zip(oe, ne))
        print(f"{len(oe)} forms, max |dE| = {worst:.2e} Eh (tolerance {a.tol:g})")
        if worst > a.tol:
            print("NOT reproduced")
            return 1
        print("Reproduced.")
        return 0


if __name__ == "__main__":
    sys.exit(main())
