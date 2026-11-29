#!/usr/bin/env python3
"""Build demo/atomic-demo.html: a single self-contained page that replays REAL results.

It runs the actual server code (real xTB calculations) once, captures the API responses, and embeds them
in the page together with the real front-end. Nothing in the data is synthetic.
Usage: python tools/build_demo.py
"""
import json
import os
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
os.environ["ATOMIC_DATA_DIR"] = tempfile.mkdtemp(prefix="atomic_demo_")

from fastapi.testclient import TestClient  # noqa: E402

from app import main as M  # noqa: E402

SAMPLE = "CCCCC n-pentane\nOCCCO propane-1,3-diol\nCOCCOC 1,2-dimethoxyethane\nCC(=O)NCC N-ethylacetamide\nC1CC(C broken-smiles\n[Na+].[Cl-] sodium-chloride"
FLEX = "OCCCO propane-1,3-diol"


def rnd(o, nd=6):
    if isinstance(o, float):
        return round(o, nd)
    if isinstance(o, list):
        return [rnd(x, nd) for x in o]
    return o


def slim(run):
    """Round bulk coordinate arrays only; energies keep full precision."""
    res = run.get("result")
    if res:
        for c in res["conformers"]:
            c["coords_A"] = rnd(c["coords_A"])
        v = res.get("vibrations")
        if v and "modes_displacement" in v:
            v["modes_displacement"] = rnd(v["modes_displacement"], 4)
    return run


def wait(c, H, bid):
    t0 = time.time()
    while time.time() - t0 < 1500:
        b = c.get(f"/api/batches/{bid}", headers=H).json()
        if not any(m["status"] in ("pending", "running") for m in b["molecules"]):
            return b
        time.sleep(0.5)
    raise TimeoutError


def main():
    with TestClient(M.app) as c:
        key = c.post("/api/projects", json={"name": "demo"}).json()["key"]
        H = {"X-Project-Key": key}
        opts = {"vibrations": True}
        flex = c.post("/api/submissions", headers=H, json={"text": FLEX, "options": opts, "example": None}).json()["batch"]
        flex = wait(c, H, flex["id"])
        flex["demo"] = True
        full = c.post("/api/submissions", headers=H, json={"text": SAMPLE, "options": opts}).json()["batch"]
        full = wait(c, H, full["id"])
        full["demo"] = True
        # a second version of the flexible molecule with another method (distinct, traceable result)
        pm = next(m for m in full["molecules"] if m["name"] == "propane-1,3-diol")
        mid, r1 = pm["molecule_id"], pm["run"]["id"]
        new = c.post(f"/api/molecules/{mid}/runs", headers=H, json={"overrides": {"method": "GFN1-xTB"}}).json()
        wait(c, H, full["id"])
        # a real CREST metadynamics search of the same molecule, when CREST is installed on the build machine
        from app import crest as CR
        if CR.path():
            cr = c.post(f"/api/molecules/{mid}/runs", headers=H, json={"overrides": {"search_engine": "crest"}})
            print("crest run", cr.status_code, flush=True)
            if cr.status_code == 200:
                wait(c, H, full["id"])
                print("  crest status", c.get(f"/api/runs/{cr.json()['id']}", headers=H).json()["status"], flush=True)
        # real DFT//xTB refinement of the same molecule (PySCF, PBE0-D3(BJ)/def2-SVP on the 8 xTB forms)
        rf = c.post(f"/api/runs/{r1}/refine", headers=H, json={"engine": "pyscf", "functional": "PBE0", "basis": "def2-SVP",
                                                               "dispersion": "d3bj", "top_n": 8})
        assert rf.status_code == 200, rf.text
        import time as _t
        t0 = _t.time()
        while _t.time() - t0 < 900:
            st = c.get(f"/api/runs/{rf.json()['id']}", headers=H).json()
            if st["status"] in ("done", "blocked"):
                break
            _t.sleep(2)
        assert st["status"] == "done", st
        wait(c, H, full["id"])
        cmp_ = c.get(f"/api/compare?a={r1}&b={new['id']}", headers=H).json()
        data = {"batches": {}, "molecules": {}, "runs": {}, "aligned": {}, "files": {}, "files_list": {}, "depict": {},
                "csv": {}, "scope": {}, "compare": cmp_, "sample_text": SAMPLE, "flex_text": FLEX,
                "flex_id": flex["id"], "batch_id": full["id"]}
        for b in (flex, full):
            data["batches"][b["id"]] = b
            data["csv"][b["id"]] = c.get(f"/api/batches/{b['id']}/export.csv", headers=H).text
            for m in b["molecules"]:
                mol = c.get(f"/api/molecules/{m['molecule_id']}", headers=H).json()
                data["molecules"][m["molecule_id"]] = mol
                data["depict"][m["molecule_id"]] = "data:image/svg+xml;utf8," + __import__("urllib.parse").parse.quote(
                    c.get(f"/api/molecules/{m['molecule_id']}/depict.svg", headers=H).text)
                for r in mol["runs"]:
                    rid = r["id"]
                    if r["status"] != "done":
                        continue
                    data["runs"][rid] = slim(c.get(f"/api/runs/{rid}", headers=H).json())
                    al = c.get(f"/api/runs/{rid}/aligned", headers=H).json()
                    for k in al["conformers"]:
                        k["coords_A"] = rnd(k["coords_A"])
                    data["aligned"][rid] = al
                    data["files_list"][rid] = c.get(f"/api/runs/{rid}/files", headers=H).json()
                    data["files"][rid] = {n: c.get(f"/api/runs/{rid}/files/{n}", headers=H).text
                                          for n in ("engine.log", "protocol.json", "conformers_optimized.xyz", "conformers_dft_ranked.xyz", "input.original.smi")
                                          if any(f["name"] == n for f in data["files_list"][rid])}
        # the batch table must show the FIRST version of the flexible molecule, versions tab shows both
        for q, k in (("predict the pKa of this molecule", "pka"), ("dock it into a protein", "dock"),
                     ("find the transition state barrier", "reaction"), ("what is its solubility", "solub"),
                     ("predict the NMR spectrum", "nmr")):
            r = c.post("/api/submissions", headers=H, json={"text": "CCO", "question": q}).json()
            data["scope"][k] = r["message"]
        # real on-demand analyses for every finished xTB search (thermo, charges, reactivity, torsion scans, input previews)
        data["analysis"] = {}
        for rid, rr in list(data["runs"].items()):
            if (rr.get("result") or {}).get("protocol", {}).get("workflow") != "conformer_search":
                continue
            an = {"scans": {}, "inputs": {}}
            for kind, url in (("thermo", "thermo?top_n=8"), ("charges", "charges"), ("reactivity", "reactivity?conf=0")):
                rs = c.post(f"/api/runs/{rid}/analysis/{url}", headers=H)
                an[kind] = rs.json() if rs.status_code == 200 else None
            for wh in ("homo", "lumo"):
                ro = c.post(f"/api/runs/{rid}/analysis/orbital?conf=0&which={wh}", headers=H)
                an["orbital_" + wh] = ro.json() if ro.status_code == 200 else None
            an["rotatable"] = c.get(f"/api/runs/{rid}/analysis/rotatable?conf=0", headers=H).json()
            for b in an["rotatable"]["bonds"]:
                key = f"{b['i']}-{b['j']}-{b['k']}-{b['l']}"
                for st in (15, 30):
                    rs = c.post(f"/api/runs/{rid}/analysis/scan", headers=H, json={"conf": 0, "atoms": [b["i"], b["j"], b["k"], b["l"]], "step": st})
                    if rs.status_code == 200:
                        d_ = rs.json()
                        for p_ in d_["points"]:
                            p_["coords_A"] = rnd(p_["coords_A"])
                        an["scans"][f"{key}_{st}"] = d_
            for prog in ("orca", "gaussian", "psi4", "xtb"):
                an["inputs"][prog] = c.get(f"/api/runs/{rid}/inputs.zip?program={prog}&preview=true", headers=H).text
            data["analysis"][rid] = an
        # real background jobs: DFT geometry optimisation, ANI-2x, pKa, Vina docking
        data["jobs"] = {}
        from app import advanced as ADV
        av = ADV.availability()
        for rid, rr in list(data["runs"].items()):
            if (rr.get("result") or {}).get("protocol", {}).get("workflow") != "conformer_search":
                continue
            jobs = {}
            # the catalogue workflows cost minutes each, so the demo captures them on two small molecules only
            heavy_ok = len(data["jobs"]) < 2 and len((rr.get("result") or {}).get("symbols", [])) <= 14
            todo = [("dft_opt", {"conf": 0}), ("ml", {}), ("pka", {}), ("dock", {"receptor": "1iep"}),
                    ("adme", {})]
            if heavy_ok:
                todo += [("tautomers", {}), ("bde", {}), ("redox", {}),
                         ("screen", {"receptor": "1iep", "exhaustiveness": 4,
                                     "ligands": ["CCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O",
                                                 "CC(C)Cc1ccc(cc1)C(C)C(O)=O"]})]
            for kind, body in todo:
                if not av[kind]["ok"]:
                    continue
                st = c.post(f"/api/runs/{rid}/job/{kind}", headers=H, json=body)
                if st.status_code != 200:
                    print("  job refused", kind, st.status_code, st.text[:90], flush=True)
                    continue
                tag = st.json()["tag"]
                t0 = time.time()
                while time.time() - t0 < 1500:
                    d_ = c.get(f"/api/runs/{rid}/job/{kind}/{tag}", headers=H).json()
                    if d_["state"] in ("done", "failed"):
                        break
                    time.sleep(2)
                print("  job", kind, d_["state"], round(time.time() - t0), d_.get("error", ""), flush=True)
                if d_["state"] != "done":
                    continue
                r_ = d_["result"]
                if kind == "dft_opt":
                    r_["coords_A"] = rnd(r_["coords_A"])
                if kind == "dock":
                    r_["poses"] = r_["poses"][:5]
                if kind == "tautomers":
                    for f_ in r_.get("forms", []):
                        f_.pop("coords_A", None); f_.pop("symbols", None)
                jobs[kind] = {"tag": tag, "result": r_}
            data["jobs"][rid] = jobs
        data["engines"] = c.get("/api/engines", headers=H).json()
        data["sketch"] = {}
        for mm in data["molecules"].values():
            smi = (mm.get("info") or {}).get("canonical_smiles")
            if smi:
                rr = c.post("/api/sketch/depict", headers=H, json={"smiles": smi})
                if rr.status_code == 200:
                    data["sketch"][smi] = rr.json()["molblock"]
        data["validate"] = c.post("/api/validate", headers=H, json={"text": SAMPLE}).json()
        data["protocols"] = c.get("/api/protocols", headers=H).json()
        data["limits"] = c.get("/api/limits").json()
        data["examples"] = c.get("/api/examples").json()
        data["budget_used"] = c.get("/api/project", headers=H).json()["compute_budget_s"]["used"]
        data["batch_list"] = [{"id": full["id"], "created": time.time(), "question": full["question"], "is_example": False,
                               "n_molecules": len(full["molecules"]), "counts": full["counts"],
                               "names": [m["name"] for m in full["molecules"]][:3]}]
        fb = data["batches"].get(data["flex_id"])
        if fb:
            data["batch_list"].append({"id": fb["id"], "created": time.time() - 600, "question": fb.get("question", ""), "is_example": True,
                                       "n_molecules": len(fb["molecules"]), "counts": fb["counts"], "names": [m["name"] for m in fb["molecules"]][:3]})
        # keep the flexible-molecule batch view as first computed (GFN2 run), runs list keeps both versions
        data["batches"][full["id"]] = json.loads(json.dumps(full))  # table keeps the first (GFN2) result
    out = assemble(data)
    dest = ROOT / "demo"
    dest.mkdir(exist_ok=True)
    (dest / "atomic-demo.html").write_text(out)
    print(f"wrote {dest / 'atomic-demo.html'} ({len(out) / 1024:.0f} KB)")


def esc_js(s: str) -> str:
    return s.replace("</", "<\\/")


def assemble(data):
    w = ROOT / "web"
    html = (w / "index.html").read_text()
    css = (w / "app.css").read_text()
    html = html.replace('<link rel="stylesheet" href="/static/app.css">', f"<style>{css}</style>")
    scripts = (
        f"<script>window.ATOMIC_DEMO={esc_js(json.dumps(data, separators=(',', ':')))};</script>\n"
        f"<script>{esc_js((w / 'demo_shim.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'vendor' / '3Dmol-min.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'app.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'features.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'analyses.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'learn.js').read_text())}</script>\n"
        f"<script>{esc_js((w / 'i18n.js').read_text())}</script>\n")
    html = html.replace('<script src="/static/vendor/3Dmol-min.js"></script>\n<script src="/static/app.js"></script>\n<script src="/static/features.js"></script>\n<script src="/static/analyses.js"></script>\n<script src="/static/learn.js"></script>\n<script src="/static/i18n.js"></script>', scripts)
    assert "ATOMIC_DEMO" in html and "/static/" not in html.replace("/static/vendor", "")
    return html


if __name__ == "__main__":
    main()
