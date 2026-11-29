"""Browser journey on a running server (default http://127.0.0.1:8000). Needs Chrome + playwright.
Run: CHROME=/usr/bin/google-chrome python tests/browser_journey.py
"""
import asyncio
import os
import sys

from playwright.async_api import async_playwright

URL = os.environ.get("ATOMIC_URL", "http://127.0.0.1:8000")
CHROME = os.environ.get("CHROME", "/usr/bin/google-chrome")
OUT = os.environ.get("SHOTS", "/tmp")
fails = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch(executable_path=CHROME, args=["--no-sandbox", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"])
        ctx = await b.new_context(viewport={"width": 1440, "height": 900})
        pg = await ctx.new_page()
        errs = []
        pg.on("pageerror", lambda e: errs.append(str(e)))
        pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None)
        await pg.goto(URL); await pg.wait_for_timeout(1000)
        check(await pg.is_visible("#empty"), "empty state shown with promise")
        # 1. import -> question -> compute (default path, no intermediate screen)
        await pg.click("#btn-import")
        await pg.fill("#imp-text", "CCCCO butan-1-ol\nOCC(O)CO glycerol\nC1CC(C bad-input")
        await pg.wait_for_selector("#imp-report .entry", timeout=8000)
        rep = await pg.inner_text("#imp-report")
        check("bonds provided" in rep and "Invalid SMILES" in rep, "import report shows bond provenance and invalid SMILES")
        await pg.click("#imp-ok")
        check(await pg.is_visible("#staged"), "structures staged")
        await pg.fill("#question", "what conformers are most stable?")
        await pg.press("#question", "Enter")
        await pg.wait_for_function("window.__atomic.batch && window.__atomic.batch.counts.done>=2 && window.__atomic.batch.counts.running+window.__atomic.batch.counts.pending==0", timeout=120000)
        await pg.wait_for_timeout(1200)
        st = await pg.inner_text("#mol-table")
        check("blocked" in st and "Invalid SMILES" in st and st.count("done") >= 2, "batch table: 2 done + invalid isolated with reason")
        check(await pg.is_visible("#ranking .row"), "ranking visible")
        await pg.screenshot(path=f"{OUT}/j1.png")
        # table interaction: filter + open second molecule in one click
        await pg.click("#filters [data-f=done]")
        rows = await pg.locator("#mol-table tr.mrow").count()
        check(rows == 2, "filter 'Done' shows only done rows")
        await pg.click("#mol-table tr.mrow >> nth=1"); await pg.wait_for_timeout(1500)
        name = await pg.evaluate("window.__atomic.run.molecule.name")
        check(name == "glycerol", "table click opens the molecule")
        # 2. ranking click changes 3D + chart
        n = await pg.locator("#ranking .row").count()
        await pg.click("#ranking .row >> nth=2"); await pg.wait_for_timeout(500)
        check(await pg.evaluate("window.__atomic.sel") == 2, "ranking click selects form")
        sel_chart = await pg.evaluate("document.querySelectorAll('#chart g circle[fill=\"#6c4dff\"]').length")
        check(sel_chart == 1, "chart highlights selected form (synchronised)")
        await pg.click("#chart g[data-i='1']"); await pg.wait_for_timeout(300)
        check(await pg.evaluate("window.__atomic.sel") == 1 and await pg.evaluate("document.querySelector('#ranking .row.sel').dataset.i") == "1", "chart click selects form in list and viewer")
        # 3. the geometry displayed is the engine's: compare model coordinates with result
        same = await pg.evaluate("""()=>{const r=window.__atomic.run.result;const al=window.__atomic.aligned[window.__atomic.sel].coords_A;
            const at=V.getModel(0).selectedAtoms({});let m=0;for(let i=0;i<at.length;i++){m=Math.max(m,Math.abs(at[i].x-al[i][0]),Math.abs(at[i].y-al[i][1]),Math.abs(at[i].z-al[i][2]));}
            // internal distances equal engine geometry distances
            const c=r.conformers[window.__atomic.sel].coords_A;let d=0;for(let i=1;i<at.length;i++){const a=Math.hypot(at[i].x-at[0].x,at[i].y-at[0].y,at[i].z-at[0].z);const b=Math.hypot(c[i][0]-c[0][0],c[i][1]-c[0][1],c[i][2]-c[0][2]);d=Math.max(d,Math.abs(a-b));}
            return [m,d,at.length,c.length]}""")
        check(same[0] < 1e-3 and same[1] < 1e-3 and same[2] == same[3], f"3D atoms match engine geometry (max coord diff {same[0]:.1e}, max distance diff {same[1]:.1e})")
        # 4. hydrogens toggle
        await pg.click("#t-h"); await pg.wait_for_timeout(200)
        check(await pg.evaluate("window.__atomic.showH") is False, "hydrogens toggle")
        await pg.click("#t-h")
        # 5. unsupported question
        await pg.fill("#question", "predict the pKa")
        await pg.click("#btn-import"); await pg.fill("#imp-text", "CCO ethanol"); await pg.click("#imp-ok")
        await pg.press("#question", "Enter"); await pg.wait_for_timeout(1200)
        check("Outside what Atomic can answer" in await pg.inner_text("#answer"), "out-of-scope question explained")
        await pg.screenshot(path=f"{OUT}/j2.png")
        # 6. vibrations animation changes coordinates between frames
        await pg.fill("#question", "")
        await pg.click("#btn-import"); await pg.fill("#imp-text", "OCCO glycol"); await pg.check("#imp-vib"); await pg.click("#imp-ok")
        await pg.press("#question", "Enter")
        await pg.wait_for_function("window.__atomic.run && window.__atomic.run.status==='done' && window.__atomic.run.result && window.__atomic.run.result.vibrations && window.__atomic.run.result.vibrations.frequencies_cm1", timeout=120000)
        await pg.wait_for_timeout(1000)
        await pg.click("#prop-tabs [data-t=vib]"); await pg.click("#props tr.mrow >> nth=10"); await pg.wait_for_timeout(500)
        f = [await pg.evaluate("()=>{const a=V.getModel(0).selectedAtoms({});return a.slice(0,5).map(x=>[x.x,x.y,x.z])}") for _ in range(4) if not await pg.wait_for_timeout(110)]
        moved = any(abs(f[0][i][k] - f[j][i][k]) > 1e-3 for j in range(1, 4) for i in range(5) for k in range(3))
        check(moved, "vibration mode is animated (coordinates change between frames)")
        await pg.click("#prop-tabs [data-t=spec]"); await pg.wait_for_timeout(300)
        check(await pg.is_visible("#props svg path"), "IR-like spectrum drawn from computed frequencies")
        await pg.click("#prop-tabs [data-t=orb]"); await pg.wait_for_timeout(200)
        check("HOMO" in await pg.inner_text("#props"), "orbital energies shown")
        # 7. Method & files
        await pg.click("#btn-method"); await pg.click("#drawer-tabs [data-t=files]"); await pg.wait_for_timeout(500)
        await pg.click("#drawer-body a[data-f='engine.log']"); await pg.wait_for_timeout(400)
        check("GFN2-xTB" in await pg.inner_text("#file-view"), "raw engine.log viewable in Method & files")
        await pg.click("#drawer-close")
        # 8. share -> read-only exercise link in a fresh browser context
        pg.once("dialog", lambda d: asyncio.ensure_future(d.accept("Superpose forms 1 and 2 and explain the gap.")))
        await pg.click("#btn-share"); await pg.wait_for_selector("#toast:not([hidden])", timeout=5000)
        url = [t for t in (await pg.inner_text("#toast")).split() if "/s/shr_" in t][0]
        ctx2 = await b.new_context(viewport={"width": 1440, "height": 900})
        pg2 = await ctx2.new_page()
        await pg2.goto(url); await pg2.wait_for_function("window.__atomic.run && window.__atomic.run.status==='done'", timeout=20000)
        await pg2.wait_for_timeout(1200)
        check(not await pg2.is_visible("#ask") and not await pg2.is_visible("#btn-import") and not await pg2.is_visible("#btn-export"), "shared view is read-only (no ask/import/export)")
        check("Superpose forms 1 and 2" in await pg2.inner_text("#answer"), "exercise instruction shown")
        await pg2.click("#ranking .row >> nth=1"); await pg2.wait_for_timeout(300)
        check(await pg2.evaluate("window.__atomic.sel") == 1, "shared view is explorable")
        await pg2.screenshot(path=f"{OUT}/j3.png")
        # 9. tour replay
        await pg.click("#btn-tour"); await pg.wait_for_timeout(300)
        check(await pg.is_visible("#tour") and "Load an example" in await pg.inner_text("#tour"), "tour replayable")
        await pg.click("#tour-skip"); check(not await pg.is_visible("#tour"), "tour skippable")
        check(not errs, f"no console/page errors {errs[:3]}")
        await b.close()
    print("FAILED:", fails) if fails else print("ALL BROWSER CHECKS PASSED")
    sys.exit(1 if fails else 0)

asyncio.run(main())
