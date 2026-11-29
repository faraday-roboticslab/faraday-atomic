#!/usr/bin/env python3
"""Assemble demo/artifact/: the full interface plus the engine, for publishing as one artifact.

A published artifact may load scripts from a CDN but its sandbox blocks fetch to any other host,
and every WebAssembly binary arrives by fetch. So the engine travels with the page instead:
index.html sets window.ATOMIC_ASSETS to ./engine and the files sit beside it.
"""
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "demo" / "artifact"
NODE = Path("/tmp/wasmtest/node_modules")
OCC = Path("/tmp/occ/package/dist")

# The host refuses a file over 20 MiB and the engine's binary is 24.5 MB, so it travels in pieces
# that the page joins back before Emscripten sees them. It also serves only known extensions, so
# the pieces and the basis-set data carry .wasm names; both are read with fetch, which does not
# care what content type they arrive as.
WASM_PARTS = 2
MAX_BYTES = 20 * 1048576

ASSETS = [
    (OCC / "index.browser.js", "engine/occjs/index.browser.js"),
    (OCC / "occjs.data", "engine/occjs/occjs.data.wasm"),
    (NODE / "@rdkit/rdkit/dist/RDKit_minimal.js", "engine/RDKit_minimal.js"),
    (NODE / "@rdkit/rdkit/dist/RDKit_minimal.wasm", "engine/RDKit_minimal.wasm"),
    (NODE / "openchemlib/dist/openchemlib.js", "engine/openchemlib.js"),
    (NODE / "openchemlib/dist/resources.json", "engine/resources.json"),
]


def main() -> None:
    html = (ROOT / "demo" / "atomic-live.html").read_text()
    # Before any script of the page: the engine reads it while its own module body runs.
    html = html.replace("<head>", '<head>\n<script>window.ATOMIC_ASSETS = "./engine";'
                        f'window.ATOMIC_WASM_PARTS = {WASM_PARTS};</script>', 1)
    assert "ATOMIC_ASSETS" in html, "the asset base was not injected"

    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    (OUT / "index.html").write_text(html)

    total = len(html)
    binary = (OCC / "occjs.wasm").read_bytes()
    step = -(-len(binary) // WASM_PARTS)
    for i in range(WASM_PARTS):
        piece = binary[i * step:(i + 1) * step]
        assert len(piece) <= MAX_BYTES, f"part {i} is {len(piece)} bytes, over the host's limit"
        dst = OUT / "engine" / "occjs" / f"occjs.part{i}.wasm"
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(piece)
        total += len(piece)
        print(f"  {len(piece) / 1048576:6.1f} MB  engine/occjs/occjs.part{i}.wasm")

    for src, rel in ASSETS:
        if not src.exists():
            raise SystemExit(f"missing {src}: fetch the packages first")
        dst = OUT / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        assert dst.stat().st_size <= MAX_BYTES, f"{rel} is over the host's 20 MiB limit"
        total += dst.stat().st_size
        print(f"  {dst.stat().st_size / 1048576:6.1f} MB  {rel}")
    print(f"  {total / 1048576:6.1f} MB  total")
    if total > 60 * 1048576:
        raise SystemExit("over the 64 MB publish limit")


if __name__ == "__main__":
    main()
