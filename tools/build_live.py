#!/usr/bin/env python3
"""Build demo/atomic-live.html: the full Atomic interface, computing in the browser.

Same page as the server serves, with the API answered by live_shim.js on top of the WebAssembly
engine instead of by FastAPI. Nothing is precomputed and nothing is replayed: what the tab cannot
compute is refused with a reason, exactly as the server refuses a missing engine.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
SCRIPT_BLOCK = ('<script src="/static/vendor/3Dmol-min.js"></script>\n'
                '<script src="/static/app.js"></script>\n'
                '<script src="/static/features.js"></script>\n'
                '<script src="/static/analyses.js"></script>\n'
                '<script src="/static/learn.js"></script>\n'
                '<script src="/static/i18n.js"></script>')


def esc(s: str) -> str:
    """A closing tag inside an inlined script would end the <script> element early."""
    return s.replace("</", "<\\/")


def main() -> None:
    html = (WEB / "index.html").read_text()
    html = html.replace('<link rel="stylesheet" href="/static/app.css">',
                        f"<style>{(WEB / 'app.css').read_text()}</style>")
    # local_engine.js first: the shim reads window.AtomicLocal while it is being defined.
    names = ["local_engine.js", "live_shim.js", "vendor/3Dmol-min.js",
             "app.js", "features.js", "analyses.js", "learn.js", "i18n.js"]
    scripts = "\n".join(f"<script>{esc((WEB / n).read_text())}</script>" for n in names)
    html = html.replace(SCRIPT_BLOCK, scripts)
    assert "AtomicLocal" in html and "/static/" not in html.replace("/static/vendor", ""), "assembly failed"
    out = ROOT / "demo" / "atomic-live.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(html)
    print(f"wrote {out} ({len(html) / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
