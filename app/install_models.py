"""Installs the ANI-2x machine-learned potential: PyTorch (CPU build when available), TorchANI, and the published
ANI-2x weights checked against a pinned SHA-256. Run: python -m app.install_models"""
import hashlib
import subprocess
import sys
import urllib.request

from .advanced import ANI_SHA256, ANI_URL, ani_weights


def pip(*args):
    return subprocess.run([sys.executable, "-m", "pip", "install", "--disable-pip-version-check", *args]).returncode


def main():
    try:
        import torch  # noqa: F401
        print("torch already installed", flush=True)
    except ImportError:
        print("installing torch (CPU build)", flush=True)
        if pip("torch", "--index-url", "https://download.pytorch.org/whl/cpu") != 0:
            print("CPU index unreachable, using PyPI (larger download)", flush=True)
            if pip("torch") != 0:
                print("torch install failed"); return 1
    if pip("torchani==2.15.1") != 0:
        print("torchani install failed"); return 1
    w = ani_weights()
    if w.exists() and hashlib.sha256(w.read_bytes()).hexdigest() == ANI_SHA256:
        print("ANI-2x weights already present and verified"); return 0
    w.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {ANI_URL}", flush=True)
    data = urllib.request.urlopen(ANI_URL, timeout=300).read()
    h = hashlib.sha256(data).hexdigest()
    if h != ANI_SHA256:
        print(f"checksum mismatch ({h}): refusing the weights"); return 1
    w.write_bytes(data)
    print("ANI-2x installed and verified"); return 0


if __name__ == "__main__":
    sys.exit(main())
