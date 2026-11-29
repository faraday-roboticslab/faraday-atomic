#!/usr/bin/env bash
# Downloads the ESMFold weights (facebook/esmfold_v1, about 2.6 GB) into .engines/esmfold.
# Needs outbound access to huggingface.co. Non-fatal: Atomic runs without protein folding.
# Already have the weights? Set ATOMIC_ESMFOLD_DIR to the folder instead of running this.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="${ATOMIC_ESMFOLD_DIR:-$ROOT/.engines/esmfold}"
LOG="${ATOMIC_DATA_DIR:-$ROOT/data}/esmfold_install.log"
mkdir -p "$DEST" "$(dirname "$LOG")"
say() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }
[ -f "$DEST/config.json" ] && { say "weights already in $DEST"; exit 0; }
python3 - "$DEST" >>"$LOG" 2>&1 <<'PY'
import sys
try:
    from transformers import AutoTokenizer, EsmForProteinFolding
except ImportError:
    print("transformers is not installed: pip install transformers accelerate"); sys.exit(0)
d = sys.argv[1]
print("downloading facebook/esmfold_v1 ...", flush=True)
AutoTokenizer.from_pretrained("facebook/esmfold_v1").save_pretrained(d)
EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True).save_pretrained(d)
print("saved to", d)
PY
if [ -f "$DEST/config.json" ]; then say "ESMFold ready in $DEST"; else say "download failed (see log). huggingface.co must be reachable."; fi
exit 0
