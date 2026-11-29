#!/usr/bin/env bash
# One command: ./start.sh   ->  http://127.0.0.1:8000
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
if [ ! -d .venv ]; then
  "$PY" -m venv .venv
  .venv/bin/pip install --quiet --upgrade pip
  .venv/bin/pip install --quiet -r requirements.txt
fi
export ATOMIC_DATA_DIR="${ATOMIC_DATA_DIR:-$(pwd)/data}"
# CREST (optional search engine): tries to install it once, never blocks the start
if [ "${ATOMIC_AUTO_CREST:-1}" != "0" ] && [ ! -x .engines/bin/crest ] && ! command -v crest >/dev/null 2>&1; then
  ./tools/install_crest.sh || true
fi
exec .venv/bin/python -m uvicorn app.main:app --host "${HOST:-127.0.0.1}" --port "${PORT:-8000}"
