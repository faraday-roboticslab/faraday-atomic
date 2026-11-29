#!/usr/bin/env bash
# Installs Psi4 (open source, BSD-3) next to the project with micromamba, which install_crest.sh already bootstraps.
# Non-fatal: Atomic runs without it. Set PSI4_PATH to point at your own install instead.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$ROOT/.engines"; LOG="${ATOMIC_DATA_DIR:-$ROOT/data}/psi4_install.log"
mkdir -p "$DEST/bin" "$(dirname "$LOG")"
say() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }
if [ -x "$DEST/psi4/bin/psi4" ]; then say "already installed"; exit 0; fi
command -v psi4 >/dev/null 2>&1 && { say "psi4 found in PATH"; exit 0; }
CM="$(command -v micromamba || command -v mamba || command -v conda || true)"
[ -z "$CM" ] && [ -x "$DEST/bin/micromamba" ] && CM="$DEST/bin/micromamba"
if [ -z "$CM" ]; then
  say "no conda or micromamba: run tools/install_crest.sh first, it bootstraps one"; exit 0
fi
export MAMBA_ROOT_PREFIX="$DEST/mamba"
say "installing psi4 and its dispersion correction from conda-forge"
if "$CM" create -y -q -p "$DEST/psi4" -c conda-forge --override-channels psi4 dftd3-python simple-dftd3 >>"$LOG" 2>&1 \
   && [ -x "$DEST/psi4/bin/psi4" ]; then
  say "installed $DEST/psi4/bin/psi4"
else
  say "install failed (see the log above)"
fi
exit 0
