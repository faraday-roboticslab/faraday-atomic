#!/usr/bin/env bash
# Installs the free energy environment (.engines/fep): OpenMM, OpenFF, openmmforcefields, openmmtools, pymbar,
# PDBFixer and the NAGL charge model. About 4 GB. Needs the micromamba that tools/install_crest.sh bootstraps.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$ROOT/.engines"; LOG="${ATOMIC_DATA_DIR:-$ROOT/data}/fep_install.log"
mkdir -p "$DEST/bin" "$(dirname "$LOG")"
say() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }
[ -x "$DEST/fep/bin/python" ] && { say "already installed"; exit 0; }
CM="$(command -v micromamba || command -v mamba || command -v conda || true)"
[ -z "$CM" ] && [ -x "$DEST/bin/micromamba" ] && CM="$DEST/bin/micromamba"
[ -z "$CM" ] && { say "no conda or micromamba: run tools/install_crest.sh first, it bootstraps one"; exit 0; }
export MAMBA_ROOT_PREFIX="$DEST/mamba"
say "installing the free energy stack from conda-forge (about 4 GB, this takes a while)"
if "$CM" create -y -q -p "$DEST/fep" -c conda-forge --override-channels python=3.12 openmm openmmforcefields \
     openff-toolkit openmmtools pymbar pdbfixer mdtraj openff-nagl openff-nagl-models >>"$LOG" 2>&1 \
   && [ -x "$DEST/fep/bin/python" ]; then
  say "installed $DEST/fep"
  "$DEST/fep/bin/python" -c "import openmm,openmmtools,pymbar;print('check ok',openmm.__version__)" >>"$LOG" 2>&1 \
    && say "verified" || say "installed but the import check failed (see log)"
else
  say "install failed (see the log above)"
fi
exit 0
