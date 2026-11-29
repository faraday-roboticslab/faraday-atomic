#!/usr/bin/env bash
# Installs CREST next to the project (./.engines/bin/crest). Non-fatal by design: Atomic runs without it.
# Routes, in order:
#   1) already available (CREST_PATH, PATH, ./.engines/bin)
#   2) an existing mamba / micromamba / conda  -> conda-forge "crest" (brings xtb and all libraries)
#   3) no conda at all -> bootstrap a private micromamba from conda-forge, then route 2
#   4) official GitHub release binary (API, then the pinned v3.0.2 asset if the API is rate-limited)
# Env: ATOMIC_AUTO_CREST=0 disables; CREST_SHA256=<hash> pins the release archive; DRY_RUN=1 prints the plan only.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$ROOT/.engines"; BIN="$DEST/bin"; LOG="${ATOMIC_DATA_DIR:-$ROOT/data}/crest_install.log"
CREST_PIN="${CREST_PIN:-v3.0.2}"
MM_PIN="${MICROMAMBA_PIN:-2.10.0-0}"
mkdir -p "$BIN" "$(dirname "$LOG")"
say() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$LOG"; }
check() {  # $1 = crest binary. Success only if it really starts.
  if "$1" --version >>"$LOG" 2>&1 || "$1" --help >/dev/null 2>&1; then say "crest runs: $1"; return 0; fi
  say "binary present but did not start: $1"; return 1
}
[ "${ATOMIC_AUTO_CREST:-1}" = "0" ] && { say "auto-install disabled (ATOMIC_AUTO_CREST=0)"; exit 0; }
if [ -n "${CREST_PATH:-}" ] && [ -x "$CREST_PATH" ]; then say "CREST_PATH ok: $CREST_PATH"; exit 0; fi
if command -v crest >/dev/null 2>&1; then say "crest found in PATH: $(command -v crest)"; exit 0; fi
if [ -x "$BIN/crest" ] && check "$BIN/crest"; then exit 0; fi

case "$(uname -s)-$(uname -m)" in
  Linux-x86_64) SUBDIR=linux-64 ;; Linux-aarch64) SUBDIR=linux-aarch64 ;;
  Darwin-arm64) SUBDIR=osx-arm64 ;; Darwin-x86_64) SUBDIR=osx-64 ;; *) SUBDIR=unknown ;;
esac
say "CREST not found, installing (platform $SUBDIR)"
if [ "${DRY_RUN:-0}" = "1" ]; then
  say "dry run: conda-forge (existing conda or bootstrapped micromamba $MM_PIN), then GitHub release $CREST_PIN"; exit 0
fi
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT

conda_route() {  # $1 = conda-like executable
  say "conda-forge route: $1 create -p $DEST/env -c conda-forge crest"
  export MAMBA_ROOT_PREFIX="$DEST/mamba"
  if "$1" create -y -q -p "$DEST/env" -c conda-forge --override-channels crest >>"$LOG" 2>&1 \
     && [ -x "$DEST/env/bin/crest" ] && check "$DEST/env/bin/crest"; then
    ln -sf "$DEST/env/bin/crest" "$BIN/crest"
    [ -x "$DEST/env/bin/xtb" ] && ln -sf "$DEST/env/bin/xtb" "$BIN/xtb"
    say "installed via conda-forge"; return 0
  fi
  say "conda-forge route failed (see log)"; return 1
}

# 2) existing conda
CM="$(command -v mamba || command -v micromamba || command -v conda || true)"
[ -z "$CM" ] && [ -x "$BIN/micromamba" ] && CM="$BIN/micromamba"
if [ -n "$CM" ] && conda_route "$CM"; then exit 0; fi

# 3) bootstrap micromamba (a single static binary published on conda-forge)
if [ -z "$CM" ] && [ "$SUBDIR" != unknown ]; then
  for U in "https://micro.mamba.pm/api/micromamba/$SUBDIR/latest" \
           "https://conda.anaconda.org/conda-forge/$SUBDIR/micromamba-$MM_PIN.tar.bz2"; do
    say "fetching micromamba: $U"
    if curl -fsSL -m 120 -o "$TMP/mm.tar.bz2" "$U" >>"$LOG" 2>&1 && mkdir -p "$TMP/mm" \
       && tar -xjf "$TMP/mm.tar.bz2" -C "$TMP/mm" bin/micromamba >>"$LOG" 2>&1; then
      install -m 0755 "$TMP/mm/bin/micromamba" "$BIN/micromamba"; say "micromamba ready"; break
    fi
  done
  if [ -x "$BIN/micromamba" ] && conda_route "$BIN/micromamba"; then exit 0; fi
fi

# 4) GitHub release (Linux x86-64 builds only)
if [ "$SUBDIR" != linux-64 ]; then
  say "no official CREST release binary for $SUBDIR; install conda (or micromamba) and re-run. CREST stays unavailable."; exit 0
fi
JSON="$(curl -fsSL -m 30 https://api.github.com/repos/crest-lab/crest/releases/latest 2>>"$LOG")" || JSON=""
URL=""
if [ -n "$JSON" ]; then
  URL="$(printf '%s' "$JSON" | python3 -c "import json,sys;d=json.load(sys.stdin);print(next((a['browser_download_url'] for a in d.get('assets',[]) if 'ubuntu' in a['name'] and 'gnu' in a['name'] and a['name'].endswith(('.tar.xz','.tar.gz'))),''))" 2>/dev/null || true)"
fi
[ -z "$URL" ] && URL="https://github.com/crest-lab/crest/releases/download/$CREST_PIN/crest-gnu-12-ubuntu-latest.tar.xz" \
  && say "GitHub API gave no asset, using pinned $CREST_PIN"
say "downloading $URL"
curl -fsSL -m 300 -o "$TMP/crest.tar" "$URL" >>"$LOG" 2>&1 || { say "download failed. CREST stays unavailable; set CREST_PATH to use your own."; exit 0; }
SUM="$(sha256sum "$TMP/crest.tar" | cut -d' ' -f1)"; say "sha256 $SUM"
if [ -n "${CREST_SHA256:-}" ] && [ "$SUM" != "$CREST_SHA256" ]; then say "checksum mismatch: refusing to install"; exit 0; fi
mkdir -p "$TMP/x" && tar -xf "$TMP/crest.tar" -C "$TMP/x" >>"$LOG" 2>&1 || { say "extract failed"; exit 0; }
F="$(find "$TMP/x" -type f -name crest | head -1)"
[ -n "$F" ] || { say "no crest binary in archive"; exit 0; }
install -m 0755 "$F" "$BIN/crest" && say "installed $BIN/crest"
check "$BIN/crest" || say "missing system libraries? Try the conda-forge route (install micromamba) instead."
exit 0
