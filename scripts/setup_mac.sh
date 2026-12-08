#!/bin/bash
# Set up the MycoView placement tool on an Apple Silicon Mac (tested target: Mac Studio).
# Everything goes into one folder (default ~/mycoview); nothing is installed system-wide.
# Safe to run again: finished steps are skipped.
#
#   bash setup_mac.sh            # set up
#   bash setup_mac.sh --check    # only run the checks at the end
set -euo pipefail

ROOT="${MYCOVIEW_HOME:-$HOME/mycoview}"
REPO="$ROOT/mycoview-placement"
MAMBA="$ROOT/bin/micromamba"
export MAMBA_ROOT_PREFIX="$ROOT/mamba"
ENV="$MAMBA_ROOT_PREFIX/envs/mycoview"
MPTP_TAG=v0.2.4
ASAP_COMMIT=7cd38ba422513ee4ab0f4b4672a661edee89dd45

say() { printf '\n== %s\n' "$*"; }

check() {
  say "Checks"
  export PATH="$ENV/bin:$PATH"
  for p in mafft trimal iqtree3 raxml-ng epa-ng gappa ITSx hmmscan mptp asap; do
    if command -v "$p" >/dev/null; then echo "ok   $p"; else echo "MISSING $p"; fi
  done
  (cd "$REPO" && python -m pytest -q tests | tail -1)
  mycoview-placement version
  echo
  echo "Quick full check (under a minute): three demo sequences through the whole verdict."
  echo "  cd $REPO && PATH=$ENV/bin:\$PATH mycoview-placement run tests/data/worker_demo.fasta --genus Clitocybula --out /tmp/mycoview-demo"
  echo
  echo "Next, to collect jobs from mycoview.com: bash $REPO/scripts/install_worker_mac.sh (see docs/worker.md)."
}

if [[ "${1:-}" == "--check" ]]; then check; exit 0; fi

[[ "$(uname -s)" == Darwin && "$(uname -m)" == arm64 ]] || { echo "This script is for Apple Silicon Macs."; exit 1; }

say "1. Apple's command line tools (C compiler, git)"
if ! xcode-select -p >/dev/null 2>&1; then
  xcode-select --install || true
  echo "A window opened to install Apple's command line tools. Finish it, then run this script again."
  exit 1
fi

mkdir -p "$ROOT/bin" "$ROOT/src"

say "2. micromamba (installs the bioinformatics programs into $ROOT)"
if [[ ! -x "$MAMBA" ]]; then
  curl -fsSL https://micro.mamba.pm/api/micromamba/osx-arm64/latest | tar -xj -C "$ROOT" bin/micromamba
fi
"$MAMBA" --version

say "3. The code"
if [[ ! -d "$REPO/.git" ]]; then
  git clone https://github.com/donnbialik/mycoview-placement.git "$REPO"
else
  git -C "$REPO" pull --ff-only
fi

say "4. Programs at the pinned versions (several minutes the first time)"
if [[ ! -d "$ENV" ]]; then
  "$MAMBA" create -y -f "$REPO/docker/environment-macos.yml"
fi
export PATH="$ENV/bin:$PATH"

say "5. mPTP $MPTP_TAG, built from source (no Mac package exists)"
if [[ ! -x "$ENV/bin/mptp" ]]; then
  rm -rf "$ROOT/src/mptp"
  git clone --depth 1 --branch "$MPTP_TAG" https://github.com/Pas-Kapli/mptp.git "$ROOT/src/mptp"
  (cd "$ROOT/src/mptp" && ./autogen.sh && ./configure --prefix="$ENV" \
     CPPFLAGS="-I$ENV/include" LDFLAGS="-L$ENV/lib -Wl,-rpath,$ENV/lib" && make && make install)
fi
mptp --version | head -1

say "6. ASAP, built from the iTaxoTools source at commit ${ASAP_COMMIT:0:7}"
if [[ ! -x "$ENV/bin/asap" ]]; then
  d="$ROOT/src/asap"; mkdir -p "$d"
  for f in oldfns.c oldfns.h asap.c asap.h asap_common.c asap_core.c asap_core.h gdtosvg.c gdtosvg.h draw.c; do
    curl -fsSL -o "$d/$f" "https://raw.githubusercontent.com/iTaxoTools/ASAPy/$ASAP_COMMIT/src/asap/$f"
  done
  # the licence sits at the top of the ASAPy repository, not next to the C files
  curl -fsSL -o "$d/LICENSE.txt" "https://raw.githubusercontent.com/iTaxoTools/ASAPy/$ASAP_COMMIT/LICENSE.txt"
  : > "$d/wrapio.h"   # the Python-output header, emptied for the command-line build (no other change)
  (cd "$d" && cc -O3 -o "$ENV/bin/asap" oldfns.c asap.c asap_common.c asap_core.c gdtosvg.c draw.c -lm)
fi

say "7. The MycoView package"
python -m pip install -q -e "$REPO[dev]"

check
echo
echo "Done. Programs and code are in $ROOT."
