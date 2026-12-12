#!/bin/zsh
export PATH=$HOME/mycoview/mamba/envs/mycoview/bin:$PATH
cd $HOME/tmp/pluteus-wt
echo "BENCH START $(date -u +%FT%TZ) at $(git rev-parse --short HEAD)"; t0=$(date +%s)
python scripts/add_genus.py --genus pluteus --from benchmark --threads 1 --jobs 3 --asap $HOME/mycoview/mamba/envs/mycoview/bin/asap || { echo "BENCH FAILED rc=$?"; exit 1; }
echo "BENCH END $(date -u +%FT%TZ) wall_s=$(( $(date +%s)-t0 ))"; echo ALLDONE
