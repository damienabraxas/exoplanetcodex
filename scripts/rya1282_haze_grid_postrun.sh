#!/bin/zsh
# RYA-1282 haze grid post-run (Mac). Runs from the post-run worktree, never the launch worktree.
# retry1 = radiation Ng off + 2000 J iterations; retry2 = population Ng off too (v1 recovery presets).
set -e
cd ~/codex/rya1282-postrun
set -a; source config/hosts/mac.env; set +a
export PYTHONPATH=$PWD OMP_NUM_THREADS=1
PY=/Users/ryanschmitt/bride_rya1118/.venv/bin/python
M=$HOME/codex/bride_mac_checks; BASE=$M/rya1282-o-grid-bride-haze-v1
AUX=$HOME/codex/bride_inputs/rya1282/gerber_o_aux/auxData_O_MARCS_May-21-2021.txt
HAZE=$HOME/codex/bride_inputs/rya1282/vald_haze_union_v1.npz
R="scripts/rya1282_o_departure_grid.py"
echo "$(date +%T) postrun start at $(git rev-parse --short HEAD)"
$PY $R audit --out $BASE --aux $AUX > $BASE/audit.json
nfail=$($PY -c "import json;print(sum(map(len,json.load(open('$BASE/audit.json'))['failed'].values())))")
echo "$(date +%T) base failed nodes: $nfail"
caffeinate -i nice -n 10 $PY $R run --engine bride --out $BASE-retry1 --retry-from $BASE --aux $AUX --workers 3 --min-free-gb 3.0 \
  --no-radiation-ng --radiation-maxiter 2000 --seconds 1200 --haze-lines $HAZE
$PY $R audit --out $BASE-retry1 --aux $AUX > $BASE-retry1/audit.json
n1=$($PY -c "import json;print(sum(map(len,json.load(open('$BASE-retry1/audit.json'))['failed'].values())))")
echo "$(date +%T) after retry1: $n1"
RETRIES=(--retry $BASE-retry1)
if [ "$n1" -gt 0 ]; then
  caffeinate -i nice -n 10 $PY $R run --engine bride --out $BASE-retry2 --retry-from $BASE-retry1 --aux $AUX --workers 3 --min-free-gb 3.0 \
    --no-radiation-ng --no-population-ng --radiation-maxiter 2000 --seconds 1200 --haze-lines $HAZE
  RETRIES+=(--retry $BASE-retry2)
fi
$PY $R merge --base $BASE ${RETRIES[@]} --out $M/rya1282-o-grid-bride-haze-final/npz --aux $AUX
$PY scripts/rya1282_haze_grid_assemble.py $M/rya1282-o-grid-bride-haze-final | tee $M/rya1282-o-grid-bride-haze-final/assemble.json
$PY scripts/rya1282_bride_vs_amarsi_triplet.py --npz haze=$M/rya1282-o-grid-bride-haze-final/npz \
  --npz v1=$M/rya1282-grid-completion/final-recovery/npz \
  --reference $M/rya1282-grid-completion/amarsi_triplet.jsonl --out $M/rya1282-o-grid-bride-haze-final > /dev/null
echo "$(date +%T) postrun done"
