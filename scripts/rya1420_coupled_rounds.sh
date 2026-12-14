#!/bin/zsh
# RYA-1420 G6 coupled 3D SE for the O I 777 triplet: each round re-solves every column (warm start
# from the last round) with the line rates scaled by r = J-bar(3D)/J-bar(1.5D) of the last round,
# re-extracts the opacities, re-measures r through the cube, and traces the centre-to-limb A(O).
# Column (78,18) (base log tau 1.84 < 2, no 80-point solve) keeps its 1.5D populations.
# usage: rya1420_coupled_rounds.sh ROOT FIRST_ROUND LAST_ROUND   (ROOT holds rate_r0)
set -e
REPO=${0:A:h:h}; ROOT=$1; K0=$2; K1=$3
B=$HOME/codex/bride_mac_checks; POPS0=$B/rya1420-stagger-40x40-pops
cd $REPO; set -a; source config/hosts/mac.env; set +a
export PYTHONPATH=$REPO:$HOME/bride_rya1118 OMP_NUM_THREADS=1 CODEX_BRIDE_MALI_CAP_PLUGIN=$HOME/codex/bride_inputs/rya1282/mali-cap-plugin-v2
PY=$HOME/bride_rya1118/.venv/bin/python; VPY=$HOME/codex/venv/bin/python
TODO=$ROOT/columns.txt
[[ -f $ROOT/columns_all.txt ]] || python3 -c "print('\\n'.join(f'{x},{y}' for y in range(0,80,2) for x in range(0,80,2)))" > $ROOT/columns_all.txt
[[ -f $TODO ]] || python3 -c "print('\n'.join(f'{x},{y}' for y in range(0,80,2) for x in range(0,80,2) if (x,y)!=(78,18)))" > $TODO
for k in $(seq $K0 $K1); do
  prev=$((k-1)); PREV=$ROOT/pops_r$prev; [[ $k == 1 ]] && PREV=$POPS0
  P=$ROOT/pops_r$k; X=$ROOT/extract_r$k; J=$ROOT/jbar_r$k; T=$ROOT/trace_r$k; mkdir -p $P $X $J $T
  echo "$(date) round $k solve" >> $ROOT/rounds.log
  scripts/rya1420_lanes.sh $TODO 3 8 4 $P/lane $PY scripts/rya1282_stagger_disc_centre.py $P {L} {NL} --stride 2 --offset 0 --abundances 8.7 --warm-start $PREV --rate-scale $ROOT/rate_r$prev
  ln -sf $POPS0/x78_y18_A8.70.npz $P/x78_y18_A8.70.npz
  nf=$(cat $P/worker*.jsonl | grep -c FAILED || true); nd=$(ls $P/x*_A8.70.npz | wc -l)
  echo "$(date) round $k solved $nd files, $nf failed" >> $ROOT/rounds.log
  scripts/rya1420_lanes.sh $ROOT/columns_all.txt 3 10 4 $X/lane $PY scripts/rya1420_extract_opacity.py $P $X {L} {NL}
  echo "$(date) round $k extracted $(ls $X/x*_y*.npz | wc -l)" >> $ROOT/rounds.log
  TRACE_STRIDE=2 $VPY scripts/rya1420_jbar.py $X $J > $J/jbar.log 2>&1
  $VPY scripts/rya1420_rate_scale.py $J $ROOT/rate_r$k >> $ROOT/rounds.log
  $VPY scripts/rya1420_rate_scale.py compare $ROOT/rate_r$prev $ROOT/rate_r$k >> $ROOT/rounds.log
  TRACE_STRIDE=2 $VPY scripts/rya1420_trace_cube.py $X $T trace 8.6 8.7 8.8 > $T/trace.log 2>&1
  TRACE_STRIDE=2 $VPY scripts/rya1420_trace_cube.py $X $T analyse >> $ROOT/rounds.log 2>&1
  echo "$(date) round $k done" >> $ROOT/rounds.log
done
echo ALLDONE >> $ROOT/rounds.log
