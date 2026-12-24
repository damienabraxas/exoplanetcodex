#!/bin/zsh
# RYA-1420 G6: the 1.5D NLTE populations and 3D centre-to-limb trace on the snapshot's native 80 x 80
# columns (stride 1), to test whether the stride-2 (40 x 40) A(O) has converged in horizontal sampling.
# The stride-2 columns are a subset with the same solve and extraction, so their pops and opacity files
# (SEED_POPS, SEED_EXTRACT) are linked in and only the other columns are solved. A column whose base
# lies above log tau500 = +2 is solved on its native layers (--native-fallback). The trace runs in
# TRACE_CHUNKS wavelength pieces to fit the 80 x 80 cube in memory.
# usage: rya1420_native_res.sh ROOT     (logs to ROOT/run.log, ends with ALLDONE)
set -e
REPO=${0:A:h:h}; ROOT=$1
B=$HOME/codex/bride_mac_checks; SEED_POPS=$B/rya1420-stagger-40x40-pops; SEED_EXTRACT=$B/rya1420-extract
source $REPO/scripts/rya1420_env.sh
P=$ROOT/pops; X=$ROOT/extract; T=$ROOT/trace; mkdir -p $P $X $T
for f in $SEED_POPS/x*_y*_A8.70.npz; do ln -sf $f $P/; done
for f in $SEED_EXTRACT/x*_y*.npz; do ln -sf $f $X/; done
python3 -c "print('\n'.join(f'{x},{y}' for y in range(80) for x in range(80)))" > $ROOT/columns_all.txt
python3 -c "
import os; P='$P'
print('\n'.join(f'{x},{y}' for y in range(80) for x in range(80) if not os.path.exists(f'{P}/x{x:02d}_y{y:02d}_A8.70.npz')))" > $ROOT/solve_todo.txt
echo "$(date) solve $(wc -l < $ROOT/solve_todo.txt) columns" >> $ROOT/run.log
scripts/rya1420_lanes.sh $ROOT/solve_todo.txt 3 8 4 $P/lane $PY scripts/rya1282_stagger_disc_centre.py $P {L} {NL} --stride 1 --offset 0 --abundances 8.7 --native-fallback
nf=$(cat $P/worker*.jsonl | grep -c FAILED || true); nn=$(cat $P/worker*.jsonl | grep -c '"native"' || true)
echo "$(date) solved $(ls $P/x*_A8.70.npz | wc -l) files, $nf failed, $nn native-fallback" >> $ROOT/run.log
python3 -c "
import os; X='$X'
print('\n'.join(f'{x},{y}' for y in range(80) for x in range(80) if not os.path.exists(f'{X}/x{x:02d}_y{y:02d}.npz')))" > $ROOT/extract_todo.txt
scripts/rya1420_lanes.sh $ROOT/extract_todo.txt 3 10 4 $X/lane $PY scripts/rya1420_extract_opacity.py $P $X {L} {NL} --stride 1
echo "$(date) extracted $(ls $X/x*_y*.npz | wc -l)" >> $ROOT/run.log
TRACE_STRIDE=1 TRACE_CHUNKS=${TRACE_CHUNKS:-6} $VPY scripts/rya1420_trace_cube.py $X $T trace 8.6 8.7 8.8 > $T/trace.log 2>&1
TRACE_STRIDE=1 $VPY scripts/rya1420_trace_cube.py $X $T analyse >> $ROOT/run.log 2>&1
echo "$(date) done" >> $ROOT/run.log
echo ALLDONE >> $ROOT/run.log
