#!/bin/zsh
# RYA-1420: run a per-column command over a column list in memory-safe batches (the 12-09 Mac
# panic: long-lived Lightweaver workers leak memory). Each batch is a fresh process; NL lanes run
# in parallel; a batch waits while free memory < MINGB. In CMD, {L} and {NL} are replaced by the
# lane and the lane count; the batch is appended as --columns ix,iy ... (each column repeated NL
# times so that the script's own worker split cols[L::NL] gives this lane exactly its batch).
# usage: rya1420_lanes.sh TODO_FILE NL BATCH MINGB LOGPREFIX CMD...
TODO=$1; NL=$2; B=$3; MINGB=$4; LOG=$5; shift 5; CMD=("$@")
freegb() { vm_stat | awk '/Pages free/{f=$3}/Pages inactive/{i=$3}/Pages speculative/{s=$3}END{printf "%d", (f+i+s)*16384/1e9}'; }
lane() {
  local L=$1; local -a mine; mine=($(awk -v L=$L -v N=$NL 'NR%N==L' $TODO)); local i=1
  local -a cmd; cmd=(${CMD//\{L\}/$L}); cmd=(${cmd//\{NL\}/$NL})
  while (( i <= ${#mine} )); do
    while (( $(freegb) < MINGB )); do sleep 30; done
    local -a batch padded; batch=(${mine[@]:$((i-1)):$B}); padded=()
    for c in $batch; do for k in $(seq 1 $NL); do padded+=($c); done; done
    nice -n 10 $cmd --columns $padded >> ${LOG}$L.log 2>&1
    i=$((i+B))
  done
}
for L in $(seq 0 $((NL-1))); do lane $L & done
wait
