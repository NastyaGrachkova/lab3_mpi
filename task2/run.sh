#!/bin/bash
PROCS=${PROCS:-"1 4 9 16"}
SIZES=${SIZES:-"480 960 1440 1920"}   # делятся на 1, 2, 3, 4
RUNS=${RUNS:-3}
MPIRUN=${MPIRUN:-"mpiexec --oversubscribe"}

mpicc -O2 -o cannon cannon.c -lm || exit 1
echo "p,n,time" > results.csv
for n in $SIZES; do
  for p in $PROCS; do
    best=""
    for r in $(seq $RUNS); do
      t=$($MPIRUN -n $p ./cannon $n | awk '{print $3}')
      if [ -z "$best" ] || awk "BEGIN{exit !($t < $best)}"; then best=$t; fi
    done
    echo "$p,$n,$best" | tee -a results.csv
  done
done
