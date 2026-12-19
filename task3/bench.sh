#!/bin/bash
cd "$(dirname "$0")"
set -e

if command -v mpiexec >/dev/null 2>&1; then
  MPIEXEC=mpiexec
else
  MPIROOT="${MPIROOT:-/tmp/mpi-root}"
  export OPAL_PREFIX="$MPIROOT/usr"
  export PATH="$MPIROOT/usr/bin:$PATH"
  export LD_LIBRARY_PATH="$MPIROOT/usr/lib/x86_64-linux-gnu:$MPIROOT/usr/lib/x86_64-linux-gnu/openmpi/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  export OMPI_MCA_mca_base_component_show_load_errors=0
  export OMPI_MCA_btl=^openib,ofi
  export OMPI_MCA_pml=^ucx
  export OMPI_MCA_mtl=^ofi
  MPIEXEC=mpiexec.openmpi
fi

make -s
mkdir -p results inputs

DT=0.01
REPEATS="${REPEATS:-5}"

if [ ! -f inputs/n_1000.txt ]; then
  ./gen_input 1000 inputs/n_1000.txt
fi
if [ ! -f inputs/n_5000.txt ]; then
  ./gen_input 5000 inputs/n_5000.txt
fi

run_case() {
  local n="$1" t_end="$2" input="$3" out="$4"
  echo "n,p,time" > "$out"
  for p in 1 2 4 6; do
    best=""
    for r in $(seq 1 "$REPEATS"); do
      t=$($MPIEXEC -n "$p" ./nbody "$t_end" "$input" "$DT" /tmp/nbody_bench.csv 2>/dev/null | awk '/Elapsed/ {print $2}')
      if [ -z "$best" ] || awk "BEGIN {exit !($t < $best)}"; then
        best="$t"
      fi
    done
    echo "$n,$p,$best" | tee -a "$out"
  done
}

run_case 1000 1.0 inputs/n_1000.txt results/nbody_1000.csv
run_case 5000 0.2 inputs/n_5000.txt results/nbody_5000.csv
