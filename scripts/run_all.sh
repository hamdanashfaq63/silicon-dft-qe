#!/bin/bash
# Reruns every calculation in run/ and copies the results to outputs/.
# Usage: bash scripts/run_all.sh [number of MPI processes]
set -euo pipefail
cd "$(dirname "$0")/.."
RUN="mpirun -np ${1:-2}"
UPF=Si.pbe-n-rrkjus_psl.1.0.0.UPF
[ -f "pseudo/$UPF" ] || { echo "Put $UPF in pseudo/ first, see pseudo/README.md"; exit 1; }

mkdir -p run/convergence outputs/convergence
cp inputs/*.in "pseudo/$UPF" run/
cp inputs/convergence/*.in run/convergence/
cd run

for f in convergence/*.in; do $RUN pw.x -in "$f" > "${f%.in}.out"; done
$RUN pw.x    -in si.vc-relax.in > si.vc-relax.out
# The next three pw.x inputs use the relaxed value celldm(1) = 10.334826 bohr.
$RUN pw.x    -in si.scf.in      > si.scf.out
$RUN pw.x    -in si.nscf-dos.in > si.nscf-dos.out
$RUN dos.x   -in si.dos.in      > si.dos.out        # must run before the bands step
$RUN pw.x    -in si.bands.in    > si.bands.out
$RUN bands.x -in si.bands-pp.in > si.bands-pp.out

unfinished=$(grep -L "JOB DONE" convergence/*.out si.*.out || true)
[ -z "$unfinished" ] || { echo "Did not finish: $unfinished"; exit 1; }

cp convergence/*.out ../outputs/convergence/
cp si.*.out si.dos.dat si.bands.dat ../outputs/
cd ..
python3 scripts/plot_silicon.py
