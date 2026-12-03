#!/bin/bash
# ---------------------------------------------------------------------------
# Run the NACA0012 case with two builds of ImPadeNS and compare them.
#
#   LEGACY=/path/to/legacy/codigo OPT=/path/to/optimized/codigo \
#   MPIRUN="ccc_mprun" ./run_compare.sh [generator options]
#
# MPIRUN is the launcher used for both runs (ccc_mprun on Irene, srun on a
# SLURM machine, "mpirun -np N" elsewhere). It is called inside a job that
# already has px*pz MPI tasks allocated.
# Any extra arguments are passed to the case generator, which is
# make_naca0012_case.py (single O-grid) by default, or
# make_naca0012_overset.py (O-grid + H-grid) with GEN=overset.
# ---------------------------------------------------------------------------
set -euo pipefail

: "${LEGACY:?set LEGACY to the legacy executable}"
: "${OPT:?set OPT to the optimized executable}"
: "${MPIRUN:=mpirun}"
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="${WORK_DIR:-$PWD/naca0012_compare}"

case "${GEN:-single}" in
    overset) gen="$HERE/make_naca0012_overset.py" ;;
    *)       gen="$HERE/make_naca0012_case.py" ;;
esac
python3 "$gen" -o "$WORK/case" "$@"

for v in legacy opt; do
    exe=$LEGACY; [ "$v" = opt ] && exe=$OPT
    rm -rf "$WORK/$v"; cp -r "$WORK/case" "$WORK/$v"
    ( cd "$WORK/$v" && $MPIRUN "$exe" > log.txt 2>&1 )
    t=$(grep 'Total wall time' "$WORK/$v/log.txt" | awk '{print $NF}')
    n=$(grep -c 'Iteration =' "$WORK/$v/log.txt" || true)
    echo "$v: $n time steps, solver wall time $t s"
    echo "$t" > "$WORK/$v/walltime.txt"
done

python3 "$HERE/compare_restart.py" "$WORK/legacy/rstfile.000" "$WORK/opt/rstfile.000"
python3 - "$WORK" <<'EOF'
import sys
w = sys.argv[1]
tl = float(open(f"{w}/legacy/walltime.txt").read())
to = float(open(f"{w}/opt/walltime.txt").read())
print(f"speedup (legacy / optimized wall time): {tl/to:.2f}")
EOF
