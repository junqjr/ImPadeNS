#!/bin/bash
#SBATCH --job-name=degrez_malloc
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=01:00:00

# Do the arrays allocated and freed in every call (fluxevaluate and others) cost
# page faults? Runs the optimised solver on the 3-D Degrez case (640 x 128 x 64,
# px = 5, pz = 4) twice:
#   default   malloc as usual
#   keepmem   glibc told never to give memory back to the system
#             (MALLOC_MMAP_MAX_=0, large MALLOC_TRIM_THRESHOLD_), so freed
#             arrays are reused without new page faults
# and reports, per run, CPU user/system time, page faults against peak memory
# and time per step; both runs must be bitwise identical (no code change).
# If keepmem has far fewer faults and is faster, keeping the temporaries
# allocated between calls is worth doing; if not, it is not.
#
# Submit from ImPadeNS/cases/degrez_sbli:
#   sbatch malloc_check.sbatch          (STEPS=30 sbatch ... for a longer run)

set -u
module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
export OMP_NUM_THREADS=1
export I_MPI_PIN=1
export I_MPI_PIN_DOMAIN=core
export IMPADENS_XBATCH_ELEMS=${IMPADENS_XBATCH_ELEMS:-1}
export IMPADENS_YCHUNK=${IMPADENS_YCHUNK:-32}

HERE=$SLURM_SUBMIT_DIR
ROOT=$(cd "$HERE/../.." && pwd)
TOOLS=$ROOT/cases/tools
STEPS=${STEPS:-30}
OUT=$HERE/malloc_check
mkdir -p "$OUT"

runcase () {  # runcase <name> [VAR=value ...]
    local d=$OUT/$1; shift
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px 5 --pz 4 --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    echo "== $(basename $d) ($(date +%T)) $*"
    (cd "$d" && env "$@" mpirun -np $SLURM_NTASKS \
        python3 "$TOOLS/rusage_wrap.py" "$d/rusage" "$ROOT/solver/rome/codigo" > run_1.out 2>&1) || {
        echo "solver failed in $d; last lines of run_1.out:"; tail -15 "$d/run_1.out"; exit 1; }
}

runcase default
runcase keepmem MALLOC_MMAP_MAX_=0 MALLOC_TRIM_THRESHOLD_=1000000000000

echo
for v in default keepmem; do
    echo "$v: $(python3 "$TOOLS/rusage_wrap.py" --sum "$OUT/$v/rusage")"
done
echo
python3 "$TOOLS/compare_runs.py" "$OUT/default" "$OUT/keepmem" | grep -E "s/step|speed-up per|rstfile"
date
