#!/bin/bash
#SBATCH --job-name=degrez_ychunk
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=02:00:00

# Chunk-size sweep of the blocked implicit y-sweep (IMPADENS_YCHUNK = grid lines
# per chunk) on the 3-D Degrez case (640 x 128 x 64, px = 5, pz = 4), plus one
# legacy run of the same length. Every run must give bitwise-identical restart
# files; the table at the end gives the time per step of each.
#
# Submit from ImPadeNS/cases/degrez_sbli:
#   sbatch ychunk_sweep.sbatch
#   CHUNKS="8 16 32" STEPS=40 sbatch ychunk_sweep.sbatch

set -u
module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
export OMP_NUM_THREADS=1
export I_MPI_PIN=1
export I_MPI_PIN_DOMAIN=core
export IMPADENS_XBATCH_ELEMS=${IMPADENS_XBATCH_ELEMS:-1}

HERE=$SLURM_SUBMIT_DIR
ROOT=$(cd "$HERE/../.." && pwd)
STEPS=${STEPS:-50}
CHUNKS=${CHUNKS:-"4 8 16 32 64 128"}
OUT=$HERE/ychunk_sweep
mkdir -p "$OUT"

runcase () {  # runcase <name> <exe> [chunk]
    local d=$OUT/$1
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px 5 --pz 4 --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    echo "== $1 ($(date +%T))"
    (cd "$d" && IMPADENS_YCHUNK=${3:-16} mpirun -np $SLURM_NTASKS "$2" > run_1.out 2>&1)
}

runcase legacy "$ROOT/solver_legacy/rome/codigo"
for nb in $CHUNKS; do
    runcase nb$nb "$ROOT/solver/rome/codigo" $nb
done

echo
for nb in $CHUNKS; do
    python3 "$HERE/../tools/compare_runs.py" "$OUT/legacy" "$OUT/nb$nb" | grep -E "s/step|speed-up per|rstfile"
    echo
done
date
