#!/bin/bash
#SBATCH --job-name=degrez_vtune
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=01:30:00

# VTune hotspot profile of the legacy and the optimised solver on the same 3-D
# Degrez case (640 x 128 x 64, px = 5, pz = 4), rank 0 only, one after the other.
#
# Submit from ImPadeNS/cases/degrez_sbli:
#   sbatch profile_vtune.sbatch            (STEPS=30 sbatch ... for a longer run;
#                                           XBATCH=65536 sbatch ... to profile the
#                                           x batching of the optimised solver)
# Needs kernel.yama.ptrace_scope = 0 while it runs (see README).
# Results (in cases/degrez_sbli):
#   hotspots_legacy.csv, hotspots_opt.csv   time per function
#   summary_legacy.txt,  summary_opt.txt    totals, MPI and imbalance
#   prof_legacy/, prof_opt/                 case folders with the VTune results

set -u
module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
export OMP_NUM_THREADS=1
export I_MPI_PIN=1
export I_MPI_PIN_DOMAIN=core

HERE=$SLURM_SUBMIT_DIR                       # cases/degrez_sbli
ROOT=$(cd "$HERE/../.." && pwd)
STEPS=${STEPS:-20}
XBATCH=${XBATCH:-1}            # IMPADENS_XBATCH_ELEMS of the optimised run
command -v vtune >/dev/null || { echo "vtune not found in intel-all/2025.2"; exit 1; }
vtune --version | head -1

for v in legacy opt; do
    if [ $v = legacy ]; then
        exe=$ROOT/solver_legacy/rome/codigo
        unset IMPADENS_XBATCH_ELEMS
    else
        exe=$ROOT/solver/rome/codigo
        # x batching of the optimised solver: 1 = off (one k-plane per call, LU
        # cache kept), larger = several k-planes per MPI call (default 65536)
        export IMPADENS_XBATCH_ELEMS=$XBATCH
        echo "IMPADENS_XBATCH_ELEMS=$IMPADENS_XBATCH_ELEMS"
    fi
    d=$HERE/prof_$v
    echo "== $v: $exe"
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px 5 --pz 4 --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    cd "$d"
    date
    # sampling-mode=sw: user-mode sampling, works without the VTune kernel driver
    mpirun -np $SLURM_NTASKS \
        -gtool "vtune -collect hotspots -knob sampling-mode=sw -r vt_$v:0" \
        "$exe" > log.txt 2>&1
    date
    res=$(ls -d vt_$v* | head -1)
    vtune -report hotspots -r "$res" -format csv -csv-delimiter comma > "$HERE/hotspots_$v.csv"
    vtune -report summary  -r "$res"                                   > "$HERE/summary_$v.txt"
    cd "$HERE"
done
echo "Done: send hotspots_legacy.csv hotspots_opt.csv summary_legacy.txt summary_opt.txt"
date
