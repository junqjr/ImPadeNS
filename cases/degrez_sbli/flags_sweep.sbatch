#!/bin/bash
#SBATCH --job-name=degrez_flags
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=03:00:00

# Compiler-flag variants of the optimised solver: each variant is built in its
# own copy of solver/rome, checked against legacy on the small cases of
# bitwise_check.py (largest relative difference per conserved variable), and
# timed on the 3-D Degrez case (640 x 128 x 64, px = 5, pz = 4). The variant
# "base" is the default build (bitwise identical to legacy) and is the timing
# reference.
#
# Submit from ImPadeNS/cases/degrez_sbli:
#   sbatch flags_sweep.sbatch
#   VARIANTS="base o3fast" STEPS=40 sbatch flags_sweep.sbatch
#
# Results: flags_sweep/<variant>/{build.log, tol.txt}, flags_sweep/run_<variant>/
# and the summary at the end of this job's output.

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
TOL=${TOL:-1e-8}
OUT=$HERE/flags_sweep
mkdir -p "$OUT"

AVX512="-xCORE-AVX512 -qopt-zmm-usage=high"
# name | OPTFLAGS | VECFLAGS | LINKFLAGS
ALL_VARIANTS=(
  "base   | -O2 -fp-model precise         | $AVX512           | "
  "o3     | -O3 -fp-model precise         | $AVX512           | "
  "fast   | -O2 -fp-model fast=1          | $AVX512           | "
  "o3fast | -O3 -fp-model fast=1          | $AVX512           | "
  "ipo    | -O3 -fp-model fast=1 -ipo     | $AVX512           | -ipo -O3 -fp-model fast=1 $AVX512 -fma -ftz"
  "avx2   | -O2 -fp-model precise         | -march=core-avx2  | "
)
VARIANTS=${VARIANTS:-"base o3 fast o3fast ipo avx2"}

field () { echo "$1" | cut -d'|' -f"$2" | sed 's/^ *//; s/ *$//'; }
lookup () { for v in "${ALL_VARIANTS[@]}"; do [ "$(field "$v" 1)" = "$1" ] && echo "$v"; done; }

# ---- build all variants in parallel (one serial make each) ----
echo "== build ($(date +%T))"
for name in $VARIANTS; do
    v=$(lookup "$name"); [ -n "$v" ] || { echo "unknown variant $name"; exit 1; }
    B=$OUT/$name
    rm -rf "$B"; mkdir -p "$B"
    cp "$ROOT"/solver/rome/*.f90 "$ROOT"/solver/rome/makefile "$B"/
    (cd "$B" && make opt CGNS_DIR="$ROOT/libs/cgns-intel" \
        OPTFLAGS="$(field "$v" 2)" VECFLAGS="$(field "$v" 3)" LINKFLAGS="$(field "$v" 4)" \
        > build.log 2>&1) &
done
wait
for name in $VARIANTS; do
    if [ -x "$OUT/$name/codigo" ]; then echo "  $name: built"
    else echo "  $name: BUILD FAILED, see $OUT/$name/build.log"; fi
done

# ---- difference to legacy on the small cases ----
echo; echo "== differences to legacy, 4 ranks, tolerance $TOL ($(date +%T))"
for name in $VARIANTS; do
    [ -x "$OUT/$name/codigo" ] || continue
    python3 "$TOOLS/bitwise_check.py" --opt "$OUT/$name/codigo" --tol "$TOL" \
        --workdir "$OUT/tol_runs_$name" > "$OUT/$name/tol.txt" 2>&1
    echo "  $name:"; sed 's/^/    /' "$OUT/$name/tol.txt"
done

# ---- timing on the 3-D Degrez case ----
echo; echo "== timing, $STEPS steps"
for name in $VARIANTS; do
    [ -x "$OUT/$name/codigo" ] || continue
    d=$OUT/run_$name
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px 5 --pz 4 --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    echo "  $name ($(date +%T))"
    (cd "$d" && mpirun -np $SLURM_NTASKS "$OUT/$name/codigo" > run_1.out 2>&1)
done

echo; echo "== summary (reference: base)"
for name in $VARIANTS; do
    [ "$name" = base ] && continue
    [ -d "$OUT/run_$name" ] || continue
    echo "-- $name"
    python3 "$TOOLS/compare_runs.py" "$OUT/run_base" "$OUT/run_$name" \
        | grep -E "s/step|speed-up per|rstfile"
done
date
