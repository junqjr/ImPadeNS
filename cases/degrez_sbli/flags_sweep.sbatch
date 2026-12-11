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
# timed on the 3-D Degrez case (640 x 128 x 64, pz = 4, px = ranks/4). The variant
# "base" is the default build of the makefile (AVX2, bitwise identical to
# legacy) and is the timing reference; avx512 and zmmlow are AVX-512 builds.
#
# Submit from ImPadeNS/cases/degrez_sbli:
#   sbatch flags_sweep.sbatch
#   VARIANTS="base o3 o3fast" STEPS=40 sbatch flags_sweep.sbatch
#   REPEAT=2 sbatch flags_sweep.sbatch
# Machine settings (modules, MPI launcher, make arguments): ../tools/site.sh.
# On Jean Zay (one 40-core node):
#   REPEAT=2 sbatch -A <project>@cpu --ntasks=40 flags_sweep.sbatch
#
# Results: flags_sweep/<variant>/{build.log, tol.txt}, flags_sweep/run_<variant>/
# and the summary at the end of this job's output.

set -u
export IMPADENS_XBATCH_ELEMS=${IMPADENS_XBATCH_ELEMS:-1}
export IMPADENS_YCHUNK=${IMPADENS_YCHUNK:-32}

HERE=$SLURM_SUBMIT_DIR
ROOT=$(cd "$HERE/../.." && pwd)
export TOOLS=$ROOT/cases/tools
. "$TOOLS/site.sh"
PZ=4; PX=$((SLURM_NTASKS / PZ))     # 20 ranks: 5 x 4, 40 ranks: 10 x 4
[ $((PX * PZ)) -eq $SLURM_NTASKS ] && [ $((640 % PX)) -eq 0 ] || { echo "ranks must be 4*px, px dividing 640"; exit 1; }
STEPS=${STEPS:-30}
TOL=${TOL:-1e-8}
OUT=$HERE/flags_sweep
mkdir -p "$OUT"

AVX2="-march=core-avx2"
# name | OPTFLAGS | VECFLAGS | LINKFLAGS   (base = the default build of the makefile)
ALL_VARIANTS=(
  "base   | -O2 -fp-model precise         | $AVX2  | "
  "o3     | -O3 -fp-model precise         | $AVX2  | "
  "fast   | -O2 -fp-model fast=1          | $AVX2  | "
  "o3fast | -O3 -fp-model fast=1          | $AVX2  | "
  "ipo    | -O3 -fp-model fast=1 -ipo     | $AVX2  | -ipo -O3 -fp-model fast=1 $AVX2 -fma -ftz"
  "avx512 | -O2 -fp-model precise         | -xCORE-AVX512 -qopt-zmm-usage=high | "
  "zmmlow | -O2 -fp-model precise         | -xCORE-AVX512 -qopt-zmm-usage=low  | "
)
VARIANTS=${VARIANTS:-"base avx512 zmmlow fast ipo"}
REPEAT=${REPEAT:-1}     # timing runs per variant, interleaved (base avx2 base avx2 ...)

field () { echo "$1" | cut -d'|' -f"$2" | sed 's/^ *//; s/ *$//'; }
lookup () { for v in "${ALL_VARIANTS[@]}"; do [ "$(field "$v" 1)" = "$1" ] && echo "$v"; done; }

# ---- build all variants in parallel (one serial make each) ----
echo "== build ($(date +%T))"
for name in $VARIANTS; do
    v=$(lookup "$name"); [ -n "$v" ] || { echo "unknown variant $name"; exit 1; }
    B=$OUT/$name
    rm -rf "$B"; mkdir -p "$B"
    cp "$ROOT"/solver/rome/*.f90 "$ROOT"/solver/rome/makefile "$B"/
    (cd "$B" && make opt CGNS_DIR="${CGNS_DIR:-$ROOT/libs/cgns-intel}" "${MAKE_SITE_ARGS[@]}" \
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
echo; echo "== timing, $STEPS steps, $REPEAT run(s) per variant"
for r in $(seq 1 $REPEAT); do
for name in $VARIANTS; do
    [ -x "$OUT/$name/codigo" ] || continue
    d=$OUT/run_$name; [ $r -gt 1 ] && d=${d}_$r
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px $PX --pz $PZ --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    echo "  $name run $r ($(date +%T))"
    (cd "$d" && launch $SLURM_NTASKS "$OUT/$name/codigo" > run_1.out 2>&1)
done
done

echo; echo "== summary"
python3 - "$OUT" "$REPEAT" $VARIANTS <<'PY'
import os, sys
sys.path.insert(0, os.path.join(os.environ["TOOLS"]))
from runlog import parse_log
out, rep, names = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
t = {}
for n in names:
    v = []
    for r in range(1, rep + 1):
        d = os.path.join(out, "run_" + n + ("" if r == 1 else f"_{r}"))
        lg = os.path.join(d, "run_1.out")
        ps = parse_log(lg, 3)[0] if os.path.exists(lg) else None
        if ps:
            v.append(ps)
    if v:
        t[n] = v
ref = sum(t["base"]) / len(t["base"]) if "base" in t else None
print(f"  {'variant':10s} {'s/step (each run)':30s} {'mean':>7s}  vs base")
for n, v in t.items():
    m = sum(v) / len(v)
    print(f"  {n:10s} {' '.join(f'{x:.3f}' for x in v):30s} {m:7.3f}  " + (f"{ref/m:.3f}x" if ref else ""))
PY
echo; echo "== restart files of the first runs vs base"
for name in $VARIANTS; do
    [ "$name" = base ] && continue
    [ -d "$OUT/run_$name" ] || continue
    echo "  $name: $(python3 "$TOOLS/compare_runs.py" "$OUT/run_base" "$OUT/run_$name" | grep rstfile | sed 's/^ *//')"
done
date
