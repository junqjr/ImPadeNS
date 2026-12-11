#!/bin/bash
#SBATCH --job-name=degrez_validate
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=02:00:00

# Validation of a solver variant that is not bitwise identical to legacy
# (an option such as IMPADENS_LHS_REUSE=1, or a build with other compiler
# flags) against the reference build:
#
#  1. short checks against legacy on the small cases (bitwise_check.py --tol);
#     for IMPADENS_LHS_REUSE also the test mode 2, which must be bitwise;
#  2. physics: the 2-D Degrez SBLI case (320 x 128, CFL 1, t = 20 x_sh/U, the
#     case of the README) run to its steady state with both, side by side on
#     10 cores each; wall pressure, C_f, separation and reattachment compared;
#     the sub-iteration corrections are logged (subiter_1.log);
#  3. speed and memory: the 3-D case (640 x 128 x 64, all ranks), REPEAT runs
#     of each, interleaved, with peak memory per run.
#
# Submit from ImPadeNS/cases/degrez_sbli (machine settings: ../tools/site.sh;
# on Jean Zay add  -A <project>@cpu --ntasks=40  to sbatch):
#   sbatch validate_variant.sbatch                                  # IMPADENS_LHS_REUSE=1
#   NEW_EXE=$PWD/flags_sweep/ipo/codigo NEW_ENV= sbatch validate_variant.sbatch
#   REF_ENV="IMPADENS_LHS_REUSE=0" NEW_ENV="IMPADENS_LHS_REUSE=1" STEPS=40 REPEAT=3 sbatch ...
#
# Results in validate/<name>/ (NAME, default from NEW_ENV / NEW_EXE).

set -u
export IMPADENS_XBATCH_ELEMS=${IMPADENS_XBATCH_ELEMS:-1}
export IMPADENS_YCHUNK=${IMPADENS_YCHUNK:-32}
export IMPADENS_SUBITER_LOG=1

HERE=$SLURM_SUBMIT_DIR
ROOT=$(cd "$HERE/../.." && pwd)
export TOOLS=$ROOT/cases/tools
. "$TOOLS/site.sh"
PZ=4; PX=$((SLURM_NTASKS / PZ))     # 20 ranks: 5 x 4, 40 ranks: 10 x 4
[ $((PX * PZ)) -eq $SLURM_NTASKS ] && [ $((640 % PX)) -eq 0 ] || { echo "ranks must be 4*px, px dividing 640"; exit 1; }
setenv () { local kv; for kv in "$@"; do export "$kv"; done; }   # setenv VAR=value ...
REF_EXE=${REF_EXE:-$ROOT/solver/rome/codigo}
NEW_EXE=${NEW_EXE:-$ROOT/solver/rome/codigo}
REF_ENV=${REF_ENV:-}
NEW_ENV=${NEW_ENV-IMPADENS_LHS_REUSE=1}
STEPS=${STEPS:-30}
REPEAT=${REPEAT:-2}
NAME=${NAME:-$(echo "${NEW_ENV} $(basename $(dirname $NEW_EXE))" | tr ' =/' '__-' | sed 's/^_*//')}
OUT=$HERE/validate/$NAME
mkdir -p "$OUT"
echo "reference: $REF_EXE  [${REF_ENV:-default}]"
echo "variant:   $NEW_EXE  [${NEW_ENV:-default}]"
echo "results:   $OUT"

# ---- 1. small cases against legacy ----
echo; echo "== 1. small cases against legacy ($(date +%T))"
optenv=(); for kv in $NEW_ENV; do optenv+=(--opt-env "$kv"); done
python3 "$TOOLS/bitwise_check.py" --opt "$NEW_EXE" "${optenv[@]}" --tol 1e-8 \
    --workdir "$OUT/small_tol" 2>&1 | sed 's/^/  /'
if [[ "$NEW_ENV" == *IMPADENS_LHS_REUSE* ]]; then
    echo "  -- IMPADENS_LHS_REUSE=2 (split factorization and storage, must be bitwise identical)"
    python3 "$TOOLS/bitwise_check.py" --opt "$NEW_EXE" --opt-env IMPADENS_LHS_REUSE=2 \
        --workdir "$OUT/small_mode2" 2>&1 | sed 's/^/  /'
fi

# ---- 2. steady 2-D Degrez, side by side ----
echo; echo "== 2. steady 2-D Degrez, 320 x 128, CFL 1, t = 20 ($(date +%T))"
for v in ref new; do
    d=$OUT/steady_$v
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --cfl 1.0 --time 20 --nout 20 --px 10 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
done
(cd "$OUT/steady_ref" && setenv $REF_ENV && launch_part 0 10 "$REF_EXE" > run_1.out 2>&1) &
(cd "$OUT/steady_new" && setenv $NEW_ENV && launch_part 1 10 "$NEW_EXE" > run_1.out 2>&1) &
wait
for v in ref new; do
    echo "  -- $v"
    python3 "$HERE/degrez_postprocess.py" "$OUT/steady_$v" --no-plot 2>&1 | sed 's/^/     /'
done
python3 - "$OUT/steady_ref/wall.csv" "$OUT/steady_new/wall.csv" <<'PY'
import csv, sys
def rd(p):
    with open(p) as f:
        r = list(csv.reader(f))[1:]
    return [[float(v) for v in row] for row in r]
a, b = rd(sys.argv[1]), rd(sys.argv[2])
dp = max(abs(x[1] - y[1]) for x, y in zip(a, b))
cfmax = max(abs(x[2]) for x in a)
dcf = max(abs(x[2] - y[2]) for x, y in zip(a, b))
print(f"  wall, new vs ref: max|d(p_w/p_inf)| = {dp:.2e}, max|dC_f| / max|C_f| = {dcf / cfmax:.2e}")
PY
python3 "$TOOLS/compare_runs.py" "$OUT/steady_ref" "$OUT/steady_new" | grep -E "s/step|speed-up per|total wall" | sed 's/^/  /'
last=$(ls "$OUT/steady_ref"/rstfile.* | tail -1 | xargs basename)
python3 "$TOOLS/compare_runs.py" "$OUT/steady_ref" "$OUT/steady_new" | grep "$last" | sed 's/^/  final field, /'
echo "  sub-iteration corrections max|dq| (rho.u1), last step:"
for v in ref new; do
    echo "    $v: $(tail -3 "$OUT/steady_$v/subiter_1.log" | awk '{printf "%s ", $4}')"
done

# ---- 3. speed and memory, 3-D case ----
echo; echo "== 3. 3-D Degrez 640 x 128 x 64, $SLURM_NTASKS ranks, $STEPS steps, $REPEAT run(s) each ($(date +%T))"
for r in $(seq 1 $REPEAT); do
for v in ref new; do
    d=$OUT/speed_${v}_$r
    rm -rf "$d"
    python3 "$HERE/make_degrez_case.py" -o "$d" --nx 640 --ny 128 --nz 64 --lz 0.2 \
        --px $PX --pz $PZ --steps "$STEPS" --nout 1 > /dev/null || exit 1
    mkdir -p "$d/output" "$d/2D"
    if [ $v = ref ]; then exe=$REF_EXE; ev=$REF_ENV; else exe=$NEW_EXE; ev=$NEW_ENV; fi
    (cd "$d" && setenv $ev && launch $SLURM_NTASKS python3 "$TOOLS/rusage_wrap.py" "$d/rusage" "$exe" \
        > run_1.out 2>&1)
done
done
python3 - "$OUT" "$REPEAT" <<'PY'
import os, sys
sys.path.insert(0, os.environ["TOOLS"])
from runlog import parse_log
out, rep = sys.argv[1], int(sys.argv[2])
res = {}
for v in ("ref", "new"):
    t = []
    for r in range(1, rep + 1):
        lg = os.path.join(out, f"speed_{v}_{r}", "run_1.out")
        ps = parse_log(lg, 3)[0] if os.path.exists(lg) else None
        if ps:
            t.append(ps)
    res[v] = t
    print(f"  {v}: s/step " + " ".join(f"{x:.3f}" for x in t))
if res["ref"] and res["new"]:
    mr, mn = sum(res["ref"]) / len(res["ref"]), sum(res["new"]) / len(res["new"])
    print(f"  mean {mr:.3f} -> {mn:.3f} s/step, speed-up {mr / mn:.3f}x")
PY
for v in ref new; do
    echo "  $v memory: $(python3 "$TOOLS/rusage_wrap.py" --sum "$OUT/speed_${v}_1/rusage")"
done
date
