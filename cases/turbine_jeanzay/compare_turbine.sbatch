#!/bin/bash
#SBATCH --account=qkd@cpu
#SBATCH --job-name=cmp_turbine
#SBATCH --nodes=42                        # same layout as the production run: 1680 ranks
#SBATCH --ntasks-per-node=40
#SBATCH --hint=nomultithread
#SBATCH --time=01:40:00
#SBATCH --qos=qos_cpu-dev                 # at most 2 h and 128 nodes
#SBATCH --output=cmp_turbine.%j.out
#SBATCH --error=cmp_turbine.%j.err

# Legacy vs optimised solver on the real turbine case, in ONE job (same nodes,
# same restart file), one variant after the other. Each variant runs from the
# current restart in its own folder under compare/ (the production folders are
# only read). It stops BY ITSELF after RUN_SECONDS of time stepping: the last
# line of its copy of parameters.inp (total_simulation_time) is set to
# RUN_SECONDS, so the solver writes func/restart into compare/<variant> and
# exits normally. (Killing srun instead leaves the job step alive on the nodes
# for minutes, and the next srun then waits with "Requested nodes are busy".)
# The time per step comes from the "Total sim. time" lines of its log.
#
# Submit from the run folder, two levels below the repository root (e.g. IsoM2/run),
# or set LEGACY and OPT to the executables:
#   sbatch compare_turbine.sbatch
#   sbatch --export=ALL,RUN_SECONDS=600,VARIANTS="legacy opt" compare_turbine.sbatch
#
# Variants (name | executable | environment):
#   legacy      solver_legacy
#   opt         optimised solver, default settings (bitwise identical to legacy)
#   opt_reuse   + IMPADENS_LHS_REUSE=1 (the production settings)
#   opt_noychunk  y-sweep one k-plane at a time (IMPADENS_YCHUNK very large), as legacy
#   opt_xbatch  x-direction batching on (IMPADENS_XBATCH_ELEMS solver default)
#   xb_noy, xb_reuse, xb_noy_reuse   combinations of the above
#   xb256k_noy_reuse, xb1m_noy_reuse larger x batches (262144 / 1048576 elements)
#   e.g. --export=ALL,VARIANTS="legacy xb_noy xb_reuse xb_noy_reuse xb256k_noy_reuse xb1m_noy_reuse"
#   name.N   repeat a variant:  VARIANTS="xb_reuse.1 opt_reuse.1 xb_reuse.2 opt_reuse.2"
#   name_aK  with I_MPI_ADJUST_ALLTOALL=K:  VARIANTS="xb_reuse xb_reuse_a1 xb_reuse_a2 xb_reuse_a3"
# Remove the compare/ folder afterwards (it can hold restart files).

set -u
ROOT=$(cd "$SLURM_SUBMIT_DIR/../.." && pwd)
LEGACY=${LEGACY:-$ROOT/solver_legacy/rome/codigo}
OPT=${OPT:-$ROOT/solver/rome/codigo}
RUN_SECONDS=${RUN_SECONDS:-420}
# Safety net only: srun step time limit (minutes) = time stepping + 10 min for
# start-up and the final restart write. Slurm then ends the step cleanly.
STEP_MIN=$(( (RUN_SECONDS + 600 + 59) / 60 ))
VARIANTS=${VARIANTS:-"legacy opt opt_reuse opt_noychunk opt_xbatch"}

module purge
module load intel-oneapi-all/2025.1.2 hdf5/1.12.0
ulimit -S -s unlimited
export OMP_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
irst=$(sed '2q;d' parameters.inp | grep -o -E '[0-9]+' | head -1 | sed 's/^0*//')
rst=$(printf 'rstfile.%03d' "$irst")
src=output/$rst; [ -e "$src" ] || src=$rst
[ -e "$src" ] || { echo "restart file $rst not found in output/ or here"; exit 1; }
echo "restart: $src   ranks: $SLURM_NTASKS   $RUN_SECONDS s per variant"
echo "legacy:    $LEGACY ($(date -r "$LEGACY"))"
echo "optimised: $OPT ($(date -r "$OPT"))"

for v in $VARIANTS; do
    # "name.N" repeats variant "name" (e.g. alternate A.1 B.1 A.2 B.2 to sample
    # the network state); "name_aK" adds I_MPI_ADJUST_ALLTOALL=K (Intel MPI
    # alltoall algorithm: 1 Bruck, 2 Isend/Irecv, 3 pairwise, 4 Plum)
    base=${v%%.*}
    alg=""
    if [[ $base =~ ^(.*)_a([0-9]+)$ ]]; then base=${BASH_REMATCH[1]}; alg=${BASH_REMATCH[2]}; fi
    case $base in
        legacy)       exe=$LEGACY; envs="" ;;
        opt)          exe=$OPT; envs="IMPADENS_XBATCH_ELEMS=1 IMPADENS_YCHUNK=32 IMPADENS_LHS_REUSE=0" ;;
        opt_reuse)    exe=$OPT; envs="IMPADENS_XBATCH_ELEMS=1 IMPADENS_YCHUNK=32 IMPADENS_LHS_REUSE=1" ;;
        opt_noychunk) exe=$OPT; envs="IMPADENS_XBATCH_ELEMS=1 IMPADENS_YCHUNK=1000000 IMPADENS_LHS_REUSE=0" ;;
        opt_xbatch)   exe=$OPT; envs="IMPADENS_YCHUNK=32 IMPADENS_LHS_REUSE=0" ;;
        # combinations (x batching on = IMPADENS_XBATCH_ELEMS not set, solver default 65536)
        xb_noy)       exe=$OPT; envs="IMPADENS_YCHUNK=1000000 IMPADENS_LHS_REUSE=0" ;;
        xb_reuse)     exe=$OPT; envs="IMPADENS_YCHUNK=32 IMPADENS_LHS_REUSE=1" ;;
        xb_noy_reuse) exe=$OPT; envs="IMPADENS_YCHUNK=1000000 IMPADENS_LHS_REUSE=1" ;;
        xb256k_noy_reuse) exe=$OPT; envs="IMPADENS_XBATCH_ELEMS=262144 IMPADENS_YCHUNK=1000000 IMPADENS_LHS_REUSE=1" ;;
        xb1m_noy_reuse)   exe=$OPT; envs="IMPADENS_XBATCH_ELEMS=1048576 IMPADENS_YCHUNK=1000000 IMPADENS_LHS_REUSE=1" ;;
        *) echo "unknown variant $v"; continue ;;
    esac
    [ -n "$alg" ] && envs="$envs I_MPI_ADJUST_ALLTOALL=$alg"
    d=compare/$v
    rm -rf "$d"; mkdir -p "$d"
    for f in parameters.inp flags.dat interp.dat metrics.dat steady.dat steady_3D.dat stagrid.dat *.inp; do
        [ -e "$f" ] && cp -p "$f" "$d"/
    done
    ln -s "$(readlink -f "$src")" "$d/$rst"      # read only: the solver writes rstfile.(irst+1)
    # stop after RUN_SECONDS of time stepping: total_simulation_time is the last
    # non-empty line, or the one before it when the last is the optional
    # writeFunc line (0 or 1)
    python3 - "$d/parameters.inp" "$RUN_SECONDS" <<'PY2'
import re, sys
p, t = sys.argv[1], sys.argv[2]
lines = open(p).read().split('\n')
full = [k for k, l in enumerate(lines) if l.strip()]
i = full[-1]
if lines[i].split()[0] in ('0', '1'):
    i = full[-2]
lines[i] = re.sub(r'^(\s*)[-+0-9.eEdD]+', lambda m: m.group(1) + t + '.0', lines[i], count=1)
open(p, 'w').write('\n'.join(lines))
PY2
    echo "   last lines of parameters.inp: $(grep -v '^[[:space:]]*$' "$d/parameters.inp" | tail -2 | tr '\n' '|')"
    echo "== $v  [${envs:-no settings}]  ($(date +%T))"
    (
        cd "$d"
        for kv in $envs; do export "$kv"; done
        srun --time=$STEP_MIN --cpu-bind=cores "$exe" > run.out 2>&1
        echo "   srun exit code $?  ($(date +%T))"
    )
    # make sure the step is gone before the next srun
    for w in $(seq 60); do
        squeue -h -s -j "$SLURM_JOB_ID" -o '%i' | grep -qv -E '\.(batch|extern)$' || break
        sleep 5
    done
done

echo
echo "== time per step (from the Total sim. time lines; median is insensitive to output steps)"
python3 - $VARIANTS <<'PY'
import re, statistics, sys
ref = None
for v in sys.argv[1:]:
    try:
        txt = open(f"compare/{v}/run.out", errors="replace").read()
    except OSError:
        print(f"  {v:20s} no log"); continue
    t = [float(x) for x in re.findall(r"Total sim\. time =\s*([0-9.Ee+-]+)", txt)]
    d = [b - a for a, b in zip(t, t[1:])][3:]          # skip the first steps
    if len(d) < 5:
        print(f"  {v:20s} only {len(d)} steps: see compare/{v}/run.out"); continue
    med, mean = statistics.median(d), sum(d) / len(d)
    p95 = statistics.quantiles(d, n=20)[-1]
    ref = ref or mean
    print(f"  {v:20s} median {med:6.3f}  mean {mean:6.3f}  p95 {p95:6.3f} s/step  ({len(d)} steps)  mean vs first: {ref / mean:5.2f}x")
PY
date
