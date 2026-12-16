#!/bin/bash
#SBATCH --account=qkd@cpu                 # project
#SBATCH --job-name=IntIso                 # job name
#SBATCH --nodes=42                        # 42 nodes x 40 cores = 1680 MPI ranks (= px*pz of parameters.inp)
#SBATCH --ntasks-per-node=40
#SBATCH --hint=nomultithread              # one rank per physical core
#SBATCH --time=20:00:00                   # wall-time limit (20 h: maximum of the default QoS qos_cpu-t3)
#SBATCH --output=IntIso.%j.out            # standard output
#SBATCH --error=IntIso.%j.err             # standard error
#SBATCH --no-requeue                      # no automatic restart if a node fails
##SBATCH --mail-type=END,FAIL             # e-mail at the end of the job
##SBATCH --qos=qos_cpu-dev                # short tests: at most 2 h and 128 nodes

# Chained jobs (the "-w" dependency of ccc_msub): submit the next job to start
# after this one ended normally,
#   jid=$(sbatch --parsable script-jeanzay.sh)
#   jid=$(sbatch --parsable --dependency=afterok:$jid script-jeanzay.sh)    # repeat as needed
# Each job restarts from the last rstfile in output/ (see below).

# Solver executable: the optimised ImPadeNS build of this repository (built on
# Jean Zay with VECFLAGS="-xCORE-AVX512 -qopt-zmm-usage=high"). It is copied into
# output/ at the start of the job, so rebuilding during a run does not affect it.
CODIGO=${CODIGO:-$SLURM_SUBMIT_DIR/../../solver/rome/codigo}

# Seconds before the end of the job at which output/RESTART is created: the solver
# checks for this file every iteration, then writes func/rstfile and stops.
KILL_ON_TIME=600

# Modules (the ones the solver was built with)
module purge
module load intel-oneapi-all/2025.1.2 hdf5/1.12.0

cd "$SLURM_SUBMIT_DIR"
pwd
ulimit -S -s unlimited

# Optimised solver settings
export OMP_NUM_THREADS=1
# Settings chosen with compare_turbine.sbatch on the IsoM2 case (1680 ranks); in
# production: legacy 5.83 s/step (job 1824248), these settings 4.42 s/step (job
# 1947323), 1.32x. See README.md of this folder.
# x-direction batching is ON (IMPADENS_XBATCH_ELEMS not set, solver default 65536):
# with 8-12 points per rank in x, fewer and larger MPI_Alltoall messages pay off.
unset IMPADENS_XBATCH_ELEMS
export IMPADENS_YCHUNK=32          # grid lines per chunk of the implicit y-sweep (solver default)
export IMPADENS_LHS_REUSE=1        # reuse the implicit operator in sub-iterations 2-3 (~10 % faster,
                                   # ~1 KB more per grid point; validated, not bitwise; 0 = as legacy)
# Intel MPI alltoall algorithm 3 (pairwise exchange): 4.25-4.62 s/step against 4.72-4.90
# with the default choice (jobs 1871458, 1887982). Pure data movement: results unchanged.
# ONLY with x batching on: without batching (IMPADENS_XBATCH_ELEMS=1, or the legacy
# solver) the messages are small and algorithm 3 is ~1.8x SLOWER (legacy 10.4 s/step).
# Remove this line if you turn batching off or run solver_legacy.
export I_MPI_ADJUST_ALLTOALL=3

# echo command lines
set -x

echo "JeanZay"
echo "JobID: $SLURM_JOB_ID  nodes: $SLURM_JOB_NUM_NODES  ranks: $SLURM_NTASKS"
echo "$SLURM_JOB_ID" > jobid

mkdir -p output

################## Automatically change the index of rstfile ###################
# Index of the last rstfile written in output/; if there is none yet (first job
# on Jean Zay), the last one of the run folder is copied into output/.
last=$(ls -t output/rstfile.??? 2>/dev/null | head -1)
if [ -z "$last" ]; then
    last=$(ls -t rstfile.??? 2>/dev/null | head -1)
    [ -n "$last" ] && cp -p "$last" output/
fi
last_rstfile=$(basename "${last:-x}" | tr -dc '0-9' | sed 's/^0*//')   # index, without leading zeros
# Do the substitution only if the last rstfile index is greater than zero
if [[ -n "$last_rstfile" && $last_rstfile -gt 0 ]]; then
    # line 2 of parameters.inp holds irst; a previous fresh start has irst = -1:
    # remove the minus sign (leading spaces allowed)
    sed -i '2s/^\([[:space:]]*\)-/\1/' parameters.inp
    line=$(sed '2q;d' parameters.inp)
    irst_actual=$(echo $line | grep -o -E '[0-9]+' | head -1)                        # current index
    sed -i "2s~\b$irst_actual\b~$last_rstfile~" parameters.inp
fi
echo "restart index: $(sed '2q;d' parameters.inp)"
################################################################################

# Input files into output/ (only those that exist) and the solver executable
for f in parameters.inp flags.dat interp.dat metrics.dat steady.dat steady_3D.dat stagrid.dat *.inp jobid; do
    [ -e "$f" ] && cp -p "$f" output/
done
cp -p "$CODIGO" output/codigo || { echo "solver not found: $CODIGO"; exit 1; }

cd output/
rm -f RESTART

# Executable used, and its libraries
EXEC=./codigo
echo "solver: $(readlink -f "$CODIGO")  ($(date -r "$CODIGO"))"
/usr/bin/ldd $EXEC

# Create RESTART KILL_ON_TIME seconds before the end of the job (time left from SLURM)
left=$(squeue -h -j "$SLURM_JOB_ID" -o %L)          # [d-]hh:mm:ss, hh:mm:ss or mm:ss
secs=$(echo "$left" | awk -F'[-:]' '{ n = NF; s = $n + 60*$(n-1);
        if (n >= 3) s += 3600*$(n-2); if (n == 4) s += 86400*$1; print s }')
( sleep $(( secs - KILL_ON_TIME )) && touch RESTART ) &
timer=$!

# Run
srun --cpu-bind=cores $EXEC

# Stop the timer and remove RESTART, so that the next job does not stop at once
kill $timer 2> /dev/null
rm -f RESTART
