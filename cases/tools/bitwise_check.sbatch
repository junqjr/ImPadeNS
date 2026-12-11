#!/bin/bash
#SBATCH --job-name=bitwise_check
#SBATCH --output=%x_%j.out
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --time=00:30:00

# bitwise_check.py as a job, for machines where MPI runs only inside jobs (Jean
# Zay): the optimised solver against legacy on the small cases, at 4 ranks and
# at 12 ranks with pz = 3, plus any extra options in CHECK_ARGS.
#
# Submit from ImPadeNS/cases/tools:
#   sbatch bitwise_check.sbatch                                     (calc-08)
#   sbatch -A <project>@cpu --qos=qos_cpu-dev bitwise_check.sbatch    (Jean Zay)
#   CHECK_ARGS="--opt-env IMPADENS_LHS_REUSE=2" sbatch ... bitwise_check.sbatch
# Machine settings: site.sh.

set -u
TOOLS=$SLURM_SUBMIT_DIR
ROOT=$(cd "$TOOLS/../.." && pwd)
. "$TOOLS/site.sh"
cd "$TOOLS"
python3 bitwise_check.py ${CHECK_ARGS:-} --workdir "$TOOLS/bitwise_runs_$SLURM_JOB_ID"
python3 bitwise_check.py ${CHECK_ARGS:-} --np 12 --pz 3 --workdir "$TOOLS/bitwise_runs_$SLURM_JOB_ID"
date
