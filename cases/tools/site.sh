# site.sh -- machine-specific settings of the test jobs (sourced by the
# *.sbatch scripts of the cases; needs ROOT and TOOLS set).
#
# The site is IMPADENS_SITE if set (calc08, jeanzay: a file sites/<site>.sh),
# otherwise it is guessed from the host the job was submitted from. A site file
# loads the modules and defines:
#   IMPADENS_LAUNCHER  MPI launcher used by the Python tools ("mpirun", "srun")
#   MAKE_SITE_ARGS     extra arguments of "make opt" (compiler, library paths)
#   launch N exe       run exe on N ranks in the current folder
#   launch_part P N exe  the same on the P-th (0 or 1) half of the node, so that
#                        two runs can share the node side by side
if [ -z "${IMPADENS_SITE:-}" ]; then
    case "${SLURM_SUBMIT_HOST:-$(hostname)}" in
        jean-zay*) IMPADENS_SITE=jeanzay ;;
        *)         IMPADENS_SITE=calc08 ;;
    esac
fi
export IMPADENS_SITE
if [ ! -r "$TOOLS/sites/$IMPADENS_SITE.sh" ]; then
    echo "site.sh: no settings for site '$IMPADENS_SITE' ($TOOLS/sites/$IMPADENS_SITE.sh)"; exit 1
fi
. "$TOOLS/sites/$IMPADENS_SITE.sh"
echo "site: $IMPADENS_SITE ($(hostname)), launcher: $IMPADENS_LAUNCHER, ranks: ${SLURM_NTASKS:-?}"
