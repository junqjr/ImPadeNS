# Jean Zay (IDRIS), CPU partition: 40 cores per node (2 x Xeon Gold 6248,
# Cascade Lake), Intel oneAPI, Intel MPI, launcher srun.
# Submit with your project and, for runs of at most 2 h, the dev QoS, e.g.
#   sbatch -A qkd@cpu --ntasks=40 --qos=qos_cpu-dev flags_sweep.sbatch
#
# Set once (here or in the environment before sbatch):
#   JZ_MODULES   modules to load (compiler, MPI, HDF5 used for CGNS, Python
#                with numpy for the comparison tools)
#   CGNS_DIR     CGNS built with this compiler (default <repo>/libs/cgns-intel)
#   HDF5_DIR     HDF5 that CGNS was built with (default: $HDF5_ROOT of the module)
module purge
module load ${JZ_MODULES:-intel-oneapi-all/2023.1 python}
ulimit -S -s unlimited
export OMP_NUM_THREADS=1
export IMPADENS_LAUNCHER=srun
# mpiifort -fc=ifx: ifx through the Intel MPI wrapper (mpiifx only exists in
# recent Intel MPI versions)
MAKE_SITE_ARGS=("MPIF90=mpiifort -fc=ifx" "CGNS_DIR=${CGNS_DIR:-$ROOT/libs/cgns-intel}")
if [ -n "${HDF5_DIR:-${HDF5_ROOT:-}}" ]; then
    MAKE_SITE_ARGS+=("HDF5_DIR=${HDF5_DIR:-$HDF5_ROOT}")
fi
launch () { local n=$1; shift; srun -n "$n" --cpu-bind=cores "$@"; }
launch_part () {                   # P N exe: N ranks on their own cores (--exact)
    local p=$1 n=$2; shift 2
    srun -n "$n" --exact --cpu-bind=cores "$@"
}
