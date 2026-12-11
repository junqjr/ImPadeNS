# Jean Zay (IDRIS), CPU partition: 40 cores per node (2 x Xeon Gold 6248,
# Cascade Lake), Intel oneAPI 2025.1 (ifx, Intel MPI 2021.15), launcher srun.
# Submit with your project and, for runs of at most 2 h, the dev QoS, e.g.
#   sbatch -A <project>@cpu --ntasks=40 --qos=qos_cpu-dev flags_sweep.sbatch
#
# Can be set in the environment before sbatch:
#   JZ_MODULES   modules (default below: Python with numpy for the comparison
#                tools, then the compiler and MPI, then serial HDF5 for CGNS)
#   CGNS_DIR     CGNS built with this compiler (default <repo>/libs/cgns-intel,
#                built by solver/build_cgns.sh)
#   HDF5_DIR     HDF5 that CGNS was built with (default: from the hdf5 module)
module purge
module load ${JZ_MODULES:-python intel-oneapi-all/2025.1.2 hdf5/1.12.0}
ulimit -S -s unlimited
export OMP_NUM_THREADS=1
export IMPADENS_LAUNCHER=srun

# HDF5 installation: HDF5_DIR, HDF5_ROOT, or the prefix of h5dump of the module
if [ -z "${HDF5_DIR:-}" ]; then
    if [ -n "${HDF5_ROOT:-}" ]; then HDF5_DIR=$HDF5_ROOT
    elif command -v h5dump > /dev/null; then HDF5_DIR=$(dirname "$(dirname "$(command -v h5dump)")")
    fi
fi
MAKE_SITE_ARGS=("CGNS_DIR=${CGNS_DIR:-$ROOT/libs/cgns-intel}")
[ -n "${HDF5_DIR:-}" ] && MAKE_SITE_ARGS+=("HDF5_DIR=$HDF5_DIR")
# with intel-oneapi-all/2023.1 (Intel MPI 2021.9, no mpiifx) add:
#   MAKE_SITE_ARGS+=("MPIF90=mpiifort -fc=ifx")

launch () { local n=$1; shift; srun -n "$n" --cpu-bind=cores "$@"; }
launch_part () {                   # P N exe: N ranks on their own cores (--exact)
    local p=$1 n=$2; shift 2
    srun -n "$n" --exact --cpu-bind=cores "$@"
}
