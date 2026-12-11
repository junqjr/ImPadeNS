# Lab workstation pa-dyf-calc-08: 20 cores, Intel oneAPI 2025.2, Intel MPI.
module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
export OMP_NUM_THREADS=1
export I_MPI_PIN=1                 # one rank per physical core
export I_MPI_PIN_DOMAIN=core
export IMPADENS_LAUNCHER=mpirun
MAKE_SITE_ARGS=()                  # the defaults of the makefiles
launch () { local n=$1; shift; mpirun -n "$n" "$@"; }
launch_part () {                   # P N exe: cores P*N .. P*N+N-1
    local p=$1 n=$2; shift 2
    I_MPI_PIN_PROCESSOR_LIST=$((p * n))-$((p * n + n - 1)) mpirun -n "$n" "$@"
}
