#=======================================================================
# User definitions
#
NAME = codigo

F90FILES = data.f90 pade_cache.f90 lhsreuse.f90 main.f90 mpi_setup.f90 initialize.f90 body_force.f90 xops.mpi.f90 yops.f90 zops.mpi.f90 pade_ops.f90 pade_ops.mpi.f90 tridiagonal.f90 pentadiagonal.f90 polydiagonal.f90 penta1bc.f90 penta1bc_split.f90 simulate.f90 rhs_aux.f90 transform.f90 interpStencil.f90 timestep.f90 rhs.f90 sgsmodel.f90 testfilter.f90 mean.f90 sponge.f90 misc_filters.f90 lhs.f90 inout.f90 gendist.f90 orgDist.f90 interface.f90 parallelio.f90 writeout_CGNS_full.f90 writeoutavg2D.f90 rwrestart.f90 nantest.f90 gaussianFilter.f90 miscFlowQuantities.f90 wallBC.f90 suctionBlowing.f90 update_timestep.f90 probe.f90

# Inter Architecture settings
#ARCH = -D_REENTRANT -r8 -pc 64 -Kieee -Mnobuiltin -byteswapio -Mprof=mpi,time
#ARCH = -D_REENTRANT -r8 -pc 64 -Kieee -Mnobuiltin -byteswapio
#ARCH = -D_REENTRANT -r8 -pc 64 -convert big_endian
#ARCH = -D_REENTRANT -r8 -convert big_endian -qmkl -B$(PWD)/libs 
# Third-party libraries. Defaults: CGNS built with the Intel compilers in
# <repo>/libs/cgns-intel, serial HDF5 of the calc-08 workstation. Override on
# the command line, e.g.  make CGNS_DIR=/path/to/cgns HDF5_DIR=/path/to/hdf5
CGNS_DIR ?= $(abspath $(CURDIR)/../../libs/cgns-intel)
HDF5_DIR ?= /opt/hdf5/gcc/13.2.0/1.12.1

# MPI Fortran compiler wrapper (ifx). Older Intel MPI versions have no mpiifx:
#     make MPIF90="mpiifort -fc=ifx"
MPIF90 ?= mpiifx

# Vector instruction set: AVX2 by default. On calc-08 (Intel Xeon, ifx 2025.2)
# it was 7.3 % faster than AVX-512 with -qopt-zmm-usage=high (and 3.5 % faster
# than with -qopt-zmm-usage=low), with bitwise-identical results, and it is the
# instruction set of AMD EPYC nodes (Irene Rome). AVX-512 with
#     make VECFLAGS="-xCORE-AVX512 -qopt-zmm-usage=high"
# (see cases/degrez_sbli/flags_sweep.sbatch to compare on another machine).
VECFLAGS ?= -march=core-avx2

# Optimisation level and floating-point model of "make opt" (the default
# keeps the results bitwise identical to solver_legacy), and extra link flags
# (needed with -ipo). The fastest build measured on calc-08, 2.2 % faster than
# the default but no longer bitwise identical (differences ~1e-14 after a few
# steps; check with cases/tools/bitwise_check.py --tol):
#     make opt OPTFLAGS="-O3 -fp-model fast=1 -ipo" \
#              LINKFLAGS="-ipo -O3 -fp-model fast=1 -march=core-avx2 -fma -ftz"
OPTFLAGS ?= -O2 -fp-model precise
LINKFLAGS ?=

ARCH = -heap-arrays -D_REENTRANT -r8 -convert big_endian -qmkl -B$(PWD)/libs -I$(CGNS_DIR)/include

LIBS = -L$(CGNS_DIR)/lib -Wl,-rpath,$(CGNS_DIR)/lib -lcgns \
       -L$(HDF5_DIR)/lib -Wl,-rpath,$(HDF5_DIR)/lib -lhdf5 \
       -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -lmkl_lapack95_lp64 -lmkl_blas95_lp64

#MKLPATH = /usr/local/intel2013/mkl/lib/intel64
#MKLINCLUDE = /usr/local/intel2013/include
#LIBS =  -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -lmkl_lapack95_lp64 -lmkl_blas95_lp64 -lcgns
# HAMADA #LIBS = -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lm -lmkl_lapack95_lp64 -lmkl_blas95_lp64 -lcgns

#=======================================================================
# Standard definitions
#
OFILES = $(F90FILES:.f90=.o) $(F77FILES:.f=.o) $(CFILES:.c=.o)

# Compilers
#F90 = mpif90 $(ARCH) 
#F77 = mpif77 $(ARCH)
#CC  = mpicc $(ARCH)
#LD  = mpif90 $(ARCH)

#F90 = ifort $(ARCH)
#F77 = ifort $(ARCH)
#CC  = icc $(ARCH)
#LD  = ifort $(ARCH)

#NEW CLUSTER
#F90 = mpiifort $(ARCH)
F90 = $(MPIF90) $(ARCH)
F77 = mpif77 $(ARCH)
CC  = mpicc $(ARCH)
#HAMADA #CC  = mpicc $(ARCH)
#LD  = mpiifort $(ARCH)
LD  = $(MPIF90) $(ARCH)
 

VPATH = obj
.SUFFIXES:
.SUFFIXES: .out .o .f90 .f .c .inc .h

#=======================================================================
# Targets and dependencies
#
# make does not track compiler flags: objects built with other flags would be
# kept and linked with the new ones (VPATH = obj). Each build target records
# its flags in obj/.flags and rebuilds everything when they differ.
define flagcheck
mkdir -p obj; echo '$(1) | $(LINKFLAGS)' > obj/.flags.new; \
if cmp -s obj/.flags.new obj/.flags; then rm -f obj/.flags.new; \
else echo "Compiler flags changed (or not recorded): rebuilding everything"; \
rm -f obj/*.o *.mod *genmod.f90 *genmod.mod $(NAME); mv obj/.flags.new obj/.flags; fi
endef

DEBUG_FLAGS = -O0 -ftrapuv -gen-interfaces -warn interfaces -heap-arrays -debug all -g -traceback -check uninit -check format -check output_conversion $(FLAGS)
OPT_FLAGS   = -heap-arrays $(OPTFLAGS) $(VECFLAGS) -align array64byte -fma -ftz -fomit-frame-pointer $(FLAGS)
STATIC_FLAGS = -heap-arrays -static -O2  $(FLAGS)

default:: opt
all:: a.out
debug ::
	@$(call flagcheck,$(DEBUG_FLAGS))
	@make all "FLAGS = $(DEBUG_FLAGS)"

opt::
	@$(call flagcheck,$(OPT_FLAGS))
	@make all "FLAGS =$(OPT_FLAGS)"
	#@make all "FLAGS =-heap-arrays -O2 -march=core-avx2 $(FLAGS)"
	#@make all "FLAGS =-heap-arrays -xHost -O2 -fp-model precise -march=core-avx2 -align array64byte -fma -ftz -fomit-frame-pointer $(FLAGS)"
	#@make all "FLAGS =-heap-arrays -O2 $(FLAGS)"
	#@rm -rf *genmod.f90 *mod.mod
static::
	@$(call flagcheck,$(STATIC_FLAGS))
	@make all "FLAGS =$(STATIC_FLAGS)"
clean::
	clear; rm -rf obj a.out *.kmo *.mod *genmod.f90 *genmod.mod $(NAME)

a.out: obj $(OFILES)
	@echo "$(LD) $(LINKFLAGS) $(OFILES) $(LIBS)"
	@cd obj; $(LD) $(LINKFLAGS) $(OFILES) $(LIBS); mv a.out ../$(NAME)
obj:
	mkdir obj

#=======================================================================
# Compilation rules
#
.f90.o:
	$(F90) $(FLAGS) -c $*.f90 -o obj/$*.o
.f.o:
	$(F77) $(FLAGS) -c $*.f -o obj/$*.o
.c.o:
	$(CC) $(FLAGS) -c $*.c -o obj/$*.o

