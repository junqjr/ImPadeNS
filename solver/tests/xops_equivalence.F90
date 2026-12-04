!=======================================================================
! Equivalence test of the x-direction Pade wrappers (xops.mpi.f90).
!
! Applies every x-wrapper repeatedly (so that the LU/ng caches are hit)
! to reproducible pseudo-random data, for
!   - periodic and non-periodic x lines,
!   - grids with and without hole points (labels = 0),
! and writes the results of each rank to xops_<tag>_r<rank>.bin. Build it once
! against the legacy objects and once against the optimised objects
! (with -DOPT) and compare the files: they must be bitwise equal.
!
! Run with the number of ranks = px (all ranks in one x communicator),
! px >= 2 (the legacy non-periodic LU path does not support px = 1).
!
! Example (gfortran / Open MPI; with Intel use -r8 -convert big_endian):
!   FF="-O2 -fdefault-real-8 -fdefault-double-8 -fallow-argument-mismatch"
!   mpif90 $FF -I<legacy>/obj -c xops_equivalence.F90 -o t_leg.o
!   mpif90 $FF -o test_leg t_leg.o <all objects in <legacy>/obj except main.o> -lcgns
!   mpif90 $FF -DOPT -I<opt>/obj -c xops_equivalence.F90 -o t_opt.o
!   mpif90 $FF -o test_opt t_opt.o <all objects in <opt>/obj except main.o> -lcgns
!   mpirun -np 4 ./test_leg ; mpirun -np 4 ./test_opt
!   for r in 000 001 002 003; do cmp xops_legacy_r$r.bin xops_opt_r$r.bin; done
!=======================================================================
program xops_equivalence

    use griddefs_mod
#ifdef OPT
    use padecache_mod, only: xbatch_max_elems
#endif
    implicit none
    ! MPI constants come from mpidefs_mod (via griddefs_mod)

    integer, parameter :: n1 = 24, n2 = 13, n3 = 7, nrep = 3
    integer :: rank, nproc, icase, irep, l, i, j   ! ierr comes from mpidefs_mod
    real, allocatable :: a(:,:,:), b(:,:,:), q5(:,:,:,:)
    character(len=1) :: lr(2) = (/'L','R'/)
    character(len=32) :: fname
    logical :: periodic, holes

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)

#ifdef OPT
    ! Force several batches with a partial last batch (n3 = 7)
    xbatch_max_elems = 3*n2*(n1+10)
    write(fname,'(a,i3.3,a)') 'xops_opt_r', rank, '.bin'
#else
    write(fname,'(a,i3.3,a)') 'xops_legacy_r', rank, '.bin'
#endif

    call padecoeffs_init()
    call gaussfilt_init()

    allocate(grids(1))
    allocate(grids(1)%flow_labels(n1,n2,2), grids(1)%grid_labels(n1,n2,2))
    allocate(a(n1,n2,n3), b(n1,n2,n3), q5(n1,n2,n3,5))

    open(77, file=trim(fname), form='unformatted', access='stream', status='replace')

    do icase = 1, 3
        periodic = (icase == 1)
        holes    = (icase == 3)

        grids(1)%flow_labels = 10
        if (.not. periodic) then
            if (rank == 0) then
                grids(1)%flow_labels(1,:,1) = 1
                grids(1)%flow_labels(2,:,1) = 2
                grids(1)%flow_labels(3,:,1) = 3
            endif
            if (rank == nproc-1) then
                grids(1)%flow_labels(n1-2,:,1) = -3
                grids(1)%flow_labels(n1-1,:,1) = -2
                grids(1)%flow_labels(n1,  :,1) = -1
            endif
        endif
        if (holes) then
            ! a few hole points on rank 0, different for each j
            do j = 1, n2, 3
                if (rank == 0) grids(1)%flow_labels(8+mod(j,4),j,1) = 0
            enddo
        endif
        grids(1)%grid_labels = grids(1)%flow_labels
        grids(1)%haveHolePoints = holes
        if (periodic) then
            grids(1)%flow_pnflags = (/'p','n'/)
        else
            grids(1)%flow_pnflags = (/'n','n'/)
        endif
        grids(1)%grid_pnflags = grids(1)%flow_pnflags

        do irep = 1, nrep
            do l = 1, 2
                call fill(a, 1000*icase + 10*irep + l)
                call xint(n1, n2, n3, a, b, lr(l), 'F', 1, MPI_COMM_WORLD);   call dump(b)
                call xint(n1, n2, n3, a, b, lr(l), 'G', 1, MPI_COMM_WORLD);   call dump(b)
                call xder(n1, n2, n3, a, b, lr(l), 'F', 1, 0.37d0, MPI_COMM_WORLD); call dump(b)
            enddo
            call fill(a, 2000*icase + irep)
            call xder4coll(n1, n2, n3, a, b, 1, 0.37d0, MPI_COMM_WORLD); call dump(b)

            call fill(a, 3000*icase + irep)
            call xfilt_everywhere(n1, n2, n3, a, 0.40d0, 1, MPI_COMM_WORLD); call dump(a)

            do l = 1, 5
                call fill(q5(:,:,:,l), 4000*icase + 10*irep + l)
            enddo
#ifdef OPT
            call xfilt_everywhere_nv(n1, n2, n3, 5, q5, 0.45d0, 1, MPI_COMM_WORLD)
#else
            do l = 1, 5
                call xfilt_everywhere(n1, n2, n3, q5(:,:,:,l), 0.45d0, 1, MPI_COMM_WORLD)
            enddo
#endif
            do l = 1, 5
                call dump(q5(:,:,:,l))
            enddo

            if (.not. holes) then
                call fill(a, 5000*icase + irep)
                call xgaussfilt(n1, n2, n3, a, 1, MPI_COMM_WORLD); call dump(a)
            endif
        enddo
    enddo

    close(77)
    write(*,*) 'wrote ', trim(fname)
    call MPI_Finalize(ierr)

contains

    subroutine fill(x, seed)
        real, intent(out) :: x(n1,n2,n3)
        integer, intent(in) :: seed
        integer :: i, j, k
        do k = 1, n3
        do j = 1, n2
        do i = 1, n1
            x(i,j,k) = sin(0.7d0*i + 1.3d0*j + 2.1d0*k + 0.11d0*seed + 0.9d0*rank) &
                     + 0.25d0*cos(3.1d0*i*j + 0.5d0*k + seed)
        enddo
        enddo
        enddo
    end subroutine fill

    subroutine dump(x)
        real, intent(in) :: x(n1,n2,n3)
        write(77) x
    end subroutine dump

end program xops_equivalence
