!=======================================================================
! Micro-benchmark of the x-direction Pade wrappers (xder + xint) on a
! non-periodic x line split over all ranks: use it to choose the batch
! size of the optimised wrappers on a given machine.
!
!   ./xbench n1 n2 n3 nrep [batch_elems]
!     n1, n2, n3  local sizes (n1 points per rank in x)
!     nrep        number of (xder + xint) pairs timed
!     batch_elems only with -DOPT: value of xbatch_max_elems
!
! Build like solver/tests/xops_equivalence.F90 (legacy objects, or
! optimised objects with -DOPT), then e.g. on Irene, with the ranks of
! one x-communicator spread like in production:
!   ccc_mprun ./xbench_leg 105 280 36 20
!   for nb in 32768 65536 131072 262144 1048576; do
!     ccc_mprun ./xbench_opt 105 280 36 20 $nb; done
!=======================================================================
program xbench
    use griddefs_mod
#ifdef OPT
    use padecache_mod, only: xbatch_max_elems
#endif
    implicit none
    integer :: n1, n2, n3, rank, nproc, it, nrep, nb   ! ierr comes from mpidefs_mod
    real, allocatable :: a(:,:,:), b(:,:,:)
    real :: t0, t1
    character(len=32) :: arg
    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, nproc, ierr)
    call get_command_argument(1, arg); read(arg,*) n1
    call get_command_argument(2, arg); read(arg,*) n2
    call get_command_argument(3, arg); read(arg,*) n3
    call get_command_argument(4, arg); read(arg,*) nrep
#ifdef OPT
    call get_command_argument(5, arg); read(arg,*) nb
    xbatch_max_elems = nb
#endif
    call padecoeffs_init()
    allocate(grids(1)); allocate(grids(1)%flow_labels(n1,n2,2), grids(1)%grid_labels(n1,n2,2))
    grids(1)%flow_labels = 10
    if (rank == 0) grids(1)%flow_labels(1:3,:,1) = spread((/1,2,3/),2,n2)
    if (rank == nproc-1) grids(1)%flow_labels(n1-2:n1,:,1) = spread((/-3,-2,-1/),2,n2)
    grids(1)%grid_labels = grids(1)%flow_labels
    grids(1)%haveHolePoints = .false.
    grids(1)%flow_pnflags = (/'n','n'/); grids(1)%grid_pnflags = grids(1)%flow_pnflags
    allocate(a(n1,n2,n3), b(n1,n2,n3)); call random_number(a)
    call xder(n1, n2, n3, a, b, 'L', 'F', 1, 1.0d0, MPI_COMM_WORLD)
    call MPI_Barrier(MPI_COMM_WORLD, ierr); t0 = MPI_Wtime()
    do it = 1, nrep
       call xder(n1, n2, n3, a, b, 'L', 'F', 1, 1.0d0, MPI_COMM_WORLD)
       call xint(n1, n2, n3, b, a, 'R', 'F', 1, MPI_COMM_WORLD)
    enddo
    call MPI_Barrier(MPI_COMM_WORLD, ierr); t1 = MPI_Wtime()
    if (rank == 0) write(*,'(a,f8.3,a)') ' time per (xder+xint) pair: ', 1d3*(t1-t0)/nrep, ' ms'
    call MPI_Finalize(ierr)
end program
