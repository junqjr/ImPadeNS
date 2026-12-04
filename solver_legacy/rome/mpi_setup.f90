!> @file mpi_setup.f90
!! @brief 2-D (x,z) Cartesian process grid and the x, z and xz communicators.
!! @see grid_decomp

 
!=======================================================================
!> @brief Communicators MPI_X_COMM, MPI_Z_COMM, MPI_XZ_COMM and neighbour ranks.
!! @see grid_decomp
module mpicomms_mod
    use mpidefs_mod
    integer :: MPI_X_COMM, MPI_Z_COMM, MPI_XZ_COMM
    integer :: source_left_x, dest_left_x
    integer :: source_right_x, dest_right_x
    integer :: source_left_z, dest_left_z
    integer :: source_right_z, dest_right_z
end module mpicomms_mod


!=======================================================================
!> @brief Creates the px x pz process grid and the MPI_X_COMM, MPI_Z_COMM and MPI_XZ_COMM communicators.
subroutine mpiinit()
!  Call the initialization routines and initialize the process grid
!  in the x-z plane

    use mpicomms_mod
    implicit none
    integer, dimension(2) :: intarr, coords
    logical :: reorder
    logical, dimension(2) :: tmplog

    integer :: color, key



    call MPI_INIT(ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, numprocs, ierr)

    open(unit=666,file='parameters.inp')
    read(666,*) px, pz
    py = 1
    close(666)

    if (myrank==0) print*, px, pz, numprocs

    if (numprocs.ne.(px*pz)) stop ' Number or processors numprocs is not equal to px*pz'

    ! Now create the 2-D process grid in x and z directions
    ! with (px,pz) number of processors.

    intarr(1) = pz
    intarr(2) = px
    tmplog(1) = .true.
    tmplog(2) = .true.
    reorder   = .false.

    call MPI_CART_CREATE(MPI_COMM_WORLD, 2, intarr, tmplog, reorder, MPI_XZ_COMM, ierr)
    call MPI_CART_GET(MPI_XZ_COMM, 2, intarr, tmplog, coords, ierr)

    my_row = coords(1)
    my_col = coords(2)

    !print*,' Processor indices', myrank, my_row, my_col
    
    ! Create the communicators in the x and z directions
    ! These are required by the tridiagonal solvers I'm using (Chuck's)

    color = coords(1)
    key   = coords(2)
    call MPI_COMM_SPLIT(MPI_XZ_COMM, color, key, MPI_X_COMM, ierr)

    color = coords(2)
    key   = coords(1)
    call MPI_COMM_SPLIT(MPI_XZ_COMM, color, key, MPI_Z_COMM, ierr)

    ! Identify source and destination for left and right shifted communication
    ! in the x and z directions

    ! x-direction
    call MPI_CART_SHIFT(MPI_XZ_COMM, 1, -1, source_left_x, dest_left_x, ierr)
    call MPI_CART_SHIFT(MPI_XZ_COMM, 1, 1, source_right_x, dest_right_x, ierr)

    ! z-direction
    call MPI_CART_SHIFT(MPI_XZ_COMM, 0, -1, source_left_z, dest_left_z, ierr)
    call MPI_CART_SHIFT(MPI_XZ_COMM, 0, 1, source_right_z, dest_right_z, ierr)

return
end subroutine mpiinit





