!> @file rwrestart.f90
!! @brief Restart files: write, read, gather / scatter over the x-z process grid.
!! @see io_out


module restart_mod
    use griddefs_mod
    use mpicomms_mod
    use conservedvars_mod
    use refsandpar_mod
    use bcs_mod
    use inflowpars_mod
    use filemanager_mod
end module restart_mod


subroutine restart_init()
    use restart_mod
return
end subroutine restart_init


!> @brief Writes rstfile.NNN: q, BDF2 history dqnm1, sponge reference qref and boundary states, gathered on rank 0.
subroutine write_restart()
    use restart_mod
    implicit none

    integer              :: igrid, Imin, Imax, kmin, Kmax, ntot, iproc
    real, allocatable    :: qrst(:,:,:,:), qloc(:,:,:,:)
    real, allocatable    :: qbdry(:,:,:,:), qlocbdry(:,:,:)
    integer              :: N1, N2, N3
    integer              :: N1g, N2g, N3g
    integer              :: i, j, k, l

    character(len=11)    :: fname
    integer              :: flen
   
    irst = irst + 1
    fname="rstfile.xxx" 
    flen=len(trim(adjustl(fname)))
    write(fname(flen-2:flen),"(i3.3)") irst

    if (myrank==0) then

        open(unit=iurst, file=fname, form="unformatted") 
        
        ! Write the grid size and other variables
        write(iurst) Ngrid
        write(iurst) iteration, time, Twall, Reinv, RePrinv, Prinv
        write(iurst) lastOutTime, dt, index_qout, lastOuttime2D, index_qout2D
        write(iurst) if_inflow

    endif


    do igrid=1,Ngrid

        if (myrank==0) write(iurst) grids(igrid)%Nx, grids(igrid)%Ny, grids(igrid)%Nz

        N1   = Nxp(igrid)
        N2   = Nyp(igrid)
        N3   = Nzp(igrid)

        N1g  = grids(igrid)%Nx
        N2g  = grids(igrid)%Ny
        N3g  = grids(igrid)%Nz

        imin = grids(igrid)%Ifirst
        imax = grids(igrid)%Ilast
        kmin = grids(igrid)%Kfirst
        kmax = grids(igrid)%Klast

        ! Write the flow field, dqnm1 and qref
        allocate(qrst(N1g,N2g,N3g,5), qloc(N1,N2,N3,5))

        qloc = flowvars(igrid)%qvec(1:N1,1:N2,1:N3,1:5)
        call gather_xz_root(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)

        qloc = flowvars(igrid)%dqnm1(1:N1,1:N2,1:N3,1:5)
        call gather_xz_root(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)

        qloc = flowvars(igrid)%qref(1:N1,1:N2,1:N3,1:5)
        call gather_xz_root(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)

        deallocate(qrst, qloc)


        ! Write mean flow data x boundaries
        allocate(qbdry(px,N2g,N3g,5), qlocbdry(N2,N3,5))
        qlocbdry = inoutbdry(igrid)%u_x0(1:N2,1:N3,1:5)
        call gather_xz_root(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)

        qlocbdry = inoutbdry(igrid)%u_xN(1:N2,1:N3,1:5)
        call gather_xz_root(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(px,j,k,l), j=1,N2g), k=1,N3g), l=1,5)

        qlocbdry = inoutbdry(igrid)%x0du_old(1:N2,1:N3,1:5)
        call gather_xz_root(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)

        qlocbdry = inoutbdry(igrid)%xNdu_old(1:N2,1:N3,1:5)
        call gather_xz_root(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)

        deallocate(qbdry, qlocbdry)


        ! Write mean flow data y boundaries
        allocate(qbdry(N1g,1,N3g,5), qlocbdry(N1,N3,5))
        qlocbdry = inoutbdry(igrid)%u_y0(1:N1,1:N3,1:5)
        call gather_xz_root(N1, 1, N3, 5, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(i,1,k,l), i=1,N1g), k=1,N3g), l=1,5)

        qlocbdry = inoutbdry(igrid)%u_yN(1:N1,1:N3,1:5)
        call gather_xz_root(N1, 1, N3, 5, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) (((qbdry(i,1,k,l), i=1,N1g), k=1,N3g), l=1,5)

        deallocate(qbdry,qlocbdry)

        ! Write pressure gradient at x boundaries
        allocate(qbdry(px,N2g,N3g,2), qlocbdry(N2,N3,2))
        qlocbdry = inoutbdry(igrid)%pder_x(1:N2,1:N3,1:2)
        call gather_xz_root(1, N2, N3, 2, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) ((qbdry(1,j,k,1), j=1,N2g), k=1,N3g)
        if (myrank==0) write(iurst) ((qbdry(px,j,k,2), j=1,N2g), k=1,N3g)
        deallocate(qbdry, qlocbdry)
    
        ! Write pressure gradient at y boundaries
        allocate(qbdry(N1g,1,N3g,2), qlocbdry(N1,N3,2))
        qlocbdry = inoutbdry(igrid)%pder_y(1:N1,1:N3,1:2)
        call gather_xz_root(N1, 1, N3, 2, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        if (myrank==0) write(iurst) ((qbdry(i,1,k,1), i=1,N1g), k=1,N3g)
        if (myrank==0) write(iurst) ((qbdry(i,1,k,2), i=1,N1g), k=1,N3g)
        deallocate(qbdry, qlocbdry)
     
    enddo

    if (myrank==0) close(iurst)


    if(myrank==0) write(*,*) 
    if(myrank==0) write(*,*) ' Restart file written'

return
end subroutine write_restart




!> @brief Reads rstfile.irst and scatters it over the ranks.
subroutine read_restart()

    use restart_mod
    implicit none

    integer              :: igrid, Imin, Imax, kmin, Kmax, ntot, iproc
    real, allocatable    :: qrst(:,:,:,:), qloc(:,:,:,:)
    real, allocatable    :: qbdry(:,:,:,:), qlocbdry(:,:,:)
    integer              :: N1, N2, N3
    integer              :: N1g, N2g, N3g

    integer              :: i, j, k, l

    integer              :: ngrst, norst
    character(len=11)    :: fname
    integer              :: flen

    logical logical_rstfile

    fname="rstfile.xxx" 
    flen=len(trim(adjustl(fname)))
    write(fname(flen-2:flen),"(i3.3)") irst

    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ! Tulio -- seg out 29 15:58:30 -03 2018
    if (myrank == 0) then
      inquire(file=fname,exist=logical_rstfile)
      if (logical_rstfile .eqv. .false.) then
        open(666,file='cagada.txt')
      endif
    endif
    call MPI_BARRIER(MPI_COMM_WORLD, ierr) !XXX
    inquire(file=fname,exist=logical_rstfile)
    if (logical_rstfile .eqv. .false.) then
      open(666,file='cagada.txt')
      write(666,*) ' Nao existe o restart file'
      stop 'Nao existe o restart file'
    endif
    !%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if (myrank==0) then
        open(unit=iurst, file=fname, form="unformatted",status='old')  ! Tulio -- seg out 29 15:58:30 -03 2018
        !open(unit=iurst, file=fname, form="unformatted")              ! Tulio -- seg out 29 15:58:30 -03 2018
        
        ! Read the grid size and other variables
        read(iurst) ngrst
        if (ngrst /= ngrid) stop 'Number of grids in restart file does not match grid file'

        read(iurst) iteration, time, Twall, Reinv, RePrinv, Prinv
        read(iurst) lastOutTime, dt, index_qout, lastOuttime2D, index_qout2D
        read(iurst) if_inflow
!
    endif

!    call MPI_BARRIER(MPI_COMM_WORLD, ierr) !XXX
!    stop !XXX

    call MPI_BCAST(iteration, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  
    ! Iteration contains the number of iterations when the previous run ended.
    ! Starting value should be the previous value + 1
    iter_start = iteration + 1
    iter_stop  = iteration + num_iter
    iteration  = iter_start

    call MPI_BCAST(time,      1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Twall,     1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Reinv,     1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(RePrinv,   1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Prinv,     1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(if_inflow, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(dt,        1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(lastOutTime, 1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(index_qout,  1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(lastOutTime2D, 1, MPI_REAL8,   0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(index_qout2D,  1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)


    do igrid=1,Ngrid
        if (myrank==0) then
            read(iurst) N1g, N2g, N3g

            if (n1g /= grids(igrid)%Nx) stop 'x-Grid size in restart file does not match grid file'
            if (n2g /= grids(igrid)%Ny) stop 'y-Grid size in restart file does not match grid file'
            if (n3g /= grids(igrid)%Nz) stop 'z-Grid size in restart file does not match grid file'
        endif

        N1   = Nxp(igrid)
        N2   = Nyp(igrid)
        N3   = Nzp(igrid)

        N1g  = grids(igrid)%Nx
        N2g  = grids(igrid)%Ny
        N3g  = grids(igrid)%Nz

        imin = grids(igrid)%Ifirst
        imax = grids(igrid)%Ilast
        kmin = grids(igrid)%Kfirst
        kmax = grids(igrid)%Klast

        ! Read the flow field, dqnm1 and qref
        allocate(qrst(N1g,N2g,N3g,5), qloc(N1,N2,N3,5))

        if(myrank==0) write(*,*) 'Reading qvec...'
        if (myrank==0) read(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        flowvars(igrid)%qvec(1:N1,1:N2,1:N3,1:5) = qloc

        if(myrank==0) write(*,*) 'Reading dqnm1...'
        if (myrank==0) read(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        flowvars(igrid)%dqnm1(1:N1,1:N2,1:N3,1:5) = qloc

        if(myrank==0) write(*,*) 'Reading qref...'
        if (myrank==0) read(iurst) ((((qrst(i,j,k,l), i=1,N1g), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(N1, N2, N3, 5, qloc, N1g, N2g, N3g, qrst, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        flowvars(igrid)%qref(1:N1,1:N2,1:N3,1:5) = qloc

        deallocate(qrst, qloc)


        ! Read mean flow data at x boundaries
        allocate(qbdry(px,N2g,N3g,5), qlocbdry(N2,N3,5))

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%u_x0(1:N2,1:N3,1:5) = qlocbdry

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(px,j,k,l), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%u_xN(1:N2,1:N3,1:5) = qlocbdry

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%x0du_old(1:N2,1:N3,1:5) = qlocbdry

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(1,j,k,l), j=1,N2g), k=1,N3g), l=1,5)
        call scatter_xz(1, N2, N3, 5, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%xNdu_old(1:N2,1:N3,1:5) = qlocbdry

        deallocate(qbdry, qlocbdry)


        ! Read mean flow data at y boundaries
        allocate(qbdry(N1g,1,N3g,5), qlocbdry(N1,N3,5))

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(i,1,k,l), i=1,N1g), k=1,N3g), l=1,5)
        call scatter_xz(N1, 1, N3, 5, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%u_y0(1:N1,1:N3,1:5) = qlocbdry

        qbdry = 0.d0
        if (myrank==0) read(iurst) (((qbdry(i,1,k,l), i=1,N1g), k=1,N3g), l=1,5)
        call scatter_xz(N1, 1, N3, 5, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%u_yN(1:N1,1:N3,1:5) = qlocbdry

        deallocate(qbdry,qlocbdry)


        ! Read pressure gradient at x boundaries
        allocate(qbdry(px,N2g,N3g,2), qlocbdry(N2,N3,2))

        qbdry = 0.0d0
        if (myrank==0) read(iurst) ((qbdry(1,j,k,1),  j=1,N2g), k=1,N3g)
        if (myrank==0) read(iurst) ((qbdry(px,j,k,2), j=1,N2g), k=1,N3g)
        call scatter_xz(1, N2, N3, 2, qlocbdry, px, N2g, N3g, qbdry, my_col+1, my_col+1, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%pder_x(1:N2,1:N3,1:2) = qlocbdry
        deallocate(qbdry, qlocbdry)


        ! Read pressure gradient at y boundaries
        allocate(qbdry(N1g,1,N3g,2), qlocbdry(N1,N3,2))

        qbdry = 0.d0
        if (myrank==0) read(iurst) ((qbdry(i,1,k,1), i=1,N1g), k=1,N3g)
        if (myrank==0) read(iurst) ((qbdry(i,1,k,2), i=1,N1g), k=1,N3g)
        call scatter_xz(N1, 1, N3, 2, qlocbdry, N1g, 1, N3g, qbdry, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
        inoutbdry(igrid)%pder_y(1:N1,1:N3,1:2) = qlocbdry
        deallocate(qbdry, qlocbdry)

        if(myrank == 0) write(*,*) 'Done reading igrid =', igrid

    enddo
        
    if (myrank==0) close(iurst)

return
end subroutine read_restart




subroutine gather_xz_root(n1, n2, n3, lot, q, n1g, n2g, n3g, qall, imin, imax, kmin, kmax, root, icomm)

    implicit none
    include 'mpif.h'
    integer                          :: n1, n2, n3, lot, n1g, n2g, n3g, imin, imax, kmin, kmax, root, icomm
    real, dimension(n1,n2,n3,lot)    :: q
    real, dimension(n1g,n2g,n3g,lot) :: qall

    real, allocatable                :: qrecv(:,:,:,:)

    integer                          :: ibeg, iend, kbeg, kend

    integer                          :: irank, nproc, n, ng, iproc
    integer                          :: ierr, status(MPI_STATUS_SIZE)

    ! Get the communicator information
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Get array size information
    n  = size(q)
    ng = size(qall)

    if (irank==root) then
        if (ng /= nproc*n) then
            write(*,*) 'n and ng are ', n, ng
            write(*,*) 'n1 n2 n3 and lot', n1, n2, n3, lot
            write(*,*) 'n1g n2g n3g and lot', n1g, n2g, n3g, lot
            stop 'Sizes do not match in gather_xz_root'
        endif
    endif

    if (irank == root) then
        qall(imin:imax, :, kmin:kmax, :) = q
        allocate(qrecv(n1,n2,n3,lot))
    endif

    do iproc = 0, root-1
        if (irank == iproc) then
            call MPI_SEND(q, n, MPI_REAL8, root, iproc, icomm, ierr)
            call MPI_SEND(imin, 1, MPI_INTEGER, root, 1, icomm, ierr)
            call MPI_SEND(imax, 1, MPI_INTEGER, root, 2, icomm, ierr)
            call MPI_SEND(kmin, 1, MPI_INTEGER, root, 3, icomm, ierr)
            call MPI_SEND(kmax, 1, MPI_INTEGER, root, 4, icomm, ierr)
        endif

        if (irank == root) then
            call MPI_RECV(qrecv, n, MPI_REAL8,  iproc, iproc, icomm, status, ierr)
            call MPI_RECV(ibeg, 1, MPI_INTEGER, iproc, 1, icomm, status, ierr)
            call MPI_RECV(iend, 1, MPI_INTEGER, iproc, 2, icomm, status, ierr)
            call MPI_RECV(kbeg, 1, MPI_INTEGER, iproc, 3, icomm, status, ierr)
            call MPI_RECV(kend, 1, MPI_INTEGER, iproc, 4, icomm, status, ierr)

            qall(ibeg:iend,:,kbeg:kend,:) = qrecv
        endif
    enddo


    do iproc = root+1, nproc-1
        if (irank == iproc) then
            call MPI_SEND(q, n, MPI_REAL8, root, iproc, icomm, ierr)
            call MPI_SEND(imin, 1, MPI_INTEGER, root, 1, icomm, ierr)
            call MPI_SEND(imax, 1, MPI_INTEGER, root, 2, icomm, ierr)
            call MPI_SEND(kmin, 1, MPI_INTEGER, root, 3, icomm, ierr)
            call MPI_SEND(kmax, 1, MPI_INTEGER, root, 4, icomm, ierr)
        endif

        if (irank == root) then
            call MPI_RECV(qrecv, n, MPI_REAL8,  iproc, iproc, icomm, status, ierr)
            call MPI_RECV(ibeg, 1, MPI_INTEGER, iproc, 1, icomm, status, ierr)
            call MPI_RECV(iend, 1, MPI_INTEGER, iproc, 2, icomm, status, ierr)
            call MPI_RECV(kbeg, 1, MPI_INTEGER, iproc, 3, icomm, status, ierr)
            call MPI_RECV(kend, 1, MPI_INTEGER, iproc, 4, icomm, status, ierr)

            qall(ibeg:iend,:,kbeg:kend,:) = qrecv
        endif
    enddo

    if (irank == root) deallocate(qrecv)

return
end subroutine gather_xz_root



!=======================================================================
subroutine scatter_xz(n1, n2, n3, lot, q, n1g, n2g, n3g, qall, imin, imax, kmin, kmax, root, icomm)

    implicit none
    include 'mpif.h'

    integer :: n1, n2, n3, lot, n1g, n2g, n3g, imin, imax, kmin, kmax, root, icomm

    real, dimension(n1,n2,n3,lot) :: q
    real, dimension(n1g,n2g,n3g,lot) :: qall

    real, allocatable :: qsend(:,:,:,:)

    integer :: ibeg, iend, kbeg, kend

    integer :: irank, nproc, n, ng, iproc
    integer :: ierr, status(MPI_STATUS_SIZE)

    ! Get the communicator information
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Get array size information
    n  = size(q)
    ng = size(qall)

    if (irank==root) then
        if (ng /= nproc*n) then
            write(*,*) 'n and ng are ', n, ng
            write(*,*) 'n1 n2 n3 and lot', n1, n2, n3, lot
            write(*,*) 'n1g n2g n3g and lot', n1g, n2g, n3g, lot
            stop 'Sizes do not match in gather_xz_root'
        endif
    endif

    if (irank == root) then
        q = qall(imin:imax, :, kmin:kmax, :)
        allocate(qsend(n1,n2,n3,lot))
    endif

    do iproc = 0, root-1
        if (irank == iproc) then
            call MPI_SEND(imin, 1, MPI_INTEGER, root, 1, icomm, ierr)
            call MPI_SEND(imax, 1, MPI_INTEGER, root, 2, icomm, ierr)
            call MPI_SEND(kmin, 1, MPI_INTEGER, root, 3, icomm, ierr)
            call MPI_SEND(kmax, 1, MPI_INTEGER, root, 4, icomm, ierr)
            call MPI_RECV(q, n, MPI_REAL8, root, iproc, icomm, status, ierr)
        endif

        if (irank == root) then
            call MPI_RECV(ibeg, 1, MPI_INTEGER, iproc, 1, icomm, status, ierr)
            call MPI_RECV(iend, 1, MPI_INTEGER, iproc, 2, icomm, status, ierr)
            call MPI_RECV(kbeg, 1, MPI_INTEGER, iproc, 3, icomm, status, ierr)
            call MPI_RECV(kend, 1, MPI_INTEGER, iproc, 4, icomm, status, ierr)

            qsend = qall(ibeg:iend,:,kbeg:kend,:)
            call MPI_SEND(qsend, n, MPI_REAL8, iproc, iproc, icomm, ierr)
        endif
    enddo


    do iproc = root+1, nproc-1
        if (irank == iproc) then
            call MPI_SEND(imin, 1, MPI_INTEGER, root, 1, icomm, ierr)
            call MPI_SEND(imax, 1, MPI_INTEGER, root, 2, icomm, ierr)
            call MPI_SEND(kmin, 1, MPI_INTEGER, root, 3, icomm, ierr)
            call MPI_SEND(kmax, 1, MPI_INTEGER, root, 4, icomm, ierr)
            call MPI_RECV(q, n, MPI_REAL8, root, iproc, icomm, status, ierr)
        endif

        if (irank == root) then
            call MPI_RECV(ibeg, 1, MPI_INTEGER, iproc, 1, icomm, status, ierr)
            call MPI_RECV(iend, 1, MPI_INTEGER, iproc, 2, icomm, status, ierr)
            call MPI_RECV(kbeg, 1, MPI_INTEGER, iproc, 3, icomm, status, ierr)
            call MPI_RECV(kend, 1, MPI_INTEGER, iproc, 4, icomm, status, ierr)

            qsend = qall(ibeg:iend,:,kbeg:kend,:)
            call MPI_SEND(qsend, n, MPI_REAL8, iproc, iproc, icomm, ierr)
        endif
    enddo

    if(irank==0) deallocate(qsend)
return
end subroutine scatter_xz




!!=======================================================================
!subroutine scatter_xz(n1, n2, n3, lot, q, n1g, n2g, n3g, qall, imin, imax, kmin, kmax, root, icomm)
!
!    implicit none
!    include 'mpif.h'
!
!    integer :: n1, n2, n3, lot, n1g, n2g, n3g, imin, imax, kmin, kmax, root, icomm
!
!    real, dimension(n1,n2,n3,lot) :: q
!    real, dimension(n1g,n2g,n3g,lot) :: qall
!
!    real, allocatable :: qrecv(:,:,:,:)
!
!    integer :: irank, nproc, n, ng, iproc
!    integer :: ierr, status(MPI_STATUS_SIZE)
!
!    ! Get the communicator information
!    call MPI_comm_size (icomm, nproc, ierr)
!    call MPI_comm_rank (icomm, irank, ierr)
!
!    ! Get array size information
!    n  = size(q)
!    ng = size(qall)
!    if (ng /= nproc*n) stop 'Sizes do not match in scatter'
!
!    call MPI_BCAST(qall, ng, MPI_REAL8, root, icomm, ierr)
!
!    q = qall(imin:imax, :, kmin:kmax, :)
!
!return
!end subroutine scatter_xz
!



