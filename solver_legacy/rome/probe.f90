!> @file probe.f90
!! @brief Time-series probes.

subroutine probe()

  use cgns
  use griddefs_mod
  use mpicomms_mod
  use conservedvars_mod
  use artificialProps_mod
  use refsandpar_mod
  use bcs_mod
  use filemanager_mod
  implicit none

  integer i, j, k, l, m, im, kk
  
  integer n1, n2, n3
  
  real, allocatable    :: uvw(:,:,:,:), rtmp(:,:,:)

  real, allocatable     :: qtmp(:,:,:,:,:), q(:,:,:,:,:)
  real, allocatable     :: dydx_u(:,:,:), dydx_v(:,:,:), dydx_tau(:,:,:)
  real, allocatable     :: x_tau(:,:), y_tau(:,:), x_tmp(:,:), y_tmp(:,:)
  real, allocatable     :: xt(:,:,:,:), yt(:,:,:,:), zt(:,:,:,:)
  real, allocatable     :: p(:,:,:,:)

  integer, allocatable  :: Ifst(:), Ilst(:), Kfst(:), Klst(:)
  integer, allocatable  :: nybeg(:), nyend(:), nytot(:)
  integer               :: n123, iproc, igrid
  integer, allocatable  :: indx(:), indy(:), indz(:)
  character(len=500) :: filename 

  !~~~

  allocate(Ifst(Ngrid), Ilst(Ngrid), Kfst(Ngrid), Klst(Ngrid))
  allocate(nybeg(Ngrid), nyend(Ngrid), nytot(Ngrid))

  allocate(qtmp(Nxp_max,Nyp_max,Nzp_max,5,Ngrid))
  qtmp = 0.0

  do igrid = 1,ngrid
    n1 = Nxp(igrid)
    n2 = Nyp(igrid)
    n3 = Nzp(igrid)

    qtmp(1:n1,1:n2,1:n3,1:5,igrid) = flowvars(igrid)%qvec

    Ifst(igrid) = grids(igrid)%Ifirst
    Ilst(igrid) = grids(igrid)%Ilast

    Kfst(igrid) = grids(igrid)%Kfirst
    Klst(igrid) = grids(igrid)%Klast
  enddo

  ! Evaluate rho-u and rho-v in the Cartesian system
  ! Also evaluate physical density and total energy
  ! All these quantities are to be located at the tau^12-node
  do igrid = 1,Ngrid
  
    n1 = Nxp(igrid)
    n2 = Nyp(igrid)
    n3 = Nzp(igrid)

    allocate(uvw(n1,n2,n3,3), rtmp(n1,n2,n3))
    allocate(dydx_u(n1,n2,4), dydx_v(n1,n2,4), dydx_tau(n1,n2,4))

    ! For writing stuff out at the tau^12 node
    rtmp = qtmp(1:n1,1:n2,1:n3,2,igrid)
    call yint(n1, n2, n3, rtmp, uvw(:,:,:,1), 'L', 'F', igrid)

    rtmp = qtmp(1:n1,1:n2,1:n3,3,igrid)
    call xint(n1, n2, n3, rtmp, uvw(:,:,:,2), 'L', 'F', igrid, MPI_X_COMM)

    rtmp = qtmp(1:n1,1:n2,1:n3,4,igrid)
    uvw(:,:,:,3) = rtmp

    ! Move rho and E to the tau^12 node
    call yint(n1, n2, n3, qtmp(1:n1,1:n2,1:n3,1,igrid), rtmp, 'L', 'F', igrid)
    call xint(n1, n2, n3, rtmp, qtmp(1:n1,1:n2,1:n3,1,igrid), 'L', 'F', igrid, MPI_X_COMM)

    call yint(n1, n2, n3, qtmp(1:n1,1:n2,1:n3,5,igrid), rtmp, 'L', 'F', igrid)
    call xint(n1, n2, n3, rtmp, qtmp(1:n1,1:n2,1:n3,5,igrid), 'L', 'F', igrid, MPI_X_COMM)

    ! Interpolate dydx to the tau^12 node to evaluate Cartesian components
    ! of velocity
    call yint(n1, n2, 4, grids(igrid)%dydx(1:n1,1:n2,1:4), dydx_v, 'L', 'G', igrid)
    call xint(n1, n2, 4, dydx_v, dydx_tau, 'L', 'G', igrid, MPI_X_COMM)

    do k=1,n3
    do j=1,n2
    do i=1,n1
      qtmp(i,j,k,2,igrid) = uvw(i,j,k,1)*dydx_tau(i,j,1) + uvw(i,j,k,2)*dydx_tau(i,j,2)
      qtmp(i,j,k,3,igrid) = uvw(i,j,k,1)*dydx_tau(i,j,3) + uvw(i,j,k,2)*dydx_tau(i,j,4)
      qtmp(i,j,k,4,igrid) = dsqrt(grids(igrid)%g_33)*uvw(i,j,k,3)

      qtmp(i,j,k,1,igrid) = qtmp(i,j,k,1,igrid)/grids(igrid)%Jac(i,j,4)
      qtmp(i,j,k,2,igrid) = qtmp(i,j,k,2,igrid)/grids(igrid)%Jac(i,j,4)
      qtmp(i,j,k,3,igrid) = qtmp(i,j,k,3,igrid)/grids(igrid)%Jac(i,j,4)
      qtmp(i,j,k,4,igrid) = qtmp(i,j,k,4,igrid)/grids(igrid)%Jac(i,j,4)
      qtmp(i,j,k,5,igrid) = qtmp(i,j,k,5,igrid)/grids(igrid)%Jac(i,j,4)
    enddo
    enddo
    enddo

    deallocate(dydx_u, dydx_v, dydx_tau)
    deallocate(uvw, rtmp)
      
  enddo

  n123 = Nxp_max*Nyp_max*Nzp_max*5*Ngrid
  if (myrank == 0) then

    allocate(q(Nx_max+1,1:Ny_max,0:Nz_max,5,Ngrid)) !XXX
    
    do igrid = 1,Ngrid
        q(Ifst(igrid):Ilst(igrid),:,Kfst(igrid):Klst(igrid),:,igrid) = qtmp(1:Nxp(igrid),:,1:Nzp(igrid), :, igrid)
    enddo
      
  endif

  do iproc = 1,numprocs-1

    if (myrank == iproc) then
        call MPI_SEND(qtmp, n123, MPI_REAL8, 0, iproc, MPI_COMM_WORLD, ierr)

        call MPI_SEND(Ifst, Ngrid, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, ierr)
        call MPI_SEND(Ilst, Ngrid, MPI_INTEGER, 0, 2, MPI_COMM_WORLD, ierr)
        call MPI_SEND(Kfst, Ngrid, MPI_INTEGER, 0, 3, MPI_COMM_WORLD, ierr)
        call MPI_SEND(Klst, Ngrid, MPI_INTEGER, 0, 4, MPI_COMM_WORLD, ierr)
    endif

    if (myrank == 0) then
        call MPI_RECV(qtmp, n123, MPI_REAL8, iproc, iproc, MPI_COMM_WORLD, status, ierr)

        call MPI_RECV(Ifst, Ngrid, MPI_INTEGER, iproc, 1, MPI_COMM_WORLD, status, ierr)
        call MPI_RECV(Ilst, Ngrid, MPI_INTEGER, iproc, 2, MPI_COMM_WORLD, status, ierr)
        call MPI_RECV(Kfst, Ngrid, MPI_INTEGER, iproc, 3, MPI_COMM_WORLD, status, ierr)
        call MPI_RECV(Klst, Ngrid, MPI_INTEGER, iproc, 4, MPI_COMM_WORLD, status, ierr)

        do igrid = 1,Ngrid
            q(Ifst(igrid):Ilst(igrid),:,Kfst(igrid):Klst(igrid),:,igrid) = qtmp(1:Nxp(igrid),:,1:Nzp(igrid), :, igrid)
        enddo
    endif

    call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      
  enddo
           
  DEALLOCATE(qtmp)

  ! Now all the data is in q (in processor 0) 
  if (myrank == 0) then
    
    allocate( p(Nx_max+1,Ny_max,0:Nz_max,Ngrid)) !XXX
    p(:,:,:,:) = 0.0d0
    
    do igrid = 1,ngrid

      n1 = grids(igrid)%nx
      n2 = grids(igrid)%ny
      n3 = grids(igrid)%nz

      p(1:n1,1:n2,1:n3,igrid) = (gamma-1.0d0) * &
        ( q(1:n1,1:n2,1:n3,5,igrid) - &
            0.5d0*( q(1:n1,1:n2,1:n3,2,igrid)**2 + q(1:n1,1:n2,1:n3,3,igrid)**2 + &
            q(1:n1,1:n2,1:n3,4,igrid)**2 ) / q(1:n1,1:n2,1:n3,1,igrid) )   
                         
    enddo
    
    ! fechando o gap !XXX
    n1 = grids(1)%nx !XXX
    n2 = grids(1)%ny !XXX
    n3 = grids(1)%nz !XXX
    q(n1+1,1:Ny_max,1:Nz_max,1:5,1) = q(1,1:Ny_max,1:Nz_max,1:5,1) !XXX
    p(n1+1,1:Ny_max,1:Nz_max,    1) = p(1,1:Ny_max,1:Nz_max,    1) !XXX


  !@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
    call system('mkdir -p ./probe/') 


    !!! suction side !!!!
    allocate(indx(12))
    allocate(indy(1))
    allocate(indz(1))
    indx = [227, 247, 260, 279, 294, 313, 331, 351, 375, 398, 428, 471]
    indy = [1]

    do l = 1,size(indx)
      i = indx(l)
      do m = 1,size(indy)
        j = indy(m)
        write(filename,'(A,I4.4,A,I4.4,A)')'./probe/probes_ix',i,'_iy',j,'.dat'
        open(901,file = trim(filename),position='append')
        write(901,"(9999es21.13)") time, p(i,j,1:Nz_max,1)
        close(901)
      end do
    end do


    deallocate(indx,indy,indz)

    !!! Wake !!!
    i = 630
    j = 190
    write(filename,'(A,I4.4,A,I4.4,A)')'./probe/probes_ix',i,'_iy',j,'.dat'
    open(901,file = trim(filename),position='append')
    write(901,"(9999es21.13)") time, p(i,j,1:Nz_max,1)
    close(901)

    i = 618
    j = 168
    write(filename,'(A,I4.4,A,I4.4,A)')'./probe/probes_ix',i,'_iy',j,'.dat'
    open(901,file = trim(filename),position='append')
    write(901,"(9999es21.13)") time, p(i,j,1:Nz_max,1)
    close(901)

    !!! Pressure side !!!!
    allocate(indx(12))
    allocate(indy(1))
    allocate(indz(1))
    indx = [1086, 1052, 1036, 1019, 1001, 985, 965, 945, 926, 906, 877, 797]
    indy = [1]
 
    do l = 1,size(indx)
      i = indx(l)
      do m = 1,size(indy)
        j = indy(m)
        write(filename,'(A,I4.4,A,I4.4,A)')'./probe/probes_ix',i,'_iy',j,'.dat'
        open(901,file = trim(filename),position='append')
        write(901,"(9999es21.13)") time, p(i,j,1:Nz_max,1)
        close(901)
      end do
    end do

    deallocate(indx,indy,indz)

    DEALLOCATE(q)

  endif

  return

end subroutine
