!> @file writeoutavg2D.f90
!! @brief Span-averaged 2-D CGNS output.
!! @see io_out

!=======================================================================
!> @brief Span-averaged CGNS output (any number of grid blocks).
subroutine writeoutavg2D(fname, index, filetype, datatype)
! ----------------------------------------------------------------------
! Subroutine for writing grid and solution files using serial I/O.
! ----------------------------------------------------------------------

  use cgns
  use griddefs_mod
  use mpicomms_mod
  use conservedvars_mod
  use artificialProps_mod
  use refsandpar_mod
  use bcs_mod
  use filemanager_mod
  use output_CGNS_mod
  implicit none

  integer               :: filetype, index, datatype
  character(len=4)      :: fname
  character(len=15)     :: fnamexx
  character(len=18)     :: fnamexx_2D
  integer               :: flen

  integer              :: n1, n2, n3, Nvars
  real, allocatable    :: uvw(:,:,:,:), rtmp(:,:,:)

  real, allocatable     :: qtmp(:,:,:,:,:), q(:,:,:,:,:)
  real, allocatable     :: dydx_u(:,:,:), dydx_v(:,:,:), dydx_tau(:,:,:)
  real, allocatable     :: x_tau(:,:), y_tau(:,:), x_tmp(:,:), y_tmp(:,:)
  real, allocatable     :: xt(:,:,:,:), yt(:,:,:,:), zt(:,:,:,:)
  real, allocatable     :: p(:,:,:,:)
  integer, allocatable  :: ib(:,:,:,:)

  real(4), allocatable  :: qout(:,:,:,:,:)
  real(4), allocatable  :: xout(:,:,:), yout(:,:,:), zout(:,:)
  real(4)               :: Mar, aoar, Rer, timer
  integer, allocatable  :: Ifst(:), Ilst(:), Kfst(:), Klst(:)

  integer               :: n123, i, j, k, l, iproc, igrid
  integer, allocatable  :: nybeg(:), nyend(:), nytot(:)
  real                  :: aoa

  integer               :: m, im, kk


  aoa = 0.0d0

  allocate(Ifst(Ngrid), Ilst(Ngrid), Kfst(Ngrid), Klst(Ngrid))
  allocate(nybeg(Ngrid), nyend(Ngrid), nytot(Ngrid))

  do igrid = 1, Ngrid
    nybeg(igrid) = 1
    nyend(igrid) = Nyp(igrid)
    nytot(igrid) = Nyp(igrid)
  enddo
    
  call CGNS_output_setup

  select case(filetype)

  !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    case(0)        ! For writing the flow field

      if (index >= 0) then
        fnamexx_2D = fname // "xxxxxx_2D.cgns"
        flen=len(trim(adjustl(fnamexx_2D)))
        write(fnamexx_2D(flen-13:flen-8),"(i6.6)") index
      else
        fnamexx_2D = fname // "_2D.cgns"
      endif  

      allocate(qtmp(Nxp_max,Nyp_max,Nzp_max,5,Ngrid))

      qtmp = 0.0

      do igrid = 1, ngrid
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
              qtmp(i,j,k,4,igrid) = sqrt(grids(igrid)%g_33)*uvw(i,j,k,3)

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
      
      deallocate(qtmp)

      ! Now all the data is in q (in processor 0) 
      ! Write this out

      if (myrank == 0) then
      
          !write(*,*)
          !write(*,*) ' Writing solution file ', fnamexx

          allocate(ib(Nx_max+1,Ny_max,Nz_max,Ngrid)) !XXX
          ib(:,:,:,:) = 0
          
          allocate( p(Nx_max+1,Ny_max,0:Nz_max,Ngrid)) !XXX
          p(:,:,:,:) = 0.0d0
          
          do igrid = 1,ngrid
          
              n1 = grids(igrid)%nx
              n2 = grids(igrid)%ny
              n3 = grids(igrid)%nz
          
              ib(1:n1,1:n2,1,igrid) = grids(igrid)%iblankg(1:n1,1:n2)
              
              do k = 1,n3
                  ib(1:n1,1:n2,k,igrid) = ib(1:n1,1:n2,1,igrid)
              enddo
              
          enddo


          ! pressao
          do igrid = 1,ngrid

            n1 = grids(igrid)%nx
            n2 = grids(igrid)%ny
            n3 = grids(igrid)%nz

            !p(:,:,1:Nz_max,igrid) = (gamma-1.0d0) * &
            !  ( q(:,:,1:Nz_max,5,igrid) - 0.5d0*( q(:,:,1:Nz_max,2,igrid)**2 + q(:,:,1:Nz_max,3,igrid)**2 + &
            !                   q(:,:,1:Nz_max,4,igrid)**2 ) / q(:,:,1:Nz_max,1,igrid) )   

            p(1:n1,1:n2,1:n3,igrid) = (gamma-1.0d0) * &
              ( q(1:n1,1:n2,1:n3,5,igrid) - 0.5d0*( q(1:n1,1:n2,1:n3,2,igrid)**2 + q(1:n1,1:n2,1:n3,3,igrid)**2 + &
                                q(1:n1,1:n2,1:n3,4,igrid)**2 ) / q(1:n1,1:n2,1:n3,1,igrid) )   
                                
          enddo
          
          ! close the periodic gap (column nx+1 = column 1) of every x-periodic block
          do ig_gap = 1, Ngrid
            if (grids(ig_gap)%grid_pnflags(1) /= 'p') cycle
            n1 = grids(ig_gap)%nx
            n2 = grids(ig_gap)%ny
            n3 = grids(ig_gap)%nz
            ib(n1+1,1:n2,1,ig_gap) = grids(ig_gap)%iblankg(1,1:n2)
            do k = 1,n3
              ib(n1+1,1:n2,k,ig_gap) = ib(1,1:n2,1,ig_gap)
            enddo
            q(n1+1,1:Ny_max,1:Nz_max,1:5,ig_gap) = q(1,1:Ny_max,1:Nz_max,1:5,ig_gap)
            p(n1+1,1:Ny_max,1:Nz_max,    ig_gap) = p(1,1:Ny_max,1:Nz_max,    ig_gap)
          enddo
          
          ! media em "Z"
          do igrid = 1,ngrid
            
            n1 = grids(igrid)%nx
            n2 = grids(igrid)%ny
            n3 = grids(igrid)%nz
          
            q(1:n1+1,1:n2,0,1:4,igrid) = sum(q(1:n1+1,1:n2,1:n3,1:4,igrid),dim=3)/dble(grids(igrid)%nz)
            p(1:n1+1,1:n2,0,    igrid) = sum(p(1:n1+1,1:n2,1:n3,    igrid),dim=3)/dble(grids(igrid)%nz)
            
          enddo

          !open solution file 2D
          call cg_open_f('./2D/'//trim(fnamexx_2D),CG_MODE_WRITE,index_soln,ier)
            if (ier .ne. CG_OK) call cg_error_exit_f

          call cg_base_write_f(index_soln,'Base',2,2,index_base,ier)
            if (ier .ne. CG_OK) call cg_error_exit_f

          do igrid = 1,Ngrid                 

              write(zonename, "(a5,i1.1,a5)") 'Zone_', igrid, '_0001'

              isize2D(1,1) = nxf(1,igrid)   ! nx, or nx+1 for x-periodic blocks (closed gap)
              isize2D(2,1) = grids(igrid)%ny

              isize2D(1,2) = isize2D(1,1) - 1
              isize2D(2,2) = isize2D(2,1) - 1

              isize2D(1,3) = 0
              isize2D(2,3) = 0
              
              x1 = 1
              x2 = isize2D(1,1)
              
              y1 = 1
              y2 = isize2D(2,1)

              call cg_zone_write_f(index_soln,index_base,trim(zonename),isize2D,Structured,index_zone,ier)
                if (ier .ne. CG_OK) call cg_error_exit_f

              call cg_sol_write_f(index_soln,index_base,index_zone,'FlowSolution',Vertex,index_flow,ier)
                if (ier .ne. CG_OK) call cg_error_exit_f

              call cg_field_write_f(index_soln,index_base,index_zone,index_flow, RealDouble,  'Density',q(x1:x2,y1:y2,0,1,igrid),index_field,ier)
                if (ier .ne. CG_OK) call cg_error_exit_f
              call cg_field_write_f(index_soln,index_base,index_zone,index_flow, RealDouble,'MomentumX',q(x1:x2,y1:y2,0,2,igrid),index_field,ier)
              call cg_field_write_f(index_soln,index_base,index_zone,index_flow, RealDouble,'MomentumY',q(x1:x2,y1:y2,0,3,igrid),index_field,ier)
              call cg_field_write_f(index_soln,index_base,index_zone,index_flow, RealDouble,'MomentumZ',q(x1:x2,y1:y2,0,4,igrid),index_field,ier)
              call cg_field_write_f(index_soln,index_base,index_zone,index_flow, RealDouble, 'Pressure',  p(x1:x2,y1:y2,0,igrid),index_field,ier)
              call cg_field_write_f(index_soln,index_base,index_zone,index_flow,    Integer,   'Iblank', ib(x1:x2,y1:y2,1,igrid),index_field,ier)
        
              !linking grid
              linkpath = '/Base/' // trim(zonename)
              call cg_gopath_f(index_soln,trim(linkpath),ier)
                if (ier .ne. CG_OK) call cg_error_print_f

              linkpath = trim(linkpath) // '/GridCoordinates'
              call cg_link_write_f('GridCoordinates','./grid_2D.cgns',trim(linkpath),ier)
                if (ier .ne. CG_OK) call cg_error_print_f
            
          enddo

          call cg_biter_write_f(index_soln,index_base,'TimeIterValues',1,ier)
          if (ier .ne. CG_OK) call cg_error_exit_f

          call cg_goto_f(index_soln,index_base,ier,'BaseIterativeData_t',1,'end')
          if (ier .ne. CG_OK) call cg_error_exit_f

          call cg_array_write_f('TimeValues',RealDouble,1,int(1,cgsize_t),time,ier)
          if (ier .ne. CG_OK) call cg_error_exit_f
            
          call cg_simulation_type_write_f(index_soln,index_base,TimeAccurate,ier)
          if (ier .ne. CG_OK) call cg_error_exit_f

          call cg_close_f(index_soln,ier)
            if (ier .ne. CG_OK) call cg_error_exit_f                  
            
          deallocate(q)

      endif

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      case(20)       ! For writing grid file          

          fnamexx = 'grid.cgns'

          allocate(xt(Nx_max+1,Ny_max,Nz_max,Ngrid)) !XXX
          allocate(yt(Nx_max+1,Ny_max,Nz_max,Ngrid)) !XXX
          allocate(zt(Nx_max+1,Ny_max,Nz_max,Ngrid)) !XXX

          do igrid = 1,ngrid
              n1 = grids(igrid)%nx
              n2 = grids(igrid)%ny
              n3 = grids(igrid)%nz

              xt(1:n1,1:n2,1,igrid) = grids(igrid)%xgr
              yt(1:n1,1:n2,1,igrid) = grids(igrid)%ygr
              zt(   1,1,1:n3,igrid) = grids(igrid)%zgr

              Ifst(igrid) = grids(igrid)%Ifirst
              Ilst(igrid) = grids(igrid)%Ilast

              Kfst(igrid) = grids(igrid)%Kfirst
              Klst(igrid) = grids(igrid)%Klast
          enddo

          do igrid=1,Ngrid
              n1 = Nxp(igrid)
              n2 = Nyp(igrid)
              n3 = Nzp(igrid)

              n123 = n1*n2

              allocate(x_tau(n1,n2), y_tau(n1,n2), x_tmp(n1,n2), y_tmp(n1,n2))
    
              call yint(n1, n2, 1, grids(igrid)%xr(1:n1,1:n2), x_tmp, 'L', 'G', igrid)
              call xint(n1, n2, 1, x_tmp, x_tau, 'L', 'G', igrid, MPI_X_COMM)
  !            call xint(n1, n2, 1, x_tau, x_tmp, 'R', 'G', igrid, MPI_X_COMM)
  !            call yint(n1, n2, 1, x_tmp, x_tau, 'C', 'G', igrid)
  !            write(*,*) igrid, maxval(xr(1:n1,1:n2,igrid)-x_tmp)
              call yint(n1, n2, 1, grids(igrid)%yr(1:n1,1:n2), y_tmp, 'L', 'G', igrid)
              call xint(n1, n2, 1, y_tmp, y_tau, 'L', 'G', igrid, MPI_X_COMM)

              ! y-periodic blocks: see writeout_CGNS_full.f90 (y is not periodic in j)
              if (grids(igrid)%grid_pnflags(2) == 'p') then
                  call yint(n1, n2, 1, grids(igrid)%xu(1:n1,1:n2), x_tau, 'L', 'G', igrid)
                  call xint(n1, n2, 1, grids(igrid)%yv(1:n1,1:n2), y_tau, 'L', 'G', igrid, MPI_X_COMM)
              endif


              ! Collect the ordinates
              if (myrank==0) then
                  xt(Ifst(igrid):Ilst(igrid),1:n2,1,igrid) = x_tau
                  yt(Ifst(igrid):Ilst(igrid),1:n2,1,igrid) = y_tau
              endif

              do iproc = 1,numprocs-1
                  if (myrank == iproc) then
                      call MPI_SEND(grids(igrid)%Ifirst, 1, MPI_INTEGER, 0, 1, MPI_COMM_WORLD, ierr)
                      call MPI_SEND(grids(igrid)%Ilast, 1, MPI_INTEGER, 0, 2, MPI_COMM_WORLD, ierr)

                      call MPI_SEND(x_tau, n123, MPI_REAL8, 0, iproc, MPI_COMM_WORLD, ierr)
                      call MPI_SEND(y_tau, n123, MPI_REAL8, 0, 100*iproc, MPI_COMM_WORLD, ierr)
                  endif

                  if (myrank == 0) then
                      call MPI_RECV(Ifst(igrid), 1, MPI_INTEGER, iproc, 1, MPI_COMM_WORLD, status, ierr)
                      call MPI_RECV(Ilst(igrid), 1, MPI_INTEGER, iproc, 2, MPI_COMM_WORLD, status, ierr)

                      call MPI_RECV(x_tmp, n123, MPI_REAL8, iproc, iproc, MPI_COMM_WORLD, status, ierr)
                      call MPI_RECV(y_tmp, n123, MPI_REAL8, iproc, 100*iproc, MPI_COMM_WORLD, status, ierr)

                      xt(Ifst(igrid):Ilst(igrid),1:n2,1,igrid) = x_tmp
                      yt(Ifst(igrid):Ilst(igrid),1:n2,1,igrid) = y_tmp
                  endif
              enddo

              call MPI_BARRIER(MPI_COMM_WORLD, ierr)

              deallocate(x_tau, y_tau, x_tmp, y_tmp)

          enddo

          if (myrank==0) then
          
              !~~~ 2D grid for z-averaging  
              write(*,*)
              write(*,*) ' Writing grid file 2D...'

              ! close the periodic gap (column nx+1 = column 1) of every x-periodic block
              do ig_gap = 1, Ngrid
                if (grids(ig_gap)%grid_pnflags(1) /= 'p') cycle
                n1 = grids(ig_gap)%nx
                n2 = grids(ig_gap)%ny
                n3 = grids(ig_gap)%nz
                xt(n1+1,:,1,ig_gap) = xt(1,:,1,ig_gap)
                yt(n1+1,:,1,ig_gap) = yt(1,:,1,ig_gap)
                zt(n1+1,:,1,ig_gap) = zt(1,:,1,ig_gap)
              enddo


              call system('mkdir -p ./2D/')  
              
              call cg_open_f('./2D/grid_2D.cgns',CG_MODE_WRITE,index_grid,ier)
              if (ier .ne. CG_OK) call cg_error_exit_f

              call cg_base_write_f(index_grid,'Base',2,2,index_base,ier)
              if (ier .ne. CG_OK) call cg_error_exit_f

              do igrid = 1,Ngrid

                  write(zonename, "(a5,i1.1,a5)") 'Zone_', igrid, '_0001'                  

                  isize2D(1,1) = nxf(1,igrid)   ! nx, or nx+1 for x-periodic blocks (closed gap)
                  isize2D(2,1) = grids(igrid)%ny

                  isize2D(1,2) = isize2D(1,1) - 1
                  isize2D(2,2) = isize2D(2,1) - 1

                  isize2D(1,3) = 0
                  isize2D(2,3) = 0
                  
                  x1 = 1
                  x2 = isize2D(1,1)
                  
                  y1 = 1
                  y2 = isize2D(2,1)
                  
                  print*, trim(zonename)
                  print*, isize2D(:,1)
                  print*, isize2D(:,2)
                  print*, isize2D(:,3)                    

                  call cg_zone_write_f(index_grid,index_base,trim(zonename),isize2D,Structured,index_zone,ier)
                    if (ier .ne. CG_OK) call cg_error_exit_f

                  call cg_coord_write_f(index_grid,index_base,index_zone,RealDouble,'CoordinateX',xt(x1:x2,y1:y2,1,igrid),index_coord,ier )
                    if (ier .ne. CG_OK) call cg_error_exit_f
                  call cg_coord_write_f(index_grid,index_base,index_zone,RealDouble,'CoordinateY',yt(x1:x2,y1:y2,1,igrid),index_coord,ier )                      

              enddo

              call cg_close_f(index_grid,ier)
                if (ier .ne. CG_OK) call cg_error_exit_f
                
              deallocate(xt,yt,zt)

          endif

      call MPI_BARRIER(MPI_COMM_WORLD, ierr)
      
  end select

  deallocate(nybeg, nyend, nytot)
  deallocate(Ifst, Ilst, Kfst, Klst)

return
end subroutine writeoutavg2D

  
