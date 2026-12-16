!> @file initialize.f90
!! @brief Reads all input files, distributes the grids over the ranks, allocates the per-block data and sets the initial field.
!! @see grid_files, io


!===========================================================================================
!> @brief Reads parameters.inp, stagrid.dat, flags.dat, interp.dat, metrics.dat, sponge and wall settings, and the initial or restart field; allocates per-block data.
!! @see grid_files
subroutine initialize()
! ------------------------------------------------------------------------------------------
! This routine reads in input files and initializes the simulation
! ------------------------------------------------------------------------------------------

    use griddefs_mod
    use mpicomms_mod
    use conservedvars_mod
    use artificialProps_mod
    use refsandpar_mod
    use bcs_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use inflowpars_mod
    use probedijk_mod
    use filemanager_mod
    use interp_mod
    use runmode_mod
    use suctionBlowing_mod
    use RKpars_mod
    use models_mod
    use constants_mod

    implicit none

    real, allocatable :: q(:,:,:,:), q1(:,:,:,:),qloc(:,:,:,:)
    real, allocatable :: tmp1(:,:,:), tmp2(:,:,:), htmp(:,:), dhdx(:,:)
    real, allocatable :: qtmp(:,:,:,:,:), p(:,:,:), T(:,:,:), uvw(:,:,:,:), uvwint(:,:,:,:)

    real, allocatable :: tmpdydx(:,:,:)
    real, allocatable :: tgij(:,:,:,:), tg_ij(:,:,:,:), gsqrt(:,:,:)
    real, allocatable :: gammaijk(:,:,:,:)
    real              :: tg33, tg_33
 
    real :: nut, uthetamax, beta, xc, yc, zc, rc, dxc, dyc, dzc, A_vortex
    real :: xx, yy, rr

    real, allocatable :: u_vortex(:,:,:), v_vortex(:,:,:)
    real, allocatable :: v1_vortex(:,:,:), v2_vortex(:,:,:)
   
    real :: dr, drz
    real, allocatable :: drx(:,:), dry(:,:)

    real :: Masteady, resteady, alfasteady

    integer :: iproc, isource, idest, igrid, ntot,  Imin, Imax, kmin, Kmax
    integer :: i, j, k, l, n1, n2, n3, gi, N1g, N2g, N3g

    integer :: gridfile, metricfile, inputfile, restartfile, steadyfile, flagfile, interpfile

    integer :: error

    integer :: i0sp, iNsp, j0sp, jNsp
    
    integer :: ngridsteady
    integer :: ios, iwfunc
    integer, allocatable :: nxsteady(:), nysteady(:), nzsteady(:)
    integer, allocatable :: ggrid_labels(:,:,:,:), gflow_labels(:,:,:,:)
    real, allocatable :: sbDistFuncGlobalStream(:), sbDistFuncGlobalSpan(:)
    logical :: bIsUsingExtFunction
    logical :: haveWallFile

    gridfile    = 10
    metricfile  = 11
    inputfile   = 12
    restartfile = 13
    steadyfile  = 14
    flagfile    = 15
    interpfile  = 16

    iures = 20
    iurst = 30
    iuprb = 40
    iusgs = 50


    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Starting the initialization process... '




    !============================================================================================!
    !                                  Read the grid file                                        !
    !============================================================================================!

    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Reading the grid file...'

    ! Read the number of grid blocks
    if (myrank==0) then
        open(unit=gridfile, file="stagrid.dat", status="old", form="unformatted")
        read(gridfile) ngrid
    endif

    ! Communicate the number of grid blocks 
    call MPI_BCAST(ngrid, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)


    ! Allocate storage for the grids
    allocate (grids(ngrid), flowvars(ngrid), inoutbdry(ngrid), interpinfo(ngrid), &
              shockvars(ngrid), stat=error)
    if(error /= 0) stop 'Error: Cound not initialize memory for structures.'


    ! Read the grid size
    if (myrank==0) then
        read(gridfile) (grids(igrid)%nx, grids(igrid)%ny, grids(igrid)%nz, igrid=1,ngrid)
        Nx_max = maxval(grids(:)%nx)
        Ny_max = maxval(grids(:)%ny)
        Nz_max = maxval(grids(:)%nz)
    endif

    ! Communicate the grid size
    do igrid = 1, ngrid
       call MPI_BCAST(grids(igrid)%nx, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(grids(igrid)%ny, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(grids(igrid)%nz, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    enddo

    call MPI_BCAST(Nx_max, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Ny_max, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Nz_max, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)


    ! Define the size of grid on each processor
    do igrid = 1, ngrid
        print*, grids(igrid)%nx, px, mod(grids(igrid)%nx,px)
        print*, grids(igrid)%nz, pz, mod(grids(igrid)%nz,pz)
        if (mod(grids(igrid)%nx,px).ne.0) stop "Error: Nx not divisible by px"
        if (mod(grids(igrid)%nz,pz).ne.0) stop "Error: Nz not divisible by pz"
    enddo

    allocate(Nxp(ngrid), Nyp(ngrid), Nzp(ngrid))

    do igrid = 1, ngrid
       nxp(igrid) = grids(igrid)%nx/px
       nyp(igrid) = grids(igrid)%ny/py
       nzp(igrid) = grids(igrid)%nz/pz
    enddo

    Nxp_max = Nx_max/px
    Nyp_max = Ny_max
    Nzp_max = Nz_max/pz

    ! Suction/Blowing distribution function 
    allocate(sbDistFuncGlobalStream(nx_max),sbDistFuncLocalStream(nxp_max))
    allocate(sbDistFuncGlobalSpan(nz_max),  sbDistFuncLocalSpan(nzp_max))
    !allocate(sine_piece(grids(1)%nx,grids(1)%nz), cosine_piece(grids(1)%nx,grids(1)%nz))
    allocate(sine_piece(grids(1)%nz), cosine_piece(grids(1)%nz))
    sine_piece = 0.0d0
    cosine_piece = 0.0d0

    ! Allocate storage for the global grid coordinates
    do igrid = 1, ngrid
       n1 = grids(igrid)%nx
       n2 = grids(igrid)%ny
       n3 = grids(igrid)%nz
    
       allocate(grids(igrid)%xgu(n1,n2), grids(igrid)%xgr(n1,n2))
       allocate(grids(igrid)%ygv(n1,n2), grids(igrid)%ygr(n1,n2))
       allocate(grids(igrid)%zgw(n3), grids(igrid)%zgr(n3))
       allocate(grids(igrid)%iblankg(n1,n2))
    enddo

    ! Allocate storage for the local grid coordinates
    do igrid = 1, ngrid
       n1 = nxp(igrid)
       n2 = nyp(igrid)
       n3 = nzp(igrid)
    
       allocate(grids(igrid)%xr(n1,n2), grids(igrid)%xu(n1,n2), grids(igrid)%xv(n1,n2))
       allocate(grids(igrid)%yr(n1,n2), grids(igrid)%yu(n1,n2), grids(igrid)%yv(n1,n2))
       allocate(grids(igrid)%zr(n3), grids(igrid)%zw(n3))
    enddo


    ! Read the grid and BC-identifiers associated with it
    if (myrank==0) then

         call calculateSbDistFunc(sbDistFuncGlobalStream,sbDistFuncGlobalSpan,nx_max, nz_max, bIsUsingExtFunction)
         if (bIsUsingExtFunction) then 
            print*, ' USING RANDOM BLOWING/SUCTION FUNCTION '
         else
            print*, ' NO BLOWING/SUCTION EXTERNAL FUNCTION FOUND '
         endif

        do igrid = 1, ngrid
            n1 = grids(igrid)%nx
            n2 = grids(igrid)%ny
            n3 = grids(igrid)%nz

            read(gridfile) ((grids(igrid)%xgu(i,j), grids(igrid)%xgr(i,j), i=1,n1), j=1,n2)
            read(gridfile) ((grids(igrid)%ygv(i,j), grids(igrid)%ygr(i,j), i=1,n1), j=1,n2)
            read(gridfile) ((grids(igrid)%iblankg(i,j), i=1,n1), j=1,n2)
            read(gridfile) (grids(igrid)%zgw(k), grids(igrid)%zgr(k), k=1,n3)

            read(gridfile) grids(igrid)%ds(1), grids(igrid)%ds(2), grids(igrid)%ds(3)
            read(gridfile) grids(igrid)%tscheme, inoutbdry(igrid)%xbc(1), inoutbdry(igrid)%xbc(2), &
                           inoutbdry(igrid)%ybc(1), inoutbdry(igrid)%ybc(2)
        enddo

        close(gridfile)
    endif





    !============================================================================================!
    !                                  Read the flag file                                        !
    !============================================================================================!


    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Reading the flag file...'


    ! Allocate storage for global grid flags
    allocate(ggrid_labels(Nx_max,Ny_max,2,Ngrid))
    allocate(gflow_labels(Nx_max,Ny_max,2,Ngrid))


    ! Allocate storage for local grid flags
    do igrid = 1, ngrid
       n1 = nxp(igrid)
       n2 = nyp(igrid)
       
       allocate(grids(igrid)%grid_labels(n1,n2,2))
       allocate(grids(igrid)%flow_labels(n1,n2,2))
    enddo


    ! Read in the grid labels
    if (myrank==0) then
    
       open(unit=flagfile, file="flags.dat", status="old", form="unformatted")

       read(flagfile) ((grids(igrid)%grid_pnflags(i), i=1,2), igrid=1,ngrid)
       
       do igrid = 1, ngrid
          n1 = grids(igrid)%nx
          n2 = grids(igrid)%ny

          read(flagfile) (((ggrid_labels(i,j,k,igrid), i=1,n1), j=1,n2), k=1,2)
          read(flagfile) (((gflow_labels(i,j,k,igrid), i=1,n1), j=1,n2), k=1,2)

          ! Determine if there are hole points in the grids
          grids(igrid)%haveHolepoints = .false.
          do j = 1, n2
          do i = 1, n1
             if(gflow_labels(i,j,1,igrid) == 0) grids(igrid)%haveHolePoints = .true.
          enddo
          enddo
       enddo
       
       close(flagfile)
    endif






    !============================================================================================!
    !                             Read the interpolation file                                    !
    !============================================================================================!


    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Reading the interpolation file...'



    ! Storage allocation for inter block interpolation
    do igrid = 1, ngrid
       n1 = grids(igrid)%nx
       n2 = grids(igrid)%ny
       
       allocate(interpinfo(igrid)%donor(n1, n2, 3))
       allocate(interpinfo(igrid)%interpCoords(n1, n2, 2))
    enddo
    

    ! Read in the donor info and coefficients for interpolation
    if(myrank==0) then
    
       open(unit=interpfile, file='interp.dat', form='unformatted')
       
       do igrid = 1, ngrid
          n1 = grids(igrid)%nx
          n2 = grids(igrid)%ny
          
          read(interpfile) (((interpinfo(igrid)%donor(i,j,k), i=1,n1), j=1,n2), k=1,3)
          read(interpfile) (((interpinfo(igrid)%interpCoords(i,j,k), i=1,n1), j=1,n2), k=1,2)
       enddo
       
       close(interpfile)
    endif





    !============================================================================================!
    !                                Domain decomposition                                        !
    !============================================================================================!

    ! Domain Decompostion step - Distribute the grid points to processors.
    ! Send the whole grid to all processors - each processor then picks out
    ! its share from the entire grid.


    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Broadcasting the mesh... '


    ! Broadcast the mesh to all processors.
    do igrid = 1, ngrid

       n1 = grids(igrid)%nx
       n2 = grids(igrid)%ny
       n3 = grids(igrid)%nz

       ntot = n1*n2 
       call MPI_BCAST(grids(igrid)%xgu, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(grids(igrid)%xgr, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

       call MPI_BCAST(grids(igrid)%ygv, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(grids(igrid)%ygr, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

       call MPI_BCAST(grids(igrid)%iblankg, ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       ntot =  n3
       call MPI_BCAST(grids(igrid)%zgw, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(grids(igrid)%zgr, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

       ntot =  3
       call MPI_BCAST(grids(igrid)%ds, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

       call MPI_BCAST(grids(igrid)%tscheme, Ngrid, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       ntot =  2
       call MPI_BCAST(inoutbdry(igrid)%xbc, ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%ybc, ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       ntot =  2
       call MPI_BCAST(grids(igrid)%grid_pnflags, ntot, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)

       ntot =  1
       call MPI_BCAST(grids(igrid)%haveHolePoints, ntot, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)

       ntot = Nx_max*Ny_max*2
       call MPI_BCAST(ggrid_labels(:,:,:,igrid), ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(gflow_labels(:,:,:,igrid), ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       ntot = n1*n2*3
       call MPI_BCAST(interpinfo(igrid)%donor, ntot, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       ntot = n1*n2*2
       call MPI_BCAST(interpinfo(igrid)%interpCoords, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    enddo

    ! Suction and blowing distribution functions
    ntot =  nx_max
    call MPI_BCAST(sbDistFuncGlobalStream, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    ntot =  nz_max
    call MPI_BCAST(sbDistFuncGlobalSpan, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    
    call MPI_BARRIER(MPI_COMM_WORLD, ierr)




    do igrid = 1, ngrid
      if(inoutbdry(igrid)%xbc(1).eq.-200) then
        if(inoutbdry(igrid)%xbc(2).ne.-200) stop "Error: Inconsistent xbc specification"
        grids(igrid)%flow_pnflags(1) = 'p'
      else 
        grids(igrid)%flow_pnflags(1) = 'n'
      endif

      if(inoutbdry(igrid)%ybc(1).eq.-200) then
        if(inoutbdry(igrid)%ybc(2).ne.-200) stop "Error: Inconsistent ybc specification"
        grids(igrid)%flow_pnflags(2) = 'p'
      else 
        grids(igrid)%flow_pnflags(2) = 'n'
      endif
    enddo 


    ! Each processor picks out its share of the mesh
    do igrid = 1, ngrid
        grids(igrid)%Ifirst = my_col*Nxp(igrid) + 1
        grids(igrid)%Ilast  = grids(igrid)%Ifirst + Nxp(igrid) - 1
        grids(igrid)%Kfirst = my_row*Nzp(igrid) + 1
        grids(igrid)%Klast  = grids(igrid)%Kfirst + Nzp(igrid) - 1

        grids(igrid)%grid_labels(:,:,:) = ggrid_labels(grids(igrid)%Ifirst:grids(igrid)%Ilast,:,:,igrid)
        grids(igrid)%flow_labels(:,:,:) = gflow_labels(grids(igrid)%Ifirst:grids(igrid)%Ilast,:,:,igrid)

        grids(igrid)%xu(:,:) = grids(igrid)%xgu(grids(igrid)%Ifirst:grids(igrid)%Ilast,:)
        grids(igrid)%xr(:,:) = grids(igrid)%xgr(grids(igrid)%Ifirst:grids(igrid)%Ilast,:)

        ! Find the x co-ordinate of the v-nodes
        call yint(Nxp(igrid), Nyp(igrid), 1, grids(igrid)%xr, grids(igrid)%xv, 'L', 'G', igrid)

        grids(igrid)%yv(:,:) = grids(igrid)%ygv(grids(igrid)%Ifirst:grids(igrid)%Ilast,:)
        grids(igrid)%yr(:,:) = grids(igrid)%ygr(grids(igrid)%Ifirst:grids(igrid)%Ilast,:)

        grids(igrid)%zw(:)   = grids(igrid)%zgw(grids(igrid)%Kfirst:grids(igrid)%Klast)
        grids(igrid)%zr(:)   = grids(igrid)%zgr(grids(igrid)%Kfirst:grids(igrid)%Klast)

        ! Find the y co-ordinate of the u-nodes
        call xint(Nxp(igrid), Nyp(igrid), 1, grids(igrid)%yr, grids(igrid)%yu, 'L', 'G', igrid, MPI_X_COMM)
    enddo 

    sbDistFuncLocalStream = sbDistFuncGlobalStream(grids(1)%Ifirst:grids(1)%iLast)
    sbDistFuncLocalSpan   = sbDistFuncGlobalSpan(grids(1)%kFirst:grids(1)%kLast)

    ! Deallocate the global mesh 
    do igrid = 1, ngrid
       n1 = grids(igrid)%nx
       n2 = grids(igrid)%ny
       n3 = grids(igrid)%nz

       deallocate(grids(igrid)%xgu, grids(igrid)%ygv, grids(igrid)%zgw)
    enddo

    deallocate(ggrid_labels, gflow_labels)


    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*)  ' Mesh broadcasted and extracted.'





    !============================================================================================!
    !                               Find minimum grid size                                       !
    !============================================================================================!


    ! Find the minimum values of ds in all the grids
    do igrid = 1, ngrid

        grids(igrid)%dsmin(:) = 1.d5

        do j = 1, Nyp(igrid) - 1
        do i = 1, Nxp(igrid) - 1
        
           if(grids(igrid)%grid_labels(i+1,j,1).ne.0 .and. grids(igrid)%grid_labels(i,j,1).ne.0) then
            dr = (grids(igrid)%xr(i+1,j) - grids(igrid)%xr(i,j))**2 + (grids(igrid)%yr(i+1,j) - grids(igrid)%yr(i,j))**2
            dr = sqrt(dr)
            if (dr < grids(igrid)%dsmin(1)) grids(igrid)%dsmin(1) = dr
           endif

           if(grids(igrid)%grid_labels(i,j+1,1).ne.0 .and. grids(igrid)%grid_labels(i,j,1).ne.0) then
            dr = (grids(igrid)%xr(i,j+1) - grids(igrid)%xr(i,j))**2 + (grids(igrid)%yr(i,j+1) - grids(igrid)%yr(i,j))**2
            dr = sqrt(dr)
            if (dr < grids(igrid)%dsmin(2)) grids(igrid)%dsmin(2) = dr
           endif
           
        enddo 
        enddo
        
        if(Nzp(igrid) > 1) then
           grids(igrid)%dsmin(3) = grids(igrid)%zr(2) - grids(igrid)%zr(1)
        else
           grids(igrid)%dsmin(3) = 1000.
        endif

        call MPI_ALLREDUCE(grids(igrid)%dsmin(1), dr, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
        grids(igrid)%dsmin(1) = dr

        call MPI_ALLREDUCE(grids(igrid)%dsmin(2), dr, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
        grids(igrid)%dsmin(2) = dr

        call MPI_ALLREDUCE(grids(igrid)%dsmin(3), dr, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
        grids(igrid)%dsmin(3) = dr

    enddo 

    do igrid = 1, ngrid
        if (myrank==0) write(*,*) 
        if (myrank==0) write(*,*) ' Minimum grid size for igrid =',igrid,'is', &
                                grids(igrid)%dsmin(1), grids(igrid)%dsmin(2), grids(igrid)%dsmin(3)
    enddo





    ! Find the local filter width = (dx*dy*dz)^1/3
      
    do igrid = 1, ngrid
       n1 = nxp(igrid)
       n2 = nyp(igrid)

       allocate(grids(igrid)%delta_sgs(n1, n2))
    enddo




    !============================================================================================!
    !                                Read the metrics file                                       !
    !============================================================================================!



    ! Allocate storage for metrics and the Christoffel symbols 
    do igrid = 1, ngrid
       n1 = nxp(igrid)
       n2 = nyp(igrid)

       allocate(grids(igrid)%dydx(n1,n2,4))
       allocate(grids(igrid)%g11(n1,n2,4), grids(igrid)%g22(n1,n2,4), grids(igrid)%g12(n1,n2,4))

       allocate(grids(igrid)%g_11(n1,n2,4), grids(igrid)%g_22(n1,n2,4), grids(igrid)%g_12(n1,n2,4))
   
       allocate(grids(igrid)%Jac(n1,n2,4))

       allocate(grids(igrid)%c111(n1,n2,4), grids(igrid)%c112(n1,n2,4), &
                grids(igrid)%c122(n1,n2,4), grids(igrid)%c211(n1,n2,4), &
                grids(igrid)%c212(n1,n2,4), grids(igrid)%c222(n1,n2,4))
    enddo


    ! Processor 0 reads the metrics and Christoffel symbols and
    ! broadcasts them to all processors. Each processor then picks out its share.

    if(myrank==0) write(*,*)
    if(myrank==0) write(*,*) ' Reading and broadcasting the metrics... '

    if (myrank==0) open(unit=metricfile, file="metrics.dat", status="old", form="unformatted")

    do igrid = 1, ngrid
       if(myrank==0) write(*,*) ' Working with metrics for grid ', igrid

       n1 = grids(igrid)%nx
       n2 = grids(igrid)%ny

       allocate(tmpdydx(n1,n2,4))
       if(myrank==0) read(metricfile) (((tmpdydx(i,j,k), i=1,n1), j=1,n2), k=1,4)
       ntot =  n1*n2*4
       call MPI_BCAST(tmpdydx, ntot, MPI_REAL8, 0, MPI_X_COMM, ierr)
       call MPI_BCAST(tmpdydx, ntot, MPI_REAL8, 0, MPI_Z_COMM, ierr)
       grids(igrid)%dydx(:,:,:) = tmpdydx(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:)
       deallocate(tmpdydx)

       allocate(tgij(n1,n2,4,3))
       if(myrank==0) read(metricfile) ((((tgij(i,j,k,l), i=1,n1), j=1,n2), k=1,4), l=1,3)
       ntot = n1*n2*12
       call MPI_BCAST(tgij, ntot, MPI_REAL8, 0, MPI_X_COMM, ierr)
       call MPI_BCAST(tgij, ntot, MPI_REAL8, 0, MPI_Z_COMM, ierr)
       grids(igrid)%g11(:,:,:) = tgij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,1)
       grids(igrid)%g12(:,:,:) = tgij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,2)
       grids(igrid)%g22(:,:,:) = tgij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,3)
       deallocate(tgij)

       if(myrank==0) read(metricfile) tg33
       ntot = 1
       call MPI_BCAST(tg33, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       grids(igrid)%g33 = tg33

       allocate(tg_ij(n1,n2,4,3))
       if(myrank==0) read(metricfile) ((((tg_ij(i,j,k,l), i=1,n1), j=1,n2), k=1,4), l=1,3)
       ntot = n1*n2*12
       call MPI_BCAST(tg_ij, ntot, MPI_REAL8, 0, MPI_X_COMM, ierr)
       call MPI_BCAST(tg_ij, ntot, MPI_REAL8, 0, MPI_Z_COMM, ierr)
       grids(igrid)%g_11(:,:,:) = tg_ij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,1)
       grids(igrid)%g_12(:,:,:) = tg_ij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,2)
       grids(igrid)%g_22(:,:,:) = tg_ij(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,3)
       deallocate(tg_ij)

       if(myrank==0) read(metricfile) tg_33
       ntot = 1
       call MPI_BCAST(tg_33, ntot, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
       grids(igrid)%g_33 = tg_33

       allocate(gsqrt(n1,n2,4))
       if(myrank==0) read(metricfile) (((gsqrt(i,j,l), i=1,n1), j=1,n2), l=1,4)
       ntot = n1*n2*4
       call MPI_BCAST(gsqrt, ntot, MPI_REAL8, 0, MPI_X_COMM, ierr)
       call MPI_BCAST(gsqrt, ntot, MPI_REAL8, 0, MPI_Z_COMM, ierr)
       grids(igrid)%Jac(:,:,:) = gsqrt(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:)
       deallocate(gsqrt)

       allocate(gammaijk(n1,n2,4,6))
       if(myrank==0) read(metricfile) ((((gammaijk(i,j,k,l), i=1,n1), j=1,n2), k=1,4), l=1,6)
       ntot = n1*n2*24
       call MPI_BCAST(gammaijk, ntot, MPI_REAL8, 0, MPI_X_COMM, ierr)
       call MPI_BCAST(gammaijk, ntot, MPI_REAL8, 0, MPI_Z_COMM, ierr)
       grids(igrid)%c111(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,1)
       grids(igrid)%c112(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,2)
       grids(igrid)%c122(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,3)
       grids(igrid)%c211(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,4)
       grids(igrid)%c212(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,5)
       grids(igrid)%c222(:,:,:) = gammaijk(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,:,6)
       deallocate(gammaijk)
    enddo

    if(myrank==0) close(metricfile)



    ! Recalculate g33 & g_33 in case you are using a metric file from a 2D run where 
    ! the z-direction metrics are screwed up.
    if(myrank==0) write(*,*)
    if(myrank==0) write(*,*) ' Warning: Recalculating g33 & g_33'

    do igrid = 1, ngrid
       if(grids(igrid)%nz > 1) then
          grids(igrid)%g_33 = ((grids(igrid)%zw(2)-grids(igrid)%zw(1))/grids(igrid)%ds(3))**2
          grids(igrid)%g33  = 1.d0/grids(igrid)%g_33
       else
          grids(igrid)%g_33 = 1.d0
          grids(igrid)%g33  = 1.d0
       endif
    enddo



    ! More variable allocations
    do igrid = 1, ngrid
       n1 = Nxp(igrid)
       n2 = Nyp(igrid)
       n3 = Nzp(igrid)

       ! Allocate the flow variables
       allocate(flowvars(igrid)%qvec(n1, n2, n3, 5), flowvars(igrid)%dqnm1(n1, n2, n3, 5))
       allocate(flowvars(igrid)%qref(n1, n2, n3, 5))
       allocate(flowvars(igrid)%musgs(n1, n2, n3, 3), flowvars(igrid)%ccipr(n1, n2, n3, 3))

       ! Allocate variables for shock capturing
       allocate(shockvars(igrid)%shear_sensor(n1, n2, n3))
       allocate(shockvars(igrid)%ducros(n1, n2, n3))
       allocate(shockvars(igrid)%muArt_s(n1, n2, n3))
       allocate(shockvars(igrid)%muArt_b(n1, n2, n3))
       allocate(shockvars(igrid)%kArt(n1, n2, n3))
       ! The sensors/coefficients of a disabled LAD term are never computed
       ! but are written to the func files: start from zero
       shockvars(igrid)%shear_sensor = 0.d0
       shockvars(igrid)%ducros       = 0.d0
       shockvars(igrid)%muArt_s      = 0.d0
       shockvars(igrid)%muArt_b      = 0.d0
       shockvars(igrid)%kArt         = 0.d0
       allocate(shockvars(igrid)%delta(n1, n2, 2, 2))

       ! Allocate variables needed for boundary conditions
       allocate(inoutbdry(igrid)%u_x0(n2, n3, 5),     inoutbdry(igrid)%u_xN(n2, n3, 5))
       allocate(inoutbdry(igrid)%u_y0(n1, n3, 5),     inoutbdry(igrid)%u_yN(n1, n3, 5))
       allocate(inoutbdry(igrid)%x0du_old(n2, n3, 5), inoutbdry(igrid)%xNdu_old(n2, n3, 5))
       allocate(inoutbdry(igrid)%pder_x(n2, n3, 2),   inoutbdry(igrid)%pder_y(n1, n3, 2))
       

    enddo


    ! Calculate grid sizes needed for shock capturing
    do igrid = 1, Ngrid

       ! dx_xi
       do j = 1, grids(igrid)%Ny

          if(my_col == 0) then
             i = 1
             gi = 1
             shockvars(igrid)%delta(i,j,1,1) = grids(igrid)%xgr(gi+1,j)-grids(igrid)%xgr(gi,j)
             shockvars(igrid)%delta(i,j,2,1) = grids(igrid)%ygr(gi+1,j)-grids(igrid)%ygr(gi,j)

             if(my_col /= px-1) then
                do i = 2, Nxp(igrid)
                   gi = my_col*Nxp(igrid) + i
                   shockvars(igrid)%delta(i,j,1,1) = (grids(igrid)%xgr(gi+1,j)-grids(igrid)%xgr(gi-1,j))/2.d0
                   shockvars(igrid)%delta(i,j,2,1) = (grids(igrid)%ygr(gi+1,j)-grids(igrid)%ygr(gi-1,j))/2.d0
                enddo
             else
                do i = 2, Nxp(igrid) - 1 
                   gi = my_col*Nxp(igrid) + i
                   shockvars(igrid)%delta(i,j,1,1) = (grids(igrid)%xgr(gi+1,j)-grids(igrid)%xgr(gi-1,j))/2.d0
                   shockvars(igrid)%delta(i,j,2,1) = (grids(igrid)%ygr(gi+1,j)-grids(igrid)%ygr(gi-1,j))/2.d0
                enddo
                i = Nxp(igrid)
                gi = my_col*Nxp(igrid) + i
                shockvars(igrid)%delta(i,j,1,1) = grids(igrid)%xgr(gi,j)-grids(igrid)%xgr(gi-1,j)
                shockvars(igrid)%delta(i,j,2,1) = grids(igrid)%ygr(gi,j)-grids(igrid)%ygr(gi-1,j)
             endif

          elseif(my_col == px-1) then
             do i = 1, Nxp(igrid) - 1
                gi = my_col*Nxp(igrid) + i
                shockvars(igrid)%delta(i,j,1,1) = (grids(igrid)%xgr(gi+1,j)-grids(igrid)%xgr(gi-1,j))/2.d0
                shockvars(igrid)%delta(i,j,2,1) = (grids(igrid)%ygr(gi+1,j)-grids(igrid)%ygr(gi-1,j))/2.d0
             enddo

             i = Nxp(igrid)
             gi = my_col*Nxp(igrid) + i
             shockvars(igrid)%delta(i,j,1,1) = grids(igrid)%xgr(gi,j)-grids(igrid)%xgr(gi-1,j)
             shockvars(igrid)%delta(i,j,2,1) = grids(igrid)%ygr(gi,j)-grids(igrid)%ygr(gi-1,j)
          else
             do i = 1, Nxp(igrid)
                gi = my_col*Nxp(igrid) + i
                shockvars(igrid)%delta(i,j,1,1) = (grids(igrid)%xgr(gi+1,j)-grids(igrid)%xgr(gi-1,j))/2.d0
                shockvars(igrid)%delta(i,j,2,1) = (grids(igrid)%ygr(gi+1,j)-grids(igrid)%ygr(gi-1,j))/2.d0
             enddo
          endif
       enddo

       ! dx_eta
       do i = 1, Nxp(igrid)
          n2 = grids(igrid)%Ny
          gi = my_col*Nxp(igrid) + i

          shockvars(igrid)%delta(i,1,1,2) = grids(igrid)%xgr(gi,2)-grids(igrid)%xgr(gi,1)
          shockvars(igrid)%delta(i,1,2,2) = grids(igrid)%ygr(gi,2)-grids(igrid)%ygr(gi,1)

          shockvars(igrid)%delta(i,n2,1,2) = grids(igrid)%xgr(gi,n2)-grids(igrid)%xgr(gi,n2-1)
          shockvars(igrid)%delta(i,n2,2,2) = grids(igrid)%ygr(gi,n2)-grids(igrid)%ygr(gi,n2-1)

          do j = 2, n2-1
             shockvars(igrid)%delta(i,j,1,2) = (grids(igrid)%xgr(gi,j+1)-grids(igrid)%xgr(gi,j-1))/2.d0
             shockvars(igrid)%delta(i,j,2,2) = (grids(igrid)%ygr(gi,j+1)-grids(igrid)%ygr(gi,j-1))/2.d0
          enddo
       enddo

       ! dx_zeta
       if(grids(igrid)%nz > 1) then
          shockvars(igrid)%deltaZ = grids(igrid)%zw(2) - grids(igrid)%zw(1)
       else
          shockvars(igrid)%deltaZ = 1.d0
       endif

    enddo

    !============================================================================================!
    !                                Calculate grid sizes for CFL                                !
    !============================================================================================!
    do igrid = 1,ngrid
        n1 = Nxp(igrid)
        n2 = Nyp(igrid)
        n3 = Nzp(igrid)
        allocate(grids(igrid)%dcsi(n1,n2), grids(igrid)%deta(n1,n2), grids(igrid)%gridLen(n1,n2))
        grids(igrid)%dcsi(:,:) = grids(igrid)%ds(1)*dsqrt(grids(igrid)%g_11(:,:,1))
        grids(igrid)%deta(:,:) = grids(igrid)%ds(2)*dsqrt(grids(igrid)%g_22(:,:,1))
        grids(igrid)%dzeta     = grids(igrid)%ds(3)*dsqrt(grids(igrid)%g_33)
        grids(igrid)%gridLen(:,:) = min(grids(igrid)%dcsi, grids(igrid)%deta)

        allocate(grids(igrid)%dVol(n1,n2))
        grids(igrid)%dVol = grids(igrid)%dcsi * grids(igrid)%deta * grids(igrid)%dzeta
    enddo


    ! Allocate some stuff related to the CFL-based timestep
    allocate(cflMax(ngrid), cflDiff_mu(ngrid), cflDiff_b(ngrid), cflDiff_k(ngrid), cflConv(ngrid), cflMax_g(ngrid))
    allocate(cflDiff_mu_g(ngrid), cflDiff_b_g(ngrid), cflDiff_k_g(ngrid), cflConv_g(ngrid), dtDiff_mu_g(ngrid), dtDiff_b_g(ngrid), dtDiff_k_g(ngrid), dtConv_g(ngrid))
    allocate(dtMax(ngrid), dtDiff_mu(ngrid), dtDiff_b(ngrid), dtDiff_k(ngrid), dtConv(ngrid), dtMax_g(ngrid))


    !******************************************************************************!
    !************************ CHECKPOINT #1 ***************************************!
    ! Grid has been read and all the variables that are needed have been allocated !
    !******************************************************************************!





    !============================================================================================!
    !                                Read run parameters                                         !
    !============================================================================================!


    if (myrank==0) write(*,*)
    if (myrank==0) write(*,*) ' Reading parameter files...'

    ! Read input file first
    if (myrank==0) then
        open(unit=inputfile,file="parameters.inp",form="formatted")

        read(inputfile,*) px,pz
        read(inputfile,*) irst
        read(inputfile,*) sim_time_input
        read(inputfile,*) fact_CFL, dt  
        read(inputfile,*) fresultOut   
        read(inputfile,*) fresult2DOut    
        read(inputfile,*) frestart
        read(inputfile,*) Ma
        read(inputfile,*) Re
        read(inputfile,*) Pr
        read(inputfile,*) mu_const
        read(inputfile,*) gamma
        read(inputfile,*) filter_coeff
        read(inputfile,*) nFiltImp
        read(inputfile,*) useArtVis_mu, Cmu_art
        read(inputfile,*) useArtVis_b, Cb_art
        read(inputfile,*) useArtCond,  Ck_art
        read(inputfile,*) useSGSModel
        read(inputfile,*) usebodyforce
        read(inputfile,*) Asp,  Nsp
        read(inputfile,*) (grids(igrid)%tfac, igrid=1,ngrid)
        read(inputfile,*) useSlurm
        read(inputfile,*) total_simulation_time
        ! Optional last line: 1 = write the func*.cgns files (default), 0 = do not.
        ! Absent in older parameters.inp files; the legacy solver ignores it.
        read(inputfile,*,iostat=ios) iwfunc
        if (ios == 0) writeFunc = (iwfunc /= 0)

        close(inputfile)

        ! Initialize timestep
        ! We will overwrite this number in the update_timestep routine...
        ! It is only used in fresh start simulations
        if (fact_CFL .ge. 0.0) then
         dt = 1.0d-7 
        endif


        open(unit=inputfile,file="spongedefs.inp",form="formatted")

        do igrid=1,Ngrid
          read(inputfile,*) inoutbdry(igrid)%i0sponge, inoutbdry(igrid)%iNsponge
          read(inputfile,*) i0sp, iNsp

          if (inoutbdry(igrid)%i0sponge == 1) then
            inoutbdry(igrid)%i0beg = i0sp
            inoutbdry(igrid)%i0end = 1
          endif

          if (inoutbdry(igrid)%iNsponge == 1) then
            inoutbdry(igrid)%iNend = grids(igrid)%nx
            inoutbdry(igrid)%iNbeg = grids(igrid)%nx - iNsp + 1
          endif

          read(inputfile,*) inoutbdry(igrid)%j0sponge, inoutbdry(igrid)%jNsponge
          read(inputfile,*) j0sp, jNsp

          if (inoutbdry(igrid)%j0sponge == 1) then
            inoutbdry(igrid)%j0beg = j0sp
            inoutbdry(igrid)%j0end = 1
          endif

          if (inoutbdry(igrid)%jNsponge == 1) then
            inoutbdry(igrid)%jNend = grids(igrid)%ny
            inoutbdry(igrid)%jNbeg = grids(igrid)%ny - jNsp + 1
          endif

        enddo

        close(inputfile)
    endif


    call MPI_BCAST(irst, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(sim_time_input, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(frestart, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    call MPI_BCAST(Ma, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Re, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(Pr, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(mu_const, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(gamma, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
        
    call MPI_BCAST(dt, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(fact_CFL,1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(fresultOut,1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(fresult2DOut,1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

    call MPI_BCAST( Cmu_art, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST( Cb_art, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST( Ck_art, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST( filter_coeff, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST( nFiltImp, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    call MPI_BCAST(useArtVis_mu,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(useArtVis_b,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(useArtCond,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(useSGSModel,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(usebodyforce,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(useSlurm,     1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(writeFunc,    1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    if (myrank==0 .and. .not. writeFunc) write(*,*) ' func*.cgns files are not written (parameters.inp)'

    ! Optional wall thermal condition (default: isothermal, value of runmode_mod)
    if (myrank==0) then
        inquire(file='wallbc.inp', exist=haveWallFile)
        if (haveWallFile) then
            open(unit=inputfile, file='wallbc.inp', form='formatted')
            read(inputfile,*) wallBC
            close(inputfile)
        endif
        if (wallBC /= 'isothermal' .and. wallBC /= 'adiabatic') stop 'wallbc.inp: use isothermal or adiabatic'
        write(*,*) ' Wall boundary condition: ', trim(wallBC)
    endif
    call MPI_BCAST(wallBC, len(wallBC), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)

   call MPI_BCAST( Asp, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST( Nsp, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

    do igrid = 1, ngrid
       call MPI_BCAST(grids(igrid)%tfac, Ngrid, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

       call MPI_BCAST(inoutbdry(igrid)%i0sponge, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%iNsponge, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%i0beg, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%i0end, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%iNbeg, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%iNend, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    
       call MPI_BCAST(inoutbdry(igrid)%j0sponge, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%jNsponge, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%j0beg, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%j0end, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%jNbeg, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
       call MPI_BCAST(inoutbdry(igrid)%jNend, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    enddo


    if (irst>=0) then
         if(myrank==0) write(*,*)
         if(myrank==0) write(*,*) ' Restarting - Index of restart file = ', irst
    endif
    if (irst<0)  then
         if(myrank==0) write(*,*)
         if(myrank==0) write(*,*) ' Fresh start... '
    endif
    
    Reinv   = 1.d0/Re

    ! If we are solving the Euler equations, turn off viscous terms
    if(eqn_mode=='Euler') then
       Reinv = 0.d0

       if(my_col == 0) then
          print*, ' '
          print*, '*********************************'
          print*, ' WARNING WARNING WARNING WARNING '
          print*, ' '
          print*, '     Running in Euler mode. '
          print*, '     Viscous terms are off. '
          print*, '*********************************'
       endif
    endif

    Prinv   = 1.d0/Pr
    RePrinv = Reinv/Pr
    




    !============================================================================================!
    !                                  Read restart file                                         !
    !============================================================================================!

    
    if (irst>=0) then
        call read_restart()
    
        if_inflow = if_inflow - 1
        changed = .true.
        chFST   = .true.
    
        if (irst==0) then
            time = 0.0d0
            lastOutTime = 0.0d0
            lastOutTime2D = 0.0d0
            call writeout("grid", -1, 20, 0)
            call writeoutavg2D("grid", -1, 20, 0)
            iter_start = 1
            iter_stop  = num_iter
            iteration  = iter_start
            if_inflow  = 1 
            Reinv   = 1.d0/Re
            Prinv   = 1.d0/Pr
            RePrinv = Reinv/Pr
        endif

        !Sempre salvando a malha, independente se for restart ou do zero  
        call writeout("grid", -1, 20, 0)
        call writeoutavg2D("grid", -1, 20, 0)
        
    endif


    !============================================================================================!
    !                   Read initial solution file (for a fresh start)                           !
    !============================================================================================!



    ! Fresh start - This portion is for a fresh run only

    if (irst < 0) then

        iter_start = 1
        iter_stop  = num_iter
        iteration  = iter_start
        if_inflow  = 1

        lastOutTime = 0.0d0
        lastOutTime2D = 0.0d0
        index_qout = 0
        index_qout2D = 0

        changed = .true.
        chFST   = .true.

        ! Read the steady flow solution from file

        if (myrank==0) then
            write(*,*)
            write(*,*) ' Reading solution file...'

            open(unit=steadyfile,file="steady_3D.dat",form="unformatted")
            read(steadyfile) ngridsteady
        endif

        call MPI_BCAST(ngridsteady, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

        if (ngridsteady.ne.ngrid) stop "Error: Number of grids in solution file not same as in grid file"
        

        allocate(Nxsteady(ngridsteady), nysteady(Ngridsteady), nzsteady(Ngridsteady))

        if (myrank==0) then
            read(steadyfile) (Nxsteady(igrid),Nysteady(igrid),Nzsteady(igrid),igrid=1,ngrid)
        endif

        call MPI_BCAST(Nxsteady, Ngridsteady, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        call MPI_BCAST(Nysteady, Ngridsteady, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
        call MPI_BCAST(Nzsteady, Ngridsteady, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)

        if (myrank==0) then
          if (ngrid > 1) print *, grids(1)%Nz, grids(2)%Nz
          if (ngrid > 1) print *, Nzsteady(1), Nzsteady(2)
        end if      

        do igrid=1,Ngrid
            if (Nxsteady(igrid).ne.grids(igrid)%Nx) stop "Nx from solution and grid files do not match"
            if (Nysteady(igrid).ne.grids(igrid)%Ny) stop "Ny from solution and grid files do not match"
            if (Nzsteady(igrid).ne.grids(igrid)%Nz) stop "Nz from solution and grid files do not match"
        enddo

        deallocate(Nxsteady, Nysteady, Nzsteady)



        allocate(qtmp(Nx_max, Ny_max, Nz_max, 5, Ngrid))


        if (myrank==0) then
            do igrid = 1, Ngrid
                n1 = grids(igrid)%nx
                n2 = grids(igrid)%ny
                n3 = grids(igrid)%nz

                !print *, n1,n2,n3

                read(steadyfile) Masteady, alfasteady, Resteady, time, Twall
                read(steadyfile) ((((qtmp(i,j,k,l,igrid), i=1,n1), j=1,n2), k=1,n3), l=1,5)

                write(*,*)
                if (abs(masteady-ma) > 1.d-8) write(*,*) ' WARNING Mach number in parameter and steady files do not match',Ma, Masteady
                write(*,*)
                if (abs(Resteady-Re) > 1.d-8) write(*,*) ' WARNING Re number in parameter and steady files do not match',Re, Resteady
            enddo
            close(steadyfile)
        endif

        time = 0.d0
        call MPI_BCAST(Twall, 1, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

        !if (myrank == 0) print *, 'Twall = ', Twall
        !if (myrank == 0) print *, 'wallbc= ', wallBC

        do igrid=1,Ngrid 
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

          allocate(qloc(N1g,N2g,N3g,5))
          if (myrank==0) qloc(1:N1g,1:N2g,1:N3g,1:5) = qtmp(1:N1g,1:N2g,1:N3g,1:5,igrid) 
          

          !if (myrank==0) print *, N1g, N2g, N3g, N1, N2, N3

          !call scatter_xz(N1, N2, N3, 5, flowvars(igrid)%qvec(1:N1,1:N2,1:N3,1:5), N1g, N2g, N3g, qtmp(:,:,:,:,igrid), imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)
          call scatter_xz(N1, N2, N3, 5, flowvars(igrid)%qvec(1:N1,1:N2,1:N3,1:5), N1g, N2g, N3g, qloc, imin, imax, kmin, kmax, 0, MPI_COMM_WORLD)

          deallocate(qloc)


        end do


        ! Pick out the portion that belongs to the local processor
       ! do igrid = 1, Ngrid
       !     n1 = grids(igrid)%nx
       !     n2 = grids(igrid)%ny
       ! 
       !     flowvars(igrid)%qvec(:,:,:,:) = qtmp(grids(igrid)%Ifirst:grids(igrid)%Ilast,1:n2,grids(igrid)%Kfirst:grids(igrid)%Klast,:,igrid)
       ! enddo

        deallocate(qtmp)

        !============================================================================================!
        !                                More initializations                                        !
        !============================================================================================!



        ! Initialize some of the other variables that are needed
        do igrid = 1,Ngrid


            n1 = Nxp(igrid)
            n2 = Nyp(igrid)
            n3 = Nzp(igrid)

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), dhdx(n1,n2), htmp(n1,n2))

    !        ! Filter the initial field - This should be turned off for the unsteady case
    !        Write(*,*) ' Warning : Filtering initial solution!'
    !        do i=1,500
    !            call xfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,1), -0.25, igrid, MPI_X_COMM)
    !            call xfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,2), -0.25, igrid, MPI_X_COMM)
    !            call xfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,3), -0.25, igrid, MPI_X_COMM)
    !            call xfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,4), -0.25, igrid, MPI_X_COMM)
    !            call xfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,5), -0.25, igrid, MPI_X_COMM)
    !
    !            call yfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,1), -0.25, igrid)
    !            call yfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,2), -0.25, igrid)
    !            call yfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,3), -0.25, igrid)
    !            call yfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,4), -0.25, igrid)
    !            call yfilt_everywhere(n1, n2, n3, flowvars(igrid)%qvec(:,:,:,5), -0.25, igrid)
    !        enddo



            if (myrank==0) then
               write(*,*)
               write(*,*) ' Grid number = ', igrid
               write(*,*) ' xbcs number = ', inoutbdry(igrid)%xbc(1), inoutbdry(igrid)%xbc(2)
               write(*,*) ' ybcs number = ', inoutbdry(igrid)%ybc(1), inoutbdry(igrid)%ybc(2)
            endif


            ! No-slip condition adjustment - Make sure all velocities extrapolate to zero at inflow boundaries
            if (inoutbdry(igrid)%xbc(1)==0) then
               do k = 1, n3
               do j = 1, n2
                   flowvars(igrid)%qvec(1,j,k,2) =  0.0
                   flowvars(igrid)%qvec(1,j,k,3) = -(bzeroL*flowvars(igrid)%qvec(2,j,k,3) + czeroL*flowvars(igrid)%qvec(3,j,k,3) + &
                                                     dzeroL*flowvars(igrid)%qvec(4,j,k,3) + ezeroL*flowvars(igrid)%qvec(5,j,k,3) )/azeroL
                   flowvars(igrid)%qvec(1,j,k,4) = -(bzeroL*flowvars(igrid)%qvec(2,j,k,4) + czeroL*flowvars(igrid)%qvec(3,j,k,4) + &
                                                     dzeroL*flowvars(igrid)%qvec(4,j,k,4) + ezeroL*flowvars(igrid)%qvec(5,j,k,4) )/azeroL
               enddo
               enddo
            endif

            if (inoutbdry(igrid)%xbc(2)==0) then
               do k = 1, n3
               do j = 1, n2
                   flowvars(igrid)%qvec(n1,j,k,2) =  0.0
                   flowvars(igrid)%qvec(n1,j,k,3) = -(bzeroL*flowvars(igrid)%qvec(n1-1,j,k,3) + czeroL*flowvars(igrid)%qvec(n1-2,j,k,3) + &
                                                      dzeroL*flowvars(igrid)%qvec(n1-3,j,k,3) + ezeroL*flowvars(igrid)%qvec(n1-4,j,k,3) )/azeroL
                   flowvars(igrid)%qvec(n1,j,k,4) = -(bzeroL*flowvars(igrid)%qvec(n1-1,j,k,4) + czeroL*flowvars(igrid)%qvec(n1-2,j,k,4) + &
                                                      dzeroL*flowvars(igrid)%qvec(n1-3,j,k,4) + ezeroL*flowvars(igrid)%qvec(n1-4,j,k,4) )/azeroL
               enddo
               enddo
            endif

            if (inoutbdry(igrid)%ybc(1)==0) then
               do k = 1, n3
               do i = 1, n1
                   flowvars(igrid)%qvec(i,1,k,2) = -(bzeroL*flowvars(igrid)%qvec(i,2,k,2) + czeroL*flowvars(igrid)%qvec(i,3,k,2) + &
                                                     dzeroL*flowvars(igrid)%qvec(i,4,k,2) + ezeroL*flowvars(igrid)%qvec(i,5,k,2) )/azeroL
                   flowvars(igrid)%qvec(i,1,k,3) =  0.d0
                   flowvars(igrid)%qvec(i,1,k,4) = -(bzeroL*flowvars(igrid)%qvec(i,2,k,4) + czeroL*flowvars(igrid)%qvec(i,3,k,4) + &
                                                     dzeroL*flowvars(igrid)%qvec(i,4,k,4) + ezeroL*flowvars(igrid)%qvec(i,5,k,4) )/azeroL
               enddo
               enddo
            endif

            if (inoutbdry(igrid)%ybc(2)==0) then
               do k =1,n3
               do i =1,n1
                   flowvars(igrid)%qvec(i,n2,k,2) = -(bzeroL*flowvars(igrid)%qvec(i,n2-1,k,2) + czeroL*flowvars(igrid)%qvec(i,n2-2,k,2) + &
                                                      dzeroL*flowvars(igrid)%qvec(i,n2-3,k,2) + ezeroL*flowvars(igrid)%qvec(i,n2-4,k,2) )/azeroL
                   flowvars(igrid)%qvec(i,n2,k,3) =  0.0
                   flowvars(igrid)%qvec(i,n2,k,4) = -(bzeroL*flowvars(igrid)%qvec(i,n2-1,k,4) + czeroL*flowvars(igrid)%qvec(i,n2-2,k,4) + &
                                                      dzeroL*flowvars(igrid)%qvec(i,n2-3,k,4) + ezeroL*flowvars(igrid)%qvec(i,n2-4,k,4) )/azeroL
               enddo
               enddo
            endif



            inoutbdry(igrid)%x0du_old = 0.d0
            inoutbdry(igrid)%xNdu_old = 0.d0


            call eval_primvars(n1, n2, n3, flowvars(igrid)%qvec, p, T, uvw, gamma, &
                               grids(igrid)%g_11, grids(igrid)%g_22, grids(igrid)%g_12, &
                               grids(igrid)%g_33, igrid)




            ! Following lines are to be used when Riemann invariant boundary conditions are
            ! imposed - These lines define the mean inflow/outflow variables.
            do k=1,n3
            do j=1,n2
                inoutbdry(igrid)%u_x0(j,k,1)  = flowvars(igrid)%qvec( 1,j,k,1)/grids(igrid)%Jac(1 ,j,1)
                inoutbdry(igrid)%u_xN(j,k,1)  = flowvars(igrid)%qvec(n1,j,k,1)/grids(igrid)%Jac(n1,j,1)
            enddo
            enddo

            do k=1,n3
            do i=1,n1
                inoutbdry(igrid)%u_y0(i,k,1)  = flowvars(igrid)%qvec(i,1, k,1)/grids(igrid)%Jac(i,1, 1)
                inoutbdry(igrid)%u_yN(i,k,1)  = flowvars(igrid)%qvec(i,n2,k,1)/grids(igrid)%Jac(i,n2,1)
            enddo
            enddo

            call xint(n1, n2, n3, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,2), uvw(1:n1,1:n2,1:n3,1), 'R', 'F', igrid, MPI_X_COMM)
            call yint(n1, n2, n3, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,3), uvw(1:n1,1:n2,1:n3,2), 'R', 'F', igrid)
            call zint(n1, n2, n3, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,4), uvw(1:n1,1:n2,1:n3,3), 'R', igrid, MPI_Z_COMM)

            uvw(1:n1,1:n2,1:n3,1) = uvw(1:n1,1:n2,1:n3,1) / flowvars(igrid)%qvec(1:n1,1:n2,1:n3,1)
            uvw(1:n1,1:n2,1:n3,2) = uvw(1:n1,1:n2,1:n3,2) / flowvars(igrid)%qvec(1:n1,1:n2,1:n3,1)
            uvw(1:n1,1:n2,1:n3,3) = uvw(1:n1,1:n2,1:n3,3) / flowvars(igrid)%qvec(1:n1,1:n2,1:n3,1)

            call vec_cont_to_cart(n1, n2, n3, uvw, grids(igrid)%dydx(1:n1,1:n2,1:4), grids(igrid)%g_33)


            do k=1,n3
            do j=1,n2
                inoutbdry(igrid)%u_x0(j,k,2)  = uvw(1,j,k,1)
                inoutbdry(igrid)%u_x0(j,k,3)  = uvw(1,j,k,2)
                inoutbdry(igrid)%u_x0(j,k,4)  = uvw(1,j,k,3)

                inoutbdry(igrid)%u_xN(j,k,2)  = uvw(n1,j,k,1)
                inoutbdry(igrid)%u_xN(j,k,3)  = uvw(n1,j,k,2)
                inoutbdry(igrid)%u_xN(j,k,4)  = uvw(n1,j,k,3)
            enddo
            enddo

            do k=1,n3
            do j=1,n2
                inoutbdry(igrid)%u_x0(j,k,5)  = flowvars(igrid)%qvec(1,j,k,5)/flowvars(igrid)%qvec(1,j,k,1) - &
                                                0.5*(inoutbdry(igrid)%u_x0(j,k,2)**2 + inoutbdry(igrid)%u_x0(j,k,3)**2 + &
                                                inoutbdry(igrid)%u_x0(j,k,4)**2)

                inoutbdry(igrid)%u_x0(j,k,5)  = (gamma-1.d0)*inoutbdry(igrid)%u_x0(j,k,1)*inoutbdry(igrid)%u_x0(j,k,5)


                inoutbdry(igrid)%u_xN(j,k,5)  = flowvars(igrid)%qvec(n1,j,k,5)/flowvars(igrid)%qvec(n1,j,k,1) - &
                                                0.5*(inoutbdry(igrid)%u_xN(j,k,2)**2 + inoutbdry(igrid)%u_xN(j,k,3)**2 + &
                                                inoutbdry(igrid)%u_xN(j,k,4)**2)
                                                
                inoutbdry(igrid)%u_xN(j,k,5)  = (gamma-1.d0)*inoutbdry(igrid)%u_xN(j,k,1)*inoutbdry(igrid)%u_xN(j,k,5)
            enddo
            enddo


            do k=1,n3
            do i=1,n1
                inoutbdry(igrid)%u_y0(i,k,2)  = uvw(i,1,k,1)
                inoutbdry(igrid)%u_y0(i,k,3)  = uvw(i,1,k,2)
                inoutbdry(igrid)%u_y0(i,k,4)  = uvw(i,1,k,3)

                inoutbdry(igrid)%u_yN(i,k,2)  = uvw(i,n2,k,1)
                inoutbdry(igrid)%u_yN(i,k,3)  = uvw(i,n2,k,2)
                inoutbdry(igrid)%u_yN(i,k,4)  = uvw(i,n2,k,3)
            enddo
            enddo

            do k=1,n3
            do i=1,n1
                inoutbdry(igrid)%u_y0(i,k,5)  = flowvars(igrid)%qvec(i,1,k,5)/flowvars(igrid)%qvec(i,1,k,1) - &
                                                0.5*(inoutbdry(igrid)%u_y0(i,k,2)**2 + inoutbdry(igrid)%u_y0(i,k,3)**2 + &
                                                inoutbdry(igrid)%u_y0(i,k,4)**2)
                                                
                inoutbdry(igrid)%u_y0(i,k,5)  = (gamma-1.d0)*inoutbdry(igrid)%u_y0(i,k,1)*inoutbdry(igrid)%u_y0(i,k,5)

                inoutbdry(igrid)%u_yN(i,k,5)  = flowvars(igrid)%qvec(i,n2,k,5)/flowvars(igrid)%qvec(i,n2,k,1) - &
                                                0.5*(inoutbdry(igrid)%u_yN(i,k,2)**2 + inoutbdry(igrid)%u_yN(i,k,3)**2 + &
                                                inoutbdry(igrid)%u_yN(i,k,4)**2)

                inoutbdry(igrid)%u_yN(i,k,5)  = (gamma-1.d0)*inoutbdry(igrid)%u_yN(i,k,1)*inoutbdry(igrid)%u_yN(i,k,5)
            enddo
            enddo


            ! Store the pressure gradients at the outflow plane for the PNS outflow condition
            do k=1,n3
                tmp1(:,:,k) = grids(igrid)%g11(1:n1,1:n2,1)*p(:,:,k)
            enddo

            call xder(n1, n2 ,n3, tmp1, T, 'L', 'F', igrid, grids(igrid)%ds(1), MPI_X_COMM)

            inoutbdry(igrid)%pder_x(1:n2,1:n3,1) = T(2,:,:)
            inoutbdry(igrid)%pder_x(1:n2,1:n3,2) = T(n1,:,:)

            do k=1,n3
                tmp1(:,:,k) = grids(igrid)%g22(1:n1,1:n2,1)*p(:,:,k)
            enddo

            call yder(n1, n2, n3, tmp1, T, 'L', 'F', igrid, grids(igrid)%ds(2))

            inoutbdry(igrid)%pder_y(1:n1,1:n3,1) = T(:,1,:)
            inoutbdry(igrid)%pder_y(1:n1,1:n3,2) = T(:,n2,:)


            deallocate(tmp1, tmp2, dhdx, htmp)
            deallocate(p, T, uvw)


            flowvars(igrid)%qref(:,:,:,:) = flowvars(igrid)%qvec(:,:,:,:)
            flowvars(igrid)%dqnm1 = 0.d0

        enddo

        call writeout("grid", -1, 20, 0)
        call writeoutavg2D("grid", -1, 20, 0)

        ! Fresh start - All files indices are initialized to zero
        resindex = 0
        rstindex = 0
        visindex = 0

    endif

    deallocate(sbDistFuncGlobalStream, sbDistFuncGlobalSpan)
    if (myrank==0) write(*,*) 
    if (myrank==0) write(*,*) ' Initialization complete!'
  
return
end subroutine initialize



