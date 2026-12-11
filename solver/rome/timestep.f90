!> @file timestep.f90
!! @brief Time integrators: global step (timestep), explicit low-storage RK3 (rk3, rk45) and implicit BDF2 / Beam-Warming (imp_341).
!! @see timeint

! Initialize some of the variables required for time stepping
! esp. the RK-CN time integration coefficients
!> @brief Sets the coefficients of the low-storage RK3 scheme (gamma, zeta, stage times).
!! @see time_rk3
subroutine timestep_init()
    use RKpars_mod
    use filemanager_mod
    implicit none

    character*7 :: fname
    integer     :: flen

    ! Specify the RK-CN coefficients

    RKCNbeta(1)  = 4.d0/15.d0
    RKCNbeta(2)  = 1.d0/15.d0
    RKCNbeta(3)  = 1.d0/6.d0

    RKCNgamma(1) = 8.d0/15.d0
    RKCNgamma(2) = 5.d0/12.d0
    RKCNgamma(3) = 3.d0/4.d0

    RKCNzeta(1)  = 0.d0
    RKCNzeta(2)  = -17.d0/60.d0
    RKCNzeta(3)  = -5.d0/12.d0

    dtfac(1) = 8.d0/15.d0
    dtfac(2) = 2.d0/3.d0
    dtfac(3) = 1.d0

    resfile = fname // "xxx.dat"
    flen=len(trim(adjustl(resfile)))
    write(resfile(flen-6:flen-4),"(i3.3)") resindex

return
end subroutine timestep_init



!=======================================================================
!> @brief One global time step: explicit blocks (rk3), implicit blocks (imp_341), then the overset exchange (Interface).
!! @see time_step
subroutine timestep(iter, foundNaN)

    use conservedvars_mod
    use refsandpar_mod
    use mpicomms_mod
    use bcs_mod
    use inflowpars_mod
    implicit none
    
    integer :: foundNaN
    real    :: dti, dte
    integer :: idt
    integer :: n1, n2, n3, n13, iter
    integer :: i, j, k, l, igrid

    real, allocatable :: xinflow(:), yinflow(:), zinflow(:)
    real, allocatable :: du_y0(:,:,:), du_x0(:,:,:), du_yN(:,:,:), du_xN(:,:,:)
    real, allocatable :: du_x0_old(:,:,:), du_xN_old(:,:,:), du0_tmp(:,:,:), duN_tmp(:,:,:)



    ! ----------------- Loop over explicit blocks ------------------------
    do igrid = 1,Ngrid
        n1 = Nxp(igrid)
        n2 = Nyp(igrid)
        n3 = Nzp(igrid)
        n13  = n1*n3

        allocate(du_x0(n2,n3,5), du_xN(n2,n3,5), du_x0_old(n2,n3,5), du_xN_old(n2,n3,5))
        allocate(du0_tmp(n2,n3,5), duN_tmp(n2,n3,5))

        ! Find the inflow disturbance
        du_x0 = 0.d0
        du_xN = 0.d0
        du0_tmp = 0.d0
        duN_tmp = 0.d0

        du_x0_old = inoutbdry(igrid)%x0du_old(1:n2,1:n3,:)
        du_xN_old = inoutbdry(igrid)%xNdu_old(1:n2,1:n3,:)

        if (inoutbdry(igrid)%xbc(1)==100) then

            allocate(xinflow(n2), yinflow(n2))
            allocate(zinflow(n3))

            do j=1,n2
                xinflow(j) = grids(igrid)%xr(1,j)
                yinflow(j) = grids(igrid)%yr(1,j)
            enddo

            do k=1,n3
                zinflow(k) = grids(igrid)%zr(k)
            enddo

            ! Provide pre-computed inflow turbulence data 
            !call gendist(n2, n3, xinflow, yinflow, zinflow, Ma, 0.0, time, du_x0, Lx_inflow, Ly_inflow, chFST, if_inflow)

            ! Provide organized disturbances at the inflow plane
            !call orgDist(n2, n3, xinflow, yinflow, zinflow, Ma, 0.0, time, du_x0)

 
            ! First evaluate the covariant variables u_i
            do k=1,n3
            do j=1,n2
                du0_tmp(j,k,2) = grids(igrid)%dydx(1,j,1)*du_x0(j,k,2) + grids(igrid)%dydx(1,j,3)*du_x0(j,k,3)
                du0_tmp(j,k,3) = grids(igrid)%dydx(1,j,2)*du_x0(j,k,2) + grids(igrid)%dydx(1,j,4)*du_x0(j,k,3)
                du0_tmp(j,k,4) = sqrt(grids(igrid)%g_33)*du_x0(j,k,4)
            enddo
            enddo

            ! Now evaluate the physical contravariant variables u^i
            do k=1,n3
            do j=1,n2
                du_x0(j,k,2) = grids(igrid)%g11(1,j,1)*du0_tmp(j,k,2) + grids(igrid)%g12(1,j,1)*du0_tmp(j,k,3)
                du_x0(j,k,3) = grids(igrid)%g12(1,j,1)*du0_tmp(j,k,2) + grids(igrid)%g22(1,j,1)*du0_tmp(j,k,3)
                du_x0(j,k,4) = grids(igrid)%g33*du0_tmp(j,k,4)

                du_x0(j,k,2) = sqrt(grids(igrid)%g_11(1,j,1))*du_x0(j,k,2)
                du_x0(j,k,3) = sqrt(grids(igrid)%g_22(1,j,1))*du_x0(j,k,3)
                du_x0(j,k,4) = sqrt(grids(igrid)%g_33)*du_x0(j,k,4)
            enddo
            enddo
            ! Now du_x0 contains J.rho, u^1, u^2, u^3, p

            du0_tmp = (du_x0 - du_x0_old)/dble(grids(igrid)%tfac)

            deallocate(xinflow, yinflow)
        endif

        if (inoutbdry(igrid)%xbc(2)==100) then

            ! Specify outflow boundary condition here
            du_xN = 0.

!            ! First evaluate the covariant variables u_i
!            do k=1,n3
!            do j=1,n2
!                duN_tmp(j,k,2) = grids(igrid)%dydx(n1,j,1)*du_xN(j,k,2) + grids(igrid)%dydx(n1,j,3)*du_xN(j,k,3)
!                duN_tmp(j,k,3) = grids(igrid)%dydx(n1,j,2)*du_xN(j,k,2) + grids(igrid)%dydx(n1,j,4)*du_xN(j,k,3)
!                duN_tmp(j,k,4) = sqrt(grids(igrid)%g_33)*du_xN(j,k,4)
!            enddo
!            enddo
!
!            ! Now evaluate the physical contravariant variables u^i
!            do k=1,n3
!            do j=1,n2
!                du_xN(j,k,2) = grids(igrid)%g11(n1,j,1)*duN_tmp(j,k,2) + grids(igrid)%g12(n1,j,1)*duN_tmp(j,k,3)
!                du_xN(j,k,3) = grids(igrid)%g12(n1,j,1)*duN_tmp(j,k,2) + grids(igrid)%g22(n1,j,1)*duN_tmp(j,k,3)
!                du_xN(j,k,4) = grids(igrid)%g33*duN_tmp(j,k,4)
!
!                du_xN(j,k,2) = sqrt(grids(igrid)%g_11(n1,j,1))*du_xN(j,k,2)
!                du_xN(j,k,3) = sqrt(grids(igrid)%g_22(n1,j,1))*du_xN(j,k,3)
!                du_xN(j,k,4) = sqrt(grids(igrid)%g_33)*du_xN(j,k,4)
!            enddo
!            enddo
            ! Now du_x0 contains J.rho, u^1, u^2, u^3, p

            duN_tmp = (du_xN - du_xN_old)/dble(grids(igrid)%tfac)
        endif


        dte = dt/dble(grids(igrid)%tfac)

        do idt = 1, grids(igrid)%tfac
           if(foundNaN == 0) then
              du_x0 = du_x0_old + du0_tmp
              du_xN = du_xN_old + duN_tmp
              
              if (grids(igrid)%tscheme==0) call rk3(iter, igrid, n1, n2, n3, du_x0, du_xN, &
                          du_x0_old, du_xN_old, dte, foundNaN)

              !if (grids(igrid)%tscheme==0) call rk45(iter, igrid, n1, n2, n3, du_x0, du_xN, &
              !            du_x0_old, du_xN_old, dte, foundNaN)

              du_x0_old = du_x0
              du_xN_old = du_xN
           endif
        enddo

        inoutbdry(igrid)%x0du_old(1:n2,1:n3,:) = du_x0
        inoutbdry(igrid)%xNdu_old(1:n2,1:n3,:) = du_xN

        deallocate(du_x0, du_xN, du_x0_old, du_xN_old)
        deallocate(du0_tmp, duN_tmp)

    enddo

    ! ----------------- Loop over explicit blocks ------------------------


    ! ----------------- Loop over implicit blocks ------------------------
    do igrid = 1, Ngrid
        n1 = Nxp(igrid)
        n2 = Nyp(igrid)
        n3 = Nzp(igrid)
        n13  = n1*n3

        dti = dt/dble(grids(igrid)%tfac)

        do idt = 1, grids(igrid)%tfac
           if (foundNaN==0 .and. grids(igrid)%tscheme==1) call imp_341(iter, igrid, n1, n2, n3, dti, foundNaN)
        enddo
    enddo
    ! ----------------- Loop over implicit blocks ------------------------


    ! ----------------- Update time ----------------------------------
    time = time + dt
    !do igrid = 1, Ngrid
    !    n1 = Nxp(igrid)
    !    n2 = Nyp(igrid)
    !    n3 = Nzp(igrid)
    !    if(myrank==0) write(*,100) igrid,myrank,maxval(flowvars(igrid)%qvec(1:n1,1:n2,1:n3,2)), maxval(flowvars(igrid)%qvec(1:n1,1:n2,1:n3,4)), &
    !                 maxloc(flowvars(igrid)%qvec(1:n1,1:n2,1:n3,2))
    !enddo


    ! ----------------- Interpolate interface values ------------------------
   
    call Interface

    ! ----------------- End Interpolate interface values ---------------------


!100 format('  Test values =',2i5,2d25.14,3i7)

return
end subroutine timestep




!=======================================================================
! RK3 time stepping..
!> @brief Low-storage third-order Runge-Kutta step of one explicit block, with sponges, inflow/outflow conditions and filtering.
!! @see time_rk3
subroutine rk3(iter, ig, n1, n2, n3, du_x0, du_xN, du_x0_old, du_xN_old, dte, foundNaN)
    use conservedvars_mod
    use artificialProps_mod
    use RKpars_mod
    use bcs_mod
    use refsandpar_mod
    use mpicomms_mod

    implicit none

    integer                     :: iter, ig, n1, n2, n3, irk, i, j, k, foundNaN
    real, dimension(n2,n3,5)    :: du_x0, du_xN, du_x0_old, du_xN_old
    real                        :: dte, trk
    logical                     :: sgsflag, artvisflag

    integer                     :: haveNaN
    real, allocatable           :: q(:,:,:,:), qnew(:,:,:,:), dq(:,:,:,:), fluxvec(:,:,:,:)
    real, allocatable           :: flux_sp(:,:,:,:)
    real, allocatable           :: Omega(:,:,:,:), dOmegadt(:,:,:,:)

    real, allocatable           :: qsp(:,:,:,:)

    !if (myrank==0) write(*,*) ' Explicit zone, igrid =', ig

    allocate(q(n1,n2,n3,5), fluxvec(n1,n2,n3,5), qnew(n1,n2,n3,5), dq(n1,n2,n3,5))
    allocate(flux_sp(n1,n2,n3,5), qsp(n1,n2,n3,5))

    q = flowvars(ig)%qvec

    sgsflag = .true.
    artvisflag = .true.

    trk = time

    do irk = 1,nrk
        dq   = 0.d0

        ! Add the contribution from sub-level (k-2)
        ! (See Knut Akselvolls thesis, page 36, equation 3.3-4)
        if (irk > 1) dq = dte*RKCNzeta(irk)*fluxvec

        ! Evaluate contribution from sub-level (k-1)
        call fluxevaluate(ig, n1, n2, n3, q, fluxvec, flowvars(ig)%musgs, flowvars(ig)%ccipr, shockvars(ig)%ducros, shockvars(ig)%muArt_s,       &
        shockvars(ig)%muArt_b, shockvars(ig)%kArt, shockvars(ig)%shear_sensor, shockvars(ig)%delta, shockvars(ig)%deltaZ, grids(ig)%ds, grids(ig)%g11, &
        grids(ig)%g22, grids(ig)%g12, grids(ig)%g33, grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, grids(ig)%Jac,       &
        grids(ig)%c111, grids(ig)%c112, grids(ig)%c122, grids(ig)%c211, grids(ig)%c212, grids(ig)%c222, inoutbdry(ig)%xbc, &
        inoutbdry(ig)%ybc, inoutbdry(ig)%pder_x, inoutbdry(ig)%pder_y, sgsflag, artvisflag, grids(ig)%delta_sgs, grids(ig)%dydx, trk)


        ! Set sgsflag to false so sgs is evaluated only at the first substep
        sgsflag = .false.
        artvisflag = .false.


        ! Apply sponges wherever applicable
        qsp = flowvars(ig)%qref(1:n1,1:n2,1:n3,1:5)

        if (inoutbdry(ig)%i0sponge == 1) then
          if (abs(inoutbdry(ig)%xbc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=0 boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%i0beg, inoutbdry(ig)%i0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
          fluxvec = fluxvec - flux_sp
        endif

        if (inoutbdry(ig)%iNsponge == 1) then
          if (abs(inoutbdry(ig)%xbc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=N boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%iNbeg, inoutbdry(ig)%iNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif


        if (inoutbdry(ig)%j0sponge == 1) then
          if (abs(inoutbdry(ig)%ybc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=0 boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%j0beg, inoutbdry(ig)%j0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif

        if (inoutbdry(ig)%jNsponge == 1) then
          if (abs(inoutbdry(ig)%ybc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=N boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%jNbeg, inoutbdry(ig)%jNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif


        ! Add contribution from sub-level (k-1)
        qnew = q + dq + dte*RKCNgamma(irk)*fluxvec

!        call GilesInBCx(ig, n1, n2, n3, q, qnew, &
!                      inoutbdry(ig)%u_x0, du_x0, du_x0_old, inoutbdry(ig)%xbc, &
!                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                      grids(ig)%g_33, grids(ig)%Jac, dtfac(irk))

!        call GilesOutBCx(ig, n1, n2, n3, q, qnew, &
!                      inoutbdry(ig)%u_xN, du_xN, du_xN_old, inoutbdry(ig)%xbc, &
!                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                      grids(ig)%g_33, grids(ig)%Jac, dtfac(irk))


!        call RiemannBCx(ig, n1, n2, n3, qnew, &
!                       inoutbdry(ig)%u_x0, inoutbdry(ig)%u_xN, du_x0, du_x0_old, inoutbdry(ig)%xbc, &
!                       grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
!                       grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                       grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx, trk, dtfac(irk))
!
!        call RiemannBCy(ig, n1, n2, n3, qnew, &
!                       inoutbdry(ig)%u_y0, inoutbdry(ig)%u_yN, inoutbdry(ig)%ybc, &
!                       grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
!                       grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                       grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx, trk, dtfac(irk))

        call supersonicInflowBCx(ig, n1, n2, n3, qnew, &
                      inoutbdry(ig)%u_x0, inoutbdry(ig)%u_xN, inoutbdry(ig)%xbc, &
                      grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
                      grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx)

        call supersonicOutflowBCx(ig, n1, n2, n3, qnew, inoutbdry(ig)%xbc, grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, grids(ig)%Jac, grids(ig)%dydx)

        !call wallBCy(ig, n1, n2, n3, qnew, inoutbdry(ig)%ybc, &
        !             grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, &
        !             grids(ig)%xr(1:n1,1), grids(ig)%zr)


        q = qnew

    enddo

        ! All 5 variables filtered in one batched call (same alfa for each)
        call xfilt_everywhere_nv(n1, n2, n3, 5, q, filter_coeff - 0.05d0, ig, MPI_X_COMM)

        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,1), filter_coeff - 0.05d0, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,2), filter_coeff - 0.05d0, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,3), filter_coeff - 0.05d0, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,4), filter_coeff - 0.05d0, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,5), filter_coeff - 0.05d0, ig)

!        if (ig .eq. 2) then
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,1), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,2), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,3), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,4), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,5), filter_coeff, ig)
!        end if

 !       if (ig .eq. 1) then
 !         call yfilt(n1, n2, n3, q(:,:,:,1), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,2), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,3), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,4), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,5), 255, filter_coeff, .false., .true.)
 !       end if

        call zfilt(n1*n2, n3, q(:,:,:,1), filter_coeff - 0.05d0, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,2), filter_coeff - 0.05d0, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,3), filter_coeff - 0.05d0, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,4), filter_coeff - 0.50d0, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,5), filter_coeff - 0.05d0, MPI_Z_COMM)

    ! Test for NaNs
    call nanDetect(n1*n2*n3*5, q, haveNaN)
    call mpi_allreduce(haveNaN, foundNaN, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
    
    if(foundNaN == 0) then
        flowvars(ig)%qvec = q
    else
        if(myrank==0) write(*,*) ' NaN detected in explicit solve.'
    endif

    deallocate(q, fluxvec, qnew, dq, flux_sp, qsp)

return
end subroutine rk3

!=======================================================================
! R45 time stepping..
!> @brief Low-storage fourth-order Runge-Kutta step (alternative explicit integrator).
subroutine rk45(iter, ig, n1, n2, n3, du_x0, du_xN, du_x0_old, du_xN_old, dte, foundNaN)
    use conservedvars_mod
    use artificialProps_mod
    use RKpars_mod
    use bcs_mod
    use refsandpar_mod
    use mpicomms_mod

    implicit none

    integer                     :: iter, ig, n1, n2, n3, irk, i, j, k, foundNaN
    real, dimension(n2,n3,5)    :: du_x0, du_xN, du_x0_old, du_xN_old
    real                        :: dte, trk
    logical                     :: sgsflag, artvisflag

    integer                     :: haveNaN
    real, allocatable           :: q(:,:,:,:), qnew(:,:,:,:), dq(:,:,:,:), fluxvec(:,:,:,:)
    real, allocatable           :: flux_sp(:,:,:,:)
    real, allocatable           :: Omega(:,:,:,:), dOmegadt(:,:,:,:)

    real, allocatable           :: qsp(:,:,:,:)
    real                        :: A(5), B(5) ! Runge-Kutta coefficients

    !if (myrank==0) write(*,*) ' Explicit zone, igrid =', ig


    allocate(q(n1,n2,n3,5), fluxvec(n1,n2,n3,5), qnew(n1,n2,n3,5), dq(n1,n2,n3,5))
    allocate(flux_sp(n1,n2,n3,5), qsp(n1,n2,n3,5))

    q = flowvars(ig)%qvec

    sgsflag = .true.
    artvisflag = .true.

    ! Low-storage Runge-Kutta coefficients
    A(1) = 0.0d0
    A(2) = -6234157559845.0d0/12983515589748.0d0
    A(3) = -6194124222391.0d0/4410992767914.0d0
    A(4) = -31623096876824.0d0/15682348800105.0d0
    A(5) = -12251185447671.0d0/11596622555746.0d0
    B(1) = 494393426753.0d0/4806282396855.0d0
    B(2) = 4047970641027.0d0/5463924506627.0d0
    B(3) = 9795748752853.0d0/13190207949281.0d0
    B(4) = 4009051133189.0d0/8539092990294.0d0
    B(5) = 1348533437543.0d0/7166442652324.0d0

    trk = time
    dq = 0.0d0 ! Initialize dq
    do irk = 1,5

    
        ! Evaluate contribution from sub-level (k-1)
        call fluxevaluate(ig, n1, n2, n3, q, fluxvec, flowvars(ig)%musgs, flowvars(ig)%ccipr, shockvars(ig)%ducros, shockvars(ig)%muArt_s,       &
        shockvars(ig)%muArt_b, shockvars(ig)%kArt, shockvars(ig)%shear_sensor, shockvars(ig)%delta, shockvars(ig)%deltaZ, grids(ig)%ds, grids(ig)%g11, &
        grids(ig)%g22, grids(ig)%g12, grids(ig)%g33, grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, grids(ig)%Jac,       &
        grids(ig)%c111, grids(ig)%c112, grids(ig)%c122, grids(ig)%c211, grids(ig)%c212, grids(ig)%c222, inoutbdry(ig)%xbc, &
        inoutbdry(ig)%ybc, inoutbdry(ig)%pder_x, inoutbdry(ig)%pder_y, sgsflag, artvisflag, grids(ig)%delta_sgs, grids(ig)%dydx, trk)

        ! Set sgsflag to false so sgs is evaluated only at the first substep
        sgsflag = .false.
        artvisflag = .false.

        ! Apply sponges wherever applicable
        qsp = flowvars(ig)%qref(1:n1,1:n2,1:n3,1:5)

        if (inoutbdry(ig)%i0sponge == 1) then
          if (abs(inoutbdry(ig)%xbc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=0 boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%i0beg, inoutbdry(ig)%i0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
          fluxvec = fluxvec - flux_sp
        endif

        if (inoutbdry(ig)%iNsponge == 1) then
          if (abs(inoutbdry(ig)%xbc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=N boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%iNbeg, inoutbdry(ig)%iNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif


        if (inoutbdry(ig)%j0sponge == 1) then
          if (abs(inoutbdry(ig)%ybc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=0 boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%j0beg, inoutbdry(ig)%j0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif

        if (inoutbdry(ig)%jNsponge == 1) then
          if (abs(inoutbdry(ig)%ybc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=N boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%jNbeg, inoutbdry(ig)%jNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
                       
          fluxvec = fluxvec - flux_sp
        endif


        ! Update q
        dq = dte*fluxvec + A(irk)*dq
        qnew = q + B(irk)*dq

!        call GilesInBCx(ig, n1, n2, n3, q, qnew, &
!                      inoutbdry(ig)%u_x0, du_x0, du_x0_old, inoutbdry(ig)%xbc, &
!                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                      grids(ig)%g_33, grids(ig)%Jac, dtfac(irk))

!        call GilesOutBCx(ig, n1, n2, n3, q, qnew, &
!                      inoutbdry(ig)%u_xN, du_xN, du_xN_old, inoutbdry(ig)%xbc, &
!                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                      grids(ig)%g_33, grids(ig)%Jac, dtfac(irk))


!        call RiemannBCx(ig, n1, n2, n3, qnew, &
!                       inoutbdry(ig)%u_x0, inoutbdry(ig)%u_xN, du_x0, du_x0_old, inoutbdry(ig)%xbc, &
!                       grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
!                       grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                       grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx, trk, dtfac(irk))
!
!        call RiemannBCy(ig, n1, n2, n3, qnew, &
!                       inoutbdry(ig)%u_y0, inoutbdry(ig)%u_yN, inoutbdry(ig)%ybc, &
!                       grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
!                       grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
!                       grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx, trk, dtfac(irk))

        call supersonicInflowBCx(ig, n1, n2, n3, qnew, &
                      inoutbdry(ig)%u_x0, inoutbdry(ig)%u_xN, inoutbdry(ig)%xbc, &
                      grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, &
                      grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx)

        call supersonicOutflowBCx(ig, n1, n2, n3, qnew, inoutbdry(ig)%xbc, grids(ig)%g11,  grids(ig)%g22,  grids(ig)%g12,  grids(ig)%g33, &
                      grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, grids(ig)%Jac,  grids(ig)%dydx)

        !call wallBCy(ig, n1, n2, n3, qnew, inoutbdry(ig)%ybc, &
        !             grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, &
        !             grids(ig)%xr(1:n1,1), grids(ig)%zr)


        q = qnew

    enddo


        ! All 5 variables filtered in one batched call (same alfa for each)
        call xfilt_everywhere_nv(n1, n2, n3, 5, q, filter_coeff, ig, MPI_X_COMM)

        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,1), filter_coeff, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,2), filter_coeff, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,3), filter_coeff, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,4), filter_coeff, ig)
        call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,5), filter_coeff, ig)

!        if (ig .eq. 2) then
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,1), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,2), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,3), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,4), filter_coeff, ig)
!          call yfilt_everywhere(n1, n2, n3, q(1:n1,1:n2,1:n3,5), filter_coeff, ig)
!        end if

 !       if (ig .eq. 1) then
 !         call yfilt(n1, n2, n3, q(:,:,:,1), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,2), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,3), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,4), 255, filter_coeff, .false., .true.)
 !         call yfilt(n1, n2, n3, q(:,:,:,5), 255, filter_coeff, .false., .true.)
 !       end if

        call zfilt(n1*n2, n3, q(:,:,:,1), filter_coeff, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,2), filter_coeff, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,3), filter_coeff, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,4), filter_coeff, MPI_Z_COMM)
        call zfilt(n1*n2, n3, q(:,:,:,5), filter_coeff, MPI_Z_COMM)

    ! Test for NaNs
    call nanDetect(n1*n2*n3*5, q, haveNaN)
    call mpi_allreduce(haveNaN, foundNaN, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
    
    if(foundNaN == 0) then
        flowvars(ig)%qvec = q
    else
        if(myrank==0) write(*,*) ' NaN detected in explicit solve.'
    endif

    deallocate(q, fluxvec, qnew, dq, flux_sp, qsp)

return
end subroutine rk45

!=======================================================================
! Subroutine to handle implicit time integration (3-4-1 scheme)
!  ig == Grid number
!  n1, n2, n3 == Grid size
!  iter, dt == Iteration number and time step
!> @brief Implicit BDF2 step with nimp Newton-like sub-iterations; each sub-iteration builds the RHS and calls implicitsolve.
!! @see time_bdf2
subroutine imp_341(iter, ig, n1, n2, n3, dti, foundNaN)

    use RKpars_mod
    use conservedvars_mod
    use artificialProps_mod
    use refsandpar_mod
    use bcs_mod
    use mpicomms_mod
    use models_mod, only: usebodyforce
    use mpidefs_mod, only: px, pz
    use griddefs_mod, only: grids

    use lhsreuse_mod
    implicit none
    integer           :: iter, ig, n1, n2, n3, irank, foundNaN
    real              :: dti, fac
    logical           :: sgsflag, artvisflag

    real, allocatable :: q(:,:,:,:), dq(:,:,:,:), fluxvec(:,:,:,:), rhs_exp(:,:,:,:)
    real, allocatable :: tmp1(:,:,:), tmpres(:,:,:,:)
    real, allocatable :: flux_sp(:,:,:,:), qsp(:,:,:,:)
 

    real :: rms_local, rms_global, timp
    real, allocatable    :: res_max(:)
    integer, allocatable :: res_loc(:,:)
    integer, dimension(1) :: imax

    integer           :: i, j, k, l, iimp, haveNaN


    !if (myrank==0) write(*,*) ' Implicit zone, igrid =',ig

    ! The periodic pentadiagonal solver of the implicit z sweep (and of the x
    ! sweep on x-periodic blocks) builds a reduced system of 4*p rows that must
    ! hold the 11-point bandwidth: p = 2 ranks corrupts memory. Use 1 or >= 3.
    if (pz == 2 .and. n3 > 1) then
        if (myrank==0) print*,' ERROR: implicit blocks need pz = 1 or pz >= 3 (pz = 2 is not supported)'
        call flush(6)
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    endif
    if (px == 2 .and. grids(ig)%grid_pnflags(1) == 'p') then
        if (myrank==0) print*,' ERROR: x-periodic implicit blocks need px >= 3 (px = 2 is not supported)'
        call flush(6)
        call MPI_Barrier(MPI_COMM_WORLD, ierr)
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    endif

    allocate(fluxvec(n1,n2,n3,5), q(n1,n2,n3,5), rhs_exp(n1,n2,n3,5), dq(n1,n2,n3,5), tmp1(n1,n2,n3))
    allocate(flux_sp(n1,n2,n3,5), qsp(n1,n2,n3,5))

    allocate(res_max(numprocs))
    allocate(res_loc(4,numprocs))

    q = flowvars(ig)%qvec

    sgsflag = .true.
    artvisflag = .true.
  
    if (iter==1) then
        if (myrank==0) print*,' Euler implicit integration '
        rhs_exp = q
        fac = 1.0d0
    else
        rhs_exp = q + (1.d0/3.d0)*flowvars(ig)%dqnm1(1:n1,1:n2,1:n3,1:5)
        fac = 2.d0/3.d0
    endif

    flowvars(ig)%dqnm1(1:n1,1:n2,1:n3,1:5) = q

    timp = time + dti

    qsp = flowvars(ig)%qref(1:n1,1:n2,1:n3,1:5)

    do iimp=1,nimp

        ! Evaluate flux
        call fluxevaluate(ig, n1, n2, n3, q, fluxvec,  flowvars(ig)%musgs, flowvars(ig)%ccipr, shockvars(ig)%ducros , shockvars(ig)%muArt_s,       &
        shockvars(ig)%muArt_b, shockvars(ig)%kArt, shockvars(ig)%shear_sensor, shockvars(ig)%delta, shockvars(ig)%deltaZ, grids(ig)%ds, grids(ig)%g11, &
        grids(ig)%g22, grids(ig)%g12, grids(ig)%g33, grids(ig)%g_11, grids(ig)%g_22, grids(ig)%g_12, grids(ig)%g_33, grids(ig)%Jac,       &
        grids(ig)%c111, grids(ig)%c112, grids(ig)%c122, grids(ig)%c211, grids(ig)%c212, grids(ig)%c222, inoutbdry(ig)%xbc, &
        inoutbdry(ig)%ybc, inoutbdry(ig)%pder_x, inoutbdry(ig)%pder_y, sgsflag, artvisflag, grids(ig)%delta_sgs, grids(ig)%dydx, timp)
       
        ! Add body force 
        if(usebodyforce) then
            call body_force(ig, n1, n2, n3, q, fluxvec, grids(ig)%g11, grids(ig)%g22, grids(ig)%g12, grids(ig)%g33, grids(ig)%g_11, grids(ig)%g_22, &
            grids(ig)%g_12, grids(ig)%g_33, grids(ig)%xr(1:n1,1), grids(ig)%yr(1:n1,1), grids(ig)%zr,grids(ig)%xr,grids(ig)%yr,grids(ig)%dydx)
        end if

        ! Set sgsflag to false so sgs is evaluated only at the first subiteration
        sgsflag = .false.
        artvisflag = .false.
   
        ! Apply sponges wherever applicable (qsp, the reference state, is
        ! copied once per step before the sub-iterations; the sponges do not
        ! modify it)


        if (inoutbdry(ig)%i0sponge == 1) then
          if (abs(inoutbdry(ig)%xbc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=0 boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%i0beg, inoutbdry(ig)%i0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))
          fluxvec = fluxvec - flux_sp
        endif

        if (inoutbdry(ig)%iNsponge == 1) then
          if (abs(inoutbdry(ig)%xbc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow i=N boundary'

          call Isponge(n1, n2, n3, inoutbdry(ig)%iNbeg, inoutbdry(ig)%iNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))

          fluxvec = fluxvec - flux_sp
        endif


        if (inoutbdry(ig)%j0sponge == 1) then
          if (abs(inoutbdry(ig)%ybc(1)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=0 boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%j0beg, inoutbdry(ig)%j0end, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))

          fluxvec = fluxvec - flux_sp
        endif


        if (inoutbdry(ig)%jNsponge == 1) then
          if (abs(inoutbdry(ig)%ybc(2)) < 100) write(*,*) ' WARNING - Sponge at non-inflow/outflow j=N boundary'

          call Jsponge(n1, n2, n3, inoutbdry(ig)%jNbeg, inoutbdry(ig)%jNend, flux_sp, q, qsp, &
                       grids(ig)%g_11(1:n1,1:n2,1:4), grids(ig)%g_12(1:n1,1:n2,1:4), &
                       grids(ig)%g_22(1:n1,1:n2,1:4), grids(ig)%g_33, grids(ig)%Jac(1:n1,1:n2,1:4))

          fluxvec = fluxvec - flux_sp
        endif

        do l=1,5
        do k=1,n3
        do j=1,n2
        do i=1,n1
            dq(i,j,k,l) = rhs_exp(i,j,k,l) + fac*dti*fluxvec(i,j,k,l) - q(i,j,k,l)
        enddo
        enddo
        enddo
        enddo

        ! Relocate all deltaq's to the rho location
        call xint(n1, n2, n3, dq(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
        dq(:,:,:,2) = tmp1(:,:,:)
        call yint(n1, n2, n3, dq(:,:,:,3), tmp1, 'R', 'F', ig)
        dq(:,:,:,3) = tmp1(:,:,:)
        call zint(n1, n2, n3, dq(:,:,:,4), tmp1, 'R', ig, MPI_Z_COMM)
        dq(:,:,:,4) = tmp1(:,:,:)

        ! sub-iterations 2..nimp may reuse the implicit operator of the first (lhsreuse.f90)
        lhs_reuse_now = iimp > 1
        call implicitsolve(ig, n1, n2, n3, q, dq, shockvars(ig)%muArt_b, dti, fac, grids(ig)%ds,  &
                         grids(ig)%g11(:,:,1),  grids(ig)%g22(:,:,1),  grids(ig)%g12(:,:,1),  grids(ig)%g33, &
                         grids(ig)%g_11(:,:,1), grids(ig)%g_22(:,:,1), grids(ig)%g_12(:,:,1), grids(ig)%g_33, &
                         grids(ig)%Jac(:,:,1),  grids(ig)%dydx(:,:,1), grids(ig)%c111(:,:,1), grids(ig)%c112(:,:,1), &
                         grids(ig)%c122(:,:,1), grids(ig)%c211(:,:,1), grids(ig)%c212(:,:,1), grids(ig)%c222(:,:,1), &
                         inoutbdry(ig)%u_x0, inoutbdry(ig)%u_xN, inoutbdry(ig)%xbc, &
                         inoutbdry(ig)%ybc, grids(ig)%xr(1:n1,1), grids(ig)%yr(1:n1,1), grids(ig)%zr, timp)


        ! Relocate all deltaq's to their original location
        call xint(n1, n2, n3, dq(:,:,:,2), tmp1, 'L', 'F', ig, MPI_X_COMM)
        dq(:,:,:,2) = tmp1(:,:,:)
        call yint(n1, n2, n3, dq(:,:,:,3), tmp1, 'L', 'F', ig)
        dq(:,:,:,3) = tmp1(:,:,:)
        call zint(n1, n2, n3, dq(:,:,:,4), tmp1, 'L', ig, MPI_Z_COMM)
        dq(:,:,:,4) = tmp1(:,:,:)


        q = q + dq

        ! Optional log of the sub-iteration corrections (IMPADENS_SUBITER_LOG=1):
        ! max|dq| per conserved variable, written by rank 0 to subiter_<grid>.log
        if (subiter_log()) call log_subiter(iter, iimp, ig, n1, n2, n3, dq)

        res_max(myrank+1) = maxval(dq(1:n1,1:n2,1:n3,1:5))
        res_loc(:,myrank+1) = maxloc(dq(1:n1,1:n2,1:n3,1:5))

        do irank=1,numprocs-1
            if (myrank==irank) then
                call MPI_SEND(res_max(irank+1), 1, MPI_REAL8, 0, irank, MPI_COMM_WORLD, ierr)
                call MPI_SEND(res_loc(1,irank+1), 4, MPI_INTEGER, 0, irank, MPI_COMM_WORLD, ierr)
            endif
            if (myrank==0) then
                call MPI_RECV(res_max(irank+1), 1, MPI_REAL8, irank, irank, MPI_COMM_WORLD, status, ierr)
                call MPI_RECV(res_loc(1,irank+1), 4, MPI_INTEGER, irank, irank, MPI_COMM_WORLD, status, ierr)
            endif
        enddo

        if (myrank==0) then
          imax=maxloc(res_max)
          i=imax(1)
          !write(200+myrank,100) iter, iimp, maxval(res_max), i-1, res_loc(1,i), res_loc(2,i), res_loc(3,i), res_loc(4,i)
        endif

!100     format(2i5,1d25.14,5i7)

    enddo

    ! x filter: xfilt is the periodic (z) filter applied along x, which is only
    ! valid for grids periodic in x (O-grids). With inflow/outflow x boundaries
    ! it would mix the outflow state into the inflow points, so use the
    ! label-aware filter with boundary closures there.
    if (inoutbdry(ig)%xbc(1) == -200) then
       call xfilt(n1, n2*n3, q(:,:,:,1), filter_coeff, MPI_X_COMM)
       call xfilt(n1, n2*n3, q(:,:,:,2), filter_coeff, MPI_X_COMM)
       call xfilt(n1, n2*n3, q(:,:,:,3), filter_coeff, MPI_X_COMM)
       call xfilt(n1, n2*n3, q(:,:,:,4), filter_coeff, MPI_X_COMM)
       call xfilt(n1, n2*n3, q(:,:,:,5), filter_coeff, MPI_X_COMM)
    else
       call xfilt_everywhere_nv(n1, n2, n3, 5, q, filter_coeff, ig, MPI_X_COMM)
    endif

!    call yfilt_everywhere(n1, n2, n3, q(:,:,:,1), filter_coeff, ig)
!    call yfilt_everywhere(n1, n2, n3, q(:,:,:,2), filter_coeff, ig)
!    call yfilt_everywhere(n1, n2, n3, q(:,:,:,3), filter_coeff, ig)
!    call yfilt_everywhere(n1, n2, n3, q(:,:,:,4), filter_coeff, ig)
!    call yfilt_everywhere(n1, n2, n3, q(:,:,:,5), filter_coeff, ig)

    call yfilt(n1, n2, n3, q(:,:,:,1), nFiltImp, filter_coeff, .false., .true.)
    call yfilt(n1, n2, n3, q(:,:,:,2), nFiltImp, filter_coeff, .false., .true.)
    call yfilt(n1, n2, n3, q(:,:,:,3), nFiltImp, filter_coeff, .false., .true.)
    call yfilt(n1, n2, n3, q(:,:,:,4), nFiltImp, filter_coeff, .false., .true.)
    call yfilt(n1, n2, n3, q(:,:,:,5), nFiltImp, filter_coeff, .false., .true.)

    call zfilt(n1*n2, n3, q(:,:,:,1), filter_coeff, MPI_Z_COMM)
    call zfilt(n1*n2, n3, q(:,:,:,2), filter_coeff, MPI_Z_COMM)
    call zfilt(n1*n2, n3, q(:,:,:,3), filter_coeff, MPI_Z_COMM)
    call zfilt(n1*n2, n3, q(:,:,:,4), filter_coeff, MPI_Z_COMM)
    call zfilt(n1*n2, n3, q(:,:,:,5), filter_coeff, MPI_Z_COMM)

    ! Test for NaNs
    call nanDetect(n1*n2*n3*5, q, haveNaN)
    call mpi_allreduce(haveNaN, foundNaN, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
    
    if(foundNaN == 0) then
       flowvars(ig)%dqnm1  = q - flowvars(ig)%dqnm1
       flowvars(ig)%qvec = q
    else
        if(myrank==0) write(*,*) ' NaN detected in implicit solve.'
    endif


    deallocate(res_max)
    deallocate(res_loc)
    deallocate(flux_sp, qsp)
    deallocate(fluxvec, q, rhs_exp, dq, tmp1)

return
end subroutine imp_341


!=======================================================================
!> @brief Writes max|dq| per conserved variable of a sub-iteration (rank 0,
!! file subiter_<grid>.log: iteration, sub-iteration, five maxima).
!! Diagnostic only: the solution is not modified.
subroutine log_subiter(iter, iimp, ig, n1, n2, n3, dq)
    use mpicomms_mod      ! myrank, ierr, MPI constants
    implicit none
    integer                     :: iter, iimp, ig, n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real                        :: loc(5), glob(5)
    integer                     :: l, u
    character(len=32)           :: fname
    logical                     :: isopen
    do l = 1, 5
        loc(l) = maxval(abs(dq(:,:,:,l)))
    enddo
    call MPI_REDUCE(loc, glob, 5, MPI_REAL8, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
    if (myrank == 0) then
        u = 900 + ig
        inquire(unit=u, opened=isopen)
        if (.not. isopen) then
            write(fname, '(a,i0,a)') 'subiter_', ig, '.log'
            open(unit=u, file=fname, status='replace', action='write')
            write(u, '(a)') '# iter  subiter  max|dq|: rho  rho.u1  rho.u2  rho.u3  E'
        endif
        write(u, '(i7,i4,5es12.4)') iter, iimp, glob
        flush(u)
    endif
end subroutine log_subiter
