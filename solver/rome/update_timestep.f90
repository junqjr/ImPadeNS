!> @file update_timestep.f90
!! @brief CFL-based time step (convective and diffusive limits, including the LAD coefficients).
!! @see time_step

!=======================================================================
! This routine computes the maximum CFL
!=======================================================================
!> @brief Computes the convective and diffusive CFL numbers and the admissible time step of each block.
subroutine eval_timestep()

    use griddefs_mod
    use control_mod
    use conservedvars_mod
    use refsandpar_mod
    use mpicomms_mod
    use bcs_mod
    use artificialProps_mod

    implicit none
    integer              :: n1, n2, n3
    real, allocatable    :: uvw(:,:,:,:), rtmp(:,:,:), aux1(:,:)
    real, allocatable    :: p(:,:,:), T(:,:,:), cs(:,:,:)
    real, allocatable    :: q(:,:,:,:), CFLptwise(:,:,:)
    integer              :: imin, imax, kmin, kmax
    integer              :: i, j, k, igrid
    real                 :: aoa, next_dt
    real, allocatable    :: mustore(:,:,:)
    real, allocatable    :: mu(:,:,:)
    real, allocatable    :: beta(:,:,:)
    real, allocatable    :: kappa(:,:,:)
    real, allocatable    :: rho(:,:,:)
    real, allocatable    :: tmp1(:,:,:)
    real, allocatable    :: tmp2(:,:,:)
    real, allocatable    :: tmp3(:,:,:)

    do igrid = 1,Ngrid

        n1 = Nxp(igrid)
        n2 = Nyp(igrid)
        n3 = Nzp(igrid)

        allocate(uvw(n1,n2,n3,3), rtmp(n1,n2,n3), cs(n1,n2,n3))
        allocate(p(n1,n2,n3), rho(n1,n2,n3), T(n1,n2,n3), q(n1,n2,n3,5))
        allocate(mustore(n1,n2,n3))
        allocate(mu(n1,n2,n3))
        allocate(beta(n1,n2,n3))
        allocate(kappa(n1,n2,n3))
        allocate(tmp1(n1,n2,n3))
        allocate(tmp2(n1,n2,n3))
        allocate(tmp3(n1,n2,n3))


        q = flowvars(igrid)%qvec ! Flow variables

        ! Compute primitive variables !
        call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, grids(igrid)%g_11, grids(igrid)%g_22,  grids(igrid)%g_12, grids(igrid)%g_33, igrid)

        do k=1,n3
              rho(:,:,k)   = q(:,:,k,1)/grids(igrid)%Jac(:,:,1)
              cs(:,:,k)     = gamma*p(:,:,k)/q(:,:,k,1)
              cs(:,:,k)     = sqrt(cs(:,:,k))
        end do

        ! Put everything in the rho node
        rtmp = uvw(:,:,:,1)
        call xint(n1, n2, n3, rtmp, uvw(:,:,:,1), 'R', 'F', igrid, MPI_X_COMM)

        rtmp = uvw(:,:,:,2)
        call yint(n1, n2, n3,  rtmp, uvw(:,:,:,2), 'R', 'F', igrid)
   
        if (n3 > 1) then
            rtmp = uvw(:,:,:,3)
            call zint(n1, n2, n3, rtmp, uvw(:,:,:,3), 'R', igrid, MPI_Z_COMM)
        else
            uvw(:,:,:,3) = 0d0
        endif


        ! Get the physical components of the velocity field (with respect to the
        ! curvilinear base) at rho-node
        do k = 1,n3
            uvw(:,:,k,1) = uvw(:,:,k,1)*dsqrt(grids(igrid)%g_11(:,:,1))
            uvw(:,:,k,2) = uvw(:,:,k,2)*dsqrt(grids(igrid)%g_22(:,:,1))
        enddo
        uvw(:,:,:,3) = uvw(:,:,:,3)*dsqrt(grids(igrid)%g_33)



        ! ------------------------- Convective CFL -----------------------------
        allocate(CFLptwise(n1,n2,n3))
        ! if (grids(igrid)%tscheme==1) then
        !     ! If implicit scheme is activated, consider just csi-direction.
        !     ! That is the direction that probably will limit the timestep.
        !     do k = 1,n3
        !         CFLptwise(:,:,k) = ( dabs(uvw(:,:,k,1)) + dabs(cs(:,:,k)) )/grids(igrid)%dcsi
        !     enddo
        ! else
            ! do k = 1,n3
            !     CFLptwise(:,:,k) = dabs(uvw(:,:,k,1))/grids(igrid)%ds(1)*dsqrt(grids(igrid)%g_11(:,:,1)) + &
            !                        dabs(uvw(:,:,k,2))/grids(igrid)%ds(2)*dsqrt(grids(igrid)%g_22(:,:,1))  + &
            !                        dabs(uvw(:,:,k,3))/grids(igrid)%ds(3)*dsqrt(grids(igrid)%g_33) + &
            !                        dabs(cs(:,:,k))/min(grids(igrid)%ds(1)*dsqrt(grids(igrid)%g_11(:,:,1)), grids(igrid)%ds(2)*dsqrt(grids(igrid)%g_22(:,:,1)))
            ! enddo
            do k = 1,n3
                CFLptwise(:,:,k) = dabs(uvw(:,:,k,1))/grids(igrid)%ds(1)*dsqrt(grids(igrid)%g_11(:,:,1)) + &
                                   dabs(uvw(:,:,k,2))/grids(igrid)%ds(2)*dsqrt(grids(igrid)%g_22(:,:,1))  + &
                                   dabs(uvw(:,:,k,3))/grids(igrid)%ds(3)*dsqrt(grids(igrid)%g_33) + &
                                   cs(:,:,k)*dsqrt(1.0d0/(grids(igrid)%ds(1)*dsqrt(grids(igrid)%g_11(:,:,1)))**2 + &
                                   1.0d0/(grids(igrid)%ds(2)*dsqrt(grids(igrid)%g_22(:,:,1)))**2 + &
                                   1.0d0/(grids(igrid)%ds(3)*dsqrt(grids(igrid)%g_33))**2)
            enddo
        ! endif

        cflConv(igrid) = maxval(CFLptwise)
        dtConv(igrid)  = fact_CFL*1.d0/cflConv(igrid)
        cflConv(igrid) = dt*cflConv(igrid)
        deallocate(CFLptwise)
        ! ----------------------------------------------------------------------

        ! ! ---------------------------- Viscous CFL -----------------------------
        ! cflDiff_mu(igrid) = minval(Re*grids(igrid)%dVol**(2./3.))
        ! dtDiff_mu(igrid)  = 0.2*cflDiff_mu(igrid)
        ! cflDiff_mu(igrid) = dt/cflDiff_mu(igrid)
        ! ! ----------------------------------------------------------------------

        ! ---------------------------- Viscous CFL (Shear viscosity) -----------------------------
        mustore = ((((gamma - 1.0d0)*T)**(3.0d0/2.0d0))*((1.0d0 + mu_const)/((gamma - 1.0d0)*T + mu_const)))   ! Sutherland's Law
        mu = mustore + shockvars(igrid)%muArt_s(:,:,:) ! Physical shear viscosity + artificial shear viscosity
        do k = 1,n3
            tmp1(:,:,k) = (rho(:,:,k)/mu(:,:,k))*Re*grids(igrid)%dVol**(2./3.)
        end do
        cflDiff_mu(igrid) = minval(tmp1)
        dtDiff_mu(igrid)  = 0.2*cflDiff_mu(igrid)
        cflDiff_mu(igrid) = dt/cflDiff_mu(igrid)
        ! ----------------------------------------------------------------------

        ! ---------------------------- Viscous CFL (Bulk viscosity) -----------------------------
        beta = shockvars(igrid)%muArt_b(:,:,:) ! Artifificial bulk viscosity 
        do k = 1,n3
            tmp2(:,:,k) = (rho(:,:,k)/beta(:,:,k))*Re*grids(igrid)%dVol**(2./3.)
        end do
        cflDiff_b(igrid) = minval(tmp2)
        dtDiff_b(igrid)  = 0.2*cflDiff_b(igrid)
        cflDiff_b(igrid) = dt/cflDiff_b(igrid)
        ! ----------------------------------------------------------------------

        ! ---------------------------- Viscous CFL (Thermal conductivity) -----------------------------
        kappa = mustore + shockvars(igrid)%kArt(:,:,:) ! Assuming that mu* = kapaa*
        do k = 1,n3
            tmp3(:,:,k) = ((rho(:,:,k)*(cs(:,:,k)**2))/(kappa(:,:,k)*T(:,:,k)))*Re*Pr*grids(igrid)%dVol**(2./3.)
        end do
        cflDiff_k(igrid) = minval(tmp3)
        dtDiff_k(igrid)  = 0.2*cflDiff_k(igrid)
        cflDiff_k(igrid) = dt/cflDiff_k(igrid)

        ! ---------------------------------------------------------------------- 

        ! cflMax(igrid) = maxval((/ cflConv(igrid), cflDiff_mu(igrid) /))
        ! dtMax(igrid)  = minval((/ dtConv(igrid),  dtDiff_mu(igrid) /))

        cflMax(igrid) = maxval((/ cflConv(igrid), cflDiff_mu(igrid), cflDiff_b(igrid), cflDiff_k(igrid) /))
        dtMax(igrid)  = minval((/ dtConv(igrid),  dtDiff_mu(igrid), dtDiff_b(igrid), dtDiff_k(igrid) /))

        !deallocate(uvw, rtmp, cs, p, T, q, rho)
        deallocate(uvw, rtmp, cs, p, T, q, mu, mustore, rho, tmp1, tmp2, tmp3, beta, kappa)

    end do       

    call MPI_ALLREDUCE( cflConv, cflConv_g, ngrid, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( cflDiff_mu, cflDiff_mu_g, ngrid, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( cflDiff_b, cflDiff_b_g, ngrid, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( cflDiff_k, cflDiff_k_g, ngrid, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)

    call MPI_ALLREDUCE( dtConv, dtConv_g, ngrid, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( dtDiff_mu, dtDiff_mu_g, ngrid, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( dtDiff_b, dtDiff_b_g, ngrid, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( dtDiff_k, dtDiff_k_g, ngrid, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)

    call MPI_ALLREDUCE( cflMax, cflMax_g, ngrid, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( dtMax,  dtMax_g,  ngrid, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)

    next_dt = minval(dtMax_g)

    do igrid = 1,ngrid
        grids(igrid)%cfl = cflMax_g(igrid)
    enddo

    ! If starting from rstfile, force NOT to use dt specified in the initialize routine
    ! if (initRst.eqv..true.) dt = next_dt ! DONT NEED THIS ANYMORE - WRITING dt IN THE RSTFILE

    ! Avoids the timestep variation to be greater than 10% of the previous value
    ! This is good for a restarting, fresh start simulation, or after writing
    ! an output. It makes a ramp-like increase or decrease of dt.
    if (dt*1.1 < next_dt) next_dt = dt*1.1
    if (dt*0.9 > next_dt) next_dt = dt*0.9

    ! Check if an output file is about to be written so that we need to modify next_dt
    call look4output(next_dt)

    ! if(myrank==0)then
    !     write(*,"(A,F11.7)") '     Actual dt:         ', dt*Ma
    !     write(*,"(A,F11.7)") '     Next dt:           ', next_dt*Ma
    !     write(*,"(A,F11.7)") '     Conv CFL-based dt: ', minval(dtConv_g(:))*Ma
    !     write(*,"(A,F11.7)") '     Visc CFL-based dt: ', minval(dtDiff_g(:))*Ma
    !     write(*,"(A,*(F11.7))") '     Conv CFL:          ', (cflConv_g(igrid), igrid = 1,ngrid)
    !     write(*,"(A,*(F11.7))") '     Visc CFL:          ', (cflDiff_g(igrid), igrid = 1,ngrid)
    !     write(*,"(A,*(F11.7))") '     Conv CFL-based dt: ', (dtConv_g(igrid)*Ma,  igrid = 1,ngrid)
    !     write(*,"(A,*(F11.7))") '     Visc CFL-based dt  ', (dtDiff_g(igrid)*Ma,  igrid = 1,ngrid)
    !
    !     write(logFile,"(A,F11.7)") '     Actual dt:         ', dt*Ma
    !     write(logFile,"(A,F11.7)") '     Next dt:           ', next_dt*Ma
    !     write(logFile,"(A,F11.7)") '     Conv CFL-based dt: ', minval(dtConv_g(:))*Ma
    !     write(logFile,"(A,F11.7)") '     Visc CFL-based dt: ', minval(dtDiff_g(:))*Ma
    ! endif

    ! Update timestep
    ! previous_dt = dt
    dt = next_dt

    ! deallocate(cflMax, cflMax_g)

    call MPI_BARRIER(MPI_COMM_WORLD, ierr)

end subroutine eval_timestep

subroutine look4output(next_dt)
!     ! This routine checks if there is any output to be printed out, so the
    ! timestep must be re-evaluated. In order to avoid a huge timestep variation,
    ! we look if the output will be written after a given number of steps ('nfuture').
    ! If so, the diference between the actual time and the output time is divided
    ! by 'nfuture' to get the frozen dt. We must guarantee that it occurs only
    ! once, otherwise dt would always be reducing and never reach the output time.
    ! A similar analysis is performed for the total simulation time. That is,
    ! we must avoid the program to run beyond the simulation time to print a
    ! "last output".
    use control_mod
    use refsandpar_mod
    use mpicomms_mod
    use mpidefs_mod
    implicit none

    real, intent(inout) :: next_dt
    integer, parameter :: nfuture = 3 ! Number of dt used to check if there exist outputs ahead
    real :: dtOut, dtEnd, dtOut2D

    reduce_dt = .false.
    dtOut = nfuture*next_dt
    dtOut2D = nfuture*next_dt
    dtEnd = nfuture*next_dt

    if (time+dtOut .ge. lastOutTime+fresultOut) then
         dtOut = (lastOutTime+fresultOut-time)/dble(nfuture)
         reduce_dt = .true.
    endif

    if (pz > 1) then
        if (time+dtOut2D .ge. lastOutTime2D+fresult2DOut) then
            dtOut2D = (lastOutTime2D+fresult2DOut-time)/dble(nfuture)
            reduce_dt = .true.
        endif
    end if

    if (time+dtEnd.gt.sim_time) then
        dtEnd = (sim_time-time)/dble(nfuture)
        reduce_dt = .true.
    endif

    if (reduce_dt.eqv..false.) count_step = 0
    if (reduce_dt.eqv..true.)  count_step = count_step + 1

    if (count_step == 1) reduced_dt = minval( (/ dtOut, dtOut2D, dtEnd /) )

    ! We can identify if there is a second output close to the first one, from
    ! the fact that 'count_step' will be greated than 'nfuture', bcos 'reduce_dt'
    ! will still be True.
    ! If it happens, we need to re-evaluate the next timestep again...
    if (count_step > nfuture) then
        ! We are considering nfuture next_dt's. Now, we need to take into
        ! consideration how far is this second output.
        ! If it is close (smaller or equal to next_dt), then its fine. But if
        ! it is bewond that, take the half of this value.
        reduced_dt = minval( (/ lastOutTime+fresultOut-time, &
                                sim_time-time /) )
        if (reduced_dt.gt.next_dt) then
            reduced_dt = 0.5*reduced_dt
            count_step = nfuture - 1 ! to avoid keeping reducing time
        endif
    endif

    ! Finally, this will be the next timestep
    if (reduce_dt.eqv..true.) next_dt = reduced_dt

    ! OBSERVATION:
    ! The output depends on the value of the tolerance defined inside the subroutine "simulate".
    ! Sometimes the time exceeds the output time by a given small value (numerical error) and the
    ! "last???Time" is not updated. As a consequence, the "next_dt" is not properly evaluated and
    ! the simulation does not advance in time anymore (it "freezes" just before writing an output).
    ! TODO maybe it is interesting to look for a better solution to this problem...
    ! For now, I'm just increasing the tolerance

end subroutine look4output