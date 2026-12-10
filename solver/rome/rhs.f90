!> @file rhs.f90
!! @brief Right-hand side F(q) of the Navier-Stokes equations in contravariant form: convective, pressure, viscous and Christoffel terms, LAD and SGS coefficients.
!! @see formulation

 
!=======================================================================
!> @brief Right-hand side F(q) = -d f^j/d xi^j - Gamma terms: continuity, momentum (contravariant), energy, viscous stresses, heat flux, LAD coefficients (muArt_s, muArt_b, kArt) and SGS.
!! @see formulation, form_lad
subroutine fluxevaluate(ig, n1, n2, n3, q, qflux, musgs, ccipr, ducros, muArt_s, muArt_b, kArt,shear_sensor,delta, deltaZ, dx, &
                        g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, &
                        c111, c112, c122, c211, c212, c222, xbc, ybc, dpdx, dpdy, &
                        sgsflag, artvisflag, delta_sgs, dydx, otime, posvec)

    use mpicomms_mod
    use refsandpar_mod
    use constants_mod
    use models_mod
    implicit none

    integer                     :: ig, n1, n2, n3
    real, dimension(n1,n2,n3,5) :: q, qflux
    real, dimension(n1,n2,n3,3) :: musgs, ccipr
    real, dimension(n1,n2,n3)   :: muArt_s, muArt_b, kArt, magS, ducros, shear_sensor, omega, omega_norm
    real, dimension(n1,n2,2,2)  :: delta
    real                        :: deltaZ
    real, dimension(n1,n2,4)    :: g11, g22, g12, g_11, g_22, g_12
    real                        :: g33, g_33
    real, dimension(n1,n2,4)    :: Jac
    real, dimension(n1,n2,4)    :: c111, c112, c122, c211, c212, c222
    integer, dimension(2)       :: xbc, ybc
    real, dimension(n2,n3,2)    :: dpdx
    real, dimension(n1,n3,2)    :: dpdy
    logical                     :: sgsflag, artvisflag
    real, dimension(n1,n2)      :: delta_sgs
    real, dimension(n1,n2,4)    :: dydx
    real                        :: otime
    real, dimension(n1,n2,n3,3) :: posvec


    real, dimension(3)          :: dx, dx4
    real, allocatable           :: tmp1(:,:,:), tmp2(:,:,:), tmp3(:,:,:), tmp4(:,:,:), tmp5(:,:,:),tmp6(:,:,:), tmpQ(:,:,:,:)
    real, allocatable           :: mustore(:,:,:), muij(:,:,:,:)

    integer                     :: i, j, k
    real, allocatable           :: p(:,:,:), T(:,:,:), rho(:,:,:), C(:,:,:), q_criterion(:,:,:), pressure(:,:,:)
    real, allocatable           :: uvw(:,:,:,:)
    real, allocatable           :: tau(:,:,:,:)
    real, allocatable           :: divergence(:,:,:)
    real, allocatable           :: uvwint(:,:,:,:)
    real, allocatable           :: Sij(:,:,:,:), Tgrad(:,:,:,:), collvels(:,:,:,:)
    real, allocatable           :: Source(:,:,:,:), dTdx(:,:,:,:)

    real                        :: Hvside, delta2(3), Hvside_qcriterion, Hvside_pressure
    real, allocatable           :: unitGradRho(:,:,:,:), unitGradT(:,:,:,:), d4fdx(:,:,:,:)

    real(kind=8), allocatable :: u1_r(:,:,:), u1_v(:,:,:), u1_w(:,:,:)
    real(kind=8), allocatable :: u2_r(:,:,:), u2_u(:,:,:), u2_w(:,:,:)
    real(kind=8), allocatable :: u3_r(:,:,:), u3_u(:,:,:), u3_v(:,:,:)

    allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), tmp3(n1,n2,n3), tmp4(n1,n2,n3))
    allocate(p(n1,n2,n3), T(n1,n2,n3), rho(n1,n2,n3), uvw(n1,n2,n3,3), pressure(n1,n2,n3), q_criterion(n1,n2,n3))
    allocate(mustore(n1,n2,n3), muij(n1,n2,n3,3))
    allocate(tau(n1,n2,n3,9), Sij(n1,n2,n3,9), divergence(n1,n2,n3), uvwint(n1,n2,n3,9))
    allocate(Source(n1,n2,n3,4))
    allocate(dTdx(n1,n2,n3,3))

    ! qflux is not reset here: component 1 is assigned, and the first update of
    ! components 2-5 below is written as zero + tmp1, the same operation as the
    ! former reset followed by qflux = qflux + tmp1 (bitwise identical,
    ! including the sign of zero), without the extra pass over qflux

    ! Find the primitive variables
    ! The variables obtained are
    !   1) p = \bar{J p}
    !   2) T = \tilde{T}
    !   3) uvw = \tilde{uvw}
    call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

    if(artvisflag) then
        ! -------------------------------------------------------------------------------------
        ! Compute the magnitude of the strain rate tensor needed for shock-capturing (LAD)

        allocate(u1_r(n1,n2,n3), u1_v(n1,n2,n3), u1_w(n1,n2,n3))
        allocate(u2_r(n1,n2,n3), u2_u(n1,n2,n3), u2_w(n1,n2,n3))
        allocate(u3_r(n1,n2,n3), u3_u(n1,n2,n3), u3_v(n1,n2,n3))

        ! Evaluate the velocity at some other nodes
        call xint(n1, n2, n3, uvw(:,:,:,1), u1_r(:,:,:), 'R', 'F', ig, MPI_X_COMM)     ! u1 at rho-node
        call yint(n1, n2, n3, uvw(:,:,:,2), u2_r(:,:,:), 'R', 'F', ig)                 ! u2 at rho-node

        call xint(n1, n2, n3, u2_r(:,:,:), u2_u(:,:,:), 'L', 'F', ig, MPI_X_COMM)      ! u2 at u-node

        call yint(n1, n2, n3, u1_r(:,:,:), u1_v(:,:,:), 'L', 'F', ig)                  ! u1 at v-node

        if (n3 > 1) then

            call zint(n1, n2, n3, uvw(:,:,:,3), u3_r(:,:,:), 'R', ig, MPI_Z_COMM) ! u3 at rho-node
            call xint(n1, n2, n3, u3_r(:,:,:), u3_u(:,:,:), 'L', 'F', ig, MPI_X_COMM)  ! u3 at u-node
            call yint(n1, n2, n3, u3_r(:,:,:), u3_v(:,:,:), 'L', 'F', ig)              ! u3 at v-node

            call zint(n1, n2, n3, u1_r(:,:,:), u1_w(:,:,:), 'L', ig, MPI_Z_COMM)  ! u1 at w-node
            call zint(n1, n2, n3, u2_r(:,:,:), u2_w(:,:,:), 'L', ig, MPI_Z_COMM)  ! u2 at w-node
        endif

        ! Compute the strain rate tensor

        call xder(n1, n2, n3, uvw(:,:,:,1),  tau(:,:,:,1), 'R', 'F', ig, dx(1), MPI_X_COMM) ! du1/dx1 at rho-node
        call yder(n1, n2, n3, u1_v(:,:,:),  tau(:,:,:,2), 'R', 'F', ig, dx(2))             ! du1/dx2 at rho-node
        call xder(n1, n2, n3, u2_u(:,:,:),   tau(:,:,:,3), 'R', 'F', ig, dx(1), MPI_X_COMM) ! du2/dx1 at rho-node
        call yder(n1, n2, n3, uvw(:,:,:,2), tau(:,:,:,4), 'R', 'F', ig, dx(2))             ! du2/dx2 at rho-node

        ! Add Christoffel symbols to get the covariant derivative and multiply by the contravariant
        ! metric tensor to obtain the strain rate tensor Sij
        do k = 1,n3
            tau(:,:,k,1) = tau(:,:,k,1)            + &  ! u^1_{ |1} at rho-node
                           c111(:,:,1)*u1_r(:,:,k) + &
                           c112(:,:,1)*u2_r(:,:,k)

            tau(:,:,k,2) = tau(:,:,k,2)            + &  ! u^1_{ |2} at rho-node
                           c112(:,:,1)*u1_r(:,:,k) + &
                           c122(:,:,1)*u2_r(:,:,k)

            Sij(:,:,k,1) = g11(:,:,1)*tau(:,:,k,1) + g12(:,:,1)*tau(:,:,k,2)  ! S11 at rho-node


            tau(:,:,k,3) = tau(:,:,k,3)            + &  ! u^2_{ |1} at rho-node
                           c211(:,:,1)*u1_r(:,:,k) + &
                           c212(:,:,1)*u2_r(:,:,k)

            tau(:,:,k,4) = tau(:,:,k,4)            + &  ! u^2_{ |2} at rho-node
                           c212(:,:,1)*u1_r(:,:,k) + &
                           c222(:,:,1)*u2_r(:,:,k)

            Sij(:,:,k,2) = g12(:,:,1)*tau(:,:,k,1) + g22(:,:,1)*tau(:,:,k,2) + & ! this is twice S21
                           g11(:,:,1)*tau(:,:,k,3) + g12(:,:,1)*tau(:,:,k,4)

            Sij(:,:,k,4) = g12(:,:,1)*tau(:,:,k,3) + g22(:,:,1)*tau(:,:,k,4) ! S22

        enddo

        Sij(:,:,:,2) = 0.5d0*Sij(:,:,:,2)  ! S21 at rho-node

        if (n3 > 1) then

            ! Compute S31 at rho-node

            call zder(n1, n2, n3,  u1_w(:,:,:), tau(:,:,:,5), 'R', ig, dx(3), MPI_Z_COMM) ! du1/dx3 at rho-node
            call xder(n1, n2, n3,  u3_u(:,:,:), tau(:,:,:,6), 'R', 'F', ig, dx(1), MPI_X_COMM) ! du3/dx1 at rho-node
            call yder(n1, n2, n3,  u3_v(:,:,:), tau(:,:,:,7), 'R', 'F', ig, dx(2))             ! du3/dx2 at rho-node

            ! Add Christoffel symbols to get the covariant derivative and multiply by the contravariant
            ! metric tensor to obtain the strain rate tensor Sij
            do k = 1,n3
                Sij(:,:,k,5) = g11(:,:,1)*tau(:,:,k,6) + g12(:,:,1)*tau(:,:,k,7)
            enddo
            Sij(:,:,:,5) = Sij(:,:,:,5) + g33*tau(:,:,:,5)
            Sij(:,:,:,5) = 0.5d0*Sij(:,:,:,5)   ! S31 at rho-node


            ! Compute S32 at rho-node

            call zder(n1, n2, n3,  u2_w(:,:,:), tau(:,:,:,1), 'R', ig, dx(3), MPI_Z_COMM) ! du2/dx3 at rho-node
            call xder(n1, n2, n3,  u3_u(:,:,:), tau(:,:,:,2), 'R', 'F', ig, dx(1), MPI_X_COMM) ! du3/dx1 at rho-node
            call yder(n1, n2, n3,  u3_v(:,:,:), tau(:,:,:,3), 'R', 'F', ig, dx(2))             ! du3/dx2 at rho-node

            ! Add Christoffel symbols to get the covariant derivative and multiply by the contravariant
            ! metric tensor to obtain the strain rate tensor Sij
            do k=1,n3
                Sij(:,:,k,6) = g12(:,:,1)*tau(:,:,k,2) + g22(:,:,1)*tau(:,:,k,3)
            enddo
            Sij(:,:,:,6) = Sij(:,:,:,6) + g33*tau(:,:,:,1)
            Sij(:,:,:,6) = 0.5d0*Sij(:,:,:,6)   ! S32 at rho-node


            ! Compute S33 at rho-node

            call zder(n1, n2, n3, uvw(:,:,:,3), tau(:,:,:,1), 'R', ig, dx(3), MPI_Z_COMM)  ! du3/dx3 at rho-node

            ! Add Christoffel symbols to get the covariant derivative and multiply by the contravariant
            ! metric tensor to obtain the strain rate tensor Sij
            Sij(:,:,:,9) = g33*tau(:,:,:,1)   ! S33 at rho-node

        endif

        ! The strain rate tensor was evaluated at the rho-node!!!
        ! Now, get its magnitude
        call tensor_magnitude(n1, n2, n3, Sij, magS, g_11(:,:,1), g_12(:,:,1), g_22(:,:,1), g_33)

        ! Magnitude of the strain rate tensor computed!
        ! --------------------------------------------------------------------------------------------

    endif

    Sij = 0.0d0
    tau = 0.0d0

    ! Interoplate velocity field in the three directions
    call velint(n1, n2, n3, uvw, uvwint, ig)

    ! Evaluate the derivatives of the velocity field
    call velders(n1, n2, n3, uvw, tau, divergence, dx, ig)

    ! Add terms with Christoffel symbols to get the covariant derivative
    do k=1,n3
        tau(:,:,k,1) = tau(:,:,k,1)                + &  ! u^1_{ |1} at rho-node
                       c111(:,:,1)*uvwint(:,:,k,1) + &
                       c112(:,:,1)*uvwint(:,:,k,5)

        tau(:,:,k,2) = tau(:,:,k,2)                + &  ! u^1_{ |2} at tau-node
                       c112(:,:,4)*uvwint(:,:,k,2) + &
                       c122(:,:,4)*uvwint(:,:,k,4)

        tau(:,:,k,4) = tau(:,:,k,4)                + &  ! u^2_{ |1} at tau-node
                       c211(:,:,4)*uvwint(:,:,k,2) + &
                       c212(:,:,4)*uvwint(:,:,k,4)

        tau(:,:,k,5) = tau(:,:,k,5)                + &  ! u^2_{ |2} at rho-node
                       c212(:,:,1)*uvwint(:,:,k,1) + &
                       c222(:,:,1)*uvwint(:,:,k,5)
    enddo

    ! Divergence of velocity
    divergence = tau(:,:,:,1) + tau(:,:,:,5) + tau(:,:,:,9) ! u^k_{ |k}  at rho-node

    ! Compute the vorticity magnitude !
    if(artvisflag) then

        allocate(tmpQ(n1,n2,n3,3), tmp5(n1,n2,n3), tmp6(n1,n2,n3))

        ! Check if this is a 2D case - then only the z-component of vorticity will be non-zero
        if(n3==1) then
            tmpQ(:,:,:,1) = 0.d0
            tmpQ(:,:,:,2) = 0.d0
        else

        ! omega_x !
        ! u3,2 contribution -- shift tau to rho node first
        call yint(n1, n2, n3, tau(:,:,:,8), tmp1, 'R', 'F', ig)
        call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)

        ! u1,3 contribution -- shift tau to rho node first
        call xint(n1, n2, n3, tau(:,:,:,7), tmp3, 'R', 'F', ig, MPI_X_COMM)
        call zint(n1, n2, n3, tmp3, tmp4, 'R', ig, MPI_Z_COMM)

        ! u2,3 contribution -- shift tau to rho node first
        call zint(n1, n2, n3, tau(:,:,:,6), tmp5, 'R', ig, MPI_Z_COMM)
        call yint(n1, n2, n3, tmp5, tmp6, 'R', 'F', ig)

        do k = 1, n3

            ! u3,2 contribution
            tmpQ(:,:,k,1) = g_33*tmp2(:,:,k)

            ! u1,3 contribution   
            tmpQ(:,:,k,1) = tmpQ(:,:,k,1) - g_12(:,:,1)*tmp4(:,:,k)

            ! u2,3 contribution
            tmpQ(:,:,k,1) = tmpQ(:,:,k,1) - g_22(:,:,1)*tmp6(:,:,k)

        end do

        ! omega_y !
        ! u1,3 contribution 
        call xint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', 'F', ig, MPI_X_COMM)
        call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)

        ! u2,3 contribution -- shift tau to rho node first
        call zint(n1, n2, n3, tau(:,:,:,6), tmp3, 'R', ig, MPI_Z_COMM)
        call yint(n1, n2, n3, tmp3, tmp4, 'R', 'F', ig)

        ! u3,1 contribution -- shift tau to rho node first
        call xint(n1, n2, n3, tau(:,:,:,7), tmp5, 'R', 'F', ig, MPI_X_COMM)
        call zint(n1, n2, n3, tmp5, tmp6, 'R', ig, MPI_Z_COMM)

        do k = 1, n3

            ! u1,3 contribution
            tmpQ(:,:,k,2) = g_11(:,:,1)*tmp2(:,:,k)

            ! u2,3 contribution 
            tmpQ(:,:,k,2) = tmpQ(:,:,k,2) + g_12(:,:,1)*tmp4(:,:,k)

            ! u3,1 contribution 
            tmpQ(:,:,k,2) = tmpQ(:,:,k,2) - g_33*tmp6(:,:,k) 

        end do

        end if   ! n3 == 1: 2-D, only omega_z is non-zero (omega_z was skipped for n3 == 1)

        ! omega_z !
        ! u2,1 contribution -- shift tau to rho node first
        call xint(n1, n2, n3, tau(:,:,:,4), tmp1, 'R', 'F', ig, MPI_X_COMM)
        call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)

        ! u1,2 contribution -- shift tau to rho node first
        call xint(n1, n2, n3, tau(:,:,:,2), tmp3, 'R', 'F', ig, MPI_X_COMM)
        call yint(n1, n2, n3, tmp3, tmp4, 'R', 'F', ig)


        do k = 1, n3
            ! u1,1 contribution
            tmpQ(:,:,k,3) = g_12(:,:,1)*tau(:,:,k,1)

            ! u2,1 contribution -- shift tau to rho node first
            tmpQ(:,:,k,3) = tmpQ(:,:,k,3) + g_22(:,:,1)*tmp2(:,:,k)

            ! u1,2 contribution -- shift tau to rho node first
            tmpQ(:,:,k,3) = tmpQ(:,:,k,3) - g_11(:,:,1)*tmp4(:,:,k)

            ! u2,2 contribution
            tmpQ(:,:,k,3) = tmpQ(:,:,k,3) - g_12(:,:,1)*tau(:,:,k,5)
        enddo
        
        do k = 1, n3
            tmpQ(:,:,k,1) = tmpQ(:,:,k,1)/Jac(:,:,1)
            tmpQ(:,:,k,2) = tmpQ(:,:,k,2)/Jac(:,:,1)
            tmpQ(:,:,k,3) = tmpQ(:,:,k,3)/Jac(:,:,1)
        enddo 

        ! Transforms the contravariant vorticity vector to Cartesian coordinates
        call vec_cont_to_cart(n1, n2, n3, tmpQ , dydx, g_33)

        ! Vorticity magnitude
        omega = sqrt( tmpQ(:,:,:,1)**2 + tmpQ(:,:,:,2)**2 + tmpQ(:,:,:,3)**2 )

        deallocate(tmpQ, tmp5, tmp6)
    endif

    ! Evaluate artificial viscosity/diffusivity for shock capturing
     if(useArtVis_mu) then

       if(artvisflag) then

          allocate(d4fdx(n1,n2,n3,3))

          muArt_s = 0.d0
          shear_sensor = 0.0d0

          !!! Compute the vorticity magnitude !!!
          !call evalFlowQuantity(ig, n1, n2, n3, 1, q, omega, 'vorticityMagnitude', dx, &
          !                      g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
          !                      c111, c112, c122, c211, c212, c222)
            
          ! Euclidean norm of the vorticity tensor !
          omega_norm = 0.5d0*omega

          ! Compute Q-criterion ! 
          !q_criterion = 0.5d0*(omega_norm**2 - magS**2)
          q_criterion = - tau(:,:,:,4)*tau(:,:,:,2)  - tau(:,:,:,7)*tau(:,:,:,3)  &
                             - tau(:,:,:,8)*tau(:,:,:,6) - 0.5 * (tau(:,:,:,1)*tau(:,:,:,1)  &
                             + tau(:,:,:,5)*tau(:,:,:,5) + tau(:,:,:,9)*tau(:,:,:,9) )

          do k=1,n3
             rho(:,:,k) = q(:,:,k,1)/Jac(:,:,1)
             pressure(:,:,k) = p(:,:,k)/Jac(:,:,1)
          enddo

          ! Evalaute colocated fourth derivative of the strain tensor magnitude
          call xder4coll(n1, n2, n3, magS, d4fdx(:,:,:,1), ig, dx(1), MPI_X_COMM)
          call yder4coll(n1, n2, n3, magS, d4fdx(:,:,:,2), ig, dx(2))
          call zder4coll(n1, n2, n3, magS, d4fdx(:,:,:,3), ig, dx(3), MPI_Z_COMM)

          ! Evalaute colocated fourth derivative of the Euclidean norm of the vorticity tensor
          !call xder4coll(n1, n2, n3, omega_norm, d4fdx(:,:,:,1), ig, dx(1), MPI_X_COMM)
          !call yder4coll(n1, n2, n3, omega_norm, d4fdx(:,:,:,2), ig, dx(2))
          !call zder4coll(n1, n2, n3, omega_norm, d4fdx(:,:,:,3), ig, dx(3), MPI_Z_COMM)

          dx4 = dx**4

          do k = 1, n3
          do j = 1, n2
          do i = 1, n1

            delta2(1) = delta(i,j,1,1)**2 + delta(i,j,2,1)**2
            delta2(2) = delta(i,j,1,2)**2 + delta(i,j,2,2)**2
            delta2(3) = deltaZ**2

            !  delta2(1) = (delta(i,j,1,1) + delta(i,j,2,1))**2
            !  delta2(2) = (delta(i,j,1,2) + delta(i,j,2,2))**2
            !  delta2(3) = (deltaZ)**2

            ! Artificial shear sensor !
            Hvside_qcriterion = 0.0d0
            if(q_criterion(i,j,k) > 10000.0d0) Hvside_qcriterion = 1.d0
                
            Hvside_pressure = 0.d0
            if(pressure(i,j,k) < (1.0d0/gamma)/4.0d0) Hvside_pressure = 1.d0
            !Hvside_pressure = 0.5d0 - 0.5d0*dtanh((pressure(i,j,k) - ((1.0d0/gamma)/4.0d0) ) / 0.05d0)

            !shear_sensor(i,j,k) = Hvside_qcriterion*Hvside_pressure*(omega_norm(i,j,k)**2 / ( omega_norm(i,j,k)**2 + magS(i,j,k)**2 + tol))
            shear_sensor(i,j,k) = Hvside_qcriterion*Hvside_pressure*(omega(i,j,k)**2 / ( omega(i,j,k)**2 + divergence(i,j,k)**2 + tol))
            !shear_sensor(i,j,k) = 1.0d0

            !muArt_s(i,j,k) = abs(Cmu_art*rho(i,j,k)*(d4fdx(i,j,k,1)*delta2(1)*dx4(1) + d4fdx(i,j,k,2)*delta2(2)*dx4(2) + &
            !                                        d4fdx(i,j,k,3)*delta2(3)*dx4(3)))
            muArt_s(i,j,k) = abs( shear_sensor(i,j,k)*Cmu_art*rho(i,j,k)*(d4fdx(i,j,k,1)*delta2(1)*dx4(1) + d4fdx(i,j,k,2)*delta2(2)*dx4(2) + &
                                                    d4fdx(i,j,k,3)*delta2(3)*dx4(3)))
          enddo
          enddo
          enddo

          call xgaussfilt(n1, n2, n3, muArt_s, ig, MPI_X_COMM)
          call ygaussfilt(n1, n2, n3, muArt_s, ig)
          call zgaussfilt(n1, n2, n3, muArt_s, ig, MPI_Z_COMM)

          deallocate(d4fdx)

       endif

    else
       muArt_s = 0.d0
       !print*, 'Artificial viscosity is off.'
    endif


    if(useArtVis_b) then
    
       if(artvisflag) then

          allocate(unitGradRho(n1,n2,n3,3), d4fdx(n1,n2,n3,3))

          muArt_b = 0.d0
          Ducros = 0.0d0

          do k=1,n3
             rho(:,:,k) = q(:,:,k,1)/Jac(:,:,1)
          enddo

          ! Evalaute colocated fourth derivative of dilatation
          call xder4coll(n1, n2, n3, divergence, d4fdx(:,:,:,1), ig, dx(1), MPI_X_COMM)
          call yder4coll(n1, n2, n3, divergence, d4fdx(:,:,:,2), ig, dx(2))
          call zder4coll(n1, n2, n3, divergence, d4fdx(:,:,:,3), ig, dx(3), MPI_Z_COMM)


          ! Evaluate cartesian components of unit vector along density gradient
          call evalFlowQuantity(ig, n1, n2, n3, 3, q, unitGradRho, 'unitVectorAlongDensityGradient', dx, &
                                g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
                                c111, c112, c122, c211, c212, c222)

          !call evalFlowQuantity(ig, n1, n2, n3, 1, q, tmp1, 'vorticityMagnitude', dx, &
          !                      g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
          !                      c111, c112, c122, c211, c212, c222)

          dx4 = dx**4

          do k = 1, n3
          do j = 1, n2
          do i = 1, n1
             
             ! Use a Heaviside function to turn off artificial viscosity in expansion regions
             Hvside = 0.d0
             if(divergence(i,j,k) < -tol) Hvside = 1.d0
             !Hvside = 1.0d0
             !Hvside = half*(one-sign(1.0,divergence(i,j,k)))
     
   
            ! Use the function by Ducros et. al.'s (1999) to reduce artificial viscosity in weak compression regions.
            Ducros(i,j,k) = Hvside*(divergence(i,j,k)**2 / ( divergence(i,j,k)**2 + omega(i,j,k)**2 + tol)) ! Switch Ducros original
            ! Ducros(i,j,k) = Hvside*(min((4.0d0/3.0d0)*(divergence(i,j,k)**2 / ( divergence(i,j,k)**2 + tmp1(i,j,k)**2 + tol)), 1.0d0 )) ! Switch Ducros modified

            !Ducros = 1.0d0

            ! Hendrickson sensor
            ! const*(|u|/min(l_c)) 
            !tmp2(i,j,k) = 0.1d0*((sqrt((uvwint(i,j,k,1)*sqrt(g_11(i,j,1)))**2 + (uvwint(i,j,k,5)*sqrt(g_22(i,j,1)))**2 + (uvwint(i,j,k,9)*sqrt(g_33))**2)) / &
             !min(sqrt(g_11(i,j,1)), sqrt(g_22(i,j,1))))
            !min(sqrt(delta(i,j,1,1)**2 + delta(i,j,2,1)**2), sqrt(delta(i,j,1,2)**2 + delta(i,j,2,2)**2))) 
 
            !Ducros(i,j,k) = Hvside*(divergence(i,j,k)**2 / ( divergence(i,j,k)**2 + tmp2(i,j,k)**2 + tol))
            !tmp3(i,j,k) = (divergence(i,j,k)**2 / ( divergence(i,j,k)**2 + tmp2(i,j,k)**2 + tol))
            !tmp4(i,j,k) = min(((4.0d0/3.0d0)*(divergence(i,j,k)**2 / ( divergence(i,j,k)**2 + tmp1(i,j,k)**2 + tol))),1.0d0)
            !Ducros(i,j,k) = max(tmp4(i,j,k), 0.0d0)*tmp3(i,j,k) + 0.0d0

             delta2(1) = (delta(i,j,1,1)*unitGradRho(i,j,k,1) + delta(i,j,2,1)*unitGradRho(i,j,k,2))**2
             delta2(2) = (delta(i,j,1,2)*unitGradRho(i,j,k,1) + delta(i,j,2,2)*unitGradRho(i,j,k,2))**2
             delta2(3) = (deltaZ*unitGradRho(i,j,k,3))**2

             ! D0 formulation
             !muArt_b(i,j,k) = abs( 3.5d0*rho(i,j,k)*(delta2(1)+delta2(2)+delta2(3))*divergence(i,j,k)*Hvside*Ducros )

             ! D4 formulation
             muArt_b(i,j,k) = abs( Cb_art*rho(i,j,k)*(d4fdx(i,j,k,1)*delta2(1)*dx4(1) + d4fdx(i,j,k,2)*delta2(2)*dx4(2) + &
                                                    d4fdx(i,j,k,3)*delta2(3)*dx4(3))*Ducros(i,j,k) )

          enddo
          enddo
          enddo

          call xgaussfilt(n1, n2, n3, muArt_b, ig, MPI_X_COMM)
          call ygaussfilt(n1, n2, n3, muArt_b, ig)
          call zgaussfilt(n1, n2, n3, muArt_b, ig, MPI_Z_COMM)


          !call evalFlowQuantity(ig, n1, n2, n3, 1, q, tmp1, 'acousticCFL', dx, &
          !                      g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
          !                      c111, c112, c122, c211, c212, c222)

          !muArt_s = tmp1

          deallocate(unitGradRho, d4fdx)

       endif

    else
       muArt_b = 0.d0
       !print*, 'Artificial viscosity is off.'
    endif

    if(useArtCond) then

       if(artvisflag) then

          allocate(C(n1,n2,n3), unitGradT(n1,n2,n3,3), d4fdx(n1,n2,n3,3))

          kArt = 0.d0

          do k=1,n3
             rho(:,:,k) = q(:,:,k,1)/Jac(:,:,1)
          enddo
          C = sqrt(gamma*P(:,:,:)/q(:,:,:,1))

          ! Evalaute colocated fourth derivative of Temperature
          call xder4coll(n1, n2, n3, T, d4fdx(:,:,:,1), ig, dx(1), MPI_X_COMM)
          call yder4coll(n1, n2, n3, T, d4fdx(:,:,:,2), ig, dx(2))
          call zder4coll(n1, n2, n3, T, d4fdx(:,:,:,3), ig, dx(3), MPI_Z_COMM)

          ! Evaluate cartesian components of unit vector along density gradient
          call evalFlowQuantity(ig, n1, n2, n3, 3, q, unitGradT, 'unitVectorAlongTemperatureGradient', dx, &
                                g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
                                c111, c112, c122, c211, c212, c222)

          dx4 = dx**4

          do k = 1, n3
          do j = 1, n2
          do i = 1, n1
             
             delta2(1) = abs(delta(i,j,1,1)*unitGradT(i,j,k,1) + delta(i,j,2,1)*unitGradT(i,j,k,2))
             delta2(2) = abs(delta(i,j,1,2)*unitGradT(i,j,k,1) + delta(i,j,2,2)*unitGradT(i,j,k,2))
             delta2(3) = abs(deltaZ*unitGradT(i,j,k,3))

             kArt(i,j,k) = abs( rho(i,j,k)*C(i,j,k)/T(i,j,k)*(d4fdx(i,j,k,1)*delta2(1)*dx4(1) + d4fdx(i,j,k,2)*delta2(2)*dx4(2) + &
                                                              d4fdx(i,j,k,3)*delta2(3)*dx4(3)) )
          enddo
          enddo
          enddo

          kArt = Ck_art*kArt/gamma

          call xgaussfilt(n1, n2, n3, kArt, ig, MPI_X_COMM)
          call ygaussfilt(n1, n2, n3, kArt, ig)
          call zgaussfilt(n1, n2, n3, kArt, ig, MPI_Z_COMM)


          deallocate(C, unitGradT, d4fdx)

       endif

    else
       kArt = 0.d0
       !print*, 'Artificial diffusivity is off.'
    endif



    ! Set up and call the sub-grid model term.
    if(useSGSModel) then
       if (n3 == 1) then
          ! If this is a 2D problem, set model off.
          musgs = 0.d0
       else
          if (sgsflag) then
   
            musgs = 0.d0
            allocate(Tgrad(n1,n2,n3,3), collvels(n1,n2,n3,3))
   
            !!!! Note by Bhaskaran: Nag has ignored cross metric term g12 in the evaluation of S^ij !!!!
            do k=1,n3
                Sij(:,:,k,1) = g11(:,:,1)*tau(:,:,k,1)
                Sij(:,:,k,2) = g22(:,:,1)*tau(:,:,k,5)
                Sij(:,:,k,3) = g33*tau(:,:,k,9)
            enddo
   
            call xint(n1, n2, n3, tau(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
            call yint(n1, n2, n3, tmp1, tmp3, 'R', 'F', ig)
            call yint(n1, n2, n3, tau(:,:,:,4), tmp1, 'R', 'F', ig)
            call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
            do k=1,n3
                Sij(:,:,k,4) = 0.5*(g22(:,:,1)*tmp3(:,:,k) + g11(:,:,1)*tmp2(:,:,k))
            enddo
   
            call xint(n1, n2, n3, tau(:,:,:,3), tmp1, 'R', 'F', ig, MPI_X_COMM)
            call zint(n1, n2, n3, tmp1, tmp3, 'R', ig, MPI_Z_COMM)
            call zint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', ig, MPI_Z_COMM)
            call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
            Sij(:,:,:,5)=0.5d0*(tmp2 + tmp3)
            do k=1,n3
                Sij(:,:,k,5) = 0.5*(g33*tmp3(:,:,k) + g11(:,:,1)*tmp2(:,:,k))
            enddo
   
            call yint(n1, n2, n3, tau(:,:,:,6), tmp1, 'R', 'F', ig)
            call zint(n1, n2, n3, tmp1, tmp3, 'R', ig, MPI_Z_COMM)
            call zint(n1, n2, n3, tau(:,:,:,8), tmp1, 'R', ig, MPI_Z_COMM)
            call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
            Sij(:,:,:,6)=0.5d0*(tmp2 + tmp3)
            do k=1,n3
                Sij(:,:,k,6) = 0.5*(g33*tmp3(:,:,k) + g22(:,:,1)*tmp2(:,:,k))
            enddo
   
            ! Evaluate the filtered temperature field
            call test_filter(n1, n2, n3, T(:,1:n2,:), tmp4, MPI_X_COMM, MPI_Z_COMM, 1)
   
            call xint(n1, n2, n3, T, tmp1, 'L', 'F', ig, MPI_X_COMM)
            call xder(n1, n2, n3, tmp1, Tgrad(:,:,:,1), 'R', 'F', ig, dx(1), MPI_X_COMM)
            call xint(n1, n2, n3, tmp4, tmp1, 'L', 'F', ig, MPI_X_COMM)
            call xder(n1, n2, n3, tmp1, musgs(:,:,:,1), 'R', 'F', ig, dx(1), MPI_X_COMM)
   
            call yint(n1, n2, n3, T, tmp1, 'L', 'F', ig)
            call yder(n1, n2, n3, tmp1, Tgrad(:,:,:,2), 'R', 'F', ig, dx(2))
            call yint(n1, n2, n3, tmp4, tmp1, 'L', 'F', ig)
            call yder(n1, n2, n3, tmp1, musgs(:,:,:,2), 'R', 'F', ig, dx(2))
   
            call zint(n1, n2, n3, T, tmp1, 'L', ig, MPI_Z_COMM)
            call zder(n1, n2, n3, tmp1, Tgrad(:,:,:,3), 'R', ig, dx(3), MPI_Z_COMM)
            call zint(n1, n2, n3, tmp4, tmp1, 'L', ig, MPI_Z_COMM)
            call zder(n1, n2, n3, tmp1, musgs(:,:,:,3), 'R', ig, dx(3), MPI_Z_COMM)
   
            collvels(:,:,:,1) = uvwint(:,:,:,1)
            collvels(:,:,:,2) = uvwint(:,:,:,5)
            collvels(:,:,:,3) = uvwint(:,:,:,9)
   
            ! Variables for sgs evaluation are available in contravariant form
            ! Tranform them into physical variables
            call vec_cont_to_cart(n1, n2, n3,  collvels, dydx, g_33)
            call tens_cont_to_cart(n1, n2, n3, sij(:,:,:,1:6), dydx, g_33)
            call vec_cov_to_cart(n1, n2, n3, Tgrad, g11(:,:,1), g22(:,:,1), g12(:,:,1), g33, dydx, g_33)
            call vec_cov_to_cart(n1, n2, n3, musgs, g11(:,:,1), g22(:,:,1), g12(:,:,1), g33, dydx, g_33)
            do k=1,n3
                rho(:,:,k) = q(:,:,k,1)/Jac(:,:,1)
            enddo
   
            ! All variables required for evaluating the SGS coefficients
            ! are now available
            call sgs_coeffs(ig, n1, n2, n3, rho, collvels, Sij, T, Tgrad, musgs, ccipr, &
                            MPI_X_COMM, MPI_Z_COMM, myrank, delta_sgs)
   
   
            deallocate(Tgrad, collvels)
   
            !mustore = Reinv*((gamma-1.d0)*T)**mu_const ! Power law
            mustore = Reinv*((((gamma - 1.0d0)*T)**(3.0d0/2.0d0))*((1.0d0 + mu_const)/((gamma - 1.0d0)*T + mu_const)))  ! Sutherland's Law
            ccipr(:,:,:,2) = ccipr(:,:,:,2)/mustore
   
          endif
       endif
    else
       musgs = 0.d0
       !  if (myrank==0) write(*,*) 'Subgrid model is off'
    endif

    ! Evaluate 2 x S^ij  (the trace free part)
    do k=1,n3
        Sij(:,:,k,1) = 2.0d0*g11(:,:,1)*tau(:,:,k,1) !!$- (2.0d0/3.0d0)*divergence(:,:,k)*g11(:,:,1)    ! S^11
        Sij(:,:,k,2) = g22(:,:,4)*tau(:,:,k,2) + g11(:,:,4)*tau(:,:,k,4)                                ! S^12
        Sij(:,:,k,3) = g33*tau(:,:,k,3) + g11(:,:,2)*tau(:,:,k,7)                                       ! S^13

        !Sij(:,:,k,4) = Sij(:,:,k,2)                                                                     ! S^21
        Sij(:,:,k,5) = 2.0d0*g22(:,:,1)*tau(:,:,k,5) !!$- (2.0d0/3.0d0)*divergence(:,:,k)*g22(:,:,1)    ! S^22
        Sij(:,:,k,6) = g33*tau(:,:,k,6) + g22(:,:,3)*tau(:,:,k,8)                                       ! S^23

        !Sij(:,:,k,7) = Sij(:,:,k,3)                                                                     ! S^31
        !Sij(:,:,k,8) = Sij(:,:,k,6)                                                                     ! S^32
        Sij(:,:,k,9) = 2.0d0*g33*tau(:,:,k,9) !!$- (2.0d0/3.0d0)*divergence(:,:,k)*g33                  ! S^33
    enddo

    ! Add the cross-terms to 2 x S^ij.  This portion may be commented out if the
    ! grid is strictly orthogonal

    call yint(n1, n2, n3, tau(:,:,:,2), tmp1, 'R', 'F', ig)
    call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
    do k=1,n3
        Sij(:,:,k,1) = Sij(:,:,k,1) + 2.0d0*g12(:,:,1)*tmp2(:,:,k)
    enddo

    call xint(n1, n2, n3, tau(:,:,:,4), tmp1, 'R', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
    do k=1,n3
        Sij(:,:,k,5) = Sij(:,:,k,5) + 2.0d0*g12(:,:,1)*tmp2(:,:,k)
    enddo

    tmp1 = tau(:,:,:,1) + tau(:,:,:,5) ! Theoretically, this is the correct  version
    ! tmp1 = tau(:,:,:,1) + tau(:,:,:,5) - (2.0d0/3.0d0)*divergence ! Nag version
    call xint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp2, tmp1, 'L', 'F', ig)
    do k=1,n3
        Sij(:,:,k,2) = Sij(:,:,k,2) + g12(:,:,4)*tmp1(:,:,k)
        Sij(:,:,k,4) = Sij(:,:,k,2)
    enddo

    ! Nag version disconsidered this term
    call xint(n1, n2, n3, tau(:,:,:,8), tmp1, 'L', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
    do k=1,n3
        Sij(:,:,k,3) = Sij(:,:,k,3) + g12(:,:,2)*tmp2(:,:,k) ! S13 (times 2)
        Sij(:,:,k,7) = Sij(:,:,k,3) ! S31  (times 2)
    enddo

    ! Nag version disconsidered this term
    call xint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)
    do k=1,n3
        Sij(:,:,k,6) = Sij(:,:,k,6) + g12(:,:,3)*tmp2(:,:,k) ! S23 at node "6" (times 2)
        Sij(:,:,k,8) = Sij(:,:,k,6) ! S32 (time 2)
    enddo

    ! Find the coefficient of viscosity at various nodes
    !mustore = Reinv*((gamma-1.d0)*T)**mu_constr ! Power law
    mustore = Reinv*((((gamma - 1.0d0)*T)**(3.0d0/2.0d0))*((1.0d0 + mu_const)/((gamma - 1.0d0)*T + mu_const)))   ! Sutherland's Law
    tmp3 = mustore + musgs(:,:,:,1) + muArt_s(:,:,:)
    tmp4 = mustore + musgs(:,:,:,2) + muArt_s(:,:,:)
    call mubyre(n1, n2, n3, tmp3, muij, ig)

    ! Evaluate tau from S_ij and mu
    ! WARNING --- WARNING --- WARNING --- WARNING --- WARNING --- WARNING --- WARNING 
    !  If CI is non-zero, this evaluation of tau may not be completely correct, esp.
    !  for tau_12 which includes a div.u term if g^12 is non-zero.
    ! WARNING --- WARNING --- WARNING --- WARNING --- WARNING --- WARNING --- WARNING 
   
    do k=1,n3
        tau(:,:,k,1) = tmp3(:,:,k)*Sij(:,:,k,1) - (2.0d0/3.0d0)*tmp4(:,:,k)*divergence(:,:,k)*g11(:,:,1) &
                       + muArt_b(:,:,k)*divergence(:,:,k)*g11(:,:,1) ! tau^{11}
        tau(:,:,k,2) = muij(:,:,k,1)*Sij(:,:,k,2) - (2.0d0/3.0d0)*tmp4(:,:,k)*divergence(:,:,k)*g12(:,:,1) &
                       + muArt_b(:,:,k)*divergence(:,:,k)*g12(:,:,1) ! tau^{12}
        tau(:,:,k,3) = muij(:,:,k,2)*Sij(:,:,k,3) ! tau^{13}

        tau(:,:,k,4) = muij(:,:,k,1)*Sij(:,:,k,4) - (2.0d0/3.0d0)*tmp4(:,:,k)*divergence(:,:,k)*g12(:,:,1) &
                       + muArt_b(:,:,k)*divergence(:,:,k)*g12(:,:,1)  ! tau^{21}
        tau(:,:,k,5) = tmp3(:,:,k)*Sij(:,:,k,5) - (2.0d0/3.0d0)*tmp4(:,:,k)*divergence(:,:,k)*g22(:,:,1) &
                       + muArt_b(:,:,k)*divergence(:,:,k)*g22(:,:,1) ! tau^{22}
        tau(:,:,k,6) = muij(:,:,k,3)*Sij(:,:,k,6) ! tau^{23}

        tau(:,:,k,7) = muij(:,:,k,2)*Sij(:,:,k,7) ! tau^{31}
        tau(:,:,k,8) = muij(:,:,k,3)*Sij(:,:,k,8) ! tau^{32}
        tau(:,:,k,9) = tmp3(:,:,k)*Sij(:,:,k,9) - (2.0d0/3.0d0)*tmp4(:,:,k)*divergence(:,:,k)*g33 &
                       + muArt_b(:,:,k)*divergence(:,:,k)*g33 ! tau^{33}
    enddo

    ! Multiply tau^ij by \sqrt{g}
    do k=1,n3
        tau(:,:,k,1) = Jac(:,:,1)*tau(:,:,k,1) 
        tau(:,:,k,2) = Jac(:,:,4)*tau(:,:,k,2)
        tau(:,:,k,3) = Jac(:,:,2)*tau(:,:,k,3)

        tau(:,:,k,4) = Jac(:,:,4)*tau(:,:,k,4)
        tau(:,:,k,5) = Jac(:,:,1)*tau(:,:,k,5)
        tau(:,:,k,6) = Jac(:,:,3)*tau(:,:,k,6)

        tau(:,:,k,7) = Jac(:,:,2)*tau(:,:,k,7)
        tau(:,:,k,8) = Jac(:,:,3)*tau(:,:,k,8)
        tau(:,:,k,9) = Jac(:,:,1)*tau(:,:,k,9)
    enddo

    ! Start evaluating the fluxes

    ! Continuity equation
    call xder(n1, n2, n3, q(:,:,:,2), tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! d(\rho*u^1)/d(xi^1)
    call yder(n1, n2, n3, q(:,:,:,3), tmp2, 'R', 'F', ig, dx(2)) ! d(\rho*u^2)/d(xi^2)
    call zder(n1, n2, n3, q(:,:,:,4), tmp3, 'R', ig, dx(3), MPI_Z_COMM) ! d(\rho*u^3)/d(xi^3)
    qflux(:,:,:,1)=-tmp1-tmp2-tmp3 ! -d(\rho*u^1)/d(xi^1) - d(\rho*u^2)/d(xi^2) - d(\rho*u^3)/d(xi^3)
   
    ! x-momentum equation
    call xint(n1, n2, n3, q(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
    tmp4 = -tmp1*uvwint(:,:,:,1) ! \rho * u^1 * u^1
    call xder(n1, n2, n3, tmp4, tmp1, 'L', 'F', ig, dx(1), MPI_X_COMM) ! -d(\rho * u^1 * u^1) / d(xi^1)
    qflux(:,:,:,2) = zero + tmp1   ! first update (see top)
    Source(:,:,:,1) = tmp4 ! \rho * u^1 * u^1

    call xint(n1, n2, n3, q(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
    do k=1,n3
        tmp3(:,:,k) = g11(:,:,1)*p(:,:,k) ! g^{11} * p
    enddo
    tmp4 = - tmp3 + tau(:,:,:,1) ! -g^{11} * p + tau^{11}
    call xder(n1, n2, n3, tmp4, tmp1, 'L', 'F',  ig, dx(1), MPI_X_COMM) ! d(-g^{11} * p + tau^{11}) / d(xi^1)
    
    !! Lele and Poinsot Outflow BC 
    ! Compute d(g^{11} * p) / d(xi^1) for the first ou last point in the x direction)
    if (xbc(1)==300) then
        call xder(n1, n2, n3, -tmp3, tmp2, 'L', 'F',  ig, dx(1), MPI_X_COMM)
        if (my_col==0) tmp1(1,:,:) = tmp2(1,:,:)
    endif
    if (xbc(2)==300) then
        call xder(n1, n2, n3, -tmp3, tmp2, 'L', 'F',  ig, dx(1), MPI_X_COMM)
        if (my_col==px-1) tmp1(n1,:,:) = tmp2(n1,:,:)
    endif

    !! PNS outflow BC
    !if (xbc(1)==300) then
    !    if (my_col==0) tmp1(1,:,:) = - dpdx(:,:,1)
    !endif
    !if (xbc(2)==300) then
    !    if (my_col==px-1) tmp1(n1,:,:) = - dpdx(:,:,2)
    !endif

    qflux(:,:,:,2)=qflux(:,:,:,2)+tmp1 
    Source(:,:,:,1) = Source(:,:,:,1) + tmp4 ! -\rho * u^1 * u^1 - g^{11} * p + tau^{11}

    call xint(n1, n2, n3, q(:,:,:,3), tmp1, 'L', 'F', ig, MPI_X_COMM) 
    tmp4=-tmp1*uvwint(:,:,:,2) ! \rho * u^2 * u^1
    call yder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(2)) ! -d(\rho * u^2 * u^1) / d(xi^2)
    qflux(:,:,:,2)=qflux(:,:,:,2)+tmp1
    Source(:,:,:,2) = tmp4 ! -\rho * u^2 * u^1

    call xint(n1, n2, n3, p, tmp1, 'L', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)
    do k=1,n3
        tmp3(:,:,k) = g12(:,:,4)*tmp2(:,:,k) ! g^{12} * p
    enddo
    tmp4= - tmp3 + tau(:,:,:,2) ! -g^{12} * p + tau^{12}
    call yder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(2)) ! d(-g^{12} * p + tau^{12}) / d(xi^2)
    if (ybc(1)==300) tmp1(:,1,:) = 0.d0
    if (ybc(2)==300) tmp1(:,n2-1,:) = 0.d0
    qflux(:,:,:,2)=qflux(:,:,:,2)+tmp1
    Source(:,:,:,2) = Source(:,:,:,2) + tmp4 ! -\rho * u^2 * u^1 - g^{12} * p + tau^{12}

    call xint(n1, n2, n3, q(:,:,:,4), tmp1, 'L', 'F', ig, MPI_X_COMM)
    tmp4=-tmp1*uvwint(:,:,:,3) + tau(:,:,:,3) ! \rho * u^3 * u^1 + tau^{13}
    call zder(n1, n2, n3, tmp4, tmp1, 'R', ig, dx(3), MPI_Z_COMM)  ! d(-\rho * u^3 * u^1 + tau^{13}) / d(xi^3)
    qflux(:,:,:,2)=qflux(:,:,:,2)+tmp1


    ! y-momentum equation
    call yint(n1, n2, n3, q(:,:,:,2), tmp1, 'L', 'F', ig)
    tmp4=-tmp1*uvwint(:,:,:,4) ! \rho * u^1 * u^2
    call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! -d(\rho * u^1 * u^2) / d(xi^1)
    qflux(:,:,:,3) = zero + tmp1   ! first update (see top)
    Source(:,:,:,3) = tmp4 ! -\rho * u^1 * u^2

    call yint(n1, n2, n3, p, tmp1, 'L', 'F', ig)
    call xint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig, MPI_X_COMM)
    do k=1,n3
        tmp3(:,:,k) = g12(:,:,4)*tmp2(:,:,k) ! g^{12} * p
    enddo
    tmp4= - tmp3 + tau(:,:,:,4) ! -g^{12} * p + tau^{21}
    call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! d(-g^{12} * p + tau^{21}) / d(xi^1)

    !! !! Lele and Poinsot Outflow BC or PNS outflow BC
    ! Set d(g^{12} * p + tau^{21}) \ d(xi^1) = 0 for the first ou last point
    if (xbc(1)==300) then
        if (my_col==0) tmp1(1,:,:) = 0.d0
    endif
    if (xbc(2)==300) then
        if (my_col==px-1) tmp1(n1,:,:) = 0.d0
    endif

    qflux(:,:,:,3)=qflux(:,:,:,3)+tmp1
    Source(:,:,:,3) = Source(:,:,:,3) + tmp4 ! -\rho * u^1 * u^2  - g^{12} * p + tau^{21}


    call yint(n1, n2, n3, q(:,:,:,3), tmp1, 'R', 'F', ig)
    tmp4=-tmp1*uvwint(:,:,:,5) ! \rho * u^2 * u^2
    call yder(n1, n2, n3, tmp4, tmp1, 'L', 'F', ig, dx(2)) ! -d(\rho * u^2 * u^2) / d(xi^2)
    qflux(:,:,:,3)=qflux(:,:,:,3)+tmp1
    Source(:,:,:,4) = tmp4 ! -\rho * u^2 * u^2

    do k=1,n3
        tmp3(:,:,k) = g22(:,:,1)*p(:,:,k) ! g^{22} * p
    enddo
    tmp4= - tmp3 + tau(:,:,:,5) ! -g^{22} * p + tau^(22)
    call yder(n1, n2, n3, tmp4, tmp1, 'L', 'F', ig, dx(2)) ! d( -g^{22} * p + tau^(22) ) / d(xi^2)

    ! PNS outflow BC
    if (ybc(1)==300) tmp1(:,1,:) = - dpdy(:,:,1)
    if (ybc(2)==300) tmp1(:,n2,:) = - dpdy(:,:,2)

    qflux(:,:,:,3)=qflux(:,:,:,3)+tmp1
    Source(:,:,:,4) = Source(:,:,:,4) + tmp4 ! -\rho * u^2 * u^2 - g^{22} * p + tau^{22}

    call yint(n1, n2, n3, q(:,:,:,4), tmp1, 'L', 'F', ig)
    tmp4=-tmp1*uvwint(:,:,:,6)+tau(:,:,:,6) ! -\rho * u^3 * u^2 + tau^{23}
    call zder(n1, n2, n3, tmp4, tmp1, 'R', ig, dx(3), MPI_Z_COMM) ! -d(-\rho * u^3 * u^2 + tau^{23}) / d(xi^3)
    qflux(:,:,:,3)=qflux(:,:,:,3)+tmp1

    !! Add the source terms to the x^1 and x^2 momentum equations

    ! Source(:,:,k,1) = -\rho * u^1 * u^1 - g^{11} * p + tau^{11}
    ! Source(:,:,k,2) = -\rho * u^2 * u^1 - g^{12} * p + tau^{12}
    ! Source(:,:,k,3) = -\rho * u^1 * u^2 - g^{12} * p + tau^{21}
    ! Source(:,:,:,4) = -\rho * u^2 * u^2 - g^{22} * p + tau^{22}

    do k=1,n3
        tmp1(:,:,k) = c111(:,:,1)*Source(:,:,k,1) + c122(:,:,1)*Source(:,:,k,4)
        tmp2(:,:,k) = c112(:,:,4)*(Source(:,:,k,2) + Source(:,:,k,3))
    enddo
    call xint(n1, n2, n3, tmp1, tmp4, 'L', 'F', ig, MPI_X_COMM)
    qflux(:,:,:,2) = qflux(:,:,:,2) + tmp4
    call yint(n1, n2, n3, tmp2, tmp4, 'R', 'F', ig)
    qflux(:,:,:,2) = qflux(:,:,:,2) + tmp4

    do k=1,n3
        tmp1(:,:,k) = c211(:,:,1)*Source(:,:,k,1) + c222(:,:,1)*Source(:,:,k,4)
        tmp2(:,:,k) = c212(:,:,4)*(Source(:,:,k,2) + Source(:,:,k,3))
    enddo

    call xint(n1, n2, n3, tmp2, tmp4, 'R', 'F', ig, MPI_X_COMM)
    qflux(:,:,:,3) = qflux(:,:,:,3) + tmp4
    call yint(n1, n2, n3, tmp1, tmp4, 'L', 'F', ig)
    qflux(:,:,:,3) = qflux(:,:,:,3) + tmp4


    ! z-momentum equation
    if(n3 > 1) then
       call zint(n1, n2, n3, q(:,:,:,2), tmp1, 'L', ig, MPI_Z_COMM)
       tmp4=-tmp1*uvwint(:,:,:,7) ! \rho * u^1 * u^3
       call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! d( \rho * u^1 * u^3) / d(xi^1)
       qflux(:,:,:,4) = zero + tmp1   ! first update (see top)
   
       tmp4=tau(:,:,:,7) ! tau^{31}
       call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! d(tau^{31})/ d(xi^1)

       ! PNS outflow BC
       if (xbc(1)==300) then
           if (my_col==0) tmp1(1,:,:) = 0.d0
       endif
       if (xbc(2)==300) then
           if (my_col==px-1) tmp1(n1,:,:) = 0.d0
       endif

       qflux(:,:,:,4)=qflux(:,:,:,4)+tmp1
   
       call zint(n1, n2, n3, q(:,:,:,3), tmp1, 'L', ig, MPI_Z_COMM)
       tmp4=-tmp1*uvwint(:,:,:,8) + tau(:,:,:,8) ! -\rho * u^(2) * u^3 + tau^{32}
       call yder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(2)) ! d(-\rho * u^(2) * u^3 + tau^{32}) / d(xi^2)
       qflux(:,:,:,4)=qflux(:,:,:,4) + tmp1
   
       call zint(n1, n2, n3, q(:,:,:,4), tmp1, 'R', ig, MPI_Z_COMM)
       tmp4=-tmp1*uvwint(:,:,:,9) - g33*p + tau(:,:,:,9) ! -\rho * u^(3) * u^3 - g^{33}*p + tau^{33}
       call zder(n1, n2, n3, tmp4, tmp1, 'L', ig, dx(3), MPI_Z_COMM) ! d( -\rho * u^(3) * u^3 - g^{33}*p + tau^{33}) /d(xi^3)
       qflux(:,:,:,4)=qflux(:,:,:,4)+tmp1
    else
       qflux(:,:,:,4) = 0.d0
    endif


    ! Energy equation

    ! Need to re-evaluate viscous stress tensor without the sub-grid contribution
    tmp1 = mustore + muArt_s 
    call mubyre(n1, n2, n3, tmp1, muij, ig)

    ! Evaluate tau_ij (does not include the sub-grid contribution) and store
    do k=1,n3
        tau(:,:,k,1) = tmp1(:,:,k)*Sij(:,:,k,1) - (2.0d0/3.0d0)*tmp1(:,:,k)*divergence(:,:,k)*g11(:,:,1) + &
                       muArt_b(:,:,k)*divergence(:,:,k)*g11(:,:,1)
        tau(:,:,k,2) = muij(:,:,k,1)*Sij(:,:,k,2) - (2.0d0/3.0d0)*tmp1(:,:,k)*divergence(:,:,k)*g12(:,:,1) &
                      + muArt_b(:,:,k)*divergence(:,:,k)*g12(:,:,1)
        tau(:,:,k,3) = muij(:,:,k,2)*Sij(:,:,k,3)

        tau(:,:,k,4) = muij(:,:,k,1)*Sij(:,:,k,4) - (2.0d0/3.0d0)*tmp1(:,:,k)*divergence(:,:,k)*g12(:,:,1) &
                      + muArt_b(:,:,k)*divergence(:,:,k)*g12(:,:,1)
        tau(:,:,k,5) = tmp1(:,:,k)*Sij(:,:,k,5) - (2.0d0/3.0d0)*tmp1(:,:,k)*divergence(:,:,k)*g22(:,:,1) + &
                       muArt_b(:,:,k)*divergence(:,:,k)*g22(:,:,1)
        tau(:,:,k,6) = muij(:,:,k,3)*Sij(:,:,k,6)

        tau(:,:,k,7) = muij(:,:,k,2)*Sij(:,:,k,7)
        tau(:,:,k,8) = muij(:,:,k,3)*Sij(:,:,k,8)
        tau(:,:,k,9) = tmp1(:,:,k)*Sij(:,:,k,9) - (2.0d0/3.0d0)*tmp1(:,:,k)*divergence(:,:,k)*g33 + &
                       muArt_b(:,:,k)*divergence(:,:,k)*g33
    enddo

    ! Multiply tau^ij by \sqrt{g}
    do k=1,n3
        tau(:,:,k,1) = Jac(:,:,1)*tau(:,:,k,1)
        tau(:,:,k,2) = Jac(:,:,4)*tau(:,:,k,2)
        tau(:,:,k,3) = Jac(:,:,2)*tau(:,:,k,3)

        tau(:,:,k,4) = Jac(:,:,4)*tau(:,:,k,4)
        tau(:,:,k,5) = Jac(:,:,1)*tau(:,:,k,5)
        tau(:,:,k,6) = Jac(:,:,3)*tau(:,:,k,6)

        tau(:,:,k,7) = Jac(:,:,2)*tau(:,:,k,7)
        tau(:,:,k,8) = Jac(:,:,3)*tau(:,:,k,8)
        tau(:,:,k,9) = Jac(:,:,1)*tau(:,:,k,9)
    enddo

    ! Replace muij with mu/Pr (include sub-grid contribution)
    tmp1 = Prinv*mustore + musgs(:,:,:,3) + kArt  ! mu/(Re*Pr) + musgs + k_art
    call xint(n1, n2, n3, tmp1, muij(:,:,:,1), 'L', 'F', ig, MPI_X_COMM) 
    call yint(n1, n2, n3, tmp1, muij(:,:,:,2), 'L', 'F', ig)
    call zint(n1, n2, n3, tmp1, muij(:,:,:,3), 'L', ig, MPI_Z_COMM)

    ! First evaluate the heat fluxes
    call xder(n1, n2, n3,  T, dTdx(:,:,:,1), 'L', 'F', ig, dx(1), MPI_X_COMM) ! dT/d(xi^1)
    call yder(n1, n2, n3, T, dTdx(:,:,:,2), 'L', 'F', ig, dx(2)) ! dT/d(xi^2)
    call zder(n1, n2, n3,  T, dTdx(:,:,:,3), 'L', ig, dx(3), MPI_Z_COMM) ! ! dT/d(xi^3)

    ! Add the cross-terms to dTdx.  
    !  i.e. dT/dx^1 is replaced by g^11 T,1 + g^12 T,2
    !  and  dT/dx^2 is replaced by g^22 T,2 + g^12 T,1
    ! This portion may be commented out if the grid is strictly orthogonal
   
    call yint(n1, n2, n3, dTdx(:,:,:,2), tmp1, 'R', 'F', ig)
    call xint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig, MPI_X_COMM)
    call xint(n1, n2, n3, dTdx(:,:,:,1), tmp1, 'R', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, tmp3, 'L', 'F', ig)

    do k=1,n3
       dTdx(:,:,k,1) = g11(:,:,2)*dTdx(:,:,k,1) + g12(:,:,2)*tmp2(:,:,k) ! g^{11}*dT/d(xi^1) + g^{12}*dT/d(xi^2)
       dTdx(:,:,k,2) = g22(:,:,3)*dTdx(:,:,k,2) + g12(:,:,3)*tmp3(:,:,k) ! g^{21}*dT/d(xi^1) + g^{22}*dT/d(xi^2)
       dTdx(:,:,k,3) = g33*dTdx(:,:,k,3)                                 ! g^{33}*dT/d(xi^3)
    enddo

  
    ! Evaluate the advective and heat flux terms

    ! x-direction
    tmp1=q(:,:,:,5)+p ! E + p
    call xint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig, MPI_X_COMM)
    do k=1,n3
        tmp4(:,:,k)=-tmp2(:,:,k)*uvw(:,:,k,1) ! -(E + p)*u^1
    enddo
    call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) ! d[-(E + p)*u^1] / d(xi^1)
    qflux(:,:,:,5) = zero + tmp1   ! first update (see top)

    do k=1,n3
        tmp4(:,:,k)=Jac(:,:,2)*muij(:,:,k,1)*dTdx(:,:,k,1) ! \sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{11}*dT/d(xi^1) + g^{12}*dT/d(xi^2)]
    enddo
    ! d{\sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{11}*dT/d(xi^1) + g^{12}*dT/d(xi^2)]} / d(xi^1)
    call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM) 

    ! PNS outflow BC
    if (xbc(1)==300) then
        if (my_col==0) tmp1(1,:,:) = 0.d0
    endif
    if (xbc(2)==300) then
        if (my_col==px-1) tmp1(n1,:,:) = 0.d0
    endif

    qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1

    ! y-direction
    tmp1=q(:,:,:,5)+p ! (E + p)
    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)

    ! -(E + p)*u^2 + \sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{21}*dT/d(xi^1) + g^{22}*dT/d(xi^2)]
    do k=1,n3
        tmp4(:,:,k)=-tmp2(:,:,k)*uvw(:,:,k,2) + Jac(:,:,3)*muij(:,:,k,2)*dTdx(:,:,k,2) 
    enddo

    ! d{-(E + p)*u^2 + \sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{21}*dT/d(xi^1) + g^{22}*dT/d(xi^2)]} / d(xi^2)
    call yder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(2)) 
    qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1

    ! z-direction
    if (n3 > 1) then
       tmp1=q(:,:,:,5)+p ! (E + p)
       call zint(n1, n2, n3, tmp1, tmp2, 'L', ig, MPI_Z_COMM)

       ! -(E + p)*u^3 + \sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{33}*dT/d(xi^3)]
       do k=1,n3
           tmp4(:,:,k)=-tmp2(:,:,k)*uvw(:,:,k,3) + Jac(:,:,1)*muij(:,:,k,3)*dTdx(:,:,k,3)
       enddo

       ! d{-(E + p)*u^3 + \sqrt(g)*[mu/(Re*Pr) + k_art]*[g^{33}*dT/d(xi^3)]} / d(xi^3)
       call zder(n1, n2, n3, tmp4, tmp1, 'R', ig, dx(3), MPI_Z_COMM)
       qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1
    endif

  
    ! Now we evaluate the viscous dissipation term

    ! But first, we need to add cross-terms to the velocities.
    !  i.e. v^1 is replaced by g_11 v^1 + g_12 v^2 
    !  and  v^2 is replaced by g_22 v^2 + g_12 v^1 
    ! This portion may be commented out if the grid is strictly orthogonal

    ! Only those quantities that are required are evaluated.  Have to be
    ! careful when doing that.

    call yint(n1, n2, n3, uvwint(:,:,:,4), tmp1, 'R', 'F', ig)
    do k=1,n3
        uvw(:,:,k,1)    = g_11(:,:,2)*uvw(:,:,k,1) + g_12(:,:,2)*tmp1(:,:,k) ! g_{11}*u^1 + g_{12}*u^2
    enddo

    if (n3 > 1) then
       call zint(n1, n2, n3, uvw(:,:,:,1), uvwint(:,:,:,3), 'L', ig, MPI_Z_COMM) ! g_{11}*u^1 + g_{12}*u^2
    else
       uvwint(:,:,:,3) = 0.d0
    endif

    call xint(n1, n2, n3, uvwint(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
    do k=1,n3
        uvw(:,:,k,2)    = g_22(:,:,3)*uvw(:,:,k,2) + g_12(:,:,3)*tmp1(:,:,k) ! g_{21}*u^1 + g_{22}*u^2 
    enddo

    if (n3 > 1) then
       call zint(n1, n2, n3, uvw(:,:,:,2), uvwint(:,:,:,6), 'L', ig, MPI_Z_COMM) ! g_{21}*u^1 + g_{22}*u^2 
    else
       uvwint(:,:,:,6) = 0.d0
    endif


    tmp1 = uvwint(:,:,:,2)
    tmp2 = uvwint(:,:,:,4)
    do k=1,n3
        uvwint(:,:,k,2) = g_11(:,:,4)*tmp1(:,:,k) + g_12(:,:,4)*tmp2(:,:,k) ! g_{11}*u^1 + g_{12}*u^2
        uvwint(:,:,k,4) = g_22(:,:,4)*tmp2(:,:,k) + g_12(:,:,4)*tmp1(:,:,k) ! g_{12}*u^1 + g_{22}*u^2 

        uvw(:,:,k,3)    = g_33*uvw(:,:,k,3) ! g_{33} * u^3
        uvwint(:,:,k,7) = g_33*uvwint(:,:,k,7) ! g_{33} * u^3
        uvwint(:,:,k,8) = g_33*uvwint(:,:,k,8) ! g_{33} * u^3
        uvwint(:,:,k,9) = g_33*uvwint(:,:,k,9) ! g_{33} * u^3
    enddo


    ! Actual evaluation of viscous dissipation terms

    ! x-derivative terms
    tmp4=zero
    call xint(n1, n2, n3, tau(:,:,:,1), tmp1, 'L', 'F', ig, MPI_X_COMM)
    tmp4=tmp4+tmp1*uvw(:,:,:,1) ! tau^{11}*(g_{11}*u^1 + g_{12}*u^2)

    tmp1=tau(:,:,:,4)*uvwint(:,:,:,4) ! tau^{21}*(g_{12}*u^1 + g_{22}*u^2)
    call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
    tmp4=tmp4+tmp2

    if (n3 > 1) then
       tmp1=tau(:,:,:,7)*uvwint(:,:,:,7) ! tau^{31}*(g_{33} * u^3)
       call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
       tmp4=tmp4+tmp2 ! tau^{11}*(g_{11}*u^1 + g_{12}*u^2) + tau^{21}*(g_{12}*u^1 + g_{22}*u^2) + tau^{31}*(g_{33} * u^3)
    endif

    ! d[tau^{11}*(g_{11}*u^1 + g_{12}*u^2) + tau^{21}*(g_{12}*u^1 + g_{22}*u^2) + tau^{31}*(g_{33} * u^3)] / d(xi^1)
    call xder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(1), MPI_X_COMM)
    qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1

    ! y-derivative terms
    tmp4=zero
    tmp1=tau(:,:,:,2)*uvwint(:,:,:,2) ! tau^{12}*(g_{11}*u^1 + g_{12}*u^2)
    call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
    tmp4=tmp4+tmp2

    call yint(n1, n2, n3, tau(:,:,:,5), tmp1, 'L', 'F', ig) ! tau^{22}
    tmp4=tmp4+tmp1*uvw(:,:,:,2) ! tau^{12}*(g_{12}*u^1 + g_{22}*u^2) + ! tau^{22}*(g_{12}*u^1 + g_{22}*u^2) 

    if (n3 > 1) then
       tmp1=tau(:,:,:,8)*uvwint(:,:,:,8) ! tau^{32}*(g_{33} * u^3)
       call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
       tmp4=tmp4+tmp2 ! tau^{12}*(g_{12}*u^1 + g_{22}*u^2) + ! tau^{22}*(g_{12}*u^1 + g_{22}*u^2) + tau^{32}*(g_{33} * u^3)
    endif

    ! d[tau^{12}*(g_{12}*u^1 + g_{22}*u^2) + ! tau^{22}*(g_{12}*u^1 + g_{22}*u^2) + tau^{32}*(g_{33} * u^3)] / d(xi^2)
    call yder(n1, n2, n3, tmp4, tmp1, 'R', 'F', ig, dx(2))
    qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1

    ! z-derivative terms
    if (n3 > 1) then
       tmp4=zero
       tmp1=tau(:,:,:,3)*uvwint(:,:,:,3) ! tau^{13}*(g_{11}*u^1 + g_{12}*u^2)
       call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
       tmp4=tmp4+tmp2 ! tau^{13}*(g_{11}*u^1 + g_{12}*u^2)
   
       tmp1=tau(:,:,:,6)*uvwint(:,:,:,6) ! tau^{23}*(g_{21}*u^1 + g_{22}*u^2) 
       call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
       tmp4=tmp4+tmp2 ! tau^{13}*(g_{11}*u^1 + g_{12}*u^2) + tau^{23}*(g_{21}*u^1 + g_{22}*u^2)
   
       call zint(n1, n2, n3, tau(:,:,:,9), tmp1, 'L', ig, MPI_Z_COMM) !tau^{33}
       tmp4=tmp4+tmp1*uvw(:,:,:,3) ! tau^{13}*(g_{11}*u^1 + g_{12}*u^2) + tau^{23}*(g_{21}*u^1 + g_{22}*u^2) + tau^{33}
   
       ! d[tau^{13}*(g_{11}*u^1 + g_{12}*u^2) + tau^{23}*(g_{21}*u^1 + g_{22}*u^2) +tau^{33}] / d(xi^3)
       call zder(n1, n2, n3, tmp4, tmp1, 'R', ig, dx(3), MPI_Z_COMM) 
       qflux(:,:,:,5)=qflux(:,:,:,5)+tmp1
    endif


    deallocate(dTdx)
    deallocate(Source)
    deallocate(tau, Sij, divergence, uvwint)
    deallocate(mustore, muij)
    deallocate(p, T, rho, uvw)
    deallocate(tmp1, tmp2, tmp3, tmp4)

return
end subroutine fluxevaluate




