!> @file miscFlowQuantities.f90
!! @brief Derived flow quantities (unit vectors along gradients for LAD, vorticity, CFL...) and tensor magnitudes.



!=========================================================================================
!> @brief Evaluates a named derived flow quantity (unit vectors along density / temperature gradients, vorticity, CFL...).
subroutine evalFlowQuantity(ig, n1, n2, n3, ndof, q, flowQ, Qname, dx, &
                            g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
                            c111, c112, c122, c211, c212, c222)
! ----------------------------------------------------------------------------------------
! Evaluate miscellaneous flow quantities, like vorticity, dilatation, lambda 2 etc. 
! All quantities are evaluated at the rho nodes.
!
! R. Bhaskaran
! Started: May 1st, 2009
! ----------------------------------------------------------------------------------------

      use mpicomms_mod
      use constants_mod
      use refsandpar_mod

      implicit none

      ! Procedure variables
      character(len=*)               :: Qname

      integer                        :: ig, n1, n2, n3, ndof

      real, dimension(n1,n2,n3,5)    :: q
      real, dimension(n1,n2,n3,ndof) :: flowQ

      real, dimension(3)             :: dx
      real, dimension(n1,n2,4)       :: g11, g22, g12, g_11, g_22, g_12
      real                           :: g33, g_33
      real, dimension(n1,n2,4)       :: Jac, dydx
      real, dimension(n1,n2,4)       :: c111, c112, c122, c211, c212, c222


      ! Local variables
      integer                        :: i, j, k, l
      real, allocatable              :: p(:,:,:), T(:,:,:), rho(:,:,:)
      real, allocatable              :: uvw(:,:,:,:), uvwint(:,:,:,:)
      real, allocatable              :: tau(:,:,:,:), divergence(:,:,:)
      real, allocatable              :: Sij(:,:,:,:), Oij(:,:,:,:)
      real, allocatable              :: tmp1(:,:,:), tmp2(:,:,:), tmp3(:,:,:), tmpQ(:,:,:,:)

      ! Variables for LAPACK eigenvalue calculation
      real, dimension(3,3) :: a
      real, dimension(3) :: eigval
      real, dimension(8) :: work
      integer :: lwork, info


      lwork = 8
      flowQ = 0.d0


      select case(Qname)

         ! Dilatation
         case('dilatation')

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tau(n1,n2,n3,9), divergence(n1,n2,n3), uvwint(n1,n2,n3,9))

            ! Find the primitive variables (Jp, T, u, v & w)
            call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

            ! Interoplate velocity field in the three directions
            call velint(n1, n2, n3, uvw, uvwint, ig)

            ! Evaluate the derivatives of the velocity field
            call velders(n1, n2, n3, uvw, tau, divergence, dx, ig)

            ! Evaluate divergence
            divergence = tau(:,:,:,1) + tau(:,:,:,5) + tau(:,:,:,9)

            ! Add extra terms due to grid curvature
            do k = 1, n3
               divergence(:,:,k) = divergence(:,:,k) + (c111(:,:,1) + c212(:,:,1)) * uvwint(:,:,k,1)  + &
                                                       (c112(:,:,1) + c222(:,:,1)) * uvwint(:,:,k,5)
            enddo

            flowQ(:,:,:,1) = divergence

            deallocate(p, T, uvw)
            deallocate(tau, divergence, uvwint)


         ! Cartesian vorticity components
         case('vorticity', 'vorticityMagnitude','zVorticity')

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tau(n1,n2,n3,9), divergence(n1,n2,n3), uvwint(n1,n2,n3,9))
            allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), tmpQ(n1,n2,n3,3))

            ! Find the primitive variables \tilde(Jp, T, u, v & w)
            call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

            ! Interoplate velocity field in the three directions
            call velint(n1, n2, n3, uvw, uvwint, ig)

            ! Evaluate the derivatives of the velocity field
            call velders(n1, n2, n3, uvw, tau, divergence, dx, ig)

            ! Add extra terms due to grid curvature
            do k=1,n3
               tau(:,:,k,1) = tau(:,:,k,1) + c111(:,:,1)*uvwint(:,:,k,1)  + c112(:,:,1)*uvwint(:,:,k,5)
               tau(:,:,k,2) = tau(:,:,k,2) + c112(:,:,4)*uvwint(:,:,k,2)  + c122(:,:,4)*uvwint(:,:,k,4)

               tau(:,:,k,4) = tau(:,:,k,4) + c211(:,:,4)*uvwint(:,:,k,2)  + c212(:,:,4)*uvwint(:,:,k,4)
               tau(:,:,k,5) = tau(:,:,k,5) + c212(:,:,1)*uvwint(:,:,k,1)  + c222(:,:,1)*uvwint(:,:,k,5)
            enddo

            ! Check if this is a 2D case - then only the z-component of vorticity will be non-zero
            if(n3==1) then
               tmpQ(:,:,:,1) = 0.d0
               tmpQ(:,:,:,2) = 0.d0
            else

               do k = 1, n3

                  ! omega_x
                  
                  ! u3,2 contribution -- shift tau to rho node first
                  call yint(n1, n2, n3, tau(:,:,:,8), tmp1, 'R', 'F', ig)
                  call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
                  tmpQ(:,:,k,1) = g_33*tmp2(:,:,k)
   
                  ! u1,3 contribution -- shift tau to rho node first
                  call xint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', 'F', ig, MPI_X_COMM)
                  call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
                  tmpQ(:,:,k,1) = tmpQ(:,:,k,1) - g_12(:,:,1)*tmp2(:,:,k)
   
                  ! u2,3 contribution -- shift tau to rho node first
                  call zint(n1, n2, n3, tau(:,:,:,6), tmp1, 'R', ig, MPI_Z_COMM)
                  call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
                  tmpQ(:,:,k,1) = tmpQ(:,:,k,1) - g_22(:,:,1)*tmp2(:,:,k)
   
   
                  ! omega_y

                  ! u1,3 contribution
                  call xint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', 'F', ig, MPI_X_COMM)
                  call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
                  tmpQ(:,:,k,2) = g_11(:,:,1)*tmp2(:,:,k)
   
                  ! u2,3 contribution -- shift tau to rho node first
                  call zint(n1, n2, n3, tau(:,:,:,6), tmp1, 'R', ig, MPI_Z_COMM)
                  call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
                  tmpQ(:,:,k,2) = tmpQ(:,:,k,2) + g_12(:,:,1)*tmp2(:,:,k)
   
                  ! u3,1 contribution -- shift tau to rho node first
                  call xint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', 'F', ig, MPI_X_COMM)
                  call zint(n1, n2, n3, tmp1, tmp2, 'R', ig, MPI_Z_COMM)
                  tmpQ(:,:,k,2) = tmpQ(:,:,k,2) - g_33*tmp2(:,:,k)
               enddo

            endif

            ! omega_z 

            do k = 1, n3
               ! u1,1 contribution
               tmpQ(:,:,k,3) = g_12(:,:,1)*tau(:,:,k,1)

               ! u2,1 contribution -- shift tau to rho node first
               call xint(n1, n2, n3, tau(:,:,:,4), tmp1, 'R', 'F', ig, MPI_X_COMM)
               call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
               tmpQ(:,:,k,3) = tmpQ(:,:,k,3) + g_22(:,:,1)*tmp2(:,:,k)

               ! u1,2 contribution -- shift tau to rho node first
               call xint(n1, n2, n3, tau(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
               call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
               tmpQ(:,:,k,3) = tmpQ(:,:,k,3) - g_11(:,:,1)*tmp2(:,:,k)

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

            if(Qname == 'vorticity') flowQ = tmpQ

            if (Qname == 'zVorticity') flowQ(:,:,:,1) = tmpQ(:,:,:,3)

            if(Qname == 'vorticityMagnitude') then
               flowQ(:,:,:,1) = sqrt( tmpQ(:,:,:,1)**2 + tmpQ(:,:,:,2)**2 + tmpQ(:,:,:,3)**2 )

            !Modified by William Wolf to compute z vorticity for naca0012 five AoA tripped
               !flowQ(:,:,:,1) = tmpQ(:,:,:,3)
            endif

            deallocate(tmp1, tmp2, tmpQ)
            deallocate(p, T, uvw)
            deallocate(tau, divergence, uvwint)

         case('unitVectorAlongDensityGradient')

            allocate(rho(n1,n2,n3), tmp1(n1,n2,n3))

            do k = 1, n3
               rho(:,:,k) = q(:,:,k,1)/Jac(:,:,1)
            enddo

            ! Evaluate the covariant gradient drho/dxi 
            call xint(n1, n2, n3, rho, tmp1, 'L', 'F', ig, MPI_X_COMM)
            call xder(n1, n2, n3, tmp1, flowQ(:,:,:,1), 'R', 'F', ig, dx(1), MPI_X_COMM)

            call yint(n1, n2, n3, rho, tmp1, 'L', 'F', ig)
            call yder(n1, n2, n3, tmp1, flowQ(:,:,:,2), 'R', 'F', ig, dx(2))

            call zint(n1, n2, n3, rho, tmp1, 'L', ig, MPI_Z_COMM)
            call zder(n1, n2, n3, tmp1, flowQ(:,:,:,3), 'R', ig, dx(3), MPI_Z_COMM)

            ! Transform to cartesian coordinates
            call vec_cov_to_cart(n1, n2, n3, flowQ, g11(:,:,1), g22(:,:,1), g12(:,:,1), g33, dydx, g_33)

            ! Divide by magnitude to get unit vectors
            tmp1 = sqrt(flowQ(:,:,:,1)**2 + flowQ(:,:,:,2)**2 + flowQ(:,:,:,3)**2)

            do k = 1, n3
            do j = 1, n2
            do i = 1, n1
               !if(tmp1(i,j,k) > tol) then
                  flowQ(i,j,k,1) = flowQ(i,j,k,1)/(tmp1(i,j,k)+tol)
                  flowQ(i,j,k,2) = flowQ(i,j,k,2)/(tmp1(i,j,k)+tol)
                  flowQ(i,j,k,3) = flowQ(i,j,k,3)/(tmp1(i,j,k)+tol)
               !endif
            enddo
            enddo
            enddo

            deallocate(rho, tmp1)

         case('unitVectorAlongTemperatureGradient')

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tmp1(n1,n2,n3))

            ! Find the primitive variables \tilde(Jp, T, u, v & w)
            call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

            ! Evaluate the covariant gradient drho/dxi 
            call xint(n1, n2, n3, T, tmp1, 'L', 'F', ig, MPI_X_COMM)
            call xder(n1, n2, n3, tmp1, flowQ(:,:,:,1), 'R', 'F', ig, dx(1), MPI_X_COMM)

            call yint(n1, n2, n3, T, tmp1, 'L', 'F', ig)
            call yder(n1, n2, n3, tmp1, flowQ(:,:,:,2), 'R', 'F', ig, dx(2))

            call zint(n1, n2, n3, T, tmp1, 'L', ig, MPI_Z_COMM)
            call zder(n1, n2, n3, tmp1, flowQ(:,:,:,3), 'R', ig, dx(3), MPI_Z_COMM)

            ! Transform to cartesian coordinates
            call vec_cov_to_cart(n1, n2, n3, flowQ, g11(:,:,1), g22(:,:,1), g12(:,:,1), g33, dydx, g_33)

            ! Divide by magnitude to get unit vectors
            tmp1 = sqrt(flowQ(:,:,:,1)**2 + flowQ(:,:,:,2)**2 + flowQ(:,:,:,3)**2)

            do k = 1, n3
            do j = 1, n2
            do i = 1, n1
               !if(tmp1(i,j,k) > tol) then
                  flowQ(i,j,k,1) = flowQ(i,j,k,1)/(tmp1(i,j,k)+tol)
                  flowQ(i,j,k,2) = flowQ(i,j,k,2)/(tmp1(i,j,k)+tol)
                  flowQ(i,j,k,3) = flowQ(i,j,k,3)/(tmp1(i,j,k)+tol)
               !endif
            enddo
            enddo
            enddo

            deallocate(p, T, uvw, tmp1)

         case('acousticCFL')

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tmp1(n1,n2,n3))

            ! Find the primitive variables \tilde(Jp, T, u, v & w)
            call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

            do k = 1, n3
               ! Speed of sound
               tmp1(:,:,k) = gamma*p(:,:,k)/q(:,:,k,1)
               tmp1(:,:,k) = sqrt(tmp1(:,:,k))

               ! CFL
               flowQ(:,:,k,1) = dt* ( (abs(uvw(:,:,k,1)) + tmp1(:,:,k)*sqrt(g11(:,:,2)))/dx(1) + &
                                      (abs(uvw(:,:,k,2)) + tmp1(:,:,k)*sqrt(g22(:,:,3)))/dx(2) + &
                                      (abs(uvw(:,:,k,3)) + tmp1(:,:,k)*sqrt(g33))/dx(3) )

            enddo

            deallocate(p, T, uvw)
            deallocate(tmp1)

         ! lambda 2 for vortex identification
         ! !!!! UNTESTED UNTESTED UNTESTED !!!!!
         case('lambda2')

            allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3))
            allocate(tau(n1,n2,n3,9), divergence(n1,n2,n3), uvwint(n1,n2,n3,9))
            allocate(Sij(n1,n2,n3,6), Oij(n1,n2,n3,6))
            allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), tmp3(n1,n2,n3))

            Sij = 0.d0
            Oij = 0.d0

            ! Find the primitive variables (Jp, T, u^i, v^i & w^i)
            call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

            ! Interoplate velocity field in the three directions
            call velint(n1, n2, n3, uvw, uvwint, ig)

            ! Evaluate the derivatives of the velocity field
            call velders(n1, n2, n3, uvw, tau, divergence, dx, ig)

            ! Add extra terms due to grid curvature
            do k = 1, n3
               tau(:,:,k,1) = tau(:,:,k,1) + c111(:,:,1)*uvwint(:,:,k,1)  + c112(:,:,1)*uvwint(:,:,k,5)
               tau(:,:,k,2) = tau(:,:,k,2) + c112(:,:,4)*uvwint(:,:,k,2)  + c122(:,:,4)*uvwint(:,:,k,4)

               tau(:,:,k,4) = tau(:,:,k,4) + c211(:,:,4)*uvwint(:,:,k,2)  + c212(:,:,4)*uvwint(:,:,k,4)
               tau(:,:,k,5) = tau(:,:,k,5) + c212(:,:,1)*uvwint(:,:,k,1)  + c222(:,:,1)*uvwint(:,:,k,5)
            enddo

            ! Evaluate divergence
            divergence = tau(:,:,:,1) + tau(:,:,:,5) + tau(:,:,:,9)


            ! The diagonals of S^ij
            call xint(n1, n2, n3, tau(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
            call yint(n1, n2, n3, tmp1, tmp3, 'R', 'F', ig)
            call yint(n1, n2, n3, tau(:,:,:,4), tmp1, 'R', 'F', ig)
            call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
            do k = 1, n3
               Sij(:,:,k,1) = g11(:,:,1)*tau(:,:,k,1) + g12(:,:,1)*tmp3(:,:,k)
               Sij(:,:,k,2) = g22(:,:,1)*tau(:,:,k,5) + g12(:,:,1)*tmp2(:,:,k)
               Sij(:,:,k,3) = g33*tau(:,:,k,9)
            enddo
               
            ! The upper part of S^ij and Omega^ij
            do k = 1, n3
               Sij(:,:,k,4) = 0.5*(g22(:,:,1)*tmp3(:,:,k) + g11(:,:,1)*tmp2(:,:,k) + &
                                   g12(:,:,1)*(tau(:,:,k,1)+tau(:,:,k,5)))
               Oij(:,:,k,4) = 0.5*(-g22(:,:,1)*tmp3(:,:,k) + g11(:,:,1)*tmp2(:,:,k) + &
                                      g12(:,:,1)*(-tau(:,:,k,1)+tau(:,:,k,5)))
            enddo

            call xint(n1, n2, n3, tau(:,:,:,3), tmp1, 'R', 'F', ig, MPI_X_COMM)
            call zint(n1, n2, n3, tmp1, tmp3, 'R', ig, MPI_Z_COMM)
            call zint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', ig, MPI_Z_COMM)
            call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
            do k = 1, n3
               Sij(:,:,k,5) = 0.5*(g33*tmp3(:,:,k) + g11(:,:,1)*tmp2(:,:,k))
               Oij(:,:,k,5) = 0.5*(g33*tmp3(:,:,k) - g11(:,:,1)*tmp2(:,:,k))
            enddo
            call zint(n1, n2, n3, tau(:,:,:,8), tmp1, 'R', ig, MPI_Z_COMM)
            call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
            do k = 1, n3
               Sij(:,:,k,5) = Sij(:,:,k,5) + 0.5*g12(:,:,1)*tmp2(:,:,k)
               Oij(:,:,k,5) = Oij(:,:,k,5) - 0.5*g12(:,:,1)*tmp2(:,:,k)
            enddo

            call yint(n1, n2, n3, tau(:,:,:,6), tmp1, 'R', 'F', ig)
            call zint(n1, n2, n3, tmp1, tmp3, 'R', ig, MPI_Z_COMM)
            call zint(n1, n2, n3, tau(:,:,:,8), tmp1, 'R', ig, MPI_Z_COMM)
            call yint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig)
            do k = 1, n3
               Sij(:,:,k,6) = 0.5*(g33*tmp3(:,:,k) + g22(:,:,1)*tmp2(:,:,k))
               Oij(:,:,k,6) = 0.5*(g33*tmp3(:,:,k) - g22(:,:,1)*tmp2(:,:,k))
            enddo
            call zint(n1, n2, n3, tau(:,:,:,7), tmp1, 'R', ig, MPI_Z_COMM)
            call xint(n1, n2, n3, tmp1, tmp2, 'R', 'F', ig, MPI_X_COMM)
            do k = 1, n3
               Sij(:,:,k,6) = Sij(:,:,k,6) + 0.5*g12(:,:,1)*tmp2(:,:,k)
               Oij(:,:,k,6) = Oij(:,:,k,6) - 0.5*g12(:,:,1)*tmp2(:,:,k)
            enddo

            ! Transform Sij & Oij to physical form
            call tens_cont_to_cart(n1, n2, n3, Sij, dydx, g_33)
            call tens_cont_to_cart(n1, n2, n3, Oij, dydx, g_33)

            ! Compute eigenvalues of S_ij^2 + Omega_ij^2
            do k = 1, n3
            do j = 1, n2
            do i = 1, n1
               a(1,1) = Sij(i,j,k,1)**2
               a(1,2) = Sij(i,j,k,4)**2 + Oij(i,j,k,4)**2
               a(1,3) = Sij(i,j,k,5)**2 + Oij(i,j,k,5)**2
               a(2,2) = Sij(i,j,k,2)**2
               a(2,3) = Sij(i,j,k,6)**2 + Oij(i,j,k,6)**2
               a(3,3) = Sij(i,j,k,3)**2
               a(2,1) = a(1,2)
               a(3,1) = a(1,3)
               a(3,2) = a(2,3)
    
               call DSYEV('N', 'U', 3, a, 3, eigval, work, lwork, info)
    
               flowQ(i,j,k,1) = eigval(2)
            enddo
            enddo
            enddo

            deallocate(p, T, uvw)
            deallocate(tau, divergence, uvwint)
            deallocate(tmp1, tmp2, tmp3)
            deallocate(Sij, Oij)


         case default

            stop 'Error: Unknown flow quantity specified for evaluation.'

      end select


return
end subroutine evalFlowQuantity

!=======================================================================
! Finds the magnitude of a 2nd-order contravariant tensor s^ij at the
! rho-node
!=======================================================================
!> @brief Magnitude of a second-order tensor given in contravariant components.
subroutine tensor_magnitude(n1, n2, n3, Sij, S, g_11, g_12, g_22, g_33)
    implicit none

    integer,                     intent(in)  :: n1, n2, n3
    real, dimension(n1,n2,n3,9), intent(in)  :: Sij
    real, dimension(n1,n2),      intent(in)  :: g_11, g_22, g_12
    real,                        intent(in)  :: g_33
    real, dimension(n1,n2,n3),   intent(out) :: S

    integer :: k
    real, dimension(n1,n2,n3,6) :: S_ij ! Due to memory requirements, I'm
                                        ! neglecting the repeated terms
                                        ! of the symmetric tensor, so the
                                        ! last rank is not 9

    ! Note that I'm using the following index convention for Sij and S_ij
    !       / 1  2  5 \                 / 1  2  4 \
    ! Sij = | 3  4  6 |          S_ij = |    3  5 |
    !       \ 7  8  9 /                 \       6 /
    !
    ! Since Sij is symmetric, I'm using only the upper band

    if (n3 > 1) then

        ! Evaluate S_{ij} = g_{ik} g_{jl} S^{kl}
        do k = 1,n3
            S_ij(:,:,k,1) =      g_11(:,:)*g_11(:,:)*Sij(:,:,k,1) + &
                            2.d0*g_11(:,:)*g_12(:,:)*Sij(:,:,k,2) + & ! S_11
                                 g_12(:,:)*g_12(:,:)*Sij(:,:,k,4)

            S_ij(:,:,k,2) =      g_11(:,:)*g_12(:,:)*Sij(:,:,k,1) + &
                                 g_11(:,:)*g_22(:,:)*Sij(:,:,k,2) + & ! S_12 = S_21
                                 g_12(:,:)*g_12(:,:)*Sij(:,:,k,2) + &
                                 g_12(:,:)*g_22(:,:)*Sij(:,:,k,4)

            S_ij(:,:,k,3) =      g_12(:,:)*g_12(:,:)*Sij(:,:,k,1) + &
                            2.d0*g_12(:,:)*g_22(:,:)*Sij(:,:,k,2) + & ! S_22
                                 g_22(:,:)*g_22(:,:)*Sij(:,:,k,4)

            S_ij(:,:,k,4) =      g_11(:,:)*g_33*Sij(:,:,k,5) + &
                                 g_12(:,:)*g_33*Sij(:,:,k,6)          ! S_13

            S_ij(:,:,k,5) =      g_12(:,:)*g_33*Sij(:,:,k,5) + &
                                 g_22(:,:)*g_33*Sij(:,:,k,6)          ! S_23

            S_ij(:,:,k,6) =      g_33*g_33*Sij(:,:,k,9)               ! S_33

        enddo


        ! Evaluate the double contraction S^{ij} S_{ij}
        S(:,:,:) =      Sij(:,:,:,1)*S_ij(:,:,:,1) +      Sij(:,:,:,4)*S_ij(:,:,:,3) + &
                        Sij(:,:,:,9)*S_ij(:,:,:,6) + 2.d0*Sij(:,:,:,2)*S_ij(:,:,:,2) + &
                   2.d0*Sij(:,:,:,5)*S_ij(:,:,:,4) + 2.d0*Sij(:,:,:,6)*S_ij(:,:,:,5)

    else

        ! Evaluate S_{ij} = g_{ik} g_{jl} S^{kl}
        do k = 1,n3
            S_ij(:,:,k,1) =      g_11(:,:)*g_11(:,:)*Sij(:,:,k,1) + &
                            2.d0*g_11(:,:)*g_12(:,:)*Sij(:,:,k,2) + & ! S_11
                                 g_12(:,:)*g_12(:,:)*Sij(:,:,k,4)

            S_ij(:,:,k,2) =      g_11(:,:)*g_12(:,:)*Sij(:,:,k,1) + &
                                 g_11(:,:)*g_22(:,:)*Sij(:,:,k,2) + & ! S_12 = S_21
                                 g_12(:,:)*g_12(:,:)*Sij(:,:,k,2) + &
                                 g_12(:,:)*g_22(:,:)*Sij(:,:,k,4)

            S_ij(:,:,k,3) =      g_12(:,:)*g_12(:,:)*Sij(:,:,k,1) + &
                            2.d0*g_12(:,:)*g_22(:,:)*Sij(:,:,k,2) + & ! S_22
                                 g_22(:,:)*g_22(:,:)*Sij(:,:,k,4)

        enddo


        ! Evaluate the double contraction S^{ij} S_{ij}
        S(:,:,:) =      Sij(:,:,:,1)*S_ij(:,:,:,1) + &
                        Sij(:,:,:,4)*S_ij(:,:,:,3) + &
                   2.d0*Sij(:,:,:,2)*S_ij(:,:,:,2)

    endif

    S(:,:,:) = dsqrt(dabs(S(:,:,:)))

end subroutine tensor_magnitude
