!> @file inout.f90
!! @brief Inflow / outflow boundary conditions: supersonic inflow and outflow, Riemann invariants, Giles.
!! @see bcs



!===============================================================
!  Inflow boundary conditions based on Giles' 1-D unsteady formulation
!===============================================================

!> @brief Giles non-reflecting inflow (not called in the current RK loop).
subroutine GilesInBCx(ig, n1, n2, n3, q, qnew, u_x0, du_x0, du_x0_old, xbc, &
                    g_11, g_22, g_12, g_33, Jac, fac)

    use mpicomms_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use refsandpar_mod

    implicit none

    integer                     :: ig, n1, n2, n3, i, j, k, l
    real, dimension(n1,n2,n3,5) :: q, qnew

    real, dimension(n2,n3,5)    :: u_x0, du_x0, du_x0_old

    real, dimension(n1,n2,4)    :: g_11, g_22, g_12
    real                        :: g_33, fac
    real, dimension(n1,n2,4)    :: Jac

    integer, dimension(2)       :: xbc 


    real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:)
    real, allocatable           :: u_inl(:,:,:)
    real, allocatable           :: tmp(:,:), drhov(:,:), drhow(:,:)
    real, allocatable           :: rhounew(:,:,:)

    real                        :: c1, c2, c3, c4, c5
    real                        :: t1, t2
    real                        :: drho, dp, du1, du2, du3, dE


    ! INFLOW CONDITION
    ! Need to impose the inflow variables (rho,u1,u2,u3,p).

    ! In this version, characteristic variables are evaluated at the
    ! last normal-velocity node line - i.e. since the s-velocities are
    ! imposed directly, they are evalueate at tau^ns nodes

    ! x-Inflow at i=0
    if (xbc(1)==100) then

        ! Find the primitive variables 
        allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), rhounew(n1,n2,n3))
        allocate(u_inl(n2,n3,5))
        allocate(tmp(n2,n3), drhov(n2,n3), drhow(n2,n3))

        call eval_primvars(n1, n2, n3, qnew, p, T, uvw, gamma, &
                           g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


! Note: Comment by S. Nagarajan
        ! The normal velocity component at the last rho-node is interpolated
        ! using the boundary scheme.  This works for the steady case and for
        ! passing in small amplitude disturbances.  For higher levels of incoming
        ! disturbance, setting uvw(1,:,:,1)@rho = uvw(1,:,:,1)@u seems to
        ! be the best option
! End note
        call xint(n1, n2, n3, uvw(:,:,:,1), rhounew, 'R', 'F', ig, MPI_X_COMM)
        uvw(1,:,:,1) = rhounew(1,:,:)

        call yint(1, n2, n3, uvw(1,:,:,2), tmp, 'R', 'F', ig)
        uvw(1,:,:,2) = tmp

        call zint(1, n2, n3, uvw(1,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
        uvw(1,:,:,3) = tmp


        call xint(n1, n2, n3, qnew(:,:,:,2), rhounew, 'R', 'F', ig, MPI_X_COMM)


        ! The prescribed inflow variables
        u_inl = u_x0 + du_x0_old + fac*(du_x0 - du_x0_old)


        ! Apply Giles 1-D unsteady BC to get updated values of rho, p and
        ! normal velocity at the boundary point.

        do k=1,n3
        do j=1,n2


            drho  = qnew(1,j,k,1)/Jac(1,j,1) - u_inl(j,k,1)
            dE    = qnew(1,j,k,5)/Jac(1,j,1) - (u_inl(j,k,5)/(gamma-1.d0) + 0.5d0*u_inl(j,k,1)* &
                                (u_inl(j,k,2)**2+u_inl(j,k,3)**2+u_inl(j,k,4)**2))

            dp    = (gamma-1.0d0)*dE
            du1   = uvw(1,j,k,1)*sqrt(g_11(1,j,1)) - u_inl(j,k,2)
            du2   = uvw(1,j,k,2)*sqrt(g_22(1,j,1)) - u_inl(j,k,3)
            du3   = uvw(1,j,k,3)*sqrt(g_33) - u_inl(j,k,4)


            t1 = u_inl(j,k,1)*(u_inl(j,k,2)*du1 + u_inl(j,k,3)*du2 + u_inl(j,k,4)*du3)
            t2 = 0.5d0*drho*(u_inl(j,k,2)**2 + u_inl(j,k,3)**2 + u_inl(j,k,4)**2)
            dp    = dp - (gamma-1.d0)*(t1+t2)


            ! Now assign the characteristics
            c1 = 0.0
            c2 = 0.0
            c3 = 0.0
            c4 = 0.0
            c5 = dp - du1

            ! Reconstruct solution at inflow plane
            drho = 0.5d0*(c4+c5)-c1
            du1  = 0.5d0*(c4-c5)
            du2  = c2
            du3  = c3
            dp   = 0.5d0*(c4+c5)

            
            if(my_col == 0) then
               qnew(1,j,k,1) = (u_inl(j,k,1) + drho)*Jac(1,j,1)
            endif

            dE = dp/(gamma-1.d0) + u_inl(j,k,1)*(u_inl(j,k,2)*du1 + &
                 u_inl(j,k,3)*du2 + u_inl(j,k,4)*du3) + &
                 0.5d0*(u_inl(j,k,2)**2 + u_inl(j,k,3)**2 + u_inl(j,k,4)**2)*drho

            if(my_col == 0) then
               qnew(1,j,k,5) =  u_inl(j,k,5)/(gamma-1.d0) + 0.5d0*u_inl(j,k,1)* &
                                (u_inl(j,k,2)**2 + u_inl(j,k,3)**2 + u_inl(j,k,4)**2) + dE
               qnew(1,j,k,5) =  qnew(1,j,k,5)*Jac(1,j,1)
            endif


            rhounew(1,j,k) = u_inl(j,k,1)*u_inl(j,k,2) + u_inl(j,k,1)*du1 + u_inl(j,k,2)*drho
            drhov(j,k)     = u_inl(j,k,1)*u_inl(j,k,3) + u_inl(j,k,1)*du2 + u_inl(j,k,3)*drho
            drhow(j,k)     = u_inl(j,k,1)*u_inl(j,k,4) + u_inl(j,k,1)*du3 + u_inl(j,k,4)*drho

            ! Multiply drho.u^j by appropriate scaling
            rhounew(1,j,k) = rhounew(1,j,k)*Jac(1,j,1)/sqrt(g_11(1,j,1))
            drhov(    j,k) = drhov(    j,k)*Jac(1,j,1)/sqrt(g_22(1,j,1))
            drhow(    j,k) = drhow(    j,k)*Jac(1,j,1)/sqrt(g_33)

        enddo
        enddo


        if(my_col == 0) then
            qnew(1,:,:,2) = (rhounew(1,:,:) - (bhalfR*qnew(2,:,:,2) + chalfR*qnew(3,:,:,2) + &
                                               dhalfR*qnew(4,:,:,2) + ehalfR*qnew(5,:,:,2))  ) / ahalfR
        endif

        call yint(1, n2, n3, drhov, tmp, 'L', 'F', ig)
        if(my_col == 0) then
           qnew(1,:,:,3) = tmp
        endif

        call zint(1, n2, n3, drhow, tmp, 'L', ig, MPI_Z_COMM)
        if (n3 == 1) tmp = 0.d0
        if(my_col == 0) then
          qnew(1,:,:,4) = tmp
        endif


        deallocate(tmp, drhov, drhow)
        deallocate(u_inl)
        deallocate(p, T, uvw, rhounew)
    endif
return
end subroutine GilesInBCx




!===============================================================
!   Exit boundary conditions based on Giles' 1-D unsteady formulation
!===============================================================

!> @brief Giles non-reflecting outflow (not called in the current RK loop).
subroutine GilesOutBCx(ig, n1, n2, n3, q, qnew, u_xN, du_xN, du_xN_old, xbc, &
                    g_11, g_22, g_12, g_33, Jac, fac)

    use mpicomms_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use refsandpar_mod

    implicit none

    integer                     :: ig, n1, n2, n3, i, j, k, l
    real, dimension(n1,n2,n3,5) :: q, qnew
    real, dimension(n2,n3,5)    :: qnewdebug

    real, dimension(n2,n3,5)    :: u_xN, du_xN, du_xN_old

    real, dimension(n1,n2,4)    :: g_11, g_22, g_12
    real                        :: g_33, fac
    real, dimension(n1,n2,4)    :: Jac

    integer, dimension(2)       :: xbc 


    real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:)
    real, allocatable           :: u_out(:,:,:)
    real, allocatable           :: tmp(:,:), drhov(:,:), drhow(:,:)
    real, allocatable           :: rhounew(:,:,:)

    real                        :: c1, c2, c3, c4, c5
    real                        :: t1, t2
    real                        :: drho, dp, du1, du2, du3, dE


    ! EXIT CONDITION
    ! Need to impose the exit variables (rho,u1,u2,u3,p).

    ! In this version, characteristic variables are evaluated at the
    ! last normal-velocity node line - i.e. since the s-velocities are
    ! imposed directly, they are evalueate at tau^ns nodes

    ! x-Outflow at i=N
    if (xbc(2)==100) then

        ! Find the primitive variables 
        allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), rhounew(n1,n2,n3))
        allocate(u_out(n2,n3,5))
        allocate(tmp(n2,n3), drhov(n2,n3), drhow(n2,n3))

        call eval_primvars(n1, n2, n3, qnew, p, T, uvw, gamma, &
                           g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


! Note: Comment by S. Nagarajan
        ! The normal velocity component at the last rho-node is interpolated
        ! using the boundary scheme.  This works for the steady case and for
        ! passing in small amplitude disturbances.  For higher levels of incoming
        ! disturbance, setting uvw(1,:,:,1)@rho = uvw(1,:,:,1)@u seems to
        ! be the best option
! End note
        call xint(n1, n2, n3, uvw(:,:,:,1), rhounew, 'R', 'F', ig, MPI_X_COMM)
        uvw(n1,:,:,1) = rhounew(n1,:,:)

        call yint(1, n2, n3, uvw(n1,:,:,2), tmp, 'R', 'F', ig)
        uvw(n1,:,:,2) = tmp

        call zint(1, n2, n3, uvw(n1,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
        uvw(n1,:,:,3) = tmp


        call xint(n1, n2, n3, qnew(:,:,:,2), rhounew, 'R', 'F', ig, MPI_X_COMM)


        ! The prescribed inflow variables
        u_out = u_xN + du_xN_old + fac*(du_xN - du_xN_old)


        ! Apply Giles 1-D unsteady BC to get updated values of rho, p and
        ! normal velocity at the boundary point.

        do k=1,n3
        do j=1,n2


            drho  = qnew(n1,j,k,1)/Jac(n1,j,1) - u_out(j,k,1)
            dE    = qnew(n1,j,k,5)/Jac(n1,j,1) - (u_out(j,k,1)*u_out(j,k,5)/gamma + 0.5d0*u_out(j,k,1)* &
                                (u_out(j,k,2)**2+u_out(j,k,3)**2+u_out(j,k,4)**2))

            dp    = (gamma-1.0d0)*dE
            du1   = uvw(n1,j,k,1)*sqrt(g_11(n1,j,1)) - u_out(j,k,2)
            du2   = uvw(n1,j,k,2)*sqrt(g_22(n1,j,1)) - u_out(j,k,3)
            du3   = uvw(n1,j,k,3)*sqrt(g_33) - u_out(j,k,4)


!!! Check this !!!
            t1 = u_out(j,k,1)*(u_out(j,k,2)*du1 + u_out(j,k,3)*du2 + u_out(j,k,4)*du3)
!            t1 = qnew(1,j,k,1)/Jac(1,j,1)*(u_inl(j,k,2)*du1 + u_inl(j,k,3)*du2 + u_inl(j,k,4)*du3)
!! end check this !!!
            t2 = 0.5d0*drho*(u_out(j,k,2)**2 + u_out(j,k,3)**2 + u_out(j,k,4)**2)
            dp    = dp - (gamma-1.d0)*(t1+t2)


            ! Now assign the characteristics
            c1 = -drho + dp
            c2 = du2
            c3 = du3
            c4 = du1 + dp
            c5 = 0.0

            ! Reconstruct solution at inflow plane
            drho = 0.5d0*(c4+c5)-c1
            du1  = 0.5d0*(c4-c5)
            du2  = c2
            du3  = c3
            dp   = 0.5d0*(c4+c5)


            if(my_col == px-1) then
               qnew(n1,j,k,1) = (u_out(j,k,1) + drho)*Jac(n1,j,1)
            endif

!!! Check this !!!
            dE = dp/(gamma-1.d0) + u_out(j,k,1)*(u_out(j,k,2)*du1 + &
                 u_out(j,k,3)*du2 + u_out(j,k,4)*du3) + &
                 0.5d0*(u_out(j,k,2)**2 + u_out(j,k,3)**2 + u_out(j,k,4)**2)*drho
!            dE = dp/(gamma-1.d0) + (u_out(j,k,1) + drho)*(u_out(j,k,2)*du1 + &
!                 u_out(j,k,3)*du2 + u_out(j,k,4)*du3) + &
!                 0.5d0*(u_out(j,k,2)**2 + u_out(j,k,3)**2 + u_out(j,k,4)**2)*drho
!! end check this !!!

            if(my_col == px-1) then
               qnew(n1,j,k,5) =  u_out(j,k,1)*u_out(j,k,5)/gamma + 0.5d0*u_out(j,k,1)* &
                                (u_out(j,k,2)**2 + u_out(j,k,3)**2 + u_out(j,k,4)**2) + dE
               qnew(n1,j,k,5) =  qnew(n1,j,k,5)*Jac(n1,j,1)
            endif


            rhounew(n1,j,k) = u_out(j,k,1)*u_out(j,k,2) + u_out(j,k,1)*du1 + u_out(j,k,2)*drho
            drhov(j,k)     = u_out(j,k,1)*u_out(j,k,3) + u_out(j,k,1)*du2 + u_out(j,k,3)*drho
            drhow(j,k)     = u_out(j,k,1)*u_out(j,k,4) + u_out(j,k,1)*du3 + u_out(j,k,4)*drho

            ! Multiply drho.u^j by appropriate scaling
            rhounew(n1,j,k) = rhounew(n1,j,k)*Jac(n1,j,1)/sqrt(g_11(n1,j,1))
            drhov(     j,k) = drhov(     j,k)*Jac(n1,j,1)/sqrt(g_22(n1,j,1))
            drhow(     j,k) = drhow(     j,k)*Jac(n1,j,1)/sqrt(g_33)

        enddo
        enddo


        if(my_col == px-1) then
            qnew(n1,:,:,2) = (rhounew(n1,:,:) - (bzeroL*qnew(n1-1,:,:,2) + czeroL*qnew(n1-2,:,:,2) + &
                                               dzeroL*qnew(n1-3,:,:,2) + ezeroL*qnew(n1-4,:,:,2))  ) / azeroL
        endif

        call yint(1, n2, n3, drhov, tmp, 'L', 'F', ig)
        if(my_col == px-1) then
           qnew(n1,:,:,3) = tmp
        endif

        call zint(1, n2, n3, drhow, tmp, 'L', ig, MPI_Z_COMM)
        if (n3 == 1) tmp = 0.d0
        if(my_col == px-1) then
          qnew(n1,:,:,4) = tmp
        endif


        deallocate(tmp, drhov, drhow)
        deallocate(u_out)
        deallocate(p, T, uvw, rhounew)
    endif
return
end subroutine GilesOutBCx




!=============================================================== 
!   Boundary conditions based on Riemann invariants
!===============================================================
!> @brief Characteristic (Riemann invariant) inflow / outflow in x (not called in the current RK loop).
subroutine RiemannBCx(ig, n1, n2, n3, q, u0, uN, du0, du0_old, bc, &
                     g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, otime, fac)

    use mpicomms_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use refsandpar_mod

    implicit none

    integer                     :: ig, n1, n2, n3, i, j, k, l
    real, dimension(n1,n2,n3,5) :: q

    real, dimension(n2,n3,5)    :: u0, uN, du0, du0_old
    integer, dimension(2)       :: bc

    real, dimension(n1,n2,4)    :: g11, g22, g12
    real                        :: g33
    real, dimension(n1,n2,4)    :: g_11, g_22, g_12
    real                        :: g_33
    real, dimension(n1,n2,4)    :: Jac, dydx

    real                        :: otime, fac


    ! Riemann boundary condition variables
    real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), tmp(:,:,:)
    real, allocatable           :: uvwphys(:,:,:,:)

    real, allocatable           :: u(:,:), v(:,:), w(:,:), rho(:,:), TT(:,:)
    real, allocatable           :: uRI(:,:), vRI(:,:), wRI(:,:), rhoRI(:,:), TRI(:,:)

    real, allocatable           :: utmp(:,:,:), u_inout(:,:,:)



    ! INFLOW CONDITION
    ! Need to impose the inflow variables (rho,u1,u2,u3,p).

    ! In this version, Riemann invariants are evaluated at the
    ! last normal-velocity node. Since the s-velocities are
    ! imposed directly, they are evaluated at tau^n nodes



    ! Calculate primitive variables at the new level
    allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), tmp(n1,n2,n3), uvwphys(n1,n2,n3,3))

    call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, &
                       g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


    ! Before transforming velocity to the inertial frame, evaluate components at the density node
    call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'R', 'F', ig, MPI_X_COMM)
    uvw(:,:,:,1) = tmp

    call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'R', 'F', ig)
    uvw(:,:,:,2) = tmp

    call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
    uvw(:,:,:,3) = tmp


    ! Physical components of uvw
    do k=1,n3
       uvwphys(:,:,k,1) = uvw(:,:,k,1) * sqrt(g_11(:,:,1))
       uvwphys(:,:,k,2) = uvw(:,:,k,2) * sqrt(g_22(:,:,1))
       uvwphys(:,:,k,3) = uvw(:,:,k,3) * sqrt(g_33)
    enddo


    ! x Inflow/Outflow at i=0

    if (abs(bc(1))==100) then
      allocate(uRI(n2,n3), vRI(n2,n3), wRI(n2,n3))
      allocate(rhoRI(n2,n3), TRI(n2,n3))

      allocate(u(n2,n3), v(n2,n3), w(n2,n3))
      allocate(rho(n2,n3), TT(n2,n3))

      allocate(utmp(n2,n3,3))
      allocate(u_inout(n2,n3,5))


      u_inout = u0 + du0_old + fac*(du0 - du0_old)

      ! The  *RI variables contain the imposed quantities
      rhoRI = u_inout(:,:,1)
      TRI   = u_inout(:,:,5)/u_inout(:,:,1)*gamma/(gamma-1.d0)

      utmp(:,:,1) =   u_inout(:,:,2)
      utmp(:,:,2) =   u_inout(:,:,3)
      utmp(:,:,3) =   u_inout(:,:,4)

      ! Convert to contravariant components and then to the physical components
      call vec_cart_to_cont(1, n2, n3, utmp, g11(1,1:n2,1), g12(1,1:n2,1), &
                          g22(1,1:n2,1), g33, dydx(1,1:n2,1:4), g_33)

      do k=1,n3
      do j=1,n2
        uRI(j,k)  = sqrt(g_11(1,j,1))*utmp(j,k,1)
        vRI(j,k)  = sqrt(g_22(1,j,1))*utmp(j,k,2)
        wRI(j,k)  = sqrt(g_33)*utmp(j,k,3)
      enddo
      enddo


      ! The  * variables contain the interior quantities
      do k=1,n3
      do j=1,n2
        rho(j,k) = q(2,j,k,1)/Jac(2,j,1)
      enddo
      enddo

      TT = T(2,:,:)

      u  = uvwphys(2,:,:,1)
      v  = uvwphys(2,:,:,2)
      w  = uvwphys(2,:,:,3)


      ! u is the normal velocity - It is aligned with the inward normal by definition.
      ! Put -ve sign to align it with the outward normal
      u   = -u
      uRI = -uRI
      call RiemannInvariants(n2*n3, rhoRI, TRI, uRI, vRI, wRI, &
                                    rho,   TT,  u,   v,   w)

      ! Remove -ve sign from u
      u   = -u
      uRI = -uRI

      ! Evaluate conserved variables
      if(my_col == 0) then
      do k=1,n3
        q(1,:,k,1) = rho(:,k)*Jac(1,:,1)
      enddo
      endif

      do k=1,n3
        utmp(:,k,1) =   u(:,k) / sqrt(g_11(1,:,1))
        utmp(:,k,2) =   v(:,k) / sqrt(g_22(1,:,1))
        utmp(:,k,3) =   w(:,k) / sqrt(g_33)
      enddo

      u = utmp(:,:,1)
      v = utmp(:,:,2)
      w = utmp(:,:,3)


      if(my_col == 0) then
      do k=1,n3
        q(1,:,k,5) = rho(:,k)*TT(:,k)/gamma + 0.5d0*rho(:,k)*(g_11(1,:,1)*u(:,k)**2 + &
                     g_22(1,:,1)*v(:,k)**2 + g_33*w(:,k)**2) 
        q(1,:,k,5) = q(1,:,k,5)*Jac(1,:,1)
      enddo
      endif

      ! Normal velocity - Evaluated at rho node - The value at the rho.u node is assumed to
      ! be the same (zeroth order interpolation).
      if(my_col == 0) then
      do k=1,n3
        q(1,:,k,2) = rho(:,k) * u(:,k) * Jac(1,:,3)  * sqrt(g_11(1,:,1)/g_11(1,:,2))
      enddo
      endif


      ! Tangential velocities - Interpolate to respective nodes
      uvw(1,:,:,2) = q(1,:,:,1) * v
      uvw(1,:,:,3) = q(1,:,:,1) * w
      call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'L', 'F', ig)
      if(my_col == 0) then
      do k=1,n3
      do j=1,n2
        q(1,j,k,3) = tmp(1,j,k)
      enddo
      enddo
      endif

      call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'L', ig, MPI_Z_COMM)
      if (n3 == 1) tmp = 0.d0

      if(my_col == 0) then
         do k=1,n3
         do j=1,n2
           q(1,j,k,4) = tmp(1,j,k)
         enddo
         enddo
      endif

      deallocate(utmp)
      deallocate(u_inout)

      deallocate(rho, TT)
      deallocate(u, v, w)

      deallocate(rhoRI, TRI)
      deallocate(uRI, vRI, wRI)

    endif


    ! x Outflow at i=Nx

    if (abs(bc(2))==100) then
      allocate(uRI(n2,n3), vRI(n2,n3), wRI(n2,n3))
      allocate(rhoRI(n2,n3), TRI(n2,n3))

      allocate(u(n2,n3), v(n2,n3), w(n2,n3))
      allocate(rho(n2,n3), TT(n2,n3))

      allocate(utmp(n2,n3,3))

      ! The  *RI variables contain the imposed quantities
      rhoRI = uN(:,:,1)
      TRI   = uN(:,:,5)/uN(:,:,1)*gamma/(gamma-1.d0)

      utmp(:,:,1) =   uN(:,:,2)
      utmp(:,:,2) =   uN(:,:,3)
      utmp(:,:,3) =   uN(:,:,4)

      ! Convert to contravariant components and then to the physical components
      call vec_cart_to_cont(1, n2, n3, utmp, g11(n1,1:n2,1), g12(n1,1:n2,1), &
                          g22(n1,1:n2,1), g33, dydx(n1,1:n2,1:4), g_33)

      do k=1,n3
      do j=1,n2
        uRI(j,k)  = sqrt(g_11(n1,j,1))*utmp(j,k,1)
        vRI(j,k)  = sqrt(g_22(n1,j,1))*utmp(j,k,2)
        wRI(j,k)  = sqrt(g_33)*utmp(j,k,3)
      enddo
      enddo


      ! The  * variables contain the interior quantities
      do k=1,n3
      do j=1,n2
        rho(j,k) = q(n1-1,j,k,1)/Jac(n1-1,j,1)
      enddo
      enddo

      TT = T(n1-1,:,:)

      u  = uvwphys(n1-1,:,:,1)
      v  = uvwphys(n1-1,:,:,2)
      w  = uvwphys(n1-1,:,:,3)


      ! u is the normal velocity - It is aligned with the outward normal by definition.
      call RiemannInvariants(n2*n3, rhoRI, TRI, uRI, vRI, wRI, &
                                    rho,   TT,  u,   v,   w)


      if(my_col == px-1) then
      do k=1,n3
        q(n1,:,k,1) = rho(:,k)*Jac(n1,:,1)
      enddo
      endif


      do k=1,n3
        utmp(:,k,1) =   u(:,k) / sqrt(g_11(n1,:,1))
        utmp(:,k,2) =   v(:,k) / sqrt(g_22(n1,:,1))
        utmp(:,k,3) =   w(:,k) / sqrt(g_33)
      enddo

      u = utmp(:,:,1)
      v = utmp(:,:,2)
      w = utmp(:,:,3)


      if(my_col == px-1) then
      do k=1,n3
        q(n1,:,k,5) = rho(:,k)*TT(:,k)/gamma + 0.5d0*rho(:,k)*(g_11(n1,:,1)*u(:,k)**2 + &
                     g_22(n1,:,1)*v(:,k)**2 + g_33*w(:,k)**2) 
        q(n1,:,k,5) = q(n1,:,k,5)*Jac(n1,:,1)
      enddo
      endif

      ! Normal velocity - Evaluated at rho node - The value at the rho.u node is assumed to
      ! be the same (zeroth order interpolation).
      if(my_col == px-1) then
      do k=1,n3
        q(n1,:,k,2) = rho(:,k) * u(:,k) * Jac(n1,:,3)  * sqrt(g_11(n1,:,1)/g_11(n1,:,2))
        !uvw(n1,:,k,1) = q(n1,:,k,1) * u(:,k)
        !q(n1,:,k,2) = (uvw(n1,:,k,1) - (bzeroL*q(n1-1,:,k,2) + czeroL*q(n1-2,:,k,2) + &
        !                              dzeroL*q(n1-3,:,k,2) + ezeroL*q(n1-4,:,k,2))  ) / azeroL
      enddo
      endif


      ! Tangential velocities - Interpolate to respective nodes
      uvw(n1,:,:,2) = q(n1,:,:,1) * v
      uvw(n1,:,:,3) = q(n1,:,:,1) * w
      call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'L', 'F', ig)
      if(my_col == px-1) then
      do k=1,n3
      do j=1,n2
        q(n1,j,k,3) = tmp(n1,j,k)
      enddo
      enddo
      endif

      call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'L', ig, MPI_Z_COMM)
      if( n3 == 1) tmp = 0.d0

      if(my_col == px-1) then
      do k=1,n3
      do j=1,n2
        q(n1,j,k,4) = tmp(n1,j,k)
      enddo
      enddo
      endif

      deallocate(utmp)

      deallocate(rho, TT)
      deallocate(u, v, w)

      deallocate(rhoRI, TRI)
      deallocate(uRI, vRI, wRI)

    endif



    deallocate(p, T, uvw, tmp, uvwphys)

return
end subroutine RiemannBCx


!AS added 05/11/09==============================================
!=============================================================== 
!   Boundary conditions based on Riemann invariants
!===============================================================
!> @brief Characteristic (Riemann invariant) boundary in y (not called in the current RK loop).
subroutine RiemannBCy(ig, n1, n2, n3, q, u0, uN, bc, &
                     g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, otime, fac)

    use mpicomms_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use refsandpar_mod

    implicit none

    integer                     :: ig, n1, n2, n3, i, j, k, l
    real, dimension(n1,n2,n3,5) :: q

    real, dimension(n1,n3,5)    :: u0, uN
    integer, dimension(2)       :: bc

    real, dimension(n1,n2,4)    :: g11, g22, g12
    real                        :: g33
    real, dimension(n1,n2,4)    :: g_11, g_22, g_12
    real                        :: g_33
    real, dimension(n1,n2,4)    :: Jac, dydx

    real                        :: otime, fac


    ! Riemann boundary condition variables
    real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), tmp(:,:,:)
    real, allocatable           :: uvwphys(:,:,:,:)

    real, allocatable           :: u(:,:), v(:,:), w(:,:), rho(:,:), TT(:,:)
    real, allocatable           :: uRI(:,:), vRI(:,:), wRI(:,:), rhoRI(:,:), TRI(:,:)

    real, allocatable           :: utmp(:,:,:), u_inout(:,:,:)



    ! INFLOW CONDITION
    ! Need to impose the inflow variables (rho,u1,u2,u3,p).

    ! In this version, Riemann invariants are evaluated at the
    ! last normal-velocity node. Since the s-velocities are
    ! imposed directly, they are evaluated at tau^n nodes



    ! Calculate primitive variables at the new level
    allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), tmp(n1,n2,n3), uvwphys(n1,n2,n3,3))

    call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, &
                       g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


    ! Before transforming velocity to the inertial frame, evaluate components at the density node
    call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'R', 'F', ig, MPI_X_COMM)
    uvw(:,:,:,1) = tmp

    call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'R', 'F', ig)
    uvw(:,:,:,2) = tmp

    call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
    uvw(:,:,:,3) = tmp


    ! Physical components of uvw
    do k=1,n3
       uvwphys(:,:,k,1) = uvw(:,:,k,1) * sqrt(g_11(:,:,1))
       uvwphys(:,:,k,2) = uvw(:,:,k,2) * sqrt(g_22(:,:,1))
       uvwphys(:,:,k,3) = uvw(:,:,k,3) * sqrt(g_33)
    enddo


    ! y Inflow/Outflow at j=0

    if (abs(bc(1))==100) then
      allocate(uRI(n1,n3), vRI(n1,n3), wRI(n1,n3))
      allocate(rhoRI(n1,n3), TRI(n1,n3))

      allocate(u(n1,n3), v(n1,n3), w(n1,n3))
      allocate(rho(n1,n3), TT(n1,n3))

      allocate(utmp(n1,n3,3))
      allocate(u_inout(n1,n3,5))


      u_inout = u0 

      ! The  *RI variables contain the imposed quantities
      rhoRI = u_inout(:,:,1)
      TRI   = u_inout(:,:,5)/u_inout(:,:,1)*gamma/(gamma-1.d0)

      utmp(:,:,1) =   u_inout(:,:,2)
      utmp(:,:,2) =   u_inout(:,:,3)
      utmp(:,:,3) =   u_inout(:,:,4)

      ! Convert to contravariant components and then to the physical components
      call vec_cart_to_cont(n1, 1, n3, utmp, g11(1:n1,1,1), g12(1:n1,1,1), &
                          g22(1:n1,1,1), g33, dydx(1:n1,1,1:4), g_33)

      do k=1,n3
      do i=1,n1
        uRI(i,k)  = sqrt(g_11(i,1,1))*utmp(i,k,1)
        vRI(i,k)  = sqrt(g_22(i,1,1))*utmp(i,k,2)
        wRI(i,k)  = sqrt(g_33)*utmp(i,k,3)
      enddo
      enddo


      ! The  * variables contain the interior quantities
      do k=1,n3
      do i=1,n1
        rho(i,k) = q(i,2,k,1)/Jac(i,2,1)
      enddo
      enddo

      TT = T(:,2,:)

      u  = uvwphys(:,2,:,1)
      v  = uvwphys(:,2,:,2)
      w  = uvwphys(:,2,:,3)


      ! v is the normal velocity - It is aligned with the inward normal by definition.
      ! Put -ve sign to align it with the outward normal
      v   = -v
      vRI = -vRI
      call RiemannInvariants(n1*n3, rhoRI, TRI, vRI, uRI, wRI, &
                                    rho,   TT,  v,   u,   w)

      ! Remove -ve sign from u
      v   = -v
      vRI = -vRI

      ! Evaluate conserved variables 
      do k=1,n3
        q(:,1,k,1) = rho(:,k)*Jac(:,1,1)
      enddo

      do k=1,n3
        utmp(:,k,1) =   u(:,k) / sqrt(g_11(:,1,1))
        utmp(:,k,2) =   v(:,k) / sqrt(g_22(:,1,1))
        utmp(:,k,3) =   w(:,k) / sqrt(g_33)
      enddo

      u = utmp(:,:,1)
      v = utmp(:,:,2)
      w = utmp(:,:,3)


      do k=1,n3
        q(:,1,k,5) = rho(:,k)*TT(:,k)/gamma + 0.5d0*rho(:,k)*(g_11(:,1,1)*u(:,k)**2 + &
                     g_22(:,1,1)*v(:,k)**2 + g_33*w(:,k)**2) 
        q(:,1,k,5) = q(:,1,k,5)*Jac(:,1,1)
      enddo

      ! Normal velocity - Evaluated at rho node - The value at the rho.v node is assumed to
      ! be the same (zeroth order interpolation).
      do k=1,n3
        q(:,1,k,3) = rho(:,k) * v(:,k) * Jac(:,1,3)  * sqrt(g_22(:,1,1)/g_22(:,1,3))
      enddo


      ! Tangential velocities - Interpolate to respective nodes
      uvw(:,1,:,1) = q(:,1,:,1) * u
      uvw(:,1,:,3) = q(:,1,:,1) * w
      call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'L', 'F', ig, MPI_X_COMM)
      do k=1,n3
      do i=1,n1
        q(i,1,k,2) = tmp(i,1,k)
      enddo
      enddo

      call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'L', ig, MPI_Z_COMM)
      if (n3 == 1) tmp = 0.d0

      do k=1,n3
      do i=1,n1
        q(i,1,k,4) = tmp(i,1,k)
      enddo
      enddo

      deallocate(utmp)
      deallocate(u_inout)

      deallocate(rho, TT)
      deallocate(u, v, w)

      deallocate(rhoRI, TRI)
      deallocate(uRI, vRI, wRI)

    endif


    ! y Outflow at j=Ny

    if (abs(bc(2))==100) then
      allocate(uRI(n1,n3), vRI(n1,n3), wRI(n1,n3))
      allocate(rhoRI(n1,n3), TRI(n1,n3))

      allocate(u(n1,n3), v(n1,n3), w(n1,n3))
      allocate(rho(n1,n3), TT(n1,n3))

      allocate(utmp(n1,n3,3))

      ! The  *RI variables contain the imposed quantities
      rhoRI = uN(:,:,1)
      TRI   = uN(:,:,5)/uN(:,:,1)*gamma/(gamma-1.d0)

      utmp(:,:,1) =   uN(:,:,2)
      utmp(:,:,2) =   uN(:,:,3)
      utmp(:,:,3) =   uN(:,:,4)

      ! Convert to contravariant components and then to the physical components
      call vec_cart_to_cont(n1, 1, n3, utmp, g11(1:n1,n2,1), g12(1:n1,n2,1), &
                          g22(1:n1,n2,1), g33, dydx(1:n1,n2,1:4), g_33)

      do k=1,n3
      do i=1,n1
        uRI(i,k)  = sqrt(g_11(i,n2,1))*utmp(i,k,1)
        vRI(i,k)  = sqrt(g_22(i,n2,1))*utmp(i,k,2)
        wRI(i,k)  = sqrt(g_33)*utmp(i,k,3)
      enddo
      enddo


      ! The  * variables contain the interior quantities
      do k=1,n3
      do i=1,n1
        rho(i,k) = q(i,n2-1,k,1)/Jac(i,n2-1,1)
      enddo
      enddo

      TT = T(:,n2-1,:)

      u  = uvwphys(:,n2-1,:,1)
      v  = uvwphys(:,n2-1,:,2)
      w  = uvwphys(:,n2-1,:,3)


      ! v is the normal velocity - It is aligned with the outward normal by definition.
      call RiemannInvariants(n1*n3, rhoRI, TRI, vRI, uRI, wRI, &
                                    rho,   TT,  v,   u,   w)

      do k=1,n3
        q(:,n2,k,1) = rho(:,k)*Jac(:,n2,1)
      enddo

      ! Transform velocities from inertial to non-inertial frame
      do k=1,n3
        utmp(:,k,1) =   u(:,k) / sqrt(g_11(:,n2,1))
        utmp(:,k,2) =   v(:,k) / sqrt(g_22(:,n2,1))
        utmp(:,k,3) =   w(:,k) / sqrt(g_33)
      enddo

      u = utmp(:,:,1)
      v = utmp(:,:,2)
      w = utmp(:,:,3)

      do k=1,n3
        q(:,n2,k,5) = rho(:,k)*TT(:,k)/gamma + 0.5d0*rho(:,k)*(g_11(:,n2,1)*u(:,k)**2 + &
                     g_22(:,n2,1)*v(:,k)**2 + g_33*w(:,k)**2) 
        q(:,n2,k,5) = q(:,n2,k,5)*Jac(:,n2,1)
      enddo

      ! Normal velocity - Evaluated at rho node - The value at the rho.v node is assumed to
      ! be the same (zeroth order interpolation).
      do k=1,n3
        q(:,n2,k,3) = rho(:,k) * v(:,k) * Jac(:,n2,3)  * sqrt(g_22(:,n2,1)/g_22(:,n2,3))
        !uvw(:,n2,k,2) = q(:,n2,k,1) * v(:,k)
        !q(:,n2,k,3) = (uvw(:,n2,k,2) - (bzeroL*q(:,n2-1,k,3) + czeroL*q(:,n2-2,k,3) + &
        !                              dzeroL*q(:,n2-3,k,3) + ezeroL*q(:,n2-4,k,3))  ) / azeroL
      enddo

      ! Tangential velocities - Interpolate to respective nodes
      uvw(:,n2,:,1) = q(:,n2,:,1) * u
      uvw(:,n2,:,3) = q(:,n2,:,1) * w
      call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'L', 'F', ig, MPI_X_COMM)
      do k=1,n3
      do i=1,n1
        q(i,n2,k,2) = tmp(i,n2,k)
      enddo
      enddo

      call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'L', ig, MPI_Z_COMM)
      if( n3 == 1) tmp = 0.d0

      do k=1,n3
      do i=1,n1
        q(i,n2,k,4) = tmp(i,n2,k)
      enddo
      enddo

      deallocate(utmp)

      deallocate(rho, TT)
      deallocate(u, v, w)

      deallocate(rhoRI, TRI)
      deallocate(uRI, vRI, wRI)

    endif



    deallocate(p, T, uvw, tmp, uvwphys)

return
end subroutine RiemannBCy



!=====================================================================
subroutine RiemannInvariants(lot, rhoim, Tim, unim, ut1im, ut2im, &
                                  rho,   T,   un,   ut1,   ut2)
! --------------------------------------------------------------------
! Calculates the Riemann invariants and applies boundary
! conditions based on the sign of the velocity.  Outputs are the
! primitive variables.
! Input velocity should be such that the normal velocity points
! outward.  The tangential velocities are used as is.
! The interior variables rho,T,un,ut1,ut2 are replace with the primitive
! variables from boundary conditions.
! --------------------------------------------------------------------

    use refsandpar_mod
    implicit none

    integer   :: lot
    real, dimension(lot)   :: rhoim, Tim         ! Imposed density and temperature
    real, dimension(lot)   :: unim, ut1im, ut2im ! Imposed normal and tangential velocities

    real, dimension(lot)   :: rho, T             ! Interior density and temperature
    real, dimension(lot)   :: un, ut1, ut2       ! Interior normal and tangential velocities

    real, allocatable      :: R1(:), R2(:), prhogamma(:), c(:)
    integer                :: i

    allocate(R1(lot), R2(lot), prhogamma(lot), c(lot))

    do i=1,lot
      if (unim(i)<0) then   ! Inflow condition
        ! Incoming Riemann invariant
        R1(i) = -unim(i) + 2. * sqrt(Tim(i)*(gamma-1.d0)) / (gamma-1.)
        ! Outgoing Riemann invariant
        R2(i) = -un(i)   - 2. * sqrt(T(i)*(gamma-1.d0)) / (gamma-1.)
        ! Isentropic condition (incoming)
        prhogamma(i) = ((gamma-1.d0)/gamma) * Tim(i) / rhoim(i)**(gamma-1.)

      else    ! Outflow condition

        ! Outgoing Riemann invariant
        R1(i) = un(i)   + 2. * sqrt(T(i)*(gamma-1.d0)) / (gamma-1.)
        ! Incoming Riemann invariant
        R2(i) = unim(i) - 2. * sqrt(Tim(i)*(gamma-1.d0)) / (gamma-1.)
        ! Isentropic condition (outgoing)
        prhogamma(i) = ((gamma-1.d0)/gamma) * T(i) / (rho(i))**(gamma-1.)

      endif
    enddo

    ! Reconstruct primitive variables from Riemann invariants
    un  = 0.5*(R1+R2)
    ut1 = ut1im
    ut2 = ut2im

    ! Assign appropriate sign to normal velocity
    do i=1,lot
        if (unim(i) < 0) un(i) = -un(i)   ! Inflow condition
    enddo

    c   = 0.25d0*(R1-R2)*(gamma-1.d0)
    rho =  (c**2/prhogamma/gamma) **(1./(gamma-1.d0))
    T   = c**2/(gamma-1.d0)


    deallocate(R1, R2, prhogamma, c)

return
end subroutine RiemannInvariants





!=====================================================================
!> @brief Supersonic inflow (xbc = 200): imposes rho, velocity and pressure of the stored inflow column at i = 1.
!! @see bc_x
subroutine supersonicInflowBCx(ig, n1, n2, n3, q, u0, uN, bc, &
           g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx)
! --------------------------------------------------------------------
! Supersonic inflow condition 
! is simple imposition of the inflow variables (rho, u1, u2, u3, and P)
! at the density nodes.
!
! R. Bhaskaran
! May 11th, 2009
! --------------------------------------------------------------------


      use mpicomms_mod
      use intcoeffs_mod
      use refsandpar_mod

      implicit none

      ! Procedure Variables
      integer                     :: ig, n1, n2, n3
      real, dimension(n1,n2,n3,5) :: q
      real, dimension(n2,n3,5)    :: u0, uN
      integer, dimension(2)       :: bc

      real, dimension(n1,n2,4)    :: g11, g22, g12
      real                        :: g33
      real, dimension(n1,n2,4)    :: g_11, g_22, g_12
      real                        :: g_33
      real, dimension(n1,n2,4)    :: Jac, dydx


      ! Local Variables
      integer                     :: i, j, k, l
      real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), tmp(:,:,:)
      real, allocatable           :: u(:,:), v(:,:), w(:,:)
      real, allocatable           :: utmp(:,:,:), u_inflow(:,:,:)



      ! Calculate primitive variables
      allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), tmp(n1,n2,n3))

      call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, &
                         g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


      ! Evaluate velocities at the density nodes
      call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'R', 'F', ig, MPI_X_COMM)
      uvw(:,:,:,1) = tmp

      call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'R', 'F', ig)
      uvw(:,:,:,2) = tmp

      call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
      uvw(:,:,:,3) = tmp


      ! x supersonic Inflow BC at i = 1
      if(bc(1) == 200) then

         allocate(u_inflow(n2,n3,5))
         allocate(u(n2,n3), v(n2,n3), w(n2,n3))

         ! The variables to be imposed
         u_inflow = u0 ! + inflow disturbances, if any

         ! Evaluate conserved variables
         if(my_col == 0) then
            do k = 1, n3
               q(1,:,k,1) = u_inflow(:,k,1)*Jac(1,:,1)
               
               u(:,k) = u_inflow(:,k,2)/sqrt(g_11(1,:,1))
               v(:,k) = u_inflow(:,k,3)/sqrt(g_22(1,:,1))
               w(:,k) = u_inflow(:,k,4)/sqrt(g_33)

               q(1,:,k,5) = u_inflow(:,k,5)/(gamma-1.d0) + 0.5d0*u_inflow(:,k,1)*(g_11(1,:,1)*u(:,k)**2 + &
                            g_22(1,:,1)*v(:,k)**2 + g_33*w(:,k)**2)
               q(1,:,k,5) = q(1,:,k,5)*Jac(1,:,1)

               ! Normal velocity -- Evaluated at rho node - The value at the rho.u node is assumed to
               ! be the same (zeroth order interpolation).
               q(1,:,k,2) = u_inflow(:,k,1)*u(:,k)*Jac(1,:,2)*sqrt(g_11(1,:,1)/g_11(1,:,2))
            enddo
         endif

         ! Tangential velocities -- Interpolate to respective nodes
         uvw(1,:,:,2) = q(1,:,:,1) * v
         uvw(1,:,:,3) = q(1,:,:,1) * w
         call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'L', 'F', ig)

         if(my_col == 0) then
            do k=1,n3
            do j=1,n2
               q(1,j,k,3) = tmp(1,j,k)
            enddo
            enddo
         endif

         call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'L', ig, MPI_Z_COMM)
         if (n3 == 1) tmp = 0.d0

         if(my_col == 0) then
            do k=1,n3
            do j=1,n2
              q(1,j,k,4) = tmp(1,j,k)
            enddo
            enddo
         endif

         deallocate(u_inflow)
         deallocate(u, v, w)

      endif


      deallocate(p, T, uvw, tmp)

return
end subroutine supersonicInflowBCx


!=====================================================================
!> @brief Supersonic outflow (xbc = 400): zeroth-order extrapolation of q at i = N.
!! @see bc_x
subroutine supersonicOutflowBCx(ig, n1, n2, n3, q, bc, g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx)
! --------------------------------------------------------------------

  use mpicomms_mod
  use intcoeffs_mod
  use refsandpar_mod

  implicit none
  integer                     :: ig, n1, n2, n3, i, j, k, l
  real, dimension(n1,n2,n3,5) :: q

  integer, dimension(2)       :: bc

  real, dimension(n1,n2,4)    :: g11, g22, g12
  real                        :: g33
  real, dimension(n1,n2,4)    :: g_11, g_22, g_12
  real                        :: g_33
  real, dimension(n1,n2,4)    :: Jac, dydx

  ! Riemann boundary condition variables
  real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), tmp(:,:,:)
  real, allocatable           :: uvwphys(:,:,:,:)

  real, allocatable           :: u(:,:), v(:,:), w(:,:), rho(:,:), TT(:,:)

  real, allocatable           :: utmp(:,:,:)



  if (abs(bc(2))==400) then

  !  Evaluate conserved variables
    if(my_col == px-1) then
      do k = 1, n3
    
          q(n1,:,k,1) = q(n1-1,:,k,1)
          q(n1,:,k,2) = q(n1-1,:,k,2)
          q(n1,:,k,3) = q(n1-1,:,k,3)
          q(n1,:,k,4) = q(n1-1,:,k,4)
          q(n1,:,k,5) = q(n1-1,:,k,5)
          
      enddo
    endif

  end if

return

end subroutine supersonicOutflowBCx


