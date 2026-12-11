!> @file lhs.f90
!! @brief Implicit operator: approximate factorization in z, x (diagonalized, scalar pentadiagonal) and y (block pentadiagonal with viscous and source Jacobians, wall conditions).
!! @see time_implicit


!=======================================================================
!> @brief Approximate-factorization solve: z sweep, x sweep (diagonalized), y sweep (block pentadiagonal), with inflow / wall conditions.
!! @see time_af
subroutine implicitsolve(ig, n1, n2, n3, q, dq, muArt_b, dtime, beta, dxyz, &
                         g11, g22, g12, g33, g_11, g_22, g_12, g_33, Jac, dydx, &
                         c111, c112, c122, c211, c212, c222, u0, uN, xbc, ybc, xbdry, ybdry, zbdry, otime)

    use mpicomms_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use refsandpar_mod
    use constants_mod
    use runmode_mod
    use lhsreuse_mod
    implicit none

    integer                     :: ig, n1, n2, n3
    real                        :: dtime, beta

    real, dimension(n1,n2,n3,5) :: q, dq
    real, dimension(n1,n2,n3)   :: muArt_b
    real, dimension(3)          :: dxyz
 
    real, dimension(n1,n2)      :: g11, g22, g12, g_11, g_22, g_12, Jac, dydx
    real                        :: g33, g_33

    real, dimension(n1,n2)      :: c111, c112, c122
    real, dimension(n1,n2)      :: c211, c212, c222

    integer, dimension(2)       :: xbc, ybc
    real, dimension(n2,n3,5)    :: u0, uN
    real, dimension(n1)         :: xbdry
    real, dimension(n1)         :: ybdry
    real, dimension(n3)         :: zbdry

    real                        :: otime

    real, dimension(n1,n3)      :: vwall

    real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), uvwint(:,:,:,:)
    real, allocatable           :: rho(:,:,:), c(:,:,:)
    real, allocatable           :: vcov(:,:,:,:), vcont(:,:,:,:), q2(:,:,:)
    real, allocatable           :: rhs(:,:,:,:), rhsbc(:,:,:,:), rhstmp(:,:,:,:)
    real, allocatable           :: tmp1(:,:,:), tmp2(:,:,:), viscoeff1(:,:,:), viscoeff2(:,:,:)
    real, allocatable           :: viscoeff1_b(:,:,:), viscoeff2_b(:,:,:)
    real, allocatable           :: qin(:,:,:), qintmp(:,:,:)

    integer                     :: i, j, k, l, m, info
    real                        :: fac
    logical                     :: reuse, store



    allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), uvwint(n1,n2,n3,9))
    allocate(rhsbc(n1,n3,5,2))
    allocate(rho(n1,n2,n3), vcov(n1,n2,n3,3), vcont(n1,n2,n3,3), q2(n1,n2,n3))
    allocate(c(n1,n2,n3))
    allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), viscoeff1(n1,n2,n3), viscoeff2(n1,n2,n3))
    allocate(viscoeff1_b(n1,n2,n3), viscoeff2_b(n1,n2,n3))


    ! Find the primitive variables
    call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:), g_22(:,:), g_12(:,:), g_33, ig)

    ! Reuse of the operator of the first sub-iteration (lhsreuse.f90): with
    ! reuse, the state below is only needed for the supersonic-inflow
    ! residual; the operator uses the stored state.
    lhs_ig = ig
    reuse  = lhs_reuse_mode() == 1 .and. lhs_reuse_now
    store  = lhs_reuse_mode() > 0 .and. .not. reuse
    if (lhs_reuse_mode() > 0) call lhs_grid(ig)

    if (.not. reuse .or. xbc(1) == 200) then

    ! Interoplate velocity field in the three directions
    call velint(n1, n2, n3, uvw, uvwint, ig)

    do k=1,n3
    do j=1,n2
    do i=1,n1
        rho(i,j,k)   = q(i,j,k,1)/Jac(i,j)
        c(i,j,k)     = gamma*p(i,j,k)/q(i,j,k,1)
        c(i,j,k)     = sqrt(c(i,j,k))

        ! Contravariant velocities 
        vcont(i,j,k,1) = uvwint(i,j,k,1) 
        vcont(i,j,k,2) = uvwint(i,j,k,5) 
        vcont(i,j,k,3) = uvwint(i,j,k,9) 

        ! Covariant velocities 
        vcov(i,j,k,1) = vcont(i,j,k,1)*g_11(i,j)
        vcov(i,j,k,2) = vcont(i,j,k,2)*g_22(i,j)
        vcov(i,j,k,3) = vcont(i,j,k,3)*g_33

        ! Velocity magnitude
        q2(i,j,k) = g_11(i,j)*vcont(i,j,k,1)**2 + g_22(i,j)*vcont(i,j,k,2)**2 + g_33*vcont(i,j,k,3)**2
    enddo
    enddo
    enddo

    if (store) then
        lhs_st(ig)%rho   = rho
        lhs_st(ig)%c     = c
        lhs_st(ig)%q2    = q2
        lhs_st(ig)%vcont = vcont
    endif

    endif

    if (reuse .and. xbc(1) /= 200) call use_stored_state()

    ! Now calculate the values of the conserved variables and their derivatives
    ! at the boundary.  These are needed for enforcing the boundary coniditions
    ! (in the y-direction)

    ! Now interpolate u and w to the boundary point
    ! This part is to be used if rho.u=rho.v=rho.w=0 is applied on the wall
    call xint(n1, n2, n3, q(:,:,:,2), tmp1, 'R', 'F', ig, MPI_X_COMM)
    call yint(n1, n2, n3, tmp1, uvw(:,:,:,1), 'L', 'F', ig)

    call zint(n1, n2, n3, q(:,:,:,4), uvw(:,:,:,2), 'R', ig, MPI_Z_COMM)
    call yint(n1, n2, n3, uvw(:,:,:,2), uvw(:,:,:,3), 'L', 'F', ig)


    ! Assign v at the wall (suction/blowing velocity)
    ! call suctionBlowing(n1, n3, xbdry, ybdry, zbdry, vwall, g_22(:,1))    
    vwall = 0.0d0
  
    ! If rho.v is specified at the wall
    call yint(n1, n2, n3, q(:,:,:,1), tmp1, 'L', 'F', ig)
    vwall = vwall * tmp1(:,1,:)

    allocate(qin(n2,n3,6))
    qin = 0.d0

    ! Inflow boundary reference conditions
    do k = 1, n3
    do j = 1, n2
       qin(j,k,1) = u0(j,k,1)
       qin(j,k,2) = u0(j,k,2)/sqrt(g_11(1,j))
       qin(j,k,3) = u0(j,k,3)/sqrt(g_22(1,j))
       qin(j,k,4) = u0(j,k,4)/sqrt(g_33)
       qin(j,k,5) = u0(j,k,5)
       qin(j,k,6) = gamma*u0(j,k,5)/u0(j,k,1)
       qin(j,k,6) = sqrt(qin(j,k,6))
    enddo
    enddo


    ! Now interpolate T to the boundary point
    if(wallBC=='isothermal') call yint(n1, n2, n3, T, tmp1, 'L', 'F', ig)
    if(wallBC=='adiabatic') call yder(n1, n2, n3, T, tmp1, 'L', 'F', ig, dxyz(2))

    ! Assign value of conserved variables at top and bottom boundaries
    do k=1,n3
    do i=1,n1
        rhsbc(i,k,1,1) = zero
        rhsbc(i,k,2,1) = uvw(i,1,k,1)

        ! If rho.v=0 is imposed
        rhsbc(i,k,3,1) = q(i,1,k,3) - vwall(i,k)

        rhsbc(i,k,4,1) = uvw(i,1,k,3)
        rhsbc(i,k,5,1) = tmp1(i,1,k)

        rhsbc(i,k,1,2) = zero
        rhsbc(i,k,2,2) = uvw(i,n2,k,1)
        rhsbc(i,k,3,2) = q(i,n2,k,3)
        rhsbc(i,k,4,2) = uvw(i,n2,k,3)
        rhsbc(i,k,5,2) = tmp1(i,n2,k)
    enddo
    enddo

    ! The viscous coefficients only enter the y matrices, which are reused
    if (.not. reuse) then

    ! Calculate the coefficient of the viscous Jacobian (J mu g^22/Re),2 = J g^22 \partial{mu/Re}/\partial{x^2}
    !tmp1 = Reinv*((gamma-1.d0)*T)**mu_const ! Power law
    tmp1 = Reinv*((((gamma - 1.0d0)*T)**(3.0d0/2.0d0))*((1.0d0 + mu_const)/((gamma - 1.0d0)*T + mu_const)))   ! Sutherland's Law
    do k = 1, n3
       viscoeff2(1:n1,1:n2,k) = tmp1(1:n1,1:n2,k)*g22(1:n1,1:n2)
    enddo
    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)
    call yder(n1, n2, n3, tmp2, tmp1, 'R', 'F', ig, dxyz(2))
    do k = 1, n3
       viscoeff1(1:n1,1:n2,k) = tmp1(1:n1,1:n2,k)*g22(1:n1,1:n2)
    enddo

    ! Artificial bulk viscosity for shock capturing
    tmp1 = muArt_b
    do k = 1, n3
       viscoeff2_b(1:n1,1:n2,k) = tmp1(1:n1,1:n2,k)*g22(1:n1,1:n2)
    enddo
    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)
    call yder(n1, n2, n3, tmp2, tmp1, 'R', 'F', ig, dxyz(2))
    do k = 1, n3
       viscoeff1_b(1:n1,1:n2,k) = tmp1(1:n1,1:n2,k)*g22(1:n1,1:n2)
    enddo


    endif

    allocate(rhs(n1,n2,n3,5))
    rhs = dq(:,1:n2,:,:)

    ! Form the rhs for supersonic inflow -- all five conserved quantities 
    ! are set to free-stream values. -- R. Bhaskaran
    if(xbc(1) == 200) then
       allocate(qintmp(n2,n3,5))

       do k = 1, n3
       do j = 1, n2
          qintmp(j,k,1) = Jac(1,j) * (qin(j,k,1) - rho(1,j,k))
          qintmp(j,k,2) = Jac(1,j) * (qin(j,k,1)*qin(j,k,2) - rho(1,j,k)*vcont(1,j,k,1))
          qintmp(j,k,3) = Jac(1,j) * (qin(j,k,1)*qin(j,k,3) - rho(1,j,k)*vcont(1,j,k,2))
          qintmp(j,k,4) = Jac(1,j) * (qin(j,k,1)*qin(j,k,4) - rho(1,j,k)*vcont(1,j,k,3))
          qintmp(j,k,5) = Jac(1,j) * (qin(j,k,5)/(gamma-1.d0) + 0.5d0*qin(j,k,1)*(g_11(1,j)*qin(j,k,2)**2 + &
                        g_22(1,j)*qin(j,k,3)**2 + g_33*qin(j,k,4)**2) - &
                        ( c(1,j,k)**2*rho(1,j,k)/gamma/(gamma-1.d0) + 0.5d0*rho(1,j,k)*q2(1,j,k) ))
       enddo
       enddo

       ! the residual above uses the current state, the transform the operator's
       if (reuse) call use_stored_state()
       call Txinv_transform(1, n2, n3, qintmp, rho(1,:,:), vcont(1,:,:,:), c(1,:,:), &
                            q2(1,:,:), g_11(1,:), g_22(1,:), g_33)

       qin(:,:,1:5) = qintmp(:,:,1:5)

       deallocate(qintmp)
    endif


    ! Diagonalize and invert the z-direction implicit matrix
    if(n3 > 1) then
       call Tzinv_transform(n1, n2, n3, rhs, rho, vcont, c, q2, g_11, g_22, g_33)
       fac = dtime*beta/dxyz(3)
       call zADIsweep(n1, n2, n3, rhs, rho, vcont(:,:,:,3), c, g33, fac)

       ! Diagonalize and invert the x-direction implicit matrix
       call Ninv_transform(n1, n2, n3, rhs, g_11, g_33)
       fac = dtime*beta/dxyz(1)
       call xADIsweep(n1, n2, n3, rhs, rho, vcont(:,:,:,1), vcont(:,:,:,2), vcont(:,:,:,3), c, g11, Jac, fac, xbc, qin)
       call Tx_transform(n1, n2, n3, rhs,  rho, vcont, c, q2, g11, g_11, g_22, g_33)
    else
       ! Diagonalize and invert the x-direction implicit matrix
       call Txinv_transform(n1, n2, n3, rhs,  rho, vcont, c, q2, g_11, g_22, g_33)
       fac = dtime*beta/dxyz(1)
       call xADIsweep(n1, n2, n3, rhs, rho, vcont(:,:,:,1), vcont(:,:,:,2), vcont(:,:,:,3), c, g11, Jac, fac, xbc, qin)
       call Tx_transform(n1, n2, n3, rhs,  rho, vcont, c, q2, g11, g_11, g_22, g_33)
    endif

    if(xbc(1) >= 100) then
       if(my_col == 0) then
          dq(1,:,:,:) = rhs(1,:,:,:)
       endif
    endif

    ! Invert the y-direction implicit matrix
    fac = dtime*beta
    call yADIsweep(n1, n2, n3, rhs, rho, T(1:n1,1:n2,1:n3), vcont, vcov, c, q2, &
                   g11, g22, g_11, g_22, g_33, Jac, c111, c112, c122, c211, c212, c222, &
                   viscoeff1, viscoeff2, viscoeff1_b, viscoeff2_b, ybc, rhsbc, fac, dxyz(2))


    if(xbc(1) >= 100) then
       if(my_col ==0 ) then
          dq(2:n1,:,:,:) = rhs(2:n1,:,:,:)
       else
          dq(:,:,:,:) = rhs(:,:,:,:)
       endif
    else
       dq(:,:,:,:) = rhs(:,:,:,:)
    endif


    deallocate(tmp1, tmp2, viscoeff1, viscoeff2)
    deallocate(viscoeff1_b, viscoeff2_b)
    deallocate(rho, vcont, vcov, q2)
    deallocate(c)
    deallocate(rhs)
    deallocate(rhsbc)
    deallocate(qin)
    deallocate(p, T, uvw, uvwint)

return

contains

    !> Operator state of the first sub-iteration (IMPADENS_LHS_REUSE=1)
    subroutine use_stored_state()
        rho   = lhs_st(ig)%rho
        c     = lhs_st(ig)%c
        q2    = lhs_st(ig)%q2
        vcont = lhs_st(ig)%vcont
    end subroutine use_stored_state

end subroutine implicitsolve


!=======================================================================
!> @brief Scalar pentadiagonal solves along xi^1 for each characteristic variable, with the compact implicit operator and inflow / PNS boundary rows.
!! @see time_diag
subroutine xADIsweep(n1, n2, n3, rhs, rho, u, v, w, c, g, Jac, fac, bcflag, qin)
    use refsandpar_mod
    use constants_mod
    use mpicomms_mod
    implicit none 

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: rhs
    real, dimension(n1,n2,n3)   :: rho, u, v, w, c
    real, dimension(n1,n2)      :: g, Jac
    real, dimension(n2,n3,6)    :: qin
    real                        :: fac, eswitch
    integer, dimension(2)       :: bcflag
    integer                     :: i, j, k, l, n23, jb
    ! j-block of the (j,k,i)-ordered coefficient arrays: the stores go through
    ! whole cache lines instead of one element per line; every element is
    ! computed by the same expression as before
    integer, parameter          :: JBLK = 8

    real                        :: dp, drho, du
      
    real, allocatable :: xsubsub(:,:,:), xsub(:,:,:), xdiag(:,:,:), &
                         xsup(:,:,:), xsupsup(:,:,:), bvec(:,:,:)

    real, allocatable :: gc(:,:,:)

    real, allocatable :: ul(:,:,:), ur(:,:,:), gcl(:,:,:), gcr(:,:,:), uctmp(:,:,:), g11l(:,:,:), g11r(:,:,:)
    real, allocatable :: rl(:,:,:), rr(:,:,:), rtmp(:,:,:)

    real :: lhsalfa, lhsp, lhsq
    logical :: isInteriorProcessor, xperiodic


    isInteriorProcessor = .false.
    xperiodic = .false.

    if ((my_col > 0).and.(my_col < px-1)) then
        isInteriorProcessor = .true.
    elseif(bcflag(1) == -200) then
        isInteriorProcessor = .true.
        xperiodic = .true. ! bcflag = -200 is the periodic case
    endif


    n23 = n2*n3

    allocate(gc(n1,n2,n3))
    allocate(rl(n2,n3,5), rr(n2,n3,5))
    allocate(rtmp(n2,n3,5))
    allocate(ul(2,n2,n3), ur(2,n2,n3), gcl(2,n2,n3), gcr(2,n2,n3))
    allocate(uctmp(2,n2,n3))

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
       gc(i,j,k) = sqrt(g(i,j))*c(i,j,k)
    enddo
    enddo
    enddo

    uctmp = u(1:2,:,:)
    call MPI_SENDRECV(uctmp(1,1,1), 2*n23, MPI_REAL8, dest_left_x, 12, &
                      ur(1,1,1), 2*n23, MPI_REAL8, source_left_x, &
                      12, MPI_XZ_COMM, status, ierr)

    uctmp = u(n1-1:n1,:,:)
    call MPI_SENDRECV(uctmp(1,1,1), 2*n23, MPI_REAL8, dest_right_x, 13, &
                      ul(1,1,1), 2*n23, MPI_REAL8, source_right_x, &
                      13, MPI_XZ_COMM, status, ierr)
 
    uctmp = gc(1:2,:,:)
    call MPI_SENDRECV(uctmp(1,1,1), 2*n23, MPI_REAL8, dest_left_x, 14, &
                      gcr(1,1,1), 2*n23, MPI_REAL8, source_left_x, &
                      14, MPI_XZ_COMM, status, ierr)

    uctmp = gc(n1-1:n1,:,:)
    call MPI_SENDRECV(uctmp(1,1,1), 2*n23, MPI_REAL8, dest_right_x, 15, &
                      gcl(1,1,1), 2*n23, MPI_REAL8, source_right_x, &
                      15, MPI_XZ_COMM, status, ierr)

    rtmp = rhs(1,:,:,:)
    call MPI_SENDRECV(rtmp(1,1,1), 5*n23, MPI_REAL8, dest_left_x, 16, &
                      rr(1,1,1), 5*n23, MPI_REAL8, source_left_x, &
                      16, MPI_XZ_COMM, status, ierr)

    rtmp = rhs(n1,:,:,:)
    call MPI_SENDRECV(rtmp(1,1,1), 5*n23, MPI_REAL8, dest_right_x, 17, &
                      rl(1,1,1), 5*n23, MPI_REAL8, source_right_x, &
                      17, MPI_XZ_COMM, status, ierr)
 


    allocate(xsubsub(n2,n3,n1), xsub(n2,n3,n1), xdiag(n2,n3,n1), xsup(n2,n3,n1), xsupsup(n2,n3,n1))
    allocate(bvec(n2,n3,n1))

    ! Solve the five equations
    do l=1,5

        if (l == 1) eswitch = zero
        if (l == 2) eswitch = zero
        if (l == 3) eswitch = zero
        if (l == 4) eswitch = one
        if (l == 5) eswitch = -one
    
        ! xdiag is only set by the boundary closures, so it is reset to one for
        ! every variable. On interior ranks every point of the four off-diagonals
        ! and of bvec is written below; on boundary ranks only the first and the
        ! last three i-planes are partly written (boundary closures), so only
        ! those planes are reset to zero. Tiny blocks keep the full reset.
        xdiag = one
        if (isInteriorProcessor .and. n1 >= 7) then
            continue
        elseif (n1 >= 7) then
            do i = 1, n1
                if (i > 3 .and. i < n1-2) cycle
                xsubsub(:,:,i) = zero
                xsub(:,:,i)    = zero
                xsup(:,:,i)    = zero
                xsupsup(:,:,i) = zero
                bvec(:,:,i)    = zero
            enddo
        else
            xsubsub  = zero
            xsub     = zero
            xsup     = zero
            xsupsup  = zero
            bvec     = zero
        endif

    
        
        if (isInteriorProcessor) then
           lhsalfa = 1.d0/3.d0
           lhsp    = 28.d0/36.d0
           lhsq    = 1.d0/36.d0
   
           ! The left processor-boundary points
           do k=1,n3
           do j=1,n2
               i=1
               xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
               xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
               xsub(j,k,i)    = lhsalfa - lhsp*fac*(ul(2,j,k)+eswitch*gcl(2,j,k))
               xsubsub(j,k,i) = -lhsq*fac*(ul(1,j,k)+eswitch*gcl(1,j,k))
               bvec(j,k,i)    = lhsalfa*rl(j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
   
               i=2
               xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
               xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
               xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
               xsubsub(j,k,i) = -lhsq*fac*(ul(2,j,k)+eswitch*gcl(2,j,k))
               bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
           enddo
           enddo
   
           ! The interior points
           do k=1,n3
           do jb=1,n2,JBLK
           do i=3,n1-2
           do j=jb,min(jb+JBLK-1,n2)
               xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
               xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
               xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
               xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
               bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
           enddo
           enddo
           enddo
           enddo
   
           ! The right processor-boundary points
           do k=1,n3
           do j=1,n2
               i = n1-1
               xsupsup(j,k,i) = lhsq*fac*(ur(1,j,k)+eswitch*gcr(1,j,k))
               xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
               xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
               xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
               bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
   
               i = n1
               xsupsup(j,k,i) = lhsq*fac*(ur(2,j,k)+eswitch*gcr(2,j,k))
               xsup(j,k,i)    = lhsalfa + lhsp*fac*(ur(1,j,k)+eswitch*gcr(1,j,k))
               xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
               xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
               bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rr(j,k,l)
           enddo
           enddo

        else

           ! =================================================================== !
           !!!!!!!  WARNING: non-periodic xADISWEEP implementation not tested  !!!
           ! =================================================================== !

           ! The left-most processor
           if (my_col == 0) then

               ! The first grid point - Apply boundary conditions
   
               select case(bcflag(1))
   
               case(300)                ! bcflag = 300 ==> PNS Outflow BC
                   do k=1,n3
                   do j=1,n2
                       ! The last point
                       xdiag(j,k,1)   = one-1.5d0*fac*(u(1,j,k)+eswitch*gc(1,j,k))
                       xsup(j,k,1)    = two*fac*(u(2,j,k)+eswitch*gc(2,j,k))
                       xsupsup(j,k,1) = -half*fac*(u(3,j,k)+eswitch*gc(3,j,k))
                       bvec(j,k,1)    =  rhs(1,j,k,l)
                   enddo
                   enddo
   
               case(200)                ! bcflag = 200 ==> Supersonic inflow BC
                   do k=1,n3
                   do j=1,n2
                       bvec(j,k,1)    = qin(j,k,l)
                   enddo
                   enddo
   
               case(100)                 ! bcflag = 100 ==> Inflow BC (Riemann invariants)
                   if (l==1) then
                       do k=1,n3
                       do j=1,n2
                           bvec(j,k,1) = Jac(1,j)*rho(1,j,k)**gamma/(c(1,j,k)**2)*( &
                                         c(1,j,k)**2/gamma/rho(1,j,k)**(gamma-one) - &
                                         qin(j,k,5)/qin(j,k,1)**gamma)
                       enddo
                       enddo
                   endif
                   if (l==2) then
                       do k=1,n3
                       do j=1,n2
                           bvec(j,k,1) = Jac(1,j)*(qin(j,k,4) - w(1,j,k))
                       enddo
                       enddo
                   endif
                   if (l==3) then
                       do k=1,n3
                       do j=1,n2
                           bvec(j,k,1) = Jac(1,j)*(v(1,j,k) - qin(j,k,3))
                       enddo
                       enddo
                   endif
                   if (l==4) then
                       do k=1,n3
                       do j=1,n2
                           bvec(j,k,1) = Jac(1,j)/dsqrt(2.d0)*(qin(j,k,2)+2.d0*qin(j,k,6)/(gamma-one) - &
                                         u(1,j,k)-2.d0*c(1,j,k)/(gamma-1.d0) + rho(1,j,k)**(gamma-one)* &
                                         (c(1,j,k)**2/gamma/rho(1,j,k)**(gamma-one) - &
                                         qin(j,k,5)/qin(j,k,1)**gamma))
                       enddo
                       enddo
                   endif
                   if (l==5) then
                       do k=1,n3
                       do j=1,n2
                           xsup(j,k,1) = -1.d0
                           bvec(j,k,1) = Jac(1,j)/dsqrt(2.d0)*(u(1,j,k)-2.d0*c(1,j,k)/(gamma-one)-&
                                     u(2,j,k)+2.d0*c(2,j,k)/(gamma-one))
                       enddo
                       enddo
                   endif
   
               end select
   
               ! The second grid point
               lhsalfa = 0.25d0
               lhsp    = 0.75d0
               lhsq    = zero
               do k=1,n3
               do j=1,n2
                   xsup(j,k,2)    = lhsalfa+lhsp*fac*(u(3,j,k)+eswitch*gc(3,j,k))
                   xsub(j,k,2)    = lhsalfa-lhsp*fac*(u(1,j,k)+eswitch*gc(1,j,k))
                   bvec(j,k,2)    = lhsalfa*rhs(1,j,k,l) + rhs(2,j,k,l) + lhsalfa*rhs(3,j,k,l)
               enddo
               enddo
   
               ! The third grid point
               lhsalfa = 37.d0/112.d0
               lhsp    = 87.d0/112.d0
               lhsq    = 3.d0/112.d0
               do k=1,n3
               do j=1,n2
                   xsupsup(j,k,3) = lhsq*fac*(u(5,j,k)+eswitch*gc(5,j,k))
                   xsup(j,k,3)    = lhsalfa + lhsp*fac*(u(4,j,k)+eswitch*gc(4,j,k))
                   xsub(j,k,3)    = lhsalfa - lhsp*fac*(u(2,j,k)+eswitch*gc(2,j,k))
                   xsubsub(j,k,3) = -lhsq*fac*(u(1,j,k)+eswitch*gc(1,j,k))
                   bvec(j,k,3)    = lhsalfa*rhs(2,j,k,l) + rhs(3,j,k,l) + lhsalfa*rhs(4,j,k,l)
               enddo
               enddo
   
               ! The interior points
               lhsalfa = 1.d0/3.d0
               lhsp    = 28.d0/36.d0
               lhsq    = 1.d0/36.d0
               do k=1,n3
               do jb=1,n2,JBLK
               do i=4,n1-2
               do j=jb,min(jb+JBLK-1,n2)
                   xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
                   xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
                   xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
                   xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
                   bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
               enddo
               enddo
               enddo
               enddo
   
               ! The boundary points -- do only when px /= 1
               if(my_col /= px-1) then
                  do k=1,n3
                  do j=1,n2
                      i = n1-1
                      xsupsup(j,k,i) = lhsq*fac*(ur(1,j,k)+eswitch*gcr(1,j,k))
                      xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
                      xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
                      xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
                      bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
   
                      i = n1
                      xsupsup(j,k,i) = lhsq*fac*(ur(2,j,k)+eswitch*gcr(2,j,k))
                      xsup(j,k,i)    = lhsalfa + lhsp*fac*(ur(1,j,k)+eswitch*gcr(1,j,k))
                      xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
                      xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
                      bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rr(j,k,l)
                  enddo
                  enddo
               endif
           endif
   
           if (my_col == px-1) then
   
               lhsalfa = 1.d0/3.d0
               lhsp    = 28.d0/36.d0
               lhsq    = 1.d0/36.d0
   
               ! The boundary points -- do only when px /= 1
               if(my_col /= 0) then
                  do k=1,n3
                  do j=1,n2
                      i=1
                      xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
                      xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
                      xsub(j,k,i)    = lhsalfa - lhsp*fac*(ul(2,j,k)+eswitch*gcl(2,j,k))
                      xsubsub(j,k,i) = -lhsq*fac*(ul(1,j,k)+eswitch*gcl(1,j,k))
                      bvec(j,k,i)    = lhsalfa*rl(j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
   
                      i=2
                      xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
                      xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
                      xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
                      xsubsub(j,k,i) = -lhsq*fac*(ul(2,j,k)+eswitch*gcl(2,j,k))
                      bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
                  enddo
                  enddo
   
                  ! The interior points
                  do k=1,n3
                  do jb=1,n2,JBLK
                  do i=3,n1-3
                  do j=jb,min(jb+JBLK-1,n2)
                      xsupsup(j,k,i) = lhsq*fac*(u(i+2,j,k)+eswitch*gc(i+2,j,k))
                      xsup(j,k,i)    = lhsalfa + lhsp*fac*(u(i+1,j,k)+eswitch*gc(i+1,j,k))
                      xsub(j,k,i)    = lhsalfa - lhsp*fac*(u(i-1,j,k)+eswitch*gc(i-1,j,k))
                      xsubsub(j,k,i) = -lhsq*fac*(u(i-2,j,k)+eswitch*gc(i-2,j,k))
                      bvec(j,k,i)    = lhsalfa*rhs(i-1,j,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i+1,j,k,l)
                  enddo
                  enddo
                  enddo
                  enddo
               endif
   
               do k=1,n3
               do j=1,n2
                   ! The second-from-last point
                   lhsalfa = 0.25d0
                   lhsp    = 0.75d0
                   lhsq    = zero
                   xsup(j,k,n1-1) = lhsalfa+lhsp*fac*(u(n1,j,k)+eswitch*gc(n1,j,k))
                   xsub(j,k,n1-1) = lhsalfa-lhsp*fac*(u(n1-2,j,k)+eswitch*gc(n1-2,j,k))
                   bvec(j,k,n1-1) =  lhsalfa*rhs(n1-2,j,k,l) + rhs(n1-1,j,k,l) + lhsalfa*rhs(n1,j,k,l)
   
                   ! The third-from-last point
                   lhsalfa = 37.d0/112.d0
                   lhsp    = 87.d0/112.d0
                   lhsq    = 3.d0/112.d0
                   xsupsup(j,k,n1-2) = lhsq*fac*(u(n1,j,k)+eswitch*gc(n1,j,k))
                   xsup(j,k,n1-2)    = lhsalfa + lhsp*fac*(u(n1-1,j,k)+eswitch*gc(n1-1,j,k))
                   xsub(j,k,n1-2)    = lhsalfa - lhsp*fac*(u(n1-3,j,k)+eswitch*gc(n1-3,j,k))
                   xsubsub(j,k,n1-2) = -lhsq*fac*(u(n1-4,j,k)+eswitch*gc(n1-4,j,k))
                   bvec(j,k,n1-2) =  lhsalfa*rhs(n1-3,j,k,l) + rhs(n1-2,j,k,l) + lhsalfa*rhs(n1-1,j,k,l)
               enddo
               enddo
   
   
               ! The last point
               select case(bcflag(2))
   
               case(300)                ! bcflag = 300 ==> PNS Outflow BC
                   do k=1,n3
                   do j=1,n2
                       xdiag(j,k,n1)   = one+1.5d0*fac*(u(n1,j,k)+eswitch*gc(n1,j,k))
                       xsub(j,k,n1)    = -two*fac*(u(n1-1,j,k)+eswitch*gc(n1-1,j,k))
                       xsubsub(j,k,n1) = half*fac*(u(n1-2,j,k)+eswitch*gc(n1-2,j,k))
                       bvec(j,k,n1) =  rhs(n1,j,k,l)
                   enddo
                   enddo
               end select
           endif

        endif

        if(xperiodic) then
           call MPI_pentaPeriodicM(xsubsub, xsub, xdiag, xsup, xsupsup, bvec, n1, n2*n3, MPI_X_COMM)
        else
           call MPI_pentaDiagonalM(xsubsub, xsub, xdiag, xsup, xsupsup, bvec, n1, n2*n3, MPI_X_COMM)
        endif

        do k=1,n3
        do j=1,n2
        do i=1,n1
            rhs(i,j,k,l) = bvec(j,k,i)
        enddo
        enddo
        enddo

    enddo 


    deallocate(rtmp, uctmp)
    deallocate(xsubsub, xsub, xdiag, xsup, xsupsup, bvec)

    deallocate(rl, rr)
    deallocate(ul, ur, gcl, gcr)
    deallocate(gc)

return
end subroutine xADIsweep



!=======================================================================
!> @brief Scalar pentadiagonal solves along the span for each characteristic variable.
!! @see time_diag
subroutine zADIsweep(n1, n2, n3, rhs, rho, w, c, g, fac)
    use refsandpar_mod
    use constants_mod
    use mpicomms_mod
    implicit none 

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: rhs
    real, dimension(n1,n2,n3)   :: rho, w, c
    real                        :: g
    real                        :: fac, eswitch
    integer                     :: i, j, k, l, n12

    real, allocatable           :: zsubsub(:,:,:), zsub(:,:,:), zdiag(:,:,:), &
                                   zsup(:,:,:), zsupsup(:,:,:), bvec(:,:,:)

    real, allocatable           :: gc(:,:,:)

    real, allocatable           :: wl(:,:,:), wr(:,:,:), gcl(:,:,:), gcr(:,:,:), wctmp(:,:,:)
    real, allocatable           :: rl(:,:,:), rr(:,:,:), rtmp(:,:,:)

    real                        :: lhsalfa, lhsp, lhsq

    n12 = n1*n2

    allocate(gc(n1,n2,n3))
    allocate(wl(n1,n2,2), wr(n1,n2,2), gcl(n1,n2,2), gcr(n1,n2,2))
    allocate(wctmp(n1,n2,2))
    allocate(rl(n1,n2,5))
    allocate(rr(n1,n2,5))
    allocate(rtmp(n1,n2,5))

    gc = sqrt(g)*c

    wctmp = w(:,:,1:2)
    call MPI_SENDRECV(wctmp(1,1,1), 2*n12, MPI_REAL8, dest_left_z, 12, &
                      wr(1,1,1), 2*n12, MPI_REAL8, source_left_z, &
                      12, MPI_XZ_COMM, status, ierr)

    wctmp = w(:,:,n3-1:n3)
    call MPI_SENDRECV(wctmp(1,1,1), 2*n12, MPI_REAL8, dest_right_z, 13, &
                      wl(1,1,1), 2*n12, MPI_REAL8, source_right_z, &
                      13, MPI_XZ_COMM, status, ierr)
 
    wctmp = gc(:,:,1:2)
    call MPI_SENDRECV(wctmp(1,1,1), 2*n12, MPI_REAL8, dest_left_z, 14, &
                      gcr(1,1,1), 2*n12, MPI_REAL8, source_left_z, &
                      14, MPI_XZ_COMM, status, ierr)

    wctmp = gc(:,:,n3-1:n3)
    call MPI_SENDRECV(wctmp(1,1,1), 2*n12, MPI_REAL8, dest_right_z, 15, &
                      gcl(1,1,1), 2*n12, MPI_REAL8, source_right_z, &
                      15, MPI_XZ_COMM, status, ierr)

    rtmp = rhs(:,:,1,:)
    call MPI_SENDRECV(rtmp(1,1,1), 5*n12, MPI_REAL8, dest_left_z, 16, &
                      rr(1,1,1), 5*n12, MPI_REAL8, source_left_z, &
                      16, MPI_XZ_COMM, status, ierr)

    rtmp = rhs(:,:,n3,:)
    call MPI_SENDRECV(rtmp(1,1,1), 5*n12, MPI_REAL8, dest_right_z, 17, &
                      rl(1,1,1), 5*n12, MPI_REAL8, source_right_z, &
                      17, MPI_XZ_COMM, status, ierr)
 

    allocate(zsubsub(n1,n2,n3))
    allocate(zsub(n1,n2,n3))
    allocate(zdiag(n1,n2,n3))
    allocate(zsup(n1,n2,n3))
    allocate(zsupsup(n1,n2,n3))
    allocate(bvec(n1,n2,n3))

    ! Solve the five eaquations
    do l=1,5
        if (l == 1) eswitch = zero
        if (l == 2) eswitch = zero
        if (l == 3) eswitch = zero
        if (l == 4) eswitch = one
        if (l == 5) eswitch = -one

        ! Every point of the four off-diagonals and of bvec is written below
        ! (k = 1, 2, 3..n3-2, n3-1, n3); zdiag is never written, so only it
        ! needs resetting. Tiny blocks keep the full reset.
        zdiag = one
        if (n3 < 4) then
            zsubsub  = zero
            zsub     = zero
            zsup     = zero
            zsupsup  = zero
            bvec     = zero
        endif


        lhsalfa = 1.d0/3.d0
        lhsp    = 28.d0/36.d0
        lhsq    = 1.d0/36.d0

        ! The left processor-boundary points
        do j=1,n2
        do i=1,n1
            k=1
            zsupsup(i,j,k) = lhsq*fac*(w(i,j,k+2)+eswitch*gc(i,j,k+2))
            zsup(i,j,k)    = lhsalfa + lhsp*fac*(w(i,j,k+1)+eswitch*gc(i,j,k+1))
            zsub(i,j,k)    = lhsalfa - lhsp*fac*(wl(i,j,2)+eswitch*gcl(i,j,2))
            zsubsub(i,j,k) = -lhsq*fac*(wl(i,j,1)+eswitch*gcl(i,j,1))
            bvec(i,j,k)    = lhsalfa*rl(i,j,l) + rhs(i,j,k,l) + lhsalfa*rhs(i,j,k+1,l)

            k=2
            zsupsup(i,j,k) = lhsq*fac*(w(i,j,k+2)+eswitch*gc(i,j,k+2))
            zsup(i,j,k)    = lhsalfa + lhsp*fac*(w(i,j,k+1)+eswitch*gc(i,j,k+1))
            zsub(i,j,k)    = lhsalfa - lhsp*fac*(w(i,j,k-1)+eswitch*gc(i,j,k-1))
            zsubsub(i,j,k) = -lhsq*fac*(wl(i,j,2)+eswitch*gcl(i,j,2))
            bvec(i,j,k)    = lhsalfa*rhs(i,j,k-1,l) + rhs(i,j,k,l) + lhsalfa*rhs(i,j,k+1,l)
        enddo
        enddo

        ! The interior points
        do k=3,n3-2
        do j=1,n2
        do i=1,n1
            zsupsup(i,j,k) = lhsq*fac*(w(i,j,k+2)+eswitch*gc(i,j,k+2))
            zsup(i,j,k)    = lhsalfa + lhsp*fac*(w(i,j,k+1)+eswitch*gc(i,j,k+1))
            zsub(i,j,k)    = lhsalfa - lhsp*fac*(w(i,j,k-1)+eswitch*gc(i,j,k-1))
            zsubsub(i,j,k) = -lhsq*fac*(w(i,j,k-2)+eswitch*gc(i,j,k-2))
            bvec(i,j,k)    = lhsalfa*rhs(i,j,k-1,l) + rhs(i,j,k,l) + lhsalfa*rhs(i,j,k+1,l)
        enddo
        enddo
        enddo

        ! The right processor-boundary points
        do j=1,n2
        do i=1,n1
            k = n3-1
            zsupsup(i,j,k) = lhsq*fac*(wr(i,j,1)+eswitch*gcr(i,j,1))
            zsup(i,j,k)    = lhsalfa + lhsp*fac*(w(i,j,k+1)+eswitch*gc(i,j,k+1))
            zsub(i,j,k)    = lhsalfa - lhsp*fac*(w(i,j,k-1)+eswitch*gc(i,j,k-1))
            zsubsub(i,j,k) = -lhsq*fac*(w(i,j,k-2)+eswitch*gc(i,j,k-2))
            bvec(i,j,k)    = lhsalfa*rhs(i,j,k-1,l) + rhs(i,j,k,l) + lhsalfa*rhs(i,j,k+1,l)

            k = n3
            zsupsup(i,j,k) = lhsq*fac*(wr(i,j,2)+eswitch*gcr(i,j,2))
            zsup(i,j,k)    = lhsalfa + lhsp*fac*(wr(i,j,1)+eswitch*gcr(i,j,1))
            zsub(i,j,k)    = lhsalfa - lhsp*fac*(w(i,j,k-1)+eswitch*gc(i,j,k-1))
            zsubsub(i,j,k) = -lhsq*fac*(w(i,j,k-2)+eswitch*gc(i,j,k-2))
            bvec(i,j,k)    = lhsalfa*rhs(i,j,k-1,l) + rhs(i,j,k,l) + lhsalfa*rr(i,j,l)
        enddo
        enddo

        call MPI_pentaPeriodicM(zsubsub, zsub, zdiag, zsup, zsupsup, bvec, n3, n12, MPI_Z_COMM)

        do k=1,n3
        do j=1,n2
        do i=1,n1
            rhs(i,j,k,l) = bvec(i,j,k)
        enddo
        enddo
        enddo

    enddo

    deallocate(wctmp)
    deallocate(rtmp)

    deallocate(zsubsub, zsub, zdiag, zsup, zsupsup)
    deallocate(bvec)

    deallocate(rl)
    deallocate(rr)

    deallocate(wl, wr, gcl, gcr)
    deallocate(gc)
return
end subroutine zADIsweep





!=======================================================================
! ibc* tells us what bc to use at the top and bottom boundaries
!   ibc = 100  === Interface ==> dq = 0 at this boundary
!   ibc = 1000 === No-slip

!> @brief Block (5x5) pentadiagonal solve along xi^2: inviscid, thin-layer viscous, artificial bulk viscosity and Christoffel-source Jacobians, wall rows.
!! @see time_ysweep
subroutine yADIsweep(n1, n2, n3, rhs, rho, T, vcont, vcov, c, qsq, g11, g22, g_11, g_22, g_33, Jac, &
                     c111, c112, c122, c211, c212, c222, visc1, visc2, visc1_b, visc2_b, ibc, bcrhs, beta, dy)
! ---------------------------------------------------------------------------
! Implicit y-sweep: block-pentadiagonal (5x5 blocks) solve along every grid
! line (i,k). The lines are independent, so they are processed in chunks of
! nb lines of one k-plane (yADIsweep_lines), keeping the assembled matrix of
! a chunk in cache instead of building and streaming the matrix of the whole
! block (125 numbers per point). Results are bitwise identical for any nb.
! nb: environment variable IMPADENS_YCHUNK (lines per chunk, default 32;
! nb >= n1 gives one chunk per k-plane).
! ---------------------------------------------------------------------------
    use lhsreuse_mod
    implicit none
    integer                     :: n1, n2, n3
    integer, dimension(2)       :: ibc
    real, dimension(n1,n2,n3,5) :: rhs
    real, dimension(n1,n2,n3)   :: rho, T, c, qsq
    real, dimension(n1,n2,n3,3) :: vcov, vcont
    real, dimension(n1,n2)      :: g11, g22, g_11, g_22, Jac
    real                        :: g_33
    real, dimension(n1,n2)      :: c111, c112, c122, c211, c212, c222
    real, dimension(n1,n2,n3)   :: visc1, visc2
    real, dimension(n1,n2,n3)   :: visc1_b, visc2_b
    real, dimension(n1,n3,5,2)  :: bcrhs
    real                        :: beta, dy

    ! chunk work arrays, kept between calls (reallocated if n2 or nb change)
    real, allocatable, save     :: pmat(:), bvec(:), pmult(:), pfact(:), Jac_y(:), R(:), Jac_x(:)
    integer, save               :: nb = 0, nalloc = -1
    integer                     :: i0, i1, k, ln, st, nbuf
    integer                     :: job, ichunk, nchunk
    character(len=32)           :: val

    if (nb == 0) then
        nb = 32
        call get_environment_variable('IMPADENS_YCHUNK', val, ln, st)
        if (st == 0 .and. ln > 0) then
            read(val, *, iostat=st) i0
            if (st == 0 .and. i0 > 0) nb = i0
        endif
    endif
    nbuf = min(nb, n1)
    if (nalloc /= nbuf*n2) then
        if (allocated(pmat)) deallocate(pmat, bvec, pmult, pfact, Jac_y, R, Jac_x)
        allocate(pmat(nbuf*n2*125), bvec(nbuf*n2*5), pmult(nbuf), pfact(nbuf))
        allocate(Jac_y(nbuf*n2*25), R(nbuf*n2*25), Jac_x(nbuf*n2*5))
        nalloc = nbuf*n2
    endif

    ! job 0: assemble and solve each chunk with penta1bc (default);
    ! job 1: assemble, factorize into the store of the grid block, solve;
    ! job 2: solve with the stored factorization (IMPADENS_LHS_REUSE, lhsreuse.f90)
    job = 0
    if (lhs_reuse_mode() > 0) then
        job = 1
        if (lhs_reuse_mode() == 1 .and. lhs_reuse_now) job = 2
        nchunk = n3*((n1 + nbuf - 1)/nbuf)
        if (lhs_st(lhs_ig)%nchunk /= nchunk .or. lhs_st(lhs_ig)%nper /= nbuf*n2*125) then
            if (allocated(lhs_st(lhs_ig)%pmat)) deallocate(lhs_st(lhs_ig)%pmat)
            allocate(lhs_st(lhs_ig)%pmat(nbuf*n2*125, nchunk))
            lhs_st(lhs_ig)%nchunk = nchunk
            lhs_st(lhs_ig)%nper   = nbuf*n2*125
            job = 1      ! nothing stored yet for this layout
        endif
    endif

    ichunk = 0
    do k = 1, n3
        do i0 = 1, n1, nbuf
            i1 = min(n1, i0 + nbuf - 1)
            ichunk = ichunk + 1
            if (job == 0) then
                call yADIsweep_lines(i0, i1, k, n1, n2, n3, rhs, rho, T, vcont, vcov, c, qsq, g11, g22, &
                                     g_11, g_22, g_33, Jac, c111, c112, c122, c211, c212, c222, visc1, visc2, &
                                     visc1_b, visc2_b, ibc, bcrhs, beta, dy, pmat, bvec, pmult, pfact, &
                                     Jac_y, R, Jac_x, job)
            else
                call yADIsweep_lines(i0, i1, k, n1, n2, n3, rhs, rho, T, vcont, vcov, c, qsq, g11, g22, &
                                     g_11, g_22, g_33, Jac, c111, c112, c122, c211, c212, c222, visc1, visc2, &
                                     visc1_b, visc2_b, ibc, bcrhs, beta, dy, lhs_st(lhs_ig)%pmat(:,ichunk), &
                                     bvec, pmult, pfact, Jac_y, R, Jac_x, job)
            endif
        enddo
    enddo

return
end subroutine yADIsweep



subroutine yADIsweep_lines(i0, i1, kc, n1, n2, n3, rhs, rho, T, vcont, vcov, c, qsq, g11, g22, g_11, g_22, &
                     g_33, Jac, c111, c112, c122, c211, c212, c222, visc1, visc2, visc1_b, visc2_b, ibc, bcrhs, &
                     beta, dy, pmat, bvec, pmult, pfact, Jac_y, R, Jac_x, job)
! ---------------------------------------------------------------------------
! The y-sweep of yADIsweep restricted to the grid lines i = i0..i1 of the
! k-plane kc. The statements are those of the original routine: the work
! arrays are declared with the bounds (i0:i1, kc:kc, ...) so that every
! index expression is unchanged, and only the loop ranges over i and k
! differ. Each grid line is computed with exactly the same operations, so
! the result is bitwise identical to the whole-block version, while the
! work arrays of a chunk (~1.5 KB per point) stay in cache between the
! assembly and the block-pentadiagonal solve.
! ---------------------------------------------------------------------------
    use refsandpar_mod
    use constants_mod
    use intcoeffs_mod
    use dercoeffs_mod
    use mpidefs_mod
    use runmode_mod
    implicit none 

    integer                     :: i0, i1, kc
    integer                     :: n1, n2, n3
    integer, dimension(2)       :: ibc
    real, dimension(n1,n2,n3,5) :: rhs
    real, dimension(n1,n2,n3)   :: rho, T, c, qsq
    real, dimension(n1,n2,n3,3) :: vcov, vcont
    real, dimension(n1,n2)      :: g11, g22, g_11, g_22, Jac
    real                        :: g_33
    real, dimension(n1,n2)      :: c111, c112, c122, c211, c212, c222
    real, dimension(n1,n2,n3)   :: visc1, visc2
    real, dimension(n1,n2,n3)   :: visc1_b, visc2_b
    real, dimension(n1,n3,5,2)  :: bcrhs

    ! Work arrays of the chunk (provided by yADIsweep)
    real, dimension(i0:i1,kc:kc,n2,5,5,5) :: pmat
    real, dimension(i0:i1,kc:kc,n2,5)     :: bvec
    real, dimension(i0:i1)                :: pmult, pfact
    real, dimension(i0:i1,kc:kc,n2,5,5)   :: Jac_y, R

    ! Need x-Jacobian for the source terms
    real, dimension(i0:i1,kc:kc,n2,5)     :: Jac_x

    integer                     :: job   ! 0: penta1bc, 1: factor + solve, 2: solve only (see yADIsweep)
    real                        :: lhsalfa, lhsp, lhsq
    real                        :: beta, dy, fac, fac1
    real                        :: coef1, coef2, coef3, coef4, coef5
    real                        :: scoef1, scoef2, scoef3, scoef4, scoef5
    integer                     :: i, j, k, l, m, info



    ! With job 2 the matrices of this chunk are already assembled and factorized
    if (job /= 2) then

    ! Jac_y and R are not reset as a whole: the entries that the formulas
    ! below leave at zero are set to zero explicitly in the same loops, so
    ! every entry gets the same value as before (bitwise identical)

    ! Calculate and store the inviscid Jacobian

    do k=kc,kc
    do j=1,n2
    do i=i0,i1
        Jac_y(i,k,j,1,1) = zero
        Jac_y(i,k,j,1,2) = zero
        Jac_y(i,k,j,1,4) = zero
        Jac_y(i,k,j,1,5) = zero
        Jac_y(i,k,j,2,4) = zero
        Jac_y(i,k,j,2,5) = zero
        Jac_y(i,k,j,4,2) = zero
        Jac_y(i,k,j,4,5) = zero

        Jac_y(i,k,j,1,3) = one

        Jac_y(i,k,j,2,1) = -vcont(i,j,k,1)*vcont(i,j,k,2)
        Jac_y(i,k,j,2,2) = vcont(i,j,k,2)
        Jac_y(i,k,j,2,3) = vcont(i,j,k,1)

        Jac_y(i,k,j,3,1) = -vcont(i,j,k,2)**2 + half*(gamma-one)*g22(i,j)*qsq(i,j,k)
        Jac_y(i,k,j,3,2) = -(gamma-one)*g22(i,j)*vcov(i,j,k,1)
        Jac_y(i,k,j,3,3) = 2.0d0*vcont(i,j,k,2)-(gamma-1.0d0)*g22(i,j)*vcov(i,j,k,2)
        Jac_y(i,k,j,3,4) = -(gamma-one)*g22(i,j)*vcov(i,j,k,3)
        Jac_y(i,k,j,3,5) = (gamma-one)*g22(i,j)

        Jac_y(i,k,j,4,1) = -vcont(i,j,k,2)*vcont(i,j,k,3)
        Jac_y(i,k,j,4,3) = vcont(i,j,k,3)
        Jac_y(i,k,j,4,4) = vcont(i,j,k,2)

        Jac_y(i,k,j,5,1) = vcont(i,j,k,2)*((half*gamma-one)*qsq(i,j,k) - c(i,j,k)**2/(gamma-one))
        Jac_y(i,k,j,5,2) = -(gamma-one)*vcov(i,j,k,1)*vcont(i,j,k,2)
        Jac_y(i,k,j,5,3) = c(i,j,k)**2/(gamma-one) + half*qsq(i,j,k) - (gamma-one)*vcont(i,j,k,2)*vcov(i,j,k,2)
        Jac_y(i,k,j,5,4) = -(gamma-one)*vcont(i,j,k,2)*vcov(i,j,k,3)
        Jac_y(i,k,j,5,5) = gamma*vcont(i,j,k,2)

        ! x-Jacobian d(J.rho.v^1.v^1 + g^11.J.p)/dQ
        Jac_x(i,k,j,1) = -vcont(i,j,k,1)**2 + half*(gamma-one)*g11(i,j)*qsq(i,j,k)
        Jac_x(i,k,j,2) = 2.0d0*vcont(i,j,k,1)-(gamma-1.0d0)*g11(i,j)*vcov(i,j,k,1)
        Jac_x(i,k,j,3) = -(gamma-one)*g11(i,j)*vcov(i,j,k,2)
        Jac_x(i,k,j,4) = -(gamma-one)*g11(i,j)*vcov(i,j,k,3)
        Jac_x(i,k,j,5) = (gamma-one)*g11(i,j)
    enddo
    enddo
    enddo


    ! Calculate the matrix R (see notes) and store in R 
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
        R(i,k,j,1,1) = 0.d0
        R(i,k,j,1,2) = 0.d0
        R(i,k,j,1,3) = 0.d0
        R(i,k,j,1,4) = 0.d0
        R(i,k,j,1,5) = 0.d0
        R(i,k,j,2,3) = 0.d0
        R(i,k,j,2,4) = 0.d0
        R(i,k,j,2,5) = 0.d0
        R(i,k,j,3,2) = 0.d0
        R(i,k,j,3,4) = 0.d0
        R(i,k,j,3,5) = 0.d0
        R(i,k,j,4,2) = 0.d0
        R(i,k,j,4,3) = 0.d0
        R(i,k,j,4,5) = 0.d0

        R(i,k,j,2,1) = - vcont(i,j,k,1)/rho(i,j,k)
        R(i,k,j,2,2) =   1.d0/rho(i,j,k)

        R(i,k,j,3,1) = - (4.d0/3.d0)*vcont(i,j,k,2)/rho(i,j,k)
        R(i,k,j,3,3) =   4.d0/3.d0/rho(i,j,k)

        R(i,k,j,4,1) = - vcont(i,j,k,3)/rho(i,j,k)
        R(i,k,j,4,4) =   1.d0/rho(i,j,k)

        R(i,k,j,5,1) = - (1.d0/rho(i,j,k))*( (1.d0-0.5d0*gamma*Prinv)*qsq(i,j,k) + &
                         (1.d0/3.d0)*g_22(i,j)*vcont(i,j,k,2)**2 + Prinv*(c(i,j,k)**2)/(gamma-1.d0) )
        R(i,k,j,5,2) =   (1.d0/rho(i,j,k))*g_11(i,j)*vcont(i,j,k,1)*(1.d0-gamma*Prinv)
        R(i,k,j,5,3) =   (1.d0/rho(i,j,k))*g_22(i,j)*vcont(i,j,k,2)*(4.d0/3.d0-gamma*Prinv)
        R(i,k,j,5,4) =   (1.d0/rho(i,j,k))*g_33*vcont(i,j,k,3)*(1.d0-gamma*Prinv)
        R(i,k,j,5,5) =   (1.d0/rho(i,j,k))*gamma*Prinv
    enddo
    enddo
    enddo


    ! Add Ry - P to the inviscid Jacobian
    do m=1,5
    do l=1,5
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
       Jac_y(i,k,j,l,m) = Jac_y(i,k,j,l,m) + visc1(i,j,k)*R(i,k,j,l,m)
    enddo
    enddo
    enddo
    enddo
    enddo

    ! Multiply R by the coefficient mu/R.g^22 that appears in front
    do m=1,5
    do l=1,5
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
        R(i,k,j,l,m) = visc2(i,j,k)*R(i,k,j,l,m)
    enddo
    enddo
    enddo
    enddo
    enddo


    ! Add the artificial bulk viscosity (for discontinuity capturing) contribution to (Ry-P) and R
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
       Jac_y(i,k,j,3,1) = Jac_y(i,k,j,3,1) - visc1_b(i,j,k)*vcont(i,j,k,2)/rho(i,j,k)
       Jac_y(i,k,j,3,3) = Jac_y(i,k,j,3,3) + visc1_b(i,j,k)/rho(i,j,k)

       Jac_y(i,k,j,5,3) = Jac_y(i,k,j,5,3) + visc1_b(i,j,k)*g_22(i,j)*vcont(i,j,k,2)/rho(i,j,k)


       R(i,k,j,3,1) = R(i,k,j,3,1) - visc2_b(i,j,k)*vcont(i,j,k,2)/rho(i,j,k)
       R(i,k,j,3,3) = R(i,k,j,3,3) + visc2_b(i,j,k)/rho(i,j,k)

       R(i,k,j,5,3) = R(i,k,j,5,3) + visc2_b(i,j,k)*g_22(i,j)*vcont(i,j,k,2)/rho(i,j,k)
    enddo
    enddo
    enddo


    ! Initialize the block pentadiagonal matrix
    ! Only the entries that are accumulated (+=) need zeroing: band 3 of every
    ! row, and band 4 of the last row, which the assembly does not write (only
    ! the ibc(2)==0 branch below sets it, after zeroing). Bands 1 and 5
    ! are assigned everywhere; bands 2 and 4 of the interior rows are assigned
    ! below from their initial value (lhsalfa on the block diagonal, else 0)
    ! with the same operations as before, so the matrix is bitwise unchanged.
    pmat(:,:,:,:,:,3)  = zero
    pmat(:,:,n2,:,:,4) = zero

    ! Initialize the diagonals of the diagonal blocks to 1
    do l=1,5
        pmat(:,:,:,l,l,3) = one
    enddo

    ! Add the Jacobian terms introduced by the Source terms in
    ! the governing equations.
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
        do l=1,5
        pmat(i,k,j,2,l,3) = pmat(i,k,j,2,l,3) + beta*c111(i,j)*Jac_x(i,k,j,l)
        pmat(i,k,j,2,l,3) = pmat(i,k,j,2,l,3) + 2.0*beta*c112(i,j)*Jac_y(i,k,j,2,l)
        pmat(i,k,j,2,l,3) = pmat(i,k,j,2,l,3) + beta*c122(i,j)*Jac_y(i,k,j,3,l)

        pmat(i,k,j,3,l,3) = pmat(i,k,j,3,l,3) + beta*c211(i,j)*Jac_x(i,k,j,l)
        pmat(i,k,j,3,l,3) = pmat(i,k,j,3,l,3) + 2.0*beta*c212(i,j)*Jac_y(i,k,j,2,l)
        pmat(i,k,j,3,l,3) = pmat(i,k,j,3,l,3) + beta*c222(i,j)*Jac_y(i,k,j,3,l)
        enddo
    enddo
    enddo
    enddo


    do m=1,5
    do l=1,5
        ! ---------------------------------------------------------------------
        ! The 1st grid point - i.e. the first rho-node from the bottom boundary
        ! ---------------------------------------------------------------------
        ! Fourth order scheme at first grid point
        coef1 = -beta*25.d0/12.d0/dy
        coef2 =  beta*48.d0/12.d0/dy
        coef3 = -beta*36.d0/12.d0/dy
        coef4 =  beta*16.d0/12.d0/dy
        coef5 = -beta*3.d0/12.d0/dy

        ! Third order scheme at first grid point
        scoef1 =  beta*11.d0/12.d0/dy**2
        scoef2 = -beta*20.d0/12.d0/dy**2
        scoef3 =  beta*6.0d0/12.d0/dy**2
        scoef4 =  beta*4.0d0/12.d0/dy**2
        scoef5 = -beta*1.0d0/12.d0/dy**2

        do k=kc,kc
        do i=i0,i1
            ! Assign the Diagonal first
            pmat(i,k,1,l,m,3) = pmat(i,k,1,l,m,3) + coef1*Jac_y(i,k,1,l,m)  - scoef1*R(i,k,1,l,m)
            ! Assign the SuperDiagonal
            pmat(i,k,1,l,m,4) = coef2*Jac_y(i,k,2,l,m)  - scoef2*R(i,k,2,l,m)
            ! Assign the Super-SuperDiagonal
            pmat(i,k,1,l,m,5) = coef3*Jac_y(i,k,3,l,m)  - scoef3*R(i,k,3,l,m)
            ! Assign the Super-Super-SuperDiagonal
            pmat(i,k,1,l,m,1) = coef4*Jac_y(i,k,4,l,m)  - scoef4*R(i,k,4,l,m)
            ! Assign the Super-Super-Super-SuperDiagonal
            pmat(i,k,1,l,m,2) = coef5*Jac_y(i,k,5,l,m)  - scoef5*R(i,k,5,l,m)
        enddo
        enddo


        ! ---------------------------------------------------------------------
        ! The 2nd grid point - i.e. the second rho-node from the bottom boundary
        ! ---------------------------------------------------------------------
        ! This is a 4th order explicit boundary scheme
        coef1 = -beta*3.d0/12.d0/dy
        coef2 = -beta*10.d0/12.d0/dy
        coef3 =  beta*18.d0/12.d0/dy
        coef4 = -beta*6.d0/12.d0/dy
        coef5 =  beta*1.d0/12.d0/dy

        ! This is a 3rd order explicit second derivative boundary scheme
        scoef1 =  beta*35.d0/12.d0/dy**2
        scoef2 = -beta*104.d0/12.d0/dy**2
        scoef3 =  beta*114.d0/12.d0/dy**2
        scoef4 = -beta*56.d0/12.d0/dy**2
        scoef5 =  beta*11.d0/12.d0/dy**2

        do k=kc,kc
        do i=i0,i1
            ! Assign the SubDiagonal
            pmat(i,k,2,l,m,2) = coef1*Jac_y(i,k,1,l,m)  - scoef1*R(i,k,1,l,m)
            ! Assign the Diagonal first
            pmat(i,k,2,l,m,3) = pmat(i,k,2,l,m,3) + coef2*Jac_y(i,k,2,l,m)  - scoef2*R(i,k,2,l,m)
            ! Assign the SuperDiagonal
            pmat(i,k,2,l,m,4) = coef3*Jac_y(i,k,3,l,m)  - scoef3*R(i,k,3,l,m)
            ! Assign the Super-SuperDiagonal
            pmat(i,k,2,l,m,5) = coef4*Jac_y(i,k,4,l,m)  - scoef4*R(i,k,4,l,m)
            ! Assign the Super-Super-SuperDiagonal
            pmat(i,k,2,l,m,1) = coef5*Jac_y(i,k,5,l,m)  - scoef5*R(i,k,5,l,m)
        enddo
        enddo


        ! ---------------------------------------------------------------------
        ! The last grid point - i.e. the first rho-node from the top boundary
        ! ---------------------------------------------------------------------
        coef1 = beta*1.5d0/dy
        coef2 = -beta*2.d0/dy
        coef3 = beta*0.5d0/dy
        coef4 = 0.d0

        scoef1 = beta*2.d0/dy**2
        scoef2 = -beta*5.d0/dy**2
        scoef3 = beta*4.d0/dy**2
        scoef4 = -beta*1.d0/dy**2

        do k=kc,kc
        do i=i0,i1
            ! Assign the Diagonal first
            pmat(i,k,n2,l,m,3) = pmat(i,k,n2,l,m,3) + coef1*Jac_y(i,k,n2,l,m)  - scoef1*R(i,k,n2,l,m)
            ! Assign the SubDiagonal
            pmat(i,k,n2,l,m,2) = coef2*Jac_y(i,k,n2-1,l,m)  - scoef2*R(i,k,n2-1,l,m)
            ! Assign the Sub-SubDiagonal
            pmat(i,k,n2,l,m,1) = coef3*Jac_y(i,k,n2-2,l,m)  - scoef3*R(i,k,n2-2,l,m)
            ! Assign the Sub-Sub-SubDiagonal
            pmat(i,k,n2,l,m,5) = coef4*Jac_y(i,k,n2-3,l,m)  - scoef4*R(i,k,n2-3,l,m)
        enddo
        enddo


        ! ---------------------------------------------------------------------
        ! The last but one grid point - i.e. the second rho-node from the top boundary
        ! ---------------------------------------------------------------------
        ! This is a 4th order boundary scheme
        coef1 =  beta*3.d0/12.d0/dy
        coef2 =  beta*10.d0/12.d0/dy
        coef3 = -beta*18.d0/12.d0/dy
        coef4 =  beta*6.d0/12.d0/dy
        coef5 = -beta*1.d0/12.d0/dy

        scoef1 =  beta*35.d0/12.d0/dy**2
        scoef2 = -beta*104.d0/12.d0/dy**2
        scoef3 =  beta*114.d0/12.d0/dy**2
        scoef4 = -beta*56.d0/12.d0/dy**2
        scoef5 =  beta*11.d0/12.d0/dy**2

        do k=kc,kc
        do i=i0,i1
            ! Assign the Sub-Sub-SubDiagonal
            pmat(i,k,n2-1,l,m,5) = coef5*Jac_y(i,k,n2-4,l,m)  - scoef5*R(i,k,n2-4,l,m)
            ! Assign the Sub-SubDiagonal
            pmat(i,k,n2-1,l,m,1) = coef4*Jac_y(i,k,n2-3,l,m)  - scoef4*R(i,k,n2-3,l,m)
            ! Assign the SubDiagonal
            pmat(i,k,n2-1,l,m,2) = coef3*Jac_y(i,k,n2-2,l,m)  - scoef3*R(i,k,n2-2,l,m)
            ! Assign the Diagonal
            pmat(i,k,n2-1,l,m,3) = pmat(i,k,n2-1,l,m,3) + coef2*Jac_y(i,k,n2-1,l,m)  - scoef2*R(i,k,n2-1,l,m)
            ! Assign the SuperDiagonal
            pmat(i,k,n2-1,l,m,4) = coef1*Jac_y(i,k,n2,l,m)  - scoef1*R(i,k,n2,l,m)
        enddo
        enddo


        ! ---------------------------------------------------------------------
        ! The rest of the points
        ! ---------------------------------------------------------------------
        do j=3,n2-2
            lhsalfa = 1.d0/3.d0
            coef1   = beta*28.d0/36.d0/dy
            coef2   = beta*1.d0/36.d0/dy

            scoef1  = beta*8.d0/9.d0/dy**2
            scoef2  = beta*7.d0/36.d0/dy**2
            scoef3  = -beta*39.d0/18.d0/dy**2

            if (l==m) then
                fac = lhsalfa
            else
                fac = zero
            endif

            ! Assign the Sub-SubDiagonal first
            do k=kc,kc
            do i=i0,i1
                pmat(i,k,j,l,m,1) = -coef2*Jac_y(i,k,j-2,l,m)  - scoef2*R(i,k,j-2,l,m)
            enddo
            enddo

            ! Assign the SubDiagonal
            do k=kc,kc
            do i=i0,i1
                pmat(i,k,j,l,m,2) = fac - coef1*Jac_y(i,k,j-1,l,m)  - scoef1*R(i,k,j-1,l,m)
            enddo
            enddo

            ! Assign the Diagonal
            do k=kc,kc
            do i=i0,i1
                pmat(i,k,j,l,m,3) = pmat(i,k,j,l,m,3)  - scoef3*R(i,k,j,l,m)
            enddo
            enddo


            ! Assign the SuperDiagonal
            do k=kc,kc
            do i=i0,i1
                pmat(i,k,j,l,m,4) = fac + coef1*Jac_y(i,k,j+1,l,m) - scoef1*R(i,k,j+1,l,m)
            enddo
            enddo

            ! Assign the Super-SuperDiagonal
            do k=kc,kc
            do i=i0,i1
                pmat(i,k,j,l,m,5) = coef2*Jac_y(i,k,j+2,l,m) - scoef2*R(i,k,j+2,l,m)
            enddo
            enddo
        enddo

    enddo
    enddo


    endif   ! job /= 2

    ! Now evaluate the RHS

    do l=1,5
        ! ---------------------------------------------------------------------
        ! The 1st and last grid points 
        ! ---------------------------------------------------------------------
        do k=kc,kc
        do i=i0,i1
            bvec(i,k,1,l)    = rhs(i,1,k,l)
            bvec(i,k,n2,l)   = rhs(i,n2,k,l)
        enddo
        enddo

        ! ---------------------------------------------------------------------
        ! The 2^nd and (n2-1)^th grid points 
        ! ---------------------------------------------------------------------
        lhsalfa = 0.0d0
        do k=kc,kc
        do i=i0,i1
            bvec(i,k,2,l)    = lhsalfa*rhs(i,1,k,l)    + rhs(i,2,k,l)    + lhsalfa*rhs(i,3,k,l)
            bvec(i,k,n2-1,l) = lhsalfa*rhs(i,n2-2,k,l) + rhs(i,n2-1,k,l) + lhsalfa*rhs(i,n2,k,l)
        enddo
        enddo

        ! ---------------------------------------------------------------------
        ! The rest of the points (interior nodes)
        ! ---------------------------------------------------------------------
        lhsalfa = 1.d0/3.d0
        do j=3,n2-2
            do k=kc,kc
            do i=i0,i1
                bvec(i,k,j,l) = lhsalfa*rhs(i,j-1,k,l) + rhs(i,j,k,l) + lhsalfa*rhs(i,j+1,k,l)
            enddo
            enddo
        enddo
    enddo

    ! ---------------------------------------------------------------------
    ! So far we have assumed that the interior equation is used at all the
    ! points - Need to apply the boundary conditions at the bottom and
    ! top boundaries
    ! ---------------------------------------------------------------------

    if (job /= 2) then

    if (ibc(1)==0) then
       if(eqn_mode=='NavierStokes') then
          do l=2,4
              pmat(:,:,1,l,:,:) = zero

              do k=kc,kc
              do i=i0,i1
                  ! In this case rho.u = rho.v = rho.w = 0 on the wall
                  pmat(i,k,1,l,l,3) = azeroL 
                  pmat(i,k,1,l,l,4) = bzeroL 
                  pmat(i,k,1,l,l,5) = czeroL 
                  pmat(i,k,1,l,l,1) = dzeroL 
                  pmat(i,k,1,l,l,2) = ezeroL 
                  bvec(i,k,1,l)     = -bcrhs(i,k,l,1)
              enddo
              enddo
          enddo
       endif
   
       if(eqn_mode=='Euler') then
          l=3
          pmat(:,:,1,l,:,:) = zero

          do k=kc,kc
          do i=i0,i1
              ! In this case only rho.v = 0 on the wall
              pmat(i,k,1,l,l,3) = azeroL 
              pmat(i,k,1,l,l,4) = bzeroL 
              pmat(i,k,1,l,l,5) = czeroL 
              pmat(i,k,1,l,l,1) = dzeroL 
              pmat(i,k,1,l,l,2) = ezeroL 
              bvec(i,k,1,l)     = -bcrhs(i,k,l,1)
          enddo
          enddo
       endif
   
       pmat(:,:,1,5,:,:) = zero
   
       pmat(:,:,1,5,:,:) = zero
   
       do l=1,5
           select case(l)
           case(1)
               if(wallBC=='isothermal') fac = dzeroL*gamma
               if(wallBC=='adiabatic')  fac = dzeroLd*gamma
               j   = 4
           case(2)
               if(wallBC=='isothermal') fac = ezeroL*gamma
               if(wallBC=='adiabatic')  fac = ezeroLd*gamma
               j   = 5
           case(3)
               if(wallBC=='isothermal') fac = azeroL*gamma
               if(wallBC=='adiabatic')  fac = azeroLd*gamma
               j   = 1
           case(4)
               if(wallBC=='isothermal') fac = bzeroL*gamma
               if(wallBC=='adiabatic')  fac = bzeroLd*gamma
               j   = 2
           case(5)
               if(wallBC=='isothermal') fac = czeroL*gamma
               if(wallBC=='adiabatic')  fac = czeroLd*gamma
               j   = 3
           end select
   
           if(wallBC == 'isothermal') then
              do k=kc,kc
              do i=i0,i1
                  fac1 = fac/Jac(i,j)/rho(i,j,k)
                  pmat(i,k,1,5,1,l) = -fac1*(T(i,j,k)/gamma - qsq(i,j,k)/2.d0)
                  pmat(i,k,1,5,2,l) = -fac1*vcov(i,j,k,1)
                  pmat(i,k,1,5,3,l) = -fac1*vcov(i,j,k,2)
                  pmat(i,k,1,5,4,l) = -fac1*vcov(i,j,k,3)
                  pmat(i,k,1,5,5,l) =  fac1
                  bvec(i,k,1,5)     =  Twall - bcrhs(i,k,5,1)
              enddo
              enddo
           elseif(wallBC == 'adiabatic') then
              do k=kc,kc
              do i=i0,i1
                  fac1 = fac/Jac(i,j)/rho(i,j,k)
                  pmat(i,k,1,5,1,l) = -fac1*(T(i,j,k)/gamma - qsq(i,j,k)/2.d0)
                  pmat(i,k,1,5,2,l) = -fac1*vcov(i,j,k,1)
                  pmat(i,k,1,5,3,l) = -fac1*vcov(i,j,k,2)
                  pmat(i,k,1,5,4,l) = -fac1*vcov(i,j,k,3)
                  pmat(i,k,1,5,5,l) =  fac1
                  bvec(i,k,1,5)     = -dy*bcrhs(i,k,5,1)
              enddo
              enddo
           endif
       enddo

    endif

    if (ibc(2)==0) then
       do l=2,4
           pmat(:,:,n2,l,:,:) = zero
           do k=kc,kc
           do i=i0,i1
               pmat(i,k,n2,l,l,3) = azeroL
               pmat(i,k,n2,l,l,2) = bzeroL
               pmat(i,k,n2,l,l,1) = czeroL
               pmat(i,k,n2,l,l,5) = dzeroL
               pmat(i,k,n2,l,l,4) = ezeroL
               bvec(i,k,n2,l)     = -bcrhs(i,k,l,1)
           enddo
           enddo
       enddo
    endif
    else
       ! job 2: right-hand side of the boundary rows only (the same values as
       ! the assignments above; the matrix rows are stored)
       if (ibc(1)==0) then
          if(eqn_mode=='NavierStokes') then
             do l=2,4
                 do k=kc,kc
                 do i=i0,i1
                     bvec(i,k,1,l) = -bcrhs(i,k,l,1)
                 enddo
                 enddo
             enddo
          endif
          if(eqn_mode=='Euler') then
             do k=kc,kc
             do i=i0,i1
                 bvec(i,k,1,3) = -bcrhs(i,k,3,1)
             enddo
             enddo
          endif
          if(wallBC == 'isothermal') then
             do k=kc,kc
             do i=i0,i1
                 bvec(i,k,1,5) = Twall - bcrhs(i,k,5,1)
             enddo
             enddo
          elseif(wallBC == 'adiabatic') then
             do k=kc,kc
             do i=i0,i1
                 bvec(i,k,1,5) = -dy*bcrhs(i,k,5,1)
             enddo
             enddo
          endif
       endif
       if (ibc(2)==0) then
          do l=2,4
              do k=kc,kc
              do i=i0,i1
                  bvec(i,k,n2,l) = -bcrhs(i,k,l,1)
              enddo
              enddo
          enddo
       endif
    endif   ! job /= 2

    ! Solve the block pentadiagonal systems
    select case (job)
    case (0)
        call penta1bc(i1-i0+1, n2, 5, pmat, bvec, pmult, pfact)
    case (1)
        call penta1bc_factor(i1-i0+1, n2, 5, pmat, bvec, pmult, pfact)
        call penta1bc_solve(i1-i0+1, n2, 5, pmat, bvec, pmult, pfact)
    case default
        call penta1bc_solve(i1-i0+1, n2, 5, pmat, bvec, pmult, pfact)
    end select



    do l=1,5
    do k=kc,kc
    do j=1,n2
    do i=i0,i1
        rhs(i,j,k,l) = bvec(i,k,j,l)
    enddo
    enddo
    enddo
    enddo


return
end subroutine yADIsweep_lines





!=======================================================================
!> @brief Multiplies by the right eigenvector matrix T_xi of the x-flux Jacobian (characteristic to conserved).
subroutine Tx_transform(n1, n2, n3, dq,  rho, vel, c, qsq, g11, g_11, g_22, g_33)

    use refsandpar_mod
    use constants_mod

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real, dimension(n1,n2,n3)   :: rho, c, qsq
    real, dimension(n1,n2,n3,3) :: vel
    real, dimension(n1,n2)      :: g11, g_11, g_22
    real                        :: g_33

    integer :: i, j, k
    real :: alpha, gm1, s1, s2, s3, s4, s5, dq1, dq2, dq3, dq4, dq5
    real :: onebysqrt2

    gm1 = gamma-one
    onebysqrt2 = sqrt(half)

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
        alpha = rho(i,j,k)*onebysqrt2/c(i,j,k)
        dq1 = dq(i,j,k,1)
        dq2 = dq(i,j,k,2)
        dq3 = dq(i,j,k,3)
        dq4 = dq(i,j,k,4)
        dq5 = dq(i,j,k,5)

        dq(i,j,k,1) = one*dq1 + alpha*dq4 + alpha*dq5

        s4 = alpha*(vel(i,j,k,1) + sqrt(g11(i,j))*c(i,j,k))
        s5 = alpha*(vel(i,j,k,1) - sqrt(g11(i,j))*c(i,j,k))
        dq(i,j,k,2) = vel(i,j,k,1)*dq1 + s4*dq4 + s5*dq5

        s4 = alpha*vel(i,j,k,2)
        s5 = s4
        dq(i,j,k,3) = vel(i,j,k,2)*dq1 - rho(i,j,k)*dq3 + s4*dq4 + s5*dq5

        s4 = alpha*vel(i,j,k,3)
        s5 = s4
        dq(i,j,k,4) = vel(i,j,k,3)*dq1 + rho(i,j,k)*dq2 + s4*dq4 + s5*dq5

        s1 = half*qsq(i,j,k)
        s2 = rho(i,j,k)*g_33*vel(i,j,k,3)
        s3 = -rho(i,j,k)*g_22(i,j)*vel(i,j,k,2)
        s4 = alpha*(half*qsq(i,j,k) + c(i,j,k)**2/gm1 + sqrt(g_11(i,j))*c(i,j,k)*vel(i,j,k,1))
        s5 = alpha*(half*qsq(i,j,k) + c(i,j,k)**2/gm1 - sqrt(g_11(i,j))*c(i,j,k)*vel(i,j,k,1))
        dq(i,j,k,5) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5
    enddo
    enddo
    enddo

return
end subroutine Tx_transform


!=======================================================================
!> @brief Multiplies by T_xi^{-1} (conserved to characteristic variables).
subroutine Txinv_transform(n1, n2, n3, dq,  rho, vel, c, qsq, g_11, g_22, g_33)

    use refsandpar_mod
    use constants_mod

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real, dimension(n1,n2,n3)   :: rho, c, qsq
    real, dimension(n1,n2,n3,3) :: vel
    real, dimension(n1,n2)      :: g_11, g_22
    real                        :: g_33

    integer :: i, j, k
    real :: alpha, gm1, s1, s2, s3, s4, s5, dq1, dq2, dq3, dq4, dq5
    real :: onebysqrt2, sqrtg_33, onebyrho, onebyc2

    gm1 = gamma-one
    onebysqrt2 = sqrt(half)
    sqrtg_33 = sqrt(g_33)

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
        onebyrho = 1.d0/rho(i,j,k)
        alpha = onebysqrt2*onebyrho/c(i,j,k)

        dq1 = dq(i,j,k,1)
        dq2 = dq(i,j,k,2)
        dq3 = dq(i,j,k,3)
        dq4 = dq(i,j,k,4)
        dq5 = dq(i,j,k,5)

        onebyc2 = one/c(i,j,k)**2

        s1 = one - half*gm1*qsq(i,j,k)*onebyc2
        s2 = gm1*g_11(i,j)*vel(i,j,k,1)*onebyc2
        s3 = gm1*g_22(i,j)*vel(i,j,k,2)*onebyc2
        s4 = gm1*g_33*vel(i,j,k,3)*onebyc2
        s5 = -gm1*onebyc2
        dq(i,j,k,1) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5

        s1 = -vel(i,j,k,3)*onebyrho
        s4 = onebyrho
        dq(i,j,k,2) = s1*dq1 + s4*dq4

        s1 = vel(i,j,k,2)*onebyrho
        s3 = -onebyrho
        dq(i,j,k,3) = s1*dq1 + s3*dq3

        s1 = alpha*(half*gm1*qsq(i,j,k) - sqrt(g_11(i,j))*c(i,j,k)*vel(i,j,k,1))
        s2 = alpha*(sqrt(g_11(i,j))*c(i,j,k) - gm1*g_11(i,j)*vel(i,j,k,1))
        s3 = -alpha*gm1*g_22(i,j)*vel(i,j,k,2)
        s4 = -alpha*gm1*g_33*vel(i,j,k,3)
        s5 = alpha*gm1
        dq(i,j,k,4) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5

        s1 = alpha*(half*gm1*qsq(i,j,k) + sqrt(g_11(i,j))*c(i,j,k)*vel(i,j,k,1))
        s2 = -alpha*(sqrt(g_11(i,j))*c(i,j,k) + gm1*g_11(i,j)*vel(i,j,k,1))
        s3 = -alpha*gm1*g_22(i,j)*vel(i,j,k,2)
        s4 = -alpha*gm1*g_33*vel(i,j,k,3)
        s5 = alpha*gm1
        dq(i,j,k,5) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5
    enddo
    enddo
    enddo

return
end subroutine Txinv_transform


!=======================================================================
!> @brief Multiplies by the right eigenvector matrix of the z-flux Jacobian.
subroutine Tz_transform(n1, n2, n3, dq,  rho, vel, c, qsq, g33, g_11, g_22, g_33)

    use refsandpar_mod
    use constants_mod

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real, dimension(n1,n2,n3)   :: rho, c, qsq
    real, dimension(n1,n2,n3,3) :: vel
    real, dimension(n1,n2)      :: g_11, g_22
    real                        :: g33, g_33

    integer :: i, j, k
    real :: alpha, gm1, s1, s2, s3, s4, s5, dq1, dq2, dq3, dq4, dq5
    real :: onebysqrt2, onebyrho, sqrtg33, sqrtg_33

    gm1 = gamma-one
    onebysqrt2 = sqrt(half)
    sqrtg33 = sqrt(g33)
    sqrtg_33 = sqrt(g_33)

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
        alpha = rho(i,j,k)*onebysqrt2/c(i,j,k)
        dq1 = dq(i,j,k,1)
        dq2 = dq(i,j,k,2)
        dq3 = dq(i,j,k,3)
        dq4 = dq(i,j,k,4)
        dq5 = dq(i,j,k,5)

        dq(i,j,k,1) = one*dq1 + alpha*dq4 + alpha*dq5

        s4 = alpha*vel(i,j,k,1)
        s5 = s4
        dq(i,j,k,2) = vel(i,j,k,1)*dq1 - rho(i,j,k)*dq2 + s4*dq4 + s5*dq5

        s4 = alpha*vel(i,j,k,2)
        s5 = s4
        dq(i,j,k,3) = vel(i,j,k,2)*dq1 + rho(i,j,k)*dq3 + s4*dq4 + s5*dq5

        s4 = alpha*(vel(i,j,k,3) + sqrtg33*c(i,j,k))
        s5 = alpha*(vel(i,j,k,3) - sqrtg33*c(i,j,k))
        dq(i,j,k,4) = vel(i,j,k,3)*dq1 + s4*dq4 + s5*dq5

        s1 = half*qsq(i,j,k)
        s2 = -rho(i,j,k)*g_11(i,j)*vel(i,j,k,1)
        s3 = rho(i,j,k)*g_22(i,j)*vel(i,j,k,2)
        s4 = alpha*(half*qsq(i,j,k) + c(i,j,k)**2/gm1 + sqrtg_33*c(i,j,k)*vel(i,j,k,3))
        s5 = alpha*(half*qsq(i,j,k) + c(i,j,k)**2/gm1 - sqrtg_33*c(i,j,k)*vel(i,j,k,3))
        dq(i,j,k,5) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5
    enddo
    enddo
    enddo

return
end subroutine Tz_transform



!=======================================================================
!> @brief Multiplies by the inverse eigenvector matrix of the z-flux Jacobian.
subroutine Tzinv_transform(n1, n2, n3, dq,  rho, vel, c, qsq, g_11, g_22, g_33)

    use refsandpar_mod
    use constants_mod

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real, dimension(n1,n2,n3)   :: rho, c, qsq
    real, dimension(n1,n2,n3,3) :: vel
    real, dimension(n1,n2)      :: g_11, g_22
    real                        :: g_33

    integer :: i, j, k
    real :: alpha, gm1, s1, s2, s3, s4, s5, dq1, dq2, dq3, dq4, dq5
    real :: onebysqrt2, sqrtg_33, onebyrho, onebyc2

    gm1 = gamma-one
    onebysqrt2 = sqrt(half)
    sqrtg_33 = sqrt(g_33)

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
        onebyrho = 1.d0/rho(i,j,k)

        alpha = onebyrho*onebysqrt2/c(i,j,k)
        dq1 = dq(i,j,k,1)
        dq2 = dq(i,j,k,2)
        dq3 = dq(i,j,k,3)
        dq4 = dq(i,j,k,4)
        dq5 = dq(i,j,k,5)

        onebyc2 = one/c(i,j,k)**2

        s1 = one - half*gm1*qsq(i,j,k)*onebyc2
        s2 = gm1*g_11(i,j)*vel(i,j,k,1)*onebyc2
        s3 = gm1*g_22(i,j)*vel(i,j,k,2)*onebyc2
        s4 = gm1*g_33*vel(i,j,k,3)*onebyc2
        s5 = -gm1*onebyc2
        dq(i,j,k,1) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5

        s1 = vel(i,j,k,1)*onebyrho
        s2 = -onebyrho
        dq(i,j,k,2) = s1*dq1 + s2*dq2

        s1 = -vel(i,j,k,2)*onebyrho
        s3 = onebyrho
        dq(i,j,k,3) = s1*dq1 + s3*dq3

        s1 = alpha*(half*gm1*qsq(i,j,k) - sqrtg_33*c(i,j,k)*vel(i,j,k,3))
        s2 = -alpha*gm1*g_11(i,j)*vel(i,j,k,1)
        s3 = -alpha*gm1*g_22(i,j)*vel(i,j,k,2)
        s4 = alpha*(sqrtg_33*c(i,j,k) - gm1*g_33*vel(i,j,k,3))
        s5 = alpha*gm1
        dq(i,j,k,4) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5

        s1 = alpha*(half*gm1*qsq(i,j,k) + sqrtg_33*c(i,j,k)*vel(i,j,k,3))
        s2 = -alpha*gm1*g_11(i,j)*vel(i,j,k,1)
        s3 = -alpha*gm1*g_22(i,j)*vel(i,j,k,2)
        s4 = -alpha*(sqrtg_33*c(i,j,k) + gm1*g_33*vel(i,j,k,3))
        s5 = alpha*gm1
        dq(i,j,k,5) = s1*dq1 + s2*dq2 + s3*dq3 + s4*dq4 + s5*dq5
    enddo
    enddo
    enddo

return
end subroutine Tzinv_transform



!=======================================================================
!> @brief Applies N^{-1} = T_xi^{-1} T_zeta between the z and x sweeps.
subroutine Ninv_transform(n1, n2, n3, dq, g_11, g_33)

    use refsandpar_mod
    use constants_mod

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: dq
    real, dimension(n1,n2)      :: g_11
    real                        :: g_33

    integer :: i, j, k
    real    :: halfsqrt, dq1, dq2, dq3, dq4, dq5

    halfsqrt = sqrt(half)

    do k = 1, n3
    do j = 1, n2
    do i = 1, n1
        dq1 = dq(i,j,k,1)
        dq2 = dq(i,j,k,2)
        dq3 = dq(i,j,k,3)
        dq4 = dq(i,j,k,4)
        dq5 = dq(i,j,k,5)

        dq(i,j,k,1) = dq1

        dq(i,j,k,2) = halfsqrt*(dq4 - dq5)/sqrt(g_33)

        dq(i,j,k,3) = -dq3

        dq(i,j,k,4) = -halfsqrt*sqrt(g_11(i,j))*dq2 + half*dq4 + half*dq5

        dq(i,j,k,5) = halfsqrt*sqrt(g_11(i,j))*dq2 + half*dq4 + half*dq5
    enddo
    enddo
    enddo

return
end subroutine Ninv_transform


