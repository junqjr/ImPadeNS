!> @file pade_ops.f90
!! @brief Coefficients of all compact schemes and the serial line operators (interpolation, derivative, 4th derivative, filter) with label-based boundary closures.
!! @see spatial


!=======================================================================
!> @brief Sets the coefficients of all compact schemes: midpoint interpolation, staggered first derivative, collocated 4th derivative, and their boundary closures.
!! @see disc_int, disc_der, disc_d4
subroutine padecoeffs_init()
    use intcoeffs_mod
    use dercoeffs_mod
    implicit none

    real :: rhs, lhs, w3

    ! First evaluate all the coefficients for interpolation

    ! Interior interpolation scheme Lele[JCP]
    alfa_int = 3.d0/10.d0
    p_int=(9.d0+10.d0*alfa_int)/16.d0
    q_int=(-1.d0+6.d0*alfa_int)/16.d0

    ! Coefficients are calculated at the left boundary
    ! Coefficients at the right boundary are the same as the ones at the
    ! left boundary.

    ! The right shifted boundary schemes first
    ! This is a 4th order scheme
    alfahalfR = 0.d0
    ahalfR    = (5.d0-alfahalfR)/16.d0
    bhalfR    = (9.d0*alfahalfR+15.d0)/16.d0
    chalfR    = (9.d0*alfahalfR-5.d0)/16.d0
    dhalfR    = (1.d0-alfahalfR)/16.d0
    ehalfR    = 0.d0

    ! This is a 5th order scheme
!    alfahalfR = 0.d0
!    ahalfR    = 0.2734375
!    bhalfR    = 1.09375
!    chalfR    = -0.546875
!    dhalfR    = 0.21875
!    ehalfR    = -0.0390625

    ! Scheme at point next to the boundary point is not the
    ! interior scheme.  Its a fourth order compact scheme
    alfa3halfR = .25d0
    p3halfR=(9.d0+10.d0*alfa3halfR)/16.d0
    q3halfR=(-1.d0+6.d0*alfa3halfR)/16.d0

    ! Scheme at point next to the boundary point is the
    ! interior scheme if we want the max order of accuracy
!    alfa3halfR = alfa_int
!    p3halfR    = p_int
!    q3halfR    = q_int

!    ! The left shifted boundary schemes next
!    ! 2nd order scheme
!    alfazeroL = 0.d0
!    azeroL    = (3.d0*alfazeroL+15.d0)/8.d0
!    bzeroL    = (3.d0*alfazeroL-5.d0)/4.d0
!    czeroL    = (3.d0-alfazeroL)/8.d0
!    dzeroL    = 0.d0
!    ezeroL    = 0.d0


    ! 4th order scheme
    alfazeroL =  0.d0
    azeroL    =  2.1875
    bzeroL    = -2.1875
    czeroL    =  1.3125
    dzeroL    = -0.3125
    ezeroL    = 0.0d0

    ! 5th order scheme
!    alfazeroL =  0.d0
!    azeroL    =  2.4609375
!    bzeroL    = -3.28125
!    czeroL    =  2.953125
!    dzeroL    = -1.40625
!    ezeroL    =  0.2734375


    ! The point next to the boundary uses the most compact
    ! 4th order scheme
    alfaoneL  = 1.d0/6.d0
    poneL     = (9.d0+10.d0*alfaoneL)/16.d0
    qoneL     = 0.d0


    ! Next evaluate all the coefficients for differentiation

    ! Interior differentiation scheme Lele[JCP]
    alfa_intd = 9.d0/62.d0
    p_intd    = 3.d0*(3.d0-2.d0*alfa_intd)/8.d0
    q_intd    = (22.d0*alfa_intd-1.d0)/24.d0

    ! Coefficients are calculated at the left boundary
    ! Coefficients at the right boundary are the same as the ones at the
    ! left boundary but with appropriate changes in sign

    ! The right shifted boundary schemes first - See supplement to Appendix A in
    ! Global Conservation - Page GC-A-S-1 to GC-A-S-5.
    alfahalfRd = 0.0d0
    ahalfRd    = (alfahalfRd-23.0d0)/24.0d0
    bhalfRd    = (7.0d0-9.0d0*alfahalfRd)/8.0d0
    chalfRd    = (9.0d0*alfahalfRd+1.0d0)/8.0d0
    dhalfRd    = -(1.0d0+alfahalfRd)/24.0d0
    ehalfRd    = 0.d0

!    ! Scheme at point next to the boundary point is not the
!    ! interior scheme.  Its a fourth order compact scheme
!    ! chosen to ensure conservation - See GC-A-S-5 (alfa=37/183)
!    alfa3halfRd = 37.d0/183.d0
!    p3halfRd    = 3.d0*(3.d0-2.d0*alfa3halfRd)/8.d0
!    q3halfRd    = (-1.d0+22.d0*alfa3halfRd)/24.d0

    ! Scheme at point next to the boundary point is the for highest order of accuracy
    alfa3halfRd = alfa_intd
    p3halfRd    = p_intd
    q3halfRd    = q_intd


    ! The left shifted boundary schemes next - See supplement to Appendix A in
    ! Global Conservation - Page GC-A-S-6 to GC-A-S-11.
    ! This is a third order scheme 
    alfazeroLd = 0.0d0
    azeroLd    = -(23.d0*alfazeroLd+71.d0)/24.d0
    bzeroLd    = (7.d0*alfazeroLd+47.d0)/8.d0
    czeroLd    = (alfazeroLd-31.d0)/8.d0
    dzeroLd    = (23.d0-alfazeroLd)/24.d0
    ezeroLd    = 0.d0

!    ! This is a fourth order scheme
!    alfazeroLd = 0.0d0
!    azeroLd    = -3.875
!    bzeroLd    =  9.541666666666666666666666
!    czeroLd    = -9.375
!    dzeroLd    =  4.625
!    ezeroLd    = -0.916666666666666666666666

    ! The point next to the boundary uses the most compact
    ! 4th order scheme
    alfaoneLd  = 1.d0/22.d0
    poneLd     = 3.d0*(3.d0-2.d0*alfaoneLd)/8.d0
    qoneLd     = 0.d0

!    ! The node which is next to the point next to the boundary does
!    ! not use the interior scheme
!    ! There is one free parameter and we choose that to be the weight
!    ! assigned to this node.  We pick the value 1.1 here.
!    w3=1.1d0
!    rhs=(1.d0/24.d0)*(22.d0-alfazeroLd)*(w3-1.d0)+alfa_intd*&
!        (alfazeroLd-34.d0)/12.d0-(22.d0*alfa_intd-1.d0)* &
!        (23.d0-alfazeroLd)/(24.d0**2)
!    lhs=w3*(alfazeroLd-34.d0)/12.d0
!    alfatwoLd = rhs/lhs
!    qtwoLd    = (22.d0*alfatwoLd-1.d0)/24.d0
!    ptwoLd    = 3.d0*(3.d0-2.d0*alfatwoLd)/8.d0

    ! The node which is next to the point next to the boundary uses the
    ! interior scheme for highest order of accuracy
    alfatwoLd = alfa_intd
    ptwoLd    = p_intd
    qtwoLd    = q_intd



    ! Coefficients for collocated fourth derivative

    ! Interior points first
    ! This is a 4th order compact scheme
    alfa4c = 1.d0/4.d0
    qder4c = 0.d0
    pder4c = 3.0/2.0

    ! The first boundary point
    ! This is a 2nd order explicit scheme
    a4c1 = 3.d0
    b4c1 = -14.d0
    c4c1 = 26.d0
    d4c1 = -24.d0
    e4c1 = 11.d0
    f4c1 = -2

    ! The second boundary point next
    ! This is a 2nd order explicit scheme
    a4c2 = 2.d0
    b4c2 = -9.d0
    c4c2 = 16.d0
    d4c2 = -14.d0
    e4c2 = 6.d0
    f4c2 = -1.d0

return
end subroutine padecoeffs_init



!=======================================================================
!> @brief Compact midpoint interpolation along lines (serial), with label-based boundary closures and holes.
!! @see disc_int
subroutine pade_int(n, lot, g, dg, lrflag, pnflag, node_labels, haveHoles)

    use intcoeffs_mod

    implicit none

    character(len=1)             :: lrflag, pnflag
    logical                      :: haveHoles
    integer                      :: n, lot
    real, dimension(lot,n)       :: g, dg
    integer, dimension(lot,n)    :: node_labels

    real, dimension(lot,n)       :: a, b, c
    real, dimension(lot,n+8)     :: padg
    integer                      :: i, j, k, jbeg, jend
    integer                      :: info
    integer, allocatable         :: ipiv(:)
    real, allocatable            :: alu(:), blu(:), clu(:), dlu(:), dghat(:,:)



    ! I haven't implemented the fast hole-free version when pnflag == 'P'. Force the use of slower version.
    if(pnflag == 'P' .or. pnflag == 'p') haveHoles = .true.

    ! Pad the g matrix so as to allow the periodic case
    padg(:,1:4)     = g(:,n-3:n)
    padg(:,5:n+4)   = g(:,:)
    padg(:,n+5:n+8) = g(:,1:4)

    b(:,:) = 1.0

    jbeg = 1
    jend = n

    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then

          do j=jbeg,jend
             k = j + 4
          do i=1,lot
             select case (node_labels(i,j))
             case (0)
                a(i,j)  = 0.0
                c(i,j)  = 0.0
                dg(i,j) = .000001
             case (-1)
                a(i,j)  = alfahalfR
                c(i,j)  = 0.0
                dg(i,j) = ahalfR*padg(i,k)   + bhalfR*padg(i,k-1) + &
                          chalfR*padg(i,k-2) + dhalfR*padg(i,k-3) + &
                          ehalfR*padg(i,k-4)
             case (-2)
                a(i,j)  = alfa3halfR
                c(i,j)  = alfa3halfR
                dg(i,j) = p3halfR*(padg(i,k)   + padg(i,k-1)) + &
                          q3halfR*(padg(i,k+1) + padg(i,k-2))
             case (1)
                a(i,j)  = 0.0
                c(i,j)  = alfazeroL
                dg(i,j) = azeroL*padg(i,k)   + bzeroL*padg(i,k+1) + &
                          czeroL*padg(i,k+2) + dzeroL*padg(i,k+3) + &
                          ezeroL*padg(i,k+4)
             case (2)
                a(i,j)  = alfaoneL
                c(i,j)  = alfaoneL
                dg(i,j) = poneL*(padg(i,k) + padg(i,k-1))
             case default
                a(i,j)  = alfa_int
                c(i,j)  = alfa_int
                dg(i,j) = q_int*(padg(i,k+1) + padg(i,k-2)) + &
                          p_int*(padg(i,k)   + padg(i,k-1))
             end select
          enddo
          enddo

          ! Solve the tridiagonal system
          if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
            call triPeriodicM(a, b, c, dg, n, lot)
          else
            call triDiagonalM(a, b, c, dg, n, lot)
          endif

        else

           allocate(alu(n-1), blu(n), clu(n-1), dlu(n-2), ipiv(n))
           allocate(dghat(n,lot))

           ! Assign the LHS matrix
           alu(1:n-1) = alfa_int
           blu(1:n)   = 1.d0
           clu(1:n-1) = alfa_int

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 4
              dghat(j,:) = q_int*(padg(:,k+1) + padg(:,k-2)) + &
                        p_int*(padg(:,k)   + padg(:,k-1))
           enddo
           
           ! Take care of boundary nodes
           alu(1) = alfaoneL
           alu(n-1) = alfahalfR
           alu(n-2) = alfa3halfR

           clu(1) = alfazeroL
           clu(2) = alfaoneL
           clu(n-1) = alfa3halfR

           k = 5
           dghat(1,:) = azeroL*padg(:,k)   + bzeroL*padg(:,k+1) + &
                        czeroL*padg(:,k+2) + dzeroL*padg(:,k+3) + &
                        ezeroL*padg(:,k+4)

           k = 6
           dghat(2,:) = poneL*(padg(:,k) + padg(:,k-1))

           k = n + 4
           dghat(n,:) = ahalfR*padg(:,k)   + bhalfR*padg(:,k-1) + &
                        chalfR*padg(:,k-2) + dhalfR*padg(:,k-3) + &
                        ehalfR*padg(:,k-4)

           k = n + 3
           dghat(n-1,:) = p3halfR*(padg(:,k)   + padg(:,k-1)) + &
                          q3halfR*(padg(:,k+1) + padg(:,k-2))

           ! Do LU decomposition of the LHS matrix
           call DGTTRF(n, alu, blu, clu, dlu, ipiv, info)

           ! Call the back substitution routine
           call DGTTRS('N', n, lot, alu, blu, clu, dlu, ipiv, dghat, n, info)

           ! Transpose
           do j = 1, n
           do i = 1, lot
              dg(i,j) = dghat(j,i)
           enddo
           enddo

           deallocate(alu, blu, clu, dlu, ipiv)
           deallocate(dghat)

        endif

    endif



    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then

           do j=jbeg,jend
              k = j + 4
           do i=1,lot
              select case (node_labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 dg(i,j) = .000001
              case (-1)
                 a(i,j)  = alfazeroL
                 c(i,j)  = 0
                 dg(i,j) = azeroL*padg(i,k)   + bzeroL*padg(i,k-1) + &
                           czeroL*padg(i,k-2) + dzeroL*padg(i,k-3) + &
                           ezeroL*padg(i,k-4)
              case (-2)
                 a(i,j)  = alfaoneL
                 c(i,j)  = alfaoneL
                 dg(i,j) = poneL*(padg(i,k+1) + padg(i,k))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfahalfR
                 dg(i,j) = ahalfR*padg(i,k)   + bhalfR*padg(i,k+1) + &
                           chalfR*padg(i,k+2) + dhalfR*padg(i,k+3) + &
                           ehalfR*padg(i,k+4)
              case (2)
                 a(i,j)  = alfa3halfR
                 c(i,j)  = alfa3halfR
                 dg(i,j) = q3halfR*(padg(i,k+2) + padg(i,k-1)) + &
                           p3halfR*(padg(i,k+1) + padg(i,k))
              case default
                 a(i,j)  = alfa_int
                 c(i,j)  = alfa_int
                 dg(i,j) = q_int*(padg(i,k+2) + padg(i,k-1)) + &
                           p_int*(padg(i,k+1) + padg(i,k))
              end select
           enddo
           enddo

           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call triPeriodicM(a, b, c, dg, n, lot)
           else
             call triDiagonalM(a, b, c, dg, n, lot)
           endif

        else

           allocate(alu(n-1), blu(n), clu(n-1), dlu(n-2), ipiv(n))
           allocate(dghat(n,lot))

           ! Assign the LHS matrix
           alu(1:n-1) = alfa_int
           blu(1:n)   = 1.d0
           clu(1:n-1) = alfa_int

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 4
              dghat(j,:) = q_int*(padg(:,k+2) + padg(:,k-1)) + &
                           p_int*(padg(:,k+1) + padg(:,k))
          enddo

          ! Take care of boundary nodes
          alu(1) = alfa3halfR
          alu(n-2) = alfaoneL
          alu(n-1) = alfazeroL

          clu(1) = alfahalfR
          clu(2) = alfa3halfR
          clu(n-1) = alfaoneL

          k = 5
          dghat(1,:) = ahalfR*padg(:,k)   + bhalfR*padg(:,k+1) + &
                       chalfR*padg(:,k+2) + dhalfR*padg(:,k+3) + &
                       ehalfR*padg(:,k+4)

          k = 6
          dghat(2,:) = q3halfR*(padg(:,k+2) + padg(:,k-1)) + &
                       p3halfR*(padg(:,k+1) + padg(:,k))

          k = n + 3
          dghat(n-1,:) = poneL*(padg(:,k+1) + padg(:,k))

          k = n + 4
          dghat(n,:) = azeroL*padg(:,k)   + bzeroL*padg(:,k-1) + &
                       czeroL*padg(:,k-2) + dzeroL*padg(:,k-3) + &
                       ezeroL*padg(:,k-4)

          ! Do LU decomposition of the LHS matrix
          call DGTTRF(n, alu, blu, clu, dlu, ipiv, info)

           ! Call the back substitution routine
           call DGTTRS('N', n, lot, alu, blu, clu, dlu, ipiv, dghat, n, info)

           ! Transpose
           do j = 1, n
           do i = 1, lot
              dg(i,j) = dghat(j,i)
           enddo
           enddo

           deallocate(alu, blu, clu, dlu, ipiv)
           deallocate(dghat)

        endif

    endif


return
end subroutine pade_int




!=======================================================================
!> @brief Compact staggered first derivative along lines (serial).
!! @see disc_der
subroutine pade_der(n, lot, g, dg, lrflag, pnflag, node_labels, ds, haveHoles)

    use dercoeffs_mod

    implicit none

    character(len=1)             :: lrflag, pnflag
    logical                      :: haveHoles
    integer                      :: n, lot
    real                         :: ds, dsinv
    real, dimension(lot,n)       :: g, dg
    integer, dimension(lot,n)    :: node_labels

    real, dimension(lot,n)       :: a, b, c
    real, dimension(lot,n+8)     :: padg
    integer                      :: i, j, k, jbeg, jend
    integer                      :: info
    integer, allocatable         :: ipiv(:)
    real, allocatable            :: alu(:), blu(:), clu(:), dlu(:), dghat(:,:)


    ! I haven't implemented the fast hole-free version when pnflag == 'P'. Force the use of slower version.
    if(pnflag == 'P' .or. pnflag == 'p') haveHoles = .true.


    ! Pad the g matrix so as to allow the periodic case
    padg(:,1:4)     = g(:,n-3:n)
    padg(:,5:n+4)   = g(:,:)
    padg(:,n+5:n+8) = g(:,1:4)


    b(:,:) = 1.0

    jbeg = 1
    jend = n

    dsinv = 1.d0/ds

    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then


        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then

           do j=jbeg,jend
              k = j + 4
           do i=1,lot
              select case (node_labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 dg(i,j) = 0.0
              case (-1)
                 a(i,j)  = alfahalfRd
                 c(i,j)  = 0.0
                 dg(i,j) = -ahalfRd*padg(i,k)   - bhalfRd*padg(i,k-1)  &
                           -chalfRd*padg(i,k-2) - dhalfRd*padg(i,k-3)  &
                           -ehalfRd*padg(i,k-4)
              case (-2)
                 a(i,j)  = alfa3halfRd
                 c(i,j)  = alfa3halfRd
                 dg(i,j) = p3halfRd*(padg(i,k)   - padg(i,k-1)) + &
                           q3halfRd*(padg(i,k+1) - padg(i,k-2))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfazeroLd
                 dg(i,j) = azeroLd*padg(i,k)   + bzeroLd*padg(i,k+1) + &
                           czeroLd*padg(i,k+2) + dzeroLd*padg(i,k+3) + &
                           ezeroLd*padg(i,k+4)
              case (2)
                 a(i,j)  = alfaoneLd
                 c(i,j)  = alfaoneLd
                 dg(i,j) = poneLd*(padg(i,k) - padg(i,k-1))
              case (3)
                 a(i,j)  = alfatwoLd
                 c(i,j)  = alfatwoLd
                 dg(i,j) = qtwoLd*(padg(i,k+1) - padg(i,k-2)) + &
                           ptwoLd*(padg(i,k)   - padg(i,k-1))
              case default
                 a(i,j)  = alfa_intd
                 c(i,j)  = alfa_intd
                 dg(i,j) = q_intd*(padg(i,k+1) - padg(i,k-2)) + &
                           p_intd*(padg(i,k)   - padg(i,k-1))
              end select
           enddo
           enddo

           dg = dg*dsinv
    
           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call triPeriodicM(a, b, c, dg, n, lot)
           else
             call triDiagonalM(a, b, c, dg, n, lot)
           endif

        else

           allocate(alu(n-1), blu(n), clu(n-1), dlu(n-2), ipiv(n))
           allocate(dghat(n,lot))

           ! Assign the LHS matrix
           alu(1:n-1) = alfa_intd
           blu(1:n)   = 1.d0
           clu(1:n-1) = alfa_intd

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 4
              dghat(j,:) = q_intd*(padg(:,k+1) - padg(:,k-2)) + &
                           p_intd*(padg(:,k)   - padg(:,k-1))
           enddo

           ! Take care of boundary nodes
           alu(1) = alfaoneLd
           alu(2) = alfatwoLd
           alu(n-2) = alfa3halfRd
           alu(n-1) = alfahalfRd

           clu(1) = alfazeroLd
           clu(2) = alfaoneLd
           clu(3) = alfatwoLd
           clu(n-1) = alfa3halfRd

           k = 5
           dghat(1,:) = azeroLd*padg(:,k)   + bzeroLd*padg(:,k+1) + &
                        czeroLd*padg(:,k+2) + dzeroLd*padg(:,k+3) + &
                        ezeroLd*padg(:,k+4)

           k = 6
           dghat(2,:) = poneLd*(padg(:,k) - padg(:,k-1))

           k = 7
           dghat(3,:) = qtwoLd*(padg(:,k+1) - padg(:,k-2)) + &
                        ptwoLd*(padg(:,k)   - padg(:,k-1))

           k = n + 3
           dghat(n-1,:) = p3halfRd*(padg(:,k)   - padg(:,k-1)) + &
                          q3halfRd*(padg(:,k+1) - padg(:,k-2))

           k = n + 4
           dghat(n,:) = -ahalfRd*padg(:,k)   - bhalfRd*padg(:,k-1)  &
                        -chalfRd*padg(:,k-2) - dhalfRd*padg(:,k-3)  &
                        -ehalfRd*padg(:,k-4)

           dghat = dghat*dsinv

           ! Do LU decomposition of the LHS matrix
           call DGTTRF(n, alu, blu, clu, dlu, ipiv, info)

           ! Call the back substitution routine
           call DGTTRS('N', n, lot, alu, blu, clu, dlu, ipiv, dghat, n, info)

           ! Transpose
           do j = 1, n
           do i = 1, lot
              dg(i,j) = dghat(j,i)
           enddo
           enddo

           deallocate(alu, blu, clu, dlu, ipiv)
           deallocate(dghat)

        endif

    endif


    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then

           do j=jbeg,jend
              k = j + 4
           do i=1,lot
              select case (node_labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 dg(i,j) = 0.0
              case (-1)
                 a(i,j)  = alfazeroLd
                 c(i,j)  = 0
                 dg(i,j) = -azeroLd*padg(i,k)   - bzeroLd*padg(i,k-1) &
                           -czeroLd*padg(i,k-2) - dzeroLd*padg(i,k-3) &
                           -ezeroLd*padg(i,k-4)
              case (-2)
                 a(i,j)  = alfaoneLd
                 c(i,j)  = alfaoneLd
                 dg(i,j) = poneLd*(padg(i,k+1) - padg(i,k))
              case (-3)
                 a(i,j)  = alfatwoLd
                 c(i,j)  = alfatwoLd
                 dg(i,j) = qtwoLd*(padg(i,k+2) - padg(i,k-1)) + &
                           ptwoLd*(padg(i,k+1) - padg(i,k))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfahalfRd
                 dg(i,j) = ahalfRd*padg(i,k)   + bhalfRd*padg(i,k+1) + &
                           chalfRd*padg(i,k+2) + dhalfRd*padg(i,k+3) + &
                           ehalfRd*padg(i,k+4)
              case (2)
                 a(i,j)  = alfa3halfRd
                 c(i,j)  = alfa3halfRd
                 dg(i,j) = q3halfRd*(padg(i,k+2) - padg(i,k-1)) + &
                           p3halfRd*(padg(i,k+1) - padg(i,k))
              case default
                 a(i,j)  = alfa_intd
                 c(i,j)  = alfa_intd
                 dg(i,j) = q_intd*(padg(i,k+2) - padg(i,k-1)) + &
                           p_intd*(padg(i,k+1) - padg(i,k))
              end select
           enddo
           enddo
   
           dg = dg*dsinv
       
           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call triPeriodicM(a, b, c, dg, n, lot)
           else
             call triDiagonalM(a, b, c, dg, n, lot)
           endif

        else

           allocate(alu(n-1), blu(n), clu(n-1), dlu(n-2), ipiv(n))
           allocate(dghat(n,lot))

           ! Assign the LHS matrix
           alu(1:n-1) = alfa_intd
           blu(1:n)   = 1.d0
           clu(1:n-1) = alfa_intd

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 4
              dghat(j,:) = q_intd*(padg(:,k+2) - padg(:,k-1)) + &
                           p_intd*(padg(:,k+1) - padg(:,k))
           enddo

           ! Take care of boundary nodes
           alu(1) = alfa3halfRd
           alu(n-3) = alfatwoLd
           alu(n-2) = alfaoneLd
           alu(n-1) = alfazeroLd

           clu(1) = alfahalfRd
           clu(2) = alfa3halfRd
           clu(n-2) = alfatwoLd
           clu(n-1) = alfaoneLd

           k = 5
           dghat(1,:) = ahalfRd*padg(:,k)   + bhalfRd*padg(:,k+1) + &
                        chalfRd*padg(:,k+2) + dhalfRd*padg(:,k+3) + &
                        ehalfRd*padg(:,k+4)

           k = 6
           dghat(2,:) = q3halfRd*(padg(:,k+2) - padg(:,k-1)) + &
                        p3halfRd*(padg(:,k+1) - padg(:,k))

           k = n + 2
           dghat(n-2,:) = qtwoLd*(padg(:,k+2) - padg(:,k-1)) + &
                          ptwoLd*(padg(:,k+1) - padg(:,k))

           k = n + 3
           dghat(n-1,:) = poneLd*(padg(:,k+1) - padg(:,k))

           k = n + 4
           dghat(n,:) = -azeroLd*padg(:,k)   - bzeroLd*padg(:,k-1) &
                        -czeroLd*padg(:,k-2) - dzeroLd*padg(:,k-3) &
                        -ezeroLd*padg(:,k-4)

           dghat = dghat*dsinv

           ! Do LU decomposition of the LHS matrix
           call DGTTRF(n, alu, blu, clu, dlu, ipiv, info)

           ! Call the back substitution routine
           call DGTTRS('N', n, lot, alu, blu, clu, dlu, ipiv, dghat, n, info)

           ! Transpose
           do j = 1, n
           do i = 1, lot
              dg(i,j) = dghat(j,i)
           enddo
           enddo

           deallocate(alu, blu, clu, dlu, ipiv)
           deallocate(dghat)

        endif

    endif

return
end subroutine pade_der




!=======================================================================
!> @brief Compact collocated fourth derivative along lines (serial), for the LAD coefficients.
!! @see disc_d4
subroutine pade_der4coll(n, lot, g, dg, pnflag, node_labels, ds, haveHoles)
! ----------------------------------------------------------------------
! This subroutine computes 4th order collocated derivative using
! compact scheme for use with artificial-viscosity/artificial-diffusivity
! formulations for shock capturing.
!
! R. Bhaskaran, April 7th, 2008
! ----------------------------------------------------------------------

    use dercoeffs_mod

    implicit none

    ! Procedure Variables
    character(len=1)             :: pnflag
    logical                      :: haveHoles
    integer                      :: n, lot
    real                         :: ds
    real, dimension(lot,n)       :: g, dg
    integer, dimension(lot,n)    :: node_labels

    ! Local Variables
    real                         :: dsinv
    real, dimension(lot,n)       :: a, b, c
    real, dimension(lot,n+10)    :: padg
    integer                      :: i, j, k, jbeg, jend
    integer                      :: info
    integer, allocatable         :: ipiv(:)
    real, allocatable            :: alu(:), blu(:), clu(:), dlu(:), dghat(:,:)



    ! I haven't implemented the fast hole-free version when pnflag == 'P'. Force the use of slower version.
    if(pnflag == 'P' .or. pnflag == 'p') haveHoles = .true.

    ! Pad the g matrix so as to allow the periodic case
    padg(:,1:5)      = g(:,n-4:n)
    padg(:,6:n+5)    = g(:,:)
    padg(:,n+6:n+10) = g(:,1:5)


    b(:,:) = 1.0

    jbeg = 1
    jend = n


    if(haveHoles) then
       do j = jbeg, jend
          k = j + 5
       do i = 1, lot
          select case(node_labels(i,j))
          case(0)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = 0.d0
          case(1)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = a4c1*padg(i,k)   + b4c1*padg(i,k+1) + c4c1*padg(i,k+2) + &
                       d4c1*padg(i,k+3) + e4c1*padg(i,k+4) + f4c1*padg(i,k+5)
          case(2)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = a4c2*padg(i,k-1) + b4c2*padg(i,k)   + c4c2*padg(i,k+1) + &
                       d4c2*padg(i,k+2) + e4c2*padg(i,k+3) + f4c2*padg(i,k+4)
          case(-1)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = -a4c1*padg(i,k)   - b4c1*padg(i,k-1) - c4c1*padg(i,k-2) - &
                        d4c1*padg(i,k-3) - e4c1*padg(i,k-4) - f4c1*padg(i,k-5)
          case(-2)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = -a4c2*padg(i,k+1) - b4c2*padg(i,k)   - c4c2*padg(i,k-1) - &
                        d4c2*padg(i,k-2) - e4c2*padg(i,k-3) - f4c2*padg(i,k-4)
          case default
             a(i,j)  = alfa4c
             c(i,j)  = alfa4c
             dg(i,j) = qder4c*(padg(i,k+3) - 9.d0*padg(i,k+1) + 16.d0*padg(i,k) &
                              - 9.d0*padg(i,k-1) + padg(i,k-3)) + &
                       pder4c*(padg(i,k+2) - 4.d0*padg(i,k+1) + 6.d0*padg(i,k)  &
                              - 4.d0*padg(i,k-1) + padg(i,k-2))
          end select
       enddo
       enddo

       dsinv = 1.d0/ds
       dg = dg*dsinv**4

       ! Solve the tridiagonal system
       if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
         call triPeriodicM(a, b, c, dg, n, lot)
       else
         call triDiagonalM(a, b, c, dg, n, lot)
       endif

    else

       allocate(alu(n-1), blu(n), clu(n-1), dlu(n-2), ipiv(n))
       allocate(dghat(n,lot))

       ! Assign the LHS matrix
       alu(1:n-1) = alfa4c
       blu(1:n)   = 1.d0
       clu(1:n-1) = alfa4c

       ! Now evaluate the rhs
       do j = 1, n
          k = j + 5
          dghat(j,:) = qder4c*(padg(:,k+3) - 9.d0*padg(:,k+1) + 16.d0*padg(:,k) &
                              - 9.d0*padg(:,k-1) + padg(:,k-3)) + &
                       pder4c*(padg(:,k+2) - 4.d0*padg(:,k+1) + 6.d0*padg(:,k)  &
                              - 4.d0*padg(:,k-1) + padg(:,k-2))
       enddo

       ! Take care of boundary nodes
       alu(1) = 0.d0
       clu(1:2) = 0.d0

       alu(n-2:n-1) = 0.d0
       clu(n-1) = 0.d0

       k = 6
       dghat(1,:) = a4c1*padg(:,k)   + b4c1*padg(:,k+1) + c4c1*padg(:,k+2) + &
                    d4c1*padg(:,k+3) + e4c1*padg(:,k+4) + f4c1*padg(:,k+5)

       k = 7
       dghat(2,:) = a4c2*padg(:,k-1) + b4c2*padg(:,k)   + c4c2*padg(:,k+1) + &
                    d4c2*padg(:,k+2) + e4c2*padg(:,k+3) + f4c2*padg(:,k+4)

       k = n + 4
       dghat(n-1,:) = -a4c2*padg(:,k+1) - b4c2*padg(:,k)   - c4c2*padg(:,k-1) - &
                       d4c2*padg(:,k-2) - e4c2*padg(:,k-3) - f4c2*padg(:,k-4)

       k = n + 5
       dghat(n,:) = -a4c1*padg(:,k)   - b4c1*padg(:,k-1) - c4c1*padg(:,k-2) - &
                     d4c1*padg(:,k-3) - e4c1*padg(:,k-4) - f4c1*padg(:,k-5)

       dsinv = 1.d0/ds
       dghat = dghat*dsinv**4

       ! Do LU decomposition of the LHS matrix
       call DGTTRF(n, alu, blu, clu, dlu, ipiv, info)

       ! Call the back substitution routine
       call DGTTRS('N', n, lot, alu, blu, clu, dlu, ipiv, dghat, n, info)

       ! Transpose
       do j = 1, n
       do i = 1, lot
          dg(i,j) = dghat(j,i)
       enddo
       enddo

       deallocate(alu, blu, clu, dlu, ipiv)
       deallocate(dghat)

    endif

return
end subroutine pade_der4coll




!=======================================================================
! sixth order pade filter. -.5 < alfa < .5 is the filter strength. 
! alfa = -.5 is the strongest, alfa = .5 is no filtering
!
!> @brief Sixth-order compact low-pass filter along lines with Visbal-Gaitonde boundary filters (serial).
!! @see disc_filter
subroutine pade_filt_everywhere(n, lot, g, alfa, pnflag, node_labels)

    implicit none

    character*1               :: pnflag
    integer                   :: n, lot
    integer, dimension(lot,n) :: node_labels
    real                      :: alfa
    real, dimension(lot,n)    :: g

    ! Local variables
    integer                   :: i, j, k, jbeg, jend
    real                      :: c0, c1, c2, c3
    real                      :: c12, c22, c32, c42, c52, c62, c72
    real                      :: c13, c23, c33, c43, c53, c63, c73
    real, dimension(lot,n)    :: gfilt, a, b, c
    real, dimension(lot,n+10) :: padg


    ! Interior filter coefficients, 6th order (see Nagarajan's thesis, page 67)
    c0   = (11.d0 + 10.d0*alfa)/16.d0
    c1   = (15.d0 + 34.d0*alfa)/32.d0
    c2   = (-3.d0 + 6.d0*alfa)/16.d0
    c3   = (1.d0 - 2.d0*alfa)/32.d0

    ! Visbal & Gaitonde's boundary filters (AIAA J., Vol. 38, No. 11, 2000)
    ! ... 2nd point from boundary (6th order filter)
    c12 = (1.d0 + 62.d0*alfa)/64.d0
    c22 = (29.d0 + 6.d0*alfa)/32.d0
    c32 = (15.d0 + 34.d0*alfa)/64.d0
    c42 = (-5.d0 + 10.d0*alfa)/16.d0
    c52 = (15.d0 - 30.d0*alfa)/64.d0
    c62 = (-3.d0 + 6.d0*alfa)/32.d0
    c72 = (1.d0 -2.d0*alfa)/64.d0

    ! ... 2nd point from boundary (4th order filter)
!    c12 = (1.d0 + 14.d0*alfa)/16.d0
!    c22 = (3.d0 + 2.d0*alfa)/4.d0
!    c32 = (3.d0 + 2.d0*alfa)/8.d0
!    c42 = (-1.d0 + 2.d0*alfa)/4.d0
!    c52 = (1.d0 - 2.d0*alfa)/16.d0
!    c62 = 0.d0
!    c72 = 0.d0


    ! ... 3nd point from boundary (6th order filter)
    c13 = (-1.d0 + 2.d0*alfa)/64.d0
    c23 = (3.d0 + 26.d0*alfa)/32.d0
    c33 = (49.d0 + 30.d0*alfa)/64.d0
    c43 = (5.d0 + 6.d0*alfa)/16.d0
    c53 = (-15.d0 + 30.d0*alfa)/64.d0
    c63 = (3.d0 - 6.d0*alfa)/32.d0
    c73 = (-1.d0 + 2.d0*alfa)/64.d0




    ! Pad the g matrix so as to allow the periodic case
    padg(:,1:5)      = g(:,n-4:n)
    padg(:,6:n+5)    = g(:,:)
    padg(:,n+6:n+10) = g(:,1:5)


    b = 1.d0

    jbeg = 1
    jend = n

    do j = jbeg, jend
       k = j + 5
    do i = 1, lot
       select case (node_labels(i,j))
         case(0)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = padg(i,k)
         case(-1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            !gfilt(i,j) = 15.d0/16.d0*padg(i,k) + (4.d0*padg(i,k-1) - 6.d0*padg(i,k-2) + 4.d0*padg(i,k-3) - &
            !             padg(i,k-4))/16.d0
            gfilt(i,j) = padg(i,k)
         case(-2)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 3.d0/4.d0*padg(i,k) + (padg(i,k+1) + 6.d0*padg(i,k-1) - 4.d0*padg(i,k-2) + &
            !             padg(i,k-3))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c12*padg(i,k+1) + c22*padg(i,k)   + c32*padg(i,k-1) + c42*padg(i,k-2) + &
                         c52*padg(i,k-3) + c62*padg(i,k-4) + c72*padg(i,k-5)
         case(-3)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 5.d0/8.d0*padg(i,k) + (-padg(i,k+2) + 4.d0*padg(i,k+1) + 4.d0*padg(i,k-1) - &
            !             padg(i,k-2))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c13*padg(i,k+2) + c23*padg(i,k+1) + c33*padg(i,k) + c43*padg(i,k-1) + &
                         c53*padg(i,k-2) + c63*padg(i,k-3) + c73*padg(i,k-4)
         case(1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            !gfilt(i,j) = 15.d0/16.d0*padg(i,k) + (4.d0*padg(i,k+1) - 6.d0*padg(i,k+2) + 4.d0*padg(i,k+3) - &
            !             padg(i,k+4))/16.d0
            gfilt(i,j) = padg(i,k)
         case(2)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 3.d0/4.d0*padg(i,k) + (padg(i,k-1) + 6.d0*padg(i,k+1) - 4.d0*padg(i,k+2) + &
            !             padg(i,k+3))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c12*padg(i,k-1) + c22*padg(i,k)   + c32*padg(i,k+1) + c42*padg(i,k+2) + &
                         c52*padg(i,k+3) + c62*padg(i,k+4) + c72*padg(i,k+5)
         case(3)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 5.d0/8.d0*padg(i,k) + (-padg(i,k-2) + 4.d0*padg(i,k-1) + 4.d0*padg(i,k+1) - &
            !             padg(i,k+2))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c13*padg(i,k-2) + c23*padg(i,k-1) + c33*padg(i,k) + c43*padg(i,k+1) + &
                         c53*padg(i,k+2) + c63*padg(i,k+3) + c73*padg(i,k+4)
         case default
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c0*padg(i,k) + 0.5*c1*(padg(i,k-1) + padg(i,k+1)) + &
                         0.5*c2*(padg(i,k-2) + padg(i,k+2)) + 0.5*c3*(padg(i,k-3) + padg(i,k+3))
       end select
    enddo
    enddo

    ! Solve the tridiagonal system
    if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
      call triPeriodicM(a, b, c, gfilt, n, lot)
    else
      call triDiagonalM(a, b, c, gfilt, n, lot)
    endif

    g = gfilt

return
end subroutine pade_filt_everywhere



