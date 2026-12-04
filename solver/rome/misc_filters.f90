!> @file misc_filters.f90
!! @brief Periodic x filter and wall-normal filter with graded strength (implicit blocks).
!! @see disc_filter


! Provisional legacy routines for filtering without holes - 
! should use the new hole aware filters

!> @brief Periodic compact filter along x (calls zfilt on transposed lines); only valid for grids periodic in x.
!! @see disc_filter
subroutine xfilt(n, lot, g, alfa, icomm)

    implicit none
    include 'mpif.h'

    integer                :: n, lot, icomm
    real, dimension(n,lot) :: g
    real, dimension(lot,n) :: gtran
    integer                :: i,j
    real                   :: alfa

    do i=1,n
       do j=1,lot
          gtran(j,i) = g(i,j)
       enddo
    enddo

    call zfilt(lot, n, gtran, alfa, icomm)

    do j=1,lot
       do i=1,n
          g(i,j) = gtran(j,i)
       enddo
    enddo

end subroutine xfilt


!> @brief Wall-normal compact filter whose strength is ramped over nfilt points near the selected ends (implicit blocks: outer boundary only).
!! @see disc_filter
subroutine yfilt(n1, n2, n3, g, nfilt, alfamin, lflag, uflag)
    implicit none

    integer                   :: n1, n2, n3
    real                      :: alfamin
    real, dimension(n1,n2,n3) :: g
    logical                   :: lflag, uflag

    real, allocatable         :: gfilt(:,:,:)
    real, allocatable         :: a(:), b(:), c(:), d(:), coef0(:), coef1(:), coef2(:), coef3(:)
    integer, allocatable      :: ipiv(:)

    integer                   :: i, j, k, n, nfilt, info, n13


    n = n2
    n13 = n1*n3

    allocate(a(n-1), b(n), c(n-1), d(n-2), coef0(n), coef1(n), coef2(n), coef3(n))
    allocate(gfilt(n,n1,n3))
    allocate(ipiv(n))

    a = 0.d0
    b = 1.d0
    c = 0.d0
    coef0 = 1.d0
    coef1 = 0.d0
    coef2 = 0.d0
    coef3 = 0.d0

    if (lflag) then
    do i=4,nfilt-1
        a(i-1) = 0.5d0 - (0.5-alfamin)*dble(nfilt-i)/dble(nfilt-1)
        c(i)   = a(i-1)

        coef0(i) = (11.d0 + 10.d0*a(i-1))/16.d0
        coef1(i) = (15.d0 + 34.d0*a(i-1))/32.d0
        coef2(i) = (-3.d0 + 6.d0*a(i-1))/16.d0
        coef3(i) = (1.d0 - 2.d0*a(i-1))/32.d0
    enddo
    endif

    if (uflag) then
    do i=n-nfilt+1,n-3
        a(i-1) = 0.5d0 - (0.5-alfamin)*dble(i-(n-nfilt+1))/dble(nfilt-1)
        !a(i-1) = alfamin
        c(i)   = a(i-1)

        coef0(i) = (11.d0 + 10.d0*a(i-1))/16.d0
        coef1(i) = (15.d0 + 34.d0*a(i-1))/32.d0
        coef2(i) = (-3.d0 + 6.d0*a(i-1))/16.d0
        coef3(i) = (1.d0 - 2.d0*a(i-1))/32.d0
    enddo
    endif

    ! First grid point
    c(1) = 0.d0

    ! Second grid point
    a(1) = 0.d0
    c(2) = 0.d0

    ! Third grid point
    a(2) = 0.d0
    c(3) = 0.d0

    ! Last grid point
    a(n-1) = 0.d0

    ! Second from last grid point
    a(n-2) = 0.d0
    c(n-1) = 0.d0

    ! Third from last grid point
    a(n-3) = 0.d0
    c(n-2) = 0.d0

    ! Do the LU decomposition
    call DGTTRF(n, a, b, c, d, ipiv, info)

    ! Now calculate the RHS
    do k=1,n3
    do j=4,n-3
    do i=1,n1
        gfilt(j,i,k) = coef0(j)*g(i,j,k) + 0.5d0*coef1(j)*(g(i,j-1,k)+g(i,j+1,k)) + &
                       0.5d0*coef2(j)*(g(i,j-2,k)+g(i,j+2,k)) + 0.5d0*coef3(j)*(g(i,j-3,k)+g(i,j+3,k))
    enddo
    enddo
    enddo

    ! Apply boundary scheme wherever applicable

    if (lflag) then
        do k=1,n3
        do i=1,n1
            ! First grid point
            gfilt(1,i,k) = (15.d0/16.d0)*g(i,1,k) + (4.d0*g(i,2,k) - 6.d0*g(i,3,k) + &
                           4.d0*g(i,4,k) - g(i,5,k))/16.d0
            ! Second grid point
            gfilt(2,i,k) = (3.d0/4.d0)*g(i,2,k) + (g(i,1,k) + 6.d0*g(i,3,k) - &
                           4.d0*g(i,4,k) + g(i,5,k))/16.d0
            ! Third grid point
            gfilt(3,i,k) = (5.d0/8.d0)*g(i,3,k) + (-g(i,1,k) + 4.d0*g(i,2,k) + &
                           4.d0*g(i,4,k) - g(i,5,k))/16.d0
        enddo
        enddo
    else
        do k=1,n3
        do i=1,n1
            gfilt(1,i,k) = g(i,1,k)
            gfilt(2,i,k) = g(i,2,k)
            gfilt(3,i,k) = g(i,3,k)
        enddo
        enddo
    endif

    if (uflag) then
        do k=1,n3
        do i=1,n1
            ! Last grid point
            gfilt(n,i,k)   = (15.d0/16.d0)*g(i,n,k) + (4.d0*g(i,n-1,k) - 6.d0*g(i,n-2,k) + &
                             4.d0*g(i,n-3,k) - g(i,n-4,k))/16.d0
            ! Second from last grid point
            gfilt(n-1,i,k) = (3.d0/4.d0)*g(i,n-1,k) + (g(i,n,k) + 6.d0*g(i,n-2,k) - &
                             4.d0*g(i,n-3,k) + g(i,n-4,k))/16.d0
            ! Third from last grid point
            gfilt(n-2,i,k) = (5.d0/8.d0)*g(i,n-2,k) + (-g(i,n,k) + 4.d0*g(i,n-1,k) + &
                             4.d0*g(i,n-3,k) - g(i,n-4,k))/16.d0

        enddo
        enddo
    else
        do k=1,n3
        do i=1,n1
            gfilt(n,i,k)   = g(i,n,k)
            gfilt(n-1,i,k) = g(i,n-1,k)
            gfilt(n-2,i,k) = g(i,n-2,k)
        enddo
        enddo
    endif

    ! Solve the system
    call DGTTRS('N', n, n13, a, b, c, d, ipiv, gfilt, n, info)

    do k=1,n3
    do j=1,n
    do i=1,n1
       g(i,j,k) = gfilt(j,i,k)
    enddo
    enddo
    enddo

    deallocate(ipiv)
    deallocate(gfilt)
    deallocate(a, b, c, d, coef0, coef1, coef2, coef3)
return
end subroutine yfilt



