!> @file testfilter.f90
!! @brief Test filters for the dynamic SGS model.



!=======================================================================
! Test filter - Wrapper routine calls the test filter that is to
! be used.  To change the test filter, change the routine called by
! this wrapper.
!
! ftype denotes the filter type
!    ftype = 0  ==> No filter
!    ftype = 1  ==> Filter in 1 direction only (along z)
!    ftype = 3  ==> Filter along all 3 directions
!=======================================================================
subroutine test_filter(n1, n2, n3, f, ffilt, xcomm, zcomm, ftype)
    implicit none
    integer                   :: n1, n2, n3, xcomm, zcomm, ftype
    real, dimension(n1,n2,n3) :: f, ffilt

    if (ftype.ne.1) stop ' Test filter type is greater than 1 - Not allowed if you specify n2=Ny in sgsmodel !!!'

    call test_filter_blaisdell(n1, n2, n3, f, ffilt, xcomm, zcomm, ftype)
return
end subroutine test_filter


!=======================================================================
! Test filter - Best Least-Squares explicit filter from Blaisdell
!=======================================================================
subroutine test_filter_blaisdell(n1, n2, n3, f, ffilt, xcomm, zcomm, ftype)
    implicit none
    include 'mpif.h'

    integer                   :: n1, n2, n3, lot, xcomm, zcomm, ftype
    real, dimension(n1,n2,n3) :: f, ffilt
    real, allocatable         :: fright(:,:,:), fleft(:,:,:), fsend(:,:,:), ftmp(:,:,:)
    real                      :: a, b, c, d
    integer                   :: i, j, k
    integer                   :: nproc, irank, ierr, ileftproc, irightproc
    integer                   :: status(MPI_STATUS_SIZE)

    ! Initialize filter coefficients

    ! Spyropoulos & Blaisdell 7 point least squares filter
    a=0.5d0
    b=0.6744132d0/2.0d0
    c=0.0d0/2.0d0
    d=-0.1744132d0/2.0d0
 
    if (ftype==0) return

    ! Get the z-communicator info
    call MPI_comm_size (zcomm, nproc, ierr)
    call MPI_comm_rank (zcomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0
    
    ! Allocate and Initialize variables
    allocate(fleft(n1,n2,3), fright(n1,n2,3))

    fright = 0.0d0
    fleft  = 0.0d0
 
    ! Send and recieve values that are needed for filtering
    lot = n1*n2
    
    ! Shift variables left first
    call MPI_SENDRECV(f(1,1,1), 3*lot, MPI_REAL8, ileftproc, 13, &
                  fright(1,1,1), 3*lot, MPI_REAL8, irightproc, &
                  13, zcomm, status, ierr)

    ! Shift variables right next
    call MPI_SENDRECV(f(1,1,n3-2), 3*lot, MPI_REAL8, irightproc, 14, &
                  fleft(1,1,1), 3*lot, MPI_REAL8, ileftproc, &
                  14, zcomm, status, ierr)

    ! Filter along z-direction

    ffilt = 0.0d0

    ffilt(:,:,1) = d*fleft(:,:,1)+c*fleft(:,:,2)+b*fleft(:,:,3)
    ffilt(:,:,2) = d*fleft(:,:,2)+c*fleft(:,:,3)
    ffilt(:,:,3) = d*fleft(:,:,3)

    do k=1,n3
        ffilt(:,:,k)=ffilt(:,:,k)+a*f(:,:,k)
    enddo

    do k=2,n3
        ffilt(:,:,k)=ffilt(:,:,k)+b*f(:,:,k-1)
    enddo

    do k=1,n3-1
        ffilt(:,:,k)=ffilt(:,:,k)+b*f(:,:,k+1)
    enddo

    do k=3,n3
        ffilt(:,:,k)=ffilt(:,:,k)+c*f(:,:,k-2)
    enddo

    do k=1,n3-2
        ffilt(:,:,k)=ffilt(:,:,k)+c*f(:,:,k+2)
    enddo

    do k=4,n3
        ffilt(:,:,k)=ffilt(:,:,k)+d*f(:,:,k-3)
    enddo

    do k=1,n3-3
        ffilt(:,:,k)=ffilt(:,:,k)+d*f(:,:,k+3)
    enddo

    ffilt(:,:,n3-2) = ffilt(:,:,n3-2)+d*fright(:,:,1)
    ffilt(:,:,n3-1) = ffilt(:,:,n3-1)+c*fright(:,:,1)+d*fright(:,:,2)
    ffilt(:,:,n3)   = ffilt(:,:,n3)+b*fright(:,:,1)+c*fright(:,:,2)+d*fright(:,:,3)

    deallocate(fleft, fright)

    ! z-filtering is complete

    ! Return if only z-filtering is desired
    if (ftype==1) return

    ! Filter along y-direction

    allocate(ftmp(n1,n2,n3))

    ftmp = 0.0d0

    do j=1,n2
        ftmp(:,j,:)=ftmp(:,j,:)+a*ffilt(:,j,:)
    enddo

    do j=2,n2
        ftmp(:,j,:)=ftmp(:,j,:)+b*ffilt(:,j-1,:)
    enddo

    do j=1,n2-1
        ftmp(:,j,:)=ftmp(:,j,:)+b*ffilt(:,j+1,:)
    enddo

    do j=3,n2
        ftmp(:,j,:)=ftmp(:,j,:)+c*ffilt(:,j-2,:)
    enddo

    do j=1,n2-2
        ftmp(:,j,:)=ftmp(:,j,:)+c*ffilt(:,j+2,:)
    enddo

    do j=4,n2
        ftmp(:,j,:)=ftmp(:,j,:)+d*ffilt(:,j-3,:)
    enddo

    do j=1,n2-3
        ftmp(:,j,:)=ftmp(:,j,:)+d*ffilt(:,j+3,:)
    enddo

    ! First and last 3 grid points use Lele's boundary filters
    ftmp(:,1,:) = (15.d0/16.d0)*ffilt(:,1,:) + (4.d0*ffilt(:,2,:) - 6.d0*ffilt(:,3,:) + &
                   4.d0*ffilt(:,4,:) - ffilt(:,5,:))/16.d0
    ftmp(:,2,:) = (3.d0/4.d0)*ffilt(:,2,:) + (ffilt(:,1,:) + 6.d0*ffilt(:,3,:) - &
                   4.d0*ffilt(:,4,:) + ffilt(:,5,:))/16.d0
    ftmp(:,3,:) = (5.d0/8.d0)*ffilt(:,3,:) + (-ffilt(:,1,:) + 4.d0*ffilt(:,2,:) + &
                           4.d0*ffilt(:,4,:) - ffilt(:,5,:))/16.d0

    ftmp(:,n2,:)   = (15.d0/16.d0)*ffilt(:,n2,:) + (4.d0*ffilt(:,n2-1,:) - 6.d0*ffilt(:,n2-2,:) + &
                     4.d0*ffilt(:,n2-3,:) - ffilt(:,n2-4,:))/16.d0
    ftmp(:,n2-1,:) = (3.d0/4.d0)*ffilt(:,n2-1,:) + (ffilt(:,n2,:) + 6.d0*ffilt(:,n2-2,:) - &
                     4.d0*ffilt(:,n2-3,:) + ffilt(:,n2-4,:))/16.d0
    ftmp(:,n2-2,:) = (5.d0/8.d0)*ffilt(:,n2-2,:) + (-ffilt(:,n2,:) + 4.d0*ffilt(:,n2-1,:) + &
                     4.d0*ffilt(:,n2-3,:) - ffilt(:,n2-4,:))/16.d0


!    ! First and last 3 grid points are not filtered
!    ftmp(:,1:3,:) = ffilt(:,1:3,:)
!    ftmp(:,n2f-2:n2f,:) = ffilt(:,n2f-2:n2f,:)


    ! y-filtering is complete

    ! Now filter in x direction
    ! Get the x-communicator info
    call MPI_comm_size (xcomm, nproc, ierr)
    call MPI_comm_rank (xcomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0

    ! Allocate and Initialize variables
    allocate(fleft(3,n2,n3), fright(3,n2,n3), fsend(3,n2,n3))
    fright = 0.0d0
    fleft  = 0.0d0

    ! Send and recieve values that are needed for filtering
    lot = n2*n3

    ! Shift variables left first
    fsend = ftmp(1:3,:,:)
    call MPI_SENDRECV(fsend, 3*lot, MPI_REAL8, ileftproc, 13, &
                  fright(1,1,1), 3*lot, MPI_REAL8, irightproc, &
                  13, xcomm, status, ierr)

    ! Shift variables right next
    fsend = ftmp(n1-2:n1,:,:)
    call MPI_SENDRECV(fsend, 3*lot, MPI_REAL8, irightproc, 14, &
                  fleft(1,1,1), 3*lot, MPI_REAL8, ileftproc, &
                  14, xcomm, status, ierr)

    ! Filter along x-direction

    ffilt  = 0.0d0

    do i=1,n1
        ffilt(i,:,:)=ffilt(i,:,:)+a*ftmp(i,:,:)
    enddo

    do i=2,n1
        ffilt(i,:,:)=ffilt(i,:,:)+b*ftmp(i-1,:,:)
    enddo

    do i=1,n1-1
        ffilt(i,:,:)=ffilt(i,:,:)+b*ftmp(i+1,:,:)
    enddo

    do i=3,n1
        ffilt(i,:,:)=ffilt(i,:,:)+c*ftmp(i-2,:,:)
    enddo

    do i=1,n1-2
        ffilt(i,:,:)=ffilt(i,:,:)+c*ftmp(i+2,:,:)
    enddo

    do i=4,n1
        ffilt(i,:,:)=ffilt(i,:,:)+d*ftmp(i-3,:,:)
    enddo

    do i=1,n1-3
        ffilt(i,:,:)=ffilt(i,:,:)+d*ftmp(i+3,:,:)
    enddo

    ! First and last 3 grid points use Lele's boundary filters
    if (irank == 0) then
        ffilt(1,:,:) = (15.d0/16.d0)*ftmp(1,:,:) + (4.d0*ftmp(2,:,:) - 6.d0*ftmp(3,:,:) + &
                                                    4.d0*ftmp(4,:,:) - ftmp(5,:,:))/16.d0
        ffilt(2,:,:) = (3.d0/4.d0)*ftmp(2,:,:) + (ftmp(1,:,:) + 6.d0*ftmp(3,:,:) - &
                                                  4.d0*ftmp(4,:,:) + ftmp(5,:,:))/16.d0
        ffilt(3,:,:) = (5.d0/8.d0)*ftmp(3,:,:) + (-ftmp(1,:,:) + 4.d0*ftmp(2,:,:) + &
                                                  4.d0*ftmp(4,:,:) - ftmp(5,:,:))/16.d0
    else
        ffilt(1,:,:) = ffilt(1,:,:) + d*fleft(1,:,:)+c*fleft(2,:,:)+b*fleft(3,:,:)
        ffilt(2,:,:) = ffilt(2,:,:) + d*fleft(2,:,:)+c*fleft(3,:,:)
        ffilt(3,:,:) = ffilt(3,:,:) + d*fleft(3,:,:)
    endif

    if (irank == (nproc-1)) then
        ffilt(n1,:,:) = (15.d0/16.d0)*ftmp(n1,:,:) + (4.d0*ftmp(n1-1,:,:) - 6.d0*ftmp(n1-2,:,:) + &
                                                      4.d0*ftmp(n1-3,:,:) - ftmp(n1-4,:,:))/16.d0
        ffilt(n1-1,:,:) = (3.d0/4.d0)*ftmp(n1-1,:,:) + (ftmp(n1,:,:) + 6.d0*ftmp(n1-2,:,:) - &
                                                        4.d0*ftmp(n1-3,:,:) + ftmp(n1-4,:,:))/16.d0
        ffilt(n1-2,:,:) = (5.d0/8.d0)*ftmp(n1-2,:,:) + (-ftmp(n1,:,:) + 4.d0*ftmp(n1-1,:,:) + &
                                                         4.d0*ftmp(n1-3,:,:) - ftmp(n1-4,:,:))/16.d0
    else
        ffilt(n1-2,:,:) = ffilt(n1-2,:,:) + ffilt(n1-2,:,:)+d*fright(1,:,:)
        ffilt(n1-1,:,:) = ffilt(n1-1,:,:) + ffilt(n1-1,:,:)+c*fright(1,:,:)+d*fright(2,:,:)
        ffilt(n1,:,:)   = ffilt(n1,:,:)   + ffilt(n1,:,:)+b*fright(1,:,:)+c*fright(2,:,:)+d*fright(3,:,:)
    endif

!    ! No filter for first and last 3 grid points
!    if (irank==0) ffilt(1:3,:,:) = ftmp(1:3,:,:)
!    if (irank==nproc-1) ffilt(n1-2:n1,:,:) = ftmp(n1-2:n1,:,:)

    deallocate(fleft, fright, fsend)


    deallocate(ftmp)

return
end subroutine test_filter_blaisdell


!=======================================================================
! Test filter - Simpson's rule
!=======================================================================
subroutine test_filter_simpson(n1, n2, n3, f, ffilt, xcomm, zcomm, ftype)
    implicit none
    include 'mpif.h'

    integer                   :: n1, n2, n3, lot, xcomm, zcomm, ftype
    real, dimension(n1,n2,n3) :: f, ffilt
    real, allocatable         :: fright(:,:), fleft(:,:), fsend(:,:), ftmp(:,:,:)
    real                      :: a, b, c, d, fex
    integer                   :: i, j, k
    integer                   :: nproc, irank, ierr, ileftproc, irightproc
    integer                   :: status(MPI_STATUS_SIZE)

    
    if (ftype==0) return

    ! Initialize filter coefficients for Simpson's rule
    a=2.d0/3.d0
    b=1.d0/6.0d0

    allocate(ftmp(n1,n2,n3))

    ! Get the z-communicator info
    call MPI_comm_size (zcomm, nproc, ierr)
    call MPI_comm_rank (zcomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0
    
    ! Allocate and Initialize variables
    allocate(fleft(n1,n2))
    allocate(fright(n1,n2))

    fright = 0.0d0
    fleft  = 0.0d0
 
    ! Send and recieve values that are needed for filtering
    lot = n1*n2
    
    ! Shift variables left first
    call MPI_SENDRECV(f(1,1,1), lot, MPI_REAL8, ileftproc, 13, &
                  fright(1,1), lot, MPI_REAL8, irightproc, &
                  13, zcomm, status, ierr)

    ! Shift variables right next
    call MPI_SENDRECV(f(1,1,n3), lot, MPI_REAL8, irightproc, 14, &
                  fleft(1,1), lot, MPI_REAL8, ileftproc, &
                  14, zcomm, status, ierr)

    ! Filter in z-direction

    ffilt = a*f

    ffilt(:,:,1)  = ffilt(:,:,1) + b*fleft(:,:) + b*f(:,:,2)
    do k=2,n3-1
        ffilt(:,:,k) = ffilt(:,:,k) + b*(f(:,:,k-1)+f(:,:,k+1))
    enddo
    ffilt(:,:,n3) = ffilt(:,:,n3)+ b*fright(:,:) + b*f(:,:,n3-1)

    deallocate(fleft, fright)

    ! z-filtering is complete

    ! Return if only z-filtering is desired
    if (ftype==1) return

    ! Filter in y-direction

    ftmp = a*ffilt
    do j=2,n2-1
       ftmp(:,j,:) = ftmp(:,j,:) + b*(ffilt(:,j-1,:)+ffilt(:,j+1,:))
    enddo

    ! First and last grid points use a different filter
    ! First use extrapolation using the 2nd order polynomial through
    ! the three boundary points to fine the point delta away from the
    ! boundary point.  Then use this value for Simpsons rule
    
    do k=1,n3
    do i=1,n1
        fex = 3.*ffilt(i,1,k) - 3.*ffilt(i,2,k) + ffilt(i,3,k)
        ftmp(i,1,k)   = ftmp(i,1,k) + b*ffilt(i,2,k) + b*fex
    enddo
    enddo

    do k=1,n3
    do i=1,n1
        fex = 3.*ffilt(i,n2,k) - 3.*ffilt(i,n2-1,k) + ffilt(i,n2-2,k)
        ftmp(i,n2,k)   = ftmp(i,n2,k) + b*ffilt(i,n2-1,k) + b*fex
    enddo
    enddo

    ! y-filtering is complete


    ! Now filter in x direction
    ! Get the x-communicator info
    call MPI_comm_size (xcomm, nproc, ierr)
    call MPI_comm_rank (xcomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0

    ! Allocate and Initialize variables
    allocate(fleft(n2,n3), fright(n2,n3), fsend(n2,n3))
    fright = 0.0d0
    fleft  = 0.0d0

    ! Send and recieve values that are needed for filtering
    lot = n2*n3

    ! Shift variables left first
    fsend = ftmp(1,:,:)
    call MPI_SENDRECV(fsend, lot, MPI_REAL8, ileftproc, 13, &
                  fright(1,1), lot, MPI_REAL8, irightproc, &
                  13, xcomm, status, ierr)

    ! Shift variables right next
    fsend = ftmp(n1,:,:)
    call MPI_SENDRECV(fsend, lot, MPI_REAL8, irightproc, 14, &
                  fleft(1,1), lot, MPI_REAL8, ileftproc, &
                  14, xcomm, status, ierr)

    ! Do the filtering operation
    ffilt = a*ftmp

    if (irank==0) then
        do k=1,n3
        do j=1,n2
            fex = 3.*ftmp(1,j,k) - 3.*ftmp(2,j,k) + ftmp(3,j,k)
            ffilt(1,j,k)  = ffilt(1,j,k) + b*ftmp(2,j,k) + b* fex
        enddo
        enddo
    else
        ffilt(1,:,:)  = ffilt(1,:,:) + b*fleft(:,:) + b*ftmp(2,:,:)
    endif

    do i=2,n1-1
        ffilt(i,:,:) = ffilt(i,:,:) + b*(ftmp(i-1,:,:)+ftmp(i+1,:,:))
    enddo

    if (irank==nproc-1) then
        do k=1,n3
        do j=1,n2
            fex = 3.*ffilt(n1,j,k) - 3.*ffilt(n1-1,j,k) + ffilt(n1-2,j,k)
            ffilt(n1,:,:) = ffilt(n1,j,k) + b*ftmp(n1-1,j,k) + b*fex
        enddo
        enddo
    else
        ffilt(n1,:,:) = ffilt(n1,:,:) + b*fright(:,:) + b*ftmp(n1-1,:,:)
    endif

    deallocate(fleft, fright, fsend)
    deallocate(ftmp)

return
end subroutine test_filter_simpson



