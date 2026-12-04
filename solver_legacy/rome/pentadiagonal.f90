!> @file pentadiagonal.f90
!! @brief Serial and distributed pentadiagonal solvers (implicit x and z sweeps).
!! @see time_diag


!==========================================================================
! A set of wrapper routines for calling new pentadiagonal solvers
! (updated versions of Chuck's solvers for Pitsch's group). These wrappers
! immitate the original solver APIs.
! R. Bhaskaran, December 26th, 2008
! -------------------------------------------------------------------------

!> @brief Distributed pentadiagonal solver (implicit sweeps).
subroutine MPI_pentaDiagonalM(a, b, c, d, e, r, n, lot, icomm)

     implicit none

     ! Procedure variables
     integer                :: n, lot, icomm
     real, dimension(lot,n) :: a, b, c, d, e, r

     ! Local variables
     integer                :: iper


     iper = 0
     call pentadiagonal(a, b, c, d, e, r, n, lot, iper, icomm)


return
end subroutine MPI_pentaDiagonalM



!> @brief Distributed periodic pentadiagonal solver (implicit sweeps on O-grids).
subroutine MPI_pentaPeriodicM(a, b, c, d, e, r, n, lot, icomm)

     implicit none

     ! Procedure variables
     integer                :: n, lot, icomm
     real, dimension(lot,n) :: a, b, c, d, e, r

     ! Local variables
     integer                :: iper


     iper = 1
     call pentadiagonal(a, b, c, d, e, r, n, lot, iper, icomm)


return
end subroutine MPI_pentaPeriodicM



!=====================================================================
! The actual pentadiagonal solvers are below... I have removed the
! dependency on prallel and precision modules in the original code.
! R. Bhasakran, December 26th, 2008
! --------------------------------------------------------------------

subroutine pentadiagonal(A,B,C,D,E,R,n,lot,nper,ncom)

  implicit none
  include "mpif.h"

  ! Size of the problems
  integer, intent(in) :: n
  ! Number of problems
  integer, intent(in) :: lot
  ! Matrix
  real, dimension(lot,n) :: A     ! LOWER-2
  real, dimension(lot,n) :: B     ! LOWER-1
  real, dimension(lot,n) :: C     ! DIAGONAL
  real, dimension(lot,n) :: D     ! UPPER+1
  real, dimension(lot,n) :: E     ! UPPER+2
  real, dimension(lot,n) :: R     ! RHS - RESULT
  ! Periodicity
  integer, intent(in) :: nper
  ! Communicatior
  integer, intent(in) :: ncom
  ! Local
  real, dimension(lot)     :: const
  real, dimension(lot,2)   :: r1
  real, dimension(lot,2)   :: r2
  real, dimension(lot,n,2) :: s1
  real, dimension(lot,n,2) :: s2
  ! Communication
  integer :: proc,rank
  integer :: nremain,nlot
  real, dimension(:,:),   allocatable :: sendbuf
  real, dimension(:,:),   allocatable :: recvbuf
  integer, dimension(:),  allocatable :: ngroup
  real, dimension(:,:,:), allocatable :: AA
  real, dimension(:,:),   allocatable :: swap
  ! Stuff
  integer :: i,igroup,j,k,m
  integer :: k1,L,k2,nk
  integer :: ierr
  

  ! Get communicator info
  call MPI_comm_size (ncom, proc, ierr)
  call MPI_comm_rank (ncom, rank, ierr)

  ! If serial
  if (proc .eq. 1) then
     if (nper.eq.0) then
        call pentadiagonal_serial(A,B,C,D,E,R,n,lot)
     else
        call pentadiagonal_periodic_serial(A,B,C,D,E,R,n,lot,s1,s2)
     end if
     return
  end if

  ! Partition the lot
  if (lot .lt. proc) stop 'Pentadiagonal solver cannot handle so many proc for such a small problem.'
  allocate(ngroup(proc))
  ngroup(:) = lot/proc
  nremain = mod(lot,proc)
  ngroup(1:nremain) = ngroup(1:nremain) + 1
  nlot = ngroup(1)

  allocate(sendbuf(nlot,24*proc))
  allocate(recvbuf(nlot,24*proc))

  if (n > 1) then ! do normal stuff

     ! Initialize boundary values
     s1(:,1,1) = a(:,1)
     s1(:,1,2) = b(:,1)
     s1(:,2,1) = 0.0d0
     s1(:,2,2) = a(:,2)
     s2(:,n-1,1) = e(:,n-1)
     s2(:,n-1,2) = 0.0d0
     s2(:,n,1) = d(:,n)
     s2(:,n,2) = e(:,n)
     if (nper .eq. 0) then
        if (rank .eq. 0)      s1(:,1:2,1:2)   = 0.0d0
        if (rank .eq. proc-1) s2(:,n-1:n,1:2) = 0.0d0
     end if

     ! Forward elimination
     ! Upper boundary in s1(:,i,1:2)
     do i=1,n-2
        ! Eliminate a(i+2)
        const(:) = a(:,i+2)/c(:,i)
        b(:,i+2) = b(:,i+2) - d(:,i)*const(:)
        c(:,i+2) = c(:,i+2) - e(:,i)*const(:)
        r(:,i+2) = r(:,i+2) - r(:,i)*const(:)
        s1(:,i+2,1) = -s1(:,i,1)*const(:)
        s1(:,i+2,2) = -s1(:,i,2)*const(:)

        ! Eliminate b(i+1)
        const(:) = b(:,i+1)/c(:,i)
        c(:,i+1) = c(:,i+1) - d(:,i)*const(:)
        d(:,i+1) = d(:,i+1) - e(:,i)*const(:)
        r(:,i+1) = r(:,i+1) - r(:,i)*const(:)
        s1(:,i+1,1) = s1(:,i+1,1) - s1(:,i,1)*const(:)
        s1(:,i+1,2) = s1(:,i+1,2) - s1(:,i,2)*const(:)
     end do
     ! Eliminate b(n)
     const(:) = b(:,n)/c(:,n-1)
     c(:,n) = c(:,n) - d(:,n-1)*const(:)
     r(:,n) = r(:,n) - r(:,n-1)*const(:)
     s1(:,n,1) = s1(:,n,1) - s1(:,n-1,1)*const(:)
     s1(:,n,2) = s1(:,n,2) - s1(:,n-1,2)*const(:)
     s2(:,n,1) = s2(:,n,1) - s2(:,n-1,1)*const(:)

     ! Backward elimination
     ! Lower boundary in s2(:,i,1:2)
     do i=n,3,-1
        ! Eliminate e(i-2)
        const(:) = e(:,i-2)/c(:,i)
        r(:,i-2) = r(:,i-2) - r(:,i)*const(:)
        s1(:,i-2,1) = s1(:,i-2,1) - s1(:,i,1)*const(:)
        s1(:,i-2,2) = s1(:,i-2,2) - s1(:,i,2)*const(:)
        s2(:,i-2,1) = -s2(:,i,1)*const(:)
        s2(:,i-2,2) = -s2(:,i,2)*const(:)

        ! Eliminate d(i-1)
        const(:) = d(:,i-1)/c(:,i)
        r(:,i-1) = r(:,i-1) - r(:,i)*const(:)
        s1(:,i-1,1) = s1(:,i-1,1) - s1(:,i,1)*const(:)
        s1(:,i-1,2) = s1(:,i-1,2) - s1(:,i,2)*const(:)
        s2(:,i-1,1) = s2(:,i-1,1) - s2(:,i,1)*const(:)
        s2(:,i-1,2) = s2(:,i-1,2) - s2(:,i,2)*const(:)
     end do
     ! Eliminate d(1)
     const(:) = d(:,1)/c(:,2)
     r(:,1) = r(:,1) - r(:,2)*const(:)
     s1(:,1,1) = s1(:,1,1) - s1(:,2,1)*const(:)
     s1(:,1,2) = s1(:,1,2) - s1(:,2,2)*const(:)
     s2(:,1,1) = s2(:,1,1) - s2(:,2,1)*const(:)
     s2(:,1,2) = s2(:,1,2) - s2(:,2,2)*const(:)

  end if ! n > 1

  ! All dependence has been shifted to the boundary elements
  ! Communicate boundary values to root process
  ! and solve reduced 11-diagonal system
  ! Use of 11-diagonal system is more robust than the
  ! reordered (removes zeros) 7-diagonal system

  ! Send rows of 11-diagonal system
  ! (0, 0, 0, a, b, c, 0, 0, 0, d, e; r)
  !    (0, 0, a, b, 0, c, 0, 0, d, e, 0; r)
  !       (0, a, b, 0, 0, c, 0, d, e, 0, 0; r)
  !          (a, b, 0, 0, 0, c, d, e, 0, 0, 0; r)
  ! For efficiency, only send non-zero elements

  L = 1
  k1 = 1
  do igroup=1,proc
     k2 = k1+ngroup(igroup)-1
     nk = k2-k1+1

     if (n > 1) then ! do normal stuff

        do i=1,2
           sendbuf(1:nk, L+0) = c(k1:k2, i)
           sendbuf(1:nk, L+1) = r(k1:k2, i)
           sendbuf(1:nk, L+2) = c(k1:k2, n-2+i)
           sendbuf(1:nk, L+3) = r(k1:k2, n-2+i)
           L = L + 4
        end do
        do i=1,2
           do j=1,2
              sendbuf(1:nk, L+0) = s1(k1:k2, i,j)
              sendbuf(1:nk, L+1) = s2(k1:k2, i,j)
              sendbuf(1:nk, L+2) = s1(k1:k2, n-2+i,j)
              sendbuf(1:nk, L+3) = s2(k1:k2, n-2+i,j)
              L = L + 4
           end do
        end do

     else ! n == 1 special case

        sendbuf(1:nk, L+0) = c(k1:k2, 1)
        sendbuf(1:nk, L+1) = r(k1:k2, 1)
        sendbuf(1:nk, L+2) = 1.0d0
        sendbuf(1:nk, L+3) = 0.0d0
        sendbuf(1:nk, L+4) = 1.0d0
        sendbuf(1:nk, L+5) = 0.0d0
        sendbuf(1:nk, L+6) = c(k1:k2, 1)
        sendbuf(1:nk, L+7) = r(k1:k2, 1)
        sendbuf(1:nk, L+8) = a(k1:k2, 1)
        sendbuf(1:nk, L+9) = d(k1:k2, 1)
        sendbuf(1:nk, L+10) = 0.0d0
        sendbuf(1:nk, L+11) = 0.0d0
        sendbuf(1:nk, L+12) = b(k1:k2, 1)
        sendbuf(1:nk, L+13) = e(k1:k2, 1)
        sendbuf(1:nk, L+14) = -1.0d0
        sendbuf(1:nk, L+15) = 0.0d0
        sendbuf(1:nk, L+16) = 0.0d0
        sendbuf(1:nk, L+17) = -1.0d0
        sendbuf(1:nk, L+18) = a(k1:k2, 1)
        sendbuf(1:nk, L+19) = d(k1:k2, 1)
        sendbuf(1:nk, L+20) = 0.0d0
        sendbuf(1:nk, L+21) = 0.0d0
        sendbuf(1:nk, L+22) = b(k1:k2, 1)
        sendbuf(1:nk, L+23) = e(k1:k2, 1)
        L = L + 24

     end if

     k1 = k2 + 1
  end do

  ! Gather the boundary data
  call MPI_AllToAll (sendbuf,nlot*24,MPI_REAL8,recvbuf,nlot*24,MPI_REAL8,ncom,ierr)
  
  ! Build reduced matrix
  allocate(AA(nlot, 4*proc, -5:5 + 1))
  AA = 0.0d0
  L = 1
  do k=1,proc
     m = 4*(k-1)
     
     do i=1,2
        AA(:, m+i  , 0) = recvbuf(:, L+0)    ! c(i)
        AA(:, m+i  , 6) = recvbuf(:, L+1)    ! r(i)
        AA(:, m+i+2, 0) = recvbuf(:, L+2)    ! c(n-2+i)
        AA(:, m+i+2, 6) = recvbuf(:, L+3)    ! r(n-2+i)
        L = L + 4
     end do
     do i=1,2
        do j=1,2
           AA(:, m+i,   -2+j-i) = recvbuf(:, L+0)    ! s1(i,j)
           AA(:, m+i,    4+j-i) = recvbuf(:, L+1)    ! s2(i,j)
           AA(:, m+i+2, -4+j-i) = recvbuf(:, L+2)    ! s1(n-2+i,j)
           AA(:, m+i+2,  2+j-i) = recvbuf(:, L+3)    ! s2(n-2+i,j)
           L = L + 4
        end do
     end do
     
  end do
  
  ! Clear unused values
  nk = ngroup(rank+1)
  AA(nk+1:nlot, :, :) = 0.0d0
  AA(nk+1:nlot, :, 0) = 1.0d0
  
  ! Solve reduced systems
  if (nper .eq.0) then
     call polydiagonal_serial(5, AA(:,3:4*proc-2,-5:+5), AA(:,3:4*proc-2,6), (2*proc-2)*2, nlot)
  else
     call polydiagonal_periodic_serial(5, AA(:,:,-5:+5), AA(:,:,6), (2*proc)*2, nlot, sendbuf)
  end if
  
  ! Move solution to beginning of recvbuf
  recvbuf(:, 1:4*proc) = AA(:, :, 6)
  deallocate(AA)
  
  ! Permute the order
  allocate (swap(nlot,2))
  do i=1,proc-1
     swap(:,:) = recvbuf(:, 4*i-1:4*i)
     recvbuf(:, 4*i-1:4*i) = recvbuf(:, 4*i+1:4*i+2)
     recvbuf(:, 4*i+1:4*i+2) = swap(:,:)
  end do
  ! If periodic, don't forget the end points
  if (nper .eq. 1) then
     swap(:,:) = recvbuf(:, 4*proc-1:4*proc)
     recvbuf(:, 4*proc-1:4*proc) = recvbuf(:, 1:2)
     recvbuf(:, 1:2) = swap(:,:)
  end if
  deallocate (swap)

  ! Scatter back the solution
  deallocate(sendbuf); allocate(sendbuf(nlot,4*proc))
  call MPI_AllToAll(recvbuf,nlot*4,MPI_REAL8,sendbuf,nlot*4,MPI_REAL8,ncom,ierr)
  
  L = 1
  k1 = 1
  do igroup=1,proc
     k2 = k1+ngroup(igroup)-1
     nk = k2-k1+1

     r1(k1:k2, :) = sendbuf(1:nk, L+0:L+1)
     r2(k1:k2, :) = sendbuf(1:nk, L+2:L+3)
     L = L + 4

     k1 = k2 + 1
  end do

  ! Only if not periodic
  if (nper .eq. 0) then
     if (rank .eq. 0)      r1 = 0.0d0
     if (rank .eq. proc-1) r2 = 0.0d0
  end if

  if (n > 1) then ! do normal stuff

     do j=1,2
        do i=1,n
           r(:,i) = r(:,i) - s1(:,i,j)*r1(:,j) - s2(:,i,j)*r2(:,j)
        end do
     end do
     r = r / c

  else ! n == 1 special case

     r(:,1) = ( r(:,1) - a(:,1)*r1(:,1) - b(:,1)*r1(:,2) &
          -d(:,1)*r2(:,1) - e(:,1)*r2(:,2) )/c(:,1)

  end if

  deallocate(sendbuf)
  deallocate(recvbuf)
  deallocate(ngroup)

  return
end subroutine pentadiagonal


! ================================================= !
! PentaDiagonal Solver - Serial Case - Not periodic !
! ================================================= !
subroutine pentadiagonal_serial(A,B,C,D,E,R,n,lot)

  implicit none

  integer, intent(in) :: n,lot
  real, dimension(lot,n) :: A     ! LOWER-2
  real, dimension(lot,n) :: B     ! LOWER-1
  real, dimension(lot,n) :: C     ! DIAGONAL
  real, dimension(lot,n) :: D     ! UPPER+1
  real, dimension(lot,n) :: E     ! UPPER+2
  real, dimension(lot,n) :: R     ! RHS - RESULT
  real, dimension(lot) :: const
  integer :: i
  
  if (n .eq. 1) then
     ! Solve 1x1 system
     R(:,1) = R(:,1)/C(:,1)
     return
  else if (n .eq. 2) then
     ! Solve 2x2 system
     const(:) = B(:,2)/C(:,1)
     C(:,2) = C(:,2) - D(:,1)*const(:)
     R(:,2) = R(:,2) - R(:,1)*const(:)
     R(:,2) = R(:,2)/C(:,2)
     R(:,1) = (R(:,1) - D(:,1)*R(:,2))/C(:,1)
     return
  end if
  
  ! Forward elimination
  do i=1,n-2
     ! Eliminate A(2,i+1)
     const(:) = B(:,i+1)/(C(:,i)+tiny(1.0d0))
     C(:,i+1) = C(:,i+1) - D(:,i)*const(:)
     D(:,i+1) = D(:,i+1) - E(:,i)*const(:)
     R(:,i+1) = R(:,i+1) - R(:,i)*const(:)

     ! Eliminate A(1,i+2)
     const(:) = A(:,i+2)/(C(:,i)+tiny(1.0d0))
     B(:,i+2) = B(:,i+2) - D(:,i)*const(:)
     C(:,i+2) = C(:,i+2) - E(:,i)*const(:)
     R(:,i+2) = R(:,i+2) - R(:,i)*const(:)
  end do
  ! Eliminate A(2,n)
  const(:) = B(:,n)/(C(:,n-1)+tiny(1.0d0))
  C(:,n) = C(:,n) - D(:,n-1)*const(:)
  R(:,n) = R(:,n) - R(:,n-1)*const(:)
  
  ! Back-substitution
  R(:,n) = R(:,n)/(C(:,n)+tiny(1.0d0))
  R(:,n-1) = (R(:,n-1) - D(:,n-1)*R(:,n))/(C(:,n-1)+tiny(1.0d0))
  do i=n-2,1,-1
     R(:,i) = (R(:,i) - D(:,i)*R(:,i+1) - E(:,i)*R(:,i+2))/(C(:,i)+tiny(1.0d0))
  end do
  
  return
end subroutine pentadiagonal_serial



! ============================================= !
! PentaDiagonal Solver - Serial Case - Periodic !
! ============================================= !
subroutine pentadiagonal_periodic_serial(A,B,C,D,E,R,n,lot,s1,s2)

  implicit none

  integer, intent(in) :: n,lot
  real, dimension(lot,n) :: A     ! LOWER-2
  real, dimension(lot,n) :: B     ! LOWER-1
  real, dimension(lot,n) :: C     ! DIAGONAL
  real, dimension(lot,n) :: D     ! UPPER+1
  real, dimension(lot,n) :: E     ! UPPER+2
  real, dimension(lot,n) :: R     ! RHS - RESULT
  real, dimension(lot,n) :: s1
  real, dimension(lot,n) :: s2
  real, dimension(lot) :: const
  integer :: i

  if (n .eq. 1) then
     ! Solve 1x1 system
     R(:,:) = R(:,:)/(A(:,:)+B(:,:)+C(:,:)+D(:,:)+E(:,:))
     return
  else if (n .eq. 2) then
     ! Solve 2x2 system
     C(:,:) = C(:,:) + A(:,:) + E(:,:)
     D(:,1) = D(:,1) + B(:,1)
     B(:,2) = B(:,2) + D(:,2)
     const(:) = B(:,2)/C(:,1)
     C(:,2) = C(:,2) - D(:,1)*const(:)
     R(:,2) = R(:,2) - R(:,1)*const(:)
     R(:,2) = R(:,2)/C(:,2)
     R(:,1) = (R(:,1) - D(:,1)*R(:,2))/C(:,1)
     return
  else if (n .eq. 3) then
     B(:,:) = B(:,:) + E(:,:)
     D(:,:) = D(:,:) + A(:,:)
     call tridiagonal_periodic_serial(B(:,:), C(:,:), D(:,:), R(:,:), n, lot)
     return
  else if (n .eq. 4) then
     A(:,:) = A(:,:) + E(:,:)
     E(:,:) = 0.0d0
  end if

  ! Initialize boundary data
  s1 = 0.0d0
  s1(:,1) = A(:,1)
  s1(:,n-3) = s1(:,n-3) + E(:,n-3)
  s1(:,n-2) = D(:,n-2)
  s1(:,n-1) = C(:,n-1)
  s1(:,n) = B(:,n)
  s2 = 0.0d0
  s2(:,1) = B(:,1)
  s2(:,2) = A(:,2)
  s2(:,n-2) = s2(:,n-2) + E(:,n-2)
  s2(:,n-1) = D(:,n-1)
  s2(:,n) = C(:,n)

  ! Forward elimination
  do i=1,n-2
     ! Eliminate b(i+1)
     const(:) = B(:,i+1)/C(:,i)
     C(:,i+1) = C(:,i+1) - D(:,i)*const(:)
     D(:,i+1) = D(:,i+1) - E(:,i)*const(:)
     R(:,i+1) = R(:,i+1) - R(:,i)*const(:)
     s1(:,i+1) = s1(:,i+1) - s1(:,i)*const(:)
     s2(:,i+1) = s2(:,i+1) - s2(:,i)*const(:)

     ! Eliminate a(i+2)
     const(:) = A(:,i+2)/C(:,i)
     B(:,i+2) = B(:,i+2) - D(:,i)*const(:)
     C(:,i+2) = C(:,i+2) - E(:,i)*const(:)
     R(:,i+2) = R(:,i+2) - R(:,i)*const(:)
     s1(:,i+2) = s1(:,i+2) - s1(:,i)*const(:)
     s2(:,i+2) = s2(:,i+2) - s2(:,i)*const(:)
  end do

  ! Backward elimination
  do i=n-2,3,-1
     ! Eliminate d(i-1)
     const(:) = D(:,i-1)/C(:,i)
     R(:,i-1) = R(:,i-1) - R(:,i)*const(:)
     s1(:,i-1) = s1(:,i-1) - s1(:,i)*const(:)
     s2(:,i-1) = s2(:,i-1) - s2(:,i)*const(:)

     ! Eliminate e(i-2)
     const(:) = E(:,i-2)/C(:,i)
     R(:,i-2) = R(:,i-2) - R(:,i)*const(:)
     s1(:,i-2) = s1(:,i-2) - s1(:,i)*const(:)
     s2(:,i-2) = s2(:,i-2) - s2(:,i)*const(:)
  end do
  i=2
  ! Eliminate d(i-1)
  const(:) = D(:,i-1)/C(:,i)
  R(:,i-1) = R(:,i-1) - R(:,i)*const(:)
  s1(:,i-1) = s1(:,i-1) - s1(:,i)*const(:)
  s2(:,i-1) = s2(:,i-1) - s2(:,i)*const(:)

  ! Eliminate oddball region
  const(:) = E(:,n-1)/C(:,1)
  R(:,n-1) = R(:,n-1) - R(:,1)*const(:)
  s1(:,n-1) = s1(:,n-1) - s1(:,1)*const(:)
  s2(:,n-1) = s2(:,n-1) - s2(:,1)*const(:)

  const(:) = D(:,n)/C(:,1)
  R(:,n) = R(:,n) - R(:,1)*const(:)
  s1(:,n) = s1(:,n) - s1(:,1)*const(:)
  s2(:,n) = s2(:,n) - s2(:,1)*const(:)

  const(:) = E(:,n)/C(:,2)
  R(:,n) = R(:,n) - R(:,2)*const(:)
  s1(:,n) = s1(:,n) - s1(:,2)*const(:)
  s2(:,n) = s2(:,n) - s2(:,2)*const(:)

  ! Eliminate corner region
  const(:) = s1(:,n)/s1(:,n-1)
  R(:,n) = R(:,n) - R(:,n-1)*const(:)
  s2(:,n) = s2(:,n) - s2(:,n-1)*const(:)

  R(:,n) = R(:,n)/s2(:,n)
  R(:,n-1) = (R(:,n-1) - s2(:,n-1)*R(:,n))/s1(:,n-1)
  do i=n-2,1,-1
     R(:,i) = (R(:,i) - s1(:,i)*R(:,n-1) - s2(:,i)*R(:,n))/C(:,i)
  end do

  return
end subroutine pentadiagonal_periodic_serial


! ========================================================
! Some of Chuck's old pentadiagonal solvers
! =========================================================


!=======================================================================
! pentaDiagonalLU
!
! Combined matrix-rhs into single array
!
subroutine pentaDiagonalLU(A, n)
        real A(5,n)

        if (n == 1) then
                ! 1x1 system
                A(3,:) = 1./A(3,:)
                return
        else if (n == 2) then
                ! 2x2 system
                A(2,2) = A(2,2)/A(3,1)
                A(3,2) = A(3,2) - A(4,1)*A(2,2)
                A(3,:) = 1./A(3,:)
                return
        end if

        ! Forward elimination
        do i=1,n-2
                ! Eliminate b(i+1)
                A(2,i+1) = A(2,i+1)/A(3,i)
                A(3,i+1) = A(3,i+1) - A(4,i)*A(2,i+1)
                A(4,i+1) = A(4,i+1) - A(5,i)*A(2,i+1)

                ! Eliminate a(i+2)
                A(1,i+2) = A(1,i+2)/A(3,i)
                A(2,i+2) = A(2,i+2) - A(4,i)*A(1,i+2)
                A(3,i+2) = A(3,i+2) - A(5,i)*A(1,i+2)
        end do
        ! Eliminate b(n)
        A(2,n) = A(2,n)/A(3,n-1)
        A(3,n) = A(3,n) - A(4,n-1)*A(2,n)

        ! Pre-divide diagonal
        A(3,:) = 1./A(3,:)

        return
end



!=======================================================================
! pentaLUSolve
!
! Combined matrix-rhs into single array
!
subroutine pentaLUSolveM(A, r, n, lot)
        real A(5,n), r(lot,n)

        if (n == 1) then
                ! Solve 1x1 system
                r(:,1) = r(:,1)*A(3,1)
                return
        else if (n == 2) then
                ! Solve 2x2 system
                r(:,2) = (r(:,2) - r(:,1)*A(2,2))*A(3,2)
                r(:,1) = (r(:,1) - A(4,1)*r(:,2))*A(3,1)
                return
        end if

        ! Forward substitution
        do i=1,n-2
                r(:,i+1) = r(:,i+1) - r(:,i)*A(2,i+1)
                r(:,i+2) = r(:,i+2) - r(:,i)*A(1,i+2)
        end do
        r(:,n) = r(:,n) - r(:,n-1)*A(2,n)

        ! Backward substitution
        ! Diagonal has been pre-divided
        r(:,n) = r(:,n)*A(3,n)
        r(:,n-1) = (r(:,n-1) - A(4,n-1)*r(:,n))*A(3,n-1)
        do i=n-2,1,-1
                r(:,i) = (r(:,i) - A(4,i)*r(:,i+1) - A(5,i)*r(:,i+2))*A(3,i)
        end do

        return
end




!=======================================================================
! pentaPeriodicM_1
! Solves multiple periodic penta-diagonal systems
!
! Combined matrix-rhs into single array
!
subroutine pentaPeriodicM_1(A, n, lot)
        real A(lot,6,n)
        real s1(lot,n), s2(lot,n)
        real const(lot)

        if (n == 1) then
                ! Solve 1x1 system
                A(:,6,:) = A(:,6,:)/( A(:,1,:) + A(:,2,:) + A(:,3,:) &
                                     +A(:,4,:) + A(:,5,:) )
                return
        else if (n == 2) then
                ! Solve 2x2 system
                A(:,3,:) = A(:,3,:) + A(:,1,:) + A(:,5,:)
                A(:,4,1) = A(:,4,1) + A(:,2,1)
                A(:,2,2) = A(:,2,2) + A(:,4,2)
                const(:) = A(:,2,2)/A(:,3,1)
                A(:,3,2) = A(:,3,2) - A(:,4,1)*const(:)
                A(:,6,2) = A(:,6,2) - A(:,6,1)*const(:)
                A(:,6,2) = A(:,6,2)/A(:,3,2)
                A(:,6,1) = (A(:,6,1) - A(:,4,1)*A(:,6,2))/A(:,3,1)
                return
        else if (n == 3) then
                A(:,2,:) = A(:,2,:) + A(:,5,:)
                A(:,4,:) = A(:,4,:) + A(:,1,:)
                call triPeriodicM(A(:,2,:), A(:,3,:), A(:,4,:), A(:,6,:), n, lot)
                return
        else if (n == 4) then
                A(:,1,:) = A(:,1,:) + A(:,5,:)
                A(:,5,:) = 0.
        end if

        ! Initialize boundary data
        s1 = 0.
        s1(:,1) = A(:,1,1)
        s1(:,n-3) = s1(:,n-3) + A(:,5,n-3)
        s1(:,n-2) = A(:,4,n-2)
        s1(:,n-1) = A(:,3,n-1)
        s1(:,n) = A(:,2,n)
        s2 = 0.
        s2(:,1) = A(:,2,1)
        s2(:,2) = A(:,1,2)
        s2(:,n-2) = s2(:,n-2) + A(:,5,n-2)
        s2(:,n-1) = A(:,4,n-1)
        s2(:,n) = A(:,3,n)

        ! Forward elimination
        do i=1,n-2
                ! Eliminate b(i+1)
                const(:) = A(:,2,i+1)/A(:,3,i)
                A(:,3,i+1) = A(:,3,i+1) - A(:,4,i)*const(:)
                A(:,4,i+1) = A(:,4,i+1) - A(:,5,i)*const(:)
                A(:,6,i+1) = A(:,6,i+1) - A(:,6,i)*const(:)
                s1(:,i+1) = s1(:,i+1) - s1(:,i)*const(:)
                s2(:,i+1) = s2(:,i+1) - s2(:,i)*const(:)

                ! Eliminate a(i+2)
                const(:) = A(:,1,i+2)/A(:,3,i)
                A(:,2,i+2) = A(:,2,i+2) - A(:,4,i)*const(:)
                A(:,3,i+2) = A(:,3,i+2) - A(:,5,i)*const(:)
                A(:,6,i+2) = A(:,6,i+2) - A(:,6,i)*const(:)
                s1(:,i+2) = s1(:,i+2) - s1(:,i)*const(:)
                s2(:,i+2) = s2(:,i+2) - s2(:,i)*const(:)
        end do

        ! Backward elimination
        do i=n-2,3,-1
                ! Eliminate d(i-1)
                const(:) = A(:,4,i-1)/A(:,3,i)
                A(:,6,i-1) = A(:,6,i-1) - A(:,6,i)*const(:)
                s1(:,i-1) = s1(:,i-1) - s1(:,i)*const(:)
                s2(:,i-1) = s2(:,i-1) - s2(:,i)*const(:)

                ! Eliminate e(i-2)
                const(:) = A(:,5,i-2)/A(:,3,i)
                A(:,6,i-2) = A(:,6,i-2) - A(:,6,i)*const(:)
                s1(:,i-2) = s1(:,i-2) - s1(:,i)*const(:)
                s2(:,i-2) = s2(:,i-2) - s2(:,i)*const(:)
        end do
        i=2
                ! Eliminate d(i-1)
                const(:) = A(:,4,i-1)/A(:,3,i)
                A(:,6,i-1) = A(:,6,i-1) - A(:,6,i)*const(:)
                s1(:,i-1) = s1(:,i-1) - s1(:,i)*const(:)
                s2(:,i-1) = s2(:,i-1) - s2(:,i)*const(:)

        ! Eliminate oddball region
        const(:) = A(:,5,n-1)/A(:,3,1)
        A(:,6,n-1) = A(:,6,n-1) - A(:,6,1)*const(:)
        s1(:,n-1) = s1(:,n-1) - s1(:,1)*const(:)
        s2(:,n-1) = s2(:,n-1) - s2(:,1)*const(:)

        const(:) = A(:,4,n)/A(:,3,1)
        A(:,6,n) = A(:,6,n) - A(:,6,1)*const(:)
        s1(:,n) = s1(:,n) - s1(:,1)*const(:)
        s2(:,n) = s2(:,n) - s2(:,1)*const(:)

        const(:) = A(:,5,n)/A(:,3,2)
        A(:,6,n) = A(:,6,n) - A(:,6,2)*const(:)
        s1(:,n) = s1(:,n) - s1(:,2)*const(:)
        s2(:,n) = s2(:,n) - s2(:,2)*const(:)

        ! Eliminate corner region
        const(:) = s1(:,n)/s1(:,n-1)
        A(:,6,n) = A(:,6,n) - A(:,6,n-1)*const(:)
        s2(:,n) = s2(:,n) - s2(:,n-1)*const(:)

        A(:,6,n) = A(:,6,n)/s2(:,n)
        A(:,6,n-1) = (A(:,6,n-1) - s2(:,n-1)*A(:,6,n))/s1(:,n-1)
        do i=n-2,1,-1
                A(:,6,i) = (A(:,6,i) - s1(:,i)*A(:,6,n-1) - s2(:,i)*A(:,6,n))/A(:,3,i)
        end do

        return
end

