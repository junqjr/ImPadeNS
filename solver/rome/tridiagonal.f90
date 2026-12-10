!> @file tridiagonal.f90
!! @brief Serial and distributed (partition / reduced-system) tridiagonal solvers, periodic and non-periodic.
!! @see disc_solvers


!==========================================================================
! A set of wrapper routines for calling new tridiagonal solvers 
! (updated versions of Chuck's solvers for Pitsch's group). These wrappers
! immitate the original solver APIs.
! R. Bhaskaran, December 26th, 2008
! -------------------------------------------------------------------------

!> @brief Distributed periodic tridiagonal solver for many lines.
subroutine MPI_triPeriodicM(a, b, c, r, n, lot, icomm)

    implicit none

    ! Procedure variables
    integer                 :: n, lot, icomm
    real, dimension(lot, n) :: a, b, c, r

    ! Local variables
    integer                 :: iper

    iper = 1
    call tridiagonal(a, b, c, r, n, lot, iper, icomm)


return
end subroutine MPI_triPeriodicM




!> @brief Distributed tridiagonal solver (partition method) for many lines.
subroutine MPI_triDiagonalM(a, b, c, r, n, lot, icomm)

    implicit none

    ! Procedure variables
    integer                 :: n, lot, icomm
    real, dimension(lot, n) :: a, b, c, r

    ! Local variables
    integer                 :: iper

    iper = 0
    call tridiagonal(a, b, c, r, n, lot, iper, icomm)


return
end subroutine MPI_triDiagonalM



subroutine triPeriodicM(a, b, c, r, n, lot)

     implicit none

     ! Procedure variables
     integer                 :: n, lot, icomm
     real, dimension(lot, n) :: a, b, c, r


     call tridiagonal_periodic_serial(a, b, c, r, n, lot)

return
end subroutine triPeriodicM




subroutine triDiagonalM(a, b, c, r, n, lot)

     implicit none

     ! Procedure variables
     integer                 :: n, lot, icomm
     real, dimension(lot, n) :: a, b, c, r


     call tridiagonal_serial(a, b, c, r, n, lot)

return
end subroutine triDiagonalM



!=====================================================================
! The actual tridiagonal solvers are below... I have removed the
! dependency on prallel and precision modules in the original code.
! R. Bhasakran, December 26th, 2008
! --------------------------------------------------------------------

subroutine tridiagonal(A,B,C,R,n,lot,nper,ncom)

  implicit none
  include "mpif.h"
  
  ! Size of the problems
  integer, intent(in) :: n
  ! Number of problems
  integer, intent(in) :: lot
  ! Matrix
  real, dimension(lot,n) :: A     ! LOWER
  real, dimension(lot,n) :: B     ! DIAGONAL
  real, dimension(lot,n) :: C     ! UPPER
  real, dimension(lot,n) :: R     ! RHS - RESULT
  ! Periodicity 
  integer, intent(in) :: nper
  ! Communicatior
  integer, intent(in) :: ncom
  ! Local
  real, dimension(lot)   :: const
  real, dimension(lot)   :: r1
  real, dimension(lot)   :: r2
  real, dimension(lot,n) :: s1
  real, dimension(lot,n) :: s2
  ! Communication
  integer :: proc,rank
  integer :: nremain,nlot
  real, dimension(:),     allocatable :: sendbuf
  real, dimension(:,:,:), allocatable :: recvbuf1
  real, dimension(:,:),   allocatable :: recvbuf2
  integer,  dimension(:), allocatable :: ngroup
  ! Stuff
  integer :: i,igroup
  integer :: k1,L,k2,nk
  integer :: ierr
  

  ! Get communicator info
  call MPI_comm_size (ncom, proc, ierr)
  call MPI_comm_rank (ncom, rank, ierr)
  
  ! If serial
  if (proc .eq. 1) then
     if (nper.eq.0) then
        call tridiagonal_serial(A,B,C,R,n,lot)
     else
        call tridiagonal_periodic_serial(A,B,C,R,n,lot)
     end if
     return
  end if
  
  ! Partition the lot
  if (lot .lt. proc) stop 'Tridiagonal solver cannot handle so many proc for such a small problem.'
  allocate(ngroup(proc))
  ngroup(:) = lot/proc
  nremain = mod(lot,proc)
  ngroup(1:nremain) = ngroup(1:nremain) + 1
  nlot = ngroup(1)

  allocate(sendbuf(nlot*12*proc))
  allocate(recvbuf1(nlot,6,2*proc))
  allocate(recvbuf2(nlot,2*proc))
  
  ! Initialize boundary values
  s1(:,1) = a(:,1)
  s2(:,n) = c(:,n)
  if (nper .eq. 0) then
     if (rank .eq. 0)      s1(:,1) = 0.0d0  
     if (rank .eq. proc-1) s2(:,n) = 0.0d0  
  end if
  
  ! Forward elimination
  ! Upper boundary in s1(i)
  do i=2,n
     const(:) = a(:,i)/b(:,i-1)
     b(:,i)   = b(:,i) - c(:,i-1)*const(:)
     r(:,i)   = r(:,i) - r(:,i-1)*const(:)
     s1(:,i)  = -s1(:,i-1)*const(:)
  end do

  ! Backward elimination
  ! Lower boundary in s2(i)
  do i=n-1,1,-1
     const(:) = c(:,i)/b(:,i+1)
     r(:,i)   = r(:,i) - r(:,i+1)*const(:)
     s1(:,i)  = s1(:,i) - s1(:,i+1)*const(:)
     s2(:,i)  = -s2(:,i+1)*const(:)
  end do
  
  ! All dependence has been shifted to the boundary elements
  ! Communicate boundary values to root process
  ! and solve reduced pentadiagonal system
  ! Use of pentadiagonal system is more robust than the
  ! reordered (removes zeros) tridiagonal system
  
  ! Send rows of pentadiagonal system
  ! (0, s1, b, 0, s2; r)
  !    (s1, 0, b, s2, 0; r)
  
  L = 1
  k1 = 1
  do igroup=1,proc
     k2 = k1+ngroup(igroup)-1
     nk = ngroup(igroup)
     
     sendbuf(L:L+nk-1) = 0.d0        ; L = L + nlot
     sendbuf(L:L+nk-1) = s1(k1:k2,1) ; L = L + nlot
     sendbuf(L:L+nk-1) = b(k1:k2,1)  ; L = L + nlot
     sendbuf(L:L+nk-1) = 0.d0        ; L = L + nlot
     sendbuf(L:L+nk-1) = s2(k1:k2,1) ; L = L + nlot
     sendbuf(L:L+nk-1) = r(k1:k2,1)  ; L = L + nlot
     sendbuf(L:L+nk-1) = s1(k1:k2,n) ; L = L + nlot
     sendbuf(L:L+nk-1) = 0.d0        ; L = L + nlot
     sendbuf(L:L+nk-1) = b(k1:k2,n)  ; L = L + nlot
     sendbuf(L:L+nk-1) = s2(k1:k2,n) ; L = L + nlot
     sendbuf(L:L+nk-1) = 0.d0        ; L = L + nlot
     sendbuf(L:L+nk-1) = r(k1:k2,n)  ; L = L + nlot
     
     k1 = k2 + 1
  end do
  
  ! Gather the boundary data
  call MPI_ALLTOALL(sendbuf,nlot*12,MPI_REAL8,recvbuf1,nlot*12,MPI_REAL8,ncom,ierr)
  
  ! Clear unused values
  nk = ngroup(rank+1)
  recvbuf1(nk+1:nlot, :, :) = 0.d0
  recvbuf1(nk+1:nlot, 3, :) = 1.d0
  
  ! Solve reduced systems
  if (nper .eq. 0) then
     call pentadiagonal_serial(&
          recvbuf1(:,1,2:2*proc-1),recvbuf1(:,2,2:2*proc-1),recvbuf1(:,3,2:2*proc-1),&
          recvbuf1(:,4,2:2*proc-1),recvbuf1(:,5,2:2*proc-1),recvbuf1(:,6,2:2*proc-1),&
          2*proc-2,nlot)
  else
     call pentadiagonal_periodic_serial(&
          recvbuf1(:,1,:),recvbuf1(:,2,:),recvbuf1(:,3,:),&
          recvbuf1(:,4,:),recvbuf1(:,5,:),recvbuf1(:,6,:),&
          2*proc,nlot,sendbuf(1),sendbuf(2*proc*nlot+1))
  end if
  
  ! Move solution to first slot
  do i=1,2*proc
     recvbuf2(:,i) = recvbuf1(:,6,i)
  end do
  
  ! Permute the order
  do i=1,proc-1
     const(1:nlot) = recvbuf2(:,2*i)
     recvbuf2(:,2*i) = recvbuf2(:,2*i+1)
     recvbuf2(:,2*i+1) = const(1:nlot)
  end do
  
  ! If periodic, don't forget the end points
  if (nper .eq. 1) then
     const(1:nlot) = recvbuf2(:,1)
     recvbuf2(:,1) = recvbuf2(:,2*proc)
     recvbuf2(:,2*proc) = const(1:nlot)
  end if
  
  ! Scatter back the solution
  call MPI_ALLTOALL(recvbuf2,nlot*2,MPI_REAL8,sendbuf,nlot*2,MPI_REAL8,ncom,ierr)
  
  L = 1
  k1 = 1
  do igroup=1,proc
     k2 = k1+ngroup(igroup)-1
     nk = k2-k1+1
     
     r1(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot
     r2(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot
     
     k1 = k2 + 1
  end do
  
  ! Only if not periodic
  if (nper .eq. 0) then
     if (rank .eq. 0)      r1 = 0.d0
     if (rank .eq. proc-1) r2 = 0.d0
  end if
  
  do i=1,n
     r(:,i) = (r(:,i) - s1(:,i)*r1(:) - s2(:,i)*r2(:))/b(:,i)
  end do
  
  deallocate(sendbuf)
  deallocate(recvbuf2)
  deallocate(recvbuf1)
  deallocate(ngroup)
  
  return
end subroutine tridiagonal


! =========================================== !
! TriDiagonal Solver - Serial Case - Periodic !
! =========================================== !
subroutine tridiagonal_periodic_serial(a,b,c,r,n,lot)

  implicit none

  integer, intent(in) :: n,lot
  real, intent(inout), dimension(lot,n) :: a,b,c,r
  real, dimension(lot) :: const
  integer :: i

  if (n .eq. 1) then
     r = r/(a + b + c)
     return
  else if (n .eq. 2) then
     ! Solve 2x2 system
     c(:,1) = c(:,1) + a(:,1)
     a(:,2) = a(:,2) + c(:,2)
     const(:) = a(:,2)/b(:,1)
     b(:,2) = b(:,2) - c(:,1)*const(:)
     r(:,2) = r(:,2) - r(:,1)*const(:)
     r(:,2) = r(:,2)/b(:,2)
     r(:,1) = (r(:,1) - c(:,1)*r(:,2))/b(:,1)
     return
  end if

  ! Forward elimination
  do i=2,n-2
     const(:) = a(:,i)/b(:,i-1)
     b(:,i) = b(:,i) - c(:,i-1)*const(:)
     r(:,i) = r(:,i) - r(:,i-1)*const(:)
     ! Boundary is stored in a(i)
     a(:,i) = -a(:,i-1)*const(:)
  end do
  i=n-1
  const(:) = a(:,i)/b(:,i-1)
  b(:,i) = b(:,i) - c(:,i-1)*const(:)
  r(:,i) = r(:,i) - r(:,i-1)*const(:)
  a(:,i) = c(:,i) - a(:,i-1)*const(:)
  i=n
  const(:) = a(:,i)/b(:,i-1)
  r(:,i) = r(:,i) - r(:,i-1)*const(:)
  a(:,i) = b(:,i) - a(:,i-1)*const(:)

  ! Backward elimination
  do i=n-2,1,-1
     const(:) = c(:,i)/b(:,i+1)
     r(:,i) = r(:,i) - r(:,i+1)*const(:)
     a(:,i) = a(:,i) - a(:,i+1)*const(:)
  end do

  ! Eliminate oddball
  const(:) = c(:,n)/b(:,1)
  r(:,n) = r(:,n) - r(:,1)*const(:)
  a(:,n) = a(:,n) - a(:,1)*const(:)

  ! Backward substitution
  r(:,n) = r(:,n)/a(:,n)
  do i=n-1,1,-1
     r(:,i) = (r(:,i) - a(:,i)*r(:,n))/b(:,i)
  end do

  return
end subroutine tridiagonal_periodic_serial


! =============================================== !
! TriDiagonal Solver - Serial Case - Not Periodic !
! =============================================== !
subroutine tridiagonal_serial(a,b,c,r,n,lot)

  implicit none

  integer, intent(in) :: n,lot
  real, intent(inout), dimension(lot,n) :: a,b,c,r
  real, dimension(lot) :: const
  integer :: i
  
  ! Forward elimination
  do i=2,n
     const(:) = a(:,i)/(b(:,i-1)+tiny(1.d0))
     b(:,i) = b(:,i) - c(:,i-1)*const(:)
     r(:,i) = r(:,i) - r(:,i-1)*const(:)
  end do

  ! Back-substitution
  r(:,n) = r(:,n)/b(:,n)
  do i=n-1,1,-1
     r(:,i) = (r(:,i) - c(:,i)*r(:,i+1))/(b(:,i)+tiny(1.d0))
  end do
  
  return
end subroutine tridiagonal_serial



! ===========================================================
! Some of Chuck's old solvers. Could provide speed up if
! the LHS matrix is the same and LU decomposition can be 
! possible.
! ===========================================================


!=======================================================================
!> @brief LU factorization of a distributed tridiagonal system (reused for many right-hand sides).
subroutine MPI_triDiagonalLU(a, b, c, s1, s2, rbuf, n, ng, icomm)
    real a(n), b(n), c(n)
    real s1(n), s2(n), rbuf(5*ng)
    include "mpif.h"
    allocatable sendbuf(:), recvbuf(:,:)

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Initialize boundary values
    s1(1) = a(1)
    s2(n) = c(n)
    if (irank == 0) s1(1) = 0.
    if (irank == nproc-1) s2(n) = 0.

    ! Forward elimination
    ! Upper boundary in s1(i)
    do i=2,n
        a(i) = a(i)/b(i-1)
        b(i) = b(i) - c(i-1)*a(i)
        s1(i) = -s1(i-1)*a(i)
    end do

    ! Backward elimination
    ! Lower boundary in s2(i)
    do i=n-1,1,-1
        c(i) = c(i)/b(i+1)
        s1(i) = s1(i) - s1(i+1)*c(i)
        s2(i) = -s2(i+1)*c(i)
    end do

    ! Send rows of pentadiagonal system
    ! (0, s1, b, 0, s2)
    !    (s1, 0, b, s2, 0)

    allocate(sendbuf(10))
    allocate(recvbuf(5,2*nproc))

    sendbuf(1) = 0.
    sendbuf(2) = s1(1)
    sendbuf(3) = b(1)
    sendbuf(4) = 0.
    sendbuf(5) = s2(1)
    sendbuf(6) = s1(n)
    sendbuf(7) = 0.
    sendbuf(8) = b(n)
    sendbuf(9) = s2(n)
    sendbuf(10)= 0.

    ! Gather the boundary data
    call MPI_AllGather (sendbuf, 10, MPI_REAL8, recvbuf, 10, MPI_REAL8, &
                       icomm, ierr)

    ! LU decompose reduced systems
    call pentaDiagonalLU(recvbuf(1,2), 2*nproc-2)

    ! Save the result
    do L=1,10*(nproc-1)
        rbuf(L) = recvbuf(L,2)
    end do

    ! Pre-divide diagonal
    do i=1,n
        b(i) = 1./b(i)
    end do

    deallocate(sendbuf)
    deallocate(recvbuf)


    return
end



!=======================================================================
!> @brief Solve with the factors of MPI_triDiagonalLU.
subroutine MPI_triLUSolveM(a, b, c, s1, s2, rbuf, r, n, lot, ng, icomm, ibc)
    real a(n), b(n), c(n), r(lot,n)
    real s1(n), s2(n), rbuf(5*ng)
    include "mpif.h"
    real r1(lot), r2(lot)
    allocatable sendbuf(:), recvbuf(:,:)
    allocatable ngroup(:)

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Partition the lot
    allocate(ngroup(nproc))
    ngroup = lot/nproc
    nremain = mod(lot,nproc)
    ngroup(1:nremain) = ngroup(1:nremain) + 1
    nlot = ngroup(1)

    allocate(sendbuf(nlot*2*nproc))
    allocate(recvbuf(nlot,2*nproc))

    ! Forward substitution
    ! Upper boundary in s1(i)
    do i=2,n
        r(:,i) = r(:,i) - r(:,i-1)*a(i)
    end do

    ! Backward elimination
    ! Lower boundary in s2(i)
    do i=n-1,1,-1
        r(:,i) = r(:,i) - r(:,i+1)*c(i)
    end do

    L = 1
    k1 = 1
    do igroup=1,nproc
        k2 = k1+ngroup(igroup)-1
        nk = k2-k1+1

        sendbuf(L:L+nk-1) = r(k1:k2,1)  ; L = L + nlot
        sendbuf(L:L+nk-1) = r(k1:k2,n)  ; L = L + nlot

        k1 = k2 + 1
    end do

    ! Gather the boundary data
    call MPI_AllToAll (sendbuf, nlot*2, MPI_REAL8, &
                       recvbuf, nlot*2, MPI_REAL8, &
                       icomm, ierr)

    ! Clear unused values
    nk = ngroup(irank+1)
    recvbuf(nk+1:nlot,:) = 0.

    ! Solve reduced systems
    call pentaLUSolveM(rbuf, recvbuf(1,2), 2*nproc-2, nlot)

    ! Permute the order
    do i=1,nproc-1
        r1(1:nlot) = recvbuf(:,2*i)
        recvbuf(:,2*i) = recvbuf(:,2*i+1)
        recvbuf(:,2*i+1) = r1(1:nlot)
    end do

    ! Scatter back the solution
    call MPI_AllToAll (recvbuf, nlot*2, MPI_REAL8, &
                       sendbuf, nlot*2, MPI_REAL8, &
                       icomm, ierr)

    L = 1
    k1 = 1
    do igroup=1,nproc
        k2 = k1+ngroup(igroup)-1
        nk = k2-k1+1

        r1(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot
        r2(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot

        k1 = k2 + 1
    end do

    if (irank == 0) r1 = 0.
    if (irank == nproc-1) r2 = 0.

    ! Diagonal has been pre-divided
    do i=1,n
        r(:,i) = (r(:,i) - s1(i)*r1(:) - s2(i)*r2(:))*b(i)
    end do

    if (ibc == 1) then
        if (irank .ne. 0) r(:,0) = r1(:)
        if (irank .ne. nproc-1) r(:,n+1) = r2(:)
    end if

    deallocate(sendbuf)
    deallocate(recvbuf)
    deallocate(ngroup)
    return
end



!=======================================================================
!> @brief LU factorization of a distributed periodic tridiagonal system.
subroutine MPI_triPeriodicLU(a, b, c, s1, s2, n, icomm)
    real a(n), b(n), c(n)
    real s1(n), s2(n)
    include "mpif.h"
    allocatable sendbuf(:), recvbuf(:,:)

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Initialize boundary values
    s1(1) = a(1)
    s2(n) = c(n)

    ! Forward elimination
    ! Upper boundary in s1(i)
    do i=2,n
        const = a(i)/b(i-1)
        b(i)  = b(i) - c(i-1)*const
        s1(i) = -s1(i-1)*const
        a(i)  = const
    end do

    ! Backward elimination
    ! Lower boundary in s2(i)
    do i=n-1,1,-1
        const = c(i)/b(i+1)
        s1(i) = s1(i) - s1(i+1)*const
        s2(i) = -s2(i+1)*const
        c(i)  = const
    end do

    ! All dependence has been shifted to the boundary elements
    ! Communicate boundary values to root process
    ! and solve reduced pentadiagonal system
    ! Use of pentadiagonal system is more robust than the
    ! reordered (removes zeros) tridiagonal system

    ! Send rows of pentadiagonal system
    ! (0, s1, b, 0, s2; r)
    !    (s1, 0, b, s2, 0; r)

!    sendbuf(1) = 0.
!    sendbuf(2) = s1(1)
!    sendbuf(3) = b(1)
!    sendbuf(4) = 0.
!    sendbuf(5) = s2(1)
!    sendbuf(6) = s1(n)
!    sendbuf(7) = 0.
!    sendbuf(8) = b(n)
!    sendbuf(9) = s2(n)
!    sendbuf(10)= 0.

!    ! Gather the boundary data
!    call MPI_AllGather(sendbuf, 10, MPI_REAL8, &
!                       recvbuf, 10, MPI_REAL8, &
!                       icomm, ierr)
!
!    ! Store the periodic pentadiagonal system that is to be solved
!    do L=1,10*nproc
!       rbuf(L)=recvbuf(L,1)
!    enddo


!    deallocate(sendbuf)
!    deallocate(recvbuf)

    return
end





!=======================================================================
!> @brief Solve with the factors of MPI_triPeriodicLU.
subroutine MPI_triLUPeriodicSolveM(a, b, c, r, s1, s2, n, lot, icomm)
        real a(n), b(n), c(n), r(lot,n)
        real s1(n), s2(n)
        call MPI_triLUPeriodicSolveM2(a, b, c, r, s1, s2, n, lot, icomm, .true.)
        return
end

!> Same as MPI_triLUPeriodicSolveM; with dofwd = .false. the forward
!! elimination r(:,i) = r(:,i) - r(:,i-1)*a(i) is skipped because the
!! caller has already done it while assembling r (zdirint).
subroutine MPI_triLUPeriodicSolveM2(a, b, c, r, s1, s2, n, lot, icomm, dofwd)
        real a(n), b(n), c(n), r(lot,n)
        real s1(n), s2(n)
        logical dofwd
        include "mpif.h"
        real const(lot)
        real r1(lot), r2(lot)
        allocatable sendbuf(:), recvbuf(:,:,:)
        allocatable ngroup(:)

        ! Get communicator info
        call MPI_comm_size (icomm, nproc, ierr)
        call MPI_comm_rank (icomm, irank, ierr)

        ! Partition the lot
        if (lot < nproc) print*,' lot and nproc are ', lot, nproc
        if (lot < nproc) &
                stop "MPI_triLUPeriodicSolveM: lot must be >= nproc"
        allocate(ngroup(nproc))
        ngroup(:) = lot/nproc
        nremain = mod(lot,nproc)
        ngroup(1:nremain) = ngroup(1:nremain) + 1
        nlot = ngroup(1)

        ! Forward elimination
        ! Upper boundary in s1(i)
        if (dofwd) then
        do i=2,n
                r(:,i) = r(:,i) - r(:,i-1)*a(i)
        end do
        endif

        ! Backward elimination
        ! Lower boundary in s2(i)
        do i=n-1,1,-1
                r(:,i) = r(:,i) - r(:,i+1)*c(i)
        end do

        ! All dependence has been shifted to the boundary elements
        ! Communicate boundary values to root process
        ! and solve reduced pentadiagonal system
        ! Use of pentadiagonal system is more robust than the
        ! reordered (removes zeros) tridiagonal system

        ! Send rows of pentadiagonal system
        ! (0, s1, b, 0, s2; r)
        !    (s1, 0, b, s2, 0; r)

        allocate(sendbuf(nlot*12*nproc))
        allocate(recvbuf(nlot,6,2*nproc))

! This part is not done efficiently.  The best way of doing this
! would be to decompose the pentadiagonal matrix that is obtained
! for the boundary elements and do the back substitution for
! each case.  However, Chuck's library is not directly applicable.
! I will need to write a pentadiagonal periodic LU decomposition
! routine and a back substitution routine.
! I'm doing the inefficient thing as a stop gap arrangement.  Will
! need to improve efficiency by writing the requisite solvers.


        L = 1
        k1 = 1
        do igroup=1,nproc
                k2 = k1+ngroup(igroup)-1
                nk = k2-k1+1

                sendbuf(L:L+nk-1) = 0.          ; L = L + nlot
                sendbuf(L:L+nk-1) = s1(1)       ; L = L + nlot
                sendbuf(L:L+nk-1) = b(1)        ; L = L + nlot
                sendbuf(L:L+nk-1) = 0.          ; L = L + nlot
                sendbuf(L:L+nk-1) = s2(1)       ; L = L + nlot
                sendbuf(L:L+nk-1) = r(k1:k2,1)  ; L = L + nlot
                sendbuf(L:L+nk-1) = s1(n)       ; L = L + nlot
                sendbuf(L:L+nk-1) = 0.          ; L = L + nlot
                sendbuf(L:L+nk-1) = b(n)        ; L = L + nlot
                sendbuf(L:L+nk-1) = s2(n)       ; L = L + nlot
                sendbuf(L:L+nk-1) = 0.          ; L = L + nlot
                sendbuf(L:L+nk-1) = r(k1:k2,n)  ; L = L + nlot

                k1 = k2 + 1
        end do


        ! Gather the boundary data
        call MPI_AllToAll (sendbuf, nlot*12, MPI_REAL8, &
                           recvbuf, nlot*12, MPI_REAL8, &
                           icomm, ierr)

        ! Clear unused values
        nk = ngroup(irank+1)
        recvbuf(nk+1:nlot, :, :) = 0.
        recvbuf(nk+1:nlot, 3, :) = 1.


        ! Solve reduced systems
        call pentaPeriodicM_1(recvbuf, 2*nproc, nlot)

        ! Move solution to first slot
        do i=1,2*nproc
                recvbuf(:,i,1) = recvbuf(:,6,i)
        end do

        ! Permute the order
        do i=1,nproc-1
                const(1:nlot) = recvbuf(:,2*i,1)
                recvbuf(:,2*i,1) = recvbuf(:,2*i+1,1)
                recvbuf(:,2*i+1,1) = const(1:nlot)
        end do
        ! Don't forget end points
        const(1:nlot) = recvbuf(:,1,1)
        recvbuf(:,1,1) = recvbuf(:,2*nproc,1)
        recvbuf(:,2*nproc,1) = const(1:nlot)

        ! Scatter back the solution
        call MPI_AllToAll (recvbuf, nlot*2, MPI_REAL8, &
                           sendbuf, nlot*2, MPI_REAL8, &
                           icomm, ierr)

        L = 1
        k1 = 1
        do igroup=1,nproc
                k2 = k1+ngroup(igroup)-1
                nk = k2-k1+1

                r1(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot
                r2(k1:k2) = sendbuf(L:L+nk-1) ; L = L + nlot

                k1 = k2 + 1
        end do

        do i=1,n
                r(:,i) = (r(:,i) - s1(i)*r1(:) - s2(i)*r2(:))/b(i)
        end do

        deallocate(sendbuf)
        deallocate(recvbuf)
        deallocate(ngroup)

        return
end



