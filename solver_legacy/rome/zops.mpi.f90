!> @file zops.mpi.f90
!! @brief Compact operators along the span (z), distributed over MPI_Z_COMM.
!! @see disc_ops

! Wrapper zops routines.
! z-direction has to be periodic.

!> @brief Interpolation along the span between rho- and w-nodes (periodic).
!! @see disc_ops
subroutine zint(n1, n2, n3, zin, zout, lrflag, igrid, icomm)

     implicit none

     character(len=1)           :: lrflag
     integer                     :: n1, n2, n3, igrid, icomm
     real, dimension(n1, n2, n3) :: zin, zout

     integer                     :: n, lot, i, j, l
     integer, allocatable        :: glabels(:)
     real, allocatable           :: g(:,:), dg(:,:)


     ! Return immediately if this is a 2D problem
     if(n3 == 1) then
        zout = zin
     else
        call zdirint(n1*n2, n3, zin, zout, lrflag, icomm)
     endif


return
end subroutine zint


!> @brief First derivative along the span (periodic).
!! @see disc_ops
subroutine zder(n1, n2, n3, zin, zout, lrflag, igrid, ds, icomm)

     implicit none

     character(len=1)                 :: lrflag
     integer                     :: n1, n2, n3, igrid, icomm
     real                        :: ds
     real, dimension(n1, n2, n3) :: zin, zout

     integer                     :: n, lot, i, j, k, l
     integer, allocatable        :: glabels(:)
     real, allocatable           :: g(:,:), dg(:,:)


     ! Check whether this is a 2D problem
     if(n3 == 1) then 
        zout = 0.d0
     else
        call zdirder(n1*n2, n3, zin, zout, lrflag, ds, icomm)
     endif


return
end subroutine zder


!=====================================================================
!> @brief Collocated fourth derivative along the span (needs at least 5 planes per rank).
subroutine zder4coll(n1, n2, n3, zin, zout, igrid, ds, icomm)
! --------------------------------------------------------------------
! Wrapper for collocated 4th derivative in x-direction.
!
! R. Bhaskaran
! --------------------------------------------------------------------

     use griddefs_mod

     implicit none

     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: ds
     real, dimension(n1,n2,n3)    :: zin, zout

     character(len=1)             :: pnflag
     logical                      :: haveHoles
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)


     ! If 2D case, set the derivative to zero and return
     if(n3 == 1) then
        zout = 0.d0
        return
     endif

     n = n3
     lot = n1*n2

     allocate(glabels(lot,n))

     glabels(:,:) = 10
     haveHoles = .false.
     pnflag = 'P'

     call MPI_pade_der4coll(n, lot, zin, zout, pnflag, glabels, ds, icomm, haveHoles)

     deallocate(glabels)

return
end subroutine zder4coll



!=========================================================
!> @brief Gaussian filter along the span for the LAD coefficients.
subroutine zgaussfilt(n1, n2, n3, q, igrid, icomm)
! --------------------------------------------------------
! Wrapper for applying gaussian filter in z-direction.
! --------------------------------------------------------

      implicit none

      ! Procedure Variables
      integer :: n1, n2, n3, igrid, icomm
      real, dimension(n1,n2,n3) :: q

      ! Local variables
      character(len=1) :: pnflag
      integer :: n, lot
      integer, allocatable :: glabels(:,:)

      n = n3
      lot = n1*n2

      if (n>1) then
         allocate(glabels(lot,n))
   
         glabels = 10
         pnflag = 'P'
   
         call gaussfilt(n, lot, q, glabels, pnflag, .true., icomm)
   
         deallocate(glabels)
      endif

return
end subroutine zgaussfilt


!=======================================================================
!  Subroutines for Interpolation/Differentiation in z-direction
!  
!  Written by - Santhanam Nagarajan
!
!  Created on - 15th Feb 2002 from other files
!  This is just a cleaned up version of earlier subroutines
!

!=======================================================================
! In these subroutines the LU factorization is carried out for a single
! tridiagonal matrix and this is used with multiple right hand sides
! which are evaluated for the interpolation and differentiation operations
!
!                   DESCRIPTION OF VARIABLES
!  1) lot     - Number of grid points in x&y directions n1*n2
!  2) n       - Number of grid points in z-direction
!  3) g       - Array containing the function values
!  4) dg      - Array returning the interpolated values
!  5) ds      - Factor that multiplies the final result
!  6) lrflag  - Character argument specifying left or right shifted
!               interpolation - Can take values "l", "L", "r", "R"
!  7) icomm   - Handle for the communicator used in the z-direction
!
! Module(s) used
!  1) Intcoeffs - Contains the coefficients for interpolation
!


!=======================================================================
subroutine zdirint(lot, n, g, dg, lrflag, icomm)
    use intcoeffs_mod
    implicit none
    include 'mpif.h'

    integer                 :: lot, n, icomm
    character(len=1)        :: lrflag
    real, dimension(lot, n) :: g, dg
    real, dimension(n)      :: a, b, c, s1, s2
    real, allocatable       :: gleft(:,:), gright(:,:), gwork(:,:)
    integer                 :: i, j, k
    integer                 :: nproc, irank, ierr, ileftproc, irightproc
    integer                 :: status(MPI_status_size)
    real                    :: alfa, p, q

    alfa = alfa_int
    p    = p_int
    q    = q_int

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0


    ! Communicate interface values required for calculating RHS
    allocate(gleft(lot,2))
    allocate(gright(lot,2))
    allocate(gwork(lot,n+4))

    call MPI_SENDRECV(g(1,1), 2*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 2*lot, MPI_REAL8, irightproc, &
                      13, icomm, status, ierr)

    call MPI_SENDRECV(g(1,n-1), 2*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 2*lot, MPI_REAL8, ileftproc, &
                      14, icomm, status, ierr)

    gwork(:,1:2)     = gleft
    gwork(:,3:n+2)   = g
    gwork(:,n+3:n+4) = gright

    ! Initialize LHS matrix and get the LU decomposition
    a(1:n) = alfa
    b(1:n) = 1.0d0
    c(1:n) = alfa

    call  MPI_triPeriodicLU(a, b, c, s1, s2, n, icomm)


    ! The right hand side matrix
    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then
       do k=1,n
          j = k + 2
          dg(:,k) = q*gwork(:,j-2) + p*gwork(:,j-1) + &
                    p*gwork(:,j)   + q*gwork(:,j+1)
       enddo
    endif 

    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then
       do k=1,n
          j = k + 2
          dg(:,k) = q*gwork(:,j-1) + p*gwork(:,j) + &
                    p*gwork(:,j+1) + q*gwork(:,j+2)
       enddo
    endif

    deallocate(gleft)
    deallocate(gright)
    deallocate(gwork)

    call MPI_triLUPeriodicSolveM(a, b, c, dg, s1, s2, n, lot, icomm)

return
end subroutine zdirint



!=======================================================================
subroutine zdirder(lot, n, g, dg, lrflag, ds, icomm)
    use dercoeffs_mod
    implicit none
    include 'mpif.h'

    integer                 :: lot, n, icomm
    character(len=1)        :: lrflag
    real                    :: ds, dsinv
    real, dimension(lot, n) :: g, dg
    real, dimension(n)      :: a, b, c, s1, s2
    real, allocatable       :: gleft(:,:), gright(:,:)
    integer                 :: i, j, k
    integer                 :: nproc, irank, ierr, ileftproc, irightproc
    integer                 :: status(MPI_status_size)
    real                    :: alfa, p, q

    alfa = alfa_intd
    p    = p_intd
    q    = q_intd

    dsinv = 1.d0/ds

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0

    ! Communicate interface values required for calculating RHS
    allocate(gleft(lot,2))
    allocate(gright(lot,2))

    call MPI_SENDRECV(g(1,1), 2*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 2*lot, MPI_REAL8, irightproc, &
                      13, icomm, status, ierr)

    call MPI_SENDRECV(g(1,n-1), 2*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 2*lot, MPI_REAL8, ileftproc, &
                      14, icomm, status, ierr)

    ! Initialize LHS matrix and get the LU decomposition
    a(1:n) = alfa
    b(1:n) = 1.0d0
    c(1:n) = alfa

    call  MPI_triPeriodicLU(a, b, c, s1, s2, n, icomm)


    ! Evaluate the RHS matrix
    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then
       do k=3,n-1
          dg(:,k) = -q*g(:,k-2) - p*g(:,k-1) + &
                     p*g(:,k) + q*g(:,k+1)
       enddo

       dg(:,1)    = p*(g(:,1) - gleft(:,2)) + q*(g(:,2) - gleft(:,1))
       dg(:,2)    = p*(g(:,2) - g(:,1))     + q*(g(:,3) - gleft(:,2))
       dg(:,n)    = p*(g(:,n) - g(:,n-1)) + q*(gright(:,1) - g(:,n-2))
    endif 
    

    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then
       do k=2,n-2
          dg(:,k) = -q*g(:,k-1) - p*g(:,k) + &
                     p*g(:,k+1) + q*g(:,k+2)
       enddo

       dg(:,1)    = p*(g(:,2) - g(:,1))       + q*(g(:,3) - gleft(:,2))
       dg(:,n)    = p*(gright(:,1) - g(:,n)) + q*(gright(:,2) - g(:,n-1))
       dg(:,n-1)  = p*(g(:,n) - g(:,n-1))   + q*(gright(:,1) - g(:,n-2))
    endif

    deallocate(gleft)
    deallocate(gright)

    dg=dsinv*dg

    call MPI_triLUPeriodicSolveM(a, b, c, dg, s1, s2, n, lot, icomm)

return
end subroutine zdirder





!=======================================================================
!  This routine filters in the z-direction.  Filtering is carried out
!  around i=imid (global value) and alfa-->0.5 as i moves away from
!  imid, with alfa reaching 0.5 at isize
!=======================================================================
!> @brief Periodic compact filter (used along z, and along x on periodic implicit blocks through xfilt).
!! @see disc_filter
subroutine zfilt(lot, n, g, alfa, icomm)
    use intcoeffs_mod
    implicit none
    include 'mpif.h'

    integer                  :: lot, n, imid, isize, ifirst, icomm
    real, dimension(lot,n)   :: g
    real, dimension(lot,n)   :: a, b, c
    real, allocatable        :: gf(:,:), gleft(:,:), gright(:,:)
    integer                  :: i, j, k
    integer                  :: nproc, irank, ierr, ileftproc, irightproc
    integer                  :: status(MPI_status_size)
    real                     :: alfa, c0, c1, c2, c3


    if(n == 1) return

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0

    ! Communicate interface values required for calculating RHS
    allocate(gf(lot,n+8), gleft(lot,4), gright(lot,4))

    call MPI_SENDRECV(g(1,1), 4*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 4*lot, MPI_REAL8, irightproc, &
                      13, icomm, status, ierr)

    call MPI_SENDRECV(g(1,n-3), 4*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 4*lot, MPI_REAL8, ileftproc, &
                      14, icomm, status, ierr)

    gf(:,1:4) = gleft
    gf(:,5:n+4) = g
    gf(:,n+5:n+8) = gright

    a(:,:) = alfa
    b(:,:) = 1.0d0
    c(:,:) = alfa

    c0   = (11. + 10.*alfa)/16.
    c1   = (15. + 34.*alfa)/32.
    c2   = (-3. + 6.*alfa)/16.
    c3   = (1. - 2.*alfa)/32.

    do i=1,lot
        do k=1,n
           j = k + 4
           g(i,k) = c0*gf(i,j) + 0.5*c1*(gf(i,j-1) + gf(i,j+1)) + &
                    0.5*c2*(gf(i,j-2) + gf(i,j+2)) + 0.5*c3*(gf(i,j-3) + gf(i,j+3)) 
        enddo
    enddo

    call MPI_triPeriodicM(a, b, c, g, n, lot, icomm)

    deallocate(gf, gleft, gright)

return
end subroutine zfilt



