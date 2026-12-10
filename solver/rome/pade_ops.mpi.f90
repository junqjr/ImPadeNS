!> @file pade_ops.mpi.f90
!! @brief Distributed (over the x or z communicator) versions of the compact line operators.
!! @see disc_solvers



!=======================================================================
!> @brief Compact interpolation along lines distributed over a communicator.
!! @see disc_solvers
subroutine MPI_pade_int(n, lot, gwork, dg, lrflag, pnflag, labels, icomm, haveHoles)

    use intcoeffs_mod
    use padecache_mod

    implicit none

    include "mpif.h"

    character(len=1)             :: lrflag, pnflag
    logical                      :: haveHoles
    integer                      :: n, lot, icomm
    real, dimension(lot,n+10)    :: gwork   ! g in columns 6..n+5, halos filled here
    real, dimension(lot,n)       :: dg
    integer, dimension(lot,n)    :: labels

    integer                      :: nproc, irank, ierr, ileftproc, irightproc
    integer                      :: status(MPI_status_size)

    integer                      :: i, j, k, jbeg, jend, ng
    real, dimension(lot,n)       :: a, b, c
    real, dimension(n)           :: alu, blu, clu, s1, s2
    real, allocatable            :: rbuf(:)


    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ileftproc = irank - 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == 0) ileftproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == 0) ileftproc = nproc-1
    endif

    irightproc = irank + 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == nproc-1) irightproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == nproc-1) irightproc = 0
    endif

    ! Find the size of the system being solved
    ng = pade_ng(n, icomm)

    ! Communicate interface values required for calculating RHS
    ! The caller packed g into columns 6..n+5 of gwork; the halo planes are
    ! received directly into columns 1..5 and n+6..n+10 (the legacy code
    ! copied g and both halos into a separate work array, same values).
    call MPI_SENDRECV(gwork(1,6), 5*lot, MPI_REAL8, ileftproc, 13, &
                      gwork(1,n+6), 5*lot, MPI_REAL8, irightproc,  &
                      13, icomm, status, ierr)

    call MPI_SENDRECV(gwork(1,n+1), 5*lot, MPI_REAL8, irightproc, 14, &
                      gwork(1,1), 5*lot, MPI_REAL8, ileftproc,     &
                      14, icomm, status, ierr)

    if(pnflag == 'n' .or. pnflag == 'N') then
      if(irank == 0) then
        gwork(:,1:5) = 0
      endif
      if(irank == nproc-1) then
        gwork(:,n+6:n+10) = 0
      endif
    endif

 

    jbeg = 1
    jend = n

    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for 
        ! different grid lines and so I can use LU decompose to speed up the computation. 
        ! Otherwise proceed the slower route.
        if(haveHoles) then
           b(:,:) = 1.0 
           do j=jbeg,jend
              k = j + 5
           do i=1,lot
              select case (labels(i,j))
              case (0)
                 a(i,j)  = 0.d0
                 c(i,j)  = 0.d0
                 !dg(i,j) = gwork(i,k)
                 dg(i,j) = .000001d0
              case (-1)
                 a(i,j)  = alfahalfR
                 c(i,j)  = 0.d0
                 dg(i,j) = ahalfR*gwork(i,k)   + bhalfR*gwork(i,k-1) + &
                           chalfR*gwork(i,k-2) + dhalfR*gwork(i,k-3) + &
                           ehalfR*gwork(i,k-4)
              case (-2)
                 a(i,j)  = alfa3halfR
                 c(i,j)  = alfa3halfR
                 dg(i,j) = p3halfR*(gwork(i,k)   + gwork(i,k-1)) + &
                           q3halfR*(gwork(i,k+1) + gwork(i,k-2))
              case (1)
                 a(i,j)  = 0.d0
                 c(i,j)  = alfazeroL
                 dg(i,j) = azeroL*gwork(i,k)   + bzeroL*gwork(i,k+1) + &
                           czeroL*gwork(i,k+2) + dzeroL*gwork(i,k+3) + &
                           ezeroL*gwork(i,k+4)
              case (2)
                 a(i,j)  = alfaoneL
                 c(i,j)  = alfaoneL
                 dg(i,j) = poneL*(gwork(i,k) + gwork(i,k-1))
              case default
                 a(i,j)  = alfa_int
                 c(i,j)  = alfa_int
                 dg(i,j) = q_int*(gwork(i,k+1) + gwork(i,k-2)) + &
                           p_int*(gwork(i,k)   + gwork(i,k-1))
              end select
           enddo
           enddo

           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call MPI_triPeriodicM(a, b, c, dg, n, lot, icomm)
           else
             call MPI_triDiagonalM(a, b, c, dg, n, lot, icomm)
           endif

        else

           allocate(rbuf(5*ng))

           ! Assign the LHS matrix
           alu(1:n) = alfa_int
           blu(1:n) = 1.d0
           clu(1:n) = alfa_int

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 5
              dg(:,j) = q_int*(gwork(:,k+1) + gwork(:,k-2)) + &
                        p_int*(gwork(:,k)   + gwork(:,k-1))
           enddo

           ! Take care of boundary nodes
           if((pnflag.eq.'N') .or. (pnflag.eq.'n')) then
              if(irank .eq. 0) then
                 k = 6
                 alu(1) = 0.d0
                 clu(1) = alfazeroL
                 dg(:,1) = azeroL*gwork(:,k)   + bzeroL*gwork(:,k+1) + &
                           czeroL*gwork(:,k+2) + dzeroL*gwork(:,k+3) + &
                           ezeroL*gwork(:,k+4)
                 k = 7
                 alu(2) = alfaoneL
                 clu(2) = alfaoneL
                 dg(:,2) = poneL*(gwork(:,k) + gwork(:,k-1))
              endif

              if(irank .eq. (nproc-1)) then
                 k = n + 5
                 alu(n)  = alfahalfR
                 clu(n)  = 0.d0
                 dg(:,n) = ahalfR*gwork(:,k)   + bhalfR*gwork(:,k-1) + &
                           chalfR*gwork(:,k-2) + dhalfR*gwork(:,k-3) + &
                           ehalfR*gwork(:,k-4)

                 k = n + 4
                 alu(n-1)  = alfa3halfR
                 clu(n-1)  = alfa3halfR
                 dg(:,n-1) = p3halfR*(gwork(:,k)   + gwork(:,k-1)) + &
                             q3halfR*(gwork(:,k+1) + gwork(:,k-2))
              endif


              ! Do LU decomposition of the LHS matrix
              call cached_triDiagonalLU(PADE_INT_L, alu, blu, clu, s1, s2, rbuf, n, ng, icomm)

              ! Call the back substitution routine
              call MPI_triLUSolveM(alu, blu, clu, s1, s2, rbuf, dg, n, lot, ng, icomm, 0)
           else
              ! Do LU decomposition of the LHS matrix
              call cached_triPeriodicLU(PADE_INT_L, alu, blu, clu, s1, s2, n, icomm)

              ! Call the back substitution routine
              call MPI_triLUPeriodicSolveM(alu, blu, clu, dg, s1, s2, n, lot, icomm)
           endif

           deallocate(rbuf)

        endif

    endif


    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for 
        ! different grid lines and so I can use LU decompose to speed up the computation. 
        ! Otherwise proceed the slower route.
        if(haveHoles) then
           b(:,:) = 1.0 

           do j=jbeg,jend
              k = j + 5
           do i=1,lot
              select case (labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 !dg(i,j) = gwork(i,k)
                 dg(i,j) = .000001
              case (-1)
                 a(i,j)  = alfazeroL
                 c(i,j)  = 0
                 dg(i,j) = azeroL*gwork(i,k)   + bzeroL*gwork(i,k-1) + &
                           czeroL*gwork(i,k-2) + dzeroL*gwork(i,k-3) + &
                           ezeroL*gwork(i,k-4)
              case (-2)
                 a(i,j)  = alfaoneL
                 c(i,j)  = alfaoneL
                 dg(i,j) = poneL*(gwork(i,k+1) + gwork(i,k))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfahalfR
                 dg(i,j) = ahalfR*gwork(i,k)   + bhalfR*gwork(i,k+1) + &
                           chalfR*gwork(i,k+2) + dhalfR*gwork(i,k+3) + &
                           ehalfR*gwork(i,k+4)
              case (2)
                 a(i,j)  = alfa3halfR
                 c(i,j)  = alfa3halfR
                 dg(i,j) = q3halfR*(gwork(i,k+2) + gwork(i,k-1)) + &
                           p3halfR*(gwork(i,k+1) + gwork(i,k))
              case default
                 a(i,j)  = alfa_int
                 c(i,j)  = alfa_int
                 dg(i,j) = q_int*(gwork(i,k+2) + gwork(i,k-1)) + &
                           p_int*(gwork(i,k+1) + gwork(i,k))
              end select
           enddo
           enddo

           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call MPI_triPeriodicM(a, b, c, dg, n, lot, icomm)
           else
             call MPI_triDiagonalM(a, b, c, dg, n, lot, icomm)
           endif

        else

            allocate(rbuf(5*ng))

            alu(1:n) = alfa_int
            blu(1:n) = 1.d0
            clu(1:n) = alfa_int

            ! Now evaluate the rhs
            do j = 1, n
               k = j + 5
               dg(:,j) = q_int*(gwork(:,k+2) + gwork(:,k-1)) + &
                         p_int*(gwork(:,k+1) + gwork(:,k))
            enddo

            ! Take care of boundary nodes
            if(pnflag.eq.'N' .or. pnflag.eq.'n') then
               if(irank .eq. 0) then
                  k = 6
                  alu(1) = 0.d0
                  clu(1) = alfahalfR
                  dg(:,1) = ahalfR*gwork(:,k)   + bhalfR*gwork(:,k+1) + &
                            chalfR*gwork(:,k+2) + dhalfR*gwork(:,k+3) + &
                            ehalfR*gwork(:,k+4)

                  k = 7
                  alu(2) = alfa3halfR
                  clu(2) = alfa3halfR
                  dg(:,2) = q3halfR*(gwork(:,k+2) + gwork(:,k-1)) + &
                            p3halfR*(gwork(:,k+1) + gwork(:,k))
               endif

               if(irank .eq. (nproc-1)) then
                  k = n + 5
                  alu(n) = alfazeroL
                  clu(n) = 0.d0
                  dg(:,n) = azeroL*gwork(:,k)   + bzeroL*gwork(:,k-1) + &
                            czeroL*gwork(:,k-2) + dzeroL*gwork(:,k-3) + &
                            ezeroL*gwork(:,k-4)

                  k = n + 4
                  alu(n-1) = alfaoneL
                  clu(n-1) = alfaoneL
                  dg(:,n-1) = poneL*(gwork(:,k+1) + gwork(:,k))
               endif


               ! Do LU decomposition of the LHS matrix
               call cached_triDiagonalLU(PADE_INT_R, alu, blu, clu, s1, s2, rbuf, n, ng, icomm)

               ! Call the back substitution routine
               call MPI_triLUSolveM(alu, blu, clu, s1, s2, rbuf, dg, n, lot, ng, icomm, 0)
            else
               ! Do LU decomposition of the LHS matrix
               call cached_triPeriodicLU(PADE_INT_R, alu, blu, clu, s1, s2, n, icomm)

               ! Call the back substitution routine
               call MPI_triLUPeriodicSolveM(alu, blu, clu, dg, s1, s2, n, lot, icomm)
            endif

            deallocate(rbuf)

        endif

    endif


return
end subroutine MPI_pade_int




!=======================================================================
!> @brief Compact first derivative along lines distributed over a communicator.
!! @see disc_solvers
subroutine MPI_pade_der(n, lot, gwork, dg, lrflag, pnflag, labels, ds, icomm, haveHoles)

    use dercoeffs_mod
    use padecache_mod

    implicit none

    include "mpif.h"

    character(len=1)             :: lrflag, pnflag
    logical                      :: haveHoles
    integer                      :: n, lot, icomm
    real                         :: ds, dsinv
    real, dimension(lot,n+10)    :: gwork   ! g in columns 6..n+5, halos filled here
    real, dimension(lot,n)       :: dg
    integer, dimension(lot,n)    :: labels

    integer                      :: nproc, irank, ierr, ileftproc, irightproc
    integer                      :: status(MPI_status_size)

    integer                      :: i, j, k, jbeg, jend, ng
    real, dimension(lot,n)       :: a, b, c
    real, dimension(n)           :: alu, blu, clu, s1, s2
    real, allocatable            :: rbuf(:)



    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ileftproc = irank - 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == 0) ileftproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == 0) ileftproc = nproc-1
    endif

    irightproc = irank + 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == nproc-1) irightproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == nproc-1) irightproc = 0
    endif

    ! Find the size of the system being solved
    ng = pade_ng(n, icomm)


    ! Communicate interface values required for calculating RHS
    ! The caller packed g into columns 6..n+5 of gwork; the halo planes are
    ! received directly into columns 1..5 and n+6..n+10 (the legacy code
    ! copied g and both halos into a separate work array, same values).
    call MPI_SENDRECV(gwork(1,6), 5*lot, MPI_REAL8, ileftproc, 13, &
                      gwork(1,n+6), 5*lot, MPI_REAL8, irightproc,  &
                      13, icomm, status, ierr)

    call MPI_SENDRECV(gwork(1,n+1), 5*lot, MPI_REAL8, irightproc, 14, &
                      gwork(1,1), 5*lot, MPI_REAL8, ileftproc,     &
                      14, icomm, status, ierr)

    if(pnflag == 'n' .or. pnflag == 'N') then
      if(irank == 0) then
        gwork(:,1:5) = 0
      endif
      if(irank == nproc-1) then
        gwork(:,n+6:n+10) = 0
      endif
    endif



    jbeg = 1
    jend = n

    dsinv = 1.d0/ds

    if ((lrflag.eq.'l').or.(lrflag.eq.'L')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then
           b(:,:) = 1.0
           do j=jbeg,jend
              k = j + 5
           do i=1,lot
              select case (labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 dg(i,j) = 0.0
                 !dg(i,j) = 1000000.d0
              case (-1)
                 a(i,j)  = alfahalfRd
                 c(i,j)  = 0.0
                 dg(i,j) = -ahalfRd*gwork(i,k)   - bhalfRd*gwork(i,k-1)  &
                           -chalfRd*gwork(i,k-2) - dhalfRd*gwork(i,k-3)  &
                           -ehalfRd*gwork(i,k-4)
              case (-2)
                 a(i,j)  = alfa3halfRd
                 c(i,j)  = alfa3halfRd
                 dg(i,j) = p3halfRd*(gwork(i,k)   - gwork(i,k-1)) + &
                           q3halfRd*(gwork(i,k+1) - gwork(i,k-2))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfazeroLd
                 dg(i,j) = azeroLd*gwork(i,k)   + bzeroLd*gwork(i,k+1) + &
                           czeroLd*gwork(i,k+2) + dzeroLd*gwork(i,k+3) + &
                           ezeroLd*gwork(i,k+4)
              case (2)
                 a(i,j)  = alfaoneLd
                 c(i,j)  = alfaoneLd
                 dg(i,j) = poneLd*(gwork(i,k) - gwork(i,k-1))
              case (3)
                 a(i,j)  = alfatwoLd
                 c(i,j)  = alfatwoLd
                 dg(i,j) = qtwoLd*(gwork(i,k+1) - gwork(i,k-2)) + &
                           ptwoLd*(gwork(i,k)   - gwork(i,k-1))
              case default
                 a(i,j)  = alfa_intd
                 c(i,j)  = alfa_intd
                 dg(i,j) = q_intd*(gwork(i,k+1) - gwork(i,k-2)) + &
                           p_intd*(gwork(i,k)   - gwork(i,k-1))
              end select
           enddo
           enddo

           dg = dg*dsinv

           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call MPI_triPeriodicM(a, b, c, dg, n, lot, icomm)
           else
             call MPI_triDiagonalM(a, b, c, dg, n, lot, icomm)
           endif

        else

           allocate(rbuf(5*ng))

           ! Assign the LHS matrix
           alu(1:n) = alfa_intd
           blu(1:n) = 1.0d0
           clu(1:n) = alfa_intd

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 5
              dg(:,j) = q_intd*(gwork(:,k+1) - gwork(:,k-2)) + &
                        p_intd*(gwork(:,k)   - gwork(:,k-1))
           enddo

           ! Take care of boundary nodes
           if((pnflag.eq.'N') .or. (pnflag.eq.'n')) then
              if(irank .eq. 0) then
                 k = 6
                 alu(1) = 0.d0
                 clu(1) = alfazeroLd
                 dg(:,1) = azeroLd*gwork(:,k)   + bzeroLd*gwork(:,k+1) + &
                           czeroLd*gwork(:,k+2) + dzeroLd*gwork(:,k+3) + &
                           ezeroLd*gwork(:,k+4)

                 k = 7
                 alu(2) = alfaoneLd
                 clu(2) = alfaoneLd
                 dg(:,2) = poneLd*(gwork(:,k) - gwork(:,k-1))

                 k = 8
                 alu(3) = alfatwoLd
                 clu(3) = alfatwoLd
                 dg(:,3) = qtwoLd*(gwork(:,k+1) - gwork(:,k-2)) + &
                           ptwoLd*(gwork(:,k)   - gwork(:,k-1))
              endif

              if(irank .eq. (nproc-1)) then
                 k = n + 5
                 alu(n) = alfahalfRd
                 clu(n) = 0.d0
                 dg(:,n) = -ahalfRd*gwork(:,k)   - bhalfRd*gwork(:,k-1)  &
                           -chalfRd*gwork(:,k-2) - dhalfRd*gwork(:,k-3)  &
                           -ehalfRd*gwork(:,k-4)

                 k = n + 4
                 alu(n-1) = alfa3halfRd
                 clu(n-1) = alfa3halfRd
                 dg(:,n-1) = p3halfRd*(gwork(:,k)   - gwork(:,k-1)) + &
                             q3halfRd*(gwork(:,k+1) - gwork(:,k-2))
              endif

              dg = dg*dsinv

              ! Do LU decomposition of the LHS matrix
              call cached_triDiagonalLU(PADE_DER_L, alu, blu, clu, s1, s2, rbuf, n, ng, icomm)

              ! Call the back substitution routine
              call MPI_triLUSolveM(alu, blu, clu, s1, s2, rbuf, dg, n, lot, ng, icomm, 0)
           else
              dg = dg*dsinv

              ! Do LU decomposition of the LHS matrix
              call cached_triPeriodicLU(PADE_DER_L, alu, blu, clu, s1, s2, n, icomm)

              ! Call the back substitution routine
              call MPI_triLUPeriodicSolveM(alu, blu, clu, dg, s1, s2, n, lot, icomm)
           endif

           deallocate(rbuf)

        endif

    endif


    if ((lrflag.eq.'r').or.(lrflag.eq.'R')) then

        ! If the grid doesn't have hole points, the LHS matrix doesn't change for
        ! different grid lines and so I can use LU decompose to speed up the computation.
        ! Otherwise proceed the slower route.
        if(haveHoles) then
           b(:,:) = 1.0
           do j=jbeg,jend
              k = j + 5
           do i=1,lot
              select case (labels(i,j))
              case (0)
                 a(i,j)  = 0.0
                 c(i,j)  = 0.0
                 dg(i,j) = 0.0
                 !dg(i,j) = 1000000.d0
              case (-1)
                 a(i,j)  = alfazeroLd
                 c(i,j)  = 0
                 dg(i,j) = -azeroLd*gwork(i,k)   - bzeroLd*gwork(i,k-1) &
                           -czeroLd*gwork(i,k-2) - dzeroLd*gwork(i,k-3) &
                           -ezeroLd*gwork(i,k-4)
              case (-2)
                 a(i,j)  = alfaoneLd
                 c(i,j)  = alfaoneLd
                 dg(i,j) = poneLd*(gwork(i,k+1) - gwork(i,k))
              case (-3)
                 a(i,j)  = alfatwoLd
                 c(i,j)  = alfatwoLd
                 dg(i,j) = qtwoLd*(gwork(i,k+2) - gwork(i,k-1)) + &
                           ptwoLd*(gwork(i,k+1) - gwork(i,k))
              case (1)
                 a(i,j)  = 0.0
                 c(i,j)  = alfahalfRd
                 dg(i,j) = ahalfRd*gwork(i,k)   + bhalfRd*gwork(i,k+1) + &
                           chalfRd*gwork(i,k+2) + dhalfRd*gwork(i,k+3) + &
                           ehalfRd*gwork(i,k+4)
              case (2)
                 a(i,j)  = alfa3halfRd
                 c(i,j)  = alfa3halfRd
                 dg(i,j) = q3halfRd*(gwork(i,k+2) - gwork(i,k-1)) + &
                           p3halfRd*(gwork(i,k+1) - gwork(i,k))
              case default
                 a(i,j)  = alfa_intd
                 c(i,j)  = alfa_intd
                 dg(i,j) = q_intd*(gwork(i,k+2) - gwork(i,k-1)) + &
                           p_intd*(gwork(i,k+1) - gwork(i,k))
              end select
           enddo
           enddo

           dg = dg*dsinv
       
           ! Solve the tridiagonal system
           if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
             call MPI_triPeriodicM(a, b, c, dg, n, lot, icomm)
           else
             call MPI_triDiagonalM(a, b, c, dg, n, lot, icomm)
           endif

        else

           allocate(rbuf(5*ng))

           ! Assign the LHS matrix
           alu(1:n) = alfa_intd
           blu(1:n) = 1.0d0
           clu(1:n) = alfa_intd

           ! Now evaluate the rhs
           do j = 1, n
              k = j + 5
              dg(:,j) = q_intd*(gwork(:,k+2) - gwork(:,k-1)) + &
                        p_intd*(gwork(:,k+1) - gwork(:,k))
           enddo

           ! Take care of boundary nodes
           if((pnflag.eq.'N') .or. (pnflag.eq.'n')) then
              if(irank .eq. 0) then
                 k = 6
                 alu(1) = 0.d0
                 clu(1) = alfahalfRd
                 dg(:,1) = ahalfRd*gwork(:,k)   + bhalfRd*gwork(:,k+1) + &
                           chalfRd*gwork(:,k+2) + dhalfRd*gwork(:,k+3) + &
                           ehalfRd*gwork(:,k+4)

                 k = 7
                 alu(2) = alfa3halfRd
                 clu(2) = alfa3halfRd
                 dg(:,2) = q3halfRd*(gwork(:,k+2) - gwork(:,k-1)) + &
                           p3halfRd*(gwork(:,k+1) - gwork(:,k))
              endif

              if(irank .eq. (nproc-1)) then
                 k = n + 5
                 alu(n) = alfazeroLd
                 clu(n) = 0.d0
                 dg(:,n) = -azeroLd*gwork(:,k)   - bzeroLd*gwork(:,k-1) &
                           -czeroLd*gwork(:,k-2) - dzeroLd*gwork(:,k-3) &
                           -ezeroLd*gwork(:,k-4)

                 k = n + 4
                 alu(n-1) = alfaoneLd
                 clu(n-2) = alfaoneLd
                 dg(:,n-1) = poneLd*(gwork(:,k+1) - gwork(:,k))

                 k = n + 3
                 alu(n-2) = alfatwoLd
                 clu(n-2) = alfatwoLd
                 dg(:,n-2) = qtwoLd*(gwork(:,k+2) - gwork(:,k-1)) + &
                             ptwoLd*(gwork(:,k+1) - gwork(:,k))
              endif

              dg = dg*dsinv

              ! Do LU decomposition of the LHS matrix
              call cached_triDiagonalLU(PADE_DER_R, alu, blu, clu, s1, s2, rbuf, n, ng, icomm)

              ! Call the back substitution routine
              call MPI_triLUSolveM(alu, blu, clu, s1, s2, rbuf, dg, n, lot, ng, icomm, 0)
           else
              dg = dg*dsinv

              ! Do LU decomposition of the LHS matrix
              call cached_triPeriodicLU(PADE_DER_R, alu, blu, clu, s1, s2, n, icomm)

              ! Call the back substitution routine
              call MPI_triLUPeriodicSolveM(alu, blu, clu, dg, s1, s2, n, lot, icomm)
           endif

           deallocate(rbuf)

        endif

    endif

return
end subroutine MPI_pade_der



!=======================================================================
!> @brief Compact fourth derivative along lines distributed over a communicator.
subroutine MPI_pade_der4coll(n, lot, g, dg, pnflag, labels, ds, icomm, haveHoles)

    use dercoeffs_mod
    use padecache_mod

    implicit none

    include "mpif.h"

    character(len=1)             :: pnflag
    logical                      :: haveHoles
    integer                      :: n, lot, icomm
    real                         :: ds, dsinv
    real, dimension(lot,n)       :: g, dg
    integer, dimension(lot,n)    :: labels

    integer                      :: nproc, irank, ierr, ileftproc, irightproc
    integer                      :: status(MPI_status_size)

    integer                      :: i, j, k, jbeg, jend, ng
    real, dimension(lot,5)       :: gleft, gright, gtmp
    real, dimension(lot,n+10)    :: gwork
    real, dimension(lot,n)       :: a, b, c
    real, dimension(n)           :: alu, blu, clu, s1, s2
    real, allocatable            :: rbuf(:)


    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ileftproc = irank - 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == 0) ileftproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == 0) ileftproc = nproc-1
    endif

    irightproc = irank + 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == nproc-1) irightproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == nproc-1) irightproc = 0
    endif

    ! Find the size of the system being solved
    ng = pade_ng(n, icomm)


    ! Communicate interface values required for calculating RHS
    gtmp(:,:) = g(:,1:5)
    call MPI_SENDRECV(gtmp(1,1), 5*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 5*lot, MPI_REAL8, irightproc,  &
                      13, icomm, status, ierr)

    gtmp(:,:) = g(:,n-4:n)
    call MPI_SENDRECV(gtmp(1,1), 5*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 5*lot, MPI_REAL8, ileftproc,     &
                      14, icomm, status, ierr)

    if(pnflag == 'n' .or. pnflag == 'N') then
      if(irank == 0) then
        gleft(:,:) = 0
      endif
      if(irank == nproc-1) then
        gright(:,:) = 0
      endif
    endif


    gwork(:,1:5)     = gleft(:,1:5)
    gwork(:,6:n+5)   = g(:,1:n)
    gwork(:,n+6:n+10) = gright(:,1:5)

    b(:,:) = 1.0

    jbeg = 1
    jend = n

    ! If the grid doesn't have hole points, the LHS matrix doesn't change for
    ! different grid lines and so I can use LU decompose to speed up the computation.
    ! Otherwise proceed the slower route.
    if(haveHoles) then
       do j = jbeg, jend
          k = j + 5
       do i = 1, lot
          select case(labels(i,j))
          case(0)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = 0.d0
          case(1)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = a4c1*gwork(i,k)   + b4c1*gwork(i,k+1) + c4c1*gwork(i,k+2) + &
                       d4c1*gwork(i,k+3) + e4c1*gwork(i,k+4) + f4c1*gwork(i,k+5)
          case(2)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = a4c2*gwork(i,k-1) + b4c2*gwork(i,k)   + c4c2*gwork(i,k+1) + &
                       d4c2*gwork(i,k+2) + e4c2*gwork(i,k+3) + f4c2*gwork(i,k+4)
          case(-1)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = -a4c1*gwork(i,k)   - b4c1*gwork(i,k-1) - c4c1*gwork(i,k-2) - &
                        d4c1*gwork(i,k-3) - e4c1*gwork(i,k-4) - f4c1*gwork(i,k-5)
          case(-2)
             a(i,j)  = 0.d0
             c(i,j)  = 0.d0
             dg(i,j) = -a4c2*gwork(i,k+1) - b4c2*gwork(i,k)   - c4c2*gwork(i,k-1) - &
                        d4c2*gwork(i,k-2) - e4c2*gwork(i,k-3) - f4c2*gwork(i,k-4)
          case default
             a(i,j)  = alfa4c
             c(i,j)  = alfa4c
             dg(i,j) = qder4c*(gwork(i,k+3) - 9.d0*gwork(i,k+1) + 16.d0*gwork(i,k) &
                              - 9.d0*gwork(i,k-1) + gwork(i,k-3)) + &
                       pder4c*(gwork(i,k+2) - 4.d0*gwork(i,k+1) + 6.d0*gwork(i,k)  &
                              - 4.d0*gwork(i,k-1) + gwork(i,k-2))
          end select
       enddo
       enddo
   
       dsinv = 1.d0/ds
       dg = dg*dsinv**4
   
       ! Solve the tridiagonal system
       if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
         call MPI_triPeriodicM(a, b, c, dg, n, lot, icomm)
       else
         call MPI_triDiagonalM(a, b, c, dg, n, lot, icomm)
       endif

    else

       allocate(rbuf(5*ng))

       ! Assign the LHS matrix
       alu(1:n) = alfa4c
       blu(1:n) = 1.d0
       clu(1:n) = alfa4c

       ! Now evaluate the RHS
       do j = 1, n
          k = j + 5
          dg(:,j) = qder4c*(gwork(:,k+3) - 9.d0*gwork(:,k+1) + 16.d0*gwork(:,k) &
                           - 9.d0*gwork(:,k-1) + gwork(:,k-3)) + &
                    pder4c*(gwork(:,k+2) - 4.d0*gwork(:,k+1) + 6.d0*gwork(:,k)  &
                           - 4.d0*gwork(:,k-1) + gwork(:,k-2))
       enddo

       ! Take care of boundaries
       if((pnflag.eq.'N') .or. (pnflag.eq.'n')) then
          if(irank .eq. 0) then
             k = 6
             alu(1) = 0.d0
             clu(1) = 0.d0
             dg(:,1) = a4c1*gwork(:,k)   + b4c1*gwork(:,k+1) + c4c1*gwork(:,k+2) + &
                       d4c1*gwork(:,k+3) + e4c1*gwork(:,k+4) + f4c1*gwork(:,k+5)

             k = 7
             alu(2) = 0.d0
             clu(2) = 0.d0
             dg(:,2) = a4c2*gwork(:,k-1) + b4c2*gwork(:,k)   + c4c2*gwork(:,k+1) + &
                       d4c2*gwork(:,k+2) + e4c2*gwork(:,k+3) + f4c2*gwork(:,k+4)
          endif

          if(irank .eq. (nproc-1)) then
             k = n + 4
             alu(n-1) = 0.d0
             clu(n-1) = 0.d0
             dg(:,n-1) = -a4c2*gwork(:,k+1) - b4c2*gwork(:,k)   - c4c2*gwork(:,k-1) - &
                          d4c2*gwork(:,k-2) - e4c2*gwork(:,k-3) - f4c2*gwork(:,k-4)

             k = n + 5
             alu(n) = 0.d0
             clu(n) = 0.d0
             dg(:,n) = -a4c1*gwork(:,k)   - b4c1*gwork(:,k-1) - c4c1*gwork(:,k-2) - &
                        d4c1*gwork(:,k-3) - e4c1*gwork(:,k-4) - f4c1*gwork(:,k-5)
          endif

          dsinv = 1.d0/ds
          dg = dg*dsinv**4

          ! Do LU decomposition of the LHS matrix
          call cached_triDiagonalLU(PADE_DER4C, alu, blu, clu, s1, s2, rbuf, n, ng, icomm)

          ! Call the back substitution routine
          call MPI_triLUSolveM(alu, blu, clu, s1, s2, rbuf, dg, n, lot, ng, icomm, 0)
       else
          dsinv = 1.d0/ds
          dg = dg*dsinv**4

          ! Do LU decomposition of the LHS matrix
          call cached_triPeriodicLU(PADE_DER4C, alu, blu, clu, s1, s2, n, icomm)

          ! Call the back substitution routine
          call MPI_triLUPeriodicSolveM(alu, blu, clu, dg, s1, s2, n, lot, icomm)
       endif

       deallocate(rbuf)

    endif

return
end subroutine MPI_pade_der4coll




!=======================================================================
! sixth order pade filter. -.5 < alfa < .5 is the filter strength.
! alfa = -.5 is the strongest, alfa = .5 is no filtering
!
!> @brief Compact filter along lines distributed over a communicator.
subroutine MPI_pade_filt_everywhere(n, lot, g, alfa, pnflag, node_labels, icomm)

    implicit none

    include "mpif.h"

    character*1               :: pnflag
    integer                   :: n, lot, icomm
    integer, dimension(lot,n) :: node_labels
    real                      :: alfa
    real, dimension(lot,n)    :: g

    ! Local variables
    integer                   :: nproc, irank, ierr, ileftproc, irightproc
    integer                   :: status(MPI_status_size)
    integer                   :: i, j, k, jbeg, jend
    real                      :: c0, c1, c2, c3
    real                      :: c12, c22, c32, c42, c52, c62, c72
    real                      :: c13, c23, c33, c43, c53, c63, c73
    real, dimension(lot,5)    :: gleft, gright, gtmp
    real, dimension(lot,n+10) :: gwork
    real, dimension(lot,n)    :: gfilt, a, b, c


    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ileftproc = irank - 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == 0) ileftproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == 0) ileftproc = nproc-1
    endif

    irightproc = irank + 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == nproc-1) irightproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == nproc-1) irightproc = 0
    endif


    ! Communicate interface values required for calculating RHS
    gtmp(:,:) = g(:,1:5)
    call MPI_SENDRECV(gtmp(1,1), 5*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 5*lot, MPI_REAL8, irightproc,  &
                      13, icomm, status, ierr)

    gtmp(:,:) = g(:,n-4:n)
    call MPI_SENDRECV(gtmp(1,1), 5*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 5*lot, MPI_REAL8, ileftproc,     &
                      14, icomm, status, ierr)

    if(pnflag == 'n' .or. pnflag == 'N') then
      if(irank == 0) then
        gleft(:,:) = 0
      endif
      if(irank == nproc-1) then
        gright(:,:) = 0
      endif
    endif

    gwork(:,1:5)      = gleft(:,1:5)
    gwork(:,6:n+5)    = g(:,1:n)
    gwork(:,n+6:n+10) = gright(:,1:5)



    ! Interior filter coeffieients, 6th order (see Nagarajan's thesis, page 67)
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
            gfilt(i,j) = gwork(i,k)
         case(-1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            !gfilt(i,j) = 15.d0/16.d0*gwork(i,k) + (4.d0*gwork(i,k-1) - 6.d0*gwork(i,k-2) + &
            !             4.d0*gwork(i,k-3) - gwork(i,k-4))/16.d0
            gfilt(i,j) = gwork(i,k)
         case(-2)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 3.d0/4.d0*gwork(i,k) + (gwork(i,k+1) + 6.d0*gwork(i,k-1) - &
            !             4.d0*gwork(i,k-2) + gwork(i,k-3))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c12*gwork(i,k+1) + c22*gwork(i,k)   + c32*gwork(i,k-1) + c42*gwork(i,k-2) + &
                         c52*gwork(i,k-3) + c62*gwork(i,k-4) + c72*gwork(i,k-5)
         case(-3)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 5.d0/8.d0*gwork(i,k) + (-gwork(i,k+2) + 4.d0*gwork(i,k+1) + &
            !             4.d0*gwork(i,k-1) - gwork(i,k-2))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c13*gwork(i,k+2) + c23*gwork(i,k+1) + c33*gwork(i,k) + c43*gwork(i,k-1) + &
                         c53*gwork(i,k-2) + c63*gwork(i,k-3) + c73*gwork(i,k-4)
         case(1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            !gfilt(i,j) = 15.d0/16.d0*gwork(i,k) + (4.d0*gwork(i,k+1) - 6.d0*gwork(i,k+2) + &
            !             4.d0*gwork(i,k+3) - gwork(i,k+4))/16.d0
            gfilt(i,j) = gwork(i,k)
         case(2)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 3.d0/4.d0*gwork(i,k) + (gwork(i,k-1) + 6.d0*gwork(i,k+1) - &
            !             4.d0*gwork(i,k+2) + gwork(i,k+3))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c12*gwork(i,k-1) + c22*gwork(i,k)   + c32*gwork(i,k+1) + c42*gwork(i,k+2) + &
                         c52*gwork(i,k+3) + c62*gwork(i,k+4) + c72*gwork(i,k+5)
         case(3)
            !a(i,j) = 0.d0
            !c(i,j) = 0.d0
            !gfilt(i,j) = 5.d0/8.d0*gwork(i,k) + (-gwork(i,k-2) + 4.d0*gwork(i,k-1) + &
            !             4.d0*gwork(i,k+1) - gwork(i,k+2))/16.d0
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c13*gwork(i,k-2) + c23*gwork(i,k-1) + c33*gwork(i,k) + c43*gwork(i,k+1) + &
                         c53*gwork(i,k+2) + c63*gwork(i,k+3) + c73*gwork(i,k+4)
         case default
            a(i,j) = alfa
            c(i,j) = alfa
            gfilt(i,j) = c0*gwork(i,k) + 0.5*c1*(gwork(i,k-1) + gwork(i,k+1)) + &
                         0.5*c2*(gwork(i,k-2) + gwork(i,k+2)) + 0.5*c3*(gwork(i,k-3) + &
                         gwork(i,k+3))
       end select
    enddo
    enddo


    ! Solve the tridiagonal system
    if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
      call MPI_triPeriodicM(a, b, c, gfilt, n, lot, icomm)
    else
      call MPI_triDiagonalM(a, b, c, gfilt, n, lot, icomm)
    endif

    g = gfilt

return
end subroutine MPI_pade_filt_everywhere

!=======================================================================
! sixth order pade filter. -.5 < alfa < .5 is the filter strength.
! alfa = -.5 is the strongest, alfa = .5 is no filtering
!
!> @brief Compact filter with blended strength (distributed).
subroutine MPI_pade_filt_blend(n, lot, ist, iend, ramp, alfamin, g, pnflag, node_labels, icomm)

    use mpicomms_mod
    implicit none

!    include "mpif.h"

    character*1               :: pnflag
    integer                   :: n, lot, icomm
    integer                   :: ist, iend, ramp
    integer, dimension(lot,n) :: node_labels
    real                      :: alfamin
    real, dimension(lot,n)    :: g

    ! Local variables
    integer                   :: nproc, irank, ileftproc, irightproc
    !integer                   :: status(MPI_status_size)
    integer                   :: i, j, k, jbeg, jend
    real, dimension(n)        :: c0, c1, c2, c3
    real, dimension(lot,4)    :: gleft, gright, gtmp
    real, dimension(lot,n+8)  :: gwork
    real, dimension(lot,n)    :: gfilt, a, b, c


    ! Get communicator info
!    call MPI_comm_size (icomm, nproc, ierr)
!    call MPI_comm_rank (icomm, irank, ierr)

    irank = myrank
    nproc = numprocs

    ileftproc = irank - 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == 0) ileftproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
     if (irank == 0) ileftproc = nproc-1
    endif

    irightproc = irank + 1
    if(pnflag == 'n' .or. pnflag == 'N') then
      if (irank == nproc-1) irightproc = MPI_proc_null
    endif
    if(pnflag == 'p' .or. pnflag == 'P') then
      if (irank == nproc-1) irightproc = 0
    endif


    ! Communicate interface values required for calculating RHS
    gtmp(:,:) = g(:,1:4)
    call MPI_SENDRECV(gtmp(1,1), 4*lot, MPI_REAL8, ileftproc, 13, &
                      gright(1,1), 4*lot, MPI_REAL8, irightproc,  &
                      13, icomm, status, ierr)

    gtmp(:,:) = g(:,n-3:n)
    call MPI_SENDRECV(gtmp(1,1), 4*lot, MPI_REAL8, irightproc, 14, &
                      gleft(1,1), 4*lot, MPI_REAL8, ileftproc,     &
                      14, icomm, status, ierr)

    if(pnflag == 'n' .or. pnflag == 'N') then
      if(irank == 0) then
        gleft(:,:) = 0
      endif
      if(irank == nproc-1) then
        gright(:,:) = 0
      endif
    endif

    gwork(:,1:4)      = gleft(:,1:4)
    gwork(:,5:n+4)    = g(:,1:n)
    gwork(:,n+5:n+8)  = gright(:,1:4)


    do j = 1, n
       i = my_col*n + j 
       if(i.le.ist .or. i.ge.iend) then 
         a(:,j) = 0.d0 
         c(:,j) = 0.d0 
         node_labels(:,j) = 0  
       elseif(i.ge.ist+ramp .and. i.le.iend-ramp) then
         a(:,j) = alfamin
         c(:,j) = alfamin
       elseif(i.gt.ist .and. i.lt.ist+ramp) then
         a(:,j) = 0.5d0 - (0.5d0-alfamin)*dble(i-ist)/dble(ramp)
         c(:,j) = 0.5d0 - (0.5d0-alfamin)*dble(i-ist)/dble(ramp)
       elseif(i.gt.iend-ramp .and. i.lt.iend) then
         a(:,j) = 0.5d0 - (0.5d0-alfamin)*dble(iend-i)/dble(ramp)
         c(:,j) = 0.5d0 - (0.5d0-alfamin)*dble(iend-i)/dble(ramp)
       endif
    enddo

    do j = 1, n
       c0(j) = (11.d0 + 10.d0*a(1,j))/16.d0
       c1(j) = (15.d0 + 34.d0*a(1,j))/32.d0
       c2(j) = (-3.d0 + 6.d0*a(1,j))/16.d0
       c3(j) = (1.d0 - 2.d0*a(1,j))/32.d0
    enddo


    b = 1.d0

    jbeg = 1
    jend = n

    do j = jbeg, jend
       k = j + 4
    do i = 1, lot
       select case (node_labels(i,j))
         case(0)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = gwork(i,k)
         case(-1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 15.d0/16.d0*gwork(i,k) + (4.d0*gwork(i,k-1) - 6.d0*gwork(i,k-2) + &
                         4.d0*gwork(i,k-3) - gwork(i,k-4))/16.d0
         case(-2)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 3.d0/4.d0*gwork(i,k) + (gwork(i,k+1) + 6.d0*gwork(i,k-1) - &
                         4.d0*gwork(i,k-2) + gwork(i,k-3))/16.d0
         case(-3)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 5.d0/8.d0*gwork(i,k) + (-gwork(i,k+2) + 4.d0*gwork(i,k+1) + &
                         4.d0*gwork(i,k-1) - gwork(i,k-2))/16.d0
         case(1)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 15.d0/16.d0*gwork(i,k) + (4.d0*gwork(i,k+1) - 6.d0*gwork(i,k+2) + &
                         4.d0*gwork(i,k+3) - gwork(i,k+4))/16.d0
         case(2)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 3.d0/4.d0*gwork(i,k) + (gwork(i,k-1) + 6.d0*gwork(i,k+1) - &
                         4.d0*gwork(i,k+2) + gwork(i,k+3))/16.d0
         case(3)
            a(i,j) = 0.d0
            c(i,j) = 0.d0
            gfilt(i,j) = 5.d0/8.d0*gwork(i,k) + (-gwork(i,k-2) + 4.d0*gwork(i,k-1) + &
                         4.d0*gwork(i,k+1) - gwork(i,k+2))/16.d0
         case default
            gfilt(i,j) = c0(j)*gwork(i,k) + 0.5*c1(j)*(gwork(i,k-1) + gwork(i,k+1)) + &
                         0.5*c2(j)*(gwork(i,k-2) + gwork(i,k+2)) + 0.5*c3(j)*(gwork(i,k-3) + &
                         gwork(i,k+3))
       end select
    enddo
    enddo

    ! Solve the tridiagonal system
    if((pnflag.eq.'p').or.(pnflag.eq.'P')) then
      call MPI_triPeriodicM(a, b, c, gfilt, n, lot, icomm)
    else
      call MPI_triDiagonalM(a, b, c, gfilt, n, lot, icomm)
    endif

    g = gfilt

return
end subroutine MPI_pade_filt_blend


