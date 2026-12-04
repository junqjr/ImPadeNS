!> @file gaussianFilter.f90
!! @brief Explicit Gaussian filter for the LAD coefficients.
!! @see disc_gauss



!==============================================================
!> @brief Coefficients of the 9-point Gaussian filter.
!! @see disc_gauss
subroutine gaussfilt_init()
! -------------------------------------------------------------

     use gaussfilt_mod
     implicit none

     ag = 3565.d0/10368.d0
     bg = 3091.d0/12960.d0
     cg = 1997.d0/25920.d0
     dg = 149.d0/12960.d0
     eg = 107.d0/103680.d0

end subroutine gaussfilt_init



!==============================================================
!> @brief Applies the Gaussian filter along lines.
subroutine gaussfilt(n, lot, g, node_labels, pnflag, parallel, icomm)
! -------------------------------------------------------------
! This subroutine applies a truncated Gaussian filter (used to filter 
! artificial-viscosity/diffusivity), as decribed in Cook & Cabot (JCP, 2004).
!
! R. Bhaskaran, May 4th, 2008
! -------------------------------------------------------------

     use gaussfilt_mod
     implicit none

     include "mpif.h"

     ! Procedure variables
     character(len=1) :: pnflag
     logical :: parallel
     integer :: n, lot, icomm
     integer, dimension(lot,n) :: node_labels
     real, dimension(lot,n) :: g

     ! Local variables
     integer :: i, j, k
     integer :: nproc, irank, ierr, ileftproc, irightproc
     integer :: status(MPI_status_size)
     real, dimension(lot,5) :: gleft, gright, gsend
     real, dimension(lot,n+10) :: gwork

     ! If we are doing a parallel direction, get information 
     ! from neighboring processors
     if(parallel) then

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


        ! Communicate interface values 
        gsend(:,:) = g(:,1:5)
        call MPI_SENDRECV(gsend(1,1),  5*lot, MPI_REAL8, ileftproc, 13, &
                          gright(1,1), 5*lot, MPI_REAL8, irightproc,  &
                          13, icomm, status, ierr)

        gsend(:,:) = g(:,n-4:n)
        call MPI_SENDRECV(gsend(1,1), 5*lot, MPI_REAL8, irightproc, 14, &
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

     else  ! This is the serial case

        if(pnflag == 'p' .or. pnflag == 'P') then
           gleft(:,:)  = g(:,n-4:n)
           gright(:,:) = g(:,1:5)
        else
           gleft(:,:)  = 0.d0
           gright(:,:) = 0.d0
        endif

     endif

     gwork(:,1:5)     = gleft(:,1:5)
     gwork(:,6:n+5)   = g(:,1:n)
     gwork(:,n+6:n+10) = gright(:,1:5)


     do j = 1, n
        k = j + 5
     do i = 1, lot

        ! Apply a Gaussian filter 
        g(i,j) = ag*gwork(i,k) + bg*(gwork(i,k-1) + gwork(i,k+1)) + &
                 cg*(gwork(i,k-2) + gwork(i,k+2)) + dg*(gwork(i,k-3) + gwork(i,k+3)) + &
                 eg*(gwork(i,k-4) + gwork(i,k+4))
        
        ! Decouple holes and boundaries -- mirror solution at boundaries
        select case (node_labels(i,j))
        case(0) 
            g(i,j)   = gwork(i,k)
        case(-1) 
            g(i,j)   = ag*gwork(i,k) + 2.d0*(bg*gwork(i,k-1) + cg*gwork(i,k-2) + &
                                             dg*gwork(i,k-3) + eg*gwork(i,k-4))
        case(-2) 
            g(i,j)   = ag*gwork(i,k) + bg*(gwork(i,k-1) + gwork(i,k+1)) + &
                       cg*(gwork(i,k-2) + gwork(i,k)) + dg*(gwork(i,k-3) + gwork(i,k-1)) + &
                       eg*(gwork(i,k-4) + gwork(i,k-2))
        case(-3) 
            g(i,j)   = ag*gwork(i,k) + bg*(gwork(i,k-1) + gwork(i,k+1)) + &
                       cg*(gwork(i,k-2) + gwork(i,k+2)) + dg*(gwork(i,k-3) + gwork(i,k+1)) + &
                       eg*(gwork(i,k-4) + gwork(i,k))
            if(j==1) then 
               g(i,n) = ag*gwork(i,n+5) + bg*(gwork(i,n+4) + gwork(i,n+6)) + &
                        cg*(gwork(i,n+3) + gwork(i,n+7)) + dg*(gwork(i,n+2) + gwork(i,n+8)) + &
                        eg*(gwork(i,n+1) + gwork(i,n+7))
            else
               g(i,j-1) = ag*gwork(i,k-1) + bg*(gwork(i,k-2) + gwork(i,k)) + &
                          cg*(gwork(i,k-3) + gwork(i,k+1)) + dg*(gwork(i,k-4) + gwork(i,k+2)) + &
                          eg*(gwork(i,k-5) + gwork(i,k+1))
            endif
        case(1) 
            g(i,j)   = ag*gwork(i,k) + 2.d0*( bg*gwork(i,k+1) + cg*gwork(i,k+2) + &
                                              dg*gwork(i,k+3) + eg*gwork(i,k+4) )
        case(2) 
            g(i,j)   = ag*gwork(i,k) + bg*(gwork(i,k+1) + gwork(i,k-1)) + &
                       cg*(gwork(i,k+2) + gwork(i,k)) + dg*(gwork(i,k+3) + gwork(i,k+1)) + &
                       eg*(gwork(i,k+4) + gwork(i,k+2))
        case(3) 
            g(i,j)   = ag*gwork(i,k) + bg*(gwork(i,k+1) + gwork(i,k-1)) + &
                       cg*(gwork(i,k+2) + gwork(i,k-2)) + dg*(gwork(i,k+3) + gwork(i,k-1)) + &
                       eg*(gwork(i,k+4) + gwork(i,k))
            if(j==n) then
               g(i,1) = ag*gwork(i,1+5) + bg*(gwork(i,-1+5) + gwork(i,2+5)) + &
                        cg*(gwork(i,-2+5) + gwork(i,3+5)) + dg*(gwork(i,-3+5) + gwork(i,4+5)) + &
                        eg*(gwork(i,-2+5) + gwork(i,5+5))
            else
               g(i,j+1) = ag*gwork(i,k+1) + bg*(gwork(i,k) + gwork(i,k+2)) + &
                          cg*(gwork(i,k-1) + gwork(i,k+3)) + dg*(gwork(i,k-2) + gwork(i,k+4)) + &
                          dg*(gwork(i,k-1) + gwork(i,k+5))
            endif
        end select
        
     enddo
     enddo

return
end subroutine gaussfilt


