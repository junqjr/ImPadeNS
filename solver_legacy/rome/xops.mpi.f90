!> @file xops.mpi.f90
!! @brief Compact operators along xi^1 (x): interpolation, derivative, 4th derivative, filters; distributed over MPI_X_COMM.
!! @see disc_ops


!=====================================================================
!> @brief Interpolation along x between rho-nodes and shifted nodes (L: to i-1/2, R: to i).
!! @see disc_ops
subroutine xint(n1, n2, n3, xin, xout, lrflag, fgflag, igrid, icomm)
! --------------------------------------------------------------------
! Wrapper for x-direction interpolation.
!
! R. Bhaskaran
! --------------------------------------------------------------------

     use griddefs_mod

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real, dimension(n1,n2,n3)    :: xin, xout
     
     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)
     real, allocatable            :: g(:,:), dg(:,:)


     n = n1
     lot = n2

     allocate(g(lot,n), dg(lot,n))
     allocate(glabels(lot,n))


     ! igrid = -1 is special for accomodating inflow turbulence
     if(igrid.eq.-1) then

       if(fgflag.eq.'p' .or. fgflag.eq.'P') then
          glabels(:,:) = 10
       elseif(fgflag.eq.'n' .or. fgflag.eq.'N') then
          glabels(:,1) = 1
          glabels(:,2) = 2
          glabels(:,3) = 3
          glabels(:,4:n-3) = 10
          glabels(:,n-2) = -3
          glabels(:,n-1) = -2
          glabels(:,n)   = -1
       else
          stop 'Error: invalid flag specified in yder'
       endif

       pnflag = fgflag
       haveHoles = .false.

     else

        if(fgflag.eq.'f' .or. fgflag.eq.'F') then
        
           do j = 1, n2
              glabels(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
           enddo

           pnflag = grids(igrid)%flow_pnflags(1)

        elseif(fgflag.eq.'g' .or. fgflag.eq.'G') then
        
           do j = 1, n2
              glabels(j,1:n1) = grids(igrid)%grid_labels(1:n1,j,1)
           enddo

           pnflag = grids(igrid)%grid_pnflags(1)

        endif

        haveHoles = grids(igrid)%haveHolePoints

     endif



     do k = 1, n3

        do j = 1, n2
           g(j,1:n1) = xin(1:n1,j,k)
        enddo
         
        call MPI_pade_int(n, lot, g, dg, lrflag, pnflag, glabels, icomm, haveHoles)

        do j = 1, n2
           xout(1:n1,j,k) = dg(j,1:n1)
        enddo

     enddo


     deallocate(g,dg)
     deallocate(glabels)

return
end subroutine xint


!========================================================================
!> @brief First derivative along x on the staggered grid (L / R as in xint).
!! @see disc_ops
subroutine xder(n1, n2, n3, xin, xout, lrflag, fgflag, igrid, ds, icomm)
! -----------------------------------------------------------------------
! Wrapper for computing x-direction derivative.
!
! R. Bhaskaran
! -----------------------------------------------------------------------

     use griddefs_mod

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: ds
     real, dimension(n1,n2,n3)    :: xin, xout
     
     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)
     real, allocatable            :: g(:,:), dg(:,:)


     n = n1
     lot = n2

     allocate(g(lot,n), dg(lot,n))
     allocate(glabels(lot,n))


     ! igrid = -1 is special for accomodating inflow turbulence
     if(igrid.eq.-1) then

       if(fgflag.eq.'p' .or. fgflag.eq.'P') then
          glabels(:,:) = 10
       elseif(fgflag.eq.'n' .or. fgflag.eq.'N') then
          glabels(:,1) = 1 
          glabels(:,2) = 2 
          glabels(:,3) = 3 
          glabels(:,4:n-3) = 10
          glabels(:,n-2) = -3
          glabels(:,n-1) = -2
          glabels(:,n)   = -1
       else
          stop 'Error: invalid flag specified in yder'
       endif

       pnflag = fgflag
       haveHoles = .false.

     else

        if(fgflag.eq.'f' .or. fgflag.eq.'F') then

           do j = 1, n2
              glabels(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
           enddo
           
           pnflag = grids(igrid)%flow_pnflags(1)

        elseif(fgflag.eq.'g' .or. fgflag.eq.'G') then

           do j = 1, n2
              glabels(j,1:n1) = grids(igrid)%grid_labels(1:n1,j,1)
           enddo

           pnflag = grids(igrid)%grid_pnflags(1)
          
        endif

        haveHoles = grids(igrid)%haveHolePoints

    endif


     do k = 1, n3
        do j = 1, n2
           g(j,1:n1) = xin(1:n1,j,k)
        enddo

        call MPI_pade_der(n, lot, g, dg, lrflag, pnflag, glabels, ds, icomm, haveHoles)

        do j = 1, n2
           xout(1:n1,j,k) = dg(j,1:n1)
        enddo
     enddo


     deallocate(g,dg)
     deallocate(glabels)

return
end subroutine xder


!=====================================================================
!> @brief Collocated fourth derivative along x (LAD).
subroutine xder4coll(n1, n2, n3, xin, xout, igrid, ds, icomm)
! --------------------------------------------------------------------
! Wrapper for collocated 4th derivative in x-direction.
!
! R. Bhaskaran
! --------------------------------------------------------------------

     use griddefs_mod

     implicit none

     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: ds
     real, dimension(n1,n2,n3)    :: xin, xout

     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)
     real, allocatable            :: g(:,:), dg(:,:)

     n = n1
     lot = n2

     allocate(g(lot,n), dg(lot,n))
     allocate(glabels(lot,n))


     haveHoles = grids(igrid)%haveHolePoints
     pnflag = grids(igrid)%flow_pnflags(1)

     if(haveHoles) then
        do j = 1, n2
           glabels(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
        enddo
     endif


     do k = 1, n3

        do j = 1, n2
           g(j,1:n1) = xin(1:n1,j,k)
        enddo

        call MPI_pade_der4coll(n, lot, g, dg, pnflag, glabels, ds, icomm, haveHoles)

        do j = 1, n2
           xout(1:n1,j,k) = dg(j,1:n1)
        enddo

     enddo

     deallocate(g,dg)
     deallocate(glabels)

return
end subroutine xder4coll



!=====================================================================
!> @brief Compact filter along x with boundary and hole closures (label aware).
!! @see disc_filter
subroutine xfilt_everywhere(n1, n2, n3, q, alfa, igrid, icomm)
! --------------------------------------------------------------------
! Wrapper for x-direction filter.
!
! R. Bhaskaran
! --------------------------------------------------------------------

     use griddefs_mod

     implicit none

     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: alfa
     real, dimension(n1,n2,n3)    :: q
     
     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)
     real, allocatable            :: g(:,:)


     n = n1
     lot = n2

     allocate(g(lot,n))
     allocate(glabels(lot,n))

     do j = 1, n2
        glabels(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
     enddo

     pnflag = grids(igrid)%flow_pnflags(1)

     do k = 1, n3
        do j = 1, n2
           g(j,1:n1) = q(1:n1,j,k)
        enddo

        call MPI_pade_filt_everywhere(n, lot, g, alfa, pnflag, glabels, icomm)

        do j = 1, n2
           q(1:n1,j,k) = g(j,1:n1) 
        enddo
     enddo

     deallocate(g)
     deallocate(glabels)

return
end subroutine xfilt_everywhere


!=========================================================
!> @brief Gaussian filter along x for the LAD coefficients.
subroutine xgaussfilt(n1, n2, n3, q, igrid, icomm)
! --------------------------------------------------------
! Wrapper to apply gaussian filter in x-direction
! --------------------------------------------------------

     use griddefs_mod

     implicit none

     ! Procedure Variables
     integer :: n1, n2, n3, igrid, icomm
     real, dimension(n1,n2,n3) :: q

     ! Local variables
     character(len=1) :: pnflag
     integer :: n, lot
     integer :: i, j, k
     integer, allocatable :: glabels(:,:)
     real, allocatable :: g(:,:)

     n = n1
     lot = n2

     allocate(g(lot,n), glabels(lot,n))

     pnflag = grids(igrid)%flow_pnflags(1)

     do j = 1, n2
        glabels(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
     enddo

     do k = 1, n3
        do j = 1, n2
           g(j,:) = q(:,j,k)
        enddo

        call gaussfilt(n, lot, g, glabels, pnflag, .true., icomm)

        do j = 1, n2
           q(:,j,k) = g(j,:)
        enddo
     enddo

     deallocate(g, glabels)

return
end subroutine xgaussfilt

