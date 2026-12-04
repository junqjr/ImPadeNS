!> @file yops.f90
!! @brief Compact operators along xi^2 (y), local to each rank (y is not split).
!! @see disc_ops



!===============================================================
!> @brief Interpolation along y between rho-nodes and shifted nodes.
!! @see disc_ops
subroutine yint(n1, n2, n3, yin, yout, lrflag, fgflag, igrid)
! --------------------------------------------------------------
! A wrapper subroutine which performs y-direction interpolation.
! 
! R. Bhaskaran
! --------------------------------------------------------------

     use griddefs_mod

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid
     real, dimension(n1,n2,n3)    :: yin, yout

     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)


     n = n2
     lot = n1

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

          glabels(1:n1,1:n2) = grids(igrid)%flow_labels(1:n1,1:n2,2)
          pnflag = grids(igrid)%flow_pnflags(2)

       elseif(fgflag.eq.'g' .or. fgflag.eq.'G') then

          glabels(1:n1,1:n2) = grids(igrid)%grid_labels(1:n1,1:n2,2)
          pnflag = grids(igrid)%grid_pnflags(2)

       endif

       haveHoles = grids(igrid)%haveHolePoints

     endif


     do k = 1, n3
        call pade_int(n, lot, yin(:,:,k), yout(:,:,k), lrflag, pnflag, glabels, haveHoles)
     enddo


     deallocate(glabels)

return
end subroutine yint



!===============================================================
!> @brief First derivative along y on the staggered grid.
!! @see disc_ops
subroutine yder(n1, n2, n3, yin, yout, lrflag, fgflag, igrid, ds)
! --------------------------------------------------------------
! A wrapper subroutine which computed 1st derivative in the
! y-direction.
! 
! R. Bhaskaran
! --------------------------------------------------------------

     use griddefs_mod

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid
     real                         :: ds
     real, dimension(n1,n2,n3)    :: yin, yout

     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)


     n = n2
     lot = n1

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

          glabels(1:n1,1:n2) = grids(igrid)%flow_labels(1:n1,1:n2,2)
          pnflag = grids(igrid)%flow_pnflags(2)

       elseif(fgflag.eq.'g' .or. fgflag.eq.'G') then

          glabels(1:n1,1:n2) = grids(igrid)%grid_labels(1:n1,1:n2,2)
          pnflag = grids(igrid)%grid_pnflags(2)

       endif

       haveHoles = grids(igrid)%haveHolePoints

     endif

     do k = 1, n3
        call pade_der(n, lot, yin(:,:,k), yout(:,:,k), lrflag, pnflag, glabels, ds, haveHoles)
     enddo

     deallocate(glabels)

return
end subroutine yder



!===============================================================
!> @brief Collocated fourth derivative along y (LAD).
subroutine yder4coll(n1, n2, n3, yin, yout, igrid, ds)
! --------------------------------------------------------------
! A wrapper for collocated 4th derivative in y-direction.
! 
! R. Bhaskaran
! --------------------------------------------------------------

     use griddefs_mod

     implicit none

     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid
     real                         :: ds
     real, dimension(n1,n2,n3)    :: yin, yout

     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k
     integer, allocatable         :: glabels(:,:)
     real, allocatable            :: g(:,:), dg(:,:)


     n = n2
     lot = n1

     allocate(glabels(lot,n))

     glabels(1:n1,1:n2) = grids(igrid)%flow_labels(1:n1,1:n2,2)
     pnflag = grids(igrid)%flow_pnflags(2)
     haveHoles = grids(igrid)%haveHolePoints

     do k = 1, n3
        call pade_der4coll(n, lot, yin(:,:,k), yout(:,:,k), pnflag, glabels, ds, haveHoles)
     enddo

     deallocate(glabels)

return
end subroutine yder4coll




!===============================================================
!> @brief Compact filter along y with boundary and hole closures.
subroutine yfilt_everywhere(n1, n2, n3, q, alfa, igrid)
! --------------------------------------------------------------
! A wrapper subroutine to filter along the y-direction.
! 
! R. Bhaskaran
! --------------------------------------------------------------

     use griddefs_mod

     implicit none

     integer                      :: n1, n2, n3, igrid
     real                         :: alfa
     real, dimension(n1,n2,n3)    :: q

     character(len=1)             :: pnflag
     integer                      :: n, lot, i, j, k

     n = n2
     lot = n1

     pnflag = grids(igrid)%flow_pnflags(2)

     do k = 1, n3
        call pade_filt_everywhere(n, lot, q(:,:,k), alfa, pnflag, &
                                  grids(igrid)%flow_labels(1:n1,1:n2,2))
     enddo

return
end subroutine yfilt_everywhere


!=========================================================
!> @brief Gaussian filter along y for the LAD coefficients.
subroutine ygaussfilt(n1, n2, n3, q, igrid)
! --------------------------------------------------------
! Wrapper to call gaussian filter in y-direction
! --------------------------------------------------------

     use griddefs_mod

     implicit none

     ! Procedure Variables
     integer :: n1, n2, n3, igrid
     real, dimension(n1,n2,n3) :: q

     ! Local Variables
     character(len=1) :: pnflag
     integer :: n, lot
     integer :: k

     n = n2
     lot = n1
     pnflag = grids(igrid)%flow_pnflags(2)

     do k = 1, n3
        call gaussfilt(n, lot, q(1:n1,1:n2,k), grids(igrid)%flow_labels(1:n1,1:n2,2), &
                       pnflag, .false., -1)
     enddo

return
end subroutine ygaussfilt


