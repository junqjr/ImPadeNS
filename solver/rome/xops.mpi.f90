!> @file xops.mpi.f90
!! @brief Compact operators along xi^1 (x): interpolation, derivative, 4th derivative, filters; distributed over MPI_X_COMM.
!! @see disc_ops

!=====================================================================
! x-direction wrappers for the distributed compact (Pade) operators.
!
! The x direction is split across MPI_X_COMM, so every call of the
! underlying MPI_pade_* routines exchanges halos and solves a reduced
! system with MPI collectives. The legacy wrappers called them once per
! k-plane (lot = n2), i.e. n3 times per operator. These wrappers pack
! several k-planes into a single call (lot = n2*nk), which divides the
! number of messages/collectives by nk while performing exactly the
! same arithmetic on every grid line. The batch size is bounded by
! xbatch_max_elems (padecache_mod) to limit work-array memory.
!
! Data layout of a batch: g(l, i), l = (kk-1)*n2 + j, kk = 1..nk
!=====================================================================


!=====================================================================
! Helpers: build labels / pack / unpack a batch of nk k-planes
!=====================================================================
subroutine xbatch_labels(n1, n2, nk, lab2, glab)
     implicit none
     integer :: n1, n2, nk
     integer, dimension(n2, n1)    :: lab2
     integer, dimension(n2*nk, n1) :: glab
     integer :: i, kk
     do i = 1, n1
        do kk = 1, nk
           glab((kk-1)*n2+1:kk*n2, i) = lab2(1:n2, i)
        enddo
     enddo
end subroutine xbatch_labels


subroutine xbatch_pack(n1, n2, n3, nk, k0, xin, g)
     implicit none
     integer :: n1, n2, n3, nk, k0
     real, dimension(n1, n2, n3)   :: xin
     real, dimension(n2*nk, n1)    :: g
     integer, parameter :: bs = 32          ! tile size of the transpose
     integer :: i, j, kk, l, ii, jj
     ! Cache-blocked transpose (pure data movement): bs x bs tiles keep both
     ! the source rows and the destination columns in cache.
     do kk = 1, nk
        do jj = 1, n2, bs
        do ii = 1, n1, bs
           do j = jj, min(n2, jj+bs-1)
              l = (kk-1)*n2 + j
              do i = ii, min(n1, ii+bs-1)
                 g(l, i) = xin(i, j, k0+kk-1)
              enddo
           enddo
        enddo
        enddo
     enddo
end subroutine xbatch_pack


!> Same as xbatch_pack, but into columns 6..n1+5 of g(n2*nk, n1+10): the
!! layout MPI_pade_int / MPI_pade_der use with their 5-plane halos, so they
!! need no copy of their own.
subroutine xbatch_pack_pad(n1, n2, n3, nk, k0, xin, g)
     implicit none
     integer :: n1, n2, n3, nk, k0
     real, dimension(n1, n2, n3)   :: xin
     real, dimension(n2*nk, n1+10) :: g
     integer, parameter :: bs = 32
     integer :: i, j, kk, l, ii, jj
     do kk = 1, nk
        do jj = 1, n2, bs
        do ii = 1, n1, bs
           do j = jj, min(n2, jj+bs-1)
              l = (kk-1)*n2 + j
              do i = ii, min(n1, ii+bs-1)
                 g(l, i+5) = xin(i, j, k0+kk-1)
              enddo
           enddo
        enddo
        enddo
     enddo
end subroutine xbatch_pack_pad


subroutine xbatch_unpack(n1, n2, n3, nk, k0, g, xout)
     implicit none
     integer :: n1, n2, n3, nk, k0
     real, dimension(n2*nk, n1)    :: g
     real, dimension(n1, n2, n3)   :: xout
     integer, parameter :: bs = 32          ! tile size of the transpose
     integer :: i, j, kk, l, ii, jj
     do kk = 1, nk
        do jj = 1, n2, bs
        do ii = 1, n1, bs
           do j = jj, min(n2, jj+bs-1)
              l = (kk-1)*n2 + j
              do i = ii, min(n1, ii+bs-1)
                 xout(i, j, k0+kk-1) = g(l, i)
              enddo
           enddo
        enddo
        enddo
     enddo
end subroutine xbatch_unpack


!=====================================================================
! Labels of the x-direction lines, stored as lab2(j, i)
!=====================================================================
subroutine xline_labels(n1, n2, igrid, fgflag, lab2, pnflag, haveHoles)

     use griddefs_mod

     implicit none

     integer                    :: n1, n2, igrid
     character(len=1)           :: fgflag, pnflag
     logical                    :: haveHoles
     integer, dimension(n2, n1) :: lab2
     integer                    :: j

     ! igrid = -1 is special for accomodating inflow turbulence
     if(igrid.eq.-1) then

       if(fgflag.eq.'p' .or. fgflag.eq.'P') then
          lab2(:,:) = 10
       elseif(fgflag.eq.'n' .or. fgflag.eq.'N') then
          lab2(:,1) = 1
          lab2(:,2) = 2
          lab2(:,3) = 3
          lab2(:,4:n1-3) = 10
          lab2(:,n1-2) = -3
          lab2(:,n1-1) = -2
          lab2(:,n1)   = -1
       else
          stop 'Error: invalid flag specified in x-wrapper'
       endif

       pnflag = fgflag
       haveHoles = .false.

     else

        if(fgflag.eq.'f' .or. fgflag.eq.'F') then
           do j = 1, n2
              lab2(j,1:n1) = grids(igrid)%flow_labels(1:n1,j,1)
           enddo
           pnflag = grids(igrid)%flow_pnflags(1)
        elseif(fgflag.eq.'g' .or. fgflag.eq.'G') then
           do j = 1, n2
              lab2(j,1:n1) = grids(igrid)%grid_labels(1:n1,j,1)
           enddo
           pnflag = grids(igrid)%grid_pnflags(1)
        endif

        haveHoles = grids(igrid)%haveHolePoints

     endif

end subroutine xline_labels


!=====================================================================
!> @brief Interpolation along x between rho-nodes and shifted nodes (L: to i-1/2, R: to i).
!! @see disc_ops
subroutine xint(n1, n2, n3, xin, xout, lrflag, fgflag, igrid, icomm)
! --------------------------------------------------------------------
! Wrapper for x-direction interpolation.
!
! R. Bhaskaran (batched over k-planes)
! --------------------------------------------------------------------

     use padecache_mod, only: pade_xbatch

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real, dimension(n1,n2,n3)    :: xin, xout

     character(len=1)             :: pnflag
     integer                      :: nkb, nk, k0, lot, nklab
     integer, allocatable         :: lab2(:,:), glab(:)
     real, allocatable            :: g(:), dg(:)

     nkb = pade_xbatch(n1, n2, n3)
     allocate(lab2(n2,n1), glab(n2*nkb*n1))
     allocate(g(n2*nkb*(n1+10)), dg(n2*nkb*n1))   ! g padded with 5+5 halo planes

     call xline_labels(n1, n2, igrid, fgflag, lab2, pnflag, haveHoles)

     nklab = -1     ! labels are filled again only when the batch size changes
     do k0 = 1, n3, nkb
        nk  = min(nkb, n3-k0+1)
        lot = n2*nk
        if (nk /= nklab) call xbatch_labels(n1, n2, nk, lab2, glab)
        nklab = nk
        call xbatch_pack_pad(n1, n2, n3, nk, k0, xin, g)
        call MPI_pade_int(n1, lot, g, dg, lrflag, pnflag, glab, icomm, haveHoles)
        call xbatch_unpack(n1, n2, n3, nk, k0, dg, xout)
     enddo

     deallocate(g, dg, lab2, glab)

return
end subroutine xint


!========================================================================
!> @brief First derivative along x on the staggered grid (L / R as in xint).
!! @see disc_ops
subroutine xder(n1, n2, n3, xin, xout, lrflag, fgflag, igrid, ds, icomm)
! -----------------------------------------------------------------------
! Wrapper for computing x-direction derivative.
!
! R. Bhaskaran (batched over k-planes)
! -----------------------------------------------------------------------

     use padecache_mod, only: pade_xbatch

     implicit none

     character(len=1)             :: lrflag, fgflag
     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: ds
     real, dimension(n1,n2,n3)    :: xin, xout

     character(len=1)             :: pnflag
     integer                      :: nkb, nk, k0, lot, nklab
     integer, allocatable         :: lab2(:,:), glab(:)
     real, allocatable            :: g(:), dg(:)

     nkb = pade_xbatch(n1, n2, n3)
     allocate(lab2(n2,n1), glab(n2*nkb*n1))
     allocate(g(n2*nkb*(n1+10)), dg(n2*nkb*n1))   ! g padded with 5+5 halo planes

     call xline_labels(n1, n2, igrid, fgflag, lab2, pnflag, haveHoles)

     nklab = -1     ! labels are filled again only when the batch size changes
     do k0 = 1, n3, nkb
        nk  = min(nkb, n3-k0+1)
        lot = n2*nk
        if (nk /= nklab) call xbatch_labels(n1, n2, nk, lab2, glab)
        nklab = nk
        call xbatch_pack_pad(n1, n2, n3, nk, k0, xin, g)
        call MPI_pade_der(n1, lot, g, dg, lrflag, pnflag, glab, ds, icomm, haveHoles)
        call xbatch_unpack(n1, n2, n3, nk, k0, dg, xout)
     enddo

     deallocate(g, dg, lab2, glab)

return
end subroutine xder


!=====================================================================
!> @brief Collocated fourth derivative along x (LAD).
subroutine xder4coll(n1, n2, n3, xin, xout, igrid, ds, icomm)
! --------------------------------------------------------------------
! Wrapper for collocated 4th derivative in x-direction.
!
! R. Bhaskaran (batched over k-planes)
! --------------------------------------------------------------------

     use padecache_mod, only: pade_xbatch

     implicit none

     logical                      :: haveHoles
     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: ds
     real, dimension(n1,n2,n3)    :: xin, xout

     character(len=1)             :: pnflag
     integer                      :: nkb, nk, k0, lot, nklab
     integer, allocatable         :: lab2(:,:), glab(:)
     real, allocatable            :: g(:), dg(:)

     nkb = pade_xbatch(n1, n2, n3)
     allocate(lab2(n2,n1), glab(n2*nkb*n1))
     allocate(g(n2*nkb*n1), dg(n2*nkb*n1))

     ! Flow labels (only used by MPI_pade_der4coll when there are holes)
     call xline_labels(n1, n2, igrid, 'F', lab2, pnflag, haveHoles)

     nklab = -1     ! labels are filled again only when the batch size changes
     do k0 = 1, n3, nkb
        nk  = min(nkb, n3-k0+1)
        lot = n2*nk
        if (nk /= nklab) call xbatch_labels(n1, n2, nk, lab2, glab)
        nklab = nk
        call xbatch_pack(n1, n2, n3, nk, k0, xin, g)
        call MPI_pade_der4coll(n1, lot, g, dg, pnflag, glab, ds, icomm, haveHoles)
        call xbatch_unpack(n1, n2, n3, nk, k0, dg, xout)
     enddo

     deallocate(g, dg, lab2, glab)

return
end subroutine xder4coll



!=====================================================================
!> @brief Compact filter along x with boundary and hole closures (label aware).
!! @see disc_filter
subroutine xfilt_everywhere(n1, n2, n3, q, alfa, igrid, icomm)
! --------------------------------------------------------------------
! Wrapper for x-direction filter (single variable).
!
! R. Bhaskaran (batched over k-planes)
! --------------------------------------------------------------------

     implicit none

     integer                      :: n1, n2, n3, igrid, icomm
     real                         :: alfa
     real, dimension(n1,n2,n3)    :: q

     call xfilt_everywhere_nv(n1, n2, n3, 1, q, alfa, igrid, icomm)

return
end subroutine xfilt_everywhere


!=====================================================================
!> @brief Compact filter along x applied to several variables in one batched solve (optimized branch).
subroutine xfilt_everywhere_nv(n1, n2, n3, nv, q, alfa, igrid, icomm)
! --------------------------------------------------------------------
! x-direction filter applied to nv variables q(:,:,:,1:nv) at once.
! The variables are stacked along the k direction, so a single call
! filters all of them (same alfa for every variable).
! --------------------------------------------------------------------

     use padecache_mod, only: pade_xbatch

     implicit none

     integer                        :: n1, n2, n3, nv, igrid, icomm
     real                           :: alfa
     real, dimension(n1,n2,n3*nv)   :: q

     character(len=1)               :: pnflag
     logical                        :: haveHoles
     integer                        :: nkb, nk, k0, lot, n3v, nklab
     integer, allocatable           :: lab2(:,:), glab(:)
     real, allocatable              :: g(:)

     n3v = n3*nv
     nkb = pade_xbatch(n1, n2, n3v)
     allocate(lab2(n2,n1), glab(n2*nkb*n1))
     allocate(g(n2*nkb*n1))

     call xline_labels(n1, n2, igrid, 'F', lab2, pnflag, haveHoles)

     nklab = -1     ! labels are filled again only when the batch size changes
     do k0 = 1, n3v, nkb
        nk  = min(nkb, n3v-k0+1)
        lot = n2*nk
        if (nk /= nklab) call xbatch_labels(n1, n2, nk, lab2, glab)
        nklab = nk
        call xbatch_pack(n1, n2, n3v, nk, k0, q, g)
        call MPI_pade_filt_everywhere(n1, lot, g, alfa, pnflag, glab, icomm)
        call xbatch_unpack(n1, n2, n3v, nk, k0, g, q)
     enddo

     deallocate(g, lab2, glab)

return
end subroutine xfilt_everywhere_nv


!=========================================================
!> @brief Gaussian filter along x for the LAD coefficients.
subroutine xgaussfilt(n1, n2, n3, q, igrid, icomm)
! --------------------------------------------------------
! Wrapper to apply gaussian filter in x-direction
! (batched over k-planes)
! --------------------------------------------------------

     use padecache_mod, only: pade_xbatch

     implicit none

     ! Procedure Variables
     integer :: n1, n2, n3, igrid, icomm
     real, dimension(n1,n2,n3) :: q

     ! Local variables
     character(len=1)     :: pnflag
     logical              :: haveHoles
     integer              :: nkb, nk, k0, lot, nklab
     integer, allocatable :: lab2(:,:), glab(:)
     real, allocatable    :: g(:)

     nkb = pade_xbatch(n1, n2, n3)
     allocate(lab2(n2,n1), glab(n2*nkb*n1))
     allocate(g(n2*nkb*n1))

     call xline_labels(n1, n2, igrid, 'F', lab2, pnflag, haveHoles)

     nklab = -1     ! labels are filled again only when the batch size changes
     do k0 = 1, n3, nkb
        nk  = min(nkb, n3-k0+1)
        lot = n2*nk
        if (nk /= nklab) call xbatch_labels(n1, n2, nk, lab2, glab)
        nklab = nk
        call xbatch_pack(n1, n2, n3, nk, k0, q, g)
        call gaussfilt(n1, lot, g, glab, pnflag, .true., icomm)
        call xbatch_unpack(n1, n2, n3, nk, k0, g, q)
     enddo

     deallocate(g, lab2, glab)

return
end subroutine xgaussfilt
