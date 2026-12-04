!> @file nantest.f90
!! @brief NaN detection.


!========================================================================
!> @brief Sets haveNaN if the array contains a NaN.
subroutine nanDetect(lot, q, haveNaN)
! -----------------------------------------------------------------------
! Purpose: Test the array q(lot) for NaNs. Works with ifort and gfortran
! without any special flags. Use the flag -Kieee for pgf90.
!
! R. Bhaskaran
! January 10th, 2009
! -----------------------------------------------------------------------

      implicit none

      ! Procedure variables
      integer              :: lot, haveNaN
      real, dimension(lot) :: q

      ! Local variables
      real                 :: max_q


      max_q = maxval(q)

      haveNaN = 0

      ! This works, but should use ieee_is_nan with a Fortran 2003 compiler.
      if(max_q /= max_q) haveNaN = 1

      ! Test for +- Infinity -- again this must be replaced by ieee_isfinite.
      if(abs(max_q) > huge(max_q)) haveNaN = 1

return
end subroutine nanDetect
