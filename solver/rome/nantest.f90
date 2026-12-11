!> @file nantest.f90
!! @brief NaN detection.


!========================================================================
!> @brief Sets haveNaN if the array contains a NaN.
subroutine nanDetect(lot, q, haveNaN)
! -----------------------------------------------------------------------
! Purpose: Test the array q(lot) for NaNs and infinities.
!
! R. Bhaskaran
! January 10th, 2009
! -----------------------------------------------------------------------

      implicit none

      ! Procedure variables
      integer              :: lot, haveNaN
      real, dimension(lot) :: q

      ! Local variables
      integer(8)           :: bits
      integer              :: i

      ! A value is NaN or +-Inf when all 11 exponent bits are set. The test
      ! is done on the bit pattern, so that it cannot be removed by
      ! fast floating-point models (-fp-model fast, -ffast-math), which may
      ! assume that NaN never occurs and fold x /= x to false. Unlike a test
      ! on maxval(q), which may skip NaNs, it finds a single NaN anywhere.
      haveNaN = 0
      do i = 1, lot
          bits = transfer(q(i), bits)
          if (iand(ishft(bits, -52), 2047_8) == 2047_8) then
              haveNaN = 1
              exit
          endif
      enddo

return
end subroutine nanDetect
