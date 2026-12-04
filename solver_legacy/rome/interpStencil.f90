!> @file interpStencil.f90
!! @brief Stencil offsets for the Hermite / Lagrange interpolation.
!! @see ov_hermite

! Subroutine: DefineInterpStencil
! Given the order of the interpolating polynomial N, define the indices of
! the interpolation node points. The indices are defined in terms of
! offsets relative to the lower left corner of the cell surrounding the point
! to be interpolated.  This routine also establishes the required
! number of interpolation node points by setting the shared variable IM.
!> @brief Defines the corner offsets of the interpolation stencils.
Subroutine InterpStencil_init
  use interpcoeffs_mod
  IMPLICIT NONE

  Integer :: Factorial

  ! Lagrange stencil
  istenc(:,1) = (/ 0, &
                 1, 0, &
                 1, -1, 1, &
                 0, 2, -1, 0, &
                 1, 2, -1, 3, 0, &
                 2, -2, 1, -2, 1, -1 /)
  jstenc(:,1) = (/ 0, &
                 0, 1, &
                 1, 0, -1, &
                 2, 1, 1, -1, &
                 2, 0, -1, 0, 3, &
                 2, 0, -2, 1, 3, 2 /)

  Select Case (int_order)
  Case (5)
     istenc(:,2) = (/ 0, 1, 0, 1,   -1, 2, 0, &
          2, -1, 0, 1, 2, -1, 3, 0, 2, -2, 1, -2, 1, -1 /)
     jstenc(:,2) = (/ 0, 0, 1, 1,   -1, 0, 2, &
          1, 1, -1, 2, 0, -1, 0, 3, 2, 0, -2, 1, 3, 2 /)
  Case (4)
     istenc(:,2) = (/ 0, 1, 0, 1,   0, 0, 0, &
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 /)
     jstenc(:,2) = (/ 0, 0, 1, 1,   0, 0, 0, &
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 /)
  Case Default
     Stop 'Hermite interpolation order must be = 4 or 5.'
  End Select

  Select Case (interp_type)  ! shared variable interp_type = 1 or 2
  Case (1)  ! Bivariate Lagrange interpolation
     IM = Factorial(int_order+2) / Factorial(int_order) / 2
  Case (2)  ! Bivariate uniform Hermite interpolation
     ! Check that int_order is not a multiple of 3
     !If (MOD(int_order,3) .EQ. 0) Stop 'Uniform Hermite interpolation not&
     !     & possible for the specified order'

     !IM = Factorial(int_order+2) / Factorial(int_order) / 6
     ! Either uniform 5th order Hermite interpolation or "incomplete"
     ! 4th order Hermite interpolation polynomials.
     If (int_order .EQ. 4) Then
        IM = 4
     Else
        IM = 7
     End If
  Case Default
     Write(*,'(''Interpolation type = '', I5)') interp_type
     Stop 'Incorrect interpolation type specified'
  End Select

  Return

End Subroutine InterpStencil_init

! Function: Factorial
! Computes n! = n * (n-1) * (n-2) *  ... * 1
Recursive Function Factorial(n) Result(res)

  Integer :: n, res

  If (n .EQ. 1) Then
     res = 1
  Else
     res = n * Factorial(n-1)
  End If

End Function Factorial

