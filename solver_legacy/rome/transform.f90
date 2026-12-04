!> @file transform.f90
!! @brief Conversions between contravariant, covariant and Cartesian components of vectors and tensors.


!=======================================================================
!  Transforms the contravariant variables to the physical variable
!  and vice versa
!=======================================================================


!=======================================================================
subroutine cphys_to_ccont(n1, n2, n3, q, Jac, g11, g12, g22, g33, g_33, dydx)
! ----------------------------------------------------------------------
! Takes collocated physical primitive variables and replaces it with
! collocated contravariant primitive variables
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,5) :: q
    real, dimension(n1,n2,4)    :: dydx, Jac
    real, dimension(n1,n2,4)    :: g11, g12, g22
    real                        :: g33, g_33

    real, allocatable           :: qtmp(:,:,:,:)
    integer                     :: i, j, k

    allocate(qtmp(n1,n2,n3,5))

    ! First evaluate the covariant variables v_i
    do k=1,n3
    do j=1,n2
    do i=1,n1
        qtmp(i,j,k,2) = dydx(i,j,1)*q(i,j,k,2) + dydx(i,j,3)*q(i,j,k,3)
        qtmp(i,j,k,3) = dydx(i,j,2)*q(i,j,k,2) + dydx(i,j,4)*q(i,j,k,3)
        qtmp(i,j,k,4) = q(i,j,k,4)*sqrt(g_33)
    enddo
    enddo
    enddo

    ! Now evaluate the contravariant variables v^i
    ! and multiply density and pressure by the Jacobian
    do k=1,n3
    do j=1,n2
    do i=1,n1
        q(i,j,k,1) = q(i,j,k,1)*Jac(i,j,1)
        q(i,j,k,2) = g11(i,j,1)*qtmp(i,j,k,2)+g12(i,j,1)*qtmp(i,j,k,3)
        q(i,j,k,3) = g12(i,j,1)*qtmp(i,j,k,2)+g22(i,j,1)*qtmp(i,j,k,3)
        q(i,j,k,4) = g33*qtmp(i,j,k,4)
        q(i,j,k,5) = q(i,j,k,5)*Jac(i,j,1)
    enddo
    enddo
    enddo

    deallocate(qtmp)

return
end subroutine cphys_to_ccont



!=======================================================================
subroutine vec_c_to_c(n1, n2, n3, a, f11, f12, f22, f33)
! ----------------------------------------------------------------------
! Transforms a covariant vector a_i to its contravariant counterpart
! and a contravariant vector to its covariant counterpart depending
! on the metric tensor that is input.
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3, i, j, k
    real, dimension(n1,n2,n3,3) :: a
    real, dimension(n1,n2)      :: f11, f22, f12
    real                        :: f33
    real, allocatable           :: ac(:,:,:,:)

    allocate(ac(n1,n2,n3,3))

    do k=1,n3
    do j=1,n2
    do i=1,n1
        ac(i,j,k,1) = f11(i,j)*a(i,j,k,1) + f12(i,j)*a(i,j,k,2)
        ac(i,j,k,2) = f12(i,j)*a(i,j,k,1) + f22(i,j)*a(i,j,k,2)
        ac(i,j,k,3) = f33*a(i,j,k,3)
    enddo
    enddo
    enddo

    a = ac

    deallocate(ac)

return
end subroutine vec_c_to_c


!=======================================================================
!> @brief Contravariant to Cartesian vector components.
subroutine vec_cont_to_cart(n1, n2, n3, a, dydx, g_33)
! ----------------------------------------------------------------------
! Transforms a contravariant vector a^i to Cartesian coordinates
! both being located at the rho-node
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3, i, j, k
    real, dimension(n1,n2,n3,3) :: a
    real, dimension(n1,n2,4)    :: dydx
    real                        :: g_33
    real, allocatable           :: acart(:,:,:,:)


    allocate(acart(n1,n2,n3,3))

    do k=1,n3
    do j=1,n2
    do i=1,n1
        acart(i,j,k,1) = dydx(i,j,1)*a(i,j,k,1) + dydx(i,j,2)*a(i,j,k,2)
        acart(i,j,k,2) = dydx(i,j,3)*a(i,j,k,1) + dydx(i,j,4)*a(i,j,k,2)
        acart(i,j,k,3) = sqrt(g_33)*a(i,j,k,3)
    enddo
    enddo
    enddo

    a = acart

    deallocate(acart)

return
end subroutine vec_cont_to_cart


!=======================================================================
!> @brief Covariant to Cartesian vector components.
subroutine vec_cov_to_cart(n1, n2, n3, a, g11, g22, g12, g33, dydx, g_33)
! ----------------------------------------------------------------------
! Transforms a covariant vector a_i to Cartesian coordinates
! both being located at the rho-node
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,3) :: a
    real, dimension(n1,n2)      :: g11, g22, g12
    real                        :: g33
    real, dimension(n1,n2,4)    :: dydx
    real                        :: g_33

    ! Transform covariant vector to contravariant
    call vec_c_to_c(n1, n2, n3, a, g11, g12, g22, g33)

    ! Now transform contravariant vector to Cartesian
    call vec_cont_to_cart(n1, n2, n3, a, dydx, g_33)

return
end subroutine vec_cov_to_cart


!=======================================================================
!> @brief Cartesian to covariant vector components.
subroutine vec_cart_to_cov(n1, n2, n3, a, dydx, g_33)
! ----------------------------------------------------------------------
! Transforms a Cartesian vector to its covariant components
! both being located at the rho-node.  The input Cartesian vector
! is replaced with the covariant components.
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,3) :: a, acart
    real, dimension(n1,n2,4)    :: dydx
    real                        :: g_33
    integer                     :: i, j, k

    ! Transform Cartesian vector to covariant
    do k=1,n3
    do j=1,n2
    do i=1,n1
        acart(i,j,k,1) = dydx(i,j,1)*a(i,j,k,1) + dydx(i,j,3)*a(i,j,k,2)
        acart(i,j,k,2) = dydx(i,j,2)*a(i,j,k,1) + dydx(i,j,4)*a(i,j,k,2)
        acart(i,j,k,3) = sqrt(g_33)*a(i,j,k,3)
    enddo
    enddo
    enddo
    
    a = acart

return
end subroutine vec_cart_to_cov


!=======================================================================
!> @brief Cartesian to contravariant vector components.
subroutine vec_cart_to_cont(n1, n2, n3, a, g11, g12, g22, g33, dydx, g_33)
! ----------------------------------------------------------------------
! Transforms a Cartesian vector to its contravariant components
! both being located at the rho-node.  The input Cartesian vector
! is replaced with the covariant components.
! ----------------------------------------------------------------------

    implicit none

    integer                     :: n1, n2, n3
    real, dimension(n1,n2,n3,3) :: a
    real, dimension(n1,n2)      :: g11, g22, g12
    real                        :: g33
    real, dimension(n1,n2,4)    :: dydx
    real                        :: g_33

    ! Transform Cartesian vector to covariant first
    call vec_cart_to_cov(n1, n2, n3, a, dydx, g_33)

    ! Now transform covariant components into contravariant ones.
    call vec_c_to_c(n1, n2, n3, a, g11, g12, g22, g33)

return
end subroutine vec_cart_to_cont




!=======================================================================
!> @brief Contravariant to Cartesian components of a symmetric tensor.
subroutine tens_cont_to_cart(n1, n2, n3, sij, dydx, g_33)
! ----------------------------------------------------------------------
! Transforms a second order symmetric contravariant tensor s^ij to 
! Cartesian, both located at the rho-node
! ----------------------------------------------------------------------

    implicit none
    integer                     :: n1, n2, n3, i, j, k
    real, dimension(n1,n2,n3,6) :: sij
    real, dimension(n1,n2,4)    :: dydx
    real                        :: g_33

    real, allocatable           :: sijtmp(:,:,:,:)

    allocate(sijtmp(n1,n2,n3,6))

    do k=1,n3
    do j=1,n2
    do i=1,n1
        sijtmp(i,j,k,1) = dydx(i,j,1)**2*sij(i,j,k,1) + dydx(i,j,2)**2*sij(i,j,k,2) + &
                          2.0*dydx(i,j,1)*dydx(i,j,2)*sij(i,j,k,4)
        sijtmp(i,j,k,2) = dydx(i,j,3)**2*sij(i,j,k,1) + dydx(i,j,4)**2*sij(i,j,k,2) + &
                          2.0*dydx(i,j,3)*dydx(i,j,4)*sij(i,j,k,4)
        sijtmp(i,j,k,3) = g_33*sij(i,j,k,3)

        sijtmp(i,j,k,4) = dydx(i,j,1)*dydx(i,j,3)*sij(i,j,k,1) + dydx(i,j,2)*dydx(i,j,4)*sij(i,j,k,2) + &
                          (dydx(i,j,1)*dydx(i,j,4)+dydx(i,j,2)*dydx(i,j,3))*sij(i,j,k,4)
        sijtmp(i,j,k,5) = sqrt(g_33)*(dydx(i,j,1)*sij(i,j,k,5) + dydx(i,j,2)*sij(i,j,k,6))
        sijtmp(i,j,k,6) = sqrt(g_33)*(dydx(i,j,3)*sij(i,j,k,5) + dydx(i,j,4)*sij(i,j,k,6))
    enddo
    enddo
    enddo

    sij = sijtmp

    deallocate(sijtmp)

return
end subroutine tens_cont_to_cart


