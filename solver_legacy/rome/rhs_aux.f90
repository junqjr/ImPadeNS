!> @file rhs_aux.f90
!! @brief Primitive variables, velocity interpolation and derivatives used by the RHS.
!! @see formulation


!=======================================================================
! Auxiliary subroutines for calculating the RHS (fluxes).
!=======================================================================
module rhsaux_mod

end module rhsaux_mod


!=======================================================================
!> @brief Pressure (times sqrt(g)), temperature and contravariant velocities at their nodes from the conserved variables.
subroutine eval_primvars(n1, n2, n3, q, p, T, u, gamma, g_11, g_22, g_12, g_33, ig)
! ----------------------------------------------------------------------
! Subroutine for evaluating primitive variables from conserved variables
! ----------------------------------------------------------------------

    use mpicomms_mod
    implicit none

    ! Procedure varaiables
    integer :: n1, n2, n3, ig
    
    real, dimension(n1,n2,n3,5) :: q
    real, dimension(n1,n2,n3)   :: p, T
    real, dimension(n1,n2,n3,3) :: u
    real, dimension(n1,n2)      :: g_11, g_22, g_12
    real                        :: g_33 
    real                        :: gamma

    ! Local variables
    integer                     :: k

    real, allocatable           :: tmp1(:,:,:), tmp2(:,:,:)
    real, allocatable           :: tmp3(:,:,:), crosstmp(:,:,:,:)


 
    allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), tmp3(n1,n2,n3))
    allocate(crosstmp(n1,n2,n3,2))


    ! tmp1=1/rho i.e. the specific volume
    tmp1=1./q(:,:,:,1)


    ! Now find the velocity components at their respective nodes
    call xint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig, MPI_X_COMM)
    u(:,:,:,1)=q(:,:,:,2)*tmp2

    call yint(n1, n2, n3, tmp1, tmp2, 'L', 'F', ig)
    u(:,:,:,2)=q(:,:,:,3)*tmp2

    if (n3 > 1) then
       call zint(n1, n2, n3, tmp1, tmp2, 'L', ig, MPI_Z_COMM)
       u(:,:,:,3)=q(:,:,:,4)*tmp2
    else
       u(:,:,:,3) = 0.d0
    endif


    ! Now evaluate the pressure and temperature
    call xint(n1, n2, n3, q(:,:,:,2), tmp2, 'R', 'F', ig, MPI_X_COMM)
    call xint(n1, n2, n3, u(:,:,:,1), tmp3, 'R', 'F', ig, MPI_X_COMM)
    
    do k=1,n3
        tmp1(:,:,k)=tmp2(:,:,k)*tmp3(:,:,k)*g_11
    enddo

    crosstmp(:,:,:,1) = tmp2
    crosstmp(:,:,:,2) = tmp3

    call yint(n1, n2, n3, q(:,:,:,3), tmp2, 'R', 'F', ig)
    call yint(n1, n2, n3, u(:,:,:,2), tmp3, 'R', 'F', ig)

    do k=1,n3
        tmp1(:,:,k) = tmp1(:,:,k) + tmp2(:,:,k)*tmp3(:,:,k)*g_22 + crosstmp(:,:,k,1)*tmp3(:,:,k)*g_12 + &
                                    crosstmp(:,:,k,2)*tmp2(:,:,k)*g_12 
    enddo

    if (n3 > 1) then
       call zint(n1, n2, n3, q(:,:,:,4), tmp2, 'R', ig, MPI_Z_COMM)
       call zint(n1, n2, n3, u(:,:,:,3), tmp3, 'R', ig, MPI_Z_COMM)
   
       tmp1=tmp1+tmp2*tmp3*g_33
    endif 

    p=(gamma-1.d0)*(q(:,:,:,5) - 0.5d0*tmp1)

    tmp1=1.d0/q(:,:,:,1)
    T=gamma*tmp1*p/((gamma-1.d0))

    deallocate(tmp1, tmp2, tmp3)
    deallocate(crosstmp)

return
end subroutine eval_primvars


!=======================================================================
!> @brief Derivatives du^i/dxi^j of the contravariant velocities at the nodes needed by the stress tensor.
subroutine velders(n1, n2, n3, u, du, divu, dxyz, ig)
! ----------------------------------------------------------------------
! Subroutine to evaluate derivatives of the velocity field
! ----------------------------------------------------------------------

    use mpicomms_mod
    implicit none

    integer :: n1, n2, n3, ig
    real, dimension(n1, n2, n3, 3) :: u
    real, dimension(n1, n2, n3, 9) :: du
    real, dimension(n1, n2, n3)    :: divu
    real, dimension(3)             :: dxyz
 
    call xder(n1, n2, n3, u(:,:,:,1), du(:,:,:,1), 'R', 'F', ig, dxyz(1), MPI_X_COMM)
    call xder(n1, n2, n3, u(:,:,:,2), du(:,:,:,4), 'L', 'F', ig, dxyz(1), MPI_X_COMM)
    call xder(n1, n2, n3, u(:,:,:,3), du(:,:,:,7), 'L', 'F', ig, dxyz(1), MPI_X_COMM)

    call yder(n1, n2, n3, u(:,:,:,1), du(:,:,:,2), 'L', 'F', ig, dxyz(2)) 
    call yder(n1, n2, n3, u(:,:,:,2), du(:,:,:,5), 'R', 'F', ig, dxyz(2))
    call yder(n1, n2, n3, u(:,:,:,3), du(:,:,:,8), 'L', 'F', ig, dxyz(2)) 

    call zder(n1, n2, n3, u(:,:,:,1), du(:,:,:,3), 'L', ig, dxyz(3), MPI_Z_COMM)
    call zder(n1, n2, n3, u(:,:,:,2), du(:,:,:,6), 'L', ig, dxyz(3), MPI_Z_COMM)
    call zder(n1, n2, n3, u(:,:,:,3), du(:,:,:,9), 'R', ig, dxyz(3), MPI_Z_COMM)

    divu=du(:,:,:,1)+du(:,:,:,5)+du(:,:,:,9)
    
return
end subroutine velders


!=======================================================================
!> @brief Viscosity coefficient interpolated to the stress nodes.
subroutine mubyre(n1, n2, n3, muatrho, mu, ig)
! ----------------------------------------------------------------------
! Subroutine to calculate the coefficient of viscosity mu/Re at
! the tau_12, tau_13, tau_23 locations
! ----------------------------------------------------------------------

    use mpicomms_mod
    implicit none

    integer :: n1, n2, n3, ig
    real, dimension(n1, n2, n3) :: muatrho
    real, dimension(n1, n2, n3, 3) :: mu
    real, allocatable :: tmp1(:,:,:)
 
    allocate(tmp1(n1,n2,n3))

    call xint(n1, n2, n3, muatrho, tmp1, 'L', 'F', ig, MPI_X_COMM)

    call yint(n1, n2, n3, tmp1, mu(:,:,:,1), 'L', 'F', ig)

    call zint(n1, n2, n3, tmp1, mu(:,:,:,2), 'L', ig, MPI_Z_COMM)


    call yint(n1, n2, n3, muatrho, tmp1, 'L', 'F', ig)
    call zint(n1, n2, n3, tmp1, mu(:,:,:,3), 'L', ig, MPI_Z_COMM)

    deallocate(tmp1)

return
end subroutine mubyre


!=======================================================================
!> @brief Interpolates the contravariant velocities to all node types (rho, corner, edges).
subroutine velint(n1, n2, n3, u, uint, ig)
! ----------------------------------------------------------------------
! Subroutine to interpolate the velocity field - stored in uvwint
! ----------------------------------------------------------------------

    use mpicomms_mod
    implicit none

    integer :: n1, n2, n3, ig
    real, dimension(n1, n2, n3, 3) :: u
    real, dimension(n1, n2, n3, 9) :: uint
 
    call xint(n1, n2, n3, u(:,:,:,1), uint(:,:,:,1), 'R', 'F', ig, MPI_X_COMM)
    call xint(n1, n2, n3, u(:,:,:,2), uint(:,:,:,4), 'L', 'F', ig, MPI_X_COMM)
    call xint(n1, n2, n3, u(:,:,:,3), uint(:,:,:,7), 'L', 'F', ig, MPI_X_COMM)

    call yint(n1, n2, n3, u(:,:,:,1), uint(:,:,:,2), 'L', 'F', ig)
    call yint(n1, n2, n3, u(:,:,:,2), uint(:,:,:,5), 'R', 'F', ig)
    call yint(n1, n2, n3, u(:,:,:,3), uint(:,:,:,8), 'L', 'F', ig)

    call zint(n1, n2, n3, u(:,:,:,1), uint(:,:,:,3), 'L', ig, MPI_Z_COMM)
    call zint(n1, n2, n3, u(:,:,:,2), uint(:,:,:,6), 'L', ig, MPI_Z_COMM)
    call zint(n1, n2, n3, u(:,:,:,3), uint(:,:,:,9), 'R', ig, MPI_Z_COMM)

return
end subroutine velint




