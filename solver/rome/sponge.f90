!> @file sponge.f90
!! @brief Sponge (damping) terms near i- and j-boundaries.
!! @see bc_sponge



! This subroutine applies an sponge for specification
! of known disturbances (e.g. - Plane acoustic wave for 
! receptivity calculation).

!===============================================================
!> @brief Sponge term sigma (q - q_ref) near an i-boundary, sigma = Asp (distance / width)^Nsp.
!! @see bc_sponge
subroutine Isponge(n1, n2, n3, n1beg, n1end, sponge, q, qsp, g_11, g_12, g_22, g_33, Jac)
! --------------------------------------------------------------
! Apply sponge term at i-boundaries.  n1beg is the first point
! where the sponge is applied (i.e. sponge strength is zero
! at n1beg) and n1end is the point where the sponge is 
! strongest. Need to take care of the mpi-partitioning in x.
! --------------------------------------------------------------
    use constants_mod
    use mpicomms_mod
    implicit none

    ! Input/Output variables
    integer :: n1, n2, n3, n1beg, n1end
    real, dimension(n1, n2, n3, 5) :: sponge
    real, dimension(n1, n2, n3, 5) :: q, qsp

    real, dimension(n1,n2,4)       :: g_11, g_12, g_22, Jac
    real                           :: g_33

    ! Collocated velocity and q^2
    real, allocatable              :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), uvwint(:,:,:,:)

    ! Sponge definition
    real    :: sigmau, sigmarho
    integer :: n1sp

    ! Temporary variables
    integer :: i, j, k, nlow, nhigh, dirn
    integer :: iglobal, Ifirst, Ilast, nstart, nend

    if (mod(Nsp,2).ne.0) write(*,*) ' WARNING in Isponge - Nsp has to be divisible by 2 !!'

    if (n1beg > n1end) then
      nlow  = n1end
      nhigh = n1beg
      dirn  = -1
    else
      nlow  = n1beg
      nhigh = n1end
      dirn  = 1
    endif
    n1sp  = nhigh - nlow 

    ! Initialize
    sponge = 0.0d0

    Ifirst = my_col*n1 + 1
    Ilast  = Ifirst + n1 - 1

    if(nlow .le. Ifirst) then 
       nstart = 1
    elseif(nlow .gt. Ifirst .and. nlow .le. Ilast) then 
       nstart = nlow - Ifirst + 1
    else 
       goto 100
    endif

    if(nhigh .lt. Ifirst) then 
       goto 100
    elseif(nhigh .ge. Ifirst .and. nhigh .lt. Ilast) then 
       nend = nhigh - Ifirst + 1
    else 
       nend = n1
    endif

    do i = nstart, nend
      iglobal = my_col*n1 + i

      if(dirn.eq.-1) then  ! First point in sponge is a rho-node
        sigmarho = Asp * (dble(n1beg-iglobal)/dble(n1sp))**Nsp
        sigmau   = Asp * ((0.5d0+dble(n1beg-iglobal))/dble(n1sp))**Nsp
      else                 ! First point in sponge is a u-node
        sigmau   = Asp * (dble(iglobal-n1beg)/dble(n1sp))**Nsp
        sigmarho = Asp * ((0.5d0+dble(iglobal-n1beg))/dble(n1sp))**Nsp
      endif

      do k = 1, n3
      do j = 1, n2
        sponge(i,j,k,1) = sigmarho * (q(i,j,k,1) - qsp(i,j,k,1))
        sponge(i,j,k,3) = sigmarho * (q(i,j,k,3) - qsp(i,j,k,3))
        sponge(i,j,k,4) = sigmarho * (q(i,j,k,4) - qsp(i,j,k,4))
        sponge(i,j,k,5) = sigmarho * (q(i,j,k,5) - qsp(i,j,k,5))

        ! The rho-u^2 node needs to use sigmau
        sponge(i,j,k,2) = sigmau * (q(i,j,k,2) - qsp(i,j,k,2))
      enddo
      enddo
    enddo
 
100 return
end subroutine Isponge



!===============================================================
! Apply sponge term at j-boundaries.  n2beg is the first point
! where the sponge is applied (i.e. sponge strength is zero
! at n2beg) and n2end is the point where the sponge is 
! strongest.
!===============================================================
!> @brief Sponge term near a j-boundary (Asp = 20, Nsp = 4 hard-wired).
!! @see bc_sponge
subroutine Jsponge(n1, n2, n3, n2beg, n2end, sponge, q, qsp, g_11, g_12, g_22, g_33, Jac)

    implicit none

    ! Input/Output variables
    integer :: n1, n2, n3, n2beg, n2end
    real, dimension(n1, n2, n3, 5) :: sponge
    real, dimension(n1, n2, n3, 5) :: q, qsp

    real, dimension(n1,n2,4)       :: g_11, g_12, g_22, Jac
    real                           :: g_33

    ! Collocated velocity and q^2
    real, allocatable              :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), uvwint(:,:,:,:)

    ! Sponge definition
    real    :: Asp, sigmav, sigmarho
    integer :: Nsp, n2sp

    ! Temporary variables
    integer :: i, j, k, nlow, nhigh, dirn

    ! Sponge parameters - Hard wired into code
    Nsp   = 4
    Asp   = 20.0d0

    if (mod(Nsp,2).ne.0) write(*,*) ' WARNING in Jsponge - Nsp has to be divisible by 2 !!'

    if (n2beg > n2end) then
      nlow  = n2end
      nhigh = n2beg
      dirn = -1
    else
      nlow  = n2beg
      nhigh = n2end
      dirn = 1
    endif
    n2sp  = nhigh - nlow 


    ! Initialize
    sponge = 0.0d0

    do j = nlow, nhigh
      if(dirn.eq.-1) then  ! First point in sponge is a rho-node
        sigmarho = Asp * (dble(n2beg-j)/dble(n2sp))**Nsp
        sigmav   = Asp * ((0.5d0+dble(n2beg-j))/dble(n2sp))**Nsp
      else                 ! First point in sponge is a v-node
        sigmav   = Asp * (dble(j-n2beg)/dble(n2sp))**Nsp
        sigmarho = Asp * ((0.5d0+dble(j-n2beg))/dble(n2sp))**Nsp
      endif

      do k = 1, n3
      do i = 1, n1
        sponge(i,j,k,1) = sigmarho * (q(i,j,k,1) - qsp(i,j,k,1))
        sponge(i,j,k,2) = sigmarho * (q(i,j,k,2) - qsp(i,j,k,2))
        sponge(i,j,k,4) = sigmarho * (q(i,j,k,4) - qsp(i,j,k,4))
        sponge(i,j,k,5) = sigmarho * (q(i,j,k,5) - qsp(i,j,k,5))

        ! The rho-v^2 node needs to use sigmav
        sponge(i,j,k,3) = sigmav * (q(i,j,k,3) - qsp(i,j,k,3))
      enddo
      enddo
    enddo
      
return
end subroutine Jsponge


