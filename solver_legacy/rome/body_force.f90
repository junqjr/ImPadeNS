!> @file body_force.f90
!! @brief Plasma-actuator type body force used to trip the boundary layers.
!! @see form_bodyforce

!> @brief Adds the tripping body force to the momentum equations.
!! @see form_bodyforce
subroutine body_force(ig,n1, n2, n3, q, qflux, g11, g22, g12, g33, g_11, g_22, g_12, g_33, &
                     xbdry, ybdry, zbdry, x, y, dydx)

  use mpicomms_mod
  use refsandpar_mod
  use constants_mod
  use models_mod
  use suctionBlowing_mod
  implicit none
  integer                     :: ig, n1, n2, n3
  real, dimension(n1,n2,n3,5) :: q, qflux
  real, dimension(n1,n2,4)    :: g11, g22, g12, g_11, g_22, g_12
  real                        :: g33, g_33
  real, dimension(n1)    :: xbdry
  real, dimension(n1)    :: ybdry
  real, dimension(n3)    :: zbdry
  real, dimension(n1,n2)    :: x,y
  real, dimension(n1,n2,4)    ::  dydx
  real, dimension(n3) :: theta_s ! Angle between the x-z electric field
  real :: Dc ! Scaling parameter of the electrical and inertial forces
  real :: theta ! Frequency of applied voltage
  real :: a, b ! Constants 
  real :: delta_t ! Discharge time
  real :: rho_c ! Charge density 
  real :: d ! Distance between plates
  real :: Eb ! Breakdown electric field strengh 
  real :: U0, E0, k1, k2, ec, Ua
  real :: E(n1,n2,n3) ! Magnitude of the electric field 
  real :: Ex(n1,n2,n3) ! x-component of the electric field
  real :: Ey(n1,n2,n3) ! y-component of the electric field
  real :: Ez(n1,n2,n3) ! z-component of the electric field   
  real :: f_body(n1,n2,n3,3)  ! Body force in each direction 
  real, allocatable           :: uvw(:,:,:,:)
  real, allocatable           :: p(:,:,:), T(:,:,:)
  real, allocatable           :: uvwint(:,:,:,:)
  integer :: i, j, k ! Counters
  real(kind=8), allocatable :: coord_z(:), sine(:), sine_norm(:), cosine(:), cosine_norm(:), sine_old(:), cosine_old(:)
  real(kind=8) :: rand ! Random number
  real(kind=8) :: amp1, amp2 ! Amplitudes
  real(kind=8) :: kk ! Wave number
  real(kind=8) :: span ! Spanwise size
  !real(kind=8), allocatable :: sine_piece(:), cosine_piece(:)
  integer(kind=4) :: freq_noise
  integer(kind=4) :: Kfirst, klast
  character(len=10) :: file_id, file_id1
  character(len=50) :: file_name

  allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), uvwint(n1,n2,n3,9))
  allocate(sine_norm(n3*pz), cosine_norm(n3*pz))

  Dc = 4800.0d0 ! JUNIOR - Replaced the old one 
  theta = 3000.0d0 
  Ua = 4.0d0 
  Eb = 30.0d0 
  delta_t = 67.0d-6 
  !a = 0.15d0
  !b = 0.30d0 
  a = 0.018d0
  b = 0.024d0
  d = 0.025d0
  !a = 0.018d0
  !d = 0.024d0
  rho_c = 1.0e-11 
  ec = 1601959.148059
  span = 0.12d0
  freq_noise = 200
  
  
  U0 = Ua*sqrt(2.0d0) ! Applied voltage 
  E0 = U0/d ! Maximum eletric field in the plasma region 
  k1 = (E0 - Eb)/b ! Constant
  k2 = (E0 - Eb)/a ! Constant
  !E0 = U0*d ! Maximum eletric field in the plasma region 
  !k1 = (1.0d0 - E0)/b
  !k2 = (1.0d0 - E0)/a

  ! Magnitude of the electric field !
  E = 0.0d0
  ! Suction side !
  do j = 1,150
    do i = 1, n1
      if(xbdry(i)>xstartsuct .and. xbdry(i)<xendsuct.and.ybdry(i).ge.0.0d0) then
        E(i,j,:) = E0 - k1*x(i,j) - k2*y(i,j) 
      end if

    end do
  end do

  ! Pressure side !
  do j = 1,160
    do i = 1, n1
      if(xbdry(i)>xstartblow .and. xbdry(i)<xendblow.and.ybdry(i).le.0.0d0) then
        E(i,j,:) = E0 - k1*x(i,j) - k2*y(i,j) 
      end if

    end do
  end do

  ! Compute the angle between Ex and Ez !
  if (mod(iteration,freq_noise) .eq. 0) then

    if (myrank == 0) then

      allocate(coord_z(n3*pz),sine(n3*pz), cosine(n3*pz), sine_old(n3*pz), cosine_old(n3*pz))

      call linspace(0.0d0,span,n3*pz,coord_z) ! z-coordinate

      sine = 0.0d0
      cosine = 0.0d0 
      sine_old = 0.0d0
      cosine_old = 0.0d0
      
      do i = 1, int((n3*pz)/16)

        kk = 2.0d0*dble(i)*pi ! Wave number

        ! Compute amplitudes !
        call random(rand)
        amp1 = 2.0d0*rand - 1.0d0
        call random(rand)
        amp2 = 2.0d0*rand - 1.0d0

        ! Compute sin and cosine !
        sine = sine_old + amp2*sin((kk*coord_z)/span + amp1*2.0d0*pi)
        cosine = cosine_old + amp2*cos((kk*coord_z)/span + amp1*2.0d0*pi)

        ! Update old values ! 
        sine_old = sine
        cosine_old = cosine

      end do

      ! Normalize values !
      sine_norm = sine/(maxval(dsqrt(sine**2)))
      cosine_norm = cosine/(maxval(dsqrt(cosine**2)))

      !sine_norm = abs(sine_norm)

      !open(unit = 10,file = './angles_full.dat')
      !do i = 1, n3*pz
      !  write(10,*) sine_norm(i), cosine_norm(i)
      !end do
      !close(10)

    end if

    ! Broadcast the angles to all processors 
    call MPI_BCAST(sine_norm, n3*pz, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)
    call MPI_BCAST(cosine_norm, n3*pz, MPI_REAL8, 0, MPI_COMM_WORLD, ierr)

    Kfirst = my_row*n3 + 1
    Klast  = Kfirst + n3 - 1

    sine_piece = sine_norm(Kfirst:Klast)
    cosine_piece = cosine_norm(Kfirst:Klast)


  end if 

  ! ! Write the integer into a string:
  ! write(file_id, '(i0)') my_row

  ! ! Construct the filename:
  ! file_name = './angles_' // trim(file_id) // '.dat'

  ! open(unit = 10,file = file_name)
  ! do i = 1, n3
  !   write(10,*) sine_piece(i), cosine_piece(i) 
  ! end do
  ! close(10)

  ! allocate(coord_z(n3),sine(n3), sine_norm(n3), cosine(n3), cosine_norm(n3), sine_old(n3), cosine_old(n3))

  ! sine = 0.0d0
  ! cosine = 0.0d0 
  ! sine_old = 0.0d0
  ! cosine_old = 0.0d0
  
  ! do i = 1, int(n3/8)

  !   kk = 2.0d0*dble(i)*pi ! Wave number

  !   ! Compute amplitudes !
  !   call random(rand)
  !   amp1 = 2.0d0*rand - 1.0d0
  !   call random(rand)
  !   amp2 = 2.0d0*rand - 1.0d0

  !   ! Compute sin and cosine !
  !   sine = sine_old + amp2*sin((kk*zbdry)/span + amp1*2.0d0*pi)
  !   cosine = cosine_old + amp2*cos((kk*zbdry)/span + amp1*2.0d0*pi)

  !   ! Update old values ! 
  !   sine_old = sine
  !   cosine_old = cosine

  ! end do

  ! ! Normalize values !
  ! sine_norm = sine/(maxval(dsqrt(sine**2)))
  ! cosine_norm = cosine/(maxval(dsqrt(cosine**2)))


!  ! Components of the electric field !
!   do k = 1,n3 
!     Ex(:,:,k) = ((E(:,:,k)*k2)/sqrt(k1**2 + k2**2))*sine_norm(k) ! x-component of the electic field\
!     Ey(:,:,k) = (E(:,:,k)*k1)/sqrt(k1**2 + k2**2) ! y-component of the electic field
!     Ez(:,:,k) = ((E(:,:,k)*k2)/sqrt(k1**2 + k2**2))*cosine_norm(k) ! z-component of the electic field
!   end do   

! Components of the electric field !
  do k = 1,n3 
    Ex(:,:,k) = ((E(:,:,k)*k2)/sqrt(k1**2 + k2**2))*sine_piece(k) ! x-component of the electic field
    Ey(:,:,k) = (E(:,:,k)*k1)/sqrt(k1**2 + k2**2) ! y-component of the electic field
    Ez(:,:,k) = ((E(:,:,k)*k2)/sqrt(k1**2 + k2**2))*cosine_piece(k) ! z-component of the electic field
  end do   
  
  ! Body force components (Cartesian) !
  f_body(:,:,:,1) = Dc*theta*delta_t*rho_c*Ex
  f_body(:,:,:,2) = Dc*theta*delta_t*rho_c*Ey
  f_body(:,:,:,3) = Dc*theta*delta_t*rho_c*Ez

  if (n3 == 1) f_body(:,:,:,3) = 0.0d0

  ! Convert to contravariant components and then to the physical components
  call vec_cart_to_cont(n1, n2, n3, f_body, g11(:,:,1), g12(:,:,1), g22(:,:,1), g33, dydx, g_33)

  ! Compute primitive variables !
  call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)

  ! Interoplate velocity field in the three directions
  call velint(n1, n2, n3, uvw, uvwint, ig)

  ! Add source terms to RHS
  qflux(:,:,:,2) = qflux(:,:,:,2) + f_body(:,:,:,1)
  qflux(:,:,:,3) = qflux(:,:,:,3) + f_body(:,:,:,2)
  qflux(:,:,:,4) = qflux(:,:,:,4) + f_body(:,:,:,3)

  do k=1,n3
    qflux(:,:,k,5) = qflux(:,:,k,5) + g_11(:,:,1)*f_body(:,:,k,1)*uvwint(:,:,k,1) + &
                    g_12(:,:,1)*f_body(:,:,k,1)*uvwint(:,:,k,4) + &
                    g_12(:,:,1)*f_body(:,:,k,2)*uvwint(:,:,k,2) + &
                    g_22(:,:,1)*f_body(:,:,k,2)*uvwint(:,:,k,5) + &
                    g_33*f_body(:,:,k,3)*uvwint(:,:,k,9) 
  end do

end subroutine body_force

!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
subroutine random(r)

  ! This subroutine generates a random number

  implicit none
  real(kind=8), intent(out) :: r
  integer(kind=4) :: iaux, pid, myrank
  real(kind=8) :: aux, rand
  real(kind=8) :: pi
  pi = dacos(-1.0d0)

  call init_random_seed()
  call random_number(rand)

  myrank = 0
  pid = 1 + myrank
  aux = (pi + rand)**pid
  aux = mod(aux,1.0d0) !parte decimal de um numero
  iaux = int(aux)
  call random_seed(iaux)
  call random_number(rand)
  
  r = rand
  
end subroutine random
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
subroutine init_random_seed()

  use iso_fortran_env, only: int64
  implicit none
  integer, allocatable :: seed(:)
  integer :: i, n, dt(8)
  integer(int64) :: t

  call random_seed(size = n)
  allocate(seed(n))

  !Fallback to XOR:ing the current time and pid. The PID is
  !useful in case one launches multiple instances of the same
  !program in parallel.
  call system_clock(t)
  if (t == 0) then
    call date_and_time(values=dt)
    t = (dt(1) - 1970) * 365_int64 * 24 * 60 * 60 * 1000 &
       + dt(2) * 31_int64 * 24 * 60 * 60 * 1000 &
       + dt(3) * 24_int64 * 60 * 60 * 1000 &
       + dt(5) * 60 * 60 * 1000 &
       + dt(6) * 60 * 1000 + dt(7) * 1000 &
       + dt(8)
  end if

  t = ieor(t, int(kind(t), int64))
  do i = 1, n
    seed(i) = lcg(t)
  end do

  call random_seed(put=seed)
  
  contains
  ! This simple PRNG might not be good enough for real work, but is
  ! sufficient for seeding a better PRNG.
  function lcg(s)
    integer :: lcg
    integer(int64) :: s
    if (s == 0) then
       s = 104729
    else
       s = mod(s,4294967296_int64)
    end if
    s = mod(s*279470273_int64, 4294967291_int64)
    lcg = int(mod(s, int(huge(0), int64)), kind(0))
  end function lcg
  
end subroutine init_random_seed
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

!###############################################################################!
Subroutine linspace(start,end,n_points,x)

  ! This subroutine creates a equally spaced array in the closed interval [start, end] 

  implicit none
  real(kind=8), intent(in) :: start ! The starting value of the sequence.
  real(kind=8), intent(in) :: end ! The end value of the sequence
  integer(kind=4), intent(in) :: n_points ! Number of samples to generate
  real(kind=8), intent(out) :: x(n_points) ! Equally spaced samples in the closed interval [start, end] 
  real(kind=8) :: dx ! Size of spacing between samples
  integer(kind=4) :: i ! Counter

  dx = (end - start)/(n_points - 1) ! Size of spacing between samples

  do i = 1, n_points
    x(i) = start + (dble(i)-1.0d0)*dx
  end do

  return 

End subroutine linspace
!################################################################################!
