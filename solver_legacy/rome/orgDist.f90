!> @file orgDist.f90
!! @brief Organised inflow disturbances (optional).


!====================================================================
subroutine orgDist(ny, nz, x, y, z, umean, vmean, time, dq)
! -------------------------------------------------------------------
! This subroutine is used to specify organized disturbances at the
! i-inflow plane.
!
! R. Bhaskaran
! -------------------------------------------------------------------


      use mpidefs_mod
      use constants_mod
      implicit none

      ! Procedure variables
      integer                    :: ny, nz
      real                       :: umean, vmean, time
      real, dimension(ny)        :: x, y
      real, dimension(nz)        :: z
      real, dimension(ny, nz, 5) :: dq

      ! Local variables
      integer :: i, j, k, l

      ! Vortex variables
      real :: xc, yc, zc, xx, yy, zz, rr, t0, rc, tt
      real :: Re_vortex, M, upeak, nu

      ! Spanwise disturbance variables
      integer :: modes
      real :: tramp, Amp


      dq = 0.d0


      ! -----------------------------------------------------------------------------------------!
      ! The following lines are for specifying a Taylor vortex in the xy plane
      ! -----------------------------------------------------------------------------------------!


!      xc = minval(x) - 3.0 + umean*time
!      yc = 10.d0
!      rc = pi/4.d0
!      Re_vortex = 35
!      upeak = 0.0175
!
!      M = sqrt(2.d0)*pi*exp(-.5d0)*upeak*rc**3
!      nu = upeak*rc/Re_vortex
!      t0 = rc**2/4/nu
!
!      do j = 1, ny
!         xx = x(j) - xc
!         yy = y(j) - yc
!         rr = sqrt(xx**2+yy**2)
!         tt = t0 + time*umean
!
!         if(rr.le.1E-8) then
!            dq(j,:,2) = 0.
!            dq(j,:,3) = 0.
!         else
!            dq(j,:,2) = M*rr/16/pi/(nu*tt)**2 * exp(-rr**2/(4*nu*tt)) * (-yy/rr)
!            dq(j,:,3) = M*rr/16/pi/(nu*tt)**2 * exp(-rr**2/(4*nu*tt)) * (xx/rr)
!         endif
!      enddo
!
!      if (myrank==0) then
!         write(*,*),  ' **********************************************************'
!         write(*,100), time, xc, yc
!         write(*,*),  ' **********************************************************'
!      endif
!
!100   format(' Time and center: ', 3d18.10)




      ! -----------------------------------------------------------------------------------------!
      ! The following lines are for specifying a Taylor vortex in the xz plane
      ! -----------------------------------------------------------------------------------------!
      
!      xc = minval(x) - 3.0 + umean*time
!      zc = z(nz/2+1)
!      rc = pi/4.d0
!      Re_vortex = 35
!      upeak = 0.0175
!
!      M = sqrt(2.d0)*pi*exp(-.5d0)*upeak*rc**3
!      nu = upeak*rc/Re_vortex
!      t0 = rc**2/4/nu
!
!      do k = 1, nz
!         xx = x(1) - xc
!         zz = z(k) - zc
!         rr = sqrt(xx**2+zz**2)
!         tt = t0 + time*umean
!
!         if(rr.le.1E-8) then
!            dq(:,k,2) = 0.
!            dq(:,k,3) = 0.
!         else
!            dq(:,k,2) = M*rr/16/pi/(nu*tt)**2 * exp(-rr**2/(4*nu*tt)) * (-zz/rr)
!            dq(:,k,3) = M*rr/16/pi/(nu*tt)**2 * exp(-rr**2/(4*nu*tt)) * (xx/rr)
!         endif
!      enddo
!
!      if (myrank==0) then
!         write(*,*),  ' **********************************************************'
!         write(*,100), time, xc, zc
!         write(*,*),  ' **********************************************************'
!      endif
!
!100   format(' Time and center: ', 3d18.10)



      ! -----------------------------------------------------------------------------------------!
      ! The following lines specify spanwise varying sinusoidal disturbance at the inflow plane.
      ! The amplitude of the disturbance is slowly ramped up with time.
      ! -----------------------------------------------------------------------------------------!
      
      ! Number of spanwise modes
      modes = 1

      ! Time ramp
      tramp = 0.5d0

      ! Amplitude of disturbance
      Amp = 0.1d0*umean*min(time/tramp,1.0)

      do k = 1, nz
         zz = modes*2.d0*pi*real(my_row*nz+k-1)/real(pz*nz)
         dq(:,k,2) = Amp*sin(zz)
      enddo

return
end subroutine orgDist
