!> @file suctionBlowing.f90
!! @brief Wall suction / blowing disturbance (optional).

!==============================================================
subroutine suctionBlowing(n1, n3, xbdry, ybdry, zbdry, vwall, g_22)
! ------------------------------------------------------------
! Provides wall suction and blowing velocity. it's a Gaussian
! function with prescribed variance and center.
!
! R. Bhaskaran
! May 22nd, 2009
! ------------------------------------------------------------

      use mpidefs_mod
      use refsandpar_mod
      use suctionBlowing_mod
      use control_mod
      use constants_mod
      implicit none

      ! Procedure variables
      integer                :: n1, n3
      real, dimension(n1)    :: xbdry
      real, dimension(n1)    :: ybdry
      real, dimension(n3)    :: zbdry
      real, dimension(n1,n3) :: vwall
      real, dimension(n1)    :: g_22

      ! Local variables
      integer                :: i, j, k, l
      real                   :: xfact, zfact, amp, span, uJetMax, freq(n3/2), amp1, amp2, g(n3)

      ! vwall = 0.d0

      ! amp = amplitude*Ma
        
      !   if (myrank == 0) then
      !     print*, 'Suction & blowing in the suction side!'
      !  endif
      !   do k = 1, n3

      !    zfact = 1.0d0

      !     do i = 1, n1

      !       if(xbdry(i)>xstartsuct .and. xbdry(i)<xendsuct.and.ybdry(i).ge.0.0d0) then
      !           xfact = 1.d0                
      !           vwall(i,k) = xfact*zfact*amp
      !           vwall(i,k) = -vwall(i,k)/sqrt(g_22(i))
      !       endif
             
      !       if(xbdry(i)>xstartblow .and. xbdry(i)<xendblow.and.ybdry(i).ge.0.0d0) then
      !           xfact = 1.d0
      !           vwall(i,k) = xfact*zfact*amp
      !           vwall(i,k) = vwall(i,k)/sqrt(g_22(i))
      !       endif
      !     enddo

      !   enddo
        

            
      span = 0.10d0
      uJetMax = 0.03d0*Ma
      if ( mod (iteration,fresult/2) == 0 ) then       !The random tripping will change each fresult/2.

        do i = 1,n3/2
          freq(i) = 2*pi + 2*(i-1)*pi ;                !Sum of a range of frequencies
          call RANDOM_NUMBER(amp1)
          amp1=2*amp1-1;                             !Random amplitude
          call RANDOM_NUMBER(amp2)
          amp2=2*amp2-1;          
          g = amp1*sin(freq(i)/span * zbdry) + amp2* cos(freq(i)/span * zbdry);
          sbDistFuncLocalSpan = sbDistFuncLocalSpan + g;
        enddo
      
        sbDistFuncLocalSpan = sbDistFuncLocalSpan/maxval(dsqrt(sbDistFuncLocalSpan**2))
      endif


      if (iteration<100) amp = 0d0 ! Prevent code from exploding in the first iterations
        do k = 1, n3       
          do i = 1, n1 
            vwall(i,k) = sbDistFuncLocalStream(i)*uJetMax /  dsqrt(g_22(i))
          enddo
          vwall(:,k) = vwall(:,k) * sbDistFuncLocalSpan(k) ! Equivalent to multiplying by rho_reference = 1
      enddo

      return


end subroutine suctionBlowing


subroutine calculateSbDistFunc(streamDist, spanDist, nx,nz, bIsUsingExtFunction)

  implicit none 
  integer, intent(in) :: nx, nz
  real, intent(out)    :: streamDist(nx), spanDist(nz)
  logical, intent(out) :: bIsUsingExtFunction

  integer :: SBUnit, iStart, iFinish, i, index, ns, filenz
  real :: iStartReal, iFinishReal


  streamDist = 0d0 
  bIsUsingExtFunction = .FALSE.

  ! Check if file exists  
  inquire(file="sbDistribution.dat", EXIST = bIsUsingExtFunction)
  if (bIsUsingExtFunction) then 
    SBUnit = 456
    open(unit=sbUnit,file="sbDistribution.dat",form="formatted")
    read(SBUnit,*) iStart, iFinish

    ! Prevent inputing a invalid file
    if ((iStart>nx) .OR. (iFinish>nx)) stop " INVALID iStart/iFinish IN sbDistribution.dat "

    ! Be careful when iFinish is after LE (suposing index 1 is at LE) 
    if (iFinish >= iStart) then 
      ns = iFinish - iStart + 1 
    else 
      ns = nx - iStart + 1 + iFinish 
    endif
    index = iStart - 1

    
    do i = 1, ns 
      index = index + 1 
      if (index == nx+1) index = 1
      read(SBUnit,*) streamDist(index)
    enddo

    ! Now load span wise part of distribution function (only if nz > 1 )

    if (nz > 1) then 
      read(SBUnit,*) ! Comment line
      read(SBUnit,*) fileNZ
      if (fileNZ /= nz ) stop " INVALID NZ ON FILE"

      do i = 1, nz 
        read(SBUnit,*) spanDist(i)
      enddo

    else
      streamDist = 0d0
      spanDist = 0d0

    endif


  endif
end subroutine calculateSbDistFunc