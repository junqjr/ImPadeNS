!> @file wallBC.f90
!! @brief Explicit wall condition helper (not used in the current time loop).
!! @see bc_wall


!===================================================================
subroutine wallBCy(ig, n1, n2, n3, q, bc, g_11, g_22, g_12, g_33, xbdry, zbdry)
! ------------------------------------------------------------------
! Wall boundary conditions for the explicit method. 
! Impose no-slip and isothermal/adiabatic wall conditions. 
!
! R. Bhaskaran
! May 13th, 2009
! Updated : June 8th, 2009
! ------------------------------------------------------------------

      use mpicomms_mod
      use refsandpar_mod
      use intcoeffs_mod
      use dercoeffs_mod
      use runmode_mod

      implicit none

      ! Procedure variables
      integer                     :: ig, n1, n2, n3
      integer, dimension(2)       :: bc
      
      real                        :: g_33
      real, dimension(n1,n2,n3,5) :: q, qdebug
      real, dimension(n1,n2,4)    :: g_11, g_22, g_12
      real, dimension(n1)         :: xbdry
      real, dimension(n3)         :: zbdry

      ! Local variables
      integer                     :: i, j, k, l
      real                        :: aL, bL, cL, dL, eL
      real, allocatable           :: p(:,:,:), T(:,:,:), uvw(:,:,:,:), tmp(:,:,:)
      real, allocatable           :: vsuctionblowing(:,:)


      if(bc(2)==0) then
         stop 'Error: Wall BC at yN boundary not supported!'
      endif

      if(bc(1)==0) then

         qdebug = q
         allocate(p(n1,n2,n3), T(n1,n2,n3), uvw(n1,n2,n3,3), tmp(n1,n2,n3))
         allocate(vSuctionBlowing(n1,n3))

         ! Calculate primary variables
         call eval_primvars(n1, n2, n3, q, p, T, uvw, gamma, &
                            g_11(:,:,1), g_22(:,:,1), g_12(:,:,1), g_33, ig)


         ! Set the no-slip condition
         !! Fifth order-scheme
         !aL = 2.4609375
         !bL = -3.28125
         !cL = 2.953125
         !dL = -1.40625
         !eL = 0.2734375
         aL = azeroL
         bL = bzeroL
         cL = czeroL
         dL = dzeroL
         eL = ezeroL

         uvw(:,1,:,1) = (- bL*uvw(:,2,:,1) - cL*uvw(:,3,:,1) - &
                           dL*uvw(:,4,:,1) - eL*uvw(:,5,:,1)) / aL

         ! Apply wall suction/blowing
         !call suctionBlowing(n1, n3, xbdry, zbdry, vSuctionBlowing, g_22(:,1,3))
         vSuctionBlowing = 0.d0

         uvw(:,1,:,2) = vSuctionBlowing

         uvw(:,1,:,3) = (- bL*uvw(:,2,:,3) - cL*uvw(:,3,:,3) - &
                           dL*uvw(:,4,:,3) - eL*uvw(:,5,:,3)) / aL

         if(wallBC=='isothermal') then
           T(:,1,:) = (Twall - bL*T(:,2,:) - cL*T(:,3,:) - &
                               dL*T(:,4,:) - eL*T(:,5,:)) / aL
         elseif(wallBC=='adiabatic') then
            T(:,1,:) = (- bzeroLd*T(:,2,:) - czeroLd*T(:,3,:) - &
                          dzeroLd*T(:,4,:) - ezeroLd*T(:,5,:)) / azeroLd
         endif

         ! Reconstruct conserved variables
         call xint(n1, n2, n3, q(:,:,:,1), tmp, 'L', 'F', ig, MPI_X_COMM)
         q(:,1,:,2) = tmp(:,1,:)*uvw(:,1,:,1)

         call yint(n1, n2, n3, q(:,:,:,1), tmp, 'L', 'F', ig)
         q(:,1,:,3) = tmp(:,1,:)*uvw(:,1,:,2)

         if(n3 > 1) then
            call zint(n1, n2, n3, q(:,:,:,1), tmp, 'L', ig, MPI_Z_COMM)
            q(:,1,:,4) = tmp(:,1,:)*uvw(:,1,:,3)
         endif
         
         ! Construct rhoE
         call xint(n1, n2, n3, uvw(:,:,:,1), tmp, 'R', 'F', ig, MPI_X_COMM)
         do k = 1, n3
            q(:,1,k,5) = g_11(:,1,1)*tmp(:,1,k)**2
         enddo

         call yint(n1, n2, n3, uvw(:,:,:,2), tmp, 'R', 'F', ig)
         do k = 1, n3
            q(:,1,k,5) = q(:,1,k,5) + g_22(:,1,1)*tmp(:,1,k)**2
         enddo

         if(n3>1) then
            call zint(n1, n2, n3, uvw(:,:,:,3), tmp, 'R', ig, MPI_Z_COMM)
            do k = 1, n3
               q(:,1,k,5) = q(:,1,k,5) + g_33*tmp(:,1,k)**2
            enddo
         endif

         tmp = q(:,:,:,1)*T/gamma + 0.5d0*q(:,:,:,1)*q(:,:,:,5)
         q(:,1,:,5) = tmp(:,1,:)

   
         deallocate(vSuctionBlowing)
         deallocate(p, T, uvw, tmp)

      endif


return
end subroutine wallBCy



