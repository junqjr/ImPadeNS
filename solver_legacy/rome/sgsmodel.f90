!> @file sgsmodel.f90
!! @brief Dynamic sub-grid scale model coefficients.
!! @see form_sgs


!=======================================================================
module sgs_mod
   use filemanager_mod
end module sgs_mod

!=======================================================================
! Subroutine that evaluates the SGS model coefficients for compressible
! Large Eddy Simulation - For notation, see the paper by Spyropoulos 
! and Blaisdell (AIAA J. v34 #5, 1996, pp.990-998)
!
! Written by Santhanam Nagarajan
!
! Created on 15th February 2002 from pre-existing routines (modified)
!
! Last round of modifications on 6th September 2002 to fix curvilinear
! case
!
! Some comments :
!
!   1) This routine assumes averaging along the z-co-ordinate direction
!      i.e. the third subscript in u(i,j,k).  The size of the data
!      is seen as (nx*ny,nz) {(nx_local*ny,nz_local) on each processor}
!   2) The variables passed on to this routine have to be co-located
!      and NOT staggered.  The variables needed are the velocities and
!      their gradients, density, temperature and the temperature gradient.
!   3) The gradient of the filtered temperature is also needed - right
!      now this is an input variable to the routine but I do not like
!      this because this means that the filtering routine needs to be
!      invoked from elsewhere (other than the sgs_coeffs subroutine).
!
!
! Definition of variables for sgs_coeffs
!
!   1) n1,n2 (I)    = n1 and n2 are number of (density) 
!                     grid points in x and y directions
!   2) n3 (I)       = Number of grid points in z-direction
!   3) vel (I)      = x,y,z Velocity fields of size n1,n2,n3,3
!   4) Sij (I)      = Strain rate tensor field of size n1,n2,n3,6.  
!   5) rho (I)      = Density field of size n1,n2,n3
!   6) T (In)       = Temperature field of size n1,n2,n3
!   7) GradT (I/O)   = Temperature gradient field of size n1,n2,n3,3
!   8) sgm (I)      = Contains filtered temperature gradient field - n1,n2,n3,3
!                     On exit the T gradient is replaced by three
!                     variables for the SGS terms
!                          a) mu_t      = 2 C rho Delta^2 |S|
!                          b) tau_kk    = 2 CI rho Delta^2 |S|^2
!                          c) mu/Pr_t   = rho C Delta^2 |S|/Pr
!   9) delta_phys (I) = Grid size = (dx*dy*dz)^1/3
!   10)xcomm (I)    = X-communicator handle
!   11)zcomm (I)    = Z-communicator handle
!
!=======================================================================



!=======================================================================
subroutine sgs_init()
    use sgs_mod
    use mpidefs_mod

    character*(18) :: fname
    integer        :: flen

    fname="sgstrace/cprmax.xx"
    flen=len(trim(adjustl(fname)))
    write(fname(flen-1:flen),"(i2.2)") myrank
    open(unit=iusgs,file=fname,form="formatted")

return
end subroutine sgs_init


!=======================================================================
!> @brief Dynamic SGS eddy viscosity and diffusivity.
!! @see form_sgs
subroutine sgs_coeffs(ig, n1, n2, n3, rho, vel, Sij, T, GradT, sgm, ccipr, &
                      xcomm, zcomm, myrank, delta_phys)
     use sgs_mod
     implicit none
     include 'mpif.h'
 
     integer                     :: ig, n1, n2, n3, xcomm, zcomm, myrank
     real, dimension(n1,n2,n3,3) :: vel, GradT
     real, dimension(n1,n2,n3,3) :: sgm, ccipr
     real, dimension(n1,n2,n3,6) :: Sij
     real, dimension(n1,n2,n3)   :: rho, T
     real, dimension(n1,n2)      :: delta_phys
 
     real, allocatable           :: C(:,:), CI(:,:), Pr(:,:)
     real, allocatable           :: SijHat(:,:,:,:)
     real, allocatable           :: S_abs(:,:,:), Shat_abs(:,:,:)
     real, allocatable           :: tmp1(:,:,:), tmp2(:,:,:), tmp3(:,:,:)
     real, allocatable           :: tmpnum(:,:), tmpden(:,:)
     real, allocatable           :: rhobarhat(:,:,:)
     real, allocatable           :: trace1(:,:,:), trace2(:,:,:)
 
    integer                     :: irank, nproc, ierr, ileftproc, irightproc
    integer                     :: i, j, k

    real                        :: cmean, cimean, prmean, crms, cirms, prrms

    ! Get communicator info
    call MPI_comm_size (zcomm, nproc, ierr)
    call MPI_comm_rank (zcomm, irank, ierr)
    ileftproc = irank - 1
    if (irank == 0) ileftproc = nproc-1
    irightproc = irank + 1
    if (irank == nproc-1) irightproc = 0

    allocate(SijHat(n1,n2,n3,6), S_abs(n1,n2,n3), Shat_abs(n1,n2,n3))
    allocate(C(n1,n2), CI(n1,n2), Pr(n1,n2))

    ! Calculate S_ij^Hat
    do i=1,6
        call test_filter(n1, n2, n3, Sij(1,1,1,i), SijHat(1,1,1,i), xcomm, zcomm, 1)
    enddo


    ! Find |S| and |\hat{S}|
    S_abs    = 0.0d0
    Shat_abs = 0.0d0
    do i=1,3
        S_abs = S_abs + 2.*Sij(:,:,:,i)**2
        Shat_abs = Shat_abs + 2.*SijHat(:,:,:,i)**2
    do j=i+1,3
        S_abs = S_abs + 4.*Sij(:,:,:,i+j+1)**2
        Shat_abs = Shat_abs + 4.*SijHat(:,:,:,i+j+1)**2
    enddo
    enddo

    S_abs=sqrt(S_abs)
    Shat_abs=sqrt(Shat_abs)

    ccipr(:,:,:,:) = Sij(:,:,:,1:3)

    ! Now evaluate the coefficients
    allocate(rhobarhat(n1,n2,n3))
    allocate(tmp1(n1,n2,n3), tmp2(n1,n2,n3), tmp3(n1,n2,n3))
    allocate(trace1(n1,n2,n3), trace2(n1,n2,n3))
    allocate(tmpnum(n1,n2))
    allocate(tmpden(n1,n2))

    call test_filter(n1, n2, n3, rho, rhobarhat, xcomm, zcomm, 1)

    ! Evaluate C

    ! Evaluate and store M_ij (See Spyropoulos and Blaisdell)
    ! NOTE - Sij contains S^ij - However this is not going to be
    ! needed anymore - I'll store M_ij in Sij

    trace1 = Sij(:,:,:,1) + Sij(:,:,:,2) + Sij(:,:,:,3)
    trace2 = SijHat(:,:,:,1) + SijHat(:,:,:,2) + SijHat(:,:,:,3)

    do i=1,3
        tmp1 = rho*S_abs*(Sij(:,:,:,i) - (1.d0/3.d0)*trace1)
        call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)

        Sij(:,:,:,i) = -8.d0*rhobarhat*Shat_abs*(SijHat(:,:,:,i) &
                       - (1.d0/3.d0)*trace2) + 2.0d0*tmp2
    do j=i+1,3
        tmp1 = rho*S_abs*Sij(:,:,:,i+j+1)
        call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)
        Sij(:,:,:,i+j+1) = -8.0d0*rhobarhat*Shat_abs*SijHat(:,:,:,i+j+1)
        Sij(:,:,:,i+j+1) = Sij(:,:,:,i+j+1) + 2.d0*tmp2
    enddo
    enddo

    ! Evaluate and store L_ij (See Spyropoulos and Blaisdell)
    ! NOTE - SijHat contains \Hat{S}_ij - However this is not going to be
    ! needed anymore - I'll store L_ij in SijHat
    do i=1,3
        tmp3 = rho*vel(:,:,:,i)
        call test_filter(n1, n2, n3, tmp3, tmp1, xcomm, zcomm, 1)
        SijHat(:,:,:,i) = -(tmp1*tmp1)/rhobarhat

        tmp1 = rho*vel(:,:,:,i)*vel(:,:,:,i)
        call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)
        SijHat(:,:,:,i) = SijHat(:,:,:,i)+tmp2
    do j=i+1,3
        tmp3 = rho*vel(:,:,:,i)
        call test_filter(n1, n2, n3, tmp3, tmp1, xcomm, zcomm, 1)
        tmp3 = rho*vel(:,:,:,j)
        call test_filter(n1, n2, n3, tmp3, tmp2, xcomm, zcomm, 1)
        SijHat(:,:,:,i+j+1) = -(tmp1*tmp2)/rhobarhat

        tmp1 = rho*vel(:,:,:,i)*vel(:,:,:,j)
        call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)
        SijHat(:,:,:,i+j+1) = SijHat(:,:,:,i+j+1)+tmp2
    enddo
    enddo


    ! Make L^ij trace free
    trace1 = SijHat(:,:,:,1) + SijHat(:,:,:,2) + SijHat(:,:,:,3)
    do i=1,3
        SijHat(:,:,:,i) = SijHat(:,:,:,i) - (1./3.)*trace1
    enddo


    ! Evaluate the numerator in the expression for C
    tmp1 = 0.d0
    do i=1,3
        tmp1 = tmp1 + SijHat(:,:,:,i)*Sij(:,:,:,i)
    enddo
    tmp1 = tmp1 + 2.d0*SijHat(:,:,:,4)*Sij(:,:,:,4)
    tmp1 = tmp1 + 2.d0*SijHat(:,:,:,5)*Sij(:,:,:,5)
    tmp1 = tmp1 + 2.d0*SijHat(:,:,:,6)*Sij(:,:,:,6)

    call find_mean(n1, n2, n3, tmp1, tmpnum, zcomm)


    ! Evaluate the denominator in the expression for C
    tmp1=0.0d0
    do i=1,3
        tmp1 = tmp1 + Sij(:,:,:,i)*Sij(:,:,:,i)
    enddo
    tmp1 = tmp1 + 2.d0*Sij(:,:,:,4)*Sij(:,:,:,4)
    tmp1 = tmp1 + 2.d0*Sij(:,:,:,5)*Sij(:,:,:,5)
    tmp1 = tmp1 + 2.d0*Sij(:,:,:,6)*Sij(:,:,:,6)
    call find_mean(n1, n2, n3, tmp1, tmpden, zcomm)

    do j=1,n2
    do i=1,n1
        if (tmpden(i,j) < 1.d-6) tmpden(i,j) = 1.d-6
    enddo
    enddo

    ! Evaluate C which is actually C.Delta^2
    C = tmpnum/tmpden


!    ! Evaluate CI
!    call find_mean(n1, n2, n3, trace1, tmpnum, zcomm)
!
!    ! Evaluate the denominator for CI
!    tmp3 = 8.d0*rhobarhat*Shat_abs*Shat_abs
!    tmp1 = rho*S_abs*S_abs
!    call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)
!    tmp3 = tmp3 - 2.d0*tmp2
!    call find_mean(n1, n2, n3, tmp3, tmpden, zcomm)
!
!    do j=1,n2
!    do i=1,n1
!        if (tmpden(i,j) < 1.d-6) tmpden(i,j) = 1.d-6
!    enddo
!    enddo
!
!
!    ! Evaluate CI which is actually CI.Delta^2 
!    CI = tmpnum/tmpden

    ! Evaluate Pr

    ! Evaluate and store B_i (See Spyropoulos and Blaisdell)
    ! Store in the first three positions of S_ij 
    do i=1,3
        Sij(:,:,:,i) = 4.0*rhobarhat*Shat_abs*sgm(:,:,:,i)
        tmp1=rho*S_abs*GradT(:,:,:,i)
        call test_filter(n1, n2, n3, tmp1, tmp2, xcomm, zcomm, 1)
        Sij(:,:,:,i) = Sij(:,:,:,i) - tmp2
    enddo


    ! Evaluate and store K_i (See Spyropoulos and Blaisdell)
    ! Store in the first three positions of SHat_ij 
    do i=1,3
        tmp3 = rho*vel(:,:,:,i)
        call test_filter(n1, n2, n3, tmp3, tmp1, xcomm, zcomm, 1)
        tmp3 = rho*T
        call test_filter(n1, n2, n3, tmp3, tmp2, xcomm, zcomm, 1)
        SijHat(:,:,:,i) = -tmp1*tmp2/rhobarhat
        tmp3 = rho*vel(:,:,:,i)*T
        call test_filter(n1, n2, n3, tmp3, tmp1, xcomm, zcomm, 1)
        SijHat(:,:,:,i) = SijHat(:, :,:,i) + tmp1
    enddo


   ! Now evaluate the numerator and denominator for Pr
    tmp1 = 0.d0
    do i=1,3
       tmp1 = tmp1 + Sij(:,:,:,i)*SijHat(:,:,:,i)
    enddo

    call find_mean(n1, n2, n3, tmp1, tmpnum, zcomm)

    tmp1=0.0d0
    do i=1,3
        tmp1 = tmp1 + Sij(:,:,:,i)*Sij(:,:,:,i)
    enddo
    call find_mean(n1, n2, n3, tmp1, tmpden, zcomm)

    do j=1,n2
    do i=1,n1
        if (tmpden(i,j) < 1.d-6) tmpden(i,j) = 1.d-6
    enddo
    enddo

    ! Evaluate Pr which is actuall C.Delta^2/Pr
    Pr = -tmpnum/tmpden
    ccipr(:,:,1,3) = C/Pr

    ! nu_t   = 2 C rho Delta^2 |S|
    ! tau_ij = nu_t (S_ij - 1/3 S_kk delta_ij) - 1/3 tau_kk delta_ij
    ! tau_kk = 2 C_I rho Delta^2 |S|^2
    ! q_k    = -rho C Delta^2 |S|/Pr 


    do k=1,n3
      sgm(:,:,k,1) = C*rho(:,:,k)*S_abs(:,:,k)
      !sgm(:,:,k,1) = 2.0*C*rho(:,:,k)*S_abs(:,:,k)
      !sgm(:,:,k,2) = 2.d0*CI*rho(:,:,k)*(S_abs(:,:,k)**2)
      sgm(:,:,k,3) = Pr*rho(:,:,k)*S_abs(:,:,k)
    enddo

    sgm(:,:,:,2) = 0.0d0

    sgm = (sgm + abs(sgm))/2.d0

    call xfilt_everywhere(n1, n2, n3*3, sgm, 0.4, ig, xcomm)
    call yfilt_everywhere(n1, n2, n3*3, sgm, 0.4, ig)

    call zfilt(n1*n2, n3, sgm(:,:,:,1), 0.4, zcomm)
    call zfilt(n1*n2, n3, sgm(:,:,:,2), 0.4, zcomm)
    call zfilt(n1*n2, n3, sgm(:,:,:,3), 0.4, zcomm)



! crms=0.
! cirms=0.
! prrms=0.
! cmean=0.
! cimean=0.
! prmean=0.
!
! do k=1,n3
! do j=1,n2
! do i=1,n1
!    crms = crms + sgm(i,j,k,1)**2
!    cirms = cirms + sgm(i,j,k,2)**2
!    prrms = prrms + sgm(i,j,k,3)**2
!
!    cmean  = cmean + sgm(i,j,k,1)
!    cimean = cimean + sgm(i,j,k,2)
!    prmean = prmean + sgm(i,j,k,3)
! enddo
! enddo
! enddo
!
! crms = crms/dble(n1*(n2)*n3)
! cirms = cirms/dble(n1*(n2)*n3)
! prrms = prrms/dble(n1*(n2)*n3)
!
! cmean = cmean/dble(n1*(n2)*n3)
! cimean = cimean/dble(n1*(n2)*n3)
! prmean = prmean/dble(n1*(n2)*n3)
!
! if (irank==0) write(300+myrank,200) cmean, cimean, prmean, sqrt(crms), sqrt(cirms), sqrt(prrms)
!200 format(6d20.10)



    deallocate(tmp1, tmp2, tmp3)
    deallocate(tmpnum, tmpden)
    deallocate(rhobarhat)
    deallocate(S_abs)
    deallocate(Shat_abs)
    deallocate(SijHat)
    deallocate(trace1, trace2)
    deallocate(C, CI, Pr)
return
end subroutine sgs_coeffs


