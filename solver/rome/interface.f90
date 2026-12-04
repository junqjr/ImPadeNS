!> @file interface.f90
!! @brief Overset exchange between grid blocks with 4th-order Hermite interpolation (Delfs).
!! @see overset


! ------------------------------------------------------------------
! Subroutines in this file enable exchange of information at the 
! interface zones. MPI_isend is used to update solution values
! at interpolation points in various grids.
!
! R. Bhaskaran
! January 9th, 2010
! ------------------------------------------------------------------


!===================================================================
!> @brief Builds the send / receive lists of the overset exchange from interp.dat (first call only).
!! @see ov_algorithm
subroutine interface_init()
! ------------------------------------------------------------------

    use griddefs_mod
    use mpicomms_mod
    use interp_mod
    implicit none

    integer :: i, j, k, igrid, dgrid
    integer :: n1, n2, n3, ip, jp, Ifst, Ilst
    integer :: srank, iproc
    integer :: status_array1(MPI_STATUS_SIZE,px), status_array2(MPI_STATUS_SIZE, px) 
    integer :: req1(px), req2(px)


    do igrid = 1, ngrid

       n1 = Nxp(igrid)
       n2 = Nyp(igrid)
       n3 = Nzp_max

       allocate(interpinfo(igrid)%sendcount(px))
       allocate(interpinfo(igrid)%recvcount(px))
       allocate(interpinfo(igrid)%sendstart(px))
       allocate(interpinfo(igrid)%recvstart(px))
       interpinfo(igrid)%sendcount(:) = 0
       interpinfo(igrid)%recvcount(:) = 0

       do j = 1, grids(igrid)%Ny
       do i = 1, grids(igrid)%Nx

          if(interpinfo(igrid)%donor(i,j,1) .ne. 0) then

             ! The donor grid ID.
             dgrid = interpinfo(igrid)%donor(i,j,1)

             ip = interpinfo(igrid)%donor(i,j,2)
             jp = interpinfo(igrid)%donor(i,j,3)

             Ifst = grids(dgrid)%Ifirst
             Ilst = grids(dgrid)%Ilast

             ! Check if ip is in the domain of this processor.
             if(ip .ge. Ifst .and. ip .le. Ilst) then

                ! Get rank of processor where interpolated data
                ! should be sent.
                srank = (i-1)/n1
                interpinfo(igrid)%sendcount(srank+1) = interpinfo(igrid)%sendcount(srank+1) + 1

             endif

          endif

       enddo
       enddo


       ! Communicate sendbuffer sizes to other processors
       do iproc = 1, px
          call mpi_isend(interpinfo(igrid)%sendcount(iproc), 1, mpi_integer, iproc-1, my_col, mpi_x_comm, req1(iproc), ierr)
          call mpi_irecv(interpinfo(igrid)%recvcount(iproc), 1, mpi_integer, iproc-1, iproc-1, mpi_x_comm, req2(iproc), ierr)
!          call mpi_send(interpinfo(igrid)%sendcount(iproc), 1, mpi_integer, iproc-1, my_col, mpi_x_comm, ierr)
!          call mpi_recv(interpinfo(igrid)%recvcount(iproc), 1, mpi_integer, iproc-1, iproc-1, mpi_x_comm, ierr)
       enddo

       call mpi_waitall(px, req1, status_array1, ierr)
       call mpi_waitall(px, req2, status_array2, ierr)

       ! Store starting location of send and recv buffers for each processor
       interpinfo(igrid)%sendstart(1) = 1
       interpinfo(igrid)%recvstart(1) = 1
       do iproc = 2, px
          interpinfo(igrid)%sendstart(iproc) = interpinfo(igrid)%sendstart(iproc-1) + 5*n3*interpinfo(igrid)%sendcount(iproc-1)
          interpinfo(igrid)%recvstart(iproc) = interpinfo(igrid)%recvstart(iproc-1) + 5*n3*interpinfo(igrid)%recvcount(iproc-1)
       enddo
       interpinfo(igrid)%sendtot = sum(interpinfo(igrid)%sendcount(:))
       interpinfo(igrid)%recvtot = sum(interpinfo(igrid)%recvcount(:))

    enddo

    initializeInterface = .false.


return
end subroutine interface_init


!===================================================================
!> @brief Overset exchange: physical variables and index-space gradients at rho-nodes, Hermite interpolation, conversion back to conserved staggered variables.
!! @see ov_algorithm
subroutine Interface()
! ------------------------------------------------------------------

    use griddefs_mod
    use conservedvars_mod
    use interp_mod
    use mpicomms_mod

    implicit none

    ! Local variables
    character :: pnflag

    integer :: igrid, iproc, i, j, k, l
    integer :: n1, n2, n3
    integer :: Istart, Iend, Kstart, Kend
    integer :: Ifst, Ilst, Kfst, Klst
    integer :: ivar, lot

    real    :: dxi, deta
    real, allocatable :: tmp1(:,:,:), tmp2(:,:,:) 
    real, allocatable :: sendbuf(:,:,:), recvbuf(:,:,:)


    integer :: ileftproc, irightproc
    integer :: status_array(MPI_STATUS_SIZE,2), req(2)
    integer :: sizeofReal
    integer (kind=MPI_ADDRESS_KIND) :: sizeofWindow



    ! If you have only one grid in the simulation, there is 
    ! nothing to do over here, so return immediately.
    if(ngrid == 1) return

    ! If this is the first time interface is being called, figure out 
    ! interpolation points and communciation for the portion of the 
    ! grids contained in each processor.
    if(initializeInterface) call interface_init()


    ! Set size of displacement unit in RMA window
    call mpi_type_size(mpi_real8, sizeofReal, ierr)


    ! Evaluate rho-u, rho-v and rho-w in the Cartesian system.
    ! Also evaluate physical density and total energy.
    ! All these quantities are to be located at the rho-node.

    ! We will also include a row and column of halo cells where data will be communicated from
    ! neighboring processor in the x-communicator in order to facilitate interpolation.

    do igrid = 1, Ngrid

       n1 = Nxp(igrid)
       n2 = Nyp(igrid)
       n3 = Nzp(igrid)

       ! Allocate storage for interpolation variables, including halo cells
       allocate(interpinfo(igrid)%q   (n1+1, n2+1, Nzp_max, 5))
       allocate(interpinfo(igrid)%dqdx(n1+1, n2+1, Nzp_max, 5))
       allocate(interpinfo(igrid)%dqdy(n1+1, n2+1, Nzp_max, 5))

       Istart = grids(igrid)%Ifirst
       Iend   = grids(igrid)%Ilast

       Kstart = 1
       Kend   = Nzp_max

       allocate(tmp1(n1,n2,nzp_max), tmp2(n1,n2,nzp_max))


       ! Density and energy
       interpinfo(igrid)%q(1:n1,1:n2,1:n3,1) = flowvars(igrid)%qvec(1:n1,1:n2,1:n3,1)
       interpinfo(igrid)%q(1:n1,1:n2,1:n3,5) = flowvars(igrid)%qvec(1:n1,1:n2,1:n3,5)

       ! Interpolate velocities to the density node
       tmp1(1:n1,1:n2,1:n3) = flowvars(igrid)%qvec(1:n1,1:n2,1:n3,2)
       call xint(n1, n2, n3, tmp1(1:n1,1:n2,1:n3), interpinfo(igrid)%q(1:n1,1:n2,1:n3,2), 'R', 'F', igrid, MPI_X_COMM)

       tmp1(1:n1,1:n2,1:n3) = flowvars(igrid)%qvec(1:n1,1:n2,1:n3,3)
       call yint(n1, n2, n3, tmp1(1:n1,1:n2,1:n3), interpinfo(igrid)%q(1:n1,1:n2,1:n3,3), 'R', 'F', igrid)

       tmp1(1:n1,1:n2,1:n3) = flowvars(igrid)%qvec(1:n1,1:n2,1:n3,4)
       call zint(n1, n2, n3, tmp1(1:n1,1:n2,1:n3), interpinfo(igrid)%q(1:n1,1:n2,1:n3,4), 'R', igrid, MPI_Z_COMM)

       ! Evaluate the physical variables at the density node
       call vec_cont_to_cart(n1, n2, n3, interpinfo(igrid)%q(1:n1,1:n2,1:n3,2:4), grids(igrid)%dydx(1:n1,1:n2,1:4), grids(igrid)%g_33)

       ! Divide by the jacobian to get phisical variables
       do l = 1, 5
       do k = 1, n3
       do j = 1, n2
       do i = 1, n1
          interpinfo(igrid)%q(i,j,k,l) = interpinfo(igrid)%q(i,j,k,l)/grids(igrid)%Jac(i,j,1)
       enddo
       enddo
       enddo
       enddo

       ! Make sure the z-reolution is the same for all grids. If not, do the necessary interpolation.
       ! Interpolate qphys only if n3 = nzp_max/2. Other sizes won't work.
       if(2*n3 == Nzp_max) then
          do l = 1, 5
             tmp1(1:n1,1:n2,1:n3) = interpinfo(igrid)%q(1:n1,1:n2,1:n3,l)
             call zint(n1, n2, n3, tmp1(1:n1,1:n2,1:n3), tmp2(1:n1,1:n2,1:n3), 'R', igrid, MPI_Z_COMM)
             do k = 1, n3
                interpinfo(igrid)%q(1:n1, 1:n2, 2*k-1, l) = tmp1(1:n1, 1:n2, k)
                interpinfo(igrid)%q(1:n1, 1:n2, 2*k  , l) = tmp2(1:n1, 1:n2, k)
             enddo
          enddo
       elseif(n3 /= Nzp_max) then
          stop ' Wrong grid size in z.'
       endif

       ! From now onwards, set n3 = Nzp_max
       n3 = Nzp_max

       ! Evaluate the derivatives of q (dq/dxi and dq/deta) at the density nodes.
       ! dxi and deta must be one since the derivatives are computed
       ! in the uniformly spaced non-dimensional computational space of delta xi/eta = 1.
       dxi = 1.d0
       deta = 1.d0

       do l = 1, 5
         call xder(n1, n2, n3, interpinfo(igrid)%q(1:n1,1:n2,1:n3,l), tmp1, 'L', 'F', igrid, dxi, MPI_X_COMM)
         call xint(n1, n2, n3, tmp1, interpinfo(igrid)%dqdx(1:n1,1:n2,1:n3,l), 'R', 'F', igrid, MPI_X_COMM)

         call yder(n1, n2, n3, interpinfo(igrid)%q(1:n1,1:n2,1:n3,l), tmp1, 'L', 'F', igrid, deta)
         call yint(n1, n2, n3, tmp1, interpinfo(igrid)%dqdy(1:n1,1:n2,1:n3,l), 'R', 'F', igrid)
       enddo

       deallocate(tmp1, tmp2)


       ! Check whether the x-direction is periodic and set rank of neighboring
       ! processes for communicating halo cells.
       pnflag = grids(igrid)%flow_pnflags(1)
       ileftproc = my_col - 1
       if(pnflag == 'n' .or. pnflag == 'N') then
         if (my_col == 0) ileftproc = MPI_proc_null
       endif
       if(pnflag == 'p' .or. pnflag == 'P') then
         if (my_col == 0) ileftproc = px-1
       endif
   
       irightproc = my_col + 1
       if(pnflag == 'n' .or. pnflag == 'N') then
         if (my_col == px-1) irightproc = MPI_proc_null
       endif
       if(pnflag == 'p' .or. pnflag == 'P') then
         if (my_col == px-1) irightproc = 0
       endif

       ! Fill halo cells
       allocate(sendbuf(n2,n3,5), recvbuf(n2,n3,5))
       lot = n2*n3*5

       do ivar = 1, 3
          select case (ivar)
             case (1)
                sendbuf(1:n2,1:n3,1:5) = interpinfo(igrid)%q   (1,1:n2,1:n3,1:5)
             case (2)
                sendbuf(1:n2,1:n3,1:5) = interpinfo(igrid)%dqdx(1,1:n2,1:n3,1:5)
             case (3)
                sendbuf(1:n2,1:n3,1:5) = interpinfo(igrid)%dqdy(1,1:n2,1:n3,1:5)
          end select

          ! Communicate halo cells to left neighbor
          call mpi_irecv(recvbuf(1,1,1), lot, mpi_real8, irightproc, 0, mpi_x_comm, req(1), ierr)
          call mpi_isend(sendbuf(1,1,1), lot, mpi_real8, ileftproc,  0, mpi_x_comm, req(2), ierr)
!          call mpi_recv(recvbuf(1,1,1), lot, mpi_real8, irightproc, 0, mpi_x_comm, ierr)
!          call mpi_send(sendbuf(1,1,1), lot, mpi_real8, ileftproc,  0, mpi_x_comm, ierr)

          call mpi_waitall(2, req, status_array, ierr)

          select case (ivar)
             case(1)
                interpinfo(igrid)%q   (n1+1,1:n2,1:n3,1:5) = recvbuf(1:n2,1:n3,1:5)
             case(2)
                interpinfo(igrid)%dqdx(n1+1,1:n2,1:n3,1:5) = recvbuf(1:n2,1:n3,1:5)
             case(3)
                interpinfo(igrid)%dqdy(n1+1,1:n2,1:n3,1:5) = recvbuf(1:n2,1:n3,1:5)
          end select
       enddo

       deallocate(sendbuf, recvbuf)

       interpinfo(igrid)%q   (:,n2+1,:,:) = interpinfo(igrid)%q   (:,1,:,:)
       interpinfo(igrid)%dqdx(:,n2+1,:,:) = interpinfo(igrid)%dqdx(:,1,:,:)
       interpinfo(igrid)%dqdy(:,n2+1,:,:) = interpinfo(igrid)%dqdy(:,1,:,:)

    enddo


    ! Interpolate data between the grids.
    call HermiteInterpolate()


    ! Compute the contravarient variables from the physical variables
    ! and interpolate them to their respective nodes
    do igrid = 1, Ngrid

       n1 = Nxp(igrid)
       n2 = Nyp(igrid)
       n3 = Nzp(igrid)

       Istart = grids(igrid)%Ifirst
       Iend   = grids(igrid)%Ilast

       Kstart = 1
       Kend   = n3

       allocate(tmp1(n1,n2,n3))


       if(2*n3 == Nzp_max) then
         do k = 1, n3
            interpinfo(igrid)%q(1:n1,1:n2,k,1:5) = interpinfo(igrid)%q(1:n1,1:n2,2*k-1,1:5)
         enddo
       endif


       ! Compute the contravariant variables.
       call vec_cart_to_cont(n1, n2, n3, interpinfo(igrid)%q(1:n1,1:n2,1:n3,2:4), grids(igrid)%g11(1:n1,1:n2,1), &
                             grids(igrid)%g12(1:n1,1:n2,1), grids(igrid)%g22(1:n1,1:n2,1), grids(igrid)%g33,  &
                             grids(igrid)%dydx(1:n1,1:n2,1:4), grids(igrid)%g_33)

       do l = 1, 5
       do k = 1, n3
       do j = 1, n2
       do i = 1, n1
          interpinfo(igrid)%q(i,j,k,l) = interpinfo(igrid)%q(i,j,k,l)*grids(igrid)%Jac(i,j,1)
       enddo
       enddo
       enddo
       enddo


       flowvars(igrid)%qvec(1:n1,1:n2,1:n3,1) = interpinfo(igrid)%q(1:n1,1:n2,1:n3,1)
       flowvars(igrid)%qvec(1:n1,1:n2,1:n3,5) = interpinfo(igrid)%q(1:n1,1:n2,1:n3,5)

       ! Interpolate the velocities to their respective staggered locations.
       tmp1 = interpinfo(igrid)%q(1:n1,1:n2,1:n3,2)
       call xint(n1, n2, n3, tmp1, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,2), 'L', 'F', igrid, MPI_X_COMM)

       tmp1 = interpinfo(igrid)%q(1:n1,1:n2,1:n3,3)
       call yint(n1, n2, n3, tmp1, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,3), 'L', 'F', igrid)

       tmp1 = interpinfo(igrid)%q(1:n1,1:n2,1:n3,4)
       call zint(n1, n2, n3, tmp1, flowvars(igrid)%qvec(1:n1,1:n2,1:n3,4), 'L', igrid, MPI_Z_COMM)

       deallocate(tmp1)

       deallocate(interpinfo(igrid)%q)
       deallocate(interpinfo(igrid)%dqdx)
       deallocate(interpinfo(igrid)%dqdy)

    enddo


return
end subroutine Interface


!=========================================================================
!> @brief Evaluates the 4th-order Hermite interpolant at all receiver points owned by donor cells of this rank and sends the values to the receiving ranks.
!! @see ov_hermite
subroutine HermiteInterpolate()
! ------------------------------------------------------------------------
! Perform Hermite interpolation.
! No attempt will me made to make sure that the interpolation is explicit,
! it is assumed that the grid preprocessor has make sure of this.
!
! R. Bhaskaran
! ------------------------------------------------------------------------

     use griddefs_mod
     use interp_mod
     use mpicomms_mod
     implicit none


     ! Procedure variables

     ! Local variables
     integer :: igrid, dgrid 
     integer :: i, j, k, l, ip, jp, inp, jnp
     integer :: Ifst, Ilst, ilocal, iglobal
     integer :: n1, n2, n3
     real    :: fi, xi, eta
     real, allocatable :: sendbuf(:), recvbuf(:)
 
     integer, parameter :: itype = 2
     real, dimension(12) :: C
     integer :: M, N

     integer :: iproc, irank, mloc
     integer, allocatable :: counter(:)
     integer :: status_array1(MPI_STATUS_SIZE,px), status_array2(MPI_STATUS_SIZE, px)
     integer :: req1(px), req2(px)


     do igrid = 1, Ngrid

        n1 = Nxp(igrid)
        n2 = Nyp(igrid)
        n3 = Nzp_max

        ! Allocate buffers
        allocate(sendbuf(interpinfo(igrid)%sendtot*n3*5), recvbuf(interpinfo(igrid)%recvtot*n3*5))
        allocate(counter(px))
        counter(:) = 0

        do j = 1, grids(igrid)%Ny
        do i = 1, grids(igrid)%Nx

           if(interpinfo(igrid)%donor(i,j,1) .ne. 0) then

              ! The donor grid ID.
              dgrid = interpinfo(igrid)%donor(i,j,1)

              ip = interpinfo(igrid)%donor(i,j,2)
              jp = interpinfo(igrid)%donor(i,j,3)

              Ifst = grids(dgrid)%Ifirst
              Ilst = grids(dgrid)%Ilast

              ! Check if ip is in the domain of this processor.
              if(ip .ge. Ifst .and. ip .le. Ilst) then

                 ! Get rank of processor where interpolated data 
                 ! should be stored.
                 irank = (i-1)/n1

                 ! Local i index in remote processor.
                 ilocal = mod(i-1,n1) + 1
          
                 xi  = interpinfo(igrid)%interpCoords(i,j,1)
                 eta = interpinfo(igrid)%interpCoords(i,j,2)

                 call Hermite_u4_coeff(xi, eta, C)

                 do l = 1, 5
                 do k = 1, n3 

                    fi = 0.d0

                    do M = 1,4
                       N = 3*M-2
                       inp = mod(ip-1,Nxp(dgrid)) + 1 + istenc(M,itype)
                       jnp = jp + jstenc(M,itype)

                       fi = fi + C(N)   * interpinfo(dgrid)%q   (inp,jnp,k,l) + &
                                 C(N+1) * interpinfo(dgrid)%dqdx(inp,jnp,k,l) + &
                                 C(N+2) * interpinfo(dgrid)%dqdy(inp,jnp,k,l)
                    enddo

                    ! Determine the location in sendbuf to store fi
                    mloc = interpinfo(igrid)%sendstart(irank+1) + counter(irank+1)
                    sendbuf(mloc) = fi
                    counter(irank+1) = counter(irank+1) + 1

                 enddo
                 enddo

              endif

           endif

        enddo
        enddo

        ! Communicate interpolated values
        do iproc = 1, px
           if(interpinfo(igrid)%sendcount(iproc) > 0) then 
              mloc = interpinfo(igrid)%sendstart(iproc)
              call mpi_isend(sendbuf(mloc), n3*5*interpinfo(igrid)%sendcount(iproc), mpi_real8, iproc-1, my_col, mpi_x_comm, req1(iproc), ierr)
!              call mpi_send(sendbuf(mloc), n3*5*interpinfo(igrid)%sendcount(iproc), mpi_real8, iproc-1, my_col, mpi_x_comm, ierr)

           else 
              req1(iproc) = mpi_request_null
           endif
           if(interpinfo(igrid)%recvcount(iproc) > 0) then
              mloc = interpinfo(igrid)%recvstart(iproc)
              call mpi_irecv(recvbuf(mloc), n3*5*interpinfo(igrid)%recvcount(iproc), mpi_real8, iproc-1, iproc-1, mpi_x_comm, req2(iproc), ierr)
!              call mpi_recv(recvbuf(mloc), n3*5*interpinfo(igrid)%recvcount(iproc), mpi_real8, iproc-1, iproc-1, mpi_x_comm, ierr)

           else 
              req2(iproc) = mpi_request_null
           endif
        enddo

        call mpi_waitall(px, req1, status_array1, ierr)
        call mpi_waitall(px, req2, status_array2, ierr)


        ! Update solution with received data
        counter(:) = 0
        do j = 1, n2
        do i = 1, n1

           ! Global index of point i
           iglobal = my_col*n1 + i

           if(interpinfo(igrid)%donor(iglobal,j,1) .ne. 0) then

              ! The donor grid
              dgrid = interpinfo(igrid)%donor(iglobal,j,1)
              ip = interpinfo(igrid)%donor(iglobal,j,2)

              ! Rank of donor processor
              iproc = (ip-1)/Nxp(dgrid)

              do l = 1, 5
              do k = 1, n3
                 mloc = interpinfo(igrid)%recvstart(iproc+1) + counter(iproc+1)
                 interpinfo(igrid)%q(i,j,k,l) = recvbuf(mloc)
                 counter(iproc+1) = counter(iproc+1) + 1
              enddo
              enddo

           endif

        enddo
        enddo
            

        deallocate(sendbuf, recvbuf)
        deallocate(counter)

     enddo


return
end subroutine HermiteInterpolate



!===================================================================
!> @brief The 12 weights (value, d/dxi, d/deta at 4 corners) of the symmetric 4th-order Hermite interpolation (Delfs, formula 16).
!! @see ov_hermite
Subroutine Hermite_u4_coeff(xi, eta, coeff)
! ------------------------------------------------------------------
! Returns the 12 coefficients for symmetric 4th order Hermite
! interpolation, given the lower left hand corner point of the
! bounding box (Ip,Jp) and the vector from the center of the box to
! the interpolation point (xi, eta).
! ------------------------------------------------------------------

  Implicit None

  Real*8  :: xi, eta
  Real*8, Dimension(12) :: coeff

  Integer, Parameter :: q = 1 ! =1 for 4th order Hermite
                              ! =0 for bilinear
  Real*8 :: facK, facL
  Integer :: K, L, M

  ! Formula (16) from Delfs JCP article

  Do K = 0,1
     Do L = 0,1

        facK = (-1.0_8) ** K
        facL = (-1.0_8) ** L

        M = 2 * K + (L + 1)
        coeff(3*M-2) = (0.5_8 - facL * xi) * (0.5_8 - facK * eta) * &
             (1.0_8 - 2.0_8 * q * (facL * xi * (0.5_8 + facL * &
             xi) + facK * eta * (0.5_8 + facK * eta)))

        coeff(3*M-1) = q * facL * (0.25_8 - xi * xi) * &
             (0.5_8 - facL * xi) * (0.5_8 - facK * eta)

        coeff(3*M) = q * facK * (0.25_8 - eta * eta) * &
             (0.5_8 - facK * eta) * (0.5_8 - facL * xi)

     End Do
  End Do

  Return

End Subroutine Hermite_u4_coeff


