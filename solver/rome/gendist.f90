!> @file gendist.f90
!! @brief Inflow disturbance generation (optional, currently not called).



!==========================================================================!
module inflw_intp2d_mod
!==========================================================================!
!    FUNCTION:
!        arrays for 2D Hermite interpolation for inflow turbulence specification
!==========================================================================!
!.......Grid size
        integer:: nx_inflw, ny_inflw, nz_inflw
        real :: xolp

        integer, parameter :: itype=2

!.......2D (x,y) coordinates 
        real, allocatable :: x_inflw(:,:), y_inflw(:,:), q_inflw(:,:,:,:) 
        real, allocatable :: dqdxi_inflw(:,:,:,:), dqdeta_inflw(:,:,:,:)       

end module inflw_intp2d_mod





!============================================================================!
       subroutine gendist_init(nz, Lx, Ly, nf_tot, nf_current, xcomm, zcomm)
!============================================================================!
!
!   FUNCTION:
!       Read inflow turbulence file.
!
!   R. Bhaskaran
!
!============================================================================!
          use inflw_intp2d_mod
          implicit none
          include 'mpif.h'

          integer :: nz, xcomm, zcomm
          integer :: nf_tot, nf_current   ! Total number of inflow files and current file

          real:: Lx, Ly

          integer :: xproc, xrank, zproc, zrank, ierr
          integer :: status(mpi_status_size)

          integer:: i, j, k, l, mm, flen, nzt_inflw
          integer:: zskip, kbeg, kend

          real :: dxi, deta
          real, allocatable :: tmp(:,:,:), qtmp1(:,:,:,:), qtmp2(:,:,:,:)

          character*12 :: fname
          character*18 :: fnamexx

!============================================================================!

          ! Initialize the x and z process grids
          call MPI_comm_size(xcomm, xproc, ierr)
          call MPI_comm_rank(xcomm, xrank, ierr)

          call MPI_comm_size(zcomm, zproc, ierr)
          call MPI_comm_rank(zcomm, zrank, ierr)

          nz_inflw = nz

          if (nf_current > nf_tot)  stop ' Current inflow file number larger than total number'

          ! Current inflow file name
          fname = "inflow.turb."
          fnamexx = fname // "xx.dat"
          flen  = len(trim(adjustl(fnamexx)))
          write(fnamexx(flen-5:flen-4),"(i2.2)") nf_current

          nf_current = nf_current+1
          if(nf_current > nf_tot) then 
             if(xrank.eq.0 .and. zrank.eq.0) write(*,*)
             if(xrank.eq.0 .and. zrank.eq.0) write(*,*) ' This is the last inflow file available'
          endif

          if(xrank.eq.0 .and. zrank.eq.0) write(*,*)
          if(xrank.eq.0 .and. zrank.eq.0) write(*,*) ' Opening inflow file ', fnamexx


          ! Read in inflow turbulence data from file
          if (xrank.eq.0) then
             if (zrank.eq.0) then
                ! Only processor with global rank 0 does this
                open(10, file=fnamexx, form ='unformatted')
                read(10) nx_inflw, ny_inflw, nzt_inflw

                zskip = nz_inflw/(nzt_inflw/zproc)

                ! Number of z points in inflow file should be at least 1/2 of that of the grid
                if(nz_inflw .ne. nzt_inflw/zproc) then
                   if(nz_inflw .ne. 2*nzt_inflw/zproc) then
                      print*, nz_inflw, nzt_inflw
                      stop 'Wrong data structure in inflow file'
                   endif
                endif
                read(10) xolp
             endif

             ! Broadcast to all processors with xrank = 0 
             call mpi_bcast(nx_inflw,  1, mpi_integer, 0, zcomm, ierr)
             call mpi_bcast(ny_inflw,  1, mpi_integer, 0, zcomm, ierr)
             call mpi_bcast(nzt_inflw, 1, mpi_integer, 0, zcomm, ierr)
             call mpi_bcast(xolp, 1, mpi_real8, 0, zcomm, ierr)
             call mpi_bcast(zskip, 1, mpi_integer, 0, zcomm, ierr)
          endif

          ! Broadcast to all other processors in xcomm
          call mpi_bcast(nx_inflw,  1, mpi_integer, 0, xcomm, ierr)
          call mpi_bcast(ny_inflw,  1, mpi_integer, 0, xcomm, ierr)
          call mpi_bcast(nzt_inflw, 1, mpi_integer, 0, xcomm, ierr)
          call mpi_bcast(xolp, 1, mpi_real8, 0, xcomm, ierr)
          call mpi_bcast(zskip, 1, mpi_integer, 0, xcomm, ierr)

          ! Let's allocate fresh memory for the inflow turbulence -- this
          ! will help if we have different x-sized boxes
          if(allocated(x_inflw))      deallocate(x_inflw)
          if(allocated(y_inflw))      deallocate(y_inflw)
          if(allocated(q_inflw))      deallocate(q_inflw)
          if(allocated(dqdxi_inflw))  deallocate(dqdxi_inflw)
          if(allocated(dqdeta_inflw)) deallocate(dqdeta_inflw)

          allocate (x_inflw(nx_inflw,ny_inflw), y_inflw(nx_inflw,ny_inflw))
          allocate(q_inflw(nx_inflw,ny_inflw,nz_inflw,5))
          allocate(dqdxi_inflw(nx_inflw,ny_inflw,nz_inflw,5))
          allocate(dqdeta_inflw(nx_inflw,ny_inflw,nz_inflw,5))

          allocate(tmp(nx_inflw,ny_inflw,nz_inflw))
          allocate(qtmp1(nx_inflw,ny_inflw,nz_inflw/zskip,5))
          allocate(qtmp2(nx_inflw,ny_inflw,nz_inflw/zskip,5))


          ! Set up grid for interpolation 
          do j = 1,ny_inflw
             do i = 1,nx_inflw
                x_inflw(i,j) = real(i-1)*Lx/real(nx_inflw-1)
                y_inflw(i,j) = real(j-1)*Ly/real(ny_inflw-1)
             enddo
          enddo         

        
          ! Read rest of the inflow data 
          if (xrank.eq.0) then
          if (zrank.eq.0) then  
             do  k = 1, nz_inflw/zskip
                read(10) (((qtmp1(i,j,k,l),i=1,nx_inflw),j=1,ny_inflw),l=1,5)
             enddo
             do mm = 1, zproc-1
                do  k = 1, nz_inflw/zskip
                    read(10) (((qtmp2(i,j,k,l),i=1,nx_inflw),j=1,ny_inflw),l=1,5)
                enddo
                call mpi_send (qtmp2, nx_inflw*ny_inflw*nz_inflw/zskip*5, &
                              mpi_real8, mm, mm, zcomm, ierr)
             enddo
             close(10)
          else
             call mpi_recv(qtmp1, nx_inflw*ny_inflw*nz_inflw/zskip*5, &
                           mpi_real8, 0, zrank, zcomm, status, ierr)
          endif

          if(zskip == 1) q_inflw = qtmp1

          ! If we have only half as many points in the box as the grid, interpolate
          ! to get a complete field.
          if(zskip == 2) then
             do l = 1,5
               call zdirint(nx_inflw*ny_inflw, nz_inflw/zskip, qtmp1(:,:,:,l), qtmp2(:,:,:,l), 'R', zcomm)

               do k = 1, nz_inflw/zskip
                  q_inflw(:,:,2*k-1,l) = qtmp1(:,:,k,l)
                  q_inflw(:,:,2*k,l) = qtmp2(:,:,k,l)
               enddo
             enddo
          endif
          endif

          ! Data is now available to all processors with xrank = 0
          ! Distribute it to the other processors in xcomm
          call mpi_bcast(q_inflw, nx_inflw*ny_inflw*nz_inflw*5, &
                         mpi_real8, 0, xcomm, ierr)

          ! Compute the derivatives. The y-direction in the boxes is assumed periodic.
          ! dxi and deta must be 1 for the Hermite interpolation to work.
          dxi = 1.d0
          deta = 1.d0

          do l = 1, 5
             call xder(nx_inflw, ny_inflw, nz_inflw, q_inflw(:,:,:,l), &
                  tmp, 'L', 'N', -1, dxi, xcomm)
             call xint(nx_inflw, ny_inflw, nz_inflw, tmp, &
                  dqdxi_inflw(:,:,:,l), 'R', 'N', -1, xcomm)

             call yder(nx_inflw, ny_inflw, nz_inflw, q_inflw(:,:,:,l), &
                  tmp, 'L', 'P', -1, deta)
             call yint(nx_inflw, ny_inflw, nz_inflw, tmp, &
                  dqdeta_inflw(:,:,:,l), 'R', 'P', -1)
          enddo

          deallocate(qtmp1, qtmp2, tmp)

return
end subroutine gendist_init





!============================================================================!
subroutine gendist(ny, nz, x, y, z, umean, vmean, time, qp, Lx, Ly, chFST, nf)
!============================================================================!
!
!  Provides inflow disturbance at the inflow plane. Date is interpolated
!  from pre-computed boxes of turbulence.
!
!  R. Bhaskaran
! 
!============================================================================!
        use mpicomms_mod
        use inflw_intp2d_mod
        implicit none

        ! Procedure variables
        integer                       :: ny, nz, nf
        real                          :: umean, vmean, time
        real, dimension(ny)           :: x, y
        real, dimension(nz)           :: z
        real, dimension(ny, nz, 5)    :: qp
        real                          :: Lx, Ly
        logical                       :: chFST

        ! Local variables
        integer :: i, j, k, l, iproc, nf_current
        integer :: jbeg, jend, n2r, ntot
        integer, allocatable :: n2(:)
        real :: xp, yp
        real, allocatable :: qtmp(:,:,:)


        ! Find the local coordinates of the inflow plane
        nf_current = nf - 1
        xp = nf_current*Lx - (nf_current-1)*xolp - umean*time

        ! Check if we need to change the box
        if(xp < xolp) chFST = .true.

        ! Start Interpolation        
        qp = 0.d0

        ! Parallelize the interpolation.... use all processors in xcomm
        if(ny < px) stop 'Gendist cannot handle so many x-processors.'
        allocate(n2(px))
        n2(:) = ny/px
        n2r = mod(ny,px)
        n2(1:n2r) = n2(1:n2r) + 1

        if(my_col==0) then
           jbeg = 1
        else
           jbeg = 1 + sum(n2(1:my_col))
        endif

        jend = sum(n2(1:(my_col+1)))

        do j = jbeg, jend
           ! Align with bottom corner of grid
           yp = y(j)-y(1)
           call hermIntp2D(xp,yp,qp(j,:,:))
        enddo

        allocate(qtmp(n2(1),nz,5))
        qtmp = 0.d0

        ! Communicate the interpolated values to xrank==0
        ntot = n2(1)*nz*5
        if(my_col==0) then
           do iproc = 1, px-1
              call mpi_recv(qtmp, ntot, mpi_real8, iproc, iproc, MPI_X_COMM, status, ierr)
              jbeg = 1 + sum(n2(1:iproc))
              jend = sum(n2(1:(iproc+1)))
              qp(jbeg:jend,:,:) = qtmp(1:n2(iproc+1),:,:)
           enddo
        else
           qtmp(1:n2(my_col+1),:,:) = qp(jbeg:jend,:,:)
           call mpi_send(qtmp, ntot, mpi_real8, 0, my_col, MPI_X_COMM, status, ierr)
        endif

        deallocate(qtmp, n2)

        return
end subroutine gendist



!=====================================================================!
subroutine hermIntp2D(x0,y0,v0)
!=====================================================================!
!   FUNCTION:
!     For a 2D rectangle mesh x(i,j), y(i,j) and the function  v(i,j), 
!     find the function value v0 at point (x0,y0).
! 
!=====================================================================!
         use inflw_intp2d_mod
         use interp_mod
         implicit none

         integer:: i, j
         real:: x0, y0, v0(nz_inflw,5), xi, eta
         real*8, dimension(12) :: C
         integer :: M, N, inp, jnp
 
         integer, external::  find_index


         ! Find the low-left indices of the cell
         i = find_index(x_inflw(:,1),nx_inflw,x0)
         if(i.ne.0) j = find_index(y_inflw(i,:),ny_inflw,y0)
         if(i.eq.0 .or. j.eq.0) then
            !write(*,*) 'Warning: inflow turbulence interpolation point out of range'
            v0 = 0.
            return
         endif

         ! Determine the location of the point in computational space
         xi  = (x0-x_inflw(i,j))/(x_inflw(i+1,j)-x_inflw(i,j)) - 0.5d0
         eta = (y0-y_inflw(i,j))/(y_inflw(i,j+1)-y_inflw(i,j)) - 0.5d0

         ! Obtain the coefficients for interpolation
         call Hermite_u4_coeff(xi, eta, C)

         ! Perform the interpolation
         v0 = 0.

         do M = 1,4
            N = 3*M-2
            inp = i + istenc(M,itype)
            jnp = j + jstenc(M,itype)

            v0 = v0 + C(N)   *      q_inflw(inp,jnp,:,:) + &
                      C(N+1) *  dqdxi_inflw(inp,jnp,:,:) + &
                      C(N+2) * dqdeta_inflw(inp,jnp,:,:)
         enddo


         return
end subroutine hermIntp2D




!============================================================================!
          function find_index(x, n, x0)
!============================================================================!
!     FUNCTION:
!          Binary search for the first index i of x(n) so that x0>x(i)
!          x(1)<x(2)<....<x(n)
!     CREATED: 
!         12-22-99
!=============================================================================!
          implicit none
          integer:: find_index, n
          real:: x(n), x0

          integer::low, high, mid, i

          low  = 1; high = n

          if(x0.gt.x(high) .or. x0.lt.x(low)) then
            find_index = 0
            return
          endif

          do i = 1, 40
             if(high-low.le.1) goto 100
             mid = (low+high)/2
             if(x0.ge.x(mid)) then
                low = mid
             else
                high = mid
             endif
          enddo
                    
100       find_index = low
          return
          end 



