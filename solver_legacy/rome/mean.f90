!> @file mean.f90
!! @brief Averages over the span.


!=======================================================================
! Mean = Spanwise average
!=======================================================================
subroutine find_mean(n1, n2, n3, f, fmean, icomm)
    implicit none
    include 'mpif.h'

    integer                   :: n1, n2, n3, icomm, lot
    real, dimension(n1,n2,n3) :: f
    real, dimension(n1,n2)    :: fmean, ftmp

    integer :: i, j, k, ng
    integer :: nproc, irank, ierr

    ! Get communicator info
    call MPI_comm_size (icomm, nproc, ierr)
    call MPI_comm_rank (icomm, irank, ierr)

    ! Sum over each processor
    ftmp = 0.d0
    do j=1,n2
    do i=1,n1
    do k=1,n3
        ftmp(i,j) = ftmp(i,j) + f(i,j,k)
    enddo
    enddo
    enddo

    ! Sum over all processors
    call MPI_allreduce(ftmp, fmean, n1*n2, MPI_REAL8, MPI_SUM, icomm, ierr)
    call MPI_allreduce(n3, ng, 1, MPI_integer, MPI_SUM, icomm, ierr)

    fmean = fmean/dble(ng)
return
end subroutine find_mean


