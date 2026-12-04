!> @file parallelio.f90
!! @brief Helpers for parallel I/O (buffers, byte swapping).


!====================================================================
module parallelio_mod
! -------------------------------------------------------------------


      use mpidefs_mod

      integer :: mpi_info
      integer :: mpi_real_wp
      integer (kind=MPI_OFFSET_KIND) :: offset, myoffset

      logical :: do_byteswap, fileExists

end module parallelio_mod



!====================================================================
subroutine parallelio_init()
! -------------------------------------------------------------------
! Set parallel I/O hints and other variables.
! -------------------------------------------------------------------

      use filemanager_mod
      use mpidefs_mod
      use parallelio_mod
      implicit none

      call MPI_INFO_CREATE(mpi_info,ierr)

      ! MPI I/O hints

      ! panfs
      !call MPI_INFO_SET(mpi_info,"panfs_concurrent_write","1",ierr)

      ! lustre 
      !call MPI_INFO_SET(mpi_info,"romio_ds_write","disable",ierr)

      ! ufs
      mpi_info = MPI_INFO_NULL
 

      ! Set do_byteswap to true if you want to change default endianness
      ! of the output (usually on little endian systems)
      do_byteswap = .true.
      !do_byteswap = .false.


      ! Set solution precision
      if(wp == 4) then
         mpi_real_wp = mpi_real4
      elseif(wp == 8) then
         mpi_real_wp = mpi_real8
      else
         stop ' Error: Unknown output precision specified.'
      endif

return
end subroutine parallelio_init



!===========================================================
subroutine byteswap(n, blockSize, buffer)
! ----------------------------------------------------------
! This subroutine performs byte swapping on a given buffer
! for unformatted data portability between big and little
! endian systems.
!
! The buffer contains n blocks of data of size blockSize 
! each. The input buffer is overwritten by the swapped 
! buffer.
! 
! R. Bhaskaran, April 8th, 2008
! ----------------------------------------------------------

      implicit none

      ! Procedure variables
      integer :: n, blockSize
      character, dimension(n*blockSize) :: buffer

      ! Local variables
      integer :: i, j, k1, k2
      character :: tmp

      ! Loop over the n blocks and byte swap each one of them
      do j = 1, n

         do i = 1, blockSize/2

            k1 = (j-1)*blockSize + i
            k2 =     j*blockSize - i + 1

            ! Swap bytes
            tmp = buffer(k1)
            buffer(k1) = buffer(k2)
            buffer(k2) = tmp

         enddo

       enddo


return
end subroutine byteswap



!===========================================================
subroutine copytoBuffer(n, var, buffer)
! ------------------------------------------------------------
! This subroutine copies n number of bytes from var to buffer.
! This is useful for copying bytes from an integer, say
! on to a character array.
!
! R. Bhaskaran
! April 8th, 2008
! ------------------------------------------------------------

     implicit none

     ! Procedure variables
     integer :: n
     character(len=*) :: var, buffer

     buffer(1:n) = var(1:n)

return
end subroutine copytoBuffer


