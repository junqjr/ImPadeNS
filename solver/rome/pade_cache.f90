!> @file pade_cache.f90
!! @brief Cache of LU factors and batching parameters for the distributed x-direction compact solves (optimized branch).
!! @see disc_solvers

!=======================================================================
! Caches for the distributed compact (Pade) solvers.
!
! The LHS matrices of the Pade interpolation/derivative schemes do not
! change from one call to the next when the grid has no hole points.
! The legacy code nevertheless recomputed, at every call:
!   - the global system size ng with an MPI_allreduce;
!   - the LU factorisation of the LHS with MPI_triDiagonalLU, which
!     contains an MPI_allgather.
! This module computes each of them once and reuses the result.
!
! Cache keys are chosen so that hits and misses are identical on all
! ranks of a communicator (all ranks follow the same call sequence),
! which keeps the collectives inside MPI_triDiagonalLU matched.
!
! It also holds the batching parameter used by the x-direction wrappers
! in xops.mpi.f90.
!=======================================================================
!> @brief LU cache and x-batching parameters of the optimized branch.
!! @see disc_solvers
module padecache_mod

    implicit none
    private

    ! Maximum number of elements (lot*(n+10)) handled per batched call of
    ! the x-direction Pade wrappers. Larger batches mean fewer MPI messages
    ! but larger work arrays in MPI_pade_* (several arrays of this size):
    ! once they no longer fit in cache the arithmetic slows down. The best
    ! value depends on px, the interconnect and the cache size; 65536
    ! elements (512 kB per array) is a conservative default. It can be
    ! changed at run time with the environment variable
    ! IMPADENS_XBATCH_ELEMS (e.g. 32768, 131072, 1048576).
    integer, public :: xbatch_max_elems = 65536
    logical, save   :: xbatch_env_read = .false.

    ! Operation codes used as part of the LU cache key
    integer, parameter, public :: PADE_INT_L = 1, PADE_INT_R = 2
    integer, parameter, public :: PADE_DER_L = 3, PADE_DER_R = 4
    integer, parameter, public :: PADE_DER4C = 5
    integer, parameter, public :: PADE_ZINT = 6, PADE_ZDER = 7   ! z direction (periodic)

    type lu_entry
        integer           :: op = 0, n = 0, icomm = 0, ng = 0
        logical           :: periodic = .false.
        real, allocatable :: ain(:), bin(:), cin(:)        ! LHS before factorisation
        real, allocatable :: a(:), b(:), c(:), s1(:), s2(:) ! factorised LHS
        real, allocatable :: rbuf(:)
    end type lu_entry

    type ng_entry
        integer :: n = 0, icomm = 0, ng = 0
    end type ng_entry

    integer, parameter :: maxent = 64
    type(lu_entry), save :: lucache(maxent)
    type(ng_entry), save :: ngcache(maxent)
    integer, save        :: nlu = 0, nng = 0

    public :: pade_ng, cached_triDiagonalLU, cached_triPeriodicLU, pade_xbatch

contains

    !-------------------------------------------------------------------
    ! Number of k-planes to process per batched x-direction call
    integer function pade_xbatch(n1, n2, n3)
        integer, intent(in) :: n1, n2, n3
        character(len=32)   :: val
        integer             :: ln, st, nb
        if (.not. xbatch_env_read) then
            xbatch_env_read = .true.
            call get_environment_variable('IMPADENS_XBATCH_ELEMS', val, ln, st)
            if (st == 0 .and. ln > 0) then
                read(val, *, iostat=st) nb
                if (st == 0 .and. nb > 0) xbatch_max_elems = nb
            endif
            ! All ranks of an x-communicator must use the same batch size (the
            ! reduced systems are exchanged with MPI_Alltoall over lot): agree
            ! on one value. The first call happens on all ranks (initialize).
            call xbatch_agree()
        endif
        pade_xbatch = xbatch_max_elems / max(1, n2*(n1+10))
        pade_xbatch = max(1, min(n3, pade_xbatch))
    end function pade_xbatch

    !-------------------------------------------------------------------
    subroutine xbatch_agree()
        include "mpif.h"
        integer :: nb, ierr
        call MPI_allreduce(xbatch_max_elems, nb, 1, MPI_integer, MPI_MIN, MPI_COMM_WORLD, ierr)
        xbatch_max_elems = nb
    end subroutine xbatch_agree

    !-------------------------------------------------------------------
    ! Global size of the distributed system (sum of n over icomm)
    integer function pade_ng(n, icomm)
        include "mpif.h"
        integer, intent(in) :: n, icomm
        integer :: i, ierr, ng

        do i = 1, nng
            if (ngcache(i)%n == n .and. ngcache(i)%icomm == icomm) then
                pade_ng = ngcache(i)%ng
                return
            endif
        enddo

        call MPI_allreduce(n, ng, 1, MPI_integer, MPI_SUM, icomm, ierr)

        if (nng < maxent) then
            nng = nng + 1
            ngcache(nng)%n     = n
            ngcache(nng)%icomm = icomm
            ngcache(nng)%ng    = ng
        endif
        pade_ng = ng
    end function pade_ng

    !-------------------------------------------------------------------
    ! Look up an LU entry. Returns its index, or 0 if absent.
    integer function lu_find(op, n, icomm, periodic)
        integer, intent(in) :: op, n, icomm
        logical, intent(in) :: periodic
        integer :: i
        lu_find = 0
        do i = 1, nlu
            if (lucache(i)%op == op .and. lucache(i)%n == n .and. &
                lucache(i)%icomm == icomm .and. (lucache(i)%periodic .eqv. periodic)) then
                lu_find = i
                return
            endif
        enddo
    end function lu_find

    !-------------------------------------------------------------------
    ! Guard: the cached factorisation must correspond to the same LHS.
    subroutine lu_check(e, a, b, c, n)
        type(lu_entry), intent(in) :: e
        integer, intent(in)        :: n
        real, intent(in)           :: a(n), b(n), c(n)
        if (any(e%ain /= a) .or. any(e%bin /= b) .or. any(e%cin /= c)) then
            write(*,*) ' padecache_mod: LHS changed for cached op ', e%op, ' n = ', n
            stop 'padecache_mod: inconsistent Pade LU cache'
        endif
    end subroutine lu_check

    !-------------------------------------------------------------------
    ! Drop-in replacement for MPI_triDiagonalLU with caching
    subroutine cached_triDiagonalLU(op, a, b, c, s1, s2, rbuf, n, ng, icomm)
        integer, intent(in) :: op, n, ng, icomm
        real                :: a(n), b(n), c(n), s1(n), s2(n), rbuf(5*ng)
        integer             :: ie

        ie = lu_find(op, n, icomm, .false.)
        if (ie > 0) then
            call lu_check(lucache(ie), a, b, c, n)
            a  = lucache(ie)%a
            b  = lucache(ie)%b
            c  = lucache(ie)%c
            s1 = lucache(ie)%s1
            s2 = lucache(ie)%s2
            rbuf(1:5*ng) = lucache(ie)%rbuf(1:5*ng)
            return
        endif

        if (nlu >= maxent) then
            call MPI_triDiagonalLU(a, b, c, s1, s2, rbuf, n, ng, icomm)
            return
        endif

        nlu = nlu + 1
        associate (e => lucache(nlu))
            e%op = op; e%n = n; e%icomm = icomm; e%ng = ng; e%periodic = .false.
            allocate(e%ain(n), e%bin(n), e%cin(n))
            e%ain = a; e%bin = b; e%cin = c
            call MPI_triDiagonalLU(a, b, c, s1, s2, rbuf, n, ng, icomm)
            allocate(e%a(n), e%b(n), e%c(n), e%s1(n), e%s2(n), e%rbuf(5*ng))
            e%a = a; e%b = b; e%c = c; e%s1 = s1; e%s2 = s2
            e%rbuf = rbuf(1:5*ng)
        end associate
    end subroutine cached_triDiagonalLU

    !-------------------------------------------------------------------
    ! Drop-in replacement for MPI_triPeriodicLU with caching
    subroutine cached_triPeriodicLU(op, a, b, c, s1, s2, n, icomm)
        integer, intent(in) :: op, n, icomm
        real                :: a(n), b(n), c(n), s1(n), s2(n)
        integer             :: ie

        ie = lu_find(op, n, icomm, .true.)
        if (ie > 0) then
            call lu_check(lucache(ie), a, b, c, n)
            a  = lucache(ie)%a
            b  = lucache(ie)%b
            c  = lucache(ie)%c
            s1 = lucache(ie)%s1
            s2 = lucache(ie)%s2
            return
        endif

        if (nlu >= maxent) then
            call MPI_triPeriodicLU(a, b, c, s1, s2, n, icomm)
            return
        endif

        nlu = nlu + 1
        associate (e => lucache(nlu))
            e%op = op; e%n = n; e%icomm = icomm; e%ng = 0; e%periodic = .true.
            allocate(e%ain(n), e%bin(n), e%cin(n))
            e%ain = a; e%bin = b; e%cin = c
            call MPI_triPeriodicLU(a, b, c, s1, s2, n, icomm)
            allocate(e%a(n), e%b(n), e%c(n), e%s1(n), e%s2(n))
            e%a = a; e%b = b; e%c = c; e%s1 = s1; e%s2 = s2
        end associate
    end subroutine cached_triPeriodicLU

end module padecache_mod
