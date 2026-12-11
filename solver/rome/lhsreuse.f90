!> @file lhsreuse.f90
!! @brief Reuse of the implicit operator across the sub-iterations of a time step.

!=======================================================================
!> @brief Keeps the implicit operator of the first sub-iteration of a time
!! step for the following ones (frozen left-hand side).
!!
!! The BDF2 step (imp_341) does nimp sub-iterations; each one rebuilds the
!! implicit operator from the current state and factorizes it. With
!! IMPADENS_LHS_REUSE=1 the operator is built and factorized only in the first
!! sub-iteration, from the state at the start of the step; the following
!! sub-iterations reuse it with their new right-hand side and boundary
!! residuals. Reused:
!!  - the state that defines the operator (rho, c, contravariant velocities,
!!    q2), used by the eigenvector transforms and the x and z sweeps;
!!  - the assembled and factorized block-pentadiagonal y matrices (with the
!!    wall-condition rows), 125 numbers per grid point.
!! Recomputed every sub-iteration: the right-hand side, the wall and inflow
!! boundary residuals (current state).
!!
!! The results differ from those of the default solver (the sub-iterations
!! converge to the same solution of the implicit step, but with a fixed
!! number of sub-iterations the iterates differ), so this is opt-in.
!!
!! IMPADENS_LHS_REUSE:
!!  0 (default): rebuild and factorize every sub-iteration, as legacy;
!!  1: reuse in sub-iterations 2..nimp;
!!  2: test mode: same storage and split factorization/solve as 1, but
!!     rebuilt every sub-iteration; bitwise identical to 0.
!! Memory: about (125 + 6) x 8 bytes per grid point, per grid block.
module lhsreuse_mod
    implicit none
    private

    integer, save, public :: lhs_mode = -1          !< 0, 1 or 2 (see above); -1: not read yet
    logical, save, public :: lhs_reuse_now = .false. !< set by imp_341: reuse in this sub-iteration
    integer, save, public :: lhs_ig = 1             !< grid block being solved (set by implicitsolve)

    type, public :: lhs_store_t
        real, allocatable :: rho(:,:,:), c(:,:,:), q2(:,:,:), vcont(:,:,:,:)
        real, allocatable :: pmat(:,:)    ! (chunk size, chunk): factorized y matrices
        integer           :: nchunk = 0, nper = 0
    end type
    type(lhs_store_t), allocatable, save, public :: lhs_st(:)

    public :: lhs_reuse_mode, lhs_grid, subiter_log

contains

    !> Value of IMPADENS_LHS_REUSE (read once).
    integer function lhs_reuse_mode()
        character(len=16) :: val
        integer           :: ln, st, v
        if (lhs_mode < 0) then
            lhs_mode = 0
            call get_environment_variable('IMPADENS_LHS_REUSE', val, ln, st)
            if (st == 0 .and. ln > 0) then
                read(val, *, iostat=st) v
                if (st == 0 .and. v >= 0 .and. v <= 2) lhs_mode = v
            endif
        endif
        lhs_reuse_mode = lhs_mode
    end function lhs_reuse_mode

    !> Makes sure that the store of grid block ig exists.
    subroutine lhs_grid(ig)
        integer, intent(in) :: ig
        type(lhs_store_t), allocatable :: tmp(:)
        integer :: n
        if (.not. allocated(lhs_st)) allocate(lhs_st(max(ig, 1)))
        n = size(lhs_st)
        if (ig > n) then
            allocate(tmp(ig))
            tmp(1:n) = lhs_st
            call move_alloc(tmp, lhs_st)
        endif
    end subroutine lhs_grid

    !> True if IMPADENS_SUBITER_LOG=1 (read once): imp_341 then logs max|dq|
    !! of every sub-iteration (log_subiter in timestep.f90).
    logical function subiter_log()
        integer, save     :: on = -1
        character(len=8)  :: val
        integer           :: ln, st
        if (on < 0) then
            on = 0
            call get_environment_variable('IMPADENS_SUBITER_LOG', val, ln, st)
            if (st == 0 .and. ln > 0) then
                if (val(1:1) == '1') on = 1
            endif
        endif
        subiter_log = on == 1
    end function subiter_log

end module lhsreuse_mod
