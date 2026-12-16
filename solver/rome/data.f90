!> @file data.f90
!! @brief Global modules: constants, run parameters, grid / flow / LAD / boundary derived types.
!! @see nav_data


!=======================================================================
! Declare all global variables in this file.
!=======================================================================

!=======================================================================
!> @brief Numerical constants and sponge parameters (Asp, Nsp).
module constants_mod
! --------------------------------------------------------------------

     real, parameter :: zero=0.d0, half=0.5d0, one=1.0d0, two=2.0d0
     real, parameter :: pi=3.141592653589793238462643d0 
     real, parameter :: tol = 1E-14
     integer :: Nsp !  sponge power coefficient
     real :: Asp   ! sponge amplitude coefficient

end module

!=======================================================================
!> @brief Switches and constants of the physical / numerical models (LAD, SGS, body force).
module models_mod
! --------------------------------------------------------------------

   logical :: useSGSModel  ! Subgrid scale model switch
   logical :: useArtVis_mu ! Artificial shear viscosity for shock capturing
   logical :: useArtVis_b  ! Artificial bulk viscosity for shock capturing
   logical :: useArtCond   ! Artificial thermal conductivity
   logical :: usebodyforce  ! Body force switch
   logical :: useSlurm ! Running in a slurm environment

   real :: Cmu_art ! Coefficient for artificial shear viscosity
   real :: Cb_art  ! Coefficient for artificial bulk viscosity
   real :: Ck_art  ! Coefficient for artificial conductivity

end module models_mod

!=======================================================================
!> @brief Equation mode (Navier-Stokes / Euler) and wall thermal condition (wallBC, set by wallbc.inp).
module runmode_mod
! --------------------------------------------------------------------

     !character(len=*), parameter :: eqn_mode = 'Euler'
     character(len=*), parameter :: eqn_mode = 'NavierStokes'
     ! Wall thermal condition: 'isothermal' (default) or 'adiabatic'.
     ! Can be set at run time with a file wallbc.inp containing the word.
     character(len=16) :: wallBC = 'isothermal'
     !character(len=*), parameter :: wallBC = 'adiabatic'

end module runmode_mod

!=======================================================================
!> @brief Reference values and non-dimensional parameters: Re (acoustic), Pr, Ma, gamma, Sutherland constant, time, dt.
!! @see form_nondim
module refsandpar_mod
! --------------------------------------------------------------------
! Reference parameters in the flow  - Re, Pr etc.
! --------------------------------------------------------------------

     real :: pref, rhoref, Tref, muref, Twall, mu_const

     real :: Lx, Ly, Lz

     real :: Re, Pr
     real :: Reinv, Prinv, RePrinv
     real :: Ma
     real :: gamma
     
     real :: time
     real :: dt
     real :: const_mu

end module


!=======================================================================
!> @brief Run control: iteration counters, output and restart frequencies, CFL bookkeeping.
module control_mod
! --------------------------------------------------------------------
!  Main run controlling parameters. 
! --------------------------------------------------------------------

     integer              :: num_iter, frestart, nrestart, fresult, istartstore
     integer              :: iter_start, iter_stop, iteration

     real    :: fresultOut
     real    :: fresult2DOut
     real    :: sim_time_input, sim_time
     real    :: lastOutTime
     real    :: lastOutTime2D
     real    :: total_simulation_time
     logical :: writeFunc = .true.   ! write func*.cgns files (optional last line of parameters.inp)
     integer :: index_qout
     integer :: index_qout2D


     ! CFL-based timestep:
     real              :: fact_CFL
     real, allocatable :: cflMax(:), cflDiff_mu(:), cflDiff_b(:), cflDiff_k(:), cflConv(:), cflMax_g(:)
     real, allocatable :: cflDiff_mu_g(:), cflDiff_b_g(:),  cflDiff_k_g(:), cflConv_g(:)
     real, allocatable :: dtMax(:), dtDiff_mu(:), dtDiff_b(:), dtDiff_k(:), dtConv(:), dtMax_g(:)
     real, allocatable :: dtDiff_mu_g(:), dtDiff_b_g(:), dtDiff_k_g(:), dtConv_g(:)
     logical           :: reduce_dt ! True if there exist outputs ahead
     integer           :: count_step ! To avoid keep reducing dt when reduced_dt is True
     real              :: reduced_dt ! Frozen timestep B4 writing outputs

end module

!=======================================================================
!> @brief Time-integration parameters: RK coefficients, number of implicit sub-iterations (nimp), filter coefficient, nFiltImp.
module RKpars_mod

    integer, parameter :: nrk=3, nimp=3
    real, dimension(3) :: RKCNbeta, RKCNgamma, RKCNzeta, dtfac
    character*11       :: resfile
    
    !real, parameter   :: filter_coeff = 0.45d0 !XXX
    real  :: filter_coeff
    integer  :: nFiltImp

    
end module RKpars_mod

!=======================================================================

!=======================================================================
!> @brief File units and restart / output indices.
module filemanager_mod
! --------------------------------------------------------------------
! Variables for file management.
! --------------------------------------------------------------------

    save
    integer :: iures, iurst, iuprb, iusgs, iufun
    integer :: irst

    integer  :: resindex, rstindex, visindex
    integer  :: write_precision

    ! Set the following parameter to 4 for single precision 
    ! solution output. Set to 8 for double precision.
    integer, parameter :: wp = 8

end module filemanager_mod



!=======================================================================
!> @brief Process grid (px, pz), local sizes Nxp, Nyp, Nzp, rank.
module mpidefs_mod
! --------------------------------------------------------------------
!  MPI parameters like number of processors (px,py,pz) and number of
!  grid points in each processor (Nxp,Nyp,Nzp). Note that the total
!  number of processors numprocs=px*py*pz
!
!  (px,py,pz)    = Number of processors in x, y, and z directions
!                  (py=1)
!  (Nxp,Nyp,Nzp) = Number of grid points in x, y, and z directions
!                  in the local processor
!  numprocs      = Total number of processors (obtained from the -np
!                  flag in mpirun).  This must equal px*py*pz
!  myrank        = Rank of local processor
! --------------------------------------------------------------------

     use control_mod
     include 'mpif.h'

     save
     integer              :: px, py, pz
     integer, allocatable :: Nxp(:), Nyp(:), Nzp(:)

     integer              :: Nxp_max, Nyp_max, Nzp_max

     integer              :: myrank, numprocs
     integer              :: my_row, my_col

     integer              :: ierr, status(MPI_STATUS_SIZE)

end module mpidefs_mod


!=======================================================================
!> @brief Type grid (coordinates, metrics, Christoffel symbols, labels, tscheme) and the array grids(ig).
!! @see grid, form_metrics
module griddefs_mod
! --------------------------------------------------------------------
! Variables realted to the grid are stored here.
!
!  xu      = x coordinate at the u nodes
!  xr      = x coordinate at the rho nodes
!  yv      = y coordinate at the v nodes
!  yr      = y coordinate at the rho nodes
!  zw      = z coordinate at the w nodes
!  zr      = z coordinate at the rho nodes
!
!  Ifirst  = x-index (in the global ordering) of the first node
!            (leftmost in the x-direction) 
!  Ilast   = x-index (in the global ordering) of the last node
!            (rightmost in the x-direction) 
!  Kfirst  = z-index (in the global ordering) of the first node
!            (leftmost in the z-direction) 
!  Klast   = z-index (in the global ordering) of the last node
!            (rightmost in the z-direction) 
!
!   Define the metrics (g^ij, g_ij), Jacobian (\sqrt{g}) and
!   the Christoffel symbol of the second kind
! --------------------------------------------------------------------

    use mpidefs_mod


    integer :: ngrid
    integer :: Nx_max, Ny_max, Nz_max

    
    type grid 
         integer                       :: nx, ny, nz

         integer                       :: Ifirst, Ilast, Kfirst, Klast

         real, allocatable             :: xr(:,:), xu(:,:), xv(:,:)
         real, allocatable             :: yr(:,:), yu(:,:), yv(:,:)
         real, allocatable             :: zr(:), zw(:)

         real, allocatable             :: xgu(:,:), xgr(:,:)
         real, allocatable             :: ygv(:,:), ygr(:,:)
         real, allocatable             :: zgw(:), zgr(:)

         integer, allocatable          :: iblankg(:,:)
         integer, allocatable          :: grid_labels(:,:,:), flow_labels(:,:,:)
         character(len=1)              :: grid_pnflags(2), flow_pnflags(2)

         real             :: ds(3), dsmin(3)

         real, allocatable             :: dydx(:,:,:)
         real, allocatable             :: g11(:,:,:),  g22(:,:,:),  g12(:,:,:)
         real, allocatable             :: g_11(:,:,:), g_22(:,:,:), g_12(:,:,:)
         real              :: g33, g_33

         real, allocatable             :: Jac(:,:,:)

         real, allocatable             :: c111(:,:,:), c112(:,:,:), c122(:,:,:)
         real, allocatable             :: c211(:,:,:), c212(:,:,:), c222(:,:,:)

         real, allocatable             :: delta_sgs(:,:)

         integer                       :: tscheme
         integer                       :: tfac

         real, allocatable    :: dcsi(:,:), deta(:,:), gridLen(:,:)
         real                 :: dzeta
         real, allocatable    :: dVol(:,:)

         real                 :: cfl

         logical                       :: haveHolePoints
    end type grid

    type(grid), allocatable, dimension(:), save :: grids

end module griddefs_mod


!=======================================================================
!> @brief Type flow (qvec, BDF2 history dqnm1, sponge reference qref, SGS fields) and the array flowvars(ig).
!! @see form_vars
module conservedvars_mod
! --------------------------------------------------------------------
! The conserved flow variables.
! --------------------------------------------------------------------

     use griddefs_mod

     type flow
          real, allocatable :: qvec(:,:,:,:), dqnm1(:,:,:,:), qref(:,:,:,:)
          real, allocatable :: musgs(:,:,:,:), ccipr(:,:,:,:)
     end type flow

     type(flow), allocatable, dimension(:), save :: flowvars

end module conservedvars_mod


!=======================================================================
!> @brief Type shocks (LAD coefficients and sensors, grid steps) and the array shockvars(ig).
!! @see form_lad
module artificialProps_mod
! --------------------------------------------------------------------
! Artificial fluid properties used for shock capturing etc.
! --------------------------------------------------------------------

      use griddefs_mod

      type shocks
           real, allocatable :: muArt_s(:,:,:), muArt_b(:,:,:), kArt(:,:,:), ducros(:,:,:), shear_sensor(:,:,:)
           real, allocatable :: delta(:,:,:,:)
           real              :: deltaZ
      end type shocks

      type(shocks), allocatable, dimension(:), save :: shockvars

end module artificialProps_mod


!=======================================================================
!> @brief Type boundary (BC codes, boundary states, sponge extents) and the array inoutbdry(ig).
!! @see bcs
module bcs_mod
! --------------------------------------------------------------------
! Mean flow quantities that are prescribed at the boundaries
!   *bc = 0    ==>  No-slip condition for velocities 
!   *bc = 100  ==>  Inflow/Outflow (Riemann Invariants)
!   *bc = 200  ==>  Inflow (Supersonic)
!   *bc = 300  ==>  Outflow (Poinsot and Lele)
!   *bc = -200 ==> Periodic
!   *bc = 400  ==> Outlow (Supersonic) 
!
! j*sponge = 0/1 indicates whether sponge is to be applied
! j*beg and j*end indicate the beginning and end of sponge
! respectively (the weakest and the strongest location).
! --------------------------------------------------------------------

     type boundary
          integer :: xbc(2), ybc(2)

          real, allocatable    :: u_x0(:,:,:), u_xN(:,:,:)
          real, allocatable    :: u_y0(:,:,:), u_yN(:,:,:)
          real, allocatable    :: x0du_old(:,:,:), xNdu_old(:,:,:)

          real, allocatable    :: pder_x(:,:,:), pder_y(:,:,:)

          integer              :: xsponge, ysponge

          integer :: i0sponge, iNsponge
          integer :: i0beg, i0end
          integer :: iNbeg, iNend

          integer :: j0sponge, jNsponge
          integer :: j0beg, j0end
          integer :: jNbeg, jNend
     end type boundary

     type(boundary), allocatable, dimension(:), save :: inoutbdry

     
end module bcs_mod


!=======================================================================
!> @brief Parameters of the inflow disturbances.
module inflowpars_mod
! --------------------------------------------------------------------
! Parameters for specifying inflow turbulence.
! --------------------------------------------------------------------

     save
     logical :: changed, chFST
     integer :: nf_inflow, if_inflow
     real    :: Lx_inflow, Ly_inflow

end module inflowpars_mod

!=======================================================================
!> @brief Coefficients of the compact midpoint interpolation.
!! @see disc_int
module intcoeffs_mod
! --------------------------------------------------------------------
! Coefficients for interpolation (midpoint).
! --------------------------------------------------------------------

    save
    real :: alfa_int, p_int, q_int
    real :: alfahalfR, ahalfR, bhalfR, chalfR, dhalfR, ehalfR 
    real :: alfa3halfR, q3halfR, p3halfR
    real :: alfazeroL, azeroL, bzeroL, czeroL, dzeroL, ezeroL
    real :: alfaoneL, poneL, qoneL

end module intcoeffs_mod


!=======================================================================
!> @brief Coefficients of the compact first and fourth derivatives.
!! @see disc_der
module dercoeffs_mod
! --------------------------------------------------------------------
! Coefficients for derivative (pade).
! --------------------------------------------------------------------

    save
    real :: alfa_intd, p_intd, q_intd
    real :: alfahalfRd, ahalfRd, bhalfRd, chalfRd, dhalfRd, ehalfRd
    real :: alfa3halfRd, q3halfRd, p3halfRd
    real :: alfazeroLd, azeroLd, bzeroLd, czeroLd, dzeroLd, ezeroLd
    real :: alfaoneLd, poneLd, qoneLd
    real :: alfatwoLd, ptwoLd, qtwoLd
    real :: alfa4c, pder4c, qder4c
    real :: a4c1, b4c1, c4c1, d4c1, e4c1, f4c1
    real :: a4c2, b4c2, c4c2, d4c2, e4c2, f4c2

end module dercoeffs_mod


!=======================================================================
module probedijk_mod
! --------------------------------------------------------------------
! Parameters for flow probes.
! --------------------------------------------------------------------

    save
    integer :: dip, djp, dkp

end module probedijk_mod


!=======================================================================
!> @brief Hermite / Lagrange interpolation settings and stencils.
!! @see ov_hermite
module interpcoeffs_mod
! --------------------------------------------------------------------
! Parameters required to perform Hermite interpoltion
! --------------------------------------------------------------------

    Integer :: interp_type=2 ! flag for type of interpolation
    Integer :: int_order=4 ! order of the interpolating polynomials
    Integer :: IM  ! # points in the interpolation node stencil
    Integer, Parameter :: IMMAX = 21 ! max # node points
    Integer, Dimension(IMMAX,2) :: istenc, jstenc ! index offsets of
                                                  ! the node pts.

end module interpcoeffs_mod


!=======================================================================
!> @brief Type interp (donors, interpolation coordinates, communication lists) and the array interpinfo(ig).
!! @see overset
module interp_mod
! --------------------------------------------------------------------
! Donor information for interpolation.
! --------------------------------------------------------------------

     use interpcoeffs_mod

     logical :: initializeInterface = .true.

     type interp
          integer :: sendtot, recvtot
          integer, allocatable :: donor(:,:,:), sendcount(:), recvcount(:)
          integer, allocatable :: sendstart(:), recvstart(:)
          real, allocatable :: interpCoords(:,:,:)
          real, allocatable :: q(:,:,:,:), dqdx(:,:,:,:), dqdy(:,:,:,:)
          real, allocatable :: gq(:,:,:,:), gdqdx(:,:,:,:), gdqdy(:,:,:,:)
     end type interp

     type(interp), allocatable, dimension(:), save :: interpinfo


end module interp_mod


!=======================================================================
!> @brief Coefficients of the Gaussian filter.
!! @see disc_gauss
module gaussfilt_mod
! --------------------------------------------------------------------
! Coefficients for Gaussian filter
! --------------------------------------------------------------------

     save
     real :: ag, bg, cg, dg, eg

end module gaussfilt_mod


module suctionBlowing_mod

     !real, parameter :: tblow = 0.12d0, tperiod= 0.15d0, tramp = 0.075d0
     real, parameter :: xstartsuct = 0.22d0, xendsuct = 0.27d0 !, xlaminar = 0.40d0
     real, parameter :: xstartblow = 0.10d0, xendblow = 0.15d0
     real, parameter :: zstart = 0.01d0, zend = 0.07d0 !,zstartlaminar = 0.01d0, zendlaminar = 0.09d0
     real, parameter :: amplitude = 0.03d0 !,amplitudelaminar = 0.03d0

!     real, parameter :: tblow = 0.12d0, tperiod= 0.15d0, tramp = 0.075d0
!     real, parameter :: xstartsuct = 0.35d0, xendsuct = 0.374d0
!     real, parameter :: xstartblow = 0.376d0, xendblow = 0.40d0
!     real, parameter :: zstart = 0.01d0, zend = 0.06d0
!     real, parameter :: amplitude = 0.03d0
      real, allocatable    :: sbDistFuncLocalStream(:), sbDistFuncLocalSpan(:)   

     real, allocatable :: sine_piece(:), cosine_piece(:)

end module suctionBlowing_mod
