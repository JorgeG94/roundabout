!! Cascade shear adjustment: shear-driven interior mixing with fixed work per column.
module rdb_ocean_shear_adjust
   !! Interior shear mixing that brings every layer interface back to a marginal Richardson number
   !! `ri_m` within one step, no faster than a turbulent growth rate allows. The physical basis is
   !! that of Jackson, Hallberg & Legg (2008), J. Phys. Oceanogr. 38, 1033-1053: mixing starts below
   !! a critical Ri, grows with the shear `S`, and stops where the flow is marginal again.
   !!
   !! The column is solved once on each of a fixed list of grids, coarse to fine: groups of
   !! `coarsest_factor`, ..., 4, 2, 1, 1 layers merged from the bed. Each grid starts from the
   !! diffusivity of the grid before it, projects the start-of-step column with it over the whole
   !! step, and resets the diffusivity at every interface to the one that would bring that interface
   !! to `ri_m` (`sa_adjust`), at most `c_r S l**2` with `l` the thickness of the mixed layer, less near walls.
   !! The coarse grids carry the mixing across thick unstable layers, which one pass over thin
   !! layers cannot. There is no convergence loop and no state kept between steps. Vanished layers
   !! (`sa_column_kernel`) and those out of the mixing's reach (`sa_find_unstable`) are left out.
   !!
   !! Options, all off by default: `bulk_length` lets `l` grow to the thickness the layer will
   !! have at `ri_m`, for grids that resolve it with one interface (`sa_adjust`); `cap_start_shear`
   !! keeps `S` from falling below its value at the start of the step, for steps as long as the time
   !! over which the shear is forced (`sa_adjust`); `spread` carries the result past the edges of the
   !! mixing layers as their turbulence would (`sa_spread`), and with it `spread_energy` solves once for
   !! the energy of that turbulence (`sa_solve_energy`).
   !!
   !! Opt-in alternative to kappa-shear (`[ocean.shear_adjust]`; the two exclude each other), same
   !! seam: `shear_adjust_compute` at thermo cadence fills `kd_int`, `shear_adjust_merge_into_kv_kt`
   !! adds it to `kt` and `kv` (turbulent Prandtl number 1) every stage. Tracer points only.
   !! `kd_int(:,:,k)` is the bottom interface of layer `k`: bed (`1`) and surface (`nz+1`) are 0.
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, GRAVITY, H_VANISHED
#else
   use rdb_constants, only: WS_LANES, wp, GRAVITY, H_VANISHED
#endif
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, column_pool_ensure, column_pool_reserve
   ! For the module-local `rdb_eos_specvol_derivs.inc` copy called in the column solve.
   use rdb_eos, only: eos_t, ALP000, ALP001, ALP002, ALP003, ALP010, ALP011, ALP012, ALP020, &
                      ALP021, ALP030, ALP031, ALP040, ALP050, ALP100, ALP101, ALP102, ALP110, &
                      ALP111, ALP120, ALP121, ALP130, ALP140, ALP200, ALP201, ALP210, ALP211, &
                      ALP220, ALP230, ALP300, ALP301, ALP310, ALP320, ALP400, ALP410, ALP500, &
                      BET000, BET001, BET002, BET003, BET010, BET011, BET012, BET020, BET021, &
                      BET030, BET031, BET040, BET050, BET100, BET101, BET102, BET110, BET111, &
                      BET120, BET121, BET130, BET140, BET200, BET201, BET210, BET211, BET220, &
                      BET230, BET300, BET301, BET310, BET320, BET400, BET410, BET500, &
                      EOS_VARIANT_ROQUET_RHO, EOS_VARIANT_ROQUET_SPV, EOS_VARIANT_WRIGHT_97, &
                      RALP000, RALP001, RALP002, RALP003, RALP010, RALP011, RALP012, RALP020, &
                      RALP021, RALP030, RALP031, RALP040, RALP050, RALP100, RALP101, RALP102, &
                      RALP110, RALP111, RALP120, RALP121, RALP130, RALP140, RALP200, RALP201, &
                      RALP210, RALP211, RALP220, RALP230, RALP300, RALP301, RALP310, RALP320, &
                      RALP400, RALP410, RALP500, RBET000, RBET001, RBET002, RBET003, RBET010, &
                      RBET011, RBET012, RBET020, RBET021, RBET030, RBET031, RBET040, RBET050, &
                      RBET100, RBET101, RBET102, RBET110, RBET111, RBET120, RBET121, RBET130, &
                      RBET140, RBET200, RBET201, RBET210, RBET211, RBET220, RBET230, RBET300, &
                      RBET301, RBET310, RBET320, RBET400, RBET410, RBET500, RHO000, RHO001, &
                      RHO002, RHO003, RHO010, RHO011, RHO012, RHO013, RHO020, RHO021, RHO022, &
                      RHO030, RHO031, RHO040, RHO041, RHO050, RHO060, RHO100, RHO101, RHO102, &
                      RHO103, RHO110, RHO111, RHO112, RHO120, RHO121, RHO130, RHO131, RHO140, &
                      RHO150, RHO200, RHO201, RHO202, RHO210, RHO211, RHO220, RHO221, RHO230, &
                      RHO240, RHO300, RHO301, RHO310, RHO311, RHO320, RHO330, RHO400, RHO401, &
                      RHO410, RHO420, RHO500, RHO510, RHO600, ROQ_R1_S0, ROQ_RDELTAS, ROQ_RHO_R00, &
                      ROQ_RHO_R01, ROQ_RHO_R02, ROQ_RHO_R03, ROQ_RHO_R04, ROQ_RHO_R05, &
                      ROQ_RHO_RDELTAS, ROQ_SR_FACTOR, ROQ_V00, ROQ_V01, ROQ_V02, ROQ_V03, ROQ_V04, &
                      ROQ_V05, SPV000, SPV001, SPV002, SPV003, SPV010, SPV011, SPV012, SPV013, &
                      SPV020, SPV021, SPV022, SPV030, SPV031, SPV040, SPV041, SPV050, SPV060, &
                      SPV100, SPV101, SPV102, SPV103, SPV110, SPV111, SPV112, SPV120, SPV121, &
                      SPV130, SPV131, SPV140, SPV150, SPV200, SPV201, SPV202, SPV210, SPV211, &
                      SPV220, SPV221, SPV230, SPV240, SPV300, SPV301, SPV310, SPV311, SPV320, &
                      SPV330, SPV400, SPV401, SPV410, SPV420, SPV500, SPV510, SPV600, TS_CONS_ABS, &
                      WRIGHT_A1, WRIGHT_A2, WRIGHT_B0, WRIGHT_B1, WRIGHT_B2, WRIGHT_B3, WRIGHT_B4, &
                      WRIGHT_B5, WRIGHT_C0, WRIGHT_C1, WRIGHT_C2, WRIGHT_C3, WRIGHT_C4, WRIGHT_C5
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_teos10_convert, only: CT_SFAC, CP0
   implicit none
   private

   public :: ocean_shear_adjust_t
   public :: shear_adjust_compute
   public :: shear_adjust_merge_into_kv_kt

#ifdef LFORTRAN_PASSING
   integer, parameter :: SA_WL = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape dummy bound
      !! inside a PURE call becomes an impure getter): the CPU value of `WS_LANES`.
#else
   integer, parameter :: SA_WL = WS_LANES
      !! Lane width of the column workspace (32 on GPU builds, 1 on CPU).
#endif
   integer, parameter :: SA_NWORK_CAP = merge(16384, 1024, SA_WL > 1)
      !! Most workers of the column kernel.
   integer, parameter :: SA_MIN_COARSE_LAYERS = 3
      !! A merged grid with fewer layers than this is skipped.

   real(wp), parameter :: SA_VON_KARMAN = 0.4_wp
      !! Von Karman constant: size of the eddies near bed or surface over their distance to it.

   ! Constants of `sa_spread`: the 2008 set of Jackson, Hallberg & Legg (2008), J. Phys. Oceanogr. 38,
   ! 1033-1053, as in the kappa-shear defaults (nondimensional).
   real(wp), parameter :: SA_C_N = 0.24_wp
      !! Decay of turbulent kinetic energy by stratification, `c_N N Q`.
   real(wp), parameter :: SA_C_S = 0.14_wp
      !! Decay of turbulent kinetic energy by shear, `c_S S Q`.
   real(wp), parameter :: SA_LAMBDA = 0.82_wp
      !! Ratio of the decay length to the buoyancy length `sqrt(Q)/N`.
   real(wp), parameter :: SA_Q_TINY = 1.0e-30_wp
      !! Guard against division by a zero energy (m^2/s^2).

   ! Column workspace slots of `ws(SA_WL, SA_NSLOT, nz + 1, nblk)`, a region of `rdb_column_pool`.
   ! Layer slots hold 1..nz, interface slots 1..nz+1, all bottom-up, `nz` the live layers only.
   ! -- the gathered start-of-step column
   integer, parameter :: S_H = 1
   integer, parameter :: S_U = 2
   integer, parameter :: S_V = 3
   integer, parameter :: S_T = 4
   integer, parameter :: S_S = 5
   integer, parameter :: S_BT = 6
   integer, parameter :: S_BS = 7
      !! Buoyancy derivatives `g rho0 dSV/dT`, `g rho0 dSV/dS` at its interfaces.
   ! -- the same on the current grid of the cascade
   integer, parameter :: S_HC = 8
   integer, parameter :: S_UC = 9
   integer, parameter :: S_VC = 10
   integer, parameter :: S_TC = 11
   integer, parameter :: S_SC = 12
   integer, parameter :: S_BTC = 13
   integer, parameter :: S_BSC = 14
   ! -- the projection of that column and its interface fields
   integer, parameter :: S_UP = 15
   integer, parameter :: S_VP = 16
   integer, parameter :: S_TP = 17
   integer, parameter :: S_SP = 18
   integer, parameter :: S_CP = 19
      !! Super-diagonal of the factored tridiagonal.
   integer, parameter :: S_K0 = 20
      !! Diffusivity a grid starts from.
   integer, parameter :: S_KD = 21
      !! Diffusivity a grid returns.
   integer, parameter :: S_RUN = 22
      !! Thickness of the mixed run an interface belongs to (0 outside).
   integer, parameter :: S_S2 = 23
   integer, parameter :: S_N2 = 24
   integer, parameter :: SA_NSLOT = 24
      !! Number of workspace slots.
   ! -- `bulk_length`: the projection is done with its super-diagonal when the gradients are formed
   integer, parameter :: S_LB = S_CP
      !! Bulk length of the run an interface belongs to.
   ! -- `spread`: the slots of the last grid of the cascade, which is finished
   integer, parameter :: S_DIST = S_HC
      !! Distance to the nearer of bed and surface.
   integer, parameter :: S_NF = S_UC
      !! Buoyancy frequency of the start-of-step column.
   integer, parameter :: S_Q = S_VC
      !! Turbulent kinetic energy at its source.
   integer, parameter :: S_QUP = S_TC
      !! The same, carried down, then carried both ways; with `spread_energy` in the end the solved one.
   integer, parameter :: S_LAM2 = S_SC
      !! Square of the decay length.
   integer, parameter :: S_KSRC = S_K0
      !! Diffusivity before the spreading, kept for the second one of `spread_energy`.

   type :: ocean_shear_adjust_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: enable = .false.
         !! Master switch. Default off.
      real(wp) :: ri_m = 0.25_wp
         !! Marginal Richardson number the mixing restores (nondimensional, > 0).
      real(wp) :: c_r = 0.089_wp
         !! Growth-rate constant of the diffusivity cap `c_r S l**2` (nondimensional, > 0).
      integer :: coarsest_factor = 8
         !! Layers merged on the coarsest grid: a power of two >= 1 (1: the full column, twice).
      logical :: bulk_length = .false.
         !! Let `l` of the cap grow to the bulk length of the layer being mixed.
      logical :: cap_start_shear = .false.
         !! Take `S` of the cap no smaller than the shear at the start of the step.
      logical :: spread = .false.
         !! Spread the diffusivity past the edges of the mixing layers.
      logical :: spread_energy = .false.
         !! Solve once for the turbulent kinetic energy of the spread diffusivity, and spread with that.
      real(wp) :: c_q = 1.0_wp
         !! Factor on the turbulent kinetic energy `spread` takes from the diffusivity (>= 0).
      type(eos_t) :: eos
         !! Value copy of the run's equation of state, set at configure.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).
      real(wp), allocatable :: kd_int(:, :, :)
         !! Diffusivity at interfaces (m^2/s), `(nx, ny, nz+1)`, bottom-up; 0 at bed and surface.
         !! Refreshed at thermo cadence and merged every stage, so it is restart state.
      integer :: nwork = 0
         !! Workers of the column kernel, sized by `init`. May be lowered afterwards (the answer
         !! does not depend on it), never raised.
      integer :: ws_nzw = 0
         !! Levels (`nz + 1`) of the column workspace.
      integer :: ws_nblk = 0
         !! Lane blocks of the column workspace, one spare included (`rdb_column_pool`).
   contains
      procedure, non_overridable :: init => ocean_shear_adjust_init
      procedure, non_overridable :: destroy => ocean_shear_adjust_destroy
      procedure, non_overridable :: enter_data => ocean_shear_adjust_enter_data
      procedure, non_overridable :: exit_data => ocean_shear_adjust_exit_data
      procedure, non_overridable :: bytes => ocean_shear_adjust_bytes
   end type ocean_shear_adjust_t

   ! Position-independent exp (`rdb_sm_*`), so a decomposed run is bitwise the one-rank run.
#include "rdb_safe_math_consts.inc"

contains

   ! =================================================================
   ! Lifecycle
   ! =================================================================

   subroutine ocean_shear_adjust_init(this, grid, nz_ml)
      !! Allocate `kd_int` and reserve the column workspace.
      class(ocean_shear_adjust_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nz

      nz = 1
      if (present(nz_ml)) nz = nz_ml
      allocate (this%kd_int(grid%nx_total, grid%ny_total, nz + 1), source=0.0_wp)
      this%nwork = ws_balanced_nwork(grid%nx_total*grid%ny_total, SA_NWORK_CAP)
      this%ws_nzw = nz + 1
      ! One spare block: the solve takes `ws(lane, 1, 1, blk)` as a whole-block dummy, which
      ! reaches `lane - 1` elements past the last used block.
      this%ws_nblk = (this%nwork + SA_WL - 1)/SA_WL + 1
      call column_pool_reserve(sa_ws_elems(this))
      this%is_init = .true.
   end subroutine ocean_shear_adjust_init

   subroutine ocean_shear_adjust_destroy(this)
      !! Free `kd_int` and forget the workspace extents.
      class(ocean_shear_adjust_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%kd_int)) deallocate (this%kd_int)
      this%nwork = 0
      this%ws_nzw = 0
      this%ws_nblk = 0
   end subroutine ocean_shear_adjust_destroy

   subroutine ocean_shear_adjust_enter_data(this)
      !! Map the slot to the device.
      class(ocean_shear_adjust_t), intent(inout) :: this
      select type (this)
      type is (ocean_shear_adjust_t)
         call ocean_shear_adjust_enter_data_impl(this)
      end select
   end subroutine ocean_shear_adjust_enter_data

   subroutine ocean_shear_adjust_enter_data_impl(this)
      !! The kernels take `kd_int` as a flat dummy, so the parent needs no mapping of its own.
      type(ocean_shear_adjust_t), intent(inout) :: this
      if (allocated(this%kd_int)) then
         !$acc enter data copyin(this%kd_int)
      end if
   end subroutine ocean_shear_adjust_enter_data_impl

   subroutine ocean_shear_adjust_exit_data(this)
      !! Unmap the slot.
      class(ocean_shear_adjust_t), intent(inout) :: this
      select type (this)
      type is (ocean_shear_adjust_t)
         call ocean_shear_adjust_exit_data_impl(this)
      end select
   end subroutine ocean_shear_adjust_exit_data

   subroutine ocean_shear_adjust_exit_data_impl(this)
      type(ocean_shear_adjust_t), intent(inout) :: this
      if (allocated(this%kd_int)) then
         !$acc exit data delete(this%kd_int)
      end if
   end subroutine ocean_shear_adjust_exit_data_impl

   pure function ocean_shear_adjust_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the slot (0 when unallocated).
      class(ocean_shear_adjust_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%kd_int)
   end function ocean_shear_adjust_bytes

   pure function sa_ws_elems(this) result(n)
      !! Elements of the column workspace `(SA_WL, SA_NSLOT, ws_nzw, ws_nblk)`.
      type(ocean_shear_adjust_t), intent(in) :: this
      integer(int64) :: n
      n = int(SA_WL*SA_NSLOT, int64)*this%ws_nzw*this%ws_nblk
   end function sa_ws_elems

   ! =================================================================
   ! Merge into the vmix interface fields
   ! =================================================================

   pure subroutine shear_adjust_merge_into_kv_kt(this, nx, ny, nzp1, kv, kt)
      !! Add `kd_int` to the tracer diffusivity and, at Prandtl number 1, to the viscosity.
      !! Called every stage: the interior closure rewrites `kv`/`kt` each stage.
      type(ocean_shear_adjust_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
         !! Momentum viscosity at interfaces (m^2/s).
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
         !! Tracer diffusivity at interfaces (m^2/s).
      call sa_merge_impl(nx, ny, nzp1, this%kd_int, kv, kt)
   end subroutine shear_adjust_merge_into_kv_kt

   pure subroutine sa_merge_impl(nx, ny, nzp1, kd_int, kv, kt)
      !! Flat explicit-shape impl of `shear_adjust_merge_into_kv_kt`.
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: kd_int(nx, ny, nzp1)
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kt(i, j, k) = kt(i, j, k) + kd_int(i, j, k)
         kv(i, j, k) = kv(i, j, k) + kd_int(i, j, k)
      end do
   end subroutine sa_merge_impl

   ! =================================================================
   ! Compute
   ! =================================================================

   subroutine shear_adjust_compute(grid, this, ms, dt)
      !! Fill `this%kd_int` over the domain, ghosts included. Call at thermo cadence with the
      !! thermo dt. Outer shim: takes the tracer registry apart on the host and hands flat arrays
      !! to the kernel. The buoyancy sees suspended ice through `density_salinity`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_shear_adjust_t), intent(inout) :: this
      type(multilayer_state_t), intent(in), target :: ms
      real(wp), intent(in) :: dt
         !! Interval the diffusivity will act over (s).
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) return
      if (dt <= 0.0_wp) return
      if (ms%nz_ml + 1 > this%ws_nzw) error stop "shear_adjust_compute: workspace has fewer layers than nz"
      if (this%nwork < 1 .or. this%nwork > SA_WL*(this%ws_nblk - 1)) then
         error stop "shear_adjust_compute: nwork out of range"
      end if
      call density_salinity(ms, s_rho)
      call column_pool_ensure(sa_ws_elems(this))
      call profiler_start("shadj_column_kernel")
      call sa_column_kernel(grid%nx_total, grid%ny_total, ms%nz_ml, this%nwork, this%ws_nzw, &
                            this%ws_nblk, dt, this%ri_m, this%c_r, this%coarsest_factor, &
                            trailz(this%coarsest_factor) + 2, this%bulk_length, &
                            this%cap_start_shear, this%spread, this%spread_energy, this%c_q, this%rho0, this%eos, &
                            ms%wet_mask, ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
                            ms%tracers(ms%idx_temperature)%c, s_rho, this%kd_int, col_pool)
      call profiler_stop("shadj_column_kernel")
   end subroutine shear_adjust_compute

   pure subroutine sa_column_kernel(nx, ny, nz, nwork, nzw, nblk, dt, ri_m, c_r, coarsest, nlev, use_bulk, &
                                    use_start_shear, use_spread, use_energy, c_q, rho0, eos, wet_mask, h_layer, &
                                    u_face, v_face, t_conc, s_conc, kd_int, ws)
      !! One `do concurrent` over `nwork` workers; worker `w` solves columns `w, w + nwork, ...` in
      !! its lane of `ws`. A column with no unstable interface costs one sweep, any other fixed work per
      !! layer it can mix, so a fixed schedule balances. Dry columns get 0.
      !!
      !! Only the live layers (`rdb_vl_is_live`) are gathered and solved. A vanished layer holds no
      !! water and keeps an old velocity, T and S, whose jumps over its thickness would read as an
      !! arbitrarily strong shear or stratification. All interfaces between two live layers take the
      !! diffusivity of the one interface the two share in the solve; below the lowest and above the
      !! highest live layer it is 0.
      integer, intent(in) :: nx, ny, nz
      integer, intent(in) :: nwork, nzw, nblk
         !! Workers; levels and blocks of `ws`.
      real(wp), intent(in) :: dt, ri_m, c_r
      integer, intent(in) :: coarsest, nlev
         !! Merge factor of the first grid and number of grids.
      logical, intent(in) :: use_bulk, use_start_shear, use_spread, use_energy
      real(wp), intent(in) :: c_q
      real(wp), intent(in) :: rho0
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: t_conc(nx, ny, nz), s_conc(nx, ny, nz)
      real(wp), intent(inout) :: kd_int(nx, ny, nz + 1)
      real(wp), intent(inout) :: ws(SA_WL, SA_NSLOT, nzw, nblk)

      integer :: w, lane, blk, cell, i, j, k
      integer :: n_live
         !! Live layers of the column; when scattering, those below interface `k`.
      integer :: k_lo, k_hi
         !! Layers the cascade solves.
      logical :: active
      real(wp) :: z_below, z_above
         !! Thickness of the layers below and above those (m).

      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, n_live, k_lo, k_hi, active, z_below, z_above)
         lane = mod(w - 1, SA_WL) + 1
         blk = (w - 1)/SA_WL + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            active = wet_mask(i, j) > 0.0_wp
            if (active) then
               ! Velocities averaged to the tracer point.
               n_live = 0
               !$acc loop seq
               do k = 1, nz
                  if (rdb_vl_is_live(h_layer(i, j, k))) then
                     n_live = n_live + 1
                     ws(lane, S_H, n_live, blk) = h_layer(i, j, k)
                     ws(lane, S_U, n_live, blk) = 0.5_wp*(u_face(i, j, k) + u_face(i + 1, j, k))
                     ws(lane, S_V, n_live, blk) = 0.5_wp*(v_face(i, j, k) + v_face(i, j + 1, k))
                     ws(lane, S_T, n_live, blk) = t_conc(i, j, k)
                     ws(lane, S_S, n_live, blk) = s_conc(i, j, k)
                  end if
               end do
               call sa_find_unstable(nzw, ws(lane, 1, 1, blk), n_live, coarsest, ri_m, rho0, eos, active, k_lo, k_hi, &
                                     z_below, z_above)
            end if
            if (active) then
               !$acc loop seq
               do k = 1, n_live + 1
                  ws(lane, S_KD, k, blk) = 0.0_wp
               end do
               call sa_cascade(nzw - k_lo + 1, ws(lane, 1, k_lo, blk), k_hi - k_lo + 1, n_live, z_below, z_above, dt, &
                               ri_m, c_r, coarsest, nlev, use_bulk, use_start_shear, rho0, eos)
               if (use_spread) call sa_spread(nzw, ws(lane, 1, 1, blk), n_live, k_lo, c_q, use_energy)
               ! Interface `n + 1` of the solved column lies on top of its `n`th layer.
               n_live = 0
               kd_int(i, j, 1) = 0.0_wp
               !$acc loop seq
               do k = 1, nz
                  if (rdb_vl_is_live(h_layer(i, j, k))) n_live = n_live + 1
                  kd_int(i, j, k + 1) = ws(lane, S_KD, n_live + 1, blk)
               end do
            else
               !$acc loop seq
               do k = 1, nz + 1
                  kd_int(i, j, k) = 0.0_wp
               end do
            end if
         end do
      end do
      !$acc end data
   end subroutine sa_column_kernel

   ! =================================================================
   ! Column solve. `wsl` is one lane of the workspace, read `wsl(1, slot, k)`.
   ! =================================================================

   pure subroutine sa_find_unstable(nzw, wsl, nz, coarsest, ri_m, rho0, eos, unstable, k_lo, k_hi, z_below, z_above)
      !! Fill the full column's buoyancy derivatives and say whether any interface has Ri < `ri_m`.
      !! If none has, no merged grid has either: the Ri of thickness-weighted means is never below
      !! the smallest Ri they were formed from (up to the change of the buoyancy derivatives within
      !! a group), so the answer is then 0 everywhere. A jump that is not finite does not count
      !! (`sa_adjust`).
      !$acc routine seq
      integer, intent(in) :: nzw
         !! Level extent of the workspace.
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz, coarsest
      real(wp), intent(in) :: ri_m, rho0
      type(eos_t), intent(in) :: eos
      logical, intent(out) :: unstable
      integer, intent(out) :: k_lo, k_hi
         !! The layers the cascade can reach, rounded out to whole groups of its first grid.
      real(wp), intent(out) :: z_below, z_above
         !! Thickness of the layers below `k_lo` and above `k_hi` (m).
      integer :: k
      real(wp) :: dz, db, du2

      call sa_buoyancy_derivs(nzw, wsl, nz, S_H, S_T, S_S, S_BT, S_BS, 0.0_wp, rho0, eos)
      unstable = .false.
      k_lo = nz + 1
      k_hi = 0
      do k = 2, nz
         ! Ri < ri_m multiplied through by dz**2.
         dz = 0.5_wp*(wsl(1, S_H, k - 1) + wsl(1, S_H, k))
         db = wsl(1, S_BT, k)*(wsl(1, S_T, k) - wsl(1, S_T, k - 1)) &
              + wsl(1, S_BS, k)*(wsl(1, S_S, k) - wsl(1, S_S, k - 1))
         du2 = (wsl(1, S_U, k) - wsl(1, S_U, k - 1))**2 + (wsl(1, S_V, k) - wsl(1, S_V, k - 1))**2
         if (ieee_is_finite(db) .and. ieee_is_finite(du2) .and. db*dz < ri_m*du2) then
            unstable = .true.
            k_lo = min(k_lo, k)
            k_hi = k
         end if
      end do
      z_below = 0.0_wp
      z_above = 0.0_wp
      if (.not. unstable) return
      ! The first grid, of factor `m`, can mix up to `m` layers from an unstable interface. Each finer
      ! one reaches at most two of its own interfaces further, one by `sa_prolong` and one by the edge
      ! layer the projection has changed. Together that is under `3 m` layers.
      k_lo = (max(k_lo - 1 - 3*coarsest, 1) - 1)/coarsest*coarsest + 1
      k_hi = min((k_hi + 3*coarsest + coarsest - 1)/coarsest*coarsest, nz)
      do k = 1, k_lo - 1
         z_below = z_below + wsl(1, S_H, k)
      end do
      do k = nz, k_hi + 1, -1
         z_above = z_above + wsl(1, S_H, k)
      end do
   end subroutine sa_find_unstable

   pure subroutine sa_buoyancy_derivs(nzw, wsl, nc, s_hh, s_tt, s_ss, s_dt, s_ds, z_above, rho0, eos)
      !! Derivatives of buoyancy with respect to T and S at interfaces 2..nc of a column, at the mean
      !! T, S of the two layers and the hydrostatic pressure from 0 Pa at the surface. Held fixed
      !! while the column is projected, so N2 is linear in T and S.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nc
      integer, intent(in) :: s_hh, s_tt, s_ss
         !! Slots of thickness, T, S.
      integer, intent(in) :: s_dt, s_ds
         !! Slots of the two results.
      real(wp), intent(in) :: z_above
         !! Thickness of the water above the top layer (m).
      real(wp), intent(in) :: rho0
      type(eos_t), intent(in) :: eos
      integer :: k
      real(wp) :: p_int, dsv_dt, dsv_ds

      p_int = GRAVITY*rho0*z_above
      do k = nc, 2, -1
         p_int = p_int + GRAVITY*rho0*wsl(1, s_hh, k)
         call rdb_svd_eos_specvol_derivs(eos, 0.5_wp*(wsl(1, s_tt, k - 1) + wsl(1, s_tt, k)), &
                                         0.5_wp*(wsl(1, s_ss, k - 1) + wsl(1, s_ss, k)), p_int, &
                                         dsv_dt, dsv_ds)
         wsl(1, s_dt, k) = GRAVITY*rho0*dsv_dt
         wsl(1, s_ds, k) = GRAVITY*rho0*dsv_ds
      end do
   end subroutine sa_buoyancy_derivs

   pure subroutine sa_cascade(nzw, wsl, nz, nz_col, z_below, z_above, dt, &
                              ri_m, c_r, coarsest, nlev, use_bulk, use_start_shear, rho0, eos)
      !! Run the fixed list of grids, factors `coarsest`, ..., 2, 1, 1. The full column comes twice:
      !! its first pass adds what the coarser grids could not see, its second removes the overshoot.
      !! `wsl` starts at the lowest of the `nz` layers to solve; the mixing does not reach their two
      !! outer faces (`sa_find_unstable`). On return `S_KD` holds the diffusivity of their interfaces.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz, nz_col
         !! Layers to solve, and of the whole column.
      real(wp), intent(in) :: z_below, z_above
         !! Thickness of the layers below and above those (m).
      real(wp), intent(in) :: dt, ri_m, c_r
      integer, intent(in) :: coarsest, nlev
      logical, intent(in) :: use_bulk, use_start_shear
      real(wp), intent(in) :: rho0
      type(eos_t), intent(in) :: eos
      integer :: il, m, m_prev, nc

      m = coarsest
      m_prev = 0
      do il = 1, nlev
         nc = (nz + m - 1)/m
         if (m == 1 .or. (nz_col + m - 1)/m >= SA_MIN_COARSE_LAYERS) then
            if (m /= m_prev) call sa_restrict(nzw, wsl, nz, nc, m, z_above, rho0, eos)
            call sa_prolong(nzw, wsl, nc, m, m_prev)
            call sa_project(nzw, wsl, nc, dt)
            call sa_adjust(nzw, wsl, nc, z_below, z_above, dt, ri_m, c_r, use_bulk, use_start_shear)
            m_prev = m
         end if
         m = max(m/2, 1)
      end do
   end subroutine sa_cascade

   pure subroutine sa_restrict(nzw, wsl, nz, nc, m, z_above, rho0, eos)
      !! The start-of-step column on the grid of factor `m`: thickness-weighted means over groups of
      !! `m` layers from the bed (the top group may be smaller), and its buoyancy derivatives.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz, nc, m
      real(wp), intent(in) :: z_above, rho0
      type(eos_t), intent(in) :: eos
      integer :: k, kf
      real(wp) :: hf, h_sum, u_sum, v_sum, t_sum, s_sum

      if (m == 1) then
         do k = 1, nz
            wsl(1, S_HC, k) = wsl(1, S_H, k)
            wsl(1, S_UC, k) = wsl(1, S_U, k)
            wsl(1, S_VC, k) = wsl(1, S_V, k)
            wsl(1, S_TC, k) = wsl(1, S_T, k)
            wsl(1, S_SC, k) = wsl(1, S_S, k)
         end do
         do k = 2, nz
            wsl(1, S_BTC, k) = wsl(1, S_BT, k)
            wsl(1, S_BSC, k) = wsl(1, S_BS, k)
         end do
         return
      end if
      do k = 1, nc
         h_sum = 0.0_wp
         u_sum = 0.0_wp
         v_sum = 0.0_wp
         t_sum = 0.0_wp
         s_sum = 0.0_wp
         do kf = (k - 1)*m + 1, min(k*m, nz)
            hf = wsl(1, S_H, kf)
            h_sum = h_sum + hf
            u_sum = u_sum + hf*wsl(1, S_U, kf)
            v_sum = v_sum + hf*wsl(1, S_V, kf)
            t_sum = t_sum + hf*wsl(1, S_T, kf)
            s_sum = s_sum + hf*wsl(1, S_S, kf)
         end do
         wsl(1, S_HC, k) = h_sum
         wsl(1, S_UC, k) = u_sum/h_sum
         wsl(1, S_VC, k) = v_sum/h_sum
         wsl(1, S_TC, k) = t_sum/h_sum
         wsl(1, S_SC, k) = s_sum/h_sum
      end do
      call sa_buoyancy_derivs(nzw, wsl, nc, S_HC, S_TC, S_SC, S_BTC, S_BSC, z_above, rho0, eos)
   end subroutine sa_restrict

   pure subroutine sa_prolong(nzw, wsl, nc, m, m_prev)
      !! Starting diffusivity `S_K0` on this grid from `S_KD` of the grid of factor `m_prev`: copied
      !! where the interfaces coincide, else the mean of the two bounding ones. 0 on the first grid.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nc, m, m_prev
      integer :: k, kp, q

      wsl(1, S_K0, 1) = 0.0_wp
      wsl(1, S_K0, nc + 1) = 0.0_wp
      if (m_prev == 0) then
         do k = 2, nc
            wsl(1, S_K0, k) = 0.0_wp
         end do
         return
      end if
      q = m_prev/m
      do k = 2, nc
         kp = (k - 1)/q + 1
         if (mod(k - 1, q) == 0) then
            wsl(1, S_K0, k) = wsl(1, S_KD, kp)
         else
            wsl(1, S_K0, k) = 0.5_wp*(wsl(1, S_KD, kp) + wsl(1, S_KD, kp + 1))
         end if
      end do
   end subroutine sa_prolong

   pure subroutine sa_project(nzw, wsl, nc, dt)
      !! Backward-Euler diffusion of the grid's start-of-step u, v, T, S over `dt` with `S_K0`, no
      !! flux at bed and surface: a Thomas solve with one matrix. `d1` carries the part of the pivot
      !! without the upper coupling, so no difference of nearly equal numbers is formed where a thin
      !! layer meets a large diffusivity.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nc
      real(wp), intent(in) :: dt
      integer :: k
      real(wp) :: hk, a_lo, a_hi, bd, ipiv, d1, cu
      real(wp) :: xu, xv, xt, xs

      a_lo = 0.0_wp
      d1 = 0.0_wp
      xu = 0.0_wp
      xv = 0.0_wp
      xt = 0.0_wp
      xs = 0.0_wp
      do k = 1, nc
         hk = wsl(1, S_HC, k)
         a_hi = 0.0_wp
         if (k < nc) a_hi = 2.0_wp*dt*wsl(1, S_K0, k + 1)/(hk + wsl(1, S_HC, k + 1))
         bd = hk + d1*a_lo
         ipiv = 1.0_wp/(bd + a_hi)
         d1 = bd*ipiv
         wsl(1, S_CP, k) = a_hi*ipiv
         xu = (hk*wsl(1, S_UC, k) + a_lo*xu)*ipiv
         xv = (hk*wsl(1, S_VC, k) + a_lo*xv)*ipiv
         xt = (hk*wsl(1, S_TC, k) + a_lo*xt)*ipiv
         xs = (hk*wsl(1, S_SC, k) + a_lo*xs)*ipiv
         wsl(1, S_UP, k) = xu
         wsl(1, S_VP, k) = xv
         wsl(1, S_TP, k) = xt
         wsl(1, S_SP, k) = xs
         a_lo = a_hi
      end do
      do k = nc - 1, 1, -1
         cu = wsl(1, S_CP, k)
         xu = wsl(1, S_UP, k) + cu*xu
         xv = wsl(1, S_VP, k) + cu*xv
         xt = wsl(1, S_TP, k) + cu*xt
         xs = wsl(1, S_SP, k) + cu*xs
         wsl(1, S_UP, k) = xu
         wsl(1, S_VP, k) = xv
         wsl(1, S_TP, k) = xt
         wsl(1, S_SP, k) = xs
      end do
   end subroutine sa_project

   pure subroutine sa_adjust(nzw, wsl, nc, z_below, z_above, dt, ri_m, c_r, use_bulk, use_start_shear)
      !! New diffusivity of the grid from its projection. Diffusing an isolated interface over `dt`
      !! divides its jumps, and multiplies its Ri, by `1 + kd/kw` with `kw = dz hm hp/(dt (hm + hp))`.
      !! The projection already used `k0`, so the total that ends at `ri_m` is `kd = R (kw + k0) - kw`,
      !! `R = ri_m S2/N2`. Cut to `[0, S e**2]`; where N2 <= 0 no diffusivity reaches `ri_m` and the cap is
      !! the answer; without shear, or where S2 or N2 is not finite, it is 0. The eddy size is
      !! `1/e = 1/(sqrt(c_r) l) + 1/(0.4 z_bed) + 1/(0.4 z_surf)`, with the distances to bed and surface.
      !! `l` is the thickness of the run of neighbouring interfaces that are unstable or already mixing,
      !! at least the interface's own `dz`, at most that of the column. With `use_bulk` also at least
      !! `ri_m dU**2/dB` (no limit where `dB <= 0`), the thickness of the run once it is mixed to `ri_m`;
      !! `dU` and `dB` are the sums of `S dz` and `N2 dz` over the run.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nc
      real(wp), intent(in) :: z_below, z_above, dt, ri_m, c_r
      logical, intent(in) :: use_bulk, use_start_shear
      integer :: k
      real(wp) :: hm, hp, dz, idz, s2, n2, run, run_above, z_bed, z_surf, l_mix, kd_cap, kw
      real(wp) :: du_run, db_run, l_bulk, l_bulk_above, s2_start, s2_cap, l_wall, l_eddy, c_r_sqrt

      ! Upward: gradients, and the thickness (and bulk length) of the run up to each interface.
      run = 0.0_wp
      du_run = 0.0_wp
      db_run = 0.0_wp
      z_bed = z_below
      do k = 2, nc
         hm = wsl(1, S_HC, k - 1)
         dz = 0.5_wp*(hm + wsl(1, S_HC, k))
         idz = 1.0_wp/dz
         z_bed = z_bed + hm
         s2 = ((wsl(1, S_UP, k) - wsl(1, S_UP, k - 1))**2 + (wsl(1, S_VP, k) - wsl(1, S_VP, k - 1))**2)*idz*idz
         n2 = (wsl(1, S_BTC, k)*(wsl(1, S_TP, k) - wsl(1, S_TP, k - 1)) &
               + wsl(1, S_BSC, k)*(wsl(1, S_SP, k) - wsl(1, S_SP, k - 1)))*idz
         ! The cap would turn a NaN of the state into a diffusivity.
         if (.not. (ieee_is_finite(s2) .and. ieee_is_finite(n2))) then
            s2 = 0.0_wp
            n2 = 0.0_wp
         end if
         if (n2 < ri_m*s2 .or. wsl(1, S_K0, k) > 0.0_wp) then
            run = run + dz
         else
            run = 0.0_wp
         end if
         wsl(1, S_S2, k) = s2
         wsl(1, S_N2, k) = n2
         wsl(1, S_RUN, k) = run
         if (use_bulk) then
            l_bulk = 0.0_wp
            if (run > 0.0_wp) then
               du_run = du_run + sqrt(s2)*dz
               db_run = db_run + n2*dz
               l_bulk = huge(1.0_wp)
               if (db_run > 0.0_wp) l_bulk = ri_m*du_run*du_run/db_run
            else
               du_run = 0.0_wp
               db_run = 0.0_wp
            end if
            wsl(1, S_LB, k) = l_bulk
         end if
      end do

      ! Downward: every interface of a run takes the values of the full run, then the new kd.
      wsl(1, S_KD, 1) = 0.0_wp
      wsl(1, S_KD, nc + 1) = 0.0_wp
      run_above = 0.0_wp
      l_bulk_above = 0.0_wp
      z_surf = z_above
      c_r_sqrt = sqrt(c_r)
      do k = nc, 2, -1
         hm = wsl(1, S_HC, k - 1)
         hp = wsl(1, S_HC, k)
         s2 = wsl(1, S_S2, k)
         n2 = wsl(1, S_N2, k)
         run = wsl(1, S_RUN, k)
         l_bulk = 0.0_wp
         if (use_bulk) l_bulk = wsl(1, S_LB, k)
         if (run > 0.0_wp .and. run_above > 0.0_wp) then
            run = run_above
            l_bulk = l_bulk_above
         end if
         run_above = run
         l_bulk_above = l_bulk
         z_surf = z_surf + hp
         dz = 0.5_wp*(hm + hp)
         l_mix = min(max(run, dz, l_bulk), z_bed + z_surf)
         ! The walls limit the size of the eddies, `sqrt(c_r) l`, and not `l`, the thickness of the whole
         ! layer they mix, which may be many times that.
         l_eddy = c_r_sqrt*l_mix
         l_wall = SA_VON_KARMAN*z_bed*(z_surf/(z_bed + z_surf))
         l_eddy = l_eddy*(l_wall/(l_eddy + l_wall))
         z_bed = z_bed - hm
         ! The projection has no forcing in it: over a long step its shear falls far below the one a
         ! forced layer keeps.
         s2_cap = s2
         if (use_start_shear) then
            s2_start = ((wsl(1, S_UC, k) - wsl(1, S_UC, k - 1))**2 &
                        + (wsl(1, S_VC, k) - wsl(1, S_VC, k - 1))**2)/(dz*dz)
            if (ieee_is_finite(s2_start)) s2_cap = max(s2, s2_start)
         end if
         kd_cap = sqrt(s2_cap)*l_eddy*l_eddy
         wsl(1, S_KD, k) = 0.0_wp
         if (s2 > 0.0_wp) then
            if (n2 > 0.0_wp) then
               kw = dz*hm*hp/(dt*(hm + hp))
               wsl(1, S_KD, k) = max(0.0_wp, min(ri_m*s2*(kw + wsl(1, S_K0, k))/n2 - kw, kd_cap))
            else
               wsl(1, S_KD, k) = kd_cap
            end if
         end if
      end do
   end subroutine sa_adjust

   pure subroutine sa_spread(nzw, wsl, nz, k_lo, c_q, use_energy)
      !! Spread `S_KD` of the full column as Jackson, Hallberg & Legg (2008) spread their diffusivity:
      !! `ks - d/dz(lam**2 dks/dz) = kd` with no flux at bed and surface, `lam` their decay length.
      !!
      !! Their turbulent kinetic energy is not solved for. Where the column mixes it is taken from the
      !! local balance of production and decay, `Q = c_q kd S (1 - Ri)/(c_N sqrt(Ri) + c_S)` with the
      !! gradients of the start-of-step column, and carried away up and down with the decay
      !! `exp(-dz/lam)`. An interface takes the larger of the two.
      !!
      !! The peak of the unspread `kd` puts that energy too high. `use_energy` solves the energy equation
      !! with the spread one and spreads `kd` again with the result.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz, k_lo
         !! Layers, and the lowest one the cascade solved: `kd` is 0 at its lower face and below.
      real(wp), intent(in) :: c_q
         !! Factor on the energy (nondimensional, >= 0).
      logical, intent(in) :: use_energy
      integer :: k, k_bot
      real(wp) :: hk, dz, idz, s2, n2, ri, kd, q, z_col, z_surf

      z_col = 0.0_wp
      do k = 1, nz
         z_col = z_col + wsl(1, S_H, k)
      end do
      ! Downward: the energy at its source and carried down from there. Below the mixing the decay
      ! length shrinks with the energy, which so ends at a finite depth: nothing is left to spread
      ! under interface `k_bot`.
      k_bot = 1
      z_surf = 0.0_wp
      q = 0.0_wp
      do k = nz, 2, -1
         hk = wsl(1, S_H, k)
         dz = 0.5_wp*(wsl(1, S_H, k - 1) + hk)
         idz = 1.0_wp/dz
         z_surf = z_surf + hk
         s2 = ((wsl(1, S_U, k) - wsl(1, S_U, k - 1))**2 + (wsl(1, S_V, k) - wsl(1, S_V, k - 1))**2)*idz*idz
         n2 = (wsl(1, S_BT, k)*(wsl(1, S_T, k) - wsl(1, S_T, k - 1)) &
               + wsl(1, S_BS, k)*(wsl(1, S_S, k) - wsl(1, S_S, k - 1)))*idz
         ! As in `sa_adjust`, and ahead of the `max`, which would turn a NaN into a number.
         if (.not. (ieee_is_finite(s2) .and. ieee_is_finite(n2))) then
            s2 = 0.0_wp
            n2 = 0.0_wp
         end if
         n2 = max(0.0_wp, n2)
         wsl(1, S_S2, k) = s2
         wsl(1, S_NF, k) = sqrt(n2)
         wsl(1, S_DIST, k) = min(z_col - z_surf, z_surf)
         q = sa_carried_energy(q, wsl(1, S_NF, k), wsl(1, S_DIST, k), dz)
         kd = wsl(1, S_KD, k)
         wsl(1, S_Q, k) = 0.0_wp
         if (kd > 0.0_wp .and. s2 > 0.0_wp) then
            ri = n2/s2
            wsl(1, S_Q, k) = c_q*kd*sqrt(s2)*max(1.0_wp - ri, 0.0_wp)/(SA_C_N*sqrt(ri) + SA_C_S)
         end if
         q = max(wsl(1, S_Q, k), q)
         wsl(1, S_QUP, k) = q
         if (k <= k_lo .and. q < SA_Q_TINY) then
            k_bot = k
            exit
         end if
      end do

      ! Upward: the energy carried up, and the decay length.
      wsl(1, S_LAM2, k_bot) = 0.0_wp
      wsl(1, S_LAM2, nz + 1) = 0.0_wp
      q = 0.0_wp
      do k = k_bot + 1, nz
         dz = 0.5_wp*(wsl(1, S_H, k - 1) + wsl(1, S_H, k))
         q = sa_carried_energy(q, wsl(1, S_NF, k), wsl(1, S_DIST, k), dz)
         q = max(wsl(1, S_Q, k), q)
         wsl(1, S_QUP, k) = max(wsl(1, S_QUP, k), q)
         wsl(1, S_LAM2, k) = sa_decay_length(wsl(1, S_QUP, k), wsl(1, S_NF, k), wsl(1, S_DIST, k))**2
      end do

      if (use_energy) then
         do k = k_bot, nz + 1
            wsl(1, S_KSRC, k) = wsl(1, S_KD, k)
         end do
      end if
      call sa_solve_spread(nzw - k_bot + 1, wsl(1, 1, k_bot), nz - k_bot + 1)
      if (use_energy) then
         call sa_solve_energy(nzw - k_bot + 1, wsl(1, 1, k_bot), nz - k_bot + 1, c_q)
         do k = k_bot, nz + 1
            wsl(1, S_KD, k) = wsl(1, S_KSRC, k)
         end do
         call sa_solve_spread(nzw - k_bot + 1, wsl(1, 1, k_bot), nz - k_bot + 1)
      end if
   end subroutine sa_spread

   pure subroutine sa_solve_spread(nzw, wsl, nz)
      !! Replace `S_KD` by the solution `ks` of `ks - d/dz(lam**2 dks/dz) = kd`, `lam**2` in `S_LAM2`, on
      !! the control volumes between layer centres. `d1` as in `sa_project`.
      !!
      !! A layer takes the harmonic mean of `lam**2` at its two faces. Below a mixed layer `lam` falls from
      !! the distance to the surface to less than one layer: the arithmetic mean would couple the first
      !! stratified interface to the mixed layer as if it had half that `lam**2`.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz
      integer :: k
      real(wp) :: hk, dz, a_lo, a_hi, bd, ipiv, d1, ks

      a_lo = sa_harmonic_mean(wsl(1, S_LAM2, 1), wsl(1, S_LAM2, 2))/wsl(1, S_H, 1)
      d1 = 1.0_wp
      ks = 0.0_wp
      do k = 2, nz
         hk = wsl(1, S_H, k)
         dz = 0.5_wp*(wsl(1, S_H, k - 1) + hk)
         a_hi = sa_harmonic_mean(wsl(1, S_LAM2, k), wsl(1, S_LAM2, k + 1))/hk
         bd = dz + d1*a_lo
         ipiv = 1.0_wp/(bd + a_hi)
         d1 = bd*ipiv
         wsl(1, S_CP, k) = a_hi*ipiv
         ks = (dz*wsl(1, S_KD, k) + a_lo*ks)*ipiv
         wsl(1, S_KD, k) = ks
         a_lo = a_hi
      end do
      do k = nz - 1, 2, -1
         ks = wsl(1, S_KD, k) + wsl(1, S_CP, k)*ks
         wsl(1, S_KD, k) = ks
      end do
   end subroutine sa_solve_spread

   pure subroutine sa_solve_energy(nzw, wsl, nz, c_q)
      !! Turbulent kinetic energy `Q` that the diffusivity `kd` in `S_KD` keeps up, by the steady balance
      !! of Jackson, Hallberg & Legg (2008) without their background viscosity,
      !! `d/dz(kd dQ/dz) + kd (S**2 - N**2) - (c_N N + c_S S) Q = 0`, `Q = 0` at bed and surface, with the
      !! gradients of the start-of-step column. Returns its decay length in `S_LAM2`.
      !!
      !! One tridiagonal solve: where `N > S` the second term is a loss, and is made proportional to `Q`
      !! with the energy found before (`S_QUP`), so `Q` cannot turn negative.
      !$acc routine seq
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(SA_WL, SA_NSLOT, nzw)
      integer, intent(in) :: nz
      real(wp), intent(in) :: c_q
         !! Factor on the energy (nondimensional, >= 0).
      integer :: k
      real(wp) :: hk, dz, a_lo, a_hi, bd, ipiv, d1, gain, loss, q

      a_lo = 0.5_wp*(wsl(1, S_KD, 1) + wsl(1, S_KD, 2))/wsl(1, S_H, 1)
      d1 = 1.0_wp
      q = 0.0_wp
      do k = 2, nz
         hk = wsl(1, S_H, k)
         dz = 0.5_wp*(wsl(1, S_H, k - 1) + hk)
         a_hi = 0.5_wp*(wsl(1, S_KD, k) + wsl(1, S_KD, k + 1))/hk
         gain = wsl(1, S_KD, k)*(wsl(1, S_S2, k) - wsl(1, S_NF, k)**2)
         loss = SA_C_N*wsl(1, S_NF, k) + SA_C_S*sqrt(wsl(1, S_S2, k))
         if (gain < 0.0_wp) then
            loss = loss - gain/max(wsl(1, S_QUP, k), SA_Q_TINY)
            gain = 0.0_wp
         end if
         bd = dz*loss + d1*a_lo
         ! No mixing next to this interface, no shear and no stratification: no energy either.
         ipiv = 0.0_wp
         if (bd + a_hi > 0.0_wp) ipiv = 1.0_wp/(bd + a_hi)
         d1 = bd*ipiv
         wsl(1, S_CP, k) = a_hi*ipiv
         q = (dz*gain + a_lo*q)*ipiv
         wsl(1, S_QUP, k) = q
         a_lo = a_hi
      end do
      q = 0.0_wp
      do k = nz, 2, -1
         q = wsl(1, S_QUP, k) + wsl(1, S_CP, k)*q
         wsl(1, S_LAM2, k) = sa_decay_length(c_q*q, wsl(1, S_NF, k), wsl(1, S_DIST, k))**2
      end do
   end subroutine sa_solve_energy

   pure function sa_harmonic_mean(a, b) result(c)
      !! Harmonic mean of two numbers >= 0; 0 if either is.
      !$acc routine seq
      real(wp), intent(in) :: a, b
      real(wp) :: c

      c = 0.0_wp
      if (a > 0.0_wp .and. b > 0.0_wp) c = 2.0_wp*a*(b/(a + b))
   end function sa_harmonic_mean

   pure function sa_decay_length(q, nf, dist) result(lam)
      !! Decay length of turbulent kinetic energy `q` (m^2/s^2): the buoyancy length `sqrt(q)/nf`
      !! times `SA_LAMBDA`, at most the distance to the nearer boundary.
      !$acc routine seq
      real(wp), intent(in) :: q
      real(wp), intent(in) :: nf
         !! Buoyancy frequency (1/s).
      real(wp), intent(in) :: dist
         !! Distance to the nearer of bed and surface (m).
      real(wp) :: lam

      lam = dist
      if (nf > 0.0_wp) lam = min(SA_LAMBDA*sqrt(q)/nf, dist)
   end function sa_decay_length

   pure function sa_carried_energy(q, nf, dist, dz) result(q_next)
      !! What is left of `q` one interface further on, `dz` (m) away; `nf`, `dist` are those there.
      !$acc routine seq
      real(wp), intent(in) :: q, nf, dist, dz
      real(wp) :: q_next
      real(wp) :: lam

      q_next = 0.0_wp
      lam = sa_decay_length(q, nf, dist)
      if (lam > 0.0_wp) q_next = q*rdb_sm_exp(-dz/lam)
   end function sa_carried_energy

#include "rdb_safe_math_core.inc"
#include "rdb_teos10_ct.inc"
#include "rdb_eos_specvol_derivs.inc"
#include "rdb_vanished_layer.inc"

end module rdb_ocean_shear_adjust
