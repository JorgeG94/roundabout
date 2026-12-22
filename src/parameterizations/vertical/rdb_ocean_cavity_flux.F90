!! Coupled ice-shelf basal melt: sample the ocean, solve the three-equation
!! interface law, and deliver heat, salt and optional freshwater mass.
!!
!! `[ocean.cavity_melt] enable` defaults off and requires cavity geometry;
!! disabled slots do not launch kernels. `far_field_depth` is in metres below
!! the ice base: partial layers are thickness-weighted and `H_VANISHED` layers
!! are skipped. The liquidus reads `ms%p_top`, which the cavity setup writes.
!!
!! Melt `m_mass` is positive for melting (kg/m^2/s); `q_ocean` is positive
!! from ocean to interface. The ocean receives `heat_cavity = -q_ocean`
!! (positive downward) and virtual salt `salt_cavity = -m_mass*(S_far-s_ice)`.
!! Do not use the interfacial salt flux instead: it omits meltwater dilution.
!! The heat-dilution term is omitted in the virtual formulation.
!!
!! With `freshwater = "mass"`, `w = m_mass/rho_0` grows the top layer:
!! `d(h*S)/dt = w*s_ice` and `d(h*T)/dt = -q_ocean/(rho_0*c_p) + w*T_b`.
!! `ocean_cavity_mass_step` undoes the virtual salt increment first.
!! Passive tracers are diluted by `h_old/h_new`.
!! `volume_compensation = "uniform_open_ocean"` removes the matching volume
!! from uncovered wet cells, and its sinks are budgeted.
!!
!! CT/SA tracers: see "CT/SA <-> theta/SP around the solve" below.
!! References: Holland and Jenkins (1999); Jenkins et al. (2010);
!! Gwyther et al. (2020); Asay-Davis et al. (2016, ISOMIP+);
!! Burchard et al. (2022); Yung et al. (2025, 2026).

module rdb_ocean_cavity_flux
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS, RHO_WATER
   use rdb_grid, only: hgrid_t
   use, intrinsic :: iso_fortran_env, only: real64
   use rdb_efp, only: efp_t, EFP_DIGITS, EFP_MAX_SUMMANDS, efp_carry, efp_plus, &
                      efp_from_real, efp_to_real
   use rdb_efp, only: efp_decompose_impl
   use rdb_grid_reduce, only: grid_allreduce_efp_list, grid_allreduce_sum_i8
   use rdb_eos, only: eos_t, TS_CONS_ABS
   use rdb_teos10_convert, only: pt_from_ct, sp_from_sr, ct_from_pt, sr_from_sp
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_cavity_melt, only: ocean_cavity_const_t, ocean_cavity_exchange_t, &
                                    ocean_cavity_ice_t, cavity_melt_columns_2d, &
                                    cavity_liquidus_eos, &
                                    CAVITY_MELT_OK, CAVITY_MELT_NONFINITE_INPUT, &
                                    CAVITY_MELT_NONFINITE_STATE, &
                                    CAVITY_MELT_NOT_CONVERGED, &
                                    CAVITY_MELT_NO_PHYSICAL_ROOT, &
                                    CAVITY_FW_VIRTUAL, CAVITY_FW_MASS, &
                                    CAVITY_VC_NONE, CAVITY_VC_UNIFORM_OPEN
   implicit none
   private

   public :: ocean_cavity_flux_t
   public :: ocean_cavity_flux_step
   public :: ocean_cavity_mass_step
   public :: cavity_far_field_impl
   public :: cavity_flux_fill_impl
   public :: cavity_status_counts_impl
   public :: cavity_melt_status_is_fatal
   public :: cavity_mass_apply_impl
   public :: cavity_mass_salt_mirror_impl
   public :: cavity_mass_dilute_impl
   public :: cavity_mass_melt_volume_efp
   public :: cavity_open_area_efp
   public :: ocean_cavity_set_open_area
   public :: cavity_comp_apply_impl
   public :: cavity_mass_thin_is_fatal
   public :: cavity_comp_withdrawal
   public :: H_CAVITY_FLOOR

   real(wp), parameter :: H_CAVITY_FLOOR = 2.0_wp*H_VANISHED
      !! Thickness (m) a clamped top-layer WITHDRAWAL may leave behind: one full
      !! marker ABOVE `H_VANISHED`, not on it. Every live-layer gate uses strict
      !! `>`, so a layer exactly at `H_VANISHED` reads as vanished and drops out of
      !! tracer transport. A clamped withdrawal is fatal (`cavity_mass_thin_is_fatal`),
      !! but the abort fires after the state is written, so the value must survive
      !! being read. Defined as `2*H_VANISHED`, the tree's convention for a producer
      !! that must land above the marker.

   type :: ocean_cavity_flux_t
      !! Ice-shelf basal-melt slot: the 2-D interface state plus the
      !! parameter bundles the kernel is called with.
      !!
      !! Every array is `(nx_total, ny_total)` when `enable`, `(1,1)`
      !! otherwise — the `z_draft` gating convention, latched in
      !! `ocean_state_init_from_config` BEFORE `init` so the allocation
      !! gate can read it.
      logical :: is_init = .false.
         !! Set by `init` after every allocation succeeds; cleared by
         !! `destroy` first.  Always test this, never `allocated(...)`.
      logical :: enable = .false.
         !! `[ocean.cavity_melt] enable`, latched before `init`.
      logical :: cons_abs = .false.
         !! `[ocean.eos] ts_convention == "cons_abs"`, latched before `init`: the T/S tracers are
         !! CT/SA and the solve needs `theta_far`/`sp_far`. Must agree with the EOS handle the
         !! step is given (checked there).

      ! ---- Knobs the kernel is called with (host scalars) ----
      real(wp) :: far_field_depth = 10.0_wp
         !! Thickness (m) below the ice base the far field is averaged
         !! over.  See the module docstring: metres, not layers.
      real(wp) :: cdrag_top = 2.5e-3_wp
         !! Top drag coefficient for the MELT friction velocity only.
      real(wp) :: u_tide = 1.0e-2_wp
         !! RMS tidal velocity (m/s) in the melt `u*`.
      real(wp) :: ustar_min = 1.0e-4_wp
         !! Friction-velocity floor (m/s).
      real(wp) :: s_ice = 0.0_wp
         !! Ice salinity (g/kg), in the model salinity convention (SP, or SA under `cons_abs`).
      integer :: freshwater = CAVITY_FW_VIRTUAL
         !! `[ocean.cavity_melt] freshwater`, parsed.
         !! `CAVITY_FW_VIRTUAL` (default) ⇒ `ocean_cavity_mass_step` is
         !! an immediate return and the path is byte-identical.
      integer :: volume_comp = CAVITY_VC_NONE
         !! `[ocean.cavity_melt] volume_compensation`, parsed.
         !! Requires `freshwater = CAVITY_FW_MASS` (validate_config).
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3) — THE density that
         !! converts the melt MASS flux into a thickness tendency, and
         !! the same one `ocean_surface_flux_t%rho0` divides the surface
         !! tracer sources by.  Assigned at configure from the single
         !! `rho_0` of record; the literal is only the pre-configure type
         !! default.  The two MUST agree or the salt undo is not the
         !! exact negation of what the apply kernel stamped, which is
         !! asserted at configure.
      type(ocean_cavity_exchange_t) :: par
         !! Exchange-law selector + coefficients.  Flat POD; its
         !! `f_cor` member is unused here (the driver substitutes the
         !! per-column `f_cor` array).
      type(ocean_cavity_ice_t) :: ice
         !! Ice-conduction selector + `T_ice`.  Flat POD.
      type(ocean_cavity_const_t) :: const
         !! Thermodynamic + turbulence constants.  Flat POD, left at the
         !! ISOMIP+ protocol values (Asay-Davis et al. (2016) Table 4):
         !! `rho_w`, `c_w`, `alpha_T`, `beta_S` here are the MELT LAW's
         !! own calibrated constants, NOT copies of the model's
         !! Boussinesq `rho_0` — the same "out of scope on purpose"
         !! category as `RHO_WATER` and `[ocean.ice] rho_ocean` (see
         !! `configure_ocean_reference_density`).
         !! Overriding them would break ISOMIP+ comparability, which is
         !! the reason this path exists.

      ! ---- Static, filled once at configure ----
      real(wp), allocatable :: f_cor(:, :)
         !! Cell-centred Coriolis parameter (1/s), from the same
         !! `fill_coriolis_centre` every other slot uses.  Read by
         !! `hj99` only, as `|f|`; the law does not exist at `f = 0`.

      ! ---- Per-step interface state (all device-resident) ----
      real(wp), allocatable :: active(:, :)
         !! Composed solve mask (0/1): `cover_frac` AND wet AND "the
         !! far-field sample found mass".  This is what the kernel's
         !! `cover` argument is given.
      real(wp), allocatable :: t_far(:, :)
         !! Far-field temperature (degC), thickness-weighted over
         !! `far_field_depth`.  Model convention (CT under `cons_abs`).
      real(wp), allocatable :: s_far(:, :)
         !! Far-field salinity (g/kg), same average.  Model convention (SA under `cons_abs`).
      real(wp), allocatable :: theta_far(:, :)
         !! `cons_abs` only (else `(1,1)`): potential temperature (degC) of the far field, the
         !! solver's input.  Per-step scratch, not restart state.
      real(wp), allocatable :: sp_far(:, :)
         !! `cons_abs` only (else `(1,1)`): practical salinity of the far field, same role.
      real(wp), allocatable :: u_far(:, :)
         !! Far-field x velocity at the cell CENTRE (m/s), same average.
      real(wp), allocatable :: v_far(:, :)
         !! Far-field y velocity at the cell CENTRE (m/s), same average.
      real(wp), allocatable :: ustar(:, :)
         !! Melt friction velocity (m/s).
      real(wp), allocatable :: t_b(:, :)
         !! Interface temperature (degC), on the liquidus.  Model convention (CT under
         !! `cons_abs`: the CT of the interface water, `CT(SA_b, theta_b)`).
      real(wp), allocatable :: s_b(:, :)
         !! Interface salinity (g/kg).  Model convention (SA under `cons_abs`).
      real(wp), allocatable :: melt(:, :)
         !! **Canonical** melt mass flux (kg/m^2/s), > 0 melting.
      real(wp), allocatable :: q_ocean(:, :)
         !! Turbulent heat flux ocean → interface (W/m^2), > 0 cools the
         !! ocean.
      real(wp), allocatable :: gamma_t(:, :)
         !! Thermal exchange velocity (m/s) the column's solve converged
         !! on — NOT `par%gamma_t_coeff`, which is the dimensionless
         !! coefficient.  Under `hj99` / `yung25` it is an implicit
         !! function of the converged interface state, so it is stored
         !! rather than re-derived: a diagnostic that rebuilt it from
         !! `u*` alone would report the NEUTRAL value instead of the
         !! stratification-suppressed one.  Zero where inactive.
      real(wp), allocatable :: gamma_s(:, :)
         !! Haline exchange velocity (m/s), same convention.
      integer, allocatable :: status(:, :)
         !! `CAVITY_MELT_*` per column; `CAVITY_MELT_OK` where inactive.
      real(wp), allocatable :: comp_scale(:, :)
         !! Per-cell top-layer thickness RATIO `h_new/h_old` left behind
         !! by the `volume_compensation` sink, exactly `1` everywhere the
         !! sink did not act.  The
         !! removed parcel carries that cell's own concentration, so no
         !! tracer's `c` changes and nothing consumes the ratio; it is kept
         !! as a diagnostic of how much water the sink took.  Allocated with the rest of the slot
         !! (full size iff `enable`); left at `1` when
         !! `volume_comp = CAVITY_VC_NONE`.

      ! ---- Status counters (host scalars, reduced off the device) ----
      integer :: n_nonfinite_step = 0
         !! Active columns returning `NONFINITE_INPUT`/`NONFINITE_STATE`
         !! this step.  **FATAL** — the driver fails loud.
      integer :: n_not_converged_step = 0
         !! Active columns returning `NOT_CONVERGED` this step (zero melt
         !! applied there — the kernel's documented safe state).
      integer :: n_no_root_step = 0
         !! Active columns returning `NO_PHYSICAL_ROOT` this step.
      integer :: n_other_step = 0
         !! Active columns returning any other non-OK status
         !! (`BAD_INPUT`, `NO_CORIOLIS`, `LAW_DOMAIN`, ...).
      integer(int64) :: n_not_converged_total = 0_int64
         !! Running total, drained to the console like
         !! `continuity_t%n_limited_total`.  int64 because a
         !! long run with one stubborn column can exceed 2e9.
      integer(int64) :: n_no_root_total = 0_int64
         !! Running total of `NO_PHYSICAL_ROOT`.
      integer(int64) :: n_other_total = 0_int64
         !! Running total of every other non-OK, non-fatal status.
      integer :: n_thin_step = 0
         !! Columns whose top layer cannot give up the thickness the real-mass path
         !! asks of it without falling through `H_CAVITY_FLOOR` (a freezing column
         !! with `m < 0`, or a compensation sink deeper than the open-ocean top layer).
         !! The withdrawal is clamped to what lies above `H_CAVITY_FLOOR`, and the
         !! count is FATAL, since a clamped withdrawal no longer matches the tracked
         !! mass source.
      integer(int64) :: n_thin_total = 0_int64
         !! Running total of `n_thin_step`, for the record.
      real(wp) :: melt_volume_step = 0.0_wp
         !! Domain-integrated meltwater VOLUME (m^3) added this thermo
         !! step over the INTERIOR (ghosts excluded, globally combined).
         !! Diagnostic + the input the compensation sink spends.
      real(wp) :: open_area = 0.0_wp
         !! Interior wet area (m^2) the ice does NOT cover, globally
         !! combined — the denominator of the uniform sink.
      real(wp) :: comp_withdrawal_step = 0.0_wp
         !! Thickness (m) the compensation sink removed from each open
         !! -ocean column this thermo step; zero when compensation is off.
   contains
      procedure, non_overridable :: init => ocean_cavity_flux_init
      procedure, non_overridable :: destroy => ocean_cavity_flux_destroy
      procedure, non_overridable :: enter_data => ocean_cavity_flux_enter_data
      procedure, non_overridable :: exit_data => ocean_cavity_flux_exit_data
      procedure, non_overridable :: bytes => ocean_cavity_flux_bytes
   end type ocean_cavity_flux_t

contains

   ! ======================================================================
   ! Lifecycle
   ! ======================================================================

   subroutine ocean_cavity_flux_init(this, grid)
      !! Allocate the slot.  Gated on `enable` (latched by
      !! `ocean_state_init_from_config` before this runs), so a run
      !! without a cavity pays only `(1,1)` placeholders.  The two solver-input planes are
      !! gated on `cons_abs` as well.
      class(ocean_cavity_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer :: nx, ny, nx_conv, ny_conv

      if (this%enable) then
         nx = grid%nx_total
         ny = grid%ny_total
      else
         nx = 1
         ny = 1
      end if
      nx_conv = 1
      ny_conv = 1
      if (this%cons_abs) then
         nx_conv = nx
         ny_conv = ny
      end if

      allocate (this%f_cor(nx, ny), source=0.0_wp)
      allocate (this%active(nx, ny), source=0.0_wp)
      allocate (this%t_far(nx, ny), source=0.0_wp)
      allocate (this%s_far(nx, ny), source=0.0_wp)
      allocate (this%theta_far(nx_conv, ny_conv), source=0.0_wp)
      allocate (this%sp_far(nx_conv, ny_conv), source=0.0_wp)
      allocate (this%u_far(nx, ny), source=0.0_wp)
      allocate (this%v_far(nx, ny), source=0.0_wp)
      allocate (this%ustar(nx, ny), source=0.0_wp)
      allocate (this%t_b(nx, ny), source=0.0_wp)
      allocate (this%s_b(nx, ny), source=0.0_wp)
      allocate (this%melt(nx, ny), source=0.0_wp)
      allocate (this%q_ocean(nx, ny), source=0.0_wp)
      allocate (this%gamma_t(nx, ny), source=0.0_wp)
      allocate (this%gamma_s(nx, ny), source=0.0_wp)
      allocate (this%status(nx, ny), source=CAVITY_MELT_OK)
      ! `comp_scale` is a RATIO, so its inert value is 1, not 0 — a
      ! zero-initialised plane would annihilate every passive tracer's
      ! top layer the first time it was applied.
      allocate (this%comp_scale(nx, ny), source=1.0_wp)
      this%is_init = .true.
   end subroutine ocean_cavity_flux_init

   subroutine ocean_cavity_flux_destroy(this)
      !! Release the slot.  `is_init` is cleared FIRST.
      class(ocean_cavity_flux_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%f_cor)) deallocate (this%f_cor)
      if (allocated(this%active)) deallocate (this%active)
      if (allocated(this%t_far)) deallocate (this%t_far)
      if (allocated(this%s_far)) deallocate (this%s_far)
      if (allocated(this%theta_far)) deallocate (this%theta_far)
      if (allocated(this%sp_far)) deallocate (this%sp_far)
      if (allocated(this%u_far)) deallocate (this%u_far)
      if (allocated(this%v_far)) deallocate (this%v_far)
      if (allocated(this%ustar)) deallocate (this%ustar)
      if (allocated(this%t_b)) deallocate (this%t_b)
      if (allocated(this%s_b)) deallocate (this%s_b)
      if (allocated(this%melt)) deallocate (this%melt)
      if (allocated(this%q_ocean)) deallocate (this%q_ocean)
      if (allocated(this%gamma_t)) deallocate (this%gamma_t)
      if (allocated(this%gamma_s)) deallocate (this%gamma_s)
      if (allocated(this%status)) deallocate (this%status)
      if (allocated(this%comp_scale)) deallocate (this%comp_scale)
   end subroutine ocean_cavity_flux_destroy

   subroutine ocean_cavity_flux_enter_data(this)
      !! Type-bound wrapper — delegates to the non-polymorphic impl so
      !! the device-attach map base is the heap object, not a
      !! polymorphic stack box.
      class(ocean_cavity_flux_t), intent(inout) :: this
      select type (this)
      type is (ocean_cavity_flux_t)
         call ocean_cavity_flux_enter_data_impl(this)
      end select
   end subroutine ocean_cavity_flux_enter_data

   subroutine ocean_cavity_flux_enter_data_impl(this)
      !! `copyin` (not `create`) throughout: `f_cor` carries a
      !! configure-time host fill that MUST reach the device, and the
      !! rest carry the zero `init` promised on both toolchains.
      type(ocean_cavity_flux_t), intent(inout) :: this
      !$acc enter data copyin(this%f_cor, this%active, this%t_far, this%s_far, &
      !$acc&                  this%u_far, this%v_far, this%ustar, this%t_b, &
      !$acc&                  this%s_b, this%melt, this%q_ocean, this%gamma_t, &
      !$acc&                  this%gamma_s, this%status, this%comp_scale, &
      !$acc&                  this%theta_far, this%sp_far)
      !$acc update device(this%f_cor, this%active, this%t_far, this%s_far, &
      !$acc&              this%u_far, this%v_far, this%ustar, this%t_b, &
      !$acc&              this%s_b, this%melt, this%q_ocean, this%gamma_t, &
      !$acc&              this%gamma_s, this%status, this%comp_scale, &
      !$acc&              this%theta_far, this%sp_far)
   end subroutine ocean_cavity_flux_enter_data_impl

   subroutine ocean_cavity_flux_exit_data(this)
      class(ocean_cavity_flux_t), intent(inout) :: this
      select type (this)
      type is (ocean_cavity_flux_t)
         call ocean_cavity_flux_exit_data_impl(this)
      end select
   end subroutine ocean_cavity_flux_exit_data

   subroutine ocean_cavity_flux_exit_data_impl(this)
      type(ocean_cavity_flux_t), intent(inout) :: this
      !$acc exit data delete(this%f_cor, this%active, this%t_far, this%s_far, &
      !$acc&                 this%u_far, this%v_far, this%ustar, this%t_b, &
      !$acc&                 this%s_b, this%melt, this%q_ocean, this%gamma_t, &
      !$acc&                 this%gamma_s, this%status, this%comp_scale, &
      !$acc&                 this%theta_far, this%sp_far)
   end subroutine ocean_cavity_flux_exit_data_impl

   pure function ocean_cavity_flux_bytes(this) result(nbytes)
      !! Counted allocatable footprint (0 when unallocated).  One
      !! `arr_bytes` term per array — add one here when an array joins
      !! the type.
      class(ocean_cavity_flux_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%f_cor) &
               + arr_bytes(this%active) &
               + arr_bytes(this%t_far) &
               + arr_bytes(this%s_far) &
               + arr_bytes(this%theta_far) &
               + arr_bytes(this%sp_far) &
               + arr_bytes(this%u_far) &
               + arr_bytes(this%v_far) &
               + arr_bytes(this%ustar) &
               + arr_bytes(this%t_b) &
               + arr_bytes(this%s_b) &
               + arr_bytes(this%melt) &
               + arr_bytes(this%q_ocean) &
               + arr_bytes(this%gamma_t) &
               + arr_bytes(this%gamma_s) &
               + arr_bytes(this%status) &
               + arr_bytes(this%comp_scale)
   end function ocean_cavity_flux_bytes

   ! ======================================================================
   ! Far-field sampling
   ! ======================================================================

   pure subroutine cavity_far_field_impl(nx, ny, nz, far_depth, cover, wet_mask, &
                                         h_layer, c_T, c_S, u_face_x, v_face_y, &
                                         active, t_far, s_far, u_far, v_far)
      !! Thickness-weighted mean of `(T, S, u, v)` over `far_depth` METRES below the
      !! ice base, with a partial last layer. The walk runs `k = nz, 1, -1` (`k = nz`
      !! is the layer against the ice base) and stops when the budget is spent;
      !! `far_depth >= column thickness` gives the whole column.
      !!
      !! Vanished layers (`h <= H_VANISHED`) are skipped, not clamped: they carry no
      !! mass. Velocities are centred per layer from the C-grid faces
      !! (`u_c = 1/2 (u_{i} + u_{i+1})`) before the vertical average; the two orders
      !! differ except for a uniform column. `active` is the composed solve mask
      !! (covered AND wet AND sample has mass); inactive columns get zeroed outputs.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nz
         !! Layer count; `k = nz` is the surface / ice-base layer.
      real(wp), intent(in) :: far_depth
         !! Sampling thickness (m), > 0.
      real(wp), intent(in) :: cover(nx, ny)
         !! Ice-cover fraction (v1 binary).
      real(wp), intent(in) :: wet_mask(nx, ny)
         !! Static wet (1) / land (0) mask.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thickness (m).
      real(wp), intent(in) :: c_T(nx, ny, nz)
         !! `h*T` (degC m).
      real(wp), intent(in) :: c_S(nx, ny, nz)
         !! `h*S` ((g/kg) m).
      real(wp), intent(in) :: u_face_x(nx + 1, ny, nz)
         !! Zonal face velocity (m/s).
      real(wp), intent(in) :: v_face_y(nx, ny + 1, nz)
         !! Meridional face velocity (m/s).
      real(wp), intent(out) :: active(nx, ny)
         !! Composed solve mask, 0 or 1.
      real(wp), intent(out) :: t_far(nx, ny)
         !! Sampled temperature (degC); 0 where inactive.
      real(wp), intent(out) :: s_far(nx, ny)
         !! Sampled salinity (g/kg); 0 where inactive.
      real(wp), intent(out) :: u_far(nx, ny)
         !! Sampled centred x velocity (m/s); 0 where inactive.
      real(wp), intent(out) :: v_far(nx, ny)
         !! Sampled centred y velocity (m/s); 0 where inactive.
      integer :: i, j, k
      real(wp) :: acc_h, acc_t, acc_s, acc_u, acc_v, remain, h, w

      do concurrent(j=1:ny, i=1:nx) &
         local(k, acc_h, acc_t, acc_s, acc_u, acc_v, remain, h, w)
         acc_h = 0.0_wp
         acc_t = 0.0_wp
         acc_s = 0.0_wp
         acc_u = 0.0_wp
         acc_v = 0.0_wp
         remain = far_depth
         if (cover(i, j) > 0.5_wp .and. wet_mask(i, j) > 0.5_wp) then
            do k = nz, 1, -1
               if (remain <= 0.0_wp) exit
               h = h_layer(i, j, k)
               ! the far-field sampler SKIPS a vanished layer entirely (it carries
               ! no water to melt against) rather than weighting a substituted
               ! concentration into the average.
               if (h <= H_VANISHED) cycle
               w = min(h, remain)
               acc_h = acc_h + w
               acc_t = acc_t + w*c_T(i, j, k)
               acc_s = acc_s + w*c_S(i, j, k)
               acc_u = acc_u + w*0.5_wp*(u_face_x(i, j, k) + u_face_x(i + 1, j, k))
               acc_v = acc_v + w*0.5_wp*(v_face_y(i, j, k) + v_face_y(i, j + 1, k))
               remain = remain - w
            end do
         end if
         if (acc_h > 0.0_wp) then
            active(i, j) = 1.0_wp
            t_far(i, j) = acc_t/acc_h
            s_far(i, j) = acc_s/acc_h
            u_far(i, j) = acc_u/acc_h
            v_far(i, j) = acc_v/acc_h
         else
            active(i, j) = 0.0_wp
            t_far(i, j) = 0.0_wp
            s_far(i, j) = 0.0_wp
            u_far(i, j) = 0.0_wp
            v_far(i, j) = 0.0_wp
         end if
      end do
   end subroutine cavity_far_field_impl

   ! ======================================================================
   ! CT/SA <-> theta/SP around the solve (`ts_convention = "cons_abs"` only)
   ! ======================================================================

   ! The far field is averaged in CT/SA (the conserved pair) and converted for the solver; the
   ! interface state is converted back. `t_far`, `s_far`, `t_b`, `s_b` and `s_ice` are ALWAYS in
   ! the model convention, and so are both budgets.
   ! HEAT: `q_ocean` is an energy flux (W/m^2), from the melt law's own `rho_w*c_w`. The apply step
   ! divides by `rho_0*c_p` (`[ocean.eos] c_p`) like any surface flux: no CT factor belongs here.
   ! SALT: the virtual flux, its undo and `w*s_ice` are all SA; only the solver call sees SP.
   ! SA is proportional to SP, so the interface salt balance holds in either.

   ! MELTWATER HEAT (`freshwater = "mass"`) enters at `t_b = CT(SA_b, theta_b)`, the CT of the
   ! interface water. Liquid of salinity `s_ice` at `theta_b` has a CT about 0.1 degC lower
   ! (0.12% of `L_f` at `s_ice = 0`); a solver with one `c_w` does not resolve that.

   pure subroutine cavity_far_to_theta_sp_impl(nx, ny, active, t_far, s_far, theta_far, sp_far)
      !! Solver inputs from the CT/SA far field. A non-finite CT or SA stays non-finite, so the
      !! solver still reports it. Inactive columns get zero.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(in) :: t_far(nx, ny)
         !! Far-field Conservative Temperature (degC).
      real(wp), intent(in) :: s_far(nx, ny)
         !! Far-field Absolute Salinity (g/kg).
      real(wp), intent(out) :: theta_far(nx, ny)
         !! Far-field potential temperature (degC).
      real(wp), intent(out) :: sp_far(nx, ny)
         !! Far-field practical salinity.
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            theta_far(i, j) = pt_from_ct(s_far(i, j), t_far(i, j))
            sp_far(i, j) = sp_from_sr(s_far(i, j))
         else
            theta_far(i, j) = 0.0_wp
            sp_far(i, j) = 0.0_wp
         end if
      end do
   end subroutine cavity_far_to_theta_sp_impl

   pure subroutine cavity_interface_to_ct_sa_impl(nx, ny, active, t_b, s_b)
      !! Interface state from the solver's theta/SP to CT/SA, in place. SA first: the CT of the
      !! interface water needs it. Inactive columns keep the solver's exact zeros.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(inout) :: t_b(nx, ny)
         !! In: potential temperature (degC).  Out: Conservative Temperature (degC).
      real(wp), intent(inout) :: s_b(nx, ny)
         !! In: practical salinity.  Out: Absolute Salinity (g/kg).
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            s_b(i, j) = sr_from_sp(s_b(i, j))
            t_b(i, j) = ct_from_pt(s_b(i, j), t_b(i, j))
         end if
      end do
   end subroutine cavity_interface_to_ct_sa_impl

   ! ======================================================================
   ! Flux delivery
   ! ======================================================================

   pure subroutine cavity_flux_fill_impl(nx, ny, s_ice, active, melt, q_ocean, s_far, &
                                         heat_cavity, salt_cavity)
      !! Fill the two OWNED surface-flux components from the solved interface.
      !! Full overwrite, never `+=`: a `+=` ratchets across outer steps with no bound.
      !!
      !! Signs: the ocean loses the heat the interface takes (`-q_ocean`), and
      !! meltwater dilution of salinity `s_ice` is emulated at fixed column mass by
      !! `-m_mass*(S_far - s_ice)`.
      !!
      !! No wet-mask factor here: `active` carries it, and the assembler multiplies
      !! `Q_heat`/`Q_salt` by `ms%wet_mask` again.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      real(wp), intent(in) :: s_ice
         !! Ice salinity (g/kg).
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(in) :: melt(nx, ny)
         !! Melt mass flux (kg/m^2/s), > 0 melting.
      real(wp), intent(in) :: q_ocean(nx, ny)
         !! Ocean → interface heat flux (W/m^2).
      real(wp), intent(in) :: s_far(nx, ny)
         !! Far-field salinity the solve used (g/kg).
      real(wp), intent(out) :: heat_cavity(nx, ny)
         !! Heat component (W/m^2), positive down into the ocean.
      real(wp), intent(out) :: salt_cavity(nx, ny)
         !! Virtual salt component, positive salinifies.
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         if (active(i, j) > 0.5_wp) then
            heat_cavity(i, j) = -q_ocean(i, j)
            salt_cavity(i, j) = -melt(i, j)*(s_far(i, j) - s_ice)
         else
            heat_cavity(i, j) = 0.0_wp
            salt_cavity(i, j) = 0.0_wp
         end if
      end do
   end subroutine cavity_flux_fill_impl

   ! ======================================================================
   ! Status accounting
   ! ======================================================================

   pure subroutine cavity_status_counts_impl(nx, ny, active, status, n_nonfinite, &
                                             n_not_converged, n_no_root, n_other)
      !! Reduce the per-column status plane into four counts, ON DEVICE.
      !!
      !! `do concurrent ... reduce(+:)` and not `count(...)`: the array
      !! is device-resident under `mem:separate`, and a host intrinsic
      !! would silently read the stale host shadow — the same trap
      !! `continuity_t%n_limited_step` documents.
      !!
      !! Only ACTIVE columns are counted.  An inactive column always
      !! carries `CAVITY_MELT_OK`, but gating the count on the mask
      !! keeps that a property of the caller rather than of the kernel.
      integer, intent(in) :: nx
         !! First dimension.
      integer, intent(in) :: ny
         !! Second dimension.
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      integer, intent(in) :: status(nx, ny)
         !! `CAVITY_MELT_*` per column.
      integer, intent(out) :: n_nonfinite
         !! Count of `NONFINITE_INPUT` + `NONFINITE_STATE`.
      integer, intent(out) :: n_not_converged
         !! Count of `NOT_CONVERGED`.
      integer, intent(out) :: n_no_root
         !! Count of `NO_PHYSICAL_ROOT`.
      integer, intent(out) :: n_other
         !! Count of every other non-OK status.
      integer :: i, j, c_nf, c_nc, c_nr, c_ot

      c_nf = 0
      c_nc = 0
      c_nr = 0
      c_ot = 0
      do concurrent(j=1:ny, i=1:nx) reduce(+:c_nf, c_nc, c_nr, c_ot)
         if (active(i, j) > 0.5_wp) then
            select case (status(i, j))
            case (CAVITY_MELT_OK)
               continue
            case (CAVITY_MELT_NONFINITE_INPUT, CAVITY_MELT_NONFINITE_STATE)
               c_nf = c_nf + 1
            case (CAVITY_MELT_NOT_CONVERGED)
               c_nc = c_nc + 1
            case (CAVITY_MELT_NO_PHYSICAL_ROOT)
               c_nr = c_nr + 1
            case default
               c_ot = c_ot + 1
            end select
         end if
      end do
      n_nonfinite = c_nf
      n_not_converged = c_nc
      n_no_root = c_nr
      n_other = c_ot
   end subroutine cavity_status_counts_impl

   pure function cavity_melt_status_is_fatal(n_nonfinite) result(is_fatal)
      !! Is this step's status tally a FAIL-LOUD condition? Yes for any non-finite
      !! input or intermediate on a covered column: the zero-melt safe state would
      !! hide the corruption. `NOT_CONVERGED` and `NO_PHYSICAL_ROOT` are counted and
      !! warned, not fatal; those columns take the zero-melt safe state.
      !!
      !! Pure, so the suite can assert the decision without provoking `error stop`.
      integer, intent(in) :: n_nonfinite
         !! `n_nonfinite_step` from `cavity_status_counts_impl`.
      logical :: is_fatal
      is_fatal = (n_nonfinite > 0)
   end function cavity_melt_status_is_fatal

   ! ======================================================================
   ! Real freshwater mass
   ! ======================================================================

   pure subroutine cavity_melt_thickness_pair(h0, dh, hn, thin)
      !$acc routine seq
      !! The explicit `h_before -> h_after` PAIR of the melt-with-mass
      !! source in the top live layer: `h_after = h_before + dh`, with a
      !! withdrawal (`dh < 0`) clamped at `H_CAVITY_FLOOR`.  Shared by
      !! `cavity_mass_apply_impl` (which writes `h_after`) and
      !! `cavity_mass_salt_mirror_impl` (the pseudo-salt twin, which must
      !! see the SAME pair), so the tracer deposit and the thickness it
      !! rides on can never diverge.
      real(wp), intent(in) :: h0
         !! Layer thickness before the source (m).
      real(wp), intent(inout) :: dh
         !! In: requested `melt*dt/rho_0`.  Out: the APPLIED thickness
         !! change (`hn - h0`), differing from the request only when the
         !! withdrawal was clamped.
      real(wp), intent(out) :: hn
         !! Layer thickness after the source (m).
      logical, intent(out) :: thin
         !! `.true.` when the withdrawal had to be clamped.
      thin = .false.
      hn = h0 + dh
      if (dh < 0.0_wp .and. hn < H_CAVITY_FLOOR) then
         ! Pin the RESULT at the floor and derive the applied `dh` from it, not the
         ! other way round: `h0 + (H_CAVITY_FLOOR - h0)` can round a ulp below the
         ! floor, the one place a thin-layer gate must never land.
         !
         ! `min(h0, ...)` takes only what sits above the floor. A column already at or
         ! below it has its withdrawal refused (`hn = h0`, `dh = 0`), since setting it
         ! to the floor would invent mass. Gated on `dh < 0`: a melting column adds
         ! mass, and a thin result then was thin on arrival, not this kernel's to fix.
         hn = min(h0, H_CAVITY_FLOOR)
         dh = hn - h0
         thin = .true.
      end if
   end subroutine cavity_melt_thickness_pair

   pure subroutine cavity_mass_apply_impl(nx, ny, nz, dt_over_rho0, inv_rho0_dt, s_ice, &
                                          active, melt, s_far, t_b, &
                                          h_layer, c_S, c_T, &
                                          salt_budget, heat_budget, k_top, n_thin, nghost)
      !! Real-mass top-layer source: add the meltwater VOLUME to `h_layer` at the first live
      !! layer `k_top(i,j)`, replace the virtual salt flux with the real salt `w*s_ice`, and add
      !! the enthalpy `dh*T_b`, mirrored into the surface budget (`dh = m*dt/rho_0`).
      !! `dt_over_rho0` and `inv_rho0_dt` are the same scalar passed twice on purpose: the salt
      !! undo is the exact negation of the stamp only if the two are bit-identical.
      !! Freezing (`m < 0`) withdraws; a top layer that cannot give up `|dh|` above
      !! `H_CAVITY_FLOOR` is clamped and counted (fatal). The clamp is a plain `max`; a non-finite
      !! `melt` is caught upstream. Keep the floor at `H_CAVITY_FLOOR`, not `H_VANISHED`: a layer
      !! left on the marker reads as vanished downstream.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nz
         !! Layer count; `k = nz` is the surface / ice-base layer.
      real(wp), intent(in) :: dt_over_rho0
         !! `dt/rho_0` (m^3 s / kg) — multiplies `melt` to give `dh`.
      real(wp), intent(in) :: inv_rho0_dt
         !! The same `dt/rho_0`, used to undo the surface-flux stamp.
      real(wp), intent(in) :: s_ice
         !! Ice salinity (g/kg).
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask; 1 only on covered, wet, sampled columns.
      real(wp), intent(in) :: melt(nx, ny)
         !! Melt mass flux (kg/m^2/s), > 0 melting.
      real(wp), intent(in) :: s_far(nx, ny)
         !! Far-field salinity (g/kg) the solve used.  The VIRTUAL salt
         !! component `-melt*(s_far - s_ice)` is REBUILT from it here,
         !! with the same expression `cavity_flux_fill_impl` uses, rather
         !! than read back off `sf`: on a covered column the assembler's
         !! open-water factor is exactly zero, so `Q_salt` IS that
         !! component bit for bit, and rebuilding it keeps this kernel
         !! free of the surface-flux slot.
      real(wp), intent(in) :: t_b(nx, ny)
         !! Interface temperature (degC): the temperature the meltwater
         !! joins the column at.
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
         !! Layer thickness (m); only `k = k_top(i,j)` is touched.
      real(wp), intent(inout) :: c_S(nx, ny, nz)
         !! `h*S` ((g/kg) m).
      real(wp), intent(inout) :: c_T(nx, ny, nz)
         !! `h*T` (degC m).
      real(wp), intent(inout) :: salt_budget(nx, ny, nz)
         !! `ms%salt_budget_surface`.
      real(wp), intent(inout) :: heat_budget(nx, ny, nz)
         !! `ms%heat_budget_surface`.
      integer, intent(in) :: k_top(nx, ny)
         !! `ms%k_top` — the first LIVE layer counting down from the
         !! top, `nz` wherever nothing vanishes against the top.  Under
         !! a quasi-geopotential coordinate beneath the shelf `k = nz` is
         !! an inert filler on every covered column: growing IT would put
         !! the meltwater where the remap drain deletes it, and shrinking
         !! it would trip the fatal thin-withdrawal clamp on every column
         !! at once (a filler is already AT the marker).
      integer, intent(out) :: n_thin
         !! Columns whose withdrawal had to be clamped (OWNED cells only
         !! when `nghost` is given, else the whole array).
      integer, intent(in), optional :: nghost
         !! Halo width; the thin tally skips ghosts so it is a per-tile
         !! count of OWNED columns (rank-uniform once summed).
      integer :: i, j, kt, c_thin, ng
      logical :: thin
      real(wp) :: dh, h0, hn, cell_s, cell_t, virt

      ng = 0
      if (present(nghost)) ng = nghost
      c_thin = 0
      do concurrent(j=1:ny, i=1:nx) local(kt, dh, h0, hn, cell_s, cell_t, virt, thin) reduce(+:c_thin)
         if (active(i, j) > 0.5_wp) then
            kt = k_top(i, j)
            h0 = h_layer(i, j, kt)
            dh = melt(i, j)*dt_over_rho0
            call cavity_melt_thickness_pair(h0, dh, hn, thin)
            if (thin .and. i > ng .and. i <= nx - ng .and. j > ng .and. j <= ny - ng) c_thin = c_thin + 1
            virt = -melt(i, j)*(s_far(i, j) - s_ice)
            cell_s = -inv_rho0_dt*virt + dh*s_ice
            cell_t = dh*t_b(i, j)
            h_layer(i, j, kt) = hn
            c_S(i, j, kt) = rdb_conc_add_source_mass(c_S(i, j, kt), h0, hn, cell_s)
            salt_budget(i, j, kt) = salt_budget(i, j, kt) + cell_s
            c_T(i, j, kt) = rdb_conc_add_source_mass(c_T(i, j, kt), h0, hn, cell_t)
            heat_budget(i, j, kt) = heat_budget(i, j, kt) + cell_t
         end if
      end do
      n_thin = c_thin
   end subroutine cavity_mass_apply_impl

   pure subroutine cavity_mass_dilute_impl(nx, ny, nz, dt_over_rho0, active, melt, h_layer, c, k_top)
      !! Dilution of a PASSIVE tracer by the real-mass meltwater: the first
      !! live layer grows `h0 -> hn` (the SAME clamp pair the salt branch
      !! uses) while its content `h*c` is unchanged, so `c -> c*h0/hn`.  Must
      !! run BEFORE `cavity_mass_apply_impl` overwrites `h_layer`.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt_over_rho0
         !! `dt/rho_0` (m^3 s / kg).
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(in) :: melt(nx, ny)
         !! Melt mass flux (kg/m^2/s), > 0 melting.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thickness before the source (m).
      real(wp), intent(inout) :: c(nx, ny, nz)
         !! Passive tracer concentration.
      integer, intent(in) :: k_top(nx, ny)
         !! First live layer from the top.
      integer :: i, j, kt
      logical :: thin
      real(wp) :: h0, hn, dh

      do concurrent(j=1:ny, i=1:nx) local(h0, hn, dh, thin, kt)
         if (active(i, j) > 0.5_wp) then
            ! k_top into a scalar first (ifx offload segfaults at launch on a nested gather).
            kt = k_top(i, j)
            h0 = h_layer(i, j, kt)
            dh = melt(i, j)*dt_over_rho0
            call cavity_melt_thickness_pair(h0, dh, hn, thin)
            c(i, j, kt) = rdb_conc_add_source_mass(c(i, j, kt), h0, hn, 0.0_wp)
         end if
      end do
   end subroutine cavity_mass_dilute_impl

   pure subroutine cavity_mass_salt_mirror_impl(nx, ny, nz, dt_over_rho0, inv_rho0_dt, &
                                                s_ice, active, melt, s_far, h_layer, c, k_top)
      !! Pseudo-salt mirror of the SALT increment in `cavity_mass_apply_impl`, with no budget
      !! accumulation (`budget_id = NONE`). Pseudo-salt is a passive tracer given salinity's
      !! surface salt flux, so it needs the same `w*s_ice` correction, or the deviation would
      !! measure bookkeeping rather than transport-path error (Shao et al. 2016). Same
      !! expression as the salt branch, with the APPLIED (clamped) `dh`, so it is bit-identical.
      integer, intent(in) :: nx
         !! First dimension.
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nz
         !! Layer count.
      real(wp), intent(in) :: dt_over_rho0
         !! `dt/rho_0`.
      real(wp), intent(in) :: inv_rho0_dt
         !! The same `dt/rho_0` (see the sibling's docstring).
      real(wp), intent(in) :: s_ice
         !! Ice salinity (g/kg).
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(in) :: melt(nx, ny)
         !! Melt mass flux (kg/m^2/s).
      real(wp), intent(in) :: s_far(nx, ny)
         !! Far-field salinity (g/kg); the virtual component being
         !! undone is rebuilt from it, exactly as in the sibling.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thickness BEFORE the source: call this mirror BEFORE
         !! `cavity_mass_apply_impl` (which overwrites `h_layer` with the
         !! post-source thickness).  The `h_before -> h_after` pair is
         !! re-derived here by `cavity_melt_thickness_pair`, the SAME
         !! clamp the sibling applies.
      real(wp), intent(inout) :: c(nx, ny, nz)
         !! Pseudo-salt `h*C`.
      integer, intent(in) :: k_top(nx, ny)
         !! The SAME first-live-layer index the salt branch used — the
         !! mirror's whole contract is that its increment is bit-identical
         !! to salinity's, which includes landing on the same row.
      integer :: i, j, kt
      logical :: thin
      real(wp) :: cell_s, virt, h0, hn, dh

      do concurrent(j=1:ny, i=1:nx) local(cell_s, virt, h0, hn, dh, thin, kt)
         if (active(i, j) > 0.5_wp) then
            ! k_top into a scalar first (ifx offload segfaults at launch on a nested gather).
            kt = k_top(i, j)
            h0 = h_layer(i, j, kt)
            dh = melt(i, j)*dt_over_rho0
            call cavity_melt_thickness_pair(h0, dh, hn, thin)
            virt = -melt(i, j)*(s_far(i, j) - s_ice)
            cell_s = -inv_rho0_dt*virt + dh*s_ice
            c(i, j, kt) = rdb_conc_add_source_mass(c(i, j, kt), h0, hn, cell_s)
         end if
      end do
   end subroutine cavity_mass_salt_mirror_impl

   function cavity_mass_melt_volume_efp(nx, ny, nghost, dt_over_rho0, active, melt, areaT) &
      result(tot)
      !! Rank-local meltwater VOLUME (m^3) added this step, as an EFP reproducing sum of
      !! `melt*dt/rho_0 * areaT` over the OWNED cells of the active columns. Combine
      !! ranks with `grid_allreduce_efp_list`: a plain float sum depends on the
      !! decomposition. `melt*dt_over_rho0` uses the same scalar and order as the apply
      !! kernel's `dh`. Ghosts are excluded, as in `ocean_accumulate_mass_out`.
      !!
      !! Device: one small `!$acc parallel loop` reduction with the console's integer
      !! accumulators. A NaN/Inf summand sets the poison counter, so the result is NaN,
      !! not a plausible finite number.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nghost
         !! Halo width to exclude on every side.
      real(wp), intent(in) :: dt_over_rho0
         !! `dt/rho_0`.
      real(wp), intent(in) :: active(nx, ny)
         !! Composed solve mask.
      real(wp), intent(in) :: melt(nx, ny)
         !! Melt mass flux (kg/m^2/s).
      real(wp), intent(in) :: areaT(nx, ny)
         !! Cell area (m^2).
      type(efp_t) :: tot
      integer :: i, j, i_lo, i_hi, j_lo, j_hi
      integer(int64) :: e1, e2, e3, e4, e5, e6, epoison
      integer(int64) :: d1, d2, d3, d4, d5, d6, dpoison
      integer(int64) :: bins(EFP_DIGITS)
      real(real64) :: val

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      if (int(i_hi - i_lo + 1, int64)*int(j_hi - j_lo + 1, int64) > EFP_MAX_SUMMANDS) then
         error stop "cavity_mass_melt_volume_efp: cell count exceeds EFP_MAX_SUMMANDS"
      end if
      e1 = 0_int64
      e2 = 0_int64
      e3 = 0_int64
      e4 = 0_int64
      e5 = 0_int64
      e6 = 0_int64
      epoison = 0_int64
      !$acc parallel loop collapse(2) reduction(+:e1,e2,e3,e4,e5,e6,epoison) &
      !$acc&         private(val, d1, d2, d3, d4, d5, d6, dpoison) present(active, melt, areaT)
      do j = j_lo, j_hi
         do i = i_lo, i_hi
            val = 0.0_real64
            if (active(i, j) > 0.5_wp) then
               val = real(melt(i, j)*dt_over_rho0*areaT(i, j), real64)
            end if
            call efp_decompose_impl(val, d1, d2, d3, d4, d5, d6, dpoison)
            e1 = e1 + d1
            e2 = e2 + d2
            e3 = e3 + d3
            e4 = e4 + d4
            e5 = e5 + d5
            e6 = e6 + d6
            epoison = epoison + dpoison
         end do
      end do
      bins = [e1, e2, e3, e4, e5, e6]
      call efp_carry(bins)
      tot%v = bins
      tot%poison = epoison
   end function cavity_mass_melt_volume_efp

   pure function cavity_open_area_efp(nx, ny, nghost, wet_mask, cover_frac, areaT) result(tot)
      !! RANK-LOCAL open-ocean AREA (m^2) as an EFP sum over OWNED cells:
      !! the wet area the ice does NOT cover.  Configure-time only, on
      !! HOST arrays before `enter_data` (a plain host loop, no device
      !! code); the wet mask and the v1 binary cover are static, so the
      !! area is computed once.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nghost
         !! Halo width to exclude on every side.
      real(wp), intent(in) :: wet_mask(nx, ny)
         !! Static wet (1) / land (0) mask.
      real(wp), intent(in) :: cover_frac(nx, ny)
         !! Ice-cover fraction (v1 binary).
      real(wp), intent(in) :: areaT(nx, ny)
         !! Cell area (m^2).
      type(efp_t) :: tot
      integer :: i, j
      tot%v = 0_int64
      tot%poison = 0_int64
      if (int(nx - 2*nghost, int64)*int(ny - 2*nghost, int64) > EFP_MAX_SUMMANDS) then
         tot%poison = 1_int64   ! surfaces as NaN: the bins could overflow
         return
      end if
      do j = nghost + 1, ny - nghost
         do i = nghost + 1, nx - nghost
            if (wet_mask(i, j) > 0.5_wp .and. cover_frac(i, j) < 0.5_wp) then
               tot = efp_plus(tot, efp_from_real(real(areaT(i, j), real64)))
            end if
         end do
      end do
   end function cavity_open_area_efp

   subroutine ocean_cavity_set_open_area(cav, grid, metrics, wet_mask)
      !! Configure-time: store the GLOBAL open-ocean area in
      !! `cav%open_area`, exact and layout-independent (EFP over owned
      !! cells, one collective, converted to real once).  Collective on a
      !! tiled grid (rank-uniform call: the caller keys it on config).
      !! Host data only (before the device map).
      type(ocean_cavity_flux_t), intent(inout) :: cav
         !! The cavity slot; writes `open_area`.
      type(hgrid_t), intent(in) :: grid
         !! Horizontal grid.
      type(ocean_metrics_t), intent(in) :: metrics
         !! `cover_frac`, `areaT`.
      real(wp), intent(in) :: wet_mask(:, :)
         !! `multilayer%wet_mask`.
      type(efp_t) :: loc(1), glob(1)
      loc(1) = cavity_open_area_efp(grid%nx_total, grid%ny_total, grid%nghost, wet_mask, &
                                    metrics%cover_frac, metrics%areaT)
      call grid_allreduce_efp_list(grid, loc, glob, 1)
      cav%open_area = real(efp_to_real(glob(1)), wp)
   end subroutine ocean_cavity_set_open_area

   pure function cavity_comp_withdrawal(vol_melt, area_open) result(dw)
      !! The uniform per-unit-area thickness the `uniform_open_ocean`
      !! sink removes: `vol_melt/area_open`, and exactly zero when there
      !! is no open ocean to remove it from (a fully ice-covered domain —
      !! the sink then does nothing rather than dividing by zero, and the
      !! volume stays in, which the mass budget reports honestly as a
      !! growing total).
      !!
      !! `pure`, separate from the kernels, so the test suite can assert
      !! the arithmetic and the no-open-ocean fallback directly.
      real(wp), intent(in) :: vol_melt
         !! Meltwater volume this step (m^3); either sign.
      real(wp), intent(in) :: area_open
         !! Uncovered wet area (m^2), >= 0.
      real(wp) :: dw
      if (area_open > H_DIV_EPS) then
         dw = vol_melt/area_open
      else
         dw = 0.0_wp
      end if
   end function cavity_comp_withdrawal

   pure subroutine cavity_comp_apply_impl(nx, ny, nz, dw, wet_mask, cover_frac, &
                                          h_layer, c_S, c_T, &
                                          salt_budget, heat_budget, scale, n_thin, nghost)
      !! The `volume_compensation = "uniform_open_ocean"` sink: remove `dw` metres of the
      !! top layer from every wet cell the ice does not cover. The removed parcel carries
      !! that cell's own `T` and `S`, so `c` is left untouched in every tracer (passive
      !! ones included); the content `h*c` falls with the thickness and the budget books
      !! it. `h_new/h_old` is published in `scale` as a diagnostic.
      !!
      !! Salt and heat increments are mirrored into the surface budgets, since the parcel
      !! carries salt out of the domain. Same `H_CAVITY_FLOOR` clamp, count and fatal
      !! policy as the mass source.
      integer, intent(in) :: nx
         !! First dimension (ghosts included).
      integer, intent(in) :: ny
         !! Second dimension.
      integer, intent(in) :: nz
         !! Layer count; only `k = nz` is touched.
      real(wp), intent(in) :: dw
         !! Thickness (m) to remove from each open-ocean column.
      real(wp), intent(in) :: wet_mask(nx, ny)
         !! Static wet (1) / land (0) mask.
      real(wp), intent(in) :: cover_frac(nx, ny)
         !! Ice-cover fraction (v1 binary).
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
         !! Layer thickness (m).
      real(wp), intent(in) :: c_S(nx, ny, nz)
         !! Salinity concentration (read only: the sink removes water at its own S).
      real(wp), intent(in) :: c_T(nx, ny, nz)
         !! Temperature concentration (read only).
      real(wp), intent(inout) :: salt_budget(nx, ny, nz)
         !! `ms%salt_budget_surface`.
      real(wp), intent(inout) :: heat_budget(nx, ny, nz)
         !! `ms%heat_budget_surface`.
      real(wp), intent(out) :: scale(nx, ny)
         !! `h_new/h_old` where the sink acted, exactly 1 elsewhere.
      integer, intent(out) :: n_thin
         !! Columns whose withdrawal had to be clamped (OWNED cells only
         !! when `nghost` is given).
      integer, intent(in), optional :: nghost
         !! Halo width; the tally skips ghosts.
      integer :: i, j, c_thin, ng
      real(wp) :: h0, hn, d, f, cell_s, cell_t, p_new, p_old

      ng = 0
      if (present(nghost)) ng = nghost
      c_thin = 0
      do concurrent(j=1:ny, i=1:nx) local(h0, hn, d, f, cell_s, cell_t, p_new, p_old) reduce(+:c_thin)
         if (wet_mask(i, j) > 0.5_wp .and. cover_frac(i, j) < 0.5_wp) then
            h0 = h_layer(i, j, nz)
            d = dw
            hn = h0 - d
            if (hn < H_CAVITY_FLOOR) then
               ! Same floor and same refusal rule as the mass source: pin
               ! the RESULT (never the increment — `h0 - (h0 - floor)`
               ! rounds and can land a ulp below), take only what sits
               ! ABOVE the floor, and take nothing at all from a column
               ! already at or below it (`min(h0, ...)`, so `hn <= h0`
               ! always and the sink can never become a deposit).
               hn = min(h0, H_CAVITY_FLOOR)
               if (i > ng .and. i <= nx - ng .and. j > ng .and. j <= ny - ng) c_thin = c_thin + 1
            end if
            if (h0 > H_DIV_EPS) then
               f = hn/h0
            else
               f = 1.0_wp
            end if
            ! The sink removes water AT the layer's own concentration, so `c`
            ! is untouched; the budget books the content it carries out
            ! (two standalone products so it telescopes with the console total).
            p_new = c_S(i, j, nz)*hn
            p_old = c_S(i, j, nz)*h0
            cell_s = p_new - p_old
            p_new = c_T(i, j, nz)*hn
            p_old = c_T(i, j, nz)*h0
            cell_t = p_new - p_old
            h_layer(i, j, nz) = hn
            salt_budget(i, j, nz) = salt_budget(i, j, nz) + cell_s
            heat_budget(i, j, nz) = heat_budget(i, j, nz) + cell_t
            scale(i, j) = f
         else
            scale(i, j) = 1.0_wp
         end if
      end do
      n_thin = c_thin
   end subroutine cavity_comp_apply_impl

   pure function cavity_mass_thin_is_fatal(n_thin) result(is_fatal)
      !! Is this step's clamped-withdrawal tally a FAIL-LOUD condition? Yes, on any count:
      !! a clamped withdrawal no longer matches the tracked mass source, so the console's
      !! `Mass Error` would stop measuring a leak while still printing as one. `h` is
      !! clamped before the abort, so the state handed to it is finite.
      !!
      !! Pure, like `cavity_melt_status_is_fatal`, so the suite can assert the decision.
      integer, intent(in) :: n_thin
         !! `n_thin_step`.
      logical :: is_fatal
      is_fatal = (n_thin > 0)
   end function cavity_mass_thin_is_fatal

   subroutine ocean_cavity_mass_step(grid, metrics, cav, ms, dt, weight, active)
      !! Real-freshwater MASS update: one call per RK2 stage at THERMO cadence, right after
      !! `ocean_surface_flux_apply_tracers`. Three things must line up: the same melt value
      !! (`melt(n)` rode `Q_salt`/`Q_heat` through the stage's apply); the same stage weight as
      !! the budget accumulator (`ssp_rk2` applies both stages, `pred_corr` only the corrector);
      !! and the barotropic mode seeing the source (`derive_bt_from_layers` rebuilds `bt_eta`
      !! from the layer thicknesses each stage). It runs before vertical mixing; the ALE remap
      !! redistributes the volume after `rk2_average`. Not `pure` (logs, fails loud, mutates
      !! `ms%mass_src`); its six kernels are `pure`. `mem:separate`: slots' `enter_data` maps.
      use pic_logger, only: global_logger
      use pic_strings, only: to_string
      use rdb_error_ring, only: fail
      use rdb_ocean_status, only: OCEAN_STATUS_ERR_SETUP
      type(hgrid_t), intent(in) :: grid
         !! Horizontal grid (`nx_total`/`ny_total`/`nghost`).
      type(ocean_metrics_t), intent(in) :: metrics
         !! Reads `areaT`.
      type(ocean_cavity_flux_t), intent(inout) :: cav
         !! The cavity-melt slot; reads `melt`/`active`/`t_b`, writes
         !! `comp_scale` and the thin counters.
      type(multilayer_state_t), intent(inout) :: ms
         !! Writes `h_layer(:,:,nz)`, the S/T/passive tracer loads, the
         !! two surface budget contributors and `mass_src`.
      real(wp), intent(in) :: dt
         !! Thermo timestep (s) — the same `therm_dt` the surface-flux
         !! apply was given.
      real(wp), intent(in) :: weight
         !! Per-stage weight for the `mass_src` accumulator (0.5 per
         !! SSP-RK2 stage; 0 / 1 for the pred_corr predictor /
         !! corrector), matching `ocean_accumulate_mass_out`.
      logical, intent(in), optional :: active
         !! Thermo-cadence gate.  Present-and-false ⇒ early return;
         !! absent ⇒ run.
      integer :: nx, ny, nz, idx_t, idx_s, idx_ps, it, n_thin_src, n_thin_comp
      real(wp) :: dt_over_rho0, vol_melt, area_open, dw, share
      type(efp_t) :: loc(1), glob(1)
      logical :: owns_source
      integer(int64) :: thin_loc, thin_glob
      integer(int64), parameter :: THIN_PACK = 4294967296_int64

      if (.not. cav%is_init) return
      if (.not. cav%enable) return
      if (cav%freshwater /= CAVITY_FW_MASS) return
      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. allocated(ms%tracers)) return
      idx_t = ms%idx_temperature
      idx_s = ms%idx_salinity
      if (idx_t <= 0 .or. idx_s <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      idx_ps = ms%idx_pseudo_salt
      dt_over_rho0 = dt/cav%rho0

      ! (1) The melt volume the budget tracks and the open-ocean area the
      ! sink spends it over.  ONE code path on every rank count: the
      ! volume is an EFP reproducing sum over owned cells combined by one
      ! EFP collective (so it is bit-identical on any layout), the area is
      ! the static configure-time value (`ocean_cavity_set_open_area`).
      loc(1) = cavity_mass_melt_volume_efp(nx, ny, grid%nghost, dt_over_rho0, cav%active, &
                                           cav%melt, metrics%areaT)
      call grid_allreduce_efp_list(grid, loc, glob, 1)
      vol_melt = real(efp_to_real(glob(1)), wp)
      area_open = cav%open_area
      cav%melt_volume_step = vol_melt

      ! (2) The source.
      ! The pseudo-salt mirror goes FIRST: it needs the pre-source thickness
      ! to form its own `h_before -> h_after` pair (the apply overwrites it).
      if (idx_ps > 0) then
         call cavity_mass_salt_mirror_impl(nx, ny, nz, dt_over_rho0, dt_over_rho0, &
                                           cav%s_ice, cav%active, cav%melt, &
                                           cav%s_far, ms%h_layer, ms%tracers(idx_ps)%c, ms%k_top)
      end if
      do it = 1, size(ms%tracers)
         if (it == idx_t .or. it == idx_s .or. it == idx_ps) cycle
         if (.not. allocated(ms%tracers(it)%c)) cycle
         call cavity_mass_dilute_impl(nx, ny, nz, dt_over_rho0, cav%active, cav%melt, &
                                      ms%h_layer, ms%tracers(it)%c, ms%k_top)
      end do
      call cavity_mass_apply_impl(nx, ny, nz, dt_over_rho0, dt_over_rho0, cav%s_ice, &
                                  cav%active, cav%melt, cav%s_far, cav%t_b, &
                                  ms%h_layer, ms%tracers(idx_s)%c, ms%tracers(idx_t)%c, &
                                  ms%salt_budget_surface, ms%heat_budget_surface, &
                                  ms%k_top, n_thin_src, grid%nghost)
      ! The console SUMS `mass_src` over ranks, so the GLOBAL source is
      ! booked on exactly one tile -- the one holding global cell (1,1)
      ! (every other tile adds zero); a serial run is that tile.
      owns_source = (grid%i_offset_global == 0 .and. grid%j_offset_global == 0)
      share = 0.0_wp
      if (owns_source) share = weight*RHO_WATER*vol_melt
      ms%mass_src = ms%mass_src + share

      ! (3) The sink, when the knob asks for it.
      n_thin_comp = 0
      cav%comp_withdrawal_step = 0.0_wp
      if (cav%volume_comp == CAVITY_VC_UNIFORM_OPEN) then
         dw = cavity_comp_withdrawal(vol_melt, area_open)
         cav%comp_withdrawal_step = dw
         call cavity_comp_apply_impl(nx, ny, nz, dw, ms%wet_mask, metrics%cover_frac, &
                                     ms%h_layer, ms%tracers(idx_s)%c, &
                                     ms%tracers(idx_t)%c, ms%salt_budget_surface, &
                                     ms%heat_budget_surface, cav%comp_scale, n_thin_comp, grid%nghost)
         ! NOTE: the sink stays on `k = nz`, not routed through `k_top`. Its gate is
         ! `cover_frac < 0.5`, so it acts only on open-ocean columns, where `z_top = 0`
         ! and `k_top = nz`; routing it would be a no-op. Passive tracers need no rescale:
         ! the sink removes water at its own concentration. The removed volume is
         ! `dw*area_open`, the product the withdrawal used, so with no clamping the domain
         ! mass is constant.
         share = 0.0_wp
         if (owns_source) share = weight*RHO_WATER*dw*area_open
         ms%mass_src = ms%mass_src - share
      end if

      ! (4) Accounting, then fail loud.
      ! Rank-uniform verdict: both tallies count OWNED columns of this tile
      ! only, so reduce them (two integers per thermo step, 'mass' mode only;
      ! an identity on an untiled grid) and let EVERY rank decide and fail
      ! together instead of one rank stopping while the rest hang in the
      ! next collective.
      ! ONE reduction: the two counts are packed into one int64 (comp in the
      ! high 32 bits; each count is far below 2**31).
      thin_loc = int(n_thin_src, int64) + int(n_thin_comp, int64)*THIN_PACK
      call grid_allreduce_sum_i8(grid, thin_loc, thin_glob)
      n_thin_src = int(modulo(thin_glob, THIN_PACK))
      n_thin_comp = int(thin_glob/THIN_PACK)
      cav%n_thin_step = n_thin_src + n_thin_comp
      cav%n_thin_total = cav%n_thin_total + int(cav%n_thin_step, int64)
      if (cavity_mass_thin_is_fatal(cav%n_thin_step)) then
         call global_logger%error("cavity real freshwater: "// &
                                  to_string(n_thin_src)//" melt column(s) and "// &
                                  to_string(n_thin_comp)//" compensation column(s) "// &
                                  "could not give up the requested thickness")
         call fail("[ocean.cavity_melt] freshwater='mass': "// &
                   to_string(cav%n_thin_step)//" column(s) would have been driven "// &
                   "below H_CAVITY_FLOOR (2*H_VANISHED) by the top-layer "// &
                   "withdrawal (a freezing "// &
                   "column thinner than |m|*dt/rho_0, or a compensation sink "// &
                   "deeper than the open-ocean top layer).  The withdrawal was "// &
                   "clamped so the state stays finite, but a clamped withdrawal "// &
                   "no longer matches the tracked mass source, so the console's "// &
                   "Mass Error would stop being a leak measurement while still "// &
                   "being printed as one.  Use a thicker top layer (a coordinate "// &
                   "with a larger surface target), a shorter dt, or "// &
                   "volume_compensation='none'.", code=OCEAN_STATUS_ERR_SETUP)
      end if
   end subroutine ocean_cavity_mass_step

   ! ======================================================================
   ! The driver
   ! ======================================================================

   subroutine ocean_cavity_flux_step(grid, cav, metrics, ms, eos, sf, active, ierr)
      !! One cavity basal-melt update: sample the far field, solve the interface on every covered
      !! column, deliver the two owned surface-flux components, and account for solver status.
      !! Called at THERMO cadence from `engine_step_finalize`, immediately before
      !! `ocean_surface_flux_assemble`, which must see the components written here. Tracers see
      !! the fluxes one outer step later. Not `pure` (logs; fails loud on a non-finite column).
      !! `mem:separate`: arrays are mapped by their slots' `enter_data`; `ms%tracers(idx)%c` is
      !! dereferenced on the host first.
      use pic_logger, only: global_logger
      use pic_strings, only: to_string
      use rdb_error_ring, only: fail
      use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
      use rdb_grid_reduce, only: grid_allreduce_sum_i8
      type(hgrid_t), intent(in) :: grid
         !! Horizontal grid (for `nx_total`/`ny_total`).
      type(ocean_cavity_flux_t), intent(inout) :: cav
         !! The cavity-melt slot.
      type(ocean_metrics_t), intent(in) :: metrics
         !! Reads `cover_frac` only.
      type(multilayer_state_t), intent(in) :: ms
         !! Reads `h_layer`, the S/T tracer loads, the face velocities,
         !! `p_top` (THE interface pressure) and `wet_mask`.
      type(eos_t), intent(in) :: eos
         !! Model EOS handle: the T/S convention, and under `pot_prac` the liquidus
         !! (`cavity_liquidus_eos`).  Flat POD, by value.
      type(ocean_surface_flux_t), intent(inout) :: sf
         !! Writes `heat_cavity`/`salt_cavity` and latches
         !! `has_heat`/`has_salt` host-side.
      logical, intent(in), optional :: active
         !! Thermo-cadence gate.  Present-and-false ⇒ early return;
         !! absent ⇒ run (the `ocean_surface_flux_assemble` convention).
      integer, intent(out), optional :: ierr
         !! `OCEAN_STATUS_OK`, or `OCEAN_STATUS_ERR_SETUP` after a non-finite
         !! column.  The count is reduced over the tiles, so EVERY rank
         !! gets the same verdict; a present `ierr` lets the driver abort
         !! ALL ranks (`comm_env_abort`) instead of this rank `error stop`-ping while the others block in
         !! the next collective.  Absent ⇒ `error stop` (single-rank callers).
      integer :: nx, ny, nz, idx_t, idx_s
      integer(int64) :: nf_loc, nf_glob
      type(eos_t) :: eos_melt

      if (present(ierr)) ierr = OCEAN_STATUS_OK
      if (.not. cav%is_init) return
      if (.not. cav%enable) return
      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. allocated(ms%tracers)) return
      idx_t = ms%idx_temperature
      idx_s = ms%idx_salinity
      if (idx_t <= 0 .or. idx_s <= 0) return

      if (cav%cons_abs .neqv. (eos%ts_convention == TS_CONS_ABS)) then
         call fail("[ocean.cavity_melt]: the melt slot and the EOS handle disagree on "// &
                   "[ocean.eos] ts_convention, so CT/SA and theta/SP would be mixed in the "// &
                   "solve.  Latch cavity_flux%cons_abs before the slot is initialised.", &
                   ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      eos_melt = cavity_liquidus_eos(eos)

      call cavity_far_field_impl(nx, ny, nz, cav%far_field_depth, &
                                 metrics%cover_frac, ms%wet_mask, ms%h_layer, &
                                 ms%tracers(idx_t)%c, ms%tracers(idx_s)%c, &
                                 ms%u_face_x_layer, ms%v_face_y_layer, &
                                 cav%active, cav%t_far, cav%s_far, cav%u_far, cav%v_far)

      if (cav%cons_abs) then
         call cavity_far_to_theta_sp_impl(nx, ny, cav%active, cav%t_far, cav%s_far, &
                                          cav%theta_far, cav%sp_far)
         call cavity_melt_columns_2d(nx, ny, cav%active, cav%theta_far, cav%sp_far, ms%p_top, &
                                     cav%u_far, cav%v_far, sp_from_sr(cav%s_ice), cav%f_cor, &
                                     cav%cdrag_top, cav%u_tide, cav%ustar_min, &
                                     cav%par, cav%ice, eos_melt, cav%const, &
                                     cav%ustar, cav%t_b, cav%s_b, cav%melt, cav%q_ocean, &
                                     cav%gamma_t, cav%gamma_s, cav%status)
         call cavity_interface_to_ct_sa_impl(nx, ny, cav%active, cav%t_b, cav%s_b)
      else
         call cavity_melt_columns_2d(nx, ny, cav%active, cav%t_far, cav%s_far, ms%p_top, &
                                     cav%u_far, cav%v_far, cav%s_ice, cav%f_cor, &
                                     cav%cdrag_top, cav%u_tide, cav%ustar_min, &
                                     cav%par, cav%ice, eos_melt, cav%const, &
                                     cav%ustar, cav%t_b, cav%s_b, cav%melt, cav%q_ocean, &
                                     cav%gamma_t, cav%gamma_s, cav%status)
      end if

      call cavity_flux_fill_impl(nx, ny, cav%s_ice, cav%active, cav%melt, cav%q_ocean, &
                                 cav%s_far, sf%heat_cavity, sf%salt_cavity)

      ! Latch the has_* flags on the host, never from a device reduction.
      ! Keep them latched for the run: melt can reach zero, but changing
      ! the flags would alter the apply-path operand count.
      sf%has_heat = .true.
      sf%has_salt = .true.

      call cavity_status_counts_impl(nx, ny, cav%active, cav%status, &
                                     cav%n_nonfinite_step, cav%n_not_converged_step, &
                                     cav%n_no_root_step, cav%n_other_step)
      cav%n_not_converged_total = cav%n_not_converged_total &
                                  + int(cav%n_not_converged_step, int64)
      cav%n_no_root_total = cav%n_no_root_total + int(cav%n_no_root_step, int64)
      cav%n_other_total = cav%n_other_total + int(cav%n_other_step, int64)

      ! Rank-uniform verdict: the non-finite count is per TILE, so reduce it
      ! (one integer per thermo step, melt on only: every early return above
      ! is config-uniform; an identity on an untiled grid).  EVERY rank then
      ! reports the same failure, whichever caller (driver, API, bench, test)
      ! handles `ierr`.
      nf_loc = int(cav%n_nonfinite_step, int64)
      call grid_allreduce_sum_i8(grid, nf_loc, nf_glob)
      cav%n_nonfinite_step = int(nf_glob)

      if (cavity_melt_status_is_fatal(cav%n_nonfinite_step)) then
         call fail("[ocean.cavity_melt]: "//to_string(cav%n_nonfinite_step)// &
                   " ice-covered column(s) fed the basal-melt solver a non-finite "// &
                   "far-field temperature, salinity, velocity or interface pressure "// &
                   "(CAVITY_MELT_NONFINITE_*).  The kernel's safe state is zero melt, "// &
                   "which would hide an already-corrupt column behind a plausible "// &
                   "run, so this is fatal.  NOT_CONVERGED / NO_PHYSICAL_ROOT are "// &
                   "counted and warned instead.", ierr, OCEAN_STATUS_ERR_SETUP)
         return
      end if

      if (cav%n_not_converged_step > 0 .or. cav%n_no_root_step > 0 .or. &
          cav%n_other_step > 0) then
         call global_logger%warning("cavity melt: zero melt applied on "// &
                                    to_string(cav%n_not_converged_step)// &
                                    " non-converged, "//to_string(cav%n_no_root_step)// &
                                    " no-physical-root and "// &
                                    to_string(cav%n_other_step)// &
                                    " otherwise-refused column(s) this step")
      end if
   end subroutine ocean_cavity_flux_step

#include "rdb_tracer_conc.inc"

end module rdb_ocean_cavity_flux
