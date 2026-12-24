!! Sea-ice initial-condition path (analytic).
module rdb_ice_init
   !! Seeds `ocean_sea_ice_t`'s category prognostics (`part_size`, `m_ice`, `m_snow`, `enth_ice`,
   !! `enth_snow`, `sal_ice`) from `[ocean.ice_ic]`, so a run can start with a live ice pack. Modes:
   !! `"zero"` (default, no-op), `"uniform"` (scalar concentration and thickness on all wet cells),
   !! `"latitudes"` (SIS2 `initialize_concentration_from_latitudes`, `SIS_state_initialization.F90:489-531`:
   !! 0/1 step at `arctic_edge`/`antarctic_edge` off `metrics%geolatT`; defaults +-91 give no ice).
   !!
   !! Host-side, called once before `ocean_state_enter_data`: no device kernel, since a host array
   !! round-tripped through the device on `-stdpar=gpu` was a measured regression.
   !!
   !! `m_ice = ICE_RHO_ICE*h_ice` [kg/m^2]: per unit ICE-covered area at `ncat>1` (not times `conc`),
   !! per unit CELL area at `ncat==1` (`part_size(:,:,0)` stays 1). Bins against `ice%mh_lim` via
   !! `ice_ic_target_category` (the same bounds `ice_adjust_categories` uses); never re-derive the
   !! bounds from `ncat`.
   !!
   !! `enth_ice`/`enth_snow` come from `t_ice` via the exact `ice_enth_from_ts` inversion; snow is
   !! fresh (`ice_enth_from_ts(t_ice, 0.0)`). `sal_ice = s_ice`.
   !!
   !! `enth_ice`/`sal_ice` are BOTTOM-UP (k=1 is ice bottom), opposite to `rdb_ice_column`'s top-down order.
   !!
   !! Divergences from SIS2: no `ice_adjust_categories` call (device kernel; IC runs before
   !! `enter_data`), empty categories get `m_ice = 0` rather than a placeholder mass, one bulk salinity
   !! and temperature, no file-backed ICs.
   !!
   !! `"zero"` returns before touching any array, so restart bytes are unchanged.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ice_column, only: ICE_RHO_ICE, ICE_RHO_SNOW, ICE_BULK_SALINITY
   use rdb_ice_enthalpy, only: ice_enth_from_ts
   use rdb_ice_state, only: ocean_sea_ice_t, ice_select_mask
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   implicit none
   private

   public :: ice_ic_params_t
   public :: ice_ic_params_from_config
   public :: ice_ic_parse_conc_config
   public :: ice_ic_target_category
   public :: ice_init_apply
   public :: ICE_IC_CONC_ZERO, ICE_IC_CONC_UNIFORM, ICE_IC_CONC_LATITUDES, ICE_IC_CONC_INVALID

   integer, parameter :: ICE_IC_CONC_ZERO = 0
      !! Default: no-op, bit-identical.
   integer, parameter :: ICE_IC_CONC_UNIFORM = 1
      !! Scalar concentration/thickness/salinity/temperature everywhere wet.
   integer, parameter :: ICE_IC_CONC_LATITUDES = 2
      !! SIS2 polar-cap analytic form off `metrics%geolatT`.
   integer, parameter :: ICE_IC_CONC_INVALID = -1
      !! Sentinel for an unrecognised `conc_config` string (a `pure` function cannot `error stop`;
      !! `validate_config` turns this into a `logger%error`).

   type :: ice_ic_params_t
      !! Sea-ice IC scalar knob bundle, built ONCE from `[ocean.ice_ic]` via `ice_ic_params_from_config`;
      !! every field a plain scalar (no derived-type deref inside the host loop).
      integer  :: conc_config = ICE_IC_CONC_ZERO
         !! Parsed `conc_config` enum (`ICE_IC_CONC_*`).
      real(wp) :: conc = 0.0_wp
         !! Uniform-mode concentration [0,1] (nondim).
      real(wp) :: h_ice = 0.0_wp
         !! Ice thickness (m) where seeded — SIS2 `ICE_INIT_MASS` as a
         !! thickness.
      real(wp) :: h_snow = 0.0_wp
         !! Snow thickness (m) where seeded — SIS2 `SNOW_INIT_MASS` as a
         !! thickness.
      real(wp) :: t_ice = -4.0_wp
         !! Ice/snow temperature (degC) — SIS2 `ICE_TEMPERATURE_IC`
         !! default.
      real(wp) :: s_ice = ICE_BULK_SALINITY
         !! Ice bulk salinity (PSU) — SIS2 `ICE_SALINITY_IC` default,
         !! which matches `ocean_sea_ice_init`'s own `sal_ice` source
         !! value, so `"uniform"` at the default `s_ice` leaves `sal_ice`
         !! unchanged.
      real(wp) :: arctic_edge = 91.0_wp
         !! `"latitudes"` Arctic edge (degrees_north) — SIS2
         !! `ARCTIC_ICE_EDGE_IC` default (no cell qualifies).
      real(wp) :: antarctic_edge = -91.0_wp
         !! `"latitudes"` Antarctic edge (degrees_north) — SIS2
         !! `ANTARCTIC_ICE_EDGE_IC` default (no cell qualifies).
   end type ice_ic_params_t

contains

   ! =====================================================================
   ! Enum parse + params constructor
   ! =====================================================================

   pure function ice_ic_parse_conc_config(s) result(mode)
      !! `"zero"`/`"uniform"`/`"latitudes"` -> `ICE_IC_CONC_*`; any other string -> `ICE_IC_CONC_INVALID`
      !! (a `pure` function cannot abort, so `validate_config` V8 turns the sentinel into a
      !! `logger%error`; `nml_enum allowed=` is the first line of defence).
      character(len=*), intent(in) :: s
      integer :: mode

      select case (trim(s))
      case ("zero")
         mode = ICE_IC_CONC_ZERO
      case ("uniform")
         mode = ICE_IC_CONC_UNIFORM
      case ("latitudes")
         mode = ICE_IC_CONC_LATITUDES
      case default
         mode = ICE_IC_CONC_INVALID
      end select
   end function ice_ic_parse_conc_config

   pure function ice_ic_params_from_config(conc_config, conc, h_ice, h_snow, &
                                           t_ice, s_ice, arctic_edge, &
                                           antarctic_edge) result(par)
      !! Build once from `[ocean.ice_ic]`.  `conc_config` is a STRING here (parsed internally) because the
      !! input knob is a `nml_enum` string.
      character(len=*), intent(in) :: conc_config
      real(wp), intent(in) :: conc, h_ice, h_snow, t_ice, s_ice
      real(wp), intent(in) :: arctic_edge, antarctic_edge
      type(ice_ic_params_t) :: par

      par%conc_config = ice_ic_parse_conc_config(conc_config)
      par%conc = conc
      par%h_ice = h_ice
      par%h_snow = h_snow
      par%t_ice = t_ice
      par%s_ice = s_ice
      par%arctic_edge = arctic_edge
      par%antarctic_edge = antarctic_edge
   end function ice_ic_params_from_config

   ! =====================================================================
   ! ITD category binning
   ! =====================================================================

   pure function ice_ic_target_category(m, mh_lim, ncat) result(c)
      !! The IC's target category for a pack of mass `m` [kg/m^2] (per-ICE-area, ncat>1 convention): the
      !! top bin `ncat` is UNBOUNDED above (`mh_lim(ncat+1)` is never used as a cap, as
      !! `ice_adjust_categories`'s upward pass stops at `c = ncat-1`), otherwise the unique `c` with
      !! `mh_lim(c) <= m < mh_lim(c+1)`.
      integer, intent(in) :: ncat
         !! Number of ice thickness categories.
      real(wp), intent(in) :: m
         !! Pack mass (kg/m^2, per-ICE-area convention).
      real(wp), intent(in) :: mh_lim(ncat + 1)
         !! Category lower mass limits (kg/m^2), `ice%mh_lim`; never a re-derivation from `ncat` alone.
      integer :: c

      integer :: k

      if (m >= mh_lim(ncat)) then
         c = ncat
         return
      end if
      c = 1
      do k = 1, ncat - 1
         if (m >= mh_lim(k) .and. m < mh_lim(k + 1)) then
            c = k
            exit
         end if
      end do
   end function ice_ic_target_category

   ! =====================================================================
   ! Outer shim
   ! =====================================================================

   subroutine ice_init_apply(grid, ms, metrics, ice, par)
      !! Outer shim (outer-shim + flat-impl pattern).  No-op when the ice slot is not live (`is_init`
      !! gate) or when `par%conc_config == ICE_IC_CONC_ZERO` (nothing is written, not even
      !! `sal_ice`/`enth_ice`).  `ice` is `intent(inout)`: `h_lim`/`mh_lim` were filled at `init` and must
      !! survive.
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in), target :: ms
         !! READ-ONLY: only `wet_mask` is read.
      type(ocean_metrics_t), intent(in) :: metrics
         !! READ-ONLY: only `geolatT` is read (`"latitudes"` mode).
      type(ocean_sea_ice_t), intent(inout), target :: ice
      type(ice_ic_params_t), intent(in) :: par
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).

      if (.not. ice%is_init) return
      if (par%conc_config == ICE_IC_CONC_ZERO) return

      call ice_select_mask(ice, ms%wet_mask, open_t)
      call ice_init_apply_impl(open_t, metrics%geolatT, &
                               ice%part_size, ice%m_ice, ice%m_snow, &
                               ice%enth_ice, ice%enth_snow, ice%sal_ice, &
                               ice%mh_lim, &
                               par%conc_config, par%conc, par%h_ice, par%h_snow, &
                               par%t_ice, par%s_ice, par%arctic_edge, par%antarctic_edge, &
                               ice%ncat, ice%nk_ice, grid%nx_total, grid%ny_total)
   end subroutine ice_init_apply

   ! Flat impl: plain host loops, ZERO `do concurrent` (the IC runs before `ocean_state_enter_data`).

   pure subroutine ice_init_apply_impl(wet_mask, geolatT, part_size, m_ice, m_snow, &
                                       enth_ice, enth_snow, sal_ice, mh_lim, &
                                       conc_config, conc_uniform, h_ice, h_snow, &
                                       t_ice, s_ice, arctic_edge, antarctic_edge, &
                                       ncat, nk_ice, nx, ny)
      !! Per-cell seeder.
      integer, intent(in) :: ncat, nk_ice, nx, ny
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: geolatT(nx, ny)
      real(wp), intent(inout) :: part_size(nx, ny, 0:ncat)
      real(wp), intent(inout) :: m_ice(nx, ny, ncat)
      real(wp), intent(inout) :: m_snow(nx, ny, ncat)
      real(wp), intent(inout) :: enth_ice(nx, ny, ncat, nk_ice)
      real(wp), intent(inout) :: enth_snow(nx, ny, ncat, 1)
      real(wp), intent(inout) :: sal_ice(nx, ny, ncat, nk_ice)
      real(wp), intent(in) :: mh_lim(ncat + 1)
      integer, intent(in) :: conc_config
      real(wp), intent(in) :: conc_uniform, h_ice, h_snow, t_ice, s_ice
      real(wp), intent(in) :: arctic_edge, antarctic_edge

      integer :: i, j, c_star
      real(wp) :: conc, m_target, enth_i, enth_s

      ! Precompute once: t_ice/s_ice are uniform, so the enthalpy is the same at every seeded cell,
      ! category and layer.
      m_target = ICE_RHO_ICE*h_ice
      enth_i = ice_enth_from_ts(t_ice, s_ice)
      enth_s = ice_enth_from_ts(t_ice, 0.0_wp)

      ! Seed the FULL array, ghosts included: ice_transport_step and the EVP periodic wrap read
      ! neighbour ghost cells.
      do j = 1, ny
         do i = 1, nx
            if (wet_mask(i, j) <= 0.5_wp) cycle
            ! Land: leave the `init`-time defaults
            ! (part_size(:,:,0)=1, m_ice=m_snow=0) untouched.

            select case (conc_config)
            case (ICE_IC_CONC_UNIFORM)
               conc = conc_uniform
            case (ICE_IC_CONC_LATITUDES)
               if (geolatT(i, j) > arctic_edge .or. geolatT(i, j) < antarctic_edge) then
                  conc = 1.0_wp
               else
                  conc = 0.0_wp
               end if
            case default
               ! Unreachable: `ice_init_apply` already gated ZERO, and
               ! `validate_config` V8 rejects every other integer.
               conc = 0.0_wp
            end select

            if (conc <= 0.0_wp) cycle
            ! Open water: leave the `init`-time defaults untouched.

            if (ncat == 1) then
               ! Legacy lumped mode (module docstring, `rdb_ice_state`):
               ! `part_size` is NEVER maintained here; `m_ice`/`m_snow`
               ! are per-CELL area.
               m_ice(i, j, 1) = m_target
               m_snow(i, j, 1) = ICE_RHO_SNOW*h_snow
               sal_ice(i, j, 1, :) = s_ice
               enth_ice(i, j, 1, :) = enth_i
               enth_snow(i, j, 1, 1) = enth_s
            else
               ! SIS2 ITD mode: `part_size` is LIVE, `m_ice`/`m_snow` are per unit ICE-COVERED area (NOT x conc).
               ! Bin against the stored `mh_lim` so the seeded state is an exact fixed point of
               ! `ice_adjust_categories`.
               c_star = ice_ic_target_category(m_target, mh_lim, ncat)
               part_size(i, j, 0) = 1.0_wp - conc
               part_size(i, j, c_star) = conc
               m_ice(i, j, c_star) = m_target
               m_snow(i, j, c_star) = ICE_RHO_SNOW*h_snow
               sal_ice(i, j, c_star, :) = s_ice
               enth_ice(i, j, c_star, :) = enth_i
               enth_snow(i, j, c_star, 1) = enth_s
            end if
         end do
      end do
   end subroutine ice_init_apply_impl

end module rdb_ice_init
