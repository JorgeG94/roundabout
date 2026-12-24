!! Suspended frazil ice: crystals as a rising, growing and melting ocean tracer.
module rdb_ice_frazil_suspended
   !! Replaces the freezing-point clamp (`rdb_ice_frazil`) when `[ocean.ice_frazil] enable = true`:
   !! supercooled water keeps its temperature, crystals grow in it at a finite rate, are carried and
   !! mixed by the flow, rise, melt in warm water, and become sea ice only where they surface.
   !!
   !! State: one passive tracer `c` [kg ice / kg sea water], registered last in the tracer registry,
   !! moved by the ocean's own advection, remap and mixing. One crystal size per run. `T` and `S` are
   !! those of the undisturbed parcel: the water and salt leave the ocean when the ice model books the
   !! new ice, as with the clamp. The crystals' buoyancy enters through `rdb_ocean_density_salinity`.
   !!
   !! Once per outer step, before the ice step, each wet column does (split, bottom-up): implicit
   !! upwind rise, growth / melt (exact in time) with its latent heat in `T`, and the hand-off of what
   !! leaves the top layer to the existing bank `ocean_sea_ice_t%frazil_heat` [J/m2].
   !!
   !! Heat closes per column to round-off:
   !! `d(rho cp sum(h T)) - Lfresh d(rho sum(h c)) - d(frazil_heat) = 0`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: global_logger
   use rdb_config, only: ocean_ice_frazil_config_t
   use rdb_constants, only: wp, RHO_WATER, H_VANISHED, GRAVITY
   use rdb_eos, only: eos_t, eos_freezing_point
   use rdb_error_ring, only: error_ring_push
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_safe_math, only: safe_exp, safe_log, safe_pow
   implicit none
   private

   public :: ice_frazil_suspended_t, frazil_kinetics_t
   public :: frazil_rise_speed, frazil_edge_factor, frazil_growth_rate, frazil_conc_after
   public :: ice_frazil_suspended_register, ice_frazil_suspended_step
   public :: frazil_supercooling, frazil_inventory, frazil_surfacing

   real(wp), parameter, public :: FRAZIL_RADIUS_MAX = 3.5e-3_wp
      !! Largest crystal radius [m] of the rise-speed fit (diameter 7 mm).
   real(wp), parameter, public :: FRAZIL_RADIUS_MIN = 1.0e-5_wp
      !! Smallest crystal radius [m] accepted.
   real(wp), parameter, public :: FRAZIL_ASPECT_MIN = 1.0e-3_wp
      !! Smallest thickness-to-diameter ratio of the edge-growth fit.

   real(wp), parameter :: KAPPA_HEAT = 1.4e-7_wp
      !! Molecular heat diffusivity of sea water at the freezing point [m2/s].
   real(wp), parameter :: C_FLUSH = 1.0e-20_wp
      !! Crystal fraction below which a layer is emptied (its heat is still booked).
   real(wp), parameter :: MELT_EXPONENT_MAX = 80.0_wp
      !! Cap of the melt exponent (`exp(80)` fits single precision too): `exp(-80)` of any crystal fraction is below `C_FLUSH`.
   real(wp), parameter :: T_SKIP = 1.0_wp
      !! A crystal-free layer warmer than this [degC] cannot freeze and is skipped.

   type :: frazil_kinetics_t
      !! Column-physics constants of one run (scalars, copied into the kernel).
      real(wp) :: w_rise = 0.0_wp
         !! Crystal rise speed relative to the water [m/s].
      real(wp) :: gamma = 0.0_wp
         !! Growth rate per unit crystal fraction of supercooling [1/s].
      real(wp) :: seed = 0.0_wp
         !! Crystal fraction assumed present wherever water is supercooled.
      real(wp) :: Lfresh = 0.0_wp
         !! Latent heat [J/kg]; the ice model's own, so the bank buys the mass that surfaced.
      logical :: pressure_dependent = .true.
         !! Freezing point at the layer-centre pressure (else at the surface value).
   end type frazil_kinetics_t

   type :: ice_frazil_suspended_t
      !! Slot of the suspended-frazil scheme. Off by default: nothing registered, allocated or mapped.
      logical :: enable = .false.
         !! `[ocean.ice_frazil] enable`; latched before the ocean state's `init`.
      integer :: idx = 0
         !! Registry position of the crystal tracer (0: not registered).
      integer :: nghost = 0
         !! Halo width of the grid (the step writes physical cells only).
      type(frazil_kinetics_t) :: p
         !! Constants of the run.
      real(wp), allocatable :: surfacing(:, :)
         !! Ice mass handed to the ice model over the last outer step [kg/m2/s].
      logical :: mapped = .false.
         !! Device mapping of `surfacing` is live.
   contains
      procedure :: init => frazil_suspended_init
      procedure, non_overridable :: enter_data => frazil_suspended_enter_data
      procedure, non_overridable :: exit_data => frazil_suspended_exit_data
      procedure :: destroy => frazil_suspended_destroy
      procedure :: bytes => frazil_suspended_bytes
   end type ice_frazil_suspended_t

contains

   pure function frazil_rise_speed(radius) result(w)
      !! Rise speed [m/s] of a disc crystal of `radius` [m]: the fit of Morse and Richard (2009) as
      !! quoted by Cheng et al. (2019, 10.5194/tc-13-265-2019), diameter in mm and speed in mm/s.
      real(wp), intent(in) :: radius
      real(wp) :: w, d_mm

      d_mm = 2.0e3_wp*radius
      if (d_mm <= 1.27_wp) then
         w = 1.0e-3_wp*2.025_wp*safe_pow(d_mm, 1.621_wp)
      else
         w = 1.0e-3_wp*(-0.103_wp*d_mm*d_mm + 4.069_wp*d_mm - 2.024_wp)
      end if
   end function frazil_rise_speed

   pure function frazil_edge_factor(aspect_ratio) result(f)
      !! Edge-growth geometry factor of a disc with thickness / diameter `aspect_ratio`: twice the fit
      !! `f = 1/(0.9008 - 0.2634 ln a)` of Rees Jones and Wells (2015, arXiv:1504.02721, eq. B2), whose disc
      !! takes up `4 pi R f k_l dT` of heat. The two is `dM/M = 2 dR/R`: mass grows as the radius squared.
      real(wp), intent(in) :: aspect_ratio
      real(wp) :: f
      f = 2.0_wp/(0.9008_wp - 0.2634_wp*safe_log(aspect_ratio))
   end function frazil_edge_factor

   pure function frazil_growth_rate(radius, aspect_ratio, factor, rho_ratio) result(gamma)
      !! `Gamma` [1/s] of `dc/dt = Gamma c (c_eq - c)`, with `c_eq - c = (T_f - T) cp/Lfresh`: heat
      !! conducted through the disc's edge grows it (Rees Jones and Wells 2018, 10.5194/tc-12-25-2018).
      !! `factor` is Nusselt number times edge factor, `rho_ratio` sea water over ice density.
      real(wp), intent(in) :: radius, aspect_ratio, factor, rho_ratio
      real(wp) :: gamma
      gamma = factor*rho_ratio*KAPPA_HEAT/(aspect_ratio*radius*radius)
   end function frazil_growth_rate

   subroutine ice_frazil_suspended_register(slot, ms, grid)
      !! Register the crystal tracer. Call LAST among the tracers (the others keep their registry
      !! positions, hence their restart tags), after `ms%init` and before the boundary state sizes
      !! `n_tracers`. `error stop`s when the registry refuses.
      type(ice_frazil_suspended_t), intent(inout) :: slot
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      character(len=*), parameter :: MSG = "ice_frazil_suspended_register: register_passive_tracer refused "// &
                                     "(registry not initialised, or already locked by enter_data)"

      call ms%register_passive_tracer(grid, "frazil_conc", "kg kg-1", &
                                      "Suspended frazil ice crystals per mass of sea water", slot%idx)
      if (slot%idx <= 0) then
         call error_ring_push(MSG)
         call global_logger%error(MSG)
         error stop "ice_frazil_suspended_register: registration refused"
      end if
   end subroutine ice_frazil_suspended_register

   pure subroutine frazil_suspended_init(this, grid, cfg, Lfresh, rhoi)
      !! Constants from the validated input and the ice model's own latent heat and ice density;
      !! allocates the hand-off diagnostic.
      class(ice_frazil_suspended_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(ocean_ice_frazil_config_t), intent(in) :: cfg
      real(wp), intent(in) :: Lfresh, rhoi
      real(wp) :: f

      f = cfg%growth_factor
      if (f < 0.0_wp) f = frazil_edge_factor(cfg%aspect_ratio)
      this%p%gamma = frazil_growth_rate(cfg%radius, cfg%aspect_ratio, cfg%nusselt*f, RHO_WATER/rhoi)
      this%p%w_rise = cfg%rise_velocity
      if (this%p%w_rise < 0.0_wp) this%p%w_rise = frazil_rise_speed(cfg%radius)
      this%p%seed = cfg%seed
      this%p%Lfresh = Lfresh
      this%p%pressure_dependent = cfg%pressure_dependent
      this%nghost = grid%nghost
      if (allocated(this%surfacing)) deallocate (this%surfacing)
      allocate (this%surfacing(grid%nx_total, grid%ny_total), source=0.0_wp)
   end subroutine frazil_suspended_init

   subroutine frazil_suspended_enter_data(this)
      !! Map the hand-off diagnostic (the parent state is mapped first).
      class(ice_frazil_suspended_t), intent(inout) :: this
      if (.not. allocated(this%surfacing)) return
      !$omp target enter data map(to: this%surfacing)
      this%mapped = .true.
   end subroutine frazil_suspended_enter_data

   subroutine frazil_suspended_exit_data(this)
      !! Unmap; safe when never mapped.
      class(ice_frazil_suspended_t), intent(inout) :: this
      if (.not. this%mapped) return
      !$omp target exit data map(delete: this%surfacing)
      this%mapped = .false.
   end subroutine frazil_suspended_exit_data

   pure subroutine frazil_suspended_destroy(this)
      !! Release the host array and forget the registration.
      class(ice_frazil_suspended_t), intent(inout) :: this
      if (allocated(this%surfacing)) deallocate (this%surfacing)
      this%idx = 0
      this%enable = .false.
   end subroutine frazil_suspended_destroy

   pure function frazil_suspended_bytes(this) result(nbytes)
      !! Counted allocatable footprint (the tracer is counted by the registry).
      class(ice_frazil_suspended_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%surfacing)
   end function frazil_suspended_bytes

   subroutine ice_frazil_suspended_step(slot, ms, eos, dt, frazil_heat, heat_budget_frazil)
      !! Outer shim: tracer registry dereferenced on the host, bare arrays to the kernel. Call once per
      !! outer step on the final tracer state, before the ice step spends the bank. Writes physical
      !! cells only: the caller refreshes the ghosts of `T` and of the crystal tracer.
      type(ice_frazil_suspended_t), intent(inout) :: slot
      type(multilayer_state_t), intent(inout) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: dt
      real(wp), intent(inout) :: frazil_heat(:, :)
         !! Bank handed to the ice model [J/m2], `ocean_sea_ice_t%frazil_heat`.
      real(wp), intent(inout) :: heat_budget_frazil(:, :, :)
         !! Ocean heat-budget contributor [K m], `ocean_sea_ice_t%heat_budget_frazil`.
      integer :: idx_T, idx_S, nx, ny

      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      if (idx_T <= 0 .or. idx_S <= 0 .or. slot%idx <= 0) return
      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      call frazil_suspended_impl(ms%tracers(slot%idx)%c, ms%tracers(idx_T)%c, ms%tracers(idx_S)%c, &
                                 ms%h_layer, ms%wet_mask, frazil_heat, heat_budget_frazil, slot%surfacing, &
                                 eos, slot%p, dt, slot%nghost, ms%nz_ml, nx, ny)
   end subroutine ice_frazil_suspended_step

   pure subroutine frazil_suspended_impl(c, c_T, c_S, h_layer, wet_mask, frazil_heat, heat_budget_frazil, &
                                         surfacing, eos, p, dt, nghost, nz, nx, ny)
      !! Device kernel: one thread per PHYSICAL wet column, one bottom-up pass (`k = 1` is the bed).
      !! Live layer `k`, with `W = w_rise dt` and `c_in` the risen concentration of the live layer below:
      !! 1. rise: `c = (h c + W c_in)/(h + W)`, implicit upwind, stable for any `W/h`; it spreads crystals like
      !!    a diffusivity `w h/2`, so layers want `h < K/w`. The top live layer only receives here. Vanished layers are skipped, the flux passes through them.
      !! 2. growth / melt (`frazil_conc_after`), `T += (Lfresh/cp) dc`.
      !! 3. the top live layer sheds `rho h c W/(h + W)` [kg/m2], times `Lfresh` into the bank. In a top layer
      !!    warmer than its freezing point the shed ice melts there first, as far as the layer's heat
      !!    goes: ice enters the bank only from a surface at its freezing point, as with the clamp, and stray
      !!    crystals do not switch off the melt of existing ice (`ice_melt_potential`: the bank wins).
      !! Non-finite input is passed through, not clamped: it reaches the ice model's own guards.
      integer, intent(in) :: nghost, nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: c_T(nx, ny, nz)
      real(wp), intent(in) :: c_S(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(inout) :: frazil_heat(nx, ny)
      real(wp), intent(inout) :: heat_budget_frazil(nx, ny, 1)
      real(wp), intent(inout) :: surfacing(nx, ny)
      type(eos_t), intent(in) :: eos
      type(frazil_kinetics_t), intent(in) :: p
      real(wp), intent(in) :: dt

      integer :: i, j, k, k_top, i_lo, i_hi, j_lo, j_hi
      real(wp) :: gr, l_over_cp, latent, w_dt, a_dt, seed
      real(wp) :: h, above, p_k, t_f, t0, s0, c0, c1, c_in, dsum, m_up, warm, dmelt
      logical :: use_p

      i_lo = nghost + 1
      i_hi = nx - nghost
      j_lo = nghost + 1
      j_hi = ny - nghost
      gr = GRAVITY*eos%rho0
      latent = p%Lfresh
      l_over_cp = latent/eos%c_p
      w_dt = p%w_rise*dt
      a_dt = p%gamma*dt
      seed = p%seed
      use_p = p%pressure_dependent

      do concurrent(j=j_lo:j_hi, i=i_lo:i_hi) &
         local(k, k_top, h, above, p_k, t_f, t0, s0, c0, c1, c_in, dsum, m_up, warm, dmelt)
         surfacing(i, j) = 0.0_wp
         k_top = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, nz)
         if (wet_mask(i, j) > 0.5_wp .and. rdb_vl_is_live(h_layer(i, j, k_top))) then
            ! Water above layer k, for the pressure at its centre.
            above = 0.0_wp
            if (use_p) then
               do k = nz, 1, -1
                  above = above + h_layer(i, j, k)
               end do
            end if
            c_in = 0.0_wp
            dsum = 0.0_wp
            do k = 1, k_top
               h = h_layer(i, j, k)
               above = max(above - h, 0.0_wp)
               if (.not. rdb_vl_is_live(h)) cycle
               ! ---- 1. rise ----
               if (k < k_top) then
                  c0 = (h*c(i, j, k) + w_dt*c_in)/(h + w_dt)
               else
                  c0 = c(i, j, k) + w_dt*c_in/h
               end if
               c_in = c0
               t0 = c_T(i, j, k)
               s0 = c_S(i, j, k)
               c1 = c0
               warm = 0.0_wp
               ! ---- 2. growth / melt ----
               if ((c0 /= 0.0_wp .or. t0 < T_SKIP) .and. ieee_is_finite(c0 + t0 + s0)) then
                  p_k = 0.0_wp
                  if (use_p) p_k = gr*(above + 0.5_wp*h)
                  t_f = eos_freezing_point(eos, s0, p_k)
                  c1 = frazil_conc_after(c0, c0 + (t_f - t0)/l_over_cp, a_dt, seed)
                  c_T(i, j, k) = t0 + l_over_cp*(c1 - c0)
                  dsum = dsum + h*l_over_cp*(c1 - c0)
                  warm = c_T(i, j, k) - t_f
               end if
               ! ---- 3. surfacing ----
               if (k == k_top) then
                  m_up = c1*w_dt/(h + w_dt)
                  c1 = c1*h/(h + w_dt)
                  if (warm > 0.0_wp) then
                     dmelt = min(m_up, warm/l_over_cp)
                     m_up = m_up - dmelt
                     c_T(i, j, k) = c_T(i, j, k) - l_over_cp*dmelt
                     dsum = dsum - h*l_over_cp*dmelt
                  end if
                  m_up = RHO_WATER*h*m_up
                  frazil_heat(i, j) = frazil_heat(i, j) + latent*m_up
                  surfacing(i, j) = m_up/dt
               end if
               c(i, j, k) = c1
            end do
            heat_budget_frazil(i, j, 1) = heat_budget_frazil(i, j, 1) + dsum
         end if
      end do
   end subroutine frazil_suspended_impl

   pure function frazil_conc_after(c0, c_eq, a_dt, seed) result(c1)
      !$omp declare target
      !! Exact step of `dc/dt = Gamma c (c_eq - c)` over `dt` (`a_dt = Gamma dt`), the logistic curve
      !! `x0/(exp(z) + a_dt x0 phi)`, `z = -a_dt c_eq`, `phi = (exp(z) - 1)/z`. `c_eq` is the crystal fraction
      !! at which the layer would sit at its freezing point: no step length crosses it. In supercooled
      !! water (`c_eq > c0`) at least `seed` crystals act as nuclei. A negative `c0` (transport
      !! undershoot) is filled; the caller books `c1 - c0` in the heat, so nothing is created.
      real(wp), intent(in) :: c0, c_eq, a_dt, seed
      real(wp) :: c1, x0, z, ez, phi
      logical :: growing

      x0 = max(c0, 0.0_wp)
      growing = c_eq > x0
      if (growing) x0 = max(x0, min(seed, c_eq))
      z = min(-a_dt*c_eq, MELT_EXPONENT_MAX)
      ez = safe_exp(z)
      if (abs(z) < 1.0e-2_wp) then
         phi = 1.0_wp + z*(0.5_wp + z*(1.0_wp/6.0_wp + z*(1.0_wp/24.0_wp + z/120.0_wp)))
      else
         phi = (ez - 1.0_wp)/z
      end if
      c1 = x0/(ez + a_dt*x0*phi)
      if (growing) then
         c1 = min(max(c1, x0), c_eq)
      else
         c1 = max(min(c1, x0), c_eq)
      end if
      if (c1 < C_FLUSH) c1 = 0.0_wp
   end function frazil_conc_after

   pure subroutine frazil_supercooling(slot, ms, eos, wet, missing, buf)
      !! Diagnostic shim: supercooling `T_f - T` [K] of every live layer, positive below the freezing
      !! point the kernel uses; `missing` on vanished layers, in the halo and where
      !! `wet <= 0.5`.
      type(ice_frazil_suspended_t), intent(in) :: slot
      type(multilayer_state_t), intent(in) :: ms
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: wet(:, :)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(:, :, :)

      call frazil_supercooling_impl(ms%h_layer, ms%tracers(ms%idx_temperature)%c, ms%tracers(ms%idx_salinity)%c, &
                                    eos, slot%p%pressure_dependent, wet, missing, buf, &
                                    slot%nghost, size(buf, 1), size(buf, 2), size(buf, 3))
   end subroutine frazil_supercooling

   pure subroutine frazil_supercooling_impl(h_layer, c_T, c_S, eos, pressure_dependent, wet, missing, buf, &
                                            nghost, nx, ny, nz)
      !! Device kernel of `frazil_supercooling`: top-down over each column. Halo cells are `missing`: behind
      !! a wall `T` is not kept up to date.
      integer, intent(in) :: nghost, nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), c_T(nx, ny, nz), c_S(nx, ny, nz)
      type(eos_t), intent(in) :: eos
      logical, intent(in) :: pressure_dependent
      real(wp), intent(in) :: wet(nx, ny)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: above, h, p_k, gr
      logical :: inside

      gr = 0.0_wp
      if (pressure_dependent) gr = GRAVITY*eos%rho0
      do concurrent(j=1:ny, i=1:nx) local(k, above, h, p_k, inside)
         inside = i > nghost .and. i <= nx - nghost .and. j > nghost .and. j <= ny - nghost
         above = 0.0_wp
         do k = nz, 1, -1
            h = h_layer(i, j, k)
            if (inside .and. wet(i, j) > 0.5_wp .and. rdb_vl_is_live(h)) then
               p_k = gr*(above + 0.5_wp*h)
               buf(i, j, k) = eos_freezing_point(eos, c_S(i, j, k), p_k) - c_T(i, j, k)
            else
               buf(i, j, k) = missing
            end if
            above = above + h
         end do
      end do
   end subroutine frazil_supercooling_impl

   pure subroutine frazil_inventory(slot, ms, wet, missing, buf)
      !! Diagnostic shim: suspended ice mass of the column [kg/m2]; `missing` where `wet <= 0.5`.
      type(ice_frazil_suspended_t), intent(in) :: slot
      type(multilayer_state_t), intent(in) :: ms
      real(wp), intent(in) :: wet(:, :)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(:, :, :)

      call frazil_inventory_impl(ms%h_layer, ms%tracers(slot%idx)%c, wet, missing, buf, &
                                 size(wet, 1), size(wet, 2), size(ms%h_layer, 3))
   end subroutine frazil_inventory

   pure subroutine frazil_inventory_impl(h_layer, c, wet, missing, buf, nx, ny, nz)
      !! Device kernel of `frazil_inventory`: `rho sum(h c)` over the live layers.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), c(nx, ny, nz), wet(nx, ny)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j, k
      real(wp) :: m

      do concurrent(j=1:ny, i=1:nx) local(k, m)
         m = 0.0_wp
         do k = 1, nz
            if (rdb_vl_is_live(h_layer(i, j, k))) m = m + RHO_WATER*h_layer(i, j, k)*c(i, j, k)
         end do
         if (.not. (wet(i, j) > 0.5_wp)) m = missing
         buf(i, j, 1) = m
      end do
   end subroutine frazil_inventory_impl

   pure subroutine frazil_surfacing(slot, wet, missing, buf)
      !! Diagnostic shim: ice mass handed to the ice model per second [kg/m2/s] over the last outer step.
      type(ice_frazil_suspended_t), intent(in) :: slot
      real(wp), intent(in) :: wet(:, :)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(:, :, :)

      call frazil_surfacing_impl(slot%surfacing, wet, missing, buf, size(wet, 1), size(wet, 2))
   end subroutine frazil_surfacing

   pure subroutine frazil_surfacing_impl(surfacing, wet, missing, buf, nx, ny)
      !! Device kernel of `frazil_surfacing`: wet-masked copy.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: surfacing(nx, ny), wet(nx, ny)
      real(wp), intent(in) :: missing
      real(wp), intent(inout) :: buf(nx, ny, 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         buf(i, j, 1) = merge(surfacing(i, j), missing, wet(i, j) > 0.5_wp)
      end do
   end subroutine frazil_surfacing_impl

#include "rdb_vanished_layer.inc"

end module rdb_ice_frazil_suspended
