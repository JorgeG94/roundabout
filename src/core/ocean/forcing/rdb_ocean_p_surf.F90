!! Ocean atmospheric surface-pressure loading state (inverse barometer).
module rdb_ocean_p_surf
   !! Surface-pressure loading for the ocean C-grid dyn-core.  An atmospheric surface pressure
   !! `p_surf(x,y)` (Pa) adds a depth-uniform acceleration `-(1/rho0) grad(p_surf)` to the
   !! horizontal momentum (Wunsch & Stammer 1997).  Being depth-independent it is a purely
   !! BAROTROPIC forcing: at rest it integrates to the inverse-barometer response
   !! `eta_ib = -p_surf/(rho0 g) + const` (~1 cm depression per hPa; Ponte 2006 for the
   !! closed-domain mean removal).  A high depresses the surface, a low bulges it.
   !!
   !! It lands on the SAME `eta_forcing` seam the equilibrium body tide and scalar SAL compose
   !! through: the barotropic substep drives `-g grad(eta - eta_forcing)`, so folding
   !! `eta_ib = -p_surf/(rho0 g_bt)` into the seam gives the momentum exactly
   !! `-g grad(eta) - (1/rho0) grad(p_surf)`.  `eta_ib` and the combined seam field
   !! `eta_seam = eta_ib [+ eta_tide]` are cell-centred 2-D fields in metres, differenced on the
   !! SSH's two-point stencil, so `eta = eta_ib + const` is an exact discrete steady state.
   !!
   !! Gravity is `bt_work%g_bt` (what the consuming barotropic substep runs on), NOT
   !! `rdb_constants:GRAVITY`; the caller passes it in.
   !!
   !! `p_surf` (the assembled total, Pa, `>= 0`) is consumed read-only from
   !! `ocean_surface_flux_t`; this module adds no forcing field and never writes it.  With neither
   !! `ice_load` nor `atm_load` it is the configure-time seed (`set_p_surf_const`) and is never
   !! rewritten; otherwise the engine rebuilds `p_surf = (seed or p_surf_atm [atm_load]) +
   !! p_ice_load [ice_load]` once per outer step (`ocean_surface_flux_assemble_p_surf`, full
   !! overwrite, ghosts valid).  Adcroft et al. (2019) levitating surface-load convention.
   !!
   !! ## The `eta_forcing` seam contract (tides + SAL + surface pressure)
   !!
   !! The barotropic substep drives `-g_bt*grad(eta - eta_forcing)`, where `eta_forcing` is a
   !! cell-centred `(nx,ny)` field in METRES, valid including ghosts, device-resident, refreshed
   !! ONCE per outer step and held static across the inner substep loop.  It is the sum of every
   !! equilibrium-elevation forcing: `eta_eq` (body tide) + `eta_sal` (scalar SAL,
   !! `rdb_ocean_tides`) + `eta_ib` (this module).
   !!
   !!   * Sign and gravity: `eta_ib = -p_surf/(eos%rho0 * dyn%bt_work%g_bt)`.  `GRAVITY` instead of
   !!     `g_bt` mis-scales the response by ~3.4e-4 and breaks isostatic cancellation for a load.
   !!   * At most one producer's combined array is passed per step: `ocean_p_surf_t%eta_seam`
   !!     folds the tide in when both are on, else `ocean_tides_t%eta_forcing` (dispatch in
   !!     `run_stage_split`).
   !!   * A new surface load adds its own input component to `ocean_surface_flux_t` and extends
   !!     the single overwrite that builds `sf%p_surf` (full overwrite from the pristine
   !!     `p_surf_atm`, never `+=`); `eta_ib` is always built from the assembled total.
   !!   * Split solver only.  Composes with `[ocean.bt] bt_halo > 0`: the wide fast loop gets
   !!     `eta_forcing` copied in and exchanged once per solve (`bt_wide%set_eta_forcing`).
   !!
   !! Partition rule: the seam owns the barotropic response to a load that is NOT in the layer
   !! PGF.  Under the default split (`[ocean.bt] bc_pgf_forcing`) the substep is forced by the
   !! depth mean of the FULL layer PGF, shedding only the free-surface term the PGF carries at
   !! stage entry (`set_fast_forcing_eta_pf`), so a DEPTH-UNIFORM PGF contribution reaches the
   !! barotropic mode.  A load both in the PGF boundary condition (`[ocean.pgf] p_top_in_bc`) and
   !! on this seam would be counted twice; `ocean_dyn_step_split` therefore hands `run_stage_split`
   !! `eta_pf_seam = eta_ib` in exactly that case and the forcing sheds `g*grad(eta_ib)`.  A load
   !! a DATUM already absorbs (an ice draft moved into `bt_H_ref`) must NOT also be added to
   !! `sf%p_surf`; only the load ANOMALY belongs here.  `compute_pbce` is deliberately load-blind
   !! (`pbce` is `dp_k/d eta`; a static load has none).  See also the `p_top` comment on
   !! `multilayer_state_t` and the datum/partition text in `rdb_ocean_cavity`.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_mem_report, only: arr_bytes
   implicit none
   private

   public :: ocean_p_surf_t
   public :: p_surf_configure, p_surf_update_seam, p_surf_balance_ic_impl

   type :: ocean_p_surf_t
      logical :: is_init = .false.
         !! True between `init` and `destroy` (tracks GPU attachment too).
      logical :: enable = .false.
         !! Master switch (default off => bit-identical).
      logical :: in_eos = .false.
         !! Also hand the assembled `p_surf` to the EOS in-situ pressure arguments as the
         !! top-of-column pressure (`[ocean.psurf] in_eos`).  The outer-step driver refreshes
         !! `multilayer_state_t%p_top` from `sf%p_surf` when BOTH this and `enable` are set;
         !! otherwise `p_top` stays zero and every EOS evaluation is bit-identical.  It does NOT
         !! touch the potential density `ms%rho_layer` (uniform `eos%p_ref`).  This slot does NOT
         !! own `p_top`; the multilayer state does.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).  Assigned from
         !! `ocean_state%eos%rho0` at configure — the single ρ₀ of record.
      real(wp), allocatable :: eta_ib(:, :)
         !! (nx,ny) inverse-barometer elevation `-p_surf/(rho0 g_bt)`, metres.
      real(wp), allocatable :: eta_seam(:, :)
         !! (nx,ny) combined seam field `eta_ib [+ eta_tide]` — the surface
         !! elevation the barotropic PGF drives `-g grad(eta - .)` against.
   contains
      procedure, non_overridable :: init => ocean_p_surf_init
      procedure, non_overridable :: destroy => ocean_p_surf_destroy
      procedure, non_overridable :: enter_data => ocean_p_surf_enter_data
      procedure, non_overridable :: exit_data => ocean_p_surf_exit_data
      procedure, non_overridable :: bytes => ocean_p_surf_bytes
   end type ocean_p_surf_t

contains

   subroutine ocean_p_surf_init(this, grid)
      !! Minimal init; the allocation happens in `p_surf_configure` (host, before enter_data).
      class(ocean_p_surf_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      if (.false.) this%rho0 = real(grid%nx_total, wp)
      this%is_init = .true.
   end subroutine ocean_p_surf_init

   subroutine ocean_p_surf_destroy(this)
      class(ocean_p_surf_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%eta_ib)) deallocate (this%eta_ib)
      if (allocated(this%eta_seam)) deallocate (this%eta_seam)
   end subroutine ocean_p_surf_destroy

   subroutine p_surf_configure(this, nx, ny)
      !! Allocate `eta_ib`/`eta_seam` (host, before enter_data).  No-op when `.not. enable`
      !! (bit-identical, no device memory).  Mirrors `tides_configure_astronomy`.
      class(ocean_p_surf_t), intent(inout) :: this
      integer, intent(in) :: nx, ny
      if (.not. this%enable) return
      if (allocated(this%eta_ib)) deallocate (this%eta_ib)
      if (allocated(this%eta_seam)) deallocate (this%eta_seam)
      allocate (this%eta_ib(nx, ny), source=0.0_wp)
      allocate (this%eta_seam(nx, ny), source=0.0_wp)
   end subroutine p_surf_configure

   subroutine p_surf_update_seam(this, p_surf, g_bt, eta_tide)
      !! Refresh `eta_seam` for the current outer step from the assembled total `p_surf`
      !! (read-only, device-resident `ocean_surface_flux_t%p_surf`): fold
      !! `eta_ib = -p_surf/(rho0 g_bt)` into `eta_seam = eta_ib [+ eta_tide]`.  `g_bt` is the
      !! barotropic-substep gravity (`bt_work%g_bt`); `eta_tide` (optional) is the
      !! equilibrium-tide + scalar-SAL seam, added when the tide is on.
      class(ocean_p_surf_t), intent(inout) :: this
      real(wp), intent(in) :: p_surf(:, :)
      real(wp), intent(in) :: g_bt
      real(wp), intent(in), optional :: eta_tide(:, :)
      real(wp) :: i_rho0_g
      integer :: nx, ny

      nx = size(this%eta_ib, 1)
      ny = size(this%eta_ib, 2)
      i_rho0_g = 1.0_wp/(this%rho0*g_bt)
      if (present(eta_tide)) then
         call p_surf_update_seam_impl(nx, ny, i_rho0_g, p_surf, &
                                      this%eta_ib, this%eta_seam, &
                                      use_tide=.true., eta_tide=eta_tide)
      else
         call p_surf_update_seam_impl(nx, ny, i_rho0_g, p_surf, &
                                      this%eta_ib, this%eta_seam, &
                                      use_tide=.false.)
      end if
   end subroutine p_surf_update_seam

   subroutine p_surf_update_seam_impl(nx, ny, i_rho0_g, p_surf, &
                                      eta_ib, eta_seam, use_tide, eta_tide)
      !! Flat-impl device fill (explicit-shape dummies, no descriptor walk):
      !! `eta_ib = -p_surf*i_rho0_g`, `eta_seam = eta_ib [+ eta_tide]`.  The loop-invariant
      !! `use_tide` branch stays inside the one `do concurrent` (single launch).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: i_rho0_g
      real(wp), intent(in) :: p_surf(nx, ny)
      real(wp), intent(out) :: eta_ib(nx, ny)
      real(wp), intent(out) :: eta_seam(nx, ny)
      logical, intent(in) :: use_tide
      real(wp), intent(in), optional :: eta_tide(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         eta_ib(i, j) = -p_surf(i, j)*i_rho0_g
         if (use_tide) then
            eta_seam(i, j) = eta_ib(i, j) + eta_tide(i, j)
         else
            eta_seam(i, j) = eta_ib(i, j)
         end if
      end do
   end subroutine p_surf_update_seam_impl

   pure subroutine p_surf_balance_ic_impl(nx, ny, nz, i_rho0_g, p_load, wet, h_layer)
      !! Cold-start balance of a resting ocean with the weight on its surface
      !! (`[ocean.psurf] ice_load_balance_ic`): the inverse-barometer response to the load `p_load`
      !! (Pa) is a sea surface lowered by `p_load/(rho0 g) = (rho_i vice + rho_s vsno)/rho0`
      !! (Campin et al. 2008), taken PROPORTIONALLY from every layer (`h <- h (1 - delta/sum h)`:
      !! concentration-preserving, vanished layers stay vanished, `sum h` drops by `delta`).  The
      !! full array is covered: the load's seam ghosts were exchanged first, so each ghost column
      !! is lowered like its owner on any decomposition.  Columns thinner than `2 delta` are left
      !! alone.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: i_rho0_g
      real(wp), intent(in) :: p_load(nx, ny), wet(nx, ny)
      real(wp), intent(inout) :: h_layer(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: delta, hsum, f

      do concurrent(j=1:ny, i=1:nx) local(k, delta, hsum, f)
         if (wet(i, j) > 0.5_wp) then
            delta = p_load(i, j)*i_rho0_g
            hsum = 0.0_wp
            do k = 1, nz
               hsum = hsum + h_layer(i, j, k)
            end do
            if (delta > 0.0_wp .and. hsum > 2.0_wp*delta) then
               f = 1.0_wp - delta/hsum
               do k = 1, nz
                  h_layer(i, j, k) = h_layer(i, j, k)*f
               end do
            end if
         end if
      end do
   end subroutine p_surf_balance_ic_impl

   subroutine ocean_p_surf_enter_data(this)
      !! Attach the device-resident seam arrays (only when enabled).  select-type -> non-poly
      !! `_impl` (AMD libomptarget class-box rule).
      class(ocean_p_surf_t), intent(inout) :: this
      if (.not. this%enable) return
      select type (this)
      type is (ocean_p_surf_t)
         call ocean_p_surf_enter_data_impl(this)
      end select
   end subroutine ocean_p_surf_enter_data

   subroutine ocean_p_surf_enter_data_impl(this)
      type(ocean_p_surf_t), intent(inout) :: this
      if (allocated(this%eta_ib)) then
         !$omp target enter data map(to: this%eta_ib, this%eta_seam)
      end if
   end subroutine ocean_p_surf_enter_data_impl

   subroutine ocean_p_surf_exit_data(this)
      class(ocean_p_surf_t), intent(inout) :: this
      if (.not. this%enable) return
      select type (this)
      type is (ocean_p_surf_t)
         call ocean_p_surf_exit_data_impl(this)
      end select
   end subroutine ocean_p_surf_exit_data

   subroutine ocean_p_surf_exit_data_impl(this)
      type(ocean_p_surf_t), intent(inout) :: this
      if (allocated(this%eta_ib)) then
         !$omp target exit data map(delete: this%eta_seam, this%eta_ib)
      end if
   end subroutine ocean_p_surf_exit_data_impl

   pure function ocean_p_surf_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the p_surf slot (0 when unallocated).  Add an
      !! `arr_bytes` term when a new allocatable joins the type.
      class(ocean_p_surf_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%eta_ib) &
               + arr_bytes(this%eta_seam)
   end function ocean_p_surf_bytes

end module rdb_ocean_p_surf
