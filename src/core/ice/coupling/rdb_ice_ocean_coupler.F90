!! Ice -> ocean brine-rejection coupling: refresh the surface salt-flux, heat-flux, shortwave and
!! stress fields from the sea-ice slot (SIS2 port).
module rdb_ice_ocean_coupler
   !! Bridges `ocean_sea_ice_t%salt_flux_diag` (from `rdb_ice_frazil_uptake`) into
   !! `ocean_surface_flux_t%Q_salt`, read every thermo step by `ocean_surface_flux_apply_tracers`.
   !!
   !! **Sign.** `apply_surface_src_2d_impl` gives `dS/dt = +Q_salt/(rho0*h_top)`, so a positive
   !! `Q_salt` raises salinity. Brine rejection must raise surface salinity, so `salt_flux_diag`
   !! is added unnegated.
   !!
   !! **Ownership.** With ice on and `[ocean.forcing] enable_components = .false.` (default), this
   !! coupler owns the `Q_salt` fill; any other fill composing with sea ice must add into
   !! `salt_flux_diag` or fold in here. With `enable_components = .true.` it owns the `salt_ice`,
   !! `heat_ice` and `sw_ice` COMPONENTS (full overwrites), never `salt_flux`, `heat_added` or
   !! `q_sw`. The assembler derives `Q_salt`/`Q_heat` from these at the same step point.
   !!
   !! **Heat.** `ice_ocean_heat_flux` sets `Q_heat` from `heat_flux_diag` (the grow/melt exchange of
   !! `rdb_ice_thermo_driver`, NOT the frazil bank, which the surface clamp already credits).
   !!
   !! **Shortwave.** `ice_ocean_sw_flux` owns the transmitted shortwave (`sw_thru_diag`, W m-2,
   !! + down) on one path per mode: the `sw_ice` COMPONENT with components on, else added to
   !! `Q_heat`, since `q_sw` is part of `Q_heat`. It is never folded into `heat_flux_diag`.
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_ice_state, only: ocean_sea_ice_t, ice_cell_concentration_impl, ice_select_mask
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_halo, only: ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y
   use rdb_ocean_halo_state, only: ocean_seam_refresh_surface_stress
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t, &
                                       ocean_surface_stress_refresh_mag, &
                                       ocean_surface_stress_apply_cover
   implicit none
   private

   public :: ice_ocean_brine_flux
   public :: ice_ocean_heat_flux
   public :: ice_ocean_sw_flux
   public :: ice_ocean_stress_flux
   public :: ice_ocean_stress_flux_c
   public :: ice_ocean_stress_face_impl
   public :: ice_ocean_stress_resume_apply
   public :: ice_ocean_stress_flux_impl
   public :: ice_ocean_stress_cleanup

   ! Persistent device scratch for the per-step tau blend (F6), so `ice_ocean_stress_flux` never
   ! allocates or maps per step.  Lazily sized by `stress_scratch_ensure`, released by
   ! `ice_ocean_stress_cleanup` (driver teardown, next to `ice_evp_cleanup`).
   logical, save :: stress_scratch_ready = .false.
   integer, save :: ss_nx = 0, ss_ny = 0
   real(wp), allocatable, save :: ci_scratch(:, :)
   real(wp), allocatable, save :: mis_scratch(:, :), mice_scratch(:, :)
      !! `mis_scratch`/`mice_scratch` are throwaway outputs the shared
      !! `ice_cell_concentration_impl` requires; only `ci_scratch` feeds
      !! the blend.

contains

   pure subroutine ice_ocean_brine_flux(sf, ice)
      !! Refresh the ocean surface salt-flux field from the ice slot.
      !! **Components off** (default):
      !!   Q_salt(i,j) = Q_salt_const + salt_flux_diag(i,j)
      !! POSITIVE SALINIFIES (sign convention above).  A FULL OVERWRITE from the configure-time
      !! constant plus the last uptake's rate: no accumulation drift, and a thermo window with no
      !! freezing resets the field to the background (`salt_flux_diag == 0` when the bank was empty or
      !! the cell was dry/land/vanished, see `ice_frazil_uptake_impl`'s unconditional diag zeroing).
      !! **Components on** (`sf%use_components`): write the ice's own COMPONENT instead,
      !! `sf%salt_ice(i,j) = salt_flux_diag(i,j)` (no `Q_salt_const` term: the assembler adds it).
      !! Sets `has_salt` either way (any filler that can produce non-zero net salt must set the latch).
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ocean_sea_ice_t), intent(in) :: ice

      sf%has_salt = .true.
      if (sf%use_components) then
         call ice_ocean_brine_flux_components_impl(sf%salt_ice, ice%salt_flux_diag, &
                                                   ice%nx_total, ice%ny_total)
      else
         call ice_ocean_brine_flux_impl(sf%Q_salt, ice%salt_flux_diag, &
                                        sf%Q_salt_const, ice%nx_total, ice%ny_total)
      end if
   end subroutine ice_ocean_brine_flux

   pure subroutine ice_ocean_brine_flux_components_impl(salt_ice, salt_flux_diag, nx, ny)
      !! Components-on branch: full-array overwrite of the `salt_ice` COMPONENT (not `Q_salt`); same
      !! sign convention, no `_const` term (the assembler adds it).  Explicit-shape + decl-order.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: salt_ice(nx, ny)
      real(wp), intent(in) :: salt_flux_diag(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         salt_ice(i, j) = salt_flux_diag(i, j)
      end do
   end subroutine ice_ocean_brine_flux_components_impl

   pure subroutine ice_ocean_brine_flux_impl(Q_salt, salt_flux_diag, Q_salt_const, nx, ny)
      !! Full-array overwrite (including ghosts: they get `Q_salt_const + 0`, the value the
      !! configure-time seed already gave them).  Explicit-shape dummies + decl-order (integer dims
      !! before the arrays that use them) so NVHPC stdpar compiles a device kernel against static
      !! bounds.  `Q_salt` is mapped by `sf%enter_data`, `salt_flux_diag` by `ice%enter_data`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: Q_salt(nx, ny)
      real(wp), intent(in) :: salt_flux_diag(nx, ny)
      real(wp), intent(in) :: Q_salt_const
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         Q_salt(i, j) = Q_salt_const + salt_flux_diag(i, j)
      end do
   end subroutine ice_ocean_brine_flux_impl

   pure subroutine ice_ocean_heat_flux(sf, ice)
      !! Refresh the ocean surface heat-flux field from the ice slot.
      !! **Components off** (default):
      !!   Q_heat(i,j) = Q_heat_const + heat_flux_diag(i,j)
      !! POSITIVE DOWN into the ocean (the apply-tracers convention: d(hT) = Q_heat*dt/(rho0*cp)).
      !! Full overwrite from the const + last window's rate: a window with no ice exchange resets to
      !! background.
      !! **Components on** (`sf%use_components`): write `sf%heat_ice(i,j) = heat_flux_diag(i,j)`
      !! instead, a net already-summed heat term (no `_const` term: the assembler adds it).  Sets
      !! `has_heat` either way.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ocean_sea_ice_t), intent(in) :: ice

      sf%has_heat = .true.
      if (sf%use_components) then
         call ice_ocean_heat_flux_components_impl(sf%heat_ice, ice%heat_flux_diag, &
                                                  ice%nx_total, ice%ny_total)
      else
         call ice_ocean_heat_flux_impl(sf%Q_heat, ice%heat_flux_diag, &
                                       sf%Q_heat_const, ice%nx_total, ice%ny_total)
      end if
   end subroutine ice_ocean_heat_flux

   pure subroutine ice_ocean_heat_flux_components_impl(heat_ice, heat_flux_diag, nx, ny)
      !! Components-on branch: full-array overwrite of the `heat_ice` COMPONENT (not `Q_heat`); no
      !! `_const` term (the assembler adds it).  Explicit-shape + decl-order.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: heat_ice(nx, ny)
      real(wp), intent(in) :: heat_flux_diag(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         heat_ice(i, j) = heat_flux_diag(i, j)
      end do
   end subroutine ice_ocean_heat_flux_components_impl

   pure subroutine ice_ocean_heat_flux_impl(Q_heat, heat_flux_diag, Q_heat_const, nx, ny)
      !! Full-array overwrite (including ghosts: same no-op reasoning as `ice_ocean_brine_flux_impl`).
      !! Explicit-shape dummies + decl-order.  `Q_heat` is mapped by `sf%enter_data`,
      !! `heat_flux_diag` by `ice%enter_data`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: Q_heat(nx, ny)
      real(wp), intent(in) :: heat_flux_diag(nx, ny)
      real(wp), intent(in) :: Q_heat_const
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         Q_heat(i, j) = Q_heat_const + heat_flux_diag(i, j)
      end do
   end subroutine ice_ocean_heat_flux_impl

   pure subroutine ice_ocean_sw_flux(sf, ice)
      !! Refresh the ocean-surface shortwave from `sw_thru_diag` (W m-2, >= 0, POSITIVE DOWN).
      !! `q_sw` is part of `Q_heat`, so each mode owns one path and the energy reaches `Q_heat` once.
      !! **Components on**: full overwrite of the `sw_ice` COMPONENT, summed by the assembler with
      !! `q_sw` (the open-water share). `heat_flux_diag` carries only the non-SW heat. Sets `has_q_sw`.
      !! **Components off** (default): `q_sw` is unallocated and no assembler runs, so the shortwave
      !! is ADDED to `Q_heat` here. MUST run AFTER `ice_ocean_heat_flux` (driver order), which
      !! overwrites `Q_heat`. `has_q_sw` is left untouched.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(ocean_sea_ice_t), intent(in) :: ice

      if (sf%use_components) then
         sf%has_q_sw = .true.
         call ice_ocean_sw_flux_components_impl(sf%sw_ice, ice%sw_thru_diag, &
                                                ice%nx_total, ice%ny_total)
      else
         call ice_ocean_sw_flux_add_impl(sf%Q_heat, ice%sw_thru_diag, &
                                         ice%nx_total, ice%ny_total)
      end if
   end subroutine ice_ocean_sw_flux

   pure subroutine ice_ocean_sw_flux_components_impl(sw_ice, sw_thru_diag, nx, ny)
      !! Components-on branch: full-array overwrite of the `sw_ice` COMPONENT (ghosts get `0`).  No
      !! `_const` term.  Explicit-shape + decl-order.  `sw_ice` is mapped by `sf%enter_data`,
      !! `sw_thru_diag` by `ice%enter_data`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: sw_ice(nx, ny)
      real(wp), intent(in) :: sw_thru_diag(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         sw_ice(i, j) = sw_thru_diag(i, j)
      end do
   end subroutine ice_ocean_sw_flux_components_impl

   pure subroutine ice_ocean_sw_flux_add_impl(Q_heat, sw_thru_diag, nx, ny)
      !! Components-off branch: ADD the ice-transmitted shortwave into the net `Q_heat` (ghosts get
      !! `+0`: the ice column gates `sw_thru = 0` off-ice).  An ADD, not an overwrite, well-defined
      !! because `ice_ocean_heat_flux` ran first and full-overwrote `Q_heat` to `Q_heat_const +
      !! heat_flux_diag` (SW-free).  Explicit-shape + decl-order.  Both arrays device-resident.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: Q_heat(nx, ny)
      real(wp), intent(in) :: sw_thru_diag(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         Q_heat(i, j) = Q_heat(i, j) + sw_thru_diag(i, j)
      end do
   end subroutine ice_ocean_sw_flux_add_impl

   subroutine stress_scratch_ensure(nx, ny)
      !! Lazily (re)allocate + device-map the per-step tau-blend scratch (F6); a size change rebuilds
      !! it.  Never called inside a per-substep loop (the coupler runs once per outer step).
      integer, intent(in) :: nx, ny
      if (stress_scratch_ready .and. ss_nx == nx .and. ss_ny == ny) return
      if (stress_scratch_ready) call ice_ocean_stress_cleanup()
      allocate (ci_scratch(nx, ny), source=0.0_wp)
      allocate (mis_scratch(nx, ny), source=0.0_wp)
      allocate (mice_scratch(nx, ny), source=0.0_wp)
      !$omp target enter data map(alloc: ci_scratch, mis_scratch, mice_scratch)
      ss_nx = nx
      ss_ny = ny
      stress_scratch_ready = .true.
   end subroutine stress_scratch_ensure

   subroutine ice_ocean_stress_cleanup()
      !! Release the persistent tau-blend scratch.  Idempotent; the driver calls it unconditionally at
      !! ocean teardown, next to `ice_evp_cleanup`.
      if (.not. stress_scratch_ready) return
      !$omp target exit data map(delete: ci_scratch, mis_scratch, mice_scratch)
      deallocate (ci_scratch, mis_scratch, mice_scratch)
      ss_nx = 0
      ss_ny = 0
      stress_scratch_ready = .false.
   end subroutine ice_ocean_stress_cleanup

   subroutine ice_ocean_stress_flux(metrics, stress, ice, grid, bc)
      !! Ice->ocean momentum blend (mirror of `ice_ocean_brine_flux`): FULL overwrite each step,
      !! `tau_x = (1-a_u)*tau_a_x + a_u*fxoc`, `a_u` the mean of `ci` over the face's wet cells, likewise in y.
      !! The overwrite also owns `stress_mag` (`|tau|`), read by KPP and EPBL.
      !! **Caveat.** With `[ocean.ice] a_face_stress = .false.` (default) the ice takes the full
      !! `tau_a` and sheds the full `fxoc`, leaking `(1-a)*(tau_a - fxoc)` per face. `a_face_stress
      !! = .true.` weights both terms by `a_u` in the EVP and closes it; wind-only weighting makes
      !! the leak permanent, `-(1-a)*a*tau_a`.
      !! Correct only on owned faces: `ocean_seam_refresh_surface_stress` exchanges halos and folds,
      !! and the `tau_ocn_x/y` mirror is taken after it. Without `grid`/`bc` only `stress_mag` is refreshed.
      !! No face touching an ice shelf carries wind or ice stress (`cover_frac`).
      type(ocean_metrics_t), intent(in), target :: metrics
      type(ocean_surface_stress_t), intent(inout) :: stress
      type(ocean_sea_ice_t), intent(inout), target :: ice
      type(hgrid_t), intent(in), optional :: grid
      type(ocean_bc_state_t), intent(in), optional :: bc
      real(wp), pointer, contiguous :: open_t(:, :)
         !! Where sea ice may exist (`ice_select_mask`).
      integer :: i_lo, i_hi, j_lo, j_hi

      ! Cells beyond a wall carry no ice state; periodic, fold and rank-seam ghosts hold their owner's.
      i_lo = 1
      i_hi = ice%nx_total
      j_lo = 1
      j_hi = ice%ny_total
      if (present(grid) .and. present(bc)) then
         if (bc%has_west .and. .not. bc%periodic_x) i_lo = grid%nghost + 1
         if (bc%has_east .and. .not. bc%periodic_x) i_hi = grid%nghost + grid%nx_phys
         if (bc%has_south .and. .not. bc%periodic_y) j_lo = grid%nghost + 1
         if (bc%has_north .and. .not. bc%periodic_y .and. .not. bc%north_fold) j_hi = grid%nghost + grid%ny_phys
      end if
      call stress_scratch_ensure(ice%nx_total, ice%ny_total)
      call ice_select_mask(ice, metrics%wet_T, open_t)
      call ice_cell_concentration_impl(open_t, ice%part_size, ice%m_ice, ice%m_snow, &
                                       mis_scratch, mice_scratch, ci_scratch, ice%ncat, &
                                       ice%nx_total, ice%ny_total)
      call ice_ocean_stress_flux_impl(stress%tau_x, stress%tau_y, ice%tau_a_x, ice%tau_a_y, &
                                      ice%fxoc, ice%fyoc, ci_scratch, metrics%wet_T, i_lo, i_hi, j_lo, j_hi, &
                                      ice%nx_total, ice%ny_total)
      if (metrics%use_cavity) call ocean_surface_stress_apply_cover(stress, metrics%cover_frac)
      call ice_ocean_stress_publish(stress, ice, grid, bc)
   end subroutine ice_ocean_stress_flux

   subroutine ice_ocean_stress_publish(stress, ice, grid, bc)
      !! The part of the stress hand-off that follows the blend, shared by the SIS2 blend
      !! (`ice_ocean_stress_flux`) and the C-grid EVP one (`ice_ocean_stress_flux_c`): the seam refresh
      !! of the blended pair with the re-derived `stress_mag`, then the restart mirror.
      type(ocean_surface_stress_t), intent(inout) :: stress
      type(ocean_sea_ice_t), intent(inout) :: ice
      type(hgrid_t), intent(in), optional :: grid
      type(ocean_bc_state_t), intent(in), optional :: bc

      ! The blend OVERWROTE `tau_x`/`tau_y`, so the cell-centred `|tau|` that KPP (`rdb_ocean_vmix`)
      ! and EPBL (`rdb_ocean_epbl`) take `u_* = sqrt(|tau|/rho0)` from (`stress%stress_mag`, read by
      ! nothing else) is stale until re-derived from the new pair; otherwise both mix on the
      ! configure-time wind under ice (zero in a windless run).  Device-resident and allocation-free.
      ! Reached only when `[ocean.ice] enable` AND `dynamics` are on, so an ice-free run is
      ! bit-identical.  Gate: `test_ocean_ice_stress_mag`.
      if (present(grid) .and. present(bc)) then
         ! X5: seam ghosts first (exchange -> wrap -> fold), then
         ! `stress_mag` over the full array from the refreshed pair.
         call ocean_seam_refresh_surface_stress(stress, grid, bc)
      else
         call ocean_surface_stress_refresh_mag(stress)
      end if
      ! Mirror the exact blended value into the restart-carried tau_ocn_x/y (device copy; not part of
      ! the blend math, so `ice_ocean_stress_flux_impl` is untouched).  After the seam refresh, so the
      ! checkpoint carries the exchanged ghosts.
      call ice_tau_mirror_impl(ice%tau_ocn_x, ice%tau_ocn_y, stress%tau_x, stress%tau_y, &
                               ice%nx_total, ice%ny_total)
      ice%tau_ocn_valid = 1.0_wp
   end subroutine ice_ocean_stress_publish

   subroutine ice_ocean_stress_flux_c(metrics, stress, ice, grid, bc)
      !! Ice -> ocean momentum hand-off of the C-grid EVP (`dyn_scheme = "cice_c"`): at every face
      !! `tau = (1 - ai)*tau_a - strocn`, with `ai` the solver's face concentration and `strocn` the
      !! force on the ice per cell area. So `sum(area*tau_from_ice) = -sum(area*strocn)`, up to the
      !! implicit ocean drag of `[ocean.ice_dyn] implicit_ocean_drag` (default), which the ocean
      !! adds in its surface row. Faces outside the owned range take the pure wind; the result is
      !! multiplied by `wet_u`/`wet_v` so closed faces carry no stress.
      !! Under an ice-shelf cavity every face touching a covered cell is then zeroed, with the ocean
      !! wind's own face rule: the configure-time `tau_a` is taken before the cavity masks the ocean's
      !! copy, so this blend would otherwise blow on the shelf again every ice step (the wind of the
      !! bulk forcing arrives masked). The top drag owns those faces.
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_surface_stress_t), intent(inout) :: stress
      type(ocean_sea_ice_t), intent(inout) :: ice
      type(hgrid_t), intent(in), optional :: grid
      type(ocean_bc_state_t), intent(in), optional :: bc

      call ice_ocean_stress_face_impl(ice%nx_total, ice%ny_total, stress%tau_x, stress%tau_y, &
                                      ice%tau_a_x, ice%tau_a_y, ice%dync%w%strocnxE, &
                                      ice%dync%w%strocnyN, ice%dync%w%aiE, ice%dync%w%aiN, &
                                      metrics%wet_u, metrics%wet_v)
      ! The ocean's periodic seam refresh copies the WEST face onto the east one (`tau(ie+1) :=
      ! tau(is)`), while the face stress is computed at the east one, so the west seam face takes the
      ! computed value first.  On a SPLIT axis the ocean's exchange (D1: the west/south rank owns the
      ! seam face, the wrap pair included) already delivers the owner's face to the duplicate, so the
      ! local copy runs only on the axes that are not split (D9.4).
      if (present(grid) .and. present(bc)) then
         call ice_ocean_stress_seam_impl(ice%nx_total, ice%ny_total, grid%nghost + 1, &
                                         grid%nghost + grid%nx_phys, grid%nghost + 1, &
                                         grid%nghost + grid%ny_phys, &
                                         bc%periodic_x .and. .not. ocean_halo_is_decomposed_x(), &
                                         bc%periodic_y .and. .not. ocean_halo_is_decomposed_y(), &
                                         stress%tau_x, stress%tau_y)
      end if
      if (metrics%use_cavity) call ocean_surface_stress_apply_cover(stress, metrics%cover_frac)
      call ice_ocean_stress_publish(stress, ice, grid, bc)
   end subroutine ice_ocean_stress_flux_c

   pure subroutine ice_ocean_stress_seam_impl(nx, ny, is, ie, js, je, wrap_x, wrap_y, tau_x, tau_y)
      !! Periodic seam of the face blend: the west (south) seam face takes the
      !! value computed at its east (north) duplicate.
      integer, intent(in) :: nx, ny, is, ie, js, je
      logical, intent(in) :: wrap_x, wrap_y
      real(wp), intent(inout) :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      integer :: i, j

      if (wrap_x) then
         do concurrent(j=1:ny)
            tau_x(is, j) = tau_x(ie + 1, j)
         end do
      end if
      if (wrap_y) then
         do concurrent(i=1:nx)
            tau_y(i, js) = tau_y(i, je + 1)
         end do
      end if
   end subroutine ice_ocean_stress_seam_impl

   pure subroutine ice_ocean_stress_face_impl(nx, ny, tau_x, tau_y, tau_a_x, tau_a_y, strocnxE, strocnyN, &
                                              aiE, aiN, wet_u, wet_v)
      !! Face blend kernel of `ice_ocean_stress_flux_c`.  `E(i,j)` is the
      !! x-face `i+1` (ice names, see `rdb_ice_cgrid_metrics`), `N(i,j)` the
      !! y-face `j+1`; the first x face and the first y face have no `E`/`N`
      !! entry and take the wind.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: tau_x(nx + 1, ny), tau_y(nx, ny + 1)
      real(wp), intent(in) :: tau_a_x(nx + 1, ny), tau_a_y(nx, ny + 1)
      real(wp), intent(in) :: strocnxE(nx, ny), strocnyN(nx, ny), aiE(nx, ny), aiN(nx, ny)
      real(wp), intent(in) :: wet_u(nx + 1, ny), wet_v(nx, ny + 1)
         !! Face wet masks (0/1): the blended stress is multiplied by them.
      integer :: i, j

      ! The first x face and the first y face have no `E`/`N` entry: the wind.  Edges by
      ! loop range, never by an in-loop guard (nvfortran vectoriser, see CLAUDE.md).
      do concurrent(j=1:ny)
         tau_x(1, j) = tau_a_x(1, j)*wet_u(1, j)
      end do
      do concurrent(j=1:ny, i=2:nx + 1)
         tau_x(i, j) = ((1.0_wp - aiE(i - 1, j))*tau_a_x(i, j) - strocnxE(i - 1, j))*wet_u(i, j)
      end do
      do concurrent(i=1:nx)
         tau_y(i, 1) = tau_a_y(i, 1)*wet_v(i, 1)
      end do
      do concurrent(j=2:ny + 1, i=1:nx)
         tau_y(i, j) = ((1.0_wp - aiN(i, j - 1))*tau_a_y(i, j) - strocnyN(i, j - 1))*wet_v(i, j)
      end do
   end subroutine ice_ocean_stress_face_impl

   pure subroutine ice_ocean_stress_flux_impl(tau_x, tau_y, tau_a_x, tau_a_y, fxoc, fyoc, ci, wet_T, &
                                              i_lo, i_hi, j_lo, j_hi, nx, ny)
      !! Face-blend kernel: `tau = (1-a)*tau_a + a*f_oc`, `a` the mean of `ci` over the WET cells of the face:
      !! two wet cells give `0.5*(ci_1+ci_2)`; one (a coast) gives that cell's `ci`, so no wind is left on the
      !! closed face of a fully covered cell (`stress_mag` averages both faces of a cell); none gives 0, the
      !! wind.  The stress is not masked: an ice-free face keeps `tau_a` bit for bit, closed or not.
      !! Along its normal only, a face at or beyond the cell range takes the nearest cell in it: `i_lo:i_hi`
      !! holds for x faces, `j_lo:j_hi` for y faces.  Rows of faces beyond a wall read their own cells.
      !!
      !! PUBLIC TEST SEAM: exported so a test can drive the real blend on plain arrays (matching a raw
      !! `ci_evp_dynamics` call bit-for-bit) without building a full `ocean_sea_ice_t`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: tau_x(nx + 1, ny)
      real(wp), intent(inout) :: tau_y(nx, ny + 1)
      real(wp), intent(in) :: tau_a_x(nx + 1, ny)
      real(wp), intent(in) :: tau_a_y(nx, ny + 1)
      real(wp), intent(in) :: fxoc(nx + 1, ny)
      real(wp), intent(in) :: fyoc(nx, ny + 1)
      real(wp), intent(in) :: ci(nx, ny)
         !! Ice concentration, 0 on land.
      real(wp), intent(in) :: wet_T(nx, ny)
         !! T-cell wet mask (0/1).
      integer, intent(in) :: i_lo, i_hi, j_lo, j_hi
         !! Cells that hold ice state: the whole array, less the ghost cells beyond a wall.
      integer :: i, j, i1, i2, j1, j2
      real(wp) :: a_u, a_v

      do concurrent(j=1:ny, i=1:nx + 1) local(i1, i2, a_u)
         i1 = min(max(i - 1, i_lo), i_hi)
         i2 = min(max(i, i_lo), i_hi)
         a_u = ci(i1, j) + ci(i2, j)
         if (wet_T(i1, j) > 0.5_wp .and. wet_T(i2, j) > 0.5_wp) a_u = 0.5_wp*a_u
         tau_x(i, j) = (1.0_wp - a_u)*tau_a_x(i, j) + a_u*fxoc(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx) local(j1, j2, a_v)
         j1 = min(max(j - 1, j_lo), j_hi)
         j2 = min(max(j, j_lo), j_hi)
         a_v = ci(i, j1) + ci(i, j2)
         if (wet_T(i, j1) > 0.5_wp .and. wet_T(i, j2) > 0.5_wp) a_v = 0.5_wp*a_v
         tau_y(i, j) = (1.0_wp - a_v)*tau_a_y(i, j) + a_v*fyoc(i, j)
      end do
   end subroutine ice_ocean_stress_flux_impl

   pure subroutine ice_tau_mirror_impl(tau_ocn_x, tau_ocn_y, tau_x, tau_y, nx, ny)
      !! Device copy of the blend's output into the restart-carried mirror fields.  Kept out of
      !! `ice_ocean_stress_flux_impl` so the `tau_coupling` bitwise gate is unaffected.  Explicit-shape
      !! + decl-order.
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: tau_ocn_x(nx + 1, ny)
      real(wp), intent(out) :: tau_ocn_y(nx, ny + 1)
      real(wp), intent(in) :: tau_x(nx + 1, ny)
      real(wp), intent(in) :: tau_y(nx, ny + 1)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx + 1)
         tau_ocn_x(i, j) = tau_x(i, j)
      end do
      do concurrent(j=1:ny + 1, i=1:nx)
         tau_ocn_y(i, j) = tau_y(i, j)
      end do
   end subroutine ice_tau_mirror_impl

   pure subroutine ice_ocean_stress_resume_apply(stress, ice)
      !! Configure-time resume apply.  `configure_ocean_forcing` has just re-seeded `tau_x`/`tau_y` with
      !! the wind; if the checkpoint carried a blend (`tau_ocn_valid > 0.5`), overwrite them with it, the
      !! stress the uninterrupted run holds at this step boundary.  Otherwise the wind stays, as at a cold
      !! start.  The blend is copied, not rebuilt from the checkpointed `ci`: that is the
      !! post-thermo/transport concentration, not the pre-thermo one the blend used (F4).  Under bulk
      !! forcing `bulk_forcing_apply` replaces it, with that `ci`, at the top of the first step.
      !! Carries SIS2 `Ice%flux_u`/`flux_v` (`ice_type.F90:240-243`).  Host-only; BEFORE `enter_data`.
      type(ocean_surface_stress_t), intent(inout) :: stress
      type(ocean_sea_ice_t), intent(in) :: ice
      if (ice%tau_ocn_valid <= 0.5_wp) return
      stress%tau_x = ice%tau_ocn_x
      stress%tau_y = ice%tau_ocn_y
      ! Same obligation as the per-step blend: a write to the `tau` pair that leaves `stress_mag` behind
      ! hands KPP/EPBL the wind magnitude for the first outer step, because the configure-time seam
      ! refresh ran on the pristine wind.  Host-side (runs before `enter_data`).  On the no-checkpoint
      ! path the early return skips it and the configure-time `stress_mag` stands.
      call ocean_surface_stress_refresh_mag(stress)
   end subroutine ice_ocean_stress_resume_apply

end module rdb_ice_ocean_coupler
