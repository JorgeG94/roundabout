!! State-level shim routing ML prognostic ghost exchange through the `rdb_ocean_halo` comm
!! primitives.
!!
!! A single call site for the outer-step ghost fill of the ocean multilayer C-grid prognostic
!! fields.  Solver code is MPI-agnostic: on a single-rank non-periodic build the calls are
!! no-ops; on a single-rank periodic build they are local wrap copies (inside `rdb_ocean_halo`);
!! on a multi-rank build they are messages.  Corner ghosts are valid after the call because the
!! primitives do two-pass (E/W then N/S) exchanges internally.
!!
!! The per-tracer loop is OUTSIDE any `do concurrent` region (outer-shim pattern:
!! array-of-derived-types cannot be dereferenced on-device).
module rdb_ocean_halo_state
   use rdb_ocean_halo_tracers, only: ocean_halo_exchange_centre_tracers
   use rdb_ocean_halo, only: ocean_halo_centre, &
                             ocean_halo_face_x, &
                             ocean_halo_face_y, &
                             ocean_halo_is_decomposed_x, &
                             ocean_halo_is_decomposed_y
   use rdb_ocean_halo_counters, only: oh_count_ml_state, &
                                      oh_count_suppress_on, oh_count_suppress_off
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_grid, only: hgrid_t
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_ocean_periodic, only: ocean_periodic_wrap_face_x_2d, &
                                 ocean_periodic_wrap_face_y_2d
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_stress, ocean_fold_wrap_centre_flat
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t, &
                                       ocean_surface_stress_set_derived
   use rdb_ice_state, only: ocean_sea_ice_t
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_constants, only: wp
   implicit none
   private

   public :: ocean_halo_exchange_ml_state
   public :: ocean_seam_refresh_surface_stress
   public :: ocean_halo_exchange_ice_state
   public :: ocean_halo_exchange_ice_fluxes
   public :: ocean_halo_exchange_centre_field
   public :: ocean_seam_refresh_surface_flux
   public :: ocean_seam_refresh_sw_net
   public :: ocean_halo_exchange_ice_transport

contains

   subroutine ocean_halo_exchange_ml_state(ms, device_resident, tracers)
      !! Exchange ghost cells for the four multilayer prognostic field kinds via the halo
      !! primitives:
      !!
      !!   * `h_layer`          cell-centred layer thickness (centre_3d)
      !!   * `u_face_x_layer`   east-face layer velocity (face_x_3d)
      !!   * `v_face_y_layer`   north-face layer velocity (face_y_3d)
      !!   * `tracers(it)%c`    per-tracer concentration (centre_3d, outer-shim loop)
      !!
      !! Unconditional: single-rank + non-periodic => no-op; single-rank + periodic => local wrap;
      !! multi-rank => messages.  Corner ghosts are valid on return (two-pass inside the
      !! primitives).
      type(multilayer_state_t), intent(inout) :: ms
         !! Multilayer C-grid state whose ghost bands are to be filled.
      logical, intent(in), optional :: device_resident
         !! Forwarded to every primitive call.  Pass .false. for init-time host-side exchanges
         !! that occur before ocean_state_enter_data; default (.true.) is the device-resident path.
      logical, intent(in), optional :: tracers
         !! Default .true.  `.false.`: h + velocities only, for a caller whose tracers have not
         !! moved since their last exchange (windowed advection holds c between drains).

      integer :: it
      logical :: on_device, do_tr

      call profiler_start("ocean_comms_ml")
      call oh_count_ml_state()
      call oh_count_suppress_on()
      on_device = .true.
      if (present(device_resident)) on_device = device_resident
      do_tr = .true.
      if (present(tracers)) do_tr = tracers
      if (on_device .and. .not. do_tr) then
         call ocean_halo_centre(ms%h_layer, ms%nz_ml)
         call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml, device_resident)
         call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml, device_resident)
      else if (on_device) then
         ! h_layer and EVERY tracer in ONE batched centre exchange (rdb_ocean_halo_tracers):
         ! bitwise the per-field exchanges, one message per neighbour per pass.
         call ocean_halo_exchange_centre_tracers(ms, ms%nz_ml, include_h=.true.)
         call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml, device_resident)
         call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml, device_resident)
      else
         call ocean_halo_centre(ms%h_layer, ms%nz_ml, device_resident)
         call ocean_halo_face_x(ms%u_face_x_layer, ms%nz_ml, device_resident)
         call ocean_halo_face_y(ms%v_face_y_layer, ms%nz_ml, device_resident)
         ! Per-tracer loop outside DC (outer-shim pattern: array-of-DT cannot be dereferenced
         ! inside a do concurrent on-device).
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_halo_centre(ms%tracers(it)%c, ms%nz_ml, device_resident)
            end do
         end if
      end if
      call oh_count_suppress_off()
      call profiler_stop("ocean_comms_ml")

   end subroutine ocean_halo_exchange_ml_state

   subroutine ocean_seam_refresh_surface_stress(ss, grid, bc, device_resident)
      !! Make the surface-stress pair valid in every ghost cell, then re-derive `stress_mag` from it.
      !!
      !! **Why.**  `tau_x`/`tau_y` are C-grid face fields that several kernels read ONE CELL
      !! BEYOND the cell they write:
      !!
      !!   * `ocean_surfstress_derived_impl` averages `tau_x(i)`+`tau_x(i+1)` into the cell-centred
      !!     `stress_mag`, which feeds KPP/EPBL `u_*`.
      !!   * `mle_face_ustar_x/y` (Fox-Kemper / Bodner) take a 4-point corner average reaching
      !!     `tau_y(i-1, :)` / `tau_x(:, j-1)`.
      !!
      !! At an MPI seam those reads land in ghost cells that belong to the neighbour rank, so they
      !! MUST come from an exchange.  Nothing may extrapolate them: a zero-gradient / edge-copy fill
      !! substitutes this rank's edge value for the neighbour's real data, which is
      !! decomposition-dependent and invisible to any single-rank test (MOM6 likewise
      !! halo-exchanges the stress pair and never extrapolates forcing).
      !!
      !! **Order is load-bearing** and matches the prognostic-state path in
      !! `ocean_dyn_step_split`: exchange, THEN periodic wrap on any axis the exchange did not own,
      !! THEN the north fold.  The periodic kernels are skipped on a decomposed axis because the
      !! halo already filled those ghosts; running both would overwrite correct neighbour data with
      !! a local wrap (see `rdb_ocean_periodic`).
      !!
      !! `stress_mag` needs no wrap or fold of its own: it is recomputed LAST, over the full array,
      !! from a `tau` pair whose ghosts are already valid.
      !!
      !! Safe to call before `ocean_state_enter_data` with `device_resident = .false.` (the
      !! configure-time seed path).
      type(ocean_surface_stress_t), intent(inout) :: ss
         !! Stress slot whose `tau_x`/`tau_y` ghosts are to be filled and whose `stress_mag` is
         !! then refreshed.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `periodic_x`/`periodic_y`/`north_fold`.
      logical, intent(in), optional :: device_resident
         !! Forwarded to the halo primitives; `.false.` for host-side configure-time calls.

      integer :: nxt, nyt, nxp, nyp, ng
      logical :: wrap_x, wrap_y

      if (.not. allocated(ss%tau_x) .or. .not. allocated(ss%tau_y)) return

      nxt = grid%nx_total
      nyt = grid%ny_total
      nxp = grid%nx_phys
      nyp = grid%ny_phys
      ng = grid%nghost

      call profiler_start("ocean_comms_stress")
      call oh_count_suppress_on()
      call ocean_halo_face_x(ss%tau_x, device_resident)
      call ocean_halo_face_y(ss%tau_y, device_resident)
      call oh_count_suppress_off()
      call profiler_stop("ocean_comms_stress")

      ! Local periodic wrap only on an axis the halo did NOT own.
      wrap_x = bc%periodic_x .and. (.not. ocean_halo_is_decomposed_x())
      wrap_y = bc%periodic_y .and. (.not. ocean_halo_is_decomposed_y())
      if (wrap_x .or. wrap_y) then
         call ocean_periodic_wrap_face_x_2d(ss%tau_x, nxt + 1, nyt, &
                                            nxp, nyp, ng, wrap_x, wrap_y)
         call ocean_periodic_wrap_face_y_2d(ss%tau_y, nxt, nyt + 1, &
                                            nxp, nyp, ng, wrap_x, wrap_y)
      end if

      ! Tripolar north fold.  `tau_x`/`tau_y` are TRUE VECTOR components, so the sign-flipping
      ! u/v-face variants are the correct ones (the scalar-copy duplicates in `rdb_ocean_metrics`
      ! exist because those are NOT vectors).  px = 1: the local kernels; px > 1: one
      ! owner-routed exchange group (`ocean_fold_wrap_stress`).
      if (bc%north_fold) call ocean_fold_wrap_stress(grid, bc, ss%tau_x, ss%tau_y, device_resident)

      call ocean_surface_stress_set_derived(grid, ss)
   end subroutine ocean_seam_refresh_surface_stress

   subroutine ocean_halo_exchange_ice_state(ice, grid, bc, device_resident)
      !! Make the sea-ice CATEGORY state valid in every ghost cell: `part_size`, `m_ice`,
      !! `m_snow`, `enth_ice`, `sal_ice`, `enth_snow`, one two-pass centre exchange each, all
      !! categories (and ice layers) in one message per direction, THEN the tripolar north fold
      !! of each.
      !!
      !! **Why.**  Nothing inside the ice step refreshes these ghosts (the column thermodynamics,
      !! ITD and transport compress write PHYSICAL cells only), yet three consumers read them one
      !! cell into the halo: the EVP's category gather (`mis`/`mice`/`ci` over the full array, then
      !! strength, face mass and corner ratios), and the stress coupler's face concentration
      !! `a_u = (ci(i-1)+ci(i))/2` at the west/south-most owned face.  On one rank with a periodic
      !! axis the primitives' local wrap closes the seam the same way (see `rdb_ice_evp`).
      !!
      !! **The fold.**  On a `north = 'tripolar_fold'` grid the MPI/periodic exchange fills every
      !! ghost EXCEPT the north cap: the fold seam needs its own 180-degree-rotated mirror
      !! (`rdb_ocean_fold`), which `ocean_halo_centre` knows nothing about.  Without it the
      !! north-fold ghost band is stale, so the ITD/transport readers one cell into it on the
      !! fold-seam row see an unrelated cell (a mass source with no physical origin).  Every field
      !! here is a per-category SCALAR (mass, enthalpy, salinity, fractional area), never a
      !! vector, so the fold is always the `negate=.false.` copy contract
      !! (`ocean_fold_wrap_centre_flat`).
      !!
      !! **When.**  At the end of every thermo block (the category state changes only there) and
      !! once at cold-start configure, host-side, BEFORE `enter_data` and NEVER on a warm restart
      !! (the checkpoint carries the writer's ghosts; re-deriving them resumes a different state).
      !! Single-rank non-periodic: a no-op.  Requires `ocean_halo_init`; the caller skips it
      !! otherwise.  The fold itself is gated independently on `bc%north_fold` and no-ops on any
      !! non-tripolar grid.
      !!
      !! The rank-4 `enth_ice`/`sal_ice`/`enth_snow` and the `0:ncat` `part_size` are contiguous
      !! and go out as one flat `nz` each, through an explicit-shape seam (`ice_halo_centre_flat`),
      !! never the aggregate `ice` (component arrays only).
      type(ocean_sea_ice_t), intent(inout) :: ice
         !! Live sea-ice slot (`ice%is_init`); a no-op otherwise.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `north_fold` + the grid metrics the fold kernels need.
      logical, intent(in), optional :: device_resident
         !! Forwarded to the halo primitives; `.false.` for the host-side configure-time call.

      integer :: nxt, nyt

      if (.not. ice%is_init) return
      nxt = ice%nx_total
      nyt = ice%ny_total

      call profiler_start("ice_comms_state")
      call oh_count_suppress_on()
      call ice_halo_centre_flat(ice%part_size, nxt, nyt, ice%ncat + 1, device_resident)
      call ice_halo_centre_flat(ice%m_ice, nxt, nyt, ice%ncat, device_resident)
      call ice_halo_centre_flat(ice%m_snow, nxt, nyt, ice%ncat, device_resident)
      call ice_halo_centre_flat(ice%enth_ice, nxt, nyt, ice%ncat*ice%nk_ice, device_resident)
      call ice_halo_centre_flat(ice%sal_ice, nxt, nyt, ice%ncat*ice%nk_ice, device_resident)
      call ice_halo_centre_flat(ice%enth_snow, nxt, nyt, ice%ncat, device_resident)
      call oh_count_suppress_off()
      call profiler_stop("ice_comms_state")

      ! Tripolar north fold.  Every field above is a per-category SCALAR, never a vector, so each
      ! fold is the plain copy (`negate=.false.`) contract (`ocean_fold_wrap_centre_flat`).  No-op
      ! off a tripolar grid (`bc%north_fold = .false.`).
      if (bc%north_fold) then
         call ocean_fold_wrap_centre_flat(grid, bc, ice%part_size, nxt, nyt, &
                                          ice%ncat + 1, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%m_ice, nxt, nyt, &
                                          ice%ncat, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%m_snow, nxt, nyt, &
                                          ice%ncat, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%enth_ice, nxt, nyt, &
                                          ice%ncat*ice%nk_ice, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%sal_ice, nxt, nyt, &
                                          ice%ncat*ice%nk_ice, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%enth_snow, nxt, nyt, &
                                          ice%ncat, device_resident)
      end if
   end subroutine ocean_halo_exchange_ice_state

   subroutine ocean_halo_exchange_ice_fluxes(ice, grid, bc, device_resident)
      !! Seam ghosts of the three per-cell ice->ocean flux diagnostics the couplers hand to the
      !! ocean (`salt_flux_diag`, `heat_flux_diag`, `sw_thru_diag`), one two-pass centre exchange
      !! each, plus the tripolar north fold of the same three fields (plain-copy scalar contract).
      !!
      !! **Why.**  The column driver, frazil uptake and snowfall share write them on PHYSICAL
      !! cells only, but the brine / heat / shortwave couplers copy them over the FULL array into
      !! `Q_salt` / `Q_heat` / `q_sw` (or their components), and the ocean's surface-flux
      !! application reads a seam ghost before its next exchange.  A stale ghost there is the
      !! neighbour's flux replaced by this tile's old one.  Call after the last contributor and
      !! before the couplers.  Single-rank non-periodic: a no-op; requires `ocean_halo_init`.
      type(ocean_sea_ice_t), intent(inout) :: ice
         !! Live sea-ice slot (`ice%is_init`); a no-op otherwise.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `north_fold` + the grid metrics the fold kernels need.
      logical, intent(in), optional :: device_resident
         !! Forwarded to the halo primitives.

      if (.not. ice%is_init) return
      call profiler_start("ice_comms_fluxes")
      call oh_count_suppress_on()
      call ocean_halo_centre(ice%salt_flux_diag, device_resident)
      call ocean_halo_centre(ice%heat_flux_diag, device_resident)
      call ocean_halo_centre(ice%sw_thru_diag, device_resident)
      call oh_count_suppress_off()
      call profiler_stop("ice_comms_fluxes")

      if (bc%north_fold) then
         call ocean_fold_wrap_centre_flat(grid, bc, ice%salt_flux_diag, &
                                          size(ice%salt_flux_diag, 1), &
                                          size(ice%salt_flux_diag, 2), 1, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%heat_flux_diag, &
                                          size(ice%heat_flux_diag, 1), &
                                          size(ice%heat_flux_diag, 2), 1, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%sw_thru_diag, &
                                          size(ice%sw_thru_diag, 1), &
                                          size(ice%sw_thru_diag, 2), 1, device_resident)
      end if
   end subroutine ocean_halo_exchange_ice_fluxes

   subroutine ocean_halo_exchange_centre_field(fld, grid, bc, device_resident)
      !! Seam ghosts of ONE cell-centred 2-D forcing field a file reader filled on physical cells
      !! only: a two-pass centre exchange (MPI, or the periodic wrap on a single rank) plus the
      !! tripolar north fold.  Users: the SSS-restoring target (its deposit kernel runs over the
      !! full array, so a stale ghost would make the seam tile disagree with its neighbour), the
      !! chlorophyll field, the data-override `Q_heat`/`Q_salt` writes (components off), and the
      !! assembled `Q_heat`/`Q_salt`/`sw_net` that KPP/EPBL read in the ghost columns
      !! (`ocean_seam_refresh_surface_flux`, `ocean_seam_refresh_sw_net`).  Single-rank
      !! non-periodic: a no-op; requires `ocean_halo_init`.
      real(wp), intent(inout) :: fld(:, :)
         !! Cell-centred field `(nx_total, ny_total)`.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `north_fold` + the grid metrics the fold kernels need.
      logical, intent(in), optional :: device_resident
         !! Forwarded to the halo primitives.

      call oh_count_suppress_on()
      call ocean_halo_centre(fld, device_resident)
      call oh_count_suppress_off()
      if (bc%north_fold) then
         call ocean_fold_wrap_centre_flat(grid, bc, fld, size(fld, 1), size(fld, 2), 1, &
                                          device_resident)
      end if
   end subroutine ocean_halo_exchange_centre_field

   subroutine ocean_seam_refresh_surface_flux(sf, grid, bc, device_resident)
      !! Seam ghosts of the ASSEMBLED `Q_heat` / `Q_salt`: one centre exchange each (MPI, or the
      !! periodic wrap on one rank) plus the tripolar fold.
      !!
      !! **Why.**  The assembler sums components over the whole array, but a physical-span-only
      !! filler (the bulk consumer, a data-override reader, the ice-shelf cavity bands) leaves its
      !! components' ghosts stale, so the ghost `Q_heat`/`Q_salt` lacks that part.  KPP and EPBL
      !! loop the full array and read the flux in the ghost columns (`B_0`), set `kv` there, and
      !! the momentum viscosity averages the ghost-column `kv` into the first owned face: a
      !! decomposed run then differs from the serial one, and the serial periodic seam from the
      !! interior.  Exchanged, never extrapolated.  Call right after
      !! `ocean_surface_flux_assemble` (same thermo cadence); a no-op unless `sf%use_components`,
      !! and unconditional beyond that (no per-filler flag: where the ghosts are already right it
      !! rewrites identical bits).  Both fields are scalars: no sign flip at the fold.  Under
      !! `freshwater = "mass"` the assembled `fw_net` and `Q_salt_tracer` ride along.
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      logical, intent(in), optional :: device_resident

      if (.not. sf%use_components) return
      call profiler_start("ocean_comms_flux")
      call ocean_halo_exchange_centre_field(sf%Q_heat, grid, bc, device_resident)
      call ocean_halo_exchange_centre_field(sf%Q_salt, grid, bc, device_resident)
      if (sf%fw_mass) then
         ! The fresh-water mass step spends `fw_net` over the FULL array (ghost `h` must equal the
         ! neighbour's owned `h`) and the tracer deposit reads `Q_salt_tracer` there too: both
         ! snapshots need their seam ghosts.
         call ocean_halo_exchange_centre_field(sf%fw_net, grid, bc, device_resident)
         call ocean_halo_exchange_centre_field(sf%Q_salt_tracer, grid, bc, device_resident)
      end if
      call profiler_stop("ocean_comms_flux")
   end subroutine ocean_seam_refresh_surface_flux

   subroutine ocean_seam_refresh_sw_net(sf, grid, bc, device_resident)
      !! Seam ghosts of `sw_net = q_sw + sw_ice`, formed over the full array from a `q_sw` the bulk
      !! consumer wrote on physical cells only.  Read in the ghost columns by the KPP shortwave
      !! coupling and the EPBL penetrating-SW TKE ledger.  Call right after
      !! `ocean_surface_flux_refresh_sw_net`; a no-op unless that routine ran
      !! (`use_components .and. sw_from_qsw`).
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
      logical, intent(in), optional :: device_resident

      if (.not. sf%use_components .or. .not. sf%sw_from_qsw) return
      call profiler_start("ocean_comms_flux")
      call ocean_halo_exchange_centre_field(sf%sw_net, grid, bc, device_resident)
      call profiler_stop("ocean_comms_flux")
   end subroutine ocean_seam_refresh_sw_net

   subroutine ocean_halo_exchange_ice_transport(ice, grid, bc, device_resident)
      !! Seam ghosts every advective substep of `ice_transport_step` reads: the cell-averaged
      !! category masses `mca_ice`/`mca_snow` (the PPM donors, 5-point stencil) and the riding
      !! intensive tracers `m_ice`, `enth_ice`, `sal_ice`, `enth_snow` (the PCM donors).  `mca_*`
      !! ghosts are zeroed by the IST->CAS conversion and the ride/mass updates leave the ghost
      !! band one substep old, so this runs at the top of EVERY substep.  On one rank with a
      !! periodic axis the primitives wrap.  Also carries the tripolar north fold of the same six
      !! fields (plain-copy scalar contract); without it the fold-seam row's advective stencil
      !! reads a stale mirror cell every substep.
      type(ocean_sea_ice_t), intent(inout) :: ice
         !! Live sea-ice slot (`ice%is_init`); a no-op otherwise.
      type(hgrid_t), intent(in) :: grid
      type(ocean_bc_state_t), intent(in) :: bc
         !! Supplies `north_fold` + the grid metrics the fold kernels need.
      logical, intent(in), optional :: device_resident
         !! Forwarded to the halo primitives.

      integer :: nxt, nyt

      if (.not. ice%is_init) return
      nxt = ice%nx_total
      nyt = ice%ny_total
      call profiler_start("ice_comms_transport")
      call oh_count_suppress_on()
      call ice_halo_centre_flat(ice%mca_ice, nxt, nyt, ice%ncat, device_resident)
      call ice_halo_centre_flat(ice%mca_snow, nxt, nyt, ice%ncat, device_resident)
      call ice_halo_centre_flat(ice%m_ice, nxt, nyt, ice%ncat, device_resident)
      call ice_halo_centre_flat(ice%enth_ice, nxt, nyt, ice%ncat*ice%nk_ice, device_resident)
      call ice_halo_centre_flat(ice%sal_ice, nxt, nyt, ice%ncat*ice%nk_ice, device_resident)
      call ice_halo_centre_flat(ice%enth_snow, nxt, nyt, ice%ncat, device_resident)
      call oh_count_suppress_off()
      call profiler_stop("ice_comms_transport")

      if (bc%north_fold) then
         call ocean_fold_wrap_centre_flat(grid, bc, ice%mca_ice, nxt, nyt, &
                                          ice%ncat, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%mca_snow, nxt, nyt, &
                                          ice%ncat, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%m_ice, nxt, nyt, &
                                          ice%ncat, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%enth_ice, nxt, nyt, &
                                          ice%ncat*ice%nk_ice, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%sal_ice, nxt, nyt, &
                                          ice%ncat*ice%nk_ice, device_resident)
         call ocean_fold_wrap_centre_flat(grid, bc, ice%enth_snow, nxt, nyt, &
                                          ice%ncat, device_resident)
      end if
   end subroutine ocean_halo_exchange_ice_transport

   subroutine ice_halo_centre_flat(fld, nxt, nyt, nz, device_resident)
      !! Explicit-shape seam: a contiguous ice array of any rank (`0:ncat` third bound, rank-4
      !! category x layer) is handed in by sequence association and exchanged as one
      !! `(nxt, nyt, nz)` centre field.  The generic `ocean_halo_centre` resolves on the DUMMY's
      !! rank, so the rank-4 actuals cannot call it directly.
      integer, intent(in) :: nxt, nyt, nz
      real(wp), intent(inout) :: fld(nxt, nyt, nz)
      logical, intent(in), optional :: device_resident

      call ocean_halo_centre(fld, nz, device_resident)
   end subroutine ice_halo_centre_flat

end module rdb_ocean_halo_state
