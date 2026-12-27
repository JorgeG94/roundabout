!! Ocean surface heat and salt fluxes act on the surface live layer. Heat is positive downward,
!! `dT/dt = Q_heat/(rho_0*cp*h)`; salt is positive salinifying, `dS/dt = Q_salt/(rho_0*h)`. KPP and
!! EPBL also read these fields for buoyancy forcing.
!!
!! With `[ocean.forcing] enable_components`, the assembler alone writes `Q_heat`, `Q_salt` and the
!! derived mass-enthalpy fields; only the C API setters below also add their change where the next step
!! must spend it. Fillers own their components, update device data before assembly, set the matching
!! `has_*` flags and give enthalpy for mass inputs. Runoff enters at the layer temperature in mass mode
!! and is refused in freshwater `"none"`. Restart state: the assembled flux, the interval sums and, of the
!! components, `heat_cavity`, `salt_cavity` and (CICE) `sw_ice`. The engine refreshes the assembled
!! flux and `sw_net` ghosts after formation.
!!
!! The assembler masks atmospheric and sea-ice contributions by ice-shelf cover, never the cavity's
!! heat and salt. Shortwave penetration and restoring apply their own cover mask. Runoff enters
!! under the shelf in full; `[ocean.forcing] runoff_under_shelf` rules on its `q_fus_rof` there.
!!
!! Component ownership is exclusive. Data override or bulk forcing: atmosphere and fresh water. Data
!! override or `rdb_ocean_set_heat_flux` / `_set_salt_flux`, never both: `heat_added`, `salt_flux`. Ice
!! coupler: `heat_ice`, `salt_ice`, `sw_ice`. Cavity: `heat_cavity`, `salt_cavity`. Virtual freshwater
!! step: `salt_fw`. Frozen precipitation and runoff carry their fusion heat in `q_fus`/`q_fus_rof`.
!!
!! Under freshwater `"mass"`, assembled `fw_net` and `Q_salt_tracer` are restartable, seam-exchanged
!! snapshots for the real-volume and tracer steps. `Q_salt` keeps the virtual term for KPP/EPBL;
!! cavity mass mode keeps `salt_cavity` for buoyancy and undoes it for the tracer. Atmospheric
!! pressure joins `p_surf` only with `[ocean.psurf] atm_load`.

module rdb_ocean_surface_flux
   !! **Reproducibility.**  In this module the shortwave transmission `exp` and the Manizza opacity power (`sw_opacity_manizza`, `sw_transmission`,
   !! `sw_transmission_nb`, `sw_pe_cost_shape`) use the module-local `rdb_sm_exp`/`rdb_sm_pow`
   !! (`rdb_safe_math`); the deposition kernel and both boundary-layer schemes share these
   !! helpers, so they agree bit for bit and on any tile width.
   !!
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, SEAWATER_CP_DEFAULT, H_DIV_EPS, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   implicit none
   private

   public :: ocean_surface_flux_t
   public :: ocean_surface_flux_apply_tracers
   public :: bound_salinity_top_impl
   public :: ocean_surface_flux_apply_sw_penetration
   public :: ocean_surface_flux_refresh_sw_net
   public :: ocean_surface_flux_accumulate, ocean_surface_flux_apply_interval_mean
   public :: ocean_surface_flux_clear_accum, ocean_surface_flux_complete_interval
   public :: SF_NACC
   public :: ocean_surface_restore_apply_tracers
   public :: ocean_surface_flux_assemble
   public :: ocean_surface_flux_apply_cover_const
   public :: sw_transmission
   public :: sw_transmission_nb
   public :: sw_band_fractions
   public :: sw_opacity_manizza
   public :: sw_pe_cost_shape
   public :: sw_source_is_implemented
   public :: ocean_surface_flux_fw_virtual_step
   public :: ocean_surface_flux_apply_ice_load, ocean_surface_flux_ice_load_impl
   public :: ocean_surface_flux_ice_drift_begin, ocean_surface_flux_ice_drift_end
   public :: ocean_surface_flux_assemble_p_surf
   public :: ocean_surface_flux_set_ice_ground, ocean_surface_flux_ice_load_floating
   public :: parse_surface_freshwater
   public :: SURF_FW_NONE, SURF_FW_VIRTUAL, SURF_FW_MASS, SURF_FW_INVALID
   public :: parse_runoff_under_shelf
   public :: ROF_SHELF_CONSERVE, ROF_SHELF_MOM6, ROF_SHELF_INVALID

   ! Visible share of the total shortwave when only the total is carried
   ! (Manizza et al. 2005): SW_vis = 0.42*SW, SW_nir = SW - SW_vis.
   integer, parameter :: SF_NACC = 15
      !! Number of per-step atmospheric / data-forcing components carried by the interval-mean
      !! accumulator (`sf%accum`), in this slot order: `q_sw, q_lw, q_lat, q_sens, q_fus, q_fus_rof,
      !! heat_added, evap, lprec, fprec, lrunoff, frunoff, salt_flux, heat_content_lprec,
      !! heat_content_fprec`.
   integer, parameter :: SF_ACC_HEAT_ADDED = 7, SF_ACC_SALT_FLUX = 13
      !! Slots of `heat_added` and `salt_flux` in `sf%accum`.
   real(wp), parameter, public :: SW_VIS_FRAC = 0.42_wp

   ! Seconds per day — converts the MOM6 `FLUXCONST` piston velocity
   ! (specified in m/day) to MKS m/s at the seed call.
   real(wp), parameter :: SECONDS_PER_DAY = 86400.0_wp

   ! `[ocean.forcing] freshwater` codes (mirrors the `nml_enum` list).
   integer, parameter :: SURF_FW_NONE = 0
   integer, parameter :: SURF_FW_VIRTUAL = 1
   integer, parameter :: SURF_FW_MASS = 2
   integer, parameter :: SURF_FW_INVALID = -1

   ! `[ocean.forcing] runoff_under_shelf` codes (mirrors the `nml_enum` list).
   integer, parameter :: ROF_SHELF_CONSERVE = 0
   integer, parameter :: ROF_SHELF_MOM6 = 1
   integer, parameter :: ROF_SHELF_INVALID = -1

   ! Specific heat capacity of seawater (J/kg/K): alias of
   ! `SEAWATER_CP_DEFAULT` (MOM6 `C_P` as set by ACCESS-OM3).
   real(wp), parameter, public :: SEAWATER_CP = SEAWATER_CP_DEFAULT

   type :: ocean_surface_flux_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.
      logical :: has_heat = .false.
         !! True when `Q_heat` carries a non-zero fill (set by
         !! `set_surface_flux_const` when `q_heat_val /= 0`).
         !! Any future field-fill path (A3 data-override, A4 restoring)
         !! MUST set `has_heat = .true.` after writing into `Q_heat`
         !! so the apply-tracers kernel fires.  Host-side flag only
         !! (early-return guard in `ocean_surface_flux_apply_tracers`).
      logical :: bound_salinity = .false.
         !! OM3 `BOUND_SALINITY` (`[ocean.ice] bound_salinity`): after
         !! the surface salt flux, floor the top-layer salinity at
         !! `min_salinity`.  Host-side scalar latched at configure.
      real(wp) :: min_salinity = 0.0_wp
         !! Floor for `bound_salinity` (same units as the S tracer).
      logical :: has_salt = .false.
         !! True when `Q_salt` carries a non-zero fill (set by
         !! `set_surface_flux_const` when `q_salt_val /= 0`).
         !! Same contract as `has_heat` for any field-fill path.
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3): the `dt/(rho0*cp)` heat and `dt/rho0` salt
         !! divisors applied to EVERY surface tracer source, including the sea-ice coupler's
         !! `Q_heat`/`Q_salt`.
         !!
         !! ASSIGNED FROM CONFIG by `configure_ocean_reference_density` (`[ocean.ic] rho_0` ->
         !! `eos%rho0`). The literal is only the pre-configure default; do not read it as the run
         !! value. Host scalar: the divisor folds into `inv_scale` on the host, so no `!$acc update
         !! device`.
      real(wp) :: cp = SEAWATER_CP
         !! Specific heat capacity (J/kg/K).
      real(wp) :: h_min = 1.0e-3_wp
         !! Floor on the surface-layer thickness in the `1/h_top`
         !! division — keeps the kernel finite when the top layer
         !! pinches out.
      real(wp) :: Q_heat_const = 0.0_wp
         !! Scalar fill source for `Q_heat(:,:)`.  Seeded from
         !! `[ocean.thermo] q_heat` by `set_surface_flux_const`.
         !! Kept for diagnostic logging; kernels read `Q_heat` directly.
      real(wp) :: Q_salt_const = 0.0_wp
         !! Scalar fill source for `Q_salt(:,:)`.  Seeded from
         !! `[ocean.thermo] q_salt` by `set_surface_flux_const`.

      logical :: has_sw = .false.
         !! True when shortwave penetration is active (set by
         !! `set_sw_penetration` when `sw_pen_frac /= 0`).  Host-side
         !! gate only — `ocean_surface_flux_apply_sw_penetration`
         !! early-returns unless this is set, so the default-off path
         !! leaves the surface-flux deposition byte-for-byte unchanged.
      logical :: sw_from_qsw = .false.
         !! Irradiance source for shortwave penetration and the boundary-layer SW coupling.
         !! `.false.` (default, `sw_source="net_heat"`, legacy and bit-identical): the NET heat flux
         !! `Q_heat`. `.true.` (`sw_source="q_sw"`): the dedicated `q_sw` component (>= 0), which
         !! removes the night-time negative-`I0` hazard where `sw_pen_frac*Q_heat < 0`. Set by
         !! `set_sw_penetration`; host-side gate only, so the conditionally-allocated `q_sw` is
         !! never read in a device kernel.
      real(wp) :: sw_pen_frac = 0.0_wp
         !! Penetrating fraction of `Q_heat` carried below the surface
         !! layer as a two-band exponential (Paulson & Simpson 1977).
         !! 0 = off (all of `Q_heat` lands at `k = nz`, legacy path).
      real(wp) :: sw_band_ratio = 0.58_wp
         !! Band-1 weight `R` of the two-band irradiance decay.  Jerlov
         !! type I (clear open ocean) default.
      real(wp) :: sw_zeta1 = 0.35_wp
         !! Band-1 e-folding depth (m) — the rapidly-absorbed
         !! red/near-IR band.
      real(wp) :: sw_zeta2 = 23.0_wp
         !! Band-2 e-folding depth (m) — the slowly-absorbed
         !! blue/green band.
      real(wp) :: sw_bed_minthick = 0.0_wp
         !! Minimum water thickness (m) that absorbs the shortwave still left
         !! at the bed (MOM6 `PEN_SW_ABSORB_MINTHICK`; `[ocean.thermo]
         !! sw_bed_absorb_minthick`, default 1 m).  The bed residual is
         !! spread, thickness-weighted, over the deepest live layers until
         !! they hold at least this much water, so a sliver just above
         !! `H_VANISHED` at the base of a shallow column cannot take it all
         !! (it heated such layers by hundreds of kelvin per thermo step).
         !! `0` = all in the deepest live layer, the original rule.
      logical :: sw_chl = .false.
         !! `.true.` under `[ocean.thermo] sw_scheme = "manizza05"`: the
         !! deposition kernel, the KPP `B_0` coupling and the EPBL SW ledger
         !! then use the N-band `sw_frac`/`sw_kappa` instead of the two-band
         !! `sw_band_ratio`/`sw_zeta1/2`.  Set by `set_sw_chl`; host-side
         !! gate only (passed to the kernels by value).
      integer :: sw_nb = 1
         !! Number of bands carried in `sw_frac`/`sw_kappa` (1 = inert
         !! placeholder when `sw_chl = .false.`).
      real(wp), allocatable :: sw_frac(:)
         !! `(sw_nb)` share of the total shortwave in each band; sums to 1.
         !! Always allocated (size-1 placeholder when off) and always
         !! device-mapped, so the kernels can take it as an explicit-shape
         !! dummy on every path.
      real(wp), allocatable :: sw_kappa(:, :, :)
         !! `(nx, ny, sw_nb)` per-column band opacity (m-1), uniform in
         !! depth within a column.  Refreshed once per outer step from the
         !! chlorophyll climatology (`rdb_ocean_sw_chl`).
      real(wp), allocatable :: sw_chl_field(:, :)
         !! `(nx, ny)` time-interpolated surface chlorophyll (mg m-3), the
         !! reader's destination.
      logical :: has_restore_T = .false.
         !! True when SST restoring is active (`enable_restore_temp .and.
         !! restore_piston_T /= 0`).  Host-side gate only —
         !! `ocean_surface_restore_apply_tracers` early-returns unless
         !! this or `has_restore_S` is set, so the default-off path is
         !! byte-for-byte unchanged.
      logical :: has_restore_S = .false.
         !! True when SSS restoring is active (`enable_restore_salt .and.
         !! restore_piston_S /= 0`).
      real(wp) :: restore_piston_T = 0.0_wp
         !! SST piston velocity (m/s), seeded from `[ocean.restore]
         !! piston_t` (m/day) via `/86400`.  The surface relaxation rate
         !! for a top layer of thickness `h_top` is
         !! `lambda = restore_piston_T / h_top` [1/s].
      real(wp) :: restore_piston_S = 0.0_wp
         !! SSS piston velocity (m/s).
      real(wp) :: restore_T_target = 0.0_wp
         !! Scalar target SST (degC).  Read by-value into the device
         !! `_impl` kernel — no per-cell field (so no extra device
         !! array, the `enter_data` orchestrator is untouched).  A
         !! 2D-field target is the documented A4-v2 follow-up.
      real(wp) :: restore_S_target = 0.0_wp
         !! Scalar target SSS (PSU).
      logical :: has_restore_S_file = .false.
         !! True when SSS restoring is FILE-based (`set_restore_file`).
         !! Mutually exclusive with `has_restore_S` (the scalar content-
         !! injection gate): the file path is driven by
         !! `rdb_ocean_sss_restore::ocean_sss_restore_apply`, which owns
         !! the clamp, the global net-zero adjustment and the deposit.
      real(wp) :: sss_piston = 0.0_wp
         !! File-restoring piston velocity (m/s).
      real(wp) :: sss_max_delta = 999.0_wp
         !! Cap on `|S_target - S|` (g/kg); 999 = no clamp.
      integer :: sss_net_mode = 0
         !! Global net-salt adjustment: 0 none, 1 subtract the wet-area
         !! mean, 2 scale the larger-magnitude sign (OM3 default).
      logical :: sss_convert_sp = .false.
         !! `.true.` ⇒ the file holds Practical Salinity and the model S is
         !! Absolute/Reference (`cons_abs`): convert per cell, `sr_from_sp`.
      real(wp), allocatable :: sss_target(:, :)
         !! File-restoring target salinity [model convention before the
         !! optional SP conversion], blended each outer step by
         !! `ocean_data_forcing_apply`.  Allocated only by
         !! `set_restore_file`; device-mapped only then.
      real(wp), allocatable :: Q_heat(:, :)
         !! 2D net surface heat flux (W/m^2, positive downward),
         !! shape `(nx, ny)`.  Fill via `set_surface_flux_const` for
         !! spatially-uniform forcing (the default); Area-A3 override
         !! or Area-A4 restoring writes the field directly.
      real(wp), allocatable :: Q_salt(:, :)
         !! 2D net surface salt flux (g salt/m^2/s, positive salinifies),
         !! shape `(nx, ny)`: salinity (g/kg) times kg/m^2/s, 1000 times the
         !! salt mass flux in kg/m^2/s, since `dS/dt = Q_salt/(rho0*h)`.

      ! ---- Component set — allocated iff `use_components` ----
      logical :: use_components = .false.
         !! Master gate (`[ocean.forcing] enable_components`).  `.false.`
         !! (default): none of the arrays below are allocated,
         !! `ocean_surface_flux_assemble` is a no-op, and `Q_heat`/`Q_salt`
         !! are filled exactly as today — bit-identical.  `.true.`:
         !! allocates the component set (`set_components`) and the
         !! assembler rebuilds `Q_heat`/`Q_salt` every thermo step.
      real(wp) :: q_assembled = 0.0_wp
         !! Host latch, 1 once `ocean_surface_flux_assemble` has derived
         !! `Q_heat`/`Q_salt` from the component set.  From then on the
         !! two arrays are CARRIED state: the assembler runs at the END of
         !! a thermo step and the steps up to the next one read what it
         !! left (SST-dependent terms included), so with `use_components`
         !! they are checkpointed, and this latch tells a warm restart
         !! that the checkpointed arrays are an assembly to resume from
         !! (0 => an older checkpoint or none yet: the configure-time
         !! seed stands).  A real, not a logical, because the restart
         !! registry carries real scalars.
      logical :: has_mass_flux = .false.
         !! Host-side latch — set by a filler after writing ANY of
         !! `evap`/`lprec`/`fprec`/`vprec`/`lrunoff`/`frunoff`/
         !! `seaice_melt`.  Informational only: no kernel reads it
         !! (the fresh-water kernels read the arrays themselves).  Same contract as
         !! `has_heat` (`:56-62`) — never set from a device reduction.
      logical :: fw_virtual = .false.
         !! `[ocean.forcing] freshwater = "virtual"`: the net fresh-water
         !! mass flux becomes the virtual salt flux `salt_fw`
         !! (`ocean_surface_flux_fw_virtual_step`), summed by the assembler,
         !! and the enthalpy of that mass no longer enters `Q_heat` (no mass
         !! moves, so isothermal mass changes nothing).  Host-side gate,
         !! latched by `set_freshwater`; `.false.` is the bit-identical
         !! default.
      logical :: fw_mass = .false.
         !! `[ocean.forcing] freshwater = "mass"`: the net fresh-water mass
         !! flux `fw_net` moves REAL Boussinesq volume into / out of the first
         !! live layer (`ocean_surface_fw_mass_step`, module
         !! `rdb_ocean_surface_fw_mass`).  The virtual salt flux `salt_fw` is
         !! still assembled into `Q_salt` (the boundary-layer buoyancy forcing)
         !! and is excluded from `Q_salt_tracer`, which the tracer deposit
         !! reads.  Host-side gate, latched by `set_freshwater`.
      logical :: ice_load = .false.
         !! `[ocean.psurf] ice_load`: `p_surf` carries the sea-ice + snow weight
         !! (`ocean_surface_flux_apply_ice_load`).  Host-side gate, latched by
         !! `set_ice_load`, which also allocates `p_ice_load`.
      logical :: atm_load = .false.
         !! `[ocean.psurf] atm_load`: `p_surf` carries the bulk forcing's `p_surf_atm`
         !! (ghosts exchanged by the engine before the assembly).  Host-side gate, latched by
         !! `set_atm_load`.  `.false.`: the atmospheric part of `p_surf` is `p_surf_seed`.
      real(wp) :: p_surf_seed = 0.0_wp
         !! The configure-time uniform pressure (`[ocean.psurf] p_surf_const`) that `p_surf`
         !! held before the loads existed, kept so the per-step assembly can rebuild it.
      integer :: fw_mode = SURF_FW_NONE
         !! `SURF_FW_*` code latched by `set_freshwater` (the assembler's
         !! by-value selector).  `fw_virtual` / `fw_mass` are its logical views.
      real(wp) :: fw_evap_cfl_limit = 0.8_wp
         !! Largest fraction of a live layer's thickness one evaporative
         !! withdrawal may take (`[ocean.forcing] fw_evap_cfl_limit`, range
         !! (0, 1) -- 1 is refused, it could empty a layer); the unmet remainder is passed down the column.
      real(wp) :: rof_shelf_latent = 1.0_wp
         !! Share of `q_fus_rof` kept on ice-shelf-covered cells: 1 under `[ocean.forcing]
         !! runoff_under_shelf = "conserve"`, 0 under `"mom6"` (`set_runoff_under_shelf`).
      logical :: has_q_sw = .false.
         !! Host-side latch — set by a filler after writing `q_sw`
         !! (e.g. an ice `sw_thru` coupler).  **Not** the same as
         !! `has_sw` below (that gates shortwave *penetration*, an
         !! unrelated pre-existing switch) — do not conflate the two.

      real(wp), allocatable :: q_sw(:, :)
         !! Shortwave into the ocean (W/m^2, **>= 0**, positive down).
      real(wp), allocatable :: q_lw(:, :)
         !! Net longwave (W/m^2, typically **< 0**, positive down).
      real(wp), allocatable :: q_lat(:, :)
         !! Latent heat flux (W/m^2, typically **< 0**, positive down).
      real(wp), allocatable :: q_sens(:, :)
         !! Sensible heat flux (W/m^2, typically **< 0**, positive down).
      real(wp), allocatable :: q_fus(:, :)
         !! Latent heat of FUSION of frozen mass falling on open water
         !! (W/m^2, **<= 0**, positive down: melting snow cools the ocean).
         !! `q_fus = -L_f * fprec` with `fprec` the open-water-weighted
         !! snowfall the same writer puts in `fprec`.  A separate,
         !! phase-change term -- not part of `heat_content_fprec` (which is
         !! the sensible enthalpy of the MASS and belongs to the mass-flux
         !! treatment) -- because the latent heat of melting belongs to the
         !! snow whatever happens to its mass.  OWNED by the writer of
         !! `fprec` (the bulk-flux consumer); rewritten every step before
         !! the assembler, so not restart state.  Zero everywhere else.
      real(wp), allocatable :: q_fus_rof(:, :)
         !! Latent heat of FUSION of frozen RUNOFF / calving (W/m^2, **<= 0**,
         !! positive down): `q_fus_rof = -L_f * frunoff`.  The runoff twin of
         !! `q_fus`, kept separate so each has ONE owner: this one is written by
         !! the `[ocean.dataovr] frunoff` consumer (`ocean_data_forcing_apply`)
         !! and nobody else, `q_fus` by the writer of `fprec`.  Summed into
         !! `Q_heat` by the assembler; under an ice shelf it is scaled by
         !! `rof_shelf_latent`, not masked.  Rewritten every outer step, so not restart state.  Zero
         !! unless a `frunoff` file is registered.
      real(wp), allocatable :: heat_added(:, :)
         !! Restoring / flux-adjustment / "other" net heat term not
         !! decomposed into the radiative/turbulent bands above (W/m^2,
         !! either sign; MOM6 `heat_added`).  Written by the
         !! `[ocean.dataovr] heat` reader or by `rdb_ocean_set_heat_flux`,
         !! never both.  The sea ice's heat goes into `heat_ice`.
      real(wp), allocatable :: sw_net(:, :)
         !! **Total shortwave the `sw_source="q_sw"` consumers read**
         !! (W/m^2, >= 0): `q_sw + sw_ice`, the open-water share plus the
         !! ice-transmitted share.  Filled by
         !! `ocean_surface_flux_refresh_sw_net` (engine, once per step after
         !! the bulk consumer) ONLY when `sw_from_qsw`; the two-band/N-band
         !! penetration, the KPP surface-buoyancy shortwave coupling and the
         !! EPBL penetrating-SW TKE term all read it, so they see the same
         !! total.  Not restart state (re-derived every step).
      real(wp), allocatable :: heat_ice(:, :)
         !! **Sea-ice heat component** (W/m^2, positive DOWN, either sign): the ice's net heat to
         !! the ocean (`heat_flux_diag` for SIS2, `fhocn` for CICE-port). OWNED by the active
         !! hand-off (`ice_ocean_heat_flux` or `ice_cice_to_surface_flux`), never both in one run; a
         !! FULL OVERWRITE every thermo step, before the assembler sums it. A SEPARATE field from
         !! `heat_added`, so a second writer of `heat_added` (the `[ocean.dataovr] heat` reader) is
         !! never clobbered. Zero when ice is off. Not restart state: re-derived from
         !! `ice%heat_flux_diag` before reads.
      real(wp), allocatable :: salt_ice(:, :)
         !! **Sea-ice salt component** (g salt/m^2/s, as `Q_salt`, positive SALINIFIES):
         !! the brine-rejection / net-melt flux (`salt_flux_diag`, SIS2-derived)
         !! or the virtual-salt form `1000*fsalt - S_surf*fresh` (CICE-port).
         !! Same ownership as `heat_ice` (`ice_ocean_brine_flux` /
         !! `ice_cice_to_surface_flux`), separate from
         !! `salt_flux` for the same reason.
      real(wp), allocatable :: sw_ice(:, :)
         !! **Sea-ice transmitted shortwave component** (W/m^2, >= 0,
         !! positive DOWN; `sw_thru_diag` or `fswthru`, per CELL area).  Same
         !! ownership as `heat_ice` (`ice_ocean_sw_flux` /
         !! `ice_cice_to_surface_flux`), separate from `q_sw` so the
         !! bulk consumer's open-water shortwave (`ow*(1-albedo)*rsds`,
         !! rewritten every step) and the ice's transmitted share add in the
         !! assembler -- together one cell's worth.  The `sw_source="q_sw"`
         !! consumers read `sw_net = q_sw + sw_ice`.
      real(wp), allocatable :: heat_cavity(:, :)
         !! **Ice-shelf cavity basal-melt heat component** (W/m^2, positive DOWN,
         !! `[ocean.cavity_melt]`). OWNED by `rdb_ocean_cavity_flux`: `heat_cavity = -q_ocean`,
         !! where `q_ocean = rho_w*c_w*gamma_t*(T_w - T_b) > 0` is the turbulent flux OCEAN ->
         !! INTERFACE, so warm water under a shelf COOLS the column top. A SEPARATE field from
         !! `heat_added`, which the data-override reader and `rdb_ocean_set_heat_flux` overwrite:
         !! two writers on one slot clobber silently. Zero unless a cavity melt step ran.

      real(wp), allocatable :: evap(:, :)
         !! Evaporative mass flux (kg/m^2/s, **<= 0** — MOM6 convention,
         !! `(-1)*flux out of the ocean`).  v1: enthalpy + salt
         !! bookkeeping only — does NOT change column mass (real
         !! freshwater is a named follow-up, see the module docstring).
      real(wp), allocatable :: lprec(:, :)
         !! Liquid precipitation (kg/m^2/s, **>= 0** into the ocean).
      real(wp), allocatable :: fprec(:, :)
         !! Frozen precipitation / snowfall (kg/m^2/s, **>= 0**).
      real(wp), allocatable :: vprec(:, :)
         !! Virtual precipitation (kg/m^2/s, either sign — SSS-restoring
         !! convention; NOT wired to the restoring kernel in v1, see
         !! `set_restore` below and the module docstring's follow-up note).
      real(wp), allocatable :: lrunoff(:, :)
         !! Liquid river runoff (kg/m^2/s, **>= 0**).
      real(wp), allocatable :: frunoff(:, :)
         !! Frozen (calving/ice) runoff (kg/m^2/s, **>= 0**).
      real(wp), allocatable :: seaice_melt(:, :)
         !! Sea-ice melt-water mass flux (kg/m^2/s, **>0** = melt into
         !! the ocean, **<0** = formation / freezing withdraws mass).

      real(wp), allocatable :: heat_content_lprec(:, :)
         !! Enthalpy carried by `lprec` (W/m^2).  A filler that writes
         !! `lprec` MUST fill this — the v1 convenience is
         !! `SEAWATER_CP * T_source * lprec`.  The source (not the
         !! ocean) owns this enthalpy — see the module docstring §(d).
      real(wp), allocatable :: heat_content_fprec(:, :)
         !! Enthalpy carried by `fprec` (W/m^2).
      real(wp), allocatable :: heat_content_vprec(:, :)
         !! Enthalpy carried by `vprec` (W/m^2).
      real(wp), allocatable :: heat_content_lrunoff(:, :)
         !! Enthalpy carried by `lrunoff` (W/m^2). No writer: zero, so runoff enters at the
         !! temperature of its layer.
      real(wp), allocatable :: heat_content_frunoff(:, :)
         !! Enthalpy carried by `frunoff` (W/m^2). No writer: zero, as for `lrunoff`.
      real(wp), allocatable :: heat_content_seaice_melt(:, :)
         !! Enthalpy carried by `seaice_melt` (W/m^2).
      real(wp), allocatable :: heat_content_massin(:, :)
         !! **Assembler output — do NOT write.**  Sum of the six
         !! `heat_content_<flux>` companions above (W/m^2, >= 0 for warm
         !! inflow).  Filled by `ocean_surface_flux_assemble`.
      real(wp), allocatable :: heat_content_massout(:, :)
         !! **Assembler output — do NOT write.**  `SEAWATER_CP * T_sst *
         !! evap` (W/m^2, <= 0 since `evap <= 0`) — the enthalpy the ocean
         !! loses with evaporating mass, computed from the ocean's own
         !! surface temperature (the ocean, not a filler, owns this
         !! number). There is deliberately NO `heat_content_evap` field
         !! because evaporation is accounted for here. Filled by
         !! `ocean_surface_flux_assemble`.

      real(wp), allocatable :: salt_flux(:, :)
         !! Net surface salt-flux COMPONENT (g salt/m^2/s, **positive
         !! salinifies**), written by the `[ocean.dataovr] salt` reader or by
         !! `rdb_ocean_set_salt_flux`, never both (the sea ice's salt goes into
         !! `salt_ice`); the assembler adds `Q_salt_const` to produce
         !! `Q_salt`.  Virtual in v1 (no column-mass change).
      real(wp), allocatable :: salt_cavity(:, :)
         !! **Ice-shelf cavity basal-melt salt component**, same units and sign as `salt_flux`
         !! (`[ocean.cavity_melt]`). OWNED by `rdb_ocean_cavity_flux`; never written by the ice
         !! coupler. Fixed-mass dilution equivalent: `salt_cavity = -m_mass*(S_far - s_ice)`
         !! (derivation in `rdb_ocean_cavity_flux`), so melting (`m_mass > 0`) FRESHENS.
         !! `freshwater="virtual"` (default): that is the meltwater's whole effect.
         !! `freshwater="mass"`: the meltwater is a REAL volume source on the top layer, but this
         !! term is still assembled into `Q_salt` (KPP/EPBL buoyancy); `ocean_cavity_mass_step`
         !! removes the increment from the SALINITY TRACER in the same stage, so only the tracer
         !! reader is corrected.

      real(wp), allocatable :: salt_fw(:, :)
         !! **Virtual fresh-water salt component** (g salt/m^2/s, positive SALINIFIES):
         !! `-S_surf*F`, `F = lprec + fprec + evap + lrunoff + frunoff` (kg m-2 s-1, into the
         !! ocean), `S_surf` the first LIVE layer's salinity. OWNED by
         !! `ocean_surface_flux_fw_virtual_step` alone; a FULL OVERWRITE of the owned cells every
         !! thermo step before assembly (so not restart state). Seam ghosts are not exchanged
         !! (nothing reads the ghosts of `Q_salt`). Zero unless `fw_virtual` or `fw_mass`. Under
         !! `fw_virtual` the excluded terms are `vprec` (restoring, owed to its own consumer),
         !! `seaice_melt` (carried in `salt_ice`) and every cavity term; under `fw_mass`
         !! `seaice_melt + vprec` are added.  On an ice-shelf-covered cell only the two runoff
         !! terms are left in `F`: the mask is applied here, not in the assembler.
      real(wp), allocatable :: fw_net(:, :)
         !! **Assembler output — do NOT write.**  Net open-ocean fresh-water mass
         !! flux (kg m-2 s-1, positive INTO the ocean), `wet*(lprec + fprec + evap
         !! + lrunoff + frunoff + (seaice_melt + vprec))` (under an ice shelf only
         !! `lrunoff + frunoff`), the ONE assembled
         !! snapshot `ocean_surface_fw_mass_step` spends.  Written only under
         !! `freshwater = "mass"` (zero otherwise).  Carried between thermo steps,
         !! so it is restart state (`sf_fw_net`), and its seam ghosts are exchanged
         !! (`ocean_seam_refresh_surface_flux`).
      real(wp), allocatable :: Q_salt_tracer(:, :)
         !! **Assembler output — do NOT write.**  The salt flux the TRACER deposit
         !! reads under `freshwater = "mass"`: `Q_salt` without the virtual
         !! fresh-water term `salt_fw` (the real volume already dilutes).  Same
         !! carry / restart / exchange rules as `fw_net` (`sf_Q_salt_tracer`).
      real(wp), allocatable :: runoff(:, :)
         !! River-mixing input (kg m-2 s-1): `lrunoff + frunoff`, ghosts EXCHANGED.  Built
         !! by `ocean_data_forcing_apply` (its only writer) and ONLY when `river_runoff_on`
         !! (otherwise zero and never read); read by EPBL's river-mixing term in the
         !! ghost columns, which `lrunoff`/`frunoff` (physical cells only) cannot serve.
         !! Not masked by an ice shelf, because the water itself enters there.
      logical :: river_runoff_on = .false.
         !! `[ocean.epbl] rivermix_depth > 0` (set by `configure_ocean_epbl`): builds +
         !! exchanges `runoff` each step.  `.false.` => nothing built, bit-identical.
      real(wp), allocatable :: p_surf_atm(:, :)
         !! **Input component.**  Atmospheric surface-pressure load
         !! (Pa, >= 0).  Filled by an external reader / configure-time
         !! scalar seed — the sea-ice path never writes this field.
         !! Consumed by `p_surf` (`[ocean.psurf] atm_load`); zero otherwise.
      real(wp), allocatable :: p_surf(:, :)
         !! **Assembled total** (Pa, >= 0) — the atmospheric part (`p_surf_atm` under
         !! `atm_load`, else the configure seed) plus the ice mass-loading term, **full
         !! overwrite, never `+=`** (a `+=` ratchets the load across outer steps with no
         !! bound).  Read by the `eta_forcing` seam and by the ice dynamics' tilt; valid in
         !! the ghosts on every path.

      logical :: accum_on = .false.
         !! Interval-mean treatment of the per-step atmospheric components
         !! (`set_interval_mean`): true only with components on, thermodynamics on and
         !! `dt_therm_ratio > 1`.  Host latch.  Off (the default and every ratio-1 run) the
         !! accumulator is not allocated and no code path below runs: bit-identical.
      logical :: sw_net_stale = .false.
         !! Host latch, set by the restart read when the interval-mean treatment is on but the
         !! checkpoint carried no `sf_sw_net` (written at ratio 1 or before the treatment): the
         !! first `engine_step` then forms `sw_net` once from that step's `q_sw + sw_ice`, so it is
         !! never zero against the restored non-zero `Q_heat`, and clears this.
      real(wp) :: accum_n = 0.0_wp
         !! Host scalar: number of dynamic steps summed into `accum` since the last assembly.
         !! Restart state (`sf_accum_n`, with `sf_accum`): a checkpoint can fall mid-interval.
      real(wp), allocatable :: accum(:, :, :)
         !! `(nx, ny, SF_NACC)` running SUMS of the per-step atmospheric / data-forcing components
         !! (slot order at `SF_NACC`).  The thermodynamic step spends its surface flux over `N*dt`, so
         !! it must apply the TIME MEAN of the fluxes received during that interval, not one step's
         !! sample.  Added to after the fillers of every dynamic step
         !! (`ocean_surface_flux_accumulate`), turned into means at the assembling finalize
         !! (`ocean_surface_flux_apply_interval_mean`), zeroed after it
         !! (`ocean_surface_flux_clear_accum`).  Ice-side and cavity components are NOT here: they are
         !! already thermo-window quantities written by their own steps; wind stress is per-step.
         !! Allocated only when `accum_on`.

      real(wp), allocatable :: p_ice_load(:, :)
         !! **Input component of the ice loading** (Pa, >= 0): `g*(rho_i*vice + rho_s*vsno)` of the
         !! ice state the ocean was last told about (rebuilt at the end of the outer step that
         !! delivered water). Load and exchanged water change on the same step; atmospheric exchange
         !! changes the weight without moving water. Ice DRIFT moves no water, so the transport adds
         !! `g*(m_after - m_before)` on its own step (`ocean_surface_flux_ice_drift_begin`/`_end`).
         !! Holding drift until the next delivery is an INSTABILITY, not a bounded lag: the
         !! oscillation grows until a cell empties. Allocated only under `ice_load`. `p_surf = (seed
         !! or p_surf_atm) + p_ice_load` is the full overwrite. Carried between steps: restart state
         !! (`sf_p_ice_load`, `sf_p_ice_valid`).
      real(wp), allocatable :: p_ice_cap(:, :)
         !! `[ocean.psurf] ice_load_min_column > 0` (grounded ice): the largest ice load [Pa] the
         !! column can float, `rho0 g_bt max(H_ref - h_min, 0)`, static, ghosts included.  The
         !! assembly adds `min(p_ice_load, p_ice_cap)` to `p_surf`: the weight beyond it is carried by
         !! the seabed.  `p_ice_load` keeps the full weight.  Allocated (and mapped) only with the knob
         !! by `ocean_surface_flux_set_ice_ground`.
      real(wp), allocatable :: ice_mass_pre(:, :)
         !! Scratch of the drift update (kg/m2): `rho_i*vice + rho_s*vsno` summed over the
         !! categories, taken just before the ice transport (`ocean_surface_flux_ice_drift_begin`)
         !! and differenced against the state just after it (`_end`), so a cell the transport did
         !! not touch adds exactly zero.  Owned cells only; not restart state (it lives inside one
         !! transport call).  Allocated and mapped with `p_ice_load`.
      real(wp) :: p_ice_valid = 0.0_wp
         !! Host scalar: 1 once `p_ice_load` holds a refreshed load (the restart carries it, so
         !! a warm restart resumes the carried load rather than rebuilding it from an ice state
         !! that is ahead of the delivery).

      ! ---- Surface flux diagnostics (`rdb_ocean_surface_flux_diag`) ----
      integer :: diag_therm_ratio = 1
         !! `[ocean.vmix] dt_therm_ratio`, latched for the registration checks.
      logical :: diag_sw_chl = .false.
         !! `[ocean.thermo] sw_scheme = "manizza05"`, latched for the registration checks.
      logical :: diag_sw = .false.
         !! The input has penetrating shortwave, latched for the registration checks.
      logical :: diag_sw_from_qsw = .false.
         !! `[ocean.thermo] sw_source = "q_sw"`, latched for the registration checks.
      real(wp) :: diag_dt_therm = 0.0_wp
         !! Length of the current thermodynamic step (s), set by the engine before the diagnostics.
      logical :: diag_thermo = .false.
         !! `[ocean.thermo] enable_thermodynamics`, latched for the registration checks.
      logical :: diag_components_set = .false.
         !! The assembled slots of `diag_flux` hold a sample.
      real(wp), allocatable :: diag_flux(:, :, :)
         !! `(nx, ny, SFD_NSLOT)` fluxes in output units. Allocated only when one is requested.
      real(wp), allocatable :: diag_prev(:, :, :)
         !! `(nx, ny, SFD_NAPPLIED)` accumulator column sums at the end of the previous step.
         !! Not restart state: the accumulators start every run from zero, as this does.
      logical :: diag_water_set = .false.
         !! `diag_water` holds a sample.
      real(wp), allocatable :: diag_water(:, :, :)
         !! `(nx, ny, SFW_NSLOT)` water components of the last assembly, for the diagnostics. Allocated
         !! only under the interval mean with diagnostics on; otherwise they read the components.
   contains
      procedure, non_overridable :: set_ice_load => ocean_surfflux_set_ice_load
      procedure, non_overridable :: set_atm_load => ocean_surfflux_set_atm_load
      procedure, non_overridable :: init => ocean_surfflux_init
      procedure, non_overridable :: destroy => ocean_surfflux_destroy
      procedure, non_overridable :: enter_data => ocean_surfflux_enter_data
      procedure, non_overridable :: exit_data => ocean_surfflux_exit_data
      procedure, non_overridable :: set_surface_flux_const => ocean_surfflux_set_const
      procedure, non_overridable :: set_sw_penetration => ocean_surfflux_set_sw
      procedure, non_overridable :: set_sw_chl => ocean_surfflux_set_sw_chl
      procedure, non_overridable :: set_restore => ocean_surfflux_set_restore
      procedure, non_overridable :: set_restore_file => ocean_surfflux_set_restore_file
      procedure, non_overridable :: set_components => ocean_surfflux_set_components
      procedure, non_overridable :: set_interval_mean => ocean_surfflux_set_interval_mean
      procedure, non_overridable :: set_p_surf_const => ocean_surfflux_set_p_surf_const
      procedure, non_overridable :: set_freshwater => ocean_surfflux_set_freshwater
      procedure, non_overridable :: set_runoff_under_shelf => ocean_surfflux_set_runoff_under_shelf
      procedure, non_overridable :: bytes => ocean_surface_flux_bytes
   end type ocean_surface_flux_t

   ! Position-independent exp/pow for the shortwave transmission profile
   ! and the chlorophyll band opacity (`rdb_sm_*`), shared by the deposition kernel and both boundary-layer
   ! schemes through `sw_transmission*`.  Constants once here, bodies at the
   ! end of `contains`.
#include "rdb_safe_math_consts.inc"

contains

   subroutine ocean_surfflux_init(this, grid)
      class(ocean_surface_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer :: nx, ny
      nx = grid%nx_total
      ny = grid%ny_total
      allocate (this%Q_heat(nx, ny), source=0.0_wp)
      allocate (this%Q_salt(nx, ny), source=0.0_wp)
      allocate (this%sw_frac(1), source=1.0_wp)
      allocate (this%sw_kappa(nx, ny, 1), source=1.0_wp)
      allocate (this%sw_chl_field(nx, ny), source=0.0_wp)
      this%q_assembled = 0.0_wp
      this%is_init = .true.
   end subroutine ocean_surfflux_init

   subroutine ocean_surfflux_destroy(this)
      class(ocean_surface_flux_t), intent(inout) :: this
      this%is_init = .false.
      this%q_assembled = 0.0_wp
      if (allocated(this%Q_heat)) deallocate (this%Q_heat)
      if (allocated(this%Q_salt)) deallocate (this%Q_salt)
      if (allocated(this%sss_target)) deallocate (this%sss_target)
      if (allocated(this%sw_frac)) deallocate (this%sw_frac)
      if (allocated(this%sw_kappa)) deallocate (this%sw_kappa)
      if (allocated(this%sw_chl_field)) deallocate (this%sw_chl_field)
      if (allocated(this%diag_flux)) deallocate (this%diag_flux)
      if (allocated(this%diag_prev)) deallocate (this%diag_prev)
      this%diag_components_set = .false.
      if (allocated(this%diag_water)) deallocate (this%diag_water)
      this%diag_water_set = .false.
      call ocean_surfflux_dealloc_components(this)
   end subroutine ocean_surfflux_destroy

   subroutine ocean_surfflux_dealloc_components(this)
      !! Deallocate the component set (no-op on an already-unallocated
      !! slot — every `deallocate` is `if (allocated(...))`-guarded).
      !! Shared by `destroy` and by `set_components` re-entry.
      class(ocean_surface_flux_t), intent(inout) :: this
      if (allocated(this%q_sw)) deallocate (this%q_sw)
      if (allocated(this%q_lw)) deallocate (this%q_lw)
      if (allocated(this%q_lat)) deallocate (this%q_lat)
      if (allocated(this%q_sens)) deallocate (this%q_sens)
      if (allocated(this%q_fus)) deallocate (this%q_fus)
      if (allocated(this%q_fus_rof)) deallocate (this%q_fus_rof)
      if (allocated(this%heat_added)) deallocate (this%heat_added)
      if (allocated(this%heat_ice)) deallocate (this%heat_ice)
      if (allocated(this%sw_net)) deallocate (this%sw_net)
      if (allocated(this%salt_ice)) deallocate (this%salt_ice)
      if (allocated(this%sw_ice)) deallocate (this%sw_ice)
      if (allocated(this%heat_cavity)) deallocate (this%heat_cavity)
      if (allocated(this%evap)) deallocate (this%evap)
      if (allocated(this%lprec)) deallocate (this%lprec)
      if (allocated(this%fprec)) deallocate (this%fprec)
      if (allocated(this%vprec)) deallocate (this%vprec)
      if (allocated(this%lrunoff)) deallocate (this%lrunoff)
      if (allocated(this%frunoff)) deallocate (this%frunoff)
      if (allocated(this%seaice_melt)) deallocate (this%seaice_melt)
      if (allocated(this%heat_content_lprec)) deallocate (this%heat_content_lprec)
      if (allocated(this%heat_content_fprec)) deallocate (this%heat_content_fprec)
      if (allocated(this%heat_content_vprec)) deallocate (this%heat_content_vprec)
      if (allocated(this%heat_content_lrunoff)) deallocate (this%heat_content_lrunoff)
      if (allocated(this%heat_content_frunoff)) deallocate (this%heat_content_frunoff)
      if (allocated(this%heat_content_seaice_melt)) deallocate (this%heat_content_seaice_melt)
      if (allocated(this%heat_content_massin)) deallocate (this%heat_content_massin)
      if (allocated(this%heat_content_massout)) deallocate (this%heat_content_massout)
      if (allocated(this%salt_flux)) deallocate (this%salt_flux)
      if (allocated(this%salt_cavity)) deallocate (this%salt_cavity)
      if (allocated(this%salt_fw)) deallocate (this%salt_fw)
      if (allocated(this%fw_net)) deallocate (this%fw_net)
      if (allocated(this%Q_salt_tracer)) deallocate (this%Q_salt_tracer)
      if (allocated(this%runoff)) deallocate (this%runoff)
      if (allocated(this%p_surf_atm)) deallocate (this%p_surf_atm)
      if (allocated(this%p_surf)) deallocate (this%p_surf)
      if (allocated(this%p_ice_load)) deallocate (this%p_ice_load)
      if (allocated(this%ice_mass_pre)) deallocate (this%ice_mass_pre)
      if (allocated(this%accum)) deallocate (this%accum)
      this%accum_on = .false.
      this%accum_n = 0.0_wp
   end subroutine ocean_surfflux_dealloc_components

   subroutine ocean_surfflux_enter_data(this)
      !! Type-bound wrapper — delegates to the non-polymorphic impl so the
      !! device-attach map base is the heap object, not a polymorphic stack
      !! box (AMD libomptarget cross-slot-overlap fix).
      class(ocean_surface_flux_t), intent(inout) :: this
      select type (this)
      type is (ocean_surface_flux_t)
         call ocean_surfflux_enter_data_impl(this)
      end select
   end subroutine ocean_surfflux_enter_data

   subroutine ocean_surfflux_enter_data_impl(this)
      type(ocean_surface_flux_t), intent(inout) :: this
      !$acc enter data copyin(this%Q_heat, this%Q_salt)
      !$acc update device(this%Q_heat, this%Q_salt)
      if (allocated(this%sss_target)) then
         !$acc enter data copyin(this%sss_target)
         !$acc update device(this%sss_target)
      end if
      !$acc enter data copyin(this%sw_frac, this%sw_kappa, this%sw_chl_field)
      !$acc update device(this%sw_frac, this%sw_kappa, this%sw_chl_field)
      if (this%use_components) then
         !$acc enter data copyin(this%q_sw, this%q_lw, this%q_lat, this%q_sens, this%q_fus, this%q_fus_rof, &
         !$acc&                  this%heat_added, this%heat_cavity, this%evap, &
         !$acc&                  this%heat_ice, this%salt_ice, this%sw_ice, this%sw_net, &
         !$acc&                  this%lprec, this%fprec, &
         !$acc&                  this%vprec, this%lrunoff, this%frunoff, this%seaice_melt, &
         !$acc&                  this%heat_content_lprec, this%heat_content_fprec, &
         !$acc&                  this%heat_content_vprec, this%heat_content_lrunoff, &
         !$acc&                  this%heat_content_frunoff, this%heat_content_seaice_melt, &
         !$acc&                  this%heat_content_massin, this%heat_content_massout, &
         !$acc&                  this%salt_flux, this%salt_cavity, this%salt_fw, &
         !$acc&                  this%fw_net, this%Q_salt_tracer, this%runoff, &
         !$acc&                  this%p_surf_atm, this%p_surf)
         !$acc update device(this%q_sw, this%q_lw, this%q_lat, this%q_sens, this%q_fus, this%q_fus_rof, &
         !$acc&               this%heat_added, this%heat_cavity, this%evap, &
         !$acc&               this%heat_ice, this%salt_ice, this%sw_ice, this%sw_net, &
         !$acc&               this%lprec, this%fprec, &
         !$acc&               this%vprec, this%lrunoff, this%frunoff, this%seaice_melt, &
         !$acc&               this%heat_content_lprec, this%heat_content_fprec, &
         !$acc&               this%heat_content_vprec, this%heat_content_lrunoff, &
         !$acc&               this%heat_content_frunoff, this%heat_content_seaice_melt, &
         !$acc&               this%heat_content_massin, this%heat_content_massout, &
         !$acc&               this%salt_flux, this%salt_cavity, this%salt_fw, &
         !$acc&               this%fw_net, this%Q_salt_tracer, this%runoff, &
         !$acc&               this%p_surf_atm, this%p_surf)
      end if
      if (allocated(this%ice_mass_pre)) then
         !$acc enter data copyin(this%ice_mass_pre)
      end if
      if (allocated(this%p_ice_load)) then
         !$acc enter data copyin(this%p_ice_load)
         !$acc update device(this%p_ice_load)
      end if
      if (allocated(this%accum)) then
         !$acc enter data copyin(this%accum)
         !$acc update device(this%accum)
      end if
      if (allocated(this%diag_flux)) then
         !$acc enter data copyin(this%diag_flux, this%diag_prev)
      end if
      if (allocated(this%diag_water)) then
         !$acc enter data copyin(this%diag_water)
      end if
   end subroutine ocean_surfflux_enter_data_impl

   subroutine ocean_surfflux_exit_data(this)
      class(ocean_surface_flux_t), intent(inout) :: this
      select type (this)
      type is (ocean_surface_flux_t)
         call ocean_surfflux_exit_data_impl(this)
      end select
   end subroutine ocean_surfflux_exit_data

   subroutine ocean_surfflux_exit_data_impl(this)
      type(ocean_surface_flux_t), intent(inout) :: this
      if (this%use_components) then
         !$acc exit data delete(this%q_sw, this%q_lw, this%q_lat, this%q_sens, this%q_fus, this%q_fus_rof, &
         !$acc&                 this%heat_added, this%heat_cavity, this%evap, &
         !$acc&                 this%heat_ice, this%salt_ice, this%sw_ice, this%sw_net, &
         !$acc&                 this%lprec, this%fprec, &
         !$acc&                 this%vprec, this%lrunoff, this%frunoff, this%seaice_melt, &
         !$acc&                 this%heat_content_lprec, this%heat_content_fprec, &
         !$acc&                 this%heat_content_vprec, this%heat_content_lrunoff, &
         !$acc&                 this%heat_content_frunoff, this%heat_content_seaice_melt, &
         !$acc&                 this%heat_content_massin, this%heat_content_massout, &
         !$acc&                 this%salt_flux, this%salt_cavity, this%salt_fw, &
         !$acc&                 this%fw_net, this%Q_salt_tracer, this%runoff, &
         !$acc&                 this%p_surf_atm, this%p_surf)
      end if
      if (allocated(this%ice_mass_pre)) then
         !$acc exit data delete(this%ice_mass_pre)
      end if
      if (allocated(this%p_ice_cap)) then
         !$acc exit data delete(this%p_ice_cap)
         deallocate (this%p_ice_cap)
      end if
      if (allocated(this%p_ice_load)) then
         !$acc exit data delete(this%p_ice_load)
      end if
      if (allocated(this%accum)) then
         !$acc exit data delete(this%accum)
      end if
      if (allocated(this%diag_flux)) then
         !$acc exit data delete(this%diag_flux, this%diag_prev)
      end if
      if (allocated(this%diag_water)) then
         !$acc exit data delete(this%diag_water)
      end if
      if (allocated(this%sss_target)) then
         !$acc exit data delete(this%sss_target)
      end if
      !$acc exit data delete(this%sw_frac, this%sw_kappa, this%sw_chl_field)
      !$acc exit data delete(this%Q_heat, this%Q_salt)
   end subroutine ocean_surfflux_exit_data_impl

   subroutine ocean_surfflux_set_const(this, q_heat_val, q_salt_val)
      !! Fill `Q_heat` / `Q_salt` uniformly from scalar values and set
      !! the `has_heat` / `has_salt` flags so the apply-tracers kernel
      !! fires.  Mirrors `set_wind_stress_const` on the stress side.
      !! Host only — call `enter_data` afterwards (or `!$acc update
      !! device` if already mapped) to sync to the GPU.
      class(ocean_surface_flux_t), intent(inout) :: this
      real(wp), intent(in) :: q_heat_val, q_salt_val
      this%Q_heat_const = q_heat_val
      this%Q_salt_const = q_salt_val
      this%Q_heat = q_heat_val
      this%Q_salt = q_salt_val
      ! Until the first assembly the tracer deposit under `freshwater="mass"` reads the same
      ! scalar seed as `Q_salt` (the assembler overwrites it every thermo step from then on).
      if (allocated(this%Q_salt_tracer)) this%Q_salt_tracer = q_salt_val
      this%has_heat = (q_heat_val /= 0.0_wp)
      this%has_salt = (q_salt_val /= 0.0_wp)
   end subroutine ocean_surfflux_set_const

   subroutine ocean_surfflux_set_sw(this, sw_pen_frac, sw_band_ratio, &
                                    sw_zeta1, sw_zeta2, sw_source, bed_minthick)
      !! Seed the shortwave-penetration band parameters and set the `has_sw` gate (`sw_pen_frac /=
      !! 0`). Sibling to `set_surface_flux_const`, kept separate so existing callers are unchanged.
      !! Host only: the apply kernel reads the scalars host-side (passed by value into the device
      !! `_impl`).
      !!
      !! `sw_source` (optional, default `"net_heat"`) selects the irradiance source: `"net_heat"`
      !! gives `I0 = sw_pen_frac*Q_heat` (legacy); `"q_sw"` gives `I0 = sw_pen_frac*q_sw` (needs the
      !! component set; `validate_config` guards allocation). Sets the host-side `sw_from_qsw` gate.
      class(ocean_surface_flux_t), intent(inout) :: this
      real(wp), intent(in) :: sw_pen_frac, sw_band_ratio, sw_zeta1, sw_zeta2
      character(len=*), intent(in), optional :: sw_source
      real(wp), intent(in), optional :: bed_minthick
         !! `sw_bed_minthick` (m); absent => 0, the original deepest-layer rule.
      this%sw_pen_frac = sw_pen_frac
      this%sw_bed_minthick = 0.0_wp
      if (present(bed_minthick)) this%sw_bed_minthick = max(bed_minthick, 0.0_wp)
      this%sw_band_ratio = sw_band_ratio
      this%sw_zeta1 = sw_zeta1
      this%sw_zeta2 = sw_zeta2
      this%has_sw = (sw_pen_frac /= 0.0_wp)
      this%sw_from_qsw = .false.
      if (present(sw_source)) this%sw_from_qsw = (trim(sw_source) == "q_sw")
   end subroutine ocean_surfflux_set_sw

   subroutine ocean_surfflux_set_sw_chl(this, nbands, blue_frac)
      !! Switch the penetrating shortwave to the chlorophyll-dependent
      !! N-band scheme of Manizza et al. (2005): the WHOLE shortwave is
      !! band-absorbed, so the penetrating fraction is pinned to 1 and the
      !! `has_sw` gate opened.  (re)allocates `sw_frac`/`sw_kappa` for
      !! `nbands`; `kappa` is seeded with 1 m-1 until the first
      !! `sw_chl_apply`.  Host only, and BEFORE `enter_data` -- the arrays
      !! are device-mapped there.  Call after `set_sw_penetration`.
      class(ocean_surface_flux_t), intent(inout) :: this
      integer, intent(in) :: nbands
      real(wp), intent(in) :: blue_frac
      integer :: nx, ny
      nx = size(this%Q_heat, 1)
      ny = size(this%Q_heat, 2)
      if (allocated(this%sw_frac)) deallocate (this%sw_frac)
      if (allocated(this%sw_kappa)) deallocate (this%sw_kappa)
      allocate (this%sw_frac(nbands))
      this%sw_frac = sw_band_fractions(nbands, blue_frac)
      allocate (this%sw_kappa(nx, ny, nbands), source=1.0_wp)
      this%sw_nb = nbands
      this%sw_chl = .true.
      this%sw_pen_frac = 1.0_wp
      this%has_sw = .true.
   end subroutine ocean_surfflux_set_sw_chl

   pure function sw_band_fractions(nbands, blue_frac) result(frac)
      !! Share of the TOTAL shortwave carried by each band (Manizza et al.
      !! 2005): visible `SW_vis = 0.42*SW`, split into blue
      !! (`blue_frac*SW_vis`) and red (`(1-blue_frac)*SW_vis`); the
      !! near-infrared remainder `SW - SW_vis` is split evenly over bands
      !! `3..nbands`.  Sums to 1.
      integer, intent(in) :: nbands
      real(wp), intent(in) :: blue_frac
      real(wp) :: frac(nbands)
      integer :: n
      frac(1) = blue_frac*SW_VIS_FRAC
      frac(2) = (1.0_wp - blue_frac)*SW_VIS_FRAC
      do n = 3, nbands
         frac(n) = (1.0_wp - SW_VIS_FRAC)/real(nbands - 2, wp)
      end do
   end function sw_band_fractions

   pure function sw_opacity_manizza(chl, a, b, p, chl_floor) result(kappa)
      !! Band opacity (m-1) `kappa = a + b*chl**p` (Manizza et al. 2005),
      !! with the chlorophyll floored at `chl_floor` so the power is
      !! defined for zero / fill-value input.  `!$acc routine seq` for the
      !! device fill kernel.
      !$acc routine seq
      real(wp), intent(in) :: chl, a, b, p, chl_floor
      real(wp) :: kappa
      kappa = a + b*rdb_sm_pow(max(chl, chl_floor), p)
   end function sw_opacity_manizza

   pure function sw_transmission_nb(d, i, j, nx, ny, nb, kappa, frac) result(trans)
      !! N-band normalised downward irradiance transmission at depth `d`
      !! in column `(i, j)`: `T(d) = sum_n frac_n*exp(-kappa_n(i,j)*d)`,
      !! `T(0) = sum(frac) = 1`.  The chlorophyll-scheme twin of
      !! `sw_transmission`, shared by the deposition kernel and both
      !! boundary-layer consumers.
      !$acc routine seq
      integer, intent(in) :: i, j, nx, ny, nb
      real(wp), intent(in) :: d
      real(wp), intent(in) :: kappa(nx, ny, nb)
      real(wp), intent(in) :: frac(nb)
      real(wp) :: trans
      integer :: n
      trans = 0.0_wp
      do n = 1, nb
         trans = trans + frac(n)*rdb_sm_exp(-kappa(i, j, n)*d)
      end do
   end function sw_transmission_nb

   pure function sw_source_is_implemented(name) result(ok)
      !! Fail-loud predicate for the `[ocean.thermo] sw_source`
      !! selector — `validate_config` aborts on any string this rejects.
      !! The two recognised sources are the net-heat path and the `q_sw`
      !! component.
      character(len=*), intent(in) :: name
      logical :: ok
      ok = (trim(name) == "net_heat" .or. trim(name) == "q_sw")
   end function sw_source_is_implemented

   subroutine ocean_surfflux_set_restore(this, enable_T, enable_S, &
                                         piston_t_day, piston_s_day, &
                                         T_target, S_target)
      !! Seed the surface buoyancy restoring (MOM6 `RESTOREBUOY`) parameters and set the
      !! `has_restore_T` / `has_restore_S` gates. Sibling to
      !! `set_surface_flux_const`/`set_sw_penetration`. Piston velocities arrive in **m/day** (MOM6
      !! `FLUXCONST_*`) and are converted to m/s here. Effective-enable guard: `has_restore_* =
      !! enable_* .and. piston /= 0`, so an enabled switch with a zero piston is a silent no-op (not
      !! a restore toward the 0 degC / 0 PSU default target). Host only: knobs are read host-side as
      !! by-value arguments to the device `_impl`.
      class(ocean_surface_flux_t), intent(inout) :: this
      logical, intent(in) :: enable_T, enable_S
      real(wp), intent(in) :: piston_t_day, piston_s_day
      real(wp), intent(in) :: T_target, S_target
      this%restore_piston_T = piston_t_day/SECONDS_PER_DAY
      this%restore_piston_S = piston_s_day/SECONDS_PER_DAY
      this%restore_T_target = T_target
      this%restore_S_target = S_target
      this%has_restore_T = (enable_T .and. this%restore_piston_T /= 0.0_wp)
      this%has_restore_S = (enable_S .and. this%restore_piston_S /= 0.0_wp)
   end subroutine ocean_surfflux_set_restore

   subroutine ocean_surfflux_set_restore_file(this, grid, piston_s_day, max_delta, &
                                              net_mode, convert_sp)
      !! Switch the SSS restoring to the FILE-based salt-flux form: sets
      !! the piston (m/day in, m/s stored), the clamp, the net-zero mode
      !! and the SP-to-model conversion flag, allocates the target field,
      !! and turns the scalar content-injection gate OFF
      !! (`has_restore_S = .false.`) so the two never both act.  Call
      !! AFTER `set_restore` and BEFORE `enter_data` (the target is
      !! device-mapped there).  Host only.
      class(ocean_surface_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: piston_s_day, max_delta
      integer, intent(in) :: net_mode
      logical, intent(in) :: convert_sp
      this%sss_piston = piston_s_day/SECONDS_PER_DAY
      this%sss_max_delta = max_delta
      this%sss_net_mode = net_mode
      this%sss_convert_sp = convert_sp
      if (allocated(this%sss_target)) deallocate (this%sss_target)
      allocate (this%sss_target(grid%nx_total, grid%ny_total), source=0.0_wp)
      this%has_restore_S = .false.
      this%has_restore_S_file = (this%sss_piston /= 0.0_wp)
   end subroutine ocean_surfflux_set_restore_file

   subroutine ocean_surfflux_set_p_surf_const(this, p_surf_val)
      !! Seed the atmospheric surface-pressure INPUT component `p_surf_atm` (Pa) uniformly from
      !! `[ocean.psurf] p_surf_const`. Full overwrite of the pristine atmospheric base; the
      !! assembled `p_surf` is built from it once per outer step in `p_surf_update_seam`. No-op when
      !! the component set is not allocated (`validate_config` already requires `enable_components`
      !! for `[ocean.psurf]`). Host only: call `enter_data` afterwards (or `!$acc update device` if
      !! already mapped).
      !!
      !! Also seeds `p_surf` (and `p_surf_seed`): with neither `ice_load` nor `atm_load` this seed
      !! IS the assembly, so `p_surf` is never rewritten whatever bulk forcing puts into
      !! `p_surf_atm`.
      class(ocean_surface_flux_t), intent(inout) :: this
      real(wp), intent(in) :: p_surf_val
      if (.not. allocated(this%p_surf_atm)) return
      this%p_surf_atm = p_surf_val
      this%p_surf = p_surf_val
      this%p_surf_seed = p_surf_val
   end subroutine ocean_surfflux_set_p_surf_const

   subroutine ocean_surfflux_set_components(this, grid, enable)
      !! Configure-time gate for the component set (`[ocean.forcing] enable_components`). `init`
      !! runs before the input gate is known, so allocation happens HERE: `enable = .false.`
      !! (default) allocates nothing (bit-identical, no extra device memory); `enable = .true.`
      !! allocates the full set (`source=0.0_wp`) and enables `ocean_surface_flux_assemble`. Must be
      !! called BEFORE `enter_data` (`rdb_ocean_state.F90`) so the new arrays get mapped.
      !! Re-entrant: a different `enable` deallocates first.
      class(ocean_surface_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      logical, intent(in) :: enable
      call ocean_surfflux_dealloc_components(this)
      this%use_components = enable
      if (enable) call ocean_surfflux_alloc_components(this, grid)
   end subroutine ocean_surfflux_set_components

   subroutine ocean_surfflux_alloc_components(this, grid)
      !! Allocate the component set + the two `p_surf*` fields,
      !! all `source=0.0_wp`, shape `(nx_total, ny_total)`.  Private —
      !! called only from `set_components`.
      class(ocean_surface_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer :: nx, ny
      nx = grid%nx_total
      ny = grid%ny_total
      allocate (this%q_sw(nx, ny), source=0.0_wp)
      allocate (this%q_lw(nx, ny), source=0.0_wp)
      allocate (this%q_lat(nx, ny), source=0.0_wp)
      allocate (this%q_sens(nx, ny), source=0.0_wp)
      allocate (this%q_fus(nx, ny), source=0.0_wp)
      allocate (this%q_fus_rof(nx, ny), source=0.0_wp)
      allocate (this%heat_added(nx, ny), source=0.0_wp)
      allocate (this%heat_ice(nx, ny), source=0.0_wp)
      allocate (this%salt_ice(nx, ny), source=0.0_wp)
      allocate (this%sw_ice(nx, ny), source=0.0_wp)
      allocate (this%sw_net(nx, ny), source=0.0_wp)
      allocate (this%heat_cavity(nx, ny), source=0.0_wp)
      allocate (this%evap(nx, ny), source=0.0_wp)
      allocate (this%lprec(nx, ny), source=0.0_wp)
      allocate (this%fprec(nx, ny), source=0.0_wp)
      allocate (this%vprec(nx, ny), source=0.0_wp)
      allocate (this%lrunoff(nx, ny), source=0.0_wp)
      allocate (this%frunoff(nx, ny), source=0.0_wp)
      allocate (this%seaice_melt(nx, ny), source=0.0_wp)
      allocate (this%heat_content_lprec(nx, ny), source=0.0_wp)
      allocate (this%heat_content_fprec(nx, ny), source=0.0_wp)
      allocate (this%heat_content_vprec(nx, ny), source=0.0_wp)
      allocate (this%heat_content_lrunoff(nx, ny), source=0.0_wp)
      allocate (this%heat_content_frunoff(nx, ny), source=0.0_wp)
      allocate (this%heat_content_seaice_melt(nx, ny), source=0.0_wp)
      allocate (this%heat_content_massin(nx, ny), source=0.0_wp)
      allocate (this%heat_content_massout(nx, ny), source=0.0_wp)
      allocate (this%salt_flux(nx, ny), source=0.0_wp)
      allocate (this%salt_cavity(nx, ny), source=0.0_wp)
      allocate (this%salt_fw(nx, ny), source=0.0_wp)
      allocate (this%fw_net(nx, ny), source=0.0_wp)
      allocate (this%Q_salt_tracer(nx, ny), source=0.0_wp)
      allocate (this%runoff(nx, ny), source=0.0_wp)
      allocate (this%p_surf_atm(nx, ny), source=0.0_wp)
      allocate (this%p_surf(nx, ny), source=0.0_wp)
   end subroutine ocean_surfflux_alloc_components

   subroutine ocean_surface_flux_apply_tracers(grid, sf, ms, dt, active, wet_dyn, heat_full_depth)
      !! Add the surface heat and salt fluxes to the top tracer layer, in `c` space
      !! (concentration·thickness):
      !!   d(hT_top)/dt = Q_heat(i,j) / (rho_0 · cp)   and   d(hS_top)/dt = Q_salt(i,j) / rho_0
      !! (content units K·m/s; `rdb_conc_add_source` stores it in `c`, dividing by `h`).
      !!
      !! Reads the 2D `Q_heat`/`Q_salt` per column (uniform scalar fill by default; overwritten
      !! pointwise by data-override or restoring). No-op when `sf%has_heat`/`sf%has_salt` are false
      !! (set by `set_surface_flux_const` for a non-zero fill; any field-override must set them
      !! first) or when no temperature/salinity tracer is registered.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(in), optional :: sf
         !! Optional — when absent the kernel is a no-op (no surface
         !! forcing configured).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Optional gate (thermo cadence).  Absent ⇒ kernel runs;
         !! present-and-false ⇒ early return.
      real(wp), intent(in), optional :: wet_dyn(:, :)
         !! Optional DYNAMIC cell wet mask (wet/dry,
         !! docs/ocean_wetdry_plan.md §4.4) composed multiplicatively
         !! with the static `ms%wet_mask` — surface fluxes must not
         !! enter a dynamically dry column (heating a mm-scale residual
         !! sliver blows its temperature up).  Absent ⇒ the original
         !! static-mask path, byte-identical.
      real(wp), intent(in), optional :: heat_full_depth
         !! With `wet_dyn`: total depth (m) below which the heat flux ramps down
         !! linearly (`[ocean.wetdry] heat_full_depth`).  Absent or 0 ⇒ no ramp.

      integer :: nx, ny, nz, idx_T, idx_S, idx_ps
      real(wp) :: d_full

      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. present(sf)) return
      ! Guard: has_heat / has_salt flags unset → skip (set by
      ! set_surface_flux_const or any field-override path).
      if (.not. sf%has_heat .and. .not. sf%has_salt) return
      if (.not. allocated(ms%tracers)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity
      idx_ps = ms%idx_pseudo_salt

      ! Cell-centred wet mask: heat / salt flux only enters ocean cells.
      ! Land cells (mask = 0) accumulate nothing — including in the
      ! budget contributor, so the conservation residual stays clean.
      ! The shim+_impl split keeps `tracers(idx)%c` deref on the host
      ! (array-of-DT registry indirection blocks NVHPC device codegen).
      ! The division Q(i,j)/(rho0*cp) [or Q(i,j)/rho0] is applied as
      ! the inv_scale multiplier inside the kernel.
      if (present(wet_dyn)) then
         d_full = 0.0_wp
         if (present(heat_full_depth)) d_full = heat_full_depth
         if (idx_T > 0 .and. sf%has_heat .and. d_full > 0.0_wp) then
            call apply_surface_heat_ramp_impl(ms%tracers(idx_T)%c, ms%h_layer, &
                                              ms%heat_budget_surface, &
                                              ms%wet_mask, wet_dyn, sf%Q_heat, &
                                              dt/(sf%rho0*sf%cp), 1.0_wp/d_full, &
                                              ms%k_top, nz, nx, ny)
         else if (idx_T > 0 .and. sf%has_heat) then
            call apply_surface_src_2d_dyn_impl(ms%tracers(idx_T)%c, ms%h_layer, &
                                               ms%heat_budget_surface, &
                                               ms%wet_mask, wet_dyn, sf%Q_heat, &
                                               dt/(sf%rho0*sf%cp), ms%k_top, nz, nx, ny)
         end if
         ! `freshwater = "mass"` is refused with dynamic wet/dry, so `Q_salt` is the whole salt source here.
         if (idx_S > 0 .and. sf%has_salt) then
            call apply_surface_src_2d_dyn_impl(ms%tracers(idx_S)%c, ms%h_layer, &
                                               ms%salt_budget_surface, &
                                               ms%wet_mask, wet_dyn, sf%Q_salt, &
                                               dt/sf%rho0, ms%k_top, nz, nx, ny)
         end if
         ! Pseudo-salt mirror: exactly salinity's surface salt flux,
         ! but through the NOBUDGET twin — budget_id = NONE so it must
         ! not add into salt_budget_surface (§5.6 / test
         ! pseudo_salt_no_budget_contribution).
         if (idx_ps > 0 .and. sf%has_salt) then
            call apply_surface_src_2d_dyn_nobudget_impl(ms%tracers(idx_ps)%c, ms%h_layer, &
                                                        ms%wet_mask, wet_dyn, sf%Q_salt, &
                                                        dt/sf%rho0, ms%k_top, nz, nx, ny)
         end if
         if (sf%bound_salinity .and. idx_S > 0) then
            call bound_salinity_top_impl(ms%tracers(idx_S)%c, ms%h_layer, ms%wet_mask, &
                                         sf%min_salinity, ms%k_top, nz, nx, ny)
         end if
         return
      end if
      if (idx_T > 0 .and. sf%has_heat) then
         call apply_surface_src_2d_impl(ms%tracers(idx_T)%c, ms%h_layer, &
                                        ms%heat_budget_surface, &
                                        ms%wet_mask, sf%Q_heat, &
                                        dt/(sf%rho0*sf%cp), ms%k_top, nz, nx, ny)
      end if
      if (idx_S > 0 .and. sf%has_salt) then
         if (sf%fw_mass) then
            call apply_surface_src_2d_impl(ms%tracers(idx_S)%c, ms%h_layer, &
                                           ms%salt_budget_surface, &
                                           ms%wet_mask, sf%Q_salt_tracer, &
                                           dt/sf%rho0, ms%k_top, nz, nx, ny)
         else
            call apply_surface_src_2d_impl(ms%tracers(idx_S)%c, ms%h_layer, &
                                           ms%salt_budget_surface, &
                                           ms%wet_mask, sf%Q_salt, &
                                           dt/sf%rho0, ms%k_top, nz, nx, ny)
         end if
      end if
      ! Pseudo-salt mirror (plain, static-mask path) — see note above.
      if (idx_ps > 0 .and. sf%has_salt) then
         if (sf%fw_mass) then
            call apply_surface_src_2d_nobudget_impl(ms%tracers(idx_ps)%c, ms%h_layer, &
                                                    ms%wet_mask, sf%Q_salt_tracer, &
                                                    dt/sf%rho0, ms%k_top, nz, nx, ny)
         else
            call apply_surface_src_2d_nobudget_impl(ms%tracers(idx_ps)%c, ms%h_layer, &
                                                    ms%wet_mask, sf%Q_salt, &
                                                    dt/sf%rho0, ms%k_top, nz, nx, ny)
         end if
      end if
      ! OM3 BOUND_SALINITY: once per thermo step, after the salt deposit.
      if (sf%bound_salinity .and. idx_S > 0) then
         call bound_salinity_top_impl(ms%tracers(idx_S)%c, ms%h_layer, ms%wet_mask, &
                                      sf%min_salinity, ms%k_top, nz, nx, ny)
      end if
   end subroutine ocean_surface_flux_apply_tracers

   pure subroutine bound_salinity_top_impl(c, h_layer, wet_mask, s_min, k_top, nz, nx, ny)
      !! `S <- max(S, s_min)` on the first live layer of every wet column,
      !! on the stored concentration.  NON-CONSERVING: the salt it creates is not
      !! mirrored into `salt_budget_surface`, and it acts only where the
      !! ice-ocean salt exchange (or anything else) drove S below the floor.
      !! A vanished layer (`h <= H_DIV_EPS`) is skipped.
      integer, intent(in) :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: wet_mask(nx, ny)
      real(wp), intent(in) :: s_min
      integer, intent(in) :: k_top(nx, ny)
      integer :: i, j, kt
      do concurrent(j=1:ny, i=1:nx) local(kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         if (wet_mask(i, j) > 0.5_wp .and. h_layer(i, j, kt) > H_DIV_EPS) then
            c(i, j, kt) = max(c(i, j, kt), s_min)
         end if
      end do
   end subroutine bound_salinity_top_impl

   pure subroutine apply_surface_src_2d_impl(c, h_layer, budget, wet_mask, Q_field, &
                                             inv_scale, k_top, nz, nx, ny)
      !! Stamp `inv_scale · Q_field(i,j) · wet_mask(i,j)` onto the first LIVE layer (`k_top(i,j)`)
      !! of a tracer's c array, mirrored into the budget contributor.
      !!
      !! **Why `k_top` and not `nz`.** Under an ice shelf the layers inside the draft are inert, so
      !! `k = nz` holds only `zstar_h_min` of water. A flux stamped there is neither diffused nor
      !! kept, yet the budget mirror still counts it, so the column leaks the deposit every thermo
      !! step. The cavity's `heat_cavity`/`salt_cavity` pass UNMASKED, so this is the load-bearing
      !! site.
      !!
      !! `inv_scale` = dt/(rho0·cp) for heat, dt/rho0 for salt (column-invariant).
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: Q_field(nx, ny)
      real(wp), intent(in)    :: inv_scale
      integer, intent(in)    :: k_top(nx, ny)
         !! `ms%k_top` — the START of the per-column scan for the first
         !! LIVE layer (`rdb_vl_first_live`), which walks DOWN from it.
         !! `nz` on every column that has no top-side filler (which is
         !! every column on every coordinate but `z_fixed` under a rigid
         !! top); a layer that is already live is returned after one
         !! test, so the arithmetic is bit-identical.
      integer :: i, j, kt
      real(wp) :: cell
      do concurrent(j=1:ny, i=1:nx) local(cell, kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         cell = inv_scale*Q_field(i, j)*wet_mask(i, j)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), cell)
         budget(i, j, kt) = budget(i, j, kt) + &
                            rdb_conc_accepted_source(h_layer(i, j, kt), cell)
      end do
   end subroutine apply_surface_src_2d_impl

   pure subroutine apply_surface_src_2d_dyn_impl(c, h_layer, budget, wet_mask, wet_dyn, &
                                                 Q_field, inv_scale, k_top, nz, nx, ny)
      !! Wet/dry variant of `apply_surface_src_2d_impl`: the DYNAMIC cell
      !! wet mask composes multiplicatively with the static one, so a
      !! dynamically dry column (total depth below `[ocean.wetdry]
      !! dry_depth`) receives NO surface flux — heating a mm-scale
      !! residual sliver would blow its temperature up
      !! (docs/ocean_wetdry_plan.md §4.4).  Separate _impl (not an
      !! in-loop optional test): the knob-off path keeps the original
      !! kernel untouched, byte-identical.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: wet_dyn(nx, ny)
      real(wp), intent(in)    :: Q_field(nx, ny)
      real(wp), intent(in)    :: inv_scale
      integer, intent(in)    :: k_top(nx, ny)
         !! See `apply_surface_src_2d_impl`.
      integer :: i, j, kt
      real(wp) :: cell
      do concurrent(j=1:ny, i=1:nx) local(cell, kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         cell = inv_scale*Q_field(i, j)*wet_mask(i, j)*wet_dyn(i, j)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), cell)
         budget(i, j, kt) = budget(i, j, kt) + &
                            rdb_conc_accepted_source(h_layer(i, j, kt), cell)
      end do
   end subroutine apply_surface_src_2d_dyn_impl

   pure subroutine apply_surface_heat_ramp_impl(c, h_layer, budget, wet_mask, wet_dyn, &
                                                Q_field, inv_scale, inv_full_depth, &
                                                k_top, nz, nx, ny)
      !! `apply_surface_src_2d_dyn_impl` with the flux scaled by `min(1, D/D_full)`, `D` the
      !! total depth.  The column-mean rate `Q/(rho0 cp D)` is then capped at its value for a
      !! column of depth `D_full`, for heating and cooling alike.  The budget takes the scaled
      !! deposit, so the heat ledger closes on what entered the water.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: wet_dyn(nx, ny)
      real(wp), intent(in)    :: Q_field(nx, ny)
      real(wp), intent(in)    :: inv_scale
      real(wp), intent(in)    :: inv_full_depth
         !! `1/D_full` (1/m).
      integer, intent(in)    :: k_top(nx, ny)
         !! See `apply_surface_src_2d_impl`.
      integer :: i, j, k, kt
      real(wp) :: cell, depth
      do concurrent(j=1:ny, i=1:nx) local(cell, depth, k, kt)
         depth = 0.0_wp
         do k = 1, nz
            depth = depth + h_layer(i, j, k)
         end do
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         cell = inv_scale*Q_field(i, j)*wet_mask(i, j)*wet_dyn(i, j)* &
                min(1.0_wp, depth*inv_full_depth)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), cell)
         budget(i, j, kt) = budget(i, j, kt) + &
                            rdb_conc_accepted_source(h_layer(i, j, kt), cell)
      end do
   end subroutine apply_surface_heat_ramp_impl

   pure subroutine apply_surface_src_2d_nobudget_impl(c, h_layer, wet_mask, Q_field, &
                                                      inv_scale, k_top, nz, nx, ny)
      !! Byte-for-byte copy of `apply_surface_src_2d_impl` with the
      !! `budget` dummy and its accumulation line removed — the
      !! pseudo-salt mirror of salinity's surface flux, which by
      !! contract (`budget_id = TRACER_BUDGET_NONE`) must not touch
      !! `salt_budget_surface`.  Separate `_impl`, not an in-loop
      !! `present(budget)` test (house idiom, see
      !! `apply_surface_src_2d_dyn_impl`'s docstring) — this keeps the
      !! production S/T impl untouched and the increment `c` receives
      !! bit-identical to salinity's.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: Q_field(nx, ny)
      real(wp), intent(in)    :: inv_scale
      integer, intent(in)    :: k_top(nx, ny)
         !! See `apply_surface_src_2d_impl`.  The SAME index salinity
         !! used, so the pseudo-salt increment stays bit-identical to
         !! salinity's and the deviation keeps measuring transport.
      integer :: i, j, kt
      real(wp) :: cell
      do concurrent(j=1:ny, i=1:nx) local(cell, kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         cell = inv_scale*Q_field(i, j)*wet_mask(i, j)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), cell)
      end do
   end subroutine apply_surface_src_2d_nobudget_impl

   pure subroutine apply_surface_src_2d_dyn_nobudget_impl(c, h_layer, wet_mask, wet_dyn, &
                                                          Q_field, inv_scale, k_top, nz, nx, ny)
      !! Wet/dry NOBUDGET twin — see `apply_surface_src_2d_nobudget_impl`
      !! and `apply_surface_src_2d_dyn_impl`.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: wet_dyn(nx, ny)
      real(wp), intent(in)    :: Q_field(nx, ny)
      real(wp), intent(in)    :: inv_scale
      integer, intent(in)    :: k_top(nx, ny)
         !! See `apply_surface_src_2d_impl`.
      integer :: i, j, kt
      real(wp) :: cell
      do concurrent(j=1:ny, i=1:nx) local(cell, kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         cell = inv_scale*Q_field(i, j)*wet_mask(i, j)*wet_dyn(i, j)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), cell)
      end do
   end subroutine apply_surface_src_2d_dyn_nobudget_impl

   subroutine ocean_surface_flux_refresh_sw_net(sf, at_assembly, cover_frac)
      !! Form `sw_net = q_sw + sw_ice` for the `sw_source="q_sw"` consumers (penetration, KPP
      !! shortwave coupling, EPBL shortwave TKE): the open-water share (bulk consumer, every step)
      !! plus the ice-transmitted share (ice coupler, every thermo step). Call once per outer step
      !! AFTER the bulk consumer. No-op unless components are on AND `sw_from_qsw`. In an ice-only
      !! run `q_sw == 0`, so `sw_net == sw_ice` exactly.
      !!
      !! Under the interval-mean treatment (`sf%accum_on`, `dt_therm_ratio > 1`) `sw_net` must be
      !! the SW inside `Q_heat`, built from the interval-mean `q_sw`: the per-step call is then a
      !! no-op and the assembling finalize calls this with `at_assembly = .true.`, after
      !! `ocean_surface_flux_apply_interval_mean` and before the assembler.
      type(ocean_surface_flux_t), intent(inout) :: sf
      logical, intent(in), optional :: at_assembly
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! `metrics%cover_frac`; ignored when placeholder-sized (no cavity).  `sw_net` is 0 under the
         !! shelf: the bulk formulae fill `q_sw` there too, and KPP and EPBL read `sw_net` as it is.
      ! assumed-shape-ok: forwarded to an explicit-shape `_impl` before any device loop.

      if (.not. sf%use_components) return
      if (.not. sf%sw_from_qsw) return
      if (sf%accum_on) then
         if (.not. present(at_assembly)) return
         if (.not. at_assembly) return
      end if
      call ocean_surfflux_sw_net_impl(sf%sw_net, sf%q_sw, sf%sw_ice, &
                                      size(sf%sw_net, 1), size(sf%sw_net, 2))
      if (present(cover_frac)) then
         if (size(cover_frac, 1) == size(sf%sw_net, 1) .and. size(cover_frac, 2) == size(sf%sw_net, 2)) then
            call ocean_surfflux_sw_net_cover_impl(sf%sw_net, cover_frac, size(sf%sw_net, 1), size(sf%sw_net, 2))
         end if
      end if
   end subroutine ocean_surface_flux_refresh_sw_net

   pure subroutine ocean_surfflux_sw_net_cover_impl(sw_net, cover_frac, nx, ny)
      !! `sw_net = sw_net*(1 - cover_frac)`.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: sw_net(nx, ny)
      real(wp), intent(in) :: cover_frac(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         sw_net(i, j) = sw_net(i, j)*(1.0_wp - cover_frac(i, j))
      end do
   end subroutine ocean_surfflux_sw_net_cover_impl

   pure subroutine ocean_surfflux_sw_net_impl(sw_net, q_sw, sw_ice, nx, ny)
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: sw_net(nx, ny)
      real(wp), intent(in) :: q_sw(nx, ny), sw_ice(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         sw_net(i, j) = q_sw(i, j) + sw_ice(i, j)
      end do
   end subroutine ocean_surfflux_sw_net_impl

   subroutine ocean_surface_flux_apply_sw_penetration(grid, sf, ms, dt, active, cover_frac)
      !! Additive correction: redistribute the penetrating shortwave fraction of `Q_heat` through
      !! the upper column as a two-band exponential (Paulson & Simpson 1977; Jerlov types), instead
      !! of leaving it in the surface layer. `I(d) = I0 · [R·exp(-d/zeta1) + (1-R)·exp(-d/zeta2)]`,
      !! `I0 = sw_pen_frac · Q_heat(i,j)`; per-layer absorbed SW is `I(d_top) - I(d_bot)`. The bed
      !! is opaque (`I_bot := 0`) and light reaching it is absorbed by the deepest live layers
      !! holding at least `sf%sw_bed_minthick` (thickness-weighted, MOM6 `PEN_SW_ABSORB_MINTHICK`),
      !! never a sliver. The surface kernel deposited `I0` at `k = nz`; this removes that lump, so
      !! SW only moves heat in depth. Bottom-up: `k = nz` surface, `k = 1` bed. No-op unless
      !! `sf%has_sw .and. sf%has_heat`, a temperature tracer exists, and `active` (if given) is
      !! true.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(in), optional :: sf
         !! Optional — absent ⇒ no-op (no forcing configured).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Optional thermo-cadence gate.  Present-and-false ⇒ early
         !! return; absent ⇒ kernel runs.
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! Optional ice-shelf cover fraction (`metrics%cover_frac`, v1 binary). Present ⇒ the
         !! penetrating irradiance is scaled by `1 - cover_frac`, so a covered column absorbs
         !! nothing. Needed even on `sw_source="net_heat"`, where `Q_heat` is already masked: this
         !! kernel moves a surface lump down, and on a masked column that lump was never deposited
         !! (same argument as `[ocean.wetdry]`). Absent ⇒ the original kernel, byte-identical.
      ! assumed-shape-ok: thermo-cadence shim, forwarded to an
      ! explicit-shape `_impl` before the device loop.

      integer :: nx, ny, nz, idx_T
      logical :: masked
      real(wp) :: pen

      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. present(sf)) return
      if (.not. (sf%has_sw .and. sf%has_heat)) return
      if (.not. allocated(ms%tracers)) return

      idx_T = ms%idx_temperature
      if (idx_T <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! Shim+_impl split: keep the `tracers(idx_T)%c` registry deref on
      ! the host (array-of-DT indirection blocks NVHPC device codegen).
      ! The irradiance source is selected HOST-SIDE (`sw_from_qsw`): the
      ! The `q_sw` component is allocated only under `use_components`,
      ! so passing it as an actual argument is only legal on the branch
      ! guarded by the host flag (validate_config forces
      ! enable_components when sw_source="q_sw", making this total).  The
      ! additive-correction identity `-I0 + Σ_k I0·(T_top - T_bot) = 0`
      ! holds for ANY I0, so the source swap cannot break conservation.
      masked = .false.
      if (present(cover_frac)) then
         masked = (size(cover_frac, 1) == nx .and. size(cover_frac, 2) == ny)
      end if
      if (.not. allocated(ms%sw_absorb)) then
         call sw_penetration_dispatch(sf, ms, dt, idx_T, nx, ny, nz, masked, cover_frac)
         return
      end if
      ! `rsdoabsorb`: run the kernel on a zeroed ledger, so what it books is this step's share.
      call sw_ledger_hold_impl(nx, ny, nz, ms%heat_budget_surface, ms%sw_absorb)
      call sw_penetration_dispatch(sf, ms, dt, idx_T, nx, ny, nz, masked, cover_frac)
      pen = sf%sw_pen_frac
      if (sf%sw_chl) pen = 1.0_wp
      if (masked) then
         if (sf%sw_from_qsw) then
            call sw_ledger_release_impl(nx, ny, nz, ms%h_layer, ms%k_top, ms%wet_mask, sf%sw_net, pen, &
                                        sf%rho0*sf%cp/dt, ms%heat_budget_surface, ms%sw_absorb, cover_frac)
         else
            call sw_ledger_release_impl(nx, ny, nz, ms%h_layer, ms%k_top, ms%wet_mask, sf%Q_heat, pen, &
                                        sf%rho0*sf%cp/dt, ms%heat_budget_surface, ms%sw_absorb, cover_frac)
         end if
      else if (sf%sw_from_qsw) then
         call sw_ledger_release_impl(nx, ny, nz, ms%h_layer, ms%k_top, ms%wet_mask, sf%sw_net, pen, &
                                     sf%rho0*sf%cp/dt, ms%heat_budget_surface, ms%sw_absorb)
      else
         call sw_ledger_release_impl(nx, ny, nz, ms%h_layer, ms%k_top, ms%wet_mask, sf%Q_heat, pen, &
                                     sf%rho0*sf%cp/dt, ms%heat_budget_surface, ms%sw_absorb)
      end if
   end subroutine ocean_surface_flux_apply_sw_penetration

   pure subroutine sw_ledger_hold_impl(nx, ny, nz, budget, held)
      !! Set the surface heat ledger aside and zero it.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: budget(nx, ny, nz), held(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         held(i, j, k) = budget(i, j, k)
         budget(i, j, k) = 0.0_wp
      end do
   end subroutine sw_ledger_hold_impl

   pure subroutine sw_ledger_release_impl(nx, ny, nz, h_layer, k_top, wet_mask, sw_src, pen, scale, &
                                          budget, held, cover_frac)
      !! Put the held ledger back under this step's entries (each layer has at most one, so the sum has
      !! the bits of the plain `budget + add`) and turn the entries into W/m2 absorbed: the surface
      !! lump the kernel took out of the top live layer is added again.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: wet_mask(nx, ny), sw_src(nx, ny)
      real(wp), intent(in) :: pen
         !! Penetrating fraction of `sw_src`.
      real(wp), intent(in) :: scale
         !! `rho0*cp/dt`, ledger units (K m) to W/m2.
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(inout) :: held(nx, ny, nz)
         !! In: the ledger set aside. Out: the shortwave absorbed (W/m2).
      real(wp), intent(in), optional :: cover_frac(nx, ny)
      integer :: i, j, k, kt
      real(wp) :: add, lump
      do concurrent(j=1:ny, i=1:nx) local(k, kt, add, lump)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         lump = pen*sw_src(i, j)*wet_mask(i, j)
         if (present(cover_frac)) lump = lump*(1.0_wp - cover_frac(i, j))
         if (h_layer(i, j, kt) <= H_VANISHED) lump = 0.0_wp
         do k = 1, nz
            add = budget(i, j, k)
            budget(i, j, k) = held(i, j, k) + add
            held(i, j, k) = add*scale
            if (k == kt) held(i, j, k) = held(i, j, k) + lump
         end do
      end do
   end subroutine sw_ledger_release_impl

   subroutine sw_penetration_dispatch(sf, ms, dt, idx_T, nx, ny, nz, masked, cover_frac)
      !! Pick the kernel for the opacity scheme, the shortwave source and the ice-shelf cover.
      type(ocean_surface_flux_t), intent(in) :: sf
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      integer, intent(in) :: idx_T, nx, ny, nz
      logical, intent(in) :: masked
         !! `cover_frac` is present and has the shape of the grid.
      real(wp), intent(in), optional :: cover_frac(:, :)   ! assumed-shape-ok: as in the caller

      if (sf%sw_chl) then
         ! Chlorophyll-dependent N-band path (Manizza et al. 2005): own
         ! kernels; the two-band calls below stay untouched.
         if (masked) then
            if (sf%sw_from_qsw) then
               call apply_sw_penetration_nb_cover_impl(ms%tracers(idx_T)%c, &
                                                       ms%heat_budget_surface, ms%h_layer, ms%k_bot, ms%k_top, &
                                                       ms%wet_mask, cover_frac, sf%sw_net, dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, &
                                                       sf%sw_nb, sf%sw_frac, sf%sw_kappa, nz, nx, ny)
            else
               call apply_sw_penetration_nb_cover_impl(ms%tracers(idx_T)%c, &
                                                       ms%heat_budget_surface, ms%h_layer, ms%k_bot, ms%k_top, &
                                                       ms%wet_mask, cover_frac, sf%Q_heat, dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, &
                                                       sf%sw_nb, sf%sw_frac, sf%sw_kappa, nz, nx, ny)
            end if
         else
            if (sf%sw_from_qsw) then
               call apply_sw_penetration_nb_impl(ms%tracers(idx_T)%c, &
                                                 ms%heat_budget_surface, ms%h_layer, ms%k_bot, ms%k_top, &
                                                 ms%wet_mask, sf%sw_net, dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, &
                                                 sf%sw_nb, sf%sw_frac, sf%sw_kappa, nz, nx, ny)
            else
               call apply_sw_penetration_nb_impl(ms%tracers(idx_T)%c, &
                                                 ms%heat_budget_surface, ms%h_layer, ms%k_bot, ms%k_top, &
                                                 ms%wet_mask, sf%Q_heat, dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, &
                                                 sf%sw_nb, sf%sw_frac, sf%sw_kappa, nz, nx, ny)
            end if
         end if
         return
      end if
      if (masked) then
         if (sf%sw_from_qsw) then
            call apply_sw_penetration_cover_impl(ms%tracers(idx_T)%c, &
                                                 ms%heat_budget_surface, &
                                                 ms%h_layer, ms%k_bot, ms%k_top, ms%wet_mask, cover_frac, sf%sw_net, &
                                                 dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, sf%sw_pen_frac, &
                                                 sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                                 nz, nx, ny)
         else
            call apply_sw_penetration_cover_impl(ms%tracers(idx_T)%c, &
                                                 ms%heat_budget_surface, &
                                                 ms%h_layer, ms%k_bot, ms%k_top, ms%wet_mask, cover_frac, sf%Q_heat, &
                                                 dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, sf%sw_pen_frac, &
                                                 sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                                 nz, nx, ny)
         end if
         return
      end if
      if (sf%sw_from_qsw) then
         call apply_sw_penetration_impl(ms%tracers(idx_T)%c, &
                                        ms%heat_budget_surface, &
                                        ms%h_layer, ms%k_bot, ms%k_top, ms%wet_mask, sf%sw_net, &
                                        dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, sf%sw_pen_frac, &
                                        sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                        nz, nx, ny)
      else
         call apply_sw_penetration_impl(ms%tracers(idx_T)%c, &
                                        ms%heat_budget_surface, &
                                        ms%h_layer, ms%k_bot, ms%k_top, ms%wet_mask, sf%Q_heat, &
                                        dt/(sf%rho0*sf%cp), sf%sw_bed_minthick, sf%sw_pen_frac, &
                                        sf%sw_band_ratio, sf%sw_zeta1, sf%sw_zeta2, &
                                        nz, nx, ny)
      end if
   end subroutine sw_penetration_dispatch

   pure function sw_transmission(d, R, zeta1, zeta2) result(trans)
      !! Two-band (Paulson & Simpson 1977) normalised downward
      !! irradiance transmission at depth `d` below the free surface,
      !! `T(d) = R·exp(-d/zeta1) + (1-R)·exp(-d/zeta2)`, `T(0) = 1`.
      !! This is THE single shared definition — the SW deposition
      !! kernel, the KPP `MXL_SW`/`LV1_SW` boundary-layer correction, and
      !! the EPBL in-layer PE-cost ledger all consume it, so the three
      !! consumers cannot disagree about where the sunlight went.  Marked
      !! `!$acc routine seq` so it inlines into same-module device kernels
      !! and is callable from cross-module `do concurrent` kernels.
      !$acc routine seq
      real(wp), intent(in) :: d, R, zeta1, zeta2
      real(wp) :: trans
      trans = R*rdb_sm_exp(-d/zeta1) + (1.0_wp - R)*rdb_sm_exp(-d/zeta2)
   end function sw_transmission

   pure function sw_pe_cost_shape(tau) result(phi)
      !! In-layer potential-energy-cost shape `Phi(tau)` for the EPBL TKE ledger, `tau = h/zeta` the
      !! in-layer optical depth of one band: the fraction of the pure-skin PE cost that homogenising
      !! an exponentially distributed in-layer heating incurs (Paulson & Simpson 1977 profile; EPBL
      !! energetics of Reichl & Hallberg 2018):
      !!   Phi(tau) = [ tau·(1+e^-tau) - 2·(1-e^-tau) ] / [ tau·(1-e^-tau) ]
      !! `Phi(0) = 0` (uniform heating costs nothing), `Phi(∞) = 1` (heating at the layer top: the
      !! `ctke_sfc` skin cost). The closed form is 0/0 as `tau -> 0` and cancels catastrophically,
      !! so the Taylor branch `Phi ≈ (tau/6)·(1 - tau²/60)` is mandatory below the `tau = 1e-2`
      !! seam. `!$acc routine seq` for cross-module device calls (the EPBL prep sweep).
      !$acc routine seq
      real(wp), intent(in) :: tau
      real(wp) :: phi
      real(wp) :: em1
      real(wp), parameter :: TAU_TAYLOR = 1.0e-2_wp
      real(wp), parameter :: C1_6 = 1.0_wp/6.0_wp
      real(wp), parameter :: C1_60 = 1.0_wp/60.0_wp
      if (tau <= TAU_TAYLOR) then
         phi = C1_6*tau*(1.0_wp - C1_60*tau*tau)
      else
         em1 = 1.0_wp - rdb_sm_exp(-tau)
         phi = (tau*(1.0_wp + rdb_sm_exp(-tau)) - 2.0_wp*em1)/(tau*em1)
      end if
   end function sw_pe_cost_shape

   pure subroutine apply_sw_penetration_impl(c, budget, h_layer, k_bot, k_top, wet_mask, &
                                             sw_src, inv_scale, h_bed_min, sw_pen_frac, R, &
                                             zeta1, zeta2, nz, nx, ny)
      !! Per-column two-band shortwave redistribution in difference form (no `/h`). A layer at or
      !! below `H_VANISHED` refuses its share (`rdb_conc_add_source`), so it is transparent: its
      !! light passes on, and the opaque-bed residual goes to the deepest LIVE layers holding
      !! `h_bed_min` of water. `T(d)` is the shared `sw_transmission`, so deposition and
      !! boundary-layer coupling cannot diverge.
      !!
      !! `inv_scale` = dt/(rho0·cp); `sw_src` is the caller-selected source (`Q_heat` or `q_sw`).
      !! `-I0 + Σ_k I0·(T_top - T_bot) = 0` holds for ANY `sw_src`. At `k = nz` the legacy `I0` lump
      !! is subtracted before the surface band is added, so the net change against the all-at-`nz`
      !! baseline is zero.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      integer, intent(in)     :: k_bot(nx, ny)
         !! `ms%k_bot` — the first LIVE layer counting up from the bed.  The
         !! opaque-bed band starts HERE (or at the first live layer above),
         !! not on `k = 1`: under `z_fixed` the layers below are inert
         !! fillers (`1` elsewhere ⇒ unchanged).
      integer, intent(in)     :: k_top(nx, ny)
         !! `ms%k_top` — the first LIVE layer from the top.  The legacy surface
         !! lump `apply_surface_src_2d_impl` deposited on THIS layer is removed
         !! from the same one (`nz` unless the top has inert fillers).
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: sw_src(nx, ny)
      real(wp), intent(in)    :: inv_scale, h_bed_min, sw_pen_frac, R, zeta1, zeta2
         !! `h_bed_min` (m): water thickness that absorbs the bed residual.
      integer :: i, j, k, k_dep, k_band, kt
      real(wp) :: i0col, d_top, d_bot, trans_top, trans_bot, absorbed, add, h_band, t_band

      do concurrent(j=1:ny, i=1:nx) local(i0col, d_top, d_bot, trans_top, &
                                          trans_bot, absorbed, add, k, k_dep, k_band, kt, &
                                          h_band, t_band)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         i0col = sw_pen_frac*sw_src(i, j)*wet_mask(i, j)
         ! Deepest LIVE layer anchors the opaque-bed band below: `k_bot` is `1`
         ! off `z_fixed` and can itself be vanished (z* bed fillers), and a
         ! vanished layer refuses the deposit.  Vanished layers are
         ! TRANSPARENT: they absorb nothing and the light passes to the next
         ! live layer below (`trans_top` is carried), so the column still
         ! absorbs exactly `I0`.  No vanished layer => bit-identical.
         k_dep = k_bot(i, j)
         do k = k_bot(i, j), nz
            if (h_layer(i, j, k) > H_VANISHED) then
               k_dep = k
               exit
            end if
         end do
         ! Opaque-bed residual band (MOM6 PEN_SW_ABSORB_MINTHICK): the deepest
         ! live layers, counted up from `k_dep`, until they hold `h_bed_min` of
         ! water.  They absorb the light left at the band top thickness-weighted
         ! instead of the deepest live layer taking it alone; a sliver just above
         ! H_VANISHED at the base of a shallow column would otherwise heat by
         ! hundreds of kelvin per thermo step.  `h_band = h(k_dep)` whenever that
         ! layer already holds `h_bed_min` (or the knob is 0) => k_band = k_dep
         ! and `h/h_band = 1` exactly: bit-identical to the one-layer rule.
         k_band = k_dep
         h_band = h_layer(i, j, k_dep)
         do k = k_dep + 1, nz
            if (h_band >= h_bed_min) exit
            k_band = k
            if (h_layer(i, j, k) > H_VANISHED) h_band = h_band + h_layer(i, j, k)
         end do
         d_top = 0.0_wp
         trans_top = sw_transmission(d_top, R, zeta1, zeta2)
         t_band = 0.0_wp
         do k = nz, k_dep, -1
            d_bot = d_top + h_layer(i, j, k)
            if (k > k_band) then
               trans_bot = sw_transmission(d_bot, R, zeta1, zeta2)
            else
               trans_bot = 0.0_wp   ! bed opaque: the band absorbs all that is left
            end if
            if (k == k_band) t_band = trans_top
            if (h_layer(i, j, k) > H_VANISHED) then
               if (k > k_band) then
                  absorbed = i0col*(trans_top - trans_bot)
               else
                  absorbed = i0col*t_band*(h_layer(i, j, k)/h_band)
               end if
               add = inv_scale*absorbed
               if (k == kt) add = add - inv_scale*i0col   ! remove the surface lump
               c(i, j, k) = rdb_conc_add_source(c(i, j, k), h_layer(i, j, k), add)
               budget(i, j, k) = budget(i, j, k) + rdb_conc_accepted_source(h_layer(i, j, k), add)
               trans_top = trans_bot
            end if
            d_top = d_bot
         end do
      end do
   end subroutine apply_sw_penetration_impl

   pure subroutine apply_sw_penetration_cover_impl(c, budget, h_layer, k_bot, k_top, wet_mask, &
                                                   cover_frac, sw_src, inv_scale, h_bed_min, &
                                                   sw_pen_frac, R, zeta1, zeta2, nz, nx, ny)
      !! Ice-shelf-cover twin of `apply_sw_penetration_impl`: `1 - cover_frac` composes
      !! multiplicatively with `wet_mask` into `I0`, so a fully covered column is left EXACTLY
      !! untouched. Separate `_impl`, not an in-loop `present()` test (house idiom), so the
      !! cover-off path stays byte-identical. The identity `-I0 + Σ_k I0·(T_top - T_bot) = 0` holds
      !! for ANY `I0` (`I0 = 0` included), so scaling the source cannot break column heat
      !! conservation.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      integer, intent(in)     :: k_bot(nx, ny)
         !! `ms%k_bot` — the first LIVE layer counting up from the bed.  The
         !! opaque-bed band starts HERE (or at the first live layer above),
         !! not on `k = 1`: under `z_fixed` the layers below are inert
         !! fillers (`1` elsewhere ⇒ unchanged).
      integer, intent(in)     :: k_top(nx, ny)
         !! `ms%k_top` — the first LIVE layer from the top.  The legacy surface
         !! lump `apply_surface_src_2d_impl` deposited on THIS layer is removed
         !! from the same one (`nz` unless the top has inert fillers).
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      real(wp), intent(in)    :: sw_src(nx, ny)
      real(wp), intent(in)    :: inv_scale, h_bed_min, sw_pen_frac, R, zeta1, zeta2
         !! `h_bed_min` (m): water thickness that absorbs the bed residual.
      integer :: i, j, k, k_dep, k_band, kt
      real(wp) :: i0col, d_top, d_bot, trans_top, trans_bot, absorbed, add, h_band, t_band

      do concurrent(j=1:ny, i=1:nx) local(i0col, d_top, d_bot, trans_top, &
                                          trans_bot, absorbed, add, k, k_dep, k_band, kt, &
                                          h_band, t_band)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         i0col = sw_pen_frac*sw_src(i, j)*wet_mask(i, j)*(1.0_wp - cover_frac(i, j))
         ! Deepest LIVE layer anchors the opaque-bed band below: `k_bot` is `1`
         ! off `z_fixed` and can itself be vanished (z* bed fillers), and a
         ! vanished layer refuses the deposit.  Vanished layers are
         ! TRANSPARENT: they absorb nothing and the light passes to the next
         ! live layer below (`trans_top` is carried), so the column still
         ! absorbs exactly `I0`.  No vanished layer => bit-identical.
         k_dep = k_bot(i, j)
         do k = k_bot(i, j), nz
            if (h_layer(i, j, k) > H_VANISHED) then
               k_dep = k
               exit
            end if
         end do
         ! Opaque-bed residual band (MOM6 PEN_SW_ABSORB_MINTHICK): the deepest
         ! live layers, counted up from `k_dep`, until they hold `h_bed_min` of
         ! water.  They absorb the light left at the band top thickness-weighted
         ! instead of the deepest live layer taking it alone; a sliver just above
         ! H_VANISHED at the base of a shallow column would otherwise heat by
         ! hundreds of kelvin per thermo step.  `h_band = h(k_dep)` whenever that
         ! layer already holds `h_bed_min` (or the knob is 0) => k_band = k_dep
         ! and `h/h_band = 1` exactly: bit-identical to the one-layer rule.
         k_band = k_dep
         h_band = h_layer(i, j, k_dep)
         do k = k_dep + 1, nz
            if (h_band >= h_bed_min) exit
            k_band = k
            if (h_layer(i, j, k) > H_VANISHED) h_band = h_band + h_layer(i, j, k)
         end do
         d_top = 0.0_wp
         trans_top = sw_transmission(d_top, R, zeta1, zeta2)
         t_band = 0.0_wp
         do k = nz, k_dep, -1
            d_bot = d_top + h_layer(i, j, k)
            if (k > k_band) then
               trans_bot = sw_transmission(d_bot, R, zeta1, zeta2)
            else
               trans_bot = 0.0_wp   ! bed opaque: the band absorbs all that is left
            end if
            if (k == k_band) t_band = trans_top
            if (h_layer(i, j, k) > H_VANISHED) then
               if (k > k_band) then
                  absorbed = i0col*(trans_top - trans_bot)
               else
                  absorbed = i0col*t_band*(h_layer(i, j, k)/h_band)
               end if
               add = inv_scale*absorbed
               if (k == kt) add = add - inv_scale*i0col   ! remove the surface lump
               c(i, j, k) = rdb_conc_add_source(c(i, j, k), h_layer(i, j, k), add)
               budget(i, j, k) = budget(i, j, k) + rdb_conc_accepted_source(h_layer(i, j, k), add)
               trans_top = trans_bot
            end if
            d_top = d_bot
         end do
      end do
   end subroutine apply_sw_penetration_cover_impl

   pure subroutine apply_sw_penetration_nb_impl(c, budget, h_layer, k_bot, k_top, wet_mask, &
                                                sw_src, inv_scale, h_bed_min, nb, frac, kappa, nz, nx, ny)
      !! N-band (Manizza et al. 2005) twin of `apply_sw_penetration_impl`:
      !! the whole irradiance `I0 = sw_src*wet_mask` is split by `frac` into
      !! bands that decay as `exp(-kappa_n*d)` with the per-column `kappa`.
      !! Same difference form, same opaque-bed band at the base of the
      !! live column, same removal of the surface lump at `k = nz`, so the net
      !! column change is zero for any `kappa`.
      integer, intent(in)    :: nz, nx, ny, nb
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      integer, intent(in)     :: k_bot(nx, ny)
      integer, intent(in)     :: k_top(nx, ny)
         !! `ms%k_top` — the first LIVE layer from the top.  The legacy surface
         !! lump `apply_surface_src_2d_impl` deposited on THIS layer is removed
         !! from the same one (`nz` unless the top has inert fillers).
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: sw_src(nx, ny)
      real(wp), intent(in)    :: inv_scale, h_bed_min
         !! `h_bed_min` (m): water thickness that absorbs the bed residual.
      real(wp), intent(in)    :: frac(nb)
      real(wp), intent(in)    :: kappa(nx, ny, nb)
      integer :: i, j, k, k_dep, k_band, kt
      real(wp) :: i0col, d_top, d_bot, trans_top, trans_bot, absorbed, add, h_band, t_band

      do concurrent(j=1:ny, i=1:nx) local(i0col, d_top, d_bot, trans_top, &
                                          trans_bot, absorbed, add, k, k_dep, k_band, kt, &
                                          h_band, t_band)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         i0col = sw_src(i, j)*wet_mask(i, j)
         ! Deepest LIVE layer anchors the opaque-bed band below: `k_bot` is `1`
         ! off `z_fixed` and can itself be vanished (z* bed fillers), and a
         ! vanished layer refuses the deposit.  Vanished layers are
         ! TRANSPARENT: they absorb nothing and the light passes to the next
         ! live layer below (`trans_top` is carried), so the column still
         ! absorbs exactly `I0`.  No vanished layer => bit-identical.
         k_dep = k_bot(i, j)
         do k = k_bot(i, j), nz
            if (h_layer(i, j, k) > H_VANISHED) then
               k_dep = k
               exit
            end if
         end do
         ! Opaque-bed residual band (MOM6 PEN_SW_ABSORB_MINTHICK): the deepest
         ! live layers, counted up from `k_dep`, until they hold `h_bed_min` of
         ! water.  They absorb the light left at the band top thickness-weighted
         ! instead of the deepest live layer taking it alone; a sliver just above
         ! H_VANISHED at the base of a shallow column would otherwise heat by
         ! hundreds of kelvin per thermo step.  `h_band = h(k_dep)` whenever that
         ! layer already holds `h_bed_min` (or the knob is 0) => k_band = k_dep
         ! and `h/h_band = 1` exactly: bit-identical to the one-layer rule.
         k_band = k_dep
         h_band = h_layer(i, j, k_dep)
         do k = k_dep + 1, nz
            if (h_band >= h_bed_min) exit
            k_band = k
            if (h_layer(i, j, k) > H_VANISHED) h_band = h_band + h_layer(i, j, k)
         end do
         d_top = 0.0_wp
         trans_top = sw_transmission_nb(d_top, i, j, nx, ny, nb, kappa, frac)
         t_band = 0.0_wp
         do k = nz, k_dep, -1
            d_bot = d_top + h_layer(i, j, k)
            if (k > k_band) then
               trans_bot = sw_transmission_nb(d_bot, i, j, nx, ny, nb, kappa, frac)
            else
               trans_bot = 0.0_wp   ! bed opaque: the band absorbs all that is left
            end if
            if (k == k_band) t_band = trans_top
            if (h_layer(i, j, k) > H_VANISHED) then
               if (k > k_band) then
                  absorbed = i0col*(trans_top - trans_bot)
               else
                  absorbed = i0col*t_band*(h_layer(i, j, k)/h_band)
               end if
               add = inv_scale*absorbed
               if (k == kt) add = add - inv_scale*i0col   ! remove the surface lump
               c(i, j, k) = rdb_conc_add_source(c(i, j, k), h_layer(i, j, k), add)
               budget(i, j, k) = budget(i, j, k) + rdb_conc_accepted_source(h_layer(i, j, k), add)
               trans_top = trans_bot
            end if
            d_top = d_bot
         end do
      end do
   end subroutine apply_sw_penetration_nb_impl

   pure subroutine apply_sw_penetration_nb_cover_impl(c, budget, h_layer, k_bot, k_top, wet_mask, &
                                                      cover_frac, sw_src, inv_scale, h_bed_min, nb, frac, &
                                                      kappa, nz, nx, ny)
      !! Ice-shelf-cover twin of `apply_sw_penetration_nb_impl`:
      !! `I0 = sw_src*wet_mask*(1 - cover_frac)`.
      integer, intent(in)    :: nz, nx, ny, nb
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      integer, intent(in)     :: k_bot(nx, ny)
      integer, intent(in)     :: k_top(nx, ny)
         !! `ms%k_top` — the first LIVE layer from the top.  The legacy surface
         !! lump `apply_surface_src_2d_impl` deposited on THIS layer is removed
         !! from the same one (`nz` unless the top has inert fillers).
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      real(wp), intent(in)    :: sw_src(nx, ny)
      real(wp), intent(in)    :: inv_scale, h_bed_min
         !! `h_bed_min` (m): water thickness that absorbs the bed residual.
      real(wp), intent(in)    :: frac(nb)
      real(wp), intent(in)    :: kappa(nx, ny, nb)
      integer :: i, j, k, k_dep, k_band, kt
      real(wp) :: i0col, d_top, d_bot, trans_top, trans_bot, absorbed, add, h_band, t_band

      do concurrent(j=1:ny, i=1:nx) local(i0col, d_top, d_bot, trans_top, &
                                          trans_bot, absorbed, add, k, k_dep, k_band, kt, &
                                          h_band, t_band)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         i0col = sw_src(i, j)*wet_mask(i, j)*(1.0_wp - cover_frac(i, j))
         ! Deepest LIVE layer anchors the opaque-bed band below: `k_bot` is `1`
         ! off `z_fixed` and can itself be vanished (z* bed fillers), and a
         ! vanished layer refuses the deposit.  Vanished layers are
         ! TRANSPARENT: they absorb nothing and the light passes to the next
         ! live layer below (`trans_top` is carried), so the column still
         ! absorbs exactly `I0`.  No vanished layer => bit-identical.
         k_dep = k_bot(i, j)
         do k = k_bot(i, j), nz
            if (h_layer(i, j, k) > H_VANISHED) then
               k_dep = k
               exit
            end if
         end do
         ! Opaque-bed residual band (MOM6 PEN_SW_ABSORB_MINTHICK): the deepest
         ! live layers, counted up from `k_dep`, until they hold `h_bed_min` of
         ! water.  They absorb the light left at the band top thickness-weighted
         ! instead of the deepest live layer taking it alone; a sliver just above
         ! H_VANISHED at the base of a shallow column would otherwise heat by
         ! hundreds of kelvin per thermo step.  `h_band = h(k_dep)` whenever that
         ! layer already holds `h_bed_min` (or the knob is 0) => k_band = k_dep
         ! and `h/h_band = 1` exactly: bit-identical to the one-layer rule.
         k_band = k_dep
         h_band = h_layer(i, j, k_dep)
         do k = k_dep + 1, nz
            if (h_band >= h_bed_min) exit
            k_band = k
            if (h_layer(i, j, k) > H_VANISHED) h_band = h_band + h_layer(i, j, k)
         end do
         d_top = 0.0_wp
         trans_top = sw_transmission_nb(d_top, i, j, nx, ny, nb, kappa, frac)
         t_band = 0.0_wp
         do k = nz, k_dep, -1
            d_bot = d_top + h_layer(i, j, k)
            if (k > k_band) then
               trans_bot = sw_transmission_nb(d_bot, i, j, nx, ny, nb, kappa, frac)
            else
               trans_bot = 0.0_wp   ! bed opaque: the band absorbs all that is left
            end if
            if (k == k_band) t_band = trans_top
            if (h_layer(i, j, k) > H_VANISHED) then
               if (k > k_band) then
                  absorbed = i0col*(trans_top - trans_bot)
               else
                  absorbed = i0col*t_band*(h_layer(i, j, k)/h_band)
               end if
               add = inv_scale*absorbed
               if (k == kt) add = add - inv_scale*i0col   ! remove the surface lump
               c(i, j, k) = rdb_conc_add_source(c(i, j, k), h_layer(i, j, k), add)
               budget(i, j, k) = budget(i, j, k) + rdb_conc_accepted_source(h_layer(i, j, k), add)
               trans_top = trans_bot
            end if
            d_top = d_bot
         end do
      end do
   end subroutine apply_sw_penetration_nb_cover_impl

   subroutine ocean_surface_restore_apply_tracers(grid, sf, ms, dt, active, cover_frac)
      !! Surface buoyancy restoring (MOM6 `RESTOREBUOY`): relax the top-layer (`k = nz`) T/S toward
      !! scalar targets with piston velocity `p` [m/s]. Dynamic: computed in-kernel from `(target -
      !! surface concentration)` each thermo step (first live layer).
      !!   d(hT_top) = dt · p_T · (T_target - SST) · wet_mask   [K·m]
      !!   d(hS_top) = dt · p_S · (S_target - SSS) · wet_mask   [PSU·m]
      !! The increment is mirrored into the surface budgets as a NON-conservative source. The salt
      !! branch is a linearised content injection; MOM6 dilutes via `vprec` instead, so it matches
      !! to first order only. No-op unless `sf%has_restore_T .or. sf%has_restore_S` (switch on AND
      !! piston non-zero).
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(in), optional :: sf
         !! Optional — absent ⇒ no-op (no forcing configured).
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: active
         !! Optional thermo-cadence gate.  Present-and-false ⇒ early
         !! return; absent ⇒ kernel runs.
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! Optional ice-shelf cover fraction (`metrics%cover_frac`,
         !! v1 binary).  Present ⇒ the restoring increment is scaled by
         !! `1 - cover_frac`, so a covered column is NOT relaxed toward
         !! an atmospheric target — under a shelf the surface is a
         !! melting ice interface, and restoring there would overwhelm
         !! the melt signal with a number the atmosphere never set.
         !! Absent ⇒ the original kernel, byte-identical.
      ! assumed-shape-ok: thermo-cadence shim, forwarded to an
      ! explicit-shape `_impl` before the device loop.

      integer :: nx, ny, nz, idx_T, idx_S
      logical :: masked

      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. present(sf)) return
      if (.not. sf%has_restore_T .and. .not. sf%has_restore_S) return
      if (.not. allocated(ms%tracers)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      idx_T = ms%idx_temperature
      idx_S = ms%idx_salinity

      masked = .false.
      if (present(cover_frac)) then
         masked = (size(cover_frac, 1) == nx .and. size(cover_frac, 2) == ny)
      end if
      if (masked) then
         if (idx_T > 0 .and. sf%has_restore_T) then
            call apply_surface_restore_2d_cover_impl(ms%tracers(idx_T)%c, &
                                                     ms%heat_budget_surface, &
                                                     ms%h_layer, ms%wet_mask, cover_frac, &
                                                     dt*sf%restore_piston_T, &
                                                     sf%restore_T_target, &
                                                     ms%k_top, nz, nx, ny)
         end if
         if (idx_S > 0 .and. sf%has_restore_S) then
            call apply_surface_restore_2d_cover_impl(ms%tracers(idx_S)%c, &
                                                     ms%salt_budget_surface, &
                                                     ms%h_layer, ms%wet_mask, cover_frac, &
                                                     dt*sf%restore_piston_S, &
                                                     sf%restore_S_target, &
                                                     ms%k_top, nz, nx, ny)
         end if
         return
      end if

      ! Shim+_impl split: keep the `tracers(idx)%c` registry deref on
      ! the host (array-of-DT indirection blocks NVHPC device codegen).
      ! Scalar targets / piston / h_min pass by value into the kernel —
      ! no per-cell field, so no extra device array.
      if (idx_T > 0 .and. sf%has_restore_T) then
         call apply_surface_restore_2d_impl(ms%tracers(idx_T)%c, &
                                            ms%heat_budget_surface, &
                                            ms%h_layer, ms%wet_mask, &
                                            dt*sf%restore_piston_T, &
                                            sf%restore_T_target, &
                                            ms%k_top, nz, nx, ny)
      end if
      if (idx_S > 0 .and. sf%has_restore_S) then
         call apply_surface_restore_2d_impl(ms%tracers(idx_S)%c, &
                                            ms%salt_budget_surface, &
                                            ms%h_layer, ms%wet_mask, &
                                            dt*sf%restore_piston_S, &
                                            sf%restore_S_target, &
                                            ms%k_top, nz, nx, ny)
      end if
   end subroutine ocean_surface_restore_apply_tracers

   pure subroutine apply_surface_restore_2d_impl(c, budget, h_layer, &
                                                 wet_mask, dt_piston, tgt, &
                                                 k_top, nz, nx, ny)
      !! Stamp the per-step restoring increment `dt·p·(target - surf)·
      !! wet_mask` onto the first live layer from the top (`k_top`, normally `nz`) of a tracer's c array
      !! and mirror it into the matching budget contributor.
      !! Explicit-shape dummies so NVHPC stdpar compiles device kernels
      !! against static bounds.
      !!
      !! `dt_piston` = dt·piston [m] is the column-invariant multiplier
      !! the caller derives from `sf` (the `rho0·cp` cancels — see the
      !! caller doc).  The surface concentration is the stored `c(nz)`;
      !! the content increment enters through `rdb_conc_add_source`.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: dt_piston, tgt
      integer, intent(in)    :: k_top(nx, ny)
         !! `ms%k_top`; the surface layer is the first LIVE one at or below it.
      integer :: i, j, kt
      real(wp) :: surf, inc
      do concurrent(j=1:ny, i=1:nx) local(surf, inc, kt)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         surf = c(i, j, kt)
         inc = dt_piston*(tgt - surf)*wet_mask(i, j)
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), inc)
         budget(i, j, kt) = budget(i, j, kt) + rdb_conc_accepted_source(h_layer(i, j, kt), inc)
      end do
   end subroutine apply_surface_restore_2d_impl

   pure subroutine apply_surface_restore_2d_cover_impl(c, budget, h_layer, &
                                                       wet_mask, cover_frac, dt_piston, &
                                                       tgt, k_top, nz, nx, ny)
      !! Ice-shelf-cover twin of `apply_surface_restore_2d_impl`: the
      !! open-water factor `1 - cover_frac` composes multiplicatively
      !! with `wet_mask`, so a covered column receives EXACTLY zero
      !! restoring — and, because the same factor multiplies the budget
      !! mirror, exactly zero restoring shows up in the heat/salt
      !! surface budget there too.  Separate `_impl`, not an in-loop
      !! `present()` test (house idiom).
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: wet_mask(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      real(wp), intent(in)    :: dt_piston, tgt
      integer, intent(in)    :: k_top(nx, ny)
         !! `ms%k_top`; the surface layer is the first LIVE one at or below it.
      integer :: i, j, kt
      real(wp) :: surf, inc
      do concurrent(j=1:ny, i=1:nx) local(surf, inc, kt)
         ! surface restoring measures the surface concentration against a
         ! CALLER-supplied floor `h_min` (a restoring depth), not the
         ! vanish marker; zero would restore toward a fictitious fresh sea.
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         surf = c(i, j, kt)
         inc = dt_piston*(tgt - surf)*wet_mask(i, j)*(1.0_wp - cover_frac(i, j))
         c(i, j, kt) = rdb_conc_add_source(c(i, j, kt), h_layer(i, j, kt), inc)
         budget(i, j, kt) = budget(i, j, kt) + rdb_conc_accepted_source(h_layer(i, j, kt), inc)
      end do
   end subroutine apply_surface_restore_2d_cover_impl

   subroutine ocean_surfflux_set_interval_mean(this, grid, enable)
      !! Configure-time gate for the interval-mean treatment of the atmospheric components
      !! (`dt_therm_ratio > 1`; see `accum`).  `enable = .false.` (the default) allocates nothing and
      !! leaves `accum_on` false, so a ratio-1 run is untouched.  Needs the component set
      !! (`set_components` first, which also resets this); must precede `enter_data` and the restart
      !! registry walk so the accumulator is mapped and registered.
      class(ocean_surface_flux_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      logical, intent(in) :: enable

      if (allocated(this%accum)) deallocate (this%accum)
      this%accum_on = .false.
      this%accum_n = 0.0_wp
      if (.not. enable .or. .not. this%use_components) return
      allocate (this%accum(grid%nx_total, grid%ny_total, SF_NACC), source=0.0_wp)
      this%accum_on = .true.
   end subroutine ocean_surfflux_set_interval_mean

   subroutine ocean_surface_flux_accumulate(sf)
      !! Add this dynamic step's atmospheric / data-forcing components into the interval sums and
      !! count the step.  Call once per outer step, AFTER every filler of `engine_step`.  No-op
      !! unless `sf%accum_on`.  Outer-shim + flat-impl.
      type(ocean_surface_flux_t), intent(inout) :: sf

      if (.not. sf%accum_on) return
      call ocean_surfflux_accum_add_impl(sf%accum, &
                                         sf%q_sw, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, &
                                         sf%heat_added, sf%evap, sf%lprec, sf%fprec, sf%lrunoff, sf%frunoff, &
                                         sf%salt_flux, sf%heat_content_lprec, sf%heat_content_fprec, &
                                         size(sf%accum, 1), size(sf%accum, 2))
      sf%accum_n = sf%accum_n + 1.0_wp
   end subroutine ocean_surface_flux_accumulate

   subroutine ocean_surface_flux_complete_interval(grid, sf, n_steps, heat, salt)
      !! For a flux that must be spent exactly once: `heat_added` (`heat`) and `salt_flux` (`salt`) when
      !! an API caller gives them.  An interval with fewer than `n_steps` samples (the first one under
      !! `diabatic_first = false`) is spent over `n_steps` all the same, so its mean would count too
      !! much.  Scale the sums to `accum_n/n_steps`; each missing sample enters as minus the configured
      !! constant, which the assembler adds and the caller's flux replaces.  The other slots keep their
      !! plain mean.  Call after `ocean_surface_flux_accumulate`, before the assembling finalize.
      !! No-op for a full interval.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      integer, intent(in) :: n_steps
      logical, intent(in) :: heat, salt
      real(wp) :: missing, scale_f

      if (.not. sf%accum_on) return
      missing = real(n_steps, wp) - sf%accum_n
      if (sf%accum_n < 0.5_wp .or. missing < 0.5_wp) return
      scale_f = sf%accum_n/real(n_steps, wp)
      if (heat) then
         call ocean_surfflux_accum_complete_impl(sf%accum, SF_ACC_HEAT_ADDED, -missing*sf%Q_heat_const, &
                                                 scale_f, grid%nx_total, grid%ny_total, grid%nghost)
      end if
      if (salt) then
         call ocean_surfflux_accum_complete_impl(sf%accum, SF_ACC_SALT_FLUX, -missing*sf%Q_salt_const, &
                                                 scale_f, grid%nx_total, grid%ny_total, grid%nghost)
      end if
   end subroutine ocean_surface_flux_complete_interval

   subroutine ocean_surface_flux_apply_interval_mean(sf)
      !! Replace the accumulated components by their means over the dynamic steps summed since the
      !! last assembly (`sum / accum_n`).  Call at the assembling finalize, before
      !! `ocean_surface_flux_fw_virtual_step` and the assembler.  No-op unless `sf%accum_on` and
      !! at least one step was summed (an empty window leaves the last sample in place).
      type(ocean_surface_flux_t), intent(inout) :: sf

      if (.not. sf%accum_on) return
      if (sf%accum_n < 0.5_wp) return
      call ocean_surfflux_accum_mean_impl(sf%accum, &
                                          sf%q_sw, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, &
                                          sf%heat_added, sf%evap, sf%lprec, sf%fprec, sf%lrunoff, sf%frunoff, &
                                          sf%salt_flux, sf%heat_content_lprec, sf%heat_content_fprec, &
                                          sf%accum_n, size(sf%accum, 1), size(sf%accum, 2))
   end subroutine ocean_surface_flux_apply_interval_mean

   subroutine ocean_surface_flux_clear_accum(sf)
      !! Zero the interval sums and the step count (after the assembly).  No-op unless `accum_on`.
      type(ocean_surface_flux_t), intent(inout) :: sf

      if (.not. sf%accum_on) return
      call ocean_surfflux_accum_zero_impl(sf%accum, size(sf%accum, 1), size(sf%accum, 2))
      sf%accum_n = 0.0_wp
   end subroutine ocean_surface_flux_clear_accum

   pure subroutine ocean_surfflux_accum_add_impl(acc, q_sw, q_lw, q_lat, q_sens, q_fus, q_fus_rof, &
                                                 heat_added, evap, lprec, fprec, lrunoff, frunoff, &
                                                 salt_flux, hc_lprec, hc_fprec, nx, ny)
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: acc(nx, ny, SF_NACC)
      real(wp), intent(in) :: q_sw(nx, ny), q_lw(nx, ny), q_lat(nx, ny), q_sens(nx, ny)
      real(wp), intent(in) :: q_fus(nx, ny), q_fus_rof(nx, ny), heat_added(nx, ny)
      real(wp), intent(in) :: evap(nx, ny), lprec(nx, ny), fprec(nx, ny)
      real(wp), intent(in) :: lrunoff(nx, ny), frunoff(nx, ny), salt_flux(nx, ny)
      real(wp), intent(in) :: hc_lprec(nx, ny), hc_fprec(nx, ny)
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         acc(i, j, 1) = acc(i, j, 1) + q_sw(i, j)
         acc(i, j, 2) = acc(i, j, 2) + q_lw(i, j)
         acc(i, j, 3) = acc(i, j, 3) + q_lat(i, j)
         acc(i, j, 4) = acc(i, j, 4) + q_sens(i, j)
         acc(i, j, 5) = acc(i, j, 5) + q_fus(i, j)
         acc(i, j, 6) = acc(i, j, 6) + q_fus_rof(i, j)
         acc(i, j, 7) = acc(i, j, 7) + heat_added(i, j)
         acc(i, j, 8) = acc(i, j, 8) + evap(i, j)
         acc(i, j, 9) = acc(i, j, 9) + lprec(i, j)
         acc(i, j, 10) = acc(i, j, 10) + fprec(i, j)
         acc(i, j, 11) = acc(i, j, 11) + lrunoff(i, j)
         acc(i, j, 12) = acc(i, j, 12) + frunoff(i, j)
         acc(i, j, 13) = acc(i, j, 13) + salt_flux(i, j)
         acc(i, j, 14) = acc(i, j, 14) + hc_lprec(i, j)
         acc(i, j, 15) = acc(i, j, 15) + hc_fprec(i, j)
      end do
   end subroutine ocean_surfflux_accum_add_impl

   pure subroutine ocean_surfflux_accum_complete_impl(acc, slot, add, scale_f, nx, ny, ng)
      !! `acc = (acc + add)*scale_f` on the physical cells of accumulator slot `slot`.
      integer, intent(in) :: nx, ny, ng
      real(wp), intent(inout) :: acc(nx, ny, SF_NACC)
      integer, intent(in), value :: slot
      real(wp), intent(in), value :: add, scale_f
      integer :: i, j

      do concurrent(j=ng + 1:ny - ng, i=ng + 1:nx - ng)
         acc(i, j, slot) = (acc(i, j, slot) + add)*scale_f
      end do
   end subroutine ocean_surfflux_accum_complete_impl

   pure subroutine ocean_surfflux_accum_mean_impl(acc, q_sw, q_lw, q_lat, q_sens, q_fus, q_fus_rof, &
                                                  heat_added, evap, lprec, fprec, lrunoff, frunoff, &
                                                  salt_flux, hc_lprec, hc_fprec, n, nx, ny)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: acc(nx, ny, SF_NACC)
      real(wp), intent(inout) :: q_sw(nx, ny), q_lw(nx, ny), q_lat(nx, ny), q_sens(nx, ny)
      real(wp), intent(inout) :: q_fus(nx, ny), q_fus_rof(nx, ny), heat_added(nx, ny)
      real(wp), intent(inout) :: evap(nx, ny), lprec(nx, ny), fprec(nx, ny)
      real(wp), intent(inout) :: lrunoff(nx, ny), frunoff(nx, ny), salt_flux(nx, ny)
      real(wp), intent(inout) :: hc_lprec(nx, ny), hc_fprec(nx, ny)
      real(wp), intent(in), value :: n
      integer :: i, j

      do concurrent(j=1:ny, i=1:nx)
         q_sw(i, j) = acc(i, j, 1)/n
         q_lw(i, j) = acc(i, j, 2)/n
         q_lat(i, j) = acc(i, j, 3)/n
         q_sens(i, j) = acc(i, j, 4)/n
         q_fus(i, j) = acc(i, j, 5)/n
         q_fus_rof(i, j) = acc(i, j, 6)/n
         heat_added(i, j) = acc(i, j, 7)/n
         evap(i, j) = acc(i, j, 8)/n
         lprec(i, j) = acc(i, j, 9)/n
         fprec(i, j) = acc(i, j, 10)/n
         lrunoff(i, j) = acc(i, j, 11)/n
         frunoff(i, j) = acc(i, j, 12)/n
         salt_flux(i, j) = acc(i, j, 13)/n
         hc_lprec(i, j) = acc(i, j, 14)/n
         hc_fprec(i, j) = acc(i, j, 15)/n
      end do
   end subroutine ocean_surfflux_accum_mean_impl

   pure subroutine ocean_surfflux_accum_zero_impl(acc, nx, ny)
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: acc(nx, ny, SF_NACC)
      integer :: i, j, k

      do concurrent(k=1:SF_NACC, j=1:ny, i=1:nx)
         acc(i, j, k) = 0.0_wp
      end do
   end subroutine ocean_surfflux_accum_zero_impl

   pure function ocean_surface_flux_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the surface flux slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_surface_flux_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%Q_heat) &
               + arr_bytes(this%Q_salt) &
               + arr_bytes(this%sss_target) &
               + arr_bytes(this%sw_frac) + arr_bytes(this%sw_kappa) &
               + arr_bytes(this%sw_chl_field) &
               + arr_bytes(this%q_sw) + arr_bytes(this%q_lw) &
               + arr_bytes(this%q_lat) + arr_bytes(this%q_sens) &
               + arr_bytes(this%q_fus) + arr_bytes(this%q_fus_rof) &
               + arr_bytes(this%heat_added) &
               + arr_bytes(this%heat_ice) + arr_bytes(this%salt_ice) &
               + arr_bytes(this%sw_ice) + arr_bytes(this%sw_net) &
               + arr_bytes(this%heat_cavity) &
               + arr_bytes(this%evap) + arr_bytes(this%lprec) &
               + arr_bytes(this%fprec) + arr_bytes(this%vprec) &
               + arr_bytes(this%lrunoff) + arr_bytes(this%frunoff) &
               + arr_bytes(this%seaice_melt) &
               + arr_bytes(this%heat_content_lprec) &
               + arr_bytes(this%heat_content_fprec) &
               + arr_bytes(this%heat_content_vprec) &
               + arr_bytes(this%heat_content_lrunoff) &
               + arr_bytes(this%heat_content_frunoff) &
               + arr_bytes(this%heat_content_seaice_melt) &
               + arr_bytes(this%heat_content_massin) &
               + arr_bytes(this%heat_content_massout) &
               + arr_bytes(this%salt_flux) &
               + arr_bytes(this%salt_cavity) + arr_bytes(this%salt_fw) &
               + arr_bytes(this%fw_net) + arr_bytes(this%Q_salt_tracer) &
               + arr_bytes(this%runoff) &
               + arr_bytes(this%p_surf_atm) + arr_bytes(this%p_surf) &
               + arr_bytes(this%p_ice_load) + arr_bytes(this%p_ice_cap) + arr_bytes(this%ice_mass_pre) + arr_bytes(this%accum) &
               + arr_bytes(this%diag_flux) + arr_bytes(this%diag_prev) + arr_bytes(this%diag_water)
   end function ocean_surface_flux_bytes

   pure subroutine ocean_surface_flux_apply_cover_const(sf, cover_frac)
      !! Mask the STATIC scalar `Q_heat`/`Q_salt` fill with the ice-shelf cover, for `use_components
      !! = .false.` only. Two callers: the cavity setup, for the configure-time fill, and
      !! `ocean_data_forcing_apply`, after a file has rewritten either array.
      !! With components on, `Q_heat`/`Q_salt` are assembler outputs and the mask
      !! belongs there (the `cover_frac` of `ocean_surface_flux_assemble`); writing here would be a
      !! second writer on an assembler-owned slot. Without it a geometry-only cavity run would
      !! push the `[ocean.thermo] q_heat` or file flux through the ice.
      !! No-op when components are on, the fields are unallocated, or `cover_frac` is the `(1,1)`
      !! placeholder. Idempotent for a 0/1 cover. Runs where the data lives: on the host before
      !! `enter_data`, on the device after it.
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: cover_frac(:, :)
         !! Ice-cover fraction at cell centres (`metrics%cover_frac`).
      ! assumed-shape-ok: shim, forwarded to an explicit-shape `_impl`.
      integer :: nx, ny

      if (sf%use_components) return
      if (.not. allocated(sf%Q_heat) .or. .not. allocated(sf%Q_salt)) return
      nx = size(sf%Q_heat, 1)
      ny = size(sf%Q_heat, 2)
      if (size(cover_frac, 1) /= nx .or. size(cover_frac, 2) /= ny) return
      call ocean_surfflux_cover_const_impl(sf%Q_heat, sf%Q_salt, cover_frac, nx, ny)
   end subroutine ocean_surface_flux_apply_cover_const

   pure subroutine ocean_surfflux_cover_const_impl(Q_heat, Q_salt, cover_frac, nx, ny)
      !! Flat `do concurrent` kernel behind
      !! `ocean_surface_flux_apply_cover_const` — explicit-shape dummies,
      !! integer dims first (decl-order, ifx #8586).
      integer, intent(in)    :: nx, ny
      real(wp), intent(inout) :: Q_heat(nx, ny), Q_salt(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      integer :: i, j
      real(wp) :: open_f
      do concurrent(j=1:ny, i=1:nx) local(open_f)
         open_f = 1.0_wp - cover_frac(i, j)
         Q_heat(i, j) = Q_heat(i, j)*open_f
         Q_salt(i, j) = Q_salt(i, j)*open_f
      end do
   end subroutine ocean_surfflux_cover_const_impl

   subroutine ocean_surfflux_set_ice_load(this, enable)
      !! Latch `[ocean.psurf] ice_load` and allocate the carried ice load (zero).  Host,
      !! after `set_components` (it needs the extents of `p_surf`).  `.false.` is a no-op, so
      !! every other configuration allocates, maps and registers nothing.
      class(ocean_surface_flux_t), intent(inout) :: this
      logical, intent(in) :: enable
      if (.not. enable) return
      if (.not. allocated(this%p_surf)) return
      this%ice_load = .true.
      if (allocated(this%p_ice_load)) deallocate (this%p_ice_load)
      allocate (this%p_ice_load(size(this%p_surf, 1), size(this%p_surf, 2)), source=0.0_wp)
      if (allocated(this%ice_mass_pre)) deallocate (this%ice_mass_pre)
      allocate (this%ice_mass_pre(size(this%p_surf, 1), size(this%p_surf, 2)), source=0.0_wp)
   end subroutine ocean_surfflux_set_ice_load

   subroutine ocean_surface_flux_apply_ice_load(sf, vice, vsno, rho_ice, rho_snow, g, nghost, nx_phys, ny_phys)
      !! Refresh the carried ice load from the ice and snow volumes:
      !! `p_ice_load = g*(rho_ice*vice + rho_snow*vsno)` over the OWNED cells (cell means, Pa;
      !! Campin et al. 2008 -- sea ice that floats still weighs on the ocean -- with the
      !! levitating-load convention of Adcroft et al. 2019), a FULL OVERWRITE (never `+=`: it
      !! would ratchet the load).  `g` is the barotropic gravity the seam divides by
      !! (`bt_work%g_bt`), so `eta_ib = -p_surf/(rho0 g)` is exactly
      !! `-(rho_ice*vice + rho_snow*vsno)/rho0`, the column of water the ice displaces.  The
      !! caller then exchanges the seam ghosts of `p_ice_load` and calls
      !! `ocean_surface_flux_assemble_p_surf`.  Host shim over the flat kernel; the volumes
      !! are the device-resident ice aggregates.
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: vice(:, :), vsno(:, :)
      real(wp), intent(in) :: rho_ice, rho_snow, g
      integer, intent(in) :: nghost, nx_phys, ny_phys
      integer :: nx, ny
      if (.not. sf%ice_load) return
      nx = size(sf%p_ice_load, 1)
      ny = size(sf%p_ice_load, 2)
      call ocean_surface_flux_ice_load_impl(nx, ny, nghost + 1, nghost + nx_phys, nghost + 1, nghost + ny_phys, &
                                            g*rho_ice, g*rho_snow, vice, vsno, sf%p_ice_load)
      sf%p_ice_valid = 1.0_wp
   end subroutine ocean_surface_flux_apply_ice_load

   subroutine ocean_surface_flux_ice_drift_begin(sf, vicen, vsnon, rho_ice, rho_snow, nghost, nx_phys, ny_phys)
      !! First half of the drift update of the carried ice load: record the ice + snow mass
      !! per cell, `rho_ice*sum_n vicen + rho_snow*sum_n vsnon` (kg/m2), over the OWNED cells,
      !! immediately before the ice transport moves it.  `vicen`/`vsnon` are the device-resident
      !! category volumes per cell area, `(nx, ny, ncat)`.  No-op without `ice_load`.
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: vicen(:, :, :), vsnon(:, :, :)  ! assumed-shape-ok: host shim, flat kernel below
      real(wp), intent(in) :: rho_ice, rho_snow
      integer, intent(in) :: nghost, nx_phys, ny_phys
      integer :: nx, ny
      if (.not. sf%ice_load) return
      nx = size(sf%ice_mass_pre, 1)
      ny = size(sf%ice_mass_pre, 2)
      call ocean_surface_flux_ice_mass_impl(nx, ny, size(vicen, 3), nghost + 1, nghost + nx_phys, nghost + 1, &
                                            nghost + ny_phys, rho_ice, rho_snow, vicen, vsnon, sf%ice_mass_pre)
   end subroutine ocean_surface_flux_ice_drift_begin

   subroutine ocean_surface_flux_ice_drift_end(sf, vicen, vsnon, rho_ice, rho_snow, g, nghost, nx_phys, ny_phys)
      !! Second half: add the transport's own mass change to the carried load over the OWNED
      !! cells, `p_ice_load += g*(m_after - m_before)` with `m_before` from
      !! `ocean_surface_flux_ice_drift_begin`.  The transport moves ice without moving ocean water,
      !! so its weight is not held for the next water delivery (see `p_ice_load`); the delivery
      !! rebuild (`ocean_surface_flux_apply_ice_load`, a full overwrite) then differs from the
      !! carried load by the thermodynamic change alone.  `g` is `bt_work%g_bt`, as there.  The
      !! caller exchanges the seam ghosts of `p_ice_load` and reassembles `p_surf`.
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: vicen(:, :, :), vsnon(:, :, :)  ! assumed-shape-ok: host shim, flat kernel below
      real(wp), intent(in) :: rho_ice, rho_snow, g
      integer, intent(in) :: nghost, nx_phys, ny_phys
      integer :: nx, ny
      if (.not. sf%ice_load) return
      nx = size(sf%p_ice_load, 1)
      ny = size(sf%p_ice_load, 2)
      call ocean_surface_flux_ice_drift_impl(nx, ny, size(vicen, 3), nghost + 1, nghost + nx_phys, nghost + 1, &
                                             nghost + ny_phys, rho_ice, rho_snow, g, vicen, vsnon, &
                                             sf%ice_mass_pre, sf%p_ice_load)
   end subroutine ocean_surface_flux_ice_drift_end

   subroutine ocean_surfflux_set_atm_load(this, enable)
      !! Latch `[ocean.psurf] atm_load`.  Host; a no-op without the component set (the
      !! `p_surf_atm` field lives there), so the knob is inert exactly where `validate_config`
      !! would have refused it.
      class(ocean_surface_flux_t), intent(inout) :: this
      logical, intent(in) :: enable
      if (.not. enable) return
      if (.not. allocated(this%p_surf_atm)) return
      this%atm_load = .true.
   end subroutine ocean_surfflux_set_atm_load

   subroutine ocean_surface_flux_assemble_p_surf(sf)
      !! Rebuild the assembled surface pressure from its parts, a full overwrite over the FULL
      !! array (ghosts included): `p_surf = base + p_ice_load`, with `base = p_surf_atm` under
      !! `atm_load` and the configure-time seed `p_surf_seed` otherwise.  The caller has
      !! exchanged the seam ghosts of every part it uses (`p_ice_load`, and `p_surf_atm` under
      !! `atm_load`: the bulk forcing writes owned cells only), so the ghosts of `p_surf` are
      !! valid on every path.  No-op when neither knob is on (`p_surf` is the seed, untouched).
      type(ocean_surface_flux_t), intent(inout) :: sf
      integer :: nx, ny
      if (.not. (sf%ice_load .or. sf%atm_load)) return
      nx = size(sf%p_surf, 1)
      ny = size(sf%p_surf, 2)
      if (sf%atm_load) then
         call ocean_surface_flux_p_surf_copy_impl(nx, ny, sf%p_surf_atm, sf%p_surf)
      else
         call ocean_surface_flux_p_surf_const_impl(nx, ny, sf%p_surf_seed, sf%p_surf)
      end if
      if (sf%ice_load) then
         if (allocated(sf%p_ice_cap)) then
            call ocean_surface_flux_p_surf_add_capped_impl(nx, ny, sf%p_ice_load, sf%p_ice_cap, sf%p_surf)
         else
            call ocean_surface_flux_p_surf_add_impl(nx, ny, sf%p_ice_load, sf%p_surf)
         end if
      end if
   end subroutine ocean_surface_flux_assemble_p_surf

   subroutine ocean_surface_flux_set_ice_ground(sf, h_ref, rho0, g, h_min)
      !! `[ocean.psurf] ice_load_min_column = h_min > 0` (grounded ice): build and map the static cap
      !! `p_ice_cap = rho0 g max(h_ref - h_min, 0)` [Pa] over the full array (the reference depth's
      !! ghosts are valid, so the cap is decomposition-independent).  Host, once, after the slot is
      !! mapped; `h_ref` is a host array.  Re-entry replaces the cap.
      type(ocean_surface_flux_t), intent(inout) :: sf
      real(wp), intent(in) :: h_ref(:, :)  ! assumed-shape-ok: setup-time host loop, once per run
      real(wp), intent(in) :: rho0, g, h_min

      if (allocated(sf%p_ice_cap)) then
         !$acc exit data delete(sf%p_ice_cap)
         deallocate (sf%p_ice_cap)
      end if
      allocate (sf%p_ice_cap(size(h_ref, 1), size(h_ref, 2)))
      sf%p_ice_cap = rho0*g*max(h_ref - h_min, 0.0_wp)
      !$acc enter data copyin(sf%p_ice_cap)
   end subroutine ocean_surface_flux_set_ice_ground

   subroutine ocean_surface_flux_ice_load_floating(sf, p_float)
      !! The part of the carried ice load the water floats: `min(p_ice_load, p_ice_cap)` under the
      !! grounded-ice cap, else `p_ice_load` [Pa], full array, on the device.  Read by the cold-start
      !! balance (`ice_load_balance_ic`).
      type(ocean_surface_flux_t), intent(in) :: sf
      real(wp), intent(inout) :: p_float(:, :)  ! assumed-shape-ok: setup-time, once per run
      integer :: nx, ny

      nx = size(sf%p_ice_load, 1)
      ny = size(sf%p_ice_load, 2)
      if (allocated(sf%p_ice_cap)) then
         call ocean_surface_flux_p_float_impl(nx, ny, sf%p_ice_load, sf%p_ice_cap, p_float)
      else
         call ocean_surface_flux_p_float_impl(nx, ny, sf%p_ice_load, sf%p_ice_load, p_float)
      end if
   end subroutine ocean_surface_flux_ice_load_floating

   pure subroutine ocean_surface_flux_p_float_impl(nx, ny, p_ice, p_cap, p_float)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_ice(nx, ny), p_cap(nx, ny)
      real(wp), intent(inout) :: p_float(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_float(i, j) = min(p_ice(i, j), p_cap(i, j))
      end do
   end subroutine ocean_surface_flux_p_float_impl

   pure subroutine ocean_surface_flux_p_surf_add_capped_impl(nx, ny, p_ice, p_cap, p_surf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_ice(nx, ny), p_cap(nx, ny)
      real(wp), intent(inout) :: p_surf(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_surf(i, j) = p_surf(i, j) + min(p_ice(i, j), p_cap(i, j))
      end do
   end subroutine ocean_surface_flux_p_surf_add_capped_impl

   pure subroutine ocean_surface_flux_p_surf_copy_impl(nx, ny, p_atm, p_surf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_atm(nx, ny)
      real(wp), intent(inout) :: p_surf(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_surf(i, j) = p_atm(i, j)
      end do
   end subroutine ocean_surface_flux_p_surf_copy_impl

   pure subroutine ocean_surface_flux_p_surf_const_impl(nx, ny, p0, p_surf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p0
      real(wp), intent(inout) :: p_surf(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_surf(i, j) = p0
      end do
   end subroutine ocean_surface_flux_p_surf_const_impl

   pure subroutine ocean_surface_flux_p_surf_add_impl(nx, ny, p_ice, p_surf)
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: p_ice(nx, ny)
      real(wp), intent(inout) :: p_surf(nx, ny)
      integer :: i, j
      do concurrent(j=1:ny, i=1:nx)
         p_surf(i, j) = p_surf(i, j) + p_ice(i, j)
      end do
   end subroutine ocean_surface_flux_p_surf_add_impl

   pure subroutine ocean_surface_flux_ice_load_impl(nx, ny, is, ie, js, je, g_rho_ice, g_rho_snow, vice, vsno, p_ice)
      !! `p_ice = g*rho_ice*vice + g*rho_snow*vsno` over the owned cells (full overwrite).
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: g_rho_ice, g_rho_snow
      real(wp), intent(in) :: vice(nx, ny), vsno(nx, ny)
      real(wp), intent(inout) :: p_ice(nx, ny)
      integer :: i, j
      do concurrent(j=js:je, i=is:ie)
         p_ice(i, j) = g_rho_ice*vice(i, j) + g_rho_snow*vsno(i, j)
      end do
   end subroutine ocean_surface_flux_ice_load_impl

   pure subroutine ocean_surface_flux_ice_mass_impl(nx, ny, ncat, is, ie, js, je, rho_ice, rho_snow, vicen, &
                                                    vsnon, mass)
      !! `mass = rho_ice*sum_n vicen + rho_snow*sum_n vsnon` over the owned cells (kg/m2).
      integer, intent(in) :: nx, ny, ncat, is, ie, js, je
      real(wp), intent(in) :: rho_ice, rho_snow
      real(wp), intent(in) :: vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: mass(nx, ny)
      integer :: i, j, n
      real(wp) :: vi, vs
      do concurrent(j=js:je, i=is:ie) local(n, vi, vs)
         vi = 0.0_wp
         vs = 0.0_wp
         do n = 1, ncat
            vi = vi + vicen(i, j, n)
            vs = vs + vsnon(i, j, n)
         end do
         mass(i, j) = rho_ice*vi + rho_snow*vs
      end do
   end subroutine ocean_surface_flux_ice_mass_impl

   pure subroutine ocean_surface_flux_ice_drift_impl(nx, ny, ncat, is, ie, js, je, rho_ice, rho_snow, g, vicen, &
                                                     vsnon, mass_pre, p_ice)
      !! `p_ice += g*(m_after - mass_pre)` over the owned cells, `m_after` summed as in
      !! `ocean_surface_flux_ice_mass_impl` (same order, so an untouched cell adds exactly 0).
      integer, intent(in) :: nx, ny, ncat, is, ie, js, je
      real(wp), intent(in) :: rho_ice, rho_snow, g
      real(wp), intent(in) :: vicen(nx, ny, ncat), vsnon(nx, ny, ncat), mass_pre(nx, ny)
      real(wp), intent(inout) :: p_ice(nx, ny)
      integer :: i, j, n
      real(wp) :: vi, vs
      do concurrent(j=js:je, i=is:ie) local(n, vi, vs)
         vi = 0.0_wp
         vs = 0.0_wp
         do n = 1, ncat
            vi = vi + vicen(i, j, n)
            vs = vs + vsnon(i, j, n)
         end do
         p_ice(i, j) = p_ice(i, j) + g*((rho_ice*vi + rho_snow*vs) - mass_pre(i, j))
      end do
   end subroutine ocean_surface_flux_ice_drift_impl

   pure function parse_surface_freshwater(name) result(code)
      !! Translate a `[ocean.forcing] freshwater` string into a
      !! `SURF_FW_*` code.  The accepted set is EXACTLY the `nml_enum` list of
      !! `register_ocean_forcing` (`none`, `virtual`, `mass`) -- no aliases; the two
      !! lists move together.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("none")
         code = SURF_FW_NONE
      case ("virtual")
         code = SURF_FW_VIRTUAL
      case ("mass")
         code = SURF_FW_MASS
      case default
         code = SURF_FW_INVALID
      end select
   end function parse_surface_freshwater

   pure function parse_runoff_under_shelf(name) result(code)
      !! Translate a `[ocean.forcing] runoff_under_shelf` string into a `ROF_SHELF_*` code.  The
      !! accepted set is EXACTLY the `nml_enum` list of `register_ocean_forcing`.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("conserve")
         code = ROF_SHELF_CONSERVE
      case ("mom6")
         code = ROF_SHELF_MOM6
      case default
         code = ROF_SHELF_INVALID
      end select
   end function parse_runoff_under_shelf

   subroutine ocean_surfflux_set_runoff_under_shelf(this, code)
      !! Latch `[ocean.forcing] runoff_under_shelf` (a `ROF_SHELF_*` code) as the share of
      !! `q_fus_rof` a covered cell keeps.  Host only.  Read by the cover form of the assembler
      !! alone, so it changes nothing without an ice-shelf cavity.
      class(ocean_surface_flux_t), intent(inout) :: this
      integer, intent(in) :: code
      this%rof_shelf_latent = merge(0.0_wp, 1.0_wp, code == ROF_SHELF_MOM6)
   end subroutine ocean_surfflux_set_runoff_under_shelf

   subroutine ocean_surfflux_set_freshwater(this, code, evap_cfl_limit)
      !! Latch `[ocean.forcing] freshwater` (a `SURF_FW_*` code).  Host
      !! only.  `SURF_FW_VIRTUAL` sets `fw_virtual` and `has_salt` (the
      !! apply kernel's early-return guard: with it unset, a run whose only
      !! salt source is `salt_fw` would never deposit it); `SURF_FW_MASS` sets
      !! `fw_mass`, `has_salt` and the evaporation pass-down limit
      !! (`evap_cfl_limit`, default 0.8).  Call AFTER `set_surface_flux_const`,
      !! which resets `has_salt` from the scalar.  `SURF_FW_NONE` leaves
      !! everything untouched (bit-identical).  The mode needs the component
      !! set; `validate_config` and `engine_setup` refuse it without.
      class(ocean_surface_flux_t), intent(inout) :: this
      integer, intent(in) :: code
      real(wp), intent(in), optional :: evap_cfl_limit
      if (code == SURF_FW_VIRTUAL) then
         this%fw_virtual = .true.
         this%fw_mode = SURF_FW_VIRTUAL
         this%has_salt = .true.
      else if (code == SURF_FW_MASS) then
         this%fw_mass = .true.
         this%fw_mode = SURF_FW_MASS
         this%has_salt = .true.
         if (present(evap_cfl_limit)) this%fw_evap_cfl_limit = evap_cfl_limit
      end if
   end subroutine ocean_surfflux_set_freshwater

   pure subroutine ocean_surface_flux_fw_virtual_step(grid, sf, ms, active, cover_frac)
      !! **The one writer of `salt_fw`** (virtual fresh-water salt flux, `freshwater = "virtual"` or
      !! `"mass"`). Full overwrite of the owned cells before `ocean_surface_flux_assemble` each
      !! thermo step; seam ghosts not exchanged.  `F` is masked by an ice shelf, all but the runoff.
      !!   F       = lprec + fprec + evap + lrunoff + frunoff  (kg m-2 s-1, into the ocean)
      !!   salt_fw = -wet * S_surf * F  (`S_surf`: first LIVE layer at or below `k_top`)
      !! Dilution of a fixed-volume surface layer by `F` gives `dS/dt = -S*F/(rho0*h)` to first
      !! order (Griffies et al. 2001; Huang 1993). Excluded under `"virtual"`: `vprec` (owed to its
      !! own consumer), `seaice_melt` (already in `salt_ice`) and every cavity term; `"mass"` adds
      !! `seaice_melt` and `vprec`. No limiter: a thin first live layer under large `F` can go
      !! negative.
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(in) :: ms
      logical, intent(in), optional :: active
         !! Thermo-cadence gate (present-and-false => early return), the
         !! `ocean_surface_flux_assemble` convention.
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! Ice-shelf cover fraction (`metrics%cover_frac`), the same one the assembler gets: it adds
         !! `salt_fw` as it stands.  Absent or the `(1,1)` placeholder: the unmasked kernel.
      ! assumed-shape-ok: thermo-cadence shim, forwarded to an
      ! explicit-shape `_impl` before the device loop.

      integer :: nx, ny, nz, idx_S, ng

      if (.not. (sf%fw_virtual .or. sf%fw_mass)) return
      if (.not. sf%use_components) return
      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. allocated(ms%tracers)) return
      idx_S = ms%idx_salinity
      if (idx_S <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      ng = grid%nghost
      if (present(cover_frac)) then
         if (size(cover_frac, 1) == nx .and. size(cover_frac, 2) == ny) then
            call ocean_surfflux_fw_virtual_cover_impl( &
               sf%salt_fw, sf%lprec, sf%fprec, sf%evap, sf%lrunoff, sf%frunoff, &
               sf%seaice_melt, sf%vprec, sf%fw_mass, ms%tracers(idx_S)%c, &
               ms%h_layer, ms%wet_mask, cover_frac, ms%k_top, &
               ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, nz, nx, ny)
            return
         end if
      end if
      call ocean_surfflux_fw_virtual_impl(sf%salt_fw, sf%lprec, sf%fprec, sf%evap, &
                                          sf%lrunoff, sf%frunoff, sf%seaice_melt, sf%vprec, &
                                          sf%fw_mass, ms%tracers(idx_S)%c, &
                                          ms%h_layer, ms%wet_mask, ms%k_top, &
                                          ng + 1, ng + grid%nx_phys, ng + 1, ng + grid%ny_phys, &
                                          nz, nx, ny)
   end subroutine ocean_surface_flux_fw_virtual_step

   pure subroutine ocean_surfflux_fw_virtual_impl(salt_fw, lprec, fprec, evap, lrunoff, frunoff, &
                                                  seaice_melt, vprec, fw_mass, &
                                                  c_S, h_layer, wet_mask, k_top, &
                                                  is, ie, js, je, nz, nx, ny)
      !! Flat `do concurrent` kernel of `ocean_surface_flux_fw_virtual_step`:
      !! `salt_fw = -wet*S_top*(lprec + fprec + evap + lrunoff + frunoff)` on
      !! the owned cells (explicit-shape dummies, dims first).  Under
      !! `fw_mass` (by value) `F` also carries `seaice_melt + vprec`, the same
      !! terms and order the assembler puts into `fw_net`.
      integer, intent(in)    :: nz, nx, ny, is, ie, js, je
      real(wp), intent(inout) :: salt_fw(nx, ny)
      real(wp), intent(in)    :: lprec(nx, ny), fprec(nx, ny), evap(nx, ny)
      real(wp), intent(in)    :: lrunoff(nx, ny), frunoff(nx, ny)
      real(wp), intent(in)    :: seaice_melt(nx, ny), vprec(nx, ny)
      logical, intent(in)    :: fw_mass
      real(wp), intent(in)    :: c_S(nx, ny, nz), h_layer(nx, ny, nz), wet_mask(nx, ny)
      integer, intent(in)    :: k_top(nx, ny)
      integer :: i, j, kt
      real(wp) :: fw

      do concurrent(j=js:je, i=is:ie) local(kt, fw)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         fw = lprec(i, j) + fprec(i, j) + evap(i, j) + lrunoff(i, j) + frunoff(i, j)
         if (fw_mass) fw = fw + (seaice_melt(i, j) + vprec(i, j))
         salt_fw(i, j) = -wet_mask(i, j)*c_S(i, j, kt)*fw
      end do
   end subroutine ocean_surfflux_fw_virtual_impl

   pure subroutine ocean_surfflux_fw_virtual_cover_impl(salt_fw, lprec, fprec, evap, lrunoff, &
                                                        frunoff, seaice_melt, vprec, fw_mass, &
                                                        c_S, h_layer, wet_mask, cover_frac, k_top, &
                                                        is, ie, js, je, nz, nx, ny)
      !! Ice-shelf-cover twin of `ocean_surfflux_fw_virtual_impl`: every term of `F` but the runoff
      !! is scaled by `1 - cover_frac`.  Same terms and order, so an uncovered cell is bit-identical.
      integer, intent(in)    :: nz, nx, ny, is, ie, js, je
      real(wp), intent(inout) :: salt_fw(nx, ny)
      real(wp), intent(in)    :: lprec(nx, ny), fprec(nx, ny), evap(nx, ny)
      real(wp), intent(in)    :: lrunoff(nx, ny), frunoff(nx, ny)
      real(wp), intent(in)    :: seaice_melt(nx, ny), vprec(nx, ny)
      logical, intent(in)    :: fw_mass
      real(wp), intent(in)    :: c_S(nx, ny, nz), h_layer(nx, ny, nz), wet_mask(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      integer, intent(in)    :: k_top(nx, ny)
      integer :: i, j, kt
      real(wp) :: fw, open_f

      do concurrent(j=js:je, i=is:ie) local(kt, fw, open_f)
         open_f = 1.0_wp - cover_frac(i, j)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         fw = open_f*(lprec(i, j) + fprec(i, j) + evap(i, j)) + lrunoff(i, j) + frunoff(i, j)
         if (fw_mass) fw = fw + open_f*(seaice_melt(i, j) + vprec(i, j))
         salt_fw(i, j) = -wet_mask(i, j)*c_S(i, j, kt)*fw
      end do
   end subroutine ocean_surfflux_fw_virtual_cover_impl

   pure subroutine ocean_surface_flux_assemble(grid, sf, ms, active, cover_frac)
      !! **The single gate** that derives `Q_heat`/`Q_salt` from the component set (analogue of
      !! `vmix_assemble`). No-op unless `sf%use_components`; with components off nothing is touched.
      !!
      !! Under `fw_virtual` the mass enthalpy is `massin = heat_content_{vprec,seaice_melt}`,
      !! `massout = 0`: mass entering at SST leaves SST unchanged (`cp*SST*(P-E)` would warm the
      !! surface). Under `"mass"` both mass-enthalpy terms are zero and `fw_net`, `Q_salt_tracer`
      !! are also written.
      !!
      !! Outputs are multiplied by `ms%wet_mask` (halo entry in `docs/codebase/GOTCHAS.md`).
      !! `has_heat`/`has_salt` are NOT set here: the filler sets them (see the module docstring).
      type(hgrid_t), intent(in) :: grid
      type(ocean_surface_flux_t), intent(inout) :: sf
      type(multilayer_state_t), intent(in) :: ms
      logical, intent(in), optional :: active
         !! Optional thermo-cadence gate.  Present-and-false ⇒ early
         !! return; absent ⇒ kernel runs (matches
         !! `ocean_surface_flux_apply_tracers`'s convention).
      real(wp), intent(in), optional :: cover_frac(:, :)
         !! Optional ice-shelf cover fraction (`metrics%cover_frac`, v1 binary). Present ⇒ every
         !! ATMOSPHERIC term (`Q_heat_const`, `q_sw`, `q_lw`, `q_lat`, `q_sens`, `q_fus`,
         !! `heat_added`, both mass-enthalpy terms, `Q_salt_const`, `salt_flux`) is
         !! scaled by `1 - cover_frac`; the cavity's `heat_cavity`/`salt_cavity` pass unmasked. The
         !! one place those groups are still distinguishable. Runoff passes too, in full and at its
         !! layer's temperature (nothing writes its `heat_content_*`), `q_fus_rof` times
         !! `rof_shelf_latent` where covered. `salt_fw` is added as it stands (masked where formed).
         !! Absent ⇒ the original kernel, byte-identical.
      ! assumed-shape-ok: thermo-cadence shim, forwarded to an
      ! explicit-shape `_impl` before the device loop.

      integer :: nx, ny, nz, idx_T
      logical :: masked

      if (.not. sf%use_components) return
      if (present(active)) then
         if (.not. active) return
      end if
      if (.not. allocated(ms%tracers)) return
      idx_T = ms%idx_temperature
      if (idx_T <= 0) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml

      ! The sums (wet-masked; atmospheric terms scaled by 1 - cover_frac when masked):
      !   Q_heat = Q_heat_const + (q_sw + sw_ice) + q_lw + q_lat + q_sens + q_fus + q_fus_rof
      !          + (heat_added + heat_ice) + heat_cavity + heat_content_massin + heat_content_massout
      !   heat_content_massin  = sum of heat_content_{lprec,fprec,vprec,lrunoff,frunoff,seaice_melt}
      !   heat_content_massout = SEAWATER_CP * T_sst * evap
      !   Q_salt = Q_salt_const + (salt_flux + salt_ice) + salt_fw + salt_cavity
      ! Under "mass" also:
      !   fw_net        = wet * ((lprec + fprec + evap + lrunoff + frunoff) + (seaice_melt + vprec))
      !   Q_salt_tracer = wet * (Q_salt_const + (salt_flux + salt_ice) + salt_cavity)
      masked = .false.
      if (present(cover_frac)) then
         masked = (size(cover_frac, 1) == nx .and. size(cover_frac, 2) == ny)
      end if
      if (masked) then
         call ocean_surfflux_assemble_cover_impl( &
            sf%heat_content_massin, sf%heat_content_massout, sf%Q_heat, sf%Q_salt, &
            sf%q_sw, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, sf%heat_added, sf%heat_cavity, &
            sf%sw_ice, sf%heat_ice, sf%salt_ice, &
            sf%heat_content_lprec, sf%heat_content_fprec, sf%heat_content_vprec, &
            sf%heat_content_lrunoff, sf%heat_content_frunoff, sf%heat_content_seaice_melt, &
            sf%evap, sf%salt_flux, sf%salt_fw, sf%salt_cavity, &
            sf%lprec, sf%fprec, sf%lrunoff, sf%frunoff, sf%seaice_melt, sf%vprec, &
            sf%fw_net, sf%Q_salt_tracer, &
            ms%tracers(idx_T)%c, ms%h_layer, ms%wet_mask, cover_frac, &
            sf%Q_heat_const, sf%Q_salt_const, sf%cp, sf%rof_shelf_latent, &
            sf%fw_mode, ms%k_top, nz, nx, ny)
         sf%q_assembled = 1.0_wp
         return
      end if

      call ocean_surfflux_assemble_impl( &
         sf%heat_content_massin, sf%heat_content_massout, sf%Q_heat, sf%Q_salt, &
         sf%q_sw, sf%q_lw, sf%q_lat, sf%q_sens, sf%q_fus, sf%q_fus_rof, sf%heat_added, sf%heat_cavity, &
         sf%sw_ice, sf%heat_ice, sf%salt_ice, &
         sf%heat_content_lprec, sf%heat_content_fprec, sf%heat_content_vprec, &
         sf%heat_content_lrunoff, sf%heat_content_frunoff, sf%heat_content_seaice_melt, &
         sf%evap, sf%salt_flux, sf%salt_fw, sf%salt_cavity, &
         sf%lprec, sf%fprec, sf%lrunoff, sf%frunoff, sf%seaice_melt, sf%vprec, &
         sf%fw_net, sf%Q_salt_tracer, &
         ms%tracers(idx_T)%c, ms%h_layer, ms%wet_mask, &
         sf%Q_heat_const, sf%Q_salt_const, sf%cp, sf%fw_mode, ms%k_top, nz, nx, ny)
      sf%q_assembled = 1.0_wp
   end subroutine ocean_surface_flux_assemble

   pure subroutine ocean_surfflux_assemble_impl(heat_content_massin, heat_content_massout, &
                                                Q_heat, Q_salt, &
                                                q_sw, q_lw, q_lat, q_sens, q_fus, q_fus_rof, heat_added, &
                                                heat_cavity, sw_ice, heat_ice, salt_ice, &
                                                heat_content_lprec, heat_content_fprec, &
                                                heat_content_vprec, heat_content_lrunoff, &
                                                heat_content_frunoff, heat_content_seaice_melt, &
                                                evap, salt_flux, salt_fw, salt_cavity, &
                                                lprec, fprec, lrunoff, frunoff, seaice_melt, vprec, &
                                                fw_net, Q_salt_tracer, &
                                                c_T, h_layer, wet_mask, &
                                                Q_heat_const, Q_salt_const, cp, fw_mode, k_top, &
                                                nz, nx, ny)
      !! Flat `do concurrent` kernel — explicit-shape dummies, integer
      !! dims declared first (decl-order, ifx #8586).  See
      !! `ocean_surface_flux_assemble` for the physics; this is the
      !! arithmetic verbatim.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: heat_content_massin(nx, ny), heat_content_massout(nx, ny)
      real(wp), intent(inout) :: Q_heat(nx, ny), Q_salt(nx, ny)
      real(wp), intent(in)    :: q_sw(nx, ny), q_lw(nx, ny), q_lat(nx, ny), q_sens(nx, ny)
      real(wp), intent(in)    :: q_fus(nx, ny), q_fus_rof(nx, ny)
      real(wp), intent(in)    :: heat_added(nx, ny), heat_cavity(nx, ny)
      real(wp), intent(in)    :: sw_ice(nx, ny), heat_ice(nx, ny), salt_ice(nx, ny)
      real(wp), intent(in)    :: heat_content_lprec(nx, ny), heat_content_fprec(nx, ny)
      real(wp), intent(in)    :: heat_content_vprec(nx, ny), heat_content_lrunoff(nx, ny)
      real(wp), intent(in)    :: heat_content_frunoff(nx, ny), heat_content_seaice_melt(nx, ny)
      real(wp), intent(in)    :: evap(nx, ny), salt_flux(nx, ny), salt_fw(nx, ny), salt_cavity(nx, ny)
      real(wp), intent(in)    :: lprec(nx, ny), fprec(nx, ny), lrunoff(nx, ny), frunoff(nx, ny)
      real(wp), intent(in)    :: seaice_melt(nx, ny), vprec(nx, ny)
      real(wp), intent(inout) :: fw_net(nx, ny), Q_salt_tracer(nx, ny)
         !! `freshwater = "mass"` outputs; written only under `fw_mode == SURF_FW_MASS`.
      real(wp), intent(in)    :: c_T(nx, ny, nz), h_layer(nx, ny, nz), wet_mask(nx, ny)
      real(wp), intent(in)    :: Q_heat_const, Q_salt_const, cp
      integer, intent(in)    :: fw_mode
         !! `sf%fw_mode`, by value: `SURF_FW_NONE` (legacy sums), `SURF_FW_VIRTUAL`
         !! (virtual-salt form) or `SURF_FW_MASS` (virtual salt for `B_0`, real
         !! volume for the tracers).
      integer, intent(in)    :: k_top(nx, ny)
         !! `ms%k_top`; SST is read at the first LIVE layer at or below it.
      integer :: i, j, kt
      real(wp) :: sst, massin, massout

      do concurrent(j=1:ny, i=1:nx) local(sst, massin, massout, kt)
         massin = heat_content_lprec(i, j) + heat_content_fprec(i, j) &
                  + heat_content_vprec(i, j) + heat_content_lrunoff(i, j) &
                  + heat_content_frunoff(i, j) + heat_content_seaice_melt(i, j)
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         sst = c_T(i, j, kt)
         massout = cp*sst*evap(i, j)
         if (fw_mode == SURF_FW_VIRTUAL) then
            massin = heat_content_vprec(i, j) + heat_content_seaice_melt(i, j)
            massout = 0.0_wp
         else if (fw_mode == SURF_FW_MASS) then
            ! Real mass: every mass flux enters at the temperature of the layer
            ! it touches, so its enthalpy is booked by the mass step (the layer's
            ! own `T`), not through `Q_heat`.
            massin = 0.0_wp
            massout = 0.0_wp
         end if
         heat_content_massin(i, j) = wet_mask(i, j)*massin
         heat_content_massout(i, j) = wet_mask(i, j)*massout
         Q_heat(i, j) = wet_mask(i, j)* &
                        (Q_heat_const + (q_sw(i, j) + sw_ice(i, j)) + q_lw(i, j) + &
                         q_lat(i, j) + q_sens(i, j) + q_fus(i, j) + q_fus_rof(i, j) + &
                         (heat_added(i, j) + heat_ice(i, j)) + heat_cavity(i, j) + &
                         massin + massout)
         if (fw_mode == SURF_FW_MASS) then
            ! The tracer deposit reads the salt flux WITHOUT the virtual
            ! fresh-water term (the real volume dilutes); `Q_salt` keeps it for B_0.
            fw_net(i, j) = wet_mask(i, j)*((lprec(i, j) + fprec(i, j) + evap(i, j) &
                                            + lrunoff(i, j) + frunoff(i, j)) &
                                           + (seaice_melt(i, j) + vprec(i, j)))
            Q_salt_tracer(i, j) = wet_mask(i, j)*(Q_salt_const + &
                                                  (salt_flux(i, j) + salt_ice(i, j)) + &
                                                  salt_cavity(i, j))
         end if
         if (fw_mode /= SURF_FW_NONE) then
            Q_salt(i, j) = wet_mask(i, j)*(Q_salt_const + &
                                           (salt_flux(i, j) + salt_ice(i, j)) + &
                                           salt_fw(i, j) + salt_cavity(i, j))
         else
            Q_salt(i, j) = wet_mask(i, j)*(Q_salt_const + &
                                           (salt_flux(i, j) + salt_ice(i, j)) + &
                                           salt_cavity(i, j))
         end if
      end do
   end subroutine ocean_surfflux_assemble_impl

   pure subroutine ocean_surfflux_assemble_cover_impl(heat_content_massin, &
                                                      heat_content_massout, &
                                                      Q_heat, Q_salt, &
                                                      q_sw, q_lw, q_lat, q_sens, q_fus, q_fus_rof, heat_added, &
                                                      heat_cavity, sw_ice, heat_ice, salt_ice, &
                                                      heat_content_lprec, heat_content_fprec, &
                                                      heat_content_vprec, heat_content_lrunoff, &
                                                      heat_content_frunoff, heat_content_seaice_melt, &
                                                      evap, salt_flux, salt_fw, salt_cavity, &
                                                      lprec, fprec, lrunoff, frunoff, seaice_melt, vprec, &
                                                      fw_net, Q_salt_tracer, &
                                                      c_T, h_layer, wet_mask, cover_frac, &
                                                      Q_heat_const, Q_salt_const, cp, rof_lat, &
                                                      fw_mode, k_top, nz, nx, ny)
      !! Ice-shelf-cover twin of `ocean_surfflux_assemble_impl`: `open_f = 1 - cover_frac`
      !! multiplies the ATMOSPHERIC group, NOT the cavity group and NOT the runoff group.
      !! UNmasked: `heat_cavity`, `salt_cavity`, `lrunoff`, `frunoff` and their `heat_content_*`
      !! (zero: no writer), and `salt_fw` (masked by its own writer). `q_fus_rof` is in full
      !! where open and times `rof_lat` where covered. The covered share of the runoff terms is added
      !! after the `open_f` sums: zero on an open cell, whose result keeps the same bits.
      !! The `heat_content_mass*` outputs carry the factor too, so the ledger adds up next to a
      !! masked `Q_heat`. Separate `_impl`, so the cover-off path is byte-identical.
      integer, intent(in)    :: nz, nx, ny
      real(wp), intent(inout) :: heat_content_massin(nx, ny), heat_content_massout(nx, ny)
      real(wp), intent(inout) :: Q_heat(nx, ny), Q_salt(nx, ny)
      real(wp), intent(in)    :: q_sw(nx, ny), q_lw(nx, ny), q_lat(nx, ny), q_sens(nx, ny)
      real(wp), intent(in)    :: q_fus(nx, ny), q_fus_rof(nx, ny)
      real(wp), intent(in)    :: heat_added(nx, ny), heat_cavity(nx, ny)
      real(wp), intent(in)    :: sw_ice(nx, ny), heat_ice(nx, ny), salt_ice(nx, ny)
      real(wp), intent(in)    :: heat_content_lprec(nx, ny), heat_content_fprec(nx, ny)
      real(wp), intent(in)    :: heat_content_vprec(nx, ny), heat_content_lrunoff(nx, ny)
      real(wp), intent(in)    :: heat_content_frunoff(nx, ny), heat_content_seaice_melt(nx, ny)
      real(wp), intent(in)    :: evap(nx, ny), salt_flux(nx, ny), salt_fw(nx, ny), salt_cavity(nx, ny)
      real(wp), intent(in)    :: lprec(nx, ny), fprec(nx, ny), lrunoff(nx, ny), frunoff(nx, ny)
      real(wp), intent(in)    :: seaice_melt(nx, ny), vprec(nx, ny)
      real(wp), intent(inout) :: fw_net(nx, ny), Q_salt_tracer(nx, ny)
         !! `freshwater = "mass"` outputs; written only under `fw_mode == SURF_FW_MASS`.
      real(wp), intent(in)    :: c_T(nx, ny, nz), h_layer(nx, ny, nz), wet_mask(nx, ny)
      real(wp), intent(in)    :: cover_frac(nx, ny)
      real(wp), intent(in)    :: Q_heat_const, Q_salt_const, cp
      real(wp), intent(in)    :: rof_lat
         !! `sf%rof_shelf_latent`: share of `q_fus_rof` a covered cell keeps.
      integer, intent(in)    :: fw_mode
         !! `sf%fw_mode`, by value: `SURF_FW_NONE` (legacy sums), `SURF_FW_VIRTUAL`
         !! (virtual-salt form) or `SURF_FW_MASS` (virtual salt for `B_0`, real
         !! volume for the tracers).
      integer, intent(in)    :: k_top(nx, ny)
         !! `ms%k_top`; SST is read at the first LIVE layer at or below it.
      integer :: i, j, kt
      real(wp) :: sst, massin, massout, open_f

      do concurrent(j=1:ny, i=1:nx) local(sst, massin, massout, open_f, kt)
         open_f = 1.0_wp - cover_frac(i, j)
         massin = open_f*(heat_content_lprec(i, j) + heat_content_fprec(i, j) &
                          + heat_content_vprec(i, j) + heat_content_lrunoff(i, j) &
                          + heat_content_frunoff(i, j) + heat_content_seaice_melt(i, j)) &
                  + cover_frac(i, j)*(heat_content_lrunoff(i, j) + heat_content_frunoff(i, j))
         ! same caller-supplied `h_min` floor — the SST carrying the
         ! evaporative heat content must stay a temperature.
         kt = rdb_vl_first_live(nx, ny, nz, h_layer, i, j, k_top(i, j))
         sst = c_T(i, j, kt)
         massout = open_f*cp*sst*evap(i, j)
         if (fw_mode == SURF_FW_VIRTUAL) then
            massin = open_f*(heat_content_vprec(i, j) + heat_content_seaice_melt(i, j))
            massout = 0.0_wp
         else if (fw_mode == SURF_FW_MASS) then
            massin = 0.0_wp
            massout = 0.0_wp
         end if
         heat_content_massin(i, j) = wet_mask(i, j)*massin
         heat_content_massout(i, j) = wet_mask(i, j)*massout
         Q_heat(i, j) = wet_mask(i, j)* &
                        (open_f*(Q_heat_const + (q_sw(i, j) + sw_ice(i, j)) + q_lw(i, j) + &
                                 q_lat(i, j) + q_sens(i, j) + q_fus(i, j) + q_fus_rof(i, j) + &
                                 (heat_added(i, j) + heat_ice(i, j))) + &
                         cover_frac(i, j)*rof_lat*q_fus_rof(i, j) + &
                         heat_cavity(i, j) + massin + massout)
         if (fw_mode == SURF_FW_MASS) then
            fw_net(i, j) = wet_mask(i, j)*(open_f*((lprec(i, j) + fprec(i, j) + evap(i, j) &
                                                    + lrunoff(i, j) + frunoff(i, j)) &
                                                   + (seaice_melt(i, j) + vprec(i, j))) &
                                           + cover_frac(i, j)*(lrunoff(i, j) + frunoff(i, j)))
            Q_salt_tracer(i, j) = wet_mask(i, j)*(open_f*(Q_salt_const + &
                                                          (salt_flux(i, j) + salt_ice(i, j))) + &
                                                  salt_cavity(i, j))
         end if
         if (fw_mode /= SURF_FW_NONE) then
            Q_salt(i, j) = wet_mask(i, j)*(open_f*(Q_salt_const + &
                                                   (salt_flux(i, j) + salt_ice(i, j))) + &
                                           salt_fw(i, j) + salt_cavity(i, j))
         else
            Q_salt(i, j) = wet_mask(i, j)*(open_f*(Q_salt_const + &
                                                   (salt_flux(i, j) + salt_ice(i, j))) + &
                                           salt_cavity(i, j))
         end if
      end do
   end subroutine ocean_surfflux_assemble_cover_impl

#include "rdb_vanished_layer.inc"
#include "rdb_tracer_conc.inc"

#include "rdb_safe_math_core.inc"

#include "rdb_safe_math_pow.inc"

end module rdb_ocean_surface_flux
