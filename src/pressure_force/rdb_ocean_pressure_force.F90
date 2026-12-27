!! Ocean pressure-force kernel state + the layered hydrostatic PGF variants.
module rdb_ocean_pressure_force
   !! Carries scheme-variant flags + reusable workspace for the
   !! layered hydrostatic pressure-force kernels on C-grid face arrays:
   !! Montgomery potential, finite-volume (lite / Wright / MOM6) and the
   !! NK=2 reduced-gravity form.
   !!
   !! The FV variants integrate pressure per column from the surface
   !! (p=0) down to the bed,
   !!   p_edge(k)   = p_edge(k+1) + g * rho_layer(k) * h_layer(k)
   !!   p_centre(k) = 0.5 * (p_edge(k) + p_edge(k+1))
   !! and difference cell-centred pressure across each face *at constant z*
   !! (pressure difference + `g*rho_face*dz_centre` correction) for the
   !! acceleration `du/dt = -(1/rho0) * dp/dx`.
   !!
   !! The Montgomery variant instead builds the Boussinesq Montgomery
   !! potential `M = p/rho0 + (g*rho/rho0)*z` — which is CONSTANT within a
   !! layer of uniform density — by a vertical recursion, and takes ONE
   !! horizontal difference of `M`.  See the OPGF_VARIANT_* constants below.
   !!
   !! MONT, FV_LITE and FV_WRIGHT are measured from the FREE SURFACE (z = 0
   !! at the surface, negative below), so they carry no barotropic
   !! `-g*grad(eta)` term: the split-explicit barotropic substep owns that.
   !! FV_MOM6 (`pa(nz+1) = rho_ref*g*eta_geo`) and GPRIME (`-g_FS*grad(eta)`
   !! in the top layer) DO carry it; the split sheds exactly that term from
   !! the barotropic forcing (`pgf_free_surface_gravity`,
   !! `set_fast_forcing_eta_pf`) and keeps the rest of the depth mean.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, GRAVITY, H_VANISHED, H_DIV_EPS
   use rdb_eos, only: eos_wright_pgf_column_sweep_impl, eos_t, &
                      EOS_VARIANT_LINEAR, EOS_VARIANT_WRIGHT_97, &
                      EOS_VARIANT_ROQUET_SPV, EOS_VARIANT_ROQUET_RHO, &
                      TS_CONS_ABS, &
                      WRIGHT_A0, WRIGHT_A1, WRIGHT_A2, &
                      WRIGHT_B0, WRIGHT_B1, WRIGHT_B2, WRIGHT_B3, WRIGHT_B4, WRIGHT_B5, &
                      WRIGHT_C0, WRIGHT_C1, WRIGHT_C2, WRIGHT_C3, WRIGHT_C4, WRIGHT_C5, &
                      ROQ_V00, ROQ_V01, ROQ_V02, ROQ_V03, ROQ_V04, ROQ_V05, &
                      ROQ_CP0, ROQ_CT_SFAC, ROQ_R1_S0, ROQ_RDELTAS, ROQ_SR_FACTOR, &
                      SPV000, SPV001, SPV002, SPV003, SPV010, SPV011, SPV012, SPV013, &
                      SPV020, SPV021, SPV022, SPV030, SPV031, SPV040, SPV041, SPV050, &
                      SPV060, SPV100, SPV101, SPV102, SPV103, SPV110, SPV111, SPV112, &
                      SPV120, SPV121, SPV130, SPV131, SPV140, SPV150, SPV200, SPV201, &
                      SPV202, SPV210, SPV211, SPV220, SPV221, SPV230, SPV240, SPV300, &
                      SPV301, SPV310, SPV311, SPV320, SPV330, SPV400, SPV401, SPV410, &
                      SPV420, SPV500, SPV510, SPV600, &
                      ROQ_RHO_RDELTAS, ROQ_RHO_R00, ROQ_RHO_R01, ROQ_RHO_R02, ROQ_RHO_R03, &
                      ROQ_RHO_R04, ROQ_RHO_R05, &
                      RHO000, RHO001, RHO002, RHO003, RHO010, RHO011, RHO012, RHO013, &
                      RHO020, RHO021, RHO022, RHO030, RHO031, RHO040, RHO041, RHO050, &
                      RHO060, RHO100, RHO101, RHO102, RHO103, RHO110, RHO111, RHO112, &
                      RHO120, RHO121, RHO130, RHO131, RHO140, RHO150, RHO200, RHO201, &
                      RHO202, RHO210, RHO211, RHO220, RHO221, RHO230, RHO240, RHO300, &
                      RHO301, RHO310, RHO311, RHO320, RHO330, RHO400, RHO401, RHO410, &
                      RHO420, RHO500, RHO510, RHO600
   use rdb_field_pool, only: fld_pool, field_pool_reserve, field_pool_acquire, field_pool_release
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_ocean_metrics, only: ocean_metrics_t
   ! (The Roquet coefficient tables feed `rdb_roquet_spv.inc` + `rdb_roquet_rho.inc`,
   ! included in `contains` for module-local, inlinable copies of the SpV / in-situ
   ! density values.)
   use rdb_ocean_pgf_reconstruct, only: boole_dpa_intz_layer, boole_dpa_face, &
                                        PGF_RECON_PLM, PGF_RECON_PPM
   use rdb_scratch_3d, only: scratch_3d_buffer_t, &
                             scratch_3d_buffer_enter_data_impl, &
                             scratch_3d_buffer_exit_data_impl
   implicit none
   private

   integer, parameter :: PGF_POOL_NFIELDS = 10
      !! Fields the FV_MOM6 pressure gradient lays out in the shared field pool (offset table size).
   public :: ocean_pressure_force_t
   public :: ocean_pressure_force_compute
   public :: ocean_pressure_force_apply
   public :: parse_opgf_variant
   public :: gprime_nz_is_supported
   public :: nonoverlap_vanish_tol_for
   public :: wright_pcm_dpa_intz
   public :: wright_pcm_dpa_face
   public :: roquet_pcm_dpa_intz
   public :: roquet_pcm_dpa_face
   public :: roquet_rho_pcm_dpa_intz
   public :: roquet_rho_pcm_dpa_face
   public :: plm_edges_layer
   public :: ppm_edges_layer
   public :: boole_dpa_intz_layer_wright
   public :: boole_dpa_face_wright
   public :: roquet_recon_dpa_intz
   public :: roquet_recon_dpa_face
   public :: roquet_rho_recon_dpa_intz
   public :: roquet_rho_recon_dpa_face

   integer, parameter :: N_BOOLE = 5
      !! Sub-points of the in-layer Boole (5-point closed Newton-Cotes) rule;
      !! the same value as `rdb_ocean_pgf_reconstruct`'s.

   ! Pressure-force variant tags.
   integer, parameter, public :: OPGF_VARIANT_MONT = 1
      !! Boussinesq Montgomery-potential PGF: cheapest (no EOS calls on the path,
      !! no pressure stack). M = p/rho0 + rho_star*z with rho_star = g*rho_layer/rho0,
      !! so one horizontal difference of M is the PGF; M carries the geopotential.
      !! Built bottom-up by a vertical recursion seeded at the free surface (k=1 bed,
      !! k=nz surface; MOM6 runs it top-down). Per face:
      !!   PGF_x = -(M_R - M_L)*idxCu + (rho_star_R - rho_star_L)*z_eff*idxCu.
      !! The z_eff term is load-bearing: dropping it flips the sign of the PGF for a
      !! horizontal density contrast. Exact at rest over any bathymetry while the layer
      !! is present on both sides of a face; where an isopycnal layer grounds on one
      !! side, `skip_nonoverlap` gates that face.
   integer, parameter, public :: OPGF_VARIANT_FV_LITE = 2
      !! Finite-volume PGF with the z-position correction
      !!   PGF_x = -(1/rho_0) * [(p_R - p_L)/dx + g*rho_face*(z_R - z_L)/dx]
      !! that differences pressure *at constant z* rather than at constant
      !! layer index. Reduces to MONT for aligned columns; cancels the
      !! spurious bottom-current PGF when h_layer varies across columns.
      !! Reuses the layer-mean rho_layer from the EOS (no in-layer
      !! quadrature — use FV_WRIGHT for that).
   integer, parameter, public :: OPGF_VARIANT_GPRIME = 4
      !! Reduced-gravity / gprime PGF (reduced-gravity analogue).
      !! Per-layer acceleration
      !!   a_k = -g_FS · ∇η - Σ_{j>k} g'_j · ∇η_j_interface.
      !! NK = 2 only (asserted at init):
      !!   a_top = -g_FS · ∂η/∂x,                    η = h_1 + h_2 - b
      !!   a_bot = -g_FS · ∂η/∂x - g'_int · ∂e/∂x,     e = h_1 - b
      !! `pgf%gprime_gfs` is g_FS (m/s²), `pgf%gprime_gint` the single
      !! internal g'. No EOS, no Picard — densities fixed by GFS/GINT.
   integer, parameter, public :: OPGF_VARIANT_FV_WRIGHT = 3
      !! FV_LITE z-correction *plus* in-situ density along the
      !! integration path: each layer's centre density is re-evaluated by
      !! Wright at the pressure from a single Picard step (`ms%rho_layer`
      !! seeds the half-layer pressure). The pressure stack and `rho_face`
      !! both use the in-situ value, adding the compressibility piece
      !! FV_LITE misses; reduces to FV_LITE for incompressible water.
      !!
      !! Caller must have run `ocean_eos_compute` with
      !! `EOS_VARIANT_WRIGHT_97` first (the Picard seed is the nonlinear
      !! surface ρ, not a Boussinesq constant).
   integer, parameter, public :: OPGF_VARIANT_FV_MOM6 = 5
      !! Faithful layer-integrated FV-Bouss PGF (Boussinesq, per-layer `Rlay`
      !! density). Unlike FV_LITE (layer-centre pressure with a z-correction), it
      !! differences layer-integrated pressure over the face-averaged thickness:
      !!   PFu = [ (pa*h + intz_dpa)_L - (pa*h + intz_dpa)_R + (h_R - h_L)*intx_pa
      !!           - (e_bot_R - e_bot_L)*intx_dpa ] * (2*I_Rho0*IdxCu) / (h_L+h_R+h_neglect)
      !! `pa` is the anomaly stack relative to `rho_ref*g*z`. The thickness divisor
      !! self-regulates bed-layer force at thin shelf-break cells (FV_LITE+rho_init
      !! lacked this). `rho_ref` defaults to `rho0`. Our k=1 is bed; MOM6's is surface.

   type :: ocean_pressure_force_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.  Prefer this to
         !! `allocated(...)` — tracks GPU device attachment too.
      integer :: variant = OPGF_VARIANT_MONT
         !! Active pressure-force scheme variant.  MONT is the default
         !! here AND the `[ocean.pgf] form` default, so a state built
         !! straight from this type and one built through the config
         !! agree.  MONT is general-purpose: valid over variable
         !! bathymetry and every vcoord.
      logical :: use_eos_along_path = .false.
         !! Convenience flag — re-evaluate density at each integration
         !! sample rather than at layer centres.
      logical :: scratch_gated = .false.
          !! ALLOCATION GATE for the variant-specific scratch buffers. `.false.`
          !! (default): `init` allocates all 16 buffers whatever `variant` is, as direct
          !! `pgf%init` call sites (tests, benchmarks) rely on. `.true.`: `init` allocates
          !! only the buffers the active `variant` / `reconstruct_for_pressure` touch
          !! (up to 11 of 16 skipped). Latched with those before `init(grid)` by
          !! `ocean_state_init_from_config`. Safe because each gated-off buffer is
          !! unreachable on its path (`ocean_pressure_force_compute` returns per variant
          !! branch; `compute_pbce` `error stop`s unless FV_MOM6), and `enter_data` /
          !! `exit_data` / `bytes` key off `allocated`.
      real(wp) :: rho0 = 1035.0_wp
          !! BOUSSINESQ reference density (kg/m^3): the rho_0 that turns the pressure
          !! gradient into an acceleration, du/dt = -(1/rho_0) dp/dx. Read by every
          !! variant and by `compute_pbce`. Assigned from `[ocean.ic] rho_0` by
          !! `configure_ocean_pgf` (the single rho_0 of record); the literal is only the
          !! pre-configure default for direct `pgf%init` call sites, matching the
          !! `[ocean.ic] rho_0` default so both agree. Host scalar: no device update.

      ! ---- gprime / reduced-gravity knobs (OPGF_VARIANT_GPRIME) ----
      real(wp) :: gprime_gfs = 9.81_wp
         !! Free-surface reduced gravity (m/s²). Full physical g reduces to
         !! a standard free-surface model; reducing it slows the BT mode
         !! (wave speed `sqrt(gfs · H)`) for a slower BT CFL.
      real(wp) :: gprime_gint = 0.0098_wp
         !! Internal reduced gravity (m/s²) at the single layer-1/layer-2
         !! interface. Only used by `OPGF_VARIANT_GPRIME`.

      ! ---- FV_MOM6 reference state (OPGF_VARIANT_FV_MOM6) ----
      real(wp) :: rho_ref = 1035.0_wp
          !! ANOMALY reference density (kg/m^3) subtracted from layer densities when
          !! building the `pa` stack (FV_MOM6) and the surface-layer `g*rho_ref/rho_0`
          !! in `compute_pbce`. Distinct from `rho0`, which scales the gradient; `rho_ref`
          !! only shifts the baseline (`rho_ref = rho0` makes the surface anomaly vanish).
          !! Both are sourced from the same configured rho_0, because `rho_ref != rho0`
          !! would leave a constant `g*(rho_ref-rho_0)/rho_0` offset in `pa(top)` that the
          !! Boussinesq divisor does not cancel. Host scalar: no device update.
      real(wp) :: h_neglect = 1.0e-10_wp
         !! Face-thickness floor in the FV_MOM6 denominator
         !! `(h_L + h_R + h_neglect)`. Prevents division by zero when both
         !! adjacent cells have vanishing bed layers.
      logical :: skip_nonoverlap = .false.
          !! Grounded-layer PGF gate (`[ocean.isopycnal] pgf_skip_nonoverlap`; set by the
          !! driver only under VCOORD_LAGRANGIAN). When `.true.` the face PGF is zeroed
          !! where the layer's z-extents in the two columns do not overlap, i.e. where a
          !! layer has wedged out against the bed and the Jacobian has no common depth to
          !! difference across. `.false.` is bit-identical. Honoured by `mont`, `fv_lite`,
          !! `fv_wright`, `fv_mom6`; `gprime` is N/A. Reads `z_centre`, so it must be
          !! latched before `init` (`ocean_state_init_from_config`; `configure_ocean_pgf`
          !! re-checks). Even `mont` needs the gate: a grounded layer's two `e_edge`
          !! values sit hundreds of metres apart, so `M` is not horizontally uniform.
      real(wp) :: nonoverlap_vanish_tol = 2.0_wp*H_VANISHED
          !! Thickness (m) at or below which a layer counts as GROUNDED for the
          !! `skip_nonoverlap` gate. A face is zeroed only where the z-extents do not
          !! overlap AND the layer is this thin on one side. Non-overlap alone is not
          !! grounding: a layer massive on both sides at different depths is a steep
          !! coordinate surface, and zeroing its PGF while continuity moves mass across
          !! the face breaks the PGF-work / PE exchange. Set by the driver from
          !! `nonoverlap_vanish_tol_for(angstrom_h)`; the default matches `angstrom_h = 0`.
      logical :: mass_weight = .false.
         !! FV_MOM6 shelf-break `hWght` mass-weighting toggle. When `.true.`
         !! Pass-2's horizontal pressure integral biases the face density
         !! toward the thinner column at unequal-depth faces, cancelling the
         !! spurious bottom-layer shelf-break PGF. Equal-depth columns ⇒
         !! reduces exactly to the midpoint average ⇒ bit-identical.
      logical :: reconstruct_for_pressure = .false.
         !! FV_MOM6 in-layer T/S reconstruction toggle. `.false.` (default):
         !! layer-mean (PCM) density ⇒ bit-identical. `.true.`: per-layer
         !! `dpa` / `intz_dpa` from a 5-point Boole quadrature of a monotone
         !! PLM/PPM sub-layer T/S profile (Adcroft, Hallberg & Harrison 2008;
         !! White, Adcroft & Hallberg 2009), removing the spurious-PGF error
         !! on thick/sloped layers. Only consulted by FV_MOM6.
      integer :: recon_scheme = PGF_RECON_PLM
         !! In-layer reconstruction scheme: 1 = PLM, 2 = PPM. Only consulted
         !! when `reconstruct_for_pressure = .true.`.
      logical :: insitu_density = .true.
          !! FV_MOM6 constant-by-layer (PCM) density at IN-SITU pressure (MOM6 parity,
          !! `[ocean.pgf] insitu_density`). `.true.` (default): each layer's `dpa` /
          !! `intz_dpa` and the cross-face `intx_dpa` / `inty_dpa` integrate
          !! `EOS(T, S, p = -g*rho0*z)` at the layer-mean T/S (Wright analytically in z,
          !! Roquet by a 5-point Boole rule). `.false.`: legacy PCM integral of
          !! `ms%rho_layer`, a potential density at `[ocean.eos] p_ref`, which drops the
          !! pressure dependence of the horizontal density gradient below the reference
          !! level. Consulted only by FV_MOM6 with `reconstruct_for_pressure = .false.`
          !! and a pressure-dependent EOS (Wright, Roquet); for a linear EOS both coincide
          !! and the legacy path is bit-identical.
      logical :: linear_eos_exact_face = .false.
          !! FV_MOM6 with a linear EOS (`[ocean.pgf] linear_eos_exact_face`): `intx_dpa` /
          !! `inty_dpa` by `linear_dpa_face`, exact for density and thickness linear along the
          !! face (MOM6 parity). `.false.` (default): average of the two columns. Also the
          !! average on a face with a vanished layer. Consulted only by `compute_fv_mom6_impl`.
      logical :: p_top_in_bc = .false.
          !! FV_MOM6 top-of-column pressure in the surface BC (`[ocean.pgf] p_top_in_bc`).
          !! `.false.` (default): `pa(nz+1) = rho_ref*g*eta_geo`. `.true.`: the load
          !! `multilayer_state_t%p_top` (Pa) is added, so the stack measures from the
          !! loaded surface. Only FV_MOM6 consults it; configure fails for any other
          !! variant, which has no injectable `pa` stack. A depth-uniform `p_top` gives
          !! every layer the same -(1/rho_0) grad(p_top), which the split solver's
          !! barotropic solution absorbs, so it does not double-count the `eta_forcing`
          !! seam. See the `p_top` contract on `multilayer_state_t%p_top` and the
          !! `eta_forcing` contract in `rdb_ocean_p_surf`.
      real(wp) :: gfs_scale = 1.0_wp
         !! Free-surface gravity scaling (= GFS / G_EARTH). Default 1.0 ⇒
         !! pure FV_MOM6, bit-identical. When < 1, Pass 5 applies the
         !! Montgomery `dM` correction subtracting
         !! `(1 - gfs_scale)·(g/ρ₀)·ρ_surf·∇η` from every layer's PGF
         !! (depth-independent, so the BT mass-flux invariant survives); the
         !! driver also drops `bt_work%g_bt` to `gfs_scale·GRAVITY`.
         !! Combined ⇒ wave speed `sqrt(gfs_scale · g · H)`.

      ! ---- Bathymetry (copy of state%barotropic%b) ----
      ! Used by the gprime PGF to recover ∇η from ∇(sum h_layer) - ∇b;
      ! without it variable-bathymetry runs see a spurious PGF dominated
      ! by ∇H_bathy (~10⁴× larger than ∇η at shelf-breaks). Default zero =
      ! flat bed. Set by the driver via `set_bathymetry()`.
      real(wp), allocatable :: b(:, :)

      ! ---- Workspace ----
      type(scratch_3d_buffer_t) :: p_edge
         !! Layer-edge pressure stack at cell centres.  Shape
         !! (nx, ny, nz_ml+1).  k=1 bed, k=nz_ml+1 surface.
         !! Reused across the two horizontal-gradient passes.
      type(scratch_3d_buffer_t) :: z_centre
         !! Layer-centre z at cell centres, from the free surface downward
         !! (z=0 surface, negative below). Shape (nx, ny, nz_ml). Filled for
         !! MONT and the FV_LITE-family branches. Surface-relative (NOT
         !! bed-relative) so the σ-coord Jacobian cancels the spurious
         !! cross-bathymetry pressure gradient — and so that neither form
         !! double-counts the barotropic `-g·∇η` the BT substep already
         !! carries. MONT reads it as the interface height
         !! `e_edge(k) = z_centre(k) + 0.5·h_layer(k)`.
      type(scratch_3d_buffer_t) :: mont_M
         !! Boussinesq Montgomery potential `M` at layer centres (m² s⁻²).
         !! Shape (nx, ny, nz_ml). Written by the MONT column recursion and
         !! read by its two face passes; no other variant touches it.
      type(scratch_3d_buffer_t) :: rho_insitu
         !! In-situ layer-centre density from the Wright
         !! column-sweep Picard step.  Shape (nx, ny, nz_ml).
         !! Populated only by the FV_WRIGHT branch; the other
         !! variants source ρ from `ms%rho_layer`.
      type(scratch_3d_buffer_t) :: dpdx_face
         !! East-face PGF acceleration: -(1/rho0) * dp/dx at
         !! u-face.  Shape (nx+1, ny, nz_ml).  Apply adds dt*dpdx
         !! to u_face_x_layer.
      type(scratch_3d_buffer_t) :: dpdy_face
         !! North-face PGF acceleration.  Shape (nx, ny+1, nz_ml).

      ! ---- FV_MOM6 scratch (OPGF_VARIANT_FV_MOM6) ----
      !! Interface heights `e` (positive-up).  `e(:,:,1)` is the bed
      !! (= -b), `e(:,:,nz+1)` is the free surface (= η).  Same
      !! sign convention as MOM6, but bottom-up indexing to match the
      !! Roundabout bed-up layer convention.
      type(scratch_3d_buffer_t) :: e_face
         !! Interface heights at cell centres, shape (nx, ny, nz+1).
      !! Pressure anomaly stack at interfaces, units Pa.  Relative to
      !! the `rho_ref · g · z` baseline so the surface-pressure
      !! contribution is just `pa(top) = rho_ref · g · η`.  Built by
      !! marching down from the surface; `pa(k) − pa(k+1) = dpa(k)`
      !! where `dpa(k) = (Rlay(k) − rho_ref) · g · h(k)`.
      type(scratch_3d_buffer_t) :: pa
         !! Pressure anomaly at interfaces, shape (nx, ny, nz+1).
      !! Per-layer vertical integral of `dpa` from layer top inward.
      !! For Boussinesq Rlay path: `intz_dpa(k) = 0.5 · (Rlay(k) −
      !! rho_ref) · g · h(k)²` (mid-point rule).
      type(scratch_3d_buffer_t) :: intz_dpa
         !! Per-layer ∫ dpa dz, shape (nx, ny, nz), units Pa·m.
      ! ---- FV_MOM6 call scratch: the shared field pool (`rdb_field_pool`) ----
      ! Held by `ocean_pressure_force_compute` for its FV_MOM6 branch only (`pgf_fp_offsets`):
      ! the face integrals `intx_pa (nx+1,ny,nz+1)`, `inty_pa (nx,ny+1,nz+1)` (`intx_pa(K) =
      ! 0.5·(pa_L + pa_R)` at interface K, `intx_pa(K+1) = intx_pa(K) + intx_dpa(k)`),
      ! `intx_dpa (nx+1,ny,nz)`, `inty_dpa (nx,ny+1,nz)`, the layer-mean `conc_T`/`conc_S
      ! (nx,ny,nz)`, and with `reconstruct_for_pressure` the PLM/PPM top/bottom edges
      ! `recon_T_t/b`, `recon_S_t/b (nx,ny,nz)` of the Boole quadrature.
      logical :: fp_fv_mom6 = .false.
         !! The FV_MOM6 pool layout is reserved (the gate's `need_fv_mom6`).
      logical :: fp_recon = .false.
         !! The layout includes the reconstruction edges (the gate's `need_recon`).
      integer :: fp_nx = 0, fp_ny = 0, fp_nz = 0
         !! Extents of the pool layout, latched at `init`.
   contains
      procedure, non_overridable :: init => ocean_pressure_force_init
      procedure, non_overridable :: destroy => ocean_pressure_force_destroy
      procedure, non_overridable :: enter_data => ocean_pressure_force_enter_data
      procedure, non_overridable :: exit_data => ocean_pressure_force_exit_data
      procedure, non_overridable :: set_bathymetry => ocean_pressure_force_set_bathymetry
      procedure, non_overridable :: bytes => ocean_pressure_force_bytes
   end type ocean_pressure_force_t

contains

   pure function nonoverlap_vanish_tol_for(angstrom_h) result(tol)
      !! The grounded-layer gate's "vanished on one side" threshold,
      !! `2·max(angstrom_h, H_VANISHED)`: a layer within a factor two of the
      !! floor it can rest on.  The factor is the margin that keeps every
      !! floor the Lagrangian path parks a grounded layer on inside the band
      !! — the `uniform_z` seed's `max(angstrom_h, 2·H_VANISHED)` collapse,
      !! the conservative-floor borrow's `angstrom_h` (to round-off), and the
      !! positive-definite continuity's `[angstrom_h, angstrom_h + H_VANISHED]`
      !! at-floor band — while staying orders of magnitude below any layer
      !! that carries real mass.
      real(wp), intent(in) :: angstrom_h
         !! `[ocean.isopycnal] angstrom_h` (m); 0 when the floor is off.
      real(wp) :: tol
      tol = 2.0_wp*max(angstrom_h, H_VANISHED)
   end function nonoverlap_vanish_tol_for

   pure function gprime_nz_is_supported(variant, nz) result(ok)
      !! `.true.` unless `variant == OPGF_VARIANT_GPRIME` with `nz /= 2`
      !! (a fail-loud configuration error). The reduced-gravity PGF writes
      !! ONLY k=1 (bottom) and k=2 (top) — with `nz > 2` layers k=3..nz
      !! carry zero pressure gradient AND the "top" branch lands on layer
      !! 2 of nz (the abyss under the bottom-up convention); with `nz < 2`
      !! the kernel early-returns leaving the whole PGF zero.  The guard
      !! is gprime-specific — every other variant supports general nz, so
      !! this returns `.true.` for them regardless of `nz`.  Wired into
      !! `validate_config` against `cfg%nz_layers` (config-time).
      integer, intent(in) :: variant, nz
      logical :: ok
      ok = (variant /= OPGF_VARIANT_GPRIME) .or. (nz == 2)
   end function gprime_nz_is_supported

   subroutine ocean_pressure_force_init(this, grid, nz_ml)
      !! Allocate the scratch buffers.  Default nz_ml=1 keeps the
      !! barotropic-only path constructible; passing nz_ml sizes them
      !! for the multilayer kernel.
      !!
      !! ALLOCATION GATE (`this%scratch_gated`, see the type docstring):
      !! when `.true.` only the buffers the active `variant` /
      !! `reconstruct_for_pressure` can actually reach are allocated.  The
      !! gate defaults `.false.` so direct `pgf%init(...)` callers may set
      !! the variant afterward. Each gate's unreachability proof is stated
      !! inline.
      class(ocean_pressure_force_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz
      logical :: gate, need_p_edge, need_z_centre, need_rho_insitu
      logical :: need_mont_M, need_fv_mom6, need_recon

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      gate = this%scratch_gated
      ! `p_edge`: filled by Pass 1 and read by Pass 2/3.  The MONT, GPRIME and
      ! FV_MOM6 branches of `ocean_pressure_force_compute` `return` or branch
      ! away BEFORE Pass 1, so none of them ever touches it.  MONT builds the
      ! Montgomery potential straight from `rho_layer` + interface heights and
      ! needs no pressure stack at all.  No other module references it.
      need_p_edge = .not. gate .or. &
                    (this%variant == OPGF_VARIANT_FV_LITE .or. &
                     this%variant == OPGF_VARIANT_FV_WRIGHT)
      ! `z_centre`: written by Pass 1b and read by the MONT / FV_LITE /
      ! FV_WRIGHT face passes — every one of those sites sits inside a branch
      ! testing for exactly those three variants.  The Pass-4 grounded-layer
      ! gate reads it too, and that pass runs for FV_MOM6 as well — but ONLY
      ! when `skip_nonoverlap` is on, which is a pure config-time decision
      ! (vcoord + input) that the caller latches before `init`.  So FV_MOM6
      ! gets the buffer exactly when something will read it, and an ungated
      ! FV_MOM6 run still pays nothing.  No other module references it.
      need_z_centre = .not. gate .or. &
                      (this%variant == OPGF_VARIANT_MONT .or. &
                       this%variant == OPGF_VARIANT_FV_LITE .or. &
                       this%variant == OPGF_VARIANT_FV_WRIGHT .or. &
                       (this%variant == OPGF_VARIANT_FV_MOM6 .and. &
                        this%skip_nonoverlap))
      ! `mont_M`: written and read by the MONT branch alone.  No other
      ! variant, and no other module, references it.
      need_mont_M = .not. gate .or. (this%variant == OPGF_VARIANT_MONT)
      ! `rho_insitu`: written by the Pass-1 FV_WRIGHT branch (both the EOS
      ! column sweep and its no-tracer fallback) and read by the Pass 2/3
      ! FV_WRIGHT branches only.  No other module references it.
      need_rho_insitu = .not. gate .or. (this%variant == OPGF_VARIANT_FV_WRIGHT)
      ! FV_MOM6 stack: passed only to `compute_fv_mom6_impl` /
      ! `compute_fv_mom6_reconstruct_impl`, both inside the
      ! `if (variant == FV_MOM6)` branch that `return`s.  The one external
      ! reader, `compute_pbce` (rdb_barotropic_coupling), opens with an
      ! `error stop` unless `variant == OPGF_VARIANT_FV_MOM6`.
      need_fv_mom6 = .not. gate .or. (this%variant == OPGF_VARIANT_FV_MOM6)
      ! Reconstruction edge scratch: passed only to
      ! `compute_fv_mom6_reconstruct_impl`, whose call site additionally
      ! requires `reconstruct_for_pressure` (configure_ocean_pgf `error
      ! stop`s if that knob is set with any variant other than FV_MOM6).
      need_recon = .not. gate .or. this%reconstruct_for_pressure

      ! Cell-centred edge stack: (nx, ny, nz+1)
      if (need_p_edge) call this%p_edge%init(nx, ny, nz + 1, "ocean_pgf_p_edge")
      ! Layer-centre z-coordinate: (nx, ny, nz)
      if (need_z_centre) call this%z_centre%init(nx, ny, nz, "ocean_pgf_z_centre")
      ! Montgomery potential at layer centres: (nx, ny, nz)
      if (need_mont_M) call this%mont_M%init(nx, ny, nz, "ocean_pgf_mont_M")
      ! In-situ density at layer centres: (nx, ny, nz)
      if (need_rho_insitu) call this%rho_insitu%init(nx, ny, nz, "ocean_pgf_rho_insitu")
      ! East-face: (nx+1, ny, nz) — same shape as u_face_x_layer.  Every
      ! variant writes these (they ARE the PGF output), so never gated.
      call this%dpdx_face%init(nx + 1, ny, nz, "ocean_pgf_dpdx_face")
      ! North-face: (nx, ny+1, nz)
      call this%dpdy_face%init(nx, ny + 1, nz, "ocean_pgf_dpdy_face")

      ! FV_MOM6 scratch (interface heights, pa stack, per-layer
      ! integrals, per-face horizontal integrals).
      if (need_fv_mom6) then
         call this%e_face%init(nx, ny, nz + 1, "ocean_pgf_fv_mom6_e_face")
         call this%pa%init(nx, ny, nz + 1, "ocean_pgf_fv_mom6_pa")
         call this%intz_dpa%init(nx, ny, nz, "ocean_pgf_fv_mom6_intz_dpa")
      end if
      ! The face integrals, layer-mean T/S and (with `need_recon`) the reconstruction edges
      ! are FV_MOM6 call scratch in the shared field pool.
      this%fp_fv_mom6 = need_fv_mom6
      this%fp_recon = need_recon
      this%fp_nx = nx
      this%fp_ny = ny
      this%fp_nz = nz
      if (need_fv_mom6) call field_pool_reserve(pgf_fp_real(this), 0_int64)

      ! Bathymetry copy.  Default zero = flat bed.  Driver overwrites
      ! via `set_bathymetry` after `state%barotropic%b` is populated.
      allocate (this%b(nx, ny), source=0.0_wp)

      this%is_init = .true.
   end subroutine ocean_pressure_force_init

   subroutine ocean_pressure_force_destroy(this)
      class(ocean_pressure_force_t), intent(inout) :: this
      this%is_init = .false.
      call this%p_edge%destroy()
      call this%z_centre%destroy()
      call this%mont_M%destroy()
      call this%rho_insitu%destroy()
      call this%dpdx_face%destroy()
      call this%dpdy_face%destroy()
      call this%e_face%destroy()
      call this%pa%destroy()
      call this%intz_dpa%destroy()
      if (allocated(this%b)) deallocate (this%b)
   end subroutine ocean_pressure_force_destroy

   subroutine ocean_pressure_force_set_bathymetry(this, b)
      !! Copy `b(:, :)` into `this%b` on the host. Must be called BEFORE
      !! `enter_data` (the device copy is taken from the host values).
      !! Issues no `update device`; to refresh post `enter_data` the
      !! caller must issue `!$acc update device(this%b)` itself.
      class(ocean_pressure_force_t), intent(inout) :: this
      real(wp), intent(in) :: b(:, :)
      integer :: nx, ny, i, j
      nx = size(this%b, 1)
      ny = size(this%b, 2)
      if (size(b, 1) /= nx .or. size(b, 2) /= ny) then
         error stop "ocean_pressure_force_set_bathymetry: shape mismatch"
      end if
      do j = 1, ny
         do i = 1, nx
            this%b(i, j) = b(i, j)
         end do
      end do
   end subroutine ocean_pressure_force_set_bathymetry

   subroutine ocean_pressure_force_enter_data(this)
      class(ocean_pressure_force_t), intent(inout) :: this
      select type (this)
      type is (ocean_pressure_force_t)
         call ocean_pressure_force_enter_data_impl(this)
      end select
   end subroutine ocean_pressure_force_enter_data

   subroutine ocean_pressure_force_enter_data_impl(this)
      type(ocean_pressure_force_t), intent(inout) :: this
      call scratch_3d_buffer_enter_data_impl(this%p_edge)
      call scratch_3d_buffer_enter_data_impl(this%z_centre)
      call scratch_3d_buffer_enter_data_impl(this%mont_M)
      call scratch_3d_buffer_enter_data_impl(this%rho_insitu)
      call scratch_3d_buffer_enter_data_impl(this%dpdx_face)
      call scratch_3d_buffer_enter_data_impl(this%dpdy_face)
      call scratch_3d_buffer_enter_data_impl(this%e_face)
      call scratch_3d_buffer_enter_data_impl(this%pa)
      call scratch_3d_buffer_enter_data_impl(this%intz_dpa)
      !$acc enter data copyin(this%b)
   end subroutine ocean_pressure_force_enter_data_impl

   subroutine ocean_pressure_force_exit_data(this)
      class(ocean_pressure_force_t), intent(inout) :: this
      select type (this)
      type is (ocean_pressure_force_t)
         call ocean_pressure_force_exit_data_impl(this)
      end select
   end subroutine ocean_pressure_force_exit_data

   subroutine ocean_pressure_force_exit_data_impl(this)
      type(ocean_pressure_force_t), intent(inout) :: this
      call scratch_3d_buffer_exit_data_impl(this%p_edge)
      call scratch_3d_buffer_exit_data_impl(this%z_centre)
      call scratch_3d_buffer_exit_data_impl(this%mont_M)
      call scratch_3d_buffer_exit_data_impl(this%rho_insitu)
      call scratch_3d_buffer_exit_data_impl(this%dpdx_face)
      call scratch_3d_buffer_exit_data_impl(this%dpdy_face)
      call scratch_3d_buffer_exit_data_impl(this%e_face)
      call scratch_3d_buffer_exit_data_impl(this%pa)
      call scratch_3d_buffer_exit_data_impl(this%intz_dpa)
      !$acc exit data delete(this%b)
   end subroutine ocean_pressure_force_exit_data_impl

   subroutine ocean_pressure_force_compute(grid, metrics, pgf, ms, eos)
       !! Hydrostatic pressure-gradient acceleration at every C-grid face. Variants (see
       !! the OPGF_VARIANT_* constants): MONT, FV_LITE, FV_WRIGHT, GPRIME, FV_MOM6.
       !!
       !! Pass layout: (1b) z_centre from h_layer; then either the Montgomery recursion
       !! and its face passes (MONT), or the column pressure sweep and FV face
       !! accelerations; finally (4) the grounded-layer gate.
       !!
       !! `ms%rho_layer` must be up to date (call the EOS kernel first). FV_WRIGHT needs
       !! `EOS_VARIANT_WRIGHT_97` for a good Picard seed. The branches that evaluate the EOS read
       !! `density_salinity`, as `rho_layer` does.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
         !! Curvilinear horizontal metrics. The u-face gradient divides by
         !! `idxCu(i,j)`, the v-face by `idyCv(i,j)`. On uniform Cartesian
         !! `idxCu == 1/dx` bitwise (byte-identical to scalar inv_dx/inv_dy).
      type(ocean_pressure_force_t), intent(inout) :: pgf
      type(multilayer_state_t), intent(in), target :: ms
      type(eos_t), intent(in), optional :: eos
         !! EOS handle — REQUIRED when `pgf%reconstruct_for_pressure` is
         !! on (the in-layer Boole quadrature evaluates the EOS at each
         !! sub-point).  Optional so the legacy PCM call sites (and the
         !! non-reconstruct variant tests) need not thread it through.

      integer :: nx, ny, nz
      integer(int64) :: fo(PGF_POOL_NFIELDS)
      integer(int64) :: fn
      real(wp) :: inv_rho0, g_over_rho0
      real(wp) :: vtol
      logical :: exact_face
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      inv_rho0 = 1.0_wp/pgf%rho0

      ! ---- gprime / reduced-gravity branch (Tier-1: NK = 2 only) ----
      if (pgf%variant == OPGF_VARIANT_GPRIME) then
         call compute_gprime_impl(ms%h_layer, pgf%b, &
                                  pgf%dpdx_face%data, pgf%dpdy_face%data, &
                                  pgf%gprime_gfs, pgf%gprime_gint, &
                                  metrics%idxCu, metrics%idyCv, nx, ny, nz)
         return
      end if

      ! ---- Pass 1b: per-column z_centre from h_layer ----
      ! z_centre(:, :, k) is the physical z of the layer-k mid-depth, measured down from the
      ! free surface (z=0 at surface), summed top-down so the surface is the reference for any
      ! bathymetry. A bed-relative z_centre would inject a spurious -g*rho*dH/dx residual at
      ! every shelf-break face, and the FV_LITE/FV_WRIGHT Jacobian would not cancel it.
      !
      ! Hoisted ahead of the variant branches (depends only on `h_layer`). FV_LITE/FV_WRIGHT
      ! use it in Passes 2/3; MONT derives the layer-top height `z_centre + h/2` from it.
      ! FV_MOM6 fills it only to feed the Pass-4 gate.
      if (pgf%variant == OPGF_VARIANT_MONT .or. &
          pgf%variant == OPGF_VARIANT_FV_LITE .or. &
          pgf%variant == OPGF_VARIANT_FV_WRIGHT .or. &
          (pgf%variant == OPGF_VARIANT_FV_MOM6 .and. pgf%skip_nonoverlap)) then
         call pgf_z_centre_impl(nx, ny, nz, ms%h_layer, pgf%z_centre%data)
      end if

      ! ---- MONT branch — Boussinesq Montgomery potential ----------------
      ! Pass M1 (per column): the vertical recursion that builds `M`.  Pass
      ! M2/M3 (per face): ONE horizontal difference of `M`, plus the
      ! horizontal-density term.  No pressure stack is built on this path.
      ! See the OPGF_VARIANT_MONT docstring for the derivation.
      if (pgf%variant == OPGF_VARIANT_MONT) then
         g_over_rho0 = GRAVITY*inv_rho0
         call pgf_mont_impl(nx, ny, nz, g_over_rho0, ms%h_layer, ms%rho_layer, metrics%idxCu, &
                            metrics%idyCv, pgf%z_centre%data, pgf%mont_M%data, &
                            pgf%dpdx_face%data, pgf%dpdy_face%data)

         ! ---- FV_MOM6 branch — faithful port of MOM6 PressureForce_FV_Bouss ----
         ! Layer-integrated pressure differences with face-thickness
         ! divisor.  See OPGF_VARIANT_FV_MOM6 doc above.
      else if (pgf%variant == OPGF_VARIANT_FV_MOM6) then
         ! Call scratch: the FV_MOM6 layout of the shared field pool, held to the branch end.
         call field_pool_acquire(pgf_fp_real(pgf), 0_int64, "pressure_force")
         call pgf_fp_offsets(pgf, fo, fn)
         if (pgf%reconstruct_for_pressure .and. present(eos) .and. &
             ms%idx_salinity > 0 .and. ms%idx_temperature > 0) then
            ! In-layer PLM/PPM reconstruction: build per-layer Boole
            ! `dpa`/`intz_dpa` from a monotone sub-layer T/S profile, then
            ! reuse the unchanged FV_MOM6 face assembly.
            call density_salinity(ms, s_rho)
            call compute_fv_mom6_reconstruct_impl(ms%h_layer, &
                                                  s_rho, &
                                                  ms%tracers(ms%idx_temperature)%c, &
                                                  pgf%b, eos, &
                                                  fld_pool(fo(7)), fld_pool(fo(8)), &
                                                  fld_pool(fo(9)), fld_pool(fo(10)), &
                                                  fld_pool(fo(5)), fld_pool(fo(6)), &
                                                  pgf%e_face%data, pgf%pa%data, &
                                                  pgf%intz_dpa%data, &
                                                  fld_pool(fo(1)), fld_pool(fo(2)), &
                                                  fld_pool(fo(3)), fld_pool(fo(4)), &
                                                  pgf%dpdx_face%data, pgf%dpdy_face%data, &
                                                  pgf%rho0, pgf%rho_ref, pgf%h_neglect, &
                                                  pgf%gfs_scale, pgf%recon_scheme, &
                                                  ms%p_top, pgf%p_top_in_bc, &
                                                  metrics%idxCu, metrics%idyCv, nx, ny, nz)
         else if (use_insitu_pcm(pgf, ms, eos)) then
            ! Constant-by-layer T/S, density at the in-situ pressure
            ! (MOM6 `int_density_dz_generic_pcm`).  See `insitu_density`.
            call density_salinity(ms, s_rho)
            call compute_fv_mom6_insitu_pcm_impl(ms%h_layer, &
                                                 s_rho, &
                                                 ms%tracers(ms%idx_temperature)%c, &
                                                 pgf%b, fld_pool(fo(5)), fld_pool(fo(6)), &
                                                 pgf%e_face%data, pgf%pa%data, &
                                                 pgf%intz_dpa%data, &
                                                 fld_pool(fo(1)), fld_pool(fo(2)), &
                                                 fld_pool(fo(3)), fld_pool(fo(4)), &
                                                 pgf%dpdx_face%data, pgf%dpdy_face%data, &
                                                 pgf%rho0, pgf%rho_ref, pgf%h_neglect, &
                                                 pgf%gfs_scale, pgf%mass_weight, &
                                                 eos%variant, &
                                                 eos%ts_convention == TS_CONS_ABS, &
                                                 ms%p_top, pgf%p_top_in_bc, &
                                                 metrics%idxCu, metrics%idyCv, nx, ny, nz)
         else
            ! A nonlinear EOS with `insitu_density = .false.` lands here too: no effect there.
            exact_face = pgf%linear_eos_exact_face
            if (present(eos)) exact_face = exact_face .and. eos%variant == EOS_VARIANT_LINEAR
            call compute_fv_mom6_impl(ms%h_layer, ms%rho_layer, pgf%b, &
                                      pgf%e_face%data, pgf%pa%data, &
                                      pgf%intz_dpa%data, &
                                      fld_pool(fo(1)), fld_pool(fo(2)), &
                                      fld_pool(fo(3)), fld_pool(fo(4)), &
                                      pgf%dpdx_face%data, pgf%dpdy_face%data, &
                                      pgf%rho0, pgf%rho_ref, pgf%h_neglect, &
                                      pgf%gfs_scale, pgf%mass_weight, exact_face, &
                                      ms%p_top, pgf%p_top_in_bc, &
                                      metrics%idxCu, metrics%idyCv, nx, ny, nz)
         end if
         call field_pool_release("pressure_force")
      else

         ! ---- Pass 1: hydrostatic integration per column ----
         ! Surface boundary condition: p_edge at the top of the
         ! water column is zero (atmospheric absorbed into Boussinesq).
         ! March down: each layer adds rho*g*h_layer to the pressure
         ! at the layer below.  FV_WRIGHT also computes rho_insitu
         ! per layer with a single Picard step.
         if (pgf%variant == OPGF_VARIANT_FV_WRIGHT) then
            if (ms%idx_salinity > 0 .and. ms%idx_temperature > 0) then
               call density_salinity(ms, s_rho)
               call eos_wright_pgf_column_sweep_impl( &
                  ms%h_layer, &
                  s_rho, &
                  ms%tracers(ms%idx_temperature)%c, &
                  ms%rho_layer, &
                  ms%p_top, &
                  pgf%p_edge%data, &
                  pgf%rho_insitu%data, &
                  GRAVITY, pgf%rho0, &
                  nx, ny, nz)
            else
               ! No S, T registered: fall through to rho_layer.  Keeps
               ! the test scaffolding (which sets rho_layer directly
               ! without registering tracers) workable.
               call pgf_p_edge_rho_impl(nx, ny, nz, ms%h_layer, ms%rho_layer, pgf%p_edge%data, &
                                        pgf%rho_insitu%data)
            end if
         else
            call pgf_p_edge_impl(nx, ny, nz, ms%h_layer, ms%rho_layer, pgf%p_edge%data)
         end if

         ! ---- Passes 2-3: east- and north-face acceleration ----
         ! `idxCu(i,j)` / `idyCv(i,j)` replace the scalar `inv_dx` / `inv_dy` (D4) — bit-identical
         ! on uniform Cartesian.  FV_LITE is the only other variant that still reaches these passes
         ! (GPRIME returned, MONT and FV_MOM6 branched above).
         if (pgf%variant == OPGF_VARIANT_FV_WRIGHT) then
            call pgf_wright_faces_impl(nx, ny, nz, inv_rho0, pgf%p_edge%data, pgf%rho_insitu%data, &
                                       pgf%z_centre%data, metrics%idxCu, metrics%idyCv, &
                                       pgf%dpdx_face%data, pgf%dpdy_face%data)
         else
            call pgf_lite_faces_impl(nx, ny, nz, inv_rho0, pgf%p_edge%data, ms%rho_layer, &
                                     pgf%z_centre%data, metrics%idxCu, metrics%idyCv, &
                                     pgf%dpdx_face%data, pgf%dpdy_face%data)
         end if
      end if

      ! ---- Pass 4: grounded-layer gate (VCOORD_LAGRANGIAN only) ----
      ! Passes 2/3 form a two-point Jacobian that cancels at rest only while both layer
      ! centres share a z-interval of density rho_layer. Where an isopycnal layer has
      ! grounded on one side, the surviving g*(rho_layer - rho_ambient)*dz/dx is a PGF on a
      ! motionless ocean with no common depth to difference across: zero the face. Continuity
      ! and the barotropic correction may re-wet it. FV_MOM6 and MONT are gated by the same
      ! test (the 1/(h_L+h_R+h_neglect) divisor does not suppress it). GROUNDED, not merely
      ! non-overlapping: zero only where the layer is vanished (<= nonoverlap_vanish_tol) on
      ! one side. Separate guarded pass, so gate-off issues no extra load.
      if (pgf%skip_nonoverlap) then
         vtol = pgf%nonoverlap_vanish_tol
         call pgf_gate_impl(nx, ny, nz, vtol, ms%h_layer, pgf%z_centre%data, pgf%dpdx_face%data, &
                            pgf%dpdy_face%data)
      end if
   end subroutine ocean_pressure_force_compute

   subroutine ocean_pressure_force_apply(pgf, ms, dt, no_wait)
      !! Forward-Euler accumulation of the PGF acceleration onto the face
      !! velocities. Additive (not overwriting), so apply ordering vs the
      !! Coriolis apply doesn't matter before the next tendency-compute.
      !! `no_wait` (optional, default .false. ⇒ blocking): when .true. the
      !! apply loops run on OpenACC queue 1 and return WITHOUT syncing, so
      !! the batched velocity-apply chain can `!$acc wait(1)` ONCE. Not
      !! `pure` (async/wait directives); still functionally pure.
      type(ocean_pressure_force_t), intent(in) :: pgf
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      logical, intent(in), optional :: no_wait
      integer :: nx_face, ny_uface, nx_vface, ny_face, nz
      logical :: lwait

      lwait = .true.
      if (present(no_wait)) lwait = .not. no_wait

      nx_face = size(ms%u_face_x_layer, 1)
      ny_uface = size(ms%u_face_x_layer, 2)
      nx_vface = size(ms%v_face_y_layer, 1)
      ny_face = size(ms%v_face_y_layer, 2)
      nz = ms%nz_ml

      call pgf_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, pgf%dpdx_face%data, &
                          pgf%dpdy_face%data, ms%u_face_x_layer, ms%v_face_y_layer)
      if (lwait) then
         !$acc wait(1)
      end if
   end subroutine ocean_pressure_force_apply

   pure subroutine pgf_z_centre_impl(nx, ny, nz, h_layer, z_centre)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): Pass 1b.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(inout) :: z_centre(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: z_running

      do concurrent(j=1:ny, i=1:nx) local(z_running)
         z_running = 0.0_wp
         do k = nz, 1, -1
            z_centre(i, j, k) = z_running - 0.5_wp*h_layer(i, j, k)
            z_running = z_running - h_layer(i, j, k)
         end do
      end do
   end subroutine pgf_z_centre_impl

   pure subroutine pgf_mont_impl(nx, ny, nz, g_over_rho0, h_layer, rho_layer, idxCu, idyCv, z_centre, mont_M, &
                                 dpdx_face, dpdy_face)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): MONT Passes M1-M3.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: g_over_rho0
      real(wp), intent(in) :: h_layer(nx, ny, nz), rho_layer(nx, ny, nz)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1), z_centre(nx, ny, nz)
      real(wp), intent(inout) :: mont_M(nx, ny, nz)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz), dpdy_face(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: h_l, h_r, e_l, e_r, z_eff, drho_star

      ! ---- Pass M1: Montgomery potential per column -------------------
      ! Seeded at the free surface: `e_edge(nz+1) = 0` (z_centre is
      ! surface-relative) and the surface pressure is zero, so
      ! `M(nz) = p/rho0 + rho_star(nz)*e_edge(nz+1)` is identically zero
      ! in EVERY column.  That is not a loss: the barotropic `-g*grad(eta)`
      ! it would otherwise carry is the BT substep's job, and adding it
      ! here would double-count it.  Accumulated straight into the array
      ! (no `local` reassigned in the k-loop), mirroring the Pass-1
      ! pressure sweep.
      do concurrent(j=1:ny, i=1:nx)
         mont_M(i, j, nz) = 0.0_wp
         do k = nz - 1, 1, -1
            ! `e_edge(k+1)` — the interface SHARED by layers k and k+1,
            ! i.e. the TOP of layer k — is where `p` and `z` agree between
            ! the two layers, so the whole jump in M is the jump in
            ! rho_star.  Recovered from the layer-k centre.
            mont_M(i, j, k) = mont_M(i, j, k + 1) + &
                              g_over_rho0*(rho_layer(i, j, k) - &
                                           rho_layer(i, j, k + 1))* &
                              (z_centre(i, j, k) + &
                               0.5_wp*h_layer(i, j, k))
         end do
      end do

      ! ---- Pass M2: east-face acceleration ----------------------------
      ! `-dM/dx` plus the horizontal-density term `+ z_eff * d(rho_star)/dx`.
      ! `z_eff` is the thickness-weighted height at which `M`'s two
      ! column anchors are reconciled; on aligned columns (h_L == h_R) it
      ! is exactly the mean layer centre and the pair reduces
      ! ALGEBRAICALLY to FV_LITE.  `H_DIV_EPS` is pure 1/0 armour for a
      ! face between two fully-vanished layers (numerator is then zero
      ! too, so the face value is a clean zero).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(h_l, h_r, e_l, e_r, z_eff, drho_star)
         h_l = h_layer(i - 1, j, k)
         h_r = h_layer(i, j, k)
         e_l = z_centre(i - 1, j, k) + 0.5_wp*h_l
         e_r = z_centre(i, j, k) + 0.5_wp*h_r
         z_eff = (e_l*h_r + e_r*h_l - h_l*h_r)/(h_l + h_r + H_DIV_EPS)
         drho_star = g_over_rho0*(rho_layer(i, j, k) - rho_layer(i - 1, j, k))
         dpdx_face(i, j, k) = &
            (-(mont_M(i, j, k) - mont_M(i - 1, j, k)) &
             + drho_star*z_eff)*idxCu(i, j)
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass M3: north-face acceleration ---------------------------
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(h_l, h_r, e_l, e_r, z_eff, drho_star)
         h_l = h_layer(i, j - 1, k)
         h_r = h_layer(i, j, k)
         e_l = z_centre(i, j - 1, k) + 0.5_wp*h_l
         e_r = z_centre(i, j, k) + 0.5_wp*h_r
         z_eff = (e_l*h_r + e_r*h_l - h_l*h_r)/(h_l + h_r + H_DIV_EPS)
         drho_star = g_over_rho0*(rho_layer(i, j, k) - rho_layer(i, j - 1, k))
         dpdy_face(i, j, k) = &
            (-(mont_M(i, j, k) - mont_M(i, j - 1, k)) &
             + drho_star*z_eff)*idyCv(i, j)
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine pgf_mont_impl

   pure subroutine pgf_p_edge_rho_impl(nx, ny, nz, h_layer, rho_layer, p_edge, rho_insitu)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): FV_WRIGHT Pass 1 without S, T.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), rho_layer(nx, ny, nz)
      real(wp), intent(inout) :: p_edge(nx, ny, nz + 1), rho_insitu(nx, ny, nz)
      integer :: i, j, k

      do concurrent(j=1:ny, i=1:nx)
         p_edge(i, j, nz + 1) = 0.0_wp
         do k = nz, 1, -1
            p_edge(i, j, k) = p_edge(i, j, k + 1) + &
                              GRAVITY*rho_layer(i, j, k)*h_layer(i, j, k)
            rho_insitu(i, j, k) = rho_layer(i, j, k)
         end do
      end do
   end subroutine pgf_p_edge_rho_impl

   pure subroutine pgf_p_edge_impl(nx, ny, nz, h_layer, rho_layer, p_edge)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): FV_LITE Pass 1.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz), rho_layer(nx, ny, nz)
      real(wp), intent(inout) :: p_edge(nx, ny, nz + 1)
      integer :: i, j, k

      do concurrent(j=1:ny, i=1:nx)
         p_edge(i, j, nz + 1) = 0.0_wp
         do k = nz, 1, -1
            p_edge(i, j, k) = p_edge(i, j, k + 1) + &
                              GRAVITY*rho_layer(i, j, k)*h_layer(i, j, k)
         end do
      end do
   end subroutine pgf_p_edge_impl

   pure subroutine pgf_wright_faces_impl(nx, ny, nz, inv_rho0, p_edge, rho_insitu, z_centre, idxCu, idyCv, &
                                         dpdx_face, dpdy_face)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): FV_WRIGHT Passes 2-3.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: inv_rho0
      real(wp), intent(in) :: p_edge(nx, ny, nz + 1), rho_insitu(nx, ny, nz), z_centre(nx, ny, nz)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz), dpdy_face(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: p_centre_left, p_centre_right, p_centre_below, p_centre_above
      real(wp) :: rho_face, z_correction

      ! ---- Pass 2: east-face acceleration ----
      ! `idxCu(i,j)` replaces the scalar `inv_dx` (D4) — bit-identical on
      ! uniform Cartesian.
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(p_centre_left, p_centre_right, rho_face, z_correction)
         p_centre_right = 0.5_wp*(p_edge(i, j, k) + p_edge(i, j, k + 1))
         p_centre_left = 0.5_wp*(p_edge(i - 1, j, k) + p_edge(i - 1, j, k + 1))
         rho_face = 0.5_wp*(rho_insitu(i - 1, j, k) + rho_insitu(i, j, k))
         z_correction = GRAVITY*rho_face* &
                        (z_centre(i, j, k) - z_centre(i - 1, j, k))*idxCu(i, j)
         dpdx_face(i, j, k) = -inv_rho0*( &
                              (p_centre_right - p_centre_left)*idxCu(i, j) + z_correction)
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 3: north-face acceleration ----
      ! `idyCv(i,j)` replaces the scalar `inv_dy` (D4).
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(p_centre_below, p_centre_above, rho_face, z_correction)
         p_centre_above = 0.5_wp*(p_edge(i, j, k) + p_edge(i, j, k + 1))
         p_centre_below = 0.5_wp*(p_edge(i, j - 1, k) + p_edge(i, j - 1, k + 1))
         rho_face = 0.5_wp*(rho_insitu(i, j - 1, k) + rho_insitu(i, j, k))
         z_correction = GRAVITY*rho_face* &
                        (z_centre(i, j, k) - z_centre(i, j - 1, k))*idyCv(i, j)
         dpdy_face(i, j, k) = -inv_rho0*( &
                              (p_centre_above - p_centre_below)*idyCv(i, j) + z_correction)
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine pgf_wright_faces_impl

   pure subroutine pgf_lite_faces_impl(nx, ny, nz, inv_rho0, p_edge, rho_layer, z_centre, idxCu, idyCv, &
                                       dpdx_face, dpdy_face)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): FV_LITE Passes 2-3.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: inv_rho0
      real(wp), intent(in) :: p_edge(nx, ny, nz + 1), rho_layer(nx, ny, nz), z_centre(nx, ny, nz)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz), dpdy_face(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: p_centre_left, p_centre_right, p_centre_below, p_centre_above
      real(wp) :: rho_face, z_correction

      ! ---- Pass 2: east-face acceleration ----
      ! `idxCu(i,j)` replaces the scalar `inv_dx` (D4) — bit-identical on
      ! uniform Cartesian.
      ! FV_LITE — the only variant that still reaches this pass
      ! (GPRIME returned, MONT and FV_MOM6 branched above).
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(p_centre_left, p_centre_right, rho_face, z_correction)
         p_centre_right = 0.5_wp*(p_edge(i, j, k) + p_edge(i, j, k + 1))
         p_centre_left = 0.5_wp*(p_edge(i - 1, j, k) + p_edge(i - 1, j, k + 1))
         rho_face = 0.5_wp*(rho_layer(i - 1, j, k) + rho_layer(i, j, k))
         z_correction = GRAVITY*rho_face* &
                        (z_centre(i, j, k) - z_centre(i - 1, j, k))*idxCu(i, j)
         dpdx_face(i, j, k) = -inv_rho0*( &
                              (p_centre_right - p_centre_left)*idxCu(i, j) + z_correction)
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 3: north-face acceleration ----
      ! `idyCv(i,j)` replaces the scalar `inv_dy` (D4).
      ! FV_LITE — see the Pass-2 comment.
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(p_centre_below, p_centre_above, rho_face, z_correction)
         p_centre_above = 0.5_wp*(p_edge(i, j, k) + p_edge(i, j, k + 1))
         p_centre_below = 0.5_wp*(p_edge(i, j - 1, k) + p_edge(i, j - 1, k + 1))
         rho_face = 0.5_wp*(rho_layer(i, j - 1, k) + rho_layer(i, j, k))
         z_correction = GRAVITY*rho_face* &
                        (z_centre(i, j, k) - z_centre(i, j - 1, k))*idyCv(i, j)
         dpdy_face(i, j, k) = -inv_rho0*( &
                              (p_centre_above - p_centre_below)*idyCv(i, j) + z_correction)
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do
   end subroutine pgf_lite_faces_impl

   pure subroutine pgf_gate_impl(nx, ny, nz, vtol, h_layer, z_centre, dpdx_face, dpdy_face)
      !! Flat explicit-shape impl of `ocean_pressure_force_compute` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components): Pass 4 grounded-layer gate.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: vtol
      real(wp), intent(in) :: h_layer(nx, ny, nz), z_centre(nx, ny, nz)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz), dpdy_face(nx, ny + 1, nz)
      integer :: i, j, k

      do concurrent(k=1:nz, j=1:ny, i=2:nx)
         if (min(h_layer(i - 1, j, k), h_layer(i, j, k)) <= vtol) then
            if (min(z_centre(i - 1, j, k) + 0.5_wp*h_layer(i - 1, j, k), &
                    z_centre(i, j, k) + 0.5_wp*h_layer(i, j, k)) <= &
                max(z_centre(i - 1, j, k) - 0.5_wp*h_layer(i - 1, j, k), &
                    z_centre(i, j, k) - 0.5_wp*h_layer(i, j, k))) then
               dpdx_face(i, j, k) = 0.0_wp
            end if
         end if
      end do
      do concurrent(k=1:nz, j=2:ny, i=1:nx)
         if (min(h_layer(i, j - 1, k), h_layer(i, j, k)) <= vtol) then
            if (min(z_centre(i, j - 1, k) + 0.5_wp*h_layer(i, j - 1, k), &
                    z_centre(i, j, k) + 0.5_wp*h_layer(i, j, k)) <= &
                max(z_centre(i, j - 1, k) - 0.5_wp*h_layer(i, j - 1, k), &
                    z_centre(i, j, k) - 0.5_wp*h_layer(i, j, k))) then
               dpdy_face(i, j, k) = 0.0_wp
            end if
         end if
      end do
   end subroutine pgf_gate_impl

   subroutine pgf_apply_impl(nx_face, ny_uface, nx_vface, ny_face, nz, dt, dpdx_face, dpdy_face, &
                             u_face_x_layer, v_face_y_layer)
      !! Flat explicit-shape impl of `ocean_pressure_force_apply` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components). Launches on OpenACC
      !! queue 1 without waiting (the shim waits); not `pure` (async directive).
      integer, intent(in) :: nx_face, ny_uface, nx_vface, ny_face, nz
      real(wp), intent(in) :: dt
      real(wp), intent(in) :: dpdx_face(nx_face, ny_uface, nz), dpdy_face(nx_vface, ny_face, nz)
      real(wp), intent(inout) :: u_face_x_layer(nx_face, ny_uface, nz)
      real(wp), intent(inout) :: v_face_y_layer(nx_vface, ny_face, nz)
      integer :: i, j, k

      !$acc kernels async(1)
      do concurrent(k=1:nz, j=1:ny_uface, i=1:nx_face)
         u_face_x_layer(i, j, k) = u_face_x_layer(i, j, k) + &
                                   dt*dpdx_face(i, j, k)
      end do
      do concurrent(k=1:nz, j=1:ny_face, i=1:nx_vface)
         v_face_y_layer(i, j, k) = v_face_y_layer(i, j, k) + &
                                   dt*dpdy_face(i, j, k)
      end do
      !$acc end kernels
   end subroutine pgf_apply_impl

   pure subroutine compute_gprime_impl(h_layer, b, dpdx_face, dpdy_face, &
                                       gfs, gint, idxCu, idyCv, nx, ny, nz)
       !! Reduced-gravity / gprime PGF for NK = 2. k = 1 is the bottom (heavier), k = nz = 2
       !! the surface. `b(i, j)` is bathymetric depth (positive down), and grad(eta) =
       !! grad(h_1 + h_2) - grad(b): without the grad(b) term the bathymetry gradient
       !! dominates on shelf-break configurations.
       !!   a_top = -g_FS * grad(eta);  a_bot = -g_FS * grad(eta) - g'_int * grad(e), e = h_1 - b
       !! The same grad(b) subtraction applies to `e`: over a sloping bed a flat resting
       !! interface has grad(h_1) = grad(b), so differencing h_1 alone spins up a spurious
       !! g'_int * grad(b). u-face gradient `(f(i,j) - f(i-1,j)) * idxCu(i,j)`, mirror for v.
       !! Higher k stays zero, so a no-op for NK > 2.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: gfs, gint
      real(wp), intent(in)    :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: b(nx, ny)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz)
      real(wp), intent(inout) :: dpdy_face(nx, ny + 1, nz)
      integer :: i, j, k
      real(wp) :: sum_h_left, sum_h_right, sum_h_below, sum_h_above
      real(wp) :: db_dx, db_dy
      real(wp) :: dssh_dx, dssh_dy, dhbot_dx, dhbot_dy

      ! Zero everything first.  Then fill k = 1 and k = 2 explicitly.
      do concurrent(k=1:nz, j=1:ny, i=1:nx + 1)
         dpdx_face(i, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz, j=1:ny + 1, i=1:nx)
         dpdy_face(i, j, k) = 0.0_wp
      end do

      if (nz < 2) return

      ! u-face (east): two adjacent cells (i-1, j) and (i, j).
      do concurrent(j=1:ny, i=2:nx) &
         local(sum_h_left, sum_h_right, db_dx, dssh_dx, dhbot_dx)
         sum_h_left = h_layer(i - 1, j, 1) + h_layer(i - 1, j, 2)
         sum_h_right = h_layer(i, j, 1) + h_layer(i, j, 2)
         db_dx = (b(i, j) - b(i - 1, j))*idxCu(i, j)
         dssh_dx = (sum_h_right - sum_h_left)*idxCu(i, j) - db_dx
         dhbot_dx = (h_layer(i, j, 1) - h_layer(i - 1, j, 1))*idxCu(i, j) - db_dx
         dpdx_face(i, j, 2) = -gfs*dssh_dx                 ! top layer (k=nz=2)
         dpdx_face(i, j, 1) = -gfs*dssh_dx - gint*dhbot_dx  ! bottom layer (k=1)
      end do

      ! v-face (north): two adjacent cells (i, j-1) and (i, j).
      do concurrent(j=2:ny, i=1:nx) &
         local(sum_h_below, sum_h_above, db_dy, dssh_dy, dhbot_dy)
         sum_h_below = h_layer(i, j - 1, 1) + h_layer(i, j - 1, 2)
         sum_h_above = h_layer(i, j, 1) + h_layer(i, j, 2)
         db_dy = (b(i, j) - b(i, j - 1))*idyCv(i, j)
         dssh_dy = (sum_h_above - sum_h_below)*idyCv(i, j) - db_dy
         dhbot_dy = (h_layer(i, j, 1) - h_layer(i, j - 1, 1))*idyCv(i, j) - db_dy
         dpdy_face(i, j, 2) = -gfs*dssh_dy
         dpdy_face(i, j, 1) = -gfs*dssh_dy - gint*dhbot_dy
      end do
   end subroutine compute_gprime_impl

   pure subroutine compute_fv_mom6_impl(h_layer, rho_layer, b, &
                                        e_face, pa, intz_dpa, &
                                        intx_pa, inty_pa, &
                                        intx_dpa, inty_dpa, &
                                        dpdx_face, dpdy_face, &
                                        rho0, rho_ref, h_neglect, &
                                        gfs_scale, mass_weight, exact_face, &
                                        p_top, p_top_in_bc, &
                                        idxCu, idyCv, nx, ny, nz)
       !! Hydrostatic per-layer PGF, a port of MOM6's `PressureForce_FV_Bouss` (Boussinesq,
       !! per-layer Rlay). Pass 1 (per column): `e_face` interface heights (positive up), the
       !! surface seed `pa(nz+1) = rho_ref*g*eta` (plus `p_top` when `p_top_in_bc`), then `pa`
       !! and `intz_dpa` marching down. Pass 2 (per face): `intx_pa` / `intx_dpa`. Pass 3: PFu/PFv
       !! with divisor `h_L + h_R + h_neglect`. Our k=1 is the bed; MOM6's k_mom6 = 1 is the
       !! surface, so ours is k = nz + 1 - k_mom6. Wall faces get zero. With `mass_weight`,
       !! unequal-depth faces need the face-interpolated `dz = 0.5*(h_L+h_R)` for both samples,
       !! or the shelf-break cancellation vanishes. A depth-uniform `p_top` acts as
       !! -(1/rho_0)*grad(dp) in every layer; the split barotropic solve absorbs it, so do not
       !! double-count it on the `eta_forcing` seam.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: rho_layer(nx, ny, nz)
      real(wp), intent(in)    :: b(nx, ny)
      real(wp), intent(inout) :: e_face(nx, ny, nz + 1)
      real(wp), intent(inout) :: pa(nx, ny, nz + 1)
      real(wp), intent(inout) :: intz_dpa(nx, ny, nz)
      real(wp), intent(inout) :: intx_pa(nx + 1, ny, nz + 1)
      real(wp), intent(inout) :: inty_pa(nx, ny + 1, nz + 1)
      real(wp), intent(inout) :: intx_dpa(nx + 1, ny, nz)
      real(wp), intent(inout) :: inty_dpa(nx, ny + 1, nz)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz)
      real(wp), intent(inout) :: dpdy_face(nx, ny + 1, nz)
      real(wp), intent(in)    :: rho0, rho_ref, h_neglect, gfs_scale
      logical, intent(in)    :: mass_weight
      logical, intent(in)    :: exact_face
         !! Pass 2 takes the exact integral `linear_dpa_face` instead of the two-column average.
      real(wp), intent(in)    :: p_top(nx, ny)
         !! Top-of-column pressure (Pa, `>= 0`), `multilayer_state_t%p_top`.
         !! Consulted only when `p_top_in_bc`; the zero array otherwise.
      logical, intent(in)    :: p_top_in_bc
         !! Add `p_top` to the Pass-1 surface BC. `.false.` ⇒ the
         !! assignment is character-for-character the pre-knob one ⇒
         !! bit-identical (same branch-on-a-scalar-knob shape as
         !! `mass_weight` in Pass 2).
      real(wp), intent(in)    :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)

      integer  :: i, j, k
      real(wp) :: inv_rho0, eta, rho_anom, dpa_kk
      real(wp) :: dpa_L, dpa_R, h_L, h_R, e_bot_L, e_bot_R
      real(wp) :: pa_h_intz_L, pa_h_intz_R, numer, denom
      real(wp) :: dM_coeff, ddM_dx, ddM_dy
      real(wp) :: hwght, hwl, hwr, idenom_hw, hwt_ll, hwt_lr, hwt_rr, hwt_rl
      real(wp) :: rho_face_l, rho_face_r, ra_l, ra_r

      inv_rho0 = 1.0_wp/rho0

      ! ---- Pass 1: per-column build of e_face, pa, intz_dpa ----
      do concurrent(j=1:ny, i=1:nx) local(k, eta, rho_anom, dpa_kk)
         e_face(i, j, 1) = -b(i, j)
         do k = 1, nz
            e_face(i, j, k + 1) = e_face(i, j, k) + h_layer(i, j, k)
         end do
         eta = e_face(i, j, nz + 1)
         if (p_top_in_bc) then
            pa(i, j, nz + 1) = rho_ref*GRAVITY*eta + p_top(i, j)
         else
            pa(i, j, nz + 1) = rho_ref*GRAVITY*eta
         end if
         do k = nz, 1, -1
            rho_anom = rho_layer(i, j, k) - rho_ref
            dpa_kk = rho_anom*GRAVITY*h_layer(i, j, k)
            pa(i, j, k) = pa(i, j, k + 1) + dpa_kk
            intz_dpa(i, j, k) = 0.5_wp*dpa_kk*h_layer(i, j, k)
         end do
      end do

      ! ---- Pass 2a: u-face horizontal integrals ----
      ! Two loop copies: a branch inside one loop changed the last bits of the default answer.
      if (exact_face) then
         do concurrent(j=1:ny, i=2:nx) local(k, hwt_ll, hwt_lr, hwt_rr, hwt_rl, ra_l, ra_r)
            intx_pa(i, j, nz + 1) = 0.5_wp*(pa(i - 1, j, nz + 1) + pa(i, j, nz + 1))
            do k = nz, 1, -1
               call fv_mom6_mass_weights(mass_weight, e_face(i - 1, j, 1), e_face(i, j, 1), &
                                         e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                         h_layer(i - 1, j, k), h_layer(i, j, k), h_neglect, &
                                         hwt_ll, hwt_lr, hwt_rr, hwt_rl)
               ra_l = rho_layer(i - 1, j, k) - rho_ref
               ra_r = rho_layer(i, j, k) - rho_ref
               intx_dpa(i, j, k) = linear_dpa_face(h_layer(i - 1, j, k), h_layer(i, j, k), ra_l, ra_r, &
                                                   hwt_ll*ra_l + hwt_lr*ra_r, &
                                                   hwt_rl*ra_l + hwt_rr*ra_r, &
                                                   hwt_lr + hwt_rl > 0.0_wp)
               intx_pa(i, j, k) = intx_pa(i, j, k + 1) + intx_dpa(i, j, k)
            end do
         end do
      else
         do concurrent(j=1:ny, i=2:nx) local(k, dpa_L, dpa_R, hwght, hwl, hwr, &
                                             idenom_hw, hwt_ll, hwt_lr, hwt_rr, hwt_rl, &
                                             rho_face_l, rho_face_r)
            intx_pa(i, j, nz + 1) = 0.5_wp*(pa(i - 1, j, nz + 1) + pa(i, j, nz + 1))
            do k = nz, 1, -1
               ! hWght: hydrostatic-inconsistency measure at this u-face for
               ! layer k.  Bed height = e_face(.,1); layer-k top = e_face(.,k+1).
               ! MOM6 form: max(0, bed_R - top_L, bed_L - top_R).
               hwght = 0.0_wp
               if (mass_weight) then
                  hwght = max(0.0_wp, &
                              e_face(i, j, 1) - e_face(i - 1, j, k + 1), &
                              e_face(i - 1, j, 1) - e_face(i, j, k + 1))
               end if
               if (hwght > 0.0_wp) then
                  ! Hydrostatically-inconsistent face: blend the layer
                  ! density toward the thinner column (MOM6 hWt_*) and
                  ! integrate with the face-interpolated thickness
                  ! dz = 0.5·(h_L + h_R).  The interpolated thickness is
                  ! what makes the blend non-trivial — the plain per-cell
                  ! form `0.5·g·(ρ_L'·h_L + ρ_R'·h_R)` is invariant under
                  ! the (Σρh-conserving) hWt blend, so the cancellation
                  ! only appears when the SAME dz multiplies both samples
                  ! (MOM6 `dz_x · rho_anom`).
                  hwl = h_layer(i - 1, j, k) + h_neglect
                  hwr = h_layer(i, j, k) + h_neglect
                  hwght = hwght*((hwl - hwr)/(hwl + hwr))**2
                  idenom_hw = 1.0_wp/(hwght*(hwr + hwl) + hwl*hwr)
                  hwt_ll = (hwght*hwl + hwr*hwl)*idenom_hw
                  hwt_lr = (hwght*hwr)*idenom_hw
                  hwt_rr = (hwght*hwr + hwr*hwl)*idenom_hw
                  hwt_rl = (hwght*hwl)*idenom_hw
                  rho_face_l = hwt_ll*rho_layer(i - 1, j, k) + hwt_lr*rho_layer(i, j, k)
                  rho_face_r = hwt_rl*rho_layer(i - 1, j, k) + hwt_rr*rho_layer(i, j, k)
                  dpa_L = (rho_face_l - rho_ref)*GRAVITY* &
                          (0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k)))
                  dpa_R = (rho_face_r - rho_ref)*GRAVITY* &
                          (0.5_wp*(h_layer(i - 1, j, k) + h_layer(i, j, k)))
               else
                  ! Aligned / equal-depth face: exact layer-midpoint
                  ! average (bit-identical to the pre-knob FV_MOM6 form).
                  dpa_L = (rho_layer(i - 1, j, k) - rho_ref)*GRAVITY*h_layer(i - 1, j, k)
                  dpa_R = (rho_layer(i, j, k) - rho_ref)*GRAVITY*h_layer(i, j, k)
               end if
               intx_dpa(i, j, k) = 0.5_wp*(dpa_L + dpa_R)
               intx_pa(i, j, k) = intx_pa(i, j, k + 1) + intx_dpa(i, j, k)
            end do
         end do
      end if
      do concurrent(k=1:nz, j=1:ny)
         intx_dpa(1, j, k) = 0.0_wp
         intx_dpa(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, j=1:ny)
         intx_pa(1, j, k) = 0.0_wp
         intx_pa(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 2b: v-face horizontal integrals ----
      if (exact_face) then
         do concurrent(j=2:ny, i=1:nx) local(k, hwt_ll, hwt_lr, hwt_rr, hwt_rl, ra_l, ra_r)
            inty_pa(i, j, nz + 1) = 0.5_wp*(pa(i, j - 1, nz + 1) + pa(i, j, nz + 1))
            do k = nz, 1, -1
               call fv_mom6_mass_weights(mass_weight, e_face(i, j - 1, 1), e_face(i, j, 1), &
                                         e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                         h_layer(i, j - 1, k), h_layer(i, j, k), h_neglect, &
                                         hwt_ll, hwt_lr, hwt_rr, hwt_rl)
               ra_l = rho_layer(i, j - 1, k) - rho_ref
               ra_r = rho_layer(i, j, k) - rho_ref
               inty_dpa(i, j, k) = linear_dpa_face(h_layer(i, j - 1, k), h_layer(i, j, k), ra_l, ra_r, &
                                                   hwt_ll*ra_l + hwt_lr*ra_r, &
                                                   hwt_rl*ra_l + hwt_rr*ra_r, &
                                                   hwt_lr + hwt_rl > 0.0_wp)
               inty_pa(i, j, k) = inty_pa(i, j, k + 1) + inty_dpa(i, j, k)
            end do
         end do
      else
         do concurrent(j=2:ny, i=1:nx) local(k, dpa_L, dpa_R, hwght, hwl, hwr, &
                                             idenom_hw, hwt_ll, hwt_lr, hwt_rr, hwt_rl, &
                                             rho_face_l, rho_face_r)
            inty_pa(i, j, nz + 1) = 0.5_wp*(pa(i, j - 1, nz + 1) + pa(i, j, nz + 1))
            do k = nz, 1, -1
               hwght = 0.0_wp
               if (mass_weight) then
                  hwght = max(0.0_wp, &
                              e_face(i, j, 1) - e_face(i, j - 1, k + 1), &
                              e_face(i, j - 1, 1) - e_face(i, j, k + 1))
               end if
               if (hwght > 0.0_wp) then
                  ! Hydrostatically-inconsistent face: hWt density blend +
                  ! face-interpolated thickness (see Pass 2a comment).
                  hwl = h_layer(i, j - 1, k) + h_neglect
                  hwr = h_layer(i, j, k) + h_neglect
                  hwght = hwght*((hwl - hwr)/(hwl + hwr))**2
                  idenom_hw = 1.0_wp/(hwght*(hwr + hwl) + hwl*hwr)
                  hwt_ll = (hwght*hwl + hwr*hwl)*idenom_hw
                  hwt_lr = (hwght*hwr)*idenom_hw
                  hwt_rr = (hwght*hwr + hwr*hwl)*idenom_hw
                  hwt_rl = (hwght*hwl)*idenom_hw
                  rho_face_l = hwt_ll*rho_layer(i, j - 1, k) + hwt_lr*rho_layer(i, j, k)
                  rho_face_r = hwt_rl*rho_layer(i, j - 1, k) + hwt_rr*rho_layer(i, j, k)
                  dpa_L = (rho_face_l - rho_ref)*GRAVITY* &
                          (0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k)))
                  dpa_R = (rho_face_r - rho_ref)*GRAVITY* &
                          (0.5_wp*(h_layer(i, j - 1, k) + h_layer(i, j, k)))
               else
                  ! Aligned / equal-depth face: exact layer-midpoint average.
                  dpa_L = (rho_layer(i, j - 1, k) - rho_ref)*GRAVITY*h_layer(i, j - 1, k)
                  dpa_R = (rho_layer(i, j, k) - rho_ref)*GRAVITY*h_layer(i, j, k)
               end if
               inty_dpa(i, j, k) = 0.5_wp*(dpa_L + dpa_R)
               inty_pa(i, j, k) = inty_pa(i, j, k + 1) + inty_dpa(i, j, k)
            end do
         end do
      end if
      do concurrent(k=1:nz, i=1:nx)
         inty_dpa(i, 1, k) = 0.0_wp
         inty_dpa(i, ny + 1, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, i=1:nx)
         inty_pa(i, 1, k) = 0.0_wp
         inty_pa(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 3: PFu assembly ----
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i - 1, j, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i - 1, j, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i - 1, j, k + 1)*h_L + intz_dpa(i - 1, j, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*intx_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*intx_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdx_face(i, j, k) = numer*(2.0_wp*inv_rho0*idxCu(i, j))/denom
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 4: PFv assembly ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i, j - 1, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i, j - 1, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i, j - 1, k + 1)*h_L + intz_dpa(i, j - 1, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*inty_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*inty_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdy_face(i, j, k) = numer*(2.0_wp*inv_rho0*idyCv(i, j))/denom
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 5: Montgomery dM correction (MOM6 GFS_scale) ----
      ! Subtracts `(1 - gfs_scale)*(g/rho_0)*rho_surf*grad(eta)` from every layer's PGF
      ! (rho_surf = Rlay(top), as in MOM6), so the slow tendency carries only
      ! `gfs_scale*g*grad(eta)`; the BT substep uses `g_bt = gfs_scale*GRAVITY`.
      ! Depth-independent, so BT mass-flux invariance holds. No-op at `gfs_scale = 1`
      ! (within tolerance), so the default is bit-identical.
      if (gfs_scale < 1.0_wp - 1.0e-12_wp) then
         dM_coeff = (gfs_scale - 1.0_wp)*GRAVITY*inv_rho0
         do concurrent(k=1:nz, j=1:ny, i=2:nx) local(ddM_dx)
            ddM_dx = dM_coeff*(rho_layer(i, j, nz)*e_face(i, j, nz + 1) &
                               - rho_layer(i - 1, j, nz)*e_face(i - 1, j, nz + 1))*idxCu(i, j)
            dpdx_face(i, j, k) = dpdx_face(i, j, k) - ddM_dx
         end do
         do concurrent(k=1:nz, j=2:ny, i=1:nx) local(ddM_dy)
            ddM_dy = dM_coeff*(rho_layer(i, j, nz)*e_face(i, j, nz + 1) &
                               - rho_layer(i, j - 1, nz)*e_face(i, j - 1, nz + 1))*idyCv(i, j)
            dpdy_face(i, j, k) = dpdy_face(i, j, k) - ddM_dy
         end do
      end if
   end subroutine compute_fv_mom6_impl

   pure subroutine compute_fv_mom6_reconstruct_impl(h_layer, hS, hT, b, eos, &
                                                    S_t, S_b, T_t, T_b, &
                                                    conc_T, conc_S, &
                                                    e_face, pa, intz_dpa, &
                                                    intx_pa, inty_pa, &
                                                    intx_dpa, inty_dpa, &
                                                    dpdx_face, dpdy_face, &
                                                    rho0, rho_ref, h_neglect, &
                                                    gfs_scale, recon_scheme, &
                                                    p_top, p_top_in_bc, &
                                                    idxCu, idyCv, nx, ny, nz)
       !! FV_MOM6 PGF with in-layer T/S reconstruction: the Pass 3-5 face assembly of
       !! `compute_fv_mom6_impl`, with both integrals from the reconstructed sub-layer T/S profile.
       !! Pass 1: 5-point vertical Boole quadrature of the PLM/PPM profile. Pass 2: 5-point
       !! horizontal Boole (`boole_dpa_face`) in place of the two-column trapezoid. Both are
       !! needed: with a linear EOS and T/S linear in z the PGF vanishes to round-off for any
       !! geometry (Adcroft, Hallberg & Harrison 2008). `mass_weight` is not applied (it needs a
       !! per-cell density); boundary layers use `boundary_edges_linear`. `p_top_in_bc` enters the
       !! same surface BC, but this branch's in-layer EOS pressure (`p = -g*rho_0*z`) is not
       !! offset by `p_top`; that is why `validate_config` refuses `[ocean.psurf] in_eos` here.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: hS(nx, ny, nz)
         !! Salinity concentration (psu); a filler reads its donor's.
      real(wp), intent(in)    :: hT(nx, ny, nz)
         !! Temperature concentration (degC); a filler reads its donor's.
      real(wp), intent(in)    :: b(nx, ny)
      type(eos_t), intent(in) :: eos
      real(wp), intent(inout) :: S_t(nx, ny, nz), S_b(nx, ny, nz)
      real(wp), intent(inout) :: T_t(nx, ny, nz), T_b(nx, ny, nz)
      real(wp), intent(inout) :: conc_T(nx, ny, nz), conc_S(nx, ny, nz)
         !! Layer-mean T / S as every pass below reads them (Pass C).
      real(wp), intent(inout) :: e_face(nx, ny, nz + 1)
      real(wp), intent(inout) :: pa(nx, ny, nz + 1)
      real(wp), intent(inout) :: intz_dpa(nx, ny, nz)
      real(wp), intent(inout) :: intx_pa(nx + 1, ny, nz + 1)
      real(wp), intent(inout) :: inty_pa(nx, ny + 1, nz + 1)
      real(wp), intent(inout) :: intx_dpa(nx + 1, ny, nz)
      real(wp), intent(inout) :: inty_dpa(nx, ny + 1, nz)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz)
      real(wp), intent(inout) :: dpdy_face(nx, ny + 1, nz)
      real(wp), intent(in)    :: rho0, rho_ref, h_neglect, gfs_scale
      integer, intent(in)    :: recon_scheme
      real(wp), intent(in)    :: p_top(nx, ny)
         !! Top-of-column pressure (Pa, `>= 0`), `multilayer_state_t%p_top`.
      logical, intent(in)    :: p_top_in_bc
         !! Add `p_top` to the Pass-1 surface BC (`.false.` ⇒ bit-identical).
      real(wp), intent(in)    :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)

      integer  :: i, j, k
      real(wp) :: inv_rho0, dpa_kk, intz_kk
      real(wp) :: h_L, h_R, e_bot_L, e_bot_R
      real(wp) :: t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R
      real(wp) :: pa_h_intz_L, pa_h_intz_R, numer, denom
      real(wp) :: dM_coeff, ddM_dx, ddM_dy
      logical  :: parabolic
      integer  :: km2, km1, kp1, kp2, k_top_c, k_don_c
      integer  :: eos_variant
      logical  :: cons

      inv_rho0 = 1.0_wp/rho0
      parabolic = (recon_scheme == PGF_RECON_PPM)
      eos_variant = eos%variant
      cons = eos%ts_convention == TS_CONS_ABS

      ! ---- Pass C (per column): the layer-mean T/S every pass reads ----
      ! The stored `T` on a live layer; on a vanished (filler) layer, its donor's: the
      ! nearest live layer above, or the topmost live layer for a run reaching the column
      ! top, and 0 in a column with no live layer. A filler keeps its last concentration,
      ! which is only safe multiplied by the filler's own thickness. The cross-face Boole
      ! integral interpolates over the live thickness, so using a filler's own value there
      ! integrates the wrong salinity over live water at an open z-like step.
      do concurrent(j=1:ny, i=1:nx) local(k, k_top_c, k_don_c)
         k_top_c = 0
         do k = nz, 1, -1
            if (rdb_vl_is_live(h_layer(i, j, k))) then
               k_top_c = k
               exit
            end if
         end do
         if (k_top_c == 0) then
            do k = 1, nz
               conc_T(i, j, k) = 0.0_wp
               conc_S(i, j, k) = 0.0_wp
            end do
         else
            k_don_c = k_top_c
            do k = nz, 1, -1
               if (rdb_vl_is_live(h_layer(i, j, k))) k_don_c = k
               conc_T(i, j, k) = hT(i, j, k_don_c)
               conc_S(i, j, k) = hS(i, j, k_don_c)
            end do
         end if
      end do

      ! ---- Pass 0: PLM/PPM T/S edge values, one thread per cell ----
      ! A layer's edges come from its own short vertical stencil of layer
      ! means (k-1..k+1 for PLM, k-2..k+2 for PPM), so this is a 3-D
      ! `do concurrent`; the per-column form built seven column-length
      ! stacks per thread in device local memory.  The means are Pass C's
      ! `conc_T`/`conc_S` (the donor's on a vanished layer).  Stencil
      ! indices outside the column are clamped into it; the boundary
      ! branches that would read them do not.  Done as its own pass so the
      ! quadrature passes below read clean edge arrays.
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(km2, km1, kp1, kp2)
         km2 = max(k - 2, 1)
         km1 = max(k - 1, 1)
         kp1 = min(k + 1, nz)
         kp2 = min(k + 2, nz)
         if (parabolic) then
            call ppm_edges_layer(k, nz, h_layer(i, j, km2), h_layer(i, j, km1), &
                                 h_layer(i, j, k), h_layer(i, j, kp1), h_layer(i, j, kp2), &
                                 conc_S(i, j, km2), &
                                 conc_S(i, j, km1), &
                                 conc_S(i, j, k), &
                                 conc_S(i, j, kp1), &
                                 conc_S(i, j, kp2), &
                                 conc_T(i, j, km2), &
                                 conc_T(i, j, km1), &
                                 conc_T(i, j, k), &
                                 conc_T(i, j, kp1), &
                                 conc_T(i, j, kp2), &
                                 S_t(i, j, k), S_b(i, j, k), T_t(i, j, k), T_b(i, j, k))
         else
            call plm_edges_layer(k, nz, h_layer(i, j, km1), h_layer(i, j, k), h_layer(i, j, kp1), &
                                 conc_S(i, j, km1), &
                                 conc_S(i, j, k), &
                                 conc_S(i, j, kp1), &
                                 S_t(i, j, k), S_b(i, j, k))
            call plm_edges_layer(k, nz, h_layer(i, j, km1), h_layer(i, j, k), h_layer(i, j, kp1), &
                                 conc_T(i, j, km1), &
                                 conc_T(i, j, k), &
                                 conc_T(i, j, kp1), &
                                 T_t(i, j, k), T_b(i, j, k))
         end if
      end do

      ! ---- Pass 1: e_face, pa, intz_dpa via Boole quadrature ----
      ! The reconstructed `dpa(k)` marches the pa stack; `intz_dpa(k)` is the first-moment
      ! piece. Passes 1b and 2 have one loop copy per EOS, selected outside the loops, with
      ! the same sub-points, weights and summation order in each copy so the copies stay
      ! bit-identical. Wright and Roquet use their Boole twins; the linear EOS takes the
      ! generic `eos_density_point` rule.
      do concurrent(j=1:ny, i=1:nx) local(k)
         e_face(i, j, 1) = -b(i, j)
         do k = 1, nz
            e_face(i, j, k + 1) = e_face(i, j, k) + h_layer(i, j, k)
         end do
         if (p_top_in_bc) then
            pa(i, j, nz + 1) = rho_ref*GRAVITY*e_face(i, j, nz + 1) + p_top(i, j)
         else
            pa(i, j, nz + 1) = rho_ref*GRAVITY*e_face(i, j, nz + 1)
         end if
      end do
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk)
            call boole_dpa_intz_layer_wright(rho0, rho_ref, &
                                             e_face(i, j, k + 1), h_layer(i, j, k), &
                                             T_t(i, j, k), T_b(i, j, k), &
                                             conc_T(i, j, k), &
                                             S_t(i, j, k), S_b(i, j, k), &
                                             conc_S(i, j, k), &
                                             parabolic, dpa_kk, intz_kk)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk)
            call roquet_recon_dpa_intz(rho0, rho_ref, &
                                       e_face(i, j, k + 1), h_layer(i, j, k), &
                                       T_t(i, j, k), T_b(i, j, k), &
                                       conc_T(i, j, k), &
                                       S_t(i, j, k), S_b(i, j, k), &
                                       conc_S(i, j, k), &
                                       parabolic, dpa_kk, intz_kk, cons)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_RHO) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk)
            call roquet_rho_recon_dpa_intz(rho0, rho_ref, &
                                           e_face(i, j, k + 1), h_layer(i, j, k), &
                                           T_t(i, j, k), T_b(i, j, k), &
                                           conc_T(i, j, k), &
                                           S_t(i, j, k), S_b(i, j, k), &
                                           conc_S(i, j, k), &
                                           parabolic, dpa_kk, intz_kk, cons)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk)
            call boole_dpa_intz_layer(eos, rho0, rho_ref, &
                                      e_face(i, j, k + 1), h_layer(i, j, k), &
                                      T_t(i, j, k), T_b(i, j, k), &
                                      conc_T(i, j, k), &
                                      S_t(i, j, k), S_b(i, j, k), &
                                      conc_S(i, j, k), &
                                      parabolic, dpa_kk, intz_kk)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      end if
      do concurrent(j=1:ny, i=1:nx) local(k)
         do k = nz, 1, -1
            pa(i, j, k) = pa(i, j, k + 1) + pa(i, j, k)
         end do
      end do

      ! ---- Pass 2a: u-face horizontal integrals ----
      ! The along-face mean of the layer pressure increment, by the 5-point
      ! cross-face Boole quadrature of `boole_dpa_face` (sub-columns at the
      ! INTERPOLATED interface height with interpolated T/S).  The
      ! two-column trapezoid `0.5*(dpa_L + dpa_R)` this replaces is exact
      ! only for a pressure linear in x along the edge; under a tilted
      ! interface it leaves the sigma second-kind curvature residual at
      ! every interface — see the `boole_dpa_face` docstring.
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call boole_dpa_face_wright(rho0, rho_ref, &
                                       e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                       h_layer(i - 1, j, k), h_layer(i, j, k), &
                                       T_t(i - 1, j, k), T_b(i - 1, j, k), t_m_L, &
                                       T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                       S_t(i - 1, j, k), S_b(i - 1, j, k), s_m_L, &
                                       S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                       dpa_L, dpa_R, parabolic, dpa_kk)
            intx_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_recon_dpa_face(rho0, rho_ref, &
                                       e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                       h_layer(i - 1, j, k), h_layer(i, j, k), &
                                       T_t(i - 1, j, k), T_b(i - 1, j, k), t_m_L, &
                                       T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                       S_t(i - 1, j, k), S_b(i - 1, j, k), s_m_L, &
                                       S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                       dpa_L, dpa_R, parabolic, dpa_kk, cons)
            intx_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_RHO) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_rho_recon_dpa_face(rho0, rho_ref, &
                                           e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                           h_layer(i - 1, j, k), h_layer(i, j, k), &
                                           T_t(i - 1, j, k), T_b(i - 1, j, k), t_m_L, &
                                           T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                           S_t(i - 1, j, k), S_b(i - 1, j, k), s_m_L, &
                                           S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                           dpa_L, dpa_R, parabolic, dpa_kk, cons)
            intx_dpa(i, j, k) = dpa_kk
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call boole_dpa_face(eos, rho0, rho_ref, &
                                e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                h_layer(i - 1, j, k), h_layer(i, j, k), &
                                T_t(i - 1, j, k), T_b(i - 1, j, k), t_m_L, &
                                T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                S_t(i - 1, j, k), S_b(i - 1, j, k), s_m_L, &
                                S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                dpa_L, dpa_R, parabolic, dpa_kk)
            intx_dpa(i, j, k) = dpa_kk
         end do
      end if
      ! Column scan of the face integrals (cheap; the EOS work above is
      ! 3-D parallel).
      do concurrent(j=1:ny, i=2:nx) local(k)
         intx_pa(i, j, nz + 1) = 0.5_wp*(pa(i - 1, j, nz + 1) + pa(i, j, nz + 1))
         do k = nz, 1, -1
            intx_pa(i, j, k) = intx_pa(i, j, k + 1) + intx_dpa(i, j, k)
         end do
      end do
      do concurrent(k=1:nz, j=1:ny)
         intx_dpa(1, j, k) = 0.0_wp
         intx_dpa(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, j=1:ny)
         intx_pa(1, j, k) = 0.0_wp
         intx_pa(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 2b: v-face horizontal integrals ----
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call boole_dpa_face_wright(rho0, rho_ref, &
                                       e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                       h_layer(i, j - 1, k), h_layer(i, j, k), &
                                       T_t(i, j - 1, k), T_b(i, j - 1, k), t_m_L, &
                                       T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                       S_t(i, j - 1, k), S_b(i, j - 1, k), s_m_L, &
                                       S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                       dpa_L, dpa_R, parabolic, dpa_kk)
            inty_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_recon_dpa_face(rho0, rho_ref, &
                                       e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                       h_layer(i, j - 1, k), h_layer(i, j, k), &
                                       T_t(i, j - 1, k), T_b(i, j - 1, k), t_m_L, &
                                       T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                       S_t(i, j - 1, k), S_b(i, j - 1, k), s_m_L, &
                                       S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                       dpa_L, dpa_R, parabolic, dpa_kk, cons)
            inty_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_RHO) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_rho_recon_dpa_face(rho0, rho_ref, &
                                           e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                           h_layer(i, j - 1, k), h_layer(i, j, k), &
                                           T_t(i, j - 1, k), T_b(i, j - 1, k), t_m_L, &
                                           T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                           S_t(i, j - 1, k), S_b(i, j - 1, k), s_m_L, &
                                           S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                           dpa_L, dpa_R, parabolic, dpa_kk, cons)
            inty_dpa(i, j, k) = dpa_kk
         end do
      else
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call boole_dpa_face(eos, rho0, rho_ref, &
                                e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                h_layer(i, j - 1, k), h_layer(i, j, k), &
                                T_t(i, j - 1, k), T_b(i, j - 1, k), t_m_L, &
                                T_t(i, j, k), T_b(i, j, k), t_m_R, &
                                S_t(i, j - 1, k), S_b(i, j - 1, k), s_m_L, &
                                S_t(i, j, k), S_b(i, j, k), s_m_R, &
                                dpa_L, dpa_R, parabolic, dpa_kk)
            inty_dpa(i, j, k) = dpa_kk
         end do
      end if
      do concurrent(j=2:ny, i=1:nx) local(k)
         inty_pa(i, j, nz + 1) = 0.5_wp*(pa(i, j - 1, nz + 1) + pa(i, j, nz + 1))
         do k = nz, 1, -1
            inty_pa(i, j, k) = inty_pa(i, j, k + 1) + inty_dpa(i, j, k)
         end do
      end do
      do concurrent(k=1:nz, i=1:nx)
         inty_dpa(i, 1, k) = 0.0_wp
         inty_dpa(i, ny + 1, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, i=1:nx)
         inty_pa(i, 1, k) = 0.0_wp
         inty_pa(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 3: PFu assembly (identical to compute_fv_mom6_impl) ----
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i - 1, j, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i - 1, j, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i - 1, j, k + 1)*h_L + intz_dpa(i - 1, j, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*intx_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*intx_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdx_face(i, j, k) = numer*(2.0_wp*inv_rho0*idxCu(i, j))/denom
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 4: PFv assembly ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i, j - 1, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i, j - 1, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i, j - 1, k + 1)*h_L + intz_dpa(i, j - 1, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*inty_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*inty_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdy_face(i, j, k) = numer*(2.0_wp*inv_rho0*idyCv(i, j))/denom
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 5: Montgomery dM correction (MOM6 GFS_scale) ----
      ! rho_surf for the dM term is the reconstructed top-edge density of
      ! the surface layer; here we reuse the layer-mean surface density
      ! recovered from dpa(nz) = pa(nz) - pa(nz+1) divided by g*h, which
      ! equals (rho_surf - rho_ref).  Keep the same depth-independent form.
      if (gfs_scale < 1.0_wp - 1.0e-12_wp) then
         dM_coeff = (gfs_scale - 1.0_wp)*GRAVITY*inv_rho0
         do concurrent(k=1:nz, j=1:ny, i=2:nx) local(ddM_dx)
            ddM_dx = dM_coeff*(recon_rho_surf(pa(i, j, nz), pa(i, j, nz + 1), &
                                              h_layer(i, j, nz), rho_ref) &
                               *e_face(i, j, nz + 1) &
                               - recon_rho_surf(pa(i - 1, j, nz), pa(i - 1, j, nz + 1), &
                                                h_layer(i - 1, j, nz), rho_ref) &
                               *e_face(i - 1, j, nz + 1))*idxCu(i, j)
            dpdx_face(i, j, k) = dpdx_face(i, j, k) - ddM_dx
         end do
         do concurrent(k=1:nz, j=2:ny, i=1:nx) local(ddM_dy)
            ddM_dy = dM_coeff*(recon_rho_surf(pa(i, j, nz), pa(i, j, nz + 1), &
                                              h_layer(i, j, nz), rho_ref) &
                               *e_face(i, j, nz + 1) &
                               - recon_rho_surf(pa(i, j - 1, nz), pa(i, j - 1, nz + 1), &
                                                h_layer(i, j - 1, nz), rho_ref) &
                               *e_face(i, j - 1, nz + 1))*idyCv(i, j)
            dpdy_face(i, j, k) = dpdy_face(i, j, k) - ddM_dy
         end do
      end if
   end subroutine compute_fv_mom6_reconstruct_impl

   pure function use_insitu_pcm(pgf, ms, eos) result(yes)
       !! Does the FV_MOM6 constant-by-layer branch take the in-situ density path
       !! (`compute_fv_mom6_insitu_pcm_impl`)? Only when it changes the answer: the knob is on,
       !! an EOS handle and T/S are present, and the EOS depends on pressure. For a linear EOS
       !! `ms%rho_layer` already is the in-situ density (legacy path, bit-identical).
       !! Accepted: Wright (`EOS_VARIANT_WRIGHT_97`) and both Roquet et al. (2015) fits
       !! (`EOS_VARIANT_ROQUET_SPV`, `EOS_VARIANT_ROQUET_RHO`). `configure_ocean_pgf` refuses
       !! Roquet with `fv_wright`, which re-evaluates Wright internally.
      type(ocean_pressure_force_t), intent(in) :: pgf
      type(multilayer_state_t), intent(in) :: ms
      type(eos_t), intent(in), optional :: eos
      logical :: yes
      yes = .false.
      if (.not. pgf%insitu_density) return
      if (.not. present(eos)) return
      if (ms%idx_salinity <= 0 .or. ms%idx_temperature <= 0) return
      yes = eos%variant == EOS_VARIANT_WRIGHT_97 .or. &
            eos%variant == EOS_VARIANT_ROQUET_SPV .or. &
            eos%variant == EOS_VARIANT_ROQUET_RHO
   end function use_insitu_pcm

   pure subroutine compute_fv_mom6_insitu_pcm_impl(h_layer, hS, hT, b, conc_T, conc_S, &
                                                   e_face, pa, intz_dpa, &
                                                   intx_pa, inty_pa, &
                                                   intx_dpa, inty_dpa, &
                                                   dpdx_face, dpdy_face, &
                                                   rho0, rho_ref, h_neglect, &
                                                   gfs_scale, mass_weight, &
                                                   eos_variant, cons, &
                                                   p_top, p_top_in_bc, &
                                                   idxCu, idyCv, nx, ny, nz)
       !! FV_MOM6 PGF, constant-by-layer (PCM) T/S, density at the IN-SITU pressure (MOM6
       !! `PressureForce_FV_Bouss` with `RECONSTRUCT_FOR_PRESSURE = False`). The potential-density
       !! twin `compute_fv_mom6_impl` differences density at one reference pressure, which
       !! understates the deep baroclinic gradient under thermobaricity. Here every density is
       !! `EOS(T, S, p = -g*rho0*z)` at its point of use, integrated by 5-point Boole rules over
       !! a flat sub-layer profile: Pass 1 `dpa` / `intz_dpa` (`boole_dpa_intz_layer`); Pass 2
       !! `intx_dpa` / `inty_dpa` (`boole_dpa_face_pcm`, `hWght` blend when `mass_weight`).
       !! Wright takes the closed-form vertical integral (`wright_pcm_dpa_intz`); the Roquet forms
       !! factor the (T, S) part out of the pressure points. Do not swap in the potential-density
       !! trapezoid: its curvature residual at a tilted interface is the size of the signal.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in)    :: h_layer(nx, ny, nz)
      real(wp), intent(in)    :: hS(nx, ny, nz)
         !! Salinity concentration (psu); a filler reads its donor's.
      real(wp), intent(in)    :: hT(nx, ny, nz)
         !! Temperature concentration (degC); a filler reads its donor's.
      real(wp), intent(in)    :: b(nx, ny)
      real(wp), intent(inout) :: conc_T(nx, ny, nz), conc_S(nx, ny, nz)
         !! Layer-mean T / S as every pass below reads them (Pass C).
      real(wp), intent(inout) :: e_face(nx, ny, nz + 1)
      real(wp), intent(inout) :: pa(nx, ny, nz + 1)
      real(wp), intent(inout) :: intz_dpa(nx, ny, nz)
      real(wp), intent(inout) :: intx_pa(nx + 1, ny, nz + 1)
      real(wp), intent(inout) :: inty_pa(nx, ny + 1, nz + 1)
      real(wp), intent(inout) :: intx_dpa(nx + 1, ny, nz)
      real(wp), intent(inout) :: inty_dpa(nx, ny + 1, nz)
      real(wp), intent(inout) :: dpdx_face(nx + 1, ny, nz)
      real(wp), intent(inout) :: dpdy_face(nx, ny + 1, nz)
      real(wp), intent(in)    :: rho0, rho_ref, h_neglect, gfs_scale
      logical, intent(in)    :: mass_weight
         !! MOM6 `MASS_WEIGHT_IN_PRESSURE_GRADIENT` (near-bottom `hWght`).
      integer, intent(in)    :: eos_variant
          !! `eos%variant`, selected once outside the loops (each variant has its own inlined
          !! loop copies). `use_insitu_pcm` admits exactly three:
          !!   * `EOS_VARIANT_WRIGHT_97`: analytic Wright layer integral (`wright_pcm_dpa_intz`).
          !!   * `EOS_VARIANT_ROQUET_SPV`: 5-point Boole over Roquet (2015) specific volume,
          !!     with the (T, S) part hoisted per sub-column (`roquet_pcm_dpa_intz`).
          !!   * `EOS_VARIANT_ROQUET_RHO`: the same over Roquet (2015) in-situ density, no `1/SV`
          !!     (`roquet_rho_pcm_dpa_intz`).
      logical, intent(in)    :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): the Roquet
         !! branches skip the SR factor and PT->CT conversion.
      real(wp), intent(in)    :: p_top(nx, ny)
         !! Top-of-column pressure (Pa, `>= 0`), `multilayer_state_t%p_top`.
      logical, intent(in)    :: p_top_in_bc
         !! Add `p_top` to the Pass-1 surface BC (`.false.` ⇒ the plain
         !! `rho_ref·g·eta` seed).
      real(wp), intent(in)    :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)

      integer  :: i, j, k
      real(wp) :: inv_rho0, dpa_kk, intz_kk, t_m, s_m
      real(wp) :: t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R
      real(wp) :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
      real(wp) :: h_L, h_R, e_bot_L, e_bot_R
      real(wp) :: pa_h_intz_L, pa_h_intz_R, numer, denom
      real(wp) :: dM_coeff, ddM_dx, ddM_dy
      integer  :: k_top_c, k_don_c

      inv_rho0 = 1.0_wp/rho0

      ! ---- Pass C (per column): the layer-mean T/S every pass reads ----
      ! The stored `T` on a live layer; on a vanished (filler) layer, its donor's: the nearest
      ! live layer above, or the topmost live layer for a run reaching the column top, and 0
      ! in a column with no live layer. A filler keeps its last concentration, which is only
      ! safe multiplied by the filler's own thickness. The cross-face Boole integral
      ! interpolates over the live thickness, so using a filler's own value there integrates
      ! the wrong salinity over live water at an open z-like step.
      do concurrent(j=1:ny, i=1:nx) local(k, k_top_c, k_don_c)
         k_top_c = 0
         do k = nz, 1, -1
            if (rdb_vl_is_live(h_layer(i, j, k))) then
               k_top_c = k
               exit
            end if
         end do
         if (k_top_c == 0) then
            do k = 1, nz
               conc_T(i, j, k) = 0.0_wp
               conc_S(i, j, k) = 0.0_wp
            end do
         else
            k_don_c = k_top_c
            do k = nz, 1, -1
               if (rdb_vl_is_live(h_layer(i, j, k))) k_don_c = k
               conc_T(i, j, k) = hT(i, j, k_don_c)
               conc_S(i, j, k) = hS(i, j, k_don_c)
            end do
         end if
      end do

      ! ---- Pass 1: per-column e_face, pa, intz_dpa (in-situ) ----
      ! Pass 1a (per column): interface heights and the surface seed of
      ! the pressure-anomaly stack.
      do concurrent(j=1:ny, i=1:nx) local(k)
         e_face(i, j, 1) = -b(i, j)
         do k = 1, nz
            e_face(i, j, k + 1) = e_face(i, j, k) + h_layer(i, j, k)
         end do
         if (p_top_in_bc) then
            pa(i, j, nz + 1) = rho_ref*GRAVITY*e_face(i, j, nz + 1) + p_top(i, j)
         else
            pa(i, j, nz + 1) = rho_ref*GRAVITY*e_face(i, j, nz + 1)
         end if
      end do
      ! Pass 1b (3-D parallel): every layer's `dpa` / `intz_dpa`.  `dpa`
      ! is parked in `pa(i, j, k)` and summed by Pass 1c.  Layer by layer
      ! the EOS work is independent; only the stack sum is a recurrence, so
      ! the expensive part no longer runs one thread per COLUMN (115k
      ! threads, latency-bound on the global 1-degree grid) but one per
      ! CELL.
      ! Two loop copies (not a branch inside one kernel) so the analytic
      ! Wright kernel carries none of the Boole path's register pressure.
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk, t_m, s_m)
            t_m = conc_T(i, j, k)
            s_m = conc_S(i, j, k)
            call wright_pcm_dpa_intz(t_m, s_m, e_face(i, j, k + 1), h_layer(i, j, k), &
                                     rho0, rho_ref, dpa_kk, intz_kk)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk, t_m, s_m)
            t_m = conc_T(i, j, k)
            s_m = conc_S(i, j, k)
            call roquet_pcm_dpa_intz(t_m, s_m, e_face(i, j, k + 1), h_layer(i, j, k), &
                                     rho0, rho_ref, dpa_kk, intz_kk, cons)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(dpa_kk, intz_kk, t_m, s_m)
            t_m = conc_T(i, j, k)
            s_m = conc_S(i, j, k)
            call roquet_rho_pcm_dpa_intz(t_m, s_m, e_face(i, j, k + 1), h_layer(i, j, k), &
                                         rho0, rho_ref, dpa_kk, intz_kk, cons)
            pa(i, j, k) = dpa_kk
            intz_dpa(i, j, k) = intz_kk
         end do
      end if
      ! Pass 1c (per column): the pressure-anomaly stack, top down.
      do concurrent(j=1:ny, i=1:nx) local(k)
         do k = nz, 1, -1
            pa(i, j, k) = pa(i, j, k + 1) + pa(i, j, k)
         end do
      end do

      ! ---- Pass 2a: u-face horizontal integrals ----
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i - 1, j, 1), e_face(i, j, 1), &
                                      e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i - 1, j, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call wright_pcm_dpa_face(e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                     h_layer(i - 1, j, k), h_layer(i, j, k), &
                                     t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                     hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk)
            intx_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i - 1, j, 1), e_face(i, j, 1), &
                                      e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i - 1, j, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_pcm_dpa_face(e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                     h_layer(i - 1, j, k), h_layer(i, j, k), &
                                     t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                     hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk, cons)
            intx_dpa(i, j, k) = dpa_kk
         end do
      else
         do concurrent(k=1:nz, j=1:ny, i=2:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i - 1, j, 1), e_face(i, j, 1), &
                                      e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i - 1, j, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i - 1, j, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i - 1, j, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i - 1, j, k) - pa(i - 1, j, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_rho_pcm_dpa_face(e_face(i - 1, j, k + 1), e_face(i, j, k + 1), &
                                         h_layer(i - 1, j, k), h_layer(i, j, k), &
                                         t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                         hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk, cons)
            intx_dpa(i, j, k) = dpa_kk
         end do
      end if
      ! Column scan of the face integrals (cheap; the EOS work above is
      ! 3-D parallel).
      do concurrent(j=1:ny, i=2:nx) local(k)
         intx_pa(i, j, nz + 1) = 0.5_wp*(pa(i - 1, j, nz + 1) + pa(i, j, nz + 1))
         do k = nz, 1, -1
            intx_pa(i, j, k) = intx_pa(i, j, k + 1) + intx_dpa(i, j, k)
         end do
      end do
      do concurrent(k=1:nz, j=1:ny)
         intx_dpa(1, j, k) = 0.0_wp
         intx_dpa(nx + 1, j, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, j=1:ny)
         intx_pa(1, j, k) = 0.0_wp
         intx_pa(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 2b: v-face horizontal integrals ----
      if (eos_variant == EOS_VARIANT_WRIGHT_97) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i, j - 1, 1), e_face(i, j, 1), &
                                      e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i, j - 1, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call wright_pcm_dpa_face(e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                     h_layer(i, j - 1, k), h_layer(i, j, k), &
                                     t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                     hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk)
            inty_dpa(i, j, k) = dpa_kk
         end do
      else if (eos_variant == EOS_VARIANT_ROQUET_SPV) then
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i, j - 1, 1), e_face(i, j, 1), &
                                      e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i, j - 1, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_pcm_dpa_face(e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                     h_layer(i, j - 1, k), h_layer(i, j, k), &
                                     t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                     hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk, cons)
            inty_dpa(i, j, k) = dpa_kk
         end do
      else
         do concurrent(k=1:nz, j=2:ny, i=1:nx) &
            local(dpa_kk, t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            call fv_mom6_mass_weights(mass_weight, e_face(i, j - 1, 1), e_face(i, j, 1), &
                                      e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                      h_layer(i, j - 1, k), h_layer(i, j, k), h_neglect, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl)
            t_m_L = conc_T(i, j - 1, k)
            t_m_R = conc_T(i, j, k)
            s_m_L = conc_S(i, j - 1, k)
            s_m_R = conc_S(i, j, k)
            dpa_L = pa(i, j - 1, k) - pa(i, j - 1, k + 1)
            dpa_R = pa(i, j, k) - pa(i, j, k + 1)
            call roquet_rho_pcm_dpa_face(e_face(i, j - 1, k + 1), e_face(i, j, k + 1), &
                                         h_layer(i, j - 1, k), h_layer(i, j, k), &
                                         t_m_L, t_m_R, s_m_L, s_m_R, dpa_L, dpa_R, &
                                         hwt_ll, hwt_lr, hwt_rr, hwt_rl, rho0, rho_ref, dpa_kk, cons)
            inty_dpa(i, j, k) = dpa_kk
         end do
      end if
      ! Column scan of the face integrals (cheap; the EOS work above is
      ! 3-D parallel).
      do concurrent(j=2:ny, i=1:nx) local(k)
         inty_pa(i, j, nz + 1) = 0.5_wp*(pa(i, j - 1, nz + 1) + pa(i, j, nz + 1))
         do k = nz, 1, -1
            inty_pa(i, j, k) = inty_pa(i, j, k + 1) + inty_dpa(i, j, k)
         end do
      end do
      do concurrent(k=1:nz, i=1:nx)
         inty_dpa(i, 1, k) = 0.0_wp
         inty_dpa(i, ny + 1, k) = 0.0_wp
      end do
      do concurrent(k=1:nz + 1, i=1:nx)
         inty_pa(i, 1, k) = 0.0_wp
         inty_pa(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 3: PFu assembly (identical to compute_fv_mom6_impl) ----
      do concurrent(k=1:nz, j=1:ny, i=2:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i - 1, j, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i - 1, j, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i - 1, j, k + 1)*h_L + intz_dpa(i - 1, j, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*intx_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*intx_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdx_face(i, j, k) = numer*(2.0_wp*inv_rho0*idxCu(i, j))/denom
      end do
      do concurrent(k=1:nz, j=1:ny)
         dpdx_face(1, j, k) = 0.0_wp
         dpdx_face(nx + 1, j, k) = 0.0_wp
      end do

      ! ---- Pass 4: PFv assembly ----
      do concurrent(k=1:nz, j=2:ny, i=1:nx) &
         local(h_L, h_R, e_bot_L, e_bot_R, pa_h_intz_L, pa_h_intz_R, numer, denom)
         h_L = h_layer(i, j - 1, k)
         h_R = h_layer(i, j, k)
         e_bot_L = e_face(i, j - 1, k)
         e_bot_R = e_face(i, j, k)
         pa_h_intz_L = pa(i, j - 1, k + 1)*h_L + intz_dpa(i, j - 1, k)
         pa_h_intz_R = pa(i, j, k + 1)*h_R + intz_dpa(i, j, k)
         numer = (pa_h_intz_L - pa_h_intz_R) &
                 + (h_R - h_L)*inty_pa(i, j, k + 1) &
                 - (e_bot_R - e_bot_L)*inty_dpa(i, j, k)
         denom = h_L + h_R + h_neglect
         dpdy_face(i, j, k) = numer*(2.0_wp*inv_rho0*idyCv(i, j))/denom
      end do
      do concurrent(k=1:nz, i=1:nx)
         dpdy_face(i, 1, k) = 0.0_wp
         dpdy_face(i, ny + 1, k) = 0.0_wp
      end do

      ! ---- Pass 5: Montgomery dM correction (MOM6 GFS_scale) ----
      ! Same depth-independent form as the reconstruction branch, with the
      ! surface layer's mean in-situ density recovered from its `dpa`.
      if (gfs_scale < 1.0_wp - 1.0e-12_wp) then
         dM_coeff = (gfs_scale - 1.0_wp)*GRAVITY*inv_rho0
         do concurrent(k=1:nz, j=1:ny, i=2:nx) local(ddM_dx)
            ddM_dx = dM_coeff*(recon_rho_surf(pa(i, j, nz), pa(i, j, nz + 1), &
                                              h_layer(i, j, nz), rho_ref) &
                               *e_face(i, j, nz + 1) &
                               - recon_rho_surf(pa(i - 1, j, nz), pa(i - 1, j, nz + 1), &
                                                h_layer(i - 1, j, nz), rho_ref) &
                               *e_face(i - 1, j, nz + 1))*idxCu(i, j)
            dpdx_face(i, j, k) = dpdx_face(i, j, k) - ddM_dx
         end do
         do concurrent(k=1:nz, j=2:ny, i=1:nx) local(ddM_dy)
            ddM_dy = dM_coeff*(recon_rho_surf(pa(i, j, nz), pa(i, j, nz + 1), &
                                              h_layer(i, j, nz), rho_ref) &
                               *e_face(i, j, nz + 1) &
                               - recon_rho_surf(pa(i, j - 1, nz), pa(i, j - 1, nz + 1), &
                                                h_layer(i, j - 1, nz), rho_ref) &
                               *e_face(i, j - 1, nz + 1))*idyCv(i, j)
            dpdy_face(i, j, k) = dpdy_face(i, j, k) - ddM_dy
         end do
      end if
   end subroutine compute_fv_mom6_insitu_pcm_impl

   pure subroutine wright_pcm_dpa_intz(t, s, e_top, dz, rho0, rho_ref, dpa, intz_dpa)
      !$acc routine seq
          !! ANALYTIC vertical integral of the Wright (1997) in-situ density anomaly over one
          !! constant-T/S (PCM) layer (MOM6 `int_density_dz_wright`, reduced-range
          !! coefficients). Replaces the 5-point Boole rule of `boole_dpa_intz_layer` with one
          !! polynomial evaluation. With `P = p + p0(T,S)` and `L = lambda/alpha0`, Wright gives
          !! rho = (1/alpha0)*(1 - L/(P + L)). The log expansion is truncated after eps^8: valid
          !! for |eps| < 0.34, with `eps = (g*rho0*dz/2)/(P_mid + L)`, and sea water gives
          !! eps < 0.04. `intz_dpa` is the layer integral of the anomaly relative to the layer top.
      real(wp), intent(in)  :: t
         !! Layer temperature (degC), constant through the layer.
      real(wp), intent(in)  :: s
         !! Layer salinity (PSU), constant through the layer.
      real(wp), intent(in)  :: e_top
         !! Height of the SHALLOWER interface (m, geopotential, negative
         !! below the datum).
      real(wp), intent(in)  :: dz
         !! Layer thickness (m, >= 0); the layer spans `[e_top - dz, e_top]`.
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density of the pressure estimate (kg/m^3).
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the in-situ density (kg/m^3).
      real(wp), intent(out) :: dpa
         !! `g * int (rho - rho_ref) dz` over the layer (Pa).
      real(wp), intent(out) :: intz_dpa
         !! First moment from the top (Pa*m).

      real(wp), parameter :: C1_3 = 1.0_wp/3.0_wp, C1_7 = 1.0_wp/7.0_wp
      real(wp), parameter :: C1_9 = 1.0_wp/9.0_wp
      real(wp) :: al0, p0, lam, gxrho, p_ave, big_p, i_d, half_dp_d, eps, eps2
      real(wp) :: rho_anom, rem

      al0 = WRIGHT_A0 + (WRIGHT_A1*t + WRIGHT_A2*s)
      p0 = WRIGHT_B0 + (WRIGHT_B4*s + t*(WRIGHT_B1 + (t*(WRIGHT_B2 + WRIGHT_B3*t) &
                                                      + WRIGHT_B5*s)))
      lam = WRIGHT_C0 + (WRIGHT_C4*s + t*(WRIGHT_C1 + (t*(WRIGHT_C2 + WRIGHT_C3*t) &
                                                       + WRIGHT_C5*s)))
      ! One division: with D = alpha0*P + lambda (P = p0 + p_ave),
      !   rho(P) = P/D,  1/(P + L) = alpha0/D,
      !   (lambda/alpha0^2)*eps^2 = lambda*(half_dp/D)^2,
      ! algebraically MOM6's `I_al0`/`I_Lzz` form without 1/alpha0.
      gxrho = GRAVITY*rho0
      p_ave = -gxrho*(e_top - 0.5_wp*dz)
      big_p = p0 + p_ave
      i_d = 1.0_wp/(al0*big_p + lam)
      half_dp_d = 0.5_wp*(gxrho*dz)*i_d
      eps = al0*half_dp_d
      eps2 = eps*eps
      rho_anom = big_p*i_d - rho_ref
      rem = (lam/rho0)*(half_dp_d*half_dp_d) &
            *(C1_3 + eps2*(0.2_wp + eps2*(C1_7 + C1_9*eps2)))
      dpa = (GRAVITY*rho_anom)*dz - 2.0_wp*eps*rem
      intz_dpa = 0.5_wp*(GRAVITY*rho_anom)*dz*dz - dz*((1.0_wp + eps)*rem)
   end subroutine wright_pcm_dpa_intz

   pure subroutine wright_pcm_dpa_face(e_top_l, e_top_r, dz_l, dz_r, &
                                       t_l, t_r, s_l, s_r, dpa_l, dpa_r, &
                                       hwt_ll, hwt_lr, hwt_rr, hwt_rl, &
                                       rho0, rho_ref, dpa_face)
      !$acc routine seq
          !! Cross-face 5-point Boole quadrature of the layer `dpa` for a PCM column pair, with
          !! the analytic Wright vertical integral at every lateral sub-column (`intx_dpa` /
          !! `inty_dpa`). The Wright twin of `boole_dpa_face_pcm`: end points are the columns' own
          !! `dpa_l` / `dpa_r`; interior sub-columns interpolate height and thickness linearly and
          !! T/S with the near-bottom mass-weighted fractions `wtT_L`, `wtT_R`. Interpolating T/S
          !! (not the Wright polynomial terms, as MOM6 does) keeps the sub-column identical to the
          !! Boole path, so only the vertical rule changes.
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Shallower-interface heights in the left / right column (m).
      real(wp), intent(in)  :: dz_l, dz_r
         !! Layer thicknesses in the left / right column (m, >= 0).
      real(wp), intent(in)  :: t_l, t_r, s_l, s_r
         !! Layer-mean temperature / salinity in the left / right column.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The columns' own `g * int rho' dz` over the layer (Pa).
      real(wp), intent(in)  :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
         !! MOM6 `hWt_LL/LR/RR/RL` mass-weighting fractions.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Boussinesq pressure-estimate density / anomaly reference.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, wtt_l, wtt_r, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*(dpa_l + dpa_r)
      inner = 0.0_wp
      centre = 0.0_wp
      ! (`GCC$ unroll`: gfortran unrolls the three sub-columns completely
      ! before vectorising, so the face loops over this vectorise on the CPU;
      ! nvfortran keeps the loop, which costs fewer registers on the device.)
      !GCC$ unroll 3
      do m = 2, 4
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         wtt_l = wl*hwt_ll + wr*hwt_rl
         wtt_r = wl*hwt_lr + wr*hwt_rr
         call wright_pcm_dpa_intz(wtt_l*t_l + wtt_r*t_r, wtt_l*s_l + wtt_r*s_r, &
                                  wl*e_top_l + wr*e_top_r, wl*dz_l + wr*dz_r, &
                                  rho0, rho_ref, dpa_m, intz_m)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine wright_pcm_dpa_face

   pure subroutine roquet_pcm_dpa_intz(t, s, e_top, dz, rho0, rho_ref, dpa, intz_dpa, cons)
      !$acc routine seq
      logical, intent(in) :: cons
          !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
          !! PT->CT conversion in the EOS.
       !! Vertical integral of the Roquet et al. (2015) SpV in-situ density anomaly over one
       !! constant-T/S (PCM) layer: the 5-point Boole rule of `boole_dpa_intz_layer`, with the
       !! EOS factored. No closed form: the Boussinesq PGF integrates density in height, but
       !! Roquet's polynomial is in specific volume, so the integrand is 1/SV(p), with no useful
       !! antiderivative. The (T, S) part of the EOS is computed once per layer
       !! (`rdb_roq_ts_coeffs`), leaving one pressure Horner and one division per Boole point.
       !! Truncation error is at most 1.1e-13 of g*rho0*dz for a 1000 m layer
       !! (`test_ocean_pgf_eos_fast`).
      real(wp), intent(in)  :: t
         !! Layer potential temperature (degC), constant through the layer.
      real(wp), intent(in)  :: s
         !! Layer practical salinity (PSU), constant through the layer.
      real(wp), intent(in)  :: e_top
         !! Height of the SHALLOWER interface (m, geopotential).
      real(wp), intent(in)  :: dz
         !! Layer thickness (m, >= 0); the layer spans `[e_top - dz, e_top]`.
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density of the pressure estimate (kg/m^3).
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the in-situ density (kg/m^3).
      real(wp), intent(out) :: dpa
         !! `g * int (rho - rho_ref) dz` over the layer (Pa).
      real(wp), intent(out) :: intz_dpa
         !! First moment from the top (Pa*m), as `boole_dpa_intz_layer`.

      real(wp) :: sv0, sv1, sv2, sv3, gxrho, rho_anom
      real(wp) :: r1, r2, r3, r4, r5

      call rdb_roq_ts_coeffs(t, s, sv0, sv1, sv2, sv3, cons)
      gxrho = GRAVITY*rho0
      ! The five Boole points, top (n = 1) to bottom (n = 5), at the same
      ! `z5 = e_top - 0.25*(n-1)*dz` as `boole_dpa_intz_layer`.
      r1 = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, -gxrho*e_top) - rho_ref
      r2 = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, -gxrho*(e_top - 0.25_wp*dz)) - rho_ref
      r3 = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, -gxrho*(e_top - 0.5_wp*dz)) - rho_ref
      r4 = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, -gxrho*(e_top - 0.75_wp*dz)) - rho_ref
      r5 = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, -gxrho*(e_top - dz)) - rho_ref

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r1 + r5) + 32.0_wp*(r2 + r4) + 12.0_wp*r3)
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r4 - r2) + 7.0_wp*(r5 - r1)))
   end subroutine roquet_pcm_dpa_intz

   pure subroutine roquet_pcm_dpa_face(e_top_l, e_top_r, dz_l, dz_r, &
                                       t_l, t_r, s_l, s_r, dpa_l, dpa_r, &
                                       hwt_ll, hwt_lr, hwt_rr, hwt_rl, &
                                       rho0, rho_ref, dpa_face, cons)
      !$acc routine seq
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
         !! PT->CT conversion in the EOS.
      !! Cross-face 5-point Boole quadrature of the layer `dpa` for a PCM
      !! column pair under Roquet SpV (`intx_dpa` / `inty_dpa`): the Roquet
      !! twin of `wright_pcm_dpa_face`, and `boole_dpa_face_pcm` with the
      !! factored vertical rule `roquet_pcm_dpa_intz` at the three interior
      !! sub-columns (same sub-column T/S / height / thickness
      !! interpolation, same weights and summation order).  3 T/S
      !! polynomials + 15 pressure Horners per face per layer, against 15
      !! full generic-EOS calls.
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Shallower-interface heights in the left / right column (m).
      real(wp), intent(in)  :: dz_l, dz_r
         !! Layer thicknesses in the left / right column (m, >= 0).
      real(wp), intent(in)  :: t_l, t_r, s_l, s_r
         !! Layer-mean temperature / salinity in the left / right column.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The columns' own `g * int rho' dz` over the layer (Pa).
      real(wp), intent(in)  :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
         !! MOM6 `hWt_LL/LR/RR/RL` mass-weighting fractions.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Boussinesq pressure-estimate density / anomaly reference.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, wtt_l, wtt_r, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      ! (`GCC$ unroll`: gfortran unrolls the three sub-columns completely
      ! before vectorising, so the face loops over this vectorise on the CPU;
      ! nvfortran keeps the loop, which costs fewer registers on the device.)
      !GCC$ unroll 3
      do m = 2, 4
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         wtt_l = wl*hwt_ll + wr*hwt_rl
         wtt_r = wl*hwt_lr + wr*hwt_rr
         call roquet_pcm_dpa_intz(wtt_l*t_l + wtt_r*t_r, wtt_l*s_l + wtt_r*s_r, &
                                  wl*e_top_l + wr*e_top_r, wl*dz_l + wr*dz_r, &
                                  rho0, rho_ref, dpa_m, intz_m, cons)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine roquet_pcm_dpa_face

   pure subroutine roquet_rho_pcm_dpa_intz(t, s, e_top, dz, rho0, rho_ref, dpa, intz_dpa, cons)
      !$acc routine seq
      logical, intent(in) :: cons
          !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
          !! PT->CT conversion in the EOS.
       !! Vertical integral of the Roquet et al. (2015) in-situ-DENSITY (polyTEOS10_55t,
       !! dS = 32) anomaly over one constant-T/S (PCM) layer: the 5-point Boole rule of
       !! `boole_dpa_intz_layer` with the EOS factored. Unlike the SpV twin there is no `1/SV`
       !! reciprocal, since the polynomial is density itself; `rdb_roq_rho_ts_coeffs` gives the
       !! (T, S) Horner coefficients once per layer. No closed form, for the same reason as the
       !! SpV twin: the Boussinesq PGF integrates density in height and this fit is degree 6 in p.
      real(wp), intent(in)  :: t
         !! Layer potential temperature (degC), constant through the layer.
      real(wp), intent(in)  :: s
         !! Layer practical salinity (PSU), constant through the layer.
      real(wp), intent(in)  :: e_top
         !! Height of the SHALLOWER interface (m, geopotential).
      real(wp), intent(in)  :: dz
         !! Layer thickness (m, >= 0); the layer spans `[e_top - dz, e_top]`.
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density of the pressure estimate (kg/m^3).
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the in-situ density (kg/m^3).
      real(wp), intent(out) :: dpa
         !! `g * int (rho - rho_ref) dz` over the layer (Pa).
      real(wp), intent(out) :: intz_dpa
         !! First moment from the top (Pa*m), as `boole_dpa_intz_layer`.

      real(wp) :: r0, r1, r2, r3, gxrho, rho_anom
      real(wp) :: r_1, r_2, r_3, r_4, r_5

      call rdb_roq_rho_ts_coeffs(t, s, r0, r1, r2, r3, cons)
      gxrho = GRAVITY*rho0
      ! The five Boole points, top (n = 1) to bottom (n = 5), at the same
      ! `z5 = e_top - 0.25*(n-1)*dz` as `boole_dpa_intz_layer`.
      r_1 = rdb_roq_rho_p(r0, r1, r2, r3, -gxrho*e_top) - rho_ref
      r_2 = rdb_roq_rho_p(r0, r1, r2, r3, -gxrho*(e_top - 0.25_wp*dz)) - rho_ref
      r_3 = rdb_roq_rho_p(r0, r1, r2, r3, -gxrho*(e_top - 0.5_wp*dz)) - rho_ref
      r_4 = rdb_roq_rho_p(r0, r1, r2, r3, -gxrho*(e_top - 0.75_wp*dz)) - rho_ref
      r_5 = rdb_roq_rho_p(r0, r1, r2, r3, -gxrho*(e_top - dz)) - rho_ref

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r_1 + r_5) + 32.0_wp*(r_2 + r_4) + 12.0_wp*r_3)
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r_4 - r_2) + 7.0_wp*(r_5 - r_1)))
   end subroutine roquet_rho_pcm_dpa_intz

   pure subroutine roquet_rho_pcm_dpa_face(e_top_l, e_top_r, dz_l, dz_r, &
                                           t_l, t_r, s_l, s_r, dpa_l, dpa_r, &
                                           hwt_ll, hwt_lr, hwt_rr, hwt_rl, &
                                           rho0, rho_ref, dpa_face, cons)
      !$acc routine seq
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
         !! PT->CT conversion in the EOS.
      !! Cross-face 5-point Boole quadrature of the layer `dpa` for a PCM
      !! column pair under Roquet in-situ density (`intx_dpa` / `inty_dpa`):
      !! the in-situ-density twin of `roquet_pcm_dpa_face`, and
      !! `boole_dpa_face_pcm` with the factored vertical rule
      !! `roquet_rho_pcm_dpa_intz` at the three interior sub-columns (same
      !! sub-column T/S / height / thickness interpolation, same weights
      !! and summation order). 3 T/S polynomials + 15 pressure Horners per
      !! face per layer, against 15 full generic-EOS calls.
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Shallower-interface heights in the left / right column (m).
      real(wp), intent(in)  :: dz_l, dz_r
         !! Layer thicknesses in the left / right column (m, >= 0).
      real(wp), intent(in)  :: t_l, t_r, s_l, s_r
         !! Layer-mean temperature / salinity in the left / right column.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The columns' own `g * int rho' dz` over the layer (Pa).
      real(wp), intent(in)  :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
         !! MOM6 `hWt_LL/LR/RR/RL` mass-weighting fractions.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Boussinesq pressure-estimate density / anomaly reference.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, wtt_l, wtt_r, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      ! (`GCC$ unroll`: gfortran unrolls the three sub-columns completely
      ! before vectorising, so the face loops over this vectorise on the CPU;
      ! nvfortran keeps the loop, which costs fewer registers on the device.)
      !GCC$ unroll 3
      do m = 2, 4
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         wtt_l = wl*hwt_ll + wr*hwt_rl
         wtt_r = wl*hwt_lr + wr*hwt_rr
         call roquet_rho_pcm_dpa_intz(wtt_l*t_l + wtt_r*t_r, wtt_l*s_l + wtt_r*s_r, &
                                      wl*e_top_l + wr*e_top_r, wl*dz_l + wr*dz_r, &
                                      rho0, rho_ref, dpa_m, intz_m, cons)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine roquet_rho_pcm_dpa_face

   ! ---- Reconstruct-for-pressure PLM / PPM edge values, per layer.  They
   ! live HERE, next to the kernel whose 3-D Pass 0 calls them, so they
   ! inline into it (across the module boundary they were real calls with
   ! their ~12 scalar arguments through the device stack: measured ~1.7x
   ! slower on the global 1-degree Pass 0).

   pure subroutine boundary_edges_linear(h_self, h_nbr, q_self, dq_up, q_t, q_b)
      !$acc routine seq
       !! Linear-exact one-sided edge pair for a BOUNDARY layer (k=1 or k=nz), where a
       !! centred slope has no second neighbour. `dq_up` is the layer-mean increment toward the
       !! surface across the two cell centres, which lie `(h_self + h_nbr)/2` apart, so the
       !! half-jump across this layer is `d = dq_up * h_self / (h_self + h_nbr)`; the edges are
       !! `q + d` (shallower) and `q - d`. Exact for linear profiles at any thickness pair, as
       !! the FV PGF quadrature needs (Adcroft, Hallberg & Harrison 2008; White, Adcroft &
       !! Hallberg 2009). A PCM flatten here leaves the full truncation error next to the tilted
       !! boundary. The limiter `|d| <= |dq_up|` guards a degenerate `h_nbr <= 0` and prevents a
       !! manufactured density inversion.
      real(wp), intent(in)  :: h_self
         !! Thickness of the boundary layer itself (m).
      real(wp), intent(in)  :: h_nbr
         !! Thickness of its single interior neighbour (m).
      real(wp), intent(in)  :: q_self
         !! Layer mean of the boundary layer.
      real(wp), intent(in)  :: dq_up
         !! Layer-mean increment toward the surface, neighbour -> self at
         !! the surface layer, self -> neighbour at the bed layer.
      real(wp), intent(out) :: q_t
         !! Top (shallower) edge value.
      real(wp), intent(out) :: q_b
         !! Bottom (deeper) edge value.

      real(wp), parameter :: H_TINY = 1.0e-30_wp
      real(wp) :: d

      d = dq_up*h_self/max(h_self + h_nbr, H_TINY)
      d = sign(min(abs(d), abs(dq_up)), d)
      q_t = q_self + d
      q_b = q_self - d
   end subroutine boundary_edges_linear

   pure subroutine plm_edges_layer(k, nz, h_dn, h_c, h_up, q_dn, q_c, q_up, q_t, q_b)
      !$acc routine seq
       !! PLM top/bottom edge values of ONE layer `k` of a layer-mean field `q`, via a
       !! two-stage h-weighted van-Leer slope (White, Adcroft & Hallberg 2009). Returns the
       !! SHALLOWER edge in `q_t` and the DEEPER in `q_b`. Boundary layers (k=1, k=nz) use
       !! `boundary_edges_linear`. Each layer depends only on its neighbours, so the caller runs
       !! one thread per cell; neighbour arguments of a boundary layer are not referenced.
      integer, intent(in) :: k
         !! Layer index (1 = bed, nz = surface).
      integer, intent(in) :: nz
         !! Number of layers in the column.
      real(wp), intent(in)  :: h_dn, h_c, h_up
         !! Thicknesses (m) of layers k-1 (deeper), k, k+1 (shallower).
      real(wp), intent(in)  :: q_dn, q_c, q_up
         !! Layer means of layers k-1, k, k+1.
      real(wp), intent(out) :: q_t
         !! Top (shallower) edge value of layer k.
      real(wp), intent(out) :: q_b
         !! Bottom (deeper) edge value of layer k.

      real(wp) :: slp, sig_c, sig_l, sig_r, slp_max, e_t, e_b, q_lo, q_hi

      ! Single-layer column: PCM is the only option (no neighbour).
      if (nz <= 1) then
         q_t = q_c
         q_b = q_c
         return
      end if
      if (k == 1) then
         call boundary_edges_linear(h_c, h_up, q_c, q_up - q_c, q_t, q_b)
         return
      end if
      if (k == nz) then
         call boundary_edges_linear(h_c, h_dn, q_c, q_c - q_dn, q_t, q_b)
         return
      end if

      ! ---- Stage 1: h-weighted limited central slope ----
      ! sig_c is the change ACROSS the layer measured deeper->shallower:
      ! positive sig_c means q increases toward the surface (k+1).
      ! h-weighted central slope (van-Leer / White-Adcroft-Hallberg):
      !   sig_c = (q(k+1)-q(k-1)) * h(k) / (h(k-1)+2 h(k)+h(k+1))  * 2
      ! then limited to 2*min(|q(k)-q_deeper|,|q_shallower-q(k)|), zeroed
      ! at extrema.
      sig_l = q_c - q_dn     ! deeper one-sided (toward k-1)
      sig_r = q_up - q_c     ! shallower one-sided (toward k+1)
      if (sig_l*sig_r <= 0.0_wp) then
         slp = 0.0_wp        ! local extremum -> flatten
      else
         sig_c = 2.0_wp*(q_up - q_dn)*h_c/(h_dn + 2.0_wp*h_c + h_up)
         slp_max = 2.0_wp*min(abs(sig_l), abs(sig_r))
         slp = sign(min(abs(sig_c), slp_max), sig_c)
      end if

      ! ---- Stage 2: monotonized edges bounded against neighbour means ----
      ! Clamp each edge between the cell mean and the adjacent cell mean
      ! (White, Adcroft & Hallberg 2009 §2 monotonization — prevents the
      ! reconstructed edge from over/undershooting the neighbour mean,
      ! which would manufacture a density inversion under the EOS).
      e_t = q_c + 0.5_wp*slp   ! shallower edge (toward k+1)
      e_b = q_c - 0.5_wp*slp   ! deeper edge (toward k-1)
      q_lo = min(q_c, q_up)
      q_hi = max(q_c, q_up)
      q_t = max(q_lo, min(q_hi, e_t))
      q_lo = min(q_c, q_dn)
      q_hi = max(q_c, q_dn)
      q_b = max(q_lo, min(q_hi, e_b))
   end subroutine plm_edges_layer

   pure subroutine ppm_interface_values(m, nz, h0, h1, h2, h3, s0, s1, s2, s3, &
                                        t0, t1, t2, t3, edge_s, edge_t)
      !$acc routine seq
       !! PPM salinity and temperature estimates at the interface between layer `m` (deeper)
       !! and `m+1`, `1 <= m <= nz-1`, from the stencil `m-1 .. m+2`. Interior interfaces use the
       !! implicit-h4 estimate in explicit form (White & Adcroft 2008, 4th order on non-uniform
       !! layers). The two near-boundary interfaces use the thickness-weighted estimate
       !! `(q_m h_{m+1} + q_{m+1} h_m)/(h_m + h_{m+1})`, since a plain mean biases the thick
       !! layer's edge on non-uniform thicknesses. Both tracers share the thickness factors, and
       !! each result equals the single-tracer expression operation for operation.
      integer, intent(in) :: m
         !! Interface index: between layers m and m+1.
      integer, intent(in) :: nz
         !! Number of layers in the column.
      real(wp), intent(in) :: h0, h1, h2, h3
         !! Thicknesses of layers m-1, m, m+1, m+2 (m).
      real(wp), intent(in) :: s0, s1, s2, s3
         !! Salinity layer means of layers m-1 .. m+2.
      real(wp), intent(in) :: t0, t1, t2, t3
         !! Temperature layer means of layers m-1 .. m+2.
      real(wp), intent(out) :: edge_s, edge_t
         !! Interface salinity / temperature.

      real(wp) :: g0, g1, g2, g3, hf, h_sum
      real(wp) :: h01, h12, h23, h012, h123, h0123
      real(wp) :: f1, f3, w2, w3
      real(wp), parameter :: H_NEGLECT = 1.0e-30_wp
      real(wp), parameter :: H_MIN_FRAC = 1.0e-5_wp

      if (m == 1 .or. m == nz - 1) then
         edge_s = (s1*h2 + s2*h1)/(h1 + h2)
         edge_t = (t1*h2 + t2*h1)/(h1 + h2)
         return
      end if
      g0 = h0
      g1 = h1
      g2 = h2
      g3 = h3
      h_sum = g0 + g1 + g2 + g3
      if (g0 + g1 <= 0.0_wp .or. g1 + g2 <= 0.0_wp .or. g2 + g3 <= 0.0_wp) then
         hf = H_MIN_FRAC*max(H_NEGLECT, h_sum)
         g0 = max(g0, hf)
         g1 = max(g1, hf)
         g2 = max(g2, hf)
         g3 = max(g3, hf)
      end if
      h01 = g0 + g1
      h12 = g1 + g2
      h23 = g2 + g3
      h012 = g0 + g1 + g2
      h123 = g1 + g2 + g3
      h0123 = g0 + g1 + g2 + g3
      f1 = h01*h23/h12
      f3 = 1.0_wp/h012 + 1.0_wp/h123
      w2 = g2*h23/(h012*h01)
      w3 = g1*h01/(h123*h23)
      edge_s = (f1*(g2*s1 + g1*s2)*f3 + w2*((g0 + 2.0_wp*g1)*s1 - g1*s0) &
                + w3*((2.0_wp*g2 + g3)*s2 - g2*s3))/h0123
      edge_t = (f1*(g2*t1 + g1*t2)*f3 + w2*((g0 + 2.0_wp*g1)*t1 - g1*t0) &
                + w3*((2.0_wp*g2 + g3)*t2 - g2*t3))/h0123
   end subroutine ppm_interface_values

   pure subroutine ppm_limit_edges(q_m1, q_c, q_p1, ql_raw, qr_raw, q_t, q_b)
      !$acc routine seq
      !! The PPM edge limiter of one interior layer: clip both interface
      !! estimates into the monotone bounds of the three adjacent means,
      !! flatten a local extremum to PCM, and apply the Colella & Woodward
      !! (1984) parabola limiter.
      real(wp), intent(in)  :: q_m1, q_c, q_p1
         !! Layer means of layers k-1, k, k+1.
      real(wp), intent(in)  :: ql_raw, qr_raw
         !! Interface estimates at the layer's deeper / shallower interface.
      real(wp), intent(out) :: q_t, q_b
         !! Limited top (shallower) / bottom (deeper) edge values.

      real(wp) :: q_lo, q_hi, ql, qr, dq, dq_l, dq_r, q6

      q_lo = min(q_m1, q_c, q_p1)
      q_hi = max(q_m1, q_c, q_p1)
      ql = max(q_lo, min(q_hi, ql_raw))
      qr = max(q_lo, min(q_hi, qr_raw))
      dq = qr - ql
      dq_l = q_c - ql
      dq_r = qr - q_c
      if (dq_l*dq_r <= 0.0_wp) then
         ! Local extremum -> flatten to PCM.
         ql = q_c
         qr = q_c
      else
         q6 = 6.0_wp*q_c - 3.0_wp*(ql + qr)
         if (abs(q6) > abs(dq)) then
            if (q6*dq > 0.0_wp) then
               ql = 3.0_wp*q_c - 2.0_wp*qr
            else
               qr = 3.0_wp*q_c - 2.0_wp*ql
            end if
         end if
      end if
      q_b = ql     ! deeper edge
      q_t = qr     ! shallower edge
   end subroutine ppm_limit_edges

   pure subroutine ppm_edges_layer(k, nz, h_m2, h_m1, h_c, h_p1, h_p2, &
                                   s_m2, s_m1, s_c, s_p1, s_p2, &
                                   t_m2, t_m1, t_c, t_p1, t_p2, &
                                   s_top, s_bot, t_top, t_bot)
      !$acc routine seq
       !! PPM top/bottom edge values of salinity and temperature in ONE layer `k`: implicit-h4
       !! interface estimates (`ppm_interface_values`) plus the Colella & Woodward (1984) limiter
       !! (`ppm_limit_edges`). Returns the SHALLOWER edges in `*_top`, the DEEPER in `*_bot`.
       !! The PGF integrand on these edges is parabolic (see `boole_dpa_intz_layer`), so PPM
       !! differs from PLM at the density integral even at identical edge values. Boundary layers
       !! use `boundary_edges_linear` (a straight line). Each layer depends on `k-2 .. k+2`; one
       !! thread per cell, and out-of-column arguments are not referenced.
      integer, intent(in) :: k
         !! Layer index (1 = bed, nz = surface).
      integer, intent(in) :: nz
         !! Number of layers in the column.
      real(wp), intent(in)  :: h_m2, h_m1, h_c, h_p1, h_p2
         !! Thicknesses (m) of layers k-2 .. k+2.
      real(wp), intent(in)  :: s_m2, s_m1, s_c, s_p1, s_p2
         !! Salinity layer means of layers k-2 .. k+2.
      real(wp), intent(in)  :: t_m2, t_m1, t_c, t_p1, t_p2
         !! Temperature layer means of layers k-2 .. k+2.
      real(wp), intent(out) :: s_top, s_bot, t_top, t_bot
         !! Top (shallower) / bottom (deeper) edge values of layer k.

      real(wp) :: sl, sr, tl, tr

      if (nz <= 1) then
         s_top = s_c
         s_bot = s_c
         t_top = t_c
         t_bot = t_c
         return
      end if
      ! Boundary layers: linear-exact one-sided pair (q6 == 0 there).
      if (k == 1) then
         call boundary_edges_linear(h_c, h_p1, s_c, s_p1 - s_c, s_top, s_bot)
         call boundary_edges_linear(h_c, h_p1, t_c, t_p1 - t_c, t_top, t_bot)
         return
      end if
      if (k == nz) then
         call boundary_edges_linear(h_c, h_m1, s_c, s_c - s_m1, s_top, s_bot)
         call boundary_edges_linear(h_c, h_m1, t_c, t_c - t_m1, t_top, t_bot)
         return
      end if

      call ppm_interface_values(k - 1, nz, h_m2, h_m1, h_c, h_p1, s_m2, s_m1, s_c, s_p1, &
                                t_m2, t_m1, t_c, t_p1, sl, tl)
      call ppm_interface_values(k, nz, h_m1, h_c, h_p1, h_p2, s_m1, s_c, s_p1, s_p2, &
                                t_m1, t_c, t_p1, t_p2, sr, tr)
      call ppm_limit_edges(s_m1, s_c, s_p1, sl, sr, s_top, s_bot)
      call ppm_limit_edges(t_m1, t_c, t_p1, tl, tr, t_top, t_bot)
   end subroutine ppm_edges_layer

   ! ---- Reconstruct-for-pressure per-EOS twins of the generic Boole rules
   ! (`rdb_ocean_pgf_reconstruct :: boole_dpa_intz_layer` / `boole_dpa_face`).
   ! They live HERE, in the kernel's module, so nvfortran inlines them into
   ! the 3-D Pass 1b / Pass 2 loops of `compute_fv_mom6_reconstruct_impl`
   ! (measured: across the module boundary they were real calls, their
   ! arguments and sub-point arrays through the device stack).

   pure subroutine boole_layer_points(rho0, e_top, dz, t_t, t_b, t_mean, &
                                      s_t, s_b, s_mean, parabolic, t5, s5, p5)
      !$acc routine seq
      !! The five sub-point (T, S, p) triples of the in-layer Boole rule,
      !! top (n = 1) to bottom (n = 5), for the per-EOS twins -- the same
      !! points `boole_dpa_intz_layer` writes out in place.
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density used in the pressure estimate.
      real(wp), intent(in)  :: e_top
         !! Surface-relative height of the SHALLOWER interface.
      real(wp), intent(in)  :: dz
         !! Layer thickness (m), dz >= 0.
      real(wp), intent(in)  :: t_t, t_b, t_mean
         !! Temperature: top edge, bottom edge, layer mean.
      real(wp), intent(in)  :: s_t, s_b, s_mean
         !! Salinity: top edge, bottom edge, layer mean.
      logical, intent(in)   :: parabolic
         !! .true. -> add the PPM curvature (s6/t6) term.
      real(wp), intent(out) :: t5(N_BOOLE), s5(N_BOOLE), p5(N_BOOLE)
         !! Sub-point temperature, salinity and Boussinesq pressure (Pa).

      real(wp) :: gxrho, wt_t, wt_b, t6, s6, z5
      integer  :: n

      gxrho = GRAVITY*rho0

      ! PPM curvature (zero for PLM).
      t6 = 0.0_wp
      s6 = 0.0_wp
      if (parabolic) then
         t6 = 3.0_wp*(2.0_wp*t_mean - (t_t + t_b))
         s6 = 3.0_wp*(2.0_wp*s_mean - (s_t + s_b))
      end if

      !GCC$ unroll 5
      do n = 1, N_BOOLE
         wt_t = 0.25_wp*real(N_BOOLE - n, wp)   ! 1, .75, .5, .25, 0
         wt_b = 1.0_wp - wt_t
         ! Linear blend + parabolic correction.  At wt_t in [0,1] the
         ! parabola through (_t at wt_t=1, _b at wt_t=0, mean) is
         !   q(wt_t) = wt_t*q_t + wt_b*q_b + q6*wt_t*wt_b.
         t5(n) = wt_t*t_t + wt_b*t_b + t6*wt_t*wt_b
         s5(n) = wt_t*s_t + wt_b*s_b + s6*wt_t*wt_b
         z5 = e_top - 0.25_wp*real(n - 1, wp)*dz   ! marches DOWN from top
         p5(n) = -gxrho*z5
      end do
   end subroutine boole_layer_points

   pure subroutine boole_layer_combine(r5, dz, dpa, intz_dpa)
      !$acc routine seq
      !! Boole weights of the five sub-point density anomalies `r5` (top
      !! to bottom): `dpa = g*dz*<rho'>` and the first moment from the top.
      real(wp), intent(in)  :: r5(N_BOOLE)
         !! Density anomaly at the five sub-points (kg/m^3).
      real(wp), intent(in)  :: dz
         !! Layer thickness (m).
      real(wp), intent(out) :: dpa
         !! g * int rho' dz over the layer (Pa).
      real(wp), intent(out) :: intz_dpa
         !! 0.5 * g * dz^2 * bracket (Pa*m), first moment from the top.

      real(wp) :: rho_anom

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r5(1) + r5(5)) &
                                   + 32.0_wp*(r5(2) + r5(4)) + 12.0_wp*r5(3))
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r5(4) - r5(2)) + 7.0_wp*(r5(5) - r5(1))))
   end subroutine boole_layer_combine

   pure subroutine boole_dpa_intz_layer_wright(rho0, rho_ref, e_top, dz, &
                                               t_t, t_b, t_mean, s_t, s_b, s_mean, &
                                               parabolic, dpa, intz_dpa)
      !$acc routine seq
      !! `boole_dpa_intz_layer` specialised to Wright (1997): the same five
      !! sub-points and weights, with the density written inline
      !! (`wright_rho`, the expression `eos_density_point` evaluates) --
      !! no `eos_t` handle, no per-point variant dispatch.  The caller
      !! selects this twin ONCE, outside its loops.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top, dz
         !! Shallower-interface height / layer thickness (m).
      real(wp), intent(in)  :: t_t, t_b, t_mean, s_t, s_b, s_mean
         !! T / S top edge, bottom edge, layer mean.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa, intz_dpa
         !! As `boole_dpa_intz_layer`.

      real(wp) :: t5(N_BOOLE), s5(N_BOOLE), p5(N_BOOLE), r5(N_BOOLE)
      integer  :: n

      call boole_layer_points(rho0, e_top, dz, t_t, t_b, t_mean, s_t, s_b, s_mean, &
                              parabolic, t5, s5, p5)
      !GCC$ unroll 5
      do n = 1, N_BOOLE
         r5(n) = wright_rho(t5(n), s5(n), p5(n)) - rho_ref
      end do
      call boole_layer_combine(r5, dz, dpa, intz_dpa)
   end subroutine boole_dpa_intz_layer_wright

   pure function wright_rho(t, s, p) result(rho)
      !$acc routine seq
      !! Wright (1997) in-situ density (kg/m^3) -- term for term the
      !! Wright branch of `eos_density_point`, without the handle.
      real(wp), intent(in) :: t, s, p
         !! Temperature (degC), salinity (PSU), pressure (Pa).
      real(wp) :: rho

      real(wp) :: T_sq, alpha_0, p_0, lambda, p_plus_p0

      T_sq = t*t
      alpha_0 = WRIGHT_A0 + WRIGHT_A1*t + WRIGHT_A2*s
      p_0 = WRIGHT_B0 + WRIGHT_B1*t + WRIGHT_B2*T_sq + WRIGHT_B3*T_sq*t + &
            WRIGHT_B4*s + WRIGHT_B5*s*t
      lambda = WRIGHT_C0 + WRIGHT_C1*t + WRIGHT_C2*T_sq + WRIGHT_C3*T_sq*t + &
               WRIGHT_C4*s + WRIGHT_C5*s*t
      p_plus_p0 = p + p_0
      rho = p_plus_p0/(lambda + alpha_0*p_plus_p0)
   end function wright_rho

   pure subroutine boole_dpa_face_wright(rho0, rho_ref, &
                                         e_top_l, e_top_r, dz_l, dz_r, &
                                         t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r, &
                                         s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r, &
                                         dpa_l, dpa_r, parabolic, dpa_face)
      !$acc routine seq
      !! `boole_dpa_face` with the Wright (1997) vertical rule
      !! `boole_dpa_intz_layer_wright` at each of the five sub-columns --
      !! identical sub-columns, weights and summation order, no `eos_t`
      !! handle.  15 inline Wright density evaluations per face per layer
      !! (the end points are the columns' own `dpa`).
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top_l, e_top_r, dz_l, dz_r
         !! Left / right shallower-interface heights and thicknesses (m).
      real(wp), intent(in)  :: t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r
         !! Left / right temperature triples (top, bottom, mean).
      real(wp), intent(in)  :: s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r
         !! Left / right salinity triples.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The left / right columns' own layer `dpa` (Pa), the end points.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      !GCC$ unroll 3
      do m = 2, N_BOOLE - 1
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         call boole_dpa_intz_layer_wright(rho0, rho_ref, &
                                          wl*e_top_l + wr*e_top_r, &
                                          wl*dz_l + wr*dz_r, &
                                          wl*t_t_l + wr*t_t_r, &
                                          wl*t_b_l + wr*t_b_r, &
                                          wl*t_m_l + wr*t_m_r, &
                                          wl*s_t_l + wr*s_t_r, &
                                          wl*s_b_l + wr*s_b_r, &
                                          wl*s_m_l + wr*s_m_r, &
                                          parabolic, dpa_m, intz_m)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine boole_dpa_face_wright

   pure subroutine roquet_recon_dpa_intz(rho0, rho_ref, e_top, dz, &
                                         t_t, t_b, t_mean, s_t, s_b, s_mean, &
                                         parabolic, dpa, intz_dpa, cons)
      !$acc routine seq
      logical, intent(in) :: cons
          !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
          !! PT->CT conversion in the EOS.
       !! `boole_dpa_intz_layer` specialised to Roquet SpV: same sub-points, weights and
       !! summation order, density `1/SV` from this module's inlined copy of the SpV value.
       !! T and S vary through the layer, so there is no (T, S) hoist: each point is a full
       !! EOS evaluation.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top, dz
         !! Shallower-interface height / layer thickness (m).
      real(wp), intent(in)  :: t_t, t_b, t_mean, s_t, s_b, s_mean
         !! T / S top edge, bottom edge, layer mean.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa, intz_dpa
         !! As `boole_dpa_intz_layer`.

      real(wp) :: gxrho, wt_t, wt_b, t6, s6, t5, s5, p5, rho_anom
      real(wp) :: sv0, sv1, sv2, sv3
      real(wp) :: r5(N_BOOLE)
      integer  :: n

      gxrho = GRAVITY*rho0

      ! PPM curvature (zero for PLM).
      t6 = 0.0_wp
      s6 = 0.0_wp
      if (parabolic) then
         t6 = 3.0_wp*(2.0_wp*t_mean - (t_t + t_b))
         s6 = 3.0_wp*(2.0_wp*s_mean - (s_t + s_b))
      end if

      !GCC$ unroll 5
      do n = 1, N_BOOLE
         wt_t = 0.25_wp*real(N_BOOLE - n, wp)   ! 1, .75, .5, .25, 0
         wt_b = 1.0_wp - wt_t
         t5 = wt_t*t_t + wt_b*t_b + t6*wt_t*wt_b
         s5 = wt_t*s_t + wt_b*s_b + s6*wt_t*wt_b
         p5 = -gxrho*(e_top - 0.25_wp*real(n - 1, wp)*dz)
         call rdb_roq_ts_coeffs(t5, s5, sv0, sv1, sv2, sv3, cons)
         r5(n) = 1.0_wp/rdb_roq_spv_p(sv0, sv1, sv2, sv3, p5) - rho_ref
      end do

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r5(1) + r5(5)) &
                                   + 32.0_wp*(r5(2) + r5(4)) + 12.0_wp*r5(3))
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r5(4) - r5(2)) + 7.0_wp*(r5(5) - r5(1))))
   end subroutine roquet_recon_dpa_intz

   pure subroutine roquet_recon_dpa_face(rho0, rho_ref, &
                                         e_top_l, e_top_r, dz_l, dz_r, &
                                         t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r, &
                                         s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r, &
                                         dpa_l, dpa_r, parabolic, dpa_face, cons)
      !$acc routine seq
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
         !! PT->CT conversion in the EOS.
      !! `boole_dpa_face` (the reconstruct-for-pressure cross-face 5-point
      !! Boole rule) with the Roquet vertical rule `roquet_recon_dpa_intz` at
      !! the three interior sub-columns -- identical sub-columns, weights and
      !! summation order; the end points are the columns' own `dpa`.  15
      !! inlined Roquet evaluations per face per layer.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top_l, e_top_r, dz_l, dz_r
         !! Left / right shallower-interface heights and thicknesses (m).
      real(wp), intent(in)  :: t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r
         !! Left / right temperature triples (top, bottom, mean).
      real(wp), intent(in)  :: s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r
         !! Left / right salinity triples.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The left / right columns' own layer `dpa` (Pa), the end points.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      !GCC$ unroll 3
      do m = 2, N_BOOLE - 1
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         call roquet_recon_dpa_intz(rho0, rho_ref, &
                                    wl*e_top_l + wr*e_top_r, &
                                    wl*dz_l + wr*dz_r, &
                                    wl*t_t_l + wr*t_t_r, &
                                    wl*t_b_l + wr*t_b_r, &
                                    wl*t_m_l + wr*t_m_r, &
                                    wl*s_t_l + wr*s_t_r, &
                                    wl*s_b_l + wr*s_b_r, &
                                    wl*s_m_l + wr*s_m_r, &
                                    parabolic, dpa_m, intz_m, cons)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine roquet_recon_dpa_face

   pure subroutine roquet_rho_recon_dpa_intz(rho0, rho_ref, e_top, dz, &
                                             t_t, t_b, t_mean, s_t, s_b, s_mean, &
                                             parabolic, dpa, intz_dpa, cons)
      !$acc routine seq
      logical, intent(in) :: cons
          !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
          !! PT->CT conversion in the EOS.
       !! `boole_dpa_intz_layer` specialised to Roquet et al. (2015) in-situ density
       !! (polyTEOS10_55t, dS = 32): same sub-points, weights and summation order, density from
       !! this module's inlined copy. T and S vary through the layer, so there is no (T, S)
       !! hoist. Unlike the SpV twin there is no `1/SV` reciprocal: the fit returns density.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top, dz
         !! Shallower-interface height / layer thickness (m).
      real(wp), intent(in)  :: t_t, t_b, t_mean, s_t, s_b, s_mean
         !! T / S top edge, bottom edge, layer mean.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa, intz_dpa
         !! As `boole_dpa_intz_layer`.

      real(wp) :: gxrho, wt_t, wt_b, t6, s6, t5, s5, p5, rho_anom
      real(wp) :: r0, r1, r2, r3
      real(wp) :: r5(N_BOOLE)
      integer  :: n

      gxrho = GRAVITY*rho0

      ! PPM curvature (zero for PLM).
      t6 = 0.0_wp
      s6 = 0.0_wp
      if (parabolic) then
         t6 = 3.0_wp*(2.0_wp*t_mean - (t_t + t_b))
         s6 = 3.0_wp*(2.0_wp*s_mean - (s_t + s_b))
      end if

      !GCC$ unroll 5
      do n = 1, N_BOOLE
         wt_t = 0.25_wp*real(N_BOOLE - n, wp)   ! 1, .75, .5, .25, 0
         wt_b = 1.0_wp - wt_t
         t5 = wt_t*t_t + wt_b*t_b + t6*wt_t*wt_b
         s5 = wt_t*s_t + wt_b*s_b + s6*wt_t*wt_b
         p5 = -gxrho*(e_top - 0.25_wp*real(n - 1, wp)*dz)
         call rdb_roq_rho_ts_coeffs(t5, s5, r0, r1, r2, r3, cons)
         r5(n) = rdb_roq_rho_p(r0, r1, r2, r3, p5) - rho_ref
      end do

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r5(1) + r5(5)) &
                                   + 32.0_wp*(r5(2) + r5(4)) + 12.0_wp*r5(3))
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r5(4) - r5(2)) + 7.0_wp*(r5(5) - r5(1))))
   end subroutine roquet_rho_recon_dpa_intz

   pure subroutine roquet_rho_recon_dpa_face(rho0, rho_ref, &
                                             e_top_l, e_top_r, dz_l, dz_r, &
                                             t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r, &
                                             s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r, &
                                             dpa_l, dpa_r, parabolic, dpa_face, cons)
      !$acc routine seq
      logical, intent(in) :: cons
         !! `.true.` = (T, S) are (CT, SA) (`TS_CONS_ABS`): no SR factor, no
         !! PT->CT conversion in the EOS.
      !! `boole_dpa_face` (the reconstruct-for-pressure cross-face 5-point
      !! Boole rule) with the Roquet in-situ-density vertical rule
      !! `roquet_rho_recon_dpa_intz` at the three interior sub-columns --
      !! identical sub-columns, weights and summation order; the end points
      !! are the columns' own `dpa`.  15 inlined Roquet in-situ-density
      !! evaluations per face per layer.
      real(wp), intent(in)  :: rho0, rho_ref
         !! Pressure-estimate density / anomaly reference (kg/m^3).
      real(wp), intent(in)  :: e_top_l, e_top_r, dz_l, dz_r
         !! Left / right shallower-interface heights and thicknesses (m).
      real(wp), intent(in)  :: t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r
         !! Left / right temperature triples (top, bottom, mean).
      real(wp), intent(in)  :: s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r
         !! Left / right salinity triples.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The left / right columns' own layer `dpa` (Pa), the end points.
      logical, intent(in)   :: parabolic
         !! .true. -> PPM curvature.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      !GCC$ unroll 3
      do m = 2, N_BOOLE - 1
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         call roquet_rho_recon_dpa_intz(rho0, rho_ref, &
                                        wl*e_top_l + wr*e_top_r, &
                                        wl*dz_l + wr*dz_r, &
                                        wl*t_t_l + wr*t_t_r, &
                                        wl*t_b_l + wr*t_b_r, &
                                        wl*t_m_l + wr*t_m_r, &
                                        wl*s_t_l + wr*s_t_r, &
                                        wl*s_b_l + wr*s_b_r, &
                                        wl*s_m_l + wr*s_m_r, &
                                        parabolic, dpa_m, intz_m, cons)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine roquet_rho_recon_dpa_face

   pure function linear_dpa_face(h_l, h_r, ra_l, ra_r, rf_l, rf_r, weighted) result(dpa_face)
      !$acc routine seq
      !! Along-face mean of `g * r * h` over one layer (Pa) for a linear EOS, with density
      !! anomaly and thickness linear between the two columns: the integrand is quadratic, so
      !! the first line is exact (Adcroft, Hallberg & Harrison 2008).
      !!
      !! Where mass weighting acts, `rf_*` differ from `ra_*`. The rule is then the one of
      !! `boole_dpa_face_pcm` (as in MOM6): weighted density at the inner Boole points, own density
      !! at the ends. The second line is that end-point difference (weight 7/90), else zero.
      !!
      !! A face with a vanished layer keeps the default average, not the filler's reference density
      !! over the live thickness; the force jumps a little when a layer crosses `H_VANISHED`.
      real(wp), intent(in) :: h_l, h_r
         !! Layer thickness in the left / right column (m).
      real(wp), intent(in) :: ra_l, ra_r
         !! The columns' own density anomalies (kg/m^3).
      real(wp), intent(in) :: rf_l, rf_r
         !! Mass-weighted density anomalies at the two ends of the face (kg/m^3).
      logical, intent(in) :: weighted
         !! Mass weighting acts on this face.
      real(wp) :: dpa_face
      real(wp), parameter :: C1_6 = 1.0_wp/6.0_wp, C7_90 = 7.0_wp/90.0_wp

      if (rdb_vl_is_live(h_l) .and. rdb_vl_is_live(h_r)) then
         dpa_face = GRAVITY*(C1_6*(h_l*(2.0_wp*rf_l + rf_r) + h_r*(2.0_wp*rf_r + rf_l)) &
                             + C7_90*(h_l*(ra_l - rf_l) + h_r*(ra_r - rf_r)))
      else if (weighted) then
         dpa_face = 0.5_wp*GRAVITY*(rf_l + rf_r)*(0.5_wp*(h_l + h_r))
      else
         dpa_face = 0.5_wp*GRAVITY*(ra_l*h_l + ra_r*h_r)
      end if
   end function linear_dpa_face

   pure subroutine fv_mom6_mass_weights(mass_weight, e_bed_l, e_bed_r, e_top_l, e_top_r, &
                                        h_l, h_r, h_neglect, &
                                        hwt_ll, hwt_lr, hwt_rr, hwt_rl)
      !$acc routine seq
      !! MOM6 near-bottom `hWght` mass-weighting fractions of one face
      !! (`MASS_WEIGHT_IN_PRESSURE_GRADIENT`): the distance by which the
      !! layer top of one column sits below the other column's bed, scaled
      !! by the squared relative thickness contrast.  Zero ⇒ plain linear
      !! interpolation (`hwt_ll = hwt_rr = 1`, `hwt_lr = hwt_rl = 0`).
      logical, intent(in)   :: mass_weight
         !! Mass weighting on?
      real(wp), intent(in)  :: e_bed_l, e_bed_r
         !! Bed heights of the left / right column (m).
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Layer top heights of the left / right column (m).
      real(wp), intent(in)  :: h_l, h_r
         !! Layer thicknesses of the left / right column (m).
      real(wp), intent(in)  :: h_neglect
         !! Negligible thickness (m).
      real(wp), intent(out) :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
         !! MOM6 `hWt_LL/LR/RR/RL`.

      real(wp) :: hwght, hwl, hwr, idenom_hw
      logical  :: use_hw

      ! Branch-free: the weighted fractions are formed unconditionally and
      ! SELECTED where `hwght > 0` (else plain linear interpolation) -- the
      ! same numbers as the branched form, and a CPU compiler can vectorise
      ! the face loops that call this.  `h_neglect > 0` keeps the unselected
      ! arithmetic finite.
      hwght = 0.0_wp
      if (mass_weight) hwght = max(0.0_wp, e_bed_r - e_top_l, e_bed_l - e_top_r)
      use_hw = hwght > 0.0_wp
      hwl = h_l + h_neglect
      hwr = h_r + h_neglect
      hwght = hwght*((hwl - hwr)/(hwl + hwr))**2
      idenom_hw = 1.0_wp/(hwght*(hwr + hwl) + hwl*hwr)
      hwt_ll = merge((hwght*hwl + hwr*hwl)*idenom_hw, 1.0_wp, use_hw)
      hwt_lr = merge((hwght*hwr)*idenom_hw, 0.0_wp, use_hw)
      hwt_rr = merge((hwght*hwr + hwr*hwl)*idenom_hw, 1.0_wp, use_hw)
      hwt_rl = merge((hwght*hwl)*idenom_hw, 0.0_wp, use_hw)
   end subroutine fv_mom6_mass_weights

   pure function recon_rho_surf(pa_k, pa_kp1, h_surf, rho_ref) result(rho_surf)
      !$acc routine seq
      !! Recover the layer-mean surface density from the reconstructed
      !! pressure-anomaly stack: dpa(nz) = pa(nz) - pa(nz+1) =
      !! (rho_surf - rho_ref)*g*h_surf, so rho_surf = rho_ref + dpa/(g*h).
      !! Used only by the gfs_scale Montgomery correction (Pass 5).
      real(wp), intent(in) :: pa_k, pa_kp1, h_surf, rho_ref
      real(wp) :: rho_surf
      real(wp), parameter :: H_FLOOR = 1.0e-10_wp
      real(wp) :: hh
      hh = max(h_surf, H_FLOOR)
      rho_surf = rho_ref + (pa_k - pa_kp1)/(GRAVITY*hh)
   end function recon_rho_surf

   pure function parse_opgf_variant(name) result(code)
      !! Translate an input string into an `OPGF_VARIANT_*` code.
      !! Unrecognised values fall back to `OPGF_VARIANT_FV_LITE` (the
      !! production default).
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("mont", "MONT", "montgomery")
         code = OPGF_VARIANT_MONT
      case ("fv_lite", "FV_LITE", "fv-lite", "")
         code = OPGF_VARIANT_FV_LITE
      case ("fv_wright", "FV_WRIGHT", "fv-wright", "wright")
         code = OPGF_VARIANT_FV_WRIGHT
      case ("gprime", "GPRIME", "reduced_gravity")
         code = OPGF_VARIANT_GPRIME
      case ("fv_mom6", "FV_MOM6", "fv-mom6", "mom6_fv", "MOM6_FV")
         code = OPGF_VARIANT_FV_MOM6
      case default
         code = OPGF_VARIANT_FV_LITE
      end select
   end function parse_opgf_variant

   pure function ocean_pressure_force_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the pressure force slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_pressure_force_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%b) &
               + this%p_edge%bytes() &
               + this%z_centre%bytes() &
               + this%mont_M%bytes() &
               + this%rho_insitu%bytes() &
               + this%dpdx_face%bytes() &
               + this%dpdy_face%bytes() &
               + this%e_face%bytes() &
               + this%pa%bytes() &
               + this%intz_dpa%bytes()
      ! The FV_MOM6 call scratch is field-pool memory, counted on its own report line.
   end function ocean_pressure_force_bytes

   pure function pgf_fp_real(this) result(n)
      !! Real elements of the FV_MOM6 field-pool layout (`pgf_fp_offsets`).
      type(ocean_pressure_force_t), intent(in) :: this
      integer(int64) :: n
      integer(int64) :: o(PGF_POOL_NFIELDS)
      call pgf_fp_offsets(this, o, n)
   end function pgf_fp_real

   pure subroutine pgf_fp_offsets(this, o, ntot)
      !! Offsets into `fld_pool` of the FV_MOM6 call scratch: `intx_pa`, `inty_pa`,
      !! `intx_dpa`, `inty_dpa`, `conc_T`, `conc_S`, then (with `fp_recon`) `recon_S_t`,
      !! `recon_S_b`, `recon_T_t`, `recon_T_b`; without it those four alias `conc_T`
      !! (never passed then).  `ntot` is the layout's length.
      type(ocean_pressure_force_t), intent(in) :: this
      integer(int64), intent(out) :: o(PGF_POOL_NFIELDS)
      integer(int64), intent(out) :: ntot
      integer(int64) :: nx, ny, nz, nc
      integer :: q
      nx = this%fp_nx
      ny = this%fp_ny
      nz = this%fp_nz
      nc = nx*ny*nz
      o(1) = 1
      o(2) = o(1) + (nx + 1)*ny*(nz + 1)
      o(3) = o(2) + nx*(ny + 1)*(nz + 1)
      o(4) = o(3) + (nx + 1)*ny*nz
      o(5) = o(4) + nx*(ny + 1)*nz
      o(6) = o(5) + nc
      ntot = o(6) + nc - 1
      if (this%fp_recon) then
         do q = 7, 10
            o(q) = ntot + 1
            ntot = ntot + nc
         end do
      else
         o(7:10) = o(5)
      end if
   end subroutine pgf_fp_offsets

#include "rdb_roquet_spv.inc"
#include "rdb_roquet_rho.inc"
#include "rdb_vanished_layer.inc"

end module rdb_ocean_pressure_force
