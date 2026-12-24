!! Shear-driven interior turbulence (kappa-shear) for the ocean core.
#ifdef RDB_DOUBLE_PRECISION
#define KS_ISEND_N comm_isend_real_dp_array_n
#define KS_IRECV_N comm_irecv_real_dp_array_n
#else
#define KS_ISEND_N comm_isend_real_sp_array_n
#define KS_IRECV_N comm_irecv_real_sp_array_n
#endif
module rdb_ocean_kappa_shear
   !! Prognostic interior shear-mixing closure: shear-driven turbulence is modelled as a
   !! diffusivity field kappa(z) and a TKE field Q(z) at layer interfaces, coupled through two
   !! steady-state vertical diffusion-reaction equations solved per column, iteratively to
   !! convergence, with internal adaptive time-substepping as the column re-stratifies within one
   !! model step.  Unlike algebraic Richardson-number schemes (PP81, LMD94) the diffusivity
   !! diffuses in z with a stratification/rotation/boundary-limited decay length, so resolved
   !! shear layers entrain at the right rate even when Ri is marginal; the closure is
   !! self-limiting and relaxes the column toward Ri >~ Ri_c.
   !!
   !! Reference: Jackson, Hallberg & Legg (2008), "A Parameterization of Shear-Driven Turbulence
   !! for Ocean Climate Models", J. Phys. Oceanogr. 38, 1033-1053.  Knob table:
   !! `docs/generated_nml_knobs.md`.
   !!
   !! An INTERIOR closure.  It coexists with the surface boundary-layer schemes (KPP or EPBL) and
   !! with PP81/background; its kappa is ADDED to the other interior diffusivities
   !! (`kt += kd_int`) and its viscosity (`prandtl_turb * kd_int`) added to `kv`.  Not mutually
   !! exclusive with anything.  Runs at thermo cadence (`kappa_shear_compute`); the merge into
   !! `vmix%kv` / `vmix%kt` runs every RK2 stage (`kappa_shear_merge_into_kv_kt`).
   !!
   !! Interface convention (as `rdb_ocean_vmix` / EPBL): `kd_int(:,:,K)` lives at the bottom
   !! interface of layer K; `kd_int(:,:,1)` is the bed and `kd_int(:,:,nz+1)` the free surface,
   !! both exactly 0.  Layers are bottom-up (k=1 bed, k=nz surface).  The column solver itself
   !! runs surface-down (local k=1 = surface); the gather/scatter loops carry the index flip
   !! (global K = nz+2 - K_local).
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, GRAVITY, H_VANISHED, H_DIV_EPS
#else
   use rdb_constants, only: WS_LANES, wp, GRAVITY, H_VANISHED, H_DIV_EPS
#endif
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_logger, only: logger => global_logger
   use pic_mpi_lib, only: comm_t, request_t, MPI_Status, waitall, KS_ISEND_N, KS_IRECV_N
   use pic_strings, only: to_string
   use pic_timer, only: timer_type
   use rdb_array_utils, only: ws_default_nwork
   use rdb_column_pool, only: col_pool, col_ipool, column_pool_ensure, column_pool_reserve
   use rdb_comm_env, only: comm_env_compute_rank, comm_env_compute_size, comm_env_compute_comm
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
   use rdb_halo, only: halo_allreduce_sum_vec, halo_allreduce_max, halo_allreduce_min
   use rdb_lazy_fill, only: alloc_fill, device_fill
   use rdb_massless, only: massless_build_maps, massless_merge_fields, &
                           massless_interp_back
   use rdb_mem_report, only: arr_bytes
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   use rdb_profiler, only: profiler_start, profiler_stop
   use rdb_teos10_convert, only: CT_SFAC, CP0
   implicit none
   private

#ifdef LFORTRAN_PASSING
   integer, parameter :: KS_WL = 1
      !! LFortran 0.64 workaround: module-local copy of `WS_LANES` (an
      !! imported parameter used as an explicit-shape dummy bound inside a
      !! PURE call becomes an impure getter under LFortran).  LFortran has
      !! no GPU path, so this is the CPU value 1.
#else
   integer, parameter :: KS_WL = WS_LANES
      !! Lane width of the column workspace (32 on GPU builds, 1 on CPU).
#endif

   public :: ocean_kappa_shear_t
   public :: kappa_shear_compute
   public :: kappa_shear_merge_into_kv_kt
   public :: kappa_shear_vertex_scatter
   public :: ks_gather_corner
#ifdef RDB_ENABLE_TESTING
   public :: ks_greedy_plan
      !! Public only for the unit-test suite (`test_ocean_kappa_shear`), which pins the
      !! load-balance pairing on synthetic loads; a single rank never forms a transfer.
#endif
   public :: KS_NCNT, KC_CALLS, KC_ACTIVE, KC_ITERS_SUM, KC_ITERS_MAX, KC_SUB_SUM, KC_SUB_MAX, &
             KC_TRIALS, KC_CAP_INNER, KC_CAP_SUB, KC_RIMIN, KC_RISUM, KC_RICNT, KC_HIST1, KC_NSRC, KC_NWEAK, &
             KC_ACT_NZ, KC_ACT_KE, KC_ACT_SPAN, KC_ACT_POS

   ! Per-column run counters (`[ocean.kappa_shear] diag_counters`), planes of `ks_cnt(KS_NCNT, nx, ny)`.
   ! A "call" is one column solve (one thermo-cadence kernel launch); a "find" is one inner Picard
   ! solve (`ks_find_kappa_tke`: 1 initial + predictor + corrector per outer substep).
   integer, parameter :: KC_CALLS = 1
      !! Column solves of wet columns.
   integer, parameter :: KC_ACTIVE = 2
      !! ... of which ran at least one inner Picard solve (some interface had a source).
   integer, parameter :: KC_ITERS_SUM = 3
      !! Total inner Picard iterations.
   integer, parameter :: KC_ITERS_MAX = 4
      !! Largest per-call inner iteration total.
   integer, parameter :: KC_SUB_SUM = 5
      !! Total outer substeps.
   integer, parameter :: KC_SUB_MAX = 6
      !! Largest per-call substep count.
   integer, parameter :: KC_TRIALS = 7
      !! Time-step-search trials (projected-state evaluations of `ks_adaptive_dt`).
   integer, parameter :: KC_CAP_INNER = 8
      !! Inner solves that used all `max_inner_it` iterations (includes a convergence on the last).
   integer, parameter :: KC_CAP_SUB = 9
      !! Calls that used all `max_substep_it` outer substeps.
   integer, parameter :: KC_RIMIN = 10
      !! Minimum over the run of the per-call minimum Ri at entry (1e30 until set).
   integer, parameter :: KC_RISUM = 11
      !! Sum of the per-call minimum Ri at entry (divide by `KC_RICNT`).
   integer, parameter :: KC_RICNT = 12
      !! Calls with a finite minimum Ri (some interface with nonzero shear).
   integer, parameter :: KC_HIST1 = 13
      !! First of six per-inner-solve iteration-count histogram planes: 1-2, 3-5, 6-10, 11-20, 21..cap-1, cap.
   integer, parameter :: KC_NSRC = 19
      !! Sum over calls of the interfaces with a shear source at entry (Ri < `ri_crit`).
   integer, parameter :: KC_NWEAK = 20
      !! Sum over calls of the weakly unstable interfaces at entry (`ri_crit/2 <= Ri < ri_crit`): the
      !! marginal ones, whose source is small.
   integer, parameter :: KC_ACT_NZ = 21
      !! Sum over inner Picard iterations of the interior interfaces of the solved column (`nz - 1`):
      !! the work of an iteration that sweeps the whole column.
   integer, parameter :: KC_ACT_KE = 22
      !! Sum over inner iterations of `ke_kap - 1`: the extent the kappa sweep covers today (from the
      !! surface to the deepest active interface).
   integer, parameter :: KC_ACT_SPAN = 23
      !! Sum over inner iterations of `ke_kap - ks_kap + 1`: one window from the shallowest to the
      !! deepest active interface.
   integer, parameter :: KC_ACT_POS = 24
      !! Sum over inner iterations of the interfaces with `kappa > 0`: the work of a solve restricted
      !! to the turbulent patches.
   integer, parameter :: KS_NCNT = 24
      !! Planes of `ks_cnt`.
   integer, parameter :: KS_NSTAT = 18
      !! Per-call statistics a column solve returns: iterations, substeps, trials, inner cap hits,
      !! substep cap flag, min Ri at entry, six histogram counts, source and weak-source interface counts.
   integer, parameter :: ST_ITERS = 1
   integer, parameter :: ST_SUB = 2
   integer, parameter :: ST_TRIALS = 3
   integer, parameter :: ST_CAP_INNER = 4
   integer, parameter :: ST_CAP_SUB = 5
   integer, parameter :: ST_RIMIN = 6
   integer, parameter :: ST_HIST1 = 7
   integer, parameter :: ST_NSRC = 13
   integer, parameter :: ST_NWEAK = 14
   integer, parameter :: ST_ACT1 = 15
      !! First of four active-extent sums (`KC_ACT_NZ` .. `KC_ACT_POS` order).
   real(wp), parameter :: KS_RI_UNSET = 1.0e30_wp

   ! Column workspace slots. Every per-column array lives in
   ! `ws(KS_WL, KS_NSLOT, nz_ws + 1, nblk)`, a view of `rdb_column_pool`, one slot per
   ! array, each `nz_ws + 1` long. The slot sits inside the level index, so all slots of a
   ! lane at one level are one base plus a compile-time offset (FORTRAN_STYLE.md). Helpers
   ! take a slot as `x(KS_LD, nz + 1)`; helpers with scratch take `wsl(KS_WL, KS_NSLOT, nzw)`.
   ! Slots are disjoint within one call, so no helper aliases another's array; the few
   ! aliases between slots (end of the list) are across calls only.
   ! -- column kernels: gathered column, precomputed geometry, result
   real(wp), parameter :: KS_MASSLESS_DZ_FACTOR = 0.1_wp
      !! MOM6 KAPPA_SHEAR_ELIM_MASSLESS: `massless_dz_mom6` merges layers thinner than
      !! KS_MASSLESS_DZ_FACTOR*sqrt(dt*kappa_0) (dimensionless).
   integer, parameter :: S_H_SD = 1
   integer, parameter :: S_U_SD = 2
   integer, parameter :: S_V_SD = 3
   integer, parameter :: S_T_SD = 4
   integer, parameter :: S_S_SD = 5
   integer, parameter :: S_IDZ_S = 6
   integer, parameter :: S_IDZ_INT_S = 7
   integer, parameter :: S_HINT_S = 8
   integer, parameter :: S_IL2_S = 9
   integer, parameter :: S_KAPPA_AVG_SD = 10
   integer, parameter :: S_TKE_AVG_SD = 11
   ! -- column kernels: massless-merge sub-grid
   integer, parameter :: S_HC = 12
   integer, parameter :: S_UC = 13
   integer, parameter :: S_VC = 14
   integer, parameter :: S_TC = 15
   integer, parameter :: S_SC = 16
   integer, parameter :: S_KAPPA_C = 17
   integer, parameter :: S_TKE_C = 18
   integer, parameter :: S_KF = 19
   integer, parameter :: S_HC_ACC = 20
   ! -- ks_adaptive_dt
   integer, parameter :: S_TOL_MAX = 21
   integer, parameter :: S_TOL_MIN_A = 22
   integer, parameter :: S_TOL_CHG_A = 23
   ! -- ks_solve_column
   integer, parameter :: S_U_C = 24
   integer, parameter :: S_V_C = 25
   integer, parameter :: S_T_C = 26
   integer, parameter :: S_S_C = 27
   integer, parameter :: S_DBUOY_T = 28
   integer, parameter :: S_DBUOY_S = 29
   integer, parameter :: S_E1 = 30
   integer, parameter :: S_KAPPA = 31
   integer, parameter :: S_K_Q = 32
   integer, parameter :: S_N2 = 33
   integer, parameter :: S_S2 = 34
   integer, parameter :: S_TKE = 35
   integer, parameter :: S_KSRC = 36
   integer, parameter :: S_TKEDEC = 37
   integer, parameter :: S_AQ = 38
   integer, parameter :: S_DQ = 39
   integer, parameter :: S_CQ = 40
   integer, parameter :: S_DK = 41
   integer, parameter :: S_CK = 42
   integer, parameter :: S_ILD2 = 43
   integer, parameter :: S_U_PS = 44
   integer, parameter :: S_V_PS = 45
   integer, parameter :: S_T_PS = 46
   integer, parameter :: S_S_PS = 47
   integer, parameter :: S_C1_PS = 48
   integer, parameter :: S_N2P = 49
   integer, parameter :: S_S2P = 50
   integer, parameter :: S_KAPPA_OUT = 51
   integer, parameter :: S_KQ_TMP = 52
   integer, parameter :: S_KAPPA_PRED = 53
   integer, parameter :: S_KAPPA_MID = 54
   integer, parameter :: S_TKE_FIN = 55
   integer, parameter :: S_LOCAL_SRC_AVG = 56
   integer, parameter :: S_KAPPA_SRC = 57
   integer, parameter :: S_LOCAL_SRC = 58
   ! -- aliases: scratch whose live ranges never overlap the target (checked per use:
   !    trial projected state -> predictor/corrector outputs, corrector N2/S2 -> predictor,
   !    the setup-only pre-step coefficient -> the Picard TKE scratch, the corrector kappa ->
   !    the predictor kappa once the mid kappa is formed, the predictor TKE -> the first-call TKE)
   integer, parameter :: S_U_PR = S_U_PS
   integer, parameter :: S_V_PR = S_V_PS
   integer, parameter :: S_T_PR = S_T_PS
   integer, parameter :: S_S_PR = S_S_PS
   integer, parameter :: S_C1_PR = S_C1_PS
   integer, parameter :: S_N2_PR = S_N2P
   integer, parameter :: S_S2_PR = S_S2P
   integer, parameter :: S_N2C = S_N2P
   integer, parameter :: S_S2C = S_S2P
   integer, parameter :: S_CQSAV = S_AQ
   integer, parameter :: S_KAPPA_PRED2 = S_KAPPA_PRED
   integer, parameter :: S_TKE_PRED = S_TKE
   integer, parameter :: KS_NSLOT = 58
      !! Number of real workspace slots.
   integer, parameter :: KS_MAXWIN = 8
      !! Most active windows `active_window` solves separately (further patches merge into the last).
   integer, parameter :: KS_LD = KS_WL*KS_NSLOT
      !! Distance between consecutive levels of one slot of one lane in `ws` (the slot
      !! sits inside the level index): the leading dimension of every per-slot dummy.
   ! Corner-gather regularisers (vertex form).  Roles mirror MOM6's `H_tiny` / `H_subroundoff` /
   ! mask-sum `1e-36`:
   real(wp), parameter :: H_TINY_CORNER = 0.5_wp*H_DIV_EPS
      !! Sub-roundoff thickness added to the 2-point thickness-weight denominator of the corner
      !! u/v average (pure 1/0 armour).
   real(wp), parameter :: MASK_SUM_EPS = 1.0e-36_wp
      !! Armour added to a MASK sum (a nondimensional wet-cell count), so an all-land denominator
      !! gives 0/1e-36 = 0 rather than 0/0.

   ! Gather floor / merge threshold for vanished layers: the dynamic-vanish constant of record
   ! `H_VANISHED` (rdb_constants).  When `massless_merge` is on, the `max(h, H_VANISHED)` clamp
   ! is REPLACED by the merge (rdb_massless); when off, the clamp path is used.

   integer, parameter :: KS_TAG_REC = 7301, KS_TAG_RES = 7302
      !! MPI tags of the load-balancing record / result messages.

   type :: ocean_kappa_shear_t
      logical :: is_init = .false.
         !! True between `init` and `destroy`.

      ! ---- Scheme selection + master switch ----
      logical :: enable = .false.
         !! Master switch.  Default off.  Requires `vmix%use_closure` + thermodynamics
         !! (validated at configure).

      ! ---- JHL08 knobs (defaults = paper / OM4 production) ----
      real(wp) :: ri_crit = 0.25_wp
         !! Critical Richardson number (MOM6 RINO_CRIT).
      real(wp) :: shearmix_rate = 0.089_wp
         !! Source-rate coefficient (SHEARMIX_RATE).
      real(wp) :: fri_curvature = -0.97_wp
         !! Ri-function curvature (FRI_CURVATURE).
      real(wp) :: c_n = 0.24_wp
         !! TKE decay vs N (TKE_N_DECAY_CONST).
      real(wp) :: c_s = 0.14_wp
         !! TKE decay vs shear (TKE_SHEAR_DECAY_CONST).
      real(wp) :: lambda = 0.82_wp
         !! Buoyancy length-scale coefficient (KAPPA_BUOY_SCALE_COEF).
      real(wp) :: lz_rescale = 1.0_wp
         !! Boundary-distance length-scale rescale (LZ_RESCALE).
      real(wp) :: kappa_0 = 1.0e-7_wp
         !! Background diffusivity (m^2/s); also the pre-step kappa.
      real(wp) :: kappa_seed = 1.0_wp
         !! Iteration seed diffusivity (m^2/s).
      real(wp) :: kappa_trunc = 1.0e-9_wp
         !! Diffusivity below this -> 0 (m^2/s).
      real(wp) :: tke_bg = 0.0_wp
         !! Background TKE (m^2/s^2); Q is a denominator, floored.
      real(wp) :: tol_err = 0.1_wp
         !! Picard convergence tolerance (KAPPA_SHEAR_TOL_ERR).
      integer :: max_inner_it = 50
         !! Inner Picard iteration cap (MAX_RINO_IT).
      integer :: max_substep_it = 13
         !! Outer adaptive substep cap (MAX_KAPPA_SHEAR_IT).
      integer :: dt_refine_trials = 5
         !! Refinement trials of the time-step search (5 = reference).
      logical :: active_window = .false.
         !! Active-patch Picard sweeps (see `ks_find_kappa_tke`).  Default off.
      integer :: active_window_margin = 3
         !! Margin, in interfaces, of an active window.
      real(wp) :: src_max_chg = 10.0_wp
         !! Adaptive-dt source-change tolerance band.
      real(wp) :: prandtl_turb = 1.0_wp
         !! Kv = prandtl_turb * Kd into the momentum solve.
      real(wp) :: vel_underflow = 0.0_wp
         !! Velocity snap-to-zero magnitude (m/s) in the projection.
      logical :: massless_merge = .false.
      logical :: massless_dz_mom6 = .false.
         !! With `massless_merge`: merge threshold `0.1*sqrt(dt*kappa_0)` (MOM6 `dz_massless`)
         !! instead of `H_VANISHED`. See `ks_merge_threshold`.
      logical :: restrictive_tol = .false.
         !! MOM6 `USE_RESTRICTIVE_TOLERANCE_CHECK` in `ks_adaptive_dt`'s halving pass.
      ! ---- Load balancing (step 1: same-rank packed-record round trip) ----
      integer :: load_balance_selftest_rows = 0
      logical :: load_balance_log = .false.
         !! DEV: compute + log the cross-rank load-balance plan each call (`ks_lb_plan`).
      logical :: longest_first = .false.
         !! Longest-first column order (`ks_perm`), rebuilt after every call from `ks_cost`.
      integer, allocatable :: ks_perm(:)
         !! Column visiting order of the kernel's local slots, (nx*ny); identity until the first
         !! longest-first rebuild.  Always allocated (the kernel reads it on every build).
      logical :: diag_counters = .false.
         !! Run counters on (latched before `init`: it allocates `ks_cnt`).  Default off.
      real(wp), allocatable :: ks_cnt(:, :, :)
         !! `(KS_NCNT, nx, ny)` per-column counters (`KC_*`), accumulated over the run; allocated only
         !! when `diag_counters`.  Device-resident, written by the column kernel (one thread per column).
      integer :: ks_ng = 0, ks_nxp = 0, ks_nyp = 0
         !! Ghost width and owned extents, kept for the end-of-run summary.
      logical :: load_balance = .false.
         !! Cross-rank load balancing on (latched before `init`: it sizes the record buffers).
      integer :: ks_nsolve = 0
      real(wp) :: ks_t_kernel = 0.0_wp
         !! Wall time of this rank's last column-kernel launch (s): calibrates the plan's cost
         !! units into seconds per rank.
         !! Records the column kernel solves this call (load balancing: the imports).
      logical :: ks_export_any = .false.
      integer :: ks_ntr = 0
         !! This rank's planned transfers as a DONOR (for the next call).
      integer, allocatable :: ks_tr_to(:), ks_tr_jlo(:), ks_tr_jhi(:), ks_seg0(:), ks_segn(:)
         !! Per donor transfer: receiver (1-based rank), row range, record segment.  Host, (np).
      integer, allocatable :: ks_imp_n(:), ks_imp_0(:)
         !! Per donor rank: records imported and their segment offset.  Host, (np).
      real(wp), allocatable :: ks_rowc(:)
         !! Per-row sum of `ks_cost` over the owned columns (the plan's input).  Always (ny).
         !! Latched from `[ocean.kappa_shear] load_balance_selftest_rows` BEFORE `init` (it sizes the
         !! record buffers).  0 = off.
      integer :: ks_ncap = 0
         !! Record capacity (columns) of `ks_rin`/`ks_rout`.
      integer :: ks_nrec = -1
         !! Records in the current list; -1 = list not built yet.
      integer, allocatable :: ks_export(:, :)
      real(wp), allocatable :: ks_cost(:, :)
         !! Last call's outer substeps per column (0 dry): the load-balance plan's cost estimate.
         !! Always allocated (nx,ny), like `ks_export`.
         !! 1 where the column is solved through the record path (the column kernel skips it).
         !! Always allocated (nx,ny): the column kernel indexes it on every build.
      integer, allocatable :: ks_ri(:), ks_rj(:)
         !! Record -> (i, j) of its column.
      real(wp), allocatable :: ks_rin(:)
         !! Packed inputs, (5*nz+1)*ncap: surface-down h, u, v, T, S (nz each), then f^2, per
         !! record (1-D so a segment is one contiguous MPI buffer; kernels see a 2-D view).
      real(wp), allocatable :: ks_rout(:)
         !! Packed outputs, (2*(nz+1)+1, ncap): surface-down kappa_avg, tke_avg, then the cost.
         !! When on, a column carrying vanished (< H_VANISHED) layers is merged onto its massive
         !! sub-grid (rdb_massless), solved on `nzc <= nz` layers, and the kappa/TKE interface
         !! fields are interpolated back, replacing the `max(h, H_VANISHED)` gather floor.
         !! Default off (bit-identical).  A per-column `any(h < H_VANISHED)` precheck makes
         !! healthy columns bypass the merge machinery entirely, so knob-on stays bit-identical on
         !! healthy envelopes (identity-column invariant I1, `tests/test_ocean_massless.F90`).

      ! ---- Vertex (corner) form — MOM6 VERTEX_SHEAR ----
      logical :: at_vertex = .false.
         !! Solve the JHL08 columns at C-grid CORNERS (vorticity points) instead of tracer points,
         !! then average the corner Kd back to tracer points (MOM6 `VERTEX_SHEAR`; the OM5-class
         !! setting).  The corner column sees the native face velocities without the u_h/v_h
         !! centre average, so resolved shear is not damped before the solve.  Default off.
         !! Kd: corner solve -> Pass-C average -> `kd_int` at tracer points.  Kv: routed
         !! corner->face (MOM6 `Kv_shear_Bu` consumed in vertvisc): `kd_corner` feeds
         !! `vdiff_apply_momentum`'s `kv_corner_source` seam scaled by `prandtl_turb`, and the
         !! cell-centred kv merge is suppressed (no corner->centre->face smoothing, no
         !! double-count).  Corner TKE is not carried (`tke_int` is zeroed in vertex mode).
      logical :: vertex_geometric_mean = .false.
         !! Corner->centre averaging: geometric mean of the 4 corner Kd (MOM6
         !! `VERTEX_SHEAR_GEOMETRIC_MEAN`) instead of the arithmetic mean.  A geometric mean is 0
         !! if ANY corner is 0, so pair with `vertex_geomean_kdmin`.
      real(wp) :: vertex_geomean_kdmin = 0.0_wp
         !! Floor (m^2/s) applied to each corner Kd BEFORE the geometric mean (MOM6
         !! `VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN`; inert unless `vertex_geometric_mean`).  With 0
         !! the geometric mean hard-zeros Kd at every shear-zone edge; OM5 configs use 1e-9.

      ! ---- EOS hookup (shared handle from the eos slot) ----
      ! Value copy of the flat-POD `eos_t` set at configure from `ocean_state%eos`; the
      ! buoyancy derivatives use the SAME EOS the dyn-core runs.  Maps onto the device with the
      ! parent.
      type(eos_t) :: eos
      real(wp) :: rho0 = 1035.0_wp
         !! Boussinesq reference density (kg/m^3).

      ! ---- Persistent fields ----
      real(wp), allocatable :: f_centre(:, :)
         !! |f| at cell centres (1/s); filled by `set_f_centre`.
      real(wp), allocatable :: kd_int(:, :, :)
         !! Kappa-shear diffusivity at interfaces (m^2/s), (nx,ny,nz+1),
         !! global bottom-up: zero at bed (K=1) and surface (K=nz+1).
      real(wp), allocatable :: tke_int(:, :, :)
         !! Time-mean TKE at interfaces (m^2/s^2), same shape/convention.  A diagnostic, currently
         !! filled to 0.  Vertex mode zeroes it (corner TKE not carried).

      ! ---- Vertex-mode persistent fields (allocated by `init_vertex`, only when `at_vertex`;
      ! the corner carrier is nz+1 full planes) ----
      real(wp), allocatable :: f_corner(:, :)
         !! SIGNED Coriolis f at C-grid corners (1/s), `(nx+1,ny+1)`; corner (i,j) is the SW
         !! corner of cell (i,j).  The kernel squares it (MOM6 vertex form takes f^2 straight at
         !! the corner, no 4-point average).  Filled by `set_f_corner` (beta-plane) or
         !! `fill_coriolis_corner` at configure.
      real(wp), allocatable :: kd_corner(:, :, :)
         !! Corner diffusivity at interfaces (m^2/s), `(nx+1,ny+1,nz+1)`, global bottom-up.  The
         !! Pass-B -> Pass-C carrier (MOM6 `kappa_vertex`): the corner solve writes it, the
         !! scatter kernel averages it to tracer points, and the momentum vdiff reads it as the
         !! corner Kv source (`kv_corner_source`, scaled by `prandtl_turb`; MOM6 `Kv_shear_Bu`).
         !! A REQUIRED snapshot: fusing solve+scatter would be a read-neighbour/write-own
         !! `do concurrent` race.  Ring corners (ic=1, ic=nx+1, jc=1, jc=ny+1) are never solved
         !! and stay exactly 0.

      ! ---- Column workspace (allocated by `init`) ----
      integer :: nwork = 0
         !! Persistent workers the column kernels run; a worker takes its next
         !! column from a shared counter on the nvfortran GPU build
         !! (`__NVCOMPILER_OPENACC_GPU`), else columns
         !! `w, w + nwork, ...`.  0 before `init`, which sizes it
         !! (and the workspace) by `rdb_array_utils :: ws_default_nwork`.  May be LOWERED afterwards
         !! (the answer does not depend on it -- `kshear_nwork_invariance`),
         !! never raised past the allocation.
      integer :: ws_nzw = 0
         !! Levels (`nz + 1`) of the column workspace, fixed at `init`.
      integer :: ws_nblk = 0
         !! Blocks (`nwork/KS_WL + 1` at `init`) of the warp-blocked per-column scratch
         !! `ws(KS_WL, KS_NSLOT, ws_nzw, ws_nblk)` (the shared column pool `col_pool`) and its
         !! integer twin `iws(KS_WL, ws_nzw, ws_nblk)` for the massless-merge map `kc`
         !! (`col_ipool`): worker `w` owns lane `mod(w-1, KS_WL)+1` of block `(w-1)/KS_WL+1`
         !! (the last block is a never-written spare, see `init`).  Replaces per-thread column
         !! arrays, so nz is not capped at compile time and the footprint is `nwork` columns
         !! instead of the CUDA local-memory reservation (largest frame x 2048 threads x every
         !! SM).  Never read before it is written within a column; not restart state.
   contains
      procedure, non_overridable :: init => ocean_kappa_shear_init
      procedure, non_overridable :: init_vertex => ocean_kappa_shear_init_vertex
      procedure, non_overridable :: destroy => ocean_kappa_shear_destroy
      procedure, non_overridable :: enter_data => ocean_kappa_shear_enter_data
      procedure, non_overridable :: exit_data => ocean_kappa_shear_exit_data
      procedure, non_overridable :: set_f_centre => ocean_kappa_shear_set_f_centre
      procedure, non_overridable :: set_f_corner => ocean_kappa_shear_set_f_corner
      procedure, non_overridable :: bytes => ocean_kappa_shear_bytes
      procedure, non_overridable :: counters_report => ocean_kappa_shear_counters_report
   end type ocean_kappa_shear_t

contains

   ! =================================================================
   ! Lifecycle
   ! =================================================================

   subroutine ocean_kappa_shear_init(this, grid, nz_ml)
      !! Allocate the persistent fields.  Always allocates (configure runs after init, so
      !! `enable` is not yet known); the off-cost is the f_centre + two interface fields.
      class(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      integer :: nx, ny, nz

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml

      allocate (this%f_centre(nx, ny), source=0.0_wp)
      allocate (this%kd_int(nx, ny, nz + 1), source=0.0_wp)
      allocate (this%tke_int(nx, ny, nz + 1), source=0.0_wp)
      allocate (this%ks_export(nx, ny), source=0)
      this%ks_ng = grid%nghost
      this%ks_nxp = grid%nx_phys
      this%ks_nyp = grid%ny_phys
      if (this%diag_counters) then
         allocate (this%ks_cnt(KS_NCNT, nx, ny), source=0.0_wp)
         this%ks_cnt(KC_RIMIN, :, :) = KS_RI_UNSET
      end if
      allocate (this%ks_cost(nx, ny))
      call alloc_fill(this%ks_cost, 0.0_wp)
      allocate (this%ks_perm(nx*ny))
      block
         integer :: c
         do c = 1, nx*ny
            this%ks_perm(c) = c
         end do
      end block
      allocate (this%ks_rowc(ny))
      call alloc_fill(this%ks_rowc, 0.0_wp)
      this%ks_ncap = 0
      if (this%load_balance_selftest_rows > 0) this%ks_ncap = nx*this%load_balance_selftest_rows
      if (this%load_balance) this%ks_ncap = nx*ny
      block
         integer :: npr
         npr = max(comm_env_compute_size(), 1)
         allocate (this%ks_tr_to(npr), this%ks_tr_jlo(npr), this%ks_tr_jhi(npr), this%ks_seg0(npr), &
                   this%ks_segn(npr), this%ks_imp_n(npr), this%ks_imp_0(npr), source=0)
      end block
      ! Load balancing off => one-column placeholders: the column kernel takes the record arrays as
      ! explicit-shape dummies on every call (and NVHPC present-checks what a kernel indexes).
      allocate (this%ks_ri(max(this%ks_ncap, 1)), this%ks_rj(max(this%ks_ncap, 1)), source=0)
      allocate (this%ks_rin((5*nz + 1)*max(this%ks_ncap, 1)), this%ks_rout((2*(nz + 1) + 1)*max(this%ks_ncap, 1)), &
                source=0.0_wp)
      this%ks_nrec = -1

      ! Column workspace.  Sized for the larger of the two column sets
      ! (centres nx*ny; corners (nx-1)*(ny-1)), capped by the worker
      ! count -- the workers share out the rest of the columns.
      ! One spare trailing block: a helper receives `ws(lane, slot, 1, blk)`
      ! as an explicit-shape `(KS_LD, nz + 1)` (or whole-view) dummy, and
      ! sequence association needs that many elements (one block) after the
      ! passed one -- every lane/slot of the last real block would otherwise
      ! be short.
      this%nwork = ws_default_nwork(nx*ny)
      this%ws_nzw = nz + 1
      this%ws_nblk = this%nwork/KS_WL + 1
      call column_pool_reserve(ks_ws_real(this), ks_ws_int(this))

      this%is_init = .true.
   end subroutine ocean_kappa_shear_init

   subroutine ocean_kappa_shear_init_vertex(this, grid, nz_ml)
      !! Allocate the vertex-mode corner fields and set `at_vertex`.  Called at CONFIGURE time
      !! (after `init`, before `enter_data`), deliberately NOT from `init`, so the
      !! (nx+1,ny+1,nz+1) corner carrier is only allocated when the vertex form is selected
      !! (~327 MB at 1000x800x50).
      class(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: nz_ml
      integer :: nx, ny

      nx = grid%nx_total
      ny = grid%ny_total
      this%at_vertex = .true.
      if (.not. allocated(this%f_corner)) then
         allocate (this%f_corner(nx + 1, ny + 1), source=0.0_wp)
      end if
      if (.not. allocated(this%kd_corner)) then
         allocate (this%kd_corner(nx + 1, ny + 1, nz_ml + 1), source=0.0_wp)
      end if
   end subroutine ocean_kappa_shear_init_vertex

   subroutine ocean_kappa_shear_destroy(this)
      class(ocean_kappa_shear_t), intent(inout) :: this
      this%is_init = .false.
      ! Reset the vertex arming with the fields it gates: a destroy -> re-init must not leave
      ! `at_vertex` pointing at deallocated corner fields.
      this%at_vertex = .false.
      if (allocated(this%f_centre)) deallocate (this%f_centre)
      if (allocated(this%kd_int)) deallocate (this%kd_int)
      if (allocated(this%tke_int)) deallocate (this%tke_int)
      if (allocated(this%ks_export)) deallocate (this%ks_export)
      if (allocated(this%ks_cost)) deallocate (this%ks_cost)
      if (allocated(this%ks_cnt)) deallocate (this%ks_cnt)
      if (allocated(this%ks_perm)) deallocate (this%ks_perm)
      if (allocated(this%ks_rowc)) deallocate (this%ks_rowc)
      if (allocated(this%ks_tr_to)) deallocate (this%ks_tr_to, this%ks_tr_jlo, this%ks_tr_jhi, this%ks_seg0, &
                                                this%ks_segn, this%ks_imp_n, this%ks_imp_0)
      this%ks_ntr = 0
      if (allocated(this%ks_ri)) deallocate (this%ks_ri, this%ks_rj, this%ks_rin, this%ks_rout)
      this%ks_ncap = 0
      this%ks_nrec = -1
      if (allocated(this%f_corner)) deallocate (this%f_corner)
      if (allocated(this%kd_corner)) deallocate (this%kd_corner)
      this%nwork = 0
      this%ws_nzw = 0
      this%ws_nblk = 0
   end subroutine ocean_kappa_shear_destroy

   subroutine ocean_kappa_shear_enter_data(this)
      class(ocean_kappa_shear_t), intent(inout) :: this
      select type (this)
      type is (ocean_kappa_shear_t)
         call ocean_kappa_shear_enter_data_impl(this)
      end select
   end subroutine ocean_kappa_shear_enter_data

   subroutine ocean_kappa_shear_enter_data_impl(this)
      type(ocean_kappa_shear_t), intent(inout) :: this
      ! [acc->omp] map the parent first: libomptarget refuses to extend
      ! a partially mapped struct (see map_parent_first in acc_to_omp.py).
#ifndef __INTEL_LLVM_COMPILER
      !$omp target enter data map(to: this)
#endif
      if (allocated(this%f_centre)) then
         !$omp target enter data map(to: this%f_centre)
      end if
      if (allocated(this%kd_int)) then
         !$omp target enter data map(to: this%kd_int)
      end if
      if (allocated(this%tke_int)) then
         !$omp target enter data map(to: this%tke_int)
      end if
      if (allocated(this%ks_export)) then
         !$omp target enter data map(to: this%ks_export, this%ks_perm)
         !$omp target enter data map(alloc: this%ks_cost, this%ks_rowc)
         call device_fill(this%ks_cost, 0.0_wp)
         call device_fill(this%ks_rowc, 0.0_wp)
      end if
      if (allocated(this%ks_cnt)) then
         !$omp target enter data map(to: this%ks_cnt)
      end if
      if (allocated(this%ks_ri)) then
         !$omp target enter data map(to: this%ks_ri, this%ks_rj) map(alloc: this%ks_rin, this%ks_rout)
      end if
      if (allocated(this%f_corner)) then
         !$omp target enter data map(to: this%f_corner)
      end if
      if (allocated(this%kd_corner)) then
         !$omp target enter data map(to: this%kd_corner)
      end if
   end subroutine ocean_kappa_shear_enter_data_impl

   subroutine ocean_kappa_shear_exit_data(this)
      class(ocean_kappa_shear_t), intent(inout) :: this
      select type (this)
      type is (ocean_kappa_shear_t)
         call ocean_kappa_shear_exit_data_impl(this)
      end select
   end subroutine ocean_kappa_shear_exit_data

   subroutine ocean_kappa_shear_exit_data_impl(this)
      type(ocean_kappa_shear_t), intent(inout) :: this
      if (allocated(this%kd_corner)) then
         !$omp target exit data map(delete: this%kd_corner)
      end if
      if (allocated(this%f_corner)) then
         !$omp target exit data map(delete: this%f_corner)
      end if
      if (allocated(this%tke_int)) then
         !$omp target exit data map(delete: this%tke_int)
      end if
      if (allocated(this%ks_export)) then
         ! Two directives, as at enter (ifx holds a reference on `this` per directive).
         !$omp target exit data map(delete: this%ks_cost, this%ks_rowc)
         !$omp target exit data map(delete: this%ks_export, this%ks_perm)
      end if
      if (allocated(this%ks_cnt)) then
         !$omp target exit data map(delete: this%ks_cnt)
      end if
      if (allocated(this%ks_ri)) then
         !$omp target exit data map(delete: this%ks_ri, this%ks_rj, this%ks_rin, this%ks_rout)
      end if
      if (allocated(this%kd_int)) then
         !$omp target exit data map(delete: this%kd_int)
      end if
      if (allocated(this%f_centre)) then
         !$omp target exit data map(delete: this%f_centre)
      end if
#ifndef __INTEL_LLVM_COMPILER
      !$omp target exit data map(release: this)
#endif
   end subroutine ocean_kappa_shear_exit_data_impl

   subroutine ocean_kappa_shear_set_f_centre(this, grid, f_0, beta, y_ref)
      !! Fill `f_centre` with the beta-plane Coriolis magnitude at cell centres,
      !! |f_0 + beta*(y - y_ref)|.  Mirrors EPBL's `set_f_centre`.  Call after `init`, before
      !! `enter_data`.
      class(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: f_0, beta, y_ref
      integer :: i, j, ng
      real(wp) :: y

      ng = grid%nghost
      do j = 1, size(this%f_centre, 2)
         y = (real(j + grid%j_offset_global - ng, wp) - 0.5_wp)*grid%dy
         do i = 1, size(this%f_centre, 1)
            this%f_centre(i, j) = abs(f_0 + beta*(y - y_ref))
         end do
      end do
   end subroutine ocean_kappa_shear_set_f_centre

   subroutine ocean_kappa_shear_set_f_corner(this, grid, f_0, beta, y_ref)
      !! Fill `f_corner` with the SIGNED beta-plane Coriolis at C-grid corners,
      !! f_0 + beta*(y - y_ref), corner row j at y = (j-1-nghost)*dy (half a cell below centre
      !! row j; corner (i,j) is the SW corner of cell (i,j)).  Bit-identical to
      !! `metrics_fill_coriolis`'s beta-plane corner fill.  Call after `init_vertex`, before
      !! `enter_data`.
      class(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: f_0, beta, y_ref
      integer :: i, j, ng
      real(wp) :: y

      ng = grid%nghost
      do j = 1, size(this%f_corner, 2)
         y = real(j + grid%j_offset_global - 1 - ng, wp)*grid%dy
         do i = 1, size(this%f_corner, 1)
            this%f_corner(i, j) = f_0 + beta*(y - y_ref)
         end do
      end do
   end subroutine ocean_kappa_shear_set_f_corner

   ! =================================================================
   ! Merge into the vmix interface fields
   ! =================================================================

   pure subroutine kappa_shear_merge_into_kv_kt(this, nx, ny, nzp1, kv, kt)
      !! Fold the kappa-shear diffusivity into the vmix interface fields, ADDITIVELY (MOM6
      !! interior-diffusivity semantics).  Called EVERY stage (the interior closure rewrites
      !! kv/kt each stage; `kd_int` itself refreshes at thermo cadence).  Interior interfaces
      !! only: K=1 (bed) and K=nz+1 (surface) stay zero in both source and target.
      !!
      !! Vertex mode (`at_vertex`): the CELL-CENTRED kv add is suppressed (kv_fac = 0); the shear
      !! viscosity instead reaches the momentum solve as the corner field `kd_corner`, routed
      !! corner->face inside `vdiff_apply_momentum` (`kv_corner_source`), never via a tracer
      !! point.  Adding it here too would double-count (MOM6 zeroes the tracer-point `Kv_shear`
      !! in the vertex form).  `kt` still receives the Pass-C tracer-point `kd_int` in both modes.
      type(ocean_kappa_shear_t), intent(in) :: this
      integer, intent(in) :: nx, ny, nzp1
         !! Interface-field extents (explicit shape: assumed-shape dummies in a `do concurrent`
         !! kernel make NVHPC walk the descriptor with per-launch memcpys; this runs every stage).
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
         !! Momentum viscosity at interfaces; gets prandtl_turb*kd (column mode) or nothing
         !! (vertex mode, see above).
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
         !! Tracer diffusivity at interfaces; gets kd.

      real(wp) :: kv_fac

      ! Host-hoisted scalar (bit-identical in column mode: kv_fac IS prandtl_turb).
      kv_fac = this%prandtl_turb
      if (this%at_vertex) kv_fac = 0.0_wp

      call ks_merge_impl(nx, ny, nzp1, kv_fac, this%kd_int, kv, kt)
   end subroutine kappa_shear_merge_into_kv_kt

   pure subroutine ks_merge_impl(nx, ny, nzp1, kv_fac, kd_int, kv, kt)
      !! Flat explicit-shape impl of `kappa_shear_merge_into_kv_kt` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).
      integer, intent(in) :: nx, ny, nzp1
      real(wp), intent(in) :: kv_fac
      real(wp), intent(in) :: kd_int(nx, ny, nzp1)
      real(wp), intent(inout) :: kv(nx, ny, nzp1)
      real(wp), intent(inout) :: kt(nx, ny, nzp1)
      integer :: i, j, k

      do concurrent(k=2:nzp1 - 1, j=1:ny, i=1:nx)
         kt(i, j, k) = kt(i, j, k) + kd_int(i, j, k)
         kv(i, j, k) = kv(i, j, k) + kv_fac*kd_int(i, j, k)
      end do
   end subroutine ks_merge_impl

   ! =================================================================
   ! Main compute (outer shim)
   ! =================================================================

   subroutine kappa_shear_compute(grid, this, ms, dt, wet_t, wet_u, wet_v)
      !! Run kappa-shear over the domain: fill `this%kd_int` (interface diffusivity).  Call at
      !! thermo cadence with the thermo dt.  Outer shim: dereferences the tracer-registry `c`
      !! arrays on the host (the array-of-DT indirection blocks NVHPC device codegen), then
      !! forwards to the column kernel.  Velocities reach the kernel as the C-grid face arrays,
      !! face-averaged to tracer points inside (same source as the PP81 interior shear).
      !!
      !! Vertex mode (`at_vertex`): solves the columns at C-grid corners from the NATIVE face
      !! velocities (no centre average), then averages the corner Kd back to tracer points: two
      !! kernels with `kd_corner` as the required carrier.  Needs the metrics wet masks
      !! (halo-valid `wet_T` + face masks); fail-loud if absent.
      type(hgrid_t), intent(in) :: grid
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(multilayer_state_t), intent(in), target :: ms
      real(wp), intent(in) :: dt
      ! assumed-shape-ok: host shim only — forwarded to the flat kernels
      ! as explicit-shape dummies; thermo cadence.
      real(wp), intent(in), optional :: wet_t(:, :)
         !! Halo-valid tracer-cell wet mask (`metrics%wet_T`), (nx,ny).
      real(wp), intent(in), optional :: wet_u(:, :)  ! assumed-shape-ok: host shim; thermo cadence
         !! u-face open mask (`metrics%wet_u`), (nx+1,ny).
      real(wp), intent(in), optional :: wet_v(:, :)  ! assumed-shape-ok: host shim; thermo cadence
         !! v-face open mask (`metrics%wet_v`), (nx,ny+1).
      integer :: nzw, nblk
      type(timer_type) :: ks_tm
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) return
      call density_salinity(ms, s_rho)

      ! Workspace extents as LOCALS: the kernels also take `this`, and a component of it passed
      ! by reference is mapped on its own first, which leaves `this` "partially present".
      nzw = this%ws_nzw
      nblk = this%ws_nblk
      call column_pool_ensure(ks_ws_real(this), ks_ws_int(this))
      if (this%at_vertex) then
         if (.not. (present(wet_t) .and. present(wet_u) .and. present(wet_v))) then
            error stop "kappa_shear_compute: at_vertex requires the wet_t/wet_u/wet_v masks"
         end if
         call kappa_shear_vertex_kernel(this, grid%nx_total, grid%ny_total, &
                                        ms%nz_ml, dt, nzw, &
                                        nblk, col_pool, col_ipool, &
                                        col_ipool(ks_ws_int(this)), &
                                        ms%h_layer, ms%u_face_x_layer, &
                                        ms%v_face_y_layer, &
                                        ms%tracers(ms%idx_temperature)%c, &
                                        s_rho, &
                                        wet_t, wet_u, wet_v)
         call kappa_shear_vertex_scatter(grid%nx_total, grid%ny_total, &
                                         ms%nz_ml + 1, &
                                         this%vertex_geometric_mean, &
                                         this%vertex_geomean_kdmin, &
                                         wet_t, this%kd_corner, &
                                         this%kd_int, this%tke_int)
      else
         if (this%load_balance) then
            call profiler_start("ks_lb_prepare")
            call ks_lb_prepare(this, grid, ms)
            call profiler_stop("ks_lb_prepare")
         end if
         if (this%ks_ncap > 0 .and. .not. this%load_balance) then
            if (this%ks_nrec < 0) call ks_build_selftest_list(this, grid, ms)
            if (this%ks_nrec > 0) then
               call kappa_shear_pack_records(grid%nx_total, grid%ny_total, ms%nz_ml, this%ks_nrec, &
                                             this%ks_ri, this%ks_rj, this%massless_merge, ms%h_layer, &
                                             ms%u_face_x_layer, ms%v_face_y_layer, &
                                             ms%tracers(ms%idx_temperature)%c, &
                                             s_rho, this%f_centre, this%ks_rin)
            end if
         end if
         call profiler_start("ks_column_kernel")
         call ks_tm%start()
         call kappa_shear_column_kernel(grid, this, ms, &
                                        ms%tracers(ms%idx_temperature)%c, &
                                        s_rho, dt, &
                                        nzw, nblk, &
                                        col_pool, col_ipool, col_ipool(ks_ws_int(this)), &
                                        merge(this%ks_nsolve, max(this%ks_nrec, 0), this%load_balance), &
                                        max(this%ks_ncap, 1), this%ks_rin, this%ks_rout)
         call ks_tm%stop()
         this%ks_t_kernel = real(ks_tm%get_elapsed_time(), wp)
         call profiler_stop("ks_column_kernel")
         if (this%ks_nrec > 0 .and. .not. this%load_balance) then
            call kappa_shear_unpack_records(grid%nx_total, grid%ny_total, ms%nz_ml, this%ks_nrec, &
                                            this%ks_ri, this%ks_rj, this%ks_rout, this%kd_int, this%tke_int, &
                                            this%ks_cost)
         end if
         if (this%longest_first .and. .not. this%load_balance) call ks_build_perm(this, grid)
         if (this%load_balance) then
            call profiler_start("ks_lb_finish")
            call ks_lb_finish(this, grid, ms)
            call profiler_stop("ks_lb_finish")
            if (this%longest_first) call ks_build_perm(this, grid)
            call profiler_start("ks_lb_plan")
            call ks_lb_plan(this, grid, this%load_balance_log)
            call profiler_stop("ks_lb_plan")
         else if (this%load_balance_log) then
            call ks_lb_plan(this, grid, .true.)
         end if
      end if
   end subroutine kappa_shear_compute

   pure subroutine ks_row_costs(nx, ny, ng, nxp, nyp, cost, rowc)
      !! Per owned row, the sum of last call's per-column cost (outer substeps).  One thread per
      !! row, a sequential sum along it: deterministic.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: cost(nx, ny)
      real(wp), intent(inout) :: rowc(ny)
      integer :: i, j
      real(wp) :: acc
      do concurrent(j=1:ny) local(i, acc)
         acc = 0.0_wp
         if (j > ng .and. j <= ng + nyp) then
            !$acc loop seq
            do i = ng + 1, ng + nxp
               acc = acc + cost(i, j)
            end do
         end if
         rowc(j) = acc
      end do
   end subroutine ks_row_costs

   function ks_kept_cost(nx, ny, ng, nxp, nyp, cost, export) result(total)
      !! Cost of the owned columns this rank solved itself (not exported) on the last call.
      integer, intent(in) :: nx, ny, ng, nxp, nyp
      real(wp), intent(in) :: cost(nx, ny)
      integer, intent(in) :: export(nx, ny)
      real(wp) :: total
      integer :: i, j
      total = 0.0_wp
      !$omp target teams distribute parallel do collapse(2) reduction(+:total)
      do j = ng + 1, ng + nyp
         do i = ng + 1, ng + nxp
            if (export(i, j) == 0) total = total + cost(i, j)
         end do
      end do
   end function ks_kept_cost

   function ks_import_cost(nout, ncap, nrec, rout) result(total)
      !! Cost of the records imported and solved here on the last call (their last output value).
      integer, intent(in) :: nout, ncap, nrec
      real(wp), intent(in) :: rout(nout, ncap)
      real(wp) :: total
      integer :: r
      total = 0.0_wp
      if (nrec <= 0) return
      !$omp target teams distribute parallel do reduction(+:total)
      do r = 1, nrec
         total = total + rout(nout, r)
      end do
   end function ks_import_cost

   pure subroutine ks_greedy_plan(np, loads, ntr, tr_from, tr_to, tr_amt)
      !! Deterministic donor -> receiver pairing (every rank computes the same plan from the same
      !! loads): donors (load > mean) and receivers (load < mean), both in rank order, are matched
      !! with two pointers; each transfer moves min(remaining excess, remaining deficit).
      integer, intent(in) :: np
      real(wp), intent(in) :: loads(np)
      integer, intent(out) :: ntr
      integer, intent(out) :: tr_from(2*np), tr_to(2*np)
      real(wp), intent(out) :: tr_amt(2*np)
      real(wp) :: mean, amt
      real(wp) :: ex(np), de(np)
      integer :: d, r
      mean = sum(loads)/real(np, wp)
      ex = max(loads - mean, 0.0_wp)
      de = max(mean - loads, 0.0_wp)
      ntr = 0
      d = 1
      r = 1
      do while (d <= np .and. r <= np)
         if (ex(d) <= 0.0_wp) then
            d = d + 1
            cycle
         end if
         if (de(r) <= 0.0_wp) then
            r = r + 1
            cycle
         end if
         amt = min(ex(d), de(r))
         if (ntr < 2*np) then
            ntr = ntr + 1
            tr_from(ntr) = d
            tr_to(ntr) = r
            tr_amt(ntr) = amt
         end if
         ex(d) = ex(d) - amt
         de(r) = de(r) - amt
      end do
   end subroutine ks_greedy_plan

   subroutine ks_lb_plan(this, grid, do_log)
      !! The load-balance plan for the NEXT call, from this call's per-column costs: loads, the greedy
      !! donor -> receiver transfers, and this rank's donor rows (`ks_tr_*`).  Optionally logged
      !! on rank 0 (rows and cost per transfer, predicted max/mean).
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      logical, intent(in) :: do_log
         !! Log the plan on rank 0.
      integer :: np, me, ntr, t, nyp, ng, jrow, nrows
      real(wp), allocatable :: loc(:), loads(:), mv_loc(:), mv_cost(:), mv_rows_loc(:), mv_rows(:)
      integer, allocatable :: tr_from(:), tr_to(:)
      real(wp), allocatable :: tr_amt(:)
      real(wp) :: got, mean, newmax, fcal, s_solved
      character(len=256) :: line
      np = comm_env_compute_size()
      me = comm_env_compute_rank() + 1
      ng = grid%nghost
      nyp = grid%ny_phys
      call ks_row_costs(grid%nx_total, grid%ny_total, ng, grid%nx_phys, nyp, this%ks_cost, this%ks_rowc)
      !$omp target update from(this%ks_rowc)
      allocate (loc(np), loads(np), source=0.0_wp)
      ! Calibrate cost units into seconds on THIS rank: the kernel time over the cost it actually
      ! solved (its kept columns + the imported records).  A donor whose work runs slower per unit
      ! than the proxy says then exports more.
      fcal = 1.0_wp
      if (this%ks_t_kernel > 0.0_wp) then
         s_solved = ks_kept_cost(grid%nx_total, grid%ny_total, ng, grid%nx_phys, nyp, this%ks_cost, &
                                 this%ks_export) + &
                    ks_import_cost(2*(size(this%kd_int, 3)) + 1, max(this%ks_ncap, 1), this%ks_nsolve, &
                                   this%ks_rout)
         if (s_solved > 0.0_wp) fcal = this%ks_t_kernel/s_solved
      end if
      loc(me) = fcal*sum(this%ks_rowc(ng + 1:ng + nyp))
      call halo_allreduce_sum_vec(loc, loads, np)
      allocate (tr_from(2*np), tr_to(2*np), tr_amt(2*np))
      call ks_greedy_plan(np, loads, ntr, tr_from, tr_to, tr_amt)
      ! Donor side: rows from the north end of the owned strip, while the row's centre stays
      ! within the transfer's amount.
      allocate (mv_loc(np*np), mv_cost(np*np), mv_rows_loc(np*np), mv_rows(np*np), source=0.0_wp)
      jrow = ng + nyp
      this%ks_ntr = 0
      do t = 1, ntr
         if (tr_from(t) /= me) cycle
         got = 0.0_wp
         nrows = 0
         do while (jrow > ng)
            if (got + 0.5_wp*fcal*this%ks_rowc(jrow) > tr_amt(t)) exit
            got = got + fcal*this%ks_rowc(jrow)
            nrows = nrows + 1
            jrow = jrow - 1
         end do
         mv_loc((tr_from(t) - 1)*np + tr_to(t)) = got
         mv_rows_loc((tr_from(t) - 1)*np + tr_to(t)) = real(nrows, wp)
         if (nrows > 0 .and. this%ks_ntr < size(this%ks_tr_to)) then
            this%ks_ntr = this%ks_ntr + 1
            this%ks_tr_to(this%ks_ntr) = tr_to(t)
            this%ks_tr_jlo(this%ks_ntr) = jrow + 1
            this%ks_tr_jhi(this%ks_ntr) = jrow + nrows
         end if
      end do
      call halo_allreduce_sum_vec(mv_loc, mv_cost, np*np)
      call halo_allreduce_sum_vec(mv_rows_loc, mv_rows, np*np)
      if (me == 1 .and. do_log) then
         mean = sum(loads)/real(np, wp)
         write (line, '("kshear load-balance plan: loads min/mean/max = ",es10.3,1x,es10.3,1x,es10.3, &
               &"  (max/mean ",f5.2,"),  ",i0," transfers")') minval(loads), mean, maxval(loads), &
            maxval(loads)/max(mean, tiny(mean)), ntr
         call logger%info(trim(line))
         do t = 1, ntr
            write (line, '("  rank ",i0," -> rank ",i0,": ",i0," rows, cost ",es10.3," (plan ",es10.3,")")') &
               tr_from(t) - 1, tr_to(t) - 1, nint(mv_rows((tr_from(t) - 1)*np + tr_to(t))), &
               mv_cost((tr_from(t) - 1)*np + tr_to(t)), tr_amt(t)
            call logger%info(trim(line))
         end do
         newmax = 0.0_wp
         do t = 1, np
            newmax = max(newmax, loads(t) - sum(mv_cost((t - 1)*np + 1:t*np)) + sum(mv_cost(t:np*np:np)))
         end do
         write (line, '("  predicted max/mean after load balancing: ",f5.2)') newmax/max(mean, tiny(mean))
         call logger%info(trim(line))
      end if
   end subroutine ks_lb_plan

   subroutine ks_lb_send_recv(buf, a, n, peer, tag, is_send, req)
      !! One CUDA-aware point-to-point on a segment `buf(a:a+n-1)` of a device-resident record
      !! buffer (pic_mpi_lib, like the halo exchanges).
      real(wp), intent(inout) :: buf(:)
      integer, intent(in) :: a, n, peer, tag
      logical, intent(in) :: is_send
      type(request_t), intent(out) :: req
      type(comm_t) :: comm
      comm = comm_env_compute_comm()
      !$omp target data use_device_addr(buf)
      if (is_send) then
         call KS_ISEND_N(comm, buf(a:a + n - 1), n, peer, tag, req)
      else
         call KS_IRECV_N(comm, buf(a:a + n - 1), n, peer, tag, req)
      end if
      !$omp end target data
   end subroutine ks_lb_send_recv

   subroutine ks_lb_prepare(this, grid, ms)
      !! Load balancing, before the column kernel: carry out the plan made at the end of the
      !! previous call.  Donors list + pack the wet columns of their planned rows and send one
      !! segment per receiver; a P x P allreduce of record counts tells every receiver what comes
      !! from whom; receivers post the receives and wait, then solve the imports in the one launch.
      !! The same allreduce carries every rank's import capacity, so an over-capacity plan is
      !! seen by EVERY rank and all stop together (a receiver-only check would leave the donors
      !! waiting on sends that are never received).
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in), target :: ms
      integer :: np, me, t, i, j, n, nin, d, off, nreq, ng, r
      real(wp), allocatable :: cl(:), cnt(:)
      type(request_t), allocatable :: reqs(:)
      type(MPI_Status), allocatable :: stats(:)
      real(wp), pointer, contiguous :: s_rho(:, :, :)
      np = comm_env_compute_size()
      me = comm_env_compute_rank() + 1
      ng = grid%nghost
      nin = 5*ms%nz_ml + 1
      this%ks_nrec = 0
      this%ks_nsolve = 0
      if (this%ks_export_any) then
         this%ks_export = 0
         !$omp target update to(this%ks_export)
         this%ks_export_any = .false.
      end if
      ! cl(1:np*np): record counts, donor-major; cl(np*np + r): rank r's import capacity.
      allocate (cl(np*np + np), cnt(np*np + np), source=0.0_wp)
      cl(np*np + me) = real(this%ks_ncap, wp)
      ! Donor: the wet columns of the planned rows, grouped by receiver in plan order.
      n = 0
      do t = 1, this%ks_ntr
         this%ks_seg0(t) = n
         do j = this%ks_tr_jlo(t), this%ks_tr_jhi(t)
            do i = ng + 1, ng + grid%nx_phys
               if (ms%wet_mask(i, j) > 0.0_wp .and. n < this%ks_ncap) then
                  n = n + 1
                  this%ks_ri(n) = i
                  this%ks_rj(n) = j
                  this%ks_export(i, j) = 1
               end if
            end do
         end do
         this%ks_segn(t) = n - this%ks_seg0(t)
         cl((me - 1)*np + this%ks_tr_to(t)) = real(this%ks_segn(t), wp)
      end do
      this%ks_nrec = n
      call halo_allreduce_sum_vec(cl, cnt, np*np + np)
      if (sum(cnt(1:np*np)) <= 0.0_wp) return
      ! Rank-uniform capacity check: every rank tests every receiver against the same numbers.
      do r = 1, np
         if (sum(cnt(r:np*np:np)) > cnt(np*np + r)) then
            call logger%error("kappa-shear load balance: rank "//to_string(r - 1)// &
                              " would import more columns than its capacity")
            error stop "kappa-shear load balance: import capacity exceeded"
         end if
      end do
      allocate (reqs(2*np), stats(2*np))
      nreq = 0
      if (n > 0) then
         this%ks_export_any = .true.
         !$omp target update to(this%ks_ri(1:n), this%ks_rj(1:n), this%ks_export)
         call density_salinity(ms, s_rho)
         call kappa_shear_pack_records(grid%nx_total, grid%ny_total, ms%nz_ml, n, &
                                       this%ks_ri, this%ks_rj, this%massless_merge, ms%h_layer, &
                                       ms%u_face_x_layer, ms%v_face_y_layer, &
                                       ms%tracers(ms%idx_temperature)%c, &
                                       s_rho, this%f_centre, this%ks_rin)
         do t = 1, this%ks_ntr
            if (this%ks_segn(t) <= 0) cycle
            nreq = nreq + 1
            call ks_lb_send_recv(this%ks_rin, this%ks_seg0(t)*nin + 1, this%ks_segn(t)*nin, &
                                 this%ks_tr_to(t) - 1, KS_TAG_REC, .true., reqs(nreq))
         end do
      end if
      ! Receiver: imports from every donor, in donor rank order.
      off = 0
      do d = 1, np
         n = nint(cnt((d - 1)*np + me))
         this%ks_imp_n(d) = n
         this%ks_imp_0(d) = off
         if (n <= 0) cycle
         nreq = nreq + 1
         call ks_lb_send_recv(this%ks_rin, off*nin + 1, n*nin, d - 1, KS_TAG_REC, .false., reqs(nreq))
         off = off + n
      end do
      this%ks_nsolve = off
      if (nreq > 0) call waitall(reqs(1:nreq), stats(1:nreq))
   end subroutine ks_lb_prepare

   subroutine ks_lb_finish(this, grid, ms)
      !! Load balancing, after the column kernel: receivers return the solved records to their
      !! donors; donors receive them and scatter like local columns.
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms
      integer :: np, d, t, nout, nreq
      type(request_t), allocatable :: reqs(:)
      type(MPI_Status), allocatable :: stats(:)
      np = comm_env_compute_size()
      nout = 2*(ms%nz_ml + 1) + 1
      allocate (reqs(2*np), stats(2*np))
      nreq = 0
      do d = 1, np
         if (this%ks_imp_n(d) <= 0) cycle
         nreq = nreq + 1
         call ks_lb_send_recv(this%ks_rout, this%ks_imp_0(d)*nout + 1, this%ks_imp_n(d)*nout, &
                              d - 1, KS_TAG_RES, .true., reqs(nreq))
      end do
      do t = 1, this%ks_ntr
         if (this%ks_segn(t) <= 0) cycle
         nreq = nreq + 1
         call ks_lb_send_recv(this%ks_rout, this%ks_seg0(t)*nout + 1, this%ks_segn(t)*nout, &
                              this%ks_tr_to(t) - 1, KS_TAG_RES, .false., reqs(nreq))
      end do
      if (nreq > 0) call waitall(reqs(1:nreq), stats(1:nreq))
      if (this%ks_nrec > 0) then
         call kappa_shear_unpack_records(grid%nx_total, grid%ny_total, ms%nz_ml, this%ks_nrec, &
                                         this%ks_ri, this%ks_rj, this%ks_rout, this%kd_int, this%tke_int, &
                                         this%ks_cost)
      end if
      this%ks_imp_n = 0
   end subroutine ks_lb_finish

   subroutine ks_build_perm(this, grid)
      !! Longest-first order for the next call: bucket the columns by log2 of this call's cost
      !! (descending), stable (column index order) within a bucket -- O(ncol), deterministic.
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, parameter :: NB = 48
      integer :: nx, ny, c, b
      integer :: cnt(0:NB), pos(0:NB)
      integer, allocatable :: key(:)
      nx = grid%nx_total
      ny = grid%ny_total
      !$omp target update from(this%ks_cost)
      allocate (key(nx*ny))
      cnt = 0
      do c = 1, nx*ny
         b = min(NB, max(0, exponent(max(this%ks_cost(mod(c - 1, nx) + 1, (c - 1)/nx + 1), 0.5_wp))))
         key(c) = b
         cnt(b) = cnt(b) + 1
      end do
      pos(NB) = 1
      do b = NB - 1, 0, -1
         pos(b) = pos(b + 1) + cnt(b + 1)
      end do
      do c = 1, nx*ny
         this%ks_perm(pos(key(c))) = c
         pos(key(c)) = pos(key(c)) + 1
      end do
      !$omp target update to(this%ks_perm)
   end subroutine ks_build_perm

   subroutine ks_build_selftest_list(this, grid, ms)
      !! Load-balancing step 1 (DEV): the record list is the wet columns of the first
      !! `load_balance_selftest_rows` OWNED rows of this tile.  Static (the wet mask is), built once.
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(in) :: ms
      integer :: i, j, n, ng
      ng = grid%nghost
      n = 0
      this%ks_export = 0
      do j = ng + 1, ng + min(this%load_balance_selftest_rows, grid%ny_phys)
         do i = ng + 1, ng + grid%nx_phys
            if (ms%wet_mask(i, j) > 0.0_wp .and. n < this%ks_ncap) then
               n = n + 1
               this%ks_ri(n) = i
               this%ks_rj(n) = j
               this%ks_export(i, j) = 1
            end if
         end do
      end do
      this%ks_nrec = n
      !$omp target update to(this%ks_ri, this%ks_rj, this%ks_export)
   end subroutine ks_build_selftest_list

   pure subroutine kappa_shear_pack_records(nx, ny, nz, nrec, ri, rj, merge_on, h_layer, u_face, v_face, &
                                            hT, hS, f_centre, rin)
      !! Gather each record's column exactly as `kappa_shear_column_kernel` does (index flip,
      !! centred velocities, the knob-off thickness floor) plus f^2, into one packed record.
      integer, intent(in) :: nx, ny, nz, nrec
      integer, intent(in) :: ri(nrec), rj(nrec)
      logical, intent(in) :: merge_on
      real(wp), intent(in) :: h_layer(nx, ny, nz), u_face(nx + 1, ny, nz), v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: hT(nx, ny, nz), hS(nx, ny, nz), f_centre(nx, ny)
      real(wp), intent(inout) :: rin(5*nz + 1, nrec)
      integer :: r, i, j, k, kg
      real(wp) :: hk
      do concurrent(r=1:nrec) local(i, j, k, kg, hk)
         i = ri(r)
         j = rj(r)
         !$acc loop seq
         do k = 1, nz
            kg = nz + 1 - k
            hk = h_layer(i, j, kg)
            if (.not. merge_on) hk = max(hk, H_VANISHED)
            rin(k, r) = hk
            rin(nz + k, r) = 0.5_wp*(u_face(i, j, kg) + u_face(i + 1, j, kg))
            rin(2*nz + k, r) = 0.5_wp*(v_face(i, j, kg) + v_face(i, j + 1, kg))
            rin(3*nz + k, r) = hT(i, j, kg)
            rin(4*nz + k, r) = hS(i, j, kg)
         end do
         rin(5*nz + 1, r) = f_centre(i, j)*f_centre(i, j)
      end do
   end subroutine kappa_shear_pack_records

   pure subroutine kappa_shear_unpack_records(nx, ny, nz, nrec, ri, rj, rout, kd_int, tke_int, cost)
      !! Scatter solved records exactly as the column kernel scatters a wet column.
      integer, intent(in) :: nx, ny, nz, nrec
      integer, intent(in) :: ri(nrec), rj(nrec)
      real(wp), intent(in) :: rout(2*(nz + 1) + 1, nrec)
      real(wp), intent(inout) :: kd_int(nx, ny, nz + 1), tke_int(nx, ny, nz + 1)
      real(wp), intent(inout) :: cost(nx, ny)
      integer :: r, i, j, k, kg
      do concurrent(r=1:nrec) local(i, j, k, kg)
         i = ri(r)
         j = rj(r)
         !$acc loop seq
         do k = 1, nz + 1
            kg = nz + 2 - k
            kd_int(i, j, kg) = rout(k, r)
            tke_int(i, j, kg) = rout(nz + 1 + k, r)
         end do
         kd_int(i, j, 1) = 0.0_wp
         kd_int(i, j, nz + 1) = 0.0_wp
         tke_int(i, j, 1) = 0.0_wp
         tke_int(i, j, nz + 1) = 0.0_wp
         cost(i, j) = rout(2*(nz + 1) + 1, r)
      end do
   end subroutine kappa_shear_unpack_records

   pure subroutine kappa_shear_column_kernel(grid, this, ms, hT, hS, dt, &
                                             nzw, nblk, ws, iws, ctr, nrec, ncap, rin, rout)
      !! Per-column JHL08 solve: one `do concurrent` over the `this%nwork` persistent workers.
      !! Each worker takes columns from the shared counter `ctr` on the nvfortran GPU build
      !! (`__NVCOMPILER_OPENACC_GPU`), else `w, w + nwork, ...`, serially in surface-down order,
      !! in its lane of the warp-blocked workspace `ws` (`KS_NSLOT`). Column `c` is cell
      !! `(mod(c-1,nx)+1, (c-1)/nx+1)`. Pipeline: gather (flip to surface-down; `h` floored,
      !! `u,v` averaged to centre), massless merge (only for columns with a layer thinner than the
      !! merge threshold `ks_merge_threshold`),
      !! Picard (kappa,Q) predictor-corrector substepping, scatter (flip back; `kd_int` zero at
      !! bed, surface and in dry columns).
      type(hgrid_t), intent(in) :: grid
      type(ocean_kappa_shear_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      ! assumed-shape-ok: tracer registry outer-shim — caller host-dereferences
      ! ms%tracers(idx)%c before passing; size varies per tracer slot
      ! (see CLAUDE.md "outer-shim + flat-impl" pattern); thermo cadence.
      real(wp), intent(in) :: hT(:, :, :)
         !! Temperature concentration (degC), host-dereferenced.
      real(wp), intent(in) :: hS(:, :, :)  ! assumed-shape-ok: tracer registry outer-shim; thermo cadence
         !! Salinity concentration (PSU), host-dereferenced.
      real(wp), intent(in) :: dt
      integer, intent(in) :: nzw, nblk
         !! Workspace extents: `nz_alloc + 1` interfaces, `nwork/KS_WL + 1` blocks.
      real(wp), intent(inout) :: ws(KS_WL, KS_NSLOT, nzw, nblk)
         !! The column workspace (`col_pool`), passed flat: the kernel never reaches it through
         !! `this` (a derived-type component in an acc data region is not
         !! attached to the kernel's implicit copy of `this`).
      integer, intent(inout) :: iws(KS_WL, nzw, nblk)
         !! The integer workspace (`col_ipool`), passed flat (same reason).
      integer, intent(inout) :: ctr(1)
      integer, intent(in) :: nrec, ncap
         !! Packed records solved in the SAME launch, after the local columns' slots (work
         !! load balancing: imported columns, or the same-rank self-test); `ncap` their capacity.
      real(wp), intent(in) :: rin(5*ms%nz_ml + 1, ncap)
      real(wp), intent(inout) :: rout(2*(ms%nz_ml + 1) + 1, ncap)
         !! The column-scheduling counter: the integer pool's element after `iws`.

      integer :: i, j, k, kg, nx, ny, nz, nzc, nwork, ncol
      integer :: w, slot, lane, blk, itc, r, n_out, lslot, cidx
      real(wp) :: f2_val, hk
      logical :: merge_on, do_merge, is_rec, solve
      real(wp) :: h_merge
         !! Massless-merge threshold for this call (`ks_merge_threshold`).
      real(wp) :: cstat(KS_NSTAT)

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      merge_on = this%massless_merge
      h_merge = ks_merge_threshold(this, dt)
      nwork = this%nwork
      ncol = nx*ny
      if (nz + 1 > nzw) error stop "kappa_shear_column_kernel: workspace has fewer layers than nz"
      if (nwork < 1 .or. nwork > KS_WL*(nblk - 1)) error stop "kappa_shear_column_kernel: nwork out of range"

      ! The caller maps the workspace (`enter_data`); `present` names it
      ! whole.  Without a clause the implicit one covers only the slots the
      ! loop body names, and the helpers' slots (reached by sequence
      ! association) fault.  `present`, not `create`: the kernel is `pure`,
      ! and the OpenMP translation drops `present` but turns `create` into
      ! a `target data` region, which a pure procedure may not hold.
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      ! Column scheduling. On the nvfortran OpenACC GPU build a worker takes its next column
      ! from the shared counter `ctr`, so a lane whose columns converge early keeps working
      ! (per-column cost varies with shear). Other builds take columns `w, w + nwork, ...`:
      ! gfortran, ifx and Flang have no atomic inside `do concurrent` here, and nvfortran's
      ! `-acc=multicore` loses columns with it. The answer is the same either way: a column
      ! reads only its own gather and lane workspace, which it writes before reading.
      ! Load-bearing on nvfortran 26.9 (-O1 and up): ONE increment-then-read capture at the
      ! top of each iteration. A second capture before the loop, or read-then-increment,
      ! re-reads the first column every iteration (`kshear_nwork_invariance` then fails).
      do concurrent(w=1:1)
         ctr(w) = 0
      end do
      do concurrent(w=1:nwork) &
         local(i, j, slot, lane, blk, k, kg, nzc, f2_val, hk, do_merge, itc, r, is_rec, solve, n_out, lslot, cidx, cstat)
         lane = mod(w - 1, KS_WL) + 1
         blk = (w - 1)/KS_WL + 1
         !$acc loop seq
         do itc = 1, ncol + nrec
#ifdef __NVCOMPILER_OPENACC_GPU
            !$acc atomic capture
            ctr(1) = ctr(1) + 1
            slot = ctr(1)
            !$acc end atomic
#else
            slot = w + (itc - 1)*nwork
#endif
            if (slot > ncol + nrec) exit
            ! Slots 1..ncol are this tile's columns, ncol+1..ncol+nrec the packed records: one
            ! launch, one tail.  Both fill the same workspace lanes and run the same core.
            ! Longest-first: the imported records (from the heaviest ranks) take the FIRST slots,
            ! then the local columns in `ks_perm` order (descending last-call cost).
            if (this%longest_first) then
               if (slot <= nrec) then
                  lslot = ncol + slot
               else
                  lslot = slot - nrec
               end if
            else
               lslot = slot
            end if
            if (lslot <= ncol) then
               is_rec = .false.
               r = 0
               cidx = this%ks_perm(lslot)
               i = mod(cidx - 1, nx) + 1
               j = (cidx - 1)/nx + 1
               ! Solved through the packed-record path (load balancing): its kd/tke come from there.
               if (this%ks_export(i, j) /= 0) cycle
               solve = ms%wet_mask(i, j) > 0.0_wp
               if (solve) then
                  ! ---- Gather with the index flip (local k=1 = surface) ----
                  !$acc loop seq
                  do k = 1, nz
                     kg = nz + 1 - k
                     hk = ms%h_layer(i, j, kg)
                     if (.not. merge_on) hk = max(hk, H_VANISHED)
                     ws(lane, S_H_SD, k, blk) = hk
                     ws(lane, S_U_SD, k, blk) = 0.5_wp*(ms%u_face_x_layer(i, j, kg) + &
                                                        ms%u_face_x_layer(i + 1, j, kg))
                     ws(lane, S_V_SD, k, blk) = 0.5_wp*(ms%v_face_y_layer(i, j, kg) + &
                                                        ms%v_face_y_layer(i, j + 1, kg))
                     ws(lane, S_T_SD, k, blk) = hT(i, j, kg)
                     ws(lane, S_S_SD, k, blk) = hS(i, j, kg)
                  end do
                  f2_val = this%f_centre(i, j)*this%f_centre(i, j)
               end if
            else
               is_rec = .true.
               solve = .true.
               r = lslot - ncol
               i = 0
               j = 0
               !$acc loop seq
               do k = 1, nz
                  ws(lane, S_H_SD, k, blk) = rin(k, r)
                  ws(lane, S_U_SD, k, blk) = rin(nz + k, r)
                  ws(lane, S_V_SD, k, blk) = rin(2*nz + k, r)
                  ws(lane, S_T_SD, k, blk) = rin(3*nz + k, r)
                  ws(lane, S_S_SD, k, blk) = rin(4*nz + k, r)
               end do
               f2_val = rin(5*nz + 1, r)
            end if

            n_out = 0
            if (solve) then
#include "rdb_ocean_kappa_shear_column_core.inc"
            end if

            if (this%diag_counters .and. solve .and. .not. is_rec) then
               ! One thread owns column (i, j): plain read-modify-write, no atomics.
               this%ks_cnt(KC_CALLS, i, j) = this%ks_cnt(KC_CALLS, i, j) + 1.0_wp
               if (cstat(ST_ITERS) > 0.0_wp) this%ks_cnt(KC_ACTIVE, i, j) = this%ks_cnt(KC_ACTIVE, i, j) + 1.0_wp
               this%ks_cnt(KC_ITERS_SUM, i, j) = this%ks_cnt(KC_ITERS_SUM, i, j) + cstat(ST_ITERS)
               this%ks_cnt(KC_ITERS_MAX, i, j) = max(this%ks_cnt(KC_ITERS_MAX, i, j), cstat(ST_ITERS))
               this%ks_cnt(KC_SUB_SUM, i, j) = this%ks_cnt(KC_SUB_SUM, i, j) + cstat(ST_SUB)
               this%ks_cnt(KC_SUB_MAX, i, j) = max(this%ks_cnt(KC_SUB_MAX, i, j), cstat(ST_SUB))
               this%ks_cnt(KC_TRIALS, i, j) = this%ks_cnt(KC_TRIALS, i, j) + cstat(ST_TRIALS)
               this%ks_cnt(KC_CAP_INNER, i, j) = this%ks_cnt(KC_CAP_INNER, i, j) + cstat(ST_CAP_INNER)
               this%ks_cnt(KC_CAP_SUB, i, j) = this%ks_cnt(KC_CAP_SUB, i, j) + cstat(ST_CAP_SUB)
               if (cstat(ST_RIMIN) < 0.5_wp*KS_RI_UNSET) then
                  this%ks_cnt(KC_RIMIN, i, j) = min(this%ks_cnt(KC_RIMIN, i, j), cstat(ST_RIMIN))
                  this%ks_cnt(KC_RISUM, i, j) = this%ks_cnt(KC_RISUM, i, j) + cstat(ST_RIMIN)
                  this%ks_cnt(KC_RICNT, i, j) = this%ks_cnt(KC_RICNT, i, j) + 1.0_wp
               end if
               this%ks_cnt(KC_NSRC, i, j) = this%ks_cnt(KC_NSRC, i, j) + cstat(ST_NSRC)
               this%ks_cnt(KC_NWEAK, i, j) = this%ks_cnt(KC_NWEAK, i, j) + cstat(ST_NWEAK)
               !$acc loop seq
               do k = 1, 4
                  this%ks_cnt(KC_ACT_NZ + k - 1, i, j) = this%ks_cnt(KC_ACT_NZ + k - 1, i, j) + cstat(ST_ACT1 + k - 1)
               end do
               !$acc loop seq
               do k = 1, 6
                  this%ks_cnt(KC_HIST1 + k - 1, i, j) = this%ks_cnt(KC_HIST1 + k - 1, i, j) + cstat(ST_HIST1 + k - 1)
               end do
            end if

            if (is_rec) then
               !$acc loop seq
               do k = 1, nz + 1
                  rout(k, r) = ws(lane, S_KAPPA_AVG_SD, k, blk)
                  rout(nz + 1 + k, r) = ws(lane, S_TKE_AVG_SD, k, blk)
               end do
               rout(2*(nz + 1) + 1, r) = real(n_out, wp)
               cycle
            end if

            ! ---- Scatter with the flip; force exact 0 at bed + surface; a dry column is 0 ----
            ! local interface K -> global interface (nz+2-K).
            if (solve) then
               !$acc loop seq
               do k = 1, nz + 1
                  kg = nz + 2 - k
                  this%kd_int(i, j, kg) = ws(lane, S_KAPPA_AVG_SD, k, blk)
                  this%tke_int(i, j, kg) = ws(lane, S_TKE_AVG_SD, k, blk)
               end do
            else
               !$acc loop seq
               do k = 1, nz + 1
                  this%kd_int(i, j, k) = 0.0_wp
                  this%tke_int(i, j, k) = 0.0_wp
               end do
            end if
            this%kd_int(i, j, 1) = 0.0_wp
            this%kd_int(i, j, nz + 1) = 0.0_wp
            this%tke_int(i, j, 1) = 0.0_wp
            this%tke_int(i, j, nz + 1) = 0.0_wp
            this%ks_cost(i, j) = real(n_out, wp)
         end do
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine kappa_shear_column_kernel

   ! =================================================================
   ! Vertex (corner) form, MOM6 VERTEX_SHEAR.
   ! Corner (ic,jc) is the SW corner of cell (ic,jc): its four cells are SW=(ic-1,jc-1),
   ! SE=(ic,jc-1), NW=(ic-1,jc), NE=(ic,jc); its four faces are u-faces (ic,jc-1)/(ic,jc) and
   ! v-faces (ic-1,jc)/(ic,jc).  (MOM6's corner (I,J) is the NE corner of cell (i,j); the
   ! translation is (I,J) -> (ic,jc) = (I+1,J+1).)
   ! =================================================================

   pure subroutine ks_gather_corner(ld, nx, ny, nz, ic, jc, h_layer, u_face, &
                                    v_face, hT, hS, wet_t, wet_u, wet_v, &
                                    h_sd, u_sd, v_sd, t_sd, s_sd)
      !! Assemble the surface-down column at corner (ic,jc) from the 2x2 cell patch + 4 adjacent
      !! faces (JHL08 vertex form):
      !!   u,v : 2-point THICKNESS-weighted average across the corner, with the face thickness
      !!         itself a mask-weighted 2-cell average (recomputed inline; deterministic, so
      !!         bitwise identical to MOM6's precomputed h_at_u/h_at_v Pass A).
      !!   T,S : 4-cell mask-AND-thickness-weighted average.  The registry stores the
      !!         concentration c, so the corner value is sum(wet*h*c)/sum(wet*h).
      !!   h   : 4-cell mask-weighted average (no thickness weight; it IS the thickness).
      !! Returns RAW h (no floor); the caller decides floor vs massless-merge as the column path
      !! does.  The (SW+NE)+(SE+NW) bracketing is reproducible-sum ordering: do not reassociate.
      !$omp declare target
      integer, intent(in) :: ld
         !! Lane stride of the output columns (`KS_WL` from the kernel, 1
         !! for a plain 1-D column); output `x(ld, nz)` is read `x(1, k)`.
      integer, intent(in) :: nx, ny, nz, ic, jc
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: hT(nx, ny, nz)
      real(wp), intent(in) :: hS(nx, ny, nz)
      real(wp), intent(in) :: wet_t(nx, ny)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)
      real(wp), intent(out) :: h_sd(ld, nz), u_sd(ld, nz), v_sd(ld, nz)
      real(wp), intent(out) :: t_sd(ld, nz), s_sd(ld, nz)

      integer :: k, kg
      real(wp) :: w_sw, w_se, w_nw, w_ne
      real(wp) :: h_sw, h_se, h_nw, h_ne
      real(wp) :: hu_s, hu_n, hv_w, hv_e
      real(wp) :: hwt, i_hwt

      w_sw = wet_t(ic - 1, jc - 1)
      w_se = wet_t(ic, jc - 1)
      w_nw = wet_t(ic - 1, jc)
      w_ne = wet_t(ic, jc)

      do k = 1, nz
         kg = nz + 1 - k  ! global bottom-up layer -> local surface-down
         h_sw = h_layer(ic - 1, jc - 1, kg)
         h_se = h_layer(ic, jc - 1, kg)
         h_nw = h_layer(ic - 1, jc, kg)
         h_ne = h_layer(ic, jc, kg)

         ! Face thicknesses (mask-weighted 2-cell averages, inline).
         hu_s = wet_u(ic, jc - 1)*(w_sw*h_sw + w_se*h_se)/ &
                (w_sw + w_se + MASK_SUM_EPS)
         hu_n = wet_u(ic, jc)*(w_nw*h_nw + w_ne*h_ne)/ &
                (w_nw + w_ne + MASK_SUM_EPS)
         hv_w = wet_v(ic - 1, jc)*(w_sw*h_sw + w_nw*h_nw)/ &
                (w_sw + w_nw + MASK_SUM_EPS)
         hv_e = wet_v(ic, jc)*(w_se*h_se + w_ne*h_ne)/ &
                (w_se + w_ne + MASK_SUM_EPS)

         ! Thickness-weighted 2-point transverse velocity averages.
         u_sd(1, k) = ((u_face(ic, jc - 1, kg)*hu_s) + &
                       (u_face(ic, jc, kg)*hu_n))/ &
                      ((hu_s + hu_n) + H_TINY_CORNER)
         v_sd(1, k) = ((v_face(ic - 1, jc, kg)*hv_w) + &
                       (v_face(ic, jc, kg)*hv_e))/ &
                      ((hv_w + hv_e) + H_TINY_CORNER)

         ! 4-cell mask*thickness weight (diagonal pairs first).
         hwt = ((w_sw*h_sw + w_ne*h_ne) + (w_se*h_se + w_nw*h_nw))
         i_hwt = 1.0_wp/(hwt + H_DIV_EPS)
         ! Thickness-weighted mean of the four corner-cell concentrations.
         t_sd(1, k) = (((w_sw*h_sw)*hT(ic - 1, jc - 1, kg) + (w_ne*h_ne)*hT(ic, jc, kg)) + &
                       ((w_se*h_se)*hT(ic, jc - 1, kg) + (w_nw*h_nw)*hT(ic - 1, jc, kg)))*i_hwt
         s_sd(1, k) = (((w_sw*h_sw)*hS(ic - 1, jc - 1, kg) + (w_ne*h_ne)*hS(ic, jc, kg)) + &
                       ((w_se*h_se)*hS(ic, jc - 1, kg) + (w_nw*h_nw)*hS(ic - 1, jc, kg)))*i_hwt

         ! 4-cell mask-weighted thickness (mean of the WET cells only; a partially-wet corner is
         ! not diluted by land zeros).
         h_sd(1, k) = hwt/((w_sw + w_ne) + (w_se + w_nw) + MASK_SUM_EPS)
      end do
   end subroutine ks_gather_corner

   pure subroutine kappa_shear_vertex_kernel(this, nx, ny, nz, dt, nzw, nblk, &
                                             ws, iws, ctr, h_layer, &
                                             u_face, v_face, hT, hS, &
                                             wet_t, wet_u, wet_v)
      !! Per-CORNER JHL08 solve (MOM6 vertex form, Pass B) over interior corners
      !! `[2,nx]x[2,ny]`; ring corners stay 0. Same persistent-worker loop as the column kernel.
      !!
      !! A corner is active if ANY adjacent velocity face is open (not the 4-cell mask: a
      !! coastline corner with 1-3 wet cells is still solved). Non-finite guard: an unfilled OBC
      !! ghost corner must give kd=0, not a laundered clamp. Then `ks_gather_corner`, the same
      !! `ks_solve_column`, and scatter into `kd_corner` (flip to bottom-up). f^2 is taken
      !! straight at the corner, with no averaging.
      type(ocean_kappa_shear_t), intent(inout) :: this
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: dt
      integer, intent(in) :: nzw, nblk
         !! Workspace extents: `nz_alloc + 1` interfaces, `nwork/KS_WL + 1` blocks.
      real(wp), intent(inout) :: ws(KS_WL, KS_NSLOT, nzw, nblk)
         !! The column workspace (`col_pool`), passed flat: the kernel never reaches it through
         !! `this` (a derived-type component in an acc data region is not
         !! attached to the kernel's implicit copy of `this`).
      integer, intent(inout) :: iws(KS_WL, nzw, nblk)
         !! The integer workspace (`col_ipool`), passed flat (same reason).
      integer, intent(inout) :: ctr(1)
         !! The column-scheduling counter: the integer pool's element after `iws`.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: hT(nx, ny, nz)
      real(wp), intent(in) :: hS(nx, ny, nz)
      real(wp), intent(in) :: wet_t(nx, ny)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)

      integer :: nwork, ncol
      logical :: merge_on
      real(wp) :: h_merge
         !! Massless-merge threshold for this call (`ks_merge_threshold`).

      merge_on = this%massless_merge
      h_merge = ks_merge_threshold(this, dt)
      nwork = this%nwork
      ncol = max(nx - 1, 0)*max(ny - 1, 0)
      if (nz + 1 > nzw) error stop "kappa_shear_vertex_kernel: workspace has fewer layers than nz"
      if (nwork < 1 .or. nwork > KS_WL*(nblk - 1)) error stop "kappa_shear_vertex_kernel: nwork out of range"

      call ks_vertex_impl(nx, ny, nz, dt, nzw, nblk, nwork, ncol, merge_on, h_merge, ws, iws, ctr, h_layer, &
                          u_face, v_face, hT, hS, wet_t, wet_u, wet_v, this%f_corner, this%kd_corner, &
                          this%eos, this%rho0, this%ri_crit, this%shearmix_rate, this%fri_curvature, &
                          this%c_n, this%c_s, this%lambda, this%kappa_0, this%kappa_seed, &
                          this%kappa_trunc, this%tke_bg, this%tol_err, this%max_inner_it, &
                          this%max_substep_it, this%dt_refine_trials, this%active_window, &
                          this%active_window_margin, this%src_max_chg, this%vel_underflow, &
                          this%restrictive_tol, this%lz_rescale)
   end subroutine kappa_shear_vertex_kernel

   pure subroutine ks_vertex_impl(nx, ny, nz, dt, nzw, nblk, nwork, ncol, merge_on, h_merge, ws, iws, &
                                  ctr, h_layer, u_face, v_face, hT, hS, wet_t, wet_u, wet_v, f_corner, &
                                  kd_corner, eos, rho0, ri_crit, shearmix_rate, fri_curvature, c_n, c_s, &
                                  lambda, kappa_0, kappa_seed, kappa_trunc, tke_bg, tol_err, &
                                  max_inner_it, max_substep_it, dt_refine_trials, active_window, &
                                  active_window_margin, src_max_chg, vel_underflow, &
                                  restrictive_tol, lz_rescale)
      !! Flat explicit-shape impl of `kappa_shear_vertex_kernel` (ifx re-maps a parent object on
      !! every launch of a loop indexing its components).  `eos` is a flat POD, passed whole.
      integer, intent(in) :: nx
      integer, intent(in) :: ny
      integer, intent(in) :: nz
      real(wp), intent(in) :: dt
      integer, intent(in) :: nzw
      integer, intent(in) :: nblk
      integer, intent(in) :: nwork
      integer, intent(in) :: ncol
      logical, intent(in) :: merge_on
      real(wp), intent(in) :: h_merge
         !! Massless-merge threshold (`ks_merge_threshold`).
      real(wp), intent(inout) :: ws(KS_WL, KS_NSLOT, nzw, nblk)
      integer, intent(inout) :: iws(KS_WL, nzw, nblk)
      integer, intent(inout) :: ctr(1)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: u_face(nx + 1, ny, nz)
      real(wp), intent(in) :: v_face(nx, ny + 1, nz)
      real(wp), intent(in) :: hT(nx, ny, nz)
      real(wp), intent(in) :: hS(nx, ny, nz)
      real(wp), intent(in) :: wet_t(nx, ny)
      real(wp), intent(in) :: wet_u(nx + 1, ny)
      real(wp), intent(in) :: wet_v(nx, ny + 1)
      real(wp), intent(in) :: f_corner(nx + 1, ny + 1)
      real(wp), intent(inout) :: kd_corner(nx + 1, ny + 1, nz + 1)
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: rho0
      real(wp), intent(in) :: ri_crit
      real(wp), intent(in) :: shearmix_rate
      real(wp), intent(in) :: fri_curvature
      real(wp), intent(in) :: c_n
      real(wp), intent(in) :: c_s
      real(wp), intent(in) :: lambda
      real(wp), intent(in) :: kappa_0
      real(wp), intent(in) :: kappa_seed
      real(wp), intent(in) :: kappa_trunc
      real(wp), intent(in) :: tke_bg
      real(wp), intent(in) :: tol_err
      integer, intent(in) :: max_inner_it
      integer, intent(in) :: max_substep_it
      integer, intent(in) :: dt_refine_trials
         !! `dt_refine_trials` (see the type component).
      logical, intent(in) :: active_window
         !! `active_window` (see the type component).
      integer, intent(in) :: active_window_margin
         !! `active_window_margin` (see the type component).
      real(wp), intent(in) :: src_max_chg
      real(wp), intent(in) :: vel_underflow
      logical, intent(in) :: restrictive_tol
         !! MOM6 restrictive tolerance check (`restrictive_tolerance_check`).
      real(wp), intent(in) :: lz_rescale

      integer :: ic, jc, k, kg, nzc
      real(wp) :: cstat(KS_NSTAT)
         !! Per-call run statistics from `ks_solve_column`; the corner solve does not count them.
      integer :: w, slot, lane, blk, itc, n_out
      real(wp) :: f2_val
      logical :: do_merge, col_ok

      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      ! Column scheduling. On the nvfortran OpenACC GPU build a worker takes its next column
      ! from the shared counter `ctr`, so a lane whose columns converge early keeps working
      ! (per-column cost varies with shear). Other builds take columns `w, w + nwork, ...`:
      ! gfortran, ifx and Flang have no atomic inside `do concurrent` here, and nvfortran's
      ! `-acc=multicore` loses columns with it. The answer is the same either way: a column
      ! reads only its own gather and lane workspace, which it writes before reading.
      ! Load-bearing on nvfortran 26.9 (-O1 and up): ONE increment-then-read capture at the
      ! top of each iteration. A second capture before the loop, or read-then-increment,
      ! re-reads the first column every iteration (`kshear_nwork_invariance` then fails).
      do concurrent(w=1:1)
         ctr(w) = 0
      end do
      do concurrent(w=1:nwork) &
         local(ic, jc, slot, lane, blk, k, kg, nzc, f2_val, do_merge, col_ok, itc, n_out, cstat)
         lane = mod(w - 1, KS_WL) + 1
         blk = (w - 1)/KS_WL + 1
         !$acc loop seq
         do itc = 1, ncol
#ifdef __NVCOMPILER_OPENACC_GPU
            !$acc atomic capture
            ctr(1) = ctr(1) + 1
            slot = ctr(1)
            !$acc end atomic
#else
            slot = w + (itc - 1)*nwork
#endif
            if (slot > ncol) exit
            ic = mod(slot - 1, nx - 1) + 2
            jc = (slot - 1)/(nx - 1) + 2

            ! ---- Default outputs (kept for inactive / non-finite corners) ----
            !$acc loop seq
            do k = 1, nz + 1
               ws(lane, S_KAPPA_AVG_SD, k, blk) = 0.0_wp
               ws(lane, S_TKE_AVG_SD, k, blk) = 0.0_wp
            end do

            ! ---- Activity test: any adjacent velocity face open ----
            if ((wet_u(ic, jc - 1) + wet_u(ic, jc)) + &
                (wet_v(ic - 1, jc) + wet_v(ic, jc)) > 0.0_wp) then

               call ks_gather_corner(KS_LD, nx, ny, nz, ic, jc, h_layer, u_face, &
                                     v_face, hT, hS, wet_t, wet_u, wet_v, &
                                     ws(lane, S_H_SD, 1, blk), ws(lane, S_U_SD, 1, blk), &
                                     ws(lane, S_V_SD, 1, blk), ws(lane, S_T_SD, 1, blk), &
                                     ws(lane, S_S_SD, 1, blk))

               ! ---- Non-finite guard (OBC ghost-corner armour).  max()
               ! and comparisons LAUNDER/skip NaN under relaxed FP, so an
               ! explicit finite check is the only reliable gate; a corrupt
               ! gather yields kd=0 for this corner, never a plausible
               ! laundered value. ----
               col_ok = .true.
               !$acc loop seq
               do k = 1, nz
                  if (.not. (ieee_is_finite(ws(lane, S_H_SD, k, blk)) .and. &
                             ieee_is_finite(ws(lane, S_U_SD, k, blk)) .and. &
                             ieee_is_finite(ws(lane, S_V_SD, k, blk)) .and. &
                             ieee_is_finite(ws(lane, S_T_SD, k, blk)) .and. &
                             ieee_is_finite(ws(lane, S_S_SD, k, blk)))) col_ok = .false.
               end do

               if (col_ok) then
                  ! ---- Identity precheck: merge only when the knob is on AND the corner column
                  ! carries a layer thinner than the merge threshold (H_VANISHED, or
                  ! ks_merge_threshold with massless_dz_mom6).
                  do_merge = .false.
                  if (merge_on) then
                     !$acc loop seq
                     do k = 1, nz
                        if (ws(lane, S_H_SD, k, blk) < h_merge) then
                           do_merge = .true.
                           exit
                        end if
                     end do
                  end if

                  ! f^2 straight at the corner — f is natively a corner
                  ! quantity on the C-grid (signed; square it).
                  f2_val = f_corner(ic, jc)*f_corner(ic, jc)

                  if (do_merge) then
                     call massless_build_maps(KS_LD, KS_WL, ws(lane, S_H_SD, 1, blk), nz, h_merge, &
                                              nzc, ws(lane, S_HC, 1, blk), &
                                              iws(lane, 1, blk), ws(lane, S_KF, 1, blk))
                     call massless_merge_fields(KS_LD, KS_WL, ws(lane, S_H_SD, 1, blk), &
                                                iws(lane, 1, blk), nz, nzc, &
                                                ws(lane, S_U_SD, 1, blk), &
                                                ws(lane, S_V_SD, 1, blk), &
                                                ws(lane, S_T_SD, 1, blk), &
                                                ws(lane, S_S_SD, 1, blk), &
                                                ws(lane, S_UC, 1, blk), &
                                                ws(lane, S_VC, 1, blk), &
                                                ws(lane, S_TC, 1, blk), &
                                                ws(lane, S_SC, 1, blk), &
                                                ws(lane, S_HC_ACC, 1, blk))
                     call ks_solve_column(nzw, ws(lane, 1, 1, blk), nzc, dt, f2_val, rho0, &
                                          ri_crit, shearmix_rate, &
                                          fri_curvature, c_n, c_s, &
                                          lambda, kappa_0, kappa_seed, &
                                          kappa_trunc, tke_bg, tol_err, &
                                          max_inner_it, max_substep_it, &
                                          dt_refine_trials, active_window, &
                                          active_window_margin, &
                                          src_max_chg, vel_underflow, &
                                          restrictive_tol, eos, &
                                          ws(lane, S_HC, 1, blk), ws(lane, S_UC, 1, blk), &
                                          ws(lane, S_VC, 1, blk), ws(lane, S_TC, 1, blk), &
                                          ws(lane, S_SC, 1, blk), lz_rescale, &
                                          ws(lane, S_IDZ_S, 1, blk), &
                                          ws(lane, S_IDZ_INT_S, 1, blk), &
                                          ws(lane, S_HINT_S, 1, blk), &
                                          ws(lane, S_IL2_S, 1, blk), &
                                          ws(lane, S_KAPPA_C, 1, blk), &
                                          ws(lane, S_TKE_C, 1, blk), n_out, cstat)
                     call massless_interp_back(KS_LD, KS_WL, ws(lane, S_KAPPA_C, 1, blk), &
                                               iws(lane, 1, blk), ws(lane, S_KF, 1, blk), &
                                               nz, ws(lane, S_KAPPA_AVG_SD, 1, blk))
                     call massless_interp_back(KS_LD, KS_WL, ws(lane, S_TKE_C, 1, blk), &
                                               iws(lane, 1, blk), ws(lane, S_KF, 1, blk), &
                                               nz, ws(lane, S_TKE_AVG_SD, 1, blk))
                  else
                     ! Floor at H_VANISHED, solve on nz, as the column path (T,S need no back-out:
                     ! the gather already returns layer values).
                     !$acc loop seq
                     do k = 1, nz
                        ws(lane, S_H_SD, k, blk) = max(ws(lane, S_H_SD, k, blk), H_VANISHED)
                     end do
                     call ks_solve_column(nzw, ws(lane, 1, 1, blk), nz, dt, f2_val, rho0, &
                                          ri_crit, shearmix_rate, &
                                          fri_curvature, c_n, c_s, &
                                          lambda, kappa_0, kappa_seed, &
                                          kappa_trunc, tke_bg, tol_err, &
                                          max_inner_it, max_substep_it, &
                                          dt_refine_trials, active_window, &
                                          active_window_margin, &
                                          src_max_chg, vel_underflow, &
                                          restrictive_tol, eos, &
                                          ws(lane, S_H_SD, 1, blk), &
                                          ws(lane, S_U_SD, 1, blk), &
                                          ws(lane, S_V_SD, 1, blk), &
                                          ws(lane, S_T_SD, 1, blk), &
                                          ws(lane, S_S_SD, 1, blk), lz_rescale, &
                                          ws(lane, S_IDZ_S, 1, blk), &
                                          ws(lane, S_IDZ_INT_S, 1, blk), &
                                          ws(lane, S_HINT_S, 1, blk), &
                                          ws(lane, S_IL2_S, 1, blk), &
                                          ws(lane, S_KAPPA_AVG_SD, 1, blk), &
                                          ws(lane, S_TKE_AVG_SD, 1, blk), n_out, cstat)
                  end if
               end if
            end if

            ! ---- Scatter with the flip; force exact 0 at bed + surface.  No mask multiply here:
            ! land is handled by the activity test, and Pass C masks the tracer-point output. ----
            !$acc loop seq
            do k = 1, nz + 1
               kg = nz + 2 - k
               kd_corner(ic, jc, kg) = ws(lane, S_KAPPA_AVG_SD, k, blk)
            end do
            kd_corner(ic, jc, 1) = 0.0_wp
            kd_corner(ic, jc, nz + 1) = 0.0_wp
         end do
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine ks_vertex_impl

   pure subroutine kappa_shear_vertex_scatter(nx, ny, nzp1, geometric, kdmin, &
                                              wet_t, kd_corner, kd_int, tke_int)
      !! Corner -> tracer-point averaging (MOM6 vertex form, Pass C): a read-only corner stencil
      !! into an own-cell write. Safe as its own `do concurrent`, but NEVER fusable with the
      !! corner solve (`kd_corner` is the required snapshot).
      !!   arithmetic (default): 0.25 * ((SW+NE) + (NW+SE))
      !!   geometric: 4th root of the product of the four corners, each floored at `kdmin` first
      !!     (one zero factor would blank Kd along shear-zone edges); the floor is on corners only.
      !! Endpoints are exactly 0 and a land cell gets 0 via `wet_t`; `tke_int` is zeroed. Keep the
      !! bracketing literal (it sets the reproducible-sum order).
      integer, intent(in) :: nx, ny, nzp1
      logical, intent(in) :: geometric
      real(wp), intent(in) :: kdmin
      real(wp), intent(in) :: wet_t(nx, ny)
      real(wp), intent(in) :: kd_corner(nx + 1, ny + 1, nzp1)
      real(wp), intent(out) :: kd_int(nx, ny, nzp1)
      real(wp), intent(out) :: tke_int(nx, ny, nzp1)

      integer :: i, j, k
      real(wp) :: c_sw, c_se, c_nw, c_ne

      do concurrent(k=1:nzp1, j=1:ny, i=1:nx) local(c_sw, c_se, c_nw, c_ne)
         if (k == 1 .or. k == nzp1) then
            kd_int(i, j, k) = 0.0_wp
         else
            c_sw = kd_corner(i, j, k)
            c_se = kd_corner(i + 1, j, k)
            c_nw = kd_corner(i, j + 1, k)
            c_ne = kd_corner(i + 1, j + 1, k)
            if (geometric) then
               kd_int(i, j, k) = wet_t(i, j)*sqrt(sqrt( &
                                                  (max(c_sw, kdmin)*max(c_ne, kdmin))* &
                                                  (max(c_nw, kdmin)*max(c_se, kdmin))))
            else
               kd_int(i, j, k) = wet_t(i, j)*0.25_wp* &
                                 ((c_sw + c_ne) + (c_nw + c_se))
            end if
         end if
         tke_int(i, j, k) = 0.0_wp
      end do
   end subroutine kappa_shear_vertex_scatter

   ! =================================================================
   ! Column solve helpers (pure, device-callable, same-module)
   ! All work in LOCAL surface-down indices (k=1 surface, k=nz bed;
   ! interface K=1 surface, K=nz+1 bed).  Reference: JHL08.
   ! =================================================================

   pure function ks_src_func(ri_crit, shearmix_rate, fri_curvature, n2, s2) &
      result(ksrc)
      !! Shear-source function K_src at one interface (JHL08 eq. for the
      !! source term): nonzero only where N^2 < Ri_c * S^2.
      !$omp declare target
      real(wp), intent(in) :: ri_crit, shearmix_rate, fri_curvature, n2, s2
      real(wp) :: ksrc
      real(wp) :: dnom

      ksrc = 0.0_wp
      if (n2 < ri_crit*s2) then
         dnom = ri_crit*s2 + fri_curvature*n2
         if (dnom /= 0.0_wp .and. s2 > 0.0_wp) then
            ksrc = 2.0_wp*shearmix_rate*sqrt(s2)*(ri_crit*s2 - n2)/dnom
         end if
      end if
   end function ks_src_func

   pure subroutine ks_projected_state(nz, dt_now, ks_in, ke_in, ko_lo, ko_hi, full_state, multi, &
                                      vel_underflow, &
                                      dbuoy_t, dbuoy_s, h_sd, idz_int_s, &
                                      u0, v0, t0, s0, kappa_ps, &
                                      u_o, v_o, t_o, s_o, c1_o, n2_o, s2_o)
      !! Mix (u0,v0,T0,S0) implicitly with `kappa_ps` over `dt_now`, restricted to the layer
      !! band [ks_in,ke_in], and recompute N^2/S^2 at interfaces (band edges blend mixed inside /
      !! original outside).  Backward-Euler tridiagonal; no-slip for u,v iff the band reaches
      !! the bed (ke==nz), insulating T,S.  N^2 floored at 0.
      !! `ko_lo..ko_hi`: interfaces whose N^2/S^2 the caller reads; `full_state`: the caller also
      !! reads the mixed u,v,T,S of EVERY layer.  Without it the outside-band copies and the c1
      !! fill are skipped (bitwise the same values where read).  `multi` (`active_window`) mixes
      !! each run of interfaces with `kappa_ps > 0` as its own band (the dead gaps decouple the
      !! layers: the same solve up to rounding, not bitwise).
      !$omp declare target
      integer, intent(in) :: nz, ks_in, ke_in, ko_lo, ko_hi
      logical, intent(in) :: full_state, multi
      real(wp), intent(in) :: dt_now, vel_underflow
      real(wp), intent(in) :: dbuoy_t(KS_LD, nz + 1), dbuoy_s(KS_LD, nz + 1)
      real(wp), intent(in) :: h_sd(KS_LD, nz + 1), idz_int_s(KS_LD, nz + 1)
      real(wp), intent(in) :: u0(KS_LD, nz + 1), v0(KS_LD, nz + 1), t0(KS_LD, nz + 1), s0(KS_LD, nz + 1)
      real(wp), intent(in) :: kappa_ps(KS_LD, nz + 1)
      real(wp), intent(out) :: u_o(KS_LD, nz + 1), v_o(KS_LD, nz + 1), t_o(KS_LD, nz + 1), s_o(KS_LD, nz + 1)
      real(wp), intent(out) :: c1_o(KS_LD, nz + 1), n2_o(KS_LD, nz + 1), s2_o(KS_LD, nz + 1)

      integer :: k, kk, ks, ke, ic
      real(wp) :: a_b, a_a, b1, b1nz, d1, bd1
      real(wp) :: ua, ub, va, vb, ta, tb, sa, sb, n2v

      if (full_state) then
         do k = 1, nz
            u_o(1, k) = u0(1, k)
            v_o(1, k) = v0(1, k)
            t_o(1, k) = t0(1, k)
            s_o(1, k) = s0(1, k)
         end do
         do k = 1, nz + 1
            c1_o(1, k) = 0.0_wp
         end do
      else if (multi) then
         ! Only the layers that feed N^2/S^2 on ko_lo..ko_hi are read back.
         do k = max(1, ko_lo - 1), min(nz, ko_hi)
            u_o(1, k) = u0(1, k)
            v_o(1, k) = v0(1, k)
            t_o(1, k) = t0(1, k)
            s_o(1, k) = s0(1, k)
         end do
      end if

      ic = 2
      do
         if (multi) then
            ! Next run of interfaces with kappa > 0: layers ks..ke.
            if (dt_now <= 0.0_wp) exit
            do while (ic <= nz)
               if (kappa_ps(1, ic) > 0.0_wp) exit
               ic = ic + 1
            end do
            if (ic > nz) exit
            ks = ic - 1
            do while (ic <= nz)
               if (.not. (kappa_ps(1, ic) > 0.0_wp)) exit
               ic = ic + 1
            end do
            ke = ic - 1
         else
            ks = ks_in
            ke = ke_in
         end if

         if (ks <= ke .and. dt_now > 0.0_wp) then
            ! Forward sweep (top layer ks).
            a_b = dt_now*kappa_ps(1, ks + 1)*idz_int_s(1, ks + 1)
            b1 = 1.0_wp/(h_sd(1, ks) + a_b)
            c1_o(1, ks + 1) = a_b*b1
            d1 = h_sd(1, ks)*b1
            u_o(1, ks) = b1*h_sd(1, ks)*u0(1, ks)
            v_o(1, ks) = b1*h_sd(1, ks)*v0(1, ks)
            t_o(1, ks) = b1*h_sd(1, ks)*t0(1, ks)
            s_o(1, ks) = b1*h_sd(1, ks)*s0(1, ks)

            do k = ks + 1, ke - 1
               a_a = a_b
               a_b = dt_now*kappa_ps(1, k + 1)*idz_int_s(1, k + 1)
               bd1 = h_sd(1, k) + d1*a_a
               b1 = 1.0_wp/(bd1 + a_b)
               c1_o(1, k + 1) = a_b*b1
               d1 = bd1*b1
               u_o(1, k) = b1*(h_sd(1, k)*u0(1, k) + a_a*u_o(1, k - 1))
               v_o(1, k) = b1*(h_sd(1, k)*v0(1, k) + a_a*v_o(1, k - 1))
               t_o(1, k) = b1*(h_sd(1, k)*t0(1, k) + a_a*t_o(1, k - 1))
               s_o(1, k) = b1*(h_sd(1, k)*s0(1, k) + a_a*s_o(1, k - 1))
            end do

            ! Bottom layer of the band (ke).
            a_a = a_b
            if (ke > ks) then
               b1 = 1.0_wp/(h_sd(1, ke) + d1*a_a)
               t_o(1, ke) = b1*(h_sd(1, ke)*t0(1, ke) + a_a*t_o(1, ke - 1))
               s_o(1, ke) = b1*(h_sd(1, ke)*s0(1, ke) + a_a*s_o(1, ke - 1))
               if (ke == nz) then
                  b1nz = 1.0_wp/((h_sd(1, ke) + d1*a_a) + &
                                 dt_now*kappa_ps(1, nz + 1)*idz_int_s(1, nz + 1))
               else
                  b1nz = b1
               end if
               u_o(1, ke) = b1nz*(h_sd(1, ke)*u0(1, ke) + a_a*u_o(1, ke - 1))
               v_o(1, ke) = b1nz*(h_sd(1, ke)*v0(1, ke) + a_a*v_o(1, ke - 1))
            else
               b1 = 1.0_wp/(h_sd(1, ke) + a_a)
               t_o(1, ke) = b1*h_sd(1, ke)*t0(1, ke)
               s_o(1, ke) = b1*h_sd(1, ke)*s0(1, ke)
               if (ke == nz) then
                  b1nz = 1.0_wp/(h_sd(1, ke) + a_a + &
                                 dt_now*kappa_ps(1, nz + 1)*idz_int_s(1, nz + 1))
               else
                  b1nz = b1
               end if
               u_o(1, ke) = b1nz*h_sd(1, ke)*u0(1, ke)
               v_o(1, ke) = b1nz*h_sd(1, ke)*v0(1, ke)
            end if
            if (abs(u_o(1, ke)) < vel_underflow) u_o(1, ke) = 0.0_wp
            if (abs(v_o(1, ke)) < vel_underflow) v_o(1, ke) = 0.0_wp

            ! Back-substitution upward.
            do k = ke - 1, ks, -1
               u_o(1, k) = u_o(1, k) + c1_o(1, k + 1)*u_o(1, k + 1)
               v_o(1, k) = v_o(1, k) + c1_o(1, k + 1)*v_o(1, k + 1)
               t_o(1, k) = t_o(1, k) + c1_o(1, k + 1)*t_o(1, k + 1)
               s_o(1, k) = s_o(1, k) + c1_o(1, k + 1)*s_o(1, k + 1)
               if (abs(u_o(1, k)) < vel_underflow) u_o(1, k) = 0.0_wp
               if (abs(v_o(1, k)) < vel_underflow) v_o(1, k) = 0.0_wp
            end do
         else if (full_state) then
            do k = 1, nz
               if (abs(u_o(1, k)) < vel_underflow) u_o(1, k) = 0.0_wp
               if (abs(v_o(1, k)) < vel_underflow) v_o(1, k) = 0.0_wp
            end do
         end if
         if (.not. multi) exit
      end do

      ! N^2, S^2 — mixed inside the band, original values outside.
      n2_o(1, 1) = 0.0_wp
      n2_o(1, nz + 1) = 0.0_wp
      s2_o(1, 1) = 0.0_wp
      s2_o(1, nz + 1) = 0.0_wp
      do kk = max(2, ko_lo), min(nz, ko_hi)
         if (multi .or. (kk - 1 >= ks_in .and. kk - 1 <= ke_in)) then
            ua = u_o(1, kk - 1)
            va = v_o(1, kk - 1)
            ta = t_o(1, kk - 1)
            sa = s_o(1, kk - 1)
         else
            ua = u0(1, kk - 1)
            va = v0(1, kk - 1)
            ta = t0(1, kk - 1)
            sa = s0(1, kk - 1)
         end if
         if (multi .or. (kk >= ks_in .and. kk <= ke_in)) then
            ub = u_o(1, kk)
            vb = v_o(1, kk)
            tb = t_o(1, kk)
            sb = s_o(1, kk)
         else
            ub = u0(1, kk)
            vb = v0(1, kk)
            tb = t0(1, kk)
            sb = s0(1, kk)
         end if
         n2v = idz_int_s(1, kk)*(dbuoy_t(1, kk)*(ta - tb) + dbuoy_s(1, kk)*(sa - sb))
         if (n2v < 0.0_wp) n2v = 0.0_wp
         n2_o(1, kk) = n2v
         s2_o(1, kk) = ((ua - ub)**2 + (va - vb)**2)*idz_int_s(1, kk)**2
      end do
   end subroutine ks_projected_state

   pure subroutine ks_find_kappa_tke(nz, tke_min, f2_val, &
                                     ri_crit, shearmix_rate, fri_curvature, &
                                     c_n2, c_s2, ilambda2, kappa_0, &
                                     kappa_trunc, tke_bg, tol_err, max_inner_it, &
                                     use_window, margin, &
                                     n2_in, s2_in, kappa_seed, k_q_io, &
                                     idz_s, hint_s, il2_s, e1_s, &
                                     tke_o, kappa_o, &
                                     ksrc_sc, tkedec_sc, aq_sc, dq_sc, cq_sc, &
                                     dk_sc, ck_sc, ild2_sc, n_it, act)
      !! The inner Picard solve: alternate a TKE tridiagonal sweep (Dirichlet surface, e1 tail
      !! below the deepest active interface) with a kappa tridiagonal sweep (smooth truncation
      !! ramp + active-range tracking) until the Picard increment converges.  Scratch arrays are
      !! supplied by the caller to avoid double-allocating per-thread stack.
      !!
      !! `use_window` (`active_window`): only the ACTIVE PATCHES (runs of interfaces with a source
      !! or a live seed, widened by `margin`), each solved on its own with kappa = 0, `k_q_io` = 0
      !! and TKE = `tke_min` outside; a window grows by `margin` while its end carries kappa, and
      !! two that grow into each other are merged and re-solved.  Not bitwise the full sweep.
      !! `n_it` gains the largest first-pass window count plus every merged re-solve's count.
      !$omp declare target
      integer, intent(in) :: nz, max_inner_it, margin
      logical, intent(in) :: use_window
      integer, intent(inout) :: n_it
         !! Running count of Picard iterations (the column's cost proxy; write-only).
      real(wp), intent(inout) :: act(4)
         !! Running active-extent sums over the iterations (`KC_ACT_NZ` .. `KC_ACT_POS`; write-only).
      real(wp), intent(in) :: tke_min, f2_val
      real(wp), intent(in) :: ri_crit, shearmix_rate, fri_curvature
      real(wp), intent(in) :: c_n2, c_s2, ilambda2, kappa_0
      real(wp), intent(in) :: kappa_trunc, tke_bg, tol_err
      real(wp), intent(in) :: n2_in(KS_LD, nz + 1), s2_in(KS_LD, nz + 1)
      real(wp), intent(in) :: kappa_seed(KS_LD, nz + 1)
      real(wp), intent(inout) :: k_q_io(KS_LD, nz + 1)
      real(wp), intent(in) :: idz_s(KS_LD, nz + 1), hint_s(KS_LD, nz + 1), il2_s(KS_LD, nz + 1), e1_s(KS_LD, nz + 1)
      real(wp), intent(out) :: tke_o(KS_LD, nz + 1), kappa_o(KS_LD, nz + 1)
      real(wp), intent(inout) :: ksrc_sc(KS_LD, nz + 1), tkedec_sc(KS_LD, nz + 1)
      real(wp), intent(inout) :: aq_sc(KS_LD, nz + 1), dq_sc(KS_LD, nz + 1), cq_sc(KS_LD, nz + 1)
      real(wp), intent(inout) :: dk_sc(KS_LD, nz + 1), ck_sc(KS_LD, nz + 1), ild2_sc(KS_LD, nz + 1)

      integer :: k, kk, ks_src, ke_src, nwin, iw, r0, r1, wa, wb, it0, it_max, lim_lo, lim_hi, tail_hi
      integer :: ks_w, ke_w, it_merge
      integer :: win_a(KS_MAXWIN), win_b(KS_MAXWIN)
      logical :: in_run, on

      ks_src = nz + 2
      ke_src = 0
      ksrc_sc(1, 1) = 0.0_wp
      ksrc_sc(1, nz + 1) = 0.0_wp
      do kk = 2, nz
         ksrc_sc(1, kk) = ks_src_func(ri_crit, shearmix_rate, fri_curvature, &
                                      n2_in(1, kk), s2_in(1, kk))
         if (ksrc_sc(1, kk) > 0.0_wp) then
            if (ks_src > kk) ks_src = kk
            ke_src = kk
         end if
      end do

      if (ks_src > ke_src) then
         do kk = 1, nz + 1
            tke_o(1, kk) = tke_min
            kappa_o(1, kk) = 0.0_wp
            k_q_io(1, kk) = 0.0_wp
         end do
         return
      end if

      if (.not. use_window) then
         do kk = 2, nz
            tkedec_sc(1, kk) = sqrt(c_n2*n2_in(1, kk) + c_s2*s2_in(1, kk))
         end do

         tke_o(1, 1) = tke_bg
         do kk = 2, nz
            if (kappa_seed(1, kk) > 0.0_wp .and. k_q_io(1, kk) > 0.0_wp) then
               tke_o(1, kk) = kappa_seed(1, kk)/k_q_io(1, kk)
            else
               tke_o(1, kk) = tke_min
            end if
         end do
         tke_o(1, nz + 1) = tke_min

         do kk = 1, nz + 1
            kappa_o(1, kk) = kappa_seed(1, kk)
         end do
         kappa_o(1, 1) = 0.0_wp
         kappa_o(1, nz + 1) = 0.0_wp

         wa = 2
         wb = nz
         call ks_picard_window(nz, wa, wb, 2, nz, nz + 1, ks_src, ke_src, 0, 1.0_wp, &
                               tke_min, f2_val, &
                               c_n2, c_s2, ilambda2, kappa_0, kappa_trunc, tke_bg, tol_err, &
                               max_inner_it, n2_in, s2_in, k_q_io, idz_s, hint_s, il2_s, e1_s, &
                               tke_o, kappa_o, ksrc_sc, tkedec_sc, aq_sc, dq_sc, cq_sc, &
                               dk_sc, ck_sc, ild2_sc, it0, act)
         n_it = n_it + it0
         return
      end if

      ! ---- Active windows: runs of (source or live seed), widened by `margin`, merged where
      ! they come within one interface of each other (two windows share at most the single
      ! zero interface between them).
      nwin = 0
      in_run = .false.
      r0 = 0
      do kk = 2, nz + 1
         on = .false.
         if (kk <= nz) on = ksrc_sc(1, kk) > 0.0_wp .or. &
                            (kappa_seed(1, kk) > 0.0_wp .and. k_q_io(1, kk) > 0.0_wp)
         if (on) then
            if (.not. in_run) r0 = kk
            in_run = .true.
         else if (in_run) then
            in_run = .false.
            r1 = kk - 1
            wa = max(2, r0 - margin)
            wb = min(nz, r1 + margin)
            if (nwin > 0) then
               if (wa <= win_b(nwin) + 2 .or. nwin == KS_MAXWIN) then
                  win_b(nwin) = max(win_b(nwin), wb)
                  cycle
               end if
            end if
            nwin = nwin + 1
            win_a(nwin) = wa
            win_b(nwin) = wb
         end if
      end do

      ! Initial state: rest values everywhere, then the seeds inside the windows; the seed of
      ! the TKE reads `k_q_io`, which is cleared outside the windows only afterwards.
      tke_o(1, 1) = tke_bg
      do kk = 2, nz + 1
         tke_o(1, kk) = tke_min
      end do
      do kk = 1, nz + 1
         kappa_o(1, kk) = 0.0_wp
      end do
      do iw = 1, nwin
         call ks_win_seed(win_a(iw), win_b(iw), nz, tke_min, c_n2, c_s2, &
                          n2_in, s2_in, kappa_seed, k_q_io, tke_o, kappa_o, tkedec_sc)
      end do
      kk = 1
      do iw = 1, nwin
         do k = kk, win_a(iw) - 1
            k_q_io(1, k) = 0.0_wp
         end do
         kk = win_b(iw) + 1
      end do
      do k = kk, nz + 1
         k_q_io(1, k) = 0.0_wp
      end do

      it_max = 0
      do iw = 1, nwin
         wa = win_a(iw)
         wb = win_b(iw)
         lim_lo = 2
         if (iw > 1) lim_lo = win_b(iw - 1) + 2
         lim_hi = nz
         tail_hi = nz + 1
         if (iw < nwin) then
            lim_hi = win_a(iw + 1) - 2
            tail_hi = win_a(iw + 1) - 1
         end if
         ks_w = nz + 2
         ke_w = 0
         do kk = wa, wb
            if (ksrc_sc(1, kk) > 0.0_wp) then
               if (ks_w > kk) ks_w = kk
               ke_w = kk
            end if
         end do
         call ks_picard_window(nz, wa, wb, lim_lo, lim_hi, tail_hi, ks_w, ke_w, margin, &
                               1.0_wp/real(nwin, wp), &
                               tke_min, f2_val, &
                               c_n2, c_s2, ilambda2, kappa_0, kappa_trunc, tke_bg, tol_err, &
                               max_inner_it, n2_in, s2_in, k_q_io, idz_s, hint_s, il2_s, e1_s, &
                               tke_o, kappa_o, ksrc_sc, tkedec_sc, aq_sc, dq_sc, cq_sc, &
                               dk_sc, ck_sc, ild2_sc, it0, act)
         it_max = max(it_max, it0)
         win_a(iw) = wa
         win_b(iw) = wb
      end do

      ! Windows that grew into each other: growth stops one interface short of the neighbour
      ! (`lim_lo`/`lim_hi` above), so when kappa still reaches the end facing it the patch is
      ! connected and the kappa = 0 interface between them is an artefact.  Merge the first
      ! such pair and re-solve the union from the current state (the gap interface starts at
      ! kappa = 0 and the TKE floor, like a grown margin); repeat until no pair touches.  Each
      ! merge removes a window, so this ends.
      it_merge = 0
      do while (nwin > 1)
         iw = 0
         do k = 1, nwin - 1
            if (win_a(k + 1) <= win_b(k) + 2 .and. &
                (kappa_o(1, win_b(k)) > 0.0_wp .or. kappa_o(1, win_a(k + 1)) > 0.0_wp)) then
               iw = k
               exit
            end if
         end do
         if (iw == 0) exit
         win_b(iw) = win_b(iw + 1)
         do k = iw + 1, nwin - 1
            win_a(k) = win_a(k + 1)
            win_b(k) = win_b(k + 1)
         end do
         nwin = nwin - 1
         wa = win_a(iw)
         wb = win_b(iw)
         do kk = wa, min(wb + 1, nz)
            tkedec_sc(1, kk) = sqrt(c_n2*n2_in(1, kk) + c_s2*s2_in(1, kk))
         end do
         lim_lo = 2
         if (iw > 1) lim_lo = win_b(iw - 1) + 2
         lim_hi = nz
         tail_hi = nz + 1
         if (iw < nwin) then
            lim_hi = win_a(iw + 1) - 2
            tail_hi = win_a(iw + 1) - 1
         end if
         ks_w = nz + 2
         ke_w = 0
         do kk = wa, wb
            if (ksrc_sc(1, kk) > 0.0_wp) then
               if (ks_w > kk) ks_w = kk
               ke_w = kk
            end if
         end do
         call ks_picard_window(nz, wa, wb, lim_lo, lim_hi, tail_hi, ks_w, ke_w, margin, &
                               1.0_wp/real(nwin, wp), &
                               tke_min, f2_val, &
                               c_n2, c_s2, ilambda2, kappa_0, kappa_trunc, tke_bg, tol_err, &
                               max_inner_it, n2_in, s2_in, k_q_io, idz_s, hint_s, il2_s, e1_s, &
                               tke_o, kappa_o, ksrc_sc, tkedec_sc, aq_sc, dq_sc, cq_sc, &
                               dk_sc, ck_sc, ild2_sc, it0, act)
         it_merge = it_merge + it0
         win_a(iw) = wa
         win_b(iw) = wb
      end do
      n_it = n_it + it_max + it_merge

      ! The caller reads 1/L_d^2 on every interface (adaptive-dt source bands): fill the
      ! interfaces outside the windows from the same formula at the rest TKE.
      do kk = 2, nz
         if (tke_o(1, kk) > 0.0_wp) then
            ild2_sc(1, kk) = (n2_in(1, kk)*ilambda2 + f2_val)/tke_o(1, kk) + il2_s(1, kk)
         else
            ild2_sc(1, kk) = 1.0e30_wp
         end if
      end do
   end subroutine ks_find_kappa_tke

   pure subroutine ks_win_seed(wa, wb, nz, tke_min, c_n2, c_s2, n2_in, s2_in, kappa_seed, &
                               k_q_io, tke_o, kappa_o, tkedec_sc)
      !! Seed one active window `wa..wb` (interfaces): kappa from the caller's seed, TKE from
      !! the seed over its mixing coefficient (else `tke_min`), and the TKE decay rate (also on
      !! the interface below, where the TKE tail starts).
      !$omp declare target
      integer, intent(in) :: wa, wb, nz
      real(wp), intent(in) :: tke_min, c_n2, c_s2
      real(wp), intent(in) :: n2_in(KS_LD, nz + 1), s2_in(KS_LD, nz + 1)
      real(wp), intent(in) :: kappa_seed(KS_LD, nz + 1), k_q_io(KS_LD, nz + 1)
      real(wp), intent(inout) :: tke_o(KS_LD, nz + 1), kappa_o(KS_LD, nz + 1), tkedec_sc(KS_LD, nz + 1)
      integer :: kk
      do kk = wa, min(wb + 1, nz)
         tkedec_sc(1, kk) = sqrt(c_n2*n2_in(1, kk) + c_s2*s2_in(1, kk))
      end do
      do kk = wa, wb
         kappa_o(1, kk) = kappa_seed(1, kk)
         if (kappa_seed(1, kk) > 0.0_wp .and. k_q_io(1, kk) > 0.0_wp) then
            tke_o(1, kk) = kappa_seed(1, kk)/k_q_io(1, kk)
         else
            tke_o(1, kk) = tke_min
         end if
      end do
   end subroutine ks_win_seed

   pure subroutine ks_picard_window(nz, wa, wb, lim_lo, lim_hi, tail_hi, ks_src, ke_src, margin, actw, &
                                    tke_min, f2_val, &
                                    c_n2, c_s2, ilambda2, kappa_0, kappa_trunc, tke_bg, tol_err, &
                                    max_inner_it, n2_in, s2_in, k_q_io, idz_s, hint_s, il2_s, e1_s, &
                                    tke_o, kappa_o, ksrc_sc, tkedec_sc, aq_sc, dq_sc, cq_sc, &
                                    dk_sc, ck_sc, ild2_sc, n_it, act)
      !! The Picard iteration of `ks_find_kappa_tke` over the interfaces `wa..wb` (the whole
      !! column is `2..nz`), with kappa = 0 and the TKE at its rest value on interface `wa-1` and
      !! just below `wb`.  `margin > 0` lets the window grow by `margin` interfaces (never past
      !! `lim_lo`/`lim_hi`) whenever its end interface carries kappa; `wa`/`wb` return the
      !! final window.  The TKE tail below the deepest active interface runs no further than
      !! `tail_hi`.  `ks_src`/`ke_src` bound the source interfaces of THIS window.  `actw` weights
      !! the whole-column count of the `act` extent sums (1/number of windows).  `n_it` returns
      !! this window's iteration count.  Whole column + `margin = 0` is bitwise the original
      !! single-sweep solve.
      !$omp declare target
      integer, intent(in) :: nz, lim_lo, lim_hi, tail_hi, ks_src, ke_src, margin, max_inner_it
      integer, intent(inout) :: wa, wb
      integer, intent(out) :: n_it
      real(wp), intent(in) :: actw
      real(wp), intent(inout) :: act(4)
      real(wp), intent(in) :: tke_min, f2_val
      real(wp), intent(in) :: c_n2, c_s2, ilambda2, kappa_0
      real(wp), intent(in) :: kappa_trunc, tke_bg, tol_err
      real(wp), intent(in) :: n2_in(KS_LD, nz + 1), s2_in(KS_LD, nz + 1)
      real(wp), intent(inout) :: k_q_io(KS_LD, nz + 1)
      real(wp), intent(in) :: idz_s(KS_LD, nz + 1), hint_s(KS_LD, nz + 1), il2_s(KS_LD, nz + 1), e1_s(KS_LD, nz + 1)
      real(wp), intent(inout) :: tke_o(KS_LD, nz + 1), kappa_o(KS_LD, nz + 1)
      real(wp), intent(in) :: ksrc_sc(KS_LD, nz + 1)
      real(wp), intent(inout) :: tkedec_sc(KS_LD, nz + 1)
      real(wp), intent(inout) :: aq_sc(KS_LD, nz + 1), dq_sc(KS_LD, nz + 1), cq_sc(KS_LD, nz + 1)
      real(wp), intent(inout) :: dk_sc(KS_LD, nz + 1), ck_sc(KS_LD, nz + 1), ild2_sc(KS_LD, nz + 1)

      integer :: kk, k, k2, it, kb, wn
      integer :: ks_kap, ke_kap, ks_kp, ke_kp, ke_tke
      integer :: ks_new, ke_new, k_lo, k_hi
      real(wp) :: cqc_l, ckc_l, bqd1_l, bq_l, tsrc_l, raw_l, dnom_l
      real(wp) :: bkd1_l, bk_l, trv, tr2v, lhs_l, rhs_l
      logical :: conv, grew

      n_it = 0
      ks_kap = wa
      ke_kap = wb
      ks_kp = wa
      ke_kp = wb

      do it = 1, max_inner_it
         n_it = n_it + 1
         ! (a) TKE tridiagonal sweep.  ke_tke is an INTERFACE index (1..nz+1; bed = nz+1), so the
         ! clamp is nz+1 and the bed Dirichlet branch fires at ke_tke == nz+1.
         ke_tke = min(max(ke_kap, ke_kp) + 1, nz + 1)
         kb = wa - 1
         do k = kb, min(ke_tke, nz)
            aq_sc(1, k) = (0.5_wp*(kappa_o(1, k) + kappa_o(1, k + 1)) + kappa_0)*idz_s(1, k)
         end do

         dq_sc(1, kb) = -tke_o(1, kb)
         if (kb == 1) tke_o(1, 1) = tke_bg
         cq_sc(1, wa) = 0.0_wp
         cqc_l = 1.0_wp
         do kk = wa, ke_tke - 1
            dq_sc(1, kk) = -tke_o(1, kk)
            tsrc_l = (kappa_o(1, kk) + kappa_0)*s2_in(1, kk) + tke_bg*tkedec_sc(1, kk)
            bqd1_l = hint_s(1, kk)*(tkedec_sc(1, kk) + n2_in(1, kk)*k_q_io(1, kk)) + &
                     cqc_l*aq_sc(1, kk - 1)
            bq_l = 1.0_wp/(bqd1_l + aq_sc(1, kk))
            tke_o(1, kk) = bq_l*(hint_s(1, kk)*tsrc_l + aq_sc(1, kk - 1)*tke_o(1, kk - 1))
            cq_sc(1, kk + 1) = aq_sc(1, kk)*bq_l
            cqc_l = bqd1_l*bq_l
         end do

         if (ke_tke == nz + 1) then
            tke_o(1, nz + 1) = tke_min
            dq_sc(1, nz + 1) = 0.0_wp
         else
            kk = ke_tke
            tsrc_l = kappa_0*s2_in(1, kk) + tke_bg*tkedec_sc(1, kk)
            bq_l = 1.0_wp/(hint_s(1, kk)*tkedec_sc(1, kk) + cqc_l*aq_sc(1, kk - 1) + &
                           aq_sc(1, kk))
            cq_sc(1, kk + 1) = aq_sc(1, kk)*bq_l
            dq_sc(1, kk) = -tke_o(1, kk)
            raw_l = bq_l*(hint_s(1, kk)*tsrc_l + aq_sc(1, kk - 1)*tke_o(1, kk - 1))
            dnom_l = 1.0_wp - cq_sc(1, kk + 1)*e1_s(1, kk + 1)
            if (abs(dnom_l) > 1.0e-30_wp) then
               tke_o(1, kk) = max((raw_l + cq_sc(1, kk + 1)* &
                                   (tke_o(1, kk + 1) - e1_s(1, kk + 1)*tke_o(1, kk)))/dnom_l, &
                                  tke_min)
            else
               tke_o(1, kk) = max(raw_l, tke_min)
            end if
            dq_sc(1, kk) = tke_o(1, kk) + dq_sc(1, kk)
            do k2 = ke_tke + 1, tail_hi
               dq_sc(1, k2) = e1_s(1, k2)*dq_sc(1, k2 - 1)
               tke_o(1, k2) = max(tke_o(1, k2) + dq_sc(1, k2), tke_min)
               if (abs(dq_sc(1, k2)) < 1.0e-16_wp*tke_o(1, k2)) exit
            end do
         end if

         do kk = ke_tke - 1, kb, -1
            tke_o(1, kk) = max(tke_o(1, kk) + cq_sc(1, kk + 1)*tke_o(1, kk + 1), tke_min)
            dq_sc(1, kk) = tke_o(1, kk) + dq_sc(1, kk)
         end do

         ! (b) kappa tridiagonal sweep with truncation ramp + range track.
         ks_kp = ks_kap
         ke_kp = ke_kap
         do kk = wa, wb
            if (tke_o(1, kk) > 0.0_wp) then
               ild2_sc(1, kk) = (n2_in(1, kk)*ilambda2 + f2_val)/tke_o(1, kk) + il2_s(1, kk)
            else
               ild2_sc(1, kk) = 1.0e30_wp
            end if
         end do

         dk_sc(1, kb) = 0.0_wp
         ck_sc(1, wa) = 0.0_wp
         ckc_l = 1.0_wp
         ke_new = 0
         ks_new = wb
         do kk = wa, wb
            dk_sc(1, kk) = -kappa_o(1, kk)
            bkd1_l = hint_s(1, kk)*ild2_sc(1, kk) + ckc_l*idz_s(1, kk - 1)
            bk_l = 1.0_wp/(bkd1_l + idz_s(1, kk))
            kappa_o(1, kk) = bk_l*(idz_s(1, kk - 1)*kappa_o(1, kk - 1) + &
                                   hint_s(1, kk)*ksrc_sc(1, kk))
            ck_sc(1, kk + 1) = idz_s(1, kk)*bk_l
            ckc_l = bkd1_l*bk_l

            trv = ckc_l*kappa_trunc
            tr2v = 2.0_wp*trv
            if (kappa_o(1, kk) < trv) then
               kappa_o(1, kk) = 0.0_wp
               if (kk > ke_src) then
                  ke_kap = kk - 1
                  k_q_io(1, kk) = 0.0_wp
                  exit
               end if
            else if (kappa_o(1, kk) < tr2v) then
               kappa_o(1, kk) = 2.0_wp*(kappa_o(1, kk) - trv)
            end if
            ke_new = kk
         end do
         if (ke_new > 0) ke_kap = ke_new

         if (ke_kap >= 1 .and. tke_o(1, ke_kap) > 0.0_wp) then
            k_q_io(1, ke_kap) = kappa_o(1, ke_kap)/tke_o(1, ke_kap)
         end if
         dk_sc(1, ke_kap) = dk_sc(1, ke_kap) + kappa_o(1, ke_kap)

         do kk = ke_kap + 2, ke_kp + 1
            if (kk > nz) exit
            dk_sc(1, kk) = -kappa_o(1, kk)
            kappa_o(1, kk) = 0.0_wp
            k_q_io(1, kk) = 0.0_wp
         end do

         ks_new = wa
         do kk = ke_kap - 1, wa, -1
            kappa_o(1, kk) = kappa_o(1, kk) + ck_sc(1, kk + 1)*kappa_o(1, kk + 1)
            if (kappa_o(1, kk) <= kappa_trunc) then
               kappa_o(1, kk) = 0.0_wp
               if (kk < ks_src) then
                  ks_kap = kk + 1
                  k_q_io(1, kk) = 0.0_wp
                  exit
               end if
            else if (kappa_o(1, kk) < 2.0_wp*kappa_trunc) then
               kappa_o(1, kk) = 2.0_wp*(kappa_o(1, kk) - kappa_trunc)
            end if
            dk_sc(1, kk) = dk_sc(1, kk) + kappa_o(1, kk)
            if (tke_o(1, kk) > 0.0_wp) then
               k_q_io(1, kk) = kappa_o(1, kk)/tke_o(1, kk)
            else
               k_q_io(1, kk) = 0.0_wp
            end if
            ks_new = kk
         end do
         ks_kap = max(ks_new, wa)

         do kk = ks_kp, ks_kap - 2
            if (kk < 2) cycle
            kappa_o(1, kk) = 0.0_wp
            k_q_io(1, kk) = 0.0_wp
         end do

         act(1) = act(1) + actw*real(nz - 1, wp)
         act(2) = act(2) + real(max(ke_kap - wa + 1, 0), wp)
         act(3) = act(3) + real(max(ke_kap - ks_kap + 1, 0), wp)
         do kk = ks_kap, ke_kap
            if (kappa_o(1, kk) > 0.0_wp) act(4) = act(4) + 1.0_wp
         end do

         ! (c) Picard convergence test.
         k_lo = min(ks_kap, ks_kp)
         k_hi = max(ke_kap, ke_kp)
         conv = .true.
         do kk = k_lo, k_hi
            lhs_l = abs(dk_sc(1, kk))
            rhs_l = tol_err*(kappa_0 + kappa_o(1, kk) - 0.5_wp*dk_sc(1, kk))
            if (lhs_l > rhs_l) then
               conv = .false.
               exit
            end if
         end do

         ! (d) Window growth: kappa reached the end of the window, so the patch continues.
         grew = .false.
         if (margin > 0) then
            if (ks_kap == wa .and. wa > lim_lo .and. kappa_o(1, wa) > 0.0_wp) then
               wn = max(lim_lo, wa - margin)
               do kk = wn, wa - 1
                  tkedec_sc(1, kk) = sqrt(c_n2*n2_in(1, kk) + c_s2*s2_in(1, kk))
               end do
               wa = wn
               grew = .true.
            end if
            if (ke_kap == wb .and. wb < lim_hi .and. kappa_o(1, wb) > 0.0_wp) then
               wn = min(lim_hi, wb + margin)
               do kk = wb + 2, min(wn + 1, nz)
                  tkedec_sc(1, kk) = sqrt(c_n2*n2_in(1, kk) + c_s2*s2_in(1, kk))
               end do
               wb = wn
               grew = .true.
            end if
         end if
         if (conv .and. .not. grew) exit
      end do
   end subroutine ks_picard_window

   pure subroutine ks_adaptive_dt(nzw, wsl, nz, dt_rem, itt_outer, max_substep_it, &
                                  ri_crit, shearmix_rate, fri_curvature, &
                                  src_max_chg, tol_err, vel_underflow, n_refine, use_window, &
                                  dbuoy_t, dbuoy_s, &
                                  h_s, u_cur, v_cur, t_cur, s_cur, &
                                  kappa_out_s, kappa_src_s, local_src_s, &
                                  local_src_avg_s, ks_kap, ke_kap, &
                                  idz_int_s, restrictive, dt_now_r, n_trial)
      !! Largest dt_test <= dt_rem such that, after mixing for 0.5*dt_test with `kappa_out_s`, the
      !! regenerated source stays within the tolerance bands of the accepted-state source: a
      !! halving pass followed by a 5-step refinement pass.
      !$omp declare target
      integer, intent(in) :: nzw
         !! Interface extent of the workspace (`nz_alloc + 1`, not the solve nz).
      real(wp), intent(inout) :: wsl(KS_WL, KS_NSLOT, nzw)
         !! This worker's workspace view, `ws(lane, 1, 1, blk)`.
      integer, intent(in) :: nz, itt_outer, max_substep_it, ks_kap, ke_kap, n_refine
      logical, intent(in) :: use_window
         !! Mix each run of live interfaces as its own band (`active_window`).
         !! `n_refine`: refinement trials after the halving pass (5 in the reference scheme).
      real(wp), intent(in) :: dt_rem, ri_crit, shearmix_rate, fri_curvature
      real(wp), intent(in) :: src_max_chg, tol_err, vel_underflow
      real(wp), intent(in) :: dbuoy_t(KS_LD, nz + 1), dbuoy_s(KS_LD, nz + 1)
      real(wp), intent(in) :: h_s(KS_LD, nz + 1), u_cur(KS_LD, nz + 1), v_cur(KS_LD, nz + 1)
      real(wp), intent(in) :: t_cur(KS_LD, nz + 1), s_cur(KS_LD, nz + 1)
      real(wp), intent(in) :: kappa_out_s(KS_LD, nz + 1), kappa_src_s(KS_LD, nz + 1)
      real(wp), intent(in) :: local_src_s(KS_LD, nz + 1), local_src_avg_s(KS_LD, nz + 1)
      real(wp), intent(in) :: idz_int_s(KS_LD, nz + 1)
      logical, intent(in) :: restrictive
         !! MOM6 `USE_RESTRICTIVE_TOLERANCE_CHECK`: at unstable interfaces (Ri < ri_crit) the
         !! halving pass accepts a trial source only inside the NARROWER band (`min` of the upper
         !! bounds, `max` of the lower). Stable interfaces keep the wider lower bound, and the
         !! refinement pass keeps the wider band throughout, both as in MOM6.
      real(wp), intent(out) :: dt_now_r
         !! The chosen substep (s).
      integer, intent(inout) :: n_trial
         !! Running count of projected-state evaluations (halving + refinement trials).

      integer :: kk, k_lo, k_hi, ih, ir, max_halvings, ks_lyr, ke_lyr
      real(wp) :: dt_tst, dt_inc, dt_try, idtt, tol_dksrc_low
      real(wp) :: ksrc_tst, upper_t, lower_t, tol2_l
      logical :: valid_dt, valid_try

      if (src_max_chg == 10.0_wp) then
         tol_dksrc_low = 0.95_wp
      else
         tol_dksrc_low = (src_max_chg - 0.5_wp)/src_max_chg
      end if
      tol2_l = 2.0_wp*tol_err

      k_lo = max(ks_kap - 1, 2)
      k_hi = min(ke_kap + 1, nz)
      ! Only the trial range k_lo..k_hi is ever read.
      do kk = k_lo, k_hi
         wsl(1, S_TOL_MAX, kk) = kappa_src_s(1, kk) + src_max_chg*local_src_s(1, kk)
         wsl(1, S_TOL_MIN_A, kk) = kappa_src_s(1, kk) - tol_dksrc_low*local_src_s(1, kk)
         wsl(1, S_TOL_CHG_A, kk) = tol2_l*local_src_avg_s(1, kk)
      end do
      ks_lyr = max(ks_kap - 1, 1)
      ke_lyr = min(ke_kap, nz)

      dt_tst = dt_rem
      valid_dt = .false.
      max_halvings = (max_substep_it + 1 - itt_outer)/2

      ! Halving pass.
      do ih = 1, max(max_halvings, 1)
         n_trial = n_trial + 1
         call ks_projected_state(nz, 0.5_wp*dt_tst, ks_lyr, ke_lyr, k_lo, k_hi, .false., use_window, &
                                 vel_underflow, dbuoy_t(1, 1), dbuoy_s(1, 1), h_s(1, 1), &
                                 idz_int_s(1, 1), u_cur(1, 1), v_cur(1, 1), t_cur(1, 1), &
                                 s_cur(1, 1), &
                                 kappa_out_s(1, 1), wsl(1, S_U_PR, 1), wsl(1, S_V_PR, 1), &
                                 wsl(1, S_T_PR, 1), wsl(1, S_S_PR, 1), &
                                 wsl(1, S_C1_PR, 1), wsl(1, S_N2_PR, 1), wsl(1, S_S2_PR, 1))
         idtt = 0.0_wp
         if (dt_tst > 0.0_wp) idtt = 1.0_wp/dt_tst
         valid_dt = .true.
         do kk = k_lo, k_hi
            if (wsl(1, S_N2_PR, kk) < ri_crit*wsl(1, S_S2_PR, kk)) then
               ksrc_tst = ks_src_func(ri_crit, shearmix_rate, fri_curvature, &
                                      wsl(1, S_N2_PR, kk), wsl(1, S_S2_PR, kk))
               if (restrictive) then
                  upper_t = min(wsl(1, S_TOL_MAX, kk), &
                                kappa_src_s(1, kk) + idtt*wsl(1, S_TOL_CHG_A, kk))
                  lower_t = max(wsl(1, S_TOL_MIN_A, kk), &
                                kappa_src_s(1, kk) - idtt*wsl(1, S_TOL_CHG_A, kk))
               else
                  upper_t = max(wsl(1, S_TOL_MAX, kk), &
                                kappa_src_s(1, kk) + idtt*wsl(1, S_TOL_CHG_A, kk))
                  lower_t = min(wsl(1, S_TOL_MIN_A, kk), &
                                kappa_src_s(1, kk) - idtt*wsl(1, S_TOL_CHG_A, kk))
               end if
               if (ksrc_tst > upper_t .or. ksrc_tst < lower_t) then
                  valid_dt = .false.
                  exit
               end if
            else
               lower_t = min(wsl(1, S_TOL_MIN_A, kk), &
                             kappa_src_s(1, kk) - idtt*wsl(1, S_TOL_CHG_A, kk))
               if (0.0_wp < lower_t) then
                  valid_dt = .false.
                  exit
               end if
            end if
         end do
         if (valid_dt) exit
         dt_tst = 0.5_wp*dt_tst
      end do

      ! Refinement pass.
      dt_inc = 0.0_wp
      if (dt_tst < dt_rem .and. valid_dt) then
         dt_inc = 0.5_wp*dt_tst
         do ir = 1, n_refine
            dt_try = dt_tst + dt_inc
            n_trial = n_trial + 1
            call ks_projected_state(nz, 0.5_wp*dt_try, ks_lyr, ke_lyr, k_lo, k_hi, .false., use_window, &
                                    vel_underflow, dbuoy_t(1, 1), dbuoy_s(1, 1), h_s(1, 1), &
                                    idz_int_s(1, 1), u_cur(1, 1), v_cur(1, 1), t_cur(1, 1), &
                                    s_cur(1, 1), &
                                    kappa_out_s(1, 1), wsl(1, S_U_PR, 1), wsl(1, S_V_PR, 1), &
                                    wsl(1, S_T_PR, 1), wsl(1, S_S_PR, 1), &
                                    wsl(1, S_C1_PR, 1), wsl(1, S_N2_PR, 1), wsl(1, S_S2_PR, 1))
            idtt = 0.0_wp
            if (dt_try > 0.0_wp) idtt = 1.0_wp/dt_try
            valid_try = .true.
            do kk = k_lo, k_hi
               if (wsl(1, S_N2_PR, kk) < ri_crit*wsl(1, S_S2_PR, kk)) then
                  ksrc_tst = ks_src_func(ri_crit, shearmix_rate, &
                                         fri_curvature, wsl(1, S_N2_PR, kk), wsl(1, S_S2_PR, kk))
                  upper_t = max(wsl(1, S_TOL_MAX, kk), &
                                kappa_src_s(1, kk) + idtt*wsl(1, S_TOL_CHG_A, kk))
                  lower_t = min(wsl(1, S_TOL_MIN_A, kk), &
                                kappa_src_s(1, kk) - idtt*wsl(1, S_TOL_CHG_A, kk))
                  if (ksrc_tst > upper_t .or. ksrc_tst < lower_t) then
                     valid_try = .false.
                     exit
                  end if
               else
                  lower_t = min(wsl(1, S_TOL_MIN_A, kk), &
                                kappa_src_s(1, kk) - idtt*wsl(1, S_TOL_CHG_A, kk))
                  if (0.0_wp < lower_t) then
                     valid_try = .false.
                     exit
                  end if
               end if
            end do
            if (valid_try) dt_tst = dt_try
            dt_inc = 0.5_wp*dt_inc
         end do
      end if

      dt_now_r = min(dt_tst*(1.0_wp + tol_err) + dt_inc, dt_rem)
   end subroutine ks_adaptive_dt

   pure subroutine ks_solve_column(nzw, wsl, nz, dt, f2_val, rho0, &
                                   ri_crit, shearmix_rate, fri_curvature, &
                                   c_n, c_s, lambda, kappa_0, kappa_seed_in, &
                                   kappa_trunc, tke_bg, tol_err, max_inner_it, &
                                   max_substep_it, n_refine, use_window, win_margin, &
                                   src_max_chg, vel_underflow, &
                                   restrictive, eos, &
                                   h_sd, u_sd, v_sd, t_sd, s_sd, lz_rescale, &
                                   idz_s, idz_int_s, hint_s, il2_s, &
                                   kappa_avg_sd, tke_avg_sd, n_outer, stats)
      !! Full JHL08 column solve in surface-down indices: the thickness grids, background
      !! kappa_0 pre-step (no-slip bed for u,v; insulating T,S), frozen interface buoyancy
      !! derivatives, e1 tail recursion, then the adaptive predictor-corrector outer loop
      !! driving the Picard inner solve.
      !! Returns the time-mean diffusivity `kappa_avg_sd` and TKE `tke_avg_sd` over dt.
      !$omp declare target
      integer, intent(in) :: nzw
         !! Interface extent of the workspace (`nz_alloc + 1`, not the solve nz).
      real(wp), intent(inout) :: wsl(KS_WL, KS_NSLOT, nzw)
         !! This worker's workspace view, `ws(lane, 1, 1, blk)`.
      type(eos_t), intent(in) :: eos
         !! Shared EOS handle (by value) for the buoyancy derivatives.
      integer, intent(out) :: n_outer
         !! The column's cost proxy for the load-balance plan: (Picard iterations + outer
         !! substeps) x layers solved.  Write-only.
      real(wp), intent(out) :: stats(KS_NSTAT)
         !! This solve's run counters (`ST_*`): inner iterations, outer substeps, step-search trials,
         !! inner solves at the cap, substep-cap flag, min Ri at entry, iteration histogram.  Write-only.
      integer :: n_inner, n_before, n_trial, n_sub
      real(wp) :: act(4)
      integer, intent(in) :: nz, max_inner_it, max_substep_it
      integer, intent(in) :: n_refine
         !! Refinement trials of the time-step search (`dt_refine_trials`).
      logical, intent(in) :: use_window
         !! Active-window Picard sweeps (`active_window`).
      integer, intent(in) :: win_margin
         !! Window margin in interfaces (`active_window_margin`).
      real(wp), intent(in) :: dt, f2_val, rho0
      real(wp), intent(in) :: ri_crit, shearmix_rate, fri_curvature
      real(wp), intent(in) :: c_n, c_s, lambda, kappa_0, kappa_seed_in
      real(wp), intent(in) :: kappa_trunc, tke_bg, tol_err, src_max_chg
      real(wp), intent(in) :: vel_underflow
      logical, intent(in) :: restrictive
         !! Forwarded to `ks_adaptive_dt` (MOM6 `USE_RESTRICTIVE_TOLERANCE_CHECK`).
      real(wp), intent(in) :: h_sd(KS_LD, nz + 1), u_sd(KS_LD, nz + 1), v_sd(KS_LD, nz + 1)
      real(wp), intent(in) :: t_sd(KS_LD, nz + 1), s_sd(KS_LD, nz + 1)
      real(wp), intent(in) :: lz_rescale
         !! Boundary length-scale rescale (`1/L^2` uses `1/lz_rescale^2`).
      real(wp), intent(out) :: idz_s(KS_LD, nz + 1), idz_int_s(KS_LD, nz + 1)
      real(wp), intent(out) :: hint_s(KS_LD, nz + 1), il2_s(KS_LD, nz + 1)
         !! The thickness grids the iteration reuses, built here: 1/h, the interface 1/dz, the
         !! harmonic-mean interface FV cell thickness h_Int (Sum h_Int = Sum h) and the inverse
         !! boundary length scale squared.
      real(wp), intent(out) :: kappa_avg_sd(KS_LD, nz + 1), tke_avg_sd(KS_LD, nz + 1)

      ! Work arrays: the S_U_C .. S_LOCAL_SRC slots of `wsl`, read
      ! `wsl(1, S_X, k)` (surface-down).

      integer :: k, kk, io, ii
      real(wp) :: k0dt, tke_min, c_n2, c_s2, ilambda2
      real(wp) :: ome_l, eden1_l, eden2_l, i_eden_l
      real(wp) :: a1n, a1c, b1_l, d1_l, bd1_l, base_l, b1ns, b1in
      integer :: ks_src, ke_src, ks_kap, ke_kap
      real(wp) :: dsv_dt_k, dsv_ds_k, t_int, s_int, p_int, dpres
      real(wp) :: n2v, dt_rem, dt_now, dt_wt
      real(wp) :: hk, hkm1, hkp1, hint_c, hint_k, zi_k, zi_n, norm_l, wt_a, wt_b
      real(wp) :: i_lz2, dtop, dbot, cqv, dbt, dbs, s2v, ksv, kapv, kqv
      real(wp) :: xu, xv, xt, xs, xu_n, xv_n, xt_n, xs_n
      integer :: ks_ps, ke_ps, ks_mid, ke_mid
      logical :: no_mixing

      k0dt = dt*kappa_0
      tke_min = max(tke_bg, 1.0e-20_wp)
      c_n2 = c_n*c_n
      c_s2 = c_s*c_s
      ilambda2 = 1.0_wp/(lambda*lambda)

      ! ---- Column setup: thickness grids, kappa_0 pre-step, frozen interface buoyancy
      ! derivatives, N^2 / S^2, e1 tail and outer-loop init, in ONE forward and ONE backward
      ! sweep. Every expression and summation order is that of the per-quantity form, so the
      ! result is bit-identical.
      ! - forward (k = 1..nz): 1/h, 1/dz, harmonic-mean h_Int, distance from the top and
      !   surface-relative pressure (staged in `il2_s` and `S_DBUOY_T`, which the backward
      !   sweep overwrites), pre-step forward elimination, outer-loop init;
      ! - backward (k = nz-1..1): pre-step back-substitution and, as layers become final, EOS
      !   derivatives (dbuoy_dX = -(g/rho0) drho_dX), N^2, S^2, e1 and 1/L^2.
      i_lz2 = 1.0_wp/(lz_rescale*lz_rescale)
      do kk = 1, nz + 1
         wsl(1, S_K_Q, kk) = 0.0_wp
         kappa_avg_sd(1, kk) = 0.0_wp
         tke_avg_sd(1, kk) = 0.0_wp
         wsl(1, S_KAPPA, kk) = kappa_seed_in
      end do
      wsl(1, S_KAPPA, 1) = 0.0_wp
      wsl(1, S_KAPPA, nz + 1) = 0.0_wp
      wsl(1, S_LOCAL_SRC_AVG, 1) = 0.0_wp
      wsl(1, S_LOCAL_SRC_AVG, nz + 1) = 0.0_wp
      hint_s(1, 1) = 0.0_wp
      hint_s(1, nz + 1) = 0.0_wp
      il2_s(1, 1) = 0.0_wp
      il2_s(1, nz + 1) = 0.0_wp
      wsl(1, S_DBUOY_T, 1) = 0.0_wp
      wsl(1, S_DBUOY_S, 1) = 0.0_wp
      wsl(1, S_DBUOY_T, nz + 1) = 0.0_wp
      wsl(1, S_DBUOY_S, nz + 1) = 0.0_wp
      wsl(1, S_N2, 1) = 0.0_wp
      wsl(1, S_N2, nz + 1) = 0.0_wp
      wsl(1, S_S2, 1) = 0.0_wp
      wsl(1, S_S2, nz + 1) = 0.0_wp
      wsl(1, S_E1, 1) = 0.0_wp
      wsl(1, S_E1, nz + 1) = 0.0_wp
      dt_rem = dt

      if (nz == 1) then
         hk = h_sd(1, 1)
         idz_s(1, 1) = 1.0_wp/hk
         idz_int_s(1, 1) = 2.0_wp/hk
         idz_int_s(1, 2) = 2.0_wp/hk
         b1_l = 1.0_wp/(h_sd(1, 1) + k0dt*idz_int_s(1, 2))
         wsl(1, S_U_C, 1) = b1_l*h_sd(1, 1)*u_sd(1, 1)
         wsl(1, S_V_C, 1) = b1_l*h_sd(1, 1)*v_sd(1, 1)
         wsl(1, S_T_C, 1) = t_sd(1, 1)
         wsl(1, S_S_C, 1) = s_sd(1, 1)
      else
         ! ---- forward sweep ----
         hk = h_sd(1, 1)
         hkm1 = 0.0_wp
         hkp1 = 0.0_wp
         zi_k = 2.0_wp/hk
         idz_int_s(1, 1) = zi_k
         hint_c = hk
         dtop = 0.0_wp
         p_int = 0.0_wp
         a1n = 0.0_wp
         d1_l = 0.0_wp
         xu = 0.0_wp
         xv = 0.0_wp
         xt = 0.0_wp
         xs = 0.0_wp
         do k = 1, nz
            if (k < nz) then
               hkp1 = h_sd(1, k + 1)
               zi_n = 2.0_wp/(hk + hkp1)
            else
               zi_n = 2.0_wp/hk
            end if
            idz_int_s(1, k + 1) = zi_n
            idz_s(1, k) = 1.0_wp/hk

            if (k >= 2) then
               ! Interface k: h_Int, the staged top distance and pressure, local_src_avg seed.
               if (k < nz) then
                  norm_l = 1.0_wp/(hk*(hkm1 + hkp1) + 2.0_wp*hkm1*hkp1)
                  wt_a = (hk + hkp1)*hkm1*norm_l
                  wt_b = (hkm1 + hk)*hkp1*norm_l
                  hint_k = hint_c + hk*wt_a
                  hint_c = hk*wt_b
               else
                  hint_k = hint_c + hk
               end if
               hint_s(1, k) = hint_k
               dtop = dtop + hkm1
               il2_s(1, k) = dtop
               dpres = GRAVITY*rho0*hkm1
               p_int = p_int + dpres
               wsl(1, S_DBUOY_T, k) = p_int
               if (hint_k > 0.0_wp) then
                  wsl(1, S_LOCAL_SRC_AVG, k) = 0.1_wp*k0dt*zi_k/hint_k
               else
                  wsl(1, S_LOCAL_SRC_AVG, k) = 0.0_wp
               end if
            end if

            ! Pre-step forward elimination of layer k.
            if (k == 1) then
               a1n = k0dt*zi_n
               b1_l = 1.0_wp/(hk + a1n)
               wsl(1, S_CQSAV, 2) = a1n*b1_l
               d1_l = hk*b1_l
               xu = b1_l*hk*u_sd(1, 1)
               xv = b1_l*hk*v_sd(1, 1)
               xt = b1_l*hk*t_sd(1, 1)
               xs = b1_l*hk*s_sd(1, 1)
            else if (k < nz) then
               a1c = a1n
               a1n = k0dt*zi_n
               bd1_l = hk + d1_l*a1c
               b1_l = 1.0_wp/(bd1_l + a1n)
               xu = b1_l*(hk*u_sd(1, k) + a1c*xu)
               xv = b1_l*(hk*v_sd(1, k) + a1c*xv)
               xt = b1_l*(hk*t_sd(1, k) + a1c*xt)
               xs = b1_l*(hk*s_sd(1, k) + a1c*xs)
               wsl(1, S_CQSAV, k + 1) = a1n*b1_l
               d1_l = bd1_l*b1_l
            else
               a1c = a1n
               base_l = hk + d1_l*a1c
               b1ns = 1.0_wp/(base_l + k0dt*zi_n)
               b1in = 1.0_wp/base_l
               xu = b1ns*(hk*u_sd(1, nz) + a1c*xu)
               xv = b1ns*(hk*v_sd(1, nz) + a1c*xv)
               xt = b1in*(hk*t_sd(1, nz) + a1c*xt)
               xs = b1in*(hk*s_sd(1, nz) + a1c*xs)
            end if
            wsl(1, S_U_C, k) = xu
            wsl(1, S_V_C, k) = xv
            wsl(1, S_T_C, k) = xt
            wsl(1, S_S_C, k) = xs

            hkm1 = hk
            hk = hkp1
            zi_k = zi_n
         end do

         ! ---- backward sweep ----
         ! The registers hold layer nz, whose pre-step value is final.
         dbot = h_sd(1, nz)
         ome_l = 1.0_wp
         eden2_l = kappa_0*idz_s(1, nz)
         do k = nz - 1, 1, -1
            kk = k + 1
            xu_n = xu
            xv_n = xv
            xt_n = xt
            xs_n = xs
            cqv = wsl(1, S_CQSAV, kk)
            xu = wsl(1, S_U_C, k) + cqv*xu_n
            xv = wsl(1, S_V_C, k) + cqv*xv_n
            xt = wsl(1, S_T_C, k) + cqv*xt_n
            xs = wsl(1, S_S_C, k) + cqv*xs_n
            wsl(1, S_U_C, k) = xu
            wsl(1, S_V_C, k) = xv
            wsl(1, S_T_C, k) = xt
            wsl(1, S_S_C, k) = xs

            ! Interface kk, between layer k (above) and kk (below), now final.
            p_int = wsl(1, S_DBUOY_T, kk)
            t_int = 0.5_wp*(xt + xt_n)
            s_int = 0.5_wp*(xs + xs_n)
            call rdb_svd_eos_specvol_derivs(eos, t_int, s_int, p_int, &
                                            dsv_dt_k, dsv_ds_k)
            dbt = GRAVITY*rho0*dsv_dt_k
            dbs = GRAVITY*rho0*dsv_ds_k
            wsl(1, S_DBUOY_T, kk) = dbt
            wsl(1, S_DBUOY_S, kk) = dbs

            zi_k = idz_int_s(1, kk)
            n2v = zi_k*(dbt*(xt - xt_n) + dbs*(xs - xs_n))
            if (n2v < 0.0_wp) n2v = 0.0_wp
            s2v = ((xu - xu_n)**2 + (xv - xv_n)**2)*zi_k**2
            wsl(1, S_N2, kk) = n2v
            wsl(1, S_S2, kk) = s2v

            eden1_l = hint_s(1, kk)*sqrt(c_n2*n2v + c_s2*s2v) + ome_l*eden2_l
            eden2_l = kappa_0*idz_s(1, k)
            i_eden_l = 1.0_wp/(eden2_l + eden1_l)
            wsl(1, S_E1, kk) = eden2_l*i_eden_l
            ome_l = eden1_l*i_eden_l

            dtop = il2_s(1, kk)
            if (dtop > 0.0_wp .and. dbot > 0.0_wp) then
               il2_s(1, kk) = i_lz2*(dtop + dbot)**2/((dtop*dbot)**2)
            else
               il2_s(1, kk) = 0.0_wp
            end if
            dbot = dbot + h_sd(1, k)
         end do
      end if

      n_outer = 0
      n_inner = 0
      n_trial = 0
      act(:) = 0.0_wp
      stats(:) = 0.0_wp
      stats(ST_RIMIN) = KS_RI_UNSET
      do kk = 2, nz
         if (wsl(1, S_S2, kk) > 0.0_wp) then
            stats(ST_RIMIN) = min(stats(ST_RIMIN), wsl(1, S_N2, kk)/wsl(1, S_S2, kk))
            if (wsl(1, S_N2, kk) < ri_crit*wsl(1, S_S2, kk)) then
               stats(ST_NSRC) = stats(ST_NSRC) + 1.0_wp
               if (wsl(1, S_N2, kk) >= 0.5_wp*ri_crit*wsl(1, S_S2, kk)) stats(ST_NWEAK) = stats(ST_NWEAK) + 1.0_wp
            end if
         end if
      end do
      ! ---- Adaptive outer substepping ----
      do io = 1, max_substep_it
         n_outer = io
         ! Step 1: K_src (kept as `S_KAPPA_SRC` for the adaptive dt: the inner solves reuse
         ! `S_KSRC`), seed TKE from the previous kappa/K_Q, and kappa_out = kappa, in one sweep.
         ! (`ks_find_kappa_tke` builds its own TKE decay rate.)
         ks_src = nz + 2
         ke_src = 0
         wsl(1, S_KSRC, 1) = 0.0_wp
         wsl(1, S_KSRC, nz + 1) = 0.0_wp
         wsl(1, S_KAPPA_SRC, 1) = 0.0_wp
         wsl(1, S_KAPPA_SRC, nz + 1) = 0.0_wp
         wsl(1, S_TKE, 1) = tke_bg
         wsl(1, S_TKE, nz + 1) = tke_min
         wsl(1, S_KAPPA_OUT, 1) = wsl(1, S_KAPPA, 1)
         wsl(1, S_KAPPA_OUT, nz + 1) = wsl(1, S_KAPPA, nz + 1)
         do kk = 2, nz
            ksv = ks_src_func(ri_crit, shearmix_rate, fri_curvature, &
                              wsl(1, S_N2, kk), wsl(1, S_S2, kk))
            wsl(1, S_KSRC, kk) = ksv
            wsl(1, S_KAPPA_SRC, kk) = ksv
            if (ksv > 0.0_wp) then
               if (ks_src > kk) ks_src = kk
               ke_src = kk
            end if
            kapv = wsl(1, S_KAPPA, kk)
            kqv = wsl(1, S_K_Q, kk)
            if (kapv > 0.0_wp .and. kqv > 0.0_wp) then
               wsl(1, S_TKE, kk) = kapv/kqv
            else
               wsl(1, S_TKE, kk) = tke_min
            end if
            wsl(1, S_KAPPA_OUT, kk) = kapv
         end do

         if (ks_src > ke_src) then
            do kk = 1, nz + 1
               wsl(1, S_KAPPA_OUT, kk) = 0.0_wp
            end do
            do kk = 2, nz
               wsl(1, S_ILD2, kk) = 0.0_wp
            end do
         else
            n_before = n_inner
            call ks_find_kappa_tke(nz, tke_min, f2_val, ri_crit, &
                                   shearmix_rate, fri_curvature, c_n2, c_s2, &
                                   ilambda2, kappa_0, kappa_trunc, tke_bg, &
                                   tol_err, max_inner_it, use_window, win_margin, &
                                   wsl(1, S_N2, 1), wsl(1, S_S2, 1), &
                                   wsl(1, S_KAPPA, 1), &
                                   wsl(1, S_K_Q, 1), idz_s(1, 1), hint_s(1, 1), il2_s(1, 1), &
                                   wsl(1, S_E1, 1), wsl(1, S_TKE, 1), &
                                   wsl(1, S_KAPPA_OUT, 1), wsl(1, S_KSRC, 1), wsl(1, S_TKEDEC, 1), &
                                   wsl(1, S_AQ, 1), wsl(1, S_DQ, 1), wsl(1, S_CQ, 1), &
                                   wsl(1, S_DK, 1), &
                                   wsl(1, S_CK, 1), wsl(1, S_ILD2, 1), n_inner, act)
            call ks_tally(stats, n_inner - n_before, max_inner_it)
         end if

         ! local_src for the adaptive-dt bands: the K_src term, the kappa_0 background-change
         ! term, and the kappa diffusive-spreading term (added only when it is positive, a net
         ! inflow into the interface).
         wsl(1, S_LOCAL_SRC, 1) = 0.0_wp
         wsl(1, S_LOCAL_SRC, nz + 1) = 0.0_wp
         do kk = 2, nz
            if (hint_s(1, kk) > 0.0_wp) then
               wsl(1, S_LOCAL_SRC, kk) = wsl(1, S_KSRC, kk) + kappa_0* &
                                         ((idz_s(1, kk - 1) + idz_s(1, kk))/ &
                                          max(hint_s(1, kk), 1.0e-30_wp) + wsl(1, S_ILD2, kk))
               n2v = idz_s(1, kk - 1)*(wsl(1, S_KAPPA_OUT, kk - 1) - wsl(1, S_KAPPA_OUT, kk)) + &
                     idz_s(1, kk)*(wsl(1, S_KAPPA_OUT, kk + 1) - wsl(1, S_KAPPA_OUT, kk))
               if (n2v > 0.0_wp) then
                  wsl(1, S_LOCAL_SRC, kk) = wsl(1, S_LOCAL_SRC, kk) + &
                                            n2v/max(hint_s(1, kk), 1.0e-30_wp)
               end if
            else
               wsl(1, S_LOCAL_SRC, kk) = wsl(1, S_KSRC, kk)
            end if
         end do

         ! Step 2: active range of kappa_out.
         ks_kap = nz + 2
         ke_kap = 0
         do kk = 2, nz
            if (wsl(1, S_KAPPA_OUT, kk) > 0.0_wp) then
               if (ks_kap > kk) ks_kap = kk
               ke_kap = kk
            end if
         end do
         if (ke_kap == nz) wsl(1, S_KAPPA_OUT, nz + 1) = 0.0_wp
         no_mixing = (ke_kap < ks_kap)

         ! Step 3: choose dt_now.
         if (no_mixing .or. io == max_substep_it) then
            dt_now = dt_rem
         else
            call ks_adaptive_dt(nzw, wsl, nz, dt_rem, io, max_substep_it, ri_crit, &
                                shearmix_rate, fri_curvature, src_max_chg, &
                                tol_err, vel_underflow, n_refine, use_window, wsl(1, S_DBUOY_T, 1), &
                                wsl(1, S_DBUOY_S, 1), &
                                h_sd(1, 1), wsl(1, S_U_C, 1), wsl(1, S_V_C, 1), &
                                wsl(1, S_T_C, 1), wsl(1, S_S_C, 1), wsl(1, S_KAPPA_OUT, 1), &
                                wsl(1, S_KAPPA_SRC, 1), wsl(1, S_LOCAL_SRC, 1), &
                                wsl(1, S_LOCAL_SRC_AVG, 1), &
                                ks_kap, ke_kap, idz_int_s(1, 1), restrictive, dt_now, n_trial)
         end if
         do kk = 2, nz
            wsl(1, S_LOCAL_SRC_AVG, kk) = wsl(1, S_LOCAL_SRC_AVG, kk) + &
                                          dt_now*wsl(1, S_LOCAL_SRC, kk)
         end do
         dt_wt = dt_now/dt

         if (no_mixing) then
            ! No source reappears; remaining kappa stays 0.
            do kk = 1, nz + 1
               tke_avg_sd(1, kk) = tke_avg_sd(1, kk) + dt_wt*wsl(1, S_TKE, kk)
            end do
            dt_rem = 0.0_wp
         else
            ! Predictor.
            ks_ps = max(ks_kap - 1, 1)
            ke_ps = min(ke_kap, nz)
            call ks_projected_state(nz, dt_now, ks_ps, ke_ps, 2, nz, .false., use_window, vel_underflow, &
                                    wsl(1, S_DBUOY_T, 1), wsl(1, S_DBUOY_S, 1), h_sd(1, 1), &
                                    idz_int_s(1, 1), wsl(1, S_U_C, 1), &
                                    wsl(1, S_V_C, 1), wsl(1, S_T_C, 1), wsl(1, S_S_C, 1), &
                                    wsl(1, S_KAPPA_OUT, 1), wsl(1, S_U_PS, 1), wsl(1, S_V_PS, 1), &
                                    wsl(1, S_T_PS, 1), wsl(1, S_S_PS, 1), wsl(1, S_C1_PS, 1), &
                                    wsl(1, S_N2P, 1), wsl(1, S_S2P, 1))
            do kk = 1, nz + 1
               wsl(1, S_KQ_TMP, kk) = wsl(1, S_K_Q, kk)
            end do
            n_before = n_inner
            call ks_find_kappa_tke(nz, tke_min, f2_val, ri_crit, &
                                   shearmix_rate, fri_curvature, c_n2, c_s2, &
                                   ilambda2, kappa_0, kappa_trunc, tke_bg, &
                                   tol_err, max_inner_it, use_window, win_margin, &
                                   wsl(1, S_N2P, 1), wsl(1, S_S2P, 1), &
                                   wsl(1, S_KAPPA_OUT, 1), &
                                   wsl(1, S_KQ_TMP, 1), idz_s(1, 1), hint_s(1, 1), il2_s(1, 1), &
                                   wsl(1, S_E1, 1), wsl(1, S_TKE_PRED, 1), &
                                   wsl(1, S_KAPPA_PRED, 1), wsl(1, S_KSRC, 1), &
                                   wsl(1, S_TKEDEC, 1), wsl(1, S_AQ, 1), wsl(1, S_DQ, 1), &
                                   wsl(1, S_CQ, 1), wsl(1, S_DK, 1), &
                                   wsl(1, S_CK, 1), wsl(1, S_ILD2, 1), n_inner, act)
            call ks_tally(stats, n_inner - n_before, max_inner_it)
            do kk = 1, nz + 1
               wsl(1, S_KAPPA_MID, kk) = 0.5_wp*(wsl(1, S_KAPPA_OUT, kk) + wsl(1, S_KAPPA_PRED, kk))
            end do
            ks_mid = nz + 2
            ke_mid = 0
            do kk = 1, nz + 1
               if (wsl(1, S_KAPPA_MID, kk) > 0.0_wp) then
                  if (ks_mid > kk) ks_mid = kk
                  ke_mid = kk
               end if
            end do
            ks_ps = max(ks_mid - 1, 1)
            ke_ps = min(ke_mid, nz)

            ! Corrector (real K_Q now).
            call ks_projected_state(nz, dt_now, ks_ps, ke_ps, 2, nz, .false., use_window, vel_underflow, &
                                    wsl(1, S_DBUOY_T, 1), wsl(1, S_DBUOY_S, 1), h_sd(1, 1), &
                                    idz_int_s(1, 1), wsl(1, S_U_C, 1), &
                                    wsl(1, S_V_C, 1), wsl(1, S_T_C, 1), wsl(1, S_S_C, 1), &
                                    wsl(1, S_KAPPA_MID, 1), wsl(1, S_U_PS, 1), wsl(1, S_V_PS, 1), &
                                    wsl(1, S_T_PS, 1), wsl(1, S_S_PS, 1), wsl(1, S_C1_PS, 1), &
                                    wsl(1, S_N2C, 1), wsl(1, S_S2C, 1))
            n_before = n_inner
            call ks_find_kappa_tke(nz, tke_min, f2_val, ri_crit, &
                                   shearmix_rate, fri_curvature, c_n2, c_s2, &
                                   ilambda2, kappa_0, kappa_trunc, tke_bg, &
                                   tol_err, max_inner_it, use_window, win_margin, &
                                   wsl(1, S_N2C, 1), wsl(1, S_S2C, 1), &
                                   wsl(1, S_KAPPA_OUT, 1), &
                                   wsl(1, S_K_Q, 1), idz_s(1, 1), hint_s(1, 1), il2_s(1, 1), &
                                   wsl(1, S_E1, 1), wsl(1, S_TKE_FIN, 1), &
                                   wsl(1, S_KAPPA_PRED2, 1), wsl(1, S_KSRC, 1), &
                                   wsl(1, S_TKEDEC, 1), wsl(1, S_AQ, 1), wsl(1, S_DQ, 1), &
                                   wsl(1, S_CQ, 1), wsl(1, S_DK, 1), &
                                   wsl(1, S_CK, 1), wsl(1, S_ILD2, 1), n_inner, act)
            call ks_tally(stats, n_inner - n_before, max_inner_it)
            dt_rem = dt_rem - dt_now
            do kk = 1, nz + 1
               kappa_avg_sd(1, kk) = kappa_avg_sd(1, kk) + &
                                     dt_wt*0.5_wp*(wsl(1, S_KAPPA_OUT, kk) + wsl(1, S_KAPPA_PRED2, kk))
               tke_avg_sd(1, kk) = tke_avg_sd(1, kk) + &
                                   dt_wt*0.5_wp*(wsl(1, S_TKE_PRED, kk) + wsl(1, S_TKE_FIN, kk))
               wsl(1, S_KAPPA, kk) = wsl(1, S_KAPPA_PRED2, kk)
            end do
            wsl(1, S_KAPPA, 1) = 0.0_wp
            wsl(1, S_KAPPA, nz + 1) = 0.0_wp

            ! Step 5: full-column real-state advance for the next substep.
            if (dt_rem > 0.0_wp) then
               do kk = 1, nz + 1
                  wsl(1, S_KAPPA_MID, kk) = 0.5_wp*(wsl(1, S_KAPPA_OUT, kk) + &
                                                    wsl(1, S_KAPPA_PRED2, kk))
               end do
               call ks_projected_state(nz, dt_now, 1, nz, 2, nz, .true., use_window, vel_underflow, &
                                       wsl(1, S_DBUOY_T, 1), wsl(1, S_DBUOY_S, 1), h_sd(1, 1), &
                                       idz_int_s(1, 1), wsl(1, S_U_C, 1), &
                                       wsl(1, S_V_C, 1), wsl(1, S_T_C, 1), wsl(1, S_S_C, 1), &
                                       wsl(1, S_KAPPA_MID, 1), wsl(1, S_U_PS, 1), &
                                       wsl(1, S_V_PS, 1), &
                                       wsl(1, S_T_PS, 1), wsl(1, S_S_PS, 1), wsl(1, S_C1_PS, 1), &
                                       wsl(1, S_N2, 1), wsl(1, S_S2, 1))
               do k = 1, nz
                  wsl(1, S_U_C, k) = wsl(1, S_U_PS, k)
                  wsl(1, S_V_C, k) = wsl(1, S_V_PS, k)
                  wsl(1, S_T_C, k) = wsl(1, S_T_PS, k)
                  wsl(1, S_S_C, k) = wsl(1, S_S_PS, k)
               end do
            end if
         end if

         if (dt_rem <= 0.0_wp) exit
      end do

      kappa_avg_sd(1, 1) = 0.0_wp
      kappa_avg_sd(1, nz + 1) = 0.0_wp
      n_sub = n_outer
      stats(ST_ITERS) = real(n_inner, wp)
      stats(ST_SUB) = real(n_sub, wp)
      stats(ST_TRIALS) = real(n_trial, wp)
      stats(ST_ACT1:ST_ACT1 + 3) = act
      if (n_sub == max_substep_it) stats(ST_CAP_SUB) = 1.0_wp
      n_outer = (n_inner + n_outer)*nz
   end subroutine ks_solve_column

   pure function ks_merge_threshold(this, dt) result(h_merge)
      !! Thickness below which `massless_merge` folds a layer into the massive one above it.
      !! Default `H_VANISHED`; with `massless_dz_mom6`, MOM6's `dz_massless =
      !! 0.1*sqrt(dt*kappa_0)` (`KAPPA_SHEAR_ELIM_MASSLESS`), the thickness the kappa_0
      !! background diffuses across in `dt`, floored at `H_VANISHED` so a vanished layer always
      !! merges.
      type(ocean_kappa_shear_t), intent(in) :: this
      real(wp), intent(in) :: dt
         !! The kappa-shear call's (thermo) step (s).
      real(wp) :: h_merge
      h_merge = H_VANISHED
      if (this%massless_dz_mom6) then
         h_merge = max(H_VANISHED, KS_MASSLESS_DZ_FACTOR*sqrt(max(dt*this%kappa_0, 0.0_wp)))
      end if
   end function ks_merge_threshold

   pure subroutine ks_tally(stats, n_it, max_inner_it)
      !! Book one inner Picard solve of `n_it` iterations (0 = it returned early, no source) into
      !! the per-call counters: histogram bucket 1-2 / 3-5 / 6-10 / 11-20 / 21..cap-1 / cap, and
      !! the cap-hit count (a solve that used all `max_inner_it` iterations; one that converged
      !! exactly on the last counts too).
      !$omp declare target
      real(wp), intent(inout) :: stats(KS_NSTAT)
      integer, intent(in) :: n_it, max_inner_it
      integer :: b
      if (n_it <= 0) return
      if (n_it >= max_inner_it) then
         b = 6
         stats(ST_CAP_INNER) = stats(ST_CAP_INNER) + 1.0_wp
      else if (n_it <= 2) then
         b = 1
      else if (n_it <= 5) then
         b = 2
      else if (n_it <= 10) then
         b = 3
      else if (n_it <= 20) then
         b = 4
      else
         b = 5
      end if
      stats(ST_HIST1 + b - 1) = stats(ST_HIST1 + b - 1) + 1.0_wp
   end subroutine ks_tally

   pure function ks_ws_real(this) result(n)
      !! Real elements of the column workspace `(KS_WL, KS_NSLOT, ws_nzw, ws_nblk)`.
      type(ocean_kappa_shear_t), intent(in) :: this
      integer(int64) :: n
      n = int(KS_LD, int64)*this%ws_nzw*this%ws_nblk
   end function ks_ws_real

   pure function ks_ws_int(this) result(n)
      !! Integer elements of the workspace twin `(KS_WL, ws_nzw, ws_nblk)` plus the
      !! column-scheduling counter, which is the last of them.
      type(ocean_kappa_shear_t), intent(in) :: this
      integer(int64) :: n
      n = int(KS_WL, int64)*this%ws_nzw*this%ws_nblk + 1
   end function ks_ws_int

   pure function ocean_kappa_shear_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the kappa-shear slot (0 when unallocated).  One
      !! `arr_bytes` term per array: add a term here when a new allocatable joins the type.
      class(ocean_kappa_shear_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%f_centre) &
               + arr_bytes(this%kd_int) &
               + arr_bytes(this%tke_int) &
               + arr_bytes(this%f_corner) &
               + arr_bytes(this%kd_corner) &
               + arr_bytes(this%ks_export) &
               + arr_bytes(this%ks_cost) &
               + arr_bytes(this%ks_cnt) &
               + arr_bytes(this%ks_perm) &
               + arr_bytes(this%ks_rowc) &
               + arr_bytes(this%ks_tr_to) &
               + arr_bytes(this%ks_tr_jlo) &
               + arr_bytes(this%ks_tr_jhi) &
               + arr_bytes(this%ks_seg0) &
               + arr_bytes(this%ks_segn) &
               + arr_bytes(this%ks_imp_n) &
               + arr_bytes(this%ks_imp_0) &
               + arr_bytes(this%ks_ri) &
               + arr_bytes(this%ks_rj) &
               + arr_bytes(this%ks_rin) &
               + arr_bytes(this%ks_rout)
   end function ocean_kappa_shear_bytes

   subroutine ocean_kappa_shear_counters_report(this)
      !! End-of-run summary of the `diag_counters` counters, reduced over the compute ranks (every
      !! rank must call it) and logged on rank 0: column-call totals, the active fraction, mean
      !! iterations / substeps / step-search trials per active call, cap-hit counts, and the
      !! histogram of inner-solve iteration counts.  Owned cells only; ghost columns are skipped.
      class(ocean_kappa_shear_t), intent(inout) :: this
      real(wp) :: loc(KS_NCNT), glob(KS_NCNT), mx(2), gmx(2)
      real(wp) :: rmin, grmin
      integer :: i, j, ng, k
      real(wp) :: nact, nsolve, nfind
      character(len=200) :: line

      if (.not. allocated(this%ks_cnt)) return
      !$omp target update from(this%ks_cnt)
      ng = this%ks_ng
      loc = 0.0_wp
      mx = 0.0_wp
      rmin = KS_RI_UNSET
      do j = ng + 1, ng + this%ks_nyp
         do i = ng + 1, ng + this%ks_nxp
            do k = 1, KS_NCNT
               if (k == KC_ITERS_MAX .or. k == KC_SUB_MAX .or. k == KC_RIMIN) cycle
               loc(k) = loc(k) + this%ks_cnt(k, i, j)
            end do
            mx(1) = max(mx(1), this%ks_cnt(KC_ITERS_MAX, i, j))
            mx(2) = max(mx(2), this%ks_cnt(KC_SUB_MAX, i, j))
            rmin = min(rmin, this%ks_cnt(KC_RIMIN, i, j))
         end do
      end do
      call halo_allreduce_sum_vec(loc, glob, KS_NCNT)
      call halo_allreduce_max(mx(1), gmx(1))
      call halo_allreduce_max(mx(2), gmx(2))
      call halo_allreduce_min(rmin, grmin)
      if (comm_env_compute_rank() /= 0) return

      nsolve = glob(KC_CALLS)
      nact = glob(KC_ACTIVE)
      nfind = sum(glob(KC_HIST1:KC_HIST1 + 5))
      call logger%info("kappa-shear counters: column solves "//to_string(nint(nsolve))//", active "// &
                       to_string(nint(nact)))
      if (nact > 0.0_wp) then
         write (line, "(a,f6.2,a,f8.2,a,f7.2,a,f7.2,a,f9.2)") "  active fraction ", 100.0_wp*nact/max(nsolve, 1.0_wp), &
            " %; per active call: iterations ", glob(KC_ITERS_SUM)/nact, ", substeps ", glob(KC_SUB_SUM)/nact, &
            ", search trials ", glob(KC_TRIALS)/nact, ", mean min Ri ", glob(KC_RISUM)/max(glob(KC_RICNT), 1.0_wp)
         call logger%info(trim(line))
      end if
      write (line, "(a,i0,a,i0,a,i0,a,i0)") "  max iterations in one call ", nint(gmx(1)), ", max substeps ", nint(gmx(2)), &
         "; inner solves at cap ", nint(glob(KC_CAP_INNER)), ", calls at substep cap ", nint(glob(KC_CAP_SUB))
      call logger%info(trim(line))
      write (line, "(a,es10.3,a,f7.2,a,f7.2)") "  min Ri at entry (whole run) ", grmin, &
         "; interfaces per active call with a source ", glob(KC_NSRC)/max(nact, 1.0_wp), &
         ", weak (Ri >= ri_crit/2) ", glob(KC_NWEAK)/max(nact, 1.0_wp)
      call logger%info(trim(line))
      write (line, "(a,3f8.4)") "  work per iteration / (nz-1): sweep extent ke, one window ks..ke, kappa>0 only ", &
         glob(KC_ACT_KE)/max(glob(KC_ACT_NZ), 1.0_wp), glob(KC_ACT_SPAN)/max(glob(KC_ACT_NZ), 1.0_wp), &
         glob(KC_ACT_POS)/max(glob(KC_ACT_NZ), 1.0_wp)
      call logger%info(trim(line))
  write (line, "(a,i0,a)") "  inner solves: ", nint(nfind), "; iterations per solve 1-2 / 3-5 / 6-10 / 11-20 / 21..cap-1 / cap (%):"
      call logger%info(trim(line))
      write (line, "(6f9.3)") (100.0_wp*glob(KC_HIST1 + k - 1)/max(nfind, 1.0_wp), k=1, 6)
      call logger%info(trim(line))
   end subroutine ocean_kappa_shear_counters_report

#include "rdb_teos10_ct.inc"
#include "rdb_eos_specvol_derivs.inc"

end module rdb_ocean_kappa_shear
