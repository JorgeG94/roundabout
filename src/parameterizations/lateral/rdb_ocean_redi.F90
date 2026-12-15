!> Redi neutral (along-isopycnal) tracer diffusion.  Continuous (non-iterative)
!! neutral-surface geometry of the Griffies rotated-diffusion tensor + the two-phase GPU flux
!! kernel (Redi 1982; Griffies et al. 1998; Griffies 2004).
!!
!! INDEXING CONVENTION (load-bearing).  The neutral-surface sweep routines are TOP-DOWN
!! (k=1 surface interface, k=nk+1 bed); the model is bottom-up (k=1 bed, k=nk surface).  The
!! k-flip is confined to the Phase-B flux scatter (native k = nz+1-Ko).  Do NOT call the sweep
!! routines with bottom-up arrays without flipping first.
!!
!! ### Partial-step z-level faces (`[vcoord] zfixed_closed_faces`)
!!
!! Under `z_fixed` a layer that is an inert FILLER on either side of a face (inside the bed or
!! the ice draft) is a WALL for that layer at that face (`metrics%open_u/open_v == 0`).
!! Neutral diffusion pairs the two columns of a face by sweeping neutral surfaces through BOTH
!! columns, so without a seam it pairs a layer closed at the face (live on the deep side,
!! below the shallow side's bed) with live water on the other side: a tracer flux THROUGH the
!! wall, plus an `O(h_min)` one into the fillers (`test_ocean_redi_zfixed`).
!!
!! With the knob on (`metrics%use_closed_faces`) each face is reduced to its OPEN WINDOW first:
!!
!!     ok(k)  = open(k) .and. live(h_W(k)) .and. live(h_E(k))
!!     kt     = the topmost ok layer
!!     kb..kt = the contiguous run of ok layers counted down from kt
!!
!! (`rdb_vl_is_live`; `ok` is the set GM's open-column streamfunction uses).  Phase A builds
!! both columns' interface T/S/P and runs the continuous sweep on the `nk = kt-kb+1` window
!! layers ONLY, so a neutral surface can neither start nor end in a filler or a closed
!! face-layer, and the PPM edge reconstruction never reads a filler (PCM ends at the window
!! edges: the sweep's own `b_method = 1`).  Phase B rebuilds the tracer columns on the same
!! window and scatters only into native layers inside it, so the flux on every closed
!! face-layer and filler is EXACTLY zero.
!!
!!   * **Pairing rules.**  Only window layers are paired, and the window is CONTIGUOUS, so no
!!     pairing crosses a closed layer.  `ok` is the intersection of two contiguous live
!!     ranges, so contiguous by construction; a gap (a layer thinned to the marker
!!     mid-column) cuts the window there, and the layers below it take no Redi flux at that
!!     face rather than be paired across.
!!   * **Pressure frame.**  `P` is the surface-relative hydrostatic pressure of the FULL column
!!     sliced to the window (fillers above it add their `h_min`), so an all-open face is the
!!     full-column arithmetic operation for operation.
!!   * **Storage.**  `Ko` stays in the full TOP-DOWN frame (`Ko_win + nz - kt`), so the Phase-B
!!     scatter `native k = nz+1-Ko` is unchanged; the trailing `2*(nz-nk)` surfaces of a short
!!     window are inert padding (`hEff = 0`, never read).  The window is stored per face
!!     (`uKb/uKt`, `vKb/vKt`) because Phase B runs at later time levels than Phase A; a window
!!     layer no longer live on both sides in Phase B skips the whole face (both cells read the
!!     same `h`, so the skip is symmetric and content is still conserved).
!!
!! Content is conserved (each sublayer flux is formed identically by both cells of the face
!! and enters one with `+`, the other with `-`), and the down-gradient sign guard keeps the flux
!! down the along-neutral gradient.  Every divisor in the window is a live thickness
!! (`> H_VANISHED`).  Knob OFF => `kb = 1`, `kt = nz` on every face, the window IS the column
!! and the arithmetic is the full-column form => byte-identical.
module rdb_ocean_redi
#ifdef LFORTRAN_PASSING
   use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED, GRAVITY
#else
   use rdb_constants, only: wp, H_DIV_EPS, H_VANISHED, GRAVITY, WS_LANES
#endif
   use rdb_array_utils, only: ws_balanced_nwork
   use rdb_column_pool, only: col_pool, col_ipool, column_pool_ensure, column_pool_reserve
   use rdb_field_pool, only: fld_pool, field_pool_reserve, field_pool_acquire, field_pool_release
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: ocean_metrics_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_eos, only: eos_t, eos_density_specvol_derivs
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, OBC_WALL, ocean_bc_outer_face_tag
   use rdb_tracer, only: TRACER_BUDGET_HEAT, TRACER_BUDGET_SALT
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_mem_report, only: arr_bytes
   use rdb_halo, only: halo_allreduce_max
   use rdb_ocean_halo_tracers, only: ocean_halo_exchange_centre_tracers
   use rdb_ocean_halo, only: ocean_halo_centre, ocean_halo_is_init, &
                             ocean_halo_is_decomposed_x, ocean_halo_is_decomposed_y
   use rdb_ocean_periodic, only: ocean_periodic_wrap_centre_3d
   use rdb_ocean_fold_apply, only: ocean_fold_wrap_centre_3d_state
   use pic_logger, only: logger => global_logger
   use rdb_lazy_fill, only: alloc_fill, device_fill
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WS_LANES = 1
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape
      !! dummy bound inside a PURE call becomes an impure getter): `rdb_constants :: WS_LANES` on a CPU build.
#endif
   private

   integer, parameter :: REDI_N_ITT_WARN = 100
      !! A Redi step that needs more than this many diffusive-CFL passes logs
      !! one warning (the answer is not changed): the diffusivity is then far
      !! beyond the explicit limit and each pass is a full tracer sweep.
   real(wp), parameter :: REDI_CAP_CFL_DIVISOR = 8.0_wp
      !! Converts the cell-level `max_diffusive_cfl` to the per-face cap on
      !! `khdt/area`: a cell has four faces and `redi_max_cell_cfl` carries a
      !! factor 2 (`CFL_i = 2 sum_f khdt_f/area`), so a face coefficient of
      !! `(max_diffusive_cfl/8) * area` keeps the cell CFL at or below it.
   real(wp), parameter :: REDI_ROUNDOFF_EPS_FACTOR = 4.0_wp
      !! `redi_iteration_count` subtracts this many machine epsilons from the
      !! CFL before `ceiling`, so a CFL that is an exact integer up to
      !! round-off (a few ulp from `khdt/area` sums) does not buy an extra pass.
   real(wp), parameter :: REDI_H_NEGLECT = 1.0e-30_wp
      !! Default negligible thickness of the PPM edge reconstruction (MOM6 `h_neglect`).

   ! ---- Column workspace (`ws` / `wss` / `iws`: regions of the shared `rdb_column_pool`) ----
   ! The coefficient and flux kernels run `nwork` persistent workers over their faces / cells;
   ! worker `w` keeps its column scratch in lane `mod(w-1, WS_LANES)+1` of block
   ! `(w-1)/WS_LANES+1` of `ws(WS_LANES, REDI_NSLOT, nz+1, nblk)` (`rdb_constants ::
   ! WS_LANES`), so the scratch follows the run's `nz`.
   ! The SLOT index runs inside the layer index: column `S` of a lane is `ws(lane, S, k, blk)`,
   ! read through a dummy `x(REDI_LD, nz+1)` as `x(1, k)`, so every slot of a lane sits at a
   ! compile-time offset from one base and the column stride `REDI_LD` is a constant too (the
   ! slot-outer order `ws(WS_LANES, nz+1, slot, nblk)` put the slots a RUNTIME `nz` apart, one
   ! live base pointer per array: Phase A at 255 registers, the run 14 % slower).  The
   ! neutral-surface arrays (`2*nz+2` entries) live in `wss` / `iws`, the same layout with
   ! `2*(nz+1)` levels.  Phase A (coefficients, per face):
   integer, parameter :: A_HL = 1, A_TL = 2, A_SL = 3, A_HR = 4, A_TR = 5, A_SR = 6
      !! The two native columns of the face (h, T, S; left then right).
   integer, parameter :: A_HTD = 7, A_TTD = 8, A_STD = 9, A_CT = 10, A_CS = 11, A_DIFF = 12
      !! `redi_build_column_l` scratch (reused by the left and the right column).
   integer, parameter :: A_PL = 13, A_TLI = 14, A_SLI = 15, A_DTL = 16, A_DSL = 17
      !! Left column's top-down interface P, T, S, dR/dT, dR/dS.
   integer, parameter :: A_PR = 18, A_TRI = 19, A_SRI = 20, A_DTR = 21, A_DSR = 22
      !! Right column's top-down interface P, T, S, dR/dT, dR/dS.
   integer, parameter :: REDI_NSLOT = 22
      !! Slots of `ws` (Phase A is the larger user).
   integer, parameter :: S_POL = 1, S_POR = 2, S_HEF = 3
      !! Sweep outputs PoL, PoR, hEff in `wss`.
   integer, parameter :: REDI_NSSLOT = 3
      !! Slots of `wss`.
   integer, parameter :: I_KOL = 1, I_KOR = 2
      !! Sweep outputs KoL, KoR in the integer workspace `iws`.
   integer, parameter :: REDI_NISLOT = 2
      !! Slots of `iws`.
   integer, parameter :: REDI_LD = WS_LANES*REDI_NSLOT
      !! Column stride of a `ws` slot.
   integer, parameter :: REDI_LDS = WS_LANES*REDI_NSSLOT
      !! Column stride of a `wss` slot.
   integer, parameter :: REDI_LDI = WS_LANES*REDI_NISLOT
      !! Column stride of an `iws` slot.
   ! Phase B (flux, per cell; the same `ws`):
   integer, parameter :: B_DTR = 1

      !! The cell's per-layer content tendency.
   integer, parameter :: B_HCL = 2, B_TRCL = 3, B_HCR = 4, B_TRCR = 5
      !! The face's two native columns (h, c).
   integer, parameter :: B_TLL = 6, B_TIL = 7, B_ALL = 8, B_ARL = 9
      !! Left column's top-down layer value, interface value and PPM left/right edges.
   integer, parameter :: B_TLR = 10, B_TIR = 11, B_ALR = 12, B_ARR = 13
      !! Right column's twins.
   integer, parameter :: B_HTD = 14, B_CC = 15, B_DIFF = 16
      !! `redi_tracer_column_l` scratch.
   integer, parameter :: REDI_NWORK_CAP = merge(65536, 1024, WS_LANES > 1)
      !! Most workers of a Redi kernel.  GPU: several resident waves, so
      !! `ws_balanced_nwork` can split the faces evenly; CPU: a few columns a core.

   public :: redi_interface_scalar
   public :: redi_interpolate_position
   public :: redi_neutral_positions_continuous

   ! Device flux kernel + slot.
   public :: ocean_redi_t
   public :: redi_calc_coeffs
   public :: redi_apply_flux
   public :: redi_max_cell_cfl
   public :: redi_iteration_count
   public :: redi_limit_coef
   public :: redi_cfl_is_usable
   public :: REDI_N_ITT_WARN

   ! Neutral-diffusion slot + two-phase GPU flux kernel

   type :: ocean_redi_t
      !! Redi continuous neutral-diffusion state.  Defaults inert
      !! (`enable=.false.`) ⇒ bit-identical.  Reads the prognostic T/S + EOS
      !! directly (recomputes its own interface dR/dT, dR/dS — does NOT
      !! consume GM slopes).  Augments `rdb_ocean_hdiff_tracer`.
      logical :: is_init = .false.
         !! True between init/destroy; gate on this, not on `allocated`.
      logical :: enable = .false.
         !! Master switch.  Off => `redi_calc_coeffs`/`redi_apply_flux`
         !! no-op => bit-identity preserved.
      logical :: continuous = .true.
         !! Continuous variant (the only one shipped); a `.false.` value is rejected at configure.
      real(wp) :: khtr = 0.0_wp
         !! Scalar Redi neutral diffusivity (m^2/s); the FALLBACK used when
         !! VarMix is off (0 => no flux).  When VarMix is enabled its
         !! spatially-varying `khtr_u`/`khtr_v` override this per face.

      logical :: check_diffusive_cfl = .false.
         !! Subcycle Phase B so the explicit-diffusion limit holds (see `redi_apply_flux`).  Off +
         !! `max_diffusive_cfl <= 0` => the single-pass path.
      real(wp) :: max_diffusive_cfl = -1.0_wp
         !! `<= 0` off.  `> 0`: cap each face coefficient at
         !! `(max_diffusive_cfl/8)*min(areaT_L, areaT_R)`; without
         !! `check_diffusive_cfl` also fixes `n_itt = ceiling(max_diffusive_cfl)`.
      integer :: n_itt = 1
         !! Diagnostic: the number of Phase-B passes of the last apply.
      logical :: n_itt_logged = .false.
         !! The first `n_itt > 1` is logged once at info level.
      logical :: n_itt_warned = .false.
         !! The first `n_itt > REDI_N_ITT_WARN` is warned once.

      ! ---- Cached extents ----
      integer :: nx_total = 0
      integer :: ny_total = 0
      integer :: nz_ml = 0
      integer :: nsurf = 0
         !! 2*nz_ml + 2 (the neutral-surface count of the continuous sweep).

      ! ---- Phase-A device-resident coefficient arrays (per face) ----
      ! u-faces (nx+1,ny,nsurf); v-faces (nx,ny+1,nsurf).  Fractional
      ! positions PoL/PoR in [0,1], native-layer indices KoL/KoR (left/right
      ! column), and uhEff the harmonic-mean effective thickness of each of
      ! the nsurf-1 neutral sublayers.  KoL/KoR are stored TOP-DOWN (k=1
      ! surface); the only k-flip is the Phase-B scatter (native k = nz+1-Ko).
      real(wp), allocatable :: uPoL(:, :, :), uPoR(:, :, :)
      integer, allocatable :: uKoL(:, :, :), uKoR(:, :, :)
      real(wp), allocatable :: uhEff(:, :, :)
      real(wp), allocatable :: vPoL(:, :, :), vPoR(:, :, :)
      integer, allocatable :: vKoL(:, :, :), vKoR(:, :, :)
      real(wp), allocatable :: vhEff(:, :, :)
      ! ---- Per-face OPEN WINDOW (native, bottom-up layer range) ----
      ! `[vcoord] zfixed_closed_faces`: a face pairs only native layers
      ! `K*b..K*t` (module header).  Knob off ⇒ `1..nz` on every face.
      ! `K*t < K*b` marks a face with no open layer (inert).
      integer, allocatable :: uKb(:, :), uKt(:, :)
      integer, allocatable :: vKb(:, :), vKt(:, :)

      ! ---- Per-face neutral diffusivity KhTr (m^2/s) ----
      ! Filled each apply step from VarMix's `khtr_u`/`khtr_v` when enabled,
      ! else broadcast from the scalar `khtr` (VarMix-less ⇒ bit-identical).
      real(wp), allocatable :: khtr_u(:, :)
      real(wp), allocatable :: khtr_v(:, :)

      ! ---- Read-only tracer snapshot for the flux gather ----
      ! The double-visit flux reads NEIGHBOUR c AND writes its OWN — a
      ! do-concurrent read-write race against the live array.  `tr_snap` holds
      ! the pre-step c so the gather is order-independent on every backend.
      ! It is call scratch: a region of the shared field pool (`rdb_field_pool`),
      ! held for one `redi_apply_flux` (`redi_fp_*` below give the layout).

      ! ---- Fast-path workspace (one reconstruction per column, one flux per face) ----
      ! Per-tracer column reconstructions (computed ONCE per column instead of once per face visit)
      ! and per-face sublayer fluxes (computed ONCE per face instead of once per adjacent cell);
      ! i-fastest: neighbouring GPU lanes own neighbouring columns/faces, so every access coalesces.  Allocated by `init(enable_speed=.true.)`, mapped with
      ! the rest of the slot, counted in `bytes`; unallocated => the double-visit kernel runs.
      integer :: tracer_batch = 4
         !! Tracers per fast-path launch (`[ocean.redi] tracer_batch`), latched before `init`.
      logical :: fast_path = .false.
         !! `init(enable_speed=.true.)`: run the fast path.  Its workspace -- the reconstructions
         !! `rc_tl(nb,nx,ny,nz)`, `rc_ti(nb,nx,ny,nz+1)`, `rc_al`, `rc_ar`, the chunk's tracer
         !! snapshots `trs(nb,nx,ny,nz)` (updated in place by the divergence) and the face fluxes
         !! `flx_u(nb,nx+1,ny,ns-1)`, `flx_v(nb,nx,ny+1,ns-1)` -- is call scratch held in the
         !! shared field pool for one `redi_apply_flux`; `.false.` => the double-visit kernel.
      integer :: fp_nb = 0
         !! Tracer slots `nb` of the fast-path workspace, fixed at `init`.

      ! ---- Column workspace of the coefficient and flux kernels ----
      integer :: nwork = 0
         !! Workers the workspace holds.  Each kernel runs
         !! `min(nwork, ws_balanced_nwork(its column count, REDI_NWORK_CAP))`;
         !! may be LOWERED after `init` (tests), never raised.
      integer :: ws_nzw = 0
         !! Levels (`nz+1`) of the column workspace, fixed at `init`.
      integer :: ws_nblk = 0
         !! Blocks of the column workspace (`nwork/WS_LANES + 1` at `init`; one spare block keeps
         !! the last lane's sequence association conforming).  The workspace is three regions of
         !! the shared column pool (`rdb_column_pool`), sized before every launch:
         !! `ws(WS_LANES, REDI_NSLOT, nzw, nblk)` (slot layout at the top of this module) then
         !! `wss(WS_LANES, REDI_NSSLOT, 2*nzw, nblk)` (PoL, PoR, hEff) in `col_pool`, and
         !! `iws(WS_LANES, REDI_NISLOT, 2*nzw, nblk)` (KoL, KoR) in `col_ipool`.
   contains
      procedure, non_overridable :: init => ocean_redi_init
      procedure, non_overridable :: destroy => ocean_redi_destroy
      procedure, non_overridable :: enter_data => ocean_redi_enter_data
      procedure, non_overridable :: exit_data => ocean_redi_exit_data
      procedure, non_overridable :: bytes => ocean_redi_bytes
   end type ocean_redi_t

contains

   !> Second-order centred finite-volume slope of a layer scalar (MOM6
   !! `fv_diff`; Colella & Woodward 1984).  Returns the cell-centred difference
   !! across layer k given the three layer thicknesses and values.
   pure function redi_fv_diff(hkm1, hk, hkp1, skm1, sk, skp1) result(d)
      !$acc routine seq
      real(wp), intent(in) :: hkm1, hk, hkp1  !! layer thicknesses (above/centre/below)
      real(wp), intent(in) :: skm1, sk, skp1  !! layer scalar values
      real(wp) :: d
      real(wp) :: h_sum, hp, hm

      h_sum = (hkm1 + hkp1) + hk
      if (h_sum /= 0.0_wp) h_sum = 1.0_wp/h_sum
      hm = hkm1 + hk
      if (hm /= 0.0_wp) hm = 1.0_wp/hm
      hp = hkp1 + hk
      if (hp /= 0.0_wp) hp = 1.0_wp/hp
      d = (hk*h_sum)*((2.0_wp*hkm1 + hk)*hp*(skp1 - sk) &
                      + (2.0_wp*hkp1 + hk)*hm*(sk - skm1))
   end function redi_fv_diff

   !> A true signum: -|a| if x<0, +|a| if x>0, 0 if x==0 (MOM6 `signum`).
   pure function redi_signum(a, x) result(s)
      !$acc routine seq
      real(wp), intent(in) :: a, x
      real(wp) :: s

      s = sign(a, x)
      if (x == 0.0_wp) s = 0.0_wp
   end function redi_signum

   !> PLM van-Leer-limited layer-difference array (MOM6 `PLM_diff` with
   !! c_method=2 finite-volume slope, b_method=1 PCM ends) — the slope input to
   !! the PPM edge interpolation.
   pure subroutine redi_plm_diff_l(ld, nk, h, s, diff)
      !$acc routine seq
      integer, intent(in) :: ld
         !! Lane stride: 1 for a plain column, `WS_LANES` for a workspace lane.
      integer, intent(in) :: nk
      real(wp), intent(in) :: h(ld, nk)     !! layer thicknesses
      real(wp), intent(in) :: s(ld, nk)     !! layer scalar values
      real(wp), intent(out) :: diff(ld, nk)  !! limited layer difference (PCM ends)
      integer :: k
      real(wp) :: diff_l, diff_r, diff_c

      do k = 2, nk - 1
         if ((h(1, k + 1) + h(1, k))*(h(1, k - 1) + h(1, k)) > 0.0_wp) then
            diff_c = redi_fv_diff(h(1, k - 1), h(1, k), h(1, k + 1), s(1, k - 1), s(1, k), s(1, k + 1))
            diff_l = 2.0_wp*(s(1, k) - s(1, k - 1))
            diff_r = 2.0_wp*(s(1, k + 1) - s(1, k))
            if (redi_signum(1.0_wp, diff_l)*redi_signum(1.0_wp, diff_r) <= 0.0_wp) then
               diff(1, k) = 0.0_wp   ! PCM for local extrema
            else
               diff(1, k) = sign(min(abs(diff_l), abs(diff_c), abs(diff_r)), diff_c)
            end if
         else
            diff(1, k) = 0.0_wp      ! PCM next to vanished layers
         end if
      end do
      diff(1, 1) = 0.0_wp            ! b_method=1: PCM top
      diff(1, nk) = 0.0_wp          ! b_method=1: PCM bottom
   end subroutine redi_plm_diff_l

   !> PPM quasi-fourth-order edge value at interface k+1/2 (MOM6 `ppm_edge`;
   !! Colella & Woodward 1984 eq. 1.6).
   pure function redi_ppm_edge(hkm1, hk, hkp1, hkp2, ak, akp1, pk, pkp1, h_neglect) result(e)
      !$acc routine seq
      real(wp), intent(in) :: hkm1, hk, hkp1, hkp2  !! widths of cells k-1..k+2
      real(wp), intent(in) :: ak, akp1              !! cell averages k, k+1
      real(wp), intent(in) :: pk, pkp1              !! PLM slopes k, k+1
      real(wp), intent(in) :: h_neglect             !! negligible thickness floor
      real(wp) :: e
      real(wp) :: r_hk_hkp1, r_2hk_hkp1, r_hk_2hkp1
      real(wp) :: f1, f2, f3, f4

      r_hk_hkp1 = hk + hkp1
      if (r_hk_hkp1 <= 0.0_wp) then
         e = 0.5_wp*(ak + akp1)
         return
      end if
      r_hk_hkp1 = 1.0_wp/r_hk_hkp1
      if (hk < hkp1) then
         e = ak + (hk*r_hk_hkp1)*(akp1 - ak)
      else
         e = akp1 + (hkp1*r_hk_hkp1)*(ak - akp1)
      end if

      r_2hk_hkp1 = 1.0_wp/((2.0_wp*hk + hkp1) + h_neglect)
      r_hk_2hkp1 = 1.0_wp/((hk + 2.0_wp*hkp1) + h_neglect)
      f1 = 1.0_wp/((hk + hkp1) + (hkm1 + hkp2))
      f2 = 2.0_wp*(hkp1*hk)*r_hk_hkp1* &
           ((hkm1 + hk)*r_2hk_hkp1 - (hkp2 + hkp1)*r_hk_2hkp1)
      f3 = hk*(hkm1 + hk)*r_2hk_hkp1
      f4 = hkp1*(hkp1 + hkp2)*r_hk_2hkp1

      e = e + f1*(f2*(akp1 - ak) - (f3*pkp1 - f4*pk))
   end function redi_ppm_edge

   !> PPM continuous edge reconstruction of a layer scalar to interfaces
   !! (MOM6 `interface_scalar` with i_method=2).  `edge(1)`=surface,
   !! `edge(nk+1)`=bed in the MOM6 top-down sense (see module header on the
   !! indexing convention).  1-D HOST entry point of `redi_interface_scalar_l` (a kernel calls
   !! the core on a workspace lane).
   pure subroutine redi_interface_scalar(nk, h, tr, edge, h_neglect)
      integer, intent(in) :: nk
      real(wp), intent(in) :: h(nk)        !! layer thicknesses
      real(wp), intent(in) :: tr(nk)       !! layer scalar (e.g. T)
      real(wp), intent(out) :: edge(nk + 1)  !! interface scalar
      real(wp), intent(in), optional :: h_neglect  !! negligible thickness (default 1e-30)
      real(wp) :: diff(nk)  !! the limited PLM slopes
      real(wp) :: hn

      hn = REDI_H_NEGLECT
      if (present(h_neglect)) hn = h_neglect
      call redi_interface_scalar_l(1, nk, h, tr, edge, diff, hn)
   end subroutine redi_interface_scalar

   pure subroutine redi_interface_scalar_l(ld, nk, h, tr, edge, diff, hn)
      !$acc routine seq
      !! Strided core of `redi_interface_scalar`: one column of a lane-strided
      !! workspace (`ld = WS_LANES`) or a plain column (`ld = 1`).
      integer, intent(in) :: ld, nk
      real(wp), intent(in) :: h(ld, nk)          !! layer thicknesses
      real(wp), intent(in) :: tr(ld, nk)         !! layer scalar
      real(wp), intent(out) :: edge(ld, nk + 1)  !! interface scalar
      real(wp), intent(out) :: diff(ld, nk)      !! scratch: the limited PLM slopes
      real(wp), intent(in) :: hn                 !! negligible thickness
      integer :: k, km2, kp1

      call redi_plm_diff_l(ld, nk, h, tr, diff)
      edge(1, 1) = tr(1, 1) - 0.5_wp*diff(1, 1)
      do k = 2, nk
         km2 = max(1, k - 2)
         kp1 = min(nk, k + 1)
         edge(1, k) = redi_ppm_edge(h(1, km2), h(1, k - 1), h(1, k), h(1, kp1), &
                                    tr(1, k - 1), tr(1, k), diff(1, k - 1), diff(1, k), hn)
      end do
      edge(1, nk + 1) = tr(1, nk) + 0.5_wp*diff(1, nk)
   end subroutine redi_interface_scalar_l

   !> Non-dimensional position in [0,1] where the interpolated density
   !! difference is zero.  Guards the vanished/inverted (Ppos==Pneg) and
   !! degenerate (dRhoPos==dRhoNeg) cases device-safely (clamped values, no
   !! host I/O).
   pure function redi_interpolate_position(dRhoNeg, Pneg, dRhoPos, Ppos) result(pos)
      !$acc routine seq
      real(wp), intent(in) :: dRhoNeg  !! negative density difference
      real(wp), intent(in) :: Pneg     !! position of the negative difference
      real(wp), intent(in) :: dRhoPos  !! positive density difference
      real(wp), intent(in) :: Ppos     !! position of the positive difference
      real(wp) :: pos

      if ((Ppos > Pneg) .and. (dRhoPos - dRhoNeg >= 0.0_wp)) then
         if (dRhoPos - dRhoNeg > 0.0_wp) then
            pos = min(1.0_wp, max(0.0_wp, -dRhoNeg/(dRhoPos - dRhoNeg)))
         else  ! dRhoPos - dRhoNeg == 0
            if (dRhoNeg > 0.0_wp) then
               pos = 0.0_wp
            else if (dRhoNeg < 0.0_wp) then
               pos = 1.0_wp
            else
               pos = 0.5_wp
            end if
         end if
      else if (Ppos == Pneg) then  ! vanished or inverted layers
         pos = 0.5_wp
      else  ! (Ppos < Pneg) .or. (dRhoNeg > dRhoPos): MOM6 errors here; device-safe clamp
         pos = 0.5_wp
      end if
   end function redi_interpolate_position

   !> Absolute (pressure) position of neutral surface `ks` in a column
   !! (MOM6 `absolute_position`): Pint(K) + frac*(Pint(K+1)-Pint(K)).
   pure function redi_absolute_position(ld, nk, Pint, Karr, frac) result(p)
      !$acc routine seq
      integer, intent(in) :: ld            !! lane stride
      integer, intent(in) :: nk
      real(wp), intent(in) :: Pint(ld, nk + 1)  !! interface pressures
      integer, intent(in) :: Karr         !! layer index for this surface
      real(wp), intent(in) :: frac        !! fractional position within the layer
      real(wp) :: p

      p = Pint(1, Karr) + frac*(Pint(1, Karr + 1) - Pint(1, Karr))
   end function redi_absolute_position

   !> The continuous neutral-surface sweep over a column pair.  A single
   !! deterministic top→bottom sweep of `2*nk+2` surfaces walking two interface
   !! pointers; closed-form linear crossing per step (no inner iteration).
   !! Inputs are interface T/S/P + interface dR/dT, dR/dS (nk+1 each).  Outputs
   !! `PoL/PoR` (fractional position within layer `KoL/KoR`) and `hEff`
   !! (harmonic-mean effective thickness between consecutive neutral surfaces;
   !! outcrops get hEff=0, not skipped).  TOP-DOWN indexing (see module header).
   pure subroutine redi_neutral_positions_continuous(nk, Pl, Tl, Sl, dRdTl, dRdSl, &
                                                     Pr, Tr, Sr, dRdTr, dRdSr, &
                                                     PoL, PoR, KoL, KoR, hEff)
      !$acc routine seq
      !! 1-D entry point of `redi_neutral_positions_continuous_l` (`ld = 1`).
      integer, intent(in) :: nk
      real(wp), intent(in) :: Pl(nk + 1), Tl(nk + 1), Sl(nk + 1)     !! left interface P, T, S
      real(wp), intent(in) :: dRdTl(nk + 1), dRdSl(nk + 1)         !! left interface dR/dT, dR/dS
      real(wp), intent(in) :: Pr(nk + 1), Tr(nk + 1), Sr(nk + 1)     !! right interface P, T, S
      real(wp), intent(in) :: dRdTr(nk + 1), dRdSr(nk + 1)         !! right interface dR/dT, dR/dS
      real(wp), intent(out) :: PoL(2*nk + 2), PoR(2*nk + 2)        !! fractional positions
      integer, intent(out) :: KoL(2*nk + 2), KoR(2*nk + 2)         !! layer indices
      real(wp), intent(out) :: hEff(2*nk + 1)                    !! effective thicknesses

      call redi_neutral_positions_continuous_l(1, 1, 1, nk, Pl, Tl, Sl, dRdTl, dRdSl, &
                                               Pr, Tr, Sr, dRdTr, dRdSr, &
                                               PoL, PoR, KoL, KoR, hEff)
   end subroutine redi_neutral_positions_continuous

   pure subroutine redi_neutral_positions_continuous_l(ld, ldr, ldk, nk, Pl, Tl, Sl, dRdTl, dRdSl, &
                                                       Pr, Tr, Sr, dRdTr, dRdSr, &
                                                       PoL, PoR, KoL, KoR, hEff)
      !$acc routine seq
      !! Strided core of the sweep: every array is one column of a lane-strided
      !! workspace or a plain column (all strides 1).
      integer, intent(in) :: ld
         !! Column stride of the inputs (`REDI_LD` from the kernel).
      integer, intent(in) :: ldr
         !! Column stride of PoL, PoR, hEff (`REDI_LDS`).
      integer, intent(in) :: ldk
         !! Column stride of KoL, KoR (`REDI_LDI`).
      integer, intent(in) :: nk
      real(wp), intent(in) :: Pl(ld, nk + 1), Tl(ld, nk + 1), Sl(ld, nk + 1)
         !! left interface P, T, S
      real(wp), intent(in) :: dRdTl(ld, nk + 1), dRdSl(ld, nk + 1)
         !! left interface dR/dT, dR/dS
      real(wp), intent(in) :: Pr(ld, nk + 1), Tr(ld, nk + 1), Sr(ld, nk + 1)
         !! right interface P, T, S
      real(wp), intent(in) :: dRdTr(ld, nk + 1), dRdSr(ld, nk + 1)
         !! right interface dR/dT, dR/dS
      real(wp), intent(out) :: PoL(ldr, 2*nk + 2), PoR(ldr, 2*nk + 2)
         !! fractional positions
      integer, intent(out) :: KoL(ldk, 2*nk + 2), KoR(ldk, 2*nk + 2)
         !! layer indices
      real(wp), intent(out) :: hEff(ldr, 2*nk + 1)
         !! effective thicknesses

      integer :: ns, k_surface, kl, kr, krm1, klm1
      integer :: lastK_left, lastK_right
      real(wp) :: lastP_left, lastP_right
      real(wp) :: dRho, dRhoTop, dRhoBot, hL, hR
      logical :: searching_left_column, searching_right_column, reached_bottom

      ns = 2*nk + 2

      kr = 1
      kl = 1
      lastP_right = 0.0_wp
      lastP_left = 0.0_wp
      lastK_right = 1
      lastK_left = 1
      reached_bottom = .false.
      searching_left_column = .false.
      searching_right_column = .false.

      do k_surface = 1, ns
         klm1 = max(kl - 1, 1)
         krm1 = max(kr - 1, 1)

         ! Cross-column dR/dT, dR/dS-weighted secant density difference:
         ! rho(kr) - rho(kl) (NOT a raw density difference).
         dRho = 0.5_wp*((dRdTr(1, kr) + dRdTl(1, kl))*(Tr(1, kr) - Tl(1, kl)) &
                        + (dRdSr(1, kr) + dRdSl(1, kl))*(Sr(1, kr) - Sl(1, kl)))

         if (.not. reached_bottom) then
            if (dRho < 0.0_wp) then
               searching_left_column = .true.
               searching_right_column = .false.
            else if (dRho > 0.0_wp) then
               searching_right_column = .true.
               searching_left_column = .false.
            else  ! dRho == 0: tie-break
               if (kl + kr == 2) then  ! still at surface
                  searching_left_column = .true.
                  searching_right_column = .false.
               else  ! not the surface — change direction
                  searching_left_column = .not. searching_left_column
                  searching_right_column = .not. searching_right_column
               end if
            end if
         end if

         if (searching_left_column) then
            ! rho(kl-1) - rho(kr) (should be negative)
            dRhoTop = 0.5_wp*((dRdTl(1, klm1) + dRdTr(1, kr))*(Tl(1, klm1) - Tr(1, kr)) &
                              + (dRdSl(1, klm1) + dRdSr(1, kr))*(Sl(1, klm1) - Sr(1, kr)))
            ! rho(kl) - rho(kr) (will be positive)
            dRhoBot = 0.5_wp*((dRdTl(1, klm1 + 1) + dRdTr(1, kr))*(Tl(1, klm1 + 1) - Tr(1, kr)) &
                              + (dRdSl(1, klm1 + 1) + dRdSr(1, kr))*(Sl(1, klm1 + 1) - Sr(1, kr)))

            if (dRhoTop > 0.0_wp .or. kr + kl == 2) then
               PoL(1, k_surface) = 0.0_wp
            else if (dRhoTop >= dRhoBot) then  ! unstratified left layer
               PoL(1, k_surface) = 1.0_wp
            else
               PoL(1, k_surface) = redi_interpolate_position(dRhoTop, Pl(1, klm1), dRhoBot, Pl(1, klm1 + 1))
            end if
            if (PoL(1, k_surface) >= 1.0_wp .and. klm1 < nk) then  ! carry to next layer
               klm1 = klm1 + 1
               PoL(1, k_surface) = PoL(1, k_surface) - 1.0_wp
            end if
            ! Monotonic-position backstop
            if (real(klm1 - lastK_left, wp) + (PoL(1, k_surface) - lastP_left) < 0.0_wp) then
               PoL(1, k_surface) = lastP_left
               klm1 = lastK_left
            end if
            KoL(1, k_surface) = klm1
            if (kr <= nk) then
               PoR(1, k_surface) = 0.0_wp
               KoR(1, k_surface) = kr
            else
               PoR(1, k_surface) = 1.0_wp
               KoR(1, k_surface) = nk
            end if
            if (kr <= nk) then
               kr = kr + 1
            else  ! column exhausted: direction flip
               reached_bottom = .true.
               searching_right_column = .true.
               searching_left_column = .false.
            end if
         else if (searching_right_column) then
            ! rho(kr-1) - rho(kl) (should be negative)
            dRhoTop = 0.5_wp*((dRdTr(1, krm1) + dRdTl(1, kl))*(Tr(1, krm1) - Tl(1, kl)) &
                              + (dRdSr(1, krm1) + dRdSl(1, kl))*(Sr(1, krm1) - Sl(1, kl)))
            ! rho(kr) - rho(kl) (will be positive)
            dRhoBot = 0.5_wp*((dRdTr(1, krm1 + 1) + dRdTl(1, kl))*(Tr(1, krm1 + 1) - Tl(1, kl)) &
                              + (dRdSr(1, krm1 + 1) + dRdSl(1, kl))*(Sr(1, krm1 + 1) - Sl(1, kl)))

            if (dRhoTop >= 0.0_wp .or. kr + kl == 2) then
               PoR(1, k_surface) = 0.0_wp
            else if (dRhoTop >= dRhoBot) then  ! unstratified right layer
               PoR(1, k_surface) = 1.0_wp
            else
               PoR(1, k_surface) = redi_interpolate_position(dRhoTop, Pr(1, krm1), dRhoBot, Pr(1, krm1 + 1))
            end if
            if (PoR(1, k_surface) >= 1.0_wp .and. krm1 < nk) then  ! carry to next layer
               krm1 = krm1 + 1
               PoR(1, k_surface) = PoR(1, k_surface) - 1.0_wp
            end if
            ! Monotonic-position backstop
            if (real(krm1 - lastK_right, wp) + (PoR(1, k_surface) - lastP_right) < 0.0_wp) then
               PoR(1, k_surface) = lastP_right
               krm1 = lastK_right
            end if
            KoR(1, k_surface) = krm1
            if (kl <= nk) then
               PoL(1, k_surface) = 0.0_wp
               KoL(1, k_surface) = kl
            else
               PoL(1, k_surface) = 1.0_wp
               KoL(1, k_surface) = nk
            end if
            if (kl <= nk) then
               kl = kl + 1
            else  ! column exhausted: direction flip
               reached_bottom = .true.
               searching_right_column = .false.
               searching_left_column = .true.
            end if
         end if

         lastK_left = KoL(1, k_surface)
         lastP_left = PoL(1, k_surface)
         lastK_right = KoR(1, k_surface)
         lastP_right = PoR(1, k_surface)

         ! Effective thickness between consecutive neutral surfaces (harmonic
         ! mean of the left/right pressure thicknesses; outcrops => hEff=0).
         if (k_surface > 1) then
            hL = redi_absolute_position(ld, nk, Pl, KoL(1, k_surface), PoL(1, k_surface)) &
                 - redi_absolute_position(ld, nk, Pl, KoL(1, k_surface - 1), PoL(1, k_surface - 1))
            hR = redi_absolute_position(ld, nk, Pr, KoR(1, k_surface), PoR(1, k_surface)) &
                 - redi_absolute_position(ld, nk, Pr, KoR(1, k_surface - 1), PoR(1, k_surface - 1))
            if (hL + hR > 0.0_wp) then
               hEff(1, k_surface - 1) = 2.0_wp*hL*hR/(hL + hR)
            else
               hEff(1, k_surface - 1) = 0.0_wp
            end if
         end if
      end do
   end subroutine redi_neutral_positions_continuous_l

   subroutine ocean_redi_init(this, grid, nz_ml, enable_speed)
      !! Allocate the Phase-A coefficient arrays.  Always allocates
      !! (configure runs after init); off-state footprint is the six
      !! face-shaped (nsurf) coefficient arrays.  Plain host allocation
      !! (no `do concurrent` before enter_data).
      class(ocean_redi_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      integer, intent(in), optional :: nz_ml
      logical, intent(in), optional :: enable_speed
         !! Allocate the fast-path workspace (column reconstructions + per-face fluxes;
         !! open and closed faces).  Default .false. => the double-visit flux kernel, no extra memory.
      integer :: nx, ny, nz, ns, nb

      nx = grid%nx_total
      ny = grid%ny_total
      nz = 1
      if (present(nz_ml)) nz = nz_ml
      if (nz < 1) nz = 1
      this%nx_total = nx
      this%ny_total = ny
      this%nz_ml = nz
      ns = 2*nz + 2
      this%nsurf = ns

      allocate (this%uPoL(nx + 1, ny, ns))
      call alloc_fill(this%uPoL, 0.0_wp)
      allocate (this%uPoR(nx + 1, ny, ns))
      call alloc_fill(this%uPoR, 0.0_wp)
      allocate (this%uKoL(nx + 1, ny, ns))
      call alloc_fill(this%uKoL, 1)
      allocate (this%uKoR(nx + 1, ny, ns))
      call alloc_fill(this%uKoR, 1)
      allocate (this%uhEff(nx + 1, ny, ns - 1))
      call alloc_fill(this%uhEff, 0.0_wp)
      allocate (this%vPoL(nx, ny + 1, ns))
      call alloc_fill(this%vPoL, 0.0_wp)
      allocate (this%vPoR(nx, ny + 1, ns))
      call alloc_fill(this%vPoR, 0.0_wp)
      allocate (this%vKoL(nx, ny + 1, ns))
      call alloc_fill(this%vKoL, 1)
      allocate (this%vKoR(nx, ny + 1, ns))
      call alloc_fill(this%vKoR, 1)
      allocate (this%vhEff(nx, ny + 1, ns - 1))
      call alloc_fill(this%vhEff, 0.0_wp)
      allocate (this%uKb(nx + 1, ny))
      call alloc_fill(this%uKb, 1)
      allocate (this%uKt(nx + 1, ny))
      call alloc_fill(this%uKt, nz)
      allocate (this%vKb(nx, ny + 1))
      call alloc_fill(this%vKb, 1)
      allocate (this%vKt(nx, ny + 1))
      call alloc_fill(this%vKt, nz)
      allocate (this%khtr_u(nx + 1, ny))
      call alloc_fill(this%khtr_u, 0.0_wp)
      allocate (this%khtr_v(nx, ny + 1))
      call alloc_fill(this%khtr_v, 0.0_wp)
      this%fast_path = .false.
      if (present(enable_speed)) this%fast_path = enable_speed
      ! Tracer FIRST in the fast-path workspace: the kernels' lanes run tracer-fastest, so this
      ! keeps them coalesced.  Both paths' scratch lives in the shared field pool.
      nb = max(1, this%tracer_batch)
      this%fp_nb = nb
      call field_pool_reserve(redi_fp_real(this), 0_int64)
      ! Column workspace: enough workers for the largest kernel (the faces of
      ! one direction or the cells), capped; each kernel balances its own count
      ! within it (`redi_kernel_nwork`).  No compile-time bound on `nz`.
      this%nwork = min(REDI_NWORK_CAP, max(nx + 1, nx)*max(ny + 1, ny))
      this%nwork = ((this%nwork + WS_LANES - 1)/WS_LANES)*WS_LANES
      this%ws_nzw = nz + 1
      this%ws_nblk = this%nwork/WS_LANES + 1
      call column_pool_reserve(redi_ws_real(this), redi_ws_int(this))
      this%is_init = .true.
   end subroutine ocean_redi_init

   subroutine ocean_redi_destroy(this)
      class(ocean_redi_t), intent(inout) :: this
      this%is_init = .false.
      if (allocated(this%uPoL)) deallocate (this%uPoL)
      if (allocated(this%uPoR)) deallocate (this%uPoR)
      if (allocated(this%uKoL)) deallocate (this%uKoL)
      if (allocated(this%uKoR)) deallocate (this%uKoR)
      if (allocated(this%uhEff)) deallocate (this%uhEff)
      if (allocated(this%vPoL)) deallocate (this%vPoL)
      if (allocated(this%vPoR)) deallocate (this%vPoR)
      if (allocated(this%vKoL)) deallocate (this%vKoL)
      if (allocated(this%vKoR)) deallocate (this%vKoR)
      if (allocated(this%vhEff)) deallocate (this%vhEff)
      if (allocated(this%uKb)) deallocate (this%uKb)
      if (allocated(this%uKt)) deallocate (this%uKt)
      if (allocated(this%vKb)) deallocate (this%vKb)
      if (allocated(this%vKt)) deallocate (this%vKt)
      if (allocated(this%khtr_u)) deallocate (this%khtr_u)
      if (allocated(this%khtr_v)) deallocate (this%khtr_v)
      this%nwork = 0
      this%ws_nzw = 0
      this%ws_nblk = 0
      this%nx_total = 0
      this%ny_total = 0
      this%nz_ml = 0
      this%nsurf = 0
   end subroutine ocean_redi_destroy

   subroutine ocean_redi_enter_data(this)
      ! Poly TBP delegating to a `type(...)`-arg `_impl` (AMD-crash rule).
      class(ocean_redi_t), intent(inout) :: this
      select type (this)
      type is (ocean_redi_t)
         call ocean_redi_enter_data_impl(this)
      end select
   end subroutine ocean_redi_enter_data

   subroutine ocean_redi_enter_data_impl(this)
      type(ocean_redi_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc enter data create(this%uPoL, this%uPoR, this%uKoL, this%uKoR, this%uhEff)
      !$acc enter data create(this%vPoL, this%vPoR, this%vKoL, this%vKoR, this%vhEff)
      !$acc enter data create(this%uKb, this%uKt, this%vKb, this%vKt)
      !$acc enter data create(this%khtr_u, this%khtr_v)
      ! Device-side fill (rdb_lazy_fill): the host twins stay untouched.
      call device_fill(this%uPoL, 0.0_wp)
      call device_fill(this%uPoR, 0.0_wp)
      call device_fill(this%uKoL, 1)
      call device_fill(this%uKoR, 1)
      call device_fill(this%uhEff, 0.0_wp)
      call device_fill(this%vPoL, 0.0_wp)
      call device_fill(this%vPoR, 0.0_wp)
      call device_fill(this%vKoL, 1)
      call device_fill(this%vKoR, 1)
      call device_fill(this%vhEff, 0.0_wp)
      call device_fill(this%uKb, 1)
      call device_fill(this%uKt, this%nz_ml)
      call device_fill(this%vKb, 1)
      call device_fill(this%vKt, this%nz_ml)
      call device_fill(this%khtr_u, 0.0_wp)
      call device_fill(this%khtr_v, 0.0_wp)
   end subroutine ocean_redi_enter_data_impl

   subroutine ocean_redi_exit_data(this)
      class(ocean_redi_t), intent(inout) :: this
      select type (this)
      type is (ocean_redi_t)
         call ocean_redi_exit_data_impl(this)
      end select
   end subroutine ocean_redi_exit_data

   subroutine ocean_redi_exit_data_impl(this)
      type(ocean_redi_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$acc exit data delete(this%khtr_u, this%khtr_v)
      !$acc exit data delete(this%uKb, this%uKt, this%vKb, this%vKt)
      !$acc exit data delete(this%vPoL, this%vPoR, this%vKoL, this%vKoR, this%vhEff)
      !$acc exit data delete(this%uPoL, this%uPoR, this%uKoL, this%uKoR, this%uhEff)
   end subroutine ocean_redi_exit_data_impl

   ! =====================================================================
   ! Phase A — calc_coeffs (tracer-independent).  Per face, build the two
   ! adjacent columns' TOP-DOWN interface T/S/P + dR/dT, dR/dS, run the
   ! continuous sweep, store PoL/PoR/KoL/KoR/hEff.
   ! =====================================================================

   subroutine redi_calc_coeffs(grid, metrics, eos, this, ms)
      !! Public entry: fill the Phase-A coefficient arrays.  No-op if
      !! absent / uninitialised / disabled.  Run once per outer step at
      !! THERMO cadence (a slow, tracer-independent geometry).  Outer-shim:
      !! dereference the tracer-registry c arrays on the host, pass the
      !! flat top-level allocatables to the flat-impl kernels.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(eos_t), intent(in) :: eos
      type(ocean_redi_t), intent(inout) :: this
      type(multilayer_state_t), intent(in) :: ms
      integer :: nx, ny, nz

      if (.not. this%is_init) return
      if (.not. this%enable) return
      if (ms%idx_temperature <= 0 .or. ms%idx_salinity <= 0) return
      if (.not. allocated(ms%h_layer)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      if (this%nz_ml /= nz) return

      ! z-level closed faces: refresh every face's open window first, in a SEPARATE host-gated
      ! pass, so the coefficient kernels below never name `open_u`/`open_v` (with the knob off those
      ! are `(1,1,1)` placeholders, and NVHPC present-checks an array a kernel indexes over the
      ! kernel's LOOP range whether or not the branch is taken: "partially present" under
      ! `mem:separate`).  Knob off => not called, the windows keep their `1..nz` init value.
      ! (`redi_calc_coeffs` launches no `do concurrent`, so the escaping-array cost of a gated call
      ! has nothing here to pessimise.)
      if (metrics%use_closed_faces) then
         call redi_open_windows_x(nx, ny, nz, ms%h_layer, metrics%open_u, &
                                  this%uKb, this%uKt)
         call redi_open_windows_y(nx, ny, nz, ms%h_layer, metrics%open_v, &
                                  this%vKb, this%vKt)
      end if
      call column_pool_ensure(redi_ws_real(this), redi_ws_int(this))
      call redi_calc_coeffs_dir(1, nx, ny, nz, this%nsurf, nx + 1, ny, eos, &
                                ms%h_layer, &
                                ms%tracers(ms%idx_temperature)%c, &
                                ms%tracers(ms%idx_salinity)%c, &
                                metrics%wet_u, this%uKb, this%uKt, &
                                this%uPoL, this%uPoR, this%uKoL, this%uKoR, this%uhEff, &
                                redi_kernel_nwork(this%nwork, (nx - 1)*ny), &
                                this%ws_nzw, this%ws_nblk, col_pool, &
                                col_pool(redi_ws_wss_offset(this)), col_ipool)
      call column_pool_ensure(redi_ws_real(this), redi_ws_int(this))
      call redi_calc_coeffs_dir(2, nx, ny, nz, this%nsurf, nx, ny + 1, eos, &
                                ms%h_layer, &
                                ms%tracers(ms%idx_temperature)%c, &
                                ms%tracers(ms%idx_salinity)%c, &
                                metrics%wet_v, this%vKb, this%vKt, &
                                this%vPoL, this%vPoR, this%vKoL, this%vKoR, this%vhEff, &
                                redi_kernel_nwork(this%nwork, nx*(ny - 1)), &
                                this%ws_nzw, this%ws_nblk, col_pool, &
                                col_pool(redi_ws_wss_offset(this)), col_ipool)
   end subroutine redi_calc_coeffs

   pure function redi_ws_real(this) result(n)
      !! Real elements of the column workspace: `ws` then `wss`, back to back in `col_pool`.
      type(ocean_redi_t), intent(in) :: this
      integer(int64) :: n
      n = int(WS_LANES, int64)*(REDI_NSLOT + 2*REDI_NSSLOT)*this%ws_nzw*this%ws_nblk
   end function redi_ws_real

   pure function redi_ws_wss_offset(this) result(n)
      !! Index in `col_pool` of the first element of `wss` (just past `ws`).
      type(ocean_redi_t), intent(in) :: this
      integer(int64) :: n
      n = int(WS_LANES, int64)*REDI_NSLOT*this%ws_nzw*this%ws_nblk + 1
   end function redi_ws_wss_offset

   pure function redi_ws_int(this) result(n)
      !! Integer elements of the column workspace (`iws`, in `col_ipool`).
      type(ocean_redi_t), intent(in) :: this
      integer(int64) :: n
      n = int(WS_LANES, int64)*REDI_NISLOT*2*this%ws_nzw*this%ws_nblk
   end function redi_ws_int

   pure function redi_fp_real(this) result(n)
      !! Real elements of the call scratch in the shared field pool: the fast-path workspace
      !! (`redi_fp_offsets`), or `tr_snap(nx,ny,nz)` on the double-visit path.
      type(ocean_redi_t), intent(in) :: this
      integer(int64) :: n
      integer(int64) :: o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap
      call redi_fp_offsets(this, o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap, n)
   end function redi_fp_real

   pure subroutine redi_fp_offsets(this, o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap, ntot)
      !! First element in `fld_pool` of each call-scratch field, back to back.  Fast path:
      !! `rc_tl(nb,nx,ny,nz)`, `rc_ti(nb,nx,ny,nz+1)`, `rc_al`, `rc_ar`, `trs` (all `(nb,nx,ny,nz)`),
      !! `flx_u(nb,nx+1,ny,ns-1)`, `flx_v(nb,nx,ny+1,ns-1)`.  Double-visit path: `tr_snap(nx,ny,nz)`
      !! at 1 (the fast-path offsets are then unused).  `ntot`: elements in all.
      type(ocean_redi_t), intent(in) :: this
      integer(int64), intent(out) :: o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap
      integer(int64), intent(out), optional :: ntot
      integer(int64) :: nb, nx, ny, nz, ns, n3, nti, nfu, nfv, n
      nb = this%fp_nb
      nx = this%nx_total
      ny = this%ny_total
      nz = this%nz_ml
      ns = this%nsurf
      n3 = nb*nx*ny*nz
      nti = nb*nx*ny*(nz + 1)
      nfu = nb*(nx + 1)*ny*(ns - 1)
      nfv = nb*nx*(ny + 1)*(ns - 1)
      o_tl = 1
      o_ti = o_tl + n3
      o_al = o_ti + nti
      o_ar = o_al + n3
      o_trs = o_ar + n3
      o_fu = o_trs + n3
      o_fv = o_fu + nfu
      o_snap = 1
      if (this%fast_path) then
         n = o_fv + nfv - 1
      else
         n = nx*ny*nz
      end if
      if (present(ntot)) ntot = n
   end subroutine redi_fp_offsets

   pure function redi_kernel_nwork(nwork_ws, ncol) result(nwork)
      !! Workers of one Redi kernel over `ncol` faces or cells: the
      !! `ws_balanced_nwork` split (whole waves, no idle tail) within the
      !! `nwork_ws` the workspace holds.
      integer, intent(in) :: nwork_ws, ncol
      integer :: nwork
      nwork = max(1, min(nwork_ws, ws_balanced_nwork(ncol, REDI_NWORK_CAP)))
   end function redi_kernel_nwork

   pure subroutine redi_ws_check(nz, nwork, nzw, nblk)
      !! Fail loud on a column workspace that cannot hold `nwork` workers of an
      !! `nz`-layer column (its regions of `col_pool` / `col_ipool`).
      integer, intent(in) :: nz, nwork, nzw, nblk
      if (nz + 1 > nzw) error stop "rdb_ocean_redi: workspace shorter than nz + 1"
      if (nwork < 1 .or. nwork > WS_LANES*(nblk - 1)) then
         error stop "rdb_ocean_redi: nwork out of range for the workspace"
      end if
   end subroutine redi_ws_check

   pure logical function redi_face_ok(open_k, h_a, h_b) result(ok)
      !$acc routine seq
      !! One face-layer of an OPEN WINDOW (module header): open at the face and
      !! live on both sides (`rdb_vl_is_live`).
      real(wp), intent(in) :: open_k    !! 0/1 face open mask of the layer
      real(wp), intent(in) :: h_a, h_b  !! the layer's thickness in the two cells
      ok = open_k > 0.5_wp .and. rdb_vl_is_live(h_a) .and. rdb_vl_is_live(h_b)
   end function redi_face_ok

   pure subroutine redi_open_windows_x(nx, ny, nz, h_layer, open_u, uKb, uKt)
      !! Fill every interior u-face's OPEN WINDOW (`[vcoord]
      !! zfixed_closed_faces`; module header): `kt` the topmost layer that is
      !! open and live on both sides (`redi_face_ok`), `kb..kt` the contiguous
      !! run of such layers counted down from it.  No such layer ⇒ `kb = 1`,
      !! `kt = 0` (an empty window, `kt < kb`).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: open_u(nx + 1, ny, nz)
         !! Per-layer 0/1 u-face open mask (`metrics%open_u`, full size).
      integer, intent(inout) :: uKb(nx + 1, ny), uKt(nx + 1, ny)
      integer :: i, j, k, kb, kt

      do concurrent(j=1:ny, i=2:nx) local(k, kb, kt)
         kt = 0
         !$acc loop seq
         do k = nz, 1, -1
            if (redi_face_ok(open_u(i, j, k), h_layer(i - 1, j, k), h_layer(i, j, k))) then
               kt = k
               exit
            end if
         end do
         kb = 1
         if (kt > 0) then
            kb = kt
            !$acc loop seq
            do k = kt - 1, 1, -1
               if (.not. redi_face_ok(open_u(i, j, k), h_layer(i - 1, j, k), h_layer(i, j, k))) exit
               kb = k
            end do
         end if
         uKb(i, j) = kb
         uKt(i, j) = kt
      end do
   end subroutine redi_open_windows_x

   pure subroutine redi_open_windows_y(nx, ny, nz, h_layer, open_v, vKb, vKt)
      !! v-face twin of `redi_open_windows_x` (south `j-1`, north `j`).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: open_v(nx, ny + 1, nz)
         !! Per-layer 0/1 v-face open mask (`metrics%open_v`, full size).
      integer, intent(inout) :: vKb(nx, ny + 1), vKt(nx, ny + 1)
      integer :: i, j, k, kb, kt

      do concurrent(j=2:ny, i=1:nx) local(k, kb, kt)
         kt = 0
         !$acc loop seq
         do k = nz, 1, -1
            if (redi_face_ok(open_v(i, j, k), h_layer(i, j - 1, k), h_layer(i, j, k))) then
               kt = k
               exit
            end if
         end do
         kb = 1
         if (kt > 0) then
            kb = kt
            !$acc loop seq
            do k = kt - 1, 1, -1
               if (.not. redi_face_ok(open_v(i, j, k), h_layer(i, j - 1, k), h_layer(i, j, k))) exit
               kb = k
            end do
         end if
         vKb(i, j) = kb
         vKt(i, j) = kt
      end do
   end subroutine redi_open_windows_y

   pure subroutine redi_build_column_l(ld, nz, kb, kt, h_col, thtr_col, shtr_col, eos, &
                                       Pint, Tint, Sint, dRdT, dRdS, htd, ttd, std, cT, cS, diff)
      !! Build one column's TOP-DOWN interface P/T/S + density derivs from the
      !! BOTTOM-UP native column, restricted to the face's open window
      !! `kb..kt` (`nk = kt-kb+1` layers; the whole column `1..nz` off the
      !! z-level closed-face path).  Layer T/S = the stored
      !! concentration on a live layer, the donor's on a vanished one
      !! (`rdb_vl_column_conc_l`); interface
      !! T/S = PPM edge reconstruction on the flipped window; interface P =
      !! surface-relative hydrostatic, seeded with the column ABOVE the
      !! window (fillers under an ice draft; nothing — exactly 0 — when
      !! `kt = nz`); dR/dT, dR/dS = -rho² dSV/dX at each interface.  Only
      !! the first `nk+1` entries of the outputs are written.  Every array is
      !! one column of a lane-strided workspace (`ld = WS_LANES`).
      !$acc routine seq
      integer, intent(in) :: ld
      integer, intent(in) :: nz
      integer, intent(in) :: kb, kt
         !! Native (bottom-up) open window, `1 <= kb <= kt <= nz`.
      real(wp), intent(in) :: h_col(ld, nz), thtr_col(ld, nz), shtr_col(ld, nz)
      type(eos_t), intent(in) :: eos
      real(wp), intent(out) :: Pint(ld, nz + 1), Tint(ld, nz + 1), Sint(ld, nz + 1)
      real(wp), intent(out) :: dRdT(ld, nz + 1), dRdS(ld, nz + 1)
      real(wp), intent(out) :: htd(ld, nz), ttd(ld, nz), std(ld, nz)
         !! Scratch: the flipped window's h, T, S.
      real(wp), intent(out) :: cT(ld, nz), cS(ld, nz)
         !! Scratch: the donor-substituted native T, S.
      real(wp), intent(out) :: diff(ld, nz)
         !! Scratch of the PPM edge reconstruction.
      real(wp) :: rho_i, dsv_dt, dsv_ds
      integer :: k, kf, nk

      nk = kt - kb + 1
      ! Layer T/S from the FULL native column (`rdb_vl_column_conc_l`): a vanished layer reads its
      ! donor's concentration, so a layer taken to (or below) zero cannot put a stale or extreme T/S
      ! into the face on an OPEN z-like step (window = whole column, fillers paired).
      call rdb_vl_column_conc_l(ld, nz, h_col, thtr_col, cT)
      call rdb_vl_column_conc_l(ld, nz, h_col, shtr_col, cS)
      ! Flip the native bottom-up window -> top-down layer arrays.  Native
      ! layer k maps to top-down layer (kt+1-k).
      do k = kb, kt
         kf = kt + 1 - k
         htd(1, kf) = h_col(1, k)
         ttd(1, kf) = cT(1, k)
         std(1, kf) = cS(1, k)
      end do

      ! PPM interface edge values (top-down) for T and S.
      call redi_interface_scalar_l(ld, nk, htd, ttd, Tint, diff, REDI_H_NEGLECT)
      call redi_interface_scalar_l(ld, nk, htd, std, Sint, diff, REDI_H_NEGLECT)

      ! Top-down interface pressure: K=1 the window top — the surface (p=0)
      ! unless layers sit above the window — accumulate g*rho0*h downward.
      ! rho0 from the EOS reference.
      Pint(1, 1) = 0.0_wp
      do k = nz, kt + 1, -1
         Pint(1, 1) = Pint(1, 1) + GRAVITY*eos%rho0*h_col(1, k)
      end do
      do k = 1, nk
         Pint(1, k + 1) = Pint(1, k) + GRAVITY*eos%rho0*htd(1, k)
      end do

      ! Interface density derivs (locally referenced at the interface P).
      do k = 1, nk + 1
         call eos_density_specvol_derivs(eos, Tint(1, k), Sint(1, k), Pint(1, k), rho_i, dsv_dt, dsv_ds)
         dRdT(1, k) = -(rho_i*rho_i)*dsv_dt
         dRdS(1, k) = -(rho_i*rho_i)*dsv_ds
      end do
   end subroutine redi_build_column_l

   pure subroutine redi_face_sweep_l(ld, ldr, ldk, nz, ns, kb, kt, eos, Pl, Tli, Sli, dRdTl, dRdSl, &
                                     Pr, Tri, Sri, dRdTr, dRdSr, PoLo, PoRo, KoLo, KoRo, hEffo)
      !! The per-face Phase-A sweep: run the continuous sweep on the open window's `nk = kt-kb+1`
      !! layers (both columns built by `redi_build_column_l`) and leave PoL/PoR/KoL/KoR/hEff in the
      !! FULL top-down frame (`Ko + nz - kt`).  The k-flip is confined to the Phase-B scatter.  A
      !! short window (`nk < nz`) leaves `2*(nz-nk)` trailing surfaces as inert padding: the last
      !! surface repeated and `hEff = 0`, which Phase B skips.
      !$acc routine seq
      integer, intent(in) :: ld
         !! Column stride of the interface arrays.
      integer, intent(in) :: ldr, ldk
         !! Column strides of the real / integer outputs.
      integer, intent(in) :: nz, ns
      integer, intent(in) :: kb, kt
         !! Native (bottom-up) open window, `1 <= kb <= kt <= nz`.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: Pl(ld, nz + 1), Tli(ld, nz + 1), Sli(ld, nz + 1)
      real(wp), intent(in) :: dRdTl(ld, nz + 1), dRdSl(ld, nz + 1)
      real(wp), intent(in) :: Pr(ld, nz + 1), Tri(ld, nz + 1), Sri(ld, nz + 1)
      real(wp), intent(in) :: dRdTr(ld, nz + 1), dRdSr(ld, nz + 1)
      real(wp), intent(out) :: PoLo(ldr, ns), PoRo(ldr, ns), hEffo(ldr, ns - 1)
      integer, intent(out) :: KoLo(ldk, ns), KoRo(ldk, ns)
      real(wp) :: pa_to_h
      integer :: ks, nk, nsw, koff

      nk = kt - kb + 1
      nsw = 2*nk + 2
      koff = nz - kt
      call redi_neutral_positions_continuous_l(ld, ldr, ldk, nk, Pl, Tli, Sli, dRdTl, dRdSl, &
                                               Pr, Tri, Sri, dRdTr, dRdSr, &
                                               PoLo, PoRo, KoLo, KoRo, hEffo)
      ! The continuous sweep computes hEff from interface-PRESSURE differences (Pa, the position
      ! coordinate being g*rho0*h), but the flux divergence and Coef consume hEff in THICKNESS units
      ! (m): divide by H_to_pa = g*rho0 (MOM6 neutral_diffusion `uhEff /= H_to_pa`).
      pa_to_h = 1.0_wp/(GRAVITY*eos%rho0)
      do ks = 1, nsw - 1
         hEffo(1, ks) = hEffo(1, ks)*pa_to_h
      end do
      ! Window frame -> full top-down frame (`koff = 0` off the closed-face
      ! path), then the inert padding of a short window.
      if (koff /= 0) then
         do ks = 1, nsw
            KoLo(1, ks) = KoLo(1, ks) + koff
            KoRo(1, ks) = KoRo(1, ks) + koff
         end do
      end if
      do ks = nsw + 1, ns
         PoLo(1, ks) = PoLo(1, nsw)
         PoRo(1, ks) = PoRo(1, nsw)
         KoLo(1, ks) = KoLo(1, nsw)
         KoRo(1, ks) = KoRo(1, nsw)
         hEffo(1, ks - 1) = 0.0_wp
      end do
   end subroutine redi_face_sweep_l

   pure subroutine redi_face_store_l(ldr, ldk, ns, nfx, nfy, a, b, PoLc, PoRc, KoLc, KoRc, hEc, &
                                     PoL, PoR, KoL, KoR, hEff)
      !! Copy one face's sweep output from its workspace lane to the face
      !! arrays at `(a, b)`.
      !$acc routine seq
      integer, intent(in) :: ldr, ldk
         !! Column strides of the real / integer lane arrays.
      integer, intent(in) :: ns, nfx, nfy, a, b
      real(wp), intent(in) :: PoLc(ldr, ns), PoRc(ldr, ns), hEc(ldr, ns - 1)
      integer, intent(in) :: KoLc(ldk, ns), KoRc(ldk, ns)
      real(wp), intent(inout) :: PoL(nfx, nfy, ns), PoR(nfx, nfy, ns), hEff(nfx, nfy, ns - 1)
      integer, intent(inout) :: KoL(nfx, nfy, ns), KoR(nfx, nfy, ns)
      integer :: s

      do s = 1, ns
         PoL(a, b, s) = PoLc(1, s)
         PoR(a, b, s) = PoRc(1, s)
         KoL(a, b, s) = KoLc(1, s)
         KoR(a, b, s) = KoRc(1, s)
      end do
      do s = 1, ns - 1
         hEff(a, b, s) = hEc(1, s)
      end do
   end subroutine redi_face_store_l

   pure subroutine redi_calc_coeffs_dir(dir, nx, ny, nz, ns, nfx, nfy, eos, h_layer, &
                                        t_htr, s_htr, wet, Kb, Kt, &
                                        PoL, PoR, KoL, KoR, hEff, nwork, nzw, nblk, ws, wss, iws)
      !! Flat-impl Phase-A kernel over the interior faces of one direction:
      !! `dir = 1` the u-faces `i = 2..nx` (west column `i-1`, east `i`),
      !! `dir = 2` the v-faces `j = 2..ny` (south `j-1`, north `j`).  `nwork`
      !! workers stride over the faces; each builds the two columns, runs the
      !! 2*nz+2 sweep serially and stores PoL/PoR/KoL/KoR/hEff, its column
      !! scratch in its lane of `ws`/`iws`.  Wall and land faces leave the
      !! inert (zero/identity) coefficients.  The sweep runs on each face's open
      !! window `Kb..Kt` (`1..nz` off the z-level closed-face path; module
      !! header); a face with no open layer (`Kt < Kb`) is inert.
      integer, intent(in) :: dir
      integer, intent(in) :: nx, ny, nz, ns
      integer, intent(in) :: nfx, nfy
         !! Face-array extents: `(nx + 1, ny)` for `dir = 1`, `(nx, ny + 1)` for `dir = 2`.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: t_htr(nx, ny, nz)
      real(wp), intent(in) :: s_htr(nx, ny, nz)
      real(wp), intent(in) :: wet(nfx, nfy)
      integer, intent(in) :: Kb(nfx, nfy), Kt(nfx, nfy)
         !! Per-face open window (native layers).
      real(wp), intent(inout) :: PoL(nfx, nfy, ns)
      real(wp), intent(inout) :: PoR(nfx, nfy, ns)
      integer, intent(inout) :: KoL(nfx, nfy, ns)
      integer, intent(inout) :: KoR(nfx, nfy, ns)
      real(wp), intent(inout) :: hEff(nfx, nfy, ns - 1)
      integer, intent(in) :: nwork
         !! Workers (`redi_kernel_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`size(ws, 3)`, `size(ws, 4)`).
      real(wp), intent(inout) :: ws(WS_LANES, REDI_NSLOT, nzw, nblk)
      real(wp), intent(inout) :: wss(WS_LANES, REDI_NSSLOT, 2*nzw, nblk)
      integer, intent(inout) :: iws(WS_LANES, REDI_NISLOT, 2*nzw, nblk)
      integer :: w, lane, blk, f, nfi

      call redi_ws_check(nz, nwork, nzw, nblk)
      if (dir == 1) then
         if (nfx /= nx + 1 .or. nfy /= ny) error stop "redi_calc_coeffs_dir: u-face extents"
         nfi = (nx - 1)*ny
      else if (dir == 2) then
         if (nfx /= nx .or. nfy /= ny + 1) error stop "redi_calc_coeffs_dir: v-face extents"
         nfi = nx*(ny - 1)
      else
         error stop "redi_calc_coeffs_dir: dir must be 1 or 2"
      end if
      !$acc data present(ws, wss, iws)
      do concurrent(w=1:nwork) local(lane, blk, f)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do f = w, nfi, nwork
            call redi_coeff_face(dir, f, nx, ny, nz, ns, nfx, nfy, eos, h_layer, t_htr, s_htr, &
                                 wet, Kb, Kt, PoL, PoR, KoL, KoR, hEff, &
                                 nzw, ws(lane, 1, 1, blk), wss(lane, 1, 1, blk), iws(lane, 1, 1, blk))
         end do
      end do
      !$acc end data
   end subroutine redi_calc_coeffs_dir

   pure subroutine redi_coeff_face(dir, f, nx, ny, nz, ns, nfx, nfy, eos, h_layer, t_htr, s_htr, &
                                   wet, Kb, Kt, PoL, PoR, KoL, KoR, hEff, nzw, wsl, wssl, iwsl)
      !$acc routine seq
      !! Interior face `f` of `redi_calc_coeffs_dir`: reset its coefficients to
      !! the inert values, then (wet, non-empty window) gather the two native
      !! columns, build them, sweep and store.  `wsl`/`wssl`/`iwsl` are the
      !! worker's lane of the workspaces (`ws(lane, 1, 1, blk)`, ...), indexed
      !! `(1, slot, k)`.
      integer, intent(in) :: dir, f
      integer, intent(in) :: nx, ny, nz, ns, nfx, nfy
      type(eos_t), intent(in) :: eos
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: t_htr(nx, ny, nz)
      real(wp), intent(in) :: s_htr(nx, ny, nz)
      real(wp), intent(in) :: wet(nfx, nfy)
      integer, intent(in) :: Kb(nfx, nfy), Kt(nfx, nfy)
      real(wp), intent(inout) :: PoL(nfx, nfy, ns)
      real(wp), intent(inout) :: PoR(nfx, nfy, ns)
      integer, intent(inout) :: KoL(nfx, nfy, ns)
      integer, intent(inout) :: KoR(nfx, nfy, ns)
      real(wp), intent(inout) :: hEff(nfx, nfy, ns - 1)
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(WS_LANES, REDI_NSLOT, nzw)
      real(wp), intent(inout) :: wssl(WS_LANES, REDI_NSSLOT, 2*nzw)
      integer, intent(inout) :: iwsl(WS_LANES, REDI_NISLOT, 2*nzw)
      integer :: a, b, il, jl, k, s, kb_f, kt_f

      ! Face (a, b) sits between the cells (il, jl) (left: west / south) and (a, b).
      if (dir == 1) then
         a = mod(f - 1, nx - 1) + 2
         b = (f - 1)/(nx - 1) + 1
         il = a - 1
         jl = b
      else
         a = mod(f - 1, nx) + 1
         b = (f - 1)/nx + 2
         il = a
         jl = b - 1
      end if
      !$acc loop seq
      do s = 1, ns
         PoL(a, b, s) = 0.0_wp
         PoR(a, b, s) = 0.0_wp
         KoL(a, b, s) = 1
         KoR(a, b, s) = 1
      end do
      !$acc loop seq
      do s = 1, ns - 1
         hEff(a, b, s) = 0.0_wp
      end do
      kb_f = Kb(a, b)
      kt_f = Kt(a, b)
      if (wet(a, b) > 0.0_wp .and. kt_f >= kb_f) then
         !$acc loop seq
         do k = 1, nz
            wsl(1, A_HL, k) = h_layer(il, jl, k)
            wsl(1, A_TL, k) = t_htr(il, jl, k)
            wsl(1, A_SL, k) = s_htr(il, jl, k)
            wsl(1, A_HR, k) = h_layer(a, b, k)
            wsl(1, A_TR, k) = t_htr(a, b, k)
            wsl(1, A_SR, k) = s_htr(a, b, k)
         end do
         call redi_build_column_l(REDI_LD, nz, kb_f, kt_f, wsl(1, A_HL, 1), wsl(1, A_TL, 1), &
                                  wsl(1, A_SL, 1), eos, wsl(1, A_PL, 1), wsl(1, A_TLI, 1), &
                                  wsl(1, A_SLI, 1), wsl(1, A_DTL, 1), wsl(1, A_DSL, 1), &
                                  wsl(1, A_HTD, 1), wsl(1, A_TTD, 1), wsl(1, A_STD, 1), &
                                  wsl(1, A_CT, 1), wsl(1, A_CS, 1), wsl(1, A_DIFF, 1))
         call redi_build_column_l(REDI_LD, nz, kb_f, kt_f, wsl(1, A_HR, 1), wsl(1, A_TR, 1), &
                                  wsl(1, A_SR, 1), eos, wsl(1, A_PR, 1), wsl(1, A_TRI, 1), &
                                  wsl(1, A_SRI, 1), wsl(1, A_DTR, 1), wsl(1, A_DSR, 1), &
                                  wsl(1, A_HTD, 1), wsl(1, A_TTD, 1), wsl(1, A_STD, 1), &
                                  wsl(1, A_CT, 1), wsl(1, A_CS, 1), wsl(1, A_DIFF, 1))
         call redi_face_sweep_l(REDI_LD, REDI_LDS, REDI_LDI, nz, ns, kb_f, kt_f, eos, &
                                wsl(1, A_PL, 1), wsl(1, A_TLI, 1), wsl(1, A_SLI, 1), &
                                wsl(1, A_DTL, 1), wsl(1, A_DSL, 1), &
                                wsl(1, A_PR, 1), wsl(1, A_TRI, 1), wsl(1, A_SRI, 1), &
                                wsl(1, A_DTR, 1), wsl(1, A_DSR, 1), &
                                wssl(1, S_POL, 1), wssl(1, S_POR, 1), &
                                iwsl(1, I_KOL, 1), iwsl(1, I_KOR, 1), wssl(1, S_HEF, 1))
         call redi_face_store_l(REDI_LDS, REDI_LDI, ns, nfx, nfy, a, b, wssl(1, S_POL, 1), wssl(1, S_POR, 1), &
                                iwsl(1, I_KOL, 1), iwsl(1, I_KOR, 1), wssl(1, S_HEF, 1), &
                                PoL, PoR, KoL, KoR, hEff)
      end if
   end subroutine redi_coeff_face

   ! =====================================================================
   ! Phase B — neutral_surface_flux (per tracer).  Reads the Phase-A
   ! coefficients (top-down frame), evaluates the along-neutral tracer
   ! difference via PPM at matched neutral positions, applies the
   ! down-gradient sign guard, scatters the triad flux to native layers (the
   ! single k-flip), and updates the tracer with the divergence.  Slot arrays
   ! are read by scalar index; the column copies the `!$acc routine seq`
   ! helpers work on are lanes of the column workspace (`ws`).
   ! =====================================================================

   pure function redi_signum1(x) result(s)
      !$acc routine seq
      !! signum(1.,x): -1 if x<0, +1 if x>0, 0 if x==0 (MOM6 sign guard).
      real(wp), intent(in) :: x
      real(wp) :: s
      s = sign(1.0_wp, x)
      if (x == 0.0_wp) s = 0.0_wp
   end function redi_signum1

   pure function redi_ppm_ave(xL, xR, aL, aR, aMean) result(av)
      !$acc routine seq
      !! Mean of a PPM parabola between fractional positions xL,xR in [0,1]
      !! (MOM6 `ppm_ave`).  Device-safe: dx<0 / dx>1 FATALs collapse to the
      !! dx==0 branch value (no host I/O on device).
      real(wp), intent(in) :: xL, xR, aL, aR, aMean
      real(wp) :: av
      real(wp) :: dx, xave, a6, a6o3
      dx = xR - xL
      xave = 0.5_wp*(xR + xL)
      a6o3 = 2.0_wp*aMean - (aL + aR)
      a6 = 3.0_wp*a6o3
      if (dx > 0.0_wp .and. dx <= 1.0_wp) then
         av = (aL + xave*((aR - aL) + a6)) - a6o3*(xR*xR + xR*xL + xL*xL)
      else
         av = aL + (aR - aL)*xR + a6*xR*(1.0_wp - xR)
      end if
   end function redi_ppm_ave

   pure subroutine redi_tracer_column_l(ld, kb, kt, h_col, htr_col, Tlay, Tint, aLe, aRe, htd, cc, diff)
      !$acc routine seq
      !! Build one column's TOP-DOWN layer-average tracer `Tlay`, PPM
      !! interface edges `Tint`, and per-layer limited PPM left/right edges
      !! `aLe/aRe` from the bottom-up native (h, c) column, restricted to the
      !! face's open window `kb..kt` (`1..nz` off the z-level closed-face
      !! path) — indexed in the WINDOW top-down frame, `1..nk`,
      !! `nk = kt-kb+1`.  Tlay = the donor-substituted column
      !! (`rdb_vl_column_conc_l`, see `redi_build_column_l`).  Mirrors MOM6
      !! interface_scalar + ppm_left_right_edge_values.  Every array is one
      !! column of a lane-strided workspace (`ld = WS_LANES`).
      integer, intent(in) :: ld
      integer, intent(in) :: kb, kt
         !! Native (bottom-up) open window, `1 <= kb <= kt`.
      real(wp), intent(in) :: h_col(ld, kt), htr_col(ld, kt)
      real(wp), intent(out) :: Tlay(ld, kt - kb + 1), Tint(ld, kt - kb + 2)
      real(wp), intent(out) :: aLe(ld, kt - kb + 1), aRe(ld, kt - kb + 1)
      real(wp), intent(out) :: htd(ld, kt - kb + 1)
         !! Scratch: the flipped window's thicknesses.
      real(wp), intent(out) :: cc(ld, kt)
         !! Scratch: the donor-substituted native column.
      real(wp), intent(out) :: diff(ld, kt - kb + 1)
         !! Scratch of the PPM edge reconstruction.
      real(wp) :: alk, ark, tlk
      integer :: k, kf, nk
      nk = kt - kb + 1
      call rdb_vl_column_conc_l(ld, kt, h_col, htr_col, cc)
      do k = kb, kt
         kf = kt + 1 - k
         htd(1, kf) = h_col(1, k)
         Tlay(1, kf) = cc(1, k)
      end do
      call redi_interface_scalar_l(ld, nk, htd, Tlay, Tint, diff, REDI_H_NEGLECT)
      do k = 1, nk
         alk = Tint(1, k)
         ark = Tint(1, k + 1)
         tlk = Tlay(1, k)
         if (redi_signum1(ark - tlk)*redi_signum1(tlk - alk) <= 0.0_wp) then
            alk = tlk
            ark = tlk
         else if (sign(3.0_wp, ark - alk)*((tlk - alk) + (tlk - ark)) > abs(ark - alk)) then
            alk = tlk + 2.0_wp*(tlk - ark)
         else if (sign(3.0_wp, ark - alk)*((tlk - alk) + (tlk - ark)) < -abs(ark - alk)) then
            ark = tlk + 2.0_wp*(tlk - alk)
         end if
         aLe(1, k) = alk
         aRe(1, k) = ark
      end do
   end subroutine redi_tracer_column_l

   pure function redi_sublayer_dT(ld, nz, klt, klb, krt, krb, &
                                  PoLt, PoLb, PoRt, PoRb, &
                                  TlL, TiL, aLL, aRL, TlR, TiR, aLR, aRR) result(dT)
      !$acc routine seq
      !! Along-neutral tracer difference for one sublayer (MOM6
      !! neutral_surface_flux continuous branch).  TOP-DOWN layer indices
      !! (klt/klb = KoL at the surface/bed bound of the sublayer; krt/krb
      !! mirror) and fractional positions.  Returns dT_layer when the
      !! top/bottom/ave/layer triad is sign-consistent, else 0 (the
      !! down-gradient guard that prevents up-gradient transport).
      integer, intent(in) :: ld
         !! Lane stride of the column arrays (`WS_LANES` from the kernel).
      integer, intent(in) :: nz
         !! Layers of the window the columns were built on.
      integer, intent(in) :: klt, klb, krt, krb
      real(wp), intent(in) :: PoLt, PoLb, PoRt, PoRb
      real(wp), intent(in) :: TlL(ld, nz), TiL(ld, nz + 1), aLL(ld, nz), aRL(ld, nz)
      real(wp), intent(in) :: TlR(ld, nz), TiR(ld, nz + 1), aLR(ld, nz), aRR(ld, nz)
      real(wp) :: dT
      real(wp) :: tlt, tlb, trt, trb, tlay, trlay, dT_top, dT_bot, dT_ave, dT_layer
      tlt = (1.0_wp - PoLt)*TiL(1, klt) + PoLt*TiL(1, klt + 1)
      tlb = (1.0_wp - PoLb)*TiL(1, klb) + PoLb*TiL(1, klb + 1)
      trt = (1.0_wp - PoRt)*TiR(1, krt) + PoRt*TiR(1, krt + 1)
      trb = (1.0_wp - PoRb)*TiR(1, krb) + PoRb*TiR(1, krb + 1)
      tlay = redi_ppm_ave(PoLt, PoLb + real(klb - klt, wp), aLL(1, klt), aRL(1, klt), TlL(1, klt))
      trlay = redi_ppm_ave(PoRt, PoRb + real(krb - krt, wp), aLR(1, krt), aRR(1, krt), TlR(1, krt))
      dT_top = trt - tlt
      dT_bot = trb - tlb
      dT_ave = 0.5_wp*(dT_top + dT_bot)
      dT_layer = trlay - tlay
      if (redi_signum1(dT_top)*redi_signum1(dT_bot) <= 0.0_wp .or. &
          redi_signum1(dT_ave)*redi_signum1(dT_layer) <= 0.0_wp) then
         dT = 0.0_wp
      else
         dT = dT_layer
      end if
   end function redi_sublayer_dT

   subroutine redi_apply_flux(grid, metrics, this, ms, dt, khtr_u_ext, khtr_v_ext, bc)
      !! Public Phase-B entry: apply the neutral-diffusion tracer update for
      !! every registered tracer.  No-op if absent / uninit / disabled / zero
      !! diffusivity.  Run at thermo cadence after `redi_calc_coeffs` and the
      !! along-coordinate `tracer_hdiff` (Redi augments it).  Per-face KhTr
      !! comes from `khtr_u_ext`/`khtr_v_ext` (VarMix) when supplied, else the
      !! scalar `this%khtr` broadcast onto every face.
      type(hgrid_t), intent(in) :: grid
      type(ocean_metrics_t), intent(in) :: metrics
      type(ocean_redi_t), intent(inout) :: this
      type(multilayer_state_t), intent(inout) :: ms
      real(wp), intent(in) :: dt
      real(wp), intent(in), optional :: khtr_u_ext(:, :)
         !! VarMix per-face KhTr at u-faces `(nx+1, ny)` (m^2/s).
      real(wp), intent(in), optional :: khtr_v_ext(:, :)
         !! VarMix per-face KhTr at v-faces `(nx, ny+1)` (m^2/s).
      type(ocean_bc_state_t), intent(in), optional :: bc
         !! Per-edge OBC tags.  No along-isopycnal flux crosses a no-normal-flow (`OBC_WALL`)
         !! physical-domain boundary face (else Redi bleeds tracer into the ghost halo).  An OPEN
         !! (tracer-open) edge KEEPS its face flux, read against the OBC-filled ghost column (MOM6
         !! `neutral_diffusion` gates its faces on `G%mask2dCu`, which stays 1 on an open segment's
         !! normal face), so neutral diffusion exchanges tracer with the exterior; that exchange is
         !! booked in `*_budget_hdiff` so the closed budget stays closed.  An MPI seam
         !! (`has_* = .false.`) is never a wall.  Absent => all edges WALL.
      integer :: nx, ny, nz, it, pass, n_itt, nb, nbt, it0, t
      integer :: nghost, nxp, nyp
      integer(int64) :: o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap
      logical :: use_ext, wall_w, wall_e, wall_s, wall_n, use_cap
      real(wp) :: cfl_cap, cfl_loc, cfl_max
      character(len=:), allocatable :: msg
      character(len=16) :: sn

      if (.not. this%is_init) return
      if (.not. this%enable) return
      if (.not. allocated(ms%h_layer)) return
      if (.not. allocated(ms%tracers)) return

      nx = grid%nx_total
      ny = grid%ny_total
      nz = ms%nz_ml
      if (this%nz_ml /= nz) return
      nghost = grid%nghost
      nxp = grid%nx_phys
      nyp = grid%ny_phys
      ! Which physical-domain edges are no-normal-flow walls (default closed).  The edge tags are
      ! GLOBAL: under a domain decomposition a tile edge that is not a physical domain edge
      ! (`.not. bc%has_*`) is an MPI seam, which the neutral flux must cross as an interior face
      ! does (keyed on the tag alone, a wall-tagged edge would close every seam parallel to it;
      ! `test_ocean_decomp_bitid_mpi`).  Single rank: `has_* = .true.` => unchanged.
      wall_w = .true.
      wall_e = .true.
      wall_s = .true.
      wall_n = .true.
      if (present(bc)) then
         wall_w = (ocean_bc_outer_face_tag(bc%west%bc_type) == OBC_WALL) .and. bc%has_west
         wall_e = (ocean_bc_outer_face_tag(bc%east%bc_type) == OBC_WALL) .and. bc%has_east
         wall_s = (ocean_bc_outer_face_tag(bc%south%bc_type) == OBC_WALL) .and. bc%has_south
         wall_n = (ocean_bc_outer_face_tag(bc%north%bc_type) == OBC_WALL) .and. bc%has_north
      end if

      use_ext = present(khtr_u_ext) .and. present(khtr_v_ext)
      ! No diffusivity anywhere => nothing to do (scalar path only; the
      ! VarMix field may be non-zero even when the scalar floor is 0).
      if (.not. use_ext .and. this%khtr <= 0.0_wp) return

      ! Resolve the per-face KhTr into the slot fields (device-resident).
      if (use_ext) then
         call redi_face_copy(nx + 1, ny, khtr_u_ext, this%khtr_u)
         call redi_face_copy(nx, ny + 1, khtr_v_ext, this%khtr_v)
      else
         call redi_face_const(nx + 1, ny, this%khtr, this%khtr_u)
         call redi_face_const(nx, ny + 1, this%khtr, this%khtr_v)
      end if

      ! ---- Diffusive-CFL control (n_itt passes at dt/n_itt) ----
      ! Both knobs off ⇒ n_itt = 1, use_cap = .false.: the loop below is the
      ! single-pass kernel with unchanged arithmetic (bit-identical).
      use_cap = this%max_diffusive_cfl > 0.0_wp
      cfl_cap = 0.0_wp
      if (use_cap) cfl_cap = this%max_diffusive_cfl/REDI_CAP_CFL_DIVISOR
      n_itt = 1
      if (this%check_diffusive_cfl) then
         call redi_max_cell_cfl(nx, ny, nghost, nxp, nyp, dt, use_cap, cfl_cap, &
                                this%khtr_u, this%khtr_v, &
                                metrics%dy_cu, metrics%dx_cv, &
                                metrics%idxCu, metrics%idyCv, metrics%areaT, cfl_loc)
         call halo_allreduce_max(cfl_loc, cfl_max)
         ! A non-finite cell CFL (NaN diffusivity or metric) would feed
         ! `ceiling` below, which is undefined; fail loud rather than pick
         ! a pass count from garbage.
         if (.not. redi_cfl_is_usable(cfl_max)) then
            call logger%error("Redi neutral diffusion: the diffusive CFL is not finite "// &
                              "(NaN or Inf in khtr, the metrics or the cap); refusing to derive n_itt")
            error stop "redi_apply_flux: non-finite diffusive CFL"
         end if
         n_itt = redi_iteration_count(cfl_max)
      else if (use_cap) then
         n_itt = redi_iteration_count(this%max_diffusive_cfl)
      end if
      this%n_itt = n_itt
      if (n_itt > 1) write (sn, "(i0)") n_itt
      if (n_itt > 1 .and. .not. this%n_itt_logged) then
         this%n_itt_logged = .true.
         msg = "Redi neutral diffusion: diffusive-CFL control subcycles the tracer "// &
               "flux n_itt = "//trim(sn)//" passes"
         call logger%info(msg)
      end if
      if (n_itt > REDI_N_ITT_WARN .and. .not. this%n_itt_warned) then
         this%n_itt_warned = .true.
         msg = "Redi neutral diffusion: n_itt = "//trim(sn)//" passes exceeds the "// &
               "advisory limit; khtr is far above the explicit diffusion limit at "// &
               "this dt (each pass is a full tracer sweep)"
         call logger%warning(msg)
      end if

      if (this%fast_path) then
         call redi_fast_mask(1, nx, ny, nz, this%nsurf, nx + 1, ny, ms%h_layer, this%uKoL, this%uKoR, &
                             this%uhEff, this%uKb, this%uKt, metrics%use_closed_faces)
         call redi_fast_mask(2, nx, ny, nz, this%nsurf, nx, ny + 1, ms%h_layer, this%vKoL, this%vKoR, &
                             this%vhEff, this%vKb, this%vKt, metrics%use_closed_faces)
      end if
      ! Call scratch (the fast-path workspace or `tr_snap`) in the shared field pool, held for
      ! the whole pass loop: the chunk's reconstructions, fluxes and snapshots cross launches.
      call field_pool_acquire(redi_fp_real(this), 0_int64, "redi")
      call redi_fp_offsets(this, o_tl, o_ti, o_al, o_ar, o_trs, o_fu, o_fv, o_snap)
      do pass = 1, n_itt
         if (this%fast_path) then
            ! Fast path, in chunks of `tracer_batch` tracers: snapshot each into `trs`, then ONE
            ! reconstruction, face-flux and divergence launch for the whole chunk (tracer fastest),
            ! then each tracer's budget (new = trs, old = its still-untouched c) and copy-back.
            nbt = this%fp_nb
            it0 = 1
            do while (it0 <= size(ms%tracers))
               nb = min(nbt, size(ms%tracers) - it0 + 1)
               do t = 1, nb
                  call redi_pack_slot(this%fp_nb, t, nx, ny, nz, ms%tracers(it0 + t - 1)%c, fld_pool(o_trs))
               end do
               call column_pool_ensure(redi_ws_real(this), redi_ws_int(this))
               call redi_fast_recon(nx, ny, nz, this%fp_nb, nb, ms%h_layer, fld_pool(o_trs), &
                                    fld_pool(o_tl), fld_pool(o_ti), fld_pool(o_al), &
                                    fld_pool(o_ar), redi_kernel_nwork(this%nwork, nx*ny*nb), this%ws_nzw, &
                                    this%ws_nblk, col_pool)
               call redi_fast_face_flux(nx, ny, nz, this%nsurf, this%fp_nb, nb, dt, nghost, nxp, nyp, &
                                        wall_w, wall_e, wall_s, wall_n, &
                                        this%khtr_u, this%khtr_v, metrics%dy_cu, metrics%dx_cv, &
                                        metrics%idxCu, metrics%idyCv, metrics%areaT, ms%h_layer, &
                                        fld_pool(o_tl), fld_pool(o_ti), fld_pool(o_al), fld_pool(o_ar), &
                                        this%uPoL, this%uPoR, this%uKoL, this%uKoR, this%uhEff, &
                                        this%vPoL, this%vPoR, this%vKoL, this%vKoR, this%vhEff, &
                                        this%uKb, this%uKt, this%vKb, this%vKt, metrics%use_closed_faces, &
                                        use_cap, cfl_cap, n_itt, fld_pool(o_fu), fld_pool(o_fv), &
                                        redi_kernel_nwork(this%nwork, (nx + 1)*(ny + 1)*nb), &
                                        this%ws_nzw, this%ws_nblk, col_pool)
               call redi_fast_divergence(nx, ny, nz, this%nsurf, this%fp_nb, nb, nghost, nxp, nyp, &
                                         wall_w, wall_e, wall_s, wall_n, metrics%areaT, ms%h_layer, &
                                         fld_pool(o_trs), this%uKoL, this%uKoR, this%uhEff, &
                                         this%vKoL, this%vKoR, this%vhEff, fld_pool(o_fu), fld_pool(o_fv), &
                                         redi_kernel_nwork(this%nwork, nx*ny*nb), &
                                         this%ws_nzw, this%ws_nblk, col_pool)
               do t = 1, nb
                  it = it0 + t - 1
                  select case (ms%tracers(it)%budget_id)
                  case (TRACER_BUDGET_SALT)
                     call redi_unpack_slot(this%fp_nb, t, nx, ny, nz, ms%h_layer, fld_pool(o_trs), &
                                           ms%tracers(it)%c, ms%salt_budget_hdiff, .true.)
                  case (TRACER_BUDGET_HEAT)
                     call redi_unpack_slot(this%fp_nb, t, nx, ny, nz, ms%h_layer, fld_pool(o_trs), &
                                           ms%tracers(it)%c, ms%heat_budget_hdiff, .true.)
                  case default
                     call redi_unpack_slot(this%fp_nb, t, nx, ny, nz, ms%h_layer, fld_pool(o_trs), &
                                           ms%tracers(it)%c, ms%salt_budget_hdiff, .false.)
                  end select
               end do
               it0 = it0 + nb
            end do
            ! Same seam refresh as the per-tracer path below before pass p+1.
            if (pass < n_itt) call redi_refresh_tracer_halos(grid, ms, bc)
            cycle
         end if
         do it = 1, size(ms%tracers)
            ! Snapshot this tracer's c so the double-visit gather reads the
            ! pre-step field (order-independent — see `tr_snap`).  Re-taken
            ! every pass: pass p+1 diffuses the pass-p result.
            call redi_snapshot(nx, ny, nz, ms%tracers(it)%c, fld_pool(o_snap))
            call column_pool_ensure(redi_ws_real(this), redi_ws_int(this))
            call redi_apply_flux_impl(nx, ny, nz, this%nsurf, dt, &
                                      nghost, nxp, nyp, wall_w, wall_e, wall_s, wall_n, &
                                      this%khtr_u, this%khtr_v, &
                                      metrics%dy_cu, metrics%dx_cv, &
                                      metrics%idxCu, metrics%idyCv, metrics%areaT, &
                                      ms%h_layer, fld_pool(o_snap), ms%tracers(it)%c, &
                                      this%uPoL, this%uPoR, this%uKoL, this%uKoR, this%uhEff, &
                                      this%vPoL, this%vPoR, this%vKoL, this%vKoR, this%vhEff, &
                                      this%uKb, this%uKt, this%vKb, this%vKt, &
                                      metrics%use_closed_faces, use_cap, cfl_cap, n_itt, &
                                      redi_kernel_nwork(this%nwork, nx*ny), &
                                      this%ws_nzw, this%ws_nblk, col_pool)
            ! Closed-budget bookkeeping (salt / heat): fold the realised Redi change into the same
            ! lateral-diffusion accumulator `tracer_hdiff` uses.  Interior faces cancel in the interior
            ! sum, leaving the flux through the OPEN physical faces, which the console `out` column must
            ! carry.  `c - tr_snap` is the realised increment and is exact (Sterbenz); per pass the
            ! increments add.
            select case (ms%tracers(it)%budget_id)
            case (TRACER_BUDGET_SALT)
               call redi_budget_accumulate(nx, ny, nz, ms%h_layer, ms%tracers(it)%c, fld_pool(o_snap), &
                                           ms%salt_budget_hdiff)
            case (TRACER_BUDGET_HEAT)
               call redi_budget_accumulate(nx, ny, nz, ms%h_layer, ms%tracers(it)%c, fld_pool(o_snap), &
                                           ms%heat_budget_hdiff)
            case default
               ! Passive tracers carry no closed budget.
            end select
         end do
         ! Pass p+1 reads neighbour columns across the periodic / MPI / fold
         ! seams: refresh the tracer ghosts the pass just invalidated.
         if (pass < n_itt) call redi_refresh_tracer_halos(grid, ms, bc)
      end do
      call field_pool_release("redi")

   end subroutine redi_apply_flux

   pure function redi_iteration_count(cfl) result(n)
      !! `n_itt = max(1, ceiling(cfl - 4*epsilon(cfl)))`: the number of forward-Euler
      !! passes that bring a cell CFL (scale: `redi_max_cell_cfl`) to <= 1
      !! per pass.  The `4*epsilon` guard absorbs round-off so an exact integer CFL does
      !! not buy an extra pass.
      real(wp), intent(in) :: cfl
      integer :: n
      n = max(1, ceiling(cfl - REDI_ROUNDOFF_EPS_FACTOR*epsilon(cfl)))
   end function redi_iteration_count

   pure function redi_cfl_is_usable(cfl) result(ok)
      !! `.true.` when `cfl` can feed `redi_iteration_count`: finite and below
      !! `huge`.  `redi_max_cell_cfl` reports a non-finite cell CFL as `huge`
      !! (a max reduction is NaN-blind), so both a NaN/Inf and a poisoned
      !! cell fail this test.
      real(wp), intent(in) :: cfl
      logical :: ok
      ok = ieee_is_finite(cfl)
      if (ok) ok = cfl < huge(cfl)
   end function redi_cfl_is_usable

   pure function redi_limit_coef(c, use_cap, cap, aL, aR, n_itt) result(r)
      !! The face coefficient Phase B multiplies by `dTr*hEff`: the full-step
      !! `c = dt*KhTr*dy/dx` (m^2), optionally capped at `cap*min(aL, aR)`
      !! (`cap = max_diffusive_cfl/8`), then split over `n_itt` passes.
      !! Both off ⇒ returns `c` untouched (bit-identical).
      !! `!$acc routine seq` so the `do concurrent` face loop can call it.
      !$acc routine seq
      real(wp), intent(in) :: c, cap, aL, aR
      logical, intent(in) :: use_cap
      integer, intent(in) :: n_itt
      real(wp) :: r
      r = c
      if (use_cap) r = min(r, cap*min(aL, aR))
      if (n_itt > 1) r = r/real(n_itt, wp)
   end function redi_limit_coef

   subroutine redi_max_cell_cfl(nx, ny, nghost, nxp, nyp, dt, use_cap, cap, &
                                khtr_u, khtr_v, dy_cu, dx_cv, idxCu, idyCv, areaT, cmax)
      !! Rank-local maximum over PHYSICAL cells of the diffusive CFL
      !!   CFL_i = 2 * sum_{4 faces f} khdt_f / area_i,
      !!   khdt_f = KhTr_f * dt * dy_f/dx_f   [m^2]  (capped when `use_cap`).
      !! Derivation: for forward Euler on the 5-point Laplacian with uniform
      !! KhTr and square cells, khdt/area = KhTr dt/dx^2 and stability needs
      !! KhTr dt/dx^2 <= 1/4, i.e. sum_f khdt_f/area = 4 KhTr dt/dx^2 <= 1.
      !! The factor 2 puts CFL = 1 at half that limit (a factor-2 margin);
      !! this is the scale on which OM3's `MAX_TR_DIFFUSION_CFL = 2` is read.
      !! Device reduction; the caller does the cross-rank max.
      integer, intent(in) :: nx, ny, nghost, nxp, nyp
      real(wp), intent(in) :: dt, cap
      logical, intent(in) :: use_cap
      real(wp), intent(in) :: khtr_u(nx + 1, ny), khtr_v(nx, ny + 1)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(out) :: cmax

      integer :: i, j
      real(wp) :: cw, ce, cs, cn, cfl

      cmax = 0.0_wp
      !$acc parallel loop collapse(2) reduction(max:cmax) &
      !$acc    present(khtr_u, khtr_v, dy_cu, dx_cv, idxCu, idyCv, areaT)
      do j = nghost + 1, nghost + nyp
         do i = nghost + 1, nghost + nxp
            cw = redi_limit_coef(dt*khtr_u(i, j)*dy_cu(i, j)*idxCu(i, j), use_cap, cap, &
                                 areaT(max(i - 1, 1), j), areaT(i, j), 1)
            ce = redi_limit_coef(dt*khtr_u(i + 1, j)*dy_cu(i + 1, j)*idxCu(i + 1, j), use_cap, cap, &
                                 areaT(i, j), areaT(min(i + 1, nx), j), 1)
            cs = redi_limit_coef(dt*khtr_v(i, j)*dx_cv(i, j)*idyCv(i, j), use_cap, cap, &
                                 areaT(i, max(j - 1, 1)), areaT(i, j), 1)
            cn = redi_limit_coef(dt*khtr_v(i, j + 1)*dx_cv(i, j + 1)*idyCv(i, j + 1), use_cap, cap, &
                                 areaT(i, j), areaT(i, min(j + 1, ny)), 1)
            cfl = 2.0_wp*(cw + ce + cs + cn)/areaT(i, j)
            ! A max reduction is NaN-blind: report a non-finite cell as huge
            ! so the caller's `redi_cfl_is_usable` catches it.
            if (.not. ieee_is_finite(cfl)) cfl = huge(cfl)
            cmax = max(cmax, cfl)
         end do
      end do
   end subroutine redi_max_cell_cfl

   subroutine redi_refresh_tracer_halos(grid, ms, bc)
      !! Refresh every tracer's ghost cells between subcycle passes, by the
      !! same sequence the stage uses before Phase B (MPI / local-periodic
      !! halo, then the `bc`-driven periodic wrap with decomposed axes
      !! skipped, then the tripolar fold).
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_bc_state_t), intent(in), optional :: bc
      integer :: it
      logical :: per_x, per_y

      if (ocean_halo_is_init()) then
         ! every tracer in one batched exchange (bitwise the per-tracer loop)
         call ocean_halo_exchange_centre_tracers(ms, ms%nz_ml, include_h=.false.)
      end if
      if (present(bc)) then
         per_x = bc%periodic_x
         per_y = bc%periodic_y
         if (ocean_halo_is_init()) then
            per_x = per_x .and. .not. ocean_halo_is_decomposed_x()
            per_y = per_y .and. .not. ocean_halo_is_decomposed_y()
         end if
         if (per_x .or. per_y) then
            do it = 1, size(ms%tracers)
               if (.not. allocated(ms%tracers(it)%c)) cycle
               call ocean_periodic_wrap_centre_3d(ms%tracers(it)%c, grid%nx_total, &
                                                  grid%ny_total, ms%nz_ml, grid%nx_phys, &
                                                  grid%ny_phys, grid%nghost, per_x, per_y)
            end do
         end if
         call ocean_fold_wrap_centre_3d_state(grid, bc, ms)
      end if
   end subroutine redi_refresh_tracer_halos

   pure subroutine redi_budget_accumulate(nx, ny, nz, h, c, snap, budget)
      !! `budget += h·c - h·snap` (device-side): book the realised Redi
      !! increment of one budgeted tracer into its lateral-diffusion
      !! budget accumulator (`ms%salt_budget_hdiff` / `heat_budget_hdiff`).
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz)
      real(wp), intent(in) :: c(nx, ny, nz)
      real(wp), intent(in) :: snap(nx, ny, nz)
      real(wp), intent(inout) :: budget(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: p_new, p_old
      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(p_new, p_old)
         p_new = h(i, j, k)*c(i, j, k)
         p_old = h(i, j, k)*snap(i, j, k)
         budget(i, j, k) = budget(i, j, k) + (p_new - p_old)
      end do
   end subroutine redi_budget_accumulate

   pure subroutine redi_pack_slot(nb, t, nx, ny, nz, src, trs)
      !! `trs(t, :, :, :) = src` (one tracer into the tracer-first chunk buffer).
      integer, intent(in) :: nb, t, nx, ny, nz
      real(wp), intent(in) :: src(nx, ny, nz)
      real(wp), intent(inout) :: trs(nb, nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         trs(t, i, j, k) = src(i, j, k)
      end do
   end subroutine redi_pack_slot

   pure subroutine redi_unpack_slot(nb, t, nx, ny, nz, h, trs, c, budget, do_budget)
      !! Back from the chunk buffer: book `h*new - h*old` into the budget (old = the tracer's
      !! untouched `c`, exactly `redi_budget_accumulate`), then `c = trs(t, :, :, :)`.
      integer, intent(in) :: nb, t, nx, ny, nz
      real(wp), intent(in) :: h(nx, ny, nz), trs(nb, nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz), budget(nx, ny, nz)
      logical, intent(in) :: do_budget
      integer :: i, j, k
      real(wp) :: p_new, p_old
      if (do_budget) then
         do concurrent(k=1:nz, j=1:ny, i=1:nx) local(p_new, p_old)
            p_new = h(i, j, k)*trs(t, i, j, k)
            p_old = h(i, j, k)*c(i, j, k)
            budget(i, j, k) = budget(i, j, k) + (p_new - p_old)
         end do
      end if
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         c(i, j, k) = trs(t, i, j, k)
      end do
   end subroutine redi_unpack_slot

   pure subroutine redi_snapshot(nx, ny, nz, src, dst)
      !! Device-side copy `dst = src` of a `(nx,ny,nz)` tracer field.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(in) :: src(nx, ny, nz)
      real(wp), intent(inout) :: dst(nx, ny, nz)
      integer :: i, j, k
      do concurrent(k=1:nz, j=1:ny, i=1:nx)
         dst(i, j, k) = src(i, j, k)
      end do
   end subroutine redi_snapshot

   pure subroutine redi_face_copy(n1, n2, src, dst)
      !! Copy a face KhTr field `src -> dst` (both `(n1, n2)`), device-side.
      integer, intent(in) :: n1, n2
      real(wp), intent(in) :: src(n1, n2)
      real(wp), intent(inout) :: dst(n1, n2)
      integer :: i, j
      do concurrent(j=1:n2, i=1:n1)
         dst(i, j) = src(i, j)
      end do
   end subroutine redi_face_copy

   pure subroutine redi_face_const(n1, n2, val, dst)
      !! Broadcast the scalar KhTr `val` onto every face of `dst` `(n1, n2)`.
      integer, intent(in) :: n1, n2
      real(wp), intent(in) :: val
      real(wp), intent(inout) :: dst(n1, n2)
      integer :: i, j
      do concurrent(j=1:n2, i=1:n1)
         dst(i, j) = val
      end do
   end subroutine redi_face_const

   pure subroutine redi_face_flux(nz, ns, nxc, nyc, nfa, nfb, h_layer, c_in, &
                                  iL, jL, iR, jR, fa, fb, &
                                  PoL, PoR, KoL, KoR, hEff, kb, kt, use_open, &
                                  coef, is_left, nzw, wsl)
      !$acc routine seq
      !! Accumulate ONE C-grid face's neutral-surface tracer flux into the
      !! owning cell's `dTr` (slot `B_DTR` of the worker's lane `wsl`).  Builds
      !! the left/right tracer columns from the READ-ONLY snapshot `c_in` (the
      !! live `c` is also written by the loop — reading it would be a
      !! do-concurrent read-write race) and loops the `ns-1` neutral sublayers.
      !! The column scratch lives in the lane's `B_*` slots.
      !! `is_left`: this cell is the LEFT (west/south) column ⇒ `+flx` into
      !! native layer `nz+1-KoL`; else the RIGHT column ⇒ `-flx` into
      !! `nz+1-KoR`.  `(iL,jL)`/`(iR,jR)` index the columns; `(fa,fb)` the faces.
      !! `kb..kt` is the face's Phase-A open window (`1..nz` off the z-level
      !! closed-face path): the tracer columns are reconstructed on it alone
      !! and the full-frame `Ko` are read in the window frame (`Ko - nz +
      !! kt`).  An empty window, or (`use_open`) one whose layers are no
      !! longer all live on both sides, contributes nothing — both cells of
      !! the face take the same decision from the same `h`.
      integer, intent(in) :: nz, ns, nxc, nyc, nfa, nfb
      integer, intent(in) :: iL, jL, iR, jR, fa, fb
      real(wp), intent(in) :: h_layer(nxc, nyc, nz), c_in(nxc, nyc, nz)
      real(wp), intent(in) :: PoL(nfa, nfb, ns), PoR(nfa, nfb, ns)
      integer, intent(in) :: KoL(nfa, nfb, ns), KoR(nfa, nfb, ns)
      real(wp), intent(in) :: hEff(nfa, nfb, ns - 1)
      integer, intent(in) :: kb, kt
      logical, intent(in) :: use_open
      real(wp), intent(in) :: coef
      logical, intent(in) :: is_left
      integer, intent(in) :: nzw
      real(wp), intent(inout) :: wsl(WS_LANES, REDI_NSLOT, nzw)
         !! The worker's lane of the `col_pool` workspace (`ws(lane, 1, 1, blk)`), indexed `(1, slot, k)`.

      integer :: k, ks, knat, nk, koff
      real(wp) :: dtdiff, flx

      if (kt < kb) return
      if (use_open) then
         do k = kb, kt
            if (.not. (rdb_vl_is_live(h_layer(iL, jL, k)) .and. &
                       rdb_vl_is_live(h_layer(iR, jR, k)))) return
         end do
      end if
      nk = kt - kb + 1
      koff = nz - kt
      do k = 1, nz
         wsl(1, B_HCL, k) = h_layer(iL, jL, k)
         wsl(1, B_TRCL, k) = c_in(iL, jL, k)
         wsl(1, B_HCR, k) = h_layer(iR, jR, k)
         wsl(1, B_TRCR, k) = c_in(iR, jR, k)
      end do
      call redi_tracer_column_l(REDI_LD, kb, kt, wsl(1, B_HCL, 1), wsl(1, B_TRCL, 1), &
                                wsl(1, B_TLL, 1), wsl(1, B_TIL, 1), wsl(1, B_ALL, 1), wsl(1, B_ARL, 1), &
                                wsl(1, B_HTD, 1), wsl(1, B_CC, 1), wsl(1, B_DIFF, 1))
      call redi_tracer_column_l(REDI_LD, kb, kt, wsl(1, B_HCR, 1), wsl(1, B_TRCR, 1), &
                                wsl(1, B_TLR, 1), wsl(1, B_TIR, 1), wsl(1, B_ALR, 1), wsl(1, B_ARR, 1), &
                                wsl(1, B_HTD, 1), wsl(1, B_CC, 1), wsl(1, B_DIFF, 1))
      do ks = 1, ns - 1
         if (hEff(fa, fb, ks) /= 0.0_wp) then
            ! A filler layer (h <= H_VANISHED) refuses deposits (c storage), so a
            ! flux paired with one on EITHER end is dropped on BOTH ends: each
            ! cell takes the same decision and the live side cannot lose tracer.
            if (.not. (rdb_vl_is_live(h_layer(iL, jL, nz + 1 - KoL(fa, fb, ks))) .and. &
                       rdb_vl_is_live(h_layer(iR, jR, nz + 1 - KoR(fa, fb, ks))))) cycle
            dtdiff = redi_sublayer_dT(REDI_LD, nk, KoL(fa, fb, ks) - koff, KoL(fa, fb, ks + 1) - koff, &
                                      KoR(fa, fb, ks) - koff, KoR(fa, fb, ks + 1) - koff, &
                                      PoL(fa, fb, ks), PoL(fa, fb, ks + 1), &
                                      PoR(fa, fb, ks), PoR(fa, fb, ks + 1), &
                                      wsl(1, B_TLL, 1), wsl(1, B_TIL, 1), wsl(1, B_ALL, 1), wsl(1, B_ARL, 1), &
                                      wsl(1, B_TLR, 1), wsl(1, B_TIR, 1), wsl(1, B_ALR, 1), wsl(1, B_ARR, 1))
            flx = dtdiff*hEff(fa, fb, ks)*coef
            if (is_left) then
               knat = nz + 1 - KoL(fa, fb, ks)
               wsl(1, B_DTR, knat) = wsl(1, B_DTR, knat) + flx
            else
               knat = nz + 1 - KoR(fa, fb, ks)
               wsl(1, B_DTR, knat) = wsl(1, B_DTR, knat) - flx
            end if
         end if
      end do
   end subroutine redi_face_flux

   pure subroutine redi_apply_flux_impl(nx, ny, nz, ns, dt, &
                                        nghost, nxp, nyp, wall_w, wall_e, wall_s, wall_n, &
                                        khtr_u, khtr_v, dy_cu, dx_cv, &
                                        idxCu, idyCv, areaT, h_layer, c_in, c, &
                                        uPoL, uPoR, uKoL, uKoR, uhEff, &
                                        vPoL, vPoR, vKoL, vKoR, vhEff, &
                                        uKb, uKt, vKb, vKt, use_open, use_cap, cap, n_itt, &
                                        nwork, nzw, nblk, ws)
      !! Flat-impl Phase-B kernel for ONE tracer.  Cell-centric double-visit
      !! (no-scatter rule on the C-grid): cell (i,j) recomputes the
      !! along-neutral flux on each of its four bounding faces and accumulates
      !! ONLY into its own `dTr`; interior-face fluxes are computed twice but
      !! no thread writes a neighbour ⇒ race-free.  `nwork` workers stride over
      !! the cells, each keeping `dTr` and the column scratch in its lane of `ws`.
      !!   Face sign: the LEFT (west/south) cell of a face gets +Flx into
      !!   native layer nz+1-KoL; the RIGHT (east/north) cell gets -Flx into
      !!   nz+1-KoR.  The top-down→native flip k=nz+1-Ko is the only k-flip.
      !!   Flux = dT_layer * hEff * Coef, Coef_u = dt*khtr_u*dy_cu*idxCu
      !!   (capped / split over `n_itt` passes by `redi_limit_coef`);
      !!   divergence c(k) += dTr(k)/(areaT*h(k)) (conservative in h*c).
      integer, intent(in) :: nx, ny, nz, ns
      real(wp), intent(in) :: dt
      integer, intent(in) :: nghost, nxp, nyp
      logical, intent(in) :: wall_w, wall_e, wall_s, wall_n
      real(wp), intent(in) :: khtr_u(nx + 1, ny)
      real(wp), intent(in) :: khtr_v(nx, ny + 1)
      real(wp), intent(in) :: dy_cu(nx + 1, ny)
      real(wp), intent(in) :: dx_cv(nx, ny + 1)
      real(wp), intent(in) :: idxCu(nx + 1, ny)
      real(wp), intent(in) :: idyCv(nx, ny + 1)
      real(wp), intent(in) :: areaT(nx, ny)
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      real(wp), intent(in) :: c_in(nx, ny, nz)
      real(wp), intent(inout) :: c(nx, ny, nz)
      real(wp), intent(in) :: uPoL(nx + 1, ny, ns), uPoR(nx + 1, ny, ns)
      integer, intent(in) :: uKoL(nx + 1, ny, ns), uKoR(nx + 1, ny, ns)
      real(wp), intent(in) :: uhEff(nx + 1, ny, ns - 1)
      real(wp), intent(in) :: vPoL(nx, ny + 1, ns), vPoR(nx, ny + 1, ns)
      integer, intent(in) :: vKoL(nx, ny + 1, ns), vKoR(nx, ny + 1, ns)
      real(wp), intent(in) :: vhEff(nx, ny + 1, ns - 1)
      integer, intent(in) :: uKb(nx + 1, ny), uKt(nx + 1, ny)
         !! Phase-A u-face open windows (`1..nz` off the closed-face path).
      integer, intent(in) :: vKb(nx, ny + 1), vKt(nx, ny + 1)
         !! Phase-A v-face open windows.
      logical, intent(in) :: use_open
         !! z-level closed faces active: re-check window liveness.
      logical, intent(in) :: use_cap
         !! Cap each face coefficient at `cap*min(areaT_L, areaT_R)`.
      real(wp), intent(in) :: cap
         !! `max_diffusive_cfl/8` (used only when `use_cap`).
      integer, intent(in) :: n_itt
         !! Subcycle count: each pass applies `coef/n_itt` (= `dt/n_itt`).
      integer, intent(in) :: nwork
         !! Workers (`redi_kernel_nwork`).
      integer, intent(in) :: nzw, nblk
         !! Extents of `ws` (`size(ws, 3)`, `size(ws, 4)`).
      real(wp), intent(inout) :: ws(WS_LANES, REDI_NSLOT, nzw, nblk)

      integer :: w, lane, blk, cell, i, j, k
      integer :: wuf_w, wuf_e, wvf_s, wvf_n
      real(wp) :: iaij

      call redi_ws_check(nz, nwork, nzw, nblk)
      ! No-normal-flow WALL faces of the physical domain.  The Redi flux must
      ! NOT cross these — else it bleeds tracer into the ghost halo.  A wall
      ! face is skipped by both adjacent cells, so the +flx/-flx pair never forms.
      wuf_w = nghost + 1
      wuf_e = nghost + nxp + 1
      wvf_s = nghost + 1
      wvf_n = nghost + nyp + 1

      ! Per-cell double-visit: each interior face is computed by both adjacent
      ! cells (race-free — every cell writes only its own dTr).
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, iaij)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cell = w, nx*ny, nwork
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            !$acc loop seq
            do k = 1, nz
               ws(lane, B_DTR, k, blk) = 0.0_wp
            end do
            ! WEST u-face (face i): this cell is the RIGHT column.
            if (i >= 2 .and. .not. ((wall_w .and. i == wuf_w) .or. (wall_e .and. i == wuf_e))) then
               call redi_face_flux(nz, ns, nx, ny, nx + 1, ny, h_layer, c_in, &
                                   i - 1, j, i, j, i, j, uPoL, uPoR, uKoL, uKoR, uhEff, &
                                   uKb(i, j), uKt(i, j), use_open, &
                                   redi_limit_coef(dt*khtr_u(i, j)*dy_cu(i, j)*idxCu(i, j), use_cap, cap, &
                                                   areaT(i - 1, j), areaT(i, j), n_itt), .false., &
                                   nzw, ws(lane, 1, 1, blk))
            end if
            ! EAST u-face (face i+1): this cell is the LEFT column.
            if (i <= nx - 1 .and. .not. ((wall_w .and. i + 1 == wuf_w) .or. (wall_e .and. i + 1 == wuf_e))) then
               call redi_face_flux(nz, ns, nx, ny, nx + 1, ny, h_layer, c_in, &
                                   i, j, i + 1, j, i + 1, j, uPoL, uPoR, uKoL, uKoR, uhEff, &
                                   uKb(i + 1, j), uKt(i + 1, j), use_open, &
                                   redi_limit_coef(dt*khtr_u(i + 1, j)*dy_cu(i + 1, j)*idxCu(i + 1, j), use_cap, cap, &
                                                   areaT(i, j), areaT(i + 1, j), n_itt), .true., &
                                   nzw, ws(lane, 1, 1, blk))
            end if
            ! SOUTH v-face (face j): this cell is the RIGHT (north) column.
            if (j >= 2 .and. .not. ((wall_s .and. j == wvf_s) .or. (wall_n .and. j == wvf_n))) then
               call redi_face_flux(nz, ns, nx, ny, nx, ny + 1, h_layer, c_in, &
                                   i, j - 1, i, j, i, j, vPoL, vPoR, vKoL, vKoR, vhEff, &
                                   vKb(i, j), vKt(i, j), use_open, &
                                   redi_limit_coef(dt*khtr_v(i, j)*dx_cv(i, j)*idyCv(i, j), use_cap, cap, &
                                                   areaT(i, j - 1), areaT(i, j), n_itt), .false., &
                                   nzw, ws(lane, 1, 1, blk))
            end if
            ! NORTH v-face (face j+1): this cell is the LEFT (south) column.
            if (j <= ny - 1 .and. .not. ((wall_s .and. j + 1 == wvf_s) .or. (wall_n .and. j + 1 == wvf_n))) then
               call redi_face_flux(nz, ns, nx, ny, nx, ny + 1, h_layer, c_in, &
                                   i, j, i, j + 1, i, j + 1, vPoL, vPoR, vKoL, vKoR, vhEff, &
                                   vKb(i, j + 1), vKt(i, j + 1), use_open, &
                                   redi_limit_coef(dt*khtr_v(i, j + 1)*dx_cv(i, j + 1)*idyCv(i, j + 1), use_cap, cap, &
                                                   areaT(i, j), areaT(i, j + 1), n_itt), .true., &
                                   nzw, ws(lane, 1, 1, blk))
            end if
            iaij = 1.0_wp/areaT(i, j)
            !$acc loop seq
            do k = 1, nz
               ! An empty layer (h <= H_VANISHED) carries no content: it keeps its
               ! last c rather than dividing a flux residue by ~0.
               if (h_layer(i, j, k) > H_VANISHED) then
                  c(i, j, k) = c(i, j, k) + ws(lane, B_DTR, k, blk)*iaij/h_layer(i, j, k)
               end if
            end do
         end do
      end do
      !$acc end data
   end subroutine redi_apply_flux_impl

   pure subroutine redi_fast_mask(dir, nx, ny, nz, ns, nfx, nfy, h_layer, KoL, KoR, hEff, Kb, Kt, use_open)
      !! Fast path, once per Redi call (h is fixed for the call): fold the reference's per-face
      !! tests into the face's `hEff` so the per-tracer kernels need no `h_layer` gathers.  A face
      !! whose open window is empty, or (`use_open`) holds a layer not live on both sides, gets
      !! hEff = 0 on every sublayer (the reference `return`s); otherwise a sublayer with a filler
      !! at either end gets hEff = 0 (the reference `cycle`s).  Same skip decisions => bitwise.
      integer, intent(in) :: dir, nx, ny, nz, ns, nfx, nfy
      real(wp), intent(in) :: h_layer(nx, ny, nz)
      integer, intent(in) :: KoL(nfx, nfy, ns), KoR(nfx, nfy, ns), Kb(nfx, nfy), Kt(nfx, nfy)
      real(wp), intent(inout) :: hEff(nfx, nfy, ns - 1)
      logical, intent(in) :: use_open
      integer :: fa, fb, iL, jL, iR, jR, k, ks
      logical :: shut
      do concurrent(fb=1:nfy, fa=1:nfx) local(iL, jL, iR, jR, k, ks, shut)
         if (dir == 1) then
            iL = fa - 1
            jL = fb
            iR = fa
            jR = fb
         else
            iL = fa
            jL = fb - 1
            iR = fa
            jR = fb
         end if
         if (iL < 1 .or. jL < 1 .or. iR > nx .or. jR > ny) cycle
         shut = Kt(fa, fb) < Kb(fa, fb)
         if (use_open .and. .not. shut) then
            !$acc loop seq
            do k = Kb(fa, fb), Kt(fa, fb)
               if (.not. (rdb_vl_is_live(h_layer(iL, jL, k)) .and. rdb_vl_is_live(h_layer(iR, jR, k)))) then
                  shut = .true.
                  exit
               end if
            end do
         end if
         !$acc loop seq
         do ks = 1, ns - 1
            if (shut) then
               hEff(fa, fb, ks) = 0.0_wp
            else if (hEff(fa, fb, ks) /= 0.0_wp) then
               if (.not. (rdb_vl_is_live(h_layer(iL, jL, nz + 1 - KoL(fa, fb, ks))) .and. &
                          rdb_vl_is_live(h_layer(iR, jR, nz + 1 - KoR(fa, fb, ks))))) hEff(fa, fb, ks) = 0.0_wp
            end if
         end do
      end do
   end subroutine redi_fast_mask

   pure subroutine redi_fast_recon(nx, ny, nz, nb, nuse, h_layer, c_in, tl, ti, al, ar, nwork, nzw, nblk, ws)
      !! Fast path K1: each column's top-down layer tracer `Tlay`, PPM interfaces `Tint` and limited
      !! edges `aLe/aRe` over the FULL window `1..nz` -- exactly the `redi_tracer_column_l` call of
      !! `redi_face_flux` (which ran it for both columns of every face visit), done once per column.
      integer, intent(in) :: nx, ny, nz, nb, nuse, nwork, nzw, nblk
      real(wp), intent(in) :: h_layer(nx, ny, nz), c_in(nb, nx, ny, nz)
      real(wp), intent(inout) :: tl(nb, nx, ny, nz), ti(nb, nx, ny, nz + 1), al(nb, nx, ny, nz), ar(nb, nx, ny, nz)
      real(wp), intent(inout) :: ws(WS_LANES, REDI_NSLOT, nzw, nblk)
      integer :: w, lane, blk, cell, i, j, k, t, cellt

      call redi_ws_check(nz, nwork, nzw, nblk)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, t, cellt)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cellt = w, nx*ny*nuse, nwork
            t = mod(cellt - 1, nuse) + 1
            cell = (cellt - 1)/nuse + 1
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            !$acc loop seq
            do k = 1, nz
               ws(lane, B_HCL, k, blk) = h_layer(i, j, k)
               ws(lane, B_TRCL, k, blk) = c_in(t, i, j, k)
            end do
            call redi_tracer_column_l(REDI_LD, 1, nz, ws(lane, B_HCL, 1, blk), ws(lane, B_TRCL, 1, blk), &
                                      ws(lane, B_TLL, 1, blk), ws(lane, B_TIL, 1, blk), &
                                      ws(lane, B_ALL, 1, blk), ws(lane, B_ARL, 1, blk), &
                                      ws(lane, B_HTD, 1, blk), ws(lane, B_CC, 1, blk), ws(lane, B_DIFF, 1, blk))
            !$acc loop seq
            do k = 1, nz
               tl(t, i, j, k) = ws(lane, B_TLL, k, blk)
               ti(t, i, j, k) = ws(lane, B_TIL, k, blk)
               al(t, i, j, k) = ws(lane, B_ALL, k, blk)
               ar(t, i, j, k) = ws(lane, B_ARL, k, blk)
            end do
            ti(t, i, j, nz + 1) = ws(lane, B_TIL, nz + 1, blk)
         end do
      end do
      !$acc end data
   end subroutine redi_fast_recon

   pure subroutine redi_fast_face_flux(nx, ny, nz, ns, nb, nuse, dt, nghost, nxp, nyp, wall_w, wall_e, wall_s, wall_n, &
                                       khtr_u, khtr_v, dy_cu, dx_cv, idxCu, idyCv, areaT, h_layer, &
                                       tl, ti, al, ar, uPoL, uPoR, uKoL, uKoR, uhEff, &
                                       vPoL, vPoR, vKoL, vKoR, vhEff, uKb, uKt, vKb, vKt, use_open, &
                                       use_cap, cap, n_itt, fu, fv, nwork, nzw, nblk, ws)
      !! Fast path K2: the sublayer fluxes of every interior, non-wall face, ONCE per face
      !! (`flx = dT * hEff * coef`, the arithmetic of `redi_face_flux` with the window 1..nz:
      !! nk = nz, koff = 0), stored per (sublayer, face).  Entries the reference skips (hEff = 0 or
      !! a filler end) are left untouched; `redi_fast_divergence` re-applies the same tests.
      !! The face coefficient is symmetric in the two cells, so the value equals the one each of
      !! the two double-visits computed.
      !! Shut faces and filler-ended sublayers carry hEff = 0 (`redi_fast_mask`, once per call),
      !! so this kernel and the divergence skip them by the hEff test alone.  The column
      !! reconstructions stay whole-column (donor-substituted fillers, MOM6's per-column build), so
      !! at a cliff face this differs from the reference's per-window rebuild in the last bits.
      integer, intent(in) :: nx, ny, nz, ns, nb, nuse, nghost, nxp, nyp, n_itt, nwork, nzw, nblk
      real(wp), intent(in) :: dt, cap
      logical, intent(in) :: wall_w, wall_e, wall_s, wall_n, use_cap
      real(wp), intent(in) :: khtr_u(nx + 1, ny), khtr_v(nx, ny + 1)
      real(wp), intent(in) :: dy_cu(nx + 1, ny), dx_cv(nx, ny + 1), idxCu(nx + 1, ny), idyCv(nx, ny + 1)
      real(wp), intent(in) :: areaT(nx, ny), h_layer(nx, ny, nz)
      real(wp), intent(in) :: tl(nb, nx, ny, nz), ti(nb, nx, ny, nz + 1), al(nb, nx, ny, nz), ar(nb, nx, ny, nz)
      real(wp), intent(in) :: uPoL(nx + 1, ny, ns), uPoR(nx + 1, ny, ns), uhEff(nx + 1, ny, ns - 1)
      integer, intent(in) :: uKoL(nx + 1, ny, ns), uKoR(nx + 1, ny, ns)
      real(wp), intent(in) :: vPoL(nx, ny + 1, ns), vPoR(nx, ny + 1, ns), vhEff(nx, ny + 1, ns - 1)
      integer, intent(in) :: vKoL(nx, ny + 1, ns), vKoR(nx, ny + 1, ns)
      integer, intent(in) :: uKb(nx + 1, ny), uKt(nx + 1, ny), vKb(nx, ny + 1), vKt(nx, ny + 1)
      logical, intent(in) :: use_open
      real(wp), intent(inout) :: fu(nb, nx + 1, ny, ns - 1), fv(nb, nx, ny + 1, ns - 1)
      real(wp), intent(inout) :: ws(WS_LANES, REDI_NSLOT, nzw, nblk)
      integer :: w, lane, blk, f, fa, fb, iL, jL, iR, jR, k, ks, nfu, nfv, wuf_w, wuf_e, wvf_s, wvf_n
      integer :: kb, kt, t, ft
      real(wp) :: coef, dtdiff
      logical :: is_u, skip, shut

      call redi_ws_check(nz, nwork, nzw, nblk)
      wuf_w = nghost + 1
      wuf_e = nghost + nxp + 1
      wvf_s = nghost + 1
      wvf_n = nghost + nyp + 1
      nfu = (nx + 1)*ny
      nfv = nx*(ny + 1)
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, f, fa, fb, iL, jL, iR, jR, k, ks, kb, kt, coef, dtdiff, is_u, skip, &
                                     shut, t, ft)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do ft = w, (nfu + nfv)*nuse, nwork
            ! Tracer fastest: a warp's lanes share one face's coefficients.
            t = mod(ft - 1, nuse) + 1
            f = (ft - 1)/nuse + 1
            is_u = f <= nfu
            if (is_u) then
               fa = mod(f - 1, nx + 1) + 1
               fb = (f - 1)/(nx + 1) + 1
               skip = fa < 2 .or. fa > nx .or. (wall_w .and. fa == wuf_w) .or. (wall_e .and. fa == wuf_e)
               iL = fa - 1
               jL = fb
               iR = fa
               jR = fb
            else
               fa = mod(f - nfu - 1, nx) + 1
               fb = (f - nfu - 1)/nx + 1
               skip = fb < 2 .or. fb > ny .or. (wall_s .and. fb == wvf_s) .or. (wall_n .and. fb == wvf_n)
               iL = fa
               jL = fb - 1
               iR = fa
               jR = fb
            end if
            if (skip) cycle
            if (is_u) then
               coef = redi_limit_coef(dt*khtr_u(fa, fb)*dy_cu(fa, fb)*idxCu(fa, fb), use_cap, cap, &
                                      areaT(iL, jL), areaT(iR, jR), n_itt)
            else
               coef = redi_limit_coef(dt*khtr_v(fa, fb)*dx_cv(fa, fb)*idyCv(fa, fb), use_cap, cap, &
                                      areaT(iL, jL), areaT(iR, jR), n_itt)
            end if
            !$acc loop seq
            do k = 1, nz
               ws(lane, B_TLL, k, blk) = tl(t, iL, jL, k)
               ws(lane, B_TIL, k, blk) = ti(t, iL, jL, k)
               ws(lane, B_ALL, k, blk) = al(t, iL, jL, k)
               ws(lane, B_ARL, k, blk) = ar(t, iL, jL, k)
               ws(lane, B_TLR, k, blk) = tl(t, iR, jR, k)
               ws(lane, B_TIR, k, blk) = ti(t, iR, jR, k)
               ws(lane, B_ALR, k, blk) = al(t, iR, jR, k)
               ws(lane, B_ARR, k, blk) = ar(t, iR, jR, k)
            end do
            ws(lane, B_TIL, nz + 1, blk) = ti(t, iL, jL, nz + 1)
            ws(lane, B_TIR, nz + 1, blk) = ti(t, iR, jR, nz + 1)
            if (is_u) then
               !$acc loop seq
               do ks = 1, ns - 1
                  if (uhEff(fa, fb, ks) /= 0.0_wp) then
                     dtdiff = redi_sublayer_dT(REDI_LD, nz, uKoL(fa, fb, ks), uKoL(fa, fb, ks + 1), &
                                               uKoR(fa, fb, ks), uKoR(fa, fb, ks + 1), &
                                               uPoL(fa, fb, ks), uPoL(fa, fb, ks + 1), &
                                               uPoR(fa, fb, ks), uPoR(fa, fb, ks + 1), &
                                               ws(lane, B_TLL, 1, blk), ws(lane, B_TIL, 1, blk), &
                                               ws(lane, B_ALL, 1, blk), ws(lane, B_ARL, 1, blk), &
                                               ws(lane, B_TLR, 1, blk), ws(lane, B_TIR, 1, blk), &
                                               ws(lane, B_ALR, 1, blk), ws(lane, B_ARR, 1, blk))
                     fu(t, fa, fb, ks) = dtdiff*uhEff(fa, fb, ks)*coef
                  end if
               end do
            else
               !$acc loop seq
               do ks = 1, ns - 1
                  if (vhEff(fa, fb, ks) /= 0.0_wp) then
                     dtdiff = redi_sublayer_dT(REDI_LD, nz, vKoL(fa, fb, ks), vKoL(fa, fb, ks + 1), &
                                               vKoR(fa, fb, ks), vKoR(fa, fb, ks + 1), &
                                               vPoL(fa, fb, ks), vPoL(fa, fb, ks + 1), &
                                               vPoR(fa, fb, ks), vPoR(fa, fb, ks + 1), &
                                               ws(lane, B_TLL, 1, blk), ws(lane, B_TIL, 1, blk), &
                                               ws(lane, B_ALL, 1, blk), ws(lane, B_ARL, 1, blk), &
                                               ws(lane, B_TLR, 1, blk), ws(lane, B_TIR, 1, blk), &
                                               ws(lane, B_ALR, 1, blk), ws(lane, B_ARR, 1, blk))
                     fv(t, fa, fb, ks) = dtdiff*vhEff(fa, fb, ks)*coef
                  end if
               end do
            end if
         end do
      end do
      !$acc end data
   end subroutine redi_fast_face_flux

   pure subroutine redi_fast_divergence(nx, ny, nz, ns, nb, nuse, nghost, nxp, nyp, wall_w, wall_e, wall_s, wall_n, &
                                        areaT, h_layer, c, uKoL, uKoR, uhEff, vKoL, vKoR, vhEff, fu, fv, &
                                        nwork, nzw, nblk, ws)
      !! Fast path K3: each cell accumulates its four faces' stored fluxes in the reference order
      !! (W, E, S, N; sublayers ascending; same skip tests, signs and native layers as
      !! `redi_face_flux` with is_left = F, T, F, T) and applies c += dTr/(areaT*h). Bitwise the
      !! double-visit kernel: every summand is the same value added in the same order.
      integer, intent(in) :: nx, ny, nz, ns, nb, nuse, nghost, nxp, nyp, nwork, nzw, nblk
      logical, intent(in) :: wall_w, wall_e, wall_s, wall_n
      real(wp), intent(in) :: areaT(nx, ny), h_layer(nx, ny, nz)
      real(wp), intent(inout) :: c(nb, nx, ny, nz)
      integer, intent(in) :: uKoL(nx + 1, ny, ns), uKoR(nx + 1, ny, ns)
      real(wp), intent(in) :: uhEff(nx + 1, ny, ns - 1)
      integer, intent(in) :: vKoL(nx, ny + 1, ns), vKoR(nx, ny + 1, ns)
      real(wp), intent(in) :: vhEff(nx, ny + 1, ns - 1)
      real(wp), intent(in) :: fu(nb, nx + 1, ny, ns - 1), fv(nb, nx, ny + 1, ns - 1)
      real(wp), intent(inout) :: ws(WS_LANES, REDI_NSLOT, nzw, nblk)
      integer :: w, lane, blk, cell, i, j, k, ks, knat, wuf_w, wuf_e, wvf_s, wvf_n, t, cellt
      real(wp) :: iaij

      call redi_ws_check(nz, nwork, nzw, nblk)
      wuf_w = nghost + 1
      wuf_e = nghost + nxp + 1
      wvf_s = nghost + 1
      wvf_n = nghost + nyp + 1
      !$acc data present(ws)
      do concurrent(w=1:nwork) local(lane, blk, cell, i, j, k, ks, knat, iaij, t, cellt)
         lane = mod(w - 1, WS_LANES) + 1
         blk = (w - 1)/WS_LANES + 1
         !$acc loop seq
         do cellt = w, nx*ny*nuse, nwork
            t = mod(cellt - 1, nuse) + 1
            cell = (cellt - 1)/nuse + 1
            i = mod(cell - 1, nx) + 1
            j = (cell - 1)/nx + 1
            !$acc loop seq
            do k = 1, nz
               ws(lane, B_DTR, k, blk) = 0.0_wp
            end do
            ! WEST u-face (face i): this cell is the RIGHT column (is_left = F: -flx at KoR).
            if (i >= 2 .and. .not. ((wall_w .and. i == wuf_w) .or. (wall_e .and. i == wuf_e))) then
               !$acc loop seq
               do ks = 1, ns - 1
                  if (uhEff(i, j, ks) /= 0.0_wp) then
                     knat = nz + 1 - uKoR(i, j, ks)
                     ws(lane, B_DTR, knat, blk) = ws(lane, B_DTR, knat, blk) - fu(t, i, j, ks)
                  end if
               end do
            end if
            ! EAST u-face (face i+1): this cell is the LEFT column (is_left = T: +flx at KoL).
            if (i <= nx - 1 .and. .not. ((wall_w .and. i + 1 == wuf_w) .or. (wall_e .and. i + 1 == wuf_e))) then
               !$acc loop seq
               do ks = 1, ns - 1
                  if (uhEff(i + 1, j, ks) /= 0.0_wp) then
                     knat = nz + 1 - uKoL(i + 1, j, ks)
                     ws(lane, B_DTR, knat, blk) = ws(lane, B_DTR, knat, blk) + fu(t, i + 1, j, ks)
                  end if
               end do
            end if
            ! SOUTH v-face (face j): this cell is the RIGHT (north) column.
            if (j >= 2 .and. .not. ((wall_s .and. j == wvf_s) .or. (wall_n .and. j == wvf_n))) then
               !$acc loop seq
               do ks = 1, ns - 1
                  if (vhEff(i, j, ks) /= 0.0_wp) then
                     knat = nz + 1 - vKoR(i, j, ks)
                     ws(lane, B_DTR, knat, blk) = ws(lane, B_DTR, knat, blk) - fv(t, i, j, ks)
                  end if
               end do
            end if
            ! NORTH v-face (face j+1): this cell is the LEFT (south) column.
            if (j <= ny - 1 .and. .not. ((wall_s .and. j + 1 == wvf_s) .or. (wall_n .and. j + 1 == wvf_n))) then
               !$acc loop seq
               do ks = 1, ns - 1
                  if (vhEff(i, j + 1, ks) /= 0.0_wp) then
                     knat = nz + 1 - vKoL(i, j + 1, ks)
                     ws(lane, B_DTR, knat, blk) = ws(lane, B_DTR, knat, blk) + fv(t, i, j + 1, ks)
                  end if
               end do
            end if
            iaij = 1.0_wp/areaT(i, j)
            !$acc loop seq
            do k = 1, nz
               if (h_layer(i, j, k) > H_VANISHED) then
                  c(t, i, j, k) = c(t, i, j, k) + ws(lane, B_DTR, k, blk)*iaij/h_layer(i, j, k)
               end if
            end do
         end do
      end do
      !$acc end data
   end subroutine redi_fast_divergence

   pure function ocean_redi_bytes(this) result(nbytes)
      !! Counted allocatable footprint of the Redi slot
      !! (0 when unallocated). One arr_bytes term per array — add a
      !! term here when a new allocatable joins the type.
      class(ocean_redi_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = arr_bytes(this%uPoL) &
               + arr_bytes(this%uPoR) &
               + arr_bytes(this%uKoL) &
               + arr_bytes(this%uKoR) &
               + arr_bytes(this%uhEff) &
               + arr_bytes(this%vPoL) &
               + arr_bytes(this%vPoR) &
               + arr_bytes(this%vKoL) &
               + arr_bytes(this%vKoR) &
               + arr_bytes(this%vhEff) &
               + arr_bytes(this%uKb) &
               + arr_bytes(this%uKt) &
               + arr_bytes(this%vKb) &
               + arr_bytes(this%vKt) &
               + arr_bytes(this%khtr_u) &
               + arr_bytes(this%khtr_v)
      ! The call scratch (`tr_snap`, the fast-path workspace) lives in the shared field pool,
      ! which the memory report counts on its own line.
   end function ocean_redi_bytes

#include "rdb_vanished_layer.inc"

end module rdb_ocean_redi
