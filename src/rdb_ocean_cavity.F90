module rdb_ocean_cavity
   !!Static ice-shelf cavity GEOMETRY: the prescribed ice draft `z_draft(i,j)` (m, positive down)
   !!and the arithmetic that turns it into a water column, a grounding decision and an isostatic
   !!load.
   !!
   !!Datum (`b` bed depth, `z_draft >= 0`): `bt_H_ref = b - z_draft` (D), and exactly 0 on a
   !!grounded column; load `p_ice_ref = rho_ref*GRAVITY*z_draft` (P). On every wet column
   !!`rho_ref*g*z_draft + (bt_H_ref - b)*rho_ref*g == 0` (I). The load is counted exactly once:
   !!barotropically by the datum alone (`p_ice_ref` never joins `sf%p_surf`, which builds
   !!`eta_forcing`), and as pressure by `p_ice_ref` in `multilayer_state_t%p_top` (the `pa(nz+1)` BC
   !!and the in-situ EOS). Only the anomaly `sf%p_surf` reaches the seam. The geopotential stack
   !!`eta_geo = -b + sum(h_layer)` is a separate absolute datum: never shift `e_face`. The
   !!free-surface anomaly `bt_eta` is then zero at rest under the shelf (Losch 2008, sec. 2.1).
   !!
   !!Rules:
   !!   * `bt_H_ref` is the water-column thickness, not the bed. Anything re-deriving it must use `b
   !!     - z_draft`, or the ice load is counted zero times.
   !!   * A varying draft requires `[ocean.pgf] p_top_in_bc` (fail-loud, not auto-enabled).
   !!   * The load is ISOMIP+'s `rho_ref*g*z_draft`, not the true weight; `trim_ic_for_p_surf`
   !!     (default off) pre-balances it. `draft_source="in_situ"` is not implemented.
   !!   * Ordering: `z_draft` is set in `ocean_state_seed_from_cfg` before the wet mask reads `b -
   !!     z_draft`.
   !!   * `ms%p_top` is built in two places (configure, and each step): they must agree.
   !!
   !!Grounding: `b - z_draft < h_min_cavity` is land (`seed_wet_mask_impl`); no water film is kept
   !!under grounded ice. `[ocean.cavity_dyn]` knobs are metres; setters use grid units. Host-only.
   use rdb_constants, only: wp, LAND_DEPTH_THRESHOLD
   use rdb_grid, only: hgrid_t
   implicit none
   private

   public :: CAVITY_DRAFT_NONE, CAVITY_DRAFT_FLAT, CAVITY_DRAFT_LINEAR
   public :: CAVITY_DRAFT_FILE, CAVITY_DRAFT_INVALID
   public :: CAVITY_SOURCE_DRAFT, CAVITY_SOURCE_THICKNESS
   public :: CAVITY_SOURCE_IN_SITU, CAVITY_SOURCE_INVALID
   public :: parse_cavity_draft_config, parse_cavity_draft_source
   public :: parse_cavity_draft_sign
   public :: CAVITY_SIGN_DEPTH, CAVITY_SIGN_ELEVATION, CAVITY_SIGN_INVALID
   public :: cavity_draft_apply_sign
   public :: set_draft_flat, set_draft_linear
   public :: cavity_water_column_impl
   public :: cavity_apply_land_exclusion
   public :: cavity_count_grounded
   public :: cavity_fill_cover_frac
   public :: cavity_fill_p_ice_ref
   public :: cavity_trim_eta_linear_impl
   public :: cavity_draft_is_finite_nonneg
   public :: cavity_datum_impl
   public :: cavity_datum_residual
   public :: CAVITY_BOUND_INF

   real(wp), parameter :: CAVITY_BOUND_INF = 1.0e29_wp
      !! "No limit on this side" sentinel for the shelf-box corners.  A bound whose magnitude is at
      !! or above this is IGNORED (the `[ocean.cavity_dyn] draft_x0/x1/y0/y1` defaults of +/-1e30).
      !! A sentinel rather than a sign convention because a NEGATIVE position is legitimate: the
      !! ghost band sits at negative global x/y, and a shelf that reaches the west wall must cover
      !! those ghost columns too (a box stopping at x = 0 would put a phantom calving front one
      !! cell outside the wall).

   ! ---- draft_config enum ----
   integer, parameter :: CAVITY_DRAFT_NONE = 0
      !! `z_draft = 0` everywhere (the identity, even when enabled).
   integer, parameter :: CAVITY_DRAFT_FLAT = 1
      !! Uniform draft inside the shelf box.
   integer, parameter :: CAVITY_DRAFT_LINEAR = 2
      !! Linear-in-x draft inside the shelf box.
   integer, parameter :: CAVITY_DRAFT_FILE = 3
      !! Static 2-D NetCDF draft, read once at seed time (single rank only; refused on >1 rank).
   integer, parameter :: CAVITY_DRAFT_INVALID = -1
      !! Unrecognised spelling.

   ! ---- draft_source enum ----
   integer, parameter :: CAVITY_SOURCE_DRAFT = 0
      !! The formula gives the ice-base DEPTH directly.
   integer, parameter :: CAVITY_SOURCE_THICKNESS = 1
      !! The formula gives an ice THICKNESS; `z_draft = rho_ice*h/rho_0`.
   integer, parameter :: CAVITY_SOURCE_IN_SITU = 2
      !! True isostasy against the in-situ column: not implemented (refused at configure).
   integer, parameter :: CAVITY_SOURCE_INVALID = -1

   ! ---- draft_sign enum (`draft_config="file"` only) ----
   integer, parameter :: CAVITY_SIGN_DEPTH = 0
      !! The file variable IS the ice-base DEPTH, positive down and `>= 0` (Roundabout's own
      !! `z_draft` convention), so the values pass through unchanged.
   integer, parameter :: CAVITY_SIGN_ELEVATION = 1
      !! The file variable is the ice-base ELEVATION `z_d`, positive UP and therefore `<= 0` under
      !! a floating shelf, the ISOMIP+ geometry-file convention ("iceDraft ... the elevation of the
      !! ice-ocean interface (z_d)", Asay-Davis et al. 2016 Sect. 3.3).  Values are NEGATED on load.
   integer, parameter :: CAVITY_SIGN_INVALID = -1
      !! Unrecognised spelling.  There is deliberately NO default that guesses from the data: a
      !! sign inferred from `minval < 0` would silently flip an all-zero (open-ocean) or
      !! partially-calved field, and the two conventions differ by the entire ice load.

contains

   pure function parse_cavity_draft_config(name) result(code)
      !! `[ocean.cavity_dyn] draft_config` -> `CAVITY_DRAFT_*`.  Returns `CAVITY_DRAFT_INVALID` on
      !! an unrecognised spelling; the caller fails loud (no silent default).
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("none", "")
         code = CAVITY_DRAFT_NONE
      case ("flat")
         code = CAVITY_DRAFT_FLAT
      case ("linear", "linear_x")
         code = CAVITY_DRAFT_LINEAR
      case ("file")
         code = CAVITY_DRAFT_FILE
      case default
         code = CAVITY_DRAFT_INVALID
      end select
   end function parse_cavity_draft_config

   pure function parse_cavity_draft_source(name) result(code)
      !! `[ocean.cavity_dyn] draft_source` -> `CAVITY_SOURCE_*`.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("draft", "")
         code = CAVITY_SOURCE_DRAFT
      case ("thickness")
         code = CAVITY_SOURCE_THICKNESS
      case ("in_situ")
         code = CAVITY_SOURCE_IN_SITU
      case default
         code = CAVITY_SOURCE_INVALID
      end select
   end function parse_cavity_draft_source

   pure function parse_cavity_draft_sign(name) result(code)
      !! `[ocean.cavity_dyn] draft_sign` -> `CAVITY_SIGN_*`.  Returns `CAVITY_SIGN_INVALID` on an
      !! unrecognised spelling; the caller fails loud.
      character(len=*), intent(in) :: name
      integer :: code
      select case (trim(adjustl(name)))
      case ("depth", "positive_down", "")
         code = CAVITY_SIGN_DEPTH
      case ("elevation", "positive_up")
         code = CAVITY_SIGN_ELEVATION
      case default
         code = CAVITY_SIGN_INVALID
      end select
   end function parse_cavity_draft_sign

   pure subroutine cavity_draft_apply_sign(z_draft, nx, ny, sign_code)
      !!Normalise a freshly loaded draft onto Roundabout's convention (depth, positive down, `>=
      !!0`).
      !!   * `CAVITY_SIGN_DEPTH`: identity. `CAVITY_SIGN_ELEVATION`: `z_draft = -z_d`.
      !!Open water (`z_d = 0`, which negates to `-0.0`) is re-normalised to `+0`, so `z_draft /= 0`
      !!tests do not fire on ice-free cells. No other clipping: a positive elevation becomes a
      !!negative depth and is caught by `cavity_draft_is_finite_nonneg`.
      integer, intent(in) :: nx, ny, sign_code
      real(wp), intent(inout) :: z_draft(nx, ny)
      integer :: i, j
      if (sign_code /= CAVITY_SIGN_ELEVATION) return
      do j = 1, ny
         do i = 1, nx
            if (z_draft(i, j) == 0.0_wp) then
               z_draft(i, j) = 0.0_wp
            else
               z_draft(i, j) = -z_draft(i, j)
            end if
         end do
      end do
   end subroutine cavity_draft_apply_sign

   pure subroutine set_draft_flat(z_draft, grid, draft, x0, x1, y0, y1)
      !!Uniform draft `draft` inside the shelf box `[x0,x1] x [y0,y1]`, zero outside (open ocean,
      !!including beyond the calving front at `x1`). A bound at or beyond `CAVITY_BOUND_INF` is
      !!ignored.
      !!Positions are in GRID units against the cell centre `x = (i - nghost + i_offset_global -
      !!0.5)*dx`, as the bathymetry setters build it, so each rank fills its window of one global
      !!shelf.
      !!Fills the FULL ARRAY including ghosts: an unset ghost row would put a phantom calving front
      !!one cell outside every wall.
      real(wp), intent(inout) :: z_draft(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: draft
         !! Draft depth (m, positive down) inside the box.
      real(wp), intent(in) :: x0, x1, y0, y1
         !! Shelf box in GRID coordinate units; a bound at or beyond
         !! `CAVITY_BOUND_INF` is ignored (open on that side).
      integer :: i, j, ng, nxt, nyt, ioff, joff
      real(wp) :: x_phys, y_phys

      ng = grid%nghost
      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxt = size(z_draft, 1)
      nyt = size(z_draft, 2)

      do j = 1, nyt
         y_phys = (real(j - ng + joff, wp) - 0.5_wp)*grid%dy
         do i = 1, nxt
            x_phys = (real(i - ng + ioff, wp) - 0.5_wp)*grid%dx
            if (in_shelf_box(x_phys, y_phys, x0, x1, y0, y1)) then
               z_draft(i, j) = draft
            else
               z_draft(i, j) = 0.0_wp
            end if
         end do
      end do
   end subroutine set_draft_flat

   pure subroutine set_draft_linear(z_draft, grid, draft0, slope, x0, x1, y0, y1)
      !! Linear-in-x draft `z_draft = draft0 + slope*(x - x0)` inside the shelf box, clipped at 0
      !! from below (a formula that would lift the ice base above the sea surface is open water,
      !! not negative ice), and zero outside the box.  `slope` is in draft-metres per GRID unit;
      !! the dispatch converts the dimensionless input slope.  Ghost rule as `set_draft_flat`.
      real(wp), intent(inout) :: z_draft(:, :)
      type(hgrid_t), intent(in) :: grid
      real(wp), intent(in) :: draft0
         !! Draft at `x = x0` (m, positive down).
      real(wp), intent(in) :: slope
         !! d(draft)/dx in draft-metres per grid unit.
      real(wp), intent(in) :: x0, x1, y0, y1
      integer :: i, j, ng, nxt, nyt, ioff, joff
      real(wp) :: x_phys, y_phys, d_local

      ng = grid%nghost
      ioff = grid%i_offset_global
      joff = grid%j_offset_global
      nxt = size(z_draft, 1)
      nyt = size(z_draft, 2)

      do j = 1, nyt
         y_phys = (real(j - ng + joff, wp) - 0.5_wp)*grid%dy
         do i = 1, nxt
            x_phys = (real(i - ng + ioff, wp) - 0.5_wp)*grid%dx
            if (in_shelf_box(x_phys, y_phys, x0, x1, y0, y1)) then
               d_local = draft0 + slope*(x_phys - x0)
               if (d_local < 0.0_wp) d_local = 0.0_wp
               z_draft(i, j) = d_local
            else
               z_draft(i, j) = 0.0_wp
            end if
         end do
      end do
   end subroutine set_draft_linear

   pure function in_shelf_box(x, y, x0, x1, y0, y1) result(inside)
      !! `.true.` inside the shelf box.  Each of the four bounds applies only when it is FINITE in
      !! the `CAVITY_BOUND_INF` sense, so the input defaults (+/-1e30) describe an unbounded shelf
      !! and a user who only wants a calving front in x need not describe y at all.
      real(wp), intent(in) :: x, y, x0, x1, y0, y1
      logical :: inside
      inside = .true.
      if (abs(x0) < CAVITY_BOUND_INF) inside = inside .and. (x >= x0)
      if (abs(x1) < CAVITY_BOUND_INF) inside = inside .and. (x <= x1)
      if (abs(y0) < CAVITY_BOUND_INF) inside = inside .and. (y >= y0)
      if (abs(y1) < CAVITY_BOUND_INF) inside = inside .and. (y <= y1)
   end function in_shelf_box

   pure subroutine cavity_water_column_impl(water, b, z_draft, nx, ny)
      !! `water = b - z_draft`: the reference water-column thickness the datum, the layer split and
      !! the wet-mask seed all work on.  One named routine so the three call sites cannot drift.
      !! Explicit-shape; host-only (setup).
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: water(nx, ny)
      real(wp), intent(in) :: b(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      integer :: i, j
      do j = 1, ny
         do i = 1, nx
            water(i, j) = b(i, j) - z_draft(i, j)
         end do
      end do
   end subroutine cavity_water_column_impl

   pure subroutine cavity_apply_land_exclusion(z_draft, b, nx, ny, n_over_land)
      !!NO ICE OVER LAND: force `z_draft = 0` on every column with `b < LAND_DEPTH_THRESHOLD` and
      !!count them in `n_over_land`. Zero rather than refuse (a formula box over a continent is
      !!normal). This keeps land byte-identical to a cavity-free run and invariant (I) exact there.
      !!GROUNDED columns (wet bed, too little water) are not touched here; the wet mask removes
      !!them.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: z_draft(nx, ny)
      real(wp), intent(in) :: b(nx, ny)
      integer, intent(out) :: n_over_land
         !! Count of columns whose draft was zeroed (ghosts included).
      integer :: i, j
      n_over_land = 0
      do j = 1, ny
         do i = 1, nx
            if (b(i, j) < LAND_DEPTH_THRESHOLD .and. z_draft(i, j) /= 0.0_wp) then
               z_draft(i, j) = 0.0_wp
               n_over_land = n_over_land + 1
            end if
         end do
      end do
   end subroutine cavity_apply_land_exclusion

   pure subroutine cavity_count_grounded(b, z_draft, h_min, ng, nx_phys, ny_phys, &
                                         nx, ny, n_grounded, n_interior)
      !! Count the INTERIOR columns the cavity grounds: wet bed (`b >= LAND_DEPTH_THRESHOLD`) but
      !! water thickness `b - z_draft < h_min`.  Interior-only, because the ghost band carries
      !! extrapolated bathymetry and would bias the fraction the `grounded_max_frac` sanity bound
      !! is taken against.
      integer, intent(in) :: ng, nx_phys, ny_phys, nx, ny
      real(wp), intent(in) :: b(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      real(wp), intent(in) :: h_min
      integer, intent(out) :: n_grounded
      integer, intent(out) :: n_interior
      integer :: i, j
      n_grounded = 0
      n_interior = nx_phys*ny_phys
      do j = ng + 1, ng + ny_phys
         do i = ng + 1, ng + nx_phys
            if (b(i, j) >= LAND_DEPTH_THRESHOLD .and. &
                b(i, j) - z_draft(i, j) < h_min) then
               n_grounded = n_grounded + 1
            end if
         end do
      end do
   end subroutine cavity_count_grounded

   pure subroutine cavity_fill_cover_frac(cover_frac, z_draft, nx, ny)
      !! Ice-cover fraction: BINARY, `1` wherever there is any draft.  (An area-blended calving
      !! front, a partially covered cell, would be a melt-physics decision, not a geometry one.)
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: cover_frac(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      integer :: i, j
      do j = 1, ny
         do i = 1, nx
            if (z_draft(i, j) > 0.0_wp) then
               cover_frac(i, j) = 1.0_wp
            else
               cover_frac(i, j) = 0.0_wp
            end if
         end do
      end do
   end subroutine cavity_fill_cover_frac

   pure subroutine cavity_fill_p_ice_ref(p_ice_ref, z_draft, rho_g, nx, ny)
      !! `p_ice_ref = (rho_ref*GRAVITY) * z_draft` (Pa).
      !!
      !! `rho_g` is passed as ONE pre-multiplied scalar on purpose: the FV_MOM6 surface BC forms
      !! `rho_ref*GRAVITY*eta_geo` with the same product, so `pa(nz+1) = rho_ref*g*(-z_draft) +
      !! p_ice_ref` cancels to bit-zero at rest rather than to a small number.  Two multiplies
      !! would give that exactness up.
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: p_ice_ref(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      real(wp), intent(in) :: rho_g
         !! `rho_ref*GRAVITY` (kg m^-2 s^-2), pre-multiplied by the caller.
      integer :: i, j
      do j = 1, ny
         do i = 1, nx
            p_ice_ref(i, j) = rho_g*z_draft(i, j)
         end do
      end do
   end subroutine cavity_fill_p_ice_ref

   pure subroutine cavity_trim_eta_linear_impl(eta_trim, ok, z_draft, water, &
                                               h_min_cavity, rho_ref, rho_surf, &
                                               drho_dz, nx, ny)
      !!MOM6 `TRIM_IC_FOR_P_SURF` (`trim_for_ice`): the initial free-surface anomaly `eta_trim` that
      !!puts the loaded column top where the displaced water's weight equals the load, so the start
      !!is at rest under the MOM6 barotropic split. The load is at `rho_ref`, while a stratified
      !!column's displaced water weighs `g*int rho dz`.
      !!With the linear EOS and `rho(z) = rho_surf + drho_dz*z`, the cut depth `s` solves
      !!`(drho_dz/2) s^2 - rho_surf s + rho_ref z_draft = 0` (cancellation-free root `s = 2 rho_ref
      !!z_draft / (rho_surf + sqrt(rho_surf^2 - 2 drho_dz rho_ref z_draft))`), and `eta_trim =
      !!z_draft - s`.
      !!`z_draft = 0` gives 0; grounded columns are not trimmed. `ok = .false.` if no real positive
      !!root exists (caller fails loud). Explicit-shape, host-only.
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: eta_trim(nx, ny)
         !! Initial free-surface anomaly (m, positive UP); `<= 0` wherever
         !! the displaced water is lighter than `rho_ref`.
      logical, intent(out) :: ok
      real(wp), intent(in) :: z_draft(nx, ny)
         !! Ice-base depth (m, positive down), ghosts included.
      real(wp), intent(in) :: water(nx, ny)
         !! Reference water column `b - z_draft` (m) — the grounding test.
      real(wp), intent(in) :: h_min_cavity
         !! Grounding cutoff (m), `[ocean.cavity_dyn] h_min_cavity`.
      real(wp), intent(in) :: rho_ref
         !! The load's reference density (kg/m^3), `eos%rho0`.
      real(wp), intent(in) :: rho_surf
         !! Initial in-situ density at `z = 0` (kg/m^3).
      real(wp), intent(in) :: drho_dz
         !! d(rho)/dz of the initial profile (kg/m^4, `z` positive UP;
         !! `< 0` for a stable column).
      integer :: i, j
      real(wp) :: disc, s

      ok = .true.
      do j = 1, ny
         do i = 1, nx
            eta_trim(i, j) = 0.0_wp
            if (z_draft(i, j) <= 0.0_wp) cycle
            if (water(i, j) < h_min_cavity) cycle
            disc = rho_surf*rho_surf - 2.0_wp*drho_dz*rho_ref*z_draft(i, j)
            if (.not. (disc >= 0.0_wp) .or. .not. (rho_surf > 0.0_wp)) then
               ok = .false.
               cycle
            end if
            s = 2.0_wp*rho_ref*z_draft(i, j)/(rho_surf + sqrt(disc))
            eta_trim(i, j) = z_draft(i, j) - s
            if (.not. (water(i, j) + eta_trim(i, j) > 0.0_wp)) ok = .false.
         end do
      end do
   end subroutine cavity_trim_eta_linear_impl

   pure function cavity_draft_is_finite_nonneg(z_draft, nx, ny) result(ok)
      !! Configure-time guard: every draft entry is finite and `>= 0`.  The `>= 0` test is written
      !! `.not. (z >= 0)` so a NaN FAILS it (every comparison with NaN is false, so a naive `z < 0`
      !! would wave a NaN through).
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: z_draft(nx, ny)
      logical :: ok
      integer :: i, j
      ok = .true.
      do j = 1, ny
         do i = 1, nx
            if (.not. (z_draft(i, j) >= 0.0_wp)) ok = .false.
            if (.not. (z_draft(i, j) < huge(1.0_wp))) ok = .false.
         end do
      end do
   end function cavity_draft_is_finite_nonneg

   pure subroutine cavity_datum_impl(H_ref, b, z_draft, h_min, nx, ny)
      !!BAROTROPIC DATUM: `bt_H_ref = b - z_draft` on a column with water under the ice, and exactly
      !!`0` on a GROUNDED column (`b - z_draft < h_min`, the land rule of `seed_wet_mask_impl`).
      !!Grounded `b - z_draft` is negative by hundreds of metres; carrying it would fake a free
      !!surface in `eta`, `ssh` and the ALE target, and zero makes the column indistinguishable from
      !!land.
      !!Invariant (I) is asserted only over wet columns, where the barotropic momentum equation
      !!counts the load (`cavity_datum_residual`). Explicit-shape, host-only.
      integer, intent(in) :: nx, ny
      real(wp), intent(out) :: H_ref(nx, ny)
      real(wp), intent(in) :: b(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      real(wp), intent(in) :: h_min
         !! `[ocean.cavity_dyn] h_min_cavity` (m, validated `> 0`): the SAME grounding cutoff the
         !! wet-mask seed applies, passed rather than re-spelled so the two decisions cannot drift.
      real(wp) :: water
      integer :: i, j
      do j = 1, ny
         do i = 1, nx
            water = b(i, j) - z_draft(i, j)
            if (water < h_min) then
               H_ref(i, j) = 0.0_wp
            else
               H_ref(i, j) = water
            end if
         end do
      end do
   end subroutine cavity_datum_impl

   pure function cavity_datum_residual(bt_H_ref, b, z_draft, h_min, nx, ny) result(resid)
      !!Max violation of the counted-once invariant (I), in metres of reference depth, over the WET
      !!columns: `max |bt_H_ref - (b - z_draft)|` where `b - z_draft >= h_min`. Dividing the common
      !!factor `rho_ref*g` out of (I) leaves this length. Grounded columns are excluded (see
      !!`cavity_datum_impl`): they carry no load to count.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: bt_H_ref(nx, ny)
      real(wp), intent(in) :: b(nx, ny)
      real(wp), intent(in) :: z_draft(nx, ny)
      real(wp), intent(in) :: h_min
      real(wp) :: resid
      real(wp) :: water
      integer :: i, j
      resid = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            water = b(i, j) - z_draft(i, j)
            if (water < h_min) cycle
            resid = max(resid, abs(bt_H_ref(i, j) - water))
         end do
      end do
   end function cavity_datum_residual

end module rdb_ocean_cavity
