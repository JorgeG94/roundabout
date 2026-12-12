! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_vanished_layer.inc — THE vanished-layer predicate and donor read, as
! inlinable bodies.
!
! `#include` this file in the `contains` section of any module that needs to
! know whether a layer is live, or what a vanished layer should read as when a
! consumer integrates its concentration over a depth the layer does not
! occupy.  You get a module-LOCAL, `private` copy of each procedure, which
! NVHPC's device codegen CAN inline into a `do concurrent` kernel — it does
! not inline a `pure !$acc routine seq` helper across a module boundary
! (CLAUDE.md, "Cross-TU helper inlining").  One source of truth, no
! hand-duplicated `*_impl` twins to drift.
!
! Contract (see also `src/shared_module_utilities/README.md`):
!
!   Tracers are stored as CONCENTRATION `c`; the conserved content is
!   `h_layer·c`, formed only where a budget or console total needs it.
!   Several vertical coordinates (`z_fixed`, `zstar`, `zstar_full`, wet/dry)
!   place inert FILLER layers with `h <= H_VANISHED`.  A filler keeps the
!   last concentration it held: transport weights it by its own thickness, so
!   it carries no content of its own to maintain, and nothing is pooled,
!   merged or policed.  Only a consumer that integrates a filler's
!   concentration over a depth the filler does not occupy (the FV-MOM6
!   cross-face Boole integral, the BBL stratification, Redi) reads through
!   the donor substitution below.
!
!   Substituting something OTHER than `c_live` on a vanished layer is
!   legal when the consumer answers a different question.  Do NOT route
!   these through `rdb_vl_column_conc`; document any new one in the table:
!
!     consumer                          substitution            why
!     rdb_eos (eos_*_impl)              reference T/S, rho=rho0 a filler must not perturb the PGF density column
!     rdb_ocean_sponge                  nearest massive layer   relaxation target must be a physical water mass
!     diag fills / rho_layer / MLD      NaN / never marks       a plot shows a gap; a filler's rho0 is no pycnocline
!     rdb_ocean_pseudo_salt deviation   NaN                     0 is the perfect score, a filler must not read as one
!     diag output-vcoord remap          zero weight             a NaN would be smeared over the target cells
!     rdb_ocean_cavity_flux sampler     `cycle`                 a filler carries no water to melt against
!     rdb_ocean_kappa_shear             massless merge          the solve needs a well-conditioned grid
!
!   A filler's own stored concentration is only safe where the value is
!   multiplied by the filler's OWN thickness.  The FV-MOM6 PGF's cross-face
!   Boole integral reads a filler's T/S over tens of metres of live water, so
!   it reads `c_live` off the donor
!   (`test_ocean_pgf_insitu :: open_step_filler_faces_*`).
!   The FV-lite / FV-Wright `rho_face*dz_centre` correction has the same
!   hazard and is not yet ported.
!
! The consuming module must already `use rdb_constants, only: wp, H_VANISHED`.
! Everything here
! is `pure` and device-callable.
!
! Do NOT add state, logging, or anything impure to this file.

   pure logical function rdb_vl_is_live(h)
      !$acc routine seq
      !! THE live-layer predicate.  A layer at or below `H_VANISHED` is a
      !! vanished / inert filler: it holds no water of its own.  The test is a STRICT `>` — a layer
      !! sitting exactly ON the marker reads as vanished, which is what the
      !! geometric vcoord families rely on (`rdb_vcoord :: vcoord_h_min_role`).
      real(wp), intent(in) :: h
         !! Layer thickness (m).
      rdb_vl_is_live = h > H_VANISHED
   end function rdb_vl_is_live

   pure integer function rdb_vl_first_live(nx, ny, nz, h_layer, i, j, kstart)
      !$acc routine seq
      !! The first LIVE layer counting DOWN from `kstart` in column `(i,j)`:
      !! the layer a surface flux must land on, and the layer whose
      !! concentration is the sea-surface value.  `kstart` is the static
      !! first-live index `ms%k_top` (or `nz`); the scan only ever moves
      !! DOWN from it, so a column whose layer `kstart` is live returns
      !! `kstart` after one test and every existing configuration is
      !! bit-identical.  A top layer that collapses at run time (rho or
      !! Lagrangian coordinates, wet/dry, an outcrop) is skipped, so the
      !! deposit is not refused by `rdb_conc_add_source` and booked as 0.
      !! A column with NO live layer returns `kstart`, so the refusal and
      !! the 0 booking of a fully dry column still hold.
      integer, intent(in) :: nx, ny, nz
         !! Array extents; `k = nz` is the surface.
      real(wp), intent(in) :: h_layer(nx, ny, nz)
         !! Layer thicknesses (m).
      integer, value :: i, j
         !! Column (by value: a `do concurrent` index must not be passed by
         !! reference to a device helper).
      integer, value :: kstart
         !! Layer to start the downward scan from.
      integer :: k_fl

      rdb_vl_first_live = kstart
      do k_fl = kstart, 1, -1
         ! The live test is written out (the same strict `>` as
         ! `rdb_vl_is_live`), not called: nvfortran 26.5 at -O2 and up drops
         ! the copy-in of this function's `value` dummies when it inlines a
         ! function that itself inlines another AND the array actual is a
         ! derived-type component (`ms%h_layer`), so `i`, `j` and `kstart`
         ! were read uninitialised (KPP wrong, EPBL hung, CPU build).
         if (h_layer(i, j, k_fl) > H_VANISHED) then
            rdb_vl_first_live = k_fl
            exit
         end if
      end do
   end function rdb_vl_first_live

   pure subroutine rdb_vl_column_conc(nz, h_col, c_in, c_col)
      !$acc routine seq
      !! 1-D entry point of `rdb_vl_column_conc_l` (`ld_vl = 1`): the donor
      !! substitution on a plain column.  Same body, same bits.
      integer, intent(in) :: nz
         !! Number of layers in the column; `k = 1` is the bed.
      real(wp), intent(in) :: h_col(nz)
         !! Layer thicknesses (m).
      real(wp), intent(in) :: c_in(nz)
         !! Stored layer concentration.
      real(wp), intent(out) :: c_col(nz)
         !! Layer concentration with fillers replaced by their donor's.
      call rdb_vl_column_conc_l(1, nz, h_col(1), c_in(1), c_col(1))
   end subroutine rdb_vl_column_conc

   pure subroutine rdb_vl_column_conc_l(ld_vl, nz, h_col, c_in, c_col)
      !$acc routine seq
      !! DONOR-SUBSTITUTED concentration of every layer of a column: the
      !! stored `c` on a live layer; on a vanished layer, the concentration of
      !! its DONOR (the nearest live layer above it; the topmost live layer
      !! for a run of fillers that reaches the top of the column).  A column
      !! with no live layer reads `0` throughout.
      !!
      !! The tracer is stored as concentration, so a filler holds a finite
      !! value of its own (the last water it held).  That value is right for
      !! transport (it is weighted by the filler's own thickness) and WRONG
      !! for a consumer that integrates it over a depth the filler does not
      !! occupy (the FV-MOM6 cross-face Boole integral, the BBL stratification):
      !! those read through this substitution.
      integer, intent(in) :: ld_vl
         !! Layer stride: 1 for a plain column, `WS_LANES` for one lane of a
         !! warp-blocked workspace (`rdb_constants :: WS_LANES`), `nx*ny` for
         !! a column of a 3-D field updated in place.
      integer, intent(in) :: nz
         !! Number of layers in the column; `k = 1` is the bed.
      real(wp), intent(in) :: h_col((nz - 1)*ld_vl + 1)
         !! Layer thicknesses (m), layer `k` at `(k - 1)*ld_vl + 1`.  Declared
         !! to the last element read, so a strided column of a 3-D field
         !! (`ld_vl = nx*ny`, passed `h(i, j, 1)`) conforms for every `(i, j)`.
      real(wp), intent(in) :: c_in((nz - 1)*ld_vl + 1)
         !! Stored layer concentration, same layout.
      real(wp), intent(inout) :: c_col((nz - 1)*ld_vl + 1)
         !! Layer concentration with fillers replaced by their donor's.  `inout`,
         !! not `out`: a strided dummy spans the other columns' elements between
         !! its strides, which `intent(out)` would make undefined on entry — in a
         !! `do concurrent` over columns, another iteration's data.
      integer :: k_vl, k_top_vl, k_don_vl

      k_top_vl = 0
      do k_vl = nz, 1, -1
         if (h_col((k_vl - 1)*ld_vl + 1) > H_VANISHED) then
            k_top_vl = k_vl
            exit
         end if
      end do
      if (k_top_vl == 0) then
         do k_vl = 1, nz
            c_col((k_vl - 1)*ld_vl + 1) = 0.0_wp
         end do
         return
      end if
      ! Walk DOWN: `k_don_vl` is the nearest live layer above `k_vl` — or the
      ! topmost live layer while the walk is still in the run above it.
      k_don_vl = k_top_vl
      do k_vl = nz, 1, -1
         if (h_col((k_vl - 1)*ld_vl + 1) > H_VANISHED) then
            c_col((k_vl - 1)*ld_vl + 1) = c_in((k_vl - 1)*ld_vl + 1)
            k_don_vl = k_vl
         else
            c_col((k_vl - 1)*ld_vl + 1) = c_in((k_don_vl - 1)*ld_vl + 1)
         end if
      end do
   end subroutine rdb_vl_column_conc_l
