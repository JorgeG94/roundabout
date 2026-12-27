!! Tripolar north-fold seam-exchange helpers for the ocean dyn-core.
module rdb_ocean_fold
   !! Discrete tripolar north-fold exchange (Murray 1996), LOCAL to the tile holding the whole fold
   !! row. Pure seam operators; orchestration is in `rdb_ocean_fold_apply`.
   !!
   !! Exact only on the north-edge tile of a north-south split (`bc%north_fold`, `has_north`; needs
   !! `nghost+1` rows). An east-west split routes through `rdb_ocean_fold_exchange` instead.
   !!
   !! Stagger (T-cell (i,j) = [i-1,i]x[j-1,j]): T `h` at centre, Cu `u` WEST face, Cv `v` SOUTH
   !! face, Bu `q` SW corner. Fold line y = nj; (x,y) maps to (ni-x, 2nj-y) by a 180 deg rotation:
   !! true vectors NEGATE, scalars and pseudoscalar vorticity COPY.
   !!
   !! Storage maps: `i' = 2ng+ni+1-i` (T, v) or `2ng+ni+2-i` (u, corner); `j' = 2ng+2nj+1-j` (T, u)
   !! or `2ng+2nj+2-j` (v, corner). T and u never lie on the fold line (pure halo fill of rows j >
   !! ng+nj).
   !!
   !! v and corners have a row ON the fold line, storage row `ng+nj+1` (the NORTH face of the last
   !! physical T-row). MOM6's NORTH-face rule, one row off, would antisymmetrise an interior face
   !! and leak mass across the fold.
   !!
   !! Duplicated DOF on that row: slots i and i' are one physical face or vertex. The projection
   !! enforces `v(i) = -v(i')` and `q(i) = q(i')` by overwriting the WEST half from the east mirror,
   !! so the cross-fold flux telescopes. Self-conjugate slots: v at `(ni+1)/2` for odd `ni` (zero);
   !! corners at `c = ni/2+1` and `c = 1` (bipoles, vector components zero).
   !!
   !! Caller ordering (MANDATORY): periodic-x wrap FIRST, then the fold. All helpers stay `pure` +
   !! `do concurrent`.
   use rdb_constants, only: wp
   implicit none
   private

   ! Rank-generic public API: each generic resolves at compile time to the
   ! 2D or 3D specific by array rank (static dispatch, GPU-safe, no vtable).
   public :: fold_north_centre
   public :: fold_north_u_face
   public :: fold_north_v_face
   public :: fold_north_face_pair_2d
   public :: fold_north_corner

   interface fold_north_centre
      module procedure fold_north_centre_2d, fold_north_centre_3d
   end interface fold_north_centre

   interface fold_north_u_face
      module procedure fold_north_u_face_2d, fold_north_u_face_3d
   end interface fold_north_u_face

   interface fold_north_v_face
      module procedure fold_north_v_face_2d, fold_north_v_face_3d
   end interface fold_north_v_face

   interface fold_north_corner
      module procedure fold_north_corner_2d
   end interface fold_north_corner

contains

   ! ================================================================
   ! T-stagger (cell centre): pure halo-fill, rows j > nj.
   !   i' = ni+1-i   (storage: i' = 2*nghost+ni+1 - i)
   !   j' = 2nj-j+1  (storage: j' = 2*nghost+2*nj+1 - j)
   ! Scalars copy unchanged (no sign flip).
   ! ================================================================

   pure subroutine fold_north_centre_2d(fld, nx_total, ny_total, &
                                        nx_phys, ny_phys, nghost, negate)
      !! Fill the north halo of a 2D cell-centred field by the T-fold.
      integer, intent(in) :: nx_total, ny_total, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx_total, ny_total)
      logical, intent(in), optional :: negate
         !! DEFAULT `.false.` (a scalar copy, bit-identical), UNLIKE the u- and v-face folds below whose `negate`
         !! defaults to `.true.` (a face field is a normal component).  `.true.`: a true-vector component
         !! held at cell centres (the ice's T-cell wind stress), which changes sign across the fold.

      integer :: i, j, isum, jsum, j_lo
      real(wp) :: sgn

      sgn = 1.0_wp
      if (present(negate)) then
         if (negate) sgn = -1.0_wp
      end if
      isum = 2*nghost + nx_phys + 1
      jsum = 2*nghost + 2*ny_phys + 1
      j_lo = nghost + ny_phys + 1   ! first north halo row (storage)

      do concurrent(j=j_lo:ny_total, i=1:nx_total)
         fld(i, j) = sgn*fld(isum - i, jsum - j)
      end do
   end subroutine fold_north_centre_2d

   pure subroutine fold_north_centre_3d(fld, nx_total, ny_total, nz, &
                                        nx_phys, ny_phys, nghost, negate)
      !! 3D T-fold halo-fill — identical per level.
      integer, intent(in) :: nx_total, ny_total, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx_total, ny_total, nz)
      logical, intent(in), optional :: negate
         !! As the 2-D kernel.
         !! Cell-centred 3D field, shape (nx_total, ny_total, nz).

      integer :: i, j, k, isum, jsum, j_lo
      real(wp) :: sgn

      sgn = 1.0_wp
      if (present(negate)) then
         if (negate) sgn = -1.0_wp
      end if
      isum = 2*nghost + nx_phys + 1
      jsum = 2*nghost + 2*ny_phys + 1
      j_lo = nghost + ny_phys + 1

      do concurrent(k=1:nz, j=j_lo:ny_total, i=1:nx_total)
         fld(i, j, k) = sgn*fld(isum - i, jsum - j, k)
      end do
   end subroutine fold_north_centre_3d

   ! ================================================================
   ! u-stagger (Cu, x-face, extent nx_total+1): halo-fill rows j > nj.
   !   f' = ni+2-f  (storage: f' = 2*nghost+ni+2 - f)  [sym storage]
   !   j' = 2nj-j+1
   ! True vector component → NEGATE across the fold.
   ! ================================================================

   pure subroutine fold_north_u_face_2d(u, nx_face, ny_total, &
                                        nx_phys, ny_phys, nghost, negate)
      !! Fill the north halo of a 2D x-face (Cu) field.  Sign-flipped by
      !! default (`negate` absent / `.true.`, the true-vector contract —
      !! wind stress, velocity).  `negate=.false.` copies instead: for a
      !! SCALAR carried on a u-face (e.g. the viscous remnant `visc_rem_u`
      !! — a fraction, not a flux component), the 180-degree fold rotation
      !! still swaps which side of the seam the value sits on, but the
      !! value itself does not change sign (see `fold_north_corner_2d`'s
      !! `negate` for the matching corner-stagger contract).
      integer, intent(in) :: nx_face, ny_total, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: u(nx_face, ny_total)
         !! x-face field, shape (nx_total+1, ny_total).
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector component; `.false.` = scalar.

      integer :: i, j, fsum, jsum, j_lo
      real(wp) :: sgn

      sgn = -1.0_wp
      if (present(negate)) then
         if (.not. negate) sgn = 1.0_wp
      end if
      fsum = 2*nghost + nx_phys + 2
      jsum = 2*nghost + 2*ny_phys + 1
      j_lo = nghost + ny_phys + 1

      do concurrent(j=j_lo:ny_total, i=1:nx_face)
         u(i, j) = sgn*u(fsum - i, jsum - j)
      end do
   end subroutine fold_north_u_face_2d

   pure subroutine fold_north_u_face_3d(u, nx_face, ny_total, nz, &
                                        nx_phys, ny_phys, nghost, negate)
      !! 3D x-face (Cu) north-halo fill, per-level identical.  See the 2D
      !! twin for the `negate` (vector vs. scalar) contract.
      integer, intent(in) :: nx_face, ny_total, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: u(nx_face, ny_total, nz)
         !! x-face 3D field, shape (nx_total+1, ny_total, nz).
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector component; `.false.` = scalar.

      integer :: i, j, k, fsum, jsum, j_lo
      real(wp) :: sgn

      sgn = -1.0_wp
      if (present(negate)) then
         if (.not. negate) sgn = 1.0_wp
      end if
      fsum = 2*nghost + nx_phys + 2
      jsum = 2*nghost + 2*ny_phys + 1
      j_lo = nghost + ny_phys + 1

      do concurrent(k=1:nz, j=j_lo:ny_total, i=1:nx_face)
         u(i, j, k) = sgn*u(fsum - i, jsum - j, k)
      end do
   end subroutine fold_north_u_face_3d

   ! ================================================================
   ! v-stagger (Cv, SOUTH y-face): TWO operations.
   !   (1) halo-fill rows j > j_fold (reflected + negated):
   !         i' = ni+1-i, j' = 2nj+2-j  (storage j' = 2*nghost+2*nj+2 - j)
   !   (2) ON-LINE projection at j = j_fold (= nghost+nj+1, the north face
   !       of the last physical T-row):
   !         v(i,j_fold) = -v(i', j_fold), i' = ni+1-i
   !       overwrite the WEST half (and its periodic ghost images) from the
   !       negated east-mirror; self-fixed column (odd ni) → 0.
   ! ================================================================

   pure subroutine fold_north_v_face_2d(v, nx_total, ny_face, &
                                        nx_phys, ny_phys, nghost, negate)
      !! 2D y-face (Cv) fold: north-halo fill + on-line antisymmetric
      !! projection at the fold row.  Used for the barotropic `bt_vbt`
      !! field in the BT fast loop.  `negate` (default `.true.`, see the
      !! u-face twin) selects true-vector (sign flip + self-conjugate
      !! zero) vs. scalar (copy + self-conjugate left unchanged, matching
      !! `fold_north_corner_2d`'s scalar contract) — a scalar on a v-face
      !! (e.g. `visc_rem_v`) is the SAME physical attribute of the SAME
      !! face seen from both sides of the seam, so the duplicated DOF at
      !! the fold line must agree, not cancel.
      integer, intent(in) :: nx_total, ny_face, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: v(nx_total, ny_face)
         !! y-face 2D field, shape (nx_total, ny_total+1).
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector component; `.false.` = scalar.

      integer :: i, j, isum, jsum, j_fold, i_lo, p, pm
      real(wp) :: sgn
      logical :: negate_l

      negate_l = .true.
      if (present(negate)) negate_l = negate
      sgn = merge(-1.0_wp, 1.0_wp, negate_l)
      isum = 2*nghost + nx_phys + 1
      jsum = 2*nghost + 2*ny_phys + 2   ! v is SOUTH-face: y = j-1
      j_fold = nghost + ny_phys + 1     ! north face of the last T-row
      i_lo = nghost + 1

      ! (1) Halo rows strictly beyond the fold row.
      do concurrent(j=j_fold + 1:ny_face, i=1:nx_total)
         v(i, j) = sgn*v(isum - i, jsum - j)
      end do

      ! (2) On-line projection at j = j_fold, over EVERY storage column
      !     (periodic ghosts included, so the row stays periodic-consistent
      !     without a second wrap): a column whose physical index p lies in
      !     the west half takes sgn*(the east mirror p' = ni+1-p); the east
      !     half is the (read-only) source.  Self-conjugate column: zeroed
      !     for a vector (v = -v ⇒ 0), left as is for a scalar.
      do concurrent(i=1:nx_total) local(p, pm)
         p = modulo(i - i_lo, nx_phys) + 1
         pm = nx_phys + 1 - p
         if (p < pm) then
            v(i, j_fold) = sgn*v(nghost + pm, j_fold)
         else if (p == pm .and. negate_l) then
            v(i, j_fold) = 0.0_wp
         end if
      end do
   end subroutine fold_north_v_face_2d

   subroutine fold_north_face_pair_2d(u, v, nx_total, ny_total, nx_phys, ny_phys, nghost, negate)
      !! `fold_north_u_face_2d` on `u` and `fold_north_v_face_2d` on `v` in ONE launch instead of
      !! three.  Safe to fuse: every source is a row strictly south of the fold line, or the east
      !! half of the fold line itself, and the loop writes neither.  Queued on async(1) and NOT
      !! waited for: the caller syncs with `!$acc wait(1)`.
      integer, intent(in) :: nx_total, ny_total, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: u(nx_total + 1, ny_total)
         !! x-face field.
      real(wp), intent(inout) :: v(nx_total, ny_total + 1)
         !! y-face field.
      logical, intent(in) :: negate
         !! `.true.` = true-vector pair (sign flip); `.false.` = scalar pair.

      integer :: i, g, p, pm, j_top, j_fold
      real(wp) :: sgn

      sgn = merge(-1.0_wp, 1.0_wp, negate)
      j_top = nghost + ny_phys     ! last physical T-row
      j_fold = j_top + 1           ! its north face: the fold line

      !$acc kernels async(1)
      do concurrent(g=1:nghost, i=1:nx_total + 1) local(p, pm)
         ! u ghost rows, reflected about the fold line
         u(i, j_top + g) = sgn*u(2*nghost + nx_phys + 2 - i, j_top + 1 - g)
         if (i <= nx_total) then
            ! v ghost rows
            v(i, j_fold + g) = sgn*v(2*nghost + nx_phys + 1 - i, j_fold - g)
            ! v on the fold line: the west half takes its east mirror
            if (g == 1) then
               p = modulo(i - nghost - 1, nx_phys) + 1
               pm = nx_phys + 1 - p
               if (p < pm) then
                  v(i, j_fold) = sgn*v(nghost + pm, j_fold)
               else if (p == pm .and. negate) then
                  v(i, j_fold) = 0.0_wp
               end if
            end if
         end if
      end do
      !$acc end kernels
   end subroutine fold_north_face_pair_2d

   pure subroutine fold_north_v_face_3d(v, nx_total, ny_face, nz, &
                                        nx_phys, ny_phys, nghost, negate)
      !! 3D y-face (Cv) fold: north-halo fill + on-line antisymmetric
      !! projection at the fold row.  See the 2D twin for the `negate`
      !! (vector vs. scalar) contract.
      integer, intent(in) :: nx_total, ny_face, nz, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: v(nx_total, ny_face, nz)
         !! y-face 3D field, shape (nx_total, ny_total+1, nz).
      logical, intent(in), optional :: negate
         !! `.true.` (default) = true-vector component; `.false.` = scalar.

      integer :: i, j, k, isum, jsum, j_fold, i_lo, p, pm
      real(wp) :: sgn
      logical :: negate_l

      negate_l = .true.
      if (present(negate)) negate_l = negate
      sgn = merge(-1.0_wp, 1.0_wp, negate_l)
      isum = 2*nghost + nx_phys + 1
      jsum = 2*nghost + 2*ny_phys + 2    ! v is SOUTH-face: y = j-1
      j_fold = nghost + ny_phys + 1      ! the self-conjugate fold row
      i_lo = nghost + 1                  ! first physical column

      ! (1) Halo rows strictly beyond the fold row.
      do concurrent(k=1:nz, j=j_fold + 1:ny_face, i=1:nx_total)
         v(i, j, k) = sgn*v(isum - i, jsum - j, k)
      end do

      ! (2) On-line projection at j = j_fold (see the 2D twin): every
      !     storage column whose physical index p is in the west half
      !     takes sgn*(its east mirror p' = ni+1-p); the self-conjugate
      !     column (odd ni only) is zeroed for a vector, left as is for a
      !     scalar; the east half is the read-only source, so the kernel
      !     is race-free.
      do concurrent(k=1:nz, i=1:nx_total) local(p, pm)
         p = modulo(i - i_lo, nx_phys) + 1
         pm = nx_phys + 1 - p
         if (p < pm) then
            v(i, j_fold, k) = sgn*v(nghost + pm, j_fold, k)
         else if (p == pm .and. negate_l) then
            v(i, j_fold, k) = 0.0_wp
         end if
      end do
   end subroutine fold_north_v_face_3d

   ! ================================================================
   ! corner-stagger (Bu, SW corner; vorticity / PV / f): on-line
   ! self-conjugate row + north halos.  Symmetric storage (extent nx_total+1):
   !   c' = ni+2-c, j' = 2nj+2-j (halo) / fold row at j = nghost+nj+1.
   ! negate=.true. for true-vector corner components; negate=.false. for
   ! scalars (vorticity is a pseudoscalar — invariant here, so it copies).
   ! ================================================================

   pure subroutine fold_north_corner_2d(fld, nx_face, ny_face, &
                                        nx_phys, ny_phys, nghost, negate)
      !! 2D Bu-corner fold: north-halo fill + on-line projection.
      integer, intent(in) :: nx_face, ny_face, nx_phys, ny_phys, nghost
      real(wp), intent(inout) :: fld(nx_face, ny_face)
         !! Corner field, shape (nx_total+1, ny_total+1).
      logical, intent(in) :: negate
         !! .true. → negate (true-vector component); .false. → copy (scalar
         !! / pseudoscalar vorticity).

      integer :: i, j, fsum, jsum, j_fold, i_lo, p, pm
      real(wp) :: sgn

      fsum = 2*nghost + nx_phys + 2
      jsum = 2*nghost + 2*ny_phys + 2   ! corner is SW: y = j-1
      j_fold = nghost + ny_phys + 1
      i_lo = nghost + 1
      sgn = merge(-1.0_wp, 1.0_wp, negate)

      ! Halo rows strictly beyond the fold row.
      do concurrent(j=j_fold + 1:ny_face, i=1:nx_face)
         fld(i, j) = sgn*fld(fsum - i, jsum - j)
      end do

      ! On-line projection at j = j_fold over EVERY storage column
      ! (periodic ghosts included).  Physical corner index p ∈ 1..ni
      ! (c = ni+1 is the periodic image of c = 1); mirror p' = ni+2-p
      ! modulo ni.  The two self-conjugate corners p = 1 and p = ni/2+1 are
      ! the bipoles: a vector component is zeroed there, a scalar is left
      ! as is.  West-half columns take sgn*mirror; the east half is the
      ! read-only source.
      do concurrent(i=1:nx_face) local(p, pm)
         p = modulo(i - i_lo, nx_phys) + 1
         pm = modulo(nx_phys + 1 - p, nx_phys) + 1
         if (p < pm) then
            fld(i, j_fold) = sgn*fld(nghost + pm, j_fold)
         else if (p == pm .and. negate) then
            fld(i, j_fold) = 0.0_wp
         end if
      end do
   end subroutine fold_north_corner_2d

end module rdb_ocean_fold
