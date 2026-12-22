!! Landfast-ice history diagnostics (`[ocean.ice_fast]`; roundabout-original).
module rdb_ocean_diag_ice_fast
   !! The fills behind the `fast_*` history names. Quantities of the last ice step, averaged over the output window
   !! by the diagnostic manager (`DIAG_OP_MEAN`), except `fast_ind` and `fast_prod`, which change once a day.
   !!
   !! `fast_ind`: landfast indicator, 0 or 1. `fast_hold`: 1 where the ice of a flagged cell is stopped, so its
   !! window mean is the fraction of time stopped; subtracting it from `fast_ind` leaves the landfast ice that
   !! formed outside the flagged footprint. `fast_hi` [m]: ice volume per cell area in stopped cells, 0 elsewhere
   !! (their ice only grows and melts in place; divide by `fast_hold` for the mean where stopped). `fast_map`:
   !! landfast fraction of the observed map; `fast_open`: open-water fraction of a flagged cell, the area where the
   !! map has landfast ice and the model none.
   !! `fast_taux`/`fast_tauy` [N m-2]: force per cell area the ice puts on the solid earth through the stopped cells
   !! (not the reaction of the coast), along the grid axes; `sum(area*tau)` is the total of the face forces.
   !! `fast_prod` [cm/day]: ice grown on the last completed day where its mean concentration was below
   !! `polynya_aice_max`.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp
   use rdb_ocean_state, only: ocean_state_t
   use rdb_ice_fast_ind, only: fast_count_days
   use rdb_ocean_diag_ice_cice, only: cice_scaled_impl, MPS_TO_CMPDAY
   implicit none
   private

   public :: fast_fill
   public :: FD_IND, FD_HOLD, FD_HI, FD_MAP, FD_OPEN, FD_TAUX, FD_TAUY, FD_PROD

   integer, parameter :: FD_IND = 1, FD_HOLD = 2, FD_HI = 3, FD_MAP = 4, FD_OPEN = 5, FD_TAUX = 6, FD_TAUY = 7, &
                         FD_PROD = 8
      !! Which diagnostic `fast_fill` computes.

contains

   subroutine fast_fill(state, id, buf)
      !! Fill `buf(:, :, 1)` with diagnostic `id` (`FD_*`); NaN on land and ghosts. Registered only while the slot
      !! it reads is live, so there is no inactive branch.
      type(ocean_state_t), intent(in) :: state
      integer, intent(in) :: id
      real(wp), intent(inout) :: buf(:, :, :)
      integer :: nx, ny

      nx = state%ice%cice%nx
      ny = state%ice%cice%ny
      select case (id)
      case (FD_IND)
         call ind_impl(nx, ny, state%icec%fast_ind%window, state%icec%fast_ind%days, state%metrics%wet_T, &
                       state%icec%fast_ind%hist, buf)
      case (FD_HOLD)
         call held_impl(nx, ny, state%ice%cice%p%c%puny, state%metrics%wet_T, state%icec%fast%fast_T, &
                        state%ice%cice%aice, state%ice%cice%vice, .false., buf)
      case (FD_HI)
         call held_impl(nx, ny, state%ice%cice%p%c%puny, state%metrics%wet_T, state%icec%fast%fast_T, &
                        state%ice%cice%aice, state%ice%cice%vice, .true., buf)
      case (FD_MAP)
         call cice_scaled_impl(nx, ny, state%metrics%wet_T, state%icec%fast%map_frac, 1.0_wp, buf)
      case (FD_OPEN)
         call open_impl(nx, ny, state%metrics%wet_T, state%icec%fast%fast_T, state%ice%cice%aice, buf)
      case (FD_TAUX)
         call face_to_T_impl(nx, ny, 1, 0, state%metrics%wet_T, state%ice_cgrid%tarea, state%ice_cgrid%earea, &
                             state%icec%fast%groundE, buf)
      case (FD_TAUY)
         call face_to_T_impl(nx, ny, 0, 1, state%metrics%wet_T, state%ice_cgrid%tarea, state%ice_cgrid%narea, &
                             state%icec%fast%groundN, buf)
      case (FD_PROD)
         call cice_scaled_impl(nx, ny, state%metrics%wet_T, state%icec%fast_ind%prod, MPS_TO_CMPDAY, buf)
      case default
         error stop "fast_fill: unknown diagnostic id"
      end select
   end subroutine fast_fill

   pure subroutine ind_impl(nx, ny, window, days, wet_T, hist, buf)
      !! 1 where at least `days` bits of the history are set, else 0; NaN on land/ghost.
      integer, intent(in) :: nx, ny, window, days
      real(wp), intent(in) :: wet_T(nx, ny), hist(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = 0.0_wp
            if (fast_count_days(hist(i, j), window) >= days) buf(i, j, 1) = 1.0_wp
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine ind_impl

   pure subroutine held_impl(nx, ny, puny, wet_T, fast_T, aice, vice, volume, buf)
      !! On flagged cells that carry ice, 1 (or the ice volume with `volume`); 0 on other wet cells.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: puny
      real(wp), intent(in) :: wet_T(nx, ny), fast_T(nx, ny), aice(nx, ny), vice(nx, ny)
      logical, intent(in) :: volume
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = 0.0_wp
            if (fast_T(i, j) > 0.5_wp .and. aice(i, j) > puny) then
               buf(i, j, 1) = 1.0_wp
               if (volume) buf(i, j, 1) = vice(i, j)
            end if
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine held_impl

   pure subroutine open_impl(nx, ny, wet_T, fast_T, aice, buf)
      !! `1 - aice` on flagged cells, 0 on other wet cells.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny), fast_T(nx, ny), aice(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = 0.0_wp
            if (fast_T(i, j) > 0.5_wp) buf(i, j, 1) = 1.0_wp - aice(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine open_impl

   pure subroutine face_to_T_impl(nx, ny, di, dj, wet_T, tarea, farea, f, buf)
      !! Half of each of the two face forces of a cell (the faces `(i,j)` and `(i-di,j-dj)` in the solver's face
      !! index) over the cell area, so the area sum over the cells is that over the faces.
      integer, intent(in) :: nx, ny, di, dj
      real(wp), intent(in) :: wet_T(nx, ny), tarea(nx, ny), farea(nx, ny), f(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill, cadence-bounded
      integer :: i, j, nxl, nyl, im, jm
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl) local(im, jm)
         if (wet_T(i, j) > 0.5_wp .and. tarea(i, j) > 0.0_wp) then
            im = max(i - di, 1)
            jm = max(j - dj, 1)
            buf(i, j, 1) = 0.5_wp*(farea(i, j)*f(i, j) + farea(im, jm)*f(im, jm))/tarea(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine face_to_T_impl

end module rdb_ocean_diag_ice_fast
