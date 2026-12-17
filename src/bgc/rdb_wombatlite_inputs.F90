!! WOMBAT-lite external inputs: runoff loads, virtual fluxes and the atmospheric CO2 series (kernels and helpers).
module rdb_wombatlite_inputs
   !! Wiring adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0, see
   !! LICENSES/CC-BY-4.0-WOMBAT-lite.txt); the numbers are the OM3 configuration's. Three inputs reach the
   !! tracers through the surface, all assembled in the WOMBAT-lite slot (no field is added to
   !! `ocean_surface_flux_t`) and deposited by `ocean_wombatlite_source` into the first live layer after the source
   !! step, before the implicit vertical solve, the way the air-sea gas flux is (`rdb_wombatlite_gasex`):
   !!
   !!   * runoff loads: liquid runoff carries `no3`, `det`, `dic`, `alk` at fixed concentrations `c_x` (mol kg-1):
   !!     `F_x = c_x * lrunoff` (mol m-2 s-1, `lrunoff` in kg m-2 s-1; frozen runoff carries nothing). `lrunoff` is
   !!     the mean over the steps of the thermo interval (`wl_loads_accumulate_impl`, the running mean `acc <- acc +
   !!     (x - acc) w`, `w = dt/(t_acc + dt)`, bitwise the direct value at ratio 1): the surface flux slot holds
   !!     only the closing step's sample at the time of the source call. The runoff WATER (fresh-water mass step,
   !!     from the previous finalize's `fw_net`) and this LOAD window are offset by one step: with time-varying
   !!     runoff the added water carries `runoff_*` only to within that offset.
   !!   * virtual fluxes: `no3`, `dic`, `alk` (not `det`), `F_x = s (x_global / sal_global) F_restore`, `F_restore`
   !!     (g salt m-2 s-1) the file SSS restoring's salt flux after its net-zero adjustment, `s = virtual_flux_scale`.
   !!     `ocean_sss_restore_apply` exports it into `wl%vf_restore` (`sss_export_impl`, just before its own deposit,
   !!     from the same state); the restore and the source run once per interval in one call chain on both thermo
   !!     paths, so nothing is accumulated. The unit of the reference's salt flux (g or kg) is unverified: `s`
   !!     carries it. Net-zero restoring makes each virtual flux integrate to zero (a global redistribution).
   !!   * the atmospheric CO2 series (`wl_co2_interp`): linear in absolute time, read once per source call at the
   !!     middle of the forcing window it consumes (the gas-input window) from a host table (`rdb_wombatlite_co2_file`); the scalar replaces `xco2`.
   !!
   !! Owned cells only; a layer at or below `H_VANISHED` refuses the deposit (`rdb_conc_add_source`), and a column
   !! with no live water is skipped by `rdb_vl_first_live`.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp, H_VANISHED, H_DIV_EPS
   use rdb_calendar, only: date_t, parse_date, parse_time_units, date_to_seconds_since
   implicit none
   private

   public :: wl_loads_accumulate_impl, wl_loads_flux_impl, wl_loads_deposit_impl
   public :: wl_co2_interp, wl_co2_axis_seconds, wl_co2_span_check

contains

   subroutine wl_loads_accumulate_impl(nx, ny, is, ie, js, je, w, lrunoff, acc)
      !! Fold one step's liquid runoff into the window mean of the owned cells: `acc <- acc + (lrunoff - acc) w`,
      !! `w = dt/(t_acc + dt)` (the caller advances `t_acc`). At `w = 1` into a zeroed mean the result is `lrunoff`
      !! itself. Non-finite input propagates.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: w
      real(wp), intent(in) :: lrunoff(nx, ny)
      real(wp), intent(inout) :: acc(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         acc(i, j) = acc(i, j) + (lrunoff(i, j) - acc(i, j))*w
      end do
   end subroutine wl_loads_accumulate_impl

   subroutine wl_loads_flux_impl(nx, ny, is, ie, js, je, runoff_on, virtual_on, c_no3, c_det, c_dic, c_alk, &
                                 v_no3, v_dic, v_alk, lrunoff, f_restore, f_no3, f_det, f_dic, f_alk)
      !! The four load fluxes (mol m-2 s-1, positive into the ocean) of the owned cells:
      !! `F_x = c_x lrunoff + v_x f_restore`, each part only when its switch is set (`v_x` is `s x_global/sal_global`,
      !! formed on the host); `det` has no virtual part. A switch that is off contributes exactly 0, so a flux of
      !! one input alone is bitwise that input's.
      integer, intent(in) :: nx, ny, is, ie, js, je
      logical, intent(in) :: runoff_on, virtual_on
      real(wp), intent(in) :: c_no3, c_det, c_dic, c_alk, v_no3, v_dic, v_alk
      real(wp), intent(in) :: lrunoff(nx, ny), f_restore(nx, ny)
      real(wp), intent(inout) :: f_no3(nx, ny), f_det(nx, ny), f_dic(nx, ny), f_alk(nx, ny)
      integer :: i, j
      real(wp) :: a, b

      do concurrent(j=js:je, i=is:ie) local(a, b)
         a = 0.0_wp
         b = 0.0_wp
         if (runoff_on) a = lrunoff(i, j)
         if (virtual_on) b = f_restore(i, j)
         f_no3(i, j) = 0.0_wp
         f_det(i, j) = 0.0_wp
         f_dic(i, j) = 0.0_wp
         f_alk(i, j) = 0.0_wp
         if (runoff_on) then
            f_no3(i, j) = c_no3*a
            f_det(i, j) = c_det*a
            f_dic(i, j) = c_dic*a
            f_alk(i, j) = c_alk*a
         end if
         if (virtual_on) then
            f_no3(i, j) = f_no3(i, j) + v_no3*b
            f_dic(i, j) = f_dic(i, j) + v_dic*b
            f_alk(i, j) = f_alk(i, j) + v_alk*b
         end if
      end do
   end subroutine wl_loads_flux_impl

   subroutine wl_loads_deposit_impl(nx, ny, nz, is, ie, js, je, dt, rho0, dep_det, h, k_top, f_no3, f_det, f_dic, &
                                    f_alk, no3, det, dic, alk)
      !! Add the fluxes to `no3`, `dic`, `alk` (and `det` when `dep_det`) of the first live layer from the top of
      !! every owned column, `c + F dt / (Rho_0 h)` (`rdb_conc_add_source`: a layer at or below `H_VANISHED` refuses).
      !! Explicit, before the implicit vertical diffusion.
      integer, intent(in) :: nx, ny, nz, is, ie, js, je
      real(wp), intent(in) :: dt, rho0
      logical, intent(in) :: dep_det
      real(wp), intent(in) :: h(nx, ny, nz)
      integer, intent(in) :: k_top(nx, ny)
      real(wp), intent(in) :: f_no3(nx, ny), f_det(nx, ny), f_dic(nx, ny), f_alk(nx, ny)
      real(wp), intent(inout) :: no3(nx, ny, nz), det(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz)
      integer :: i, j, kt

      do concurrent(j=js:je, i=is:ie) local(kt)
         kt = rdb_vl_first_live(nx, ny, nz, h, i, j, k_top(i, j))
         no3(i, j, kt) = rdb_conc_add_source(no3(i, j, kt), h(i, j, kt), f_no3(i, j)*dt/rho0)
         if (dep_det) det(i, j, kt) = rdb_conc_add_source(det(i, j, kt), h(i, j, kt), f_det(i, j)*dt/rho0)
         dic(i, j, kt) = rdb_conc_add_source(dic(i, j, kt), h(i, j, kt), f_dic(i, j)*dt/rho0)
         alk(i, j, kt) = rdb_conc_add_source(alk(i, j, kt), h(i, j, kt), f_alk(i, j)*dt/rho0)
      end do
   end subroutine wl_loads_deposit_impl

   pure subroutine wl_co2_interp(n, t, v, tq, x, oor)
      !! Value of the series `(t, v)` (`n` records, `t` strictly increasing) at `tq`: linear in `t` between the
      !! records, exactly `v(k)` at `t(k)`, the end value outside. `oor` is -1 before the first record, +1 after the
      !! last, else 0 (the caller decides whether that is an error). `n < 1`: quiet NaN.
      integer, intent(in) :: n
      real(wp), intent(in) :: t(n), v(n)
      real(wp), intent(in) :: tq
      real(wp), intent(out) :: x
      integer, intent(out) :: oor
      integer :: lo, hi, mid
      real(wp) :: w

      oor = 0
      if (n < 1) then
         x = ieee_value(1.0_wp, ieee_quiet_nan)
         return
      end if
      if (tq <= t(1)) then
         x = v(1)
         if (tq < t(1)) oor = -1
         return
      end if
      if (tq >= t(n)) then
         x = v(n)
         if (tq > t(n)) oor = 1
         return
      end if
      ! Largest lo with t(lo) <= tq < t(hi), hi = lo + 1.
      lo = 1
      hi = n
      do while (hi - lo > 1)
         mid = (lo + hi)/2
         if (t(mid) <= tq) then
            lo = mid
         else
            hi = mid
         end if
      end do
      w = (tq - t(lo))/(t(hi) - t(lo))
      x = v(lo) + w*(v(hi) - v(lo))
   end subroutine wl_co2_interp

   pure subroutine wl_co2_axis_seconds(n, raw, units, start_date, t, ok)
      !! A CF time axis `raw` (`n` records, CF `units` "<unit> since <date>") as seconds since `start_date`
      !! (`[time] start_date`, a proleptic-Gregorian date): the axis's reference date and unit go through
      !! `rdb_calendar`, so month lengths and leap years are exact and the stamps (1 January, mid-year, mid-month)
      !! do not matter. `ok = .false.` (and `t` zero) on an unparsable unit or date.
      integer, intent(in) :: n
      real(wp), intent(in) :: raw(n)
      character(len=*), intent(in) :: units, start_date
      real(wp), intent(out) :: t(n)
      logical, intent(out) :: ok
      type(date_t) :: epoch, file_epoch
      real(wp) :: unit_s, off
      logical :: ok_u, ok_s

      t = 0.0_wp
      call parse_date(start_date, epoch, ok_s)
      call parse_time_units(units, unit_s, file_epoch, ok_u)
      ok = ok_s .and. ok_u
      if (.not. ok) return
      off = date_to_seconds_since(file_epoch, epoch)
      t = off + raw*unit_s
   end subroutine wl_co2_axis_seconds

   pure subroutine wl_co2_span_check(n, t, t_end, status)
      !! Does the run span `[0, t_end]` (seconds since `start_date`; a restart resumes inside it) lie inside the
      !! table? `status` 0 yes, -1 the first record is after the start, +1 the last record is before the end,
      !! 2 both, -2 the table is empty.
      integer, intent(in) :: n
      real(wp), intent(in) :: t(n)
      real(wp), intent(in) :: t_end
      integer, intent(out) :: status

      status = 0
      if (n < 1) then
         status = -2
         return
      end if
      if (t(1) > 0.0_wp) status = -1
      if (t(n) < t_end) status = merge(2, 1, status == -1)
   end subroutine wl_co2_span_check

#include "rdb_vanished_layer.inc"
#include "rdb_tracer_conc.inc"

end module rdb_wombatlite_inputs
