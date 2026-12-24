!! Atmosphere inputs of the CICE-port ice thermodynamics and dynamics: the per-cell
!! forcing the vertical thermodynamics reads, the T-averaged ice velocity of the
!! high-frequency wind stress, and the T-point wind stress handed to the C-grid
!! dynamics at its faces.  Roundabout-original code (no upstream ancestry): the
!! formulas are the standard ones named below.
module rdb_ice_atm_inputs
   !! **What it builds** (`ice_atm_prepare_cell_inputs`, one `do concurrent (j, i)` launch
   !! over the owned cells) from the prescribed-atmosphere state of `rdb_atm_state`: `tas` [K],
   !! `huss` [kg/kg], `uas, vas` [m/s, earth-relative], `psl` [Pa], `rlds` [W/m2], `prra`, `prsn`.
   !!
   !!  * `potT = tas*(1e5/psl)^0.286` [K], with `psl` taken as the pressure;
   !!  * `rhoa = psl/(287.058*(1 + 0.608*huss)*tas)` [kg/m3] (ideal gas, virtual temperature);
   !!  * `uatm, vatm`: the earth-relative wind rotated onto the model axes; `Qa = huss`,
   !!    `flw = rlds`, `fsnow = prsn`, `frain = prra`.
   !!
   !! **Units:** kelvin; a degC source passes `tair_offset = 273.15`, added to `tas` first.
   !! **Ocean and ice see different air, on purpose:** the ocean uses `tas` with its own constants
   !! (`R = 287.04`, `0.6078`); the ice uses the potential temperature and the constants above.
   !!
   !! **Land and bad cells.** `hm <= 0.5` is land: outputs are the benign `ICE_ATM_BENIGN_*` values
   !! and the inputs are not read. A wet cell with non-finite inputs, or `tas`/`psl` not positive,
   !! gets the benign outputs and `ICE_ERR_NONFINITE` OR-ed into `ice_err(i, j)`.
   !!
   !! **High-frequency velocity** (`ice_atm_velocity_T`): T-point ice velocity for the relative-wind
   !! stress with `highfreq` (Roberts et al. 2014); land and `amin`-thin cells get 0. Needs `is, js >= 2`.
   !!
   !! **Wind stress to the faces** (`ice_atm_stress_to_faces`): the one T-to-face average,
   !! `S_E = (S_T(i,j) A_T(i,j) + S_T(i+1,j) A_T(i+1,j)) / (2 A_E)`, area-weighted so the total force
   !! is conserved; a land neighbour adds zero, with no renormalisation. `strair_x_T, strair_y_T`
   !! need a valid east and north halo (exchange before the call).
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use rdb_constants, only: wp
   use rdb_ice_errors, only: ICE_ERR_NONFINITE
   use rdb_ice_evp_c, only: evp_wavg2
   implicit none
   private

   public :: ice_atm_prepare_cell_inputs, ice_atm_cell_inputs, ice_atm_heights
   public :: ice_atm_velocity_T, ice_atm_stress_to_faces, ice_atm_grid_rotation
   public :: ICE_ATM_PREF, ICE_ATM_KAPPA_AIR, ICE_ATM_RGAS, ICE_ATM_TVQ, ICE_ATM_ZLVS
   public :: ICE_ATM_BENIGN_POTT, ICE_ATM_BENIGN_RHOA

   real(wp), parameter :: ICE_ATM_PREF = 1.0e5_wp
      !! Reference pressure of the potential temperature [Pa].
   real(wp), parameter :: ICE_ATM_KAPPA_AIR = 0.286_wp
      !! `R/cp` of dry air in the potential-temperature exponent.
   real(wp), parameter :: ICE_ATM_RGAS = 287.058_wp
      !! Gas constant of dry air of the air density [J/kg/K].
   real(wp), parameter :: ICE_ATM_TVQ = 0.608_wp
      !! Virtual-temperature coefficient of the humidity.
   real(wp), parameter :: ICE_ATM_ZLVS = 10.0_wp
      !! Scalar reference height [m] (interim, fixed).
   real(wp), parameter :: ICE_ATM_BENIGN_POTT = 273.15_wp
      !! `potT` of a land or bad cell [K].
   real(wp), parameter :: ICE_ATM_BENIGN_RHOA = 1.0_wp
      !! `rhoa` of a land or bad cell [kg/m3].

#include "rdb_safe_math_consts.inc"

contains

#include "rdb_safe_math_core.inc"
#include "rdb_safe_math_pow.inc"
#include "rdb_safe_math_trig.inc"

   pure subroutine ice_atm_heights(z_wind, zlvl, zlvs, ok)
      !! The reference heights of the thermodynamics: `zlvl = z_wind`, `zlvs = 10`.
      !! `ok` is false for a non-finite or non-positive `z_wind` (the heights are then
      !! returned as zero).  Host setup.
      real(wp), intent(in) :: z_wind
      real(wp), intent(out) :: zlvl, zlvs
      logical, intent(out) :: ok

      ok = ieee_is_finite(z_wind)
      if (ok) ok = z_wind > 0.0_wp
      zlvl = 0.0_wp
      zlvs = 0.0_wp
      if (ok) then
         zlvl = z_wind
         zlvs = ICE_ATM_ZLVS
      end if
   end subroutine ice_atm_heights

   pure subroutine ice_atm_cell_inputs(tas, huss, uas, vas, psl, rlds, prra, prsn, ca, sa, tair_offset, &
                                       potT, rhoa, wind, uatm, vatm, Qa, flw, fsnow, frain, ok)
      !! One wet cell: the formulas of the module header on scalars.  `ok` is false on a
      !! non-finite input or a non-positive temperature/pressure, with every output the
      !! benign value.
      !$omp declare target
      real(wp), intent(in) :: tas, huss, uas, vas, psl, rlds, prra, prsn, ca, sa, tair_offset
      real(wp), intent(out) :: potT, rhoa, wind, uatm, vatm, Qa, flw, fsnow, frain
      logical, intent(out) :: ok
      real(wp) :: tk

      potT = ICE_ATM_BENIGN_POTT
      rhoa = ICE_ATM_BENIGN_RHOA
      wind = 0.0_wp
      uatm = 0.0_wp
      vatm = 0.0_wp
      Qa = 0.0_wp
      flw = 0.0_wp
      fsnow = 0.0_wp
      frain = 0.0_wp
      ok = ieee_is_finite(tas) .and. ieee_is_finite(huss) .and. ieee_is_finite(uas) .and. ieee_is_finite(vas) &
           .and. ieee_is_finite(psl) .and. ieee_is_finite(rlds) .and. ieee_is_finite(prra) &
           .and. ieee_is_finite(prsn) .and. ieee_is_finite(ca) .and. ieee_is_finite(sa) &
           .and. ieee_is_finite(tair_offset)
      if (.not. ok) return
      tk = tas + tair_offset
      ok = tk > 0.0_wp .and. psl > 0.0_wp
      if (.not. ok) return
      uatm = ca*uas + sa*vas
      vatm = -sa*uas + ca*vas
      wind = sqrt(uatm*uatm + vatm*vatm)
      potT = tk*rdb_sm_pow(ICE_ATM_PREF/psl, ICE_ATM_KAPPA_AIR)
      rhoa = psl/(ICE_ATM_RGAS*(1.0_wp + ICE_ATM_TVQ*huss)*tk)
      Qa = huss
      flw = rlds
      fsnow = prsn
      frain = prra
      ok = ieee_is_finite(potT) .and. ieee_is_finite(rhoa) .and. rhoa > 0.0_wp
      if (.not. ok) then
         potT = ICE_ATM_BENIGN_POTT
         rhoa = ICE_ATM_BENIGN_RHOA
         wind = 0.0_wp
         uatm = 0.0_wp
         vatm = 0.0_wp
         Qa = 0.0_wp
         flw = 0.0_wp
         fsnow = 0.0_wp
         frain = 0.0_wp
      end if
   end subroutine ice_atm_cell_inputs

   subroutine ice_atm_grid_rotation(nx, ny, is, ie, js, je, angle, cosA, sinA)
      !! Setup: `cosA = cos(angle)`, `sinA = sin(angle)` on the owned cells (the reproducible
      !! `rdb_sm_*` bodies).  The caller keeps the two arrays device-resident.  A non-finite
      !! angle gives NaN, which the builder flags.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: angle(nx, ny)
      real(wp), intent(inout) :: cosA(nx, ny), sinA(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         cosA(i, j) = rdb_sm_cos(angle(i, j))
         sinA(i, j) = rdb_sm_sin(angle(i, j))
      end do
   end subroutine ice_atm_grid_rotation

   subroutine ice_atm_prepare_cell_inputs(nx, ny, is, ie, js, je, tair_offset, hm, cosA, sinA, &
                                          tas, huss, uas, vas, psl, rlds, prra, prsn, &
                                          potT, rhoa, wind, uatm, vatm, Qa, flw, fsnow, frain, ice_err)
      !! The per-cell atmosphere inputs of `ice_step_therm1` over the owned cells, one
      !! launch (module header).  `hm` is the wet-T mask (real 0/1), `angle` the grid
      !! angle [rad] of the rotation to the model axes (0 on a Cartesian grid), the
      !! eight forcing arrays are `atm_state_t`'s `tas ... prsn`.  Outputs on the
      !! owned cells; `ice_err` is OR-ed into.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: tair_offset
      real(wp), intent(in) :: hm(nx, ny), cosA(nx, ny), sinA(nx, ny)
      real(wp), intent(in) :: tas(nx, ny), huss(nx, ny), uas(nx, ny), vas(nx, ny), psl(nx, ny)
      real(wp), intent(in) :: rlds(nx, ny), prra(nx, ny), prsn(nx, ny)
      real(wp), intent(inout) :: potT(nx, ny), rhoa(nx, ny), wind(nx, ny), uatm(nx, ny), vatm(nx, ny)
      real(wp), intent(inout) :: Qa(nx, ny), flw(nx, ny), fsnow(nx, ny), frain(nx, ny)
      integer(int32), intent(inout) :: ice_err(nx, ny)
      integer :: i, j
      logical :: ok

      do concurrent(j=js:je, i=is:ie) local(ok)
         if (hm(i, j) > 0.5_wp) then
            call ice_atm_cell_inputs(tas(i, j), huss(i, j), uas(i, j), vas(i, j), psl(i, j), rlds(i, j), &
                                     prra(i, j), prsn(i, j), cosA(i, j), sinA(i, j), tair_offset, &
                                     potT(i, j), rhoa(i, j), wind(i, j), uatm(i, j), vatm(i, j), Qa(i, j), &
                                     flw(i, j), fsnow(i, j), frain(i, j), ok)
            if (.not. ok) ice_err(i, j) = ior(ice_err(i, j), ICE_ERR_NONFINITE)
         else
            potT(i, j) = ICE_ATM_BENIGN_POTT
            rhoa(i, j) = ICE_ATM_BENIGN_RHOA
            wind(i, j) = 0.0_wp
            uatm(i, j) = 0.0_wp
            vatm(i, j) = 0.0_wp
            Qa(i, j) = 0.0_wp
            flw(i, j) = 0.0_wp
            fsnow(i, j) = 0.0_wp
            frain(i, j) = 0.0_wp
         end if
      end do
   end subroutine ice_atm_prepare_cell_inputs

   subroutine ice_atm_velocity_T(nx, ny, is, ie, js, je, amin, u, v, earea, narea, uarea, uvm, hm, aice_init, &
                                 uvelT, vvelT, ice_err)
      !! `uvelT, vvelT` at the owned T cells from the face velocities `u(nx+1, ny)`
      !! (east face of cell `(i, j)` at `u(i+1, j)`) and `v(nx, ny+1)` (north face at
      !! `v(i, j+1)`), one launch (module header): faces to the four corners with
      !! `evp_wavg2`, corners to T with the corner areas.  `earea, narea` are the face
      !! areas at the east and north faces of cell `(i, j)`, `uarea(i, j)` the area of
      !! its NE corner, `uvm` the corner mask (real 0/1), `hm` the wet-T mask,
      !! `aice_init` the start-of-step concentration, `amin` the ice threshold.
      !! Requires `is >= 2` and `js >= 2`.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: amin
      real(wp), intent(in) :: u(nx + 1, ny), v(nx, ny + 1)
      real(wp), intent(in) :: earea(nx, ny), narea(nx, ny), uarea(nx, ny), uvm(nx, ny), hm(nx, ny), aice_init(nx, ny)
      real(wp), intent(inout) :: uvelT(nx, ny), vvelT(nx, ny)
      integer(int32), intent(inout) :: ice_err(nx, ny)
      integer :: i, j
      real(wp) :: wt, su, sv
      logical :: gate

      do concurrent(j=js:je, i=is:ie) local(wt, su, sv, gate)
         su = 0.0_wp
         sv = 0.0_wp
         gate = hm(i, j) > 0.5_wp
         if (gate) gate = aice_init(i, j) > amin
         if (gate) then
            wt = uarea(i, j) + uarea(i - 1, j) + uarea(i, j - 1) + uarea(i - 1, j - 1)
            if (wt /= 0.0_wp) then
               ! corners NE (i,j), NW (i-1,j), SE (i,j-1), SW (i-1,j-1): u from the east column of the
               ! corner's two faces, v from its two north faces (the expressions of `evp_average_impl`)
               su = (evp_wavg2(u(i + 1, j), u(i + 1, j + 1), earea(i, j), earea(i, j + 1))*uvm(i, j)*uarea(i, j) &
                     + evp_wavg2(u(i, j), u(i, j + 1), earea(i - 1, j), earea(i - 1, j + 1))*uvm(i - 1, j)*uarea(i - 1, j) &
                     + evp_wavg2(u(i + 1, j - 1), u(i + 1, j), earea(i, j - 1), earea(i, j))*uvm(i, j - 1)*uarea(i, j - 1) &
                     + evp_wavg2(u(i, j - 1), u(i, j), earea(i - 1, j - 1), earea(i - 1, j)) &
                     *uvm(i - 1, j - 1)*uarea(i - 1, j - 1))/wt
               sv = (evp_wavg2(v(i, j + 1), v(i + 1, j + 1), narea(i, j), narea(i + 1, j))*uvm(i, j)*uarea(i, j) &
                     + evp_wavg2(v(i - 1, j + 1), v(i, j + 1), narea(i - 1, j), narea(i, j))*uvm(i - 1, j)*uarea(i - 1, j) &
                     + evp_wavg2(v(i, j), v(i + 1, j), narea(i, j - 1), narea(i + 1, j - 1))*uvm(i, j - 1)*uarea(i, j - 1) &
                     + evp_wavg2(v(i - 1, j), v(i, j), narea(i - 1, j - 1), narea(i, j - 1)) &
                     *uvm(i - 1, j - 1)*uarea(i - 1, j - 1))/wt
            end if
            if (.not. (ieee_is_finite(su) .and. ieee_is_finite(sv))) then
               su = 0.0_wp
               sv = 0.0_wp
               ice_err(i, j) = ior(ice_err(i, j), ICE_ERR_NONFINITE)
            end if
         end if
         uvelT(i, j) = su
         vvelT(i, j) = sv
      end do
   end subroutine ice_atm_velocity_T

   subroutine ice_atm_stress_to_faces(nx, ny, is, ie, js, je, strair_x_T, strair_y_T, tarea, earea, narea, &
                                      strairxE, strairyN)
      !! The wind stress on the ice at the east faces `strairxE(i, j)` (between T
      !! `(i, j)` and `(i+1, j)`) and north faces `strairyN(i, j)` of the owned cells:
      !! the area-weighted two-point flux map of the module header.  Needs the T stress
      !! at `ie + 1` and `je + 1` (halo).  One launch.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: strair_x_T(nx, ny), strair_y_T(nx, ny), tarea(nx, ny), earea(nx, ny), narea(nx, ny)
      real(wp), intent(inout) :: strairxE(nx, ny), strairyN(nx, ny)
      integer :: i, j

      do concurrent(j=js:je, i=is:ie)
         if (earea(i, j) > 0.0_wp) then
            strairxE(i, j) = 0.5_wp*(strair_x_T(i, j)*tarea(i, j) + strair_x_T(i + 1, j)*tarea(i + 1, j))/earea(i, j)
         else
            strairxE(i, j) = 0.0_wp
         end if
         if (narea(i, j) > 0.0_wp) then
            strairyN(i, j) = 0.5_wp*(strair_y_T(i, j)*tarea(i, j) + strair_y_T(i, j + 1)*tarea(i, j + 1))/narea(i, j)
         else
            strairyN(i, j) = 0.0_wp
         end if
      end do
   end subroutine ice_atm_stress_to_faces

end module rdb_ice_atm_inputs
