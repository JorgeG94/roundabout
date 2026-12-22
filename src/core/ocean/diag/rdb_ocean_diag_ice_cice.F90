!! CICE-named sea-ice history diagnostics of the CICE/Icepack-port scheme (roundabout-original).
module rdb_ocean_diag_ice_cice
   !! The fills behind the CICE history names under `[ocean.ice] scheme = "cice"`: STEP quantities
   !! read from the LAST ice step (`ice_flux_t`, the radiation slot, the end-of-step category
   !! state), converted to the CICE unit. The window mean is the diagnostic manager's
   !! `DIAG_OP_MEAN`; nothing here is state or restart-carried.
   !!
   !! Per unit GRID-CELL area, as CICE's `congel`/`meltt`/`dvidtt`. Rates are cm/day of thickness
   !! (`[m per step]*8.64e6/dt`). Flux sums are cell sums, named `_ai` (CICE's un-suffixed fields
   !! are per ICE area and cannot be divided on a window mean).
   !!
   !! Rates (cm/day of thickness): `congel`, `frazil`, `snoice`, `meltt`, `melts` (snow), `meltb`,
   !! `meltl` (all >= 0); `dvidtt` (thermodynamic volume tendency), `dvidtd` (dynamic),
   !! `daidtt`/`daidtd` (`aice`, %/day). `Tsfc`: ICE-AREA mean surface temperature (degC). Fluxes (W
   !! m-2, + down unless noted): `fswdn_ai`, `fswabs_ai`, `fswthru_ai`, `flwup_ai` (net, NEGATIVE),
   !! `fsens_ai`, `flat_ai`, `fhocn_ai` (+ into the ocean, never frazil), `fresh_ai` (cm/day water,
   !! + into the ocean), `fsalt_ai` (kg m-2 s-1), `evap_ai` (cm/day, + CONDENSATION) with ice and
   !! snow parts `evapi_ai`/`evaps_ai`, `albsni` (%, ice-area weighted).
   !!
   !! Identity, exact to round-off:
   !! `dvidtt = congel + frazil + snoice - meltt - meltb - meltl + evapi_ai/rhoi` (`evapi_ai` in
   !! cm/day water, `*1000/rhoi`). Net `evap_ai` is NOT a substitute: snow-covered categories
   !! condense while snow-free ones sublimate.
   !!
   !! Albedo: `albsni` is a snapshot (69 % with the sun down), so its window mean is not physical;
   !! use `1 - mean(fswabs_ai)/mean(fswdn_ai)`, formed after averaging. Not provided: `albice`.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use rdb_constants, only: wp
   use rdb_ice_dims, only: ICE_TH_EVAPI, ICE_TH_EVAPS, ICE_TH_MELTS
   use rdb_ocean_state, only: ocean_state_t
   implicit none
   private

   public :: cice_fill, cice_scheme_active
   public :: CD_CONGEL, CD_FRAZIL, CD_SNOICE, CD_MELTT, CD_MELTB, CD_MELTL, CD_DVIDTT, CD_DVIDTD
   public :: CD_DAIDTT, CD_DAIDTD, CD_TSFC, CD_FSWABS, CD_FLWUP, CD_FSENS, CD_FLAT, CD_FHOCN
   public :: CD_FSWTHRU, CD_FRESH, CD_FSALT, CD_EVAP, CD_ALBSNI, CD_EVAPI, CD_EVAPS, CD_MELTS, CD_FSWDN
   public :: MPS_TO_CMPDAY
   public :: cice_scaled_impl, cice_dvidtt_impl, cice_diff_impl, cice_tsfc_impl, cice_albsni_impl, cice_product_impl

   integer, parameter :: CD_CONGEL = 1, CD_FRAZIL = 2, CD_SNOICE = 3, CD_MELTT = 4, CD_MELTB = 5
   integer, parameter :: CD_MELTL = 6, CD_DVIDTT = 7, CD_DVIDTD = 8, CD_DAIDTT = 9, CD_DAIDTD = 10
   integer, parameter :: CD_TSFC = 11, CD_FSWABS = 12, CD_FLWUP = 13, CD_FSENS = 14, CD_FLAT = 15
   integer, parameter :: CD_FHOCN = 16, CD_FSWTHRU = 17, CD_FRESH = 18, CD_FSALT = 19, CD_EVAP = 20
   integer, parameter :: CD_ALBSNI = 21, CD_EVAPI = 22, CD_EVAPS = 23, CD_MELTS = 24, CD_FSWDN = 25
      !! Which diagnostic `cice_fill` computes.

   real(wp), parameter :: MPS_TO_CMPDAY = 8.64e6_wp
      !! m/s -> cm/day (86400 s/day x 100 cm/m); CICE `mps_to_cmpdy`.  Also `secday*c100`, the %/day
      !! factor of the area tendencies.
   real(wp), parameter :: RHOFRESH = 1000.0_wp
      !! kg m-3, the fresh-water density CICE uses to turn a mass flux into cm/day.

contains

   pure function cice_scheme_active(state) result(on)
      !! True when the CICE-port scheme is the running ice (its flux slot exists and is initialised).
      type(ocean_state_t), intent(in) :: state
      logical :: on
      on = state%icec%is_init .and. state%icec%flux%is_init .and. state%ice%cice%is_init
   end function cice_scheme_active

   subroutine cice_fill(state, id, buf)
      !! Fill `buf(:, :, 1)` with diagnostic `id` (`CD_*`) from the slots of the last ice step; NaN on
      !! land and ghosts, 0 before the first ice step (`dt_step = 0`).  Outer shim of the flat kernels
      !! (every kernel writes the whole buffer plane, so there is no clearing pass; an unknown id or an
      !! inactive scheme zero-fills it).
      type(ocean_state_t), intent(in) :: state
      integer, intent(in) :: id
      real(wp), intent(inout) :: buf(:, :, :)
      real(wp) :: rate, wrate

      if (.not. cice_scheme_active(state)) then
         call cice_zero_impl(buf)
         return
      end if
      rate = 0.0_wp
      wrate = 0.0_wp
      if (state%icec%flux%dt_step > 0.0_wp) then
         rate = MPS_TO_CMPDAY/state%icec%flux%dt_step
         wrate = MPS_TO_CMPDAY/RHOFRESH
      end if
      select case (id)
      case (CD_CONGEL)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%congel, rate, buf)
      case (CD_FRAZIL)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%frazil_vol, &
                               rate, buf)
      case (CD_SNOICE)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%snoice, rate, buf)
      case (CD_MELTT)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%meltt, rate, buf)
      case (CD_MELTB)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%meltb, rate, buf)
      case (CD_MELTL)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%meltl, rate, buf)
      case (CD_MELTS)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, &
                               state%icec%flux%thx(:, :, ICE_TH_MELTS), rate, buf)
      case (CD_DVIDTT)
         call cice_dvidtt_impl(state%icec%flux%nx, state%icec%flux%ny, state%icec%flux%ncat, state%metrics%wet_T, &
                               state%ice%cice%vicen_init, state%icec%flux%vice_th, rate, buf)
      case (CD_DVIDTD)
         call cice_diff_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%ice%cice%vice, &
                             state%icec%flux%vice_th, rate, buf)
      case (CD_DAIDTT)
         call cice_diff_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%aice_th, &
                             state%ice%cice%aice_init, rate, buf)
      case (CD_DAIDTD)
         call cice_diff_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%ice%cice%aice, &
                             state%icec%flux%aice_th, rate, buf)
      case (CD_TSFC)
         call cice_tsfc_impl(state%icec%flux%nx, state%icec%flux%ny, state%icec%flux%ncat, state%metrics%wet_T, &
                             state%ice%cice%p%c%puny, state%ice%cice%aicen, state%ice%cice%Tsfcn, state%icec%work%Tf, buf)
      case (CD_FSWABS)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fswabs, 1.0_wp, buf)
      case (CD_FLWUP)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%flwout, 1.0_wp, buf)
      case (CD_FSENS)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fsens, 1.0_wp, buf)
      case (CD_FLAT)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%flat, 1.0_wp, buf)
      case (CD_FHOCN)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fhocn, 1.0_wp, buf)
      case (CD_FSWTHRU)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fswthru, 1.0_wp, &
                               buf)
      case (CD_FRESH)
         ! a mass flux is already per second: no 1/dt
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fresh, wrate, buf)
      case (CD_FSALT)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%fsalt, 1.0_wp, buf)
      case (CD_EVAP)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%flux%evap, wrate, buf)
      case (CD_EVAPI)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, &
                               state%icec%flux%thx(:, :, ICE_TH_EVAPI), wrate, buf)
      case (CD_EVAPS)
         call cice_scaled_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, &
                               state%icec%flux%thx(:, :, ICE_TH_EVAPS), wrate, buf)
      case (CD_ALBSNI)
         call cice_albsni_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%ice%cice%p%sw%sw_vis_frac, &
                               state%icec%rad%alv_ai, state%icec%rad%ali_ai, buf)
      case (CD_FSWDN)
         call cice_product_impl(state%icec%flux%nx, state%icec%flux%ny, state%metrics%wet_T, state%icec%work%sw_down, &
                                state%ice%cice%aice_init, buf)
      case default
         call cice_zero_impl(buf)
      end select
   end subroutine cice_fill

   pure subroutine cice_zero_impl(buf)
      !! Device-side zero of the whole buffer (a host array assignment would miss the device copy).
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, k, n1, n2, n3

      ! Bounds hoisted: `size()` of the assumed-shape dummy in the loop header
      ! crashes ifx 2026.1's spir64 do-concurrent offload (ICE #5633).
      n1 = size(buf, 1)
      n2 = size(buf, 2)
      n3 = size(buf, 3)
      do concurrent(k=1:n3, j=1:n2, i=1:n1)
         buf(i, j, k) = 0.0_wp
      end do
   end subroutine cice_zero_impl

   pure subroutine cice_scaled_impl(nx, ny, wet_T, src, scale, buf)
      !! `buf = scale*src` on wet cells, NaN on land/ghost.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny), src(nx, ny)
      real(wp), intent(in) :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = scale*src(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_scaled_impl

   pure subroutine cice_diff_impl(nx, ny, wet_T, a, b, scale, buf)
      !! `buf = scale*(a - b)` on wet cells, NaN on land/ghost.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny), a(nx, ny), b(nx, ny)
      real(wp), intent(in) :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = scale*(a(i, j) - b(i, j))
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_diff_impl

   pure subroutine cice_dvidtt_impl(nx, ny, ncat, wet_T, vicen_init, vice_th, scale, buf)
      !! `buf = scale*(vice_th - sum_n vicen_init)`: the thermodynamic volume change of the step against
      !! the start-of-step category volumes (fixed category order).
      integer, intent(in) :: nx, ny, ncat
      real(wp), intent(in) :: wet_T(nx, ny), vicen_init(nx, ny, ncat), vice_th(nx, ny)
      real(wp), intent(in) :: scale
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, n, nxl, nyl
      real(wp) :: qnan, v0

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl) local(n, v0)
         if (wet_T(i, j) > 0.5_wp) then
            v0 = 0.0_wp
            do n = 1, ncat
               v0 = v0 + vicen_init(i, j, n)
            end do
            buf(i, j, 1) = scale*(vice_th(i, j) - v0)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_dvidtt_impl

   pure subroutine cice_tsfc_impl(nx, ny, ncat, wet_T, puny, aicen, Tsfcn, Tf, buf)
      !! `Tsfc = sum_n aicen Tsfcn / sum_n aicen` over the categories with `aicen > puny`: the ICE-AREA mean of the
      !! snow/ice surface temperature, degC, and the freezing point `Tf` only where there is no ice (CICE: "averaged
      !! with Tf if no ice is present"); NaN on land/ghost.  A cell with a little melting ice reads 0 degC, not a
      !! blend with the open water.  (The SIS2 path's `Tsfc` blends the open water in; see `fill_ice_tsfc_impl`.)
      integer, intent(in) :: nx, ny, ncat
      real(wp), intent(in) :: puny
      real(wp), intent(in) :: wet_T(nx, ny)
      real(wp), intent(in) :: aicen(nx, ny, ncat), Tsfcn(nx, ny, ncat), Tf(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, n, nxl, nyl
      real(wp) :: qnan, tsum, asum

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl) local(n, tsum, asum)
         if (wet_T(i, j) > 0.5_wp) then
            tsum = 0.0_wp
            asum = 0.0_wp
            do n = 1, ncat
               if (aicen(i, j, n) > puny) then
                  tsum = tsum + aicen(i, j, n)*Tsfcn(i, j, n)
                  asum = asum + aicen(i, j, n)
               end if
            end do
            if (asum > puny) then
               buf(i, j, 1) = tsum/asum
            else
               buf(i, j, 1) = Tf(i, j)
            end if
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_tsfc_impl

   pure subroutine cice_product_impl(nx, ny, wet_T, a, b, buf)
      !! `buf = a*b` on wet cells, NaN on land/ghost.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: wet_T(nx, ny), a(nx, ny), b(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = a(i, j)*b(i, j)
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_product_impl

   pure subroutine cice_albsni_impl(nx, ny, wet_T, vis_frac, alv_ai, ali_ai, buf)
      !! `buf = 100 (vis_frac alv_ai + (1 - vis_frac) ali_ai)`, percent, ice-area weighted (the radiation
      !! slot's partial sums `sum_n aicen albedo_n`); NaN on land/ghost.
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: vis_frac
      real(wp), intent(in) :: wet_T(nx, ny), alv_ai(nx, ny), ali_ai(nx, ny)
      real(wp), intent(inout) :: buf(:, :, :)  ! assumed-shape-ok: diag fill — cadence-bounded
      integer :: i, j, nxl, nyl
      real(wp) :: qnan

      nxl = min(nx, size(buf, 1))
      nyl = min(ny, size(buf, 2))
      qnan = ieee_value(0.0_wp, ieee_quiet_nan)
      do concurrent(j=1:nyl, i=1:nxl)
         if (wet_T(i, j) > 0.5_wp) then
            buf(i, j, 1) = 100.0_wp*(vis_frac*alv_ai(i, j) + (1.0_wp - vis_frac)*ali_ai(i, j))
         else
            buf(i, j, 1) = qnan
         end if
      end do
   end subroutine cice_albsni_impl

end module rdb_ocean_diag_ice_cice
