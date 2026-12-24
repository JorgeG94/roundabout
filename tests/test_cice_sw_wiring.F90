!! The shortwave wiring (`rdb_ice_sw_wiring`, D7.4): radiation -> vertical thermodynamics, with a ZERO snow
!! absorption, and the `fswthru` / `fswthru_vis` producer.
!!
!! * `heat_closes_300_steps`     -- one 5-category column, 300 hourly steps of daytime shortwave with `sw_redist`, heat
!!                                  ledger `dE = dt (fswabs - fswthru + flwout + fsens - fhocn + Lvap evap) + H_ext` BY HAND
!!                                  (the shipped ledger type needs the ocean-side state slots; this test links the ice core
!!                                  only), residual against the BL99 solver bound `1.1 ferrmax dt sum(aicen_init)` exactly as
!!                                  `test_cice_therm1` asserts it; per step `fswabs - fswthru` against the hand sum over
!!                                  categories and layers of what the column absorbed (`fswsfcn + sum_k Iswabsn`);
!! * `zero_shortwave_bitwise`    -- `sw_down = 0` gives results bitwise equal to `ice_step_therm1` called with zero shortwave
!!                                  inputs, and `fswthru = fswthru_vis = 0`;
!! * `redist_conserves_absorbed` -- `sw_redist` on vs off: the absorbed total of every category and the cell `fswabs` agree to
!!                                  round-off, and the redistribution did move shortwave;
!! * `producer_hand_sum`         -- `fswthru` is the hand sum, additive on a pre-set value, `0 <= fswthru_vis <= fswthru`, and
!!                                  equal (all transmitted light is visible);
!! * `radiation_error_stops`     -- a refused radiation call stops the step (state, fluxes bitwise untouched, `istat = -1`); a
!!                                  non-finite `sw_down` flags and freezes that cell only;
!! * `device_vs_host_every_output`-- every output of every cell and category of a random world against the host cell kernels
!!                                  (interior), ring untouched; the snow absorption array is still zero on the device;
!! * `throughput`                -- 512 x 512 x 5 x 7 cell-categories per second of the whole sequence.
module test_cice_sw_wiring
   use, intrinsic :: iso_fortran_env, only: int32, int64, output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
   use rdb_constants, only: wp
   use lcg_deterministic, only: lcg_next, lcg_unit
   use rdb_ice_bl99, only: ICE_NITERMAX, ICE_SW_FRAC, ICE_SW_DTEMP
   use rdb_ice_dims, only: ICE_NTHX
   use rdb_ice_errors, only: ICE_ERR_NONFINITE
   use rdb_ice_params, only: ice_params_t, ice_params_default, ice_sw_params_t, ICE_CONSTANTS_ICEPACK, ice_q_from_T, &
                             ice_qsno_from_T
   use rdb_ice_rad_state, only: ice_rad_state_t
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_flux_state, only: ice_flux_t
   use rdb_ice_step_work, only: ice_step_work_t
   use test_cice_util, only: ice_test_objects
   use rdb_ice_radiation, only: ice_radiation_cell, ICE_RAD_OK, ICE_RAD_ERR_NOT_CONFIGURED
   use rdb_ice_sw_wiring, only: ice_step_sw_therm1, ice_sw_wiring_cleanup, ice_sw_wiring_zero_snow_ok
   use rdb_ice_therm1, only: ice_step_therm1, ice_therm1_cell
   use rdb_ice_thermo_shared, only: ICE_SFC_BULK
   use rdb_ice_thickness, only: ICE_FERRMAX
   use rdb_test_clock, only: wall_seconds
   implicit none
   private

   public :: collect_cice_sw_wiring_tests

   real(wp), parameter :: TWOPI = 6.283185307179586_wp, SNOWPATCH = 0.02_wp, SENT = -777.0_wp
#ifdef RDB_GPU_OFFLOAD
   real(wp), parameter :: DRTOL = 1.0e-12_wp
      !! device vs host, scale-aware (FMA on the GPU build, host code too)
   real(wp), parameter :: STOL = 1.0e-12_wp
      !! hand-sum / conservation tolerance relative to the incoming flux
#else
   real(wp), parameter :: DRTOL = 0.0_wp
      !! host: the same statements in the same order, measured worst difference 0
   real(wp), parameter :: STOL = 1.0e-13_wp
      !! measured worst hand-sum / conservation residual 2e-15 of the flux scale (about 50x)
#endif

   type :: world_t
      !! The arguments of `ice_step_sw_therm1` on a ghost-ringed `(nx, ny)` grid; `is:ie, js:je` the interior.
      integer :: nx = 0, ny = 0, ncat = 0, nil = 0, nsl = 1, is = 1, ie = 0, js = 1, je = 0
      real(wp) :: dt = 3600.0_wp
      logical :: redist = .true.
      type(ice_cice_state_t) :: cice
         !! category state, `p` (`p%sw` = shortwave knobs) and the cell error word
      type(ice_flux_t) :: flux
      type(ice_step_work_t) :: work
         !! forcing (`sw_down` is the broadband shortwave), the stress and the basal-heat outputs
      type(ice_rad_state_t) :: rad
   end type world_t

contains

   subroutine collect_cice_sw_wiring_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("heat_closes_300_steps", test_closure), &
                  new_unittest("zero_shortwave_bitwise", test_zero_sw), &
                  new_unittest("redist_conserves_absorbed", test_redist), &
                  new_unittest("producer_hand_sum", test_producer), &
                  new_unittest("radiation_error_stops", test_errors), &
                  new_unittest("device_vs_host_every_output", test_device_vs_host), &
                  new_unittest("throughput", test_throughput) &
                  ]
   end subroutine collect_cice_sw_wiring_tests

   ! ------------------------------------------------------------------
   ! the world
   ! ------------------------------------------------------------------

   function uniform(st) result(u)
      integer(int64), intent(inout) :: st
      real(wp) :: u
      st = lcg_next(st)
      u = lcg_unit(st)
   end function uniform

   subroutine world_alloc(w, nx, ny, ncat, nil)
      type(world_t), intent(inout) :: w
      integer, intent(in) :: nx, ny, ncat, nil
      integer :: ierr
      type(ice_params_t) :: p

      w%nx = nx; w%ny = ny; w%ncat = ncat; w%nil = nil; w%nsl = 1
      w%is = merge(1, 2, nx == 1); w%ie = merge(1, nx - 1, nx == 1)
      w%js = merge(1, 2, ny == 1); w%je = merge(1, ny - 1, ny == 1)
      p = ice_params_default(ICE_CONSTANTS_ICEPACK, ncat, nil, 1)
      call ice_test_objects(w%cice, w%flux, w%work, nx, ny, 0, p, ierr)
      if (ierr /= 0) error stop "world_alloc: object build refused"
      w%cice%p%sw = ice_sw_params_t(albicev=0.86_wp, albicei=0.44_wp, albsnowv=0.98_wp, albsnowi=0.70_wp, ahmax=0.1_wp, &
                                    sw_redist=.true., sw_frac=0.9_wp, sw_dtemp=0.02_wp, sw_vis_frac=0.52_wp)
      call w%rad%init(nx, ny, ncat, nil, ierr)
      call w%rad%configure(w%cice%p%sw%ahmax, SNOWPATCH)
      w%work%sw_down = 0.0_wp
      w%work%uatm = 6.0_wp; w%work%vatm = 0.0_wp; w%work%wind = 6.0_wp; w%work%potT = 263.0_wp; w%work%Qa = 6.0e-4_wp; w%work%rhoa = 1.3_wp
      w%work%flw = 200.0_wp; w%work%fsnow = 0.0_wp; w%work%uvel = 0.0_wp; w%work%vvel = 0.0_wp; w%work%Tf = -1.8_wp; w%work%sst = -1.8_wp
      w%work%frzmlt = 0.0_wp; w%work%tau_x = 0.03_wp; w%work%tau_y = 0.0_wp
      call world_zero_fluxes(w)
      w%work%strair_x_T = 0.0_wp; w%work%strair_y_T = 0.0_wp; w%work%fbot = 0.0_wp; w%work%rside = 0.0_wp; w%work%wlat = 0.0_wp
      w%cice%ice_err = 0_int32; w%work%ierr_n = 0_int32
      w%flux%freshn = SENT; w%flux%fsaltn = SENT; w%flux%fhocnn = SENT; w%flux%evapn = SENT; w%flux%fsensn = SENT; w%flux%flatn = SENT
      w%flux%flwoutn = SENT; w%flux%fswabsn = SENT; w%flux%melttn = SENT; w%flux%meltbn = SENT; w%flux%congeln = SENT; w%flux%snoicen = SENT; w%flux%thx = SENT; w%flux%thxn = SENT
      w%work%strairxn = SENT; w%work%strairyn = SENT
      w%rad%fswsfcn = SENT; w%rad%fswintn = SENT; w%rad%fswthrun = SENT; w%rad%Iswabsn = SENT
      w%rad%alvn = SENT; w%rad%alin = SENT; w%rad%alv_ai = SENT; w%rad%ali_ai = SENT; w%rad%errn = 0_int32
   end subroutine world_alloc

   subroutine world_zero_fluxes(w)
      !! The per-step zeroing (`ice_flux_zero`) of the cell accumulators.
      type(world_t), intent(inout) :: w
      w%flux%fresh = 0.0_wp; w%flux%fsalt = 0.0_wp; w%flux%fhocn = 0.0_wp; w%flux%evap = 0.0_wp; w%flux%fsens = 0.0_wp; w%flux%flat = 0.0_wp
      w%flux%flwout = 0.0_wp; w%flux%fswabs = 0.0_wp; w%flux%meltt = 0.0_wp; w%flux%meltb = 0.0_wp; w%flux%congel = 0.0_wp; w%flux%snoice = 0.0_wp
      w%flux%fswthru = 0.0_wp; w%flux%fswthru_vis = 0.0_wp
   end subroutine world_zero_fluxes

   subroutine world_map(w)
      type(world_t), intent(inout) :: w
      call w%cice%enter_data()
      call w%flux%enter_data()
      call w%work%enter_data()
      call w%rad%enter_data()
   end subroutine world_map

   subroutine world_unmap(w)
      type(world_t), intent(inout) :: w
      call w%rad%exit_data()
      call w%work%exit_data()
      call w%flux%exit_data()
      call w%cice%exit_data()
   end subroutine world_unmap

   subroutine world_push(w)
      !! Host inputs (and the zeroed accumulators) to the device.
      type(world_t), intent(inout) :: w
      !$omp target update to(w%work%sw_down, w%work%uatm, w%work%vatm, w%work%wind, w%work%potT, w%work%Qa, w%work%rhoa) &
      !$omp& to(w%work%flw, w%work%fsnow, w%work%uvel, w%work%vvel, w%work%Tf, w%work%sst, w%work%frzmlt) &
      !$omp& to(w%work%tau_x, w%work%tau_y, w%flux%fresh, w%flux%fsalt, w%flux%fhocn, w%flux%evap, w%flux%fsens) &
      !$omp& to(w%flux%flat, w%flux%flwout, w%flux%fswabs, w%flux%meltt, w%flux%meltb, w%flux%congel) &
      !$omp& to(w%flux%snoice, w%flux%fswthru, w%flux%fswthru_vis, w%cice%ice_err) &
      !$omp& to(w%cice%aicen_init, w%cice%aicen, w%cice%vicen, w%cice%vsnon, w%cice%Tsfcn, w%cice%qicen) &
      !$omp& to(w%cice%sicen, w%cice%qsnon)
   end subroutine world_push

   subroutine world_pull(w)
      type(world_t), intent(inout) :: w
      !$omp target update from(w%flux%fresh, w%flux%fsalt, w%flux%fhocn, w%flux%evap, w%flux%fsens, w%flux%flat) &
      !$omp& from(w%flux%flwout, w%flux%fswabs, w%flux%meltt, w%flux%meltb, w%flux%congel, w%flux%snoice) &
      !$omp& from(w%work%strair_x_T, w%work%strair_y_T, w%work%fbot, w%work%rside, w%work%wlat) &
      !$omp& from(w%flux%fswthru, w%flux%fswthru_vis, w%cice%ice_err, w%work%ierr_n) &
      !$omp& from(w%cice%aicen, w%cice%vicen, w%cice%vsnon, w%cice%Tsfcn, w%cice%qicen, w%cice%qsnon) &
      !$omp& from(w%flux%freshn, w%flux%fsaltn, w%flux%fhocnn, w%flux%evapn, w%flux%fsensn, w%flux%flatn) &
      !$omp& from(w%flux%flwoutn, w%flux%fswabsn, w%flux%melttn, w%flux%meltbn, w%flux%congeln, w%flux%snoicen) &
      !$omp& from(w%flux%thx, w%flux%thxn, w%work%strairxn, w%work%strairyn)
      !$omp target update from(w%rad%fswsfcn, w%rad%fswintn, w%rad%fswthrun, w%rad%Iswabsn, w%rad%alvn, w%rad%alin, w%rad%errn)
   end subroutine world_pull

   subroutine world_call(w, ierr, istat)
      !! `ice_step_sw_therm1` on the world (`w%redist` is the `sw_redist` knob of the call).  No push, no pull.
      type(world_t), intent(inout) :: w
      integer, intent(out) :: ierr, istat
      w%cice%p%sw%sw_redist = w%redist
      call ice_step_sw_therm1(w%rad, w%cice, w%flux, w%work, w%is, w%ie, w%js, w%je, w%dt, ierr, istat)
   end subroutine world_call

   subroutine world_step(w, ierr, istat)
      !! One ice step on the MAPPED world: zero the accumulators, push, `ice_step_sw_therm1`, pull.
      type(world_t), intent(inout) :: w
      integer, intent(out) :: ierr, istat
      call world_zero_fluxes(w)
      call world_push(w)
      call world_call(w, ierr, istat)
      call world_pull(w)
   end subroutine world_step

   subroutine world_random(w, nx, ny, ncat, nil, seed)
      !! Every cell and category differs: summer and winter, thin and thick, snow, near-melting layers, unlit cells.
      type(world_t), intent(inout) :: w
      integer, intent(in) :: nx, ny, ncat, nil
      integer(int64), intent(in) :: seed
      integer :: i, j, n, k
      integer(int64) :: st
      real(wp) :: u, rsum, r(ncat), hin, hsn, Tsfc, Sk, Tm, T, Tair
      logical :: summer

      call world_alloc(w, nx, ny, ncat, nil)
      st = seed
      do j = 1, ny
         do i = 1, nx
            summer = uniform(st) < 0.5_wp
            Tair = merge(271.5_wp + 4.0_wp*uniform(st), 245.0_wp + 30.0_wp*uniform(st), summer)
            w%work%potT(i, j) = Tair
            w%work%Qa(i, j) = 5.0e-4_wp + 3.0e-3_wp*uniform(st)
            w%work%rhoa(i, j) = 1.15_wp + 0.2_wp*uniform(st)
            u = 0.5_wp + 12.0_wp*uniform(st)
            w%work%uatm(i, j) = u*(2.0_wp*uniform(st) - 1.0_wp)
            w%work%vatm(i, j) = u*(2.0_wp*uniform(st) - 1.0_wp)
            w%work%wind(i, j) = sqrt(w%work%uatm(i, j)**2 + w%work%vatm(i, j)**2)
            w%work%flw(i, j) = 150.0_wp + 170.0_wp*uniform(st)
            w%work%fsnow(i, j) = merge(3.0e-4_wp*uniform(st), 0.0_wp, uniform(st) > 0.5_wp)
            w%work%Tf(i, j) = -1.9_wp + 0.3_wp*uniform(st)
            w%work%sst(i, j) = w%work%Tf(i, j) + 0.4_wp*uniform(st)
            w%work%frzmlt(i, j) = merge(-100.0_wp*uniform(st), 20.0_wp*uniform(st), uniform(st) < 0.5_wp)
            w%work%tau_x(i, j) = 0.2_wp*(2.0_wp*uniform(st) - 1.0_wp)
            w%work%tau_y(i, j) = 0.2_wp*(2.0_wp*uniform(st) - 1.0_wp)
    w%work%sw_down(i, j) = merge(0.0_wp, merge(150.0_wp + 200.0_wp*uniform(st), 80.0_wp*uniform(st), summer), uniform(st) < 0.15_wp)
            rsum = 0.0_wp
            do n = 1, ncat
               if (uniform(st) < 0.2_wp) then
                  r(n) = 0.0_wp
               else
                  r(n) = 0.2_wp + 0.8_wp*uniform(st)
                  rsum = rsum + r(n)
               end if
            end do
            if (rsum == 0.0_wp) then
               r(1) = 1.0_wp
               rsum = 1.0_wp
            end if
            do n = 1, ncat
               w%cice%aicen(i, j, n) = 0.92_wp*r(n)/rsum
               u = uniform(st)
               hin = 0.03_wp + 3.5_wp*u*u
               hsn = merge(0.3_wp*uniform(st), 0.0_wp, uniform(st) > 0.5_wp)
               w%cice%vicen(i, j, n) = w%cice%aicen(i, j, n)*hin
               w%cice%vsnon(i, j, n) = w%cice%aicen(i, j, n)*hsn
               Tsfc = merge(-0.05_wp - 0.5_wp*uniform(st), -0.05_wp - 30.0_wp*uniform(st), summer .and. uniform(st) < 0.6_wp)
               w%cice%Tsfcn(i, j, n) = Tsfc
               do k = 1, nil
                  Sk = 0.3_wp + 5.5_wp*uniform(st)
                  w%cice%sicen(i, j, n, k) = Sk
                  Tm = -0.054_wp*Sk
                  ! the upper layers of a summer category sit close to melting so the redistribution has work to do
                  T = Tm - 1.0e-3_wp - merge(0.05_wp, 3.0_wp, summer .and. k <= 2)*uniform(st)
                  w%cice%qicen(i, j, n, k) = ice_q_from_T(T, Sk, w%cice%p%c, w%cice%p%thermo%l_brine)
               end do
               T = min(Tsfc*(0.2_wp + 0.8_wp*uniform(st)), -0.01_wp)
               w%cice%qsnon(i, j, n, 1) = ice_qsno_from_T(T, w%cice%p%c)
            end do
         end do
      end do
      w%cice%aicen_init = w%cice%aicen
   end subroutine world_random

   function worst_rel(n, a, b) result(worst)
      !! Largest `|a - b|` over the larger of the array's own scale and tiny; -1 if anything is non-finite.
      integer, intent(in) :: n
      real(wp), intent(in) :: a(*), b(*)
      real(wp) :: worst, sc
      integer :: m

      worst = 0.0_wp
      sc = 0.0_wp
      do m = 1, n
         if (.not. (ieee_is_finite(a(m)) .and. ieee_is_finite(b(m)))) then
            worst = -1.0_wp
            return
         end if
         sc = max(sc, abs(b(m)))
      end do
      do m = 1, n
         worst = max(worst, abs(a(m) - b(m)))
      end do
      worst = worst/max(sc, tiny(1.0_wp))
   end function worst_rel

   ! ------------------------------------------------------------------
   ! closure
   ! ------------------------------------------------------------------

   subroutine test_closure(error)
      !! 300 hourly steps of daytime shortwave on a melting multi-category column; the heat line by hand.
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w
      real(wp), parameter :: A(5) = [0.05_wp, 0.15_wp, 0.30_wp, 0.25_wp, 0.10_wp]
      real(wp), parameter :: H(5) = [0.12_wp, 0.45_wp, 1.0_wp, 1.9_wp, 3.1_wp]
      real(wp), parameter :: HS(5) = [0.0_wp, 0.03_wp, 0.08_wp, 0.15_wp, 0.2_wp]
      integer, parameter :: NSTEP = 300, NIL = 4
      integer :: s, n, k, ierr, istat, nmelt, nthru
      real(wp) :: ph, Sp, Tz, E0, E1, a0, lw, th, sc, resid, ratio, worst_ratio, absorbed, dev, worst_dev
      real(wp) :: worst_h, thr_max
      real(wp), parameter :: LVAP = 2.501e6_wp

      call world_alloc(w, 1, 1, 5, NIL)
      do n = 1, 5
         w%cice%aicen(1, 1, n) = A(n)
         w%cice%vicen(1, 1, n) = A(n)*H(n)
         w%cice%vsnon(1, 1, n) = A(n)*HS(n)
         w%cice%Tsfcn(1, 1, n) = -3.0_wp
         do k = 1, NIL
            Sp = 4.0_wp - 1.0_wp*real(k - 1, wp)
            w%cice%sicen(1, 1, n, k) = Sp
            Tz = -2.5_wp + 1.5_wp*real(k - 1, wp)/real(NIL - 1, wp)
            w%cice%qicen(1, 1, n, k) = ice_q_from_T(Tz, Sp, w%cice%p%c, w%cice%p%thermo%l_brine)
         end do
         w%cice%qsnon(1, 1, n, 1) = ice_qsno_from_T(-2.0_wp, w%cice%p%c)
      end do
      w%cice%aicen_init = w%cice%aicen
      call world_map(w)
      nmelt = 0
      nthru = 0
      worst_ratio = 0.0_wp
      worst_h = 0.0_wp
      worst_dev = 0.0_wp
      thr_max = 0.0_wp
      do s = 1, NSTEP
         ph = TWOPI*real(s - 1, wp)/24.0_wp
         w%work%sw_down = 320.0_wp*max(0.0_wp, sin(ph))
         w%work%potT = 272.0_wp + 1.5_wp*sin(ph)
         w%work%flw = 0.85_wp*5.67e-8_wp*w%work%potT(1, 1)**4
         w%work%Qa = 0.8_wp*11637800.0_wp*exp(-5897.8_wp/w%work%potT(1, 1))/1.3_wp
         w%work%fsnow = merge(1.0e-4_wp, 0.0_wp, mod(s, 40) < 3)
         w%work%frzmlt = -15.0_wp
         w%work%sst = w%work%Tf + 0.1_wp
         w%cice%aicen_init = w%cice%aicen
         E0 = enthalpy(w)
         call world_step(w, ierr, istat)
         call check(error, ierr, ICE_RAD_OK, "radiation accepted")
         if (allocated(error)) exit
         call check(error, istat, 0, "therm1 accepted")
         if (allocated(error)) exit
         if (w%cice%ice_err(1, 1) /= 0_int32) then
            call test_failed(error, "error word raised")
            exit
         end if
         E1 = enthalpy(w)
         a0 = 0.0_wp
         absorbed = 0.0_wp
         do n = 1, 5
            if (w%cice%aicen_init(1, 1, n) > w%cice%p%c%puny) then
               a0 = a0 + w%cice%aicen_init(1, 1, n)
               absorbed = absorbed + w%cice%aicen_init(1, 1, n)*(w%rad%fswsfcn(1, 1, n) + sum(w%rad%Iswabsn(1, 1, n, :)))
            end if
         end do
         ! what the column absorbed, summed by hand over categories and layers, against fswabs - fswthru
         dev = abs((w%flux%fswabs(1, 1) - w%flux%fswthru(1, 1)) - absorbed)/max(w%work%sw_down(1, 1), 1.0_wp)
         worst_dev = max(worst_dev, dev)
         if (.not. ieee_is_finite(dev)) worst_dev = huge(1.0_wp)
         lw = w%dt*(w%flux%fswabs(1, 1) - w%flux%fswthru(1, 1) + w%flux%flwout(1, 1) + w%flux%fsens(1, 1) - w%flux%fhocn(1, 1) + LVAP*w%flux%evap(1, 1))
         th = w%dt*(a0*w%work%flw(1, 1) - w%cice%p%c%Lfresh*w%work%fsnow(1, 1)*a0)
         resid = (E1 - E0) - (lw + th)
         sc = abs(E1) + abs(E0) + w%dt*(abs(w%flux%fswabs(1, 1)) + abs(w%flux%fswthru(1, 1)) + abs(w%flux%flwout(1, 1)) + abs(w%flux%fsens(1, 1)) &
                                        + abs(w%flux%fhocn(1, 1)) + a0*w%work%flw(1, 1) + w%cice%p%c%Lfresh*w%work%fsnow(1, 1)*a0 &
                                        + LVAP*abs(w%flux%evap(1, 1)))
         ratio = abs(resid)/(1.1_wp*ICE_FERRMAX*w%dt*a0 + 1.0e-15_wp*sc)
         if (.not. ieee_is_finite(ratio)) ratio = huge(1.0_wp)
         worst_ratio = max(worst_ratio, ratio)
         worst_h = max(worst_h, abs(resid)/sc)
         thr_max = max(thr_max, w%flux%fswthru(1, 1))
         if (w%flux%meltt(1, 1) > 0.0_wp) nmelt = nmelt + 1
         if (w%flux%fswthru(1, 1) > 0.0_wp) nthru = nthru + 1
      end do
      call world_unmap(w)
      if (allocated(error)) return
   write (output_unit, '(a,es10.3,a,es10.3,a,es10.3,a,i0,a,i0,a,f7.2)') "sw wiring, 300 steps: worst heat residual / BL99 bound ", &
         worst_ratio, "; relative ", worst_h, "; worst |fswabs - fswthru - hand sum|/sw ", worst_dev, "; melting steps ", nmelt, &
         ", steps with fswthru ", nthru, "; max fswthru ", thr_max
      call check(error, nmelt > 20 .and. nthru > 100, "the run melts and transmits light")
      if (allocated(error)) return
      call check(error, worst_ratio <= 1.0_wp, "heat closes within the BL99 solver bound with shortwave on")
      if (allocated(error)) return
      call check(error, worst_dev <= STOL, "fswabs - fswthru is what the column absorbed")
   end subroutine test_closure

   function enthalpy(w) result(E)
      !! `E = sum_n (sum_k qicen vicen/nilyr + qsnon vsnon/nslyr)` of the single cell (1, 1) [J/m2].
      type(world_t), intent(in) :: w
      real(wp) :: E
      integer :: n, k

      E = 0.0_wp
      do n = 1, w%ncat
         do k = 1, w%nil
            E = E + w%cice%qicen(1, 1, n, k)*w%cice%vicen(1, 1, n)/real(w%nil, wp)
         end do
         E = E + w%cice%qsnon(1, 1, n, 1)*w%cice%vsnon(1, 1, n)
      end do
   end function enthalpy

   ! ------------------------------------------------------------------
   ! zero shortwave
   ! ------------------------------------------------------------------

   subroutine test_zero_sw(error)
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w, r
      real(wp), allocatable :: s4(:, :, :, :)
      type(ice_rad_state_t) :: zr
      integer :: ierr, istat, ist2
      logical :: same

      call world_random(w, 6, 5, 4, 7, 4242_int64)
      w%work%sw_down = 0.0_wp
      r = w
      ! reference: ice_step_therm1 on zero shortwave inputs (a radiation slot of zeros)
      call zr%init(w%nx, w%ny, w%ncat, w%nil, ierr)
      zr%fswsfcn = 0.0_wp; zr%fswintn = 0.0_wp; zr%fswthrun = 0.0_wp; zr%Iswabsn = 0.0_wp
      allocate (s4(w%nx, w%ny, w%ncat, 1), source=0.0_wp)
      call world_map(w)
      call world_map(r)
      call zr%enter_data()
      !$omp target enter data map(to: s4)
      call world_step(w, ierr, istat)
      call world_zero_fluxes(r)
      call world_push(r)
      r%cice%p%sw%sw_redist = r%redist
      call ice_step_therm1(r%cice, r%flux, r%work, zr, s4, r%is, r%ie, r%js, r%je, r%dt, ist2)
      call world_pull(r)
      !$omp target exit data map(delete: s4)
      call zr%exit_data()
      call world_unmap(w)
      call world_unmap(r)
      call check(error, ierr, ICE_RAD_OK, "radiation accepted")
      if (allocated(error)) return
      call check(error, istat + ist2, 0, "therm1 accepted both ways")
      if (allocated(error)) return
      same = all(bits3(w%cice%aicen) == bits3(r%cice%aicen)) .and. all(bits3(w%cice%vicen) == bits3(r%cice%vicen)) .and. &
             all(bits3(w%cice%vsnon) == bits3(r%cice%vsnon)) .and. all(bits3(w%cice%Tsfcn) == bits3(r%cice%Tsfcn)) .and. &
             all(bits3(w%flux%fhocnn) == bits3(r%flux%fhocnn)) .and. all(bits3(w%flux%freshn) == bits3(r%flux%freshn)) .and. &
             all(bits3(w%flux%fswabsn) == bits3(r%flux%fswabsn)) .and. all(bits3(w%flux%flwoutn) == bits3(r%flux%flwoutn))
      call check(error, same, "per-category state and fluxes bitwise equal to therm1 with zero shortwave inputs")
      if (allocated(error)) return
      same = all(bits2(w%flux%fswabs) == bits2(r%flux%fswabs)) .and. all(bits2(w%flux%fhocn) == bits2(r%flux%fhocn)) .and. &
             all(bits2(w%flux%fresh) == bits2(r%flux%fresh)) .and. all(bits2(w%flux%fsens) == bits2(r%flux%fsens)) .and. &
             all(bits2(w%flux%meltt) == bits2(r%flux%meltt))
      call check(error, same, "cell fluxes bitwise equal")
      if (allocated(error)) return
      same = all(abs(reshape(w%cice%qicen, [size(w%cice%qicen)]) - reshape(r%cice%qicen, [size(r%cice%qicen)])) == 0.0_wp)
      call check(error, same, "layer enthalpies bitwise equal")
      if (allocated(error)) return
      call check(error, all(w%flux%fswthru == 0.0_wp) .and. all(w%flux%fswthru_vis == 0.0_wp), "no transmitted shortwave")
      if (allocated(error)) return
      call check(error, all(w%rad%fswsfcn(w%is:w%ie, w%js:w%je, :) == 0.0_wp) .and. &
                 all(w%rad%Iswabsn(w%is:w%ie, w%js:w%je, :, :) == 0.0_wp), "radiation absorbs nothing")
   end subroutine test_zero_sw

   pure function bits2(a) result(b)
      real(wp), intent(in) :: a(:, :)
      integer(int64) :: b(size(a))
      b = transfer(a, b)
   end function bits2

   pure function bits3(a) result(b)
      real(wp), intent(in) :: a(:, :, :)
      integer(int64) :: b(size(a))
      b = transfer(a, b)
   end function bits3

   ! ------------------------------------------------------------------
   ! redistribution
   ! ------------------------------------------------------------------

   subroutine test_redist(error)
      !! `sw_redist` moves absorbed shortwave from the layers to the surface and must not change the total.
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: on, off
      integer :: ierr, istat, i, j, n, nmoved, ncheck
      real(wp) :: tot_on, tot_off, worst, dfsw, worst_fswabs

      call world_random(on, 8, 6, 5, 7, 99_int64)
      off = on
      off%redist = .false.
      call world_map(on)
      call world_step(on, ierr, istat)
      call world_unmap(on)
      call world_map(off)
      call world_step(off, ierr, istat)
      call world_unmap(off)
      nmoved = 0
      ncheck = 0
      worst = 0.0_wp
      worst_fswabs = 0.0_wp
      do j = on%js, on%je
         do i = on%is, on%ie
            do n = 1, on%ncat
               if (on%cice%aicen_init(i, j, n) <= on%cice%p%c%puny .or. on%work%ierr_n(i, j, n) /= 0_int32) cycle
               ncheck = ncheck + 1
               tot_on = on%rad%fswsfcn(i, j, n) + sum(on%rad%Iswabsn(i, j, n, :))
               tot_off = off%rad%fswsfcn(i, j, n) + sum(off%rad%Iswabsn(i, j, n, :))
               if (.not. (ieee_is_finite(tot_on) .and. ieee_is_finite(tot_off))) then
                  call test_failed(error, "non-finite absorbed total")
                  return
               end if
               worst = max(worst, abs(tot_on - tot_off)/max(off%work%sw_down(i, j), 1.0_wp))
               dfsw = abs(on%rad%fswsfcn(i, j, n) - off%rad%fswsfcn(i, j, n))
               if (dfsw > 1.0e-6_wp) nmoved = nmoved + 1
               ! the per-category absorbed term of the step is fswsfcn + fswintn + fswthrun in both
               if (.not. (ieee_is_finite(on%flux%fswabsn(i, j, n)) .and. ieee_is_finite(off%flux%fswabsn(i, j, n)))) then
                  call test_failed(error, "non-finite fswabsn")
                  return
               end if
     worst_fswabs = max(worst_fswabs, abs(on%flux%fswabsn(i, j, n) - off%flux%fswabsn(i, j, n))/max(off%work%sw_down(i, j), 1.0_wp))
            end do
         end do
      end do
      write (output_unit, '(a,i0,a,i0,a,es10.3,a,es10.3)') "sw_redist on vs off: ", nmoved, " of ", ncheck, &
         " categories had shortwave moved; worst absorbed-total difference / sw ", worst, "; worst fswabsn difference / sw ", &
         worst_fswabs
      call check(error, nmoved >= 3, "the redistribution moved shortwave in this world")
      if (allocated(error)) return
      call check(error, worst <= STOL, "per-category absorbed total (surface + layers) unchanged by sw_redist")
      if (allocated(error)) return
      call check(error, worst_fswabs <= STOL, "fswabsn unchanged by sw_redist")
   end subroutine test_redist

   ! ------------------------------------------------------------------
   ! producer
   ! ------------------------------------------------------------------

   subroutine test_producer(error)
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w, v
      integer :: ierr, istat, i, j, n, ncells, nthru
      real(wp) :: s, worst, pre
      logical :: ok_order, ok_eq

      call world_random(w, 8, 6, 5, 7, 31337_int64)
      call world_map(w)
      call world_step(w, ierr, istat)
      call world_unmap(w)
      call check(error, ierr + istat, 0, "step accepted")
      if (allocated(error)) return
      worst = 0.0_wp
      ok_order = .true.
      ok_eq = .true.
      ncells = 0
      nthru = 0
      do j = w%js, w%je
         do i = w%is, w%ie
            s = 0.0_wp
            do n = 1, w%ncat
               if (w%cice%aicen_init(i, j, n) > w%cice%p%c%puny .and. w%work%ierr_n(i, j, n) == 0_int32) &
                  s = s + w%cice%aicen_init(i, j, n)*w%rad%fswthrun(i, j, n)
            end do
       if (.not. (ieee_is_finite(s) .and. ieee_is_finite(w%flux%fswthru(i, j)) .and. ieee_is_finite(w%flux%fswthru_vis(i, j)))) then
               call test_failed(error, "non-finite transmitted shortwave")
               return
            end if
            worst = max(worst, abs(w%flux%fswthru(i, j) - s)/max(w%work%sw_down(i, j), 1.0_wp))
            ok_order = ok_order .and. w%flux%fswthru_vis(i, j) <= w%flux%fswthru(i, j) .and. w%flux%fswthru(i, j) >= 0.0_wp &
                       .and. w%flux%fswthru_vis(i, j) >= 0.0_wp
            ok_eq = ok_eq .and. w%flux%fswthru_vis(i, j) == w%flux%fswthru(i, j)
            ncells = ncells + 1
            if (s > 0.0_wp) nthru = nthru + 1
         end do
      end do
      write (output_unit, '(a,i0,a,i0,a,es10.3)') "producer: ", nthru, " of ", ncells, " cells transmit light; worst |fswthru - hand sum|/sw ", &
         worst
      call check(error, nthru >= ncells/3, "a third of the cells transmit")
      if (allocated(error)) return
      call check(error, worst <= STOL, "fswthru is the aicen_init-weighted hand sum of fswthrun")
      if (allocated(error)) return
      call check(error, ok_order, "0 <= fswthru_vis <= fswthru")
      if (allocated(error)) return
      call check(error, ok_eq, "fswthru_vis == fswthru (every transmitted watt is visible under CCSM3)")
      if (allocated(error)) return
      ! the ring is outside the owned range: untouched (zero accumulators)
      call check(error, w%flux%fswthru(1, 1) == 0.0_wp .and. w%flux%fswthru(w%nx, w%ny) == 0.0_wp, "ring untouched")
      if (allocated(error)) return
      ! additive: a second step on a pre-set accumulator keeps it (the world step zeroes first, so go through the shim directly)
      pre = 7.0_wp
      call world_random(v, 4, 4, 3, 4, 5_int64)
      call world_map(v)
      call world_zero_fluxes(v)
      v%flux%fswthru = pre
      v%flux%fswthru_vis = pre
      call world_push(v)
      call world_call(v, ierr, istat)
      call world_pull(v)
      call world_unmap(v)
      call check(error, ierr + istat, 0, "second step accepted")
      if (allocated(error)) return
      call check(error, all(v%flux%fswthru(v%is:v%ie, v%js:v%je) >= pre) .and. all(v%flux%fswthru(v%is:v%ie, v%js:v%je) < pre + 400.0_wp), &
                 "the producer ADDS to the accumulator")
      if (allocated(error)) return
      call check(error, v%flux%fswthru(1, 1) == pre .and. v%flux%fswthru_vis(1, 1) == pre, "ring still untouched (still the pre-set value)")
   end subroutine test_producer

   ! ------------------------------------------------------------------
   ! errors
   ! ------------------------------------------------------------------

   subroutine test_errors(error)
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w, clean, ref
      integer :: ierr, istat, i, j, ib, jb
      logical :: same

      ib = 3
      jb = 3
      call world_random(w, 6, 5, 4, 4, 2718_int64)
      w%work%sw_down(ib, jb) = 250.0_wp   ! the flagged cell is lit and iced
      w%cice%aicen(ib, jb, 1) = 0.4_wp
      w%cice%vicen(ib, jb, 1) = 0.4_wp
      w%cice%aicen_init = w%cice%aicen
      clean = w
      ref = w
      call world_map(clean)
      call world_step(clean, ierr, istat)
      call world_unmap(clean)
      call check(error, ierr + istat, 0, "clean run accepted")
      if (allocated(error)) return
      ! (1) a refused radiation call stops the step: nothing runs, nothing is touched
      w%rad%configured = .false.
      call world_map(w)
      call world_step(w, ierr, istat)
      call world_unmap(w)
      call check(error, ierr, ICE_RAD_ERR_NOT_CONFIGURED, "unconfigured slot refused")
      if (allocated(error)) return
      call check(error, istat, -1, "therm1 not run")
      if (allocated(error)) return
      same = all(bits3(w%cice%aicen) == bits3(ref%cice%aicen)) .and. all(bits3(w%cice%vicen) == bits3(ref%cice%vicen)) .and. &
    all(bits3(w%cice%Tsfcn) == bits3(ref%cice%Tsfcn)) .and. all(w%flux%fswthru == 0.0_wp) .and. all(w%flux%fswabs == 0.0_wp) .and. &
             all(w%flux%fresh == 0.0_wp)
      call check(error, same, "state and fluxes untouched after a refused radiation call")
      if (allocated(error)) return
      ! (2) a non-finite sw_down flags and freezes its own cell only
      w = ref
      w%work%sw_down(ib, jb) = ieee_value(1.0_wp, ieee_quiet_nan)
      call world_map(w)
      call world_step(w, ierr, istat)
      call world_unmap(w)
      call check(error, ierr + istat, 0, "step accepted (the flag is per cell)")
      if (allocated(error)) return
      call check(error, iand(w%cice%ice_err(ib, jb), ICE_ERR_NONFINITE) /= 0_int32, "the corrupt cell carries the error bit")
      if (allocated(error)) return
      same = w%cice%vicen(ib, jb, 1) == ref%cice%vicen(ib, jb, 1) .and. w%cice%aicen(ib, jb, 1) == ref%cice%aicen(ib, jb, 1) .and. &
   w%cice%Tsfcn(ib, jb, 1) == ref%cice%Tsfcn(ib, jb, 1) .and. w%flux%fswthru(ib, jb) == 0.0_wp .and. w%flux%fswabs(ib, jb) == 0.0_wp
      call check(error, same, "the corrupt cell is not committed and transmits nothing")
      if (allocated(error)) return
      do j = w%js, w%je
         do i = w%is, w%ie
            if (i == ib .and. j == jb) cycle
            same = w%cice%ice_err(i, j) == clean%cice%ice_err(i, j) .and. w%flux%fswthru(i, j) == clean%flux%fswthru(i, j) .and. &
                w%flux%fswabs(i, j) == clean%flux%fswabs(i, j) .and. all(w%cice%vicen(i, j, :) == clean%cice%vicen(i, j, :)) .and. &
                   all(w%cice%Tsfcn(i, j, :) == clean%cice%Tsfcn(i, j, :))
            call check(error, same, "the other cells are as in the clean run")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_errors

   ! ------------------------------------------------------------------
   ! device vs host
   ! ------------------------------------------------------------------

   subroutine test_device_vs_host(error)
      !! The shim against the host cell kernels (`ice_radiation_cell`, `ice_therm1_cell`) on a random world; the basal heat
      !! `fbot` (an independently tested launch) is taken from the shim's own output.  Whole arrays are compared, ring
      !! included, so an untouched ring is part of the check.
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w, r
      real(wp), allocatable :: s4(:, :, :, :)
      real(wp) :: worst, wa(40)
      character(len=12) :: names(40)
      integer :: ierr, istat, i, j, n, na, nbad, u
      real(wp) :: fthru_ref, fabs_ref

      call world_random(w, 9, 7, 5, 7, 20261113_int64)
      r = w
      call world_map(w)
      call world_step(w, ierr, istat)
      call check(error, ierr + istat, 0, "step accepted")
      if (.not. allocated(error)) then
         call check(error, ice_sw_wiring_zero_snow_ok(), "the snow absorption is still exactly zero on the device")
      end if
      call world_unmap(w)
      if (allocated(error)) return
      ! ---- host reference
      allocate (s4(r%nx, r%ny, r%ncat, 1), source=0.0_wp)
      r%work%fbot = w%work%fbot
      r%work%rside = w%work%rside
      r%work%wlat = w%work%wlat
      do n = 1, r%ncat
         do j = r%js, r%je
            do i = r%is, r%ie
       call ice_radiation_cell(i, j, n, r%nx, r%ny, r%ncat, r%nil, r%cice%p%sw%albicev, r%cice%p%sw%albicei, r%cice%p%sw%albsnowv, &
                          r%cice%p%sw%albsnowi, r%rad%fhtan, r%rad%snowpatch, r%cice%p%sw%sw_vis_frac, r%cice%aicen, r%cice%vicen, &
                                 r%cice%vsnon, r%cice%Tsfcn, r%work%sw_down, r%rad%alvn, r%rad%alin, r%rad%fswsfcn, r%rad%fswintn, &
                                       r%rad%fswthrun, r%rad%Iswabsn, r%rad%errn)
            end do
         end do
      end do
      do j = r%js, r%je
         do i = r%is, r%ie
            r%cice%ice_err(i, j) = ior(r%cice%ice_err(i, j), ior(ior(r%rad%errn(i, j, 1), r%rad%errn(i, j, 2)), &
                                                           ior(r%rad%errn(i, j, 3), ior(r%rad%errn(i, j, 4), r%rad%errn(i, j, 5)))))
         end do
      end do
      do n = 1, r%ncat
         do j = r%js, r%je
            do i = r%is, r%ie
              call ice_therm1_cell(i, j, n, r%nx, r%ny, r%ncat, r%nil, 1, r%dt, r%cice%p%c, r%cice%p%atm, r%cice%p%thermo%conduct, &
                                  r%cice%p%thermo%l_brine, r%cice%p%thermo%emissivity, r%cice%p%thermo%ice_ref_salinity, r%redist, &
                                    ICE_SW_FRAC, ICE_SW_DTEMP, ICE_NITERMAX, ICE_SFC_BULK, 0.0_wp, 0.0_wp, 10.0_wp, 10.0_wp, &
                                    r%work%uatm, r%work%vatm, r%work%wind, r%work%potT, r%work%Qa, r%work%rhoa, r%work%flw, r%work%fsnow, r%work%uvel, r%work%vvel, r%work%Tf, r%work%fbot, &
              r%cice%aicen_init, r%cice%aicen, r%cice%vicen, r%cice%vsnon, r%cice%Tsfcn, r%cice%qicen, r%cice%sicen, r%cice%qsnon, &
                                    r%rad%fswsfcn, r%rad%fswintn, r%rad%fswthrun, r%rad%Iswabsn, s4, &
           r%flux%freshn, r%flux%fsaltn, r%flux%fhocnn, r%flux%evapn, r%flux%fsensn, r%flux%flatn, r%flux%flwoutn, r%flux%fswabsn, &
                                    r%flux%melttn, r%flux%meltbn, r%flux%congeln, r%flux%snoicen, r%flux%thxn, r%work%strairxn, r%work%strairyn, r%cice%ice_err, r%work%ierr_n)
            end do
         end do
      end do
      do j = r%js, r%je
         do i = r%is, r%ie
            fthru_ref = 0.0_wp
            fabs_ref = 0.0_wp
            do n = 1, r%ncat
               if (r%cice%aicen_init(i, j, n) > r%cice%p%c%puny) then
                  fabs_ref = fabs_ref + r%cice%aicen_init(i, j, n)*r%flux%fswabsn(i, j, n)
                  if (r%flux%fswabsn(i, j, n) > 0.0_wp) fthru_ref = fthru_ref + r%cice%aicen_init(i, j, n)*r%rad%fswthrun(i, j, n)
               end if
            end do
            r%flux%fswabs(i, j) = fabs_ref
            r%flux%fswthru(i, j) = fthru_ref
            r%flux%fswthru_vis(i, j) = fthru_ref
         end do
      end do
      ! ---- compare every output
      na = 0
      call add(w%cice%aicen, r%cice%aicen, "aicen", w%nx*w%ny*w%ncat)
      call add(w%cice%vicen, r%cice%vicen, "vicen", w%nx*w%ny*w%ncat)
      call add(w%cice%vsnon, r%cice%vsnon, "vsnon", w%nx*w%ny*w%ncat)
      call add(w%cice%Tsfcn, r%cice%Tsfcn, "Tsfcn", w%nx*w%ny*w%ncat)
      call add(w%cice%qicen, r%cice%qicen, "qicen", w%nx*w%ny*w%ncat*w%nil)
      call add(w%cice%qsnon, r%cice%qsnon, "qsnon", w%nx*w%ny*w%ncat)
      call add(w%flux%freshn, r%flux%freshn, "freshn", w%nx*w%ny*w%ncat)
      call add(w%flux%fsaltn, r%flux%fsaltn, "fsaltn", w%nx*w%ny*w%ncat)
      call add(w%flux%fhocnn, r%flux%fhocnn, "fhocnn", w%nx*w%ny*w%ncat)
      call add(w%flux%evapn, r%flux%evapn, "evapn", w%nx*w%ny*w%ncat)
      call add(w%flux%fsensn, r%flux%fsensn, "fsensn", w%nx*w%ny*w%ncat)
      call add(w%flux%flatn, r%flux%flatn, "flatn", w%nx*w%ny*w%ncat)
      call add(w%flux%flwoutn, r%flux%flwoutn, "flwoutn", w%nx*w%ny*w%ncat)
      call add(w%flux%fswabsn, r%flux%fswabsn, "fswabsn", w%nx*w%ny*w%ncat)
      call add(w%flux%melttn, r%flux%melttn, "melttn", w%nx*w%ny*w%ncat)
      call add(w%flux%meltbn, r%flux%meltbn, "meltbn", w%nx*w%ny*w%ncat)
      call add(w%flux%congeln, r%flux%congeln, "congeln", w%nx*w%ny*w%ncat)
      call add(w%flux%snoicen, r%flux%snoicen, "snoicen", w%nx*w%ny*w%ncat)
      call add(w%work%strairxn, r%work%strairxn, "strairxn", w%nx*w%ny*w%ncat)
      call add(w%rad%alvn, r%rad%alvn, "alvn", w%nx*w%ny*w%ncat)
      call add(w%rad%alin, r%rad%alin, "alin", w%nx*w%ny*w%ncat)
      call add(w%rad%fswsfcn, r%rad%fswsfcn, "fswsfcn", w%nx*w%ny*w%ncat)
      call add(w%rad%fswintn, r%rad%fswintn, "fswintn", w%nx*w%ny*w%ncat)
      call add(w%rad%fswthrun, r%rad%fswthrun, "fswthrun", w%nx*w%ny*w%ncat)
      call add(w%rad%Iswabsn, r%rad%Iswabsn, "Iswabsn", w%nx*w%ny*w%ncat*w%nil)
      call add(w%flux%fswthru, r%flux%fswthru, "fswthru", w%nx*w%ny)
      call add(w%flux%fswthru_vis, r%flux%fswthru_vis, "fswthru_vis", w%nx*w%ny)
      call add(w%flux%fswabs, r%flux%fswabs, "fswabs", w%nx*w%ny)
      write (output_unit, '(a)', advance='no') "device vs host, worst relative difference per output:"
      worst = 0.0_wp
      nbad = 0
      do u = 1, na
         write (output_unit, '(1x,a,1x,es8.1)', advance='no') trim(names(u)), wa(u)
         if (wa(u) < 0.0_wp .or. wa(u) > DRTOL) nbad = nbad + 1
         worst = max(worst, wa(u))
      end do
      write (output_unit, '(a)') ""
      call check(error, nbad, 0, "every output of every cell and category matches the host cell kernels")
      if (allocated(error)) return
      call check(error, any(w%rad%fswthrun(w%is:w%ie, w%js:w%je, :) > 0.0_wp) .and. any(w%flux%fswthru > 0.0_wp), &
                 "the world transmits light")
   contains
      subroutine add(a, b, nm, m)
         real(wp), intent(in) :: a(*), b(*)
         character(len=*), intent(in) :: nm
         integer, intent(in) :: m
         na = na + 1
         names(na) = nm
         wa(na) = worst_rel(m, a, b)
      end subroutine add
   end subroutine test_device_vs_host

   ! ------------------------------------------------------------------
   ! throughput
   ! ------------------------------------------------------------------

   subroutine test_throughput(error)
      type(error_type), allocatable, intent(out) :: error
      type(world_t) :: w
      integer, parameter :: NX = 512, NY = 512, NC = 5, NL = 7, NREP = 3
      integer :: ierr, istat, rep, i, j, n, k
      real(wp) :: t0, t1
      real(wp) :: secs, Sk, T

      call world_alloc(w, NX, NY, NC, NL)
      w%work%sw_down = 200.0_wp
      w%work%potT = 271.5_wp
      w%work%frzmlt = -10.0_wp
      do n = 1, NC
         do j = 1, NY
            do i = 1, NX
               w%cice%aicen(i, j, n) = 0.18_wp + 0.02_wp*real(mod(i + j, 3), wp)
               w%cice%vicen(i, j, n) = w%cice%aicen(i, j, n)*(0.2_wp + 0.5_wp*real(n, wp))
               w%cice%vsnon(i, j, n) = w%cice%aicen(i, j, n)*merge(0.0_wp, 0.05_wp*real(n, wp), n < 2)
               w%cice%Tsfcn(i, j, n) = -1.0_wp
               do k = 1, NL
                  Sk = 3.0_wp
                  w%cice%sicen(i, j, n, k) = Sk
                  T = -0.5_wp - 0.1_wp*real(k, wp)
                  w%cice%qicen(i, j, n, k) = ice_q_from_T(T, Sk, w%cice%p%c, w%cice%p%thermo%l_brine)
               end do
               w%cice%qsnon(i, j, n, 1) = ice_qsno_from_T(-1.0_wp, w%cice%p%c)
            end do
         end do
      end do
      w%cice%aicen_init = w%cice%aicen
      call world_map(w)
      call world_step(w, ierr, istat)     ! warm-up: workspace, first launch
      call check(error, ierr + istat, 0, "warm-up step accepted")
      if (.not. allocated(error)) then
         t0 = wall_seconds()
         do rep = 1, NREP
            call zero_fluxes_impl(w%nx, w%ny, w%flux%fresh, w%flux%fsalt, w%flux%fhocn, w%flux%evap, w%flux%fsens, w%flux%flat, w%flux%flwout, w%flux%fswabs, w%flux%meltt, &
                                  w%flux%meltb, w%flux%congel, w%flux%snoice, w%flux%fswthru, w%flux%fswthru_vis)
            call world_call(w, ierr, istat)
         end do
         !$omp target update from(w%flux%fswthru, w%cice%ice_err)
         t1 = wall_seconds()
         secs = (t1 - t0)
         write (output_unit, '(a,f8.1,a,es10.3,a)') "sw wiring 512x512x5x7: ", 1.0e3_wp*secs/real(NREP, wp), " ms/step, ", &
            real(NX*NY*NC, wp)*real(NREP, wp)/secs, " cell-categories/s (radiation + therm1 + producer)"
         call check(error, ierr + istat, 0, "timed steps accepted")
         if (.not. allocated(error)) then
 call check(error, ieee_is_finite(sum(w%flux%fswthru(2:NX - 1, 2:NY - 1))) .and. sum(w%flux%fswthru(2:NX - 1, 2:NY - 1)) > 0.0_wp, &
                       "finite, positive transmitted light")
         end if
      end if
      call world_unmap(w)
      call ice_sw_wiring_cleanup()
   end subroutine test_throughput

   subroutine zero_fluxes_impl(nx, ny, fresh, fsalt, fhocn, evap, fsens, flat, flwout, fswabs, meltt, meltb, congel, &
                               snoice, fswthru, fswthru_vis)
      !! Zero the cell accumulators on the device (a launch, not a transfer); explicit-shape arrays.
      integer, intent(in) :: nx, ny
      real(wp), intent(inout) :: fresh(nx, ny), fsalt(nx, ny), fhocn(nx, ny), evap(nx, ny), fsens(nx, ny), flat(nx, ny)
      real(wp), intent(inout) :: flwout(nx, ny), fswabs(nx, ny), meltt(nx, ny), meltb(nx, ny), congel(nx, ny), snoice(nx, ny)
      real(wp), intent(inout) :: fswthru(nx, ny), fswthru_vis(nx, ny)
      integer :: i, j
      ! [acc->omp] dropped clause-less target data: acc data present(...) asserts residency, moves nothing (bare target data is invalid OpenMP)
      do concurrent(j=1:ny, i=1:nx)
         fresh(i, j) = 0.0_wp; fsalt(i, j) = 0.0_wp; fhocn(i, j) = 0.0_wp; evap(i, j) = 0.0_wp
         fsens(i, j) = 0.0_wp; flat(i, j) = 0.0_wp; flwout(i, j) = 0.0_wp; fswabs(i, j) = 0.0_wp
         meltt(i, j) = 0.0_wp; meltb(i, j) = 0.0_wp; congel(i, j) = 0.0_wp; snoice(i, j) = 0.0_wp
         fswthru(i, j) = 0.0_wp; fswthru_vis(i, j) = 0.0_wp
      end do
      ! [acc->omp] dropped clause-less end target data
   end subroutine zero_fluxes_impl

end module test_cice_sw_wiring
