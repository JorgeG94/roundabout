!! Tests of the WOMBAT-lite light + ecosystem source step (`rdb_wombatlite_light`,
!! `rdb_wombatlite_eco`, the carbonate field driver and the `ocean_wombatlite_source` shim).
!!
!! Where the expected numbers come from:
!!   * `tests/data/wombatlite_eco_oracle.txt`: columns of the UNMODIFIED reference OM3 WOMBAT-lite code
!!     in a closed-column harness (see that file's header): pools before and after one step, the step's
!!     forcing, the reference's carbonate fields and light diagnostics. Five variants: the OM3 defaults,
!!     a calcite-undersaturated state, a low-iron state (the dissolved-iron floor is active), 8
!!     sub-steps, and a minimal one (static CaCO3, no colloids, no N fixation).
!!   * identities that need no oracle: conservation of C, N (with the fixation term), Fe (with the
!!     CaCO3 scavenging leak) and the alkalinity balance; a dark column; positivity; dead layers
!!     untouched; the bottom-up sweep equal to an independent top-down one.
!!   * a counter: the source runs once per thermo interval on both the deferred and the in-stage
!!     paths of `pred_corr` (NetCDF builds, through the engine).
module test_wombatlite_eco
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_wombatlite_types, only: wl_params_t, wl_params_default, ocean_wombatlite_t, WL_NTRACER, WL_NO3, WL_PHY, &
                                   WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, &
                                   WL_ALK, WL_FE, WL_PCHL
   use rdb_wombatlite_light, only: wl_light_impl, wl_light_optical_depth, wl_par0_impl
   use rdb_wombatlite_eco, only: wl_eco_cell, wl_eco_impl, wl_dfe_floor_impl, wl_nsub
   use rdb_wombatlite_carbonate, only: wl_carbonate_eco_impl, wl_carbonate_cell, wl_carbonate_count_nonfinite, &
                                       WL_MAX_ITER
   use rdb_wombatlite, only: ocean_wombatlite_source, SIL_SURF
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_teos10_convert, only: ct_from_pt, sr_from_sp
#ifndef RDB_NO_NETCDF
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
#endif
   implicit none
   private

   public :: collect_wombatlite_eco_tests

   real(wp), parameter :: WL_ORACLE_RTOL = 1.0e-12_wp
      !! One step from the reference state, reference carbonate fields: relative tolerance on every
      !! tracer. The Python prototype reaches 4e-16; the 1e-12 leaves room for the different `exp` /
      !! `pow` library (`rdb_safe_math`) and the FMA of a contracting build.
   real(wp), parameter :: WL_ORACLE_ATOL = 1.0e-18_wp
      !! Absolute floor (mol kg-1) below which a tracer is compared absolutely (iron pools are ~1e-12).
   real(wp), parameter :: WL_LIGHT_RTOL = 1.0e-12_wp
      !! Layer-mean and mixed-layer-mean PAR against the reference (bitwise in the prototype).
   real(wp), parameter :: WL_OWN_CARB_RTOL = 1.0e-11_wp
      !! One step with OUR carbonate solver instead of the reference fields. The solver differs from
      !! the reference by ~1e-10 in the carbonate outputs (`test_wombatlite_carbonate`) and the
      !! measured step difference is 1.1e-15 (iterations: max 5 of 50).
   real(wp), parameter :: WL_CONS_RTOL = 1.0e-13_wp
      !! Conservation identities of a closed column, relative to the pool total.
   real(wp), parameter :: WL_TSCONV_RTOL = 1.0e-9_wp
      !! `carbonate_ts = "convert"` against feeding the unconverted (potential, practical) values.
   integer, parameter :: MAXLAY = 25
   character(len=*), parameter :: DATA_FILE = "wombatlite_eco_oracle.txt"

   type :: wl_record_t
      !! One column at one step of the oracle (bottom-up, live layers only).
      integer :: step = 0
      integer :: nlive = 0
      real(wp) :: hbl = 0.0_wp, par0 = 0.0_wp, zeuphot = 0.0_wp
      real(wp) :: dz(MAXLAY) = 0.0_wp, temp(MAXLAY) = 0.0_wp, salt(MAXLAY) = 0.0_wp
      real(wp) :: x0(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: x1(WL_NTRACER, MAXLAY) = 0.0_wp
      real(wp) :: carb(5, MAXLAY) = 0.0_wp
         !! htotal, co3, co2star, omega_cal, omega_ara of the reference.
      real(wp) :: rad(3, MAXLAY) = 0.0_wp
         !! radbio, radmid, radmld of the reference.
   end type wl_record_t

   type :: wl_variant_t
      !! One reference run: its parameters and its records.
      character(len=24) :: name = ""
      type(wl_params_t) :: p
      real(wp) :: dt = 0.0_wp
      integer :: nrec = 0
      type(wl_record_t), allocatable :: rec(:)
   end type wl_variant_t

contains

   subroutine collect_wombatlite_eco_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("eco_light_vs_oracle", test_light_oracle), &
                  new_unittest("eco_step_vs_oracle_reference_carbonate", test_step_oracle_ref), &
                  new_unittest("eco_step_vs_oracle_own_carbonate", test_step_oracle_own), &
                  new_unittest("eco_carbonate_iterations_on_oracle_columns", test_carbonate_iterations), &
                  new_unittest("eco_conservation_closed_column", test_conservation), &
                  new_unittest("eco_dark_column", test_dark), &
                  new_unittest("eco_positive_over_30_days", test_positivity), &
                  new_unittest("eco_dead_layers_untouched", test_dead_layers), &
                  new_unittest("eco_bottom_up_equals_top_down", test_flip_twin), &
                  new_unittest("eco_carbonate_ts_convert", test_ts_convert), &
                  new_unittest("eco_slot_off_is_inert", test_slot_off), &
                  new_unittest("eco_nonfinite_inputs_stay_nan", test_nonfinite) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("eco_source_once_per_thermo_interval", test_counter) &
                  , new_unittest("eco_source_refusals", test_refusals) &
#endif
                  ]
   end subroutine collect_wombatlite_eco_tests

   ! ------------------------------------------------------------------
   ! Oracle data
   ! ------------------------------------------------------------------

   subroutine load_oracle(variants, ierr)
      !! Read `tests/data/wombatlite_eco_oracle.txt` (two passes: count, then fill).
      type(wl_variant_t), allocatable, intent(out) :: variants(:)
      integer, intent(out) :: ierr
      character(len=512) :: root, path, line
      character(len=24) :: nm
      integer :: n, u, ios, nvar, iv, ir, k, nl, c1, c2, c3, st, ic, jc
      real(wp) :: rho0, dt, dtn, v(37)
      character(len=1) :: tag

      call get_environment_variable("RDB_SOURCE_DIR", root, length=n)
      if (n > 0) then
         path = trim(root)//"/tests/data/"//DATA_FILE
      else
         path = "tests/data/"//DATA_FILE
      end if
      ierr = 0
      open (newunit=u, file=trim(path), status="old", action="read", iostat=ios)
      if (ios /= 0) then
         ierr = 1
         allocate (variants(0))
         return
      end if
      nvar = 0
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (line(1:1) == "V") nvar = nvar + 1
      end do
      allocate (variants(nvar))
      ! count records per variant
      rewind (u)
      iv = 0
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (line(1:1) == "V") then
            iv = iv + 1
         else if (line(1:1) == "R") then
            variants(iv)%nrec = variants(iv)%nrec + 1
         end if
      end do
      do iv = 1, nvar
         allocate (variants(iv)%rec(variants(iv)%nrec))
      end do
      rewind (u)
      iv = 0
      ir = 0
      do
         read (u, '(a)', iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0 .or. line(1:1) == "#") cycle
         if (line(1:1) == "V") then
            iv = iv + 1
            ir = 0
            read (line(2:), *) nm, rho0, dt, dtn, c1, c2, c3
            variants(iv)%name = nm
            variants(iv)%dt = dt
            variants(iv)%p = wl_params_default()
            variants(iv)%p%Rho_0 = rho0
            variants(iv)%p%dt_npzd = dtn
            variants(iv)%p%do_caco3_dynamics = c1 == 1
            variants(iv)%p%do_colloidal_shunt = c2 == 1
            variants(iv)%p%do_nitrogen_fixation = c3 == 1
         else if (line(1:1) == "R") then
            ir = ir + 1
            read (line(2:), *) st, ic, jc, nl, variants(iv)%rec(ir)%hbl, variants(iv)%rec(ir)%par0, &
               variants(iv)%rec(ir)%zeuphot
            variants(iv)%rec(ir)%step = st
            variants(iv)%rec(ir)%nlive = nl
            do k = 1, nl
               read (u, *) v
               variants(iv)%rec(ir)%dz(k) = v(1)
               variants(iv)%rec(ir)%temp(k) = v(2)
               variants(iv)%rec(ir)%salt(k) = v(3)
               variants(iv)%rec(ir)%x0(:, k) = v(4:16)
               variants(iv)%rec(ir)%x1(:, k) = v(17:29)
               variants(iv)%rec(ir)%carb(:, k) = v(30:34)
               variants(iv)%rec(ir)%rad(:, k) = v(35:37)
            end do
         end if
      end do
      close (u)
      tag = " "
      if (tag == "x") ierr = 2
   end subroutine load_oracle

   ! ------------------------------------------------------------------
   ! One column through the four kernels (bottom-up, nx = ny = 1)
   ! ------------------------------------------------------------------

   subroutine run_column(r, p, dt, use_ref_carb, x, rad, zeu, carb_out, par_override)
      !! Light, carbonate (the reference's fields or ours), the ecosystem sub-steps and the iron floor
      !! for the column of record `r`, starting from `x` (13 x nz, in/out). `rad` returns the layer-mean
      !! and mixed-layer-mean PAR, `zeu` the euphotic depth, `carb_out` the carbonate fields used.
      type(wl_record_t), intent(in) :: r
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      logical, intent(in) :: use_ref_carb
      real(wp), intent(inout) :: x(WL_NTRACER, MAXLAY)
      real(wp), intent(out) :: rad(2, MAXLAY), zeu, carb_out(5, MAXLAY)
      real(wp), intent(in), optional :: par_override
      integer :: nz, k, nsub
      real(wp), allocatable :: h(:, :, :), t(:, :, :), s(:, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :)
      real(wp), allocatable :: hp(:, :, :), co3(:, :, :), co2(:, :, :), oc(:, :, :), oa(:, :, :)
      real(wp), allocatable :: no3(:, :, :), phy(:, :, :), phyfe(:, :, :), o2(:, :, :), zoo(:, :, :)
      real(wp), allocatable :: zoofe(:, :, :), det(:, :, :), detfe(:, :, :), caco3(:, :, :), dic(:, :, :)
      real(wp), allocatable :: alk(:, :, :), fe(:, :, :), pchl(:, :, :)
      real(wp) :: par0(1, 1), hbl(1, 1), zeuph(1, 1), dtsb

      nz = r%nlive
      allocate (h(1, 1, nz), t(1, 1, nz), s(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz))
      allocate (hp(1, 1, nz), co3(1, 1, nz), co2(1, 1, nz), oc(1, 1, nz), oa(1, 1, nz))
      allocate (no3(1, 1, nz), phy(1, 1, nz), phyfe(1, 1, nz), o2(1, 1, nz), zoo(1, 1, nz), zoofe(1, 1, nz))
      allocate (det(1, 1, nz), detfe(1, 1, nz), caco3(1, 1, nz), dic(1, 1, nz), alk(1, 1, nz), fe(1, 1, nz))
      allocate (pchl(1, 1, nz))
      do k = 1, nz
         h(1, 1, k) = r%dz(k)
         t(1, 1, k) = r%temp(k)
         s(1, 1, k) = r%salt(k)
         no3(1, 1, k) = x(WL_NO3, k)
         phy(1, 1, k) = x(WL_PHY, k)
         phyfe(1, 1, k) = x(WL_PHYFE, k)
         o2(1, 1, k) = x(WL_O2, k)
         zoo(1, 1, k) = x(WL_ZOO, k)
         zoofe(1, 1, k) = x(WL_ZOOFE, k)
         det(1, 1, k) = x(WL_DET, k)
         detfe(1, 1, k) = x(WL_DETFE, k)
         caco3(1, 1, k) = x(WL_CACO3, k)
         dic(1, 1, k) = x(WL_DIC, k)
         alk(1, 1, k) = x(WL_ALK, k)
         fe(1, 1, k) = x(WL_FE, k)
         pchl(1, 1, k) = x(WL_PCHL, k)
         hp(1, 1, k) = r%carb(1, k)
         co3(1, 1, k) = r%carb(2, k)
         co2(1, 1, k) = r%carb(3, k)
         oc(1, 1, k) = r%carb(4, k)
         oa(1, 1, k) = r%carb(5, k)
      end do
      zw = 0.0_wp
      rb = 0.0_wp
      rm = 0.0_wp
      par0(1, 1) = r%par0
      if (present(par_override)) par0(1, 1) = par_override
      hbl(1, 1) = r%hbl
      zeuph = 0.0_wp
      nsub = wl_nsub(dt, p%dt_npzd)
      dtsb = dt/real(nsub, wp)

      ! GPU build (`mem:separate`): every array a kernel touches must be device-present.
      !$omp target data map(to: h, t, s, par0, hbl) map(tofrom: zw, rb, rm, zeuph, hp, co3, co2, oc, oa, no3, phy, phyfe, o2, &
      !$omp&            zoo, zoofe, det, detfe, caco3, dic, alk, fe, pchl)
      call wl_light_impl(1, 1, nz, p%Rho_0, h, pchl, det, caco3, par0, hbl, zw, rb, rm, zeuph)
      if (.not. use_ref_carb) then
         call wl_carbonate_eco_impl(1, 1, nz, h, t, s, no3, dic, alk, SIL_SURF, zw, .false., hp, co2, co3, oc, oa)
      end if
      call wl_eco_impl(1, 1, nz, p, dtsb, nsub, h, t, s, hbl, zw, rb, rm, hp, co3, co2, oc, oa, no3, phy, phyfe, &
                       o2, zoo, zoofe, det, detfe, caco3, dic, alk, fe, pchl)
      call wl_dfe_floor_impl(1, 1, nz, p, h, fe)
      !$omp end target data
      do k = 1, nz
         x(WL_NO3, k) = no3(1, 1, k)
         x(WL_PHY, k) = phy(1, 1, k)
         x(WL_PHYFE, k) = phyfe(1, 1, k)
         x(WL_O2, k) = o2(1, 1, k)
         x(WL_ZOO, k) = zoo(1, 1, k)
         x(WL_ZOOFE, k) = zoofe(1, 1, k)
         x(WL_DET, k) = det(1, 1, k)
         x(WL_DETFE, k) = detfe(1, 1, k)
         x(WL_CACO3, k) = caco3(1, 1, k)
         x(WL_DIC, k) = dic(1, 1, k)
         x(WL_ALK, k) = alk(1, 1, k)
         x(WL_FE, k) = fe(1, 1, k)
         x(WL_PCHL, k) = pchl(1, 1, k)
         rad(1, k) = rb(1, 1, k)
         rad(2, k) = rm(1, 1, k)
         carb_out(:, k) = [hp(1, 1, k), co3(1, 1, k), co2(1, 1, k), oc(1, 1, k), oa(1, 1, k)]
      end do
      zeu = zeuph(1, 1)
   end subroutine run_column

   pure function rel_err(a, b, atol) result(e)
      !! Relative difference with an absolute floor: `|a-b| / max(|b|, atol)`.
      real(wp), intent(in) :: a, b, atol
      real(wp) :: e
      e = abs(a - b)/max(abs(b), atol)
   end function rel_err

   ! ------------------------------------------------------------------
   ! Light
   ! ------------------------------------------------------------------

   subroutine test_light_oracle(error)
      !! Layer-mean PAR, mixed-layer-mean PAR and euphotic depth of every oracle column.
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER, MAXLAY), rad(2, MAXLAY), cb(5, MAXLAY), zeu, w_rb, w_rm, w_ze
      integer :: iv, ir, k, ierr, nrec

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      w_rb = 0.0_wp
      w_rm = 0.0_wp
      w_ze = 0.0_wp
      nrec = 0
      do iv = 1, size(var)
         do ir = 1, var(iv)%nrec
            associate (r => var(iv)%rec(ir))
               x = 0.0_wp
               x(:, 1:r%nlive) = r%x0(:, 1:r%nlive)
               call run_column(r, var(iv)%p, var(iv)%dt, .true., x, rad, zeu, cb)
               nrec = nrec + 1
               do k = 1, r%nlive
                  w_rb = max(w_rb, rel_err(rad(1, k), r%rad(1, k), 1.0e-300_wp))
                  w_rm = max(w_rm, rel_err(rad(2, k), r%rad(3, k), 1.0e-300_wp))
               end do
               w_ze = max(w_ze, abs(zeu - r%zeuphot))
            end associate
         end do
      end do
      write (*, '(a,i0,a,3es10.2)') "wombatlite light oracle: records ", nrec, "; worst rel radbio, radmld, abs zeuphot ", &
         w_rb, w_rm, w_ze
      call check(error, w_rb <= WL_LIGHT_RTOL, "layer-mean PAR differs from the reference")
      if (allocated(error)) return
      call check(error, w_rm <= WL_LIGHT_RTOL, "mixed-layer-mean PAR differs from the reference")
      if (allocated(error)) return
      call check(error, w_ze <= WL_LIGHT_RTOL*100.0_wp, "euphotic depth differs from the reference")
   end subroutine test_light_oracle

   ! ------------------------------------------------------------------
   ! The step against the oracle
   ! ------------------------------------------------------------------

   subroutine oracle_step(use_ref_carb, rtol, label, error)
      logical, intent(in) :: use_ref_carb
      real(wp), intent(in) :: rtol
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER, MAXLAY), rad(2, MAXLAY), cb(5, MAXLAY), zeu, wv(WL_NTRACER)
      real(wp) :: e
      integer :: iv, ir, k, n, ierr, nbad
      character(len=256) :: msg

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      nbad = 0
      do iv = 1, size(var)
         wv = 0.0_wp
         do ir = 1, var(iv)%nrec
            associate (r => var(iv)%rec(ir))
               x = 0.0_wp
               x(:, 1:r%nlive) = r%x0(:, 1:r%nlive)
               call run_column(r, var(iv)%p, var(iv)%dt, use_ref_carb, x, rad, zeu, cb)
               do k = 1, r%nlive
                  do n = 1, WL_NTRACER
                     e = rel_err(x(n, k), r%x1(n, k), WL_ORACLE_ATOL)
                     wv(n) = max(wv(n), e)
                     if (.not. (e <= rtol)) nbad = nbad + 1
                  end do
               end do
            end associate
         end do
         write (msg, '(3a,13es9.1)') "wombatlite ", label, " ["//trim(var(iv)%name)//"] worst rel per tracer: ", wv
         write (*, '(a)') trim(msg)
      end do
      call check(error, nbad, 0, "tracers differ from the reference step ("//label//")")
   end subroutine oracle_step

   subroutine test_step_oracle_ref(error)
      !! One step from the reference state with the reference's carbonate fields: all 13 tracers.
      type(error_type), allocatable, intent(out) :: error
      call oracle_step(.true., WL_ORACLE_RTOL, "reference carbonate", error)
   end subroutine test_step_oracle_ref

   subroutine test_step_oracle_own(error)
      !! The same with OUR carbonate solver in the loop (the difference is the solver's own).
      type(error_type), allocatable, intent(out) :: error
      call oracle_step(.false., WL_OWN_CARB_RTOL, "own carbonate", error)
   end subroutine test_step_oracle_own

   subroutine test_carbonate_iterations(error)
      !! Iteration counts of the pH solver on the realistic oracle fields (every live cell).
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: h, co2, hco3, co3, oc, oa, alpha, pco2, zw, phos
      integer :: iv, ir, k, nit, ierr, ncell, nmax, nsum, hist(0:WL_MAX_ITER), nbad
      logical :: ok

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      ncell = 0
      nmax = 0
      nsum = 0
      nbad = 0
      hist = 0
      do iv = 1, size(var)
         do ir = 1, var(iv)%nrec
            associate (r => var(iv)%rec(ir))
               zw = 0.0_wp
               do k = r%nlive, 1, -1
                  zw = zw + r%dz(k)
                  phos = max(0.0_wp, r%x0(WL_NO3, k)/16.0_wp)
                  call wl_carbonate_cell(r%temp(k), r%salt(k), r%x0(WL_DIC, k), r%x0(WL_ALK, k), phos, SIL_SURF, zw, &
                                         h, co2, hco3, co3, oc, oa, alpha, pco2, nit, ok)
                  if (.not. ok) nbad = nbad + 1
                  ncell = ncell + 1
                  nsum = nsum + nit
                  nmax = max(nmax, nit)
                  hist(nit) = hist(nit) + 1
               end do
            end associate
         end do
      end do
      write (*, '(a,i0,a,f5.2,a,i0,a,i0)') "wombatlite carbonate iterations on oracle fields: cells ", ncell, ", mean ", &
         real(nsum, wp)/real(ncell, wp), ", max ", nmax, " of ", WL_MAX_ITER
      write (*, '(a,50i6)') "  histogram (iterations 0..): ", hist
      call check(error, nbad, 0, "a carbonate solve failed on a realistic field")
      if (allocated(error)) return
      call check(error, nmax < 20, "realistic worst-case iteration count must stay well below the cap")
   end subroutine test_carbonate_iterations

   ! ------------------------------------------------------------------
   ! Conservation
   ! ------------------------------------------------------------------

   subroutine test_conservation(error)
      !! Closed-column identities over every oracle cell, one full step (all sub-steps):
      !!   C   = dic + phy + det + zoo + caco3                          conserved
      !!   N   = no3 + (phy + det + zoo) 16/122                         changes by the fixation only
      !!   Fe  = fe + phyfe + detfe + zoofe                             changes by the CaCO3 leak only
      !!   Alk : dAlk = -(dNO3 - fixation) - 2 dCaCO3
      !! (the dissolved-iron floor is left out: it creates iron by design).
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER), x0(WL_NTRACER), nfix, leak, sc, wc, wn, wf, wa
      real(wp) :: dc, dn, dfe, dalk
      integer :: iv, ir, k, ierr, nsub, nfixcells
      type(wl_params_t) :: p

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      wc = 0.0_wp
      wn = 0.0_wp
      wf = 0.0_wp
      wa = 0.0_wp
      nfixcells = 0
      do iv = 1, size(var)
         p = var(iv)%p
         nsub = wl_nsub(var(iv)%dt, p%dt_npzd)
         do ir = 1, var(iv)%nrec
            associate (r => var(iv)%rec(ir))
               do k = 1, r%nlive
                  x0 = r%x0(:, k)
                  x = x0
                  call wl_eco_cell(p, var(iv)%dt/real(nsub, wp), nsub, r%temp(k), r%salt(k), &
                                   (sum(r%dz(k:r%nlive)) <= r%hbl), r%rad(1, k), r%rad(3, k), r%carb(1, k), &
                                   r%carb(2, k), r%carb(3, k), r%carb(4, k), r%carb(5, k), x, nfix, leak)
                  if (nfix > 0.0_wp) nfixcells = nfixcells + 1
                  dc = (x(WL_DIC) + x(WL_PHY) + x(WL_DET) + x(WL_ZOO) + x(WL_CACO3)) &
                       - (x0(WL_DIC) + x0(WL_PHY) + x0(WL_DET) + x0(WL_ZOO) + x0(WL_CACO3))
                  sc = max(abs(x0(WL_DIC)), 1.0e-300_wp)
                  wc = max(wc, abs(dc)/sc)
                  dn = (x(WL_NO3) + (x(WL_PHY) + x(WL_DET) + x(WL_ZOO))*16.0_wp/122.0_wp) &
                       - (x0(WL_NO3) + (x0(WL_PHY) + x0(WL_DET) + x0(WL_ZOO))*16.0_wp/122.0_wp)
                  sc = max(abs(x0(WL_NO3)) + (x0(WL_PHY) + x0(WL_DET) + x0(WL_ZOO))*16.0_wp/122.0_wp, 1.0e-300_wp)
                  wn = max(wn, abs(dn - nfix)/sc)
                  dfe = (x(WL_FE) + x(WL_PHYFE) + x(WL_DETFE) + x(WL_ZOOFE)) &
                        - (x0(WL_FE) + x0(WL_PHYFE) + x0(WL_DETFE) + x0(WL_ZOOFE))
                  sc = max(x0(WL_FE) + x0(WL_PHYFE) + x0(WL_DETFE) + x0(WL_ZOOFE), 1.0e-300_wp)
                  wf = max(wf, abs(dfe + leak)/sc)
                  dalk = x(WL_ALK) - x0(WL_ALK)
                  sc = max(abs(x0(WL_ALK)), 1.0e-300_wp)
                  wa = max(wa, abs(dalk + (x(WL_NO3) - x0(WL_NO3) - nfix) + 2.0_wp*(x(WL_CACO3) - x0(WL_CACO3)))/sc)
               end do
            end associate
         end do
      end do
      write (*, '(a,4es10.2,a,i0)') "wombatlite conservation worst rel (C, N-fix, Fe+leak, Alk): ", wc, wn, wf, wa, &
         "; cells with fixation: ", nfixcells
      call check(error, nfixcells > 0, "the fixation term must be exercised (non-vacuous N check)")
      if (allocated(error)) return
      call check(error, wc <= WL_CONS_RTOL, "carbon is not conserved")
      if (allocated(error)) return
      call check(error, wn <= WL_CONS_RTOL, "nitrogen changes by more than the fixation")
      if (allocated(error)) return
      call check(error, wf <= WL_CONS_RTOL, "iron changes by more than the CaCO3 scavenging leak")
      if (allocated(error)) return
      call check(error, wa <= WL_CONS_RTOL, "alkalinity balance -(dNO3 - fixation) - 2 dCaCO3 broken")
   end subroutine test_conservation

   ! ------------------------------------------------------------------
   ! Dark column, positivity, dead layers
   ! ------------------------------------------------------------------

   subroutine test_dark(error)
      !! No surface light: no light anywhere (`radbio`, `euphotic depth` exactly 0), no growth (the
      !! phytoplankton and the dissolved oxygen only fall, nitrate only rises: no uptake, no
      !! fixation) and the growth-coupled chlorophyll term is 0. NOTE (finding): the Geider relaxation
      !! `(theta - chl:C)/tau` is NOT switched off in the dark: with `radmld = 0` its target is
      !! `phymaxqc`, so chl:C creeps UP toward the maximum, as in the reference.
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER, MAXLAY), x0(WL_NTRACER, MAXLAY), rad(2, MAXLAY), cb(5, MAXLAY), zeu
      real(wp) :: chl0, chl1, rad_max, worst_up
      integer :: ir, k, ierr
      logical :: ok_phy, ok_o2, ok_no3

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      ok_phy = .true.
      ok_o2 = .true.
      ok_no3 = .true.
      rad_max = 0.0_wp
      worst_up = 1.0_wp
      do ir = 1, var(1)%nrec
         associate (r => var(1)%rec(ir))
            x = 0.0_wp
            x(:, 1:r%nlive) = r%x0(:, 1:r%nlive)
            x0 = x
            call run_column(r, var(1)%p, var(1)%dt, .false., x, rad, zeu, cb, par_override=0.0_wp)
            rad_max = max(rad_max, maxval(abs(rad(:, 1:r%nlive))), abs(zeu))
            do k = 1, r%nlive
               if (x(WL_PHY, k) > x0(WL_PHY, k)*(1.0_wp + 1.0e-14_wp)) ok_phy = .false.
               if (x(WL_O2, k) > x0(WL_O2, k)*(1.0_wp + 1.0e-14_wp)) ok_o2 = .false.
               if (x(WL_NO3, k) < x0(WL_NO3, k)*(1.0_wp - 1.0e-14_wp)) ok_no3 = .false.
               if (x0(WL_PHY, k) > 1.0e-10_wp) then
                  chl0 = x0(WL_PCHL, k)/x0(WL_PHY, k)
                  chl1 = x(WL_PCHL, k)/x(WL_PHY, k)
                  if (chl0 < 0.03_wp) worst_up = min(worst_up, (chl1 - chl0)/chl0)
               end if
            end do
         end associate
      end do
      call check(error, rad_max == 0.0_wp, "a dark column must have exactly zero PAR and euphotic depth")
      if (allocated(error)) return
      call check(error, ok_phy, "phytoplankton grew in the dark")
      if (allocated(error)) return
      call check(error, ok_o2, "oxygen was produced in the dark")
      if (allocated(error)) return
      call check(error, ok_no3, "nitrate was taken up in the dark")
      if (allocated(error)) return
      call check(error, worst_up > -1.0e-12_wp, "chl:C fell in the dark (only the relaxation toward the maximum is expected)")
   end subroutine test_dark

   subroutine test_positivity(error)
      !! Every pool stays >= 0 and finite over 30 days of 7200 s source steps from a positive state, at
      !! the lit surface PAR of the oracle (light, carbonate and mixed-layer flag held fixed).
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER), nfix, leak, dt, dtsb, worst_min
      integer :: iv, ir, k, n, step, ierr, nsub, nneg, ncol
      type(wl_params_t) :: p

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      dt = 7200.0_wp
      nneg = 0
      ncol = 0
      worst_min = 0.0_wp
      do iv = 1, 2
         p = var(iv)%p
         nsub = wl_nsub(dt, p%dt_npzd)
         dtsb = dt/real(nsub, wp)
         do ir = 1, var(iv)%nrec
            associate (r => var(iv)%rec(ir))
               if (r%par0 <= 0.0_wp) cycle
               do k = 1, r%nlive
                  x = r%x0(:, k)
                  if (any(x < 0.0_wp)) cycle
                  ncol = ncol + 1
                  do step = 1, 30*12
                     call wl_eco_cell(p, dtsb, nsub, r%temp(k), r%salt(k), (sum(r%dz(k:r%nlive)) <= r%hbl), &
                                      r%rad(1, k), r%rad(3, k), r%carb(1, k), r%carb(2, k), r%carb(3, k), &
                                      r%carb(4, k), r%carb(5, k), x, nfix, leak)
                     do n = 1, WL_NTRACER
                        if (.not. ieee_is_finite(x(n))) then
                           nneg = nneg + 1
                        else if (x(n) < 0.0_wp) then
                           nneg = nneg + 1
                           worst_min = min(worst_min, x(n))
                        end if
                     end do
                     if (nneg > 0) exit
                  end do
               end do
            end associate
         end do
      end do
      write (*, '(a,i0,a,i0,a,es10.2)') "wombatlite positivity: cell histories ", ncol, ", negative/non-finite pools ", &
         nneg, ", most negative ", worst_min
      call check(error, ncol > 0, "no positive lit cell to integrate")
      if (allocated(error)) return
      call check(error, nneg, 0, "a pool went negative or non-finite over 30 days")
   end subroutine test_positivity

   subroutine test_dead_layers(error)
      !! Layers at or below `H_VANISHED` (a collapsed top layer, bed fillers) are neither read nor
      !! written, in the light sweep, the ecosystem and the iron floor, bitwise; and the live layers
      !! match the same column without them.
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp) :: x(WL_NTRACER, MAXLAY), rad(2, MAXLAY), cb(5, MAXLAY), zeu
      real(wp), allocatable :: h(:, :, :), pools(:, :, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :)
      real(wp) :: par0(1, 1), hbl(1, 1), zeuph(1, 1), sentinel
      integer :: ierr, nz, k, ir
      logical :: same
      type(wl_params_t) :: p

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      p = var(1)%p
      ir = 1
      do while (var(1)%rec(ir)%par0 <= 0.0_wp .or. var(1)%rec(ir)%nlive < 20)
         ir = ir + 1
      end do
      associate (r => var(1)%rec(ir))
         ! the lit deep column with two dead layers at the bed (k = 1, 2) and one at the top (k = nz)
         nz = r%nlive + 3
         allocate (h(1, 1, nz), pools(1, 1, nz, WL_NTRACER), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz))
         sentinel = -4.25e7_wp
         h = 1.0e-5_wp
         pools = sentinel
         zw = sentinel
         rb = sentinel
         rm = sentinel
         do k = 1, r%nlive
            h(1, 1, k + 2) = r%dz(k)
            pools(1, 1, k + 2, :) = r%x0(:, k)
         end do
         par0 = r%par0
         hbl = r%hbl
         zeuph = 0.0_wp
         !$omp target data map(to: h, pools, par0, hbl) map(tofrom: zw, rb, rm, zeuph)
         call wl_light_impl(1, 1, nz, p%Rho_0, h, pools(:, :, :, WL_PCHL), pools(:, :, :, WL_DET), &
                            pools(:, :, :, WL_CACO3), par0, hbl, zw, rb, rm, zeuph)
         !$omp end target data
         same = .true.
         do k = 1, nz
            if (h(1, 1, k) > H_VANISHED) cycle
            if (zw(1, 1, k) /= sentinel .or. rb(1, 1, k) /= sentinel .or. rm(1, 1, k) /= sentinel) same = .false.
         end do
         call check(error, same, "the light sweep wrote a dead layer")
         if (allocated(error)) return
         x = 0.0_wp
         x(:, 1:r%nlive) = r%x0(:, 1:r%nlive)
         call run_column(r, p, var(1)%dt, .true., x, rad, zeu, cb)
         same = .true.
         do k = 1, r%nlive
            if (rb(1, 1, k + 2) /= rad(1, k) .or. rm(1, 1, k + 2) /= rad(2, k)) same = .false.
         end do
         call check(error, same, "dead layers changed the light of the live layers")
         if (allocated(error)) return
         call check(error, zeuph(1, 1) == zeu, "dead layers changed the euphotic depth")
         if (allocated(error)) return
         call dead_eco(p, var(1)%dt, r, error)
      end associate
   end subroutine test_dead_layers

   subroutine dead_eco(p, dt, r, error)
      !! The ecosystem and iron-floor kernels on a column that has dead layers: dead pools unchanged
      !! bitwise, live pools equal the dead-free column.
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dt
      type(wl_record_t), intent(in) :: r
      type(error_type), allocatable, intent(inout) :: error
      real(wp), allocatable :: h(:, :, :), t(:, :, :), s(:, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :), hp(:, :, :)
      real(wp), allocatable :: co3(:, :, :), co2(:, :, :), oc(:, :, :), oa(:, :, :), pool(:, :, :, :), ref(:, :, :, :)
      real(wp) :: hbl(1, 1), sentinel, dtsb, xr(WL_NTRACER, MAXLAY), rad(2, MAXLAY), cb(5, MAXLAY), zeu
      integer :: nz, k, n, nsub
      logical :: same_dead, same_live

      sentinel = -3.5e7_wp
      nz = r%nlive + 3
      allocate (h(1, 1, nz), t(1, 1, nz), s(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz), hp(1, 1, nz))
      allocate (co3(1, 1, nz), co2(1, 1, nz), oc(1, 1, nz), oa(1, 1, nz), pool(1, 1, nz, WL_NTRACER))
      allocate (ref(1, 1, nz, WL_NTRACER))
      h = 1.0e-5_wp
      t = sentinel
      s = sentinel
      zw = sentinel
      rb = sentinel
      rm = sentinel
      hp = sentinel
      co3 = sentinel
      co2 = sentinel
      oc = sentinel
      oa = sentinel
      pool = sentinel
      do k = 1, r%nlive
         h(1, 1, k + 2) = r%dz(k)
         t(1, 1, k + 2) = r%temp(k)
         s(1, 1, k + 2) = r%salt(k)
         zw(1, 1, k + 2) = sum(r%dz(k:r%nlive))
         rb(1, 1, k + 2) = r%rad(1, k)
         rm(1, 1, k + 2) = r%rad(3, k)
         hp(1, 1, k + 2) = r%carb(1, k)
         co3(1, 1, k + 2) = r%carb(2, k)
         co2(1, 1, k + 2) = r%carb(3, k)
         oc(1, 1, k + 2) = r%carb(4, k)
         oa(1, 1, k + 2) = r%carb(5, k)
         pool(1, 1, k + 2, :) = r%x0(:, k)
      end do
      hbl = r%hbl
      ref = pool
      nsub = wl_nsub(dt, p%dt_npzd)
      dtsb = dt/real(nsub, wp)
      !$omp target data map(to: h, t, s, zw, rb, rm, hp, co3, co2, oc, oa, hbl) map(tofrom: pool)
      call wl_eco_impl(1, 1, nz, p, dtsb, nsub, h, t, s, hbl, zw, rb, rm, hp, co3, co2, oc, oa, &
                       pool(:, :, :, WL_NO3), pool(:, :, :, WL_PHY), pool(:, :, :, WL_PHYFE), &
                       pool(:, :, :, WL_O2), pool(:, :, :, WL_ZOO), pool(:, :, :, WL_ZOOFE), &
                       pool(:, :, :, WL_DET), pool(:, :, :, WL_DETFE), pool(:, :, :, WL_CACO3), &
                       pool(:, :, :, WL_DIC), pool(:, :, :, WL_ALK), pool(:, :, :, WL_FE), &
                       pool(:, :, :, WL_PCHL))
      call wl_dfe_floor_impl(1, 1, nz, p, h, pool(:, :, :, WL_FE))
      !$omp end target data
      same_dead = .true.
      do k = 1, nz
         if (h(1, 1, k) > H_VANISHED) cycle
         do n = 1, WL_NTRACER
            if (pool(1, 1, k, n) /= ref(1, 1, k, n)) same_dead = .false.
         end do
      end do
      if (allocated(error)) return
      call check(error, same_dead, "the ecosystem or the iron floor wrote a dead layer")
      if (allocated(error)) return
      ! live layers equal the dead-free column through the same kernels
      xr = 0.0_wp
      xr(:, 1:r%nlive) = r%x0(:, 1:r%nlive)
      call run_column(r, p, dt, .true., xr, rad, zeu, cb)
      same_live = .true.
      do k = 1, r%nlive
         do n = 1, WL_NTRACER
            ! the record's own light is used here, the swept light there: equal to round-off
            if (rel_err(pool(1, 1, k + 2, n), xr(n, k), WL_ORACLE_ATOL) > WL_ORACLE_RTOL) same_live = .false.
         end do
      end do
      call check(error, same_live, "dead layers changed the live layers' answer")
   end subroutine dead_eco

   ! ------------------------------------------------------------------
   ! Bottom-up == top-down
   ! ------------------------------------------------------------------

   subroutine test_flip_twin(error)
      !! An independent TOP-DOWN implementation of the sweep, written here in the reference's
      !! orientation, equals the bottom-up kernel flipped, bitwise (also with a collapsed top layer).
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      real(wp), allocatable :: h(:, :, :), pchl(:, :, :), det(:, :, :), caco3(:, :, :), zw(:, :, :), rb(:, :, :)
      real(wp), allocatable :: rm(:, :, :)
      real(wp) :: par0(1, 1), hbl(1, 1), zeuph(1, 1)
      real(wp) :: td_rb(MAXLAY), td_rm(MAXLAY), td_zeu
      integer :: ierr, nz, k, ir, ntot, nbad, nd, kk

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      ntot = 0
      nbad = 0
      do ir = 1, var(1)%nrec
         do nd = 0, 1
            associate (r => var(1)%rec(ir))
               nz = r%nlive + nd
               allocate (h(1, 1, nz), pchl(1, 1, nz), det(1, 1, nz), caco3(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), &
                         rm(1, 1, nz))
               h = 1.0e-5_wp
               pchl = 0.0_wp
               det = 0.0_wp
               caco3 = 0.0_wp
               zw = 0.0_wp
               rb = 0.0_wp
               rm = 0.0_wp
               do k = 1, r%nlive
                  h(1, 1, k) = r%dz(k)
                  pchl(1, 1, k) = r%x0(WL_PCHL, k)
                  det(1, 1, k) = r%x0(WL_DET, k)
                  caco3(1, 1, k) = r%x0(WL_CACO3, k)
               end do
               par0 = r%par0
               hbl = r%hbl
               zeuph = 0.0_wp
               !$omp target data map(to: h, pchl, det, caco3, par0, hbl) map(tofrom: zw, rb, rm, zeuph)
               call wl_light_impl(1, 1, nz, var(1)%p%Rho_0, h, pchl, det, caco3, par0, hbl, zw, rb, rm, zeuph)
               !$omp end target data
               call topdown_light(r, var(1)%p%Rho_0, td_rb, td_rm, td_zeu)
               ! top-down index kk = 1 is the surface = bottom-up index r%nlive
               do kk = 1, r%nlive
                  k = r%nlive - kk + 1
                  ntot = ntot + 1
                  if (rb(1, 1, k) /= td_rb(kk) .or. rm(1, 1, k) /= td_rm(kk)) nbad = nbad + 1
               end do
               if (zeuph(1, 1) /= td_zeu) nbad = nbad + 1
               deallocate (h, pchl, det, caco3, zw, rb, rm)
            end associate
         end do
      end do
      call check(error, ntot > 0, "no layers compared")
      if (allocated(error)) return
      call check(error, nbad, 0, "bottom-up light differs from the independent top-down sweep")
   end subroutine test_flip_twin

   subroutine topdown_light(r, rho0, rb, rm, zeu)
      !! The light sweep in the reference's orientation (index 1 = surface), the plain formulas of the
      !! model description with the layer below read as the next index.
      use rdb_safe_math, only: safe_exp
      type(wl_record_t), intent(in) :: r
      real(wp), intent(in) :: rho0
      real(wp), intent(out) :: rb(MAXLAY), rm(MAXLAY), zeu
      real(wp) :: ek(3, MAXLAY), top(3, MAXLAY), mid(3, MAXLAY), zwd(MAXLAY), zsum, msum, mz, nxt(3), dz
      integer :: n, kk, k, b

      n = r%nlive
      zsum = 0.0_wp
      do kk = 1, n
         k = n - kk + 1
         dz = r%dz(k)
         zsum = zsum + dz
         zwd(kk) = zsum
         call wl_light_optical_depth(r%x0(WL_PCHL, k), r%x0(WL_DET, k), r%x0(WL_CACO3, k), dz, rho0, &
                                     ek(1, kk), ek(2, kk), ek(3, kk))
      end do
      rb = 0.0_wp
      rm = 0.0_wp
      zeu = 0.0_wp
      top = 0.0_wp
      mid = 0.0_wp
      if (r%par0 > 0.0_wp) then
         top(:, 1) = r%par0/3.0_wp
         do b = 1, 3
            mid(b, 1) = r%par0/3.0_wp*safe_exp(-0.5_wp*ek(b, 1))
         end do
         do kk = 2, n
            do b = 1, 3
               top(b, kk) = top(b, kk - 1)*safe_exp(-ek(b, kk - 1))
               mid(b, kk) = mid(b, kk - 1)*safe_exp(-0.5_wp*(ek(b, kk - 1) + ek(b, kk)))
            end do
         end do
      end if
      msum = 0.0_wp
      mz = 0.0_wp
      do kk = 1, n
         dz = r%dz(n - kk + 1)
         if (r%par0 > 0.0_wp) then
            if ((mid(1, kk) + mid(2, kk)) + mid(3, kk) > 0.01_wp*r%par0 .and. (mid(1, kk) + mid(2, kk)) + mid(3, kk) > 0.01_wp) &
               zeu = zwd(kk)
            do b = 1, 3
               if (kk < n) then
                  nxt(b) = top(b, kk + 1)
               else
                  nxt(b) = top(b, kk)*safe_exp(-ek(b, kk))
               end if
            end do
            rb(kk) = ((top(1, kk) - nxt(1))/ek(1, kk) + (top(2, kk) - nxt(2))/ek(2, kk)) + (top(3, kk) - nxt(3))/ek(3, kk)
         end if
         if (zwd(kk) <= r%hbl) then
            msum = msum + rb(kk)*dz
            mz = mz + dz
         end if
      end do
      do kk = 1, n
         if (zwd(kk) <= r%hbl) then
            rm(kk) = msum*(1.0_wp/(mz + 1.0e-30_wp))
         else
            rm(kk) = rb(kk)
         end if
      end do
   end subroutine topdown_light

   ! ------------------------------------------------------------------
   ! T/S convention of the carbonate chemistry
   ! ------------------------------------------------------------------

   subroutine test_ts_convert(error)
      !! `carbonate_ts = "convert"`: a cell given as TEOS-10 (CT, SA) with `convert` gives the carbonate
      !! system of the same water given as (theta, SP) without it; without `convert` the model's T/S
      !! go in as they are, so the two differ (the OM3 behaviour under `cons_abs`).
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: h(1, 1, 1), t_pt(1, 1, 1), s_sp(1, 1, 1), t_ct(1, 1, 1), s_sa(1, 1, 1), no3(1, 1, 1), dic(1, 1, 1)
      real(wp) :: alk(1, 1, 1), zw(1, 1, 1)
      real(wp) :: hp_a(1, 1, 1), hp_b(1, 1, 1), hp_c(1, 1, 1), c1(1, 1, 1), c2(1, 1, 1), c3(1, 1, 1)
      real(wp) :: oc(1, 1, 1), oa(1, 1, 1)

      h = 10.0_wp
      t_pt = 22.0_wp
      s_sp = 35.0_wp
      s_sa = sr_from_sp(35.0_wp)
      t_ct = ct_from_pt(s_sa(1, 1, 1), 22.0_wp)
      no3 = 2.0e-6_wp
      dic = 2.0e-3_wp
      alk = 2.3e-3_wp
      zw = 100.0_wp
      hp_a = 0.0_wp
      hp_b = 0.0_wp
      hp_c = 0.0_wp
      !$omp target data map(to: h, t_pt, s_sp, t_ct, s_sa, no3, dic, alk, zw) map(tofrom: hp_a, hp_b, hp_c, c1, c2, oc, oa)
      call wl_carbonate_eco_impl(1, 1, 1, h, t_pt, s_sp, no3, dic, alk, SIL_SURF, zw, .false., hp_a, c1, c2, oc, oa)
      call wl_carbonate_eco_impl(1, 1, 1, h, t_ct, s_sa, no3, dic, alk, SIL_SURF, zw, .true., hp_b, c1, c2, oc, oa)
      call wl_carbonate_eco_impl(1, 1, 1, h, t_ct, s_sa, no3, dic, alk, SIL_SURF, zw, .false., hp_c, c1, c2, oc, oa)
      !$omp end target data
      call check(error, abs(hp_b(1, 1, 1) - hp_a(1, 1, 1)) <= WL_TSCONV_RTOL*hp_a(1, 1, 1), &
                 "convert must reproduce the (theta, SP) answer from (CT, SA)")
      if (allocated(error)) return
      call check(error, abs(hp_c(1, 1, 1) - hp_a(1, 1, 1)) > 1.0e-6_wp*hp_a(1, 1, 1), &
                 "as_is on (CT, SA) must differ from the converted answer (non-vacuous)")
   end subroutine test_ts_convert

   ! ------------------------------------------------------------------
   ! Slot off / on
   ! ------------------------------------------------------------------

   subroutine test_slot_off(error)
      !! `sources = false`: no work field, `bytes() = 0`, the shim returns before touching anything and
      !! counts nothing. With `sources` the work fields exist and `bytes()` counts them.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      type(multilayer_state_t) :: ms
      integer(int64) :: b_on, wpb, n2

      call grid%init(4, 3, 2, 1.0_wp, 1.0_wp)
      ms%nz_ml = 3
      call ms%init(grid)
      call wl%init()
      call wl%alloc(grid, 3)
      call check(error,.not. allocated(wl%zw), "work fields must not exist with sources off")
      if (allocated(error)) return
      call check(error, wl%bytes() == 0_int64, "bytes() must be 0 with sources off")
      if (allocated(error)) return
      call ocean_wombatlite_source(grid, ms, wl, 7200.0_wp)
      call check(error, wl%n_source_calls == 0, "the shim must not count a call with sources off")
      if (allocated(error)) return
      wl%sources = .true.
      call wl%alloc(grid, 3)
      b_on = wl%bytes()
      call check(error, allocated(wl%zw) .and. allocated(wl%par0), "work fields must exist with sources on")
      if (allocated(error)) return
      wpb = int(storage_size(1.0_wp)/8, int64)
      n2 = int(grid%nx_total, int64)*int(grid%ny_total, int64)
      call check(error, b_on == wpb*(8_int64*n2*3_int64 + 3_int64*n2), &
                 "bytes() must count the work fields (no diagnostics slab when no rate is requested)")
      if (allocated(error)) return
      call wl%destroy()
      call check(error, wl%bytes() == 0_int64 .and. .not. allocated(wl%zw), "destroy must release the work fields")
   end subroutine test_slot_off

   ! ------------------------------------------------------------------
   ! Non-finite inputs stay non-finite (the NaN-preserving guards)
   ! ------------------------------------------------------------------

   subroutine test_nonfinite(error)
      !! The NaN-preserving guards, each of which a plain clamp would defeat: a NaN shortwave gives a
      !! NaN `par0` (not 0) and a NaN layer-mean PAR on every live layer below it; a NaN nitrate makes
      !! the phosphate floor pass the NaN on, so that cell's `htotal` is non-finite and
      !! `wl_carbonate_count_nonfinite` counts exactly 1; a NaN in any one of the 13 pools makes the
      !! cell leave with all 13 pools (and both conservation terms) NaN.
      type(error_type), allocatable, intent(out) :: error
      type(wl_variant_t), allocatable :: var(:)
      type(wl_params_t) :: p
      real(wp) :: qnan, sw(2, 1), par0(2, 1), par1(1, 1), hbl(1, 1), zeuph(1, 1)
      real(wp) :: x(WL_NTRACER), nfix, leak, dtsb
      real(wp), allocatable :: h(:, :, :), t(:, :, :), s(:, :, :), no3(:, :, :), dic(:, :, :), alk(:, :, :)
      real(wp), allocatable :: pchl(:, :, :), det(:, :, :), caco3(:, :, :), zw(:, :, :), rb(:, :, :), rm(:, :, :)
      real(wp), allocatable :: hp(:, :, :), co2(:, :, :), co3(:, :, :), oc(:, :, :), oa(:, :, :)
      integer :: ierr, ir, nz, k, kbad, m, nfail, nsub
      logical :: ok

      call load_oracle(var, ierr)
      call check(error, ierr, 0, "oracle data file not found (set RDB_SOURCE_DIR)")
      if (allocated(error)) return
      p = var(1)%p
      qnan = ieee_value(1.0_wp, ieee_quiet_nan)
      ir = 1
      do while (var(1)%rec(ir)%par0 <= 0.0_wp)
         ir = ir + 1
      end do
      associate (r => var(1)%rec(ir))
         nz = r%nlive
         allocate (h(1, 1, nz), t(1, 1, nz), s(1, 1, nz), no3(1, 1, nz), dic(1, 1, nz), alk(1, 1, nz))
         allocate (pchl(1, 1, nz), det(1, 1, nz), caco3(1, 1, nz), zw(1, 1, nz), rb(1, 1, nz), rm(1, 1, nz))
         allocate (hp(1, 1, nz), co2(1, 1, nz), co3(1, 1, nz), oc(1, 1, nz), oa(1, 1, nz))
         do k = 1, nz
            h(1, 1, k) = r%dz(k)
            t(1, 1, k) = r%temp(k)
            s(1, 1, k) = r%salt(k)
            no3(1, 1, k) = r%x0(WL_NO3, k)
            dic(1, 1, k) = r%x0(WL_DIC, k)
            alk(1, 1, k) = r%x0(WL_ALK, k)
            pchl(1, 1, k) = r%x0(WL_PCHL, k)
            det(1, 1, k) = r%x0(WL_DET, k)
            caco3(1, 1, k) = r%x0(WL_CACO3, k)
            zw(1, 1, k) = sum(r%dz(k:nz))
         end do
         hbl = r%hbl

         ! (1) NaN shortwave: par0 NaN (the finite neighbour is unaffected), then NaN light.
         sw(1, 1) = qnan
         sw(2, 1) = 100.0_wp
         par0 = -1.0_wp
         !$omp target data map(to: sw) map(tofrom: par0)
         call wl_par0_impl(2, 1, 0.42_wp, sw, par0)
         !$omp end target data
         call check(error, ieee_is_nan(par0(1, 1)), "a NaN shortwave must give a NaN par0, not 0")
         if (allocated(error)) return
         call check(error, par0(2, 1) == 0.42_wp*100.0_wp, "a finite shortwave must give vis*sw")
         if (allocated(error)) return
         par1 = par0(1, 1)
         rb = 0.0_wp
         rm = 0.0_wp
         zeuph = 0.0_wp
         !$omp target data map(to: h, pchl, det, caco3, par1, hbl) map(tofrom: zw, rb, rm, zeuph)
         call wl_light_impl(1, 1, nz, p%Rho_0, h, pchl, det, caco3, par1, hbl, zw, rb, rm, zeuph)
         !$omp end target data
         call check(error, all(ieee_is_nan(rb(1, 1, :))), "a NaN par0 must give a NaN radbio on every live layer")
         if (allocated(error)) return

         ! (2) NaN nitrate in one cell: that cell's htotal is non-finite and counted once.
         kbad = max(1, nz/2)
         no3(1, 1, kbad) = qnan
         hp = 0.0_wp
         co2 = 0.0_wp
         co3 = 0.0_wp
         oc = 0.0_wp
         oa = 0.0_wp
         nfail = -1
         !$omp target data map(to: h, t, s, no3, dic, alk, zw) map(tofrom: hp, co2, co3, oc, oa)
         call wl_carbonate_eco_impl(1, 1, nz, h, t, s, no3, dic, alk, SIL_SURF, zw, .false., hp, co2, co3, oc, oa)
         call wl_carbonate_count_nonfinite(1, 1, nz, 1, 1, 1, 1, h, hp, nfail)
         !$omp end target data
         call check(error,.not. ieee_is_finite(hp(1, 1, kbad)), "a NaN nitrate must give a non-finite htotal")
         if (allocated(error)) return
         call check(error, nfail, 1, "wl_carbonate_count_nonfinite must count the one failed cell")
         if (allocated(error)) return

         ! (3) A NaN in any one pool: all 13 pools leave NaN. The unpoisoned cell is the control.
         k = nz
         nsub = wl_nsub(var(1)%dt, p%dt_npzd)
         dtsb = var(1)%dt/real(nsub, wp)
         do m = 0, WL_NTRACER
            x = r%x0(:, k)
            if (m > 0) x(m) = qnan
            call wl_eco_cell(p, dtsb, nsub, r%temp(k), r%salt(k), (r%dz(k) <= r%hbl), r%rad(1, k), r%rad(3, k), &
                             r%carb(1, k), r%carb(2, k), r%carb(3, k), r%carb(4, k), r%carb(5, k), x, nfix, leak)
            if (m == 0) then
               ok = all(ieee_is_finite(x)) .and. ieee_is_finite(nfix) .and. ieee_is_finite(leak)
               call check(error, ok, "the unpoisoned control cell must stay finite")
            else
               ok = all(ieee_is_nan(x)) .and. ieee_is_nan(nfix) .and. ieee_is_nan(leak)
               call check(error, ok, "a NaN pool must leave all 13 pools NaN")
            end if
            if (allocated(error)) return
         end do
      end associate
   end subroutine test_nonfinite

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Once per thermo interval (engine)
   ! ------------------------------------------------------------------

   function counter_nml(therm, dfirst, ratio) result(nml)
      !! A closed island basin with WOMBAT-lite sources on, `pred_corr`, the q_sw component set (dark:
      !! no atmosphere) and a uniform realistic biological state.
      integer, intent(in) :: therm, ratio
      logical, intent(in) :: dfirst
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")
      character(len=16) :: ts, rs

      write (ts, '(i0)') therm
      write (rs, '(i0)') ratio
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 86400.0"//NL// &
            "dt_fixed = 600.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 6"//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 4.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.vmix]"//NL// &
            "dt_therm_ratio = "//trim(ts)//NL// &
            "dt_tracer_advect_ratio = "//trim(rs)//NL// &
            trim(merge("                       ", "diabatic_first = false"//NL, dfirst))// &
            "[ocean.thermo]"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            'ic_source = "uniform"'//NL// &
            "ic_uniform_no3 = 4.0e-6"//NL// &
            "ic_uniform_phy = 3.0e-7"//NL// &
            "ic_uniform_phyfe = 3.0e-12"//NL// &
            "ic_uniform_o2 = 2.0e-4"//NL// &
            "ic_uniform_zoo = 2.0e-7"//NL// &
            "ic_uniform_zoofe = 2.0e-12"//NL// &
            "ic_uniform_det = 2.0e-7"//NL// &
            "ic_uniform_detfe = 2.0e-12"//NL// &
            "ic_uniform_caco3 = 1.0e-8"//NL// &
            "ic_uniform_dic = 2.0e-3"//NL// &
            "ic_uniform_alk = 2.3e-3"//NL// &
            "ic_uniform_fe = 5.0e-10"//NL// &
            "ic_uniform_pchl = 3.0e-9"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 24"//NL// &
            "ny = 16"//NL// &
            "nghost = 3"//NL// &
            "dx = 10000.0"//NL// &
            "dy = 10000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = 1.0e-4"//NL// &
            "wind_stress_x = 0.08"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "zstar"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "island"'//NL// &
            "max_depth = 1000.0"//NL// &
            "slope_scale = 0.25"//NL// &
            "[ocean.bc]"//NL// &
            'west = "wall"'//NL// &
            'east = "wall"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function counter_nml

   subroutine run_counter(nml, nsteps, ncalls, moved, ok, dno3)
      !! Step the engine `nsteps` and return the slot's source-call counter and whether dissolved
      !! inorganic carbon or nitrate changed somewhere (the source did something).
      character(len=*), intent(in) :: nml
      integer, intent(in) :: nsteps
      integer, intent(out) :: ncalls
      logical, intent(out) :: moved, ok
      real(wp), intent(out), optional :: dno3
         !! Largest change of nitrate over the run (mol kg-1).
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      real(wp) :: t
      real(wp), allocatable :: no3_0(:, :, :), no3_1(:, :, :)
      integer :: ierr, n, itr
      logical, save :: comm_inited = .false.

      ok = .false.
      moved = .false.
      ncalls = -1
      if (present(dno3)) dno3 = 0.0_wp
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(e, cfg, ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(e, cfg)
      itr = e%state%wombatlite%idx(WL_NO3)
      no3_0 = e%state%multilayer%tracers(itr)%c
      t = 0.0_wp
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
      end do
      associate (c => e%state%multilayer%tracers(itr)%c)
         !$omp target update from(c)
      end associate
      no3_1 = e%state%multilayer%tracers(itr)%c
      moved = maxval(abs(no3_1 - no3_0)) > 0.0_wp
      if (present(dno3)) dno3 = maxval(abs(no3_1 - no3_0))
      ncalls = e%state%wombatlite%n_source_calls
      call engine_exit_data(e)
      call engine_teardown(e)
      ok = .true.
   end subroutine run_counter

   subroutine test_counter(error)
      !! The source runs exactly once per thermo interval under `pred_corr`: every step at
      !! `dt_therm_ratio = 1` (in-stage path, corrector only), once per 4 steps on the deferred path
      !! (`diabatic_first = false`, ratio 4) and once per 4 steps on the in-stage path with the
      !! leading-edge cadence (`diabatic_first = true`, ratio 4: steps 0, 4, 8).
      type(error_type), allocatable, intent(out) :: error
      integer :: nc
      logical :: moved, ok
      real(wp) :: dn_1, dn_4

      call run_counter(counter_nml(1, .true., 1), 12, nc, moved, ok, dn_1)
      call check(error, ok, "engine run failed (ratio 1)")
      if (allocated(error)) return
      call check(error, nc, 12, "ratio 1: one source call per step")
      if (allocated(error)) return
      call check(error, moved, "ratio 1: the source must have changed nitrate (non-vacuous)")
      if (allocated(error)) return
      call run_counter(counter_nml(4, .false., 4), 12, nc, moved, ok, dn_4)
      call check(error, ok, "engine run failed (deferred, ratio 4)")
      if (allocated(error)) return
      call check(error, nc, 3, "deferred, ratio 4: one source call per interval")
      if (allocated(error)) return
      call check(error, moved, "deferred: the source must have changed nitrate (non-vacuous)")
      if (allocated(error)) return
      ! The dt the source applies is the thermo interval: the same simulated time (12 x 600 s) gives
      ! the same nitrate change whether it is 12 calls of 600 s or 3 calls of 2400 s. A call that saw
      ! the step dt instead would change nitrate by only a quarter as much at ratio 4.
      call check(error, dn_1 > 0.0_wp .and. abs(dn_4 - dn_1) < 0.05_wp*dn_1, &
                 "ratio 4 must apply dt = therm_dt: nitrate change over the same time must match ratio 1")
      if (allocated(error)) return
      call run_counter(counter_nml(4, .true., 1), 12, nc, moved, ok)
      call check(error, ok, "engine run failed (in-stage, ratio 4)")
      if (allocated(error)) return
      call check(error, nc, 3, "in-stage, ratio 4: one source call per interval")
   end subroutine test_counter

   subroutine test_refusals(error)
      !! Every refusal of the source step (`wombatlite_validate`) fires on its own trigger and names
      !! its reason: no `enable`, `ssp_rk2`, the unsplit solver, no thermodynamics, no q_sw shortwave
      !! component, an ice-shelf cavity (the carbonate pressure would count depth from the ice base)
      !! dynamic wetting and drying (columns that dry to a film are untested),
      !! no boundary-layer depth (neither EPBL nor KPP), and a uniform initial condition with DIC or
      !! alkalinity <= 0 (the carbonate solve would fail at the first step). The plain case is
      !! accepted, and EPBL without KPP is accepted too.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: base, cfg
      character(len=:), allocatable :: nml
      character(len=*), parameter :: REASON(10) = [character(len=64) :: &
                                                   "sources = true requires enable = true", &
                                                   "split_scheme = 'pred_corr'", &
                                                   "requires the split-explicit solver", &
                                                   "enable_thermodynamics = true", &
                                                   "requires the shortwave component", &
                                                   "is refused with an ice-shelf cavity", &
                                                   "requires a boundary-layer depth", &
                                                   "needs ic_uniform_dic > 0 and ic_uniform_alk > 0", &
                                                   "needs ic_uniform_dic > 0 and ic_uniform_alk > 0", &
                                                   "is refused with dynamic wetting and drying"]
      integer :: ierr, n, ic
      logical :: found

      nml = counter_nml(1, .true., 1)
      call read_config_from_toml_string(nml, base, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "baseline config must read")
      if (allocated(error)) return
      call validate_config(base, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "baseline config must validate")
      if (allocated(error)) return

      do ic = 1, size(REASON)
         cfg = base
         select case (ic)
         case (1)
            cfg%ocean%wombatlite%enable = .false.
         case (2)
            cfg%ocean%bt%split_scheme = "ssp_rk2"
         case (3)
            cfg%ocean%bt%auto_n_inner = .false.
            cfg%ocean%bt%n_inner = 0
         case (4)
            cfg%ocean%thermo%enable_thermodynamics = .false.
         case (5)
            cfg%ocean%forcing%enable_components = .false.
         case (6)
            cfg%ocean%cavity_dyn%enable = .true.
         case (7)
            cfg%ocean%vmix%use_kpp = .false.
         case (8)
            cfg%ocean%wombatlite%ic_uniform_dic = 0.0_wp
         case (9)
            cfg%ocean%wombatlite%ic_uniform_alk = -1.0e-3_wp
         case (10)
            cfg%ocean%wetdry%enable = .true.
         end select
         call error_ring_clear()
         call validate_config(cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "must be refused: "//trim(REASON(ic)))
         if (allocated(error)) return
         found = .false.
         do n = 0, error_ring_count() - 1
            if (index(error_ring_get(n), "[ocean.wombatlite]") > 0 .and. &
                index(error_ring_get(n), trim(REASON(ic))) > 0) found = .true.
         end do
         call check(error, found, "the refusal must name its reason: "//trim(REASON(ic)))
         if (allocated(error)) return
      end do

      ! A boundary-layer depth from EPBL alone (KPP off) is enough.
      cfg = base
      cfg%ocean%vmix%use_kpp = .false.
      cfg%ocean%epbl%enable = .true.
      call error_ring_clear()
      call validate_config(cfg, ierr)
      found = .false.
      do n = 0, error_ring_count() - 1
         if (index(error_ring_get(n), "requires a boundary-layer depth") > 0) found = .true.
      end do
      call check(error,.not. found, "EPBL alone must satisfy the boundary-layer depth requirement")
   end subroutine test_refusals
#endif

end module test_wombatlite_eco
