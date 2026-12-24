!! Tests of the WOMBAT-lite diagnostics (`rdb_wombatlite_diags`, the slab published by the ecosystem kernel,
!! the surface carbonate diagnostics and the fills registered in `rdb_ocean_diag_fills`).
!!
!!   * `diags_catalogue`: the 13 tracers plus the 32 catalogue names are exactly the 45 fields of OM3's diag
!!     table, unique, with the units / long names / slab ordinals / needs the docs promise; the request scan
!!     (`wl_diag_scan`) honours separators, attributes, `:off` in any case and exact-case names, and agrees with
!!     the registry's first-entry rule on `parse_diag_spec` (repeated names).
!!   * `diags_slab_matches_cell` / `diags_budget_closure`: the kernel's slab equals the cell routine's rates
!!     for the requested slots only (dead layers and unrequested slots untouched); at one sub-step the rates
!!     close the tracer changes (phytoplankton carbon with `npp3d`, dissolved iron with `fesources - fesinks`,
!!     `zsp3d` with grazing); at eight the accumulated rates are the MEAN of eight single-step calls and the
!!     others the value of the last one.
!!   * `diags_surface_kernel`: `pco2` / `csurf` equal a direct solve of the surface layer (bitwise).
!!   * `diags_slot_sizes`: the slab is not allocated when nothing is requested (nor with the package off), has
!!     `ndg` slots when `ndg` are requested, and `bytes()` counts each of them.
!!   * engine (NetCDF builds): requested or not the 13 tracers are bitwise the same; the registered diagnostics
!!     carry the catalogue names / units; the fills read the slab / stored fields (device mapping: component arrays
!!     updated, never the aggregate); with nothing requested the run has no slab; every refusal names its reason
!!     (a tracer named in `diags` with the package off included); `diags_tracer_selection`: the 13 tracer names
!!     take a bare name, an op, a cadence, a vertical coordinate or `:off`.
module test_wombatlite_diags
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_wombatlite_types, only: wl_params_t, wl_params_default, ocean_wombatlite_t, wl_dgmap_t, &
                                   wl_dgmap_from_slots, WL_NTRACER, WL_NAME, WL_NO3, WL_PHY, WL_PHYFE, WL_O2, &
                                   WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, WL_ALK, WL_FE, WL_PCHL
   use rdb_wombatlite_diags, only: N_WL_DIAG, WL_NDG, WL_DIAG_NAME, WL_DIAG_UNITS, WL_DIAG_LONG, WL_DIAG_NEEDS, &
                                   WL_DIAG_SLAB, WL_DIAG_NDIM, wl_diag_scan, wl_diag_index, &
                                   N_WL_TRACER_NAME, WL_TRACER_NAME, wl_name_scan, &
                               WLD_NPP3D, WLD_ZSP3D, WLD_PHY_MU, WLD_PCHL_MU, WLD_PHYGROW, WLD_PHYMORL, WLD_PHYMORQ, WLD_PHY_LPAR, &
                              WLD_PHY_LNIT, WLD_PHY_LFER, WLD_PHY_DFEUPT, WLD_ZOOEPS, WLD_ZOOGRAZPHY, WLD_ZOOGRAZDET, WLD_DETREMI, &
                                   WLD_PIC2POC, WLD_FESOURCES, WLD_FESINKS, WLD_HTOTAL, WLD_OMEGA_CAL, WLD_OMEGA_ARA, WLD_RADBIO, &
                                   WLD_DET_VMOVE, WLD_CACO3_VMOVE, WLD_PCO2, WLD_DIC_STF, WLD_O2_STF, WLD_DIC_CSURF, WLD_ZEUPHOT, &
                                   WLD_DET_SEDIMENT, WLD_DETFE_SEDIMENT, WLD_CACO3_SEDIMENT
   use rdb_ocean_diag, only: diag_spec_t, parse_diag_spec
   use rdb_wombatlite_eco, only: wl_eco_cell_diag, wl_eco_diag_impl, wl_eco_impl, wl_nsub
   use rdb_wombatlite_carbonate, only: wl_carbonate_cell
   use rdb_wombatlite_gasex, only: wl_gasex_surface_diag_impl
   use rdb_wombatlite, only: SIL_SURF
#ifndef RDB_NO_NETCDF
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_error_ring, only: error_ring_clear, error_ring_count, error_ring_get
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_diag_derived, only: apply_diag_selection
   use rdb_ocean_diag_fills, only: fill_wombatlite_diag
   use rdb_ocean_diag, only: DIAG_OP_MAX, DIAG_VGRID_SIGMA
#endif
   implicit none
   private

   public :: collect_wombatlite_diags_tests

   integer, parameter :: NOM3 = 45
   character(len=16), parameter :: OM3_NAMES(NOM3) = [character(len=16) :: &
                                 "no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", "caco3", "dic", "alk", "fe", "pchl", &
                          "pco2", "dic_stf", "o2_stf", "dic_csurf", "zeuphot", "det_sediment", "detfe_sediment", "caco3_sediment", &
                        "htotal", "omega_cal", "omega_ara", "radbio", "npp3d", "zsp3d", "phy_mu", "pchl_mu", "phygrow", "phymorl", &
                                "phymorq", "phy_lpar", "phy_lnit", "phy_lfer", "phy_dfeupt", "zooeps", "zoograzphy", "zoograzdet", &
                                                      "detremi", "pic2poc", "fesources", "fesinks", "det_vmove", "caco3_vmove"]
      !! The WOMBAT-lite entries of OM3's diag table (`release-MC_25km_jra_iaf+wombatlite`).

contains

   subroutine collect_wombatlite_diags_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("diags_catalogue", test_catalogue), &
                  new_unittest("diags_scan", test_scan), &
                  new_unittest("diags_slab_matches_cell", test_slab_matches_cell), &
                  new_unittest("diags_budget_closure", test_budget_closure), &
                  new_unittest("diags_substep_normalisation", test_substep_normalisation), &
                  new_unittest("diags_surface_kernel", test_surface_kernel), &
                  new_unittest("diags_slot_sizes", test_slot_sizes) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("diags_state_unchanged_and_fills", test_engine_unchanged), &
                  new_unittest("diags_registered_names_units", test_engine_registered), &
                  new_unittest("diags_refusals", test_refusals), &
                  new_unittest("diags_tracer_selection", test_tracer_selection) &
#endif
                  ]
   end subroutine collect_wombatlite_diags_tests

   ! ------------------------------------------------------------------
   ! Catalogue
   ! ------------------------------------------------------------------

   subroutine test_catalogue(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: i, j, n
      character(len=16) :: all_names(WL_NTRACER + N_WL_DIAG)

      all_names(1:WL_NTRACER) = WL_NAME
      all_names(WL_NTRACER + 1:) = WL_DIAG_NAME
      call check(error, all([WLD_NPP3D, WLD_ZSP3D, WLD_PHY_MU, WLD_PCHL_MU, WLD_PHYGROW, WLD_PHYMORL, WLD_PHYMORQ, &
                             WLD_PHY_LPAR, WLD_PHY_LNIT, WLD_PHY_LFER, WLD_PHY_DFEUPT, WLD_ZOOEPS, WLD_ZOOGRAZPHY, &
                             WLD_ZOOGRAZDET, WLD_DETREMI, WLD_PIC2POC, WLD_FESOURCES, WLD_FESINKS, WLD_HTOTAL, &
                             WLD_OMEGA_CAL, WLD_OMEGA_ARA, WLD_RADBIO, WLD_DET_VMOVE, WLD_CACO3_VMOVE, WLD_PCO2, &
                             WLD_DIC_STF, WLD_O2_STF, WLD_DIC_CSURF, WLD_ZEUPHOT, WLD_DET_SEDIMENT, &
                             WLD_DETFE_SEDIMENT, WLD_CACO3_SEDIMENT] == [(i, i=1, N_WL_DIAG)]), &
                 "the named indices run 1 .. N_WL_DIAG in catalogue order")
      if (allocated(error)) return
      call check(error, WL_DIAG_NAME(WLD_NPP3D) == "npp3d" .and. WL_DIAG_NAME(WLD_FESINKS) == "fesinks" .and. &
                 WL_DIAG_NAME(WLD_HTOTAL) == "htotal" .and. WL_DIAG_NAME(WLD_CACO3_VMOVE) == "caco3_vmove" .and. &
                 WL_DIAG_NAME(WLD_PCO2) == "pco2" .and. WL_DIAG_NAME(WLD_DIC_STF) == "dic_stf" .and. &
                 WL_DIAG_NAME(WLD_DIC_CSURF) == "dic_csurf" .and. WL_DIAG_NAME(WLD_CACO3_SEDIMENT) == "caco3_sediment", &
                 "the named indices point at their names")
      if (allocated(error)) return
      call check(error, N_WL_DIAG + WL_NTRACER == NOM3, "13 tracers + the catalogue must be OM3's 45 fields")
      if (allocated(error)) return
      call check(error, N_WL_TRACER_NAME == WL_NTRACER, "the validator's tracer list has the 13 tracers")
      if (allocated(error)) return
      call check(error, all(WL_TRACER_NAME == WL_NAME), "the validator's tracer names are the registry's, in order")
      if (allocated(error)) return
      do i = 1, NOM3
         n = count(all_names == OM3_NAMES(i))
         call check(error, n == 1, "OM3 field must appear exactly once: "//trim(OM3_NAMES(i)))
         if (allocated(error)) return
      end do
      do i = 1, N_WL_DIAG
         call check(error, len_trim(WL_DIAG_UNITS(i)) > 0 .and. len_trim(WL_DIAG_LONG(i)) > 0, &
                    "units and long name must be set: "//trim(WL_DIAG_NAME(i)))
         if (allocated(error)) return
         call check(error, wl_diag_index(trim(WL_DIAG_NAME(i))) == i, "index lookup: "//trim(WL_DIAG_NAME(i)))
         if (allocated(error)) return
         if (i <= WL_NDG) then
            call check(error, WL_DIAG_SLAB(i) == i .and. WL_DIAG_NDIM(i) == 3, "slab fields are the first, 3-D")
         else
            call check(error, WL_DIAG_SLAB(i) == 0, "stored fields have no slab slot")
         end if
         if (allocated(error)) return
         do j = i + 1, N_WL_DIAG
            call check(error, WL_DIAG_NAME(i) /= WL_DIAG_NAME(j), "catalogue names must be unique")
            if (allocated(error)) return
         end do
      end do
      call check(error, count(WL_DIAG_NDIM == 2) == 8, "OM3 has eight 2-D WOMBAT-lite fields")
      if (allocated(error)) return
      call spot(error, "npp3d", "mol kg-1 s-1", 3, 1)
      if (allocated(error)) return
      call spot(error, "phy_mu", "s-1", 3, 1)
      if (allocated(error)) return
      call spot(error, "phy_lnit", "1", 3, 1)
      if (allocated(error)) return
      call spot(error, "zooeps", "m6 mmol-2 s-1", 3, 1)
      if (allocated(error)) return
      call spot(error, "radbio", "W m-2", 3, 1)
      if (allocated(error)) return
      call spot(error, "det_vmove", "m s-1", 3, 2)
      if (allocated(error)) return
      call spot(error, "pco2", "uatm", 2, 3)
      if (allocated(error)) return
      call spot(error, "dic_stf", "mol m-2 s-1", 2, 3)
      if (allocated(error)) return
      call spot(error, "dic_csurf", "mol kg-1", 2, 3)
      if (allocated(error)) return
      call spot(error, "zeuphot", "m", 2, 1)
      if (allocated(error)) return
      call spot(error, "caco3_sediment", "mol m-2", 2, 2)
   end subroutine test_catalogue

   subroutine spot(error, name, units, ndim, needs)
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: name, units
      integer, intent(in) :: ndim, needs
      integer :: i
      i = wl_diag_index(name)
      if (allocated(error)) return
      call check(error, i > 0, "in the catalogue: "//name)
      if (allocated(error)) return
      call check(error, trim(WL_DIAG_UNITS(i)) == units, "units of "//name)
      if (allocated(error)) return
      call check(error, WL_DIAG_NDIM(i) == ndim .and. WL_DIAG_NEEDS(i) == needs, "dims / needs of "//name)
   end subroutine spot

   subroutine test_scan(error)
      type(error_type), allocatable, intent(out) :: error
      logical :: want(N_WL_DIAG)
      logical :: want_tr(N_WL_TRACER_NAME)

      call wl_diag_scan("", want)
      call check(error,.not. any(want), "a blank selection requests nothing")
      if (allocated(error)) return
      call wl_diag_scan("npp3d, phy_mu:off  zooeps:mean:1d PCO2 pco2:OFF dic_stf:Off o2_stf:30d fesinks", &
                        want)
      call check(error, want(wl_diag_index("npp3d")), "plain name")
      if (allocated(error)) return
      call check(error,.not. want(wl_diag_index("phy_mu")), ":off drops it")
      if (allocated(error)) return
      call check(error, want(wl_diag_index("zooeps")), "other attributes keep it")
      if (allocated(error)) return
      call check(error,.not. want(wl_diag_index("pco2")), "names are exact-case; :OFF drops")
      if (allocated(error)) return
      call check(error,.not. want(wl_diag_index("dic_stf")), ":Off in mixed case drops")
      if (allocated(error)) return
      call check(error, want(wl_diag_index("fesinks")) .and. want(wl_diag_index("o2_stf")), "cadence attr and last entry")
      if (allocated(error)) return
      call check(error, count(want) == 4, "nothing else is requested")
      if (allocated(error)) return
      ! The scan answers what the registry registers: the first entry naming a diagnostic decides
      ! (`resolve_canonical_spec` stops there), on the manager's own parse of the same strings.
      call check_scan_matches_registry("npp3d:off npp3d", error)
      if (allocated(error)) return
      call check_scan_matches_registry("npp3d npp3d:off", error)
      if (allocated(error)) return
      call check_scan_matches_registry("NPP3D, Npp3d phy_mu:OFF,phy_mu zooeps:Off:mean", error)
      if (allocated(error)) return
      call check_scan_matches_registry(",,pco2:mean:1d,, dic_csurf:off  dic_csurf,fesinks:instant fesinks:off", error)
      if (allocated(error)) return
      call wl_diag_scan("npp3d:off npp3d", want)
      call check(error,.not. want(WLD_NPP3D), "a later entry does not undo an earlier :off")
      if (allocated(error)) return
      ! the same rule over the tracer names (the validator's package-off refusal keys on it)
      call wl_name_scan("no3:max:1d, dic:sigma alk:OFF o2 o2_stf fe:off fe", WL_TRACER_NAME, want_tr)
      call check(error, want_tr(WL_NO3) .and. want_tr(WL_DIC) .and. want_tr(WL_O2), "named tracers are requests")
      if (allocated(error)) return
      call check(error,.not. (want_tr(WL_ALK) .or. want_tr(WL_FE)), "':off' (any case, first entry wins) is not a request")
      if (allocated(error)) return
      call check(error, count(want_tr) == 3, "no other tracer is requested ('o2_stf' is not 'o2')")
   end subroutine test_scan

   subroutine check_scan_matches_registry(spec, error)
      !! `wl_diag_scan(spec)` equals, for every catalogue name, the registry's rule on `parse_diag_spec(spec)`:
      !! requested when the first entry with that name is not `:off`.
      character(len=*), intent(in) :: spec
      type(error_type), allocatable, intent(inout) :: error
      type(diag_spec_t), allocatable :: specs(:)
      logical :: want(N_WL_DIAG), reg
      integer :: i, n

      if (allocated(error)) return
      call wl_diag_scan(spec, want)
      specs = parse_diag_spec(spec)
      do i = 1, N_WL_DIAG
         reg = .false.
         do n = 1, size(specs)
            if (trim(specs(n)%name) == trim(WL_DIAG_NAME(i))) then
               reg = .not. specs(n)%off
               exit
            end if
         end do
         call check(error, want(i) .eqv. reg, "scan and registry disagree on '"//trim(WL_DIAG_NAME(i))// &
                    "' for diags = '"//spec//"'")
         if (allocated(error)) return
      end do
   end subroutine check_scan_matches_registry

   ! ------------------------------------------------------------------
   ! Kernel: slab == cell rates, budgets
   ! ------------------------------------------------------------------

   subroutine standard_cell(x, temp, salt, radbio, radmld, hp, co3, co2s, omc, oma)
      !! A sunlit, nitrate-bearing, iron-bearing cell of the open ocean.
      real(wp), intent(out) :: x(WL_NTRACER), temp, salt, radbio, radmld, hp, co3, co2s, omc, oma
      x(WL_NO3) = 4.0e-6_wp
      x(WL_PHY) = 3.0e-7_wp
      x(WL_PHYFE) = 3.0e-12_wp
      x(WL_O2) = 2.0e-4_wp
      x(WL_ZOO) = 2.0e-7_wp
      x(WL_ZOOFE) = 2.0e-12_wp
      x(WL_DET) = 2.0e-7_wp
      x(WL_DETFE) = 2.0e-12_wp
      x(WL_CACO3) = 1.0e-8_wp
      x(WL_DIC) = 2.0e-3_wp
      x(WL_ALK) = 2.3e-3_wp
      x(WL_FE) = 5.0e-10_wp
      x(WL_PCHL) = 3.0e-9_wp
      temp = 18.0_wp
      salt = 35.0_wp
      radbio = 60.0_wp
      radmld = 45.0_wp
      hp = 8.0e-9_wp
      co3 = 2.0e-4_wp
      co2s = 1.0e-5_wp
      omc = 3.0_wp
      oma = 2.0_wp
   end subroutine standard_cell

   subroutine test_slab_matches_cell(error)
      !! The kernel publishes exactly the requested slots, from live cells only.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 3, NDG3 = 3
      real(wp), parameter :: SENT = -7.75e9_wp
      type(wl_params_t) :: p
      type(wl_dgmap_t) :: m
      integer :: slot(WL_NDG), k, n
      real(wp) :: x(WL_NTRACER), temp, salt, rb, rm, hp, co3, co2, oc, oa, nfix, leak, dgc(WL_NDG), dtsb
      real(wp) :: h(1, 1, NZ), t(1, 1, NZ), s(1, 1, NZ), zw(1, 1, NZ), rbv(1, 1, NZ), rmv(1, 1, NZ), hbl(1, 1)
      real(wp) :: hpv(1, 1, NZ), co3v(1, 1, NZ), co2v(1, 1, NZ), ocv(1, 1, NZ), oav(1, 1, NZ)
      real(wp) :: pool(1, 1, NZ, WL_NTRACER), dg(1, 1, NZ, NDG3), plain(1, 1, NZ, WL_NTRACER)
      integer :: nsub

      p = wl_params_default()
      call standard_cell(x, temp, salt, rb, rm, hp, co3, co2, oc, oa)
      nsub = wl_nsub(900.0_wp, p%dt_npzd)
      dtsb = 900.0_wp/real(nsub, wp)
      slot = 0
      slot(WLD_FESINKS) = 1
      slot(WLD_NPP3D) = 2
      slot(WLD_PHY_LNIT) = 3
      m = wl_dgmap_from_slots(slot)
      h = 50.0_wp
      h(1, 1, 1) = 1.0e-5_wp    ! dead bed layer
      t = temp
      s = salt
      zw = 100.0_wp
      rbv = rb
      rmv = rm
      hpv = hp
      co3v = co3
      co2v = co2
      ocv = oc
      oav = oa
      hbl = 0.0_wp
      do n = 1, WL_NTRACER
         pool(1, 1, :, n) = x(n)
      end do
      dg = SENT
      plain = pool
      call wl_eco_cell_diag(p, dtsb, nsub, temp, salt, .false., rb, rm, hp, co3, co2, oc, oa, x, nfix, leak, dgc)
      !$omp target data map(to: h, t, s, zw, rbv, rmv, hbl, hpv, co3v, co2v, ocv, oav, p, m) map(tofrom: pool, dg, plain)
      call wl_eco_diag_impl(1, 1, NZ, p, dtsb, nsub, h, t, s, hbl, zw, rbv, rmv, hpv, co3v, co2v, ocv, oav, &
                            pool(:, :, :, WL_NO3), pool(:, :, :, WL_PHY), pool(:, :, :, WL_PHYFE), &
                            pool(:, :, :, WL_O2), pool(:, :, :, WL_ZOO), pool(:, :, :, WL_ZOOFE), &
                            pool(:, :, :, WL_DET), pool(:, :, :, WL_DETFE), pool(:, :, :, WL_CACO3), &
                            pool(:, :, :, WL_DIC), pool(:, :, :, WL_ALK), pool(:, :, :, WL_FE), &
                            pool(:, :, :, WL_PCHL), NDG3, m, dg)
      ! The plain kernel (no diagnostic requested) is the same step: the pools agree bitwise.
      call wl_eco_impl(1, 1, NZ, p, dtsb, nsub, h, t, s, hbl, zw, rbv, rmv, hpv, co3v, co2v, ocv, oav, &
                       plain(:, :, :, WL_NO3), plain(:, :, :, WL_PHY), plain(:, :, :, WL_PHYFE), &
                       plain(:, :, :, WL_O2), plain(:, :, :, WL_ZOO), plain(:, :, :, WL_ZOOFE), &
                       plain(:, :, :, WL_DET), plain(:, :, :, WL_DETFE), plain(:, :, :, WL_CACO3), &
                       plain(:, :, :, WL_DIC), plain(:, :, :, WL_ALK), plain(:, :, :, WL_FE), &
                       plain(:, :, :, WL_PCHL))
      !$omp end target data
      call check(error, all(plain == pool), "the plain and the diagnostic kernels advance the pools bitwise alike")
      if (allocated(error)) return
      do k = 2, NZ
         call check(error, dg(1, 1, k, 1) == dgc(WLD_FESINKS), "slot 1 = fesinks")
         if (allocated(error)) return
         call check(error, dg(1, 1, k, 2) == dgc(WLD_NPP3D), "slot 2 = npp3d")
         if (allocated(error)) return
         call check(error, dg(1, 1, k, 3) == dgc(WLD_PHY_LNIT), "slot 3 = phy_lnit")
         if (allocated(error)) return
      end do
      call check(error, all(dg(1, 1, 1, :) == SENT), "a dead layer is never written")
      if (allocated(error)) return
      call check(error, dgc(WLD_FESINKS) > 0.0_wp .and. dgc(WLD_NPP3D) > 0.0_wp .and. &
                 dgc(WLD_PHY_LNIT) > 0.0_wp .and. dgc(WLD_PHY_LNIT) <= 1.0_wp, "the rates are non-trivial")
   end subroutine test_slab_matches_cell

   subroutine test_budget_closure(error)
      !! One sub-step: the rates close the changes of the pools they belong to.
      type(error_type), allocatable, intent(out) :: error
      type(wl_params_t) :: p
      real(wp) :: x(WL_NTRACER), x0(WL_NTRACER), temp, salt, rb, rm, hp, co3, co2, oc, oa, nfix, leak, dgc(WL_NDG)
      real(wp) :: dt, res, scale

      p = wl_params_default()
      call standard_cell(x0, temp, salt, rb, rm, hp, co3, co2, oc, oa)
      dt = p%dt_npzd
      x = x0
      call wl_eco_cell_diag(p, dt, 1, temp, salt, .false., rb, rm, hp, co3, co2, oc, oa, x, nfix, leak, dgc)
      ! phytoplankton carbon: growth - linear and quadratic mortality - grazing
      res = (x(WL_PHY) - x0(WL_PHY)) - dt*(dgc(WLD_NPP3D) - dgc(WLD_PHYMORL) - dgc(WLD_PHYMORQ) &
                                           - dgc(WLD_ZOOGRAZPHY))
      scale = dt*max(dgc(WLD_NPP3D), dgc(WLD_PHYMORL), dgc(WLD_PHYMORQ), dgc(WLD_ZOOGRAZPHY))
      call check(error, scale > 0.0_wp .and. abs(res) <= 1.0e-12_wp*scale, "phytoplankton carbon budget: npp3d, mortality, grazing")
      if (allocated(error)) return
      ! dissolved iron: sources - sinks
      res = (x(WL_FE) - x0(WL_FE)) - dt*(dgc(WLD_FESOURCES) - dgc(WLD_FESINKS))
      scale = dt*max(dgc(WLD_FESOURCES), dgc(WLD_FESINKS))
      call check(error, scale > 0.0_wp .and. abs(res) <= 1.0e-10_wp*scale, "dissolved iron budget: fesources - fesinks")
      if (allocated(error)) return
      ! secondary production is the assimilated share of the grazing
      res = dgc(WLD_ZSP3D) - p%zooCingest*p%zooCassim*(dgc(WLD_ZOOGRAZPHY) + dgc(WLD_ZOOGRAZDET))
      call check(error, dgc(WLD_ZSP3D) > 0.0_wp .and. abs(res) <= 1.0e-13_wp*dgc(WLD_ZSP3D), "zsp3d = assimilated grazing")
      if (allocated(error)) return
      ! growth is the realised rate times the biomass; limitations are fractions
      res = dgc(WLD_PHYGROW) - dgc(WLD_PHY_MU)*x0(WL_PHY)
      call check(error, abs(res) <= 1.0e-13_wp*dgc(WLD_PHYGROW), "phygrow = phy_mu x phy")
      if (allocated(error)) return
      call check(error, all([dgc(WLD_PHY_LNIT), dgc(WLD_PHY_LFER), dgc(WLD_PHY_LPAR)] >= 0.0_wp) .and. &
                 all([dgc(WLD_PHY_LNIT), dgc(WLD_PHY_LFER), dgc(WLD_PHY_LPAR)] <= 1.0_wp), "limitations in [0, 1]")
      if (allocated(error)) return
      call check(error, dgc(WLD_PIC2POC) > 0.0_wp .and. dgc(WLD_PIC2POC) <= 0.3_wp, "pic2poc in (0, 0.3]")
   end subroutine test_budget_closure

   subroutine test_substep_normalisation(error)
      !! Eight sub-steps against eight chained single-step calls: pools bitwise, accumulated rates the mean, the rest
      !! the value of the last one.
      type(error_type), allocatable, intent(out) :: error
      type(wl_params_t) :: p
      real(wp) :: xa(WL_NTRACER), xb(WL_NTRACER), temp, salt, rb, rm, hp, co3, co2, oc, oa, nfix, leak
      real(wp) :: dga(WL_NDG), dgb(WL_NDG), dsum(WL_NDG), dt
      integer :: i, nsub

      p = wl_params_default()
      nsub = 8
      dt = real(nsub, wp)*p%dt_npzd
      call standard_cell(xa, temp, salt, rb, rm, hp, co3, co2, oc, oa)
      xb = xa
      call wl_eco_cell_diag(p, dt/real(nsub, wp), nsub, temp, salt, .true., rb, rm, hp, co3, co2, oc, oa, xa, nfix, leak, dga)
      dsum = 0.0_wp
      do i = 1, nsub
         call wl_eco_cell_diag(p, dt/real(nsub, wp), 1, temp, salt, .true., rb, rm, hp, co3, co2, oc, oa, xb, nfix, leak, dgb)
         dsum = dsum + dgb/real(nsub, wp)
      end do
      call check(error, all(xa == xb), "eight sub-steps equal eight chained single steps, bitwise")
      if (allocated(error)) return
      call close_to(error, "npp3d", dga(WLD_NPP3D), dsum(WLD_NPP3D))
      if (allocated(error)) return
      call close_to(error, "zsp3d", dga(WLD_ZSP3D), dsum(WLD_ZSP3D))
      if (allocated(error)) return
      call close_to(error, "fesources", dga(WLD_FESOURCES), dsum(WLD_FESOURCES))
      if (allocated(error)) return
      call close_to(error, "fesinks", dga(WLD_FESINKS), dsum(WLD_FESINKS))
      if (allocated(error)) return
      ! the last-sub-step fields
      call check(error, dga(WLD_PHYGROW) == dgb(WLD_PHYGROW) .and. dga(WLD_PHY_MU) == dgb(WLD_PHY_MU) .and. &
                 dga(WLD_PHYMORQ) == dgb(WLD_PHYMORQ) .and. dga(WLD_PHY_LNIT) == dgb(WLD_PHY_LNIT), &
                 "non-accumulated rates are the last sub-step's")
      if (allocated(error)) return
      call check(error, abs(dga(WLD_PHYGROW) - dga(WLD_NPP3D)) > 0.0_wp, "mean and last differ over a growing run")
   end subroutine test_substep_normalisation

   subroutine close_to(error, what, a, b)
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: what
      real(wp), intent(in) :: a, b
      if (allocated(error)) return
      call check(error, abs(a - b) <= 1.0e-12_wp*max(abs(a), abs(b)) .and. abs(a) > 0.0_wp, "mean rate of "//what)
   end subroutine close_to

   ! ------------------------------------------------------------------
   ! Surface diagnostics kernel
   ! ------------------------------------------------------------------

   subroutine test_surface_kernel(error)
      !! `pco2` / `csurf` of the surface layer equal a direct solve; a column without water gets 0.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NZ = 2
      real(wp) :: h(2, 1, NZ), zw(2, 1, NZ), t(2, 1, NZ), s(2, 1, NZ), no3(2, 1, NZ), dic(2, 1, NZ), alk(2, 1, NZ)
      real(wp) :: pco2(2, 1), csurf(2, 1)
      integer :: ktop(2, 1)
      real(wp) :: r_h, r_co2, r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2
      integer :: nit
      logical :: ok

      h = 40.0_wp
      h(2, 1, :) = 0.0_wp
      zw = 40.0_wp
      t = 15.0_wp
      s = 34.5_wp
      no3 = 8.0e-6_wp
      dic = 2.05e-3_wp
      alk = 2.3e-3_wp
      ktop = NZ
      pco2 = -1.0_wp
      csurf = -1.0_wp
      !$omp target data map(to: h, zw, t, s, no3, dic, alk, ktop) map(tofrom: pco2, csurf)
      call wl_gasex_surface_diag_impl(2, 1, NZ, 1, 2, 1, 1, .false., SIL_SURF, h, ktop, zw, t, s, no3, dic, &
                                      alk, pco2, csurf)
      !$omp end target data
      call wl_carbonate_cell(15.0_wp, 34.5_wp, 2.05e-3_wp, 2.3e-3_wp, 8.0e-6_wp/16.0_wp, SIL_SURF, 40.0_wp, r_h, r_co2, &
                             r_hco3, r_co3, r_oc, r_oa, r_al, r_pco2, nit, ok)
      call check(error, ok, "reference solve converged")
      if (allocated(error)) return
      ! Every input and output is mapped (copyin / copy above), so a difference is floating point only: the device
      ! kernel contracts FMAs and the host solve does not, so on the offload build the agreement is relative 1e-12
      ! (the carbonate solve's own GPU tolerance is looser still); bitwise on the host build.
#ifdef RDB_GPU_OFFLOAD
      ok = abs(pco2(1, 1) - r_pco2) <= 1.0e-12_wp*abs(r_pco2) .and. abs(csurf(1, 1) - r_co2) <= 1.0e-12_wp*abs(r_co2)
#else
      ok = pco2(1, 1) == r_pco2 .and. csurf(1, 1) == r_co2
#endif
      call check(error, ok, "kernel equals the direct solve")
      if (allocated(error)) return
      call check(error, pco2(1, 1) > 100.0_wp .and. pco2(1, 1) < 2000.0_wp, "pCO2 in a physical range (uatm)")
      if (allocated(error)) return
      call check(error, pco2(2, 1) == 0.0_wp .and. csurf(2, 1) == 0.0_wp, "no water: zero")
   end subroutine test_surface_kernel

   ! ------------------------------------------------------------------
   ! Slot and memory
   ! ------------------------------------------------------------------

   subroutine test_slot_sizes(error)
      !! The slab exists only when a process rate is requested: with `sources` and nothing requested it is
      !! not allocated (and `enter_data`/`exit_data` skip it), with `ndg` requested it has `ndg` slots and
      !! `bytes()` counts each of them.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(ocean_wombatlite_t) :: wl
      integer(int64) :: b0, b3, wpb

      wpb = int(storage_size(1.0_wp)/8, int64)
      grid%nx_total = 6
      grid%ny_total = 5
      call wl%init()
      call wl%alloc(grid, 4)
      call check(error,.not. allocated(wl%dg) .and. wl%bytes() == 0_int64, "package off: nothing allocated")
      if (allocated(error)) return
      wl%enable = .true.
      wl%sources = .true.
      call wl%alloc(grid, 4)
      call check(error, allocated(wl%zw) .and. .not. allocated(wl%dg), &
                 "sources on, nothing requested: the work fields exist, the slab does not")
      if (allocated(error)) return
      call wl%enter_data()
      call wl%exit_data()
      b0 = wl%bytes()
      call wl%destroy()
      call check(error,.not. allocated(wl%dg) .and. wl%ndg == 0 .and. all(wl%dg_slot == 0), "destroy releases and resets")
      if (allocated(error)) return
      wl%enable = .true.
      wl%sources = .true.
      wl%ndg = 3
      call wl%alloc(grid, 4)
      b3 = wl%bytes()
      call check(error, allocated(wl%dg), "a rate requested: the slab exists")
      if (allocated(error)) return
      call check(error, size(wl%dg, 4) == 3 .and. size(wl%dg, 3) == 4 .and. all(wl%dg == 0.0_wp), &
                 "three requested: three zeroed slots")
      if (allocated(error)) return
      call check(error, b3 - b0 == 3_int64*wpb*6_int64*5_int64*4_int64, "bytes() counts every requested slot")
      if (allocated(error)) return
      call wl%destroy()
   end subroutine test_slot_sizes

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Engine
   ! ------------------------------------------------------------------

   function diag_nml(extra_wl, diags) result(nml)
      !! A closed island basin with WOMBAT-lite sources (plus `extra_wl`) and `diags` requested.
      character(len=*), intent(in) :: extra_wl, diags
      character(len=:), allocatable :: nml
      character(len=*), parameter :: NL = new_line("a")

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
            "[ocean.thermo]"//NL// &
            'sw_source = "q_sw"'//NL// &
            "[ocean.forcing]"//NL// &
            "enable_components = true"//NL// &
            "[ocean.wombatlite]"//NL// &
            "enable = true"//NL// &
            "sources = true"//NL// &
            extra_wl//NL// &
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
            'diags = "'//diags//'"'//NL// &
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
   end function diag_nml

   function all_diag_names() result(s)
      !! Every catalogue name, blank separated.
      character(len=:), allocatable :: s
      integer :: i
      s = ""
      do i = 1, N_WL_DIAG
         s = s//" "//trim(WL_DIAG_NAME(i))
      end do
   end function all_diag_names

   subroutine start_engine(nml, e, cfg, ierr)
      character(len=*), intent(in) :: nml
      type(ocean_engine_t), target, intent(inout) :: e
      type(config_t), intent(inout) :: cfg
      integer, intent(out) :: ierr
      logical, save :: comm_inited = .false.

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
   end subroutine start_engine

   subroutine run_steps(e, cfg, nsteps, ierr)
      type(ocean_engine_t), target, intent(inout) :: e
      type(config_t), intent(in) :: cfg
      integer, intent(in) :: nsteps
      integer, intent(out) :: ierr
      real(wp) :: t
      integer :: n
      t = 0.0_wp
      ierr = OCEAN_STATUS_OK
      do n = 1, nsteps
         call engine_step(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(e, cfg, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(e, 600.0_wp, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + 600.0_wp
      end do
   end subroutine run_steps

   subroutine test_engine_unchanged(error)
      !! Requesting every diagnostic leaves the 13 tracers bitwise as they were; the fills read the slab and the
      !! stored fields.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: ca, cb
      character(len=*), parameter :: EXTRA = "sinking = true"//new_line("a")//"gas_exchange = true"// &
                                     new_line("a")//"wind_const = 8.0"
      real(wp), allocatable :: buf(:, :, :), buf2(:, :, :), dg(:, :, :, :), ht(:, :, :), ws(:, :, :), co2(:, :, :)
      real(wp), allocatable :: sd(:, :), ps(:, :), cs(:, :), dsed(:, :), h(:, :, :)
      integer, allocatable :: kt(:, :)
      integer :: ierr, n, it, nx, ny, nz, i, j, k, ns, ia, ib
      logical :: same
      real(wp) :: v

      call start_engine(diag_nml(EXTRA, ""), ea, ca, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "engine without diagnostics must start")
      if (allocated(error)) return
      call start_engine(diag_nml(EXTRA, all_diag_names()), eb, cb, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "engine with every diagnostic must start")
      if (allocated(error)) return
      call check(error,.not. allocated(ea%state%wombatlite%dg) .and. ea%state%wombatlite%ndg == 0, &
                 "nothing requested: no slab")
      if (allocated(error)) return
      call check(error, eb%state%wombatlite%ndg == WL_NDG .and. size(eb%state%wombatlite%dg, 4) == WL_NDG .and. &
                 eb%state%wombatlite%diag_surf, "every slab diagnostic and the surface re-solve requested")
      if (allocated(error)) return
      call run_steps(ea, ca, 12, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "run without diagnostics")
      if (allocated(error)) return
      call run_steps(eb, cb, 12, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "run with diagnostics")
      if (allocated(error)) return
      same = .true.
      do n = 1, WL_NTRACER
         ia = ea%state%wombatlite%idx(n)
         ib = eb%state%wombatlite%idx(n)
         !$omp target update from(ea%state%multilayer%tracers(ia)%c, eb%state%multilayer%tracers(ib)%c)
         if (any(ea%state%multilayer%tracers(ia)%c /= eb%state%multilayer%tracers(ib)%c)) same = .false.
      end do
      call check(error, same, "the 13 tracers must be bitwise equal with and without diagnostics")
      if (allocated(error)) return
      call check(error, ea%state%wombatlite%n_source_calls == eb%state%wombatlite%n_source_calls, "same source calls")
      if (allocated(error)) return

      ! Device mapping: the slab and the stored fields come back with component updates only (the components
      ! spelled out, never an aggregate or an associate name), then are read from host copies.
      !$omp target update from(eb%state%wombatlite%dg, eb%state%wombatlite%htotal, eb%state%wombatlite%stf_dic)
      !$omp target update from(eb%state%wombatlite%wsink, eb%state%wombatlite%pco2_s, eb%state%wombatlite%csurf_s)
      !$omp target update from(eb%state%wombatlite%co2s, eb%state%multilayer%h_layer, eb%state%wombatlite%det_sediment)
      dg = eb%state%wombatlite%dg
      ht = eb%state%wombatlite%htotal
      sd = eb%state%wombatlite%stf_dic
      ws = eb%state%wombatlite%wsink
      ps = eb%state%wombatlite%pco2_s
      cs = eb%state%wombatlite%csurf_s
      co2 = eb%state%wombatlite%co2s
      h = eb%state%multilayer%h_layer
      kt = eb%state%multilayer%k_top
      dsed = eb%state%wombatlite%det_sediment
      nx = size(h, 1)
      ny = size(h, 2)
      nz = size(h, 3)
      allocate (buf(nx, ny, nz), buf2(nx, ny, 1))
      ! a process rate: slab slice, NaN on dead layers
      ns = eb%state%wombatlite%dg_slot(WLD_PHY_LNIT)
      call check(error, ns > 0, "phy_lnit has a slot")
      if (allocated(error)) return
      !$omp target data map(alloc: buf)
      call fill_wombatlite_diag(eb%state, wl_diag_index("phy_lnit"), buf)
      !$omp target update from(buf)
      !$omp end target data
      same = .true.
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               if (h(i, j, k) > H_VANISHED) then
                  if (buf(i, j, k) /= dg(i, j, k, ns)) same = .false.
               else
                  if (ieee_is_finite(buf(i, j, k))) same = .false.
               end if
            end do
         end do
      end do
      call check(error, same, "fill of a rate = slab slice on live layers, NaN on dead ones")
      if (allocated(error)) return
      ns = count(h > H_VANISHED .and. dg(:, :, :, ns) > 0.0_wp)
      call check(error, ns > 0, "phy_lnit is positive in the live water")
      if (allocated(error)) return
      call check(error, maxval(dg(:, :, :, eb%state%wombatlite%dg_slot(WLD_ZOOGRAZPHY))) > 0.0_wp .and. &
                 maxval(dg(:, :, :, eb%state%wombatlite%dg_slot(WLD_FESINKS))) > 0.0_wp, "grazing and iron sinks are active")
      if (allocated(error)) return
      ! stored 3-D fields
      !$omp target data map(alloc: buf)
      call fill_wombatlite_diag(eb%state, wl_diag_index("htotal"), buf)
      !$omp target update from(buf)
      !$omp end target data
      same = .true.
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               if (h(i, j, k) > H_VANISHED .and. buf(i, j, k) /= ht(i, j, k)) same = .false.
            end do
         end do
      end do
      call check(error, same .and. maxval(ht) > 0.0_wp, "htotal fill = the stored field")
      if (allocated(error)) return
      !$omp target data map(alloc: buf)
      call fill_wombatlite_diag(eb%state, wl_diag_index("caco3_vmove"), buf)
      !$omp target update from(buf)
      !$omp end target data
      v = eb%state%wombatlite%p%wcaco3/eb%state%wombatlite%p%wdetbio
      same = .true.
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               if (h(i, j, k) > H_VANISHED .and. buf(i, j, k) /= v*ws(i, j, k)) same = .false.
            end do
         end do
      end do
      call check(error, same .and. maxval(ws) > 0.0_wp, "caco3_vmove = detritus speed x wcaco3/wdetbio")
      if (allocated(error)) return
      ! 2-D fields: wet columns carry the stored value, land is NaN
      !$omp target data map(alloc: buf2)
      call fill_wombatlite_diag(eb%state, wl_diag_index("dic_stf"), buf2)
      !$omp target update from(buf2)
      !$omp end target data
      same = .true.
      do j = 1, ny
         do i = 1, nx
            if (any(h(i, j, :) > H_VANISHED)) then
               if (buf2(i, j, 1) /= sd(i, j)) same = .false.
            else
               if (ieee_is_finite(buf2(i, j, 1))) same = .false.
            end if
         end do
      end do
      call check(error, same, "dic_stf fill = stored flux in wet columns, NaN on land")
      if (allocated(error)) return
      ! csurf is the unscaled CO2* (mol kg-1) of the surface layer (owned cells), the carbonate solve the fields of the source step also hold
      !$omp target data map(alloc: buf2)
      call fill_wombatlite_diag(eb%state, wl_diag_index("dic_csurf"), buf2)
      !$omp target update from(buf2)
      !$omp end target data
      same = .true.
      do j = 4, ny - 3
         do i = 4, nx - 3
            if (any(h(i, j, :) > H_VANISHED)) then
               k = kt(i, j)
               do while (h(i, j, k) <= H_VANISHED .and. k > 1)
                  k = k - 1
               end do
               if (abs(buf2(i, j, 1) - co2(i, j, k)) > 1.0e-9_wp*abs(buf2(i, j, 1))) then
                  same = .false.
               end if
            end if
         end do
      end do
      call check(error, same .and. maxval(cs) > 0.0_wp, "dic_csurf = the unscaled surface CO2* of the source step (mol kg-1)")
      if (allocated(error)) return
      call check(error, minval(ps, mask=ps /= 0.0_wp) > 100.0_wp .and. maxval(ps) < 3000.0_wp, "pco2 in a physical range")
      if (allocated(error)) return
      call check(error, maxval(dsed) >= 0.0_wp, "sediment pool exists")
      if (allocated(error)) return
      ! dic_stf is OM3's `stf`: the gas flux plus the load flux (runoff, virtual flux) when the slot holds it
      allocate (eb%state%wombatlite%ld_dic(nx, ny), source=0.25_wp)
      !$omp target enter data map(to: eb%state%wombatlite%ld_dic)
      !$omp target data map(alloc: buf2)
      call fill_wombatlite_diag(eb%state, wl_diag_index("dic_stf"), buf2)
      !$omp target update from(buf2)
      !$omp end target data
      !$omp target exit data map(delete: eb%state%wombatlite%ld_dic)
      deallocate (eb%state%wombatlite%ld_dic)
      same = .true.
      do j = 1, ny
         do i = 1, nx
            if (any(h(i, j, :) > H_VANISHED)) then
               if (buf2(i, j, 1) /= sd(i, j) + 0.25_wp) same = .false.
            end if
         end do
      end do
      call check(error, same, "dic_stf fill adds the load flux ld_dic to the gas flux")
      call engine_exit_data(ea)
      call engine_teardown(ea)
      call engine_exit_data(eb)
      call engine_teardown(eb)
   end subroutine test_engine_unchanged

   subroutine test_engine_registered(error)
      !! Every catalogue diagnostic registers with its OM3 name, units and long name, 3-D ones on the layer axis and
      !! the 2-D ones as one plane; an unrequested one is absent while the 13 tracers are there by default.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      character(len=*), parameter :: EXTRA = "sinking = true"//new_line("a")//"gas_exchange = true"// &
                                     new_line("a")//"wind_const = 8.0"
      integer :: ierr, i, iv, nz
      character(len=:), allocatable :: req

      req = all_diag_names()
      req = req(1:index(req, " pchl_mu") - 1)//req(index(req, " pchl_mu") + 8:)
      ! one entry turned off: it must stay absent
      call start_engine(diag_nml(EXTRA, req//" pchl_mu:off"), e, cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "engine must start")
      if (allocated(error)) return
      call apply_diag_selection(e%state, trim(cfg%ocean%diag%diags), dt_out=3600.0_wp)
      nz = e%state%multilayer%nz_ml
      do i = 1, WL_NTRACER
         call check(error, e%state%diag%is_registered(trim(WL_NAME(i))), "tracer registered by default: "//trim(WL_NAME(i)))
         if (allocated(error)) return
      end do
      do i = 1, N_WL_DIAG
         if (trim(WL_DIAG_NAME(i)) == "pchl_mu") then
            call check(error,.not. e%state%diag%is_registered("pchl_mu"), "':off' keeps pchl_mu out")
            if (allocated(error)) return
            cycle
         end if
         call check(error, e%state%diag%is_registered(trim(WL_DIAG_NAME(i))), "registered: "//trim(WL_DIAG_NAME(i)))
         if (allocated(error)) return
         do iv = 1, e%state%diag%nvars
            if (trim(e%state%diag%vars(iv)%name) /= trim(WL_DIAG_NAME(i))) cycle
            call check(error, trim(e%state%diag%vars(iv)%units) == trim(WL_DIAG_UNITS(i)), "units: "//trim(WL_DIAG_NAME(i)))
            if (allocated(error)) return
            call check(error, trim(e%state%diag%vars(iv)%long_name) == trim(WL_DIAG_LONG(i)), &
                       "long name: "//trim(WL_DIAG_NAME(i)))
            if (allocated(error)) return
            call check(error, size(e%state%diag%vars(iv)%output_buffer, 3) == merge(nz, 1, WL_DIAG_NDIM(i) == 3), &
                       "vertical extent: "//trim(WL_DIAG_NAME(i)))
            if (allocated(error)) return
         end do
      end do
      call engine_exit_data(e)
      call engine_teardown(e)
      ! nothing requested: nothing registered
      call start_engine(diag_nml(EXTRA, ""), e, cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "engine must start")
      if (allocated(error)) return
      call apply_diag_selection(e%state, "", dt_out=3600.0_wp)
      do i = 1, N_WL_DIAG
         call check(error,.not. e%state%diag%is_registered(trim(WL_DIAG_NAME(i))), "opt-in: absent by default: "// &
                    trim(WL_DIAG_NAME(i)))
         if (allocated(error)) return
      end do
      call engine_exit_data(e)
      call engine_teardown(e)
   end subroutine test_engine_registered

   subroutine test_tracer_selection(error)
      !! The 13 tracer names are canonical, so `[ocean.diag] diags` can name them bare, with a time op, a cadence,
      !! a vertical coordinate or `:off` like any other canonical diagnostic (they used to be refused as unknown
      !! derived names: only the default registration knew them).
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      integer :: ierr, iv
      logical :: op_ok, vg_ok, dt_ok

      call start_engine(diag_nml("", "no3:max:1d dic:sigma alk:off o2"), e, cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "engine must start")
      if (allocated(error)) return
      call e%state%diag%set_output_sigma_levels([0.5_wp, 1.0_wp])
      call apply_diag_selection(e%state, trim(cfg%ocean%diag%diags), dt_out=3600.0_wp)
      call check(error, e%state%diag%is_registered("no3"), "no3:max registers")
      if (allocated(error)) return
      call check(error, e%state%diag%is_registered("dic"), "dic:sigma registers")
      if (allocated(error)) return
      call check(error,.not. e%state%diag%is_registered("alk"), "alk:off stays out")
      if (allocated(error)) return
      call check(error, e%state%diag%is_registered("o2"), "a bare tracer name registers")
      if (allocated(error)) return
      call check(error, e%state%diag%is_registered("pchl"), "an unnamed tracer keeps its default registration")
      if (allocated(error)) return
      op_ok = .false.
      vg_ok = .false.
      dt_ok = .false.
      do iv = 1, e%state%diag%nvars
         if (trim(e%state%diag%vars(iv)%name) == "no3") then
            op_ok = e%state%diag%vars(iv)%time_op == DIAG_OP_MAX
            dt_ok = abs(e%state%diag%vars(iv)%dt_out - 86400.0_wp) < 1.0e-9_wp
         end if
         if (trim(e%state%diag%vars(iv)%name) == "dic") vg_ok = e%state%diag%vars(iv)%output_vgrid == DIAG_VGRID_SIGMA
      end do
      call check(error, op_ok, "no3 takes the requested op")
      if (allocated(error)) return
      call check(error, dt_ok, "no3 takes the requested cadence (1d)")
      if (allocated(error)) return
      call check(error, vg_ok, "dic takes the requested vgrid")
      if (allocated(error)) return
      call engine_exit_data(e)
      call engine_teardown(e)
   end subroutine test_tracer_selection

   subroutine test_refusals(error)
      !! A WOMBAT-lite diagnostic whose part of the package is off is refused at configure time, and the
      !! refusal names the diagnostic and the missing part (read back from the error ring).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr

      call read_config_from_toml_string(diag_nml("", "npp3d htotal zeuphot"), cfg, ierr=ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "baseline reads")
      if (allocated(error)) return
      call validate_config(cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "sources-level diagnostics are accepted with sources")
      if (allocated(error)) return

      call read_config_from_toml_string(diag_nml("", "det_vmove"), cfg, ierr=ierr)
      call check_refused(cfg, "'det_vmove', which needs [ocean.wombatlite] sinking = true", &
                         "a sinking diagnostic without sinking is refused", error)
      if (allocated(error)) return
      call read_config_from_toml_string(diag_nml("", "pco2"), cfg, ierr=ierr)
      call check_refused(cfg, "'pco2', which needs [ocean.wombatlite] gas_exchange = true", &
                         "a gas-exchange diagnostic without gas_exchange is refused", error)
      if (allocated(error)) return
      call read_config_from_toml_string(diag_nml("", "det_vmove:off pco2:off"), cfg, ierr=ierr)
      call validate_config(cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "':off' entries are not requests")
      if (allocated(error)) return
      call read_config_from_toml_string(diag_nml("", "npp3d"), cfg, ierr=ierr)
      cfg%ocean%wombatlite%enable = .false.
      cfg%ocean%wombatlite%sources = .false.
      call check_refused(cfg, "'npp3d', which needs [ocean.wombatlite] enable = true", &
                         "a WOMBAT-lite diagnostic with the package off is refused", error)
      if (allocated(error)) return
      call read_config_from_toml_string(diag_nml("", "npp3d"), cfg, ierr=ierr)
      cfg%ocean%wombatlite%sources = .false.
      call check_refused(cfg, "'npp3d', which needs [ocean.wombatlite] sources = true", &
                         "a rate diagnostic without the source step is refused", error)
      if (allocated(error)) return
      ! The 13 tracers are canonical names, so with the package off a request would only be warned about (canonical
      ! but not registered) and the run would write no tracer: refused at configure like the 32 fields.
      call read_config_from_toml_string(diag_nml("", "temperature no3:mean"), cfg, ierr=ierr)
      cfg%ocean%wombatlite%enable = .false.
      cfg%ocean%wombatlite%sources = .false.
      call check_refused(cfg, "the WOMBAT-lite tracer 'no3', which needs [ocean.wombatlite] enable = true", &
                         "a WOMBAT-lite tracer in diags with the package off is refused", error)
      if (allocated(error)) return
      call read_config_from_toml_string(diag_nml("", "no3:off dic:OFF"), cfg, ierr=ierr)
      cfg%ocean%wombatlite%enable = .false.
      cfg%ocean%wombatlite%sources = .false.
      call validate_config(cfg, ierr)
      call check(error, ierr, OCEAN_STATUS_OK, "a tracer named ':off' with the package off is not a request")
   end subroutine test_refusals

   subroutine check_refused(cfg, reason, what, error)
      !! `validate_config(cfg)` refuses and one error-ring entry carries `reason`.
      type(config_t), intent(in) :: cfg
      character(len=*), intent(in) :: reason, what
      type(error_type), allocatable, intent(inout) :: error
      integer :: ierr, n
      logical :: found

      if (allocated(error)) return
      call error_ring_clear()
      call validate_config(cfg, ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, what)
      if (allocated(error)) return
      found = .false.
      do n = 0, error_ring_count() - 1
         if (index(error_ring_get(n), reason) > 0) found = .true.
      end do
      call check(error, found, what//": the refusal must name its reason: "//reason)
   end subroutine check_refused
#endif

end module test_wombatlite_diags
