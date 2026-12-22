!! Vertical-coordinate hygiene: knob plumbing and the fail-loud envelope. Three things are pinned:
!!
!!   1. **`zstar_h_surf_target` / `zstar_h_min` reach the slot on the production input path.**
!!      Both are copied in `engine_setup` BEFORE the IC seed, which needs them (`build_zref_full`
!!      reads `zstar_h_surf_target`). `configure_ocean_lateral` rewrites the other vcoord members
!!      and deliberately leaves this pair alone; a tidy-up that copies the pair there too would
!!      silently un-anchor every ZSTAR_FULL reference table. This test is the tripwire.
!!   2. **`vcoord_type = "zsigma"` is refused**: its deep branch reads `z_ref_global` as metres,
!!      but the only writer fills it with dimensionless `k/nz`.
!!   3. **`zstar_h_min > H_VANISHED` under an INERT-role family is an error**, not a warning: a
!!      filler above the `H_VANISHED` skip/merge marker is treated as LIVE by every h-gating
!!      kernel while the coordinate treats it as throwaway.
!!
!! Each refusal is exercised through `validate_config`'s `ierr` form (the `error stop` form is
!! untestable), as in `test_ocean_cavity_draft`.
module test_ocean_vcoord_hygiene
   use rdb_constants, only: wp, VCOORD_ZSTAR_FULL
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config, &
                         cavity_draft_is_uniform, zfixed_cavity_nu_h_below_envelope, &
                         ZFIXED_CAVITY_NU_H_MIN
   use pic_logger, only: global_logger
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_teardown
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_vcoord_hygiene_tests

   real(wp), parameter :: H_SURF_PROBE = 137.0_wp
      !! Deliberately unlike BOTH the `[vcoord]` default (0.0) and the
      !! slot default (5.0), so the assertion cannot pass by accident.
   real(wp), parameter :: H_MIN_PROBE = 1.25e-4_wp
      !! Likewise unlike the shared 1.0e-4 default — and still at or below
      !! `H_VANISHED = 1.5e-4`, so it stays inside the inert-filler
      !! contract and does not trip the refusal tested below.

contains

   subroutine collect_ocean_vcoord_hygiene_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("zstar_knobs_reach_the_slot_before_the_seed", test_knob_plumbing), &
                  new_unittest("zsigma_is_refused", test_zsigma_refused), &
                  new_unittest("zstar_full_is_accepted", test_zstar_full_accepted), &
                  new_unittest("h_min_above_h_vanished_is_refused", test_h_min_refused), &
                  new_unittest("h_min_on_the_marker_is_accepted", test_h_min_on_marker), &
                  new_unittest("sigma_shelf_zstar_name_and_envelope", test_sigma_shelf_zstar), &
                  new_unittest("cavity_draft_uniformity_predicate", test_draft_uniform), &
                  new_unittest("cavity_accepts_z_fixed_and_fences_it", test_cavity_z_fixed), &
                  new_unittest("z_fixed_cavity_refuses_pgf_reconstruct", &
                               test_cavity_z_fixed_pgf_reconstruct), &
                  new_unittest("z_fixed_cavity_low_nu_h_warns_not_refuses", &
                               test_cavity_z_fixed_nu_h_envelope) &
                  ]
   end subroutine collect_ocean_vcoord_hygiene_tests

   function nml_with_vcoord(vcoord_body) result(nml)
      !! A minimal, in-envelope single-rank ocean input whose
      !! `[vcoord]` body the caller supplies.  Flat 1000 m bed, 4
      !! layers, split solver.  Not `pure`: builds a deferred-length
      !! result from concatenation, which is fine, but it is a test
      !! fixture and kept plain for readability.
      character(len=*), intent(in) :: vcoord_body
      character(len=:), allocatable :: nml
      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "nghost = 2"//new_line("a")// &
            "dx = 1000.0"//new_line("a")// &
            "dy = 1000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 4"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 3600.0"//new_line("a")// &
            "dt_fixed = 60.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 1000.0"//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            "auto_n_inner = false"//new_line("a")// &
            "n_inner = 8"//new_line("a")// &
            "[vcoord]"//new_line("a")// &
            vcoord_body// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")
   end function nml_with_vcoord

   subroutine expect_config(error, nml, want_ok, what)
      !! Run `read_config_from_toml_string` + `validate_config` in their
      !! `ierr` forms and assert the verdict.  Not `pure`: `check`
      !! allocates `error`.
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: nml, what
      logical, intent(in) :: want_ok
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) then
         if (allocated(error)) return
         call check(error, .false., what//": the input itself must parse")
         return
      end if
      call validate_config(cfg, ierr)
      if (want_ok) then
         call check(error, ierr == OCEAN_STATUS_OK, what//" must be ACCEPTED")
      else
         call check(error, ierr /= OCEAN_STATUS_OK, what//" must be REFUSED")
      end if
   end subroutine expect_config

   subroutine test_knob_plumbing(error)
      !! Drives the production configure path (`engine_setup`, the entry `driver_run_ocean` and
      !! `rdb_ocean_create_from_string` both call) with non-default `zstar_h_surf_target` /
      !! `zstar_h_min`, then reads them back from `state%vcoord`. `z_ref(:, :, 1)` is checked too:
      !! the copy must happen BEFORE `ocean_state_seed_from_cfg` runs `build_zref_full`, or the
      !! reference table is built from the stale default. With `h_surf_target = 137 m` on a 1000 m
      !! flat bed and `n_surf = 1`, the first table interface must sit at exactly 137 m.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      character(len=:), allocatable :: nml
      integer :: ierr
      checks: block
         nml = nml_with_vcoord('vcoord_type = "zstar_full"'//new_line("a")// &
                               "zstar_h_surf_target = 137.0"//new_line("a")// &
                               "zstar_h_min = 1.25e-4"//new_line("a"))
         call read_config_from_toml_string(nml, cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the probe input must parse")
         if (allocated(error)) exit checks
         call validate_config(cfg, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the probe input must validate")
         if (allocated(error)) exit checks
         call engine_setup(engine, cfg, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "engine_setup must succeed")
         if (allocated(error)) exit checks

         call check(error, engine%state%vcoord%coord_type == VCOORD_ZSTAR_FULL, &
                    "vcoord_type must reach the slot")
         if (allocated(error)) exit checks
         call check(error, abs(engine%state%vcoord%zstar_h_surf_target - H_SURF_PROBE) &
                    < 1.0e-12_wp, &
                    "[vcoord] zstar_h_surf_target must reach vcoord%zstar_h_surf_target")
         if (allocated(error)) exit checks
         call check(error, abs(engine%state%vcoord%zstar_h_min - H_MIN_PROBE) < 1.0e-12_wp, &
                    "[vcoord] zstar_h_min must reach vcoord%zstar_h_min")
         if (allocated(error)) exit checks
         ! The ordering half: the reference table must already carry the
         ! input value, i.e. the copy preceded the seed.
         call check(error, abs(engine%state%vcoord%z_ref(3, 3, 1) - H_SURF_PROBE) < 1.0e-9_wp, &
                    "build_zref_full must see the input zstar_h_surf_target "// &
                    "(the copy has to precede the IC seed)")
      end block checks
      call engine_teardown(engine)
   end subroutine test_knob_plumbing

   subroutine test_zsigma_refused(error)
      !! `zsigma` runs against a DIMENSIONLESS `z_ref_global` and collapses
      !! the whole column into the bed layer while keeping `Sum = H + eta`
      !! exact.  Refused until the table is filled in metres.
      type(error_type), allocatable, intent(out) :: error
      call expect_config(error, nml_with_vcoord('vcoord_type = "zsigma"'//new_line("a")), .false., &
                         "vcoord_type = 'zsigma'")
      if (allocated(error)) return
      ! `parse_vcoord_type` also accepts the aliases `z-sigma` / `z_sigma`,
      ! but `[vcoord]`'s schema enum lists only the `zsigma` spelling,
      ! so the alias never reaches `validate_config` on the input path
      ! — the reader rejects it first.  Nothing to assert here beyond the
      ! canonical spelling; if the enum ever grows the aliases, add them.
      ! ZSTAR_SIGMA consumes the same table FRACTIONALLY and is unaffected
      ! by its units, so it must stay accepted — 21 shipped inputs use it.
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar_sigma"'//new_line("a")), .true., &
                         "vcoord_type = 'zstar_sigma' (fractional, unaffected)")
   end subroutine test_zsigma_refused

   subroutine test_zstar_full_accepted(error)
      !! The regression net for the refusal above: every other geometric
      !! family still configures.
      type(error_type), allocatable, intent(out) :: error
      call expect_config(error, nml_with_vcoord('vcoord_type = "sigma"'//new_line("a")), .true., "sigma")
      if (allocated(error)) return
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar"'//new_line("a")), .true., "zstar")
      if (allocated(error)) return
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar_full"'//new_line("a")), .true., &
                         "zstar_full")
      if (allocated(error)) return
      call expect_config(error, nml_with_vcoord('vcoord_type = "z_fixed"'//new_line("a")), .true., "z_fixed")
      if (allocated(error)) return
      call expect_config(error, nml_with_vcoord('vcoord_type = "lagrangian"'//new_line("a")), .true., &
                         "lagrangian")
   end subroutine test_zstar_full_accepted

   subroutine test_sigma_shelf_zstar(error)
      !! `sigma_shelf_zstar` survives the reader in full (17 characters, one more than the old
      !! buffer), validates wherever `zstar` does, and is refused under a cavity by its OWN
      !! message, so the refusal knows which of the two names it was given.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: LOG_NAME = "vcoord_hygiene_sigma_shelf_zstar.log"
      character(len=*), parameter :: OWN = "'sigma_shelf_zstar' target grid"
      character(len=:), allocatable :: draft
      type(config_t) :: cfg
      integer :: ierr
      logical :: own_reason
      call delete_file(LOG_NAME)
      draft = 'draft_config = "flat"'//new_line("a")//"draft_depth = 200.0"//new_line("a")
      checks: block
         call read_config_from_toml_string( &
            nml_with_vcoord('vcoord_type = "sigma_shelf_zstar"'//new_line("a")), cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK .and. &
                    cfg%vcoord_type == "sigma_shelf_zstar", &
                    "the 17-character name must reach cfg%vcoord_type untruncated")
         if (allocated(error)) exit checks
         call expect_config(error, nml_with_vcoord( &
                            'vcoord_type = "sigma_shelf_zstar"'//new_line("a")// &
                            'z_fixed_profile = "list"'//new_line("a")// &
                            "z_fixed_dz = [100.0, 200.0, 300.0, 400.0]"//new_line("a")), &
                            .true., "sigma_shelf_zstar without a cavity, on a listed profile")
         if (allocated(error)) exit checks
         ! The rules that go by the coordinate code reach the second name too.
         call expect_config(error, nml_with_vcoord( &
                            'vcoord_type = "sigma_shelf_zstar"'//new_line("a")// &
                            "zstar_h_min = 1.0e-3"//new_line("a")), &
                            .false., "sigma_shelf_zstar with zstar_h_min = 1e-3 (> H_VANISHED)")
         if (allocated(error)) exit checks

         call cavity_refusal("sigma_shelf_zstar", own_reason)
         call check(error, ierr /= OCEAN_STATUS_OK .and. own_reason, &
                    "sigma_shelf_zstar under a cavity must be REFUSED by its own message")
         if (allocated(error)) exit checks
         call cavity_refusal("zstar", own_reason)
         call check(error, ierr /= OCEAN_STATUS_OK .and. .not. own_reason, &
                    "plain zstar under a cavity must stay REFUSED, by zstar's message")
      end block checks
      call delete_file(LOG_NAME)

   contains

      subroutine cavity_refusal(vcoord_type, found)
         !! Validate the stock cavity on `vcoord_type`; `found`: was `OWN` logged?
         character(len=*), intent(in) :: vcoord_type
         logical, intent(out) :: found
         found = .false.
         call read_config_from_toml_string( &
            nml_cavity(vcoord_type, draft, "use_kpp = false"//new_line("a"), ""), cfg, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) then
            ierr = OCEAN_STATUS_OK      ! a parse failure is not the refusal under test
            return
         end if
         call global_logger%configure_file_output(LOG_NAME)
         call validate_config(cfg, ierr)
         call global_logger%close_log_file()
         found = log_contains(LOG_NAME, OWN)
         call delete_file(LOG_NAME)
      end subroutine cavity_refusal

   end subroutine test_sigma_shelf_zstar

   subroutine test_h_min_refused(error)
      !! On the INERT-role families the filler must stay at or below
      !! `H_VANISHED = 1.5e-4`; above it the filler is dynamically live
      !! (EOS / PGF / remap-drain / vdiff) while the coordinate still
      !! treats it as throwaway.  Previously a warning — promoted to an
      !! error because a top-side filler that is not skipped participates
      !! in the pressure gradient, the melt sampler and the budgets.
      type(error_type), allocatable, intent(out) :: error
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar_full"'//new_line("a")// &
                                                "zstar_h_min = 1.0e-3"//new_line("a")), .false., &
                         "zstar_full with zstar_h_min = 1e-3 (> H_VANISHED)")
      if (allocated(error)) return
      call expect_config(error, nml_with_vcoord('vcoord_type = "z_fixed"'//new_line("a")// &
                                                "zstar_h_min = 1.0e-3"//new_line("a")), .false., &
                         "z_fixed with zstar_h_min = 1e-3 (> H_VANISHED)")
      if (allocated(error)) return
      ! A non-positive floor was already an error and stays one.
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar_full"'//new_line("a")// &
                                                "zstar_h_min = 0.0"//new_line("a")), .false., &
                         "zstar_full with zstar_h_min = 0")
      if (allocated(error)) return
      ! The DENSITY families use the knob under the opposite contract
      ! (`max(zstar_h_min, 2*H_VANISHED)` keep-alive), so a large value
      ! there is meaningful rather than wrong and must stay accepted.
      call expect_config(error, nml_with_vcoord('vcoord_type = "rho"'//new_line("a")// &
                                                "zstar_h_min = 1.0e-3"//new_line("a")), .true., &
                         "rho with zstar_h_min = 1e-3 (keep-alive role)")
   end subroutine test_h_min_refused

   subroutine test_h_min_on_marker(error)
      !! The boundary that five shipped inputs sit on: `zstar_h_min`
      !! EXACTLY `H_VANISHED`.  Legal — every downstream vanish test is a
      !! strict `> H_VANISHED`, so a layer on the marker reads as
      !! vanished — and the promotion above must not have moved the
      !! comparison to `>=`, which would refuse the canonical
      !! double-gyre reference.
      type(error_type), allocatable, intent(out) :: error
      call expect_config(error, nml_with_vcoord('vcoord_type = "zstar_full"'//new_line("a")// &
                                                "zstar_h_surf_target = 1000.0"//new_line("a")// &
                                                "zstar_h_min = 1.5e-4"//new_line("a")), .true., &
                         "zstar_full with zstar_h_min exactly on H_VANISHED")
   end subroutine test_h_min_on_marker

   function nml_cavity(vcoord_type, draft_body, vmix_body, extra, pgf_extra) result(nml)
      !! A minimal in-envelope single-rank CAVITY input.  Flat 1000 m
      !! bed, 4 layers (so `h_nominal = max_depth/nz = 250 m` and the
      !! `h_min_cavity >= 2*h_nominal` rule wants 500 m), FV_MOM6 with the
      !! top BC injected.  `vmix_body` is the `[ocean.vmix]` body (KPP
      !! must be off inside the `z_fixed` x cavity envelope, so it is a
      !! parameter rather than a fixed line) and `extra` appends further
      !! groups verbatim.  `pgf_extra`, when present, is appended to the
      !! `[ocean.pgf]` body (a second `[ocean.pgf]` group in `extra`
      !! would be a duplicate group, not an override).
      character(len=*), intent(in) :: vcoord_type, draft_body, vmix_body, extra
      character(len=*), intent(in), optional :: pgf_extra
      character(len=:), allocatable :: nml, pgf_body
      pgf_body = 'form = "fv_mom6"'//new_line("a")// &
                 "p_top_in_bc = true"//new_line("a")
      if (present(pgf_extra)) pgf_body = pgf_body//pgf_extra
      nml = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "nghost = 2"//new_line("a")// &
            "dx = 1000.0"//new_line("a")// &
            "dy = 1000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 4"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 3600.0"//new_line("a")// &
            "dt_fixed = 60.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 1000.0"//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            "auto_n_inner = false"//new_line("a")// &
            "n_inner = 8"//new_line("a")// &
            "[vcoord]"//new_line("a")// &
            'vcoord_type = "'//vcoord_type//'"'//new_line("a")// &
            "[ocean.cavity_dyn]"//new_line("a")// &
            "enable = true"//new_line("a")// &
            "h_min_cavity = 500.0"//new_line("a")// &
            draft_body// &
            "[ocean.pgf]"//new_line("a")// &
            pgf_body// &
            "[ocean.vmix]"//new_line("a")// &
            vmix_body// &
            extra// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")
   end function nml_cavity

   subroutine test_draft_uniform(error)
      !! The ONE varying-draft predicate, exercised directly. Two rules must not drift apart, since
      !! both turn on it: the `[ocean.pgf] p_top_in_bc` refusal (a load with a gradient needs a
      !! consumer) and the `z_fixed` x cavity staircase warning (only a uniform draft is valid on a
      !! quasi-geopotential coordinate). `"none"` is uniform (identically zero); `"flat"` is uniform
      !! only when no box bound clips it (a clipped flat draft has a calving front, i.e. a step);
      !! `"linear"` never is.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      checks: block
         call read_config_from_toml_string( &
            nml_cavity("z_fixed", 'draft_config = "none"'//new_line("a"), "use_kpp = false"//new_line("a"), ""), cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the 'none' probe must parse")
         if (allocated(error)) exit checks
         call check(error, cavity_draft_is_uniform(cfg), &
                    "draft_config='none' is identically zero, hence uniform")
         if (allocated(error)) exit checks

         call read_config_from_toml_string( &
            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                       "draft_depth = 200.0"//new_line("a"), &
                       "use_kpp = false"//new_line("a"), ""), &
            cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the 'flat' probe must parse")
         if (allocated(error)) exit checks
         call check(error, cavity_draft_is_uniform(cfg), &
                    "an unclipped flat draft is uniform")
         if (allocated(error)) exit checks

         call read_config_from_toml_string( &
            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                       "draft_depth = 200.0"//new_line("a")// &
                       "draft_x1 = 4000.0"//new_line("a"), "use_kpp = false"//new_line("a"), ""), cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the clipped-'flat' probe must parse")
         if (allocated(error)) exit checks
         call check(error,.not. cavity_draft_is_uniform(cfg), &
                    "a flat draft clipped by a box bound has a calving FRONT, "// &
                    "which is a step, so it is not uniform")
         if (allocated(error)) exit checks

         call read_config_from_toml_string( &
            nml_cavity("z_fixed", 'draft_config = "linear"'//new_line("a")// &
                       "draft_depth = 200.0"//new_line("a")// &
                       "draft_slope = -1.0e-3"//new_line("a"), "use_kpp = false"//new_line("a"), ""), cfg, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the 'linear' probe must parse")
         if (allocated(error)) exit checks
         call check(error,.not. cavity_draft_is_uniform(cfg), &
                    "a linear draft VARIES")
      end block checks
   end subroutine test_draft_uniform

   subroutine test_cavity_z_fixed(error)
      !! `z_fixed` is now the one z-like family a cavity accepts — and it
      !! is accepted only inside its ADIABATIC v1 envelope, because under
      !! a rigid top `k = nz` is an inert filler on every covered column
      !! and the shared `k_top` that fixes its consumers is a later slice.
      !! One representative refusal from each class is exercised: a
      !! boundary-layer scheme (KPP), a forcing path that deposits into
      !! `k = nz` (basal melt), a diffusive operator with no vanish gate
      !! (`kappa_h`), and the minimum-live-layer rule.
      type(error_type), allocatable, intent(out) :: error
      checks: block
         call expect_config(error, &
                            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), ""), &
                            .true., "z_fixed under a cavity, adiabatic")
         if (allocated(error)) exit checks
         call expect_config(error, &
                            nml_cavity("zstar_full", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), ""), &
                            .false., "zstar_full under a cavity (P6.11)")
         if (allocated(error)) exit checks
         call expect_config(error, &
                            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = true"//new_line("a"), ""), &
                            .false., "z_fixed x cavity x KPP")
         if (allocated(error)) exit checks
         call expect_config(error, &
                            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), &
                                       "[ocean.hdiff]"//new_line("a")// &
                                       "kappa_h = 1.0"//new_line("a")), &
                            .false., "z_fixed x cavity x kappa_h")
         if (allocated(error)) exit checks
         ! h_nominal = 1000/4 = 250 m, so 400 m is under the 500 m rule.
         call expect_config(error, &
                            "[sim]"//new_line("a")// &
                            'sim_type = "ocean"'//new_line("a")// &
                            "[grid]"//new_line("a")// &
                            "nx = 8"//new_line("a")// &
                            "ny = 6"//new_line("a")// &
                            "nghost = 2"//new_line("a")// &
                            "dx = 1000.0"//new_line("a")// &
                            "dy = 1000.0"//new_line("a")// &
                            "[nonhydrostatic]"//new_line("a")// &
                            "nz_layers = 4"//new_line("a")// &
                            "[time]"//new_line("a")// &
                            "t_end = 3600.0"//new_line("a")// &
                            "dt_fixed = 60.0"//new_line("a")// &
                            "[ocean.topo]"//new_line("a")// &
                            "max_depth = 1000.0"//new_line("a")// &
                            "[ocean.bt]"//new_line("a")// &
                            "auto_n_inner = false"//new_line("a")// &
                            "n_inner = 8"//new_line("a")// &
                            "[vcoord]"//new_line("a")// &
                            'vcoord_type = "z_fixed"'//new_line("a")// &
                            "[ocean.cavity_dyn]"//new_line("a")// &
                            "enable = true"//new_line("a")// &
                            "h_min_cavity = 400.0"//new_line("a")// &
                            'draft_config = "flat"'//new_line("a")// &
                            "draft_depth = 200.0"//new_line("a")// &
                            "[ocean.pgf]"//new_line("a")// &
                            'form = "fv_mom6"'//new_line("a")// &
                            "p_top_in_bc = true"//new_line("a")// &
                            "[ocean.vmix]"//new_line("a")// &
                            "use_kpp = false"//new_line("a")// &
                            "[ocean.diag]"//new_line("a")// &
                            "enabled = false"//new_line("a")// &
                            "[output]"//new_line("a")// &
                            "output_to_file = false"//new_line("a"), &
                            .false., "z_fixed x cavity with h_min_cavity < 2*h_nominal")
      end block checks
   end subroutine test_cavity_z_fixed

   subroutine test_cavity_z_fixed_pgf_reconstruct(error)
      !! `[ocean.pgf] reconstruct_for_pressure` is REFUSED under `z_fixed` x cavity, and only there.
      !! Without it, the in-layer PLM/PPM edge build reads the inert top-side fillers as
      !! neighbouring water at the partial top cell, and the knob spins up unphysical kinetic energy
      !! (ISOMIP+
      !! idealised, closed faces, melt off). Until a filler-aware reconstruction lands, the
      !! configuration must not start. The ACCEPT rows pin the scope: the same knob under `sigma`
      !! (no fillers) and the cavity under `z_fixed` with the knob off are legal.
      type(error_type), allocatable, intent(out) :: error
      checks: block
         call expect_config(error, &
                            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), "", &
                                       pgf_extra="reconstruct_for_pressure = true"//new_line("a")), &
                            .false., "z_fixed x cavity x reconstruct_for_pressure")
         if (allocated(error)) exit checks
         call expect_config(error, &
                            nml_cavity("sigma", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), "", &
                                       pgf_extra="reconstruct_for_pressure = true"//new_line("a")), &
                            .true., "sigma x cavity x reconstruct_for_pressure")
         if (allocated(error)) exit checks
         call expect_config(error, &
                            nml_cavity("z_fixed", 'draft_config = "flat"'//new_line("a")// &
                                       "draft_depth = 200.0"//new_line("a"), "use_kpp = false"//new_line("a"), "", &
                                       pgf_extra="reconstruct_for_pressure = false"//new_line("a")), &
                            .true., "z_fixed x cavity with reconstruct_for_pressure off")
      end block checks
   end subroutine test_cavity_z_fixed_pgf_reconstruct

   subroutine test_cavity_z_fixed_nu_h_envelope(error)
      !! `nu_h < ZFIXED_CAVITY_NU_H_MIN` under `z_fixed` x cavity WARNS and still VALIDATES. The
      !! inviscid configuration is intentional for the vcoord stability matrix (on ISOMIP+ Ocean0,
      !! `nu_h = 0` carries a growing inviscid mode), so a refusal would be wrong. Asserted: the
      !! predicate's truth table (fires below the bound on `z_fixed` x cavity and nowhere else);
      !! that the inviscid configuration is ACCEPTED; and that `validate_config` emits the WARNING,
      !! captured through the logger's file sink, so a dropped call site is caught.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      integer :: ierr
      character(len=*), parameter :: LOG_NAME = "test_vcoord_hygiene_nu_h_warning.log"
      character(len=*), parameter :: MARKER = "lower envelope of vcoord_type='z_fixed'"
      checks: block
         call check(error, ZFIXED_CAVITY_NU_H_MIN == 2.0_wp, &
                    "the envelope of record is nu_h = 2 m2/s (section Q)")
         if (allocated(error)) exit checks

         ! --- truth table ---
         call parse_nu_h(cfg, "z_fixed", .true., "0.0", ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "the inviscid probe must parse")
         if (allocated(error)) exit checks
         call check(error, zfixed_cavity_nu_h_below_envelope(cfg), &
                    "nu_h = 0 under z_fixed x cavity is below the envelope")
         if (allocated(error)) exit checks
         call parse_nu_h(cfg, "z_fixed", .true., "1.99", ierr)
         call check(error, zfixed_cavity_nu_h_below_envelope(cfg), &
                    "nu_h = 1.99 under z_fixed x cavity is below the envelope")
         if (allocated(error)) exit checks
         call parse_nu_h(cfg, "z_fixed", .true., "2.0", ierr)
         call check(error,.not. zfixed_cavity_nu_h_below_envelope(cfg), &
                    "nu_h = 2 sits ON the envelope, no warning")
         if (allocated(error)) exit checks
         call parse_nu_h(cfg, "z_fixed", .true., "6.0", ierr)
         call check(error,.not. zfixed_cavity_nu_h_below_envelope(cfg), &
                    "the ISOMIP+ Table-4 nu_h = 6 is inside the envelope")
         if (allocated(error)) exit checks
         call parse_nu_h(cfg, "sigma", .true., "0.0", ierr)
         call check(error,.not. zfixed_cavity_nu_h_below_envelope(cfg), &
                    "a sigma cavity is not this envelope's business")
         if (allocated(error)) exit checks
         call parse_nu_h(cfg, "z_fixed", .false., "0.0", ierr)
         call check(error,.not. zfixed_cavity_nu_h_below_envelope(cfg), &
                    "z_fixed WITHOUT a cavity is not this envelope's business")
         if (allocated(error)) exit checks

         ! --- the inviscid configuration still validates, and warns ---
         call parse_nu_h(cfg, "z_fixed", .true., "0.0", ierr)
         call global_logger%configure_file_output(LOG_NAME)
         call validate_config(cfg, ierr)
         call global_logger%close_log_file()
         call check(error, ierr == OCEAN_STATUS_OK, &
                    "nu_h = 0 under z_fixed x cavity must be ACCEPTED (a warning, "// &
                    "not a refusal)")
         if (allocated(error)) exit checks
         call check(error, log_contains(LOG_NAME, MARKER), &
                    "validate_config must emit the nu_h lower-envelope WARNING")
         if (allocated(error)) exit checks

         ! --- and stays silent at the protocol value ---
         call parse_nu_h(cfg, "z_fixed", .true., "6.0", ierr)
         call global_logger%configure_file_output(LOG_NAME)
         call validate_config(cfg, ierr)
         call global_logger%close_log_file()
         call check(error, ierr == OCEAN_STATUS_OK, "nu_h = 6 must be ACCEPTED")
         if (allocated(error)) exit checks
         call check(error,.not. log_contains(LOG_NAME, MARKER), &
                    "no nu_h envelope warning at the protocol value")
      end block checks
      call delete_file(LOG_NAME)
   end subroutine test_cavity_z_fixed_nu_h_envelope

   subroutine parse_nu_h(cfg, vcoord_type, cavity, nu_h, ierr)
      !! Parse the cavity fixture (or its cavity-OFF twin) with
      !! `[ocean.hvisc] nu_h` set.  Not `pure`: the parser logs.
      type(config_t), intent(out) :: cfg
      character(len=*), intent(in) :: vcoord_type, nu_h
      logical, intent(in) :: cavity
      integer, intent(out) :: ierr
      character(len=:), allocatable :: nml
      if (cavity) then
         nml = nml_cavity(vcoord_type, 'draft_config = "flat"'//new_line("a")// &
                          "draft_depth = 200.0"//new_line("a"), &
                          "use_kpp = false"//new_line("a"), &
                          "[ocean.hvisc]"//new_line("a")// &
                          "nu_h = "//nu_h//new_line("a"))
      else
         nml = nml_with_vcoord('vcoord_type = "'//vcoord_type//'"'//new_line("a"))// &
               "[ocean.hvisc]"//new_line("a")// &
               "nu_h = "//nu_h//new_line("a")
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
   end subroutine parse_nu_h

   function log_contains(fname, marker) result(found)
      !! Does the log file `fname` hold a line containing `marker`?
      !! Not `pure`: file I/O.
      character(len=*), intent(in) :: fname, marker
      logical :: found
      integer :: u, ios
      character(len=8192) :: line
      found = .false.
      open (newunit=u, file=fname, status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
         read (u, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (index(line, marker) > 0) then
            found = .true.
            exit
         end if
      end do
      close (u)
   end function log_contains

   subroutine delete_file(fname)
      !! Remove the scratch log.  Not `pure`: file I/O.
      character(len=*), intent(in) :: fname
      integer :: u, ios
      open (newunit=u, file=fname, status="old", iostat=ios)
      if (ios == 0) close (u, status="delete")
   end subroutine delete_file

end module test_ocean_vcoord_hygiene
