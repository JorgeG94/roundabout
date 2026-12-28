!! End-to-end driver hook test for the ocean diag manager.
!!
!! Exercises the same sequence the driver runs:
!!   ocean_state%init  →  register_default_tracers  →
!!   ocean_state_seed_from_cfg  →  register_default_diags  →
!!   open_stream  →  N × (ocean_dyn_step + diag%step)  →  close_stream
!!
!! Then re-opens the NetCDF file and verifies the six default variables
!! (SSH, temperature, salinity, u, v, KE) are present and that the
!! per-variable time dim equals the expected fire count under the
!! cadence.  Zero-forcing, uniform IC → no flow → kernels touch state
!! but the test is structural (variable existence + frame counts), not
!! a physics check.
!!
!! `resume_keeps_earlier_segment` runs the production engine path instead: a warm restart in the
!! same `output_dir` must leave the first segment's file alone.
module test_ocean_driver_diag
   use pic_types, only: dp
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_IO
   use rdb_grid, only: hgrid_t
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use rdb_ocean_state, only: ocean_state_t, ocean_state_enter_data, &
                              ocean_state_exit_data, ocean_state_seed_from_cfg
   use rdb_state, only: register_default_tracers
   use rdb_ocean_dyn, only: ocean_dyn_step
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
   use rdb_ocean_diag_fills, only: register_default_diags
   use rdb_ocean_diag_netcdf, only: open_stream, close_stream, diag_file_has_frames
   use rdb_io_netcdf, only: nc_check, nc_open_read, nc_close, nc_get_dim_len, &
                            nc_get_varid
   use netcdf, only: nf90_inq_varid, nf90_get_var, NF90_NOERR
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_driver_diag_tests

   integer, parameter :: NX = 6, NY = 4, NZ = 4
   real(wp), parameter :: DX = 1000.0_wp
   real(wp), parameter :: H_TOTAL = 100.0_wp
   real(wp), parameter :: DT = 100.0_wp
   integer, parameter :: N_STEPS = 8
   real(wp), parameter :: DT_OUT = 200.0_wp

contains

   subroutine collect_ocean_driver_diag_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("driver_emits_default_diag_set", test_emits_default_set), &
                  new_unittest("driver_emits_expected_frame_count", test_frame_count), &
                  new_unittest("resume_keeps_earlier_segment", test_resume_segments) &
                  ]
   end subroutine collect_ocean_driver_diag_tests

   subroutine cleanup_file(filename)
      character(len=*), intent(in) :: filename
      integer :: u
      logical :: exists
      inquire (file=filename, exist=exists)
      if (exists) then
         open (newunit=u, file=filename, status='old')
         close (u, status='delete')
      end if
   end subroutine cleanup_file

   subroutine make_cfg(cfg)
      type(config_t), intent(out) :: cfg
      cfg%sim_type = "ocean"
      cfg%nx = NX
      cfg%ny = NY
      cfg%dx = DX
      cfg%dy = DX
      cfg%nz_layers = NZ
      cfg%ocean%topo%max_depth = H_TOTAL
      cfg%initial_temperature = 15.0_wp
      cfg%initial_salinity = 35.0_wp
      cfg%ocean%diag%enabled = .true.
      cfg%ocean%diag%dt_out = DT_OUT
   end subroutine make_cfg

   subroutine run_driver_hook_sequence(cfg, filename, state, sf)
      !! Mirror of the diag-relevant init + time-loop hooks in
      !! `driver_run_ocean`.  Leaves `state` and `sf` alive for the
      !! caller's teardown so individual tests can do per-case assertions.
      type(config_t), intent(in) :: cfg
      character(len=*), intent(in) :: filename
      type(ocean_state_t), intent(inout) :: state
      type(ocean_surface_flux_t), intent(inout) :: sf

      type(hgrid_t) :: grid
      real(dp) :: t
      integer :: step

      call grid%init(NX, NY, 1, DX, DX)
      state%multilayer%nz_ml = NZ
      call state%init(grid)
      ! Fill the metrics slot (cartesian) so the PGF's idxCu/idyCv reads
      ! are non-zero — the driver does this in configure_ocean_metrics;
      ! this test bypasses the driver.
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      call ocean_state_seed_from_cfg(state, grid, cfg)
      call register_default_tracers( &
         state%multilayer%tracers(state%multilayer%idx_salinity), &
         state%multilayer%tracers(state%multilayer%idx_temperature), &
         cfg)
      call register_default_diags(state, dt_out=cfg%ocean%diag%dt_out)
      call open_stream(state%diag, filename)

      call sf%init(grid)
      call sf%set_surface_flux_const(0.0_wp, 0.0_wp)

      call ocean_state_enter_data(state)
      !$acc enter data copyin(sf)
      call sf%enter_data()

      t = 0.0_wp
      do step = 1, N_STEPS
         call ocean_dyn_step(grid, state%metrics, state%dyn, state%eos, &
                             state%coriolis_adv, state%continuity, &
                             state%pressure_force, state%hvisc, &
                             state%bdrag, state%surface_stress, &
                             state%vert_advect, state%hdiff_tracer, &
                             state%vdiff, state%vmix, &
                             state%multilayer, DT, sf=sf)
         t = t + DT
         call state%diag%step(state, DT, t)
      end do

      call sf%exit_data()
      !$acc exit data delete(sf)
      call ocean_state_exit_data(state)
      call close_stream(state%diag)
   end subroutine run_driver_hook_sequence

   subroutine test_emits_default_set(error)
      !! Run the driver hook sequence, then re-open the NetCDF and
      !! verify that every variable in the default registrar set
      !! (SSH, temperature, salinity, u, v, KE) has a varid.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ocean_state_t) :: state
      type(ocean_surface_flux_t) :: sf
      character(len=*), parameter :: FN = "test_ocean_driver_diag_set.nc"
      integer :: ncid, varid, ios
      character(len=*), parameter :: names(*) = [character(len=16) :: &
                                                 "SSH", "temperature", "salinity", &
                                                 "u", "v", "KE"]
      integer :: i

      call cleanup_file(FN)
      call make_cfg(cfg)

      checks: block
         call run_driver_hook_sequence(cfg, FN, state, sf)

         call nc_open_read(FN, ncid)
         do i = 1, size(names)
            ios = nf90_inq_varid(ncid, trim(names(i)), varid)
            call check(error, ios == NF90_NOERR, &
                       "default diag var missing from NetCDF: "//trim(names(i)))
            if (allocated(error)) exit checks
         end do
         call nc_close(ncid)
      end block checks

      call sf%destroy()
      call state%destroy()
      call cleanup_file(FN)
   end subroutine test_emits_default_set

   subroutine test_frame_count(error)
      !! Verify the per-variable time-dim length matches what the
      !! cadence dictates: with N_STEPS*DT total time and DT_OUT
      !! cadence, the time op fires `floor(N_STEPS*DT / DT_OUT)`
      !! times (MEAN flushes on cadence boundary, INSTANT on the same
      !! boundary).  Concrete: 8*100 / 200 = 4 frames per variable.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(ocean_state_t) :: state
      type(ocean_surface_flux_t) :: sf
      character(len=*), parameter :: FN = "test_ocean_driver_diag_frames.nc"
      integer :: ncid, nfires
      integer, parameter :: EXPECTED_FRAMES = (N_STEPS*int(DT))/int(DT_OUT)

      call cleanup_file(FN)
      call make_cfg(cfg)

      checks: block
         call run_driver_hook_sequence(cfg, FN, state, sf)

         call nc_open_read(FN, ncid)
         call nc_get_dim_len(ncid, "time_SSH", nfires)
         call check(error, nfires == EXPECTED_FRAMES, &
                    "time_SSH frame count should match cadence")
         if (allocated(error)) exit checks
         call nc_get_dim_len(ncid, "time_temperature", nfires)
         call check(error, nfires == EXPECTED_FRAMES, &
                    "time_temperature frame count should match cadence")
         if (allocated(error)) exit checks
         call nc_get_dim_len(ncid, "time_KE", nfires)
         call check(error, nfires == EXPECTED_FRAMES, &
                    "time_KE frame count should match cadence")
         call nc_close(ncid)
      end block checks

      call sf%destroy()
      call state%destroy()
      call cleanup_file(FN)
   end subroutine test_frame_count

   subroutine run_segment(nml, t_end, restart_file, checkpoint, ierr)
      !! One run of the driver's sequence to `t_end`. Blank `restart_file` = cold start, blank
      !! `checkpoint` = no checkpoint at the end. `t_end = 0` stops after a validate-only setup.
      character(len=*), intent(in) :: nml, restart_file, checkpoint
      real(wp), intent(in) :: t_end
      integer, intent(out) :: ierr
      type(ocean_engine_t) :: engine
      type(config_t) :: cfg
      real(dp) :: t
      integer :: step

      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr, restart_file=restart_file, t_restart=t, &
                        step_restart=step, validate_only=t_end <= 0.0_wp)
      if (ierr /= OCEAN_STATUS_OK) return
      if (t_end > 0.0_wp) then
         call engine_enter_data(engine, cfg)
         do while (t < t_end)
            call engine_step(engine, DT, t, ierr=ierr)
            call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
            call engine_step_finalize(engine, DT, t, ierr=ierr)
            t = t + DT
            step = step + 1
         end do
         if (len_trim(checkpoint) > 0) then
            call ocean_state_restart_write(engine%state, engine%grid, engine%decomp, checkpoint, &
                                           t, step, ierr=ierr)
         end if
         call engine_exit_data(engine)
      end if
      call engine_teardown(engine)
   end subroutine run_segment

   subroutine check_frame_times(error, filename, want)
      !! `time_SSH` of `filename` holds exactly the stamps `want` (s).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: filename
      real(wp), intent(in) :: want(:)
      real(wp), allocatable :: got(:)
      integer :: ncid, varid, n, ios
      logical :: exists

      inquire (file=filename, exist=exists)
      call check(error, exists, "missing file "//filename)
      if (allocated(error)) return
      call nc_open_read(filename, ncid)
      call nc_get_dim_len(ncid, "time_SSH", n)
      allocate (got(n))
      call nc_get_varid(ncid, "time_SSH", varid)
      ios = nf90_get_var(ncid, varid, got)
      call nc_close(ncid)
      call check(error, ios == NF90_NOERR .and. n == size(want), "wrong frame count in "//filename)
      if (allocated(error)) return
      call check(error, all(abs(got - want) < 1.0e-6_wp), "wrong frame times in "//filename)
   end subroutine check_frame_times

   subroutine test_resume_segments(error)
      !! Four steps, a checkpoint at step 4, then a resume in the same `output_dir`: the first file
      !! keeps its frames and the second, named after step 4, holds only the later ones. A second
      !! resume from that checkpoint is refused and changes nothing.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: NL = new_line("a")
      character(len=*), parameter :: CKPT = "test_diag_resume_ckpt.nc"
      character(len=*), parameter :: SEG1 = "test_diag_resume_rank_000000.nc"
      character(len=*), parameter :: SEG2 = "test_diag_resume_from_step00000004_rank_000000.nc"
      character(len=*), parameter :: NML = "[grid]"//NL//"nx = 6"//NL//"ny = 4"//NL//"dx = 1000.0"//NL// &
                                     "dy = 1000.0"//NL//"nghost = 2"//NL//"[time]"//NL//"dt_fixed = 100.0"//NL// &
                                     "t_end = 800.0"//NL//"[nonhydrostatic]"//NL//"nz_layers = 4"//NL// &
                                     "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
                                     "[ocean.topo]"//NL//"max_depth = 100.0"//NL//"[ocean.diag]"//NL// &
                                     'filename = "test_diag_resume"'//NL//"dt_out = 200.0"//NL// &
                                     'diags = "SSH:instant"'//NL//"[output]"//NL//'output_dir = "."'//NL
      integer :: ierr
      logical :: exists

      call comm_env_init()
      call comm_env_setup_roles(.false.)
      call cleanup_file(SEG1)
      call cleanup_file(SEG2)
      checks: block
         call run_segment(NML, 4*DT, "", CKPT, ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "first segment failed")
         if (allocated(error)) exit checks
         call run_segment(NML, 0.0_wp, CKPT, "", ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "validate-only refused a first resume")
         if (allocated(error)) exit checks
         inquire (file=SEG2, exist=exists)
         call check(error,.not. exists, "validate-only created the resumed segment's file")
         if (allocated(error)) exit checks
         ! A resume that stops before its first output leaves a file without frames: not in the way.
         call run_segment(NML, 5*DT, CKPT, "", ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "short resume failed")
         if (allocated(error)) exit checks
         inquire (file=SEG2, exist=exists)
         call check(error, exists .and. .not. diag_file_has_frames(SEG2), "short resume should leave an empty stream")
         if (allocated(error)) exit checks
         call run_segment(NML, 8*DT, CKPT, "", ierr)
         call check(error, ierr == OCEAN_STATUS_OK, "resumed segment failed")
         if (allocated(error)) exit checks
         call check_frame_times(error, SEG1, [200.0_wp, 400.0_wp])
         if (allocated(error)) exit checks
         call check_frame_times(error, SEG2, [600.0_wp, 800.0_wp])
         if (allocated(error)) exit checks

         call run_segment(NML, 8*DT, CKPT, "", ierr)
         call check(error, ierr == OCEAN_STATUS_ERR_IO, "a second resume must be refused")
         if (allocated(error)) exit checks
         call run_segment(NML, 0.0_wp, CKPT, "", ierr)
         call check(error, ierr == OCEAN_STATUS_ERR_IO, "validate-only must refuse a second resume")
         if (allocated(error)) exit checks
         call check_frame_times(error, SEG2, [600.0_wp, 800.0_wp])
      end block checks
      call cleanup_file(CKPT)
      call cleanup_file(SEG1)
      call cleanup_file(SEG2)
   end subroutine test_resume_segments

end module test_ocean_driver_diag
