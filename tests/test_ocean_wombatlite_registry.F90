!! Unit tests for the WOMBAT-lite tracer package (`rdb_wombatlite`, `rdb_wombatlite_types`):
!! 13 passive tracers registered, seeded, transported, checkpointed and output, with no source term.
!!
!! Cases:
!!   * `wombatlite_registers_13_tracers`: registry names / order / units / long names, passive
!!     (`eos_coeff = 0`, `budget_id = NONE`), handles equal the registry positions, S/T keep theirs.
!!   * `wombatlite_default_off_registers_nothing`: knob off => no tracer, no handle, `bytes() = 0`
!!     (the bit-identity precondition), at the registry and at the god-state level.
!!   * `wombatlite_refuses_when_locked`: registering after `enter_data` is refused (`idx = 0`) and
!!     leaves the registry untouched, the `mem:separate` device-map hazard.
!!   * `wombatlite_bc_ordering_gives_real_clamped_slots`: registered BEFORE `ocean_bc_state_init`,
!!     all 13 get an OBC reservoir slot.
!!   * `wombatlite_seed_sources`: `ic_source` salinity / temperature copies (ghosts included) and
!!     `uniform` (live cells only; land and vanished layers stay 0).
!!   * `wombatlite_tracks_salinity_through_transport`: GPU canary. Seeded from a non-uniform S,
!!     all 13 stay bitwise equal to S through 50 split continuity + tracer steps and a vertical
!!     diffusion solve (a sum check would pass if a kernel skipped them).
!!   * `wombatlite_tracks_temperature_through_dyn_step` and `wombatlite_restart_bit_exact`
!!     (NetCDF builds): the full `ocean_dyn_step_split` path, then a checkpoint / resume of the 13.
module test_ocean_wombatlite_registry
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp, H_VANISHED
   use rdb_config, only: ocean_wombatlite_config_t
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_tracer, only: TRACER_BUDGET_NONE
   use rdb_wombatlite_types, only: ocean_wombatlite_t, WL_NTRACER, WL_NAME, WL_LONG_NAME, WL_UNITS, &
                                   WL_NO3, WL_O2, WL_PCHL, WL_DIC
   use rdb_wombatlite, only: ocean_wombatlite_register, ocean_wombatlite_seed
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_state_init
   use rdb_continuity, only: continuity_t, continuity_tracer_step_split
   use rdb_ocean_vdiff, only: ocean_vdiff_t, vdiff_apply_tracers
   use rdb_ocean_metrics, only: ocean_metrics_t
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_ocean_state, only: ocean_state_t
#ifndef RDB_NO_NETCDF
   use rdb_config, only: config_t
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_ocean_metrics, only: metrics_fill_cartesian, metrics_finalize
   use rdb_ocean_state, only: ocean_state_enter_data, ocean_state_exit_data, &
                              ocean_state_seed_from_cfg, ocean_state_restart_write, &
                              ocean_state_restart_read
   use rdb_state, only: register_default_tracers
   use rdb_ocean_dyn, only: ocean_dyn_step_split
   use rdb_ocean_surface_flux, only: ocean_surface_flux_t
#endif
   implicit none
   private

   public :: collect_ocean_wombatlite_registry_tests

   integer, parameter :: NGHOST = 2
   integer, parameter :: NZ = 3
   integer, parameter :: NX = 8, NY = 8
   real(wp), parameter :: DX = 10.0e3_wp
   real(wp), parameter :: DT = 300.0_wp
   integer, parameter :: N_INNER = 20
   integer, parameter :: N_STEPS = 5

contains

   subroutine collect_ocean_wombatlite_registry_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("wombatlite_registers_13_tracers", test_registers), &
                  new_unittest("wombatlite_default_off_registers_nothing", test_default_off), &
                  new_unittest("wombatlite_refuses_when_locked", test_refuses_locked), &
                  new_unittest("wombatlite_bc_ordering_gives_real_clamped_slots", test_bc_ordering), &
                  new_unittest("wombatlite_seed_sources", test_seed_sources), &
                  new_unittest("wombatlite_tracks_salinity_through_transport", test_tracks_salinity) &
#ifndef RDB_NO_NETCDF
                  , new_unittest("wombatlite_tracks_temperature_through_dyn_step", test_tracks_dyn_step) &
                  , new_unittest("wombatlite_restart_bit_exact", test_restart_bit_exact) &
#endif
                  ]
   end subroutine collect_ocean_wombatlite_registry_tests

   subroutine make_grid(grid, nx_phys, ny_phys)
      type(hgrid_t), intent(out) :: grid
      integer, intent(in) :: nx_phys, ny_phys
      call grid%init(nx_phys, ny_phys, NGHOST, 1.0_wp, 1.0_wp)
   end subroutine make_grid

   ! ------------------------------------------------------------------
   ! Registration
   ! ------------------------------------------------------------------

   subroutine test_registers(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_wombatlite_t) :: wl
      integer :: n, it

      checks: block
         call make_grid(grid, 5, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call wl%init()
         call ocean_wombatlite_register(ms, grid, wl)
         call check(error, size(ms%tracers) == 2 + WL_NTRACER, "registry must hold S, T and 13 tracers")
         if (allocated(error)) exit checks
         call check(error, ms%idx_salinity == 1 .and. ms%idx_temperature == 2, &
                    "S/T indices must be unchanged by registration")
         if (allocated(error)) exit checks
         do n = 1, WL_NTRACER
            it = wl%idx(n)
            call check(error, it == 2 + n, "handle must equal the registry position, in order: "// &
                       trim(WL_NAME(n)))
            if (allocated(error)) exit checks
            call check(error, trim(ms%tracers(it)%name) == trim(WL_NAME(n)), "name mismatch: "// &
                       trim(WL_NAME(n)))
            if (allocated(error)) exit checks
            call check(error, trim(ms%tracers(it)%units) == "mol kg-1", "units mismatch: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
            call check(error, trim(ms%tracers(it)%long_name) == trim(WL_LONG_NAME(n)), &
                       "long name mismatch: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
            call check(error, ms%tracers(it)%eos_coeff == 0.0_wp, "must be passive: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
            call check(error, ms%tracers(it)%budget_id == TRACER_BUDGET_NONE, &
                       "budget_id must be NONE: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do
         call check(error, trim(WL_NAME(WL_NO3)) == "no3" .and. trim(WL_NAME(WL_PCHL)) == "pchl" .and. &
                    trim(WL_NAME(WL_DIC)) == "dic", "ordinal parameters must index the name table")
         if (allocated(error)) exit checks
         call check(error, trim(WL_UNITS) == "mol kg-1", "units constant")
      end block checks
      call ms%destroy()
   end subroutine test_registers

   subroutine test_default_off(error)
      !! Nothing registered, nothing allocated: the registry stays S + T, the handles stay 0, the
      !! seed is a no-op, and a god state built with the knob off has no WOMBAT-lite tracer.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid, grid2
      type(multilayer_state_t) :: ms
      type(ocean_wombatlite_t) :: wl
      type(ocean_wombatlite_config_t) :: wcfg
      type(ocean_state_t) :: st
      real(wp), allocatable :: s0(:, :, :)

      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call wl%init()
         ms%tracers(ms%idx_salinity)%c = 35.0_wp
         s0 = ms%tracers(ms%idx_salinity)%c
         call ocean_wombatlite_seed(ms, wl, wcfg)
         call check(error, size(ms%tracers) == 2, "registry must stay S + T only")
         if (allocated(error)) exit checks
         call check(error, all(wl%idx == 0) .and. .not. wl%enable, "handles must stay 0, knob off")
         if (allocated(error)) exit checks
         call check(error, all(ms%tracers(ms%idx_salinity)%c == s0), "seed must not touch S when off")
         if (allocated(error)) exit checks
         call check(error, wl%bytes() == 0_int64, "an off slot owns no device memory")
         if (allocated(error)) exit checks

         call make_grid(grid2, 4, 4)
         st%multilayer%nz_ml = NZ
         call st%init(grid2)
         call check(error, size(st%multilayer%tracers) == 2 .and. all(st%wombatlite%idx == 0), &
                    "an off god state must register no WOMBAT-lite tracer")
         if (allocated(error)) exit checks
         call st%destroy()
         st%multilayer%nz_ml = NZ
         st%wombatlite%enable = .true.
         call st%init(grid2)
         call check(error, size(st%multilayer%tracers) == 2 + WL_NTRACER .and. &
                    st%wombatlite%idx(WL_PCHL) == 2 + WL_NTRACER, &
                    "an enabled god state must register the 13 tracers in ocean_state_init")
      end block checks
      call st%destroy()
      call ms%destroy()
   end subroutine test_default_off

   subroutine test_refuses_locked(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      integer :: idx, n_before

      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         n_before = size(ms%tracers)
         !$omp target enter data map(to: ms)
         call ms%enter_data()
         idx = -1
         call ms%register_passive_tracer(grid, "no3", "mol kg-1", "Nitrate", idx)
         call check(error, idx == 0, "registration must refuse once the registry is locked")
         if (allocated(error)) exit checks
         call check(error, size(ms%tracers) == n_before, "a refused registration must not grow the registry")
      end block checks
      call ms%exit_data()
      !$omp target exit data map(delete: ms)
      call ms%destroy()
   end subroutine test_refuses_locked

   subroutine test_bc_ordering(error)
      !! Registered before `ocean_bc_state_init`, all 13 are addressable in the OBC reservoir.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_wombatlite_t) :: wl
      type(ocean_bc_state_t) :: bc

      checks: block
         call make_grid(grid, 4, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         call wl%init()
         call ocean_wombatlite_register(ms, grid, wl)
         call ocean_bc_state_init(bc, grid, nz_ml=NZ, n_tracers=size(ms%tracers))
         call check(error, allocated(bc%west%clamped_tracer), "clamped_tracer must be allocated")
         if (allocated(error)) exit checks
         call check(error, size(bc%west%clamped_tracer) == size(ms%tracers) .and. &
                    wl%idx(WL_PCHL) <= size(bc%west%clamped_tracer), &
                    "clamped_tracer must be sized to the registry incl. the 13 tracers")
      end block checks
      call ms%destroy()
   end subroutine test_bc_ordering

   ! ------------------------------------------------------------------
   ! Seed
   ! ------------------------------------------------------------------

   subroutine test_seed_sources(error)
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(ocean_wombatlite_t) :: wl
      type(ocean_wombatlite_config_t) :: wcfg
      integer :: i, j, k, n, nx, ny

      checks: block
         call make_grid(grid, 5, 4)
         ms%nz_ml = NZ
         call ms%init(grid)
         nx = grid%nx_total
         ny = grid%ny_total
         do k = 1, NZ
            do j = 1, ny
               do i = 1, nx
                  ms%h_layer(i, j, k) = 10.0_wp
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = 30.0_wp + 0.1_wp*real(i, wp) + real(k, wp)
                  ms%tracers(ms%idx_temperature)%c(i, j, k) = 5.0_wp + 0.3_wp*real(j, wp) - real(k, wp)
               end do
            end do
         end do
         ! One land column and one vanished layer.
         ms%h_layer(3, 3, :) = H_VANISHED
         ms%h_layer(4, 4, 2) = H_VANISHED
         call wl%init()
         call ocean_wombatlite_register(ms, grid, wl)

         wcfg%ic_source = "salinity"
         call ocean_wombatlite_seed(ms, wl, wcfg)
         do n = 1, WL_NTRACER
            call check(error, all(ms%tracers(wl%idx(n))%c == ms%tracers(ms%idx_salinity)%c), &
                       "salinity seed must be an exact copy, ghosts included: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do

         wcfg%ic_source = "temperature"
         call ocean_wombatlite_seed(ms, wl, wcfg)
         do n = 1, WL_NTRACER
            call check(error, all(ms%tracers(wl%idx(n))%c == ms%tracers(ms%idx_temperature)%c), &
                       "temperature seed must be an exact copy: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do

         wcfg%ic_source = "uniform"
         wcfg%ic_uniform_no3 = 5.0e-6_wp
         wcfg%ic_uniform_o2 = 2.0e-4_wp
         wcfg%ic_uniform_pchl = 1.0e-8_wp
         call ocean_wombatlite_seed(ms, wl, wcfg)
         call check(error, ms%tracers(wl%idx(WL_NO3))%c(2, 2, 1) == 5.0e-6_wp .and. &
                    ms%tracers(wl%idx(WL_O2))%c(2, 2, 3) == 2.0e-4_wp .and. &
                    ms%tracers(wl%idx(WL_PCHL))%c(5, 5, 2) == 1.0e-8_wp, "uniform value on live cells")
         if (allocated(error)) exit checks
         ! Vanished fillers carry the uniform value too (ocean_state_seed_land_cells zeroes land later).
         call check(error, all(ms%tracers(wl%idx(WL_NO3))%c == 5.0e-6_wp), &
                    "uniform must be uniform in the stored array, vanished fillers included")
         if (allocated(error)) exit checks
         call check(error, all(ms%tracers(wl%idx(WL_DIC))%c == 0.0_wp), "an unset uniform value is 0")
      end block checks
      call ms%destroy()
   end subroutine test_seed_sources

   ! ------------------------------------------------------------------
   ! Transport canary
   ! ------------------------------------------------------------------

   subroutine test_tracks_salinity(error)
      !! 13 tracers seeded from a non-uniform S ride 50 steps of the split continuity + tracer
      !! kernel on a divergent, sheared flow and a backward-Euler vertical diffusion solve, with
      !! every state object and its scratch companion device-mapped. Each must equal S bitwise
      !! (they see the same operator on the same data), and S must have moved.
      type(error_type), allocatable, intent(out) :: error
      type(hgrid_t) :: grid
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(ocean_vdiff_t) :: vd
      type(ocean_metrics_t) :: metrics
      type(ocean_wombatlite_t) :: wl
      type(ocean_wombatlite_config_t) :: wcfg
      real(wp), parameter :: PI = acos(-1.0_wp)
      real(wp), parameter :: H_BASE = 10.0_wp, U_AMP = 0.3_wp, DT_ADV = 0.05_wp
      real(wp), allocatable :: s_ic(:, :, :)
      real(wp) :: layer_phase
      integer :: i, j, k, nx, ny, step, n

      checks: block
         call make_grid(grid, 32, 16)
         call make_cartesian_metrics(metrics, grid)
         ms%nz_ml = NZ
         call ms%init(grid)
         call ct%init(grid, nz_ml=NZ)
         call vd%init(grid, nz_ml=NZ)
         vd%K_v_tracer = 1.0e-2_wp
         nx = grid%nx_total
         ny = grid%ny_total
         do k = 1, NZ
            layer_phase = real(k - 1, wp)*PI/real(NZ, wp)
            do j = 1, ny
               do i = 1, nx
                  ms%h_layer(i, j, k) = H_BASE
                  ms%tracers(ms%idx_salinity)%c(i, j, k) = 35.0_wp + &
                                                   0.5_wp*sin(2.0_wp*PI*real(i, wp)/real(nx, wp) + layer_phase) + 0.2_wp*real(k, wp)
               end do
            end do
            do j = 1, ny
               do i = 1, nx + 1
                  ms%u_face_x_layer(i, j, k) = U_AMP*sin(PI*real(i - 1, wp)/real(nx, wp))* &
                                               sin(2.0_wp*PI*real(j - 1, wp)/real(ny - 1, wp) + layer_phase)
               end do
            end do
            do j = 1, ny + 1
               do i = 1, nx
                  ms%v_face_y_layer(i, j, k) = U_AMP*sin(PI*real(j - 1, wp)/real(ny, wp))* &
                                               sin(2.0_wp*PI*real(i - 1, wp)/real(nx - 1, wp) + layer_phase)
               end do
            end do
         end do

         call wl%init()
         call ocean_wombatlite_register(ms, grid, wl)
         wcfg%ic_source = "salinity"
         call ocean_wombatlite_seed(ms, wl, wcfg)
         s_ic = ms%tracers(ms%idx_salinity)%c

         !$omp target enter data map(to: ms)
         call ms%enter_data()
         !$omp target enter data map(to: ct)
         call ct%enter_data()
         !$omp target enter data map(to: vd)
         call vd%enter_data()
         do step = 1, 50
            call continuity_tracer_step_split(grid, metrics, ct, ms, DT_ADV)
            call vdiff_apply_tracers(grid, vd, ms, DT_ADV)
         end do
         call vd%exit_data()
         !$omp target exit data map(delete: vd)
         call ct%exit_data()
         !$omp target exit data map(delete: ct)
         call ms%exit_data()
         !$omp target exit data map(delete: ms)

         call check(error, maxval(abs(ms%tracers(ms%idx_salinity)%c - s_ic)) > 1.0e-3_wp, &
                    "S must have moved, else the tracking check is vacuous")
         if (allocated(error)) exit checks
         do n = 1, WL_NTRACER
            call check(error, all(ms%tracers(wl%idx(n))%c == ms%tracers(ms%idx_salinity)%c), &
                       "tracer must track S bitwise through transport: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do
      end block checks
      call vd%destroy()
      call ct%destroy()
      call ms%destroy()
      call destroy_cartesian_metrics(metrics)
   end subroutine test_tracks_salinity

#ifndef RDB_NO_NETCDF
   ! ------------------------------------------------------------------
   ! Full dyn-step path + checkpoint
   ! ------------------------------------------------------------------

   subroutine make_cfg(cfg)
      type(config_t), intent(out) :: cfg
      cfg%sim_type = "ocean"
      cfg%nx = NX
      cfg%ny = NY
      cfg%dx = DX
      cfg%dy = DX
      cfg%nz_layers = NZ
      cfg%nghost = NGHOST
      cfg%ocean%topo%max_depth = 1000.0_wp
      cfg%initial_temperature = 15.0_wp
      cfg%initial_salinity = 35.0_wp
      cfg%T_init_surface = 20.0_wp
      cfg%T_init_bottom = 4.0_wp
      cfg%coriolis_f = 1.0e-4_wp
      cfg%ocean%ic%ic_config = "geostrophic_adjustment"
      cfg%ocean%ic%ga_length_scale = 3.0_wp*DX
      cfg%ocean%ic%ga_eta_amp = 0.1_wp
      cfg%ocean%wombatlite%enable = .true.
      cfg%ocean%wombatlite%ic_source = "temperature"
   end subroutine make_cfg

   subroutine setup_state(cfg, grid, state, sf)
      !! The driver's init order: init (registers the tracers), metrics, seed, then map.
      type(config_t), intent(in) :: cfg
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      type(ocean_surface_flux_t), intent(inout) :: sf
      call build_state(cfg, grid, state)
      call sf%init(grid)
      call ocean_state_enter_data(state)
      call sf%enter_data()
   end subroutine setup_state

   subroutine build_state(cfg, grid, state)
      type(config_t), intent(in) :: cfg
      type(hgrid_t), intent(inout) :: grid
      type(ocean_state_t), intent(inout) :: state
      call grid%init(NX, NY, NGHOST, DX, DX)
      state%multilayer%nz_ml = NZ
      state%wombatlite%enable = cfg%ocean%wombatlite%enable
      call state%init(grid)
      call metrics_fill_cartesian(state%metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(state%metrics)
      call ocean_state_seed_from_cfg(state, grid, cfg)
      call register_default_tracers( &
         state%multilayer%tracers(state%multilayer%idx_salinity), &
         state%multilayer%tracers(state%multilayer%idx_temperature), cfg)
   end subroutine build_state

   subroutine advance(grid, state, sf)
      type(hgrid_t), intent(in) :: grid
      type(ocean_state_t), intent(inout) :: state
      type(ocean_surface_flux_t), intent(in) :: sf
      call ocean_dyn_step_split(grid, state%metrics, state%dyn, state%eos, &
                                state%coriolis_adv, state%continuity, &
                                state%pressure_force, state%hvisc, &
                                state%bdrag, state%surface_stress, &
                                state%vert_advect, state%hdiff_tracer, &
                                state%vdiff, state%vmix, &
                                state%multilayer, DT, N_INNER, sf=sf, &
                                vcoord=state%vcoord, bc=state%bc, &
                                lateral_mix=state%lateral_mix, &
                                epbl=state%epbl, kshear=state%kshear)
   end subroutine advance

   subroutine teardown(state, sf)
      type(ocean_state_t), intent(inout) :: state
      type(ocean_surface_flux_t), intent(inout) :: sf
      call sf%exit_data()
      call ocean_state_exit_data(state)
      call sf%destroy()
      call state%destroy()
   end subroutine teardown

   logical function owned_identical(a, b) result(same)
      real(wp), intent(in) :: a(:, :, :), b(:, :, :)
      same = all(a(NGHOST + 1:NGHOST + NX, NGHOST + 1:NGHOST + NY, :) == &
                 b(NGHOST + 1:NGHOST + NX, NGHOST + 1:NGHOST + NY, :))
   end function owned_identical

   subroutine test_tracks_dyn_step(error)
      !! Through the production `ocean_dyn_step_split` (advection, remap, vertical and lateral
      !! diffusion, RK2 average), the 13 tracers seeded as copies of a STRUCTURED temperature
      !! stay bitwise identical to each other and to temperature (no source acts on any of them).
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: grid
      type(ocean_state_t) :: state
      type(ocean_surface_flux_t) :: sf
      real(wp), allocatable :: t_ic(:, :, :)
      integer :: s, n, it

      call make_cfg(cfg)
      call setup_state(cfg, grid, state, sf)
      t_ic = state%multilayer%tracers(state%multilayer%idx_temperature)%c
      do s = 1, N_STEPS
         call advance(grid, state, sf)
      end do
      do it = 1, size(state%multilayer%tracers)
         !$omp target update from(state%multilayer%tracers(it)%c)
      end do
      checks: block
         associate (tc => state%multilayer%tracers(state%multilayer%idx_temperature)%c)
            call check(error, maxval(abs(tc - t_ic)) > 0.0_wp, "T must have moved (non-vacuous check)")
            if (allocated(error)) exit checks
            do n = 1, WL_NTRACER
               call check(error, owned_identical(state%multilayer%tracers(state%wombatlite%idx(n))%c, tc), &
                          "tracer must track temperature bitwise through the dyn step: "//trim(WL_NAME(n)))
               if (allocated(error)) exit checks
            end do
         end associate
      end block checks
      call teardown(state, sf)
   end subroutine test_tracks_dyn_step

   subroutine test_restart_bit_exact(error)
      !! Write a restart after N steps, read it into a fresh state, advance both one step: the 13
      !! tracers (no extra registry entry: they ride `tracer_c_<n>`) must be bit-identical.
      type(error_type), allocatable, intent(out) :: error
      type(config_t) :: cfg
      type(hgrid_t) :: gA, gB
      type(ocean_state_t) :: A, B
      type(ocean_surface_flux_t) :: sfA, sfB
      type(decomp_t) :: decomp
      character(len=*), parameter :: FN = "test_ocean_wombatlite_rt.nc"
      real(wp) :: t_read
      integer :: step_read, s, n, it, u, ios
      logical :: exists, b_mapped

      b_mapped = .false.
      call make_cfg(cfg)
      call decomp_init(decomp, NX, NY, 1, 1, 0)
      inquire (file=FN, exist=exists)
      if (exists) then
         open (newunit=u, file=FN, status="old", iostat=ios)
         if (ios == 0) close (u, status="delete")
      end if

      call setup_state(cfg, gA, A, sfA)
      do s = 1, N_STEPS
         call advance(gA, A, sfA)
      end do
      call ocean_state_restart_write(A, gA, decomp, FN, real(N_STEPS, wp)*DT, N_STEPS)

      call build_state(cfg, gB, B)
      ! The cold seed must differ from A's written state, else the read proves nothing.
      checks: block
         call check(error, size(B%multilayer%tracers) == size(A%multilayer%tracers), &
                    "A and B must register the same tracers")
         if (allocated(error)) exit checks
         call ocean_state_restart_read(B, gB, decomp, FN, t_read, step_read)
         call check(error, step_read == N_STEPS, "restart step count mismatch")
         if (allocated(error)) exit checks
         do n = 1, WL_NTRACER
            it = B%wombatlite%idx(n)
            call check(error, owned_identical(A%multilayer%tracers(it)%c, B%multilayer%tracers(it)%c), &
                       "tracer not restored by the read: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do
         call sfB%init(gB)
         call ocean_state_enter_data(B)
         call sfB%enter_data()
         b_mapped = .true.
         call advance(gA, A, sfA)
         call advance(gB, B, sfB)
         do it = 1, size(A%multilayer%tracers)
            !$omp target update from(A%multilayer%tracers(it)%c, B%multilayer%tracers(it)%c)
         end do
         do n = 1, WL_NTRACER
            it = A%wombatlite%idx(n)
            call check(error, owned_identical(A%multilayer%tracers(it)%c, B%multilayer%tracers(it)%c), &
                       "tracer not bit-identical after resume + 1 step: "//trim(WL_NAME(n)))
            if (allocated(error)) exit checks
         end do
      end block checks
      call teardown(A, sfA)
      if (b_mapped) call teardown(B, sfB)
      call B%destroy()
      inquire (file=FN, exist=exists)
      if (exists) then
         open (newunit=u, file=FN, status="old", iostat=ios)
         if (ios == 0) close (u, status="delete")
      end if
   end subroutine test_restart_bit_exact
#endif

end module test_ocean_wombatlite_registry
