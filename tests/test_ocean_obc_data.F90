!! The ocean of a larger model at the open edges (`[ocean.obc_data]`, `rdb_ocean_obc`).
!!
!! Cases:
!!   * `layer_means`     a linear profile is exact on every layer, any profile keeps its integral, a vanished layer
!!                       takes the value at its depth, land is 0, ghost cells wrap or repeat the last cell.
!!   * `refusals`        every configure-time refusal, and an accepted input.
!!   * `at_rest`         a resting stratified ocean with files that hold its own state stays at rest.
!!   * `sea_level`       the domain fills to the sea level of the files, `ssh_offset` included.
!!   * `through_flow`    a current with a shear enters and leaves; on the edge that flows in the layers are the
!!                       file's, the inflow has the temperature of the file.
!!   * `four_edges`      the same inflow through each edge gives the mirrored state.
!!   * `orlanski`        with the radiation scheme the layers relax to the file at `nudge_tau_in`.
!!   * `constants`       a file of the constants of `[ocean.bc]` gives the run without a file.
!!   * `in_time`         values that vary along the edge, with depth and in time are read at their dates.
!!   * `restart`         a checkpoint resumes bit for bit.
!!   * `file_refusals`   files that cannot be meant are refused, values that are no ocean state are counted.
module test_ocean_obc_data
   use, intrinsic :: iso_fortran_env, only: int64
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use netcdf, only: nf90_create, nf90_def_dim, nf90_def_var, nf90_enddef, nf90_put_var, nf90_close, nf90_clobber, &
                     nf90_double, nf90_noerr, nf90_put_att
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, engine_step, engine_step_ice, &
                               engine_step_finalize, engine_exit_data, engine_teardown
   use rdb_ocean_state, only: ocean_state_restart_write, ocean_state_build_restart_registry
   use rdb_ocean_restart, only: restart_registry_t
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_ocean_obc, only: ocean_obc_profile_impl, ocean_obc_build
   implicit none
   private

   public :: collect_ocean_obc_data_tests

   character(len=1), parameter :: NL = new_line("a")
   character(len=*), parameter :: F_RST = "test_ocean_obc_data_rt.nc"
   character(len=*), parameter :: EDGE(4) = [character(len=5) :: "west", "east", "south", "north"]
   character(len=*), parameter :: F(4) = [character(len=28) :: "test_ocean_obc_data_w.nc", "test_ocean_obc_data_e.nc", &
                                                                             "test_ocean_obc_data_s.nc", "test_ocean_obc_data_n.nc"]
   real(wp), parameter :: DT = 600.0_wp
   real(wp), parameter :: H = 100.0_wp
      !! Depth of the basin [m].
   integer, parameter :: NZ = 4
   real(wp), parameter :: Z(5) = [0.0_wp, 10.0_wp, 40.0_wp, 90.0_wp, 200.0_wp]
      !! Levels of the files.
   logical :: comm_inited = .false.

   type :: field_t
      character(len=64) :: tag = ""
      real(wp), allocatable :: a(:, :, :)
   end type field_t

   type :: case_t
      !! One input: a flat stratified basin at rest, 1 K warmer at the top than at the bottom.
      integer :: nx = 16, ny = 16
      character(len=8) :: bc(4) = "wall"
      character(len=:), allocatable :: data, more
         !! The lines of `[ocean.obc_data]` and of `[ocean.bc]`.
      character(len=:), allocatable :: tables
         !! Further tables.
      real(wp) :: t_end = 86400.0_wp
      real(wp) :: f0 = 0.0_wp
      character(len=:), allocatable :: start_date
   end type case_t

   type :: water_t
      !! What a file holds: `t0 + tz*depth`, `s0`, `u0 + uz*(depth - H/2)`, `eta`.
      real(wp) :: t0 = 5.0_wp, tz = 0.0_wp, s0 = 35.0_wp, u0 = 0.0_wp, uz = 0.0_wp, eta = 0.0_wp
      logical :: varying = .false.
         !! Add a pattern along the edge and in time.
   end type water_t

contains

   pure function new_case() result(c)
      !! A `case_t` with its defaults. The empty constructor `case_t()` would not do: nvfortran 26.9
      !! refuses it for a type with deferred-length components (F-0155), and does not reset the
      !! default-initialised array `bc`, so an edge an earlier case opened would stay open.
      type(case_t) :: c
   end function new_case

   subroutine collect_ocean_obc_data_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("layer_means", test_layers), &
                  new_unittest("refusals", test_refusals), &
                  new_unittest("at_rest", test_rest), &
                  new_unittest("sea_level", test_level), &
                  new_unittest("through_flow", test_flow), &
                  new_unittest("four_edges", test_edges), &
                  new_unittest("orlanski", test_orlanski), &
                  new_unittest("constants", test_constants), &
                  new_unittest("in_time", test_time), &
                  new_unittest("restart", test_restart), &
                  new_unittest("file_refusals", test_file_refusals) &
                  ]
   end subroutine collect_ocean_obc_data_tests

   function num(x) result(s)
      real(wp), intent(in) :: x
      character(len=:), allocatable :: s
      character(len=32) :: b
      write (b, "(es24.16)") x
      s = trim(adjustl(b))
   end function num

   function inum(k) result(s)
      integer, intent(in) :: k
      character(len=:), allocatable :: s
      character(len=16) :: b
      write (b, "(i0)") k
      s = trim(b)
   end function inum

   function nml_of(c) result(nml)
      type(case_t), intent(in) :: c
      character(len=:), allocatable :: nml
      integer :: k

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL//"[time]"//NL//"t_end = "//num(c%t_end)//NL//"dt_fixed = 600.0"//NL
      if (allocated(c%start_date)) nml = nml//'start_date = "'//c%start_date//'"'//NL
      nml = nml//"[nonhydrostatic]"//NL//"nz_layers = "//inum(NZ)//NL// &
            "[tracer]"//NL//"initial_temperature = 5.0"//NL//"initial_salinity = 35.0"//NL// &
            "T_init_surface = 5.375"//NL//"T_init_bottom = 4.625"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL//"[ocean.diag]"//NL//"enabled = false"//NL// &
            "[ocean.data]"//NL//"max_fields = 20"//NL// &
            "[grid]"//NL//"nx = "//inum(c%nx)//NL//"ny = "//inum(c%ny)//NL//"nghost = 3"//NL// &
            "dx = 10000.0"//NL//"dy = 10000.0"//NL//"[physics]"//NL//"coriolis_f = "//num(c%f0)//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL//'topo_config = "flat"'//NL//"max_depth = "//num(H)//NL// &
            "[output]"//NL//"output_to_file = false"//NL//"[ocean.bc]"//NL
      do k = 1, 4
         nml = nml//trim(EDGE(k))//' = "'//trim(c%bc(k))//'"'//NL
      end do
      if (allocated(c%more)) nml = nml//c%more
      if (allocated(c%data)) nml = nml//"[ocean.obc_data]"//NL//c%data
      if (allocated(c%tables)) nml = nml//c%tables
   end function nml_of

   function file_of(k) result(s)
      !! The line of `[ocean.obc_data]` that reads edge `k`.
      integer, intent(in) :: k
      character(len=:), allocatable :: s
      s = trim(EDGE(k))//'_file = "'//trim(F(k))//'"'//NL
   end function file_of

   subroutine make_engine(engine, cfg, nml, ok, restart_file, t0)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      character(len=*), intent(in), optional :: restart_file
      real(wp), intent(out), optional :: t0
      integer :: ierr, step0

      ok = .false.
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      if (present(restart_file)) then
         call engine_setup(engine, cfg, ierr, restart_file=restart_file, t_restart=t0, step_restart=step0)
      else
         call engine_setup(engine, cfg, ierr)
      end if
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_enter_data(engine, cfg)
      ok = .true.
   end subroutine make_engine

   subroutine finish_engine(engine)
      type(ocean_engine_t), intent(inout) :: engine
      call engine_exit_data(engine)
      call engine_teardown(engine)
   end subroutine finish_engine

   subroutine advance(engine, cfg, t, nsteps, ok)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      real(wp), intent(inout) :: t
      integer, intent(in) :: nsteps
      logical, intent(out) :: ok
      integer :: n, ierr

      ok = .false.
      do n = 1, nsteps
         call engine_step(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         call engine_step_finalize(engine, DT, t, ierr=ierr)
         if (ierr /= OCEAN_STATUS_OK) return
         t = t + DT
      end do
      ok = .true.
   end subroutine advance

   subroutine run_case(error, engine, c, nsteps)
      !! Set up, step and pull the ocean to the host.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(inout), target :: engine
      type(case_t), intent(in) :: c
      integer, intent(in) :: nsteps
      type(config_t) :: cfg
      real(wp) :: t
      logical :: ok
      integer :: it

      call make_engine(engine, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(engine, cfg, t, nsteps, ok)
      call check(error, ok, "steps")
      if (allocated(error)) return
      associate (ms => engine%state%multilayer, bw => engine%state%dyn%bt_work)
         !$omp target update from(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, bw%bt_ubt_end, bw%bt_vbt_end)
         do it = 1, size(ms%tracers)
            !$omp target update from(ms%tracers(it)%c)
         end do
      end associate
   end subroutine run_case

   pure real(wp) function pattern(l, m) result(p)
      !! The part of a varying file that depends on the cell and the record.
      integer, intent(in) :: l, m
      p = 0.01_wp*real(modulo(5*l + 3*m, 7), wp)
   end function pattern

   subroutine write_edge(k, n, w, time, units, levels)
      !! The file of edge `k` with `n` cells.
      integer, intent(in) :: k, n
      type(water_t), intent(in) :: w
      real(wp), intent(in) :: time(:)
      character(len=*), intent(in) :: units
      real(wp), intent(in), optional :: levels(:)
      real(wp), allocatable :: g(:, :, :, :), zl(:)
      real(wp) :: p
      integer :: nc, d(4), v(6), e, l, m, s, n1, n2, i

      zl = Z
      if (present(levels)) zl = levels
      n1 = merge(1, n, k <= 2)
      n2 = merge(n, 1, k <= 2)
      allocate (g(n, size(zl), size(time), 4))
      do m = 1, size(time)
         do s = 1, size(zl)
            do l = 1, n
               p = merge(pattern(l, m), 0.0_wp, w%varying)
               g(l, s, m, 1) = w%t0 + w%tz*zl(s) + 10.0_wp*p
               g(l, s, m, 2) = w%s0 + p
               g(l, s, m, 3) = w%u0 + w%uz*(zl(s) - 0.5_wp*H) + p
               g(l, s, m, 4) = w%eta + p
            end do
         end do
      end do
      e = nf90_create(trim(F(k)), nf90_clobber, nc)
      if (e /= nf90_noerr) error stop "test_ocean_obc_data: cannot create an edge file"
      e = nf90_def_dim(nc, "x", n1, d(1))
      e = nf90_def_dim(nc, "y", n2, d(2))
      e = nf90_def_dim(nc, "depth", size(zl), d(3))
      e = nf90_def_dim(nc, "time", size(time), d(4))
      e = nf90_def_var(nc, "time", nf90_double, [d(4)], v(1))
      e = nf90_put_att(nc, v(1), "units", units)
      e = nf90_def_var(nc, "depth", nf90_double, [d(3)], v(2))
      e = nf90_def_var(nc, "temp", nf90_double, d, v(3))
      e = nf90_def_var(nc, "salt", nf90_double, d, v(4))
      e = nf90_def_var(nc, merge("u", "v", k <= 2), nf90_double, d, v(5))
      e = nf90_def_var(nc, "ssh", nf90_double, [d(1), d(2), d(4)], v(6))
      e = nf90_enddef(nc)
      e = nf90_put_var(nc, v(1), time)
      e = nf90_put_var(nc, v(2), zl)
      do i = 1, 3
         e = nf90_put_var(nc, v(2 + i), reshape(g(:, :, :, i), [n1, n2, size(zl), size(time)]))
         if (e /= nf90_noerr) error stop "test_ocean_obc_data: cannot write an edge file"
      end do
      e = nf90_put_var(nc, v(6), reshape(g(:, 1, :, 4), [n1, n2, size(time)]))
      if (e /= nf90_noerr) error stop "test_ocean_obc_data: cannot write an edge file"
      e = nf90_close(nc)
   end subroutine write_edge

   ! ------------------------------------------------------------------
   ! the kernel
   ! ------------------------------------------------------------------

   subroutine test_layers(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: N = 6, NG = 2, NL_ = N + 2*NG, NZS = 5, NK = 5
      real(wp) :: h3(1, NL_, NK), bed(1, NL_), wet(1, NL_), prof(N, NZS), lay(NL_, NK, 2)
      real(wp) :: bot, mid, total, exact, a, b
      integer :: j, k, s
      logical :: ok

      wet = 1.0_wp
      wet(1, 5) = 0.0_wp
      do j = 1, NL_
         bed(1, j) = 30.0_wp + 20.0_wp*real(j, wp)
         h3(1, j, :) = bed(1, j)*[0.4_wp, 0.0_wp, 0.35_wp, 0.15_wp, 0.1_wp] + 0.05_wp     ! 0.25 m of sea level
      end do
      h3(1, :, 2) = 0.0_wp
      do s = 1, NZS
         prof(:, s) = [(real(j, wp), j=1, N)] - 0.02_wp*Z(s)
      end do
      lay = -7.0_wp
      !$omp target data map(to: h3, bed, wet, prof, Z) map(tofrom: lay)
      call ocean_obc_profile_impl(.true., N, NZS, NL_, -NG, .false., 1, 1, NL_, NK, 2, 2, Z, h3, bed, wet, prof, lay)
      !$omp end target data
      ok = .true.
      do j = 1, NL_
         if (j == 5) cycle
         bot = bed(1, j)
         do k = 1, NK
            mid = bot - 0.5_wp*h3(1, j, k)
            exact = real(max(1, min(N, j - NG)), wp) - 0.02_wp*mid
            if (k == NK) then      ! the layer that reaches above the first level, constant there
               a = bot
               b = h3(1, j, k) - bot
               exact = real(max(1, min(N, j - NG)), wp) - 0.02_wp*(0.5_wp*a*a)/(a + b)
            end if
            if (bot <= Z(NZS)) ok = ok .and. abs(lay(j, k, 2) - exact) < 1.0e-12_wp
            bot = bot - h3(1, j, k)
         end do
      end do
      call check(error, ok, "a linear profile is exact on every layer, thick or vanished")
      if (allocated(error)) return
      call check(error, all(lay(5, :, 2) == 0.0_wp) .and. all(lay(:, :, 1) == -7.0_wp), "land is 0, other slots are kept")
      if (allocated(error)) return

      ! a profile with a jump: the integral over the column, and the ghosts of a periodic axis
      prof(:, 1:2) = 4.0_wp
      prof(:, 3:) = 1.0_wp
      do j = 1, N
         prof(j, :) = prof(j, :) + real(j, wp)
      end do
      !$omp target data map(to: h3, bed, wet, prof, Z) map(tofrom: lay)
      call ocean_obc_profile_impl(.true., N, NZS, NL_, -NG, .true., 1, 1, NL_, NK, 2, 1, Z, h3, bed, wet, prof, lay)
      !$omp end target data
      ok = .true.
      do j = 1, NL_
         if (j == 5) cycle
         total = sum(lay(j, :, 1)*h3(1, j, :))
         exact = real(modulo(j - NG - 1, N) + 1, wp)*sum(h3(1, j, :)) + &
                 4.0_wp*(10.0_wp + sum(h3(1, j, :)) - bed(1, j)) + 2.5_wp*30.0_wp + (bed(1, j) - 40.0_wp)
         ok = ok .and. abs(total - exact) < 1.0e-9_wp
      end do
      call check(error, ok, "the layers hold the integral of the profile")
   end subroutine test_layers

   ! ------------------------------------------------------------------
   ! configuration
   ! ------------------------------------------------------------------

   subroutine expect(error, c, accepted, what)
      type(error_type), allocatable, intent(out) :: error
      type(case_t), intent(in) :: c
      logical, intent(in) :: accepted
      character(len=*), intent(in) :: what
      type(config_t) :: cfg
      integer :: ierr

      call read_config_from_toml_string(nml_of(c), cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      call check(error, (ierr == OCEAN_STATUS_OK) .eqv. accepted, what)
   end subroutine expect

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ORL = 'radiation_scheme = "orlanski"'//NL
      type(case_t) :: c
      integer :: k

      c%bc(1) = "open"
      c%bc(3) = "tidal"
      c%data = file_of(1)//file_of(3)
      call expect(error, c, .true., "open and tidal edges are accepted")
      if (allocated(error)) return
      c%more = ORL//"nudge_tau_in = 3600.0"//NL
      call expect(error, c, .true., "Orlanski with an inflow time is accepted")
      if (allocated(error)) return
      do k = 1, 15
         c = new_case()
         c%bc(1) = "open"
         c%data = file_of(1)
         select case (k)
         case (1)
            c%bc(1) = "wall"
         case (2)
            c%bc(1) = "chapman"
         case (3)
            c%bc(1) = "clamped"
         case (4)
            c%more = 'flather_form = "full"'//NL//"west_ext_u = 0.1"//NL
         case (5)
            c%data = c%data//'time_mode = "cyclic"'//NL
         case (6)
            c%data = c%data//'var_depth = ""'//NL
         case (7)
            c%data = c%data//'var_temp = ""'//NL//'var_salt = ""'//NL//'var_u = ""'//NL//'var_ssh = ""'//NL
         case (8)
            c%more = ORL
         case (9)
            c%more = "nudge_tau_in = 3600.0"//NL
         case (10)
            c%more = "res_lscale_in = 1000.0"//NL
         case (11)
            c%tables = "[ocean.wetdry]"//NL//"enable = true"//NL
         case (12)
            c%data = c%data//'time_mode = "sometimes"'//NL
         case (13)
            c%data = c%data//'var_ssh = ""'//NL//"ssh_offset = 1.0"//NL
         case (14)
            c%tables = "[ocean.bt]"//NL//"auto_n_inner = true"//NL//"inhalo_march = true"//NL
         case default
            c%data = file_of(2)
         end select
         call expect(error, c, .false., "refusal "//inum(k)//" is missing")
         if (allocated(error)) return
      end do
      ! without the file each of the pairings above that is legal by itself stays so
      c = new_case()
      c%bc(1) = "open"
      c%more = "nudge_tau_in = 3600.0"//NL
      call expect(error, c, .true., "the nudging toward constants stays")
   end subroutine test_refusals

   ! ------------------------------------------------------------------
   ! physics
   ! ------------------------------------------------------------------

   subroutine test_rest(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      real(wp) :: worst
      integer :: k

      c%bc = "open"
      c%f0 = -1.2e-4_wp
      c%data = ""
      do k = 1, 4
         c%data = c%data//file_of(k)
         ! the initial state: 5.5 degC at the surface, 1 K colder at the bed
         call write_edge(k, 16, water_t(t0=5.5_wp, tz=-0.01_wp), [0.0_wp, 86400.0_wp], "seconds")
      end do
      call run_case(error, e, c, 72)
      if (allocated(error)) return
      associate (ms => e%state%multilayer)
         worst = max(maxval(abs(ms%u_face_x_layer)), maxval(abs(ms%v_face_y_layer)))
         call check(error, worst < 1.0e-9_wp, "the ocean stays at rest")
      end associate
      call finish_engine(e)
   end subroutine test_rest

   subroutine test_level(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      real(wp) :: eta
      integer :: k, pass

      c%bc = [character(len=8) :: "open", "open", "wall", "tidal"]
      c%data = "ssh_offset = 1.5"//NL//file_of(1)//file_of(2)//file_of(4)
      do k = 1, 4
         call write_edge(k, 16, water_t(t0=5.5_wp, tz=-0.01_wp, eta=-1.2_wp), [0.0_wp, 86400.0_wp], "seconds")
      end do
      do pass = 1, 2
         if (pass == 2) c%more = 'flather_form = "full"'//NL
         call run_case(error, e, c, 144)
         if (allocated(error)) return
         associate (ms => e%state%multilayer)
            eta = sum(ms%h_layer(4:19, 4:19, :))/256.0_wp - H
            call check(error, abs(eta - 0.3_wp) < 1.0e-3_wp, "the domain takes the sea level of the files")
         end associate
         call finish_engine(e)
         if (allocated(error)) return
      end do
   end subroutine test_level

   subroutine test_flow(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      type(water_t) :: w
      real(wp) :: zmid(NZ), ubar, worst
      integer :: j, k

      ! enters through the west edge, 0.3 m/s with 0.1 m/s of shear over the depth, 2 K warmer than the basin
      c%bc(1:2) = "open"
      c%data = file_of(1)//file_of(2)
      w = water_t(t0=7.5_wp, tz=-0.01_wp, s0=35.2_wp, u0=0.3_wp, uz=-0.001_wp)
      call write_edge(1, 16, w, [0.0_wp, 86400.0_wp], "seconds")
      call write_edge(2, 16, w, [0.0_wp, 86400.0_wp], "seconds")
      call run_case(error, e, c, 144)
      if (allocated(error)) return
      zmid = [87.5_wp, 62.5_wp, 37.5_wp, 12.5_wp]
      associate (ms => e%state%multilayer, bw => e%state%dyn%bt_work)
         ubar = sum(bw%bt_ubt_end(4, 4:19))/16.0_wp
         call check(error, abs(ubar - 0.3_wp) < 0.02_wp, "the depth mean of the file crosses the west edge")
         if (.not. allocated(error)) then
            ubar = sum(bw%bt_ubt_end(12, 4:19))/16.0_wp
            call check(error, abs(ubar - 0.3_wp) < 0.02_wp, "and the middle of the basin")
         end if
         worst = 0.0_wp
         do k = 1, NZ
            do j = 4, 19
               worst = max(worst, abs(ms%u_face_x_layer(4, j, k) - bw%bt_ubt_end(4, j) + 0.001_wp*(zmid(k) - 50.0_wp)))
            end do
         end do
         if (.not. allocated(error)) call check(error, worst < 2.0e-3_wp, "the layers that flow in have the shear of the file")
         worst = 0.0_wp
         do k = 1, NZ
            worst = max(worst, maxval(abs(ms%tracers(ms%idx_temperature)%c(4, 4:19, k) - (7.5_wp - 0.01_wp*zmid(k)))), &
                        maxval(abs(ms%tracers(ms%idx_salinity)%c(4, 4:19, k) - 35.2_wp)))
         end do
         if (.not. allocated(error)) call check(error, worst < 0.05_wp, "the water at the inflow is that of the file")
         if (.not. allocated(error)) &
            call check(error, maxval(ms%tracers(ms%idx_temperature)%c(4:19, 4:19, :)) < 7.5_wp, "no new maximum")
      end associate
      call finish_engine(e)
   end subroutine test_flow

   subroutine test_edges(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      type(water_t) :: w
      real(wp), allocatable :: tr(:, :, :), hl(:, :, :), un(:, :, :), t1(:, :, :), h1(:, :, :), u1(:, :, :)
      integer :: k
      real(wp) :: sgn

      do k = 1, 4
         c = new_case()
         c%bc(k) = "open"
         c%data = file_of(k)
         sgn = merge(1.0_wp, -1.0_wp, k == 1 .or. k == 3)
         w = water_t(t0=6.5_wp, tz=-0.005_wp, s0=35.2_wp, u0=0.05_wp*sgn, uz=-0.002_wp*sgn, eta=0.2_wp)
         call write_edge(k, 16, w, [0.0_wp, 86400.0_wp], "seconds")
         call run_case(error, e, c, 24)
         if (allocated(error)) return
         associate (ms => e%state%multilayer)
            tr = along(ms%tracers(ms%idx_temperature)%c(4:19, 4:19, :), k)
            hl = along(ms%h_layer(4:19, 4:19, :), k)
            if (k <= 2) un = sgn*along(ms%u_face_x_layer(4:20, 4:19, :), k)
            if (k >= 3) un = sgn*along(ms%v_face_y_layer(4:19, 4:20, :), k)
         end associate
         call finish_engine(e)
         if (k == 1) then
            t1 = tr
            h1 = hl
            u1 = un
            call check(error, maxval(abs(un)) > 1.0e-3_wp .and. maxval(tr) > 5.4_wp, "warm water flows in")
         else
            ! Shapes first: a comparison over an empty array would pass whatever the values.
            call check(error, all(shape(tr) == shape(t1)) .and. all(shape(hl) == shape(h1)) .and. &
                       all(shape(un) == shape(u1)), trim(EDGE(k))//" has the shape of west")
            if (allocated(error)) return
            call check(error, maxval(abs(tr - t1)) < 1.0e-10_wp .and. maxval(abs(hl - h1)) < 1.0e-10_wp .and. &
                       maxval(abs(un - u1)) < 1.0e-10_wp, trim(EDGE(k))//" mirrors west")
         end if
         if (allocated(error)) return
      end do
   end subroutine test_edges

   pure function along(a, k) result(b)
      !! `a` turned so that the edge `k` comes first.
      real(wp), intent(in) :: a(:, :, :)
      integer, intent(in) :: k
      real(wp), allocatable :: b(:, :, :)
      real(wp), allocatable :: t(:, :, :)
      integer :: l

      ! Allocate, then assign through `b(:, :, :)`: nvfortran 26.9 gives a reversed section assigned
      ! to an allocatable by reallocation an extent of 0.
      select case (k)
      case (1)
         b = a
      case (2)
         allocate (b(size(a, 1), size(a, 2), size(a, 3)))
         b(:, :, :) = a(size(a, 1):1:-1, :, :)
      case default
         allocate (t(size(a, 2), size(a, 1), size(a, 3)), b(size(a, 2), size(a, 1), size(a, 3)))
         do l = 1, size(a, 3)
            t(:, :, l) = transpose(a(:, :, l))
         end do
         if (k == 4) then
            b(:, :, :) = t(size(t, 1):1:-1, :, :)
         else
            b(:, :, :) = t
         end if
      end select
   end function along

   subroutine test_orlanski(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      type(water_t) :: w
      real(wp) :: worst, shear, mean
      integer :: j, k

      c%bc(1:2) = "open"
      c%more = 'radiation_scheme = "orlanski"'//NL//"nudge_tau_in = 1200.0"//NL//"nudge_tau_out = 864000.0"//NL
      c%data = file_of(1)//file_of(2)
      w = water_t(t0=5.5_wp, tz=-0.01_wp, u0=0.2_wp, uz=-0.001_wp)
      call write_edge(1, 16, w, [0.0_wp, 86400.0_wp], "seconds")
      call write_edge(2, 16, w, [0.0_wp, 86400.0_wp], "seconds")
      call run_case(error, e, c, 100)
      if (allocated(error)) return
      associate (ms => e%state%multilayer, bw => e%state%dyn%bt_work)
         worst = 0.0_wp
         do j = 4, 19
            mean = sum(ms%u_face_x_layer(4, j, :)*ms%h_layer(4, j, :))/sum(ms%h_layer(4, j, :))
            worst = max(worst, abs(mean - bw%bt_ubt_end(4, j)))
         end do
         call check(error, worst < 1.0e-3_wp, "the layers carry the barotropic transport")
         if (.not. allocated(error)) then
            shear = 0.0_wp
            do k = 1, NZ
               shear = max(shear, abs(ms%u_face_x_layer(4, 11, k) - bw%bt_ubt_end(4, 11) + &
                                      0.001_wp*(87.5_wp - 25.0_wp*real(k - 1, wp) - 50.0_wp)))
            end do
            call check(error, shear < 0.015_wp, "the inflow is near the shear of the file")
         end if
      end associate
      call finish_engine(e)
   end subroutine test_orlanski

   subroutine test_constants(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      type(field_t), allocatable :: sa(:), sb(:)
      real(wp) :: worst
      integer :: i, pass

      do pass = 1, 2
         c = new_case()
         c%bc = [character(len=8) :: "tidal", "open", "wall", "open"]
         c%f0 = -1.2e-4_wp
         c%more = 'flather_form = "full"'//NL//"west_n_tidal = 1"//NL//"west_tidal_amp = [0.4]"//NL// &
                  "west_tidal_omega = [1.4e-4]"//NL//"west_tidal_phase = [0.3]"//NL
         do i = 1, 4
            c%more = c%more//trim(EDGE(i))//"_inflow_T = 6.0"//NL//trim(EDGE(i))//"_inflow_S = 34.8"//NL
         end do
         if (pass == 1) then
            c%more = c%more//"west_ext_u = 0.05"//NL//"east_ext_u = 0.05"//NL
         else
            c%data = file_of(1)//file_of(2)//file_of(4)
            do i = 1, 4
               call write_edge(i, 16, water_t(t0=6.0_wp, s0=34.8_wp, u0=merge(0.05_wp, 0.0_wp, i <= 2)), &
                               [0.0_wp, 86400.0_wp], "seconds")
            end do
         end if
         ! one step: from the second on the file also sets the shear of the layers, which is none
         call run_case(error, e, c, 1)
         if (allocated(error)) return
         if (pass == 1) call take_snapshot(e, sa)
         if (pass == 2) call take_snapshot(e, sb)
         call finish_engine(e)
      end do
      worst = 0.0_wp
      do i = 1, size(sa)
         ! owned cells: the time means of the ghosts are those of an iterated solve, to its tolerance
         if (size(sa(i)%a, 1) < 16) cycle
         associate (a => sa(i)%a(4:size(sa(i)%a, 1) - 3, 4:size(sa(i)%a, 2) - 3, :), &
                    b => sb(i)%a(4:size(sb(i)%a, 1) - 3, 4:size(sb(i)%a, 2) - 3, :))
            worst = max(worst, maxval(abs(a - b))/max(1.0_wp, maxval(abs(a))))
         end associate
      end do
      call check(error, worst < 1.0e-11_wp, "a file of the constants gives the run with the constants")
   end subroutine test_constants

   subroutine test_time(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(case_t) :: c
      real(wp) :: w, worst, p
      integer :: k, l, it

      ! t = 0 is noon of 1 January; the last step starts at 13:30
      c%nx = 14
      c%start_date = "2010-01-01 12:00:00"
      c%t_end = 43200.0_wp
      c%bc = "open"
      c%data = ""
      do k = 1, 4
         c%data = c%data//file_of(k)
         call write_edge(k, merge(16, 14, k <= 2), water_t(t0=5.5_wp, tz=-0.01_wp, uz=-0.001_wp, varying=.true.), &
                         [14609.0_wp, 14610.0_wp, 14611.0_wp], "days since 1970-01-01")
      end do
      call run_case(error, e, c, 10)
      if (allocated(error)) return
      w = (43200.0_wp + 9.0_wp*DT)/86400.0_wp
      worst = 0.0_wp
      associate (bc => e%state%bc)
         !$omp target update from(bc%data_tracer_west, bc%data_tracer_east, bc%data_tracer_south, bc%data_tracer_north)
         !$omp target update from(bc%data_u_west, bc%data_u_east, bc%data_v_south, bc%data_v_north)
         !$omp target update from(bc%data_ub_west, bc%data_ub_east, bc%data_vb_south, bc%data_vb_north)
         !$omp target update from(bc%data_eta_west, bc%data_eta_east, bc%data_eta_south, bc%data_eta_north)
         it = e%state%multilayer%idx_temperature
         do l = 1, 14
            p = (1.0_wp - w)*pattern(l, 2) + w*pattern(l, 3)
            worst = max(worst, miss(bc%data_tracer_west(3 + l, :, it), bc%data_ub_west(3 + l), bc%data_eta_west(3 + l)), &
                        miss(bc%data_tracer_east(3 + l, :, it), bc%data_ub_east(3 + l), bc%data_eta_east(3 + l)), &
                        miss(bc%data_tracer_south(3 + l, :, it), bc%data_vb_south(3 + l), bc%data_eta_south(3 + l)), &
                        miss(bc%data_tracer_north(3 + l, :, it), bc%data_vb_north(3 + l), bc%data_eta_north(3 + l)))
         end do
         call check(error, worst < 5.0e-3_wp, "each cell has the water of its place, depth and date")
         if (.not. allocated(error)) &
            call check(error, maxval(abs(bc%data_u_west(4, :) + 0.001_wp*[37.5_wp, 12.5_wp, -12.5_wp, -37.5_wp])) < 1.0e-3_wp &
                       .and. maxval(abs(bc%data_v_north(9, :) + 0.001_wp*[37.5_wp, 12.5_wp, -12.5_wp, -37.5_wp])) < 1.0e-3_wp, &
                       "and the shear of the current")
         if (.not. allocated(error)) &
            call check(error, bc%data_ub_west(1) == bc%data_ub_west(4) .or. &
                       abs(bc%data_ub_west(1) - bc%data_ub_west(4)) < 1.0e-3_wp, "beyond the corner the last cell")
      end associate
      call finish_engine(e)

   contains

      real(wp) function miss(t, ub, eta)
         !! Largest departure from the file, with `p` of the host.
         real(wp), intent(in) :: t(:), ub, eta
         real(wp) :: want(NZ)
         want = 5.5_wp - 0.01_wp*[87.5_wp, 62.5_wp, 37.5_wp, 12.5_wp] + 10.0_wp*p
         miss = max(maxval(abs(t - want)), abs(ub - p), abs(eta - p))
      end function miss

   end subroutine test_time

   ! ------------------------------------------------------------------
   ! restart
   ! ------------------------------------------------------------------

   subroutine take_snapshot(engine, snap)
      !! Every restart-registry field, pulled from the device.
      type(ocean_engine_t), intent(inout), target :: engine
      type(field_t), allocatable, intent(out) :: snap(:)
      type(restart_registry_t) :: reg
      integer :: e

      call ocean_state_build_restart_registry(engine%state, engine%grid, reg)
      allocate (snap(reg%n))
      do e = 1, reg%n
         associate (en => reg%entries(e))
            if (en%device_mapped .and. en%rank == 2) then
               !$omp target update from(en%p2)
            else if (en%device_mapped .and. en%rank == 3) then
               !$omp target update from(en%p3)
            end if
            snap(e)%tag = en%tag
            select case (en%rank)
            case (0)
               snap(e)%a = reshape([en%p0], [1, 1, 1])
            case (2)
               snap(e)%a = reshape(en%p2, [size(en%p2, 1), size(en%p2, 2), 1])
            case default
               snap(e)%a = en%p3
            end select
         end associate
      end do
   end subroutine take_snapshot

   subroutine test_restart(error)
      !! 7 + 6 steps in one run and across a checkpoint.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: ea, eb
      type(config_t) :: cfg
      type(case_t) :: c
      type(field_t), allocatable :: sa(:), sb(:)
      real(wp) :: t
      integer :: ierr, k
      logical :: ok

      c%bc = [character(len=8) :: "open", "tidal", "wall", "open"]
      c%f0 = -1.2e-4_wp
      c%start_date = "2010-01-01"
      c%data = file_of(1)//file_of(2)//file_of(4)
      do k = 1, 4
         call write_edge(k, 16, water_t(t0=6.5_wp, tz=-0.01_wp, u0=0.05_wp, uz=-0.001_wp, varying=.true.), &
                         [0.0_wp, 0.05_wp, 0.2_wp, 9.0_wp], "days since 2010-01-01")
      end do
      call make_engine(ea, cfg, nml_of(c), ok)
      call check(error, ok, "setup, straight run")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(ea, cfg, t, 7, ok)
      call check(error, ok, "steps to the checkpoint")
      if (allocated(error)) return
      call ocean_state_restart_write(ea%state, ea%grid, ea%decomp, F_RST, t, 7, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "checkpoint write")
      if (allocated(error)) return
      call advance(ea, cfg, t, 6, ok)
      call check(error, ok, "steps after the checkpoint")
      if (allocated(error)) return
      call take_snapshot(ea, sa)
      call finish_engine(ea)
      call make_engine(eb, cfg, nml_of(c), ok, restart_file=F_RST, t0=t)
      call check(error, ok, "setup, resumed run")
      if (allocated(error)) return
      call advance(eb, cfg, t, 6, ok)
      call check(error, ok, "steps, resumed run")
      if (allocated(error)) return
      call take_snapshot(eb, sb)
      call finish_engine(eb)
      call check_same(error, sa, sb, "the restart")
   end subroutine test_restart

   subroutine check_same(error, sa, sb, what)
      !! Two snapshots are equal bit for bit.
      type(error_type), allocatable, intent(out) :: error
      type(field_t), intent(in) :: sa(:), sb(:)
      character(len=*), intent(in) :: what
      integer :: e, i, j, k
      logical :: same

      call check(error, size(sa) == size(sb), "registry sizes")
      if (allocated(error)) return
      do e = 1, size(sa)
         same = .true.
         do k = 1, size(sa(e)%a, 3)
            do j = 1, size(sa(e)%a, 2)
               do i = 1, size(sa(e)%a, 1)
                  if (transfer(sa(e)%a(i, j, k), 0_int64) /= transfer(sb(e)%a(i, j, k), 0_int64)) same = .false.
               end do
            end do
         end do
         call check(error, same, trim(sa(e)%tag)//" differs after "//what)
         if (allocated(error)) return
      end do
   end subroutine check_same

   ! ------------------------------------------------------------------
   ! files
   ! ------------------------------------------------------------------

   subroutine test_file_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: e
      type(config_t) :: cfg
      type(case_t) :: c
      type(water_t) :: w
      real(wp), parameter :: DAY(2) = [0.0_wp, 86400.0_wp]
      integer(int64) :: nbad
      integer :: k, ierr
      logical :: ok

      do k = 1, 7
         c = new_case()
         c%bc(1) = "open"
         c%data = file_of(1)
         select case (k)
         case (1)      ! another grid
            call write_edge(1, 17, w, DAY, "seconds")
         case (2)      ! one record, not declared static
            call write_edge(1, 16, w, [0.0_wp], "seconds")
         case (3)      ! ends before the run
            call write_edge(1, 16, w, [0.0_wp, 43200.0_wp], "seconds")
         case (4)      ! heights instead of depths
            call write_edge(1, 16, w, DAY, "seconds", levels=-Z)
         case (5)      ! levels from the bed up
            call write_edge(1, 16, w, DAY, "seconds", levels=Z(5:1:-1))
         case (6)      ! starts after the run
            call write_edge(1, 16, w, [3600.0_wp, 172800.0_wp], "seconds")
         case default  ! no such variable
            call write_edge(1, 16, w, DAY, "seconds")
            c%data = c%data//'var_temp = "thetao"'//NL
         end select
         call read_config_from_toml_string(nml_of(c), cfg, ierr=ierr)
         call engine_setup(e, cfg, ierr)
         call check(error, ierr /= OCEAN_STATUS_OK, "an unusable edge file was accepted: "//inum(k))
         if (allocated(error)) return
         call engine_teardown(e)
      end do

      c = new_case()
      c%bc(1) = "open"
      c%data = file_of(1)
      call write_edge(1, 16, w, DAY, "seconds")
      call make_engine(e, cfg, nml_of(c), ok)
      call check(error, ok, "setup")
      if (allocated(error)) return
      associate (s => e%state, l => e%state%obc%line(1), ms => e%state%multilayer)
         l%t = 5.0_wp
         l%s = 35.0_wp
         l%u = 0.0_wp
         l%eta = 0.0_wp
         l%t(3, 2) = 278.0_wp      ! kelvins
         l%s(5, 5) = 1.0e20_wp     ! a fill value
         l%u(7, 1) = 25.0_wp       ! cm/s
         l%eta(9, 1) = 1.0e20_wp
         !$omp target update to(l%t, l%s, l%u, l%eta)
         call ocean_obc_build(s%obc, e%grid, s%bc, ms%nz_ml, ms%h_layer, s%barotropic%b, ms%wet_mask, &
                              ms%idx_temperature, ms%idx_salinity, ms%idx_pseudo_salt, nbad)
         call check(error, nbad == 4_int64, "the values that are no ocean state are counted")
      end associate
      call finish_engine(e)
   end subroutine test_file_refusals

end module test_ocean_obc_data
