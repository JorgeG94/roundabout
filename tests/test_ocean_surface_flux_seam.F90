!! Surface-flux ghost columns on a periodic seam, through the real engine.
!!
!! The boundary-layer schemes (KPP, EPBL) loop the FULL array and read the assembled `Q_heat`
!! / `Q_salt` (and `sw_net` under `sw_source = 'q_sw'`) in the GHOST columns. The bulk consumer
!! writes its components on PHYSICAL cells only, so without a ghost refresh the ghost `Q_heat`
!! lacks the bulk part and the seam mixes as if unforced. On one rank the wrap is the seam.
!!
!! Cases: KPP; EPBL; KPP and EPBL with `sw_source = 'q_sw'` (EPBL also with `epbl_sw_ctke`,
!! whose TKE ledger reads `sw_net`); KPP with a data-override SALT file (non-zero `Q_salt`);
!! and a components-OFF data-override HEAT file. Plus `api_setters` (the heat, salt and wind setters
!! must leave valid ghosts) and `api_setters_cavity[_off]` (a shelf keeps the flux off its cells).
!!
!! Two gates per case:
!!   * `ghost_flux_is_the_wrapped_interior`: after the steps, the west ghost columns of `Q_heat`
!!     and `Q_salt` equal the east physical columns and vice versa, over the physical rows (and
!!     `sw_net` under `q_sw`).
!!   * `shift_invariant`: the same ocean on a domain rolled by half a period (zonal wavenumber 2
!!     forcing, so the roll is exact) gives the same `kv`, `u`, `v`, `h`, `T`, `S`, `eta` cell
!!     for cell: the answer cannot depend on where the seam falls.
!!
!! NON-VACUITY: the cold dry wind over 20 C water deepens the boundary layer past the top
!! interface, so `kv` there sits far above the interior value and the ghost-flux error is far
!! above tolerance. Both are asserted.
!!
!! Own ctest binary: `rdb_ocean_api` keeps one live handle per process.
module test_ocean_surface_flux_seam
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_null_ptr, c_f_pointer
   use rdb_constants, only: wp
   use rdb_ocean_api, only: rdb_ocean_create_from_string, rdb_ocean_step, &
                            rdb_ocean_destroy, rdb_ocean_refresh_host, &
                            rdb_ocean_get_grid_info, rdb_ocean_get_bt_eta_ptr, &
                            rdb_ocean_set_heat_flux, rdb_ocean_set_salt_flux, &
                            rdb_ocean_set_wind, rdb_ocean_get_tau_x_ptr, &
                            rdb_ocean_get_tau_y_ptr, &
                            rdb_ocean_get_u_face_x_layer_ptr, &
                            rdb_ocean_get_v_face_y_layer_ptr, rdb_ocean_get_h_layer_ptr, &
                            rdb_ocean_get_q_heat_ptr, rdb_ocean_get_q_salt_ptr, &
                            rdb_ocean_get_kv_ptr
   use rdb_handle, only: ocean_handle_t, handle_check, HANDLE_OK
   use rdb_ocean_status, only: OCEAN_STATUS_OK
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_2d, &
                            nc_def_var_3d, nc_enddef, rdb_def_var_1d, rdb_put_var_1d, nc_put_att
   use netcdf, only: nf90_put_var
   use testdrive, only: error_type, check, new_unittest, unittest_type
   implicit none
   private

   public :: collect_ocean_surface_flux_seam_tests

   integer, parameter :: NX = 16
      !! Physical cells in x (periodic).  Even, so the half-period roll is exact.
   integer, parameter :: NY = 8
   integer, parameter :: NZ = 10
   integer, parameter :: SHIFT = NX/2
   integer, parameter :: N_STEPS = 6
   real(wp), parameter :: REL_TOL = 1.0e-10_wp
   character(len=*), parameter :: ATM_FILE = "tmp_local_artifacts/seam_flux_atm.nc"
   character(len=*), parameter :: ATM_LIST = "tmp_local_artifacts/seam_flux_atm_files.txt"
   character(len=*), parameter :: HEAT_FILE = "tmp_local_artifacts/seam_flux_heat.nc"
   character(len=*), parameter :: SALT_FILE = "tmp_local_artifacts/seam_flux_salt.nc"
   character(len=1), parameter :: NL = new_line("a")

   type :: run_out_t
      real(wp), allocatable :: qh(:, :), qs(:, :)
         !! `Q_heat` / `Q_salt`, FULL extent (ghosts included).
      real(wp), allocatable :: sw(:, :)
         !! `sw_net`, FULL extent (zero-size when the case has no `q_sw` source).
      real(wp), allocatable :: kv(:, :, :), u(:, :, :), v(:, :, :), h(:, :, :)
      real(wp), allocatable :: tt(:, :, :), ss(:, :, :), eta(:, :)
         !! Physical interior (u: faces 1..NX; v: all NY+1 rows; kv: NZ+1 interfaces).
      integer :: ng = 0
   end type run_out_t

contains

   subroutine collect_ocean_surface_flux_seam_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("seam_flux_ghost_kpp", test_ghost_kpp), &
                  new_unittest("seam_flux_ghost_epbl", test_ghost_epbl), &
                  new_unittest("seam_flux_ghost_kpp_sw", test_ghost_kpp_sw), &
                  new_unittest("seam_flux_shift_invariant_kpp", test_shift_kpp), &
                  new_unittest("seam_flux_shift_invariant_epbl", test_shift_epbl), &
                  new_unittest("seam_flux_shift_invariant_kpp_sw", test_shift_kpp_sw), &
                  new_unittest("seam_flux_ghost_epbl_sw", test_ghost_epbl_sw), &
                  new_unittest("seam_flux_shift_invariant_epbl_sw", test_shift_epbl_sw), &
                  new_unittest("seam_flux_ghost_kpp_salt", test_ghost_kpp_salt), &
                  new_unittest("seam_flux_shift_invariant_kpp_salt", test_shift_kpp_salt), &
                  new_unittest("seam_flux_ghost_dataovr_heat", test_ghost_dataovr_heat), &
                  new_unittest("seam_flux_shift_invariant_dataovr_heat", test_shift_dataovr_heat), &
                  new_unittest("seam_flux_api_setters", test_api_setters), &
                  new_unittest("seam_flux_ghost_cavity_periodic", test_ghost_cavity), &
                  new_unittest("seam_flux_api_setters_cavity", test_api_setters_cavity), &
                  new_unittest("seam_flux_api_setters_cavity_off", test_api_setters_cavity_off) &
                  ]
   end subroutine collect_ocean_surface_flux_seam_tests

   function case_nml(kind, lon_west) result(nml)
      !! Re-entrant 100 m basin on ten 10 m sigma layers.  `kind`:
      !!   "kpp" / "epbl"      bulk forcing (cold dry atmosphere file) + that scheme;
      !!   "kpp_sw"/"epbl_sw"  same with `sw_source = 'q_sw'`, `sw_pen_frac = 0.6`
      !!                       (EPBL also `epbl_sw_ctke`);
      !!   "kpp_salt"          "kpp" plus a data-override SALT file;
      !!   "dataovr_heat"      NO bulk forcing, components OFF, KPP, a data-override
      !!                       HEAT file written straight into `Q_heat`;
      !!   "api"               components OFF, nothing driving (API-setter test).
      character(len=*), intent(in) :: kind
      real(wp), intent(in) :: lon_west
      character(len=:), allocatable :: nml
      character(len=32) :: slon
      character(len=:), allocatable :: thermo, bl, forcing, ovr, wind
      logical :: bulk, is_epbl, is_sw

      write (slon, "(f8.2)") lon_west
      bulk = (kind /= "dataovr_heat" .and. kind /= "api")
      is_epbl = (index(kind, "epbl") == 1)
      is_sw = (index(kind, "_sw") > 0)
      thermo = "[ocean.thermo]"//NL// &
               "enable_thermodynamics = true"//NL
      if (is_sw) thermo = "[ocean.thermo]"//NL// &
                          "enable_thermodynamics = true"//NL// &
                          "sw_pen_frac = 0.6"//NL// &
                          'sw_source = "q_sw"'//NL
      if (is_sw .and. is_epbl) thermo = "[ocean.thermo]"//NL// &
                                        "enable_thermodynamics = true"//NL// &
                                        "sw_pen_frac = 0.6"//NL// &
                                        'sw_source = "q_sw"'//NL// &
                                        "epbl_sw_ctke = true"//NL
      bl = ""
      if (is_epbl) bl = "[ocean.vmix]"//NL// &
                        "use_kpp = false"//NL// &
                        "[ocean.epbl]"//NL// &
                        "enable = true"//NL
      forcing = ""
      if (bulk) forcing = "[ocean.forcing]"//NL// &
                          "enable_components = true"//NL// &
                          "[ocean.bulk_flux]"//NL// &
                          "enable = true"//NL// &
                          "n_iter = 5"//NL// &
                          "z_wind = 10.0"//NL// &
                          "z_ta = 10.0"//NL// &
                          "[ocean.atm_forcing]"//NL// &
                          "enable = true"//NL// &
                          'time_mode = "interannual"'//NL// &
                          'sw_interp = "linear"'//NL// &
                          'filelist_tas = "'//ATM_LIST//'"'//NL// &
                          'filelist_huss = "'//ATM_LIST//'"'//NL// &
                          'filelist_uas = "'//ATM_LIST//'"'//NL// &
                          'filelist_vas = "'//ATM_LIST//'"'//NL// &
                          'filelist_psl = "'//ATM_LIST//'"'//NL// &
                          'filelist_rlds = "'//ATM_LIST//'"'//NL// &
                          'filelist_rsds = "'//ATM_LIST//'"'//NL// &
                          'filelist_prra = "'//ATM_LIST//'"'//NL// &
                          'filelist_prsn = "'//ATM_LIST//'"'//NL
      wind = ""
      if (kind == "dataovr_heat") wind = "[physics]"//NL// &
                                         "wind_stress_x = 0.2"//NL// &
                                         "wind_stress_y = 0.05"//NL
      ovr = ""
      if (kind == "kpp_salt") ovr = "[ocean.dataovr]"//NL// &
                                    "enable = true"//NL// &
                                    'time_mode = "cyclic"'//NL// &
                                    "cycle_period = 1.0e6"//NL// &
                                    'salt_file = "'//SALT_FILE//'"'//NL// &
                                    'salt_var = "field"'//NL
      if (kind == "dataovr_heat") ovr = "[ocean.dataovr]"//NL// &
                                        "enable = true"//NL// &
                                        'time_mode = "cyclic"'//NL// &
                                        "cycle_period = 1.0e6"//NL// &
                                        'heat_file = "'//HEAT_FILE//'"'//NL// &
                                        'heat_var = "field"'//NL
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 1.0e9"//NL// &
            "dt_fixed = 900.0"//NL// &
            'start_date = "2000-06-21"'//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 10"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[ocean.eos]"//NL// &
            'eos = "wright"'//NL// &
            thermo//NL// &
            forcing//NL// &
            ovr//NL// &
            bl//NL// &
            wind//NL// &
            "[tracer]"//NL// &
            "initial_temperature = 12.0"//NL// &
            "initial_salinity = 35.0"//NL// &
            "T_init_surface = 20.0"//NL// &
            "T_init_bottom = 19.0"//NL// &
            "[grid]"//NL// &
            "nx = 16"//NL// &
            "ny = 8"//NL// &
            "nghost = 3"//NL// &
            "dx = 22.5"//NL// &
            "dy = 1.0"//NL// &
            "[ocean.grid]"//NL// &
            'grid_config = "spherical"'//NL// &
            "lon_west = "//trim(adjustl(slon))//NL// &
            "lat_south = 30.0"//NL// &
            "rad_earth = 6.371e6"//NL// &
            'coriolis_scheme = "planetary"'//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            "max_depth = 100.0"//NL// &
            "[ocean.bc]"//NL// &
            'west = "periodic"'//NL// &
            'east = "periodic"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function case_nml

   subroutine run_case(error, kind, lon_west, out)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: kind
      real(wp), intent(in) :: lon_west
      type(run_out_t), intent(out) :: out
      type(c_ptr) :: handle, ptr
      integer(c_int) :: status, nx_p, ny_p, nz_p, ng, nxt, nyt, nzt, gen
      character(len=:), allocatable :: nml
      real(wp), pointer :: p2(:, :), p3(:, :, :)
      type(ocean_handle_t), pointer :: h
      integer :: it, nzm

      call write_flux_files()
      nml = case_nml(kind, lon_west)
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, kind//": the config must build")
      if (allocated(error)) return
      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      status = rdb_ocean_step(handle, int(N_STEPS, c_int))
      call check(error, status == OCEAN_STATUS_OK, kind//": the run must step cleanly")
      if (allocated(error)) return
      status = rdb_ocean_refresh_host(handle)
      out%ng = ng
      status = rdb_ocean_get_q_heat_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      out%qh = p2
      status = rdb_ocean_get_q_salt_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      out%qs = p2
      status = rdb_ocean_get_kv_ptr(handle, ptr, nxt, nyt, nzt, gen)
      call c_f_pointer(ptr, p3, [nxt, nyt, nzt])
      out%kv = p3(ng + 1:ng + NX, ng + 1:ng + NY, 1:NZ + 1)
      status = rdb_ocean_get_u_face_x_layer_ptr(handle, ptr, nxt, nyt, nzt, gen)
      call c_f_pointer(ptr, p3, [nxt, nyt, nzt])
      out%u = p3(ng + 1:ng + NX, ng + 1:ng + NY, 1:NZ)
      status = rdb_ocean_get_v_face_y_layer_ptr(handle, ptr, nxt, nyt, nzt, gen)
      call c_f_pointer(ptr, p3, [nxt, nyt, nzt])
      out%v = p3(ng + 1:ng + NX, ng + 1:ng + NY + 1, 1:NZ)
      status = rdb_ocean_get_h_layer_ptr(handle, ptr, nxt, nyt, nzt, gen)
      call c_f_pointer(ptr, p3, [nxt, nyt, nzt])
      out%h = p3(ng + 1:ng + NX, ng + 1:ng + NY, 1:NZ)
      status = rdb_ocean_get_bt_eta_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      out%eta = p2(ng + 1:ng + NX, ng + 1:ng + NY)
      ! Tracers and `sw_net` are not API getters: read them through the handle.
      if (handle_check(handle, h) /= HANDLE_OK) then
         call check(error, .false., kind//": handle lost")
         return
      end if
      nzm = h%state%multilayer%nz_ml
      it = h%state%multilayer%idx_temperature
      !$omp target update from(h%state%multilayer%tracers(it)%c)
      out%tt = h%state%multilayer%tracers(it)%c(ng + 1:ng + NX, ng + 1:ng + NY, 1:nzm)
      it = h%state%multilayer%idx_salinity
      !$omp target update from(h%state%multilayer%tracers(it)%c)
      out%ss = h%state%multilayer%tracers(it)%c(ng + 1:ng + NX, ng + 1:ng + NY, 1:nzm)
      allocate (out%sw(0, 0))
      if (h%state%surface_flux%sw_from_qsw) then
         !$omp target update from(h%state%surface_flux%sw_net)
         out%sw = h%state%surface_flux%sw_net
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine run_case

   subroutine check_overlay_active(error, o, what)
      !! Non-vacuity: the boundary layer must reach below the first interface
      !! below the surface in the seam columns, and the surface must be
      !! forced hard.
      type(error_type), allocatable, intent(out) :: error
      type(run_out_t), intent(in) :: o
      character(len=*), intent(in) :: what
      real(wp) :: kv_seam, kv_mid, qmax
      integer :: ng
      character(len=200) :: msg

      ng = o%ng
      qmax = maxval(abs(o%qh(ng + 1:ng + NX, ng + 1:ng + NY)))
      call check(error, qmax > 50.0_wp, what//": the bulk heat flux is not strong "// &
                 "(max|Q_heat| < 50 W/m2) -- the case is vacuous")
      if (allocated(error)) return
      ! kv interface NZ = the first interface below the surface (NZ+1).
      kv_seam = minval(o%kv(1, 2:NY - 1, NZ))
      kv_mid = maxval(o%kv(NX/2, 2:NY - 1, 1:NZ - 3))
      write (msg, "(a,es10.3,a,es10.3,a,es10.3)") " kv_seam ", kv_seam, " kv_mid ", kv_mid, &
         " maxQ ", qmax
      call check(error, kv_seam > 1.0e-3_wp .and. kv_seam > 10.0_wp*kv_mid, &
                 what//trim(msg)//": the boundary-layer overlay is dormant at the seam column "// &
                 "(kv at the first interface too small) -- the case is vacuous")
   end subroutine check_overlay_active

   subroutine check_ghosts(error, o, what, want_salt)
      type(error_type), allocatable, intent(out) :: error
      type(run_out_t), intent(in) :: o
      character(len=*), intent(in) :: what
      logical, intent(in) :: want_salt
      real(wp) :: dh, ds, dw, qmax, smax
      integer :: ng, g, j
      character(len=240) :: msg

      call check_overlay_active(error, o, what)
      if (allocated(error)) return
      ng = o%ng
      dh = 0.0_wp
      ds = 0.0_wp
      do j = ng + 1, ng + NY
         do g = 1, ng
            dh = max(dh, abs(o%qh(g, j) - o%qh(g + NX, j)), &
                     abs(o%qh(ng + NX + g, j) - o%qh(ng + g, j)))
            ds = max(ds, abs(o%qs(g, j) - o%qs(g + NX, j)), &
                     abs(o%qs(ng + NX + g, j) - o%qs(ng + g, j)))
         end do
      end do
      qmax = maxval(abs(o%qh(ng + 1:ng + NX, ng + 1:ng + NY)))
      smax = maxval(abs(o%qs(ng + 1:ng + NX, ng + 1:ng + NY)))
      dw = 0.0_wp
      if (size(o%sw, 1) > 0) then
         do j = ng + 1, ng + NY
            do g = 1, ng
               dw = max(dw, abs(o%sw(g, j) - o%sw(g + NX, j)), &
                        abs(o%sw(ng + NX + g, j) - o%sw(ng + g, j)))
            end do
         end do
         call check(error, maxval(abs(o%sw(ng + 1:ng + NX, ng + 1:ng + NY))) > 10.0_wp, &
                    what//": sw_net is not forced (max < 10 W/m2) -- vacuous")
         if (allocated(error)) return
      end if
      if (want_salt) then
         call check(error, smax > 1.0e-6_wp, what//": Q_salt is ~0 -- the salt gate is vacuous")
         if (allocated(error)) return
      end if
      write (msg, "(a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,es10.3)") ": |dQ_heat| = ", dh, &
         " (max|Q_heat| ", qmax, ")  |dQ_salt| = ", ds, " (max|Q_salt| ", smax, ")  |dsw_net| = ", dw
      call check(error, dh <= 1.0e-12_wp*qmax .and. ds <= 1.0e-12_wp*max(smax, tiny(1.0_wp)) .and. &
                 dw <= 1.0e-12_wp*max(1.0_wp, maxval(abs(o%sw))), &
                 what//trim(msg)//" -- the ghost surface flux is not the wrapped "// &
                 "interior: the boundary layer reads a stale ghost flux at the seam")
   end subroutine check_ghosts

   subroutine check_shift(error, a, b, what)
      !! Run B is rolled by `SHIFT`: B(i + SHIFT) must equal A(i).
      type(error_type), allocatable, intent(out) :: error
      type(run_out_t), intent(in) :: a, b
      character(len=*), intent(in) :: what
      real(wp) :: umax, kmax, du, dk, dh, dv, dt, ds, de
      integer :: i, ib
      character(len=300) :: msg

      call check_overlay_active(error, a, what)
      if (allocated(error)) return
      umax = max(maxval(abs(a%u)), maxval(abs(a%v)))
      kmax = maxval(a%kv)
      call check(error, umax > 1.0e-6_wp, what//": the ocean did not move -- vacuous")
      if (allocated(error)) return
      du = 0.0_wp
      dv = 0.0_wp
      dk = 0.0_wp
      dh = 0.0_wp
      dt = 0.0_wp
      ds = 0.0_wp
      de = 0.0_wp
      do i = 1, NX
         ib = modulo(i - 1 + SHIFT, NX) + 1
         dt = max(dt, maxval(abs(a%tt(i, :, :) - b%tt(ib, :, :))))
         ds = max(ds, maxval(abs(a%ss(i, :, :) - b%ss(ib, :, :))))
         de = max(de, maxval(abs(a%eta(i, :) - b%eta(ib, :))))
         du = max(du, maxval(abs(a%u(i, :, :) - b%u(ib, :, :))))
         dv = max(dv, maxval(abs(a%v(i, :, :) - b%v(ib, :, :))))
         dk = max(dk, maxval(abs(a%kv(i, :, :) - b%kv(ib, :, :))))
         dh = max(dh, maxval(abs(a%h(i, :, :) - b%h(ib, :, :))))
      end do
      write (msg, "(a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,es10.3,a,3es10.3)") ": max|u| = ", umax, &
         "  |du| = ", du, "  |dv| = ", dv, "  |dkv| = ", dk, "  |dh| = ", dh, &
         "  |dT,dS,deta| = ", dt, ds, de
      call check(error, max(du, dv) <= REL_TOL*umax .and. dk <= REL_TOL*kmax .and. &
                 dh <= REL_TOL*100.0_wp .and. dt <= REL_TOL*20.0_wp .and. &
                 ds <= REL_TOL*35.0_wp .and. de <= REL_TOL*max(1.0_wp, maxval(abs(a%eta))), &
                 what//trim(msg)//" -- the run is not "// &
                 "shift-invariant; the periodic seam saw a stale ghost flux")
   end subroutine check_shift

   subroutine ghost_case(error, kind)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: kind
      type(run_out_t) :: a

      call run_case(error, kind, 0.0_wp, a)
      if (allocated(error)) return
      call check_ghosts(error, a, kind, kind == "kpp_salt")
   end subroutine ghost_case

   subroutine shift_case(error, kind)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: kind
      type(run_out_t) :: a, b

      call run_case(error, kind, 0.0_wp, a)
      if (allocated(error)) return
      call run_case(error, kind, 180.0_wp, b)
      if (allocated(error)) return
      call check_shift(error, a, b, kind)
   end subroutine shift_case

   subroutine test_ghost_kpp(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "kpp")
   end subroutine test_ghost_kpp

   subroutine test_ghost_epbl(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "epbl")
   end subroutine test_ghost_epbl

   subroutine test_ghost_kpp_sw(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "kpp_sw")
   end subroutine test_ghost_kpp_sw

   subroutine test_shift_kpp(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "kpp")
   end subroutine test_shift_kpp

   subroutine test_shift_epbl(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "epbl")
   end subroutine test_shift_epbl

   subroutine test_shift_kpp_sw(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "kpp_sw")
   end subroutine test_shift_kpp_sw

   subroutine test_ghost_epbl_sw(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "epbl_sw")
   end subroutine test_ghost_epbl_sw

   subroutine test_shift_epbl_sw(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "epbl_sw")
   end subroutine test_shift_epbl_sw

   subroutine test_ghost_kpp_salt(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "kpp_salt")
   end subroutine test_ghost_kpp_salt

   subroutine test_shift_kpp_salt(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "kpp_salt")
   end subroutine test_shift_kpp_salt

   subroutine test_ghost_dataovr_heat(error)
      type(error_type), allocatable, intent(out) :: error
      call ghost_case(error, "dataovr_heat")
   end subroutine test_ghost_dataovr_heat

   subroutine test_shift_dataovr_heat(error)
      type(error_type), allocatable, intent(out) :: error
      call shift_case(error, "dataovr_heat")
   end subroutine test_shift_dataovr_heat

   subroutine test_api_setters(error)
      !! `rdb_ocean_set_heat_flux` / `set_salt_flux` / `set_wind` write the
      !! physical interior only; the ghost band must then be the wrapped
      !! interior (periodic x), and the wind's `stress_mag` re-derived.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle, ptr
      integer(c_int) :: status, nx_p, ny_p, nz_p, ng, nxt, nyt, gen
      character(len=:), allocatable :: nml
      real(c_double) :: q(NX, NY), tx(NX + 1, NY), ty(NX, NY + 1)
      real(wp), pointer :: p2(:, :)
      real(wp) :: dq, ds, dtx, dty
      integer :: i, j, g

      nml = case_nml("api", 0.0_wp)
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "api: the config must build")
      if (allocated(error)) return
      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      do j = 1, NY
         do i = 1, NX
            q(i, j) = 100.0_wp + 10.0_wp*real(i, wp) + real(j, wp)
         end do
      end do
      do j = 1, NY
         do i = 1, NX + 1
            tx(i, j) = 0.01_wp*real(i, wp) + 0.001_wp*real(j, wp)
         end do
      end do
      do j = 1, NY + 1
         do i = 1, NX
            ty(i, j) = 0.02_wp*real(i, wp) - 0.001_wp*real(j, wp)
         end do
      end do
      status = rdb_ocean_set_heat_flux(handle, q, int(NX, c_int), int(NY, c_int))
      call check(error, status == OCEAN_STATUS_OK, "api: set_heat_flux")
      status = rdb_ocean_set_salt_flux(handle, 1.0e-4_wp*q, int(NX, c_int), int(NY, c_int))
      status = rdb_ocean_set_wind(handle, tx, ty, int(NX, c_int), int(NY, c_int))
      if (allocated(error)) return
      call check(error, status == OCEAN_STATUS_OK, "api: set_wind")
      if (allocated(error)) return
      status = rdb_ocean_refresh_host(handle)
      dq = 0.0_wp
      ds = 0.0_wp
      dtx = 0.0_wp
      dty = 0.0_wp
      status = rdb_ocean_get_q_heat_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      do j = ng + 1, ng + NY
         do g = 1, ng
            dq = max(dq, abs(p2(g, j) - p2(g + NX, j)), abs(p2(ng + NX + g, j) - p2(ng + g, j)))
         end do
      end do
      call check(error, dq == 0.0_wp .and. maxval(abs(p2(ng + 1:ng + NX, ng + 1:ng + NY))) > 100.0_wp, &
                 "api: set_heat_flux left stale ghost Q_heat")
      if (allocated(error)) return
      status = rdb_ocean_get_q_salt_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      do j = ng + 1, ng + NY
         do g = 1, ng
            ds = max(ds, abs(p2(g, j) - p2(g + NX, j)), abs(p2(ng + NX + g, j) - p2(ng + g, j)))
         end do
      end do
      call check(error, ds == 0.0_wp .and. maxval(abs(p2(ng + 1:ng + NX, ng + 1:ng + NY))) > 1.0e-3_wp, &
                 "api: set_salt_flux left stale ghost Q_salt")
      if (allocated(error)) return
      status = rdb_ocean_get_tau_x_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      do j = ng + 1, ng + NY
         do g = 1, ng
            dtx = max(dtx, abs(p2(g, j) - p2(g + NX, j)), &
                      abs(p2(ng + NX + 1 + g, j) - p2(ng + 1 + g, j)))
         end do
      end do
      call check(error, dtx == 0.0_wp .and. maxval(abs(p2)) > 0.01_wp, &
                 "api: set_wind left stale ghost tau_x faces")
      if (allocated(error)) return
      status = rdb_ocean_get_tau_y_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      do j = ng + 1, ng + NY + 1
         do g = 1, ng
            dty = max(dty, abs(p2(g, j) - p2(g + NX, j)), abs(p2(ng + NX + g, j) - p2(ng + g, j)))
         end do
      end do
      call check(error, dty == 0.0_wp .and. maxval(abs(p2)) > 0.01_wp, &
                 "api: set_wind left stale ghost tau_y faces")
      status = rdb_ocean_destroy(handle)
   end subroutine test_api_setters

   function cavity_nml(geometry_only) result(nml)
      !! The decomposition harness's `cavity_periodic` (under `ssp_rk2`, where the
      !! unexchanged ghost lags the owner by ~8e-2 W/m2; ~1e-7 under pred_corr): a 26 x 18, 20 km sigma
      !! basin, re-entrant in x, under a sloping ice-shelf draft with virtual
      !! melt, KPP live under the ice.  The shelf box sits against the wrap, so
      !! the cavity bands (`heat_cavity`/`salt_cavity`, written on physical
      !! cells only) differ across the seam unless the assembled flux is exchanged.
      !! `geometry_only`: the shelf without melt, component set off.
      logical, intent(in), optional :: geometry_only
      character(len=:), allocatable :: nml, melt

      melt = "[ocean.forcing]"//NL// &
             "enable_components = true"//NL// &
             "[ocean.cavity_melt]"//NL// &
             "enable = true"//NL// &
             'exchange_law = "const_gamma"'//NL// &
             "gamma_t = 2.2e-2"//NL// &
             "gamma_s = -1.0"//NL// &
             "cdrag_top = 2.5e-3"//NL// &
             'ice_conduction = "insulating"'//NL// &
             "s_ice = 0.0"//NL// &
             "far_field_depth = 10.0"//NL
      if (present(geometry_only)) then
         if (geometry_only) melt = "[ocean.forcing]"//NL//"enable_components = false"//NL
      end if
      nml = "[sim]"//NL// &
            'sim_type = "ocean"'//NL// &
            "[time]"//NL// &
            "t_end = 1.0e9"//NL// &
            "dt_fixed = 900.0"//NL// &
            "[nonhydrostatic]"//NL// &
            "nz_layers = 4"//NL// &
            "[tracer]"//NL// &
            "initial_salinity = 34.5"//NL// &
            "T_init_surface = 3.0"//NL// &
            "T_init_bottom = 1.0"//NL// &
            "[ocean.bt]"//NL// &
            "auto_n_inner = true"//NL// &
            'split_scheme = "ssp_rk2"'//NL// &
            "[ocean.hvisc]"//NL// &
            "nu_h = 200.0"//NL// &
            'lateral_closure = "smagorinsky"'//NL// &
            "smag_ah = true"//NL// &
            "[ocean.diag]"//NL// &
            "enabled = false"//NL// &
            "[grid]"//NL// &
            "nx = 26"//NL// &
            "ny = 18"//NL// &
            "nghost = 3"//NL// &
            "dx = 20000.0"//NL// &
            "dy = 20000.0"//NL// &
            "[physics]"//NL// &
            "coriolis_f = -1.409e-4"//NL// &
            "[vcoord]"//NL// &
            'vcoord_type = "sigma"'//NL// &
            "[ocean.topo]"//NL// &
            'topo_config = "seamount"'//NL// &
            "max_depth = 1000.0"//NL// &
            "edge_depth = 400.0"//NL// &
            "slope_scale = 80000.0"//NL// &
            'wind_config = "constant"'//NL// &
            "taux_magnitude = 0.05"//NL// &
            "[ocean.cavity_dyn]"//NL// &
            "enable = true"//NL// &
            'draft_config = "linear"'//NL// &
            "draft_depth = 500.0"//NL// &
            "draft_slope = -4.0e-4"//NL// &
            "draft_x0 = 0.0"//NL// &
            "draft_x1 = 380000.0"//NL// &
            "draft_y1 = 260000.0"//NL// &
            "h_min_cavity = 100.0"//NL// &
            melt// &
            "[ocean.tdrag]"//NL// &
            "enable = true"//NL// &
            'form = "quadratic"'//NL// &
            "cd = 2.5e-3"//NL// &
            "[ocean.pgf]"//NL// &
            'form = "fv_mom6"'//NL// &
            "p_top_in_bc = true"//NL// &
            "[ocean.eos]"//NL// &
            'eos = "linear"'//NL// &
            'tfreeze_set = "isomip"'//NL// &
            "[ocean.bc]"//NL// &
            'west = "periodic"'//NL// &
            'east = "periodic"'//NL// &
            'south = "wall"'//NL// &
            'north = "wall"'//NL// &
            "[output]"//NL// &
            "output_to_file = false"//NL
   end function cavity_nml

   subroutine test_ghost_cavity(error)
      !! Ice-shelf cavity, re-entrant in x: after the steps the ghost columns of
      !! `Q_heat`/`Q_salt` equal the wrapped interior.  Before the assembled-flux
      !! exchange the ghost differed by ~6e-2 W/m2 (3e-4 relative): the cavity
      !! bands are physical-span-only components and KPP reads the ghost flux.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXC = 26, NYC = 18
      type(c_ptr) :: handle, ptr
      integer(c_int) :: status, nx_p, ny_p, nz_p, ng, nxt, nyt, gen
      character(len=:), allocatable :: nml
      real(wp), pointer :: p2(:, :)
      real(wp) :: dh, ds, qmax, smax, hcmax
      type(ocean_handle_t), pointer :: h
      integer :: j, g, istep
      character(len=200) :: msg

      nml = cavity_nml()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "cavity: the config must build")
      if (allocated(error)) return
      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      call check(error, handle_check(handle, h) == HANDLE_OK, "cavity: handle")
      if (allocated(error)) return
      ! The ghost lags the owner by one thermo step while the melt spins up, so
      ! the worst mismatch is early: check after EVERY one of the first steps.
      dh = 0.0_wp
      qmax = 0.0_wp
      hcmax = 0.0_wp
      do istep = 1, 24
         status = rdb_ocean_step(handle, 1_c_int)
         call check(error, status == OCEAN_STATUS_OK, "cavity: the run must step cleanly")
         if (allocated(error)) return
         status = rdb_ocean_refresh_host(handle)
         !$omp target update from(h%state%surface_flux%heat_cavity)
         hcmax = max(hcmax, maxval(abs(h%state%surface_flux%heat_cavity(ng + 1:ng + NXC, ng + 1:ng + NYC))))
         status = rdb_ocean_get_q_heat_ptr(handle, ptr, nxt, nyt, gen)
         call c_f_pointer(ptr, p2, [nxt, nyt])
         qmax = max(qmax, maxval(abs(p2(ng + 1:ng + NXC, ng + 1:ng + NYC))))
         do j = ng + 1, ng + NYC
            do g = 1, ng
               dh = max(dh, abs(p2(g, j) - p2(g + NXC, j)), abs(p2(ng + NXC + g, j) - p2(ng + g, j)))
            end do
         end do
      end do
      call check(error, hcmax > 1.0_wp .and. qmax > 10.0_wp, &
                 "cavity: the melt heat flux is not live -- the case is vacuous")
      if (allocated(error)) return
      write (msg, "(a,es10.3,a,es10.3,a,es10.3)") "cavity: |dQ_heat| = ", dh, "  max|Q_heat| ", qmax, &
         "  max|heat_cavity| ", hcmax
      call check(error, dh <= 1.0e-12_wp*qmax, trim(msg)//" -- the ghost surface flux is not the "// &
                 "wrapped interior")
      if (allocated(error)) return
      status = rdb_ocean_get_q_salt_ptr(handle, ptr, nxt, nyt, gen)
      call c_f_pointer(ptr, p2, [nxt, nyt])
      smax = maxval(abs(p2(ng + 1:ng + NXC, ng + 1:ng + NYC)))
      ds = 0.0_wp
      do j = ng + 1, ng + NYC
         do g = 1, ng
            ds = max(ds, abs(p2(g, j) - p2(g + NXC, j)), abs(p2(ng + NXC + g, j) - p2(ng + g, j)))
         end do
      end do
      call check(error, smax > 0.0_wp .and. ds <= 1.0e-12_wp*smax, &
                 "cavity: the ghost Q_salt is not the wrapped interior (or the melt salt is zero)")
      status = rdb_ocean_destroy(handle)
   end subroutine test_ghost_cavity

   subroutine test_api_setters_cavity(error)
      !! Ice-shelf cavity: `rdb_ocean_set_heat_flux` / `_set_salt_flux` add the flux to `Q_heat` / `Q_salt`
      !! on the open cells, leave the covered cells (their melt flux) alone, right after the call and after
      !! the next assembly, and leave valid periodic ghosts.  No flux was configured, so an open cell's
      !! net flux is the caller's.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NXC = 26, NYC = 18
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      integer(c_int) :: status, nx_p, ny_p, nz_p, ng
      character(len=:), allocatable :: nml
      real(c_double) :: q(NXC, NYC), s(NXC, NYC)
      real(wp), allocatable :: melt_q(:, :), melt_s(:, :)
      integer :: i, j, pass

      nml = cavity_nml()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "cavity setter: the config must build")
      if (allocated(error)) return
      status = rdb_ocean_get_grid_info(handle, nx_p, ny_p, nz_p, ng)
      call check(error, handle_check(handle, h) == HANDLE_OK, "cavity setter: handle")
      if (allocated(error)) return
      status = rdb_ocean_step(handle, 3_c_int)
      status = rdb_ocean_refresh_host(handle)
      melt_q = h%state%surface_flux%Q_heat
      melt_s = h%state%surface_flux%Q_salt
      do j = 1, NYC
         do i = 1, NXC
            q(i, j) = 50.0_wp + real(i, wp) - 0.5_wp*real(j, wp)
            s(i, j) = 1.0e-3_wp*q(i, j)
         end do
      end do
      status = rdb_ocean_set_heat_flux(handle, q, int(NXC, c_int), int(NYC, c_int))
      call check(error, status == OCEAN_STATUS_OK, "cavity setter: set_heat_flux")
      if (allocated(error)) return
      status = rdb_ocean_set_salt_flux(handle, s, int(NXC, c_int), int(NYC, c_int))
      call check(error, status == OCEAN_STATUS_OK, "cavity setter: set_salt_flux")
      if (allocated(error)) return
      do pass = 1, 2
         if (pass == 2) then
            status = rdb_ocean_step(handle, 1_c_int)
            status = rdb_ocean_refresh_host(handle)
            !$omp target update from(h%state%surface_flux%heat_cavity, h%state%surface_flux%salt_cavity)
            melt_q = h%state%surface_flux%heat_cavity
            melt_s = h%state%surface_flux%salt_cavity
         end if
         call check_shelf_flux(error, "heat", h, h%state%surface_flux%Q_heat, melt_q, q)
         if (allocated(error)) return
         call check_shelf_flux(error, "salt", h, h%state%surface_flux%Q_salt, melt_s, s)
         if (allocated(error)) return
      end do
      status = rdb_ocean_destroy(handle)
   end subroutine test_api_setters_cavity

   subroutine check_shelf_flux(error, what, h, q_net, melt, given)
      !! Net flux of the cavity basin: `given` on the open cells, `melt` on the covered ones, and ghosts
      !! that are the wrapped interior.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: what
      type(ocean_handle_t), pointer, intent(in) :: h
      real(wp), intent(in) :: q_net(:, :), melt(:, :)
      real(c_double), intent(in) :: given(:, :)
      real(wp) :: open_err, shelf_err, ghost_err, tol
      integer :: i, j, g, ii, jj, ng, nxc, n_open, n_shelf

      ng = h%grid%nghost
      nxc = size(given, 1)
      open_err = 0.0_wp
      shelf_err = 0.0_wp
      ghost_err = 0.0_wp
      n_open = 0
      n_shelf = 0
      tol = 1.0e-12_wp*maxval(abs(given))
      associate (wet => h%state%multilayer%wet_mask, cover => h%state%metrics%cover_frac)
         do j = 1, size(given, 2)
            jj = ng + j
            do i = 1, nxc
               ii = ng + i
               if (wet(ii, jj) < 0.5_wp) cycle
               if (cover(ii, jj) > 0.5_wp) then
                  n_shelf = n_shelf + 1
                  shelf_err = max(shelf_err, abs(q_net(ii, jj) - melt(ii, jj)))
               else
                  n_open = n_open + 1
                  open_err = max(open_err, abs(q_net(ii, jj) - given(i, j)))
               end if
            end do
            do g = 1, ng
               ghost_err = max(ghost_err, abs(q_net(g, jj) - q_net(g + nxc, jj)))
            end do
         end do
      end associate
      call check(error, n_open > 0 .and. n_shelf > 0, "cavity setter: both kinds of cell exist")
      if (allocated(error)) return
      call check(error, open_err <= tol, "cavity setter, "//what//": open cells take the caller's flux")
      if (allocated(error)) return
      call check(error, shelf_err <= tol, "cavity setter, "//what//": covered cells keep the melt flux alone")
      if (allocated(error)) return
      call check(error, ghost_err == 0.0_wp, "cavity setter, "//what//": the ghosts are the wrapped interior")
   end subroutine check_shelf_flux

   subroutine shelf_run(error, where_to, tt, ss, cover, wet, qh, qs)
      !! Four steps of the geometry-only cavity, component set off.  Heat and salt flux given before the
      !! first step: none (`where_to` = 0), on the covered cells alone (1), or on every cell (2).
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: where_to
      real(wp), allocatable, intent(out) :: tt(:, :, :), ss(:, :, :), cover(:, :), wet(:, :), qh(:, :), qs(:, :)
      integer, parameter :: NXC = 26, NYC = 18
      type(c_ptr) :: handle
      type(ocean_handle_t), pointer :: h
      integer(c_int) :: status
      character(len=:), allocatable :: nml
      real(c_double) :: q(NXC, NYC)
      integer :: ng

      nml = cavity_nml(geometry_only=.true.)
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OCEAN_STATUS_OK, "cavity, components off: the config must build")
      if (allocated(error)) return
      call check(error, handle_check(handle, h) == HANDLE_OK, "cavity, components off: handle")
      if (allocated(error)) return
      ng = h%grid%nghost
      cover = h%state%metrics%cover_frac(ng + 1:ng + NXC, ng + 1:ng + NYC)
      wet = h%state%multilayer%wet_mask(ng + 1:ng + NXC, ng + 1:ng + NYC)
      if (where_to > 0) then
         q = 200.0_c_double
         if (where_to == 1) q = 200.0_c_double*cover
         status = rdb_ocean_set_heat_flux(handle, q, int(NXC, c_int), int(NYC, c_int))
         call check(error, status == OCEAN_STATUS_OK, "cavity, components off: set_heat_flux")
         if (allocated(error)) return
         status = rdb_ocean_set_salt_flux(handle, 1.0e-3_wp*q, int(NXC, c_int), int(NYC, c_int))
         call check(error, status == OCEAN_STATUS_OK, "cavity, components off: set_salt_flux")
         if (allocated(error)) return
      end if
      status = rdb_ocean_step(handle, 4_c_int)
      call check(error, status == OCEAN_STATUS_OK, "cavity, components off: step")
      if (allocated(error)) return
      status = rdb_ocean_refresh_host(handle)
      associate (ms => h%state%multilayer)
         tt = ms%tracers(ms%idx_temperature)%c(ng + 1:ng + NXC, ng + 1:ng + NYC, :)
         ss = ms%tracers(ms%idx_salinity)%c(ng + 1:ng + NXC, ng + 1:ng + NYC, :)
      end associate
      qh = h%state%surface_flux%Q_heat(ng + 1:ng + NXC, ng + 1:ng + NYC)
      qs = h%state%surface_flux%Q_salt(ng + 1:ng + NXC, ng + 1:ng + NYC)
      status = rdb_ocean_destroy(handle)
   end subroutine shelf_run

   subroutine test_api_setters_cavity_off(error)
      !! Geometry-only cavity, component set off, where only the setters can mask the shelf.  A flux given
      !! on covered cells alone changes no bit of T or S anywhere; one given everywhere is zero under the
      !! shelf, whole on the open cells, and does change T and S there.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: t0(:, :, :), s0(:, :, :), tt(:, :, :), ss(:, :, :)
      real(wp), allocatable :: cover(:, :), wet(:, :), qh(:, :), qs(:, :)
      logical, allocatable :: shelf(:, :), open_sea(:, :)
      integer :: k

      call shelf_run(error, 0, t0, s0, cover, wet, qh, qs)
      if (allocated(error)) return
      shelf = cover > 0.5_wp .and. wet > 0.5_wp
      open_sea = cover < 0.5_wp .and. wet > 0.5_wp
      call check(error, any(shelf) .and. any(open_sea), "cavity, components off: both kinds of cell exist")
      if (allocated(error)) return

      call shelf_run(error, 1, tt, ss, cover, wet, qh, qs)
      if (allocated(error)) return
      call check(error, all(tt == t0), "cavity, components off: heat given on the shelf leaves T alone")
      if (allocated(error)) return
      call check(error, all(ss == s0), "cavity, components off: salt given on the shelf leaves S alone")
      if (allocated(error)) return

      call shelf_run(error, 2, tt, ss, cover, wet, qh, qs)
      if (allocated(error)) return
      call check(error, all(qh == merge(0.0_wp, 200.0_wp, cover > 0.5_wp)), &
                 "cavity, components off: Q_heat is the given flux, zero under the shelf")
      if (allocated(error)) return
      call check(error, maxval(abs(qs), mask=shelf) == 0.0_wp .and. minval(qs, mask=open_sea) > 0.1_wp, &
                 "cavity, components off: Q_salt is the given flux, zero under the shelf")
      if (allocated(error)) return
      k = size(tt, 3)
      call check(error, any(tt(:, :, k) /= t0(:, :, k) .and. open_sea) .and. &
                 any(ss(:, :, k) /= s0(:, :, k) .and. open_sea), &
                 "cavity, components off: the open cells take the flux")
   end subroutine test_api_setters_cavity_off

   subroutine write_flux_files()
      !! The atmosphere plus the data-override heat / salt files (wavenumber 2
      !! in x: period 8 cells, so a half-period roll leaves them unchanged).
      call write_atm_file(ATM_FILE, ATM_LIST)
      call write_field_file(HEAT_FILE, -800.0_wp, 0.3_wp)
      call write_field_file(SALT_FILE, 2.0e-4_wp, 0.5_wp)
   end subroutine write_flux_files

   subroutine write_field_file(path, mean, rel)
      !! `field(x, y, time) = mean*(1 + rel*sin(2*pi*2*(i - 1/2)/NX))*(1 + 0.02*j)`,
      !! two records (identical), time axis 0 and 1e6 s.
      character(len=*), intent(in) :: path
      real(wp), intent(in) :: mean, rel
      real(wp), parameter :: PI = 3.14159265358979323846_wp
      real(wp) :: f(NX, NY, 2)
      integer :: ncid, dx_, dy_, dt_, vf, vt, i, j, k, ierr

      do k = 1, 2
         do j = 1, NY
            do i = 1, NX
               f(i, j, k) = mean*(1.0_wp + rel*sin(2.0_wp*PI*2.0_wp*(real(i, wp) - 0.5_wp)/real(NX, wp)))* &
                            (1.0_wp + 0.02_wp*real(j, wp))
            end do
         end do
      end do
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "x", NX, dx_)
      call nc_def_dim(ncid, "y", NY, dy_)
      call nc_def_dim(ncid, "time", 2, dt_)
      call nc_def_var_3d(ncid, "field", [dx_, dy_, dt_], vf)
      call rdb_def_var_1d(ncid, "time", dt_, vt)
      call nc_enddef(ncid)
      ierr = nf90_put_var(ncid, vf, f)
      call rdb_put_var_1d(ncid, vt, [0.0_wp, 1.0e6_wp])
      call nc_close(ncid)
   end subroutine write_field_file

   subroutine write_atm_file(path, listname)
      !! One global 10-degree lon-lat file, five 3-hourly time records (the coszen shortwave interpolation needs >= 3 at interval centres), the nine CMOR
      !! names: a COLD (255 K) DRY atmosphere with a zonal wavenumber-2
      !! structure (period 180 degrees, so a half-period roll of the model
      !! domain sees the identical atmosphere) and a meridional dependence.
      character(len=*), intent(in) :: path, listname
      integer, parameter :: NLON = 36, NLAT = 18, NREC = 5
      real(wp), parameter :: PI = 3.14159265358979323846_wp
      character(len=4), parameter :: VN(9) = [character(len=4) :: "tas", "huss", "uas", &
                                                                                       "vas", "psl", "rlds", "rsds", "prra", "prsn"]
      real(wp) :: lon(NLON), lat(NLAT), lonb(2, NLON), latb(2, NLAT), tax(NREC), f(NLON, NLAT, NREC)
      real(wp) :: sx, sy, dlo, dla
      integer :: ncid, dlon_, dlat_, dbnd, dtim, vlon, vlat, vlonb, vlatb, vtim, vf(9)
      integer :: v, i, j, k, ierr, u

      dlo = 360.0_wp/real(NLON, wp)
      dla = 180.0_wp/real(NLAT, wp)
      do i = 1, NLON
         lonb(1, i) = dlo*real(i - 1, wp)
         lonb(2, i) = dlo*real(i, wp)
         lon(i) = 0.5_wp*(lonb(1, i) + lonb(2, i))
      end do
      do j = 1, NLAT
         latb(1, j) = -90.0_wp + dla*real(j - 1, wp)
         latb(2, j) = -90.0_wp + dla*real(j, wp)
         lat(j) = 0.5_wp*(latb(1, j) + latb(2, j))
      end do
      tax = [0.9375_wp, 1.0625_wp, 1.1875_wp, 1.3125_wp, 1.4375_wp]  ! 3-hourly, stamped at the interval centres
      call nc_create_file(path, ncid)
      call nc_def_dim(ncid, "lon", NLON, dlon_)
      call nc_def_dim(ncid, "lat", NLAT, dlat_)
      call nc_def_dim(ncid, "bnds", 2, dbnd)
      call nc_def_dim(ncid, "time", NREC, dtim)
      call rdb_def_var_1d(ncid, "lon", dlon_, vlon)
      call rdb_def_var_1d(ncid, "lat", dlat_, vlat)
      call nc_def_var_2d(ncid, "lon_bnds", [dbnd, dlon_], vlonb)
      call nc_def_var_2d(ncid, "lat_bnds", [dbnd, dlat_], vlatb)
      call rdb_def_var_1d(ncid, "time", dtim, vtim)
      call nc_put_att(ncid, vtim, "units", "days since 2000-06-20 00:00:00")
      do v = 1, 9
         call nc_def_var_3d(ncid, trim(VN(v)), [dlon_, dlat_, dtim], vf(v))
      end do
      call nc_enddef(ncid)
      call rdb_put_var_1d(ncid, vlon, lon)
      call rdb_put_var_1d(ncid, vlat, lat)
      ierr = nf90_put_var(ncid, vlonb, lonb)
      ierr = nf90_put_var(ncid, vlatb, latb)
      call rdb_put_var_1d(ncid, vtim, tax)
      do v = 1, 9
         do k = 1, NREC
            do j = 1, NLAT
               do i = 1, NLON
                  sx = sin(2.0_wp*PI*lon(i)/180.0_wp + 0.3_wp)
                  sy = cos(2.0_wp*PI*lat(j)/29.0_wp - 0.5_wp)
                  select case (v)
                  case (1)
                     f(i, j, k) = 255.0_wp + 4.0_wp*sx + 0.15_wp*(lat(j) - 20.0_wp)
                  case (2)
                     f(i, j, k) = 6.0e-4_wp*(1.0_wp + 0.2_wp*sy + 0.1_wp*sx)
                  case (3)
                     f(i, j, k) = 6.0_wp + 4.0_wp*sx + 0.05_wp*(lat(j) - 20.0_wp)
                  case (4)
                     f(i, j, k) = -3.0_wp + 3.0_wp*sy + 2.0_wp*sx
                  case (5)
                     f(i, j, k) = 1.01e5_wp - 300.0_wp*sx + 5.0_wp*lat(j)
                  case (6)
                     f(i, j, k) = 200.0_wp + 15.0_wp*sy + 20.0_wp*sx
                  case (7)
                     f(i, j, k) = 180.0_wp + 40.0_wp*sx*sy + 0.5_wp*lat(j)
                  case (8)
                     f(i, j, k) = 2.0e-5_wp*(1.0_wp + 0.5_wp*sx)
                  case default
                     f(i, j, k) = 1.0e-6_wp*(1.0_wp + 0.5_wp*sy)
                  end select
               end do
            end do
         end do
         ierr = nf90_put_var(ncid, vf(v), f)
      end do
      call nc_close(ncid)
      open (newunit=u, file=listname, status='replace', action='write')
      write (u, '(a)') trim(path)
      close (u)
   end subroutine write_atm_file

end module test_ocean_surface_flux_seam
