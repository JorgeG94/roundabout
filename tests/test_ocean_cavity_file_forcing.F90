!! Surface forcing beside an ice-shelf cavity (`[ocean.dataovr]` files and the bulk formulae with
!! `[ocean.cavity_dyn]`), stepped through the production `engine_*` sequence on one rank.
!!
!! The rule under test: no wind, rain, evaporation, radiation or file heat reaches the water under the shelf;
!! runoff that a file puts there does, in full (`[ocean.forcing] runoff_under_shelf`).
!!
!! Geometry: a closed 24 x 16 box (400 m, 20 km cells) whose south-west corner (8 x 10 cells) lies under a flat
!! 100 m draft. Every forcing file covers the whole box, shelf included.
!!
!! Cases (each names the mutation that trips it):
!!   * `file_wind_*`, `bulk_wind_*`  a wind that changes in time, from files or the bulk formulae, without and with
!!                           sea ice: exactly zero on every face touching the shelf after every update: do not
!!                           pass the cover to the seam refresh of that writer.
!!   * `seam_mask`           the seam refresh with a cover, periodic and folded: outermost faces included: mask last.
!!   * `rain_heat_kept_out`, `cice_files`  heat, salt, evaporation and rain files leave the assembled flux under the
!!                           shelf zero: drop the open fraction from the virtual salt step or from the assembler.
!!   * `direct_files`        heat and salt files without the flux components: drop the mask after the read.
!!   * `runoff_conserve*`, `runoff_mom6*`  heat, salt and volume close with runoff and icebergs under the shelf: mask
!!                           the runoff; keep or drop the latent term in the wrong place; without melt: no heat latch.
!!   * `runoff_modes_differ` same water, heat differing by exactly the latent term.
!!   * `runoff_zfixed`       with empty layers above the ice base the runoff enters the first live layer: mask it.
!!   * `runoff_grounded`     runoff in a column the shelf grounds stops the run, and the message says so.
!!   * `config`              the option's default and values, and what is accepted.
module test_ocean_cavity_file_forcing
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_config, only: config_t, read_config_from_toml_string, validate_config
   use rdb_ice_enthalpy, only: ICE_LAT_FUS
   use rdb_ocean_engine, only: ocean_engine_t, engine_setup, engine_enter_data, &
                               engine_step, engine_step_ice, engine_step_finalize, &
                               engine_exit_data, engine_teardown
   use rdb_ocean_surface_flux, only: parse_runoff_under_shelf, ROF_SHELF_CONSERVE, ROF_SHELF_MOM6, &
                                     ROF_SHELF_INVALID
   use rdb_ocean_status, only: OCEAN_STATUS_OK, OCEAN_STATUS_ERR_SETUP
   use rdb_error_ring, only: error_ring_get, ERROR_RING_MSG_LEN
   use rdb_ocean_console_stats, only: compute_total_h, compute_total_tracer
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_halo_state, only: ocean_seam_refresh_surface_stress
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy
   use rdb_ocean_boundary_types, only: ocean_bc_state_t
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_grid, only: hgrid_t
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles
   use rdb_io_netcdf, only: nc_create_file, nc_close, nc_def_dim, nc_def_var_3d, &
                            rdb_def_var_1d, nc_enddef, rdb_put_var_1d
   use netcdf, only: nf90_put_var, NF90_NOERR
   use test_cice_synth_atm, only: write_synth_atm, remove_synth_atm
   implicit none
   private

   public :: collect_ocean_cavity_file_forcing_tests

   character(len=*), parameter :: NL = new_line("a")
   integer, parameter :: NXP = 24, NYP = 16
   real(wp), parameter :: DT = 600.0_wp
   integer, parameter :: RATIO = 2
      !! `[ocean.vmix] dt_therm_ratio` of every case.
   real(wp), parameter :: TAU_REC(3) = [0.05_wp, 0.20_wp, 0.11_wp]
      !! Zonal stress of the file at `TIME_REC` [N/m2]; the meridional file holds minus half of it.
   real(wp), parameter :: TIME_REC(3) = [0.0_wp, 2400.0_wp, 1.0e6_wp]
   real(wp), parameter :: HEAT = 150.0_wp, SALT = 1.0e-6_wp, RAIN = 5.0e-5_wp, EVAP = -2.0e-5_wp
      !! Whole-box file values [W/m2, kg m-2 s-1].
   real(wp), parameter :: R_LIQ = 1.0e-3_wp, R_FRZ = 5.0e-4_wp
      !! Runoff and iceberg melt [kg m-2 s-1] in the cells below.
   integer, parameter :: LIQ_SHELF(2) = [4, 5], FRZ_SHELF(2) = [5, 6], LIQ_OPEN(2) = [20, 12], FRZ_OPEN(2) = [18, 4]
      !! Owned cells (x, y) that get them.
   real(wp), parameter :: S_INIT = 34.0_wp
   integer, parameter :: NXS = 12, NYS = 8
      !! Owned cells of the seam test.
   character(len=*), parameter :: F_TAUX = "tcff_taux.nc", F_TAUY = "tcff_tauy.nc", F_HEAT = "tcff_heat.nc", &
                                  F_SALT = "tcff_salt.nc", F_RAIN = "tcff_rain.nc", F_EVAP = "tcff_evap.nc", &
                                  F_LIQ = "tcff_liq.nc", F_FRZ = "tcff_frz.nc", F_GND = "tcff_gnd.nc", &
                                  F_GND_FRZ = "tcff_gnd_frz.nc"
   character(len=*), parameter :: FN_ATM = "tcff_atm.nc", FN_LST = "tcff_atm.lst"
   character(len=*), parameter :: COMP = "enable_components = true"//NL
   character(len=*), parameter :: VIRT = COMP//'freshwater = "virtual"'//NL
   character(len=*), parameter :: K_WIND = 'tau_x_file = "'//F_TAUX//'"'//NL//'tau_x_var = "field"'//NL// &
                                  'tau_y_file = "'//F_TAUY//'"'//NL//'tau_y_var = "field"'//NL
   character(len=*), parameter :: K_HEAT = 'heat_file = "'//F_HEAT//'"'//NL//'heat_var = "field"'//NL
   character(len=*), parameter :: K_SALT = 'salt_file = "'//F_SALT//'"'//NL//'salt_var = "field"'//NL
   character(len=*), parameter :: K_RAIN = 'lprec_file = "'//F_RAIN//'"'//NL//'lprec_var = "field"'//NL
   character(len=*), parameter :: K_EVAP = 'evap_file = "'//F_EVAP//'"'//NL//'evap_var = "field"'//NL
   character(len=*), parameter :: K_LIQ = 'lrunoff_file = "'//F_LIQ//'"'//NL//'lrunoff_var = "field"'//NL
   character(len=*), parameter :: K_FRZ = 'frunoff_file = "'//F_FRZ//'"'//NL//'frunoff_var = "field"'//NL
   logical, save :: comm_inited = .false.
      !! One-shot guard for the comm env bring-up (shared per-test main finalises it).

contains

   subroutine collect_ocean_cavity_file_forcing_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("config", test_config), &
                  new_unittest("file_wind_no_ice", test_file_wind_no_ice), &
                  new_unittest("file_wind_sis2", test_file_wind_sis2), &
                  new_unittest("bulk_wind_no_ice", test_bulk_wind_no_ice), &
                  new_unittest("bulk_wind_cice", test_bulk_wind_cice), &
                  new_unittest("seam_mask", test_seam_mask), &
                  new_unittest("rain_heat_kept_out", test_rain_heat_kept_out), &
                  new_unittest("cice_files", test_cice_files), &
                  new_unittest("direct_files", test_direct_files), &
                  new_unittest("runoff_conserve", test_runoff_conserve), &
                  new_unittest("runoff_mom6", test_runoff_mom6), &
                  new_unittest("runoff_conserve_no_melt", test_runoff_conserve_no_melt), &
                  new_unittest("runoff_mom6_no_melt", test_runoff_mom6_no_melt), &
                  new_unittest("runoff_conserve_mass_melt", test_runoff_conserve_mass_melt), &
                  new_unittest("runoff_modes_differ", test_runoff_modes_differ), &
                  new_unittest("runoff_zfixed", test_runoff_zfixed), &
                  new_unittest("runoff_grounded", test_runoff_grounded) &
                  ]
   end subroutine collect_ocean_cavity_file_forcing_tests

   ! ------------------------------------------------------------------
   ! forcing files
   ! ------------------------------------------------------------------

   subroutine write_field_file(filename, nx, ny, nt, t_axis, f)
      !! `field(x, y, time)` and a `time` coordinate, the layout the reader requires.
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nx, ny, nt
      real(wp), intent(in) :: t_axis(nt), f(nx, ny, nt)
      integer :: ncid, dim_x, dim_y, dim_t, vid_f, vid_t

      call nc_create_file(filename, ncid)
      call nc_def_dim(ncid, "x", nx, dim_x)
      call nc_def_dim(ncid, "y", ny, dim_y)
      call nc_def_dim(ncid, "time", nt, dim_t)
      call nc_def_var_3d(ncid, "field", [dim_x, dim_y, dim_t], vid_f)
      call rdb_def_var_1d(ncid, "time", dim_t, vid_t)
      call nc_enddef(ncid)
      if (nf90_put_var(ncid, vid_f, f) /= NF90_NOERR) error stop "test_ocean_cavity_file_forcing: write failed"
      call rdb_put_var_1d(ncid, vid_t, t_axis)
      call nc_close(ncid)
   end subroutine write_field_file

   subroutine write_uniform(filename, nx, ny, values)
      !! A field uniform in space with one value per record of `TIME_REC`.
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nx, ny
      real(wp), intent(in) :: values(3)
      real(wp) :: f(nx, ny, 3)
      integer :: n
      do n = 1, 3
         f(:, :, n) = values(n)
      end do
      call write_field_file(filename, nx, ny, 3, TIME_REC, f)
   end subroutine write_uniform

   subroutine write_points(filename, a, b, val)
      !! `val` in the owned cells `a` and `b`, zero elsewhere, constant in time.
      character(len=*), intent(in) :: filename
      integer, intent(in) :: a(2), b(2)
      real(wp), intent(in) :: val
      real(wp) :: f(NXP, NYP, 3)
      f = 0.0_wp
      f(a(1), a(2), :) = val
      f(b(1), b(2), :) = val
      call write_field_file(filename, NXP, NYP, 3, TIME_REC, f)
   end subroutine write_points

   subroutine write_files()
      call write_uniform(F_TAUX, NXP + 1, NYP, TAU_REC)
      call write_uniform(F_TAUY, NXP, NYP + 1, -0.5_wp*TAU_REC)
      call write_uniform(F_HEAT, NXP, NYP, [HEAT, HEAT, HEAT])
      call write_uniform(F_SALT, NXP, NYP, [SALT, SALT, SALT])
      call write_uniform(F_RAIN, NXP, NYP, [RAIN, RAIN, RAIN])
      call write_uniform(F_EVAP, NXP, NYP, [EVAP, EVAP, EVAP])
      call write_points(F_LIQ, LIQ_SHELF, LIQ_OPEN, R_LIQ)
      call write_points(F_FRZ, FRZ_SHELF, FRZ_OPEN, R_FRZ)
   end subroutine write_files

   ! ------------------------------------------------------------------
   ! input and engine plumbing
   ! ------------------------------------------------------------------

   function case_nml(forcing, files, ice, melt, zfixed, atm, melt_mass, grounded) result(nml)
      !! The case text.
      character(len=*), intent(in) :: forcing
         !! The lines of `[ocean.forcing]`.
      character(len=*), intent(in) :: files
         !! The tag lines of `[ocean.dataovr]`; empty: no such table.
      character(len=*), intent(in) :: ice
         !! "none", "sis2" (no ice dynamics) or "cice".
      logical, intent(in) :: melt
      logical, intent(in), optional :: zfixed
         !! Eight `z_fixed` layers of 50 m under a 130 m draft: two empty ones and one of 20 m below the ice.
         !! Default four sigma layers, 100 m draft.
      logical, intent(in), optional :: atm
         !! Prescribed atmosphere and bulk formulae on a 0.25 degree spherical box.
      logical, intent(in), optional :: melt_mass
         !! With `melt`: the meltwater adds volume.
      logical, intent(in), optional :: grounded
         !! A draft falling eastwards from 330 m: the westernmost column of the shelf, 70 m of water, grounds.
         !! And an island (cells 11-14 x 7-10) in the open water.
      character(len=:), allocatable :: nml, topo, grid, time, phys, draft, vc, vmix, nzl, cice_atm, depth, slope
      character(len=5), parameter :: FIELD(9) = [character(len=5) :: &
                                                 "tas", "huss", "uas", "vas", "psl", "rlds", "rsds", "prra", "prsn"]
      logical :: with_z, with_atm, with_mass
      integer :: k

      with_mass = .false.
      if (present(melt_mass)) with_mass = melt_mass
      with_z = .false.
      if (present(zfixed)) with_z = zfixed
      with_atm = .false.
      if (present(atm)) with_atm = atm

      time = "t_end = 864000.0"//NL//"dt_fixed = 600.0"//NL
      grid = "dx = 20000.0"//NL//"dy = 20000.0"//NL
      phys = "coriolis_f = -1.4e-4"//NL//"wind_stress_x = -0.1"//NL//"wind_stress_y = -0.06"//NL
      draft = "draft_x1 = 160000.0"//NL//"draft_y1 = 200000.0"//NL
      depth = "100.0"
      cice_atm = "[ocean.ice_atm]"//NL//"uni_tas = 255.0"//NL//"uni_rlds = 180.0"//NL// &
                 "uni_uas = -14.0"//NL//"uni_vas = -10.0"//NL
      if (with_atm) then
         ! the same 8 x 10 cells under the shelf: 0.25 degree is 27.8 km
         time = time//'start_date = "2000-01-01"'//NL
         grid = "dx = 0.25"//NL//"dy = 0.25"//NL
         phys = "wind_stress_x = 0.0"//NL//"wind_stress_y = 0.0"//NL
         draft = "draft_x1 = 222000.0"//NL//"draft_y1 = 278000.0"//NL
         cice_atm = ""
      end if
      nzl = "4"
      vc = 'vcoord_type = "sigma"'//NL
      vmix = "dt_therm_ratio = 2"//NL
      if (with_z) then
         nzl = "8"
         vc = 'vcoord_type = "z_fixed"'//NL//"zfixed_closed_faces = true"//NL
         vmix = vmix//"use_kpp = false"//NL
         depth = "130.0"
      end if
      slope = "0.0"
      topo = 'topo_config = "flat"'//NL
      if (present(grounded)) then
         if (grounded) then
            depth = "350.0"
            slope = "-2.0e-3"
            topo = 'topo_config = "island"'//NL//"slope_scale = 0.1"//NL
         end if
      end if

      nml = "[sim]"//NL//'sim_type = "ocean"'//NL// &
            "[time]"//NL//time// &
            "[nonhydrostatic]"//NL//"nz_layers = "//nzl//NL// &
            "[tracer]"//NL//"initial_temperature = -1.0"//NL//"initial_salinity = 34.0"//NL// &
            "T_init_surface = -1.0"//NL//"T_init_bottom = -1.0"//NL// &
            "[ocean.bt]"//NL//"auto_n_inner = true"//NL// &
            "[ocean.hvisc]"//NL//"nu_h = 200.0"//NL// &
            "[ocean.diag]"//NL//"enabled = false"//NL// &
            "[grid]"//NL//"nx = 24"//NL//"ny = 16"//NL//"nghost = 3"//NL//grid// &
            "[physics]"//NL//phys// &
            "[vcoord]"//NL//vc// &
            "[ocean.topo]"//NL//topo//"max_depth = 400.0"//NL// &
            "[ocean.thermo]"//NL//"enable_thermodynamics = true"//NL// &
            "[ocean.forcing]"//NL//forcing// &
            "[ocean.vmix]"//NL//vmix// &
            "[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
            "[ocean.eos]"//NL//'eos = "linear"'//NL//'tfreeze_set = "isomip"'//NL// &
            "[ocean.bc]"//NL//'west = "wall"'//NL//'east = "wall"'//NL// &
            'south = "wall"'//NL//'north = "wall"'//NL// &
            "[output]"//NL//"output_to_file = false"//NL// &
            "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "linear"'//NL// &
            "draft_depth = "//depth//NL//"draft_slope = "//slope//NL//"draft_x0 = 0.0"//NL//draft// &
            "h_min_cavity = 100.0"//NL// &
            "[ocean.tdrag]"//NL//"enable = true"//NL//'form = "quadratic"'//NL//"cd = 2.5e-3"//NL
      if (melt) nml = nml// &
                      "[ocean.cavity_melt]"//NL//"enable = true"//NL//'exchange_law = "const_gamma"'//NL// &
                      "gamma_t = 2.2e-2"//NL//"gamma_s = -1.0"//NL//"cdrag_top = 2.5e-3"//NL// &
                      "s_ice = 0.0"//NL//"far_field_depth = 10.0"//NL
      if (melt .and. with_mass) nml = nml//'freshwater = "mass"'//NL
      if (len(files) > 0) nml = nml//"[ocean.dataovr]"//NL//"enable = true"//NL//files
      if (with_atm) then
         nml = nml//"[ocean.atm_forcing]"//NL//"enable = true"//NL//'sw_interp = "linear"'//NL// &
               'fluxes_regrid = "bilinear"'//NL//'time_mode = "interannual"'//NL//"wind_relative = false"//NL
         do k = 1, size(FIELD)
            nml = nml//"filelist_"//trim(FIELD(k))//' = "'//FN_LST//'"'//NL
         end do
         nml = nml//"[ocean.bulk_flux]"//NL//"enable = true"//NL// &
               "[ocean.grid]"//NL//'grid_config = "spherical"'//NL//"lon_west = 20.0"//NL// &
               "lat_south = 70.0"//NL//"rad_earth = 6.371e6"//NL//'coriolis_scheme = "planetary"'//NL
      end if
      select case (ice)
      case ("none")
         continue
      case ("sis2")
         nml = nml//"[ocean.ice]"//NL//"enable = true"//NL//'scheme = "sis2"'//NL// &
               "ncat = 5"//NL//"nk_ice = 2"//NL//"hfreeze = 10.0"//NL//"transport = true"//NL// &
               "adv_substeps = 2"//NL//"air_temp = -20.0"//NL//"restore_lambda = 15.0"//NL
      case ("cice")
         nml = nml//"[ocean.ice]"//NL//"enable = true"//NL//'scheme = "cice"'//NL// &
               "ncat = 5"//NL//"nilyr = 4"//NL//"hfreeze = 10.0"//NL//"dynamics = true"//NL//"transport = true"//NL// &
               "[ocean.ice_thermo]"//NL//"update_ocn_f = true"//NL// &
               "[ocean.ice_dyn]"//NL//'advection = "remap"'//NL//"ndte = 40"//NL//cice_atm
      case default
         error stop "test_ocean_cavity_file_forcing: unknown sea-ice case"
      end select
      if (ice /= "none") nml = nml// &
                               "[ocean.ice_ic]"//NL//'conc_config = "uniform"'//NL//"h_ice = 1.0"//NL// &
                               "conc = 0.5"//NL//"h_snow = 0.1"//NL//"t_ice = -8.0"//NL
   end function case_nml

   subroutine ensure_comm()
      if (.not. comm_inited) then
         call comm_env_init()
         call comm_env_setup_roles(.false.)
         comm_inited = .true.
      end if
   end subroutine ensure_comm

   subroutine make_engine(engine, cfg, nml, ok)
      type(ocean_engine_t), intent(inout) :: engine
      type(config_t), intent(inout) :: cfg
      character(len=*), intent(in) :: nml
      logical, intent(out) :: ok
      integer :: ierr

      ok = .false.
      call ensure_comm()
      call write_files()
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call validate_config(cfg, ierr=ierr)
      if (ierr /= OCEAN_STATUS_OK) return
      call engine_setup(engine, cfg, ierr)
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

   pure function abs_or_huge(x) result(r)
      !! `|x|`, or `huge` when `x` is not finite, so a NaN cannot pass a `max`.
      real(wp), intent(in) :: x
      real(wp) :: r
      if (ieee_is_finite(x)) then
         r = abs(x)
      else
         r = huge(1.0_wp)
      end if
   end function abs_or_huge

   ! ------------------------------------------------------------------
   ! wind
   ! ------------------------------------------------------------------

   subroutine check_wind_off(error, engine, when, tau_open)
      !! Exactly no stress on the faces touching the shelf (ghosts included) and in its owned cells.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), intent(inout), target :: engine
      character(len=*), intent(in) :: when
      real(wp), intent(out) :: tau_open
         !! Zonal stress on one face far from the shelf and from the walls.
      real(wp) :: m
      integer :: i, j, ng, ncov

      !$omp target update from(engine%state%surface_stress%tau_x, engine%state%surface_stress%tau_y)
      !$omp target update from(engine%state%surface_stress%stress_mag)
      ng = engine%grid%nghost
      m = 0.0_wp
      ncov = 0
      associate (cov => engine%state%metrics%cover_frac, ss => engine%state%surface_stress)
         do j = 1, size(cov, 2)
            do i = 2, size(cov, 1)
               if (max(cov(i - 1, j), cov(i, j)) > 0.5_wp) m = max(m, abs_or_huge(ss%tau_x(i, j)))
            end do
         end do
         do j = 2, size(cov, 2)
            do i = 1, size(cov, 1)
               if (max(cov(i, j - 1), cov(i, j)) > 0.5_wp) m = max(m, abs_or_huge(ss%tau_y(i, j)))
            end do
         end do
         do j = ng + 1, ng + NYP
            do i = ng + 1, ng + NXP
               if (cov(i, j) < 0.5_wp) cycle
               ncov = ncov + 1
               m = max(m, abs_or_huge(ss%stress_mag(i, j)))
            end do
         end do
         tau_open = ss%tau_x(ng + 18, ng + 13)
      end associate
      call check(error, ncov == 80, when//": 8 x 10 cells are covered")
      if (allocated(error)) return
      call check(error, m == 0.0_wp, when//": no wind on a face or cell of the shelf")
   end subroutine check_wind_off

   subroutine wind_case(error, nml, label, from_file)
      !! Six steps; the stress is looked at after `engine_step` (what the ocean was driven with) and at the end
      !! of the step (what a later reader sees).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml, label
      logical, intent(in) :: from_file
         !! The open-water stress must be the file's: the last step has read its third record.
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, a, b, first
      integer :: n, ierr
      logical :: ok

      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, label//": engine setup")
      if (allocated(error)) return
      t = 0.0_wp
      first = 0.0_wp
      a = 0.0_wp
      run: block
         do n = 1, 6
            call engine_step(engine, DT, t, ierr=ierr)
            call check(error, ierr == OCEAN_STATUS_OK, label//": the step ran")
            if (allocated(error)) exit run
            call check_wind_off(error, engine, label//", after the ocean step", a)
            if (allocated(error)) exit run
            call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
            if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
            call check(error, ierr == OCEAN_STATUS_OK, label//": the step was finalized")
            if (allocated(error)) exit run
            call check_wind_off(error, engine, label//", at the end of the step", b)
            if (allocated(error)) exit run
            if (n == 1) first = a
            t = t + DT
         end do
         write (*, '(3a,2(1x,es11.4))') "  ", label, ": open-water stress, first and last step", first, a
         call check(error, abs(a) > 1.0e-4_wp, label//": the open ocean has wind")
         if (allocated(error)) exit run
         call check(error, abs(a - first) > 1.0e-6_wp, label//": and it changes in time")
         if (allocated(error)) exit run
         if (from_file) then
            call check(error, first > 0.9_wp*TAU_REC(1) .and. a > first .and. a < 1.01_wp*TAU_REC(2), &
                       label//": the open-water stress is the file's")
         end if
      end block run
      call finish_engine(engine)
   end subroutine wind_case

   subroutine test_file_wind_no_ice(error)
      type(error_type), allocatable, intent(out) :: error
      call wind_case(error, case_nml(COMP, K_WIND, "none", .true.), "file wind, no sea ice", .true.)
   end subroutine test_file_wind_no_ice

   subroutine test_file_wind_sis2(error)
      type(error_type), allocatable, intent(out) :: error
      call wind_case(error, case_nml(COMP, K_WIND, "sis2", .true.), "file wind, SIS2", .true.)
   end subroutine test_file_wind_sis2

   subroutine test_bulk_wind_no_ice(error)
      type(error_type), allocatable, intent(out) :: error
      call write_synth_atm("cold", FN_ATM, FN_LST)
      call wind_case(error, case_nml(COMP, "", "none", .true., atm=.true.), "bulk wind, no sea ice", .false.)
      call remove_synth_atm(FN_ATM, FN_LST)
   end subroutine test_bulk_wind_no_ice

   subroutine test_bulk_wind_cice(error)
      type(error_type), allocatable, intent(out) :: error
      call write_synth_atm("cold", FN_ATM, FN_LST)
      call wind_case(error, case_nml(VIRT, 'time_mode = "static"'//NL//K_LIQ//K_FRZ, "cice", .true., atm=.true.), &
                     "bulk wind, CICE", .false.)
      if (.not. allocated(error)) then
         call shelf_flux_case(error, case_nml(VIRT, 'time_mode = "static"'//NL//K_LIQ//K_FRZ, "cice", .true., &
                                              atm=.true.), "bulk formulae and runoff, CICE", .true.)
      end if
      call remove_synth_atm(FN_ATM, FN_LST)
   end subroutine test_bulk_wind_cice

   pure function seam_cover(ip, jp, wrap_y, fold) result(c)
      !! Cover of the seam test at physical cell (ip, jp), ghost indices included: periodic in x, periodic or
      !! folded or closed in y. Covered: 1:3 x 4:NYS (west edge, north edge) and one cell near the east edge.
      integer, intent(in) :: ip, jp
      logical, intent(in) :: wrap_y, fold
      real(wp) :: c
      integer :: i, j

      i = ip
      j = jp
      if (fold .and. j > NYS) then
         i = NXS + 1 - i
         j = 2*NYS + 1 - j
      end if
      i = modulo(i - 1, NXS) + 1
      if (wrap_y) j = modulo(j - 1, NYS) + 1
      c = 0.0_wp
      if (j < 1 .or. j > NYS) return
      if (i <= 3 .and. j >= 4) c = 1.0_wp
      if (i == NXS - 2 .and. j == 2) c = 1.0_wp
   end function seam_cover

   subroutine seam_case(error, label, wrap_y, fold)
      !! The refreshed pair with a cover is the refreshed pair without one times the open share of each face,
      !! on EVERY face of the arrays, the outermost ones included; `stress_mag` belongs to that pair.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      logical, intent(in) :: wrap_y, fold
      integer, parameter :: NG = 3
      type(hgrid_t) :: grid
      type(ocean_bc_state_t) :: bc
      type(decomp_t) :: decomp
      type(ocean_surface_stress_t) :: ss, raw
      real(wp), allocatable :: cover(:, :), ex(:, :), ey(:, :)
      real(wp) :: e_tau, e_mag, m
      integer :: i, j, nx, ny, n_rim

      call ensure_comm()
      call grid%init(NXS, NYS, NG, 1.0_wp, 1.0_wp)
      call decomp_init(decomp, NXS, NYS, 1, 1, 0)
      call ocean_halo_init(decomp, NG, .true., wrap_y)
      bc%periodic_x = .true.
      bc%periodic_y = wrap_y
      bc%north_fold = fold
      nx = grid%nx_total
      ny = grid%ny_total
      call ss%init(grid)
      call raw%init(grid)
      do j = 1, ny
         do i = 1, nx + 1
            ss%tau_x(i, j) = 0.1_wp + 0.01_wp*real(i, wp) + 0.003_wp*real(j, wp)
         end do
      end do
      do j = 1, ny + 1
         do i = 1, nx
            ss%tau_y(i, j) = -0.2_wp + 0.004_wp*real(i, wp) - 0.02_wp*real(j, wp)
         end do
      end do
      raw%tau_x = ss%tau_x
      raw%tau_y = ss%tau_y
      allocate (cover(nx, ny), ex(nx + 1, ny), ey(nx, ny + 1))
      do j = 1, ny
         do i = 1, nx
            cover(i, j) = seam_cover(i - NG, j - NG, wrap_y, fold)
         end do
      end do

      call ss%enter_data()
      call raw%enter_data()
      !$omp target enter data map(to: cover)
      call ocean_seam_refresh_surface_stress(raw, grid, bc)
      call ocean_seam_refresh_surface_stress(ss, grid, bc, cover_frac=cover)
      !$omp target update from(raw%tau_x, raw%tau_y, ss%tau_x, ss%tau_y, ss%stress_mag)
      !$omp target exit data map(delete: cover)
      call ss%exit_data()
      call raw%exit_data()

      e_tau = 0.0_wp
      n_rim = 0
      do j = 1, ny
         do i = 1, nx + 1
            m = max(seam_cover(i - NG - 1, j - NG, wrap_y, fold), seam_cover(i - NG, j - NG, wrap_y, fold))
            ex(i, j) = raw%tau_x(i, j)*(1.0_wp - m)
            e_tau = max(e_tau, abs_or_huge(ss%tau_x(i, j) - ex(i, j)))
            if ((i == 1 .or. i == nx + 1) .and. m > 0.5_wp .and. abs(raw%tau_x(i, j)) > 0.01_wp) n_rim = n_rim + 1
         end do
      end do
      do j = 1, ny + 1
         do i = 1, nx
            m = max(seam_cover(i - NG, j - NG - 1, wrap_y, fold), seam_cover(i - NG, j - NG, wrap_y, fold))
            ey(i, j) = raw%tau_y(i, j)*(1.0_wp - m)
            e_tau = max(e_tau, abs_or_huge(ss%tau_y(i, j) - ey(i, j)))
         end do
      end do
      e_mag = 0.0_wp
      do j = 1, ny
         do i = 1, nx
            m = sqrt((0.5_wp*(ex(i, j) + ex(i + 1, j)))**2 + (0.5_wp*(ey(i, j) + ey(i, j + 1)))**2)
            e_mag = max(e_mag, abs_or_huge(ss%stress_mag(i, j) - m))
         end do
      end do
      call ss%destroy()
      call raw%destroy()
      call ocean_halo_destroy()
      call check(error, n_rim > 0, label//": some outermost faces touch the shelf")
      if (allocated(error)) return
      call check(error, e_tau == 0.0_wp, label//": every face touching the shelf is masked, no other")
      if (allocated(error)) return
      call check(error, e_mag < 1.0e-14_wp, label//": stress_mag belongs to the masked pair")
   end subroutine seam_case

   subroutine test_seam_mask(error)
      type(error_type), allocatable, intent(out) :: error
      call seam_case(error, "periodic x", .false., .false.)
      if (allocated(error)) return
      call seam_case(error, "periodic x and y", .true., .false.)
      if (allocated(error)) return
      call seam_case(error, "periodic x, north fold", .false., .true.)
   end subroutine test_seam_mask

   ! ------------------------------------------------------------------
   ! what the assembled flux holds under the shelf
   ! ------------------------------------------------------------------

   subroutine shelf_flux_case(error, nml, label, runoff)
      !! After three thermodynamics windows the assembled heat and salt flux of every covered cell is the
      !! shelf's own plus, in the runoff cells, what the runoff brings. Tolerance: the rounding of one sum.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: nml, label
      logical, intent(in) :: runoff
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, q, s, rof, err_h, err_s, open_h, open_s
      integer :: i, j, ip, jp, ng
      logical :: ok

      call make_engine(engine, cfg, nml, ok)
      call check(error, ok, label//": engine setup")
      if (allocated(error)) return
      t = 0.0_wp
      err_h = 0.0_wp; err_s = 0.0_wp; open_h = 0.0_wp; open_s = 0.0_wp
      run: block
         call advance(engine, cfg, t, 3*RATIO, ok)
         call check(error, ok, label//": the steps ran")
         if (allocated(error)) exit run
         !$omp target update from(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
         !$omp target update from(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
         ng = engine%grid%nghost
         associate (sf => engine%state%surface_flux, cov => engine%state%metrics%cover_frac)
            do jp = 1, NYP
               do ip = 1, NXP
                  i = ip + ng
                  j = jp + ng
                  if (cov(i, j) < 0.5_wp) then
                     open_h = max(open_h, abs_or_huge(sf%Q_heat(i, j)))
                     open_s = max(open_s, abs_or_huge(sf%Q_salt(i, j)))
                     cycle
                  end if
                  q = sf%heat_cavity(i, j)
                  rof = 0.0_wp
                  if (runoff) then
                     if (all([ip, jp] == LIQ_SHELF)) rof = R_LIQ
                     if (all([ip, jp] == FRZ_SHELF)) then
                        rof = R_FRZ
                        q = q - ICE_LAT_FUS*R_FRZ
                     end if
                  end if
                  err_h = max(err_h, abs_or_huge(sf%Q_heat(i, j) - q))
                  ! the salinity of the first live layer is within 2 of its initial value
                  s = sf%Q_salt(i, j) - sf%salt_cavity(i, j) + S_INIT*rof
                  err_s = max(err_s, abs_or_huge(s) - 2.0_wp*rof)
               end do
            end do
         end associate
         write (*, '(3a,2(1x,es10.3),a,2(1x,es10.3))') "  ", label, ": flux errors under the shelf (heat, salt)", &
            err_h, err_s, "; largest flux in open water", open_h, open_s
         call check(error, open_h > 1.0_wp .and. open_s > 1.0e-7_wp, label//": there is a flux to keep off the shelf")
         if (allocated(error)) exit run
         call check(error, err_h < 1.0e-9_wp, label//": heat under the shelf is the shelf's and the runoff's")
         if (allocated(error)) exit run
         call check(error, err_s < 1.0e-15_wp, label//": salt under the shelf is the shelf's and the runoff's")
      end block run
      call finish_engine(engine)
   end subroutine shelf_flux_case

   subroutine test_rain_heat_kept_out(error)
      type(error_type), allocatable, intent(out) :: error
      call shelf_flux_case(error, case_nml(VIRT, K_HEAT//K_SALT//K_RAIN//K_EVAP, "none", .false.), &
                           "heat, salt, rain and evaporation files", .false.)
   end subroutine test_rain_heat_kept_out

   subroutine test_cice_files(error)
      type(error_type), allocatable, intent(out) :: error
      call shelf_flux_case(error, case_nml(VIRT, K_HEAT//K_RAIN//K_LIQ//K_FRZ, "cice", .true.), &
                           "heat, rain and runoff files, CICE", .true.)
   end subroutine test_cice_files

   subroutine test_direct_files(error)
      !! Components off: the reader writes `Q_heat`/`Q_salt` themselves every step.
      type(error_type), allocatable, intent(out) :: error
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t, under, err_open
      integer :: i, j, n, ng, ierr
      logical :: ok

      call make_engine(engine, cfg, case_nml("enable_components = false"//NL, K_HEAT//K_SALT, "none", .false.), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      t = 0.0_wp
      ng = engine%grid%nghost
      run: block
         do n = 1, 4
            call engine_step(engine, DT, t, ierr=ierr)
            if (ierr == OCEAN_STATUS_OK) call engine_step_ice(engine, cfg, DT, t, ierr=ierr)
            if (ierr == OCEAN_STATUS_OK) call engine_step_finalize(engine, DT, t, ierr=ierr)
            call check(error, ierr == OCEAN_STATUS_OK, "the step ran")
            if (allocated(error)) exit run
            t = t + DT
            !$omp target update from(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
            under = 0.0_wp
            err_open = 0.0_wp
            associate (sf => engine%state%surface_flux, cov => engine%state%metrics%cover_frac)
               do j = 1, size(cov, 2)
                  do i = 1, size(cov, 1)
                     if (cov(i, j) > 0.5_wp) then
                        under = max(under, abs_or_huge(sf%Q_heat(i, j)), abs_or_huge(sf%Q_salt(i, j)))
                     else if (i > ng .and. i <= ng + NXP .and. j > ng .and. j <= ng + NYP) then
                        err_open = max(err_open, abs_or_huge(sf%Q_heat(i, j)/HEAT - 1.0_wp), &
                                       abs_or_huge(sf%Q_salt(i, j)/SALT - 1.0_wp))
                     end if
                  end do
               end do
            end associate
            call check(error, err_open < 1.0e-12_wp, "open water gets the file's heat and salt")
            if (allocated(error)) exit run
            call check(error, under == 0.0_wp, "none of it is under the shelf")
            if (allocated(error)) exit run
         end do
      end block run
      call finish_engine(engine)
   end subroutine test_direct_files

   ! ------------------------------------------------------------------
   ! runoff and iceberg melt
   ! ------------------------------------------------------------------

   subroutine ocean_totals(engine, heat, salt, vol)
      !! Ocean heat [J], salt [kg of salinity-mass] and volume [m3] over the owned cells.
      type(ocean_engine_t), intent(inout) :: engine
      real(wp), intent(out) :: heat, salt, vol
      associate (ms => engine%state%multilayer, area => engine%state%metrics%areaT, ng => engine%grid%nghost, &
                 eos => engine%state%eos)
         heat = eos%rho0*eos%c_p*compute_total_tracer(ms%tracers(ms%idx_temperature)%c, ms%h_layer, area, ng)
         salt = eos%rho0*compute_total_tracer(ms%tracers(ms%idx_salinity)%c, ms%h_layer, area, ng)
         vol = compute_total_h(ms%h_layer, area, ng)
      end associate
   end subroutine ocean_totals

   subroutine salinity_to_host(c, nx, ny, nz)
      !! Copy the salinity back from the device. A flat dummy: nvfortran 26.9 drops the index `is` of an
      !! `update self` on `tracers(is)%c` when only the directive uses `is`, and then copies nothing, silently.
      integer, intent(in) :: nx, ny, nz
      real(wp), intent(inout) :: c(nx, ny, nz)
      !$omp target update from(c)
   end subroutine salinity_to_host

   subroutine runoff_case(error, mode, latent_shelf, melt)
      !! Twenty windows with runoff and icebergs, each in one shelf cell and one open cell. The ocean's heat and
      !! salt must change by the shelf's fluxes plus the runoff's, the latter computed here from the file rates:
      !! heat `-L_f*frunoff` (no other heat: water at the layer's temperature), salt `-S*(lrunoff + frunoff)`
      !! with `S` the ocean's own surface salinity at the time of the assembly. Each window's fluxes reach the
      !! ocean in the next window, so the last window is left out. Tolerance 1e-8 of the exchange, as in
      !! `test_sis2_cavity`; the latent term of the shelf cell alone is more than 1e-3 of it. The volume changes
      !! by a real melt mass alone, which also brings the heat `cp*T_b` and, the ice being fresh, no salt.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: mode
         !! `runoff_under_shelf`.
      real(wp), intent(in) :: latent_shelf
         !! Share of the latent term expected in the shelf cell.
      character(len=*), intent(in) :: melt
         !! `[ocean.cavity_melt]`: "off", "virtual" or "mass".
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      integer, parameter :: NWIN = 20
      real(wp) :: t, h0, s0, v0, h1, s1, v1, w, lat_term, water
      real(wp) :: shelf_h, shelf_s, rof_h, rof_s, ap_shelf_h, ap_shelf_s, ap_rof_h, ap_rof_s
      real(wp) :: res_h, res_s, scl_h, scl_s, s_last, vol, ap_vol, m
      integer :: n, i, j, ng, is
      logical :: ok, mass

      mass = melt == "mass"
      call make_engine(engine, cfg, case_nml(VIRT//'runoff_under_shelf = "'//mode//'"'//NL, K_LIQ//K_FRZ, &
                                             "none", melt /= "off", melt_mass=mass), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      ng = engine%grid%nghost
      is = engine%state%multilayer%idx_salinity
      s_last = S_INIT
      shelf_h = 0.0_wp; shelf_s = 0.0_wp; rof_h = 0.0_wp; rof_s = 0.0_wp
      ap_shelf_h = 0.0_wp; ap_shelf_s = 0.0_wp; ap_rof_h = 0.0_wp; ap_rof_s = 0.0_wp
      vol = 0.0_wp; ap_vol = 0.0_wp
      t = 0.0_wp
      run: block
         call ocean_totals(engine, h0, s0, v0)
         do n = 1, NWIN
            call advance(engine, cfg, t, RATIO, ok)
            call check(error, ok, "the window ran")
            if (allocated(error)) exit run
            !$omp target update from(engine%state%surface_flux%heat_cavity, engine%state%surface_flux%salt_cavity)
            if (mass) then
               !$omp target update from(engine%state%cavity_flux%melt, engine%state%cavity_flux%t_b)
               !$omp target update from(engine%state%cavity_flux%active)
            end if
            call salinity_to_host(engine%state%multilayer%tracers(is)%c, engine%grid%nx_total, &
                                  engine%grid%ny_total, engine%state%multilayer%nz_ml)
            ap_shelf_h = shelf_h
            ap_shelf_s = shelf_s
            ap_rof_h = rof_h
            ap_rof_s = rof_s
            ap_vol = vol
            associate (sf => engine%state%surface_flux, area => engine%state%metrics%areaT, &
                       cav => engine%state%cavity_flux, eos => engine%state%eos, &
                       s_top => engine%state%multilayer%tracers(is)%c, nz => engine%state%multilayer%nz_ml)
               w = real(RATIO, wp)*DT
               s_last = s_top(ng + LIQ_SHELF(1), ng + LIQ_SHELF(2), nz)
               do j = ng + 1, ng + NYP
                  do i = ng + 1, ng + NXP
                     shelf_h = shelf_h + w*area(i, j)*sf%heat_cavity(i, j)
                     if (mass) then
                        if (cav%active(i, j) < 0.5_wp) cycle
                        m = w*area(i, j)*cav%melt(i, j)
                        vol = vol + m/eos%rho0
                        shelf_h = shelf_h + m*eos%c_p*cav%t_b(i, j)
                     else
                        shelf_s = shelf_s + w*area(i, j)*sf%salt_cavity(i, j)
                     end if
                  end do
               end do
               rof_h = rof_h - w*ICE_LAT_FUS*R_FRZ*(latent_shelf*area(ng + FRZ_SHELF(1), ng + FRZ_SHELF(2)) &
                                                    + area(ng + FRZ_OPEN(1), ng + FRZ_OPEN(2)))
               rof_s = rof_s - w*(R_LIQ*(area(ng + LIQ_SHELF(1), ng + LIQ_SHELF(2)) &
                                         *s_top(ng + LIQ_SHELF(1), ng + LIQ_SHELF(2), nz) &
                                         + area(ng + LIQ_OPEN(1), ng + LIQ_OPEN(2)) &
                                         *s_top(ng + LIQ_OPEN(1), ng + LIQ_OPEN(2), nz)) &
                                  + R_FRZ*(area(ng + FRZ_SHELF(1), ng + FRZ_SHELF(2)) &
                                           *s_top(ng + FRZ_SHELF(1), ng + FRZ_SHELF(2), nz) &
                                           + area(ng + FRZ_OPEN(1), ng + FRZ_OPEN(2)) &
                                           *s_top(ng + FRZ_OPEN(1), ng + FRZ_OPEN(2), nz)))
            end associate
         end do
         call ocean_totals(engine, h1, s1, v1)
         associate (area => engine%state%metrics%areaT)
            lat_term = real(NWIN - 1, wp)*real(RATIO, wp)*DT*ICE_LAT_FUS*R_FRZ &
                       *area(ng + FRZ_SHELF(1), ng + FRZ_SHELF(2))
            water = real(NWIN - 1, wp)*real(RATIO, wp)*DT*S_INIT*R_LIQ*area(ng + LIQ_SHELF(1), ng + LIQ_SHELF(2))
         end associate
         scl_h = max(abs(h1 - h0), abs(ap_rof_h), abs(ap_shelf_h))
         scl_s = max(abs(s1 - s0), abs(ap_rof_s), abs(ap_shelf_s))
         res_h = abs((h1 - h0) - ap_shelf_h - ap_rof_h)/scl_h
         res_s = abs((s1 - s0) - ap_shelf_s - ap_rof_s)/scl_s
         write (*, '(4a,3(a,es11.4))') "  runoff, ", mode, ", melt ", melt, ": heat [J] dH ", h1 - h0, " shelf ", ap_shelf_h, &
            " runoff ", ap_rof_h
         write (*, '(4a,3(a,es11.4))') "  runoff, ", mode, ", melt ", melt, ": salt dS ", s1 - s0, " shelf ", ap_shelf_s, &
            " runoff ", ap_rof_s
         write (*, '(5a,4(1x,es10.3))') "  runoff, ", mode, ", melt ", melt, &
            ": residuals (heat, salt, volume), melt volume", res_h, res_s, abs(v1 - v0 - ap_vol)/v0, ap_vol/v0
         ! non-vacuity: each term under test is far above the tolerance of its line
         call check(error, lat_term > 1.0e-3_wp*scl_h .and. water > 1.0e-3_wp*scl_s, &
                    "the iceberg's cooling and the runoff's water under the shelf are visible in the budgets")
         if (allocated(error)) exit run
         call check(error, s_last < S_INIT - 1.0e-3_wp, "the salinity read back is the ocean's, freshened by the runoff")
         if (allocated(error)) exit run
         call check(error, res_s < 1.0e-8_wp, "salt: the runoff's water enters in full")
         if (allocated(error)) exit run
         call check(error, res_h < 1.0e-8_wp, "heat = shelf + the runoff's latent heat")
         if (allocated(error)) exit run
         call check(error, abs(v1 - v0 - ap_vol) <= 1.0e-12_wp*v0, "the runoff adds no volume")
         if (allocated(error)) exit run
         call check(error, (ap_vol > 1.0e-9_wp*v0) .eqv. mass, "a real melt mass does")
      end block run
      call finish_engine(engine)
   end subroutine runoff_case

   subroutine test_runoff_conserve(error)
      type(error_type), allocatable, intent(out) :: error
      call runoff_case(error, "conserve", 1.0_wp, "virtual")
   end subroutine test_runoff_conserve

   subroutine test_runoff_mom6(error)
      type(error_type), allocatable, intent(out) :: error
      call runoff_case(error, "mom6", 0.0_wp, "virtual")
   end subroutine test_runoff_mom6

   subroutine test_runoff_conserve_no_melt(error)
      !! The iceberg file is the only source of heat.
      type(error_type), allocatable, intent(out) :: error
      call runoff_case(error, "conserve", 1.0_wp, "off")
   end subroutine test_runoff_conserve_no_melt

   subroutine test_runoff_mom6_no_melt(error)
      type(error_type), allocatable, intent(out) :: error
      call runoff_case(error, "mom6", 0.0_wp, "off")
   end subroutine test_runoff_mom6_no_melt

   subroutine test_runoff_conserve_mass_melt(error)
      type(error_type), allocatable, intent(out) :: error
      call runoff_case(error, "conserve", 1.0_wp, "mass")
   end subroutine test_runoff_conserve_mass_melt

   subroutine first_flux(error, mode, ng, qh, qs, runoff)
      !! The flux of the first assembly of a run with runoff and icebergs.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: mode
         !! `runoff_under_shelf`.
      integer, intent(out) :: ng
      real(wp), allocatable, intent(out) :: qh(:, :), qs(:, :), runoff(:, :)
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t
      logical :: ok

      ng = 0
      call make_engine(engine, cfg, case_nml(VIRT//'runoff_under_shelf = "'//mode//'"'//NL, K_LIQ//K_FRZ, &
                                             "none", .true.), ok)
      call check(error, ok, mode//": engine setup")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(engine, cfg, t, RATIO, ok)
      call check(error, ok, mode//": the window ran")
      if (.not. allocated(error)) then
         !$omp target update from(engine%state%surface_flux%Q_heat, engine%state%surface_flux%Q_salt)
         !$omp target update from(engine%state%surface_flux%lrunoff, engine%state%surface_flux%frunoff)
         ng = engine%grid%nghost
         qh = engine%state%surface_flux%Q_heat
         qs = engine%state%surface_flux%Q_salt
         runoff = engine%state%surface_flux%lrunoff + engine%state%surface_flux%frunoff
      end if
      call finish_engine(engine)
   end subroutine first_flux

   subroutine test_runoff_modes_differ(error)
      !! The first assembly of two runs that differ in the option only: nothing assembled has reached the ocean
      !! yet, so every other input is the same to the bit.
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: qh_c(:, :), qs_c(:, :), rof_c(:, :), qh_m(:, :), qs_m(:, :), rof_m(:, :)
      real(wp) :: d
      integer :: i, j, ip, jp, n_other, n_water, ng

      call first_flux(error, "conserve", ng, qh_c, qs_c, rof_c)
      if (allocated(error)) return
      call first_flux(error, "mom6", ng, qh_m, qs_m, rof_m)
      if (allocated(error)) return
      n_other = 0
      n_water = 0
      d = 0.0_wp
      do jp = 1, NYP
         do ip = 1, NXP
            i = ip + ng
            j = jp + ng
            if (qs_c(i, j) /= qs_m(i, j) .or. rof_c(i, j) /= rof_m(i, j)) n_water = n_water + 1
            if (all([ip, jp] == FRZ_SHELF)) then
               d = qh_c(i, j) - qh_m(i, j)
            else if (qh_c(i, j) /= qh_m(i, j)) then
               n_other = n_other + 1
            end if
         end do
      end do
      write (*, '(a,2(1x,es16.9))') "  modes: heat difference in the iceberg cell and -L_f*frunoff", d, -ICE_LAT_FUS*R_FRZ
      call check(error, n_water == 0, "the water is the same")
      if (allocated(error)) return
      call check(error, abs(qs_c(ng + LIQ_SHELF(1), ng + LIQ_SHELF(2))) > 0.5_wp*S_INIT*R_LIQ, "and it is there")
      if (allocated(error)) return
      call check(error, abs(d + ICE_LAT_FUS*R_FRZ) < 1.0e-10_wp*ICE_LAT_FUS*R_FRZ, &
                 "the iceberg cell under the shelf differs by the latent heat")
      if (allocated(error)) return
      call check(error, n_other == 0, "no other cell differs, the open-water iceberg included")
   end subroutine test_runoff_modes_differ

   subroutine live_layer_salinity(error, files, s_live, h_live, rho0)
      !! Salinity and thickness of the first live layer of the runoff cell after two windows on `z_fixed`.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: files
      real(wp), intent(out) :: s_live, h_live, rho0
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      real(wp) :: t
      integer :: i, j, kt, is
      logical :: ok

      s_live = 0.0_wp
      h_live = 0.0_wp
      rho0 = 1.0_wp
      call make_engine(engine, cfg, case_nml(VIRT, files, "none", .true., zfixed=.true.), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      t = 0.0_wp
      call advance(engine, cfg, t, 2*RATIO, ok)
      call check(error, ok, "two windows ran")
      if (.not. allocated(error)) then
         is = engine%state%multilayer%idx_salinity
         !$omp target update from(engine%state%multilayer%tracers(is)%c, engine%state%multilayer%h_layer)
         i = engine%grid%nghost + LIQ_SHELF(1)
         j = engine%grid%nghost + LIQ_SHELF(2)
         kt = engine%state%multilayer%k_top(i, j)
         s_live = engine%state%multilayer%tracers(is)%c(i, j, kt)
         h_live = engine%state%multilayer%h_layer(i, j, kt)
         rho0 = engine%state%eos%rho0
         call check(error, kt == engine%state%multilayer%nz_ml - 2 .and. h_live > 10.0_wp, &
                    "two empty layers above the ice base")
      end if
      call finish_engine(engine)
   end subroutine live_layer_salinity

   subroutine test_runoff_zfixed(error)
      !! Two of eight layers are empty under the shelf. A run with runoff against one without: the runoff cell
      !! is fresher in its first live layer by the closed form of one window, `S*R*dt/(rho0*h)`. Tolerance 10 %:
      !! the vertical mixing and the currents of that one window.
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: s_with, s_without, h_live, rho0, expect

      call live_layer_salinity(error, "", s_without, h_live, rho0)
      if (allocated(error)) return
      call live_layer_salinity(error, K_LIQ, s_with, h_live, rho0)
      if (allocated(error)) return
      expect = S_INIT*R_LIQ*real(RATIO, wp)*DT/(rho0*h_live)
      write (*, '(a,2(1x,es11.4))') "  z_fixed: freshening of the first live layer, expected", s_without - s_with, expect
      call check(error, abs(s_without - s_with - expect) < 0.1_wp*expect, "the runoff freshened the first live layer")
   end subroutine test_runoff_zfixed

   subroutine test_runoff_grounded(error)
      !! Liquid runoff in a grounded, a wet and an island cell, frozen runoff in another grounded cell: the first
      !! step fails, counting three cells on land and two of them under the shelf.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: GND(2) = [1, 5], GND_FRZ(2) = [1, 7], WET(2) = [4, 5], ISLAND(2) = [12, 8]
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      character(len=ERROR_RING_MSG_LEN) :: msg
      integer :: ierr, ng
      logical :: ok
      real(wp) :: f(NXP, NYP, 3)

      f = 0.0_wp
      f(GND(1), GND(2), :) = R_LIQ
      f(WET(1), WET(2), :) = R_LIQ
      f(ISLAND(1), ISLAND(2), :) = R_LIQ
      call write_field_file(F_GND, NXP, NYP, 3, TIME_REC, f)
      call write_points(F_GND_FRZ, GND_FRZ, GND_FRZ, R_FRZ)
      call make_engine(engine, cfg, case_nml(VIRT, 'lrunoff_file = "'//F_GND//'"'//NL//'lrunoff_var = "field"'//NL// &
                                             'frunoff_file = "'//F_GND_FRZ//'"'//NL//'frunoff_var = "field"'//NL, &
                                             "none", .false., grounded=.true.), ok)
      call check(error, ok, "engine setup")
      if (allocated(error)) return
      ng = engine%grid%nghost
      run: block
         associate (wet_mask => engine%state%multilayer%wet_mask, cov => engine%state%metrics%cover_frac)
            call check(error, wet_mask(ng + GND(1), ng + GND(2)) == 0.0_wp .and. &
                       wet_mask(ng + WET(1), ng + WET(2)) == 1.0_wp .and. &
                       cov(ng + GND(1), ng + GND(2)) == 1.0_wp .and. cov(ng + WET(1), ng + WET(2)) == 1.0_wp, &
                       "both cells are under the shelf, one is grounded")
            if (allocated(error)) exit run
            call check(error, wet_mask(ng + GND_FRZ(1), ng + GND_FRZ(2)) == 0.0_wp .and. &
                       wet_mask(ng + ISLAND(1), ng + ISLAND(2)) == 0.0_wp .and. &
                       cov(ng + GND_FRZ(1), ng + GND_FRZ(2)) == 1.0_wp .and. &
                       cov(ng + ISLAND(1), ng + ISLAND(2)) == 0.0_wp, &
                       "the frozen runoff is in a grounded cell, the island is outside the shelf")
         end associate
         if (allocated(error)) exit run
         call engine_step(engine, DT, 0.0_wp, ierr=ierr)
         call check(error, ierr == OCEAN_STATUS_ERR_SETUP, "the run stops")
         if (allocated(error)) exit run
         msg = error_ring_get(0)
         call check(error, index(msg, " 3 land cell(s) carry runoff") > 0, "the message counts the cells on land")
         if (allocated(error)) exit run
         call check(error, index(msg, " 2 of them are in columns the ice shelf grounds") > 0 .and. &
                    index(msg, "h_min_cavity") > 0, "it says how many the shelf grounds")
         if (allocated(error)) exit run
         call check(error, index(msg, "depth 0 in those columns.") > 0, "and what to do")
      end block run
      call finish_engine(engine)
   end subroutine test_runoff_grounded

   ! ------------------------------------------------------------------
   ! configuration
   ! ------------------------------------------------------------------

   function verdict(nml) result(accepted)
      character(len=*), intent(in) :: nml
      logical :: accepted
      type(config_t) :: cfg
      integer :: ierr
      call read_config_from_toml_string(nml, cfg, ierr=ierr)
      if (ierr == OCEAN_STATUS_OK) call validate_config(cfg, ierr=ierr)
      accepted = ierr == OCEAN_STATUS_OK
   end function verdict

   subroutine latched_share(error, line, share)
      !! Share of the latent heat a covered cell keeps in a run with `line` added to `[ocean.forcing]`.
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: line
      real(wp), intent(out) :: share
      type(ocean_engine_t), target :: engine
      type(config_t) :: cfg
      logical :: ok

      share = -1.0_wp
      call make_engine(engine, cfg, case_nml(VIRT//line, K_LIQ//K_FRZ, "none", .true.), ok)
      call check(error, ok, "engine setup, "//line)
      if (allocated(error)) return
      share = engine%state%surface_flux%rof_shelf_latent
      call finish_engine(engine)
   end subroutine latched_share

   subroutine test_config(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: KEY = "runoff_under_shelf = "
      type(config_t) :: cfg
      integer :: ierr
      real(wp) :: share(3)

      call ensure_comm()
      call write_files()
      call check(error, trim(cfg%ocean%forcing%runoff_under_shelf) == "conserve", "the default is conserve")
      if (allocated(error)) return
      call check(error, parse_runoff_under_shelf("conserve") == ROF_SHELF_CONSERVE .and. &
                 parse_runoff_under_shelf("mom6") == ROF_SHELF_MOM6 .and. &
                 parse_runoff_under_shelf("drop") == ROF_SHELF_INVALID, "the values parse")
      if (allocated(error)) return
      call check(error, verdict(case_nml(VIRT//KEY//'"mom6"'//NL, K_LIQ//K_FRZ, "none", .true.)), "mom6 accepted")
      if (allocated(error)) return
      call check(error,.not. verdict(case_nml(VIRT//KEY//'"drop"'//NL, K_LIQ//K_FRZ, "none", .true.)), &
                 "an unknown value refused in the input file")
      if (allocated(error)) return
      call read_config_from_toml_string(case_nml(VIRT, K_LIQ//K_FRZ, "none", .true.), cfg, ierr=ierr)
      call check(error, ierr == OCEAN_STATUS_OK, "the text reads")
      if (allocated(error)) return
      cfg%ocean%forcing%runoff_under_shelf = "drop"
      call validate_config(cfg, ierr=ierr)
      call check(error, ierr /= OCEAN_STATUS_OK, "an unknown value refused when set by a caller")
      if (allocated(error)) return
      ! real fresh-water mass has no cavity form of its own
      call check(error,.not. verdict(case_nml(COMP//'freshwater = "mass"'//NL, K_LIQ, "none", .true.)), &
                 "runoff as real mass beside a cavity refused")
      if (allocated(error)) return
      ! the engine latches the option
      call latched_share(error, "", share(1))
      if (allocated(error)) return
      call latched_share(error, KEY//'"conserve"'//NL, share(2))
      if (allocated(error)) return
      call latched_share(error, KEY//'"mom6"'//NL, share(3))
      if (allocated(error)) return
      call check(error, share(1) == 1.0_wp .and. share(2) == 1.0_wp .and. share(3) == 0.0_wp, &
                 "the default and conserve keep the latent heat, mom6 drops it")
   end subroutine test_config

end module test_ocean_cavity_file_forcing
