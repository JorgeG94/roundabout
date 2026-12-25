!! Unit tests for the P2 accessor surface (`src/api/rdb_ocean_api.F90`):
!! the D<->H contract's regression gate + the lifetime fact the whole
!! silent-re-sync design rests on. See `docs/ocean_python_api_plan.md` S3
!! and `tmp_local_artifacts/python_ffi_scope/06_python_surface_design.md`
!! D3.4/D3.5.
!!
!! CAVEAT, stated where it matters (CLAUDE.md, docs/ocean_python_api_plan.md
!! S6): on a host-only build every `!$acc` directive is an inert comment,
!! so BOTH tests here pass on this build by construction and prove nothing
!! about the GPU `mem:separate` path — see each test's docstring for what
!! it would actually be catching on a GPU build.
!!
!! Own ctest binary: the single-live-handle module state
!! (`rdb_ocean_api`'s `g_handle_live`) must start from a fresh process,
!! same reasoning as `test_rdb_ocean_api`.
module test_ocean_api_p2
   use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, &
                                                                             c_int, c_null_ptr, c_ptr
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use rdb_constants, only: wp
   use rdb_ocean_status, only: OCEAN_STATUS_ERR_NOT_FOUND
   implicit none
   private

   public :: collect_ocean_api_p2_tests

   interface
      function rdb_ocean_create_from_string(config_text, config_len, handle_out) &
         result(status) bind(c, name="rdb_ocean_create_from_string")
         import :: c_char, c_int, c_ptr
         implicit none
         integer(c_int), intent(in), value :: config_len
         character(kind=c_char), intent(in) :: config_text(config_len)
         type(c_ptr), intent(out) :: handle_out
         integer(c_int) :: status
      end function rdb_ocean_create_from_string

      function rdb_ocean_step(c_handle, n_steps) result(status) &
         bind(c, name="rdb_ocean_step")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int), intent(in), value :: n_steps
         integer(c_int) :: status
      end function rdb_ocean_step

      function rdb_ocean_destroy(c_handle) result(status) &
         bind(c, name="rdb_ocean_destroy")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(inout) :: c_handle
         integer(c_int) :: status
      end function rdb_ocean_destroy

      function rdb_ocean_refresh_host(c_handle) result(status) &
         bind(c, name="rdb_ocean_refresh_host")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int) :: status
      end function rdb_ocean_refresh_host

      function rdb_ocean_get_h_layer_ptr(c_handle, ptr, nx, ny, nz, gen) &
         result(status) bind(c, name="rdb_ocean_get_h_layer_ptr")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         type(c_ptr), intent(out) :: ptr
         integer(c_int), intent(out) :: nx, ny, nz, gen
         integer(c_int) :: status
      end function rdb_ocean_get_h_layer_ptr

      function rdb_ocean_set_wind(c_handle, taux_data, tauy_data, nx_p, ny_p) &
         result(status) bind(c, name="rdb_ocean_set_wind")
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int), intent(in), value :: nx_p, ny_p
         real(c_double), intent(in) :: taux_data(nx_p + 1, ny_p)
         real(c_double), intent(in) :: tauy_data(nx_p, ny_p + 1)
         integer(c_int) :: status
      end function rdb_ocean_set_wind

      function rdb_ocean_get_tau_x_ptr(c_handle, ptr, nx, ny, gen) &
         result(status) bind(c, name="rdb_ocean_get_tau_x_ptr")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         type(c_ptr), intent(out) :: ptr
         integer(c_int), intent(out) :: nx, ny, gen
         integer(c_int) :: status
      end function rdb_ocean_get_tau_x_ptr

      function rdb_ocean_get_tau_y_ptr(c_handle, ptr, nx, ny, gen) &
         result(status) bind(c, name="rdb_ocean_get_tau_y_ptr")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         type(c_ptr), intent(out) :: ptr
         integer(c_int), intent(out) :: nx, ny, gen
         integer(c_int) :: status
      end function rdb_ocean_get_tau_y_ptr

      function rdb_ocean_set_bathymetry(c_handle, b_data, nx_p, ny_p) &
         result(status) bind(c, name="rdb_ocean_set_bathymetry")
         import :: c_double, c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int), intent(in), value :: nx_p, ny_p
         real(c_double), intent(in) :: b_data(nx_p, ny_p)
         integer(c_int) :: status
      end function rdb_ocean_set_bathymetry

      function rdb_ocean_get_field2d_ptr(c_handle, name, name_len, ptr, nx, ny, gen) &
         result(status) bind(c, name="rdb_ocean_get_field2d_ptr")
         import :: c_char, c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int), intent(in), value :: name_len
         character(kind=c_char), intent(in) :: name(name_len)
         type(c_ptr), intent(out) :: ptr
         integer(c_int), intent(out) :: nx, ny, gen
         integer(c_int) :: status
      end function rdb_ocean_get_field2d_ptr

      function rdb_ocean_get_has_lonlat(c_handle, on_out) result(status) &
         bind(c, name="rdb_ocean_get_has_lonlat")
         import :: c_int, c_ptr
         implicit none
         type(c_ptr), intent(in), value :: c_handle
         integer(c_int), intent(out) :: on_out
         integer(c_int) :: status
      end function rdb_ocean_get_has_lonlat
   end interface

   integer(c_int), parameter :: OK = 0
   integer(c_int), parameter :: NOT_FOUND = int(OCEAN_STATUS_ERR_NOT_FOUND, c_int)

   ! Same tiny quiescent ocean column as test_rdb_ocean_api.
   integer, parameter :: ONX = 8, ONY = 6, ONZ = 3
   real(wp), parameter :: ODEPTH = 200.0_wp

contains

   subroutine collect_ocean_api_p2_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("ocean_setter_no_clobber", test_setter_no_clobber), &
                  new_unittest("ocean_host_ptr_stable_across_step", &
                               test_host_ptr_stable_across_step), &
                  new_unittest("ocean_set_wind_off_shelf", test_set_wind_off_shelf), &
                  new_unittest("ocean_field2d_by_name", test_field2d_by_name) &
                  ]
   end subroutine collect_ocean_api_p2_tests

   function ocean_nml() result(txt)
      !! Same in-memory config as test_rdb_ocean_api's — auto_n_inner is
      !! mandatory (the default n_inner=0 leaves the barotropic substep
      !! count unresolved and create() rejects it).
      character(len=:), allocatable :: txt
      txt = "[sim]"//new_line("a")// &
            'sim_type = "ocean"'//new_line("a")// &
            "[grid]"//new_line("a")// &
            "nx = 8"//new_line("a")// &
            "ny = 6"//new_line("a")// &
            "dx = 2000.0"//new_line("a")// &
            "dy = 2000.0"//new_line("a")// &
            "[nonhydrostatic]"//new_line("a")// &
            "nz_layers = 3"//new_line("a")// &
            "[time]"//new_line("a")// &
            "t_end = 86400.0"//new_line("a")// &
            "dt_fixed = 300.0"//new_line("a")// &
            "[ocean.topo]"//new_line("a")// &
            "max_depth = 200.0"//new_line("a")// &
            "[ocean.bt]"//new_line("a")// &
            "auto_n_inner = true"//new_line("a")// &
            "[tracer]"//new_line("a")// &
            "initial_salinity = 35.0"//new_line("a")// &
            "initial_temperature = 12.0"//new_line("a")// &
            "[ocean.diag]"//new_line("a")// &
            "enabled = false"//new_line("a")// &
            "[output]"//new_line("a")// &
            "output_to_file = false"//new_line("a")
   end function ocean_nml

   subroutine test_setter_no_clobber(error)
      !! A forcing setter called mid-run, with no intervening field read, must NOT rewind live
      !! device prognostics to a stale host snapshot. The narrow `rdb_ocean_set_wind` and
      !! `rdb_ocean_set_bathymetry` push only their own arrays; a broad host-to-device push (the
      !! old `ocean_engine_update_device` trap) would fail this test.
      !! The API allows one live handle, so the reference run completes and `h_layer` is
      !! snapshotted into an owned array before that handle is destroyed. The no-clobber run uses a
      !! fresh handle and is compared with the snapshot. On a GPU mem:separate build a setter that
      !! pushed more than its own array would re-copy stale prognostics; on the host build
      !! `!$acc update device` is inert, so the trajectories are bit-exact regardless. This guards
      !! the narrow-push discipline.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle, ptr
      character(len=:), allocatable :: nml
      integer(c_int) :: status, nx, ny, nz, gen
      real(c_double), allocatable :: taux(:, :), tauy(:, :), bflat(:, :)
      real(wp), pointer :: v(:, :, :)
      real(wp), allocatable :: h_ref(:, :, :)

      nml = ocean_nml()
      allocate (taux(ONX + 1, ONY), tauy(ONX, ONY + 1), bflat(ONX, ONY))
      taux = 0.15_c_double
      tauy = 0.0_c_double
      bflat = real(ODEPTH, c_double)

      ! ---- Reference: one clean wind set, then 20 uninterrupted steps. ----
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      refblock: block
         call check(error, status == OK, "reference create succeeds")
         if (allocated(error)) exit refblock
         status = rdb_ocean_set_wind(handle, taux, tauy, int(ONX, c_int), int(ONY, c_int))
         call check(error, status == OK, "reference set_wind succeeds")
         if (allocated(error)) exit refblock
         status = rdb_ocean_step(handle, 20_c_int)
         call check(error, status == OK, "reference 20 steps succeed")
         if (allocated(error)) exit refblock
         status = rdb_ocean_refresh_host(handle)
         call check(error, status == OK, "reference refresh_host succeeds")
         if (allocated(error)) exit refblock
         status = rdb_ocean_get_h_layer_ptr(handle, ptr, nx, ny, nz, gen)
         call check(error, status == OK, "reference get_h_layer_ptr succeeds")
         if (allocated(error)) exit refblock
         call c_f_pointer(ptr, v, [int(nx), int(ny), int(nz)])
         h_ref = v   ! owned snapshot -- v itself dangles once handle is destroyed
      end block refblock
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) then
         call check(error, status == OK, "cleanup destroy (reference)")
         return
      end if

      ! ---- No-clobber run: wind, step 10, then RE-SET wind + bathymetry
      ! with NO field read in between (host prognostics are stale at that
      ! point -- host_is_current went false at the first step()), then
      ! step 10 more. ----
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      runblock: block
         call check(error, status == OK, "run create succeeds")
         if (allocated(error)) exit runblock
         status = rdb_ocean_set_wind(handle, taux, tauy, int(ONX, c_int), int(ONY, c_int))
         call check(error, status == OK, "run set_wind succeeds")
         if (allocated(error)) exit runblock
         status = rdb_ocean_step(handle, 10_c_int)
         call check(error, status == OK, "run first 10 steps succeed")
         if (allocated(error)) exit runblock

         status = rdb_ocean_set_wind(handle, taux, tauy, int(ONX, c_int), int(ONY, c_int))
         call check(error, status == OK, "mid-run re-set wind (no read) succeeds")
         if (allocated(error)) exit runblock
         status = rdb_ocean_set_bathymetry(handle, bflat, int(ONX, c_int), int(ONY, c_int))
         call check(error, status == OK, "mid-run re-set bathymetry (no read) succeeds")
         if (allocated(error)) exit runblock

         status = rdb_ocean_step(handle, 10_c_int)
         call check(error, status == OK, "run last 10 steps succeed")
         if (allocated(error)) exit runblock

         status = rdb_ocean_refresh_host(handle)
         call check(error, status == OK, "run refresh_host succeeds")
         if (allocated(error)) exit runblock
         status = rdb_ocean_get_h_layer_ptr(handle, ptr, nx, ny, nz, gen)
         call check(error, status == OK, "run get_h_layer_ptr succeeds")
         if (allocated(error)) exit runblock
         call c_f_pointer(ptr, v, [int(nx), int(ny), int(nz)])

         call check(error, maxval(abs(v - h_ref)) < 1.0e-12_wp, &
                    "h_layer bit-exact vs the uninterrupted reference -- "// &
                    "no mid-run clobber from the narrow wind/bathymetry setters")
      end block runblock
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return
      call check(error, status == OK, "cleanup destroy (run)")
   end subroutine test_setter_no_clobber

   subroutine test_host_ptr_stable_across_step(error)
      !! The host pointer for a P2-exposed array is allocated once (at `ocean_state_init` /
      !! `enter_data`), and `!$acc update self` writes back into the same buffer. A pointer or
      !! numpy view taken before a step therefore stays valid across `refresh_host()`. Proves
      !! Fortran's `allocatable` `h_layer` is not reallocated across `step()` and
      !! `refresh_host()`. On the host-only build `!$acc update self` is inert, so this says
      !! nothing about the GPU mem:separate path, where a stray re-allocate in a kernel workspace
      !! would break the contract; run it on the NVHPC GPU build too. A failure means Python
      !! `Field` caches must re-fetch the pointer on every refresh, not just check `generation`.
      type(error_type), allocatable, intent(out) :: error
      type(c_ptr) :: handle, ptr1, ptr2
      character(len=:), allocatable :: nml
      integer(c_int) :: status, nx1, ny1, nz1, gen1, nx2, ny2, nz2, gen2

      nml = ocean_nml()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      checks: block
         call check(error, status == OK, "create succeeds")
         if (allocated(error)) exit checks

         status = rdb_ocean_get_h_layer_ptr(handle, ptr1, nx1, ny1, nz1, gen1)
         call check(error, status == OK, "get_h_layer_ptr (pre-step) succeeds")
         if (allocated(error)) exit checks
         call check(error, c_associated(ptr1), "pre-step pointer is non-null")
         if (allocated(error)) exit checks

         status = rdb_ocean_step(handle, 3_c_int)
         call check(error, status == OK, "step(3) succeeds")
         if (allocated(error)) exit checks
         status = rdb_ocean_refresh_host(handle)
         call check(error, status == OK, "refresh_host succeeds")
         if (allocated(error)) exit checks

         status = rdb_ocean_get_h_layer_ptr(handle, ptr2, nx2, ny2, nz2, gen2)
         call check(error, status == OK, "get_h_layer_ptr (post-step) succeeds")
         if (allocated(error)) exit checks

         call check(error, gen2 > gen1, "generation (outer_step_count) advances after step+refresh")
         if (allocated(error)) exit checks
         call check(error, nx1 == nx2 .and. ny1 == ny2 .and. nz1 == nz2, &
                    "extents unchanged across step+refresh")
         if (allocated(error)) exit checks
         call check(error, c_associated(ptr1, ptr2), &
                    "h_layer's host allocation address is STABLE across "// &
                    "step()+refresh_host() -- the fact the D3.4 lazy-sync "// &
                    "design rests on")
      end block checks
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return
      call check(error, status == OK, "cleanup destroy")
   end subroutine test_host_ptr_stable_across_step

   subroutine test_set_wind_off_shelf(error)
      !! `rdb_ocean_set_wind` on a model with an ice-shelf cavity: the wind reaches open water and is exactly
      !! zero on every face touching the shelf, after the call and after steps. The shelf covers the western
      !! four of eight columns, over the whole width of the box.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: ICOV = 4
      character(len=1), parameter :: NL = new_line("a")
      type(c_ptr) :: handle
      character(len=:), allocatable :: nml
      integer(c_int) :: status
      integer :: n
      real(c_double) :: taux(ONX + 1, ONY), tauy(ONX, ONY + 1)

      nml = ocean_nml()// &
            "[ocean.pgf]"//NL//'form = "fv_mom6"'//NL//"p_top_in_bc = true"//NL// &
            "[vcoord]"//NL//'vcoord_type = "sigma"'//NL// &
            "[ocean.cavity_dyn]"//NL//"enable = true"//NL//'draft_config = "linear"'//NL// &
            "draft_depth = 50.0"//NL//"draft_slope = 0.0"//NL//"draft_x0 = 0.0"//NL// &
            "draft_x1 = 8000.0"//NL//"h_min_cavity = 20.0"//NL
      taux = 0.15_c_double
      tauy = -0.05_c_double
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      checks: block
         call check(error, status == OK, "create succeeds")
         if (allocated(error)) exit checks
         do n = 1, 2
            status = rdb_ocean_set_wind(handle, taux, tauy, int(ONX, c_int), int(ONY, c_int))
            call check(error, status == OK, "set_wind succeeds")
            if (allocated(error)) exit checks
            call check_faces("after set_wind")
            if (allocated(error)) exit checks
            status = rdb_ocean_step(handle, 2_c_int)
            call check(error, status == OK, "steps succeed")
            if (allocated(error)) exit checks
            status = rdb_ocean_refresh_host(handle)
            call check(error, status == OK, "refresh_host succeeds")
            if (allocated(error)) exit checks
            call check_faces("after the steps")
            if (allocated(error)) exit checks
         end do
      end block checks
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return
      call check(error, status == OK, "cleanup destroy")

   contains

      subroutine check_faces(when)
         character(len=*), intent(in) :: when
         type(c_ptr) :: px, py
         real(wp), pointer :: tx(:, :), ty(:, :)
         integer(c_int) :: nx1, ny1, nx2, ny2, gen
         integer :: ng

         status = rdb_ocean_get_tau_x_ptr(handle, px, nx1, ny1, gen)
         if (status == OK) status = rdb_ocean_get_tau_y_ptr(handle, py, nx2, ny2, gen)
         call check(error, status == OK, when//": the stress getters succeed")
         if (allocated(error)) return
         call c_f_pointer(px, tx, [int(nx1), int(ny1)])
         call c_f_pointer(py, ty, [int(nx2), int(ny2)])
         ng = (int(nx2) - ONX)/2
         ! x-faces 1..ICOV+1 and y-faces of columns 1..ICOV touch a covered cell
         call check(error, maxval(abs(tx(ng + 1:ng + ICOV + 1, ng + 1:ng + ONY))) == 0.0_wp .and. &
                    maxval(abs(ty(ng + 1:ng + ICOV, ng + 1:ng + ONY + 1))) == 0.0_wp, when//": no wind on the shelf")
         if (allocated(error)) return
         call check(error, minval(tx(ng + ICOV + 2:ng + ONX, ng + 1:ng + ONY)) > 0.1_wp .and. &
                    maxval(ty(ng + ICOV + 1:ng + ONX, ng + 2:ng + ONY)) < -0.04_wp, when//": open water has it")
      end subroutine check_faces
   end subroutine test_set_wind_off_shelf

   subroutine test_field2d_by_name(error)
      !! The extents give the stagger, a name this run does not have is NOT_FOUND with a null
      !! pointer, and the grid says whether it has longitudes, also at (0, 0).
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: ABSENT(3) = [character(len=17) :: &
                                                  "no_such_field", "ice_concentration", "ice_shelf_draft"]
      type(c_ptr) :: handle, ptr
      character(len=:), allocatable :: nml
      real(wp), pointer :: dx(:, :)
      integer(c_int) :: status, nx, ny, cx, cy, gen, on
      integer :: n

      nml = ocean_nml()
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      runblock: block
         call check(error, status == OK, "create succeeds")
         if (allocated(error)) exit runblock
         status = rdb_ocean_get_field2d_ptr(handle, "dx", 2_c_int, ptr, nx, ny, gen)
         call check(error, status == OK, "dx is there")
         if (allocated(error)) exit runblock
         call c_f_pointer(ptr, dx, [int(nx), int(ny)])
         call check(error, maxval(abs(dx - 2000.0_wp)) <= 0.0_wp, "dx is the cell width")
         if (allocated(error)) exit runblock
         status = rdb_ocean_get_field2d_ptr(handle, "geolat_corner", 13_c_int, ptr, cx, cy, gen)
         call check(error, status == OK .and. cx == nx + 1 .and. cy == ny + 1, "a corner field has one more")
         if (allocated(error)) exit runblock
         do n = 1, size(ABSENT)
            status = rdb_ocean_get_field2d_ptr(handle, ABSENT(n), len_trim(ABSENT(n), kind=c_int), &
                                               ptr, nx, ny, gen)
            call check(error, status == NOT_FOUND .and. .not. c_associated(ptr), &
                       "not found: "//trim(ABSENT(n)))
            if (allocated(error)) exit runblock
         end do
         status = rdb_ocean_get_has_lonlat(handle, on)
         call check(error, status == OK .and. on == 0, "a Cartesian grid has no longitudes")
      end block runblock
      status = rdb_ocean_destroy(handle)
      if (allocated(error)) return

      ! Quarter-degree cells from the equator at 0 E, where every coordinate is small or zero.
      nml = ocean_nml()//"[ocean.grid]"//new_line("a")//'grid_config = "spherical"'//new_line("a")// &
            "lon_west = 0.0"//new_line("a")//"lat_south = 0.0"//new_line("a")
      n = index(nml, "dx = 2000.0")
      nml(n:n + 10) = "dx = 0.2500"
      n = index(nml, "dy = 2000.0")
      nml(n:n + 10) = "dy = 0.2500"
      handle = c_null_ptr
      status = rdb_ocean_create_from_string(nml, len(nml, kind=c_int), handle)
      call check(error, status == OK, "the lon-lat create succeeds")
      if (.not. allocated(error)) then
         status = rdb_ocean_get_has_lonlat(handle, on)
         call check(error, status == OK .and. on == 1, "a lon-lat grid has longitudes")
      end if
      status = rdb_ocean_destroy(handle)
   end subroutine test_field2d_by_name

end module test_ocean_api_p2
