!! On-line landfast indicator and polynya ice production (`[ocean.ice_fast] indicator`; roundabout-original).
module rdb_ice_fast_ind
   !! A cell is landfast on a day when its daily mean ice speed is below `indicator_speed_max` and its daily mean
   !! concentration above `indicator_aice_min`; the indicator is 1 where at least `indicator_days` of the last
   !! `indicator_window` completed days qualify. The speed limit is that of Lemieux et al. (2016), who apply it to a
   !! two-week mean; counting days (9 of 11) is the persistence rule of later Antarctic studies. Polynya production
   !! is the ice grown (congelation + frazil) on the days whose mean concentration was below `polynya_aice_max`.
   !! Both need daily means, which an instantaneous diagnostic cannot give, so the slot keeps them and carries them
   !! through a restart. It only reads the ice state: it also runs with `enable = false`, as the control of a
   !! landfast run.
   !!
   !! **Against published extents.** The window looks BACK, so ice counts as landfast some days after it stops, where
   !! a centred window counts it on the day. The daily mean is that of the SPEED, not the speed of the mean velocity,
   !! so ice that oscillates without drifting does not qualify.
   !!
   !! **Day.** `ice_fast_ind_step` runs after every ice step and folds it into running means
   !! (`m <- m + (x - m)*dt/(t + dt)`). The day closes on the step that completes 86400 s of model time since the
   !! start of the run; the remainder carries over, so days do not drift when the step does not divide a day.
   !!
   !! **History.** One bit per day, newest lowest, packed in a real: exact in single precision up to 24 bits,
   !! the longest window allowed. The indicator is counted from it by a short loop where it is read
   !! (`fast_count_days`), so no bit intrinsic is needed on a device.
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_config, only: config_t
   use rdb_constants, only: wp
   use rdb_grid, only: hgrid_t
   use rdb_mem_report, only: arr_bytes
   use rdb_ocean_restart, only: restart_registry_t
   implicit none
   private

   public :: ice_fast_ind_t, ice_fast_ind_step
   public :: fast_ind_accumulate_impl, fast_ind_close_impl, fast_count_days

   real(wp), parameter :: DAY = 86400.0_wp
   real(wp), parameter :: DAY_SLACK = 1.0e-3_wp
      !! Part of a step short of a day that still closes it: round-off of the summed steps (0.0078 s near a day in
      !! single precision).

   type :: ice_fast_ind_t
      !! The indicator slot (`ice_cice_run_t%fast_ind`).
      logical :: is_init = .false.
         !! True between `init` and `destroy`; `.false.` unless `[ocean.ice_fast] indicator`.
      logical :: mapped = .false.
         !! The arrays are on the device.
      integer :: nx = 0, ny = 0, nghost = 0, nx_phys = 0, ny_phys = 0
         !! Ghosted extents, ghost width and owned extents of the T grid.
      real(wp) :: speed_max = 5.0e-4_wp
         !! Daily mean speed below which a day qualifies [m/s].
      real(wp) :: aice_min = 0.15_wp
         !! Daily mean concentration above which a day qualifies.
      real(wp) :: polynya_aice_max = 0.7_wp
         !! Daily mean concentration below which the growth of the day is polynya production.
      integer :: days = 9
         !! Qualifying days needed.
      integer :: window = 11
         !! Days looked back over.
      real(wp) :: t_day = 0.0_wp
         !! Seconds of model time into the open day.
      real(wp) :: t_acc = 0.0_wp
         !! Seconds folded into the open means.
      real(wp), allocatable :: speed(:, :)
         !! Mean ice speed of the open day [m/s].
      real(wp), allocatable :: aice(:, :)
         !! Mean concentration of the open day.
      real(wp), allocatable :: grow(:, :)
         !! Mean ice growth of the open day [m/s of ice per cell area].
      real(wp), allocatable :: hist(:, :)
         !! Packed history of qualifying days.
      real(wp), allocatable :: prod(:, :)
         !! Polynya production of the last completed day [m/s of ice per cell area].
   contains
      procedure, non_overridable :: init => ind_init
      procedure, non_overridable :: enter_data => ind_enter_data
      procedure, non_overridable :: exit_data => ind_exit_data
      procedure, non_overridable :: destroy => ind_destroy
      procedure, non_overridable :: bytes => ind_bytes
      procedure, non_overridable :: register_restart => ind_register_restart
   end type ice_fast_ind_t

contains

   subroutine ind_init(this, grid, cfg)
      !! Latch the knobs and allocate (host, once). A no-op unless `[ocean.ice_fast] indicator`.
      class(ice_fast_ind_t), intent(inout) :: this
      type(hgrid_t), intent(in) :: grid
      type(config_t), intent(in) :: cfg
      integer :: nx, ny

      call this%destroy()
      if (.not. cfg%ocean%ice_fast%indicator) return
      nx = grid%nx_total
      ny = grid%ny_total
      this%nx = nx
      this%ny = ny
      this%nghost = grid%nghost
      this%nx_phys = grid%nx_phys
      this%ny_phys = grid%ny_phys
      this%speed_max = cfg%ocean%ice_fast%indicator_speed_max
      this%aice_min = cfg%ocean%ice_fast%indicator_aice_min
      this%polynya_aice_max = cfg%ocean%ice_fast%polynya_aice_max
      this%days = cfg%ocean%ice_fast%indicator_days
      this%window = cfg%ocean%ice_fast%indicator_window
      allocate (this%speed(nx, ny), this%aice(nx, ny), this%grow(nx, ny), source=0.0_wp)
      allocate (this%hist(nx, ny), this%prod(nx, ny), source=0.0_wp)
      this%is_init = .true.
   end subroutine ind_init

   subroutine ind_enter_data(this)
      !! Map the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_fast_ind_t), intent(inout) :: this
      select type (this)
      type is (ice_fast_ind_t)
         call ind_enter_data_impl(this)
      class default
         error stop "ind_enter_data: unmapped dynamic type"
      end select
   end subroutine ind_enter_data

   subroutine ind_enter_data_impl(this)
      !! `copyin`: host zeros or the restart's values.
      type(ice_fast_ind_t), intent(inout) :: this
      if (.not. this%is_init .or. this%mapped) return
      !$omp target enter data map(to: this%speed, this%aice, this%grow, this%hist, this%prod)
      this%mapped = .true.
   end subroutine ind_enter_data_impl

   subroutine ind_exit_data(this)
      !! Unmap the component arrays (poly TBP delegating to a `type(...)` impl).
      class(ice_fast_ind_t), intent(inout) :: this
      select type (this)
      type is (ice_fast_ind_t)
         call ind_exit_data_impl(this)
      class default
         error stop "ind_exit_data: unmapped dynamic type"
      end select
   end subroutine ind_exit_data

   subroutine ind_exit_data_impl(this)
      !! Non-polymorphic body of `ind_exit_data` (the restart path pulls the arrays itself).
      type(ice_fast_ind_t), intent(inout) :: this
      if (.not. this%is_init .or. .not. this%mapped) return
      !$omp target exit data map(delete: this%speed, this%aice, this%grow, this%hist, this%prod)
      this%mapped = .false.
   end subroutine ind_exit_data_impl

   subroutine ind_destroy(this)
      !! Reverse of `init` (unmaps first).
      class(ice_fast_ind_t), intent(inout) :: this

      if (this%mapped) call this%exit_data()
      if (allocated(this%speed)) deallocate (this%speed, this%aice, this%grow, this%hist, this%prod)
      this%is_init = .false.
      this%t_day = 0.0_wp
      this%t_acc = 0.0_wp
      this%nx = 0
      this%ny = 0
   end subroutine ind_destroy

   pure function ind_bytes(this) result(nbytes)
      !! Counted allocatable footprint.
      class(ice_fast_ind_t), intent(in) :: this
      integer(int64) :: nbytes

      nbytes = 0_int64
      if (.not. this%is_init) return
      nbytes = 0_int64 &
               + arr_bytes(this%speed) &
               + arr_bytes(this%aice) &
               + arr_bytes(this%grow) &
               + arr_bytes(this%hist) &
               + arr_bytes(this%prod) &
               + 0_int64
   end function ind_bytes

   subroutine ind_register_restart(this, reg)
      !! The open day, the history and the clocks, all optional: a checkpoint without them (the indicator was
      !! off) resumes with an empty history.
      class(ice_fast_ind_t), intent(in), target :: this
      type(restart_registry_t), intent(inout) :: reg

      if (.not. this%is_init) return
      call reg%register_2d("ice_fast_speed", this%speed, this%nghost, this%nx_phys, this%ny_phys, optional=.true.)
      call reg%register_2d("ice_fast_aice", this%aice, this%nghost, this%nx_phys, this%ny_phys, optional=.true.)
      call reg%register_2d("ice_fast_grow", this%grow, this%nghost, this%nx_phys, this%ny_phys, optional=.true.)
      call reg%register_2d("ice_fast_hist", this%hist, this%nghost, this%nx_phys, this%ny_phys, optional=.true.)
      call reg%register_2d("ice_fast_prod", this%prod, this%nghost, this%nx_phys, this%ny_phys, optional=.true.)
      call reg%register_scalar("ice_fast_t_day", this%t_day, optional=.true.)
      call reg%register_scalar("ice_fast_t_acc", this%t_acc, optional=.true.)
   end subroutine ind_register_restart

   subroutine ice_fast_ind_step(ind, u_ice, v_ice, aice, congel, frazil, dt)
      !! Fold one ice step into the open day over the owned cells and close the day when it is complete.
      !! `congel` and `frazil` are the growth of THIS step [m of ice per cell area].
      type(ice_fast_ind_t), intent(inout) :: ind
      real(wp), intent(in) :: u_ice(ind%nx + 1, ind%ny), v_ice(ind%nx, ind%ny + 1), aice(ind%nx, ind%ny)
      real(wp), intent(in) :: congel(ind%nx, ind%ny), frazil(ind%nx, ind%ny)
      real(wp), intent(in) :: dt
      integer :: is, ie, js, je

      if (.not. ind%is_init .or. .not. dt > 0.0_wp) return
      is = ind%nghost + 1
      ie = ind%nghost + ind%nx_phys
      js = ind%nghost + 1
      je = ind%nghost + ind%ny_phys
      call fast_ind_accumulate_impl(ind%nx, ind%ny, is, ie, js, je, dt/(ind%t_acc + dt), 1.0_wp/dt, u_ice, v_ice, &
                                    aice, congel, frazil, ind%speed, ind%aice, ind%grow)
      ind%t_acc = ind%t_acc + dt
      ind%t_day = ind%t_day + dt
      if (ind%t_day < DAY - DAY_SLACK*dt) return
      call fast_ind_close_impl(ind%nx, ind%ny, is, ie, js, je, ind%speed_max, ind%aice_min, ind%polynya_aice_max, &
                               2.0_wp**ind%window, ind%speed, ind%aice, ind%grow, ind%hist, ind%prod)
      ind%t_acc = 0.0_wp
      ind%t_day = max(ind%t_day - DAY, 0.0_wp)
      if (ind%t_day >= DAY) ind%t_day = 0.0_wp
   end subroutine ice_fast_ind_step

   pure subroutine fast_ind_accumulate_impl(nx, ny, is, ie, js, je, w, rdt, u, v, aice, congel, frazil, &
                                            m_speed, m_aice, m_grow)
      !! Running means of the T-cell ice speed, the concentration and the growth rate over the owned cells. The speed
      !! is the RMS of the opposite faces, so ice that only diverges does not read as still.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: w, rdt
      real(wp), intent(in) :: u(nx + 1, ny), v(nx, ny + 1), aice(nx, ny), congel(nx, ny), frazil(nx, ny)
      real(wp), intent(inout) :: m_speed(nx, ny), m_aice(nx, ny), m_grow(nx, ny)
      integer :: i, j
      real(wp) :: spd

      do concurrent(j=js:je, i=is:ie) local(spd)
         spd = sqrt(0.5_wp*(u(i, j)**2 + u(i + 1, j)**2 + v(i, j)**2 + v(i, j + 1)**2))
         m_speed(i, j) = m_speed(i, j) + (spd - m_speed(i, j))*w
         m_aice(i, j) = m_aice(i, j) + (aice(i, j) - m_aice(i, j))*w
         m_grow(i, j) = m_grow(i, j) + ((congel(i, j) + frazil(i, j))*rdt - m_grow(i, j))*w
      end do
   end subroutine fast_ind_accumulate_impl

   pure subroutine fast_ind_close_impl(nx, ny, is, ie, js, je, speed_max, aice_min, polynya_aice_max, span, &
                                       m_speed, m_aice, m_grow, hist, prod)
      !! End of a day: push the verdict into the history (`span = 2**window`; the `mod` drops every day that
      !! leaves the window, also those of a checkpoint written with a longer one), keep the
      !! growth if the day was a polynya day, and empty the means.
      integer, intent(in) :: nx, ny, is, ie, js, je
      real(wp), intent(in) :: speed_max, aice_min, polynya_aice_max, span
      real(wp), intent(inout) :: m_speed(nx, ny), m_aice(nx, ny), m_grow(nx, ny), hist(nx, ny), prod(nx, ny)
      integer :: i, j
      real(wp) :: h

      do concurrent(j=js:je, i=is:ie) local(h)
         h = 2.0_wp*mod(hist(i, j), 0.5_wp*span)      ! before doubling, so `h` never needs more than the window
         if (m_speed(i, j) < speed_max .and. m_aice(i, j) > aice_min) h = h + 1.0_wp
         hist(i, j) = h
         if (m_aice(i, j) < polynya_aice_max) then
            prod(i, j) = m_grow(i, j)
         else
            prod(i, j) = 0.0_wp
         end if
         m_speed(i, j) = 0.0_wp
         m_aice(i, j) = 0.0_wp
         m_grow(i, j) = 0.0_wp
      end do
   end subroutine fast_ind_close_impl

   pure function fast_count_days(hist, window) result(n)
      !! Number of qualifying days in the packed history.
      !$omp declare target
      real(wp), value :: hist
      integer, value :: window
      integer :: n
      integer :: k, h

      n = 0
      h = nint(hist)
      do k = 1, window
         n = n + mod(h, 2)
         h = h/2
      end do
   end function fast_count_days

end module rdb_ice_fast_ind
