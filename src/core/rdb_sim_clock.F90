!! Simulation clock: the loop state of the time-stepping driver.
module rdb_sim_clock
   !! One value type carrying where the run is in model time and wall time, so the driver loop
   !! and the console cadence read the same state instead of passing four loose scalars.
   use pic_timer, only: timer_type
   use pic_types, only: dp
   use rdb_constants, only: wp
   implicit none
   private

   public :: sim_clock_t

   type :: sim_clock_t
      !! Model time, the step just taken, the run end and the wall timer.
      real(dp) :: t = 0.0_dp
         !! Simulation time (s).
      real(wp) :: dt = 0.0_wp
         !! Length of the step just taken (s); before the first step, the configured step.
      real(dp) :: t_end = 0.0_dp
         !! Simulation time at which the run ends (s).
      integer :: step = 0
         !! Number of outer steps taken, counting those before a restart.
      type(timer_type) :: wall
         !! Wall-clock timer, started by the driver before the first step; the console reads it.
   end type sim_clock_t

end module rdb_sim_clock
