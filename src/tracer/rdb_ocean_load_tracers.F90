!! Benchmark "load" tracers for the ocean path.
module rdb_ocean_load_tracers
   !! `[ocean.tracers] n_load_tracers = N` registers N passive tracers `load_001` .. `load_NNN`,
   !! seeded as copies of salinity, with no surface flux, no restoring and no diagnostic output.
   !! They exist to make a physics-only run carry the tracer-transport cost of a tracer-heavy
   !! configuration (ACCESS-OM3 25 km + WOMBAT-lite carries 13 biogeochemical 3-D tracers plus
   !! ideal age on top of T and S), so throughput can be compared like for like.
   !!
   !! Every registry-driven operator picks them up with no code here (docs/howto/
   !! add_passive_tracer.md): advection, the ALE remap, vertical exchange, vertical / horizontal /
   !! Redi diffusion, sponges, halo and fold, OBC ghosts and reservoirs, restart. What they do
   !! NOT carry is a tracer package's source terms (e.g. WOMBAT's biology), which are column-local
   !! and cheap next to transport.
   !!
   !! Default N = 0 registers nothing, so every existing input is bit-identical.
   use rdb_grid, only: hgrid_t
   use rdb_multilayer_state, only: multilayer_state_t
   use pic_logger, only: global_logger
   use rdb_error_ring, only: error_ring_push
   implicit none
   private
   public :: ocean_load_tracers_register
   public :: ocean_load_tracers_seed

   character(len=*), parameter :: LOAD_PREFIX = "load_"
      !! Name prefix of every load tracer (`load_001`, ...); the seed finds them by it.

contains

   subroutine ocean_load_tracers_register(ms, grid, n)
      !! Register `n` load tracers.  Same contract and call site as `ocean_pseudo_salt_register`:
      !! after `ms%init`, before `enter_data` and before `ocean_bc_state_init` sizes
      !! `bc%n_tracers`.  `error stop`s on refusal.
      type(multilayer_state_t), intent(inout) :: ms
      type(hgrid_t), intent(in) :: grid
      integer, intent(in) :: n
      integer :: k, idx
      character(len=32) :: nm

      do k = 1, n
         write (nm, '(a,i3.3)') LOAD_PREFIX, k
         call ms%register_passive_tracer(grid, trim(nm), "1", "Benchmark load tracer (copy of salinity)", idx)
         if (idx <= 0) then
            call error_ring_push("ocean_load_tracers_register: register_passive_tracer refused for "//trim(nm))
            call global_logger%error("ocean_load_tracers_register: register_passive_tracer refused for "// &
                                     trim(nm)//" (registry not initialised, or already locked by enter_data)")
            error stop "ocean_load_tracers_register: registration refused"
         end if
      end do
      if (n > 0) call global_logger%info("Load tracers:     registered "//trim(itoa(n))// &
                                         " passive benchmark tracers (seeded from salinity)")
   contains
      pure function itoa(i) result(s)
         integer, intent(in) :: i
         character(len=12) :: s
         write (s, '(i0)') i
      end function itoa
   end subroutine ocean_load_tracers_register

   pure subroutine ocean_load_tracers_seed(ms)
      !! Seed every load tracer `c = c(salinity)` over the full array shape, ghosts included (as
      !! `ocean_pseudo_salt_seed`).  Run after the last write to salinity's initial condition and
      !! before `enter_data`.  No-op when none is registered or salinity is absent.
      type(multilayer_state_t), intent(inout) :: ms
      integer :: it

      if (ms%idx_salinity <= 0) return
      do it = 1, size(ms%tracers)
         if (ms%tracers(it)%name(1:len(LOAD_PREFIX)) == LOAD_PREFIX) then
            ms%tracers(it)%c = ms%tracers(ms%idx_salinity)%c
         end if
      end do
   end subroutine ocean_load_tracers_seed

end module rdb_ocean_load_tracers
