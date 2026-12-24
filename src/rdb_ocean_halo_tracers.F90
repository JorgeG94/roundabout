!! Batched halo exchange of the multilayer tracer registry (+ optionally h_layer).
module rdb_ocean_halo_tracers
   !! One call exchanges `h_layer` (optional) and EVERY registered tracer of a
   !! `multilayer_state_t` through ONE batched centre exchange
   !! (`ocean_halo_centre_group_*` in `rdb_ocean_halo`): one message per neighbour per pass for
   !! the whole group instead of two MPI rounds (and their pack / unpack launches) per field.
   !! Bitwise the per-field `ocean_halo_centre` loop it replaces: same index maps, independent
   !! fields, all X passes then all Y passes (the two-pass corner rule per field is unchanged).
   !! Device-resident fields only (every call site runs after `enter_data`).
   !!
   !! A separate module (not `rdb_ocean_halo_state`) so the kernel modules that exchange
   !! tracers mid-step (continuity, Redi, the dyn tracer-ghost refresh) can use it without
   !! importing the state-level halo module and its dependencies.
   use rdb_constants, only: wp
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_halo, only: ocean_halo_centre_group_begin, ocean_halo_centre_group_pack, &
                             ocean_halo_centre_group_exchange, ocean_halo_centre_group_unpack, &
                             ocean_halo_centre_group_end
   implicit none
   private
   public :: ocean_halo_exchange_centre_tracers
   public :: ocean_halo_exchange_centre_batch

contains

   subroutine ocean_halo_exchange_centre_tracers(ms, nz, include_h, advected_only, only_pass)
      !! Exchange every allocated `ms%tracers(:)%c` (and `ms%h_layer` first when `include_h`)
      !! in one batched group. Collective over the compute ranks; local periodic wrap on an
      !! axis that is not split, as `ocean_halo_centre`.
      type(multilayer_state_t), intent(inout) :: ms
      integer, intent(in) :: nz
         !! Layers of every field (`ms%nz_ml`).
      logical, intent(in) :: include_h
         !! Also exchange `ms%h_layer` (slot 1).
      logical, intent(in), optional :: advected_only
         !! Only tracers with `do_horizontal_advection` (the windowed drain's set).  Default .false.
      integer, intent(in), optional :: only_pass
         !! 1 = the x (east/west) exchange only, 2 = the y (south/north) exchange only; default both.
      integer :: it, pass, nf, slot
      logical :: adv_only
      integer :: p0, p1

      adv_only = .false.
      if (present(advected_only)) adv_only = advected_only
      p0 = 1
      p1 = 2
      if (present(only_pass)) then
         p0 = only_pass
         p1 = only_pass
      end if
      nf = 0
      if (include_h) nf = 1
      if (allocated(ms%tracers)) then
         do it = 1, size(ms%tracers)
            if (tr_in(it)) nf = nf + 1
         end do
      end if
      if (nf == 0) return
      call ocean_halo_centre_group_begin(nz, nf)
      do pass = p0, p1
         slot = 0
         if (include_h) then
            slot = 1
            call ocean_halo_centre_group_pack(ms%h_layer, slot, pass)
         end if
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. tr_in(it)) cycle
               slot = slot + 1
               call ocean_halo_centre_group_pack(ms%tracers(it)%c, slot, pass)
            end do
         end if
         call ocean_halo_centre_group_exchange(pass)
         slot = 0
         if (include_h) then
            slot = 1
            call ocean_halo_centre_group_unpack(ms%h_layer, slot, pass)
         end if
         if (allocated(ms%tracers)) then
            do it = 1, size(ms%tracers)
               if (.not. tr_in(it)) cycle
               slot = slot + 1
               call ocean_halo_centre_group_unpack(ms%tracers(it)%c, slot, pass)
            end do
         end if
      end do
      call ocean_halo_centre_group_end()

   contains

      function tr_in(itr) result(ok)
         integer, intent(in) :: itr
         logical :: ok
         ok = allocated(ms%tracers(itr)%c)
         if (ok .and. adv_only) ok = ms%tracers(itr)%do_horizontal_advection
      end function tr_in
   end subroutine ocean_halo_exchange_centre_tracers

   subroutine ocean_halo_exchange_centre_batch(trb, nz, nb, only_pass)
      !! The batched centre exchange over the `nb` slots of a packed tracer array (the windowed
      !! drain's work array): one message per neighbour per pass for all of them.
      real(wp), intent(inout), contiguous :: trb(:, :, :, :)  ! assumed-shape-ok: host shim; contiguous slots, no temporary
      integer, intent(in) :: nz, nb
      integer, intent(in), optional :: only_pass
         !! 1 = x exchange only, 2 = y only; default both.
      integer :: t, pass, p0, p1
      if (nb <= 0) return
      p0 = 1
      p1 = 2
      if (present(only_pass)) then
         p0 = only_pass
         p1 = only_pass
      end if
      call ocean_halo_centre_group_begin(nz, nb)
      do pass = p0, p1
         do t = 1, nb
            call ocean_halo_centre_group_pack(trb(:, :, :, t), t, pass)
         end do
         call ocean_halo_centre_group_exchange(pass)
         do t = 1, nb
            call ocean_halo_centre_group_unpack(trb(:, :, :, t), t, pass)
         end do
      end do
      call ocean_halo_centre_group_end()
   end subroutine ocean_halo_exchange_centre_batch

end module rdb_ocean_halo_tracers
