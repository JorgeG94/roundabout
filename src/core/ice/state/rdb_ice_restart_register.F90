!! Restart registration of the CICE-port ice slots (roundabout-original).
module rdb_ice_restart_register
   !! Free procedures that register the persistent arrays of the ice-core slots with the ocean's restart
   !! registry.  They live in the ocean layer because `restart_registry_t` does; the slots themselves
   !! (`rdb_ice_cice_state`, `rdb_ice_step_work`) are in `rdb_ice_core_objs` and know nothing of it.
   !! Tags, order and shapes are the restart-file contract; see the slot module docstrings.
   use rdb_ocean_restart, only: restart_registry_t
   use pic_strings, only: to_string
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_step_work, only: ice_step_work_t
   implicit none
   private

   public :: ice_cice_register_restart, ice_work_register_restart

contains

   subroutine ice_cice_register_restart(this, reg)
      !! Register the persistent arrays and the version scalar of `this` with `reg` under the v2 tags
      !! (`rdb_ice_cice_state`).  Every entry is `optional`.  Full local arrays: `ng = 0`, extents
      !! `(nx, ny)`.  No-op on an uninitialised slot.
      type(ice_cice_state_t), target, intent(in) :: this
      type(restart_registry_t), intent(inout) :: reg
      integer :: k

      if (.not. this%is_init) return
      call reg%register_scalar("ice_state_version", this%state_version, optional=.true.)
      call reg%register_3d("ice_aicen", this%aicen, 0, this%nx, this%ny, optional=.true.)
      call reg%register_3d("ice_vicen", this%vicen, 0, this%nx, this%ny, optional=.true.)
      call reg%register_3d("ice_vsnon", this%vsnon, 0, this%nx, this%ny, optional=.true.)
      call reg%register_3d("ice_Tsfcn", this%Tsfcn, 0, this%nx, this%ny, optional=.true.)
      do k = 1, this%nilyr
         call reg%register_3d("ice_qicen_k"//to_string(k), this%qicen(:, :, :, k), 0, &
                              this%nx, this%ny, optional=.true.)
         call reg%register_3d("ice_sicen_k"//to_string(k), this%sicen(:, :, :, k), 0, &
                              this%nx, this%ny, optional=.true.)
      end do
      do k = 1, this%nslyr
         call reg%register_3d("ice_qsnon_k"//to_string(k), this%qsnon(:, :, :, k), 0, &
                              this%nx, this%ny, optional=.true.)
      end do
      call reg%register_scalar("ice_ncat", this%ncat_tag, optional=.true.)
      call reg%register_scalar("ice_nilyr", this%nilyr_tag, optional=.true.)
      call reg%register_scalar("ice_nslyr", this%nslyr_tag, optional=.true.)
   end subroutine ice_cice_register_restart

   subroutine ice_work_register_restart(this, reg)
      !! Register the persistent ice-ocean stress (`ice_strocnTx`, `ice_strocnTy`), both optional.
      !! Full local arrays: `ng = 0`, extents `(nx, ny)`.  The caller pulls them to the host before a
      !! write and pushes after a read (like every registry entry).
      type(ice_step_work_t), target, intent(in) :: this
      type(restart_registry_t), intent(inout) :: reg

      if (.not. this%is_init) return
      call reg%register_2d("ice_strocnTx", this%tau_x, 0, this%nx, this%ny, optional=.true.)
      call reg%register_2d("ice_strocnTy", this%tau_y, 0, this%nx, this%ny, optional=.true.)
   end subroutine ice_work_register_restart

end module rdb_ice_restart_register
