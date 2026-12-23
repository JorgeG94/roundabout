!! Ocean-side EOS shim over the C-grid multilayer state.
module rdb_ocean_eos_compute
   !! Hosts `ocean_eos_compute`, the outer shim that pulls the registered S, T tracer arrays off
   !! `multilayer_state_t` and forwards them as bare 3D arrays to the regime-agnostic
   !! `eos_compute_arrays` dispatch in `rdb_eos`.
   !!
   !! This shim is the ONLY EOS code that touches the ocean C-grid state; it lives here, not in
   !! `rdb_eos`, so the shared EOS module carries zero ocean dependencies and reaches
   !! `eos_compute_arrays` without transitively depending on `rdb_multilayer_state`.
   use rdb_constants, only: wp
   use rdb_eos, only: eos_t, eos_compute_arrays
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_ocean_density_salinity, only: density_salinity
   implicit none
   private

   public :: ocean_eos_compute

contains

   subroutine ocean_eos_compute(eos, ms, active)
      !! Compute `ms%rho_layer` from the registered (T, S) tracers. Pulls the tracer `c` arrays
      !! off the registry on the host (salinity as `density_salinity`) and forwards them to the flat impl chosen by `eos%variant`
      !! (LINEAR: `eos_linear_impl`; WRIGHT_97: `eos_wright_impl` at `eos%p_ref`).
      !!
      !! `ms%rho_layer` is a POTENTIAL density at the uniform `eos%p_ref`, NOT offset by
      !! `ms%p_top`: a per-column reference would fake an along-layer density gradient
      !! (see `eos_compute_arrays`). The in-situ Wright branch (FV-PGF sweep) uses `ms%p_top`.
      !!
      !! Optional `active`: when present and false, the kernel is a no-op.
      type(eos_t), intent(in) :: eos
      type(multilayer_state_t), intent(inout), target :: ms
      logical, intent(in), optional :: active

      integer :: nx, ny, nz
      real(wp), pointer, contiguous :: s_rho(:, :, :)

      if (present(active)) then
         if (.not. active) return
      end if

      nx = size(ms%h_layer, 1)
      ny = size(ms%h_layer, 2)
      nz = ms%nz_ml

      if (ms%idx_salinity <= 0 .or. ms%idx_temperature <= 0) return
      call density_salinity(ms, s_rho)

      call eos_compute_arrays(eos, ms%h_layer, s_rho, ms%tracers(ms%idx_temperature)%c, &
                              ms%rho_layer, nx, ny, nz)
   end subroutine ocean_eos_compute

end module rdb_ocean_eos_compute
