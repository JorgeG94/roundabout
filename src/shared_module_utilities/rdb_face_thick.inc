! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_face_thick.inc: the RULE for the face thickness of the vertical-diffusion matrix. `rdb_ocean_vdiff`
! (tracer and velocity solves) and the WOMBAT-lite coupled sinking solve (`rdb_wombatlite_sink`, which
! builds the same matrix for the three sinking tracers) must agree on it, or the sinking tracers diffuse
! differently from every other tracer. `use_harmonic = .false.`: arithmetic mean `0.5 (h_a + h_b)`;
! `.true.`: harmonic mean `2 h_a h_b / (h_a + h_b)` (better conditioned beside a thin layer), with the
! `1e-30` armour on the sum. Needs `wp` from the consumer.
pure function rdb_ft_face_thick(h_a, h_b, use_harmonic) result(dz)
   !$omp declare target
   real(wp), intent(in) :: h_a, h_b
   logical, intent(in) :: use_harmonic
   real(wp) :: dz
   real(wp), parameter :: EPS_FT = 1.0e-30_wp
   real(wp) :: sum_ft
   if (use_harmonic) then
      sum_ft = h_a + h_b
      if (sum_ft > EPS_FT) then
         dz = 2.0_wp*h_a*h_b/sum_ft
      else
         dz = 0.5_wp*sum_ft
      end if
   else
      dz = 0.5_wp*(h_a + h_b)
   end if
end function rdb_ft_face_thick
