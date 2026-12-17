! -*- f90 -*-  (vim: set ft=fortran: )
!
! rdb_tracer_conc.inc: tracer-concentration SOURCE deposits (`c` is the concentration, Griffies
! et al. 2020). `#include` in `contains` for a module-LOCAL `private` copy, as with
! `rdb_vanished_layer.inc`. `rdb_conc_add_source(c, h, src)` is `c + src/(h + H_DIV_EPS)`, and is
! REFUSED (returns `c`) on a layer at or below `H_VANISHED`. A budget must book
! `rdb_conc_accepted_source(h, src)` (`src` on a live layer, else 0). `rdb_conc_add_source_mass`
! is `(c*hb + src)/ha`. Needs `wp`, `H_DIV_EPS`, `H_VANISHED`. Pure, no state.

   pure real(wp) function rdb_conc_add_source(c, h, src)
      !$omp declare target
      !! Concentration after adding a CONTENT source `src` (`h·Δc`, units of
      !! `c·m`) to a layer of thickness `h` that the operator does not move:
      !! `c + src/(h + h_neglect)`; a layer at or below `H_VANISHED` refuses
      !! the deposit and keeps `c` (see the deposit rule in the header).
      real(wp), intent(in) :: c
         !! Layer concentration before the source.
      real(wp), intent(in) :: h
         !! Layer thickness (m), unchanged by the operator.
      real(wp), intent(in) :: src
         !! Content source over the step (`dt·tendency`).
      if (h > H_VANISHED) then
         rdb_conc_add_source = c + src/(h + H_DIV_EPS)
      else
         rdb_conc_add_source = c
      end if
   end function rdb_conc_add_source

   pure real(wp) function rdb_conc_accepted_source(h, src)
      !$omp declare target
      !! The part of a CONTENT source `src` that `rdb_conc_add_source` actually
      !! deposits into a layer of thickness `h`: all of it on a live layer
      !! (`h > H_VANISHED`), none on a vanished one.  Budgets book THIS.
      real(wp), intent(in) :: h
         !! Layer thickness (m).
      real(wp), intent(in) :: src
         !! Content source offered to the layer.
      if (h > H_VANISHED) then
         rdb_conc_accepted_source = src
      else
         rdb_conc_accepted_source = 0.0_wp
      end if
   end function rdb_conc_accepted_source

   pure real(wp) function rdb_conc_add_source_mass(c, h_before, h_after, src)
      !$omp declare target
      !! Concentration after adding a CONTENT source `src` to a layer whose
      !! thickness the SAME operator changes, `h_before -> h_after` (melt
      !! with mass): `(c*h_before + src)/h_after`.  A layer the operator leaves
      !! empty (`h_after <= h_neglect`) keeps its `c`.
      real(wp), intent(in) :: c
         !! Layer concentration before the operator.
      real(wp), intent(in) :: h_before
         !! Layer thickness (m) before the operator.
      real(wp), intent(in) :: h_after
         !! Layer thickness (m) the operator writes.
      real(wp), intent(in) :: src
         !! Content source over the step.
      if (h_after > H_DIV_EPS) then
         rdb_conc_add_source_mass = (c*h_before + src)/h_after
      else
         rdb_conc_add_source_mass = c
      end if
   end function rdb_conc_add_source_mass
