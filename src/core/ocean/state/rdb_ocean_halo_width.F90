!! One `required_halo` query folding every scattered minimum-`nghost` rule.
module rdb_ocean_halo_width
   !! Seven independent minimum-`nghost` rules are enforced at their own call sites in
   !! `rdb_config.F90`/`rdb_ocean_boundary_types.F90`/`rdb_ocean_halo.F90`/`rdb_ocean_setup.F90`.
   !! A caller building a grid in memory needs to ask "how wide must my halo be" WITHOUT
   !! reproducing that scatter.  `required_halo` folds them by `max()` (a per-scheme trait folded
   !! over every tendency term, as Oceananigans' `inflate_halo_size` does), reusing the EXISTING
   !! per-rule functions (`pv_adv_required_nghost`, `tracer_recon_required_nghost`) rather than
   !! re-deriving their numbers, so this module and the enforcement sites can never silently
   !! disagree.
   !!
   !! Unlike Oceananigans, it fails loud and never silently inflates the halo or downgrades a
   !! scheme's order to fit a small grid: `required_halo` only ADVISES the minimum; the fail-loud
   !! enforcement stays where it is (`validate_config`, `ocean_bc_validate_periodic`,
   !! `ocean_bc_validate_fold`, `ocean_halo_init`, `configure_ocean_kappa_shear`).
   !!
   !! The seven rules folded here:
   !!   1. global floor                        1   (`rdb_config.F90` nghost >= 1)
   !!   2. PV-advection weno5/weno7             4/5 (`rdb_coriolis_adv::pv_adv_required_nghost`)
   !!   3. tracer reconstruction weno5/7/9      3/4/5 (`rdb_recon_weno::tracer_recon_required_nghost`)
   !!   4. any PERIODIC topology                3   (`rdb_ocean_boundary_types::ocean_bc_validate_periodic`)
   !!   5. tripolar north fold                  3   (`rdb_ocean_boundary_types::ocean_bc_validate_fold`)
   !!   6. MPI-decomposed run                   3   (`rdb_ocean_halo` halo-exchange stencil depth)
   !!   7. CICE sea ice                         3   (`rdb_ice_config::ice_config_validate`)
   !!   (+) kappa-shear at_vertex               2   (`rdb_ocean_setup::configure_ocean_kappa_shear`)
   use rdb_coriolis_adv, only: pv_adv_required_nghost, parse_pv_adv_scheme
   use rdb_recon_weno, only: tracer_recon_required_nghost, parse_tracer_recon
   implicit none
   private

   public :: required_halo

   integer, parameter :: REQUIRED_HALO_FLOOR = 1
      !! Global minimum `nghost` regardless of scheme (rule 1).
   integer, parameter :: REQUIRED_HALO_PERIODIC = 3
      !! Minimum `nghost` for any periodic axis (rule 4) — PPM 5-point +
      !! biharmonic stencil depth.
   integer, parameter :: REQUIRED_HALO_TRIPOLAR_FOLD = 3
      !! Minimum `nghost` for the tripolar north fold (rule 5) — same
      !! stencil-depth requirement as periodic (the fold implies periodic
      !! west/east).
   integer, parameter :: REQUIRED_HALO_DECOMPOSED = 3
      !! Minimum `nghost` for an MPI-decomposed (multi-rank) run (rule 6).
   integer, parameter :: REQUIRED_HALO_KAPPA_SHEAR_VERTEX = 2
      !! Minimum `nghost` for kappa-shear's opt-in vertex form
      !! (`[ocean.kappa_shear] at_vertex = true`).
   integer, parameter :: REQUIRED_HALO_ICE_CICE = 3
      !! Minimum `nghost` for `[ocean.ice] scheme = "cice"` (rule 7).

contains

   pure function required_halo(pv_adv_scheme, tracer_recon, periodic, &
                               tripolar_fold, decomposed, kappa_shear_at_vertex, ice_cice) result(ng)
      !! `max()` over every rule that applies to the given scheme
      !! selection — the minimum `nghost` a grid must carry. Every argument
      !! is optional; an absent selector contributes its BASELINE (2, the
      !! centered/PPM/non-periodic/single-rank floor), an absent logical
      !! contributes nothing (as if `.false.`).
      character(len=*), intent(in), optional :: pv_adv_scheme
         !! `[ocean.coriolis] pv_adv_scheme` string ("centered", "weno3",
         !! "weno5", "weno7"). Unrecognised/absent -> baseline (2).
      character(len=*), intent(in), optional :: tracer_recon
         !! `[ocean.tracers] recon`-style string ("ppm", "weno5",
         !! "weno7", "weno9"). Unrecognised/absent -> baseline (2).
      logical, intent(in), optional :: periodic
         !! `.true.` if EITHER grid axis is periodic (rule 4).
      logical, intent(in), optional :: tripolar_fold
         !! `.true.` for a tripolar north-fold grid (rule 5).
      logical, intent(in), optional :: decomposed
         !! `.true.` for a multi-rank (MPI-decomposed) run (rule 6).
      logical, intent(in), optional :: kappa_shear_at_vertex
         !! `.true.` when `[ocean.kappa_shear] at_vertex = true`.
      logical, intent(in), optional :: ice_cice
         !! `.true.` for sea ice with `[ocean.ice] scheme = "cice"` (rule 7).
      integer :: ng

      character(len=:), allocatable :: pv_s, tr_s

      pv_s = ""
      if (present(pv_adv_scheme)) pv_s = trim(pv_adv_scheme)
      tr_s = ""
      if (present(tracer_recon)) tr_s = trim(tracer_recon)

      ng = REQUIRED_HALO_FLOOR
      ng = max(ng, pv_adv_required_nghost(parse_pv_adv_scheme(pv_s)))
      ng = max(ng, tracer_recon_required_nghost(parse_tracer_recon(tr_s)))
      if (present(periodic)) then
         if (periodic) ng = max(ng, REQUIRED_HALO_PERIODIC)
      end if
      if (present(tripolar_fold)) then
         if (tripolar_fold) ng = max(ng, REQUIRED_HALO_TRIPOLAR_FOLD)
      end if
      if (present(decomposed)) then
         if (decomposed) ng = max(ng, REQUIRED_HALO_DECOMPOSED)
      end if
      if (present(kappa_shear_at_vertex)) then
         if (kappa_shear_at_vertex) ng = max(ng, REQUIRED_HALO_KAPPA_SHEAR_VERTEX)
      end if
      if (present(ice_cice)) then
         if (ice_cice) ng = max(ng, REQUIRED_HALO_ICE_CICE)
      end if
   end function required_halo

end module rdb_ocean_halo_width
