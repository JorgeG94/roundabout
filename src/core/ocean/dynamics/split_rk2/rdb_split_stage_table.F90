!! Stage table of the outer split-explicit time schemes.
module rdb_split_stage_table
   !! One row per stage of the outer (baroclinic) step.  `ocean_dyn_step_split`
   !! loops over the rows and `run_stage_split` reads its settings from one,
   !! so a scheme is described here and nowhere else.
   !!
   !! Host side only: a caller copies what a kernel needs into a local scalar
   !! first, and no component is ever read inside a `do concurrent`.
   use rdb_constants, only: wp
   use rdb_ocean_budgets, only: ocean_budget_stage_weight
   implicit none
   private

   public :: split_stage_t
   public :: split_step_table_t
   public :: split_step_table

   ! Outer split-explicit time-scheme selector (`[ocean.bt] split_scheme`).
   integer, parameter, public :: SPLIT_SCHEME_SSP_RK2 = 0
      !! Two identical stages + SSP average (`"ssp_rk2"`).  **EXPERIMENTAL**: a
      !! label on the answer, not a deprecation.  Widest envelope (every
      !! vcoord, wet/dry).
      !!
      !! Costs energy: the two-stage average amplifies internal gravity
      !! waves by `sqrt(1 + (omega*dt)**4/4)` per step, so it manufactures
      !! energy from a motionless state (outer time splitting is the cause).
      !! Scoped XFAIL on `resting_stratified_channel__ssp_rk2`.
   integer, parameter, public :: SPLIT_SCHEME_PRED_CORR = 1
      !! MOM6 predictor-corrector: off-centred predictor at `pc_be*dt`, one
      !! prognostic corrector update, forward-backward gravity-wave pairing.
      !! **The DEFAULT** (`[ocean.bt] split_scheme = "pred_corr"`).
      !!
      !! Neutrally stable to `omega*dt = 2` (no resting-state growth).  Refused
      !! fail-loud by `validate_config` outside its v1 envelope (`eulerian_z`,
      !! wet/dry); those must pin `ssp_rk2`.
      !!
      !! Dead spellings `"mom6_pc"` and `"split_rk2"` also fail loud, naming
      !! `pred_corr` (`nml_enum`'s `retired` list).

   integer, parameter :: MAX_STAGES = 2

   type :: split_stage_t
      !! Settings of one stage.  The defaults are a plain full-`dt` stage on
      !! the stage state that keeps its result.
      real(wp) :: dt_frac = 1.0_wp
         !! Interval / `dt` of the thickness update, the barotropic loop and
         !! the viscous remnant (MOM6 `VISC_REM_TIMESTEP_BUG = .false.`).
      real(wp) :: dt_vel_frac = 1.0_wp
         !! Interval / `dt` of the layer-velocity update and its implicit
         !! friction.
      real(wp) :: bt_corr_scale = 1.0_wp
         !! Scale of the barotropic velocity correction.
      real(wp) :: budget_weight = 1.0_wp
         !! Share of the step carried by this stage's transport: the mass
         !! budget, the cavity / fresh-water mass and the tracer window.
      logical :: reads_time_means = .false.
         !! Coriolis, advection, horizontal viscosity and the barotropic
         !! Coriolis reference read `u_av, v_av, h_av` instead of the stage
         !! state.
      logical :: allow_state_fluxes = .false.
         !! `[ocean.coriolis] use_state_fluxes` may act: `mass_flux_*_layer`
         !! come from the solve that produced `u_av`.
      logical :: compute_hvisc = .true.
         !! Recompute the horizontal viscosity.  `.false.` reuses the
         !! tendency of the last stage that did.
      logical :: needs_visc_rem = .false.
         !! Refresh the viscous remnant before the forcing sum even when no
         !! knob reads it there.
      logical :: continuity_last = .false.
         !! `.true.`: tracer ghosts are refreshed and the thickness and
         !! tracers advance AFTER the velocity update and its friction
         !! (forward-backward).  `.false.`: before.
      logical :: tracers = .true.
         !! Tracer transport and thermodynamics act in this stage.
      logical :: refresh_vmix = .false.
         !! The once-per-step slow mixing solves (EPBL, kappa-shear, tidal,
         !! BBL) run in this stage.
      logical :: restore_start = .false.
         !! Discard this stage's `h, u, v`: put the start-of-step state back.
   end type split_stage_t

   type :: split_step_table_t
      integer :: n_stages = 0
      type(split_stage_t) :: stage(MAX_STAGES)
      logical :: seed_time_means = .false.
         !! Fill `u_av, v_av, h_av` from the initial state before step 1.
      logical :: average_with_start = .false.
         !! Average the last stage with the start-of-step state.
      real(wp) :: budget_weight = 1.0_wp
         !! Weight that turns the salt / heat accumulators into the state
         !! change of the step (`ocean_budget_stage_weight`).
   end type split_step_table_t

contains

   pure function split_step_table(split_scheme, pc_be) result(table)
      !! The stage table of `split_scheme` (`SPLIT_SCHEME_*`).
      integer, intent(in) :: split_scheme
      real(wp), intent(in) :: pc_be
         !! `pred_corr` predictor fraction (`[ocean.bt] pc_be`).
      type(split_step_table_t) :: table

      select case (split_scheme)
      case (SPLIT_SCHEME_PRED_CORR)
         table%n_stages = 2
         table%seed_time_means = .true.
         table%budget_weight = ocean_budget_stage_weight(.true.)
         table%stage(:)%reads_time_means = .true.
         table%stage(:)%needs_visc_rem = .true.
         table%stage(:)%continuity_last = .true.
         ! Predictor: provisional velocity at `pc_be*dt`, thickness only, and
         ! only the time means survive it.  The viscous tendency is the last
         ! corrector's (MOM6 `diffu(u[n-1])`).
         table%stage(1)%dt_vel_frac = pc_be
         table%stage(1)%bt_corr_scale = pc_be
         table%stage(1)%budget_weight = 0.0_wp
         table%stage(1)%compute_hvisc = .false.
         table%stage(1)%tracers = .false.
         table%stage(1)%refresh_vmix = .true.
         table%stage(1)%restore_start = .true.
         ! Corrector: the single full-`dt` prognostic update.
         table%stage(2)%budget_weight = table%budget_weight
         table%stage(2)%allow_state_fluxes = .true.
      case (SPLIT_SCHEME_SSP_RK2)
         table%n_stages = 2
         table%average_with_start = .true.
         table%budget_weight = ocean_budget_stage_weight(.false.)
         table%stage(:)%budget_weight = table%budget_weight
         table%stage(1)%refresh_vmix = .true.
      case default
         error stop "split_step_table: unknown split_scheme"
      end select
   end function split_step_table

end module rdb_split_stage_table
