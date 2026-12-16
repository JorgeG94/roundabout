!! The ice step sequencer of the CICE-port sea ice (`scheme = "cice"`; roundabout-original).
module rdb_ice_step_cice
   !! `ice_step_cice` sequences one ice step per outer ocean step; stage
   !! implementations are drivers or procedure hooks. `ice_step_plan_t`
   !! records the manifest, while the step executes it in this order:
   !! import ocean and atmospheric inputs; zero fluxes and save the initial
   !! state; radiation/therm1, then therm2; refresh category halos and ghost
   !! aggregates; map stress and run dynamics; transport, ridge, refresh
   !! halos and aggregate; finally hand fluxes to the ocean.
   !!
   !! Radiation and therm1 share one call but separate status entries.
   !! Therm2 consumes therm1's `rside`. Dynamics reads refreshed category
   !! ghosts; transport uses `ICE_TRANSPORT_POST_NONE` so ridging sees the
   !! advected `aice0` before the final aggregate. Handoff accumulates every
   !! step and applies averaged fluxes only on `ctx%thermo_step`.
   !!
   !! The import hook reads the ocean frazil bank every ice step; therm2
   !! spends it and handoff alone writes the remainder back. The ocean is
   !! debited through `fhocn`, not `frzmlt`. Dynamics writes persistent
   !! `work%tau_x/y`, read by basal heat next step and registered for restart.
   !! Thermodynamic and dynamic tendency diagnostics use snapshots around the
   !! stage groups; they do not affect model state.
   !!
   !! The driver validates the step envelope, required hooks, mapped slots,
   !! wet mask and forcing heights before state/flux writes. Hooks accept
   !! `(ctx,status)`, operate on device-mapped arrays and report failure.
   !! The cell error word is cleared before import and enforced after therm2,
   !! dynamics, transport and the final aggregate. Multi-rank hook verdicts
   !! and error words are reduced before proceeding so ranks stop together.
   !! A fatal bit returns `ICE_STEP_FATAL`; a failed hook or driver returns
   !! `ICE_STEP_STAGE_FAILED`. See the hook interfaces and `ice_step_plan_t`
   !! for stage-specific inputs and restrictions.
   use, intrinsic :: iso_fortran_env, only: int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp
   use rdb_ice_dims, only: ICE_NCAT_MAX, ICE_NILYR_MAX, ICE_NSLYR_MAX
   use rdb_ice_cice_state, only: ice_cice_state_t, ice_update_state
   use rdb_ice_flux_state, only: ice_flux_t, ice_flux_zero, ice_save_init, ice_slots_agree, ice_snap_thermo
   use rdb_ice_rad_state, only: ice_rad_state_t
   use rdb_ice_step_work, only: ice_step_work_t, ICE_STEP_INIT_OK, ICE_STEP_INIT_BAD
   use rdb_ice_radiation, only: ICE_RAD_OK
   use rdb_ice_sw_wiring, only: ice_step_sw_therm1
   use rdb_ice_therm2, only: ice_step_therm2, ICE_THERM2_ALL
   use rdb_ice_ledger_terms, only: ice_term_ledger_t, ICE_LT_THERM1, ICE_LT_REMAP, ICE_LT_TRANSPORT, &
                                   ICE_LT_RIDGING
   use rdb_ice_transport_cice, only: ICE_TRANSPORT_POST_NONE
   use rdb_ice_transport_seam, only: transport_seam_t, seam_max_one
   use rdb_ice_errors, only: ice_err_summary_t, ice_err_reduce, ice_err_is_fatal, ice_err_clear, ICE_ERR_FATAL_MASK
   implicit none
   private

   public :: ice_step_cice, ice_step_plan_build
   public :: ice_step_plan_t, ice_step_hooks_t, ice_step_opts_t, ice_step_result_t, ice_step_ctx_t, ice_step_work_t
   public :: ice_stage_missing, ice_stage_name
   public :: ICE_NSTAGE, ICE_STAGE_OCEAN_IMPORT, ICE_STAGE_VELOCITY_TO_T, ICE_STAGE_ATM_PREPARE
   public :: ICE_STAGE_FLUX_ZERO, ICE_STAGE_SAVE_INIT, ICE_STAGE_RADIATION, ICE_STAGE_THERM1, ICE_STAGE_THERM2
   public :: ICE_STAGE_HALO_STATE, ICE_STAGE_AGGREGATE_GHOST, ICE_STAGE_STRESS_TO_FACES, ICE_STAGE_DYNAMICS
   public :: ICE_STAGE_TRANSPORT, ICE_STAGE_RIDGING, ICE_STAGE_HALO_STATE_POST, ICE_STAGE_AGGREGATE
   public :: ICE_STAGE_OCEAN_HANDOFF
   public :: ICE_GROUP_PREP, ICE_GROUP_THERMO, ICE_GROUP_DYNAMICS, ICE_GROUP_TRANSPORT, ICE_GROUP_CLOSE, ICE_GROUP_OUT
   public :: ICE_STEP_OK, ICE_STEP_REFUSED_MISSING, ICE_STEP_REFUSED_DOUBLE, ICE_STEP_REFUSED_ENVELOPE
   public :: ICE_STEP_STAGE_FAILED, ICE_STEP_FATAL, ICE_HOOK_MISSING
   public :: ICE_STEP_INIT_OK, ICE_STEP_INIT_BAD

   integer, parameter :: ICE_NSTAGE = 17
      !! Number of stages of the manifest.
   integer, parameter :: ICE_STAGE_OCEAN_IMPORT = 1
   integer, parameter :: ICE_STAGE_VELOCITY_TO_T = 2
   integer, parameter :: ICE_STAGE_ATM_PREPARE = 3
   integer, parameter :: ICE_STAGE_FLUX_ZERO = 4
   integer, parameter :: ICE_STAGE_SAVE_INIT = 5
   integer, parameter :: ICE_STAGE_RADIATION = 6
   integer, parameter :: ICE_STAGE_THERM1 = 7
   integer, parameter :: ICE_STAGE_THERM2 = 8
   integer, parameter :: ICE_STAGE_HALO_STATE = 9
   integer, parameter :: ICE_STAGE_AGGREGATE_GHOST = 10
   integer, parameter :: ICE_STAGE_STRESS_TO_FACES = 11
   integer, parameter :: ICE_STAGE_DYNAMICS = 12
   integer, parameter :: ICE_STAGE_TRANSPORT = 13
   integer, parameter :: ICE_STAGE_RIDGING = 14
   integer, parameter :: ICE_STAGE_HALO_STATE_POST = 15
   integer, parameter :: ICE_STAGE_AGGREGATE = 16
   integer, parameter :: ICE_STAGE_OCEAN_HANDOFF = 17

   integer, parameter :: ICE_GROUP_PREP = 1
      !! Inputs, zero, snapshot (nothing here raises a cell error bit).
   integer, parameter :: ICE_GROUP_THERMO = 2
      !! Radiation, therm1, therm2: the error word is enforced after it.
   integer, parameter :: ICE_GROUP_DYNAMICS = 3
      !! Halo, ghost aggregate, stress to faces, EVP: enforced after it.
   integer, parameter :: ICE_GROUP_TRANSPORT = 4
      !! Transport alone: enforced after it, before the ridging.
   integer, parameter :: ICE_GROUP_CLOSE = 5
      !! Ridging, halo, final aggregate: enforced after it.
   integer, parameter :: ICE_GROUP_OUT = 6
      !! The hand-off to the ocean.

   integer, parameter :: ICE_STEP_OK = 0
      !! The step ran to the end.
   integer, parameter :: ICE_STEP_REFUSED_MISSING = 1
      !! A required stage has no implementation; nothing was touched.
   integer, parameter :: ICE_STEP_REFUSED_DOUBLE = 2
      !! A test double is installed and `allow_test_doubles` is off; nothing was touched.
   integer, parameter :: ICE_STEP_REFUSED_ENVELOPE = 3
      !! The step envelope is violated (`ndtd`, ranks, `nghost`, `dt`, slots); nothing was touched.
   integer, parameter :: ICE_STEP_STAGE_FAILED = 4
      !! A stage returned a non-zero status (`res%stage`); the step stopped there.
   integer, parameter :: ICE_STEP_FATAL = 5
      !! A fatal bit is in the cell error word after a stage group (`res%summary`).
   integer, parameter :: ICE_HOOK_MISSING = -1
      !! Status the default hook returns.
   type :: ice_step_ctx_t
      !! What a hook sees (module docstring, "Hook contract").
      type(ice_cice_state_t), pointer :: cice => null()
      type(ice_flux_t), pointer :: flux => null()
      type(ice_rad_state_t), pointer :: rad => null()
      type(ice_step_work_t), pointer :: work => null()
      real(wp) :: dt = 0.0_wp
         !! The ice step [s] (== the outer step).
      integer :: istep = 0
         !! The caller's step counter.
      logical :: thermo_step = .false.
         !! The ocean thermodynamics step (`dyn%is_thermo_step()`).
      integer :: transport_post = ICE_TRANSPORT_POST_NONE
         !! Post mode the `transport` hook must pass to `ice_step_transport`.
      type(transport_seam_t) :: seam
         !! A copy of `opts%seam`: the reductions that make a hook's failure rank-uniform.
   end type ice_step_ctx_t

   abstract interface
      subroutine ice_stage_hook_i(ctx, status)
         import :: ice_step_ctx_t
         implicit none
         type(ice_step_ctx_t), intent(inout) :: ctx
         integer, intent(out) :: status
      end subroutine ice_stage_hook_i
   end interface

   type :: ice_step_hooks_t
      !! The stage implementations the sequencer does not own.  Every slot defaults
      !! to `ice_stage_missing`.  Install with `install`; `is_double` marks a test
      !! double (refused unless `opts%allow_test_doubles`).
      procedure(ice_stage_hook_i), pointer, nopass :: ocean_import => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: velocity_to_T => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: atm_prepare => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: halo_state => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: stress_to_faces => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: dynamics => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: transport => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: ridging => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: halo_state_post => ice_stage_missing
      procedure(ice_stage_hook_i), pointer, nopass :: ocean_handoff => ice_stage_missing
      logical :: is_double(ICE_NSTAGE) = .false.
   contains
      procedure :: install => hooks_install
      procedure :: installed => hooks_installed
      procedure :: reset => hooks_reset
   end type ice_step_hooks_t

   type :: ice_step_opts_t
      !! Step envelope and switches.
      integer :: ndtd = 1
         !! Dynamics substeps per ice step (must be 1).
      integer :: nranks = 1
         !! MPI ranks of the decomposition (1: the single-rank step).  More than one needs `seam` bound.
      type(transport_seam_t) :: seam
         !! The decomposition seam (`rdb_ice_transport_seam`): the collectives the step uses to make every decision
         !! rank-uniform (a hook's status, the failure of the thermodynamics).  Bound by the caller
         !! (`ice_transport_seam_bind_reductions`); the default is one rank, where every call is a no-op.
      real(wp) :: dt_outer = -1.0_wp
         !! The outer ocean step [s]; `> 0` must equal `dt`; `<= 0` skips the comparison.
      logical :: allow_test_doubles = .false.
         !! Accept hooks installed with `is_double`.  Tests only.
      integer(int32) :: fatal_mask = ICE_ERR_FATAL_MASK
         !! Bits that stop the step (`ice_err_fatal_set(fatal_on_error)`).
      type(ice_term_ledger_t), pointer :: ledger => null()
         !! The named-term conservation ledger (`rdb_ice_ledger_terms`).  Associated and `%on`: the step
         !! probes the state and the flux accumulators between the stages (and runs `therm2` as its four
         !! sweeps, bitwise the one call); else nothing of it runs.
      logical :: skip_thermo = .false.
         !! DIAGNOSTIC (the dynamics-only invariance test): skip `radiation`, `therm1` and `therm2`.  The
         !! fluxes stay zero and the state moves by dynamics, transport and ridging only.  Never set in a run.
   end type ice_step_opts_t

   type :: ice_step_plan_t
      !! The stage list in order, as data.
      integer :: n = 0
      integer :: id(ICE_NSTAGE) = 0
      logical :: required(ICE_NSTAGE) = .false.
         !! The stage will run (a not-required stage is skipped by configuration).
      logical :: present(ICE_NSTAGE) = .false.
         !! The stage has an implementation (a driver stage is always present).
      logical :: is_hook(ICE_NSTAGE) = .false.
      logical :: is_double(ICE_NSTAGE) = .false.
      integer :: group(ICE_NSTAGE) = 0
      logical :: enforce_after(ICE_NSTAGE) = .false.
         !! The cell error word is reduced and enforced right after this stage.
      integer :: transport_post = ICE_TRANSPORT_POST_NONE
      logical :: dynamics_computes_strength = .true.
         !! The `dynamics` hook computes the ice strength from the post-thermodynamics, halo-refreshed state.
      character(len=24) :: strength_routine = "ice_compute_strength"
         !! The routine that does it.
      logical :: ridging_uses_advected_aice0 = .true.
         !! Nothing aggregates (rebuilds `aice0`) between transport and ridging: the ridging
         !! closes the open water the transport advected.
   end type ice_step_plan_t

   type :: ice_step_result_t
      !! What a step did.
      integer :: status = ICE_STEP_OK
      integer :: stage = 0
         !! The stage that refused, failed or ended the step (0: none).
      integer :: stage_status = 0
         !! The raw status of that stage (hook status, driver code).
      character(len=160) :: message = ""
      integer :: n_exec = 0
         !! Number of stages executed.
      integer :: executed(ICE_NSTAGE) = 0
         !! Stage ids in the order they ran.
      type(ice_err_summary_t) :: summary
         !! The last error-word reduction.
      integer(int32) :: err_mask = 0_int32
         !! OR of the masks of every reduction of the step.
      type(ice_step_plan_t) :: plan
   end type ice_step_result_t

contains

   ! ------------------------------------------------------------------
   ! hooks
   ! ------------------------------------------------------------------

   subroutine ice_stage_missing(ctx, status)
      !! The default of every hook slot: the stage has no implementation.
      type(ice_step_ctx_t), intent(inout) :: ctx
      integer, intent(out) :: status

      status = ICE_HOOK_MISSING
   end subroutine ice_stage_missing

   subroutine hooks_install(this, stage, proc, is_double)
      !! Install `proc` as the implementation of `stage` (`ICE_STAGE_*`, a hook stage).
      class(ice_step_hooks_t), intent(inout) :: this
      integer, intent(in) :: stage
      procedure(ice_stage_hook_i) :: proc
      logical, intent(in), optional :: is_double

      select case (stage)
      case (ICE_STAGE_OCEAN_IMPORT)
         this%ocean_import => proc
      case (ICE_STAGE_VELOCITY_TO_T)
         this%velocity_to_T => proc
      case (ICE_STAGE_ATM_PREPARE)
         this%atm_prepare => proc
      case (ICE_STAGE_HALO_STATE)
         this%halo_state => proc
      case (ICE_STAGE_HALO_STATE_POST)
         this%halo_state_post => proc
      case (ICE_STAGE_STRESS_TO_FACES)
         this%stress_to_faces => proc
      case (ICE_STAGE_DYNAMICS)
         this%dynamics => proc
      case (ICE_STAGE_TRANSPORT)
         this%transport => proc
      case (ICE_STAGE_RIDGING)
         this%ridging => proc
      case (ICE_STAGE_OCEAN_HANDOFF)
         this%ocean_handoff => proc
      case default
         return
      end select
      this%is_double(stage) = .false.
      if (present(is_double)) this%is_double(stage) = is_double
   end subroutine hooks_install

   subroutine hooks_reset(this)
      !! Every slot back to the `ice_stage_missing` default (a structure constructor with no
      !! arguments would do the same but crashes nvfortran 26.5).
      class(ice_step_hooks_t), intent(inout) :: this

      this%ocean_import => ice_stage_missing
      this%velocity_to_T => ice_stage_missing
      this%atm_prepare => ice_stage_missing
      this%halo_state => ice_stage_missing
      this%halo_state_post => ice_stage_missing
      this%stress_to_faces => ice_stage_missing
      this%dynamics => ice_stage_missing
      this%transport => ice_stage_missing
      this%ridging => ice_stage_missing
      this%ocean_handoff => ice_stage_missing
      this%is_double = .false.
   end subroutine hooks_reset

   function hooks_installed(this, stage) result(yes)
      !! The slot of `stage` holds something other than the default.
      class(ice_step_hooks_t), intent(in) :: this
      integer, intent(in) :: stage
      logical :: yes

      select case (stage)
      case (ICE_STAGE_OCEAN_IMPORT)
         yes = .not. associated(this%ocean_import, ice_stage_missing)
      case (ICE_STAGE_VELOCITY_TO_T)
         yes = .not. associated(this%velocity_to_T, ice_stage_missing)
      case (ICE_STAGE_ATM_PREPARE)
         yes = .not. associated(this%atm_prepare, ice_stage_missing)
      case (ICE_STAGE_HALO_STATE)
         yes = .not. associated(this%halo_state, ice_stage_missing)
      case (ICE_STAGE_HALO_STATE_POST)
         yes = .not. associated(this%halo_state_post, ice_stage_missing)
      case (ICE_STAGE_STRESS_TO_FACES)
         yes = .not. associated(this%stress_to_faces, ice_stage_missing)
      case (ICE_STAGE_DYNAMICS)
         yes = .not. associated(this%dynamics, ice_stage_missing)
      case (ICE_STAGE_TRANSPORT)
         yes = .not. associated(this%transport, ice_stage_missing)
      case (ICE_STAGE_RIDGING)
         yes = .not. associated(this%ridging, ice_stage_missing)
      case (ICE_STAGE_OCEAN_HANDOFF)
         yes = .not. associated(this%ocean_handoff, ice_stage_missing)
      case default
         yes = .true.   ! a driver stage
      end select
   end function hooks_installed

   pure function ice_stage_name(stage) result(name)
      integer, intent(in) :: stage
      character(len=16) :: name

      select case (stage)
      case (ICE_STAGE_OCEAN_IMPORT)
         name = "ocean_import"
      case (ICE_STAGE_FLUX_ZERO)
         name = "flux_zero"
      case (ICE_STAGE_SAVE_INIT)
         name = "save_init"
      case (ICE_STAGE_VELOCITY_TO_T)
         name = "velocity_to_T"
      case (ICE_STAGE_ATM_PREPARE)
         name = "atm_prepare"
      case (ICE_STAGE_RADIATION)
         name = "radiation"
      case (ICE_STAGE_THERM1)
         name = "therm1"
      case (ICE_STAGE_THERM2)
         name = "therm2"
      case (ICE_STAGE_HALO_STATE)
         name = "halo_state"
      case (ICE_STAGE_AGGREGATE_GHOST)
         name = "aggregate_ghost"
      case (ICE_STAGE_HALO_STATE_POST)
         name = "halo_state_post"
      case (ICE_STAGE_STRESS_TO_FACES)
         name = "stress_to_faces"
      case (ICE_STAGE_DYNAMICS)
         name = "dynamics"
      case (ICE_STAGE_TRANSPORT)
         name = "transport"
      case (ICE_STAGE_RIDGING)
         name = "ridging"
      case (ICE_STAGE_AGGREGATE)
         name = "aggregate"
      case (ICE_STAGE_OCEAN_HANDOFF)
         name = "ocean_handoff"
      case default
         name = "?"
      end select
   end function ice_stage_name

   ! ------------------------------------------------------------------
   ! the plan
   ! ------------------------------------------------------------------

   function ice_step_plan_build(hooks, highfreq) result(plan)
      !! The stage list for these hooks.  `highfreq` (`p%atm%highfreq`) makes
      !! `velocity_to_T` required; otherwise it is not run.
      type(ice_step_hooks_t), intent(in) :: hooks
      logical, intent(in) :: highfreq
      type(ice_step_plan_t) :: plan
      integer :: k

      plan%n = ICE_NSTAGE
      plan%transport_post = ICE_TRANSPORT_POST_NONE
      do k = 1, ICE_NSTAGE
         plan%id(k) = k    ! the stage ids ARE the order
         plan%required(k) = .true.
         plan%present(k) = hooks%installed(k)
         plan%is_double(k) = hooks%is_double(k) .and. plan%present(k)
      end do
      plan%required(ICE_STAGE_VELOCITY_TO_T) = highfreq
      plan%is_hook([ICE_STAGE_OCEAN_IMPORT, ICE_STAGE_VELOCITY_TO_T, ICE_STAGE_ATM_PREPARE, ICE_STAGE_HALO_STATE, &
                    ICE_STAGE_STRESS_TO_FACES, ICE_STAGE_DYNAMICS, ICE_STAGE_TRANSPORT, ICE_STAGE_RIDGING, &
                    ICE_STAGE_HALO_STATE_POST, ICE_STAGE_OCEAN_HANDOFF]) = .true.
      plan%group([ICE_STAGE_OCEAN_IMPORT, ICE_STAGE_VELOCITY_TO_T, ICE_STAGE_ATM_PREPARE, ICE_STAGE_FLUX_ZERO, &
                  ICE_STAGE_SAVE_INIT]) = ICE_GROUP_PREP
      plan%group([ICE_STAGE_RADIATION, ICE_STAGE_THERM1, ICE_STAGE_THERM2]) = ICE_GROUP_THERMO
      plan%group([ICE_STAGE_HALO_STATE, ICE_STAGE_AGGREGATE_GHOST, ICE_STAGE_STRESS_TO_FACES, &
                  ICE_STAGE_DYNAMICS]) = ICE_GROUP_DYNAMICS
      plan%group(ICE_STAGE_TRANSPORT) = ICE_GROUP_TRANSPORT
      plan%group([ICE_STAGE_RIDGING, ICE_STAGE_HALO_STATE_POST, ICE_STAGE_AGGREGATE]) = ICE_GROUP_CLOSE
      plan%group(ICE_STAGE_OCEAN_HANDOFF) = ICE_GROUP_OUT
      plan%enforce_after([ICE_STAGE_THERM2, ICE_STAGE_DYNAMICS, ICE_STAGE_TRANSPORT, ICE_STAGE_AGGREGATE]) = .true.
   end function ice_step_plan_build

   ! ------------------------------------------------------------------
   ! the step
   ! ------------------------------------------------------------------

   subroutine refuse(res, status, stage, msg)
      type(ice_step_result_t), intent(inout) :: res
      integer, intent(in) :: status, stage
      character(len=*), intent(in) :: msg

      res%status = status
      res%stage = stage
      res%message = msg
   end subroutine refuse

   subroutine check_envelope(cice, flux, rad, work, opts, dt, plan, res)
      !! Everything that can be refused before a value is written.
      type(ice_cice_state_t), intent(in) :: cice
      type(ice_flux_t), intent(in) :: flux
      type(ice_rad_state_t), intent(in) :: rad
      type(ice_step_work_t), intent(in) :: work
      type(ice_step_opts_t), intent(in) :: opts
      real(wp), intent(in) :: dt
      type(ice_step_plan_t), intent(in) :: plan
      type(ice_step_result_t), intent(inout) :: res
      integer :: k
      character(len=160) :: list

      ! missing required stages: ALL are named
      list = ""
      do k = 1, ICE_NSTAGE
         if (plan%required(k) .and. .not. plan%present(k)) then
            if (res%stage == 0) res%stage = k
            list = trim(list)//" "//trim(ice_stage_name(k))
         end if
      end do
      if (res%stage /= 0) then
         call refuse(res, ICE_STEP_REFUSED_MISSING, res%stage, "required stage(s) missing:"//trim(list))
         return
      end if
      if (.not. opts%allow_test_doubles) then
         do k = 1, ICE_NSTAGE
            if (plan%required(k) .and. plan%is_double(k)) then
               call refuse(res, ICE_STEP_REFUSED_DOUBLE, k, "stage '"//trim(ice_stage_name(k))// &
                           "' is a test double (not accepted outside tests)")
               return
            end if
         end do
      end if
      if (opts%ndtd /= 1) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "ndtd /= 1 is not supported")
         return
      end if
      if (opts%nranks < 1) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "the rank count must be at least 1")
         return
      end if
      if (.not. (ieee_is_finite(dt) .and. dt > 0.0_wp)) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "the ice step dt must be finite and positive")
         return
      end if
      if (opts%dt_outer > 0.0_wp .and. .not. (abs(dt - opts%dt_outer) <= 1.0e-9_wp*opts%dt_outer)) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "the ice step must equal the outer step")
         return
      end if
      if (.not. (cice%is_init .and. flux%is_init .and. rad%is_init .and. work%is_init)) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "a slot is not initialised")
         return
      end if
      if (.not. ice_slots_agree(flux, cice) .or. cice%nghost < 3) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "slots disagree, or nghost < 3 (the dynamics needs 3)")
         return
      end if
      if (work%nx /= cice%nx .or. work%ny /= cice%ny .or. work%ncat /= cice%ncat .or. work%nilyr /= cice%nilyr &
          .or. work%nslyr /= cice%nslyr .or. rad%nx /= cice%nx .or. rad%ny /= cice%ny .or. rad%ncat /= cice%ncat &
          .or. rad%nilyr /= cice%nilyr) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "work or radiation slot extents differ from the state")
         return
      end if
      if (.not. (cice%mapped .and. flux%mapped .and. rad%mapped .and. work%mapped)) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "a slot is not device-mapped (enter_data)")
         return
      end if
      if (.not. work%wet_set) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "work%wet was never set (set_wet from the land mask)")
         return
      end if
      if (cice%ncat < 1 .or. cice%ncat > ICE_NCAT_MAX .or. cice%nilyr < 1 .or. cice%nilyr > ICE_NILYR_MAX &
          .or. cice%nslyr < 1 .or. cice%nslyr > ICE_NSLYR_MAX) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, 0, "category or layer count outside the compile-time maxima")
         return
      end if
      if (.not. rad%configured) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, ICE_STAGE_RADIATION, "the radiation slot is not configured")
         return
      end if
   end subroutine check_envelope

   subroutine note_exec(res, stage)
      type(ice_step_result_t), intent(inout) :: res
      integer, intent(in) :: stage

      res%n_exec = res%n_exec + 1
      res%executed(res%n_exec) = stage
   end subroutine note_exec

   subroutine run_hook(proc, ctx, stage, res, ok)
      !! Call one hook; a non-zero status stops the step (`ok = .false.`).
      procedure(ice_stage_hook_i) :: proc
      type(ice_step_ctx_t), intent(inout) :: ctx
      integer, intent(in) :: stage
      type(ice_step_result_t), intent(inout) :: res
      logical, intent(out) :: ok
      integer :: st

      st = 0
      call note_exec(res, stage)
      call proc(ctx, st)
      ! a hook that fails on one rank must stop the step on EVERY rank (the next stage holds collectives): one
      ! reduction of the status, a no-op on one rank
      call seam_max_one(ctx%seam, st)
      ok = st == 0
      if (.not. ok) then
         res%stage_status = st
         call refuse(res, ICE_STEP_STAGE_FAILED, stage, "stage '"//trim(ice_stage_name(stage))//"' failed")
      end if
   end subroutine run_hook

   subroutine enforce(cice, opts, res, stage, ok)
      !! Reduce the cell error word (one host sync); a fatal bit ends the step.
      type(ice_cice_state_t), intent(inout) :: cice
      type(ice_step_opts_t), intent(in) :: opts
      type(ice_step_result_t), intent(inout) :: res
      integer, intent(in) :: stage
      logical, intent(out) :: ok
      integer :: is, ie, js, je

      is = cice%nghost + 1
      ie = cice%nghost + cice%nx_phys
      js = cice%nghost + 1
      je = cice%nghost + cice%ny_phys
      call ice_err_reduce(cice%ice_err, cice%nx, cice%ny, is, ie, js, je, cice%i_offset_global, &
                          cice%j_offset_global, cice%nx_global, opts%fatal_mask, res%summary)
      res%err_mask = ior(res%err_mask, res%summary%mask)
      ok = .not. ice_err_is_fatal(res%summary, opts%fatal_mask)
      if (.not. ok) then
         call refuse(res, ICE_STEP_FATAL, stage, "fatal ice error bit(s) after stage '"//trim(ice_stage_name(stage))//"'")
      end if
   end subroutine enforce

   subroutine ice_step_cice(cice, flux, rad, work, hooks, opts, dt, thermo_step, istep, res)
      !! One ice step (module docstring).  `dt` [s] must be the outer step; the
      !! stages run in the order of `res%plan`.  On return `res%status` is
      !! `ICE_STEP_OK` or why not; a refusal wrote nothing.
      type(ice_cice_state_t), intent(inout), target :: cice
      type(ice_flux_t), intent(inout), target :: flux
      type(ice_rad_state_t), intent(inout), target :: rad
      type(ice_step_work_t), intent(inout), target :: work
      type(ice_step_hooks_t), intent(in) :: hooks
      type(ice_step_opts_t), intent(in) :: opts
      real(wp), intent(in) :: dt
      logical, intent(in) :: thermo_step
         !! The ocean thermodynamics step (`dyn%is_thermo_step()`).
      integer, intent(in) :: istep
      type(ice_step_result_t), intent(out) :: res
      type(ice_step_ctx_t) :: ctx
      integer :: is, ie, js, je, nx, ny, ierr, istat, kst, kfirst, klast
      logical :: ok, led_on

      res%plan = ice_step_plan_build(hooks, cice%p%atm%highfreq)
      ! The envelope refuses before the first collective of the step, on a rank-local condition.  Every term of it is
      ! rank-uniform by construction (the stage plan, `ndtd`, the rank count, the outer step and the slot extents all
      ! come from the configuration and the time loop, `nghost` is one value for the run, the tile extents enter only
      ! through shapes that the engine already checked against the grid), so every rank refuses together and none is
      ! left waiting in a halo; a collective assertion of that at setup would only repeat the engine's own checks.
      call check_envelope(cice, flux, rad, work, opts, dt, res%plan, res)
      if (res%status /= ICE_STEP_OK) return

      ctx%cice => cice
      ctx%flux => flux
      ctx%rad => rad
      ctx%work => work
      ctx%dt = dt
      ctx%istep = istep
      ctx%thermo_step = thermo_step
      ctx%transport_post = res%plan%transport_post
      ctx%seam = opts%seam
      nx = cice%nx
      ny = cice%ny
      is = cice%nghost + 1
      ie = cice%nghost + cice%nx_phys
      js = cice%nghost + 1
      je = cice%nghost + cice%ny_phys

      call ice_err_clear(cice%ice_err, nx, ny)

      ! ---- prep group: the inputs (work slot only), then the first writes ----
      call run_hook(hooks%ocean_import, ctx, ICE_STAGE_OCEAN_IMPORT, res, ok)
      if (.not. ok) return
      if (res%plan%required(ICE_STAGE_VELOCITY_TO_T)) then
         call run_hook(hooks%velocity_to_T, ctx, ICE_STAGE_VELOCITY_TO_T, res, ok)
         if (.not. ok) return
      end if
      call run_hook(hooks%atm_prepare, ctx, ICE_STAGE_ATM_PREPARE, res, ok)
      if (.not. ok) return
      if (.not. (ieee_is_finite(work%zlvl) .and. ieee_is_finite(work%zlvs) .and. work%zlvl > 0.0_wp &
                 .and. work%zlvs > 0.0_wp)) then
         call refuse(res, ICE_STEP_REFUSED_ENVELOPE, ICE_STAGE_ATM_PREPARE, &
                     "the forcing heights zlvl, zlvs must be finite and positive")
         return
      end if
      call note_exec(res, ICE_STAGE_FLUX_ZERO)
      call ice_flux_zero(flux)
      call note_exec(res, ICE_STAGE_SAVE_INIT)
      call ice_save_init(cice)
      led_on = .false.
      if (associated(opts%ledger)) led_on = opts%ledger%on
      if (led_on) call opts%ledger%begin(cice, dt, work%fsnow, work%frain, work%flw, &
                                         .not. opts%skip_thermo)

      ! ---- thermodynamics group: radiation + therm1 + through-ice shortwave are ONE call ----
      if (.not. opts%skip_thermo) then
         call note_exec(res, ICE_STAGE_RADIATION)
         call ice_step_sw_therm1(rad, cice, flux, work, is, ie, js, je, dt, ierr, istat)
         ! decided on the reduced values: the stages after this one are collective
         call seam_max_one(opts%seam, ierr)
         call seam_max_one(opts%seam, istat)
         if (ierr /= ICE_RAD_OK) then
            res%stage_status = ierr
            call refuse(res, ICE_STEP_STAGE_FAILED, ICE_STAGE_RADIATION, "stage 'radiation' failed")
            return
         end if
         call note_exec(res, ICE_STAGE_THERM1)
         if (istat /= 0) then
            res%stage_status = istat
            call refuse(res, ICE_STEP_STAGE_FAILED, ICE_STAGE_THERM1, "stage 'therm1' failed")
            return
         end if
         if (led_on) call opts%ledger%probe(ICE_LT_THERM1, cice, flux)
         call note_exec(res, ICE_STAGE_THERM2)
         kfirst = ICE_THERM2_ALL
         klast = ICE_THERM2_ALL
         if (led_on) then
            kfirst = 1
            klast = 4
         end if
         do kst = kfirst, klast
            call ice_step_therm2(cice, flux, work, is, ie, js, je, dt, stage=kst)
            if (led_on) call opts%ledger%probe(ICE_LT_REMAP + kst - 1, cice, flux)
         end do
      end if
      call enforce(cice, opts, res, ICE_STAGE_THERM2, ok)
      if (.not. ok) return

      ! ---- dynamics group: ghost ring and ghost aggregates first ----
      call run_hook(hooks%halo_state, ctx, ICE_STAGE_HALO_STATE, res, ok)
      if (.not. ok) return
      call note_exec(res, ICE_STAGE_AGGREGATE_GHOST)
      call ice_update_state(cice, .true.)
      ! history diagnostics only (dvidtt/daidtt vs dvidtd/daidtd): copy of the post-thermodynamics
      ! aggregates into the flux slot's scratch; nothing the model reads.
      call ice_snap_thermo(flux, cice, dt)
      call run_hook(hooks%stress_to_faces, ctx, ICE_STAGE_STRESS_TO_FACES, res, ok)
      if (.not. ok) return
      call run_hook(hooks%dynamics, ctx, ICE_STAGE_DYNAMICS, res, ok)
      if (.not. ok) return
      call enforce(cice, opts, res, ICE_STAGE_DYNAMICS, ok)
      if (.not. ok) return

      ! ---- transport, enforced alone, then the closing group ----
      call run_hook(hooks%transport, ctx, ICE_STAGE_TRANSPORT, res, ok)
      if (.not. ok) return
      if (led_on) call opts%ledger%probe(ICE_LT_TRANSPORT, cice, flux)
      call enforce(cice, opts, res, ICE_STAGE_TRANSPORT, ok)
      if (.not. ok) return
      call run_hook(hooks%ridging, ctx, ICE_STAGE_RIDGING, res, ok)
      if (.not. ok) return
      if (led_on) then
         call opts%ledger%probe(ICE_LT_RIDGING, cice, flux)
         call opts%ledger%end_step(opts%seam)
      end if
      call run_hook(hooks%halo_state_post, ctx, ICE_STAGE_HALO_STATE_POST, res, ok)
      if (.not. ok) return
      call note_exec(res, ICE_STAGE_AGGREGATE)
      call ice_update_state(cice, .true.)
      call enforce(cice, opts, res, ICE_STAGE_AGGREGATE, ok)
      if (.not. ok) return

      ! ---- hand-off ----
      call run_hook(hooks%ocean_handoff, ctx, ICE_STAGE_OCEAN_HANDOFF, res, ok)
   end subroutine ice_step_cice

end module rdb_ice_step_cice
