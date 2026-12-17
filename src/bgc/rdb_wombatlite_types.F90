!! WOMBAT-lite slot type: the index handles of the 13 biogeochemical tracers.
module rdb_wombatlite_types
   !! The `ocean_wombatlite_t` slot of `ocean_state_t`. WOMBAT-lite (Buchanan et al., 2025,
   !! WOMBAT-lite model description) carries 13 prognostic tracers in mol kg-1: nitrate, phytoplankton
   !! carbon / iron / chlorophyll, zooplankton carbon / iron, detritus carbon / iron, calcium
   !! carbonate, dissolved inorganic carbon, alkalinity, dissolved iron and oxygen.
   !!
   !! The tracers themselves live in the tracer registry (`multilayer_state_t%tracers(:)`, passive,
   !! `budget_id = NONE`), so every registry-driven operator moves them with no code here. This slot
   !! holds only their registry positions, so a kernel indexes `tracers(wl%idx(WL_NO3))` and never
   !! looks a tracer up by name.
   !!
   !! No device data: the slot is a handful of host integers, so there is no `enter_data` /
   !! `exit_data` term and `bytes` is 0. The sediment pools (2-D, restart state) arrive with the
   !! sinking kernel, which is their first writer; that change adds the arrays together with their
   !! device mapping, restart registration and `bytes` terms (gated on `enable`, per the memory
   !! gating contract in `docs/codebase/CONTRACTS.md`).
   use, intrinsic :: iso_fortran_env, only: int64
   implicit none
   private

   public :: ocean_wombatlite_t
   public :: WL_NTRACER
   public :: WL_NO3, WL_PHY, WL_PHYFE, WL_O2, WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE
   public :: WL_CACO3, WL_DIC, WL_ALK, WL_FE, WL_PCHL
   public :: WL_NAME, WL_LONG_NAME, WL_UNITS

   integer, parameter :: WL_NTRACER = 13
      !! Number of WOMBAT-lite prognostic tracers.
   integer, parameter :: WL_NO3 = 1
      !! Slot ordinal of nitrate (mol N kg-1).
   integer, parameter :: WL_PHY = 2
      !! Slot ordinal of phytoplankton carbon.
   integer, parameter :: WL_PHYFE = 3
      !! Slot ordinal of phytoplankton iron.
   integer, parameter :: WL_O2 = 4
      !! Slot ordinal of dissolved oxygen.
   integer, parameter :: WL_ZOO = 5
      !! Slot ordinal of zooplankton carbon.
   integer, parameter :: WL_ZOOFE = 6
      !! Slot ordinal of zooplankton iron.
   integer, parameter :: WL_DET = 7
      !! Slot ordinal of detrital carbon.
   integer, parameter :: WL_DETFE = 8
      !! Slot ordinal of detrital iron.
   integer, parameter :: WL_CACO3 = 9
      !! Slot ordinal of calcium carbonate.
   integer, parameter :: WL_DIC = 10
      !! Slot ordinal of dissolved inorganic carbon.
   integer, parameter :: WL_ALK = 11
      !! Slot ordinal of alkalinity.
   integer, parameter :: WL_FE = 12
      !! Slot ordinal of dissolved iron.
   integer, parameter :: WL_PCHL = 13
      !! Slot ordinal of phytoplankton chlorophyll.

   character(len=8), parameter :: WL_NAME(WL_NTRACER) = [character(len=8) :: &
                                                         "no3", "phy", "phyfe", "o2", "zoo", "zoofe", "det", "detfe", &
                                                         "caco3", "dic", "alk", "fe", "pchl"]
      !! Registry names, in registration order (also the diagnostic and restart names).
   character(len=32), parameter :: WL_LONG_NAME(WL_NTRACER) = [character(len=32) :: &
                                                               "Nitrate", "Phytoplankton", "Phytoplankton iron content", "Oxygen", &
                                                               "Zooplankton", "Zooplankton iron content", "Detritus", &
                                                               "Detrital iron content", "CaCO3", "Dissolved Inorganic Carbon", &
                                                               "Alkalinity", "Dissolved Iron", "Phytoplankton chlorophyll"]
      !! Long names, in registration order.
   character(len=8), parameter :: WL_UNITS = "mol kg-1"
      !! Units of every tracer (molality; biomass in carbon units).

   type :: ocean_wombatlite_t
      !! Registry positions of the WOMBAT-lite tracers.
      logical :: enable = .false.
         !! `[ocean.wombatlite] enable`. Latched from the config BEFORE `ocean_state_t%init`, which
         !! registers the tracers only when it is set.
      integer :: idx(WL_NTRACER) = 0
         !! `idx(WL_NO3)` ... `idx(WL_PCHL)`: position of each tracer in `multilayer%tracers(:)`.
         !! 0 = not registered.
   contains
      procedure :: init => wombatlite_init
      procedure :: destroy => wombatlite_destroy
      procedure :: bytes => wombatlite_bytes
   end type ocean_wombatlite_t

contains

   pure subroutine wombatlite_init(this)
      !! Reset the handles (no tracer registered). `enable` is left as latched.
      class(ocean_wombatlite_t), intent(inout) :: this
      this%idx = 0
   end subroutine wombatlite_init

   pure subroutine wombatlite_destroy(this)
      !! Back to the default (off, no handles).
      class(ocean_wombatlite_t), intent(inout) :: this
      this%enable = .false.
      this%idx = 0
   end subroutine wombatlite_destroy

   pure function wombatlite_bytes(this) result(nbytes)
      !! Device bytes owned by the slot: none (host integers only; the tracers are counted by the
      !! tracer registry).
      class(ocean_wombatlite_t), intent(in) :: this
      integer(int64) :: nbytes
      nbytes = 0_int64*int(size(this%idx), int64)
   end function wombatlite_bytes

end module rdb_wombatlite_types
