!! O2 acceptance gate: 2-rank vs 1-rank trajectory agreement for the ocean
!! split-RK2 dyn core.
!!
!! Runs one small double-gyre-like problem serially (px=1 reference) and decomposed
!! on the local subdomain, in one binary dispatched by rank count (np=1 and np=2).
!! Asserts:
!!   (a) conservation: global mass after N steps equals step 0 to `MASS_TOL`,
!!       on both the serial and the decomposed run;
!!   (b) finiteness of global mass and KE;
!!   (c) decomposition invariance: decomposed mass and KE agree with the serial
!!       reference to `AGREE_MASS_TOL` and `AGREE_KE_TOL`. On np=1 this is bit-exact;
!!       on np=2 it proves the seam exchange is wired correctly.
!!
!! Grid NX_G=16, NY_G=8, NZ=2, nghost=3. f-plane, flat H0=200 m, 2-gyre wind
!! tau_x(j) = TAUX (1 - cos(2 pi (j-0.5)/NY_G)) seeded by global j, no viscosity or
!! tracer diffusion. The flow crosses the x-seam within N_STEPS=100, so a broken
!! seam exchange shows up in the KE gate.
!!
!! nghost = 3 on all legs: the continuity/tracer PPM is 5-point, so a rank seam
!! needs three ghost columns for full-order reconstruction. At nghost = 2 the seam
!! face falls back to first order and the wall/island legs drift from serial.
!!
!! `ocean_halo_init` is a module singleton: the serial reference is initialised,
!! run and destroyed before the decomposed run is initialised.
#ifdef RDB_ENABLE_MPI
program test_ocean_dyn_mpi
   use, intrinsic :: iso_fortran_env, only: int64
   use rdb_constants, only: wp, GRAVITY, H_VANISHED
   use rdb_grid, only: hgrid_t
   use rdb_decomp, only: decomp_t, decomp_init
   use rdb_ocean_metrics, only: ocean_metrics_t, metrics_fill_cartesian, &
                                metrics_finalize, metrics_apply_land_mask
   use ocean_test_metrics, only: make_cartesian_metrics, destroy_cartesian_metrics
   use rdb_multilayer_state, only: multilayer_state_t
   use rdb_continuity, only: continuity_t
   use rdb_coriolis_adv, only: coriolis_adv_t
   use rdb_eos, only: eos_t
   use rdb_ocean_pressure_force, only: ocean_pressure_force_t
   use rdb_ocean_horizontal_viscosity, only: ocean_horizontal_viscosity_t
   use rdb_ocean_bottom_drag, only: ocean_bottom_drag_t
   use rdb_ocean_surface_stress, only: ocean_surface_stress_t
   use rdb_ocean_vertical_advection, only: ocean_vertical_advection_t
   use rdb_ocean_hdiff_tracer, only: ocean_hdiff_tracer_t
   use rdb_ocean_vdiff, only: ocean_vdiff_t
   use rdb_ocean_vmix, only: ocean_vmix_t
   use rdb_ocean_dyn, only: ocean_dyn_t, ocean_dyn_step_split, ocean_dyn_enable_bt_wide, &
                            SPLIT_SCHEME_PRED_CORR
   use rdb_ocean_boundary_types, only: ocean_bc_state_t, ocean_bc_state_init, &
                                       ocean_bc_state_destroy, ocean_bc_state_set_edges, &
                                       OBC_PERIODIC, ocean_bc_validate_periodic
   use rdb_ocean_halo_state, only: ocean_halo_exchange_ml_state
   use rdb_ocean_halo, only: ocean_halo_init, ocean_halo_destroy, ocean_halo_reserve, &
                             ocean_halo_centre, ocean_halo_is_decomposed
   use rdb_ocean_halo_counters, only: oh_counters_reset, oh_counters_get, oh_counters_msgs, &
                                      oh_counters_packed
   use rdb_barotropic_substep, only: bt_wide_cycle_len
   use rdb_halo, only: halo_allreduce_sum
   use rdb_comm_env, only: comm_env_init, comm_env_setup_roles, comm_env_finalize, &
                           comm_env_rank, comm_env_size, comm_env_compute_comm
   use pic_mpi_lib, only: comm_t, allreduce, MPI_SUM
   implicit none

   ! --- Problem parameters (global) ---
   integer, parameter :: NX_G = 16
      !! Global physical cells in x
   integer, parameter :: NY_G = 8
      !! Global physical cells in y
   integer, parameter :: NZ = 2
      !! Number of vertical layers
   integer, parameter :: NG = 3
      !! Ghost cell width.  3 (not 2) — the continuity/tracer PPM 5-point
      !! reconstruction needs 3 ghost columns for full-order reconstruction
      !! at a rank-seam face (see header).  Serial runs are insensitive
      !! (the array-edge fallback coincides with zero-flux walls there).
   real(wp), parameter :: DX = 50000.0_wp
      !! Cell spacing in x (m)
   real(wp), parameter :: DY = 50000.0_wp
      !! Cell spacing in y (m)
   real(wp), parameter :: H0 = 200.0_wp
      !! Total column depth per layer split evenly
   real(wp), parameter :: F_0 = 1.0e-4_wp
      !! f-plane Coriolis (s^-1)
   real(wp), parameter :: TAUX = 0.1_wp
      !! Wind stress amplitude (N/m^2)
   integer, parameter :: N_STEPS = 100
      !! Outer steps to integrate
   integer, parameter :: N_INNER = 4
      !! Fixed inner substeps (deterministic — no auto_n_inner)
   real(wp), parameter :: DT = 600.0_wp
      !! Outer time step (s)
   real(wp), parameter :: MASS_TOL = 1.0e-12_wp
      !! Conservation tolerance (relative).  Tightened from 1e-6 to 1e-12 in
      !! O3 after the intra-continuity Lie-split seam exchange landed: the
      !! measured decomposed conservation drift is ~3.7e-16 (round-off), so a
      !! 1e-12 gate leaves ~4 orders of margin while being a genuinely tight
      !! band.  Robust: holds bit-for-bit whether or not the Lie-split seam
      !! exchange is present (this flat-bottom all-wall config's column-mass
      !! metric is dominated by the BT-transport renormalisation, which pins
      !! sum_k(h) = H_ref + eta_end to machine precision either way; the seam
      !! exchange corrects PER-LAYER seam transport, verified separately by
      !! test_halo_ocean_mpi's bit-exact primitive round-trip).
   real(wp), parameter :: AGREE_MASS_TOL = 1.0e-12_wp
      !! Decomposition-invariance tolerance for mass (relative).  Tightened
      !! from 1e-6 to 1e-12 in O3; measured decomp-vs-serial mass reldiff is
      !! ~8.5e-16 (round-off).  See MASS_TOL for the robustness rationale.
   real(wp), parameter :: AGREE_KE_TOL = 1.0e-13_wp
      !! Decomposition-invariance tolerance for KE (relative).  Tightened
      !! from 1e-4 to 1e-13 in O4 after the seam-face PPM (nghost = 3) +
      !! has_*-gated flux-renorm fixes landed: measured post-fix KE reldiff
      !! is 5.2e-16 (wall) / 8.5e-16 (island) / 6.4e-16 (periodic) at
      !! N_STEPS = 100 — a 1e-13 gate leaves ~2.5 orders of margin while
      !! catching any seam regression at round-off scale.
   real(wp), parameter :: TRACER_CLOSURE_TOL = 1.0e-12_wp
      !! Tracer conservation tolerance: relative drift of the global salt and heat
      !! sums from their step-0 values. This is the gate that catches a heat leak
      !! the mass and KE checks miss. At the shipped nghost = 3 the drift is round-off,
      !! so 1e-12 leaves margin. At nghost = 2 the seam PPM goes first order and the
      !! structured-T heat sum drifts while uniform-S salt stays clean.
   real(wp), parameter :: TRACER_AGREE_TOL = 1.0e-12_wp
      !! Decomposition-invariance tolerance for the global salt / heat sums
      !! (decomp vs serial, relative).  Same round-off margin as
      !! TRACER_CLOSURE_TOL; catches any future seam regression that moves
      !! tracer transport off the serial trajectory.

   integer :: rank, nprocs, n_fail, total_fail
   type(comm_t) :: comm

   real(wp) :: ref_mass0, ref_massN, ref_ke
   real(wp) :: dec_mass0, dec_massN, dec_ke
   real(wp) :: ref_salt0, ref_saltN, ref_heat0, ref_heatN
   real(wp) :: dec_salt0, dec_saltN, dec_heat0, dec_heatN

   call comm_env_init()
   call comm_env_setup_roles(.false.)
   rank = comm_env_rank()
   nprocs = comm_env_size()
   n_fail = 0

   ! --- Step 1: SERIAL REFERENCE (all ranks, same global grid, px=1) ---
   call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                             ref_salt0, ref_saltN, ref_heat0, ref_heatN)

   ! --- Step 2: DECOMPOSED RUN (rank's local subdomain) ---
   call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                       dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- Assertions ---

   ! (b) Finiteness
   call assert_finite(ref_massN, "serial reference final mass", rank)
   call assert_finite(ref_ke, "serial reference final KE", rank)
   call assert_finite(dec_massN, "decomposed final mass", rank)
   call assert_finite(dec_ke, "decomposed final KE", rank)

   ! (a) Conservation — serial reference
   block
      real(wp) :: drift
      drift = abs(ref_massN - ref_mass0)/max(abs(ref_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL conservation: rank ", rank, &
            " serial ref mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (a) Conservation — decomposed run
   block
      real(wp) :: drift
      drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL conservation: rank ", rank, &
            " decomposed mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance: mass
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4)') "MEASURED mass agreement reldiff=", rel_diff
      if (rel_diff >= AGREE_MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL mass agreement: rank ", rank, &
            " decomp=", dec_massN, " ref=", ref_massN, &
            " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance: KE
   block
      real(wp) :: rel_diff
      ! Avoid divide-by-zero for near-zero KE (trivial IC); use absolute floor.
      rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
         "MEASURED KE agreement reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
      if (rel_diff >= AGREE_KE_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL KE agreement: rank ", rank, &
            " decomp=", dec_ke, " ref=", ref_ke, &
            " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
      end if
   end block

   ! (a)+(c) Salt/heat closure + agreement — wall leg (the gate gap the
   ! seamount heat-leak postmortem exposed).
   call check_tracer_closure_and_agreement("wall", rank, &
                                           ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                           dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- Land (island straddling the seam) leg ---
   ! The KEY assertion is decomposition-invariance with the island:
   ! the seam x-faces between two land cells must be masked consistently
   ! on both the serial (px=1) and decomposed (px=nprocs) runs.  This is
   ! only true if the wet_mask seam exchange in metrics_apply_land_mask
   ! (Part A) is wired correctly.  Labelled "island" for diagnosability.
   call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                             ref_salt0, ref_saltN, ref_heat0, ref_heatN, use_island=.true.)
   call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                       dec_salt0, dec_saltN, dec_heat0, dec_heatN, use_island=.true.)

   ! (b) Finiteness — island leg
   call assert_finite(ref_massN, "island serial reference final mass", rank)
   call assert_finite(ref_ke, "island serial reference final KE", rank)
   call assert_finite(dec_massN, "island decomposed final mass", rank)
   call assert_finite(dec_ke, "island decomposed final KE", rank)

   ! (a) Conservation — island serial reference
   block
      real(wp) :: drift
      drift = abs(ref_massN - ref_mass0)/max(abs(ref_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL island conservation: rank ", rank, &
            " serial ref mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (a) Conservation — island decomposed run
   block
      real(wp) :: drift
      drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL island conservation: rank ", rank, &
            " decomposed mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — island mass
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4)') "MEASURED mass agreement reldiff=", rel_diff
      if (rel_diff >= AGREE_MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL island mass agreement: rank ", rank, &
            " decomp=", dec_massN, " ref=", ref_massN, &
            " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — island KE
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
         "MEASURED KE agreement reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
      if (rel_diff >= AGREE_KE_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL island KE agreement: rank ", rank, &
            " decomp=", dec_ke, " ref=", ref_ke, &
            " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
      end if
   end block

   ! (a)+(c) Salt/heat closure + agreement — island leg
   call check_tracer_closure_and_agreement("island", rank, &
                                           ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                           dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- Periodic-x (Eady channel) leg ---
   ! Exercises the multi-rank periodic wraparound: rank 0's west ghost is
   ! filled from the last rank's east interior THROUGH the halo module (a
   ! rank-to-rank message under decomposition, a local wrap at px=1).  The
   ! wall/island legs never cross the domain-wrap seam.  Decomposition-
   ! invariance here proves the periodic rank link is wired correctly.
   call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                             ref_salt0, ref_saltN, ref_heat0, ref_heatN, use_periodic=.true.)
   call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                       dec_salt0, dec_saltN, dec_heat0, dec_heatN, use_periodic=.true.)

   ! (b) Finiteness — periodic leg
   call assert_finite(ref_massN, "periodic serial reference final mass", rank)
   call assert_finite(ref_ke, "periodic serial reference final KE", rank)
   call assert_finite(dec_massN, "periodic decomposed final mass", rank)
   call assert_finite(dec_ke, "periodic decomposed final KE", rank)

   ! (a) Conservation — periodic serial reference
   block
      real(wp) :: drift
      drift = abs(ref_massN - ref_mass0)/max(abs(ref_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL periodic conservation: rank ", rank, &
            " serial ref mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (a) Conservation — periodic decomposed run
   block
      real(wp) :: drift
      drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL periodic conservation: rank ", rank, &
            " decomposed mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — periodic mass
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4)') "MEASURED mass agreement reldiff=", rel_diff
      if (rel_diff >= AGREE_MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL periodic mass agreement: rank ", rank, &
            " decomp=", dec_massN, " ref=", ref_massN, &
            " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — periodic KE
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
         "MEASURED KE agreement reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
      if (rel_diff >= AGREE_KE_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL periodic KE agreement: rank ", rank, &
            " decomp=", dec_ke, " ref=", ref_ke, &
            " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
      end if
   end block

   ! (a)+(c) Salt/heat closure + agreement — periodic leg
   call check_tracer_closure_and_agreement("periodic", rank, &
                                           ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                           dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- POISONED WALL leg ---
   ! The ghost-poison mechanism must be transparent when every poisoned cell is
   ! overwritten by the next exchange: the poisoned decomposed run must match the
   ! unpoisoned serial reference to the same tolerances.
   ! Wall (no periodic axes): no edge qualifies on np=1 (no-op). On np=2 the MPI
   ! seam edges are poisoned and overwritten by `ocean_halo_exchange_ml_state`
   ! at each stage. The serial reference runs with poison OFF.
   call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                             ref_salt0, ref_saltN, ref_heat0, ref_heatN)
   call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                       dec_salt0, dec_saltN, dec_heat0, dec_heatN, &
                       use_poison=.true.)

   ! (b) Finiteness — poisoned wall leg
   call assert_finite(dec_massN, "poison-wall decomposed final mass", rank)
   call assert_finite(dec_ke, "poison-wall decomposed final KE", rank)

   ! (a) Conservation — poisoned wall decomposed run
   block
      real(wp) :: drift
      drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL poison-wall conservation: rank ", rank, &
            " decomposed mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — poisoned wall mass + KE
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4)') &
         "MEASURED poison-wall mass agreement reldiff=", rel_diff
      if (rel_diff >= AGREE_MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL poison-wall mass agreement: rank ", rank, &
            " decomp=", dec_massN, " ref=", ref_massN, &
            " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
      end if
   end block
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
         "MEASURED poison-wall KE reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
      if (rel_diff >= AGREE_KE_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL poison-wall KE agreement: rank ", rank, &
            " decomp=", dec_ke, " ref=", ref_ke, &
            " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
      end if
   end block
   call check_tracer_closure_and_agreement("poison-wall", rank, &
                                           ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                           dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- POISONED PERIODIC leg ---
   ! On a periodic-x run bc%periodic_x = .true., so ALL ranks' west and east
   ! ghost bands are poisoned (single-rank: local wrap refills them; multi-rank:
   ! halo exchange + periodic wrap refill them).  Proves the wrap/exchange chain
   ! covers the bands on BOTH single-rank and multi-rank.
   call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                             ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                             use_periodic=.true.)
   call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                       dec_salt0, dec_saltN, dec_heat0, dec_heatN, &
                       use_periodic=.true., use_poison=.true.)

   ! (b) Finiteness — poisoned periodic leg
   call assert_finite(dec_massN, "poison-periodic decomposed final mass", rank)
   call assert_finite(dec_ke, "poison-periodic decomposed final KE", rank)

   ! (a) Conservation — poisoned periodic decomposed run
   block
      real(wp) :: drift
      drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
      if (drift >= MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4)') &
            "FAIL poison-periodic conservation: rank ", rank, &
            " decomposed mass drift=", drift, " >= tol=", MASS_TOL
      end if
   end block

   ! (c) Decomposition-invariance — poisoned periodic mass + KE
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4)') &
         "MEASURED poison-periodic mass agreement reldiff=", rel_diff
      if (rel_diff >= AGREE_MASS_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL poison-periodic mass agreement: rank ", rank, &
            " decomp=", dec_massN, " ref=", ref_massN, &
            " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
      end if
   end block
   block
      real(wp) :: rel_diff
      rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
      if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
         "MEASURED poison-periodic KE reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
      if (rel_diff >= AGREE_KE_TOL) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
            "FAIL poison-periodic KE agreement: rank ", rank, &
            " decomp=", dec_ke, " ref=", ref_ke, &
            " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
      end if
   end block
   call check_tracer_closure_and_agreement("poison-periodic", rank, &
                                           ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                           dec_salt0, dec_saltN, dec_heat0, dec_heatN)

   ! --- BT_HALO=4 wall leg ---
   ! The wide-halo march-in path must reproduce the serial (bt_halo=0) trajectory
   ! bit for bit, not merely within tolerance. On np=1 every reldiff is exactly 0.
   ! Skipped when ng_wide = NG + 4 = 7 exceeds min(nx_phys, ny_phys) (np>2 gives nxl=4).
   ! Expected exchange counts per step (2 RK2 stages, num_cycles=2):
   !   bt_group=6, centre_2d=2, face_x_2d=6, face_y_2d=6, bt_u_mid=0.
   if (nprocs <= 2) then
      call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                                ref_salt0, ref_saltN, ref_heat0, ref_heatN)
      call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                          dec_salt0, dec_saltN, dec_heat0, dec_heatN, &
                          use_bt_halo=4)

      ! (b) Finiteness — bt_halo wall leg
      call assert_finite(dec_massN, "bt_halo wall decomposed final mass", rank)
      call assert_finite(dec_ke, "bt_halo wall decomposed final KE", rank)

      ! (a) Conservation — bt_halo wall decomposed
      block
         real(wp) :: drift
         drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
         if (drift >= MASS_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4)') &
               "FAIL bt_halo conservation: rank ", rank, &
               " decomposed mass drift=", drift, " >= tol=", MASS_TOL
         end if
      end block

      ! (c) Decomposition-invariance — bt_halo wall mass + KE
      block
         real(wp) :: rel_diff
         rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
         if (rank == 0) write (*, '(a,es12.4)') &
            "MEASURED bt_halo wall mass agreement reldiff=", rel_diff
         if (rel_diff >= AGREE_MASS_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
               "FAIL bt_halo wall mass agreement: rank ", rank, &
               " decomp=", dec_massN, " ref=", ref_massN, &
               " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
         end if
      end block
      block
         real(wp) :: rel_diff
         rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
         if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
            "MEASURED bt_halo wall KE reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
         if (rel_diff >= AGREE_KE_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
               "FAIL bt_halo wall KE agreement: rank ", rank, &
               " decomp=", dec_ke, " ref=", ref_ke, &
               " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
         end if
      end block
      call check_tracer_closure_and_agreement("bt_halo-wall", rank, &
                                              ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                              dec_salt0, dec_saltN, dec_heat0, dec_heatN)

      ! --- POISONED BT_HALO=4 wall leg ---
      ! Ghost-band sentinels beyond ng_wide must be overwritten by entry_exchange;
      ! the poisoned run must agree with the unpoisoned serial reference.
      call run_serial_reference(ref_mass0, ref_massN, ref_ke, &
                                ref_salt0, ref_saltN, ref_heat0, ref_heatN)
      call run_decomposed(dec_mass0, dec_massN, dec_ke, &
                          dec_salt0, dec_saltN, dec_heat0, dec_heatN, &
                          use_bt_halo=4, use_poison=.true.)

      ! (b) Finiteness — poisoned bt_halo wall leg
      call assert_finite(dec_massN, "poison-bt_halo decomposed final mass", rank)
      call assert_finite(dec_ke, "poison-bt_halo decomposed final KE", rank)

      ! (a) Conservation — poisoned bt_halo decomposed
      block
         real(wp) :: drift
         drift = abs(dec_massN - dec_mass0)/max(abs(dec_mass0), 1.0_wp)
         if (drift >= MASS_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4)') &
               "FAIL poison-bt_halo conservation: rank ", rank, &
               " decomposed mass drift=", drift, " >= tol=", MASS_TOL
         end if
      end block

      ! (c) Decomposition-invariance — poisoned bt_halo mass + KE
      block
         real(wp) :: rel_diff
         rel_diff = abs(dec_massN - ref_massN)/max(abs(ref_massN), 1.0_wp)
         if (rank == 0) write (*, '(a,es12.4)') &
            "MEASURED poison-bt_halo mass agreement reldiff=", rel_diff
         if (rel_diff >= AGREE_MASS_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
               "FAIL poison-bt_halo mass agreement: rank ", rank, &
               " decomp=", dec_massN, " ref=", ref_massN, &
               " reldiff=", rel_diff, " >= tol=", AGREE_MASS_TOL
         end if
      end block
      block
         real(wp) :: rel_diff
         rel_diff = abs(dec_ke - ref_ke)/max(abs(ref_ke), 1.0_wp)
         if (rank == 0) write (*, '(a,es12.4,a,es12.4,a,es12.4)') &
            "MEASURED poison-bt_halo KE reldiff=", rel_diff, " ref_ke=", ref_ke, " dec_ke=", dec_ke
         if (rel_diff >= AGREE_KE_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4,a,es12.4,a,es12.4,a,es12.4)') &
               "FAIL poison-bt_halo KE agreement: rank ", rank, &
               " decomp=", dec_ke, " ref=", ref_ke, &
               " reldiff=", rel_diff, " >= tol=", AGREE_KE_TOL
         end if
      end block
      call check_tracer_closure_and_agreement("poison-bt_halo", rank, &
                                              ref_salt0, ref_saltN, ref_heat0, ref_heatN, &
                                              dec_salt0, dec_saltN, dec_heat0, dec_heatN)
   end if

   ! --- Wide-halo reach legs: 1-rank identity + poisoned-ring proof ---
   if (nprocs <= 2) call check_wide_reach_legs()

   ! --- Report ---
   comm = comm_env_compute_comm()
   call comm%barrier()
   if (n_fail > 0) then
      write (*, '(a,i0,a,i0,a,i0,a)') &
         "Rank ", rank, ": ", n_fail, " check(s) FAILED (nprocs=", nprocs, ")"
   else
      write (*, '(a,i0,a,i0,a)') &
         "Rank ", rank, ": all checks PASSED (nprocs=", nprocs, ")"
   end if
   total_fail = n_fail
   call allreduce(comm, total_fail, MPI_SUM)
   call comm_env_finalize()
   if (total_fail > 0) error stop 1

contains

   ! =======================================================================
   ! Island land-mask helper: init + fill cartesian metrics, seed a small
   ! rectangular island that straddles the np=2 x-seam (global cells
   ! i_global in [NX_G/2-1, NX_G/2+1], j_global in [NY_G/2-1, NY_G/2+1]),
   ! apply the land mask (which triggers the seam exchange in Part A),
   ! then map to device.
   !
   ! Call AFTER ocean_halo_init and ms%init; BEFORE ms%enter_data and the
   ! !$acc enter data copyin(ms, ...) call.
   ! =======================================================================
   subroutine make_cartesian_metrics_island(metrics, grid, ms, decomp, &
                                            nx_g_in, ny_g_in, &
                                            per_x, per_y, north_fold)
      type(ocean_metrics_t), intent(inout) :: metrics
      type(hgrid_t), intent(in) :: grid
      type(multilayer_state_t), intent(inout) :: ms
      type(decomp_t), intent(in) :: decomp
      integer, intent(in) :: nx_g_in, ny_g_in
      logical, intent(in) :: per_x, per_y, north_fold

      integer :: i, j, k, i_global, j_global
      integer :: nxt, nyt, ng_loc, nz_loc

      nxt = grid%nx_total
      nyt = grid%ny_total
      ng_loc = grid%nghost
      nz_loc = ms%nz_ml

      ! Seed wet_mask so the Part A seam exchange has teeth. A land strip sits on
      ! rank 0's last physical column (i = NX_G/2) and rank 1 is all wet. The seam
      ! u-face has wet_u = wet_T(8) * wet_T(9), and rank 1 sees cell 8 only as a west
      ! ghost. That ghost reads land only if the exchange runs; otherwise it
      ! extrapolates wet = 1, a face opens into the land, and decomposed diverges from
      ! serial. Seed only the physical region and extrapolate the ghosts: seeding
      ! ghosts by global index would make the exchange unnecessary.
      ms%wet_mask = 1.0_wp
      do j = ng_loc + 1, ng_loc + grid%ny_phys
         j_global = (j - ng_loc) + decomp%j_start - 1
         do i = ng_loc + 1, ng_loc + grid%nx_phys
            i_global = (i - ng_loc) + decomp%i_start - 1
            if (i_global == nx_g_in/2 .and. &
                j_global >= ny_g_in/2 - 1 .and. j_global <= ny_g_in/2 + 1) then
               ms%wet_mask(i, j) = 0.0_wp
            end if
         end do
      end do
      ! Constant-extrapolate wet_mask into the ghost band (production
      ! bathymetry-fill pattern): west/east ghost columns copy the nearest
      ! physical column, south/north ghost rows copy the nearest physical row.
      ! This deliberately puts the WRONG value in the seam ghost so only the
      ! Part A exchange can correct it.
      do j = 1, nyt
         do i = 1, ng_loc
            ms%wet_mask(i, j) = ms%wet_mask(ng_loc + 1, j)
            ms%wet_mask(nxt - ng_loc + i, j) = ms%wet_mask(nxt - ng_loc, j)
         end do
      end do
      do i = 1, nxt
         do j = 1, ng_loc
            ms%wet_mask(i, j) = ms%wet_mask(i, ng_loc + 1)
            ms%wet_mask(i, nyt - ng_loc + j) = ms%wet_mask(i, nyt - ng_loc)
         end do
      end do

      ! Floor h_layer to H_VANISHED at the land cells (same single-column
      ! strip as the wet_mask seeding above) so no layer has zero thickness;
      ! zero the layer velocities there.  The zeroed face metrics prevent
      ! flux across the land faces regardless.  Physical region only (ghosts
      ! are handled by the initial halo exchange / const-extrap).
      do k = 1, nz_loc
         do j = ng_loc + 1, ng_loc + grid%ny_phys
            j_global = (j - ng_loc) + decomp%j_start - 1
            do i = ng_loc + 1, ng_loc + grid%nx_phys
               i_global = (i - ng_loc) + decomp%i_start - 1
               if (i_global == nx_g_in/2 .and. &
                   j_global >= ny_g_in/2 - 1 .and. j_global <= ny_g_in/2 + 1) then
                  ms%h_layer(i, j, k) = H_VANISHED
                  ms%u_face_x_layer(i, j, k) = 0.0_wp
                  ms%v_face_y_layer(i, j, k) = 0.0_wp
               end if
            end do
         end do
      end do

      ! Build uniform Cartesian metrics, derive inverses.
      call metrics%init(grid)
      call metrics_fill_cartesian(metrics, grid, grid%dx, grid%dy)
      call metrics_finalize(metrics)
      ! Multi-rank seam ghost fill of wet_mask BEFORE the land mask (O3): the
      ! seam ghost columns must carry the neighbour rank's real wet_T so the
      ! derived wet_u/wet_v/wet_q close the seam faces.  Mirrors what
      ! configure_ocean_land_mask does in production, incl. the is_decomposed
      ! guard (px=1 serial reference ⇒ no-op skip).  ocean_halo_init has
      ! already run in the calling run_* subroutine.
      ! Init-time host path: wet_mask is not yet device-mapped (this runs
      ! before ms%enter_data / the metrics copyin below).
      if (ocean_halo_is_decomposed()) then
         call ocean_halo_centre(ms%wet_mask, device_resident=.false.)
      end if
      call metrics_apply_land_mask(metrics, ms%wet_mask, grid, per_x, per_y, north_fold)
      !$omp target enter data map(to: metrics)
      call metrics%enter_data()
   end subroutine make_cartesian_metrics_island

   ! =======================================================================
   ! Serial reference: full NX_G x NY_G grid, px=py=1, rank=0 everywhere.
   ! Every rank builds the SAME identical serial run.
   ! =======================================================================
   subroutine run_serial_reference(mass0, massN, ke_out, salt0, saltN, heat0, heatN, &
                                   use_island, use_periodic, use_n_inner)
      real(wp), intent(out) :: mass0, massN, ke_out
      real(wp), intent(out) :: salt0, saltN, heat0, heatN
         !! Global interior salt / heat sums (Σ hS·area / Σ hT·area) at step
         !! 0 and step N.  Salt is a UNIFORM tracer, heat is STRUCTURED — the
         !! salt-vs-heat discriminator for the decomposed-PPM seam leak.
      logical, intent(in), optional :: use_island
         !! When .true., seed a small island straddling the x-seam and apply
         !! the land mask before stepping.  Default .false. = all-wet.
      logical, intent(in), optional :: use_periodic
         !! When .true., apply periodic-x boundary conditions (west <-> east wrap).
         !! Default .false. = all-wall.
      integer, intent(in), optional :: use_n_inner
         !! Inner substeps per stage (default `N_INNER`).

      integer :: n_inner_run
      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(coriolis_adv_t) :: cor
      type(ocean_pressure_force_t) :: pgf
      type(ocean_horizontal_viscosity_t) :: hv
      type(ocean_bottom_drag_t) :: bd
      type(ocean_surface_stress_t) :: ss
      type(ocean_vertical_advection_t) :: va
      type(ocean_hdiff_tracer_t) :: hd
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      type(eos_t) :: eos
      type(ocean_dyn_t) :: dyn
      type(ocean_bc_state_t) :: bc
      type(decomp_t) :: decomp

      integer :: step, ng_use
      real(wp) :: local_mass0, local_massN, local_ke
      logical :: island_run, periodic_run

      island_run = .false.
      if (present(use_island)) island_run = use_island
      periodic_run = .false.
      if (present(use_periodic)) periodic_run = use_periodic

      ! nghost = 3 on every leg: PPM 5-point seam-face stencil (see header).
      ng_use = NG

      ! Full global grid on px=py=1 (rank 0 everywhere — serial reference)
      call decomp_init(decomp, NX_G, NY_G, 1, 1, 0)
      call ocean_halo_init(decomp, ng_use, periodic_run, .false.)
      call ocean_halo_reserve(NZ, 0)

      call grid%init(NX_G, NY_G, ng_use, DX, DY)

      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      cor%f_0 = F_0
      call cor%init(grid, nz_ml=NZ)
      call pgf%init(grid, nz_ml=NZ)
      call hv%init(grid, nz_ml=NZ)
      call bd%init(grid, nz_ml=NZ)
      call ss%init(grid, nz_ml=NZ)
      call va%init(grid, nz_ml=NZ)
      call hd%init(grid, nz_ml=NZ)
      call vd%init(grid, nz_ml=NZ)
      call vmix%init(grid, nz_ml=NZ)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=NZ)

      ! Set boundary conditions.  Periodic-x: west+east both OBC_PERIODIC;
      ! validate derives periodic_x = .true. and checks nghost >= 3.
      ! Wall legs: all-WALL, single-rank so all edges physical.
      call ocean_bc_state_init(bc, grid, nz_ml=NZ)
      if (periodic_run) then
         bc%west%bc_type = OBC_PERIODIC
         bc%east%bc_type = OBC_PERIODIC
         call ocean_bc_validate_periodic(bc)
         ! Serial reference (px=1): west and east are the periodic wrap edges.
         call ocean_bc_state_set_edges(bc, .true., .true., .true., .true.)
      else
         call ocean_bc_state_set_edges(bc, .true., .true., .true., .true.)
      end if

      ! Seed IC and wind stress (full global domain)
      call seed_ic_and_wind(ms, ss, eos, decomp, NX_G, NY_G, grid%nx_total, grid%ny_total, ng_use, NZ)

      dyn%bt_work%bt_H_ref = real(NZ, wp)*(H0/real(NZ, wp))  ! = H0

      ! Initial halo fill
      call ocean_halo_exchange_ml_state(ms, device_resident=.false.)

      if (island_run) then
         call make_cartesian_metrics_island(metrics, grid, ms, decomp, &
                                            NX_G, NY_G, .false., .false., .false.)
      else
         call make_cartesian_metrics(metrics, grid)
      end if
      !$omp target enter data map(to: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ms%enter_data()
      call ct%enter_data()
      call cor%enter_data()
      call pgf%enter_data()
      call hv%enter_data()
      call bd%enter_data()
      call ss%enter_data()
      call va%enter_data()
      call hd%enter_data()
      call vd%enter_data()
      call vmix%enter_data()
      call dyn%enter_data()

      ! Measure initial mass + tracer sums
      !$omp target update from(ms%h_layer)
      !$omp target update from(ms%tracers(ms%idx_salinity)%c)
      !$omp target update from(ms%tracers(ms%idx_temperature)%c)
      local_mass0 = interior_mass_sum(ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)
      mass0 = local_mass0  ! serial — no allreduce needed; same on all ranks
      salt0 = interior_tracer_sum(ms%tracers(ms%idx_salinity)%c, ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)
      heat0 = interior_tracer_sum(ms%tracers(ms%idx_temperature)%c, ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)

      n_inner_run = N_INNER
      if (present(use_n_inner)) n_inner_run = use_n_inner

      ! Step N_STEPS
      do step = 1, N_STEPS
         call ocean_dyn_step_split( &
            grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
            va, hd, vd, vmix, ms, DT, n_inner_run, bc=bc)
      end do

      ! Pull state to host for measurement
      !$omp target update from(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      !$omp target update from(ms%tracers(ms%idx_salinity)%c)
      !$omp target update from(ms%tracers(ms%idx_temperature)%c)

      local_massN = interior_mass_sum(ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)
      local_ke = interior_ke_sum(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
                                 NX_G, NY_G, ng_use, NZ, DX, DY)
      massN = local_massN
      ke_out = local_ke
      saltN = interior_tracer_sum(ms%tracers(ms%idx_salinity)%c, ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)
      heatN = interior_tracer_sum(ms%tracers(ms%idx_temperature)%c, ms%h_layer, NX_G, NY_G, ng_use, NZ, DX, DY)

      ! Cleanup
      call dyn%exit_data()
      call vmix%exit_data()
      call vd%exit_data()
      call hd%exit_data()
      call va%exit_data()
      call ss%exit_data()
      call bd%exit_data()
      call hv%exit_data()
      call pgf%exit_data()
      call cor%exit_data()
      call ct%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call destroy_cartesian_metrics(metrics)
      call ocean_bc_state_destroy(bc)
      call dyn%destroy(); call vmix%destroy(); call vd%destroy()
      call hd%destroy(); call va%destroy(); call ss%destroy(); call bd%destroy()
      call hv%destroy(); call pgf%destroy(); call cor%destroy(); call ct%destroy()
      call eos%destroy(); call ms%destroy()

      call ocean_halo_destroy()

   end subroutine run_serial_reference

   ! =======================================================================
   ! Decomposed run: each rank operates on its local subdomain.
   ! On np=1 this is identical to the serial reference.
   ! On np=2 the x-seam splits NX_G=16 into two halves.
   ! =======================================================================
   subroutine run_decomposed(mass0, massN, ke_out, salt0, saltN, heat0, heatN, &
                             use_island, use_periodic, use_poison, use_bt_halo, &
                             use_n_inner, use_wide_poison, use_ring_poison)
      real(wp), intent(out) :: mass0, massN, ke_out
      real(wp), intent(out) :: salt0, saltN, heat0, heatN
         !! Global (allreduced) interior salt / heat sums at step 0 and N.
      logical, intent(in), optional :: use_island
         !! When .true., seed a small island straddling the x-seam and apply
         !! the land mask before stepping.  Default .false. = all-wet.
      logical, intent(in), optional :: use_periodic
         !! When .true., apply periodic-x boundary conditions (west <-> east wrap).
         !! Default .false. = all-wall.
      logical, intent(in), optional :: use_poison
         !! When .true., enable ghost-band sentinel-NaN (`dyn%poison_ghosts`).
         !! Every exchange-covered ghost is overwritten each step; the run must
         !! produce IDENTICAL results to the unpoisoned reference.  Default .false.
      integer, intent(in), optional :: use_bt_halo
         !! When > 0, enable the wide-halo BT march-in with this width.
         !! Default 0 = v1 per-substep exchange (bit-identical).
      integer, intent(in), optional :: use_n_inner
         !! Inner substeps per stage (default `N_INNER`).  Anything else skips the
         !! exchange-count canary (its schedule is derived for `N_INNER`).
      integer, intent(in), optional :: use_wide_poison
         !! > 0: `RDB_BT_INHALO_POISON` value for the wide march-in poison hook
         !! (2 = NaN; +10 per EXTRA layer beyond the proven reach).  Default 0 = off.
      integer, intent(in), optional :: use_ring_poison
         !! > 0: `RDB_BT_RING_POISON` value (1 finite, 2 NaN): the OUTER `bt_halo`
         !! ring of every wide array -- the part that sits beyond a PHYSICAL edge,
         !! where no exchange refills it -- is overwritten with garbage.  The
         !! substep's insets must never read it.  Default 0 = off.

      type(hgrid_t) :: grid
      type(ocean_metrics_t) :: metrics
      type(multilayer_state_t) :: ms
      type(continuity_t) :: ct
      type(coriolis_adv_t) :: cor
      type(ocean_pressure_force_t) :: pgf
      type(ocean_horizontal_viscosity_t) :: hv
      type(ocean_bottom_drag_t) :: bd
      type(ocean_surface_stress_t) :: ss
      type(ocean_vertical_advection_t) :: va
      type(ocean_hdiff_tracer_t) :: hd
      type(ocean_vdiff_t) :: vd
      type(ocean_vmix_t) :: vmix
      type(eos_t) :: eos
      type(ocean_dyn_t) :: dyn
      type(ocean_bc_state_t) :: bc
      type(decomp_t) :: decomp

      integer :: nxl, nyl, step, ng_use
      integer :: bt_halo_val, n_inner_run, wide_poison, ring_poison
      real(wp) :: local_mass0, local_massN, local_ke
      real(wp) :: global_mass0, global_massN, global_ke
      real(wp) :: local_salt0, local_saltN, local_heat0, local_heatN
      real(wp) :: global_salt0, global_saltN, global_heat0, global_heatN
      logical :: island_run, periodic_run, poison_run

      island_run = .false.
      if (present(use_island)) island_run = use_island
      periodic_run = .false.
      if (present(use_periodic)) periodic_run = use_periodic
      poison_run = .false.
      if (present(use_poison)) poison_run = use_poison
      bt_halo_val = 0
      if (present(use_bt_halo)) bt_halo_val = use_bt_halo
      n_inner_run = N_INNER
      if (present(use_n_inner)) n_inner_run = use_n_inner
      wide_poison = 0
      if (present(use_wide_poison)) wide_poison = use_wide_poison
      ring_poison = 0
      if (present(use_ring_poison)) ring_poison = use_ring_poison

      ! nghost = 3 on every leg: PPM 5-point seam-face stencil (see header).
      ng_use = NG

      ! Decompose over actual rank count: x-split (px=nprocs, py=1)
      call decomp_init(decomp, NX_G, NY_G, nprocs, 1, rank)
      call ocean_halo_init(decomp, ng_use, periodic_run, .false.)
      ! Reserve worst-case: NZ layers + wide bt_halo if used.
      call ocean_halo_reserve(NZ, merge(NG + bt_halo_val, 0, bt_halo_val > 0))

      nxl = decomp%nx_local
      nyl = decomp%ny_local

      call grid%init(nxl, nyl, ng_use, DX, DY)

      ms%nz_ml = NZ
      call ms%init(grid)
      call ct%init(grid, nz_ml=NZ)
      cor%f_0 = F_0
      call cor%init(grid, nz_ml=NZ)
      call pgf%init(grid, nz_ml=NZ)
      call hv%init(grid, nz_ml=NZ)
      call bd%init(grid, nz_ml=NZ)
      call ss%init(grid, nz_ml=NZ)
      call va%init(grid, nz_ml=NZ)
      call hd%init(grid, nz_ml=NZ)
      call vd%init(grid, nz_ml=NZ)
      call vmix%init(grid, nz_ml=NZ)
      call eos%init(grid)
      call dyn%init(grid, nz_ml=NZ)

      ! Set boundary conditions.  Periodic-x: west+east both OBC_PERIODIC;
      ! validate derives periodic_x = .true. and checks nghost >= 3.
      ! Wall legs: gate seam edges off (MPI seam is never a physical wall).
      call ocean_bc_state_init(bc, grid, nz_ml=NZ)
      if (periodic_run) then
         bc%west%bc_type = OBC_PERIODIC
         bc%east%bc_type = OBC_PERIODIC
         call ocean_bc_validate_periodic(bc)
         ! Under periodic-x decomposition every rank's west and east are
         ! periodic-neighbour links (rank 0's west wraps to the last rank,
         ! etc.).  has_west/has_east from decomp_init are .true. only at
         ! rank-column 0 (west) and px-1 (east); the periodic halo covers
         ! those wrap links; the bc wall-closure is gated off at seams by
         ! has_*.  South/north remain physical walls.
         call ocean_bc_state_set_edges(bc, decomp%has_west, decomp%has_east, &
                                       .true., .true.)
      else
         call ocean_bc_state_set_edges(bc, decomp%has_west, decomp%has_east, &
                                       decomp%has_south, decomp%has_north)
      end if

      ! Seed IC per rank using GLOBAL index (i_global = i_start + i_phys - 1)
      call seed_ic_and_wind(ms, ss, eos, decomp, NX_G, NY_G, grid%nx_total, grid%ny_total, ng_use, NZ)

      dyn%bt_work%bt_H_ref = H0  ! = NZ * (H0/NZ) = H0
      ! Poison-ghost knob: when enabled, sentinel-NaN the exchange-covered
      ! ghost bands at each outer-step start.  Set BEFORE enter_data so the
      ! flag is visible to the step loop on both CPU and GPU paths.
      dyn%poison_ghosts = poison_run

      ! Initial halo fill (fills seam ghosts from neighbours; periodic wrap for
      ! the domain-wrap edges under periodic_run)
      call ocean_halo_exchange_ml_state(ms, device_resident=.false.)

      if (island_run) then
         call make_cartesian_metrics_island(metrics, grid, ms, decomp, &
                                            NX_G, NY_G, .false., .false., .false.)
      else
         call make_cartesian_metrics(metrics, grid)
      end if
      !$omp target enter data map(to: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call ms%enter_data()
      call ct%enter_data()
      call cor%enter_data()
      call pgf%enter_data()
      call hv%enter_data()
      call bd%enter_data()
      call ss%enter_data()
      call va%enter_data()
      call hd%enter_data()
      call vd%enter_data()
      call vmix%enter_data()
      ! Set bt_halo BEFORE enter_data so the GPU-mapped struct has bt_halo=0
      ! (we want 0 there — the CPU dispatch checks the HOST copy after
      ! enable_bt_wide re-sets it; bt_wide arrays are attached separately by
      ! enable_bt_wide).  But we DO need the HOST copy to carry bt_halo_val
      ! before the step loop runs, so set it here on the host side.
      dyn%bt_halo = bt_halo_val
      call dyn%enter_data()
      ! Wide-halo march-in: allocate + GPU-attach bt_wide AFTER enter_data.
      ! No-op when bt_halo_val = 0.
      if (bt_halo_val > 0) then
         call ocean_dyn_enable_bt_wide(dyn, grid, metrics, cor%f_corner, ring_poison=ring_poison)
      end if

      ! Measure initial mass + tracer sums (allreduce over ranks)
      !$omp target update from(ms%h_layer)
      !$omp target update from(ms%tracers(ms%idx_salinity)%c)
      !$omp target update from(ms%tracers(ms%idx_temperature)%c)
      local_mass0 = interior_mass_sum(ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      call halo_allreduce_sum(local_mass0, global_mass0)
      mass0 = global_mass0
      local_salt0 = interior_tracer_sum(ms%tracers(ms%idx_salinity)%c, ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      local_heat0 = interior_tracer_sum(ms%tracers(ms%idx_temperature)%c, ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      call halo_allreduce_sum(local_salt0, global_salt0)
      call halo_allreduce_sum(local_heat0, global_heat0)
      salt0 = global_salt0
      heat0 = global_heat0

      ! Step N_STEPS.  Counter reset AFTER the init-time ml_state fill so
      ! the expectations in check_exchange_counts cover exactly the step loop.
      call oh_counters_reset()
      ! Wide march-in poison hook (read at engine setup in a production run;
      ! set directly here, host-side, after the device mapping).
      dyn%bt_work%inhalo_poison = wide_poison
      do step = 1, N_STEPS
         call ocean_dyn_step_split( &
            grid, metrics, dyn, eos, cor, ct, pgf, hv, bd, ss, &
            va, hd, vd, vmix, ms, DT, n_inner_run, bc=bc)
      end do

      ! EXCHANGE-COUNT GATE (deterministic, load-independent): the semantic
      ! halo-exchange counts over the step loop must match the hand-derived
      ! exchange topology of the split-RK2 step (the RK2 step comm-topology map).
      ! Any change to the exchange set (added / removed / re-cadenced
      ! exchange) fails here and must update the expectations consciously.
      if ((n_inner_run == N_INNER .or. bt_halo_val > 0) .and. wide_poison < 1000) &
         call check_exchange_counts(nprocs > 1, periodic_run, &
                                    dyn%split_scheme == SPLIT_SCHEME_PRED_CORR, &
                                    bt_halo_val, dyn%bt_work%bebt > 0.0_wp, n_inner_run)

      ! Pull state to host for measurement
      !$omp target update from(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer)
      !$omp target update from(ms%tracers(ms%idx_salinity)%c)
      !$omp target update from(ms%tracers(ms%idx_temperature)%c)

      local_massN = interior_mass_sum(ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      local_ke = interior_ke_sum(ms%h_layer, ms%u_face_x_layer, ms%v_face_y_layer, &
                                 nxl, nyl, ng_use, NZ, DX, DY)
      call halo_allreduce_sum(local_massN, global_massN)
      call halo_allreduce_sum(local_ke, global_ke)
      massN = global_massN
      ke_out = global_ke
      local_saltN = interior_tracer_sum(ms%tracers(ms%idx_salinity)%c, ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      local_heatN = interior_tracer_sum(ms%tracers(ms%idx_temperature)%c, ms%h_layer, nxl, nyl, ng_use, NZ, DX, DY)
      call halo_allreduce_sum(local_saltN, global_saltN)
      call halo_allreduce_sum(local_heatN, global_heatN)
      saltN = global_saltN
      heatN = global_heatN

      ! Cleanup
      call dyn%exit_data()
      call vmix%exit_data()
      call vd%exit_data()
      call hd%exit_data()
      call va%exit_data()
      call ss%exit_data()
      call bd%exit_data()
      call hv%exit_data()
      call pgf%exit_data()
      call cor%exit_data()
      call ct%exit_data()
      call ms%exit_data()
      !$omp target exit data map(delete: ms, ct, cor, pgf, hv, bd, ss, va, hd, vd, vmix, dyn)
      call destroy_cartesian_metrics(metrics)
      call ocean_bc_state_destroy(bc)
      call dyn%destroy(); call vmix%destroy(); call vd%destroy()
      call hd%destroy(); call va%destroy(); call ss%destroy(); call bd%destroy()
      call hv%destroy(); call pgf%destroy(); call cor%destroy(); call ct%destroy()
      call eos%destroy(); call ms%destroy()

      call ocean_halo_destroy()

   end subroutine run_decomposed

   ! Wide-halo march-in reach legs (n_inner = 12, bt_halo = 4: five wide exchange
   ! cycles per stage, so a stale ghost front can reach the owned cells). Runs:
   !   REF serial (bt_halo = 0); B bt_halo = 4;
   !   C as B, with NaN written into every wide ghost layer that the proven reach
   !     has invalidated: owned results must be BIT-IDENTICAL to B;
   !   D as C with 8 extra layers, which hits owned cells and must DIFFER from B
   !     (proves the hook is live).
   ! On one rank B must equal REF bit for bit.
   subroutine check_wide_reach_legs()
      real(wp) :: r_m0, r_mN, r_ke, r_s0, r_sN, r_h0, r_hN
      real(wp) :: b_m0, b_mN, b_ke, b_s0, b_sN, b_h0, b_hN
      real(wp) :: c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN
      real(wp) :: d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN
      integer, parameter :: NI = 12, BH = 4

      call run_serial_reference(r_m0, r_mN, r_ke, r_s0, r_sN, r_h0, r_hN, use_n_inner=NI)
      call run_decomposed(b_m0, b_mN, b_ke, b_s0, b_sN, b_h0, b_hN, &
                          use_bt_halo=BH, use_n_inner=NI)
      call assert_finite(b_mN, "wide-reach B final mass", rank)
      call assert_finite(b_ke, "wide-reach B final KE", rank)
      if (nprocs == 1) then
         ! 1-rank identity: bt_halo = W == bt_halo = 0, bitwise.
         call bits_equal("wide-reach 1-rank identity (mass, KE, salt, heat)", &
                         [b_mN, b_ke, b_sN, b_hN], [r_mN, r_ke, r_sN, r_hN])
         call check_wide_ring_legs(BH, NI, [b_mN, b_ke, b_sN, b_hN])
         return
      end if
      block
         real(wp) :: rel
         rel = abs(b_ke - r_ke)/max(abs(r_ke), 1.0_wp)
         if (rank == 0) write (*, '(a,es12.4)') "MEASURED wide-reach n_inner=12 KE reldiff=", rel
         if (rel >= AGREE_KE_TOL) then
            n_fail = n_fail + 1
            write (*, '(a,i0,a,es12.4)') "FAIL wide-reach KE agreement: rank ", rank, " reldiff=", rel
         end if
      end block

      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=BH, use_n_inner=NI, use_wide_poison=2)
      call bits_equal("wide-reach poisoned ring == unpoisoned (mass, KE, salt, heat)", &
                      [c_mN, c_ke, c_sN, c_hN], [b_mN, b_ke, b_sN, b_hN])

      ! Cadence limit: one substep past the new cadence is exactly the proven
      ! reach (`ng_wide - 1` substeps): still bitwise.  Two past it breaks.
      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=BH, use_n_inner=NI, use_wide_poison=1002)
      call bits_equal("wide-reach cadence + 1 (= proven limit), poisoned (mass, KE, salt, heat)", &
                      [c_mN, c_ke, c_sN, c_hN], [b_mN, b_ke, b_sN, b_hN])
      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=BH, use_n_inner=NI, use_wide_poison=2002)
      block
         logical :: same
         same = c_ke == b_ke .and. c_mN == b_mN .and. c_sN == b_sN .and. c_hN == b_hN
         if (same) then
            n_fail = n_fail + 1
            write (*, '(a,i0)') "FAIL wide-reach cadence + 2 did not break the owned result: rank ", rank
         else if (rank == 0) then
            write (*, '(a)') "wide-reach cadence + 2 (one past the proven limit) breaks the owned result (ok)"
         end if
      end block

      call run_decomposed(d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN, &
                          use_bt_halo=BH, use_n_inner=NI, use_wide_poison=2 + 10*8)
      block
         logical :: same
         same = d_ke == b_ke .and. d_mN == b_mN .and. d_sN == b_sN .and. d_hN == b_hN
         if (same) then
            n_fail = n_fail + 1
            write (*, '(a,i0)') "FAIL wide-reach poison hook is vacuous (8 extra layers changed nothing): rank ", rank
         else if (rank == 0) then
            write (*, '(a)') "wide-reach poison hook live: 8 extra layers change the owned result (ok)"
         end if
      end block

      call check_wide_ring_legs(BH, NI, [b_mN, b_ke, b_sN, b_hN])
   end subroutine check_wide_reach_legs

   subroutine check_wide_ring_legs(bh, ni, clean)
      !! `clean` = (mass, KE, salt, heat) of the unpoisoned wall run at width
      !! `bh`.  See the block comment below.
      integer, intent(in) :: bh, ni
      real(wp), intent(in) :: clean(4)
      real(wp) :: c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN
      real(wp) :: d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN
      ! Physical-edge ring: the wide band beyond a physical (non-seam,
      ! non-periodic) edge is never refilled by an exchange.  NaN there for the
      ! whole run (walls on all four sides at np 1; the outer sides at np 2)
      ! must leave every owned result bitwise unchanged -- the insets never
      ! read it.  Wall leg, island leg (land in the wide band) and periodic leg.
      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_ring_poison=2)
      call bits_equal("wide-reach physical-edge ring NaN == clean (mass, KE, salt, heat)", &
                      [c_mN, c_ke, c_sN, c_hN], clean)
      ! Liveness control: poisoning ONE layer beyond the ring (the normal-width
      ! ghost band, which the kernel does read at a physical edge) must change
      ! the owned result, or the legs above prove nothing.
      call run_decomposed(d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_ring_poison=2 + 10)
      if (d_ke == clean(2) .and. d_mN == clean(1) .and. d_sN == clean(3) .and. d_hN == clean(4)) then
         n_fail = n_fail + 1
         write (*, '(a,i0)') "FAIL wide-reach ring poison hook is vacuous (one extra layer changed nothing): rank ", rank
      else if (rank == 0) then
         write (*, '(a)') "wide-reach ring poison hook live: one layer into the normal band changes the owned result (ok)"
      end if
      call run_decomposed(d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_island=.true.)
      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_island=.true., use_ring_poison=2)
      call bits_equal("wide-reach island: ring NaN == clean (mass, KE, salt, heat)", &
                      [c_mN, c_ke, c_sN, c_hN], [d_mN, d_ke, d_sN, d_hN])
      call run_decomposed(d_m0, d_mN, d_ke, d_s0, d_sN, d_h0, d_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_periodic=.true.)
      call run_decomposed(c_m0, c_mN, c_ke, c_s0, c_sN, c_h0, c_hN, &
                          use_bt_halo=bh, use_n_inner=ni, use_periodic=.true., use_ring_poison=2)
      call bits_equal("wide-reach periodic: ring NaN == clean (mass, KE, salt, heat)", &
                      [c_mN, c_ke, c_sN, c_hN], [d_mN, d_ke, d_sN, d_hN])
   end subroutine check_wide_ring_legs

   subroutine bits_equal(label, got, want)
      !! Bitwise equality of two small real vectors (NaN never equal).
      character(len=*), intent(in) :: label
      real(wp), intent(in) :: got(:), want(:)
      integer :: i
      logical :: ok
      ok = .true.
      do i = 1, size(got)
         if (.not. (got(i) == want(i))) ok = .false.
      end do
      if (.not. ok) then
         n_fail = n_fail + 1
         write (*, '(3a,i0,a,4es24.16,a,4es24.16)') "FAIL ", label, ": rank ", rank, " got ", got, " want ", want
      else if (rank == 0) then
         write (*, '(3a)') "ok ", label, " (bitwise)"
      end if
   end subroutine bits_equal

   ! Exchange-count gate: the halo-exchange counters over the N_STEPS loop must equal
   ! the hand-derived topology of the split-RK2 step (Eulerian, no vcoord):
   !   ml_state  = 4 * 2 * N_STEPS  (per stage: entry, post-continuity, tail, refresh)
   !   centre_3d = 3 * 2 * N_STEPS  (per stage: h and the 2 tracers; pred_corr: h only)
   !   bt_packed = (N_INNER + 1) * 2 * N_STEPS  (per substep, plus exit freshen)
   !   bt_u_mid  = N_INNER * 2 * N_STEPS when px > 1, else 0
   !   every other category = 0
   ! Counts are rank-invariant, so the gate runs on every rank and every leg.
   subroutine check_exchange_counts(decomposed, periodic, is_pc, bt_halo_in, bebt_on, n_inner_in)
      logical, intent(in) :: decomposed
         !! .true. when the run has a real multi-rank seam (px > 1)
      logical, intent(in) :: periodic
         !! .true. when the run uses periodic-x (both wrap directions active)
      logical, intent(in) :: is_pc
         !! .true. under `split_scheme = "pred_corr"`.  Taken from the dyn
         !! object rather than assumed, so this gate follows the configured
         !! scheme instead of silently going stale the next time the default
         !! moves -- which is exactly how it broke: the derivation below was
         !! written for split-RK2 and the default became pred_corr.
      integer, intent(in), optional :: bt_halo_in
         !! bt_halo width; when > 0 the march-in counter schedule applies.
         !! Default 0 = v1 per-substep exchange.
      integer, intent(in), optional :: n_inner_in
         !! Inner substeps per stage (default `N_INNER`); the march-in schedule depends on it.
      logical, intent(in), optional :: bebt_on
         !! `bebt > 0`: the march-in in-loop exchange also carries the previous-
         !! substep velocities (one more face_x and face_y exchange per cycle).

      integer :: n_in, cyc
      integer(int64) :: c_pk
      integer(int64) :: c_bt_group, c_bt_u_mid, c_ml_state
      integer(int64) :: c_centre_2d, c_centre_3d
      integer(int64) :: c_face_x_2d, c_face_x_3d, c_face_y_2d, c_face_y_3d
      integer(int64) :: expect_ml, expect_c3d, expect_btg, expect_btu
      integer(int64) :: expect_c2d, expect_fx2d, expect_fy2d, expect_pk
      integer(int64) :: expect_msgs
      integer(int64) :: expect_fx3d, expect_fy3d, pc_per_stage, pc_isends_per_step
      integer(int64) :: pc_refresh_per_stage, visc_rem_per_stage
      integer :: bh
      integer(int64) :: prev_x, prev_y

      n_in = N_INNER
      if (present(n_inner_in)) n_in = n_inner_in
      bh = 0
      if (present(bt_halo_in)) bh = bt_halo_in
      ! With bebt > 0 the in-loop wide exchange also refreshes the previous-
      ! substep velocities (one face_x + one face_y per cycle): 1 cycle per
      ! stage at N_INNER = 4, bt_halo = 4, so 2 per step.
      prev_x = 0_int64
      prev_y = 0_int64
      if (present(bebt_on)) then
         if (bebt_on) then
            prev_x = 1_int64
            prev_y = 1_int64
         end if
      end if

      ! pred_corr stage-entry seam fill for the step time means. Coriolis advection and
      ! hvisc read u_av/v_av/h_av, which the continuity solve writes interior-only, so
      ! their ghost bands must be refreshed or the seam tendency reads stale values:
      ! face_x(u_av) -> face_x_3d, face_y(v_av) -> face_y_3d, centre(h_av) -> centre_3d.
      ! Gated on an actually decomposed axis, so single-rank runs see none of it.
      ! ssp_rk2 never reads these arrays; the `is_pc` gate keeps it bit-identical.
      pc_per_stage = 0_int64
      if (is_pc .and. decomposed) pc_per_stage = 1_int64

      ! pred_corr also refreshes the 2 tracers' ghosts before the corrector
      ! chain in EVERY stage (`refresh_tracer_ghosts`: the stage's vertical
      ! mixing leaves the ghost columns non-images of the neighbour), on any
      ! rank count -- one centre_3d exchange per tracer per stage.
      pc_refresh_per_stage = 0_int64
      if (is_pc) pc_refresh_per_stage = 2_int64

      ! `visc_rem_precompute`'s halo refresh (`visc_rem_halo_refresh`) is unconditional,
      ! as in MOM6's `pass_visc_rem`. Under `is_pc` it runs every stage, gated only by
      ! `is_pc .and. decomposed` as the u_av/v_av fill above: one face_x_3d (visc_rem_u)
      ! and one face_y_3d (visc_rem_v) per stage, with no centre_3d twin. It is not
      ! gated on any BT-rem consumer flag.
      visc_rem_per_stage = pc_per_stage

      expect_ml = int(4*2*N_STEPS, int64)
      expect_c3d = (3_int64 + pc_per_stage + pc_refresh_per_stage)*2_int64*int(N_STEPS, int64)
      ! The pred_corr PREDICTOR runs continuity in TR_MODE_NONE (h only, tracers untouched), so its
      ! mid-split refresh exchanges h and not the 2 tracers, whose ghosts are still images.
      if (is_pc) expect_c3d = expect_c3d - 2_int64*int(N_STEPS, int64)
      expect_fx3d = (pc_per_stage + visc_rem_per_stage)*2_int64*int(N_STEPS, int64)
      expect_fy3d = (pc_per_stage + visc_rem_per_stage)*2_int64*int(N_STEPS, int64)

      ! Isends the step-0b block adds per DIRECTION per step: one primitive
      ! each (u_av, v_av, h_av) x 2 stages.  A face_y array still posts its
      ! x-seam columns, so all three count on an x-decomposition.  Multiplied
      ! by n_x_dirs alongside the base term below.  visc_rem_u/v add 2 more
      ! face primitives (no centre) under the same pc_per_stage gating.
      ! The tracer refresh is ONE batched exchange (both tracers in one message) per stage.
      pc_isends_per_step = pc_per_stage*3_int64*2_int64 + visc_rem_per_stage*2_int64*2_int64 &
                           + merge(2_int64, 0_int64, pc_refresh_per_stage > 0)

      if (bh > 0) then
         ! Wide-halo march-in schedule.  Per BT solve (two per outer step):
         !   1 packed entry exchange + `cyc` packed in-loop exchanges
         !   (cyc = floor((n_inner - 1)/cadence), cadence = bt_wide_cycle_len(NG + bh))
         !   + 1 packed exit exchange = 2 + cyc packed exchanges.
         ! No grouped bt_group exchange, no mid-substep u exchange, no
         ! per-array face_x / face_y wide singles: all travel in the packed
         ! round.  The static H_ref is exchanged ONCE (first solve): one
         ! centre_2d for the whole run.  Messages: each packed exchange posts
         ! one Isend per active direction (np=2 wall rank 0: 1).
         cyc = (n_in - 1)/bt_wide_cycle_len(NG + bh)
         expect_pk = int((2 + cyc)*2*N_STEPS, int64)
         expect_btg = 0_int64
         expect_btu = 0_int64
         expect_c2d = 1_int64
         expect_fx2d = 0_int64
         expect_fy2d = 0_int64
         block
            integer(int64) :: isends_per_step
            ! 26 ml_state + continuity Isends per step (see the v1 breakdown below), + packed
            ! rounds per step, + the pred_corr extras; + the one H_ref exchange over the run.
            isends_per_step = 26_int64 + int((2 + cyc)*2, int64) + pc_isends_per_step
            expect_msgs = isends_per_step*int(N_STEPS, int64) + 1_int64
         end block
      else
         ! v1 path.
         ! One PACKED exchange (eta, ubt, vbt) per fast-loop substep plus the exit
         ! freshen; the grouped `bt_group` exchange is no longer on this path.
         expect_btg = 0_int64
         expect_pk = int((N_INNER + 1)*2*N_STEPS, int64)
         expect_btu = 0_int64
         if (decomposed) expect_btu = int(N_INNER*2*N_STEPS, int64)
         expect_c2d = 0_int64
         expect_fx2d = 0_int64
         expect_fy2d = 0_int64
         ! MPI isend count formula (nprocs==2 rank 0, py=1):
         !   Rank 0 = west edge rank.  X-directions active: 1 (wall) or 2 (periodic).
         !   Per outer step per direction:
         !     ml_state:    4 calls/stage × 2 stages × 3 msgs (h+S+T batched, ux, vy) = 24
         !     continuity:  1 call/stage  × 2 stages × 1 msg  (h+S+T batched, or h)  = 2
         !     bt_packed:   (N_INNER+1)/stage × 2 stages × 1 packed round        = N_INNER*2 + 2
         !     bt_u_mid:    N_INNER/stage  × 2 stages × 1 prim  (ubt face_x)     = N_INNER*2
         !   = (28 + N_INNER*4) × N_STEPS × n_x_dirs
         !   (the batched centre exchange sends one message per neighbour for h and every tracer)
         block
            integer(int64) :: isends_per_step_per_dir, n_x_dirs
            n_x_dirs = 1_int64
            if (periodic .and. decomposed) n_x_dirs = 2_int64
            isends_per_step_per_dir = 28_int64 + int(N_INNER, int64)*4_int64 &
                                      + pc_isends_per_step
            expect_msgs = isends_per_step_per_dir*int(N_STEPS, int64)*n_x_dirs
         end block
      end if

      c_pk = oh_counters_packed()
      call oh_counters_get(c_bt_group, c_bt_u_mid, c_ml_state, &
                           c_centre_2d, c_centre_3d, &
                           c_face_x_2d, c_face_x_3d, c_face_y_2d, c_face_y_3d)

      call assert_count("ml_state", c_ml_state, expect_ml)
      call assert_count("centre_3d", c_centre_3d, expect_c3d)
      call assert_count("bt_group", c_bt_group, expect_btg)
      call assert_count("bt_u_mid", c_bt_u_mid, expect_btu)
      call assert_count("bt_packed", c_pk, expect_pk)
      call assert_count("centre_2d", c_centre_2d, expect_c2d)
      call assert_count("face_x_2d", c_face_x_2d, expect_fx2d)
      call assert_count("face_x_3d", c_face_x_3d, expect_fx3d)
      call assert_count("face_y_2d", c_face_y_2d, expect_fy2d)
      call assert_count("face_y_3d", c_face_y_3d, expect_fy3d)

      ! MPI message count assertion (rank 0, nprocs==2 only — per-rank count
      ! varies by position for nprocs>2, so we only gate the 2-rank topology
      ! where rank 0 has exactly 1 active X-direction (wall) or 2 (periodic)).
      ! For bt_halo > 0 only pin the wall leg (np=2, not periodic) for now.
      if (nprocs == 2 .and. (.not. periodic .or. bh == 0)) then
         call assert_count("msgs", oh_counters_msgs(), expect_msgs)
      end if

   end subroutine check_exchange_counts

   subroutine assert_count(label, got, expected)
      !! Fail (bump host-associated n_fail) unless got == expected.
      character(len=*), intent(in) :: label
      integer(int64), intent(in) :: got, expected

      if (got /= expected) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,a,a,i0,a,i0)') &
            "FAIL exchange count: rank ", rank, " ", label, &
            " got ", got, " expected ", expected
      end if
   end subroutine assert_count

   ! Seed IC and wind stress. IC: uniform h_layer = H0/NZ, zero velocity, S and T at
   ! the EOS reference values; trivially decomposition-consistent. Wind: 2-gyre
   ! tau_x(j_global) = TAUX (1 - cos(2 pi (j_global - 0.5)/NY_G)), tau_y = 0. The
   ! global j index lets each rank seed its own band.
   subroutine seed_ic_and_wind(ms, ss, eos, decomp, nx_g, ny_g, nxt, nyt, ng, nz_in)
      type(multilayer_state_t), intent(inout) :: ms
      type(ocean_surface_stress_t), intent(inout) :: ss
      type(eos_t), intent(in) :: eos
      type(decomp_t), intent(in) :: decomp
      integer, intent(in) :: nx_g, ny_g, nxt, nyt, ng, nz_in

      real(wp), parameter :: PI = acos(-1.0_wp)
      integer :: i, j, k, i_global, j_global
      real(wp) :: h_per_layer, tau, amp, t_struct

      h_per_layer = H0/real(nz_in, wp)

      ! Non-uniform h with a sinusoidal x-y perturbation across the GLOBAL
      ! domain.  The perturbation is centered on x so it has non-zero gradient
      ! at the x-seam between the two ranks (i_global = NX_G/2 = 8).
      ! Without correct ghost-zone halos, the PPM continuity kernel reads
      ! stale h at the seam and the mass diverges from the serial reference
      ! within the first step.
      amp = 0.05_wp*h_per_layer   ! 5% amplitude — small enough to stay positive
      do k = 1, nz_in
         do j = 1, nyt
            do i = 1, nxt
               ! i_global: physical cells start at ng+1; i=ng+1 → i_global=i_start
               i_global = (i - ng) + decomp%i_start - 1
               j_global = (j - ng) + decomp%j_start - 1
               ms%h_layer(i, j, k) = h_per_layer + amp* &
                                     sin(2.0_wp*PI*real(i_global, wp)/real(nx_g, wp))* &
                                     cos(PI*real(j_global, wp)/real(ny_g, wp))
               ! Salinity: UNIFORM (S_ref everywhere).  Temperature: STRUCTURED
               ! in x — a sinusoid crossing the x-seam (i_global = NX_G/2).
               ! This is the salt-vs-heat discriminator that exposed the ng=2
               ! decomposed-PPM seam leak: horizontal tracer advection through
               ! a seam-inconsistent flux conserves a UNIFORM field exactly
               ! (Σ flux·C cancels) but LEAKS a STRUCTURED one (rank-A-out /=
               ! rank-B-in with T differing across the seam).  So a healthy
               ! seam keeps BOTH salt and heat at round-off; a broken seam
               ! (e.g. nghost=2) leaves salt clean while heat drifts + grows.
               t_struct = eos%T_ref*(1.0_wp + 0.20_wp* &
                                     sin(2.0_wp*PI*real(i_global, wp)/real(nx_g, wp)))
               ms%tracers(ms%idx_salinity)%c(i, j, k) = eos%S_ref
               ms%tracers(ms%idx_temperature)%c(i, j, k) = t_struct
            end do
         end do
      end do
      ms%u_face_x_layer = 0.0_wp
      ms%v_face_y_layer = 0.0_wp

      ! Wind stress: 2-gyre tau_x using global j index
      ss%tau_x = 0.0_wp
      ss%tau_y = 0.0_wp
      do j = ng + 1, ng + ny_g
         j_global = (j - ng) + decomp%j_start - 1
         tau = TAUX*(1.0_wp - cos(2.0_wp*PI*(real(j_global, wp) - 0.5_wp)/real(ny_g, wp)))
         do i = 1, nxt
            ss%tau_x(i, j) = tau
         end do
      end do

   end subroutine seed_ic_and_wind

   ! =======================================================================
   ! Compute interior mass sum on host.
   ! Interior = i in [ng+1, ng+nx_phys], j in [ng+1, ng+ny_phys], k in [1,nz].
   ! =======================================================================
   pure function interior_mass_sum(h_layer, nx_phys, ny_phys, ng, nz_in, dx, dy) result(total)
      integer, intent(in) :: nx_phys, ny_phys, ng, nz_in
      real(wp), intent(in) :: h_layer(ng + nx_phys + ng, ng + ny_phys + ng, nz_in)
      real(wp), intent(in) :: dx, dy
      real(wp) :: total
      integer :: i, j, k
      real(wp) :: area
      area = dx*dy
      total = 0.0_wp
      do k = 1, nz_in
         do j = ng + 1, ng + ny_phys
            do i = ng + 1, ng + nx_phys
               total = total + h_layer(i, j, k)*area
            end do
         end do
      end do
   end function interior_mass_sum

   ! =======================================================================
   ! Compute interior tracer CONTENT on host:  sum_interior( h * c ) * area.
   ! Mirrors interior_mass_sum for a single tracer's concentration `c`
   ! weighted by the layer thickness (PSU·m / °C·m per cell before the area
   ! weight).  Used for the salt/heat closure + agreement checks.
   ! =======================================================================
   pure function interior_tracer_sum(c, h, nx_phys, ny_phys, ng, nz_in, dx, dy) result(total)
      integer, intent(in) :: nx_phys, ny_phys, ng, nz_in
      real(wp), intent(in) :: c(ng + nx_phys + ng, ng + ny_phys + ng, nz_in)
      real(wp), intent(in) :: h(ng + nx_phys + ng, ng + ny_phys + ng, nz_in)
      real(wp), intent(in) :: dx, dy
      real(wp) :: total
      integer :: i, j, k
      real(wp) :: area
      area = dx*dy
      total = 0.0_wp
      do k = 1, nz_in
         do j = ng + 1, ng + ny_phys
            do i = ng + 1, ng + nx_phys
               total = total + h(i, j, k)*c(i, j, k)*area
            end do
         end do
      end do
   end function interior_tracer_sum

   ! =======================================================================
   ! Compute interior KE proxy sum on host:
   !   KE = sum_interior( 0.5 * h_layer * u_face^2 ) * area
   ! using the u-face at i (x-face) and v-face at j (y-face), averaged
   ! to cell centres as a simple proxy: u_c ~ 0.5*(u(i,j)+u(i+1,j)).
   ! This is deterministic across decompositions as long as the seam
   ! halos are correct (which is what we're testing).
   ! =======================================================================
   pure function interior_ke_sum(h_layer, u_face_x, v_face_y, &
                                 nx_phys, ny_phys, ng, nz_in, dx, dy) result(total)
      integer, intent(in) :: nx_phys, ny_phys, ng, nz_in
      real(wp), intent(in) :: h_layer(ng + nx_phys + ng, ng + ny_phys + ng, nz_in)
      real(wp), intent(in) :: u_face_x(ng + nx_phys + ng + 1, ng + ny_phys + ng, nz_in)
      real(wp), intent(in) :: v_face_y(ng + nx_phys + ng, ng + ny_phys + ng + 1, nz_in)
      real(wp), intent(in) :: dx, dy
      real(wp) :: total
      integer :: i, j, k
      real(wp) :: uc, vc, area
      area = dx*dy
      total = 0.0_wp
      do k = 1, nz_in
         do j = ng + 1, ng + ny_phys
            do i = ng + 1, ng + nx_phys
               uc = 0.5_wp*(u_face_x(i, j, k) + u_face_x(i + 1, j, k))
               vc = 0.5_wp*(v_face_y(i, j, k) + v_face_y(i, j + 1, k))
               total = total + 0.5_wp*h_layer(i, j, k)*(uc*uc + vc*vc)*area
            end do
         end do
      end do
   end function interior_ke_sum

   ! =======================================================================
   ! Simple finiteness check; increments n_fail.
   ! =======================================================================
   subroutine assert_finite(val, label, rnk)
      real(wp), intent(in) :: val
      character(len=*), intent(in) :: label
      integer, intent(in) :: rnk
      if (.not. (val == val) .or. abs(val) > huge(val)*0.5_wp) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,a,a,es12.4)') &
            "FAIL finiteness: rank ", rnk, " ", label, " = ", val
      end if
   end subroutine assert_finite

   ! =======================================================================
   ! Salt + heat closure (drift vs step 0) AND decomposition-invariance
   ! (decomp vs serial) checks for one leg.  Prints the MEASURED reldiffs
   ! (rank 0) so a regression is diagnosable from the log.  Salt is a
   ! UNIFORM tracer (should stay clean under any seam bug); heat is
   ! STRUCTURED (leaks through a seam-inconsistent flux) — this is the
   ! salt-vs-heat discriminator that exposed the ng=2 decomposed-PPM leak.
   ! =======================================================================
   subroutine check_tracer_closure_and_agreement(leg, rnk, &
                                                 ref_s0, ref_sN, ref_h0, ref_hN, &
                                                 dec_s0, dec_sN, dec_h0, dec_hN)
      character(len=*), intent(in) :: leg
      integer, intent(in) :: rnk
      real(wp), intent(in) :: ref_s0, ref_sN, ref_h0, ref_hN
      real(wp), intent(in) :: dec_s0, dec_sN, dec_h0, dec_hN
      real(wp) :: d

      ! (a) CONSERVATION — serial reference (drift vs its own step 0)
      d = abs(ref_sN - ref_s0)/max(abs(ref_s0), 1.0_wp)
      call one_check(leg//" ref salt closure", d, TRACER_CLOSURE_TOL, rnk)
      d = abs(ref_hN - ref_h0)/max(abs(ref_h0), 1.0_wp)
      call one_check(leg//" ref heat closure", d, TRACER_CLOSURE_TOL, rnk)

      ! (a) CONSERVATION — decomposed run (the leg that catches the seam leak)
      d = abs(dec_sN - dec_s0)/max(abs(dec_s0), 1.0_wp)
      if (rnk == 0) write (*, '(a,a,a,es12.4)') &
         "MEASURED ", leg, " decomp salt closure drift=", d
      call one_check(leg//" decomp salt closure", d, TRACER_CLOSURE_TOL, rnk)
      d = abs(dec_hN - dec_h0)/max(abs(dec_h0), 1.0_wp)
      if (rnk == 0) write (*, '(a,a,a,es12.4)') &
         "MEASURED ", leg, " decomp heat closure drift=", d
      call one_check(leg//" decomp heat closure", d, TRACER_CLOSURE_TOL, rnk)

      ! (c) DECOMPOSITION-INVARIANCE — decomp final sum vs serial final sum
      d = abs(dec_sN - ref_sN)/max(abs(ref_sN), 1.0_wp)
      if (rnk == 0) write (*, '(a,a,a,es12.4)') &
         "MEASURED ", leg, " salt agreement reldiff=", d
      call one_check(leg//" salt agreement", d, TRACER_AGREE_TOL, rnk)
      d = abs(dec_hN - ref_hN)/max(abs(ref_hN), 1.0_wp)
      if (rnk == 0) write (*, '(a,a,a,es12.4)') &
         "MEASURED ", leg, " heat agreement reldiff=", d
      call one_check(leg//" heat agreement", d, TRACER_AGREE_TOL, rnk)
   end subroutine check_tracer_closure_and_agreement

   subroutine one_check(label, measured, tol, rnk)
      character(len=*), intent(in) :: label
      real(wp), intent(in) :: measured, tol
      integer, intent(in) :: rnk
      if (measured >= tol) then
         n_fail = n_fail + 1
         write (*, '(a,i0,a,a,a,es12.4,a,es12.4)') &
            "FAIL ", rnk, " ", label, ": measured=", measured, " >= tol=", tol
      end if
   end subroutine one_check

end program test_ocean_dyn_mpi
#endif
