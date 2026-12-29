!! Bundled test driver — fpm gcc build entry point.
!!
!! Compiles every `tests/test_*.F90` module into one executable that runs every
!! testdrive suite in sequence. CMake builds the same modules as N standalone
!! executables (one per suite) via a `configure_file` template in
!! `tests/CMakeLists.txt`, so per-test isolation under gdb / sanitizers is
!! preserved on that path.
!!
!! Each `use` line renames `collect_<name>_tests` to a unique local identifier
!! (suffix `_collect`) so two test modules exporting the same `collect_*` symbol
!! (e.g. `collect_dam_break_tests` in `test_dam_break` and `test_dam_break_unstr`)
!! do not collide.
!!
!! Unlike ctest, the suites share one process. `tests/CMakeLists.txt` gives some
!! of them their own process on purpose (one live solver handle in
!! `rdb_ocean_api`, process-wide halo state, module workspaces): e.g.
!! `rdb_ocean_api`, `ocean_api_p2`, `ocean_halo_single_rank`,
!! `ocean_geometry_inject`, `ocean_staged_ic` and `ocean_rebaseline`. They pass
!! in sequence here, but a failure that skips its teardown, or an `error stop`
!! in any suite, ends every later suite. Rerun a failure under ctest to isolate it.
!!
!! Run it with the environment `tests/CMakeLists.txt` gives the matching ctest
!! legs, or `toml_config` fails and `cice_closure` error-stops:
!!
!!     RDB_SOURCE_DIR=$PWD RDB_ICE_ALLOW_SKIP_THERMO=1 OMP_NUM_THREADS=1 fpm test
program rdb_tests
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use rdb_comm_env, only: comm_env_finalize
   use test_mem_report, only: mem_report_collect => collect_mem_report_tests
   use test_efp, only: efp_collect => collect_efp_tests
   use test_ocean_console_stats_efp, only: ocean_console_stats_efp_collect => &
                                           collect_ocean_console_stats_efp_tests
   use test_ocean_console, only: ocean_console_collect => collect_ocean_console_tests
   use test_config, only: config_collect => collect_config_tests
   use test_state_roundtrip, only: state_roundtrip_collect => collect_state_roundtrip_tests
   use test_continuity_barotropic, only: continuity_barotropic_collect => collect_continuity_barotropic_tests
   use test_continuity_multilayer, only: continuity_multilayer_collect => collect_continuity_multilayer_tests
   use test_ocean_isopycnal_floor, only: ocean_isopycnal_floor_collect => collect_ocean_isopycnal_floor_tests
   use test_ocean_isopycnal_vanished_vel, only: ocean_isopycnal_vanished_vel_collect => collect_ocean_isopycnal_vanished_vel_tests
   use test_ocean_isopycnal_cfl, only: ocean_isopycnal_cfl_collect => collect_ocean_isopycnal_cfl_tests
   use test_ocean_eos, only: ocean_eos_collect => collect_ocean_eos_tests
   use test_ocean_eos_handle, only: ocean_eos_handle_collect => collect_ocean_eos_handle_tests
   use test_ocean_eos_roquet, only: ocean_eos_roquet_collect => collect_ocean_eos_roquet_tests
   use test_ocean_eos_roquet_rho, only: ocean_eos_roquet_rho_collect => collect_ocean_eos_roquet_rho_tests
   use test_ocean_teos10_convert, only: ocean_teos10_convert_collect => collect_ocean_teos10_convert_tests
   use test_ocean_eos_p_top, only: ocean_eos_p_top_collect => collect_ocean_eos_p_top_tests
   use test_ocean_eos_buoyancy, only: ocean_eos_buoyancy_collect => &
                                      collect_ocean_eos_buoyancy_tests
   use test_ocean_linear_eos_knobs, only: ocean_linear_eos_knobs_collect => &
                                          collect_ocean_linear_eos_knobs_tests
   use test_ocean_salinity_ic, only: ocean_salinity_ic_collect => &
                                     collect_ocean_salinity_ic_tests
   use test_ocean_freezing_point, only: ocean_freezing_point_collect => collect_ocean_freezing_point_tests
   use test_ocean_cavity_melt, only: ocean_cavity_melt_collect => &
                                     collect_ocean_cavity_melt_tests
   use test_ocean_wright_eos, only: ocean_wright_eos_collect => collect_ocean_wright_eos_tests
   use test_ocean_pgf, only: ocean_pgf_collect => collect_ocean_pgf_tests
   use test_ocean_pgf_fv, only: ocean_pgf_fv_collect => collect_ocean_pgf_fv_tests
   use test_ocean_pgf_grounded, only: ocean_pgf_grounded_collect => collect_ocean_pgf_grounded_tests
   use test_ocean_lagrangian_staircase, only: ocean_lagrangian_staircase_collect => collect_ocean_lagrangian_staircase_tests
   use test_ocean_pgf_fv_mom6, only: ocean_pgf_fv_mom6_collect => collect_ocean_pgf_fv_mom6_tests
   use test_ocean_pgf_reconstruct, only: ocean_pgf_reconstruct_collect => &
                                         collect_ocean_pgf_reconstruct_tests
   use test_ocean_pgf_insitu, only: ocean_pgf_insitu_collect => &
                                    collect_ocean_pgf_insitu_tests
   use test_ocean_pgf_wright_analytic, only: ocean_pgf_wright_analytic_collect => &
                                             collect_ocean_pgf_wright_analytic_tests
   use test_ocean_pgf_eos_fast, only: ocean_pgf_eos_fast_collect => &
                                      collect_ocean_pgf_eos_fast_tests
   use test_ocean_pgf_roquet_rho, only: ocean_pgf_roquet_rho_collect => &
                                        collect_ocean_pgf_roquet_rho_tests
   use test_ocean_pgf_sigma_rest, only: ocean_pgf_sigma_rest_collect => &
                                        collect_ocean_pgf_sigma_rest_tests
   use test_ocean_pgf_linear_face, only: ocean_pgf_linear_face_collect => &
                                         collect_ocean_pgf_linear_face_tests
   use test_ocean_pgf_p_top_bc, only: ocean_pgf_p_top_bc_collect => &
                                      collect_ocean_pgf_p_top_bc_tests
   use test_ocean_cavity_draft, only: ocean_cavity_draft_collect => &
                                      collect_ocean_cavity_draft_tests
   use test_ocean_cavity_equivalence, only: ocean_cavity_equivalence_collect => &
                                            collect_ocean_cavity_equivalence_tests
   use test_ocean_cavity_load, only: ocean_cavity_load_collect => &
                                     collect_ocean_cavity_load_tests
   use test_ocean_cavity_flux, only: ocean_cavity_flux_collect => &
                                     collect_ocean_cavity_flux_tests
   use test_ocean_cavity_diags, only: ocean_cavity_diags_collect => &
                                      collect_ocean_cavity_diags_tests
   use test_ocean_cavity_grounded_budget, only: ocean_cavity_grounded_budget_collect => &
                                                collect_ocean_cavity_grounded_budget_tests
   use test_ocean_cavity_engine, only: ocean_cavity_engine_collect => &
                                       collect_ocean_cavity_engine_tests
   use test_ocean_cavity_freshwater, only: ocean_cavity_freshwater_collect => &
                                           collect_ocean_cavity_freshwater_tests
   use test_ocean_pgf_wright, only: ocean_pgf_wright_collect => collect_ocean_pgf_wright_tests
   use test_ocean_pgf_rho_ref, only: ocean_pgf_rho_ref_collect => collect_ocean_pgf_rho_ref_tests
   use test_ocean_forcing_rho_ref, only: ocean_forcing_rho_ref_collect => &
                                         collect_ocean_forcing_rho_ref_tests
   use test_ocean_vertical_advection, only: ocean_vertical_advection_collect => &
                                            collect_ocean_vertical_advection_tests
   use test_ocean_hdiff_tracer, only: ocean_hdiff_tracer_collect => &
                                      collect_ocean_hdiff_tracer_tests
   use test_ocean_vdiff, only: ocean_vdiff_collect => collect_ocean_vdiff_tests
   use test_ocean_pp81, only: ocean_pp81_collect => collect_ocean_pp81_tests
   use test_ocean_foxkemper, only: ocean_foxkemper_collect => collect_ocean_foxkemper_tests
   use test_ocean_kpp, only: ocean_kpp_collect => collect_ocean_kpp_tests
   use test_ocean_dt_tracer_advect, only: ocean_dt_tracer_advect_collect => &
                                          collect_ocean_dt_tracer_advect_tests
   use test_ocean_tracer_ratio_pc, only: ocean_tracer_ratio_pc_collect => &
                                         collect_ocean_tracer_ratio_pc_tests
   use test_ocean_tracer_advect_window, only: ocean_tracer_advect_window_collect => &
                                              collect_ocean_tracer_advect_window_tests
   use test_ocean_tracer_weno, only: ocean_tracer_weno_collect => &
                                     collect_ocean_tracer_weno_tests
   use test_ocean_wave_speed, only: ocean_wave_speed_collect => collect_ocean_wave_speed_tests
   use test_ocean_metrics, only: ocean_metrics_collect => collect_ocean_metrics_tests
   use test_ocean_metrics_conservation, only: ocean_metrics_cons_collect => &
                                              collect_ocean_metrics_conservation_tests
   use test_ocean_bipolar, only: ocean_bipolar_collect => collect_ocean_bipolar_tests
   use test_ocean_status_returns, only: ocean_status_returns_collect => &
                                        collect_ocean_status_returns_tests
#ifndef RDB_NO_NETCDF
   use test_restart_schedule, only: restart_schedule_collect => collect_restart_schedule_tests
   use test_ocean_supergrid, only: ocean_supergrid_collect => collect_ocean_supergrid_tests
   use test_ocean_zinit, only: ocean_zinit_collect => collect_ocean_zinit_tests
   use test_ocean_data_input, only: ocean_data_input_collect => collect_ocean_data_input_tests
   use test_ocean_data_forcing, only: ocean_data_forcing_collect => collect_ocean_data_forcing_tests
   use test_ocean_atm_state, only: ocean_atm_state_collect => collect_ocean_atm_state_tests
   use test_ocean_bulk_forcing, only: ocean_bulk_forcing_collect => collect_ocean_bulk_forcing_tests
   use test_ocean_cavity_draft_file, only: ocean_cavity_draft_file_collect => &
                                           collect_ocean_cavity_draft_file_tests
   use test_ocean_periodic_seam_file, only: ocean_periodic_seam_file_collect => &
                                            collect_ocean_periodic_seam_file_tests
#endif
   use test_ocean_barotropic_substep, only: ocean_barotropic_substep_collect => collect_ocean_barotropic_substep_tests
   use test_ocean_cor_ref_seiche, only: ocean_cor_ref_seiche_collect => &
                                        collect_ocean_cor_ref_seiche_tests
   use test_ocean_bt_slow_forcing, only: ocean_bt_slow_forcing_collect => &
                                         collect_ocean_bt_slow_forcing_tests
   use test_ocean_bt_baroclinic_forcing, only: ocean_bt_baroclinic_forcing_collect => &
                                               collect_ocean_bt_baroclinic_forcing_tests
   use test_ocean_bt_correction_weight, only: ocean_bt_correction_weight_collect => collect_ocean_bt_correction_weight_tests
   use test_ocean_tides_astronomy, only: ocean_tides_astronomy_collect => collect_ocean_tides_astronomy_tests
   use test_ocean_tides_disabled_bitident, only: ocean_tides_bitident_collect => &
                                                 collect_ocean_tides_disabled_bitident_tests
   use test_ocean_tidal_forcing, only: ocean_tidal_forcing_collect => collect_ocean_tidal_forcing_tests
   use test_ocean_tides_sal, only: ocean_tides_sal_collect => collect_ocean_tides_sal_tests
   use test_ocean_obc_tide_nodal, only: ocean_obc_tide_nodal_collect => collect_ocean_obc_tide_nodal_tests
   use test_ocean_dyn_split, only: ocean_dyn_split_collect => collect_ocean_dyn_split_tests
   use test_ocean_sponge, only: ocean_sponge_collect => collect_ocean_sponge_tests
   use test_ocean_surface_flux, only: ocean_surface_flux_collect => collect_ocean_surface_flux_tests
   use test_ocean_bulk_flux, only: ocean_bulk_flux_collect => collect_ocean_bulk_flux_tests
   use test_ocean_surface_forcing_type, only: ocean_surface_forcing_type_collect => &
                                              collect_ocean_surface_forcing_type_tests
   use test_ocean_frazil, only: ocean_frazil_collect => collect_ocean_frazil_tests
   use test_ice_frazil_suspended, only: ice_frazil_suspended_collect => collect_ice_frazil_suspended_tests
   use test_ocean_density_salinity, only: ocean_density_salinity_collect => collect_ocean_density_salinity_tests
   use test_ocean_ice_enthalpy, only: ocean_ice_enthalpy_collect => collect_ocean_ice_enthalpy_tests
   use test_ocean_ice_melt_potential, only: ocean_ice_melt_potential_collect => collect_ocean_ice_melt_potential_tests
   use test_ocean_ice_column, only: ocean_ice_column_collect => collect_ocean_ice_column_tests
   use test_ocean_ice_coupling, only: ocean_ice_coupling_collect => collect_ocean_ice_coupling_tests
   use test_ocean_ice_driver_column, only: ocean_ice_driver_column_collect => &
                                           collect_ocean_ice_driver_column_tests
   use test_ocean_ice_snowfall, only: ocean_ice_snowfall_collect => &
                                      collect_ocean_ice_snowfall_tests
   use test_ocean_ice_itd, only: ocean_ice_itd_collect => collect_ocean_ice_itd_tests
   use test_ocean_ice_transport, only: ocean_ice_transport_collect => &
                                       collect_ocean_ice_transport_tests
   use test_ocean_ice_fold, only: ocean_ice_fold_collect => collect_ocean_ice_fold_tests
   use test_ocean_ice_evp, only: ocean_ice_evp_collect => collect_ocean_ice_evp_tests
   use test_ocean_ice_evp_fold, only: ocean_ice_evp_fold_collect => &
                                      collect_ocean_ice_evp_fold_tests
   use test_ocean_ice_diags, only: ocean_ice_diags_collect => collect_ocean_ice_diags_tests
   use test_ocean_ice_init, only: ocean_ice_init_collect => collect_ocean_ice_init_tests
   use test_ocean_sw_penetration, only: ocean_sw_penetration_collect => collect_ocean_sw_penetration_tests
   use test_ocean_restore, only: ocean_restore_collect => collect_ocean_restore_tests
   use test_ocean_geothermal, only: ocean_geothermal_collect => collect_ocean_geothermal_tests
   use test_ocean_bkgnd_mixing, only: ocean_bkgnd_mixing_collect => collect_ocean_bkgnd_mixing_tests
   use test_ocean_kpp_convective, only: ocean_kpp_convective_collect => collect_ocean_kpp_convective_tests
   use test_ocean_buoyancy_flux, only: ocean_buoyancy_flux_collect => collect_ocean_buoyancy_flux_tests
   use test_ocean_vcoord, only: ocean_vcoord_collect => collect_ocean_vcoord_tests
   use test_ocean_vcoord_rho, only: ocean_vcoord_rho_collect => collect_ocean_vcoord_rho_tests
   use test_ocean_vcoord_hycom, only: ocean_vcoord_hycom_collect => collect_ocean_vcoord_hycom_tests
   use test_ocean_vgrid_om3, only: ocean_vgrid_om3_collect => collect_ocean_vgrid_om3_tests
   use test_ocean_vcoord_wright_device, only: ocean_vcoord_wright_device_collect => &
                                              collect_ocean_vcoord_wright_device_tests
   use test_ocean_vcoord_interface_depths, only: ocean_vcoord_interface_depths_collect => &
                                                 collect_ocean_vcoord_interface_depths_tests
   use test_ocean_vcoord_invariants, only: ocean_vcoord_invariants_collect => &
                                           collect_ocean_vcoord_invariants_tests
   use test_ocean_vcoord_hygiene, only: ocean_vcoord_hygiene_collect => &
                                        collect_ocean_vcoord_hygiene_tests
   use test_ocean_vcoord_zfixed_cavity, only: ocean_vcoord_zfixed_cavity_collect => &
                                              collect_ocean_vcoord_zfixed_cavity_tests
   use test_ocean_vcoord_sigma_shelf_zstar, only: ocean_vcoord_sigma_shelf_zstar_collect => &
                                                  collect_ocean_vcoord_sigma_shelf_zstar_tests
   use test_ocean_ktop, only: ocean_ktop_collect => collect_ocean_ktop_tests
   use test_ocean_zfixed_k_bot, only: ocean_zfixed_k_bot_collect => collect_ocean_zfixed_k_bot_tests
   use test_ocean_ktop_consumers, only: ocean_ktop_consumers_collect => &
                                        collect_ocean_ktop_consumers_tests
   use test_ocean_zfixed_closed_faces, only: ocean_zfixed_closed_faces_collect => &
                                             collect_ocean_zfixed_closed_faces_tests
   use test_ocean_zstar_full_closed_faces, only: ocean_zstar_full_closed_faces_collect => &
                                                 collect_ocean_zstar_full_closed_faces_tests
   use test_ocean_zstar_closed_faces, only: ocean_zstar_closed_faces_collect => &
                                            collect_ocean_zstar_closed_faces_tests
   use test_ocean_zfixed_bt_seiche, only: ocean_zfixed_bt_seiche_collect => &
                                          collect_ocean_zfixed_bt_seiche_tests
   use test_ocean_zfixed_cor_ref, only: ocean_zfixed_cor_ref_collect => &
                                        collect_ocean_zfixed_cor_ref_tests
   use test_ocean_coriolis_hk_vanished, only: ocean_coriolis_hk_vanished_collect => &
                                              collect_ocean_coriolis_hk_vanished_tests
   use test_ocean_bt_upstream_zfixed, only: ocean_bt_upstream_zfixed_collect => &
                                            collect_ocean_bt_upstream_zfixed_tests
   use test_ocean_remap, only: ocean_remap_collect => collect_ocean_remap_tests
   use test_ocean_remap_vanished, only: ocean_remap_vanished_collect => &
                                        collect_ocean_remap_vanished_tests
   use test_ocean_remap_stream, only: ocean_remap_stream_collect => &
                                      collect_ocean_remap_stream_tests
   use test_ocean_vanished_constancy, only: ocean_vanished_constancy_collect => &
                                            collect_ocean_vanished_constancy_tests
   use test_ocean_regrid_refine, only: ocean_regrid_refine_collect => collect_ocean_regrid_refine_tests
   use test_ocean_remap_e2e, only: ocean_remap_e2e_collect => collect_ocean_remap_e2e_tests
   use test_ocean_ppm_h4_remap, only: ocean_ppm_h4_remap_collect => collect_ocean_ppm_h4_remap_tests
   use test_safe_math, only: safe_math_collect => collect_safe_math_tests
   use test_wombatlite_carbonate, only: wombatlite_carbonate_collect => collect_wombatlite_carbonate_tests
   use test_wombatlite_eco, only: wombatlite_eco_collect => collect_wombatlite_eco_tests
   use test_wombatlite_sink, only: wombatlite_sink_collect => collect_wombatlite_sink_tests
   use test_wombatlite_gasex, only: wombatlite_gasex_collect => collect_wombatlite_gasex_tests
   use test_wombatlite_inputs, only: wombatlite_inputs_collect => collect_wombatlite_inputs_tests
   use test_wombatlite_diags, only: wombatlite_diags_collect => collect_wombatlite_diags_tests
   use test_rdb_calendar, only: rdb_calendar_collect => collect_rdb_calendar_tests
   use test_regrid_latlon, only: regrid_latlon_collect => collect_regrid_latlon_tests
   use test_ocean_tracer_adv, only: ocean_tracer_adv_collect => collect_ocean_tracer_adv_tests
   use test_ocean_conservation_salt_heat, only: ocean_conservation_salt_heat_collect => &
                                                collect_ocean_conservation_salt_heat_tests
   use test_ocean_redi_obc_budget, only: ocean_redi_obc_budget_collect => collect_ocean_redi_obc_budget_tests
   use test_ocean_budget_periodic_sponge_serial, only: ocean_budget_periodic_sponge_serial_collect => &
                                                       collect_ocean_budget_periodic_sponge_serial_tests
   use test_ocean_ke_probe, only: ocean_ke_probe_collect => collect_ocean_ke_probe_tests
   use test_ocean_ghost_poison, only: ocean_ghost_poison_collect => collect_ocean_ghost_poison_tests
   use test_ocean_poison_btwide_serial, only: ocean_poison_btwide_serial_collect => &
                                              collect_ocean_poison_btwide_serial_tests
   use test_ocean_tides_serial, only: ocean_tides_serial_collect => collect_ocean_tides_serial_tests
   use test_ocean_bt_march_serial, only: ocean_bt_march_serial_collect => collect_ocean_bt_march_serial_tests
   use test_ocean_vmix_kitchen_sink_serial, only: ocean_vmix_kitchen_sink_serial_collect => &
                                                  collect_ocean_vmix_kitchen_sink_serial_tests
   use test_ocean_vmix_setup_refusals, only: ocean_vmix_setup_refusals_collect => &
                                             collect_ocean_vmix_setup_refusals_tests
   use test_ocean_dyn_multilayer, only: ocean_dyn_multilayer_collect => collect_ocean_dyn_multilayer_tests
   use test_ocean_hvisc, only: ocean_hvisc_collect => collect_ocean_hvisc_tests
   use test_ocean_hvisc_biharm_zfixed, only: ocean_hvisc_biharm_zfixed_collect => collect_ocean_hvisc_biharm_zfixed_tests
   use test_ocean_hvisc_resoln, only: ocean_hvisc_resoln_collect => collect_ocean_hvisc_resoln_tests
   use test_ocean_leith, only: ocean_leith_collect => collect_ocean_leith_tests
   use test_ocean_isopycnal_slopes, only: ocean_isopycnal_slopes_collect => &
                                          collect_ocean_isopycnal_slopes_tests
   use test_ocean_slopes_datum, only: ocean_slopes_datum_collect => collect_ocean_slopes_datum_tests
   use test_ocean_gm, only: ocean_gm_collect => collect_ocean_gm_tests
   use test_ocean_gm_zfixed, only: ocean_gm_zfixed_collect => collect_ocean_gm_zfixed_tests
   use test_ocean_redi, only: ocean_redi_collect => collect_ocean_redi_tests
   use test_ocean_redi_zfixed, only: ocean_redi_zfixed_collect => collect_ocean_redi_zfixed_tests
   use test_ocean_varmix, only: ocean_varmix_collect => collect_ocean_varmix_tests
   use test_ocean_mle_zfixed, only: ocean_mle_zfixed_collect => collect_ocean_mle_zfixed_tests
   use test_ocean_meke, only: ocean_meke_collect => collect_ocean_meke_tests
   use test_ocean_meke_backscatter, only: ocean_meke_backscatter_collect => collect_ocean_meke_backscatter_tests
   use test_ocean_smag_ah, only: ocean_smag_ah_collect => collect_ocean_smag_ah_tests
   use test_ocean_hvisc_bih_cfl, only: ocean_hvisc_bih_cfl_collect => collect_ocean_hvisc_bih_cfl_tests
   use test_ocean_hvisc_leith_biharm, only: ocean_hvisc_leith_biharm_collect => &
                                            collect_ocean_hvisc_leith_biharm_tests
   use test_ocean_hvisc_aniso, only: ocean_hvisc_aniso_collect => collect_ocean_hvisc_aniso_tests
   use test_ocean_fail_loud_dispatch, only: ocean_fail_loud_dispatch_collect => &
                                            collect_ocean_fail_loud_dispatch_tests
   use test_ocean_ideal_age, only: ocean_ideal_age_collect => collect_ocean_ideal_age_tests
   use test_ocean_wombatlite_registry, only: ocean_wombatlite_registry_collect => &
                                             collect_ocean_wombatlite_registry_tests
   use test_ocean_diag, only: ocean_diag_collect => collect_ocean_diag_tests
   use test_ocean_diag_reduce, only: ocean_diag_reduce_collect => collect_ocean_diag_reduce_tests
   use test_ocean_porous, only: ocean_porous_collect => collect_ocean_porous_tests
   use test_ocean_diag_remap, only: ocean_diag_remap_collect => collect_ocean_diag_remap_tests
   use test_ocean_gm_fgnv, only: ocean_gm_fgnv_collect => collect_ocean_gm_fgnv_tests
   use test_ocean_hvisc_om3_floors, only: ocean_hvisc_om3_floors_collect => collect_ocean_hvisc_om3_floors_tests
   use test_ocean_hvisc_thin_layer, only: ocean_hvisc_thin_layer_collect => collect_ocean_hvisc_thin_layer_tests
   use test_ocean_hvisc_kh_points, only: ocean_hvisc_kh_points_collect => collect_ocean_hvisc_kh_points_tests
   use test_ocean_hvisc_biharm_stress, only: ocean_hvisc_biharm_stress_collect => &
                                             collect_ocean_hvisc_biharm_stress_tests
   use test_ocean_vmix_no_pp81, only: ocean_vmix_no_pp81_collect => collect_ocean_vmix_no_pp81_tests
   use test_ocean_epbl_max_shear, only: ocean_epbl_max_shear_collect => collect_ocean_epbl_max_shear_tests
   use test_ocean_gm_work, only: ocean_gm_work_collect => collect_ocean_gm_work_tests
   use test_ocean_gm_transport_diags, only: ocean_gm_transport_diags_collect => &
                                            collect_ocean_gm_transport_diags_tests
   use test_ocean_bbl_mixing, only: ocean_bbl_mixing_collect => collect_ocean_bbl_mixing_tests
   use test_ocean_tracer_ppm_h3, only: ocean_tracer_ppm_h3_collect => collect_ocean_tracer_ppm_h3_tests
   use test_ocean_tracer_ppm_h3_drain, only: ocean_tracer_ppm_h3_drain_collect => collect_ocean_tracer_ppm_h3_drain_tests
#ifndef RDB_NO_NETCDF
   use test_ocean_sss_restore, only: ocean_sss_restore_collect => collect_ocean_sss_restore_tests
   use test_ocean_sw_chl, only: ocean_sw_chl_collect => collect_ocean_sw_chl_tests
   use test_static_2d_reader, only: static_2d_reader_collect => collect_static_2d_reader_tests
   use test_ocean_diag_netcdf, only: ocean_diag_netcdf_collect => collect_ocean_diag_netcdf_tests
   use test_ocean_restart, only: ocean_restart_collect => collect_ocean_restart_tests
#endif
   use test_ocean_bottom_drag, only: ocean_bottom_drag_collect => collect_ocean_bottom_drag_tests
   use test_ocean_top_drag, only: ocean_top_drag_collect => collect_ocean_top_drag_tests
   use test_ocean_bt_rem_from_visc_rem, only: ocean_bt_rem_from_visc_rem_collect => &
                                              collect_bt_rem_from_visc_rem_tests
   use test_ocean_bt_frhat, only: ocean_bt_frhat_collect => collect_ocean_bt_frhat_tests
   use test_ocean_bl_under_ice, only: ocean_bl_under_ice_collect => &
                                      collect_ocean_bl_under_ice_tests
   use test_ocean_cfl_trunc, only: ocean_cfl_trunc_collect => collect_ocean_cfl_trunc_tests
   use test_ocean_periodic, only: ocean_periodic_collect => collect_ocean_periodic_tests
   use test_ocean_fold, only: ocean_fold_collect => collect_ocean_fold_tests
   use test_ocean_fold_plan, only: ocean_fold_plan_collect => collect_ocean_fold_plan_tests
   use test_ocean_tripolar, only: ocean_tripolar_collect => collect_ocean_tripolar_tests
   use test_ocean_tripolar_determinism, only: ocean_tripolar_determinism_collect => collect_ocean_tripolar_determinism_tests
   use test_ocean_stability_audit, only: ocean_stability_audit_collect => &
                                         collect_ocean_stability_audit_tests
   use test_ocean_obc_baroclinic, only: ocean_obc_baroclinic_collect => collect_ocean_obc_baroclinic_tests
   use test_ocean_obc_eta_ghost, only: ocean_obc_eta_ghost_collect => collect_ocean_obc_eta_ghost_tests
   use test_ocean_surface_stress, only: ocean_surface_stress_collect => collect_ocean_surface_stress_tests
   use test_coriolis_inertial, only: coriolis_inertial_collect => collect_coriolis_inertial_tests
   use test_coriolis_multilayer, only: coriolis_multilayer_collect => collect_coriolis_multilayer_tests
   use test_ocean_dyn_step, only: ocean_dyn_step_collect => collect_ocean_dyn_step_tests
   use test_decomp, only: decomp_collect => collect_decomp_tests
   use test_driver_ocean, only: driver_ocean_collect => collect_driver_ocean_tests
   use test_column_pool, only: column_pool_collect => collect_column_pool_tests
   use test_field_pool, only: field_pool_collect => collect_field_pool_tests
   use test_array_utils, only: array_utils_collect => collect_array_utils_tests
   use test_remap, only: remap_collect => collect_remap_tests
   use test_remap_pqm, only: remap_pqm_collect => collect_remap_pqm_tests
   use test_remap_edge_cases, only: remap_edge_cases_collect => collect_remap_edge_cases_tests
   use test_vcoord, only: vcoord_collect => collect_vcoord_tests
   use test_profiler, only: profiler_collect => collect_profiler_tests
   use test_vcoord_target, only: vcoord_target_collect => collect_vcoord_target_tests
   use test_vcoord_zstar_full, only: vcoord_zstar_full_collect => collect_vcoord_zstar_full_tests
   use test_decomp_extras, only: decomp_extras_collect => collect_decomp_extras_tests
   use test_ocean_api_heat_salt_flux, only: ocean_api_heat_salt_flux_collect => &
                                            collect_ocean_api_heat_salt_flux_tests
   use test_rdb_ocean_api, only: rdb_ocean_api_collect => collect_rdb_ocean_api_tests
   use test_ocean_api_p2, only: ocean_api_p2_collect => collect_ocean_api_p2_tests
   use test_ocean_api_wind_ice, only: ocean_api_wind_ice_collect => collect_ocean_api_wind_ice_tests
   use test_cice_config, only: cice_config_collect => collect_cice_config_tests
   use test_cice_state, only: cice_state_collect => collect_cice_state_tests
   use test_cice_flux, only: cice_flux_collect => collect_cice_flux_tests
   use test_cice_restart_convert, only: cice_restart_convert_collect => collect_cice_restart_convert_tests
   use test_cice_therm1_ledger, only: cice_therm1_ledger_collect => collect_cice_therm1_ledger_tests
   use test_toml_config, only: toml_config_collect => collect_toml_config_tests
   use test_config_schema, only: config_schema_collect => collect_config_schema_tests
   use test_config_schema_toml, only: config_schema_toml_collect => collect_config_schema_toml_tests
   use test_ocean_knob_retirement, only: ocean_knob_retirement_collect => collect_ocean_knob_retirement_tests
   use test_ocean_pgf_mont, only: ocean_pgf_mont_collect => collect_ocean_pgf_mont_tests
   use test_ocean_surface_fw_mass, only: ocean_surface_fw_mass_collect => collect_ocean_surface_fw_mass_tests
   use test_ocean_surface_flux_diags, only: ocean_surface_flux_diags_collect => collect_ocean_surface_flux_diags_tests
   use test_ocean_diag_mom6, only: ocean_diag_mom6_collect => collect_ocean_diag_mom6_tests
   use test_ocean_surface_flux_interval_mean, only: ocean_surface_flux_interval_mean_collect => &
                                                    collect_ocean_surface_flux_interval_mean_tests
   use test_ocean_runoff, only: ocean_runoff_collect => collect_ocean_runoff_tests
   use test_ocean_cavity_file_forcing, only: ocean_cavity_file_forcing_collect => collect_ocean_cavity_file_forcing_tests
   use test_ocean_pgf_gprime, only: ocean_pgf_gprime_collect => collect_ocean_pgf_gprime_tests
   use test_ocean_pgf_gfs_scale, only: ocean_pgf_gfs_scale_collect => collect_ocean_pgf_gfs_scale_tests
   use test_ocean_vdiff_implicit_stress_drag, only: ocean_vdiff_implicit_stress_drag_collect => &
                                                    collect_ocean_vdiff_implicit_stress_drag_tests
   use test_ocean_visc_rem, only: ocean_visc_rem_collect => collect_ocean_visc_rem_tests
   use test_ocean_vdiff_bbl, only: ocean_vdiff_bbl_collect => collect_ocean_vdiff_bbl_tests
   use test_ocean_kv_ml_invz2, only: ocean_kv_ml_invz2_collect => collect_ocean_kv_ml_invz2_tests
   use test_ocean_dt_therm, only: ocean_dt_therm_collect => collect_ocean_dt_therm_tests
   use test_ocean_bathymetry_fill, only: ocean_bathymetry_fill_collect => collect_ocean_bathymetry_fill_tests
   use test_ocean_topo_isomip_plus, only: ocean_topo_isomip_plus_collect => collect_ocean_topo_isomip_plus_tests
   use test_ocean_neverworld2, only: ocean_neverworld2_collect => collect_ocean_neverworld2_tests
   use test_ocean_topo_benchmark, only: ocean_topo_benchmark_collect => collect_ocean_topo_benchmark_tests
   use test_ocean_layer_rho_init, only: ocean_layer_rho_init_collect => collect_ocean_layer_rho_init_tests
   use test_ocean_thickness_config, only: ocean_thickness_config_collect => collect_ocean_thickness_config_tests
   use test_ocean_land_mask, only: ocean_land_mask_collect => collect_ocean_land_mask_tests
   use test_ocean_epbl, only: ocean_epbl_collect => collect_ocean_epbl_tests
   use test_ocean_kappa_shear, only: ocean_kappa_shear_collect => collect_ocean_kappa_shear_tests
   use test_ocean_tidal_mixing, only: ocean_tidal_mixing_collect => collect_ocean_tidal_mixing_tests
   use test_ocean_convection, only: ocean_convection_collect => collect_ocean_convection_tests
   use test_ocean_double_diffusion, only: ocean_double_diffusion_collect => collect_ocean_double_diffusion_tests
   use test_ocean_p_surf, only: ocean_p_surf_collect => collect_ocean_p_surf_tests
   use test_ocean_p_surf_bitident, only: ocean_p_surf_bitident_collect => collect_ocean_p_surf_bitident_tests
   use test_ocean_massless, only: ocean_massless_collect => collect_ocean_massless_tests
   use test_ocean_vmix_assembly, only: ocean_vmix_assembly_collect => collect_ocean_vmix_assembly_tests
   use test_ocean_bt_cor_ref, only: ocean_bt_cor_ref_collect => collect_ocean_bt_cor_ref_tests
   use test_ocean_bt_substep_zeta_ke, only: ocean_bt_substep_zeta_ke_collect => collect_bt_substep_zeta_ke_tests
   use test_ocean_pred_corr, only: ocean_pred_corr_collect => collect_ocean_pred_corr_tests
   use test_ocean_step_bt_mode, only: ocean_step_bt_mode_collect => collect_ocean_step_bt_mode_tests
   use test_ocean_api_setter_eos_active, only: ocean_api_setter_eos_active_collect => collect_ocean_api_setter_eos_active_tests
   use test_ocean_bt_cfl, only: ocean_bt_cfl_collect => collect_ocean_bt_cfl_tests
   use test_ocean_bt_cont_type, only: ocean_bt_cont_type_collect => collect_ocean_bt_cont_type_tests
   use test_ocean_bt_upstream_h_face, only: ocean_bt_upstream_h_face_collect => collect_ocean_bt_upstream_h_face_tests
   use test_ocean_surface_freshwater, only: ocean_surface_freshwater_collect => collect_ocean_surface_freshwater_tests
   use test_cice_cgrid_metrics, only: cice_cgrid_metrics_collect => collect_cice_cgrid_metrics_tests
   use test_cice_dyn_c_kernels, only: cice_dyn_c_kernels_collect => collect_cice_dyn_c_kernels_tests
   use test_cice_dyn_c_engine, only: cice_dyn_c_engine_collect => collect_cice_dyn_c_engine_tests
   use test_cice_ice_ocean_flip, only: cice_ice_ocean_flip_collect => collect_cice_ice_ocean_flip_tests
   use test_cice_step_plan, only: cice_step_plan_collect => collect_cice_step_plan_tests
   use test_cice_coupling, only: cice_coupling_collect => collect_cice_coupling_tests
   use test_cice_engine, only: cice_engine_collect => collect_cice_engine_tests
   use test_cice_cavity, only: cice_cavity_collect => collect_cice_cavity_tests
   use test_sis2_cavity, only: sis2_cavity_collect => collect_sis2_cavity_tests
   use test_ice_fast, only: ice_fast_collect => collect_ice_fast_tests
   use test_ice_obc, only: ice_obc_collect => collect_ice_obc_tests
   use test_ocean_obc_data, only: ocean_obc_data_collect => collect_ocean_obc_data_tests
   use test_cice_tripole, only: cice_tripole_collect => collect_cice_tripole_tests
   use test_cice_forcing, only: cice_forcing_collect => collect_cice_forcing_tests
   use test_cice_closure, only: cice_closure_collect => collect_cice_closure_tests
   use test_cice_ledger_cost, only: cice_ledger_cost_collect => collect_cice_ledger_cost_tests
   use test_ice_ledger_reset, only: ice_ledger_reset_collect => collect_ice_ledger_reset_tests
   use test_cice_stefan_column, only: cice_stefan_column_collect => collect_cice_stefan_column_tests
   use test_cice_diags, only: cice_diags_collect => collect_cice_diags_tests
   use test_ocean_ice_restart, only: ocean_ice_restart_collect => collect_ocean_ice_restart_tests
   use test_ocean_ice_aggregates, only: ocean_ice_aggregates_collect => collect_ocean_ice_aggregates_tests
   use test_ocean_ice_stress_mag, only: ocean_ice_stress_mag_collect => collect_ocean_ice_stress_mag_tests
   use test_ocean_sw_bl_coupling, only: ocean_sw_bl_coupling_collect => collect_ocean_sw_bl_coupling_tests
   use test_ocean_kpp_nonlocal, only: ocean_kpp_nonlocal_collect => collect_ocean_kpp_nonlocal_tests
   use test_ocean_validation, only: ocean_validation_collect => collect_ocean_validation_tests
   use test_ocean_zfixed_stretched, only: ocean_zfixed_stretched_collect => collect_ocean_zfixed_stretched_tests
   use test_vcoord_parse, only: vcoord_parse_collect => collect_vcoord_parse_tests
   use test_scratch_3d_device, only: scratch_3d_device_collect => collect_scratch_3d_device_tests
   use test_remap_boundary_extrap, only: remap_boundary_extrap_collect => collect_remap_boundary_extrap_tests
   use test_remap_nonuniform, only: remap_nonuniform_collect => collect_remap_nonuniform_tests
   use test_ocean_min_thickness, only: ocean_min_thickness_collect => collect_ocean_min_thickness_tests
   use test_ocean_continuity_positive, only: ocean_continuity_positive_collect => collect_ocean_continuity_positive_tests
   use test_ocean_hvisc_kh_bound, only: ocean_hvisc_kh_bound_collect => collect_ocean_hvisc_kh_bound_tests
   use test_ocean_hvisc_stress_biharm, only: ocean_hvisc_stress_biharm_collect => collect_ocean_hvisc_stress_biharm_tests
   use test_ocean_passive_tracers, only: ocean_passive_tracers_collect => collect_ocean_passive_tracers_tests
   use test_ocean_pseudo_salt, only: ocean_pseudo_salt_collect => collect_ocean_pseudo_salt_tests
   use test_ocean_eady_ic, only: ocean_eady_ic_collect => collect_ocean_eady_ic_tests
   use test_ocean_balanced_vortex, only: ocean_balanced_vortex_collect => collect_ocean_balanced_vortex_tests
   use test_ocean_balance_velocity, only: ocean_balance_velocity_collect => collect_ocean_balance_velocity_tests
   use test_ocean_geostrophic_adjustment_ic, only: ocean_geostrophic_adjustment_ic_collect => &
                                                   collect_ocean_geostrophic_adjustment_ic_tests
   use test_ocean_diag_precision, only: ocean_diag_precision_collect => collect_ocean_diag_precision_tests
   use test_ocean_diag_calendar, only: ocean_diag_calendar_collect => collect_ocean_diag_calendar_tests
   use test_ocean_boundary, only: ocean_boundary_collect => collect_ocean_boundary_tests
   use test_ocean_surface_flux_seam, only: ocean_surface_flux_seam_collect => collect_ocean_surface_flux_seam_tests
   use test_ocean_driver_diag, only: ocean_driver_diag_collect => collect_ocean_driver_diag_tests
   use test_ocean_restart_engine, only: ocean_restart_engine_collect => collect_ocean_restart_engine_tests
   use test_ocean_double_gyre_helpers, only: ocean_double_gyre_helpers_collect => collect_ocean_double_gyre_helpers_tests
   use test_ocean_analytical, only: ocean_analytical_collect => collect_ocean_analytical_tests
   use test_ocean_baroclinic_longrun, only: ocean_baroclinic_geostrophic_collect => collect_ocean_baroclinic_geostrophic_tests
   use test_ocean_baroclinic_longrun, only: ocean_baroclinic_stommel_collect => collect_ocean_baroclinic_stommel_tests
   use test_ocean_baroclinic_longrun, only: ocean_baroclinic_budget_collect => collect_ocean_baroclinic_budget_tests
   use test_ocean_bottom_drag_live_kbot, only: ocean_bottom_drag_live_kbot_collect => collect_ocean_bottom_drag_live_kbot_tests
   use test_ppm_limit_pos, only: ppm_limit_pos_collect => collect_ppm_limit_pos_tests
   use test_ocean_bt_corrector_bc_pgf, only: ocean_bt_corrector_bc_pgf_collect => collect_bt_corrector_bc_pgf_tests
   use test_ocean_bt_substep_drag, only: ocean_bt_substep_drag_collect => collect_bt_substep_drag_tests
   use test_ocean_wave_drag, only: ocean_wave_drag_collect => collect_ocean_wave_drag_tests
   use test_ocean_wetdry, only: ocean_wetdry_collect => collect_ocean_wetdry_tests
   use test_ocean_wetdry_driver, only: ocean_wetdry_driver_collect => collect_ocean_wetdry_driver_tests
   use test_ocean_wetdry_engine, only: ocean_wetdry_engine_collect => collect_ocean_wetdry_engine_tests
   use test_ocean_degenerate_domains, only: ocean_degenerate_domains_collect => collect_ocean_degenerate_domains_tests
   use test_ocean_chksum, only: ocean_chksum_collect => collect_ocean_chksum_tests
   use test_dc_reduce, only: dc_reduce_collect => collect_dc_reduce_tests
   use test_dc_transfer_sentinel, only: dc_transfer_sentinel_collect => collect_dc_transfer_sentinel_tests
   use test_ocean_accel_visc_rem, only: ocean_accel_visc_rem_collect => collect_ocean_accel_visc_rem_tests
   use test_ocean_halo_single_rank, only: ocean_halo_single_rank_collect => collect_ocean_halo_single_rank_tests
   use test_ocean_geometry_inject, only: ocean_geometry_inject_collect => collect_ocean_geometry_inject_tests
   use test_ocean_staged_ic, only: ocean_staged_ic_collect => collect_ocean_staged_ic_tests
   use test_ocean_rebaseline, only: ocean_rebaseline_collect => collect_ocean_rebaseline_tests
   use test_cice_conversions, only: cice_conversions_collect => collect_cice_conversions_tests
   use test_cice_device, only: cice_device_collect => collect_cice_device_tests
   use test_cice_errors, only: cice_errors_collect => collect_cice_errors_tests
   use test_cice_golden, only: cice_golden_collect => collect_cice_golden_tests
   use test_cice_params, only: cice_params_collect => collect_cice_params_tests
   use test_cice_shortwave, only: cice_shortwave_collect => collect_cice_shortwave_tests
   use test_cice_golden_thermo_shared, only: cice_golden_thermo_shared_collect => collect_cice_golden_thermo_shared_tests
   use test_cice_thermo_shared, only: cice_thermo_shared_collect => collect_cice_thermo_shared_tests
   use test_cice_itd_params, only: cice_itd_params_collect => collect_cice_itd_params_tests
   use test_cice_lateral_melt, only: cice_lateral_melt_collect => collect_cice_lateral_melt_tests
   use test_cice_bl99_pieces, only: cice_bl99_pieces_collect => collect_cice_bl99_pieces_tests
   use test_cice_golden_bl99_pieces, only: cice_golden_bl99_pieces_collect => collect_cice_golden_bl99_pieces_tests
   use test_cice_ridge_itd, only: cice_ridge_itd_collect => collect_cice_ridge_itd_tests
   use test_cice_atmo, only: cice_atmo_collect => collect_cice_atmo_tests
   use test_cice_golden_atmo, only: cice_golden_atmo_collect => collect_cice_golden_atmo_tests
   use test_cice_thickness_pieces, only: cice_thickness_pieces_collect => collect_cice_thickness_pieces_tests
   use test_cice_golden_thickness_pieces, only: cice_golden_thickness_pieces_collect => collect_cice_golden_thickness_pieces_tests
   use test_cice_bl99_solver, only: cice_bl99_solver_collect => collect_cice_bl99_solver_tests
   use test_cice_golden_bl99_solver, only: cice_golden_bl99_solver_collect => collect_cice_golden_bl99_solver_tests
   use test_cice_agg_cell, only: cice_agg_cell_collect => collect_cice_agg_cell_tests
   use test_cice_thickness_changes, only: cice_thickness_changes_collect => collect_cice_thickness_changes_tests
   use test_cice_basal_heat, only: cice_basal_heat_collect => collect_cice_basal_heat_tests
   use test_cice_itd_linear, only: cice_itd_linear_collect => collect_cice_itd_linear_tests
   use test_cice_new_ice, only: cice_new_ice_collect => collect_cice_new_ice_tests
   use test_cice_itd_cleanup, only: cice_itd_cleanup_collect => collect_cice_itd_cleanup_tests
   use test_cice_transport_pack, only: cice_transport_pack_collect => collect_cice_transport_pack_tests
   use test_cice_therm1, only: cice_therm1_collect => collect_cice_therm1_tests
   use test_cice_radiation, only: cice_radiation_collect => collect_cice_radiation_tests
   use test_cice_therm2, only: cice_therm2_collect => collect_cice_therm2_tests
   use test_cice_sw_wiring, only: cice_sw_wiring_collect => collect_cice_sw_wiring_tests
   use test_cice_evp_c, only: cice_evp_c_collect => collect_cice_evp_c_tests
   use test_cice_upwind, only: cice_upwind_collect => collect_cice_upwind_tests
   use test_cice_ridge_ice, only: cice_ridge_ice_collect => collect_cice_ridge_ice_tests
   use test_cice_atm_inputs, only: cice_atm_inputs_collect => collect_cice_atm_inputs_tests
   use test_cice_remap_geom, only: cice_remap_geom_collect => collect_cice_remap_geom_tests
   use test_cice_remap_recon, only: cice_remap_recon_collect => collect_cice_remap_recon_tests
   use test_cice_remap_flux, only: cice_remap_flux_collect => collect_cice_remap_flux_tests
   use test_cice_evp_c_fold, only: cice_evp_c_fold_collect => collect_cice_evp_c_fold_tests
   implicit none

   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mem_report", mem_report_collect), &
                new_testsuite("efp", efp_collect), &
                new_testsuite("ocean_console_stats_efp", ocean_console_stats_efp_collect), &
                new_testsuite("ocean_console", ocean_console_collect), &
                new_testsuite("config", config_collect), &
                new_testsuite("state_roundtrip", state_roundtrip_collect), &
                new_testsuite("continuity_barotropic", continuity_barotropic_collect), &
                new_testsuite("continuity_multilayer", continuity_multilayer_collect), &
                new_testsuite("ocean_isopycnal_floor", ocean_isopycnal_floor_collect), &
                new_testsuite("ocean_isopycnal_vanished_vel", ocean_isopycnal_vanished_vel_collect), &
                new_testsuite("ocean_isopycnal_cfl", ocean_isopycnal_cfl_collect), &
                new_testsuite("ocean_eos", ocean_eos_collect), &
                new_testsuite("ocean_eos_handle", ocean_eos_handle_collect), &
                new_testsuite("ocean_eos_roquet", ocean_eos_roquet_collect), &
                new_testsuite("ocean_eos_roquet_rho", ocean_eos_roquet_rho_collect), &
                new_testsuite("ocean_teos10_convert", ocean_teos10_convert_collect), &
                new_testsuite("ocean_eos_p_top", ocean_eos_p_top_collect), &
                new_testsuite("ocean_eos_buoyancy", ocean_eos_buoyancy_collect), &
                new_testsuite("ocean_linear_eos_knobs", ocean_linear_eos_knobs_collect), &
                new_testsuite("ocean_salinity_ic", ocean_salinity_ic_collect), &
                new_testsuite("ocean_freezing_point", ocean_freezing_point_collect), &
                new_testsuite("ocean_cavity_melt", ocean_cavity_melt_collect), &
                new_testsuite("ocean_wright_eos", ocean_wright_eos_collect), &
                new_testsuite("ocean_pgf", ocean_pgf_collect), &
                new_testsuite("ocean_dt_tracer_advect", ocean_dt_tracer_advect_collect), &
                new_testsuite("ocean_tracer_advect_window", ocean_tracer_advect_window_collect), &
                new_testsuite("ocean_tracer_ratio_pc", ocean_tracer_ratio_pc_collect), &
                new_testsuite("ocean_tracer_weno", ocean_tracer_weno_collect), &
                new_testsuite("ocean_pgf_fv", ocean_pgf_fv_collect), &
                new_testsuite("ocean_pgf_grounded", ocean_pgf_grounded_collect), &
                new_testsuite("ocean_lagrangian_staircase", ocean_lagrangian_staircase_collect), &
                new_testsuite("ocean_pgf_fv_mom6", ocean_pgf_fv_mom6_collect), &
                new_testsuite("ocean_pgf_reconstruct", ocean_pgf_reconstruct_collect), &
                new_testsuite("ocean_pgf_insitu", ocean_pgf_insitu_collect), &
                new_testsuite("ocean_pgf_wright_analytic", ocean_pgf_wright_analytic_collect), &
                new_testsuite("ocean_pgf_eos_fast", ocean_pgf_eos_fast_collect), &
                new_testsuite("ocean_pgf_roquet_rho", ocean_pgf_roquet_rho_collect), &
                new_testsuite("ocean_pgf_sigma_rest", ocean_pgf_sigma_rest_collect), &
                new_testsuite("ocean_pgf_linear_face", ocean_pgf_linear_face_collect), &
                new_testsuite("ocean_pgf_p_top_bc", ocean_pgf_p_top_bc_collect), &
                new_testsuite("ocean_cavity_draft", ocean_cavity_draft_collect), &
                new_testsuite("ocean_cavity_equivalence", ocean_cavity_equivalence_collect), &
                new_testsuite("ocean_cavity_load", ocean_cavity_load_collect), &
                new_testsuite("ocean_cavity_flux", ocean_cavity_flux_collect), &
                new_testsuite("ocean_cavity_diags", ocean_cavity_diags_collect), &
                new_testsuite("ocean_cavity_grounded_budget", &
                              ocean_cavity_grounded_budget_collect), &
                new_testsuite("ocean_cavity_engine", &
                              ocean_cavity_engine_collect), &
                new_testsuite("ocean_cavity_freshwater", &
                              ocean_cavity_freshwater_collect), &
                new_testsuite("ocean_pgf_wright", ocean_pgf_wright_collect), &
                new_testsuite("ocean_pgf_rho_ref", ocean_pgf_rho_ref_collect), &
                new_testsuite("ocean_forcing_rho_ref", ocean_forcing_rho_ref_collect), &
                new_testsuite("ocean_vertical_advection", &
                              ocean_vertical_advection_collect), &
                new_testsuite("ocean_hdiff_tracer", ocean_hdiff_tracer_collect), &
                new_testsuite("ocean_vdiff", ocean_vdiff_collect), &
                new_testsuite("ocean_pp81", ocean_pp81_collect), &
                new_testsuite("ocean_foxkemper", ocean_foxkemper_collect), &
                new_testsuite("ocean_kpp", ocean_kpp_collect), &
                new_testsuite("ocean_wave_speed", ocean_wave_speed_collect), &
                new_testsuite("ocean_metrics", ocean_metrics_collect), &
                new_testsuite("ocean_metrics_conservation", ocean_metrics_cons_collect), &
                new_testsuite("ocean_bipolar", ocean_bipolar_collect), &
                new_testsuite("ocean_status_returns", ocean_status_returns_collect), &
#ifndef RDB_NO_NETCDF
                new_testsuite("restart_schedule", restart_schedule_collect), &
                new_testsuite("ocean_supergrid", ocean_supergrid_collect), &
                new_testsuite("ocean_cavity_draft_file", ocean_cavity_draft_file_collect), &
                new_testsuite("ocean_periodic_seam_file", ocean_periodic_seam_file_collect), &
                new_testsuite("ocean_zinit", ocean_zinit_collect), &
                new_testsuite("ocean_data_input", ocean_data_input_collect), &
                new_testsuite("ocean_data_forcing", ocean_data_forcing_collect), &
                new_testsuite("ocean_atm_state", ocean_atm_state_collect), &
                new_testsuite("ocean_bulk_forcing", ocean_bulk_forcing_collect), &
#endif
                new_testsuite("ocean_barotropic_substep", ocean_barotropic_substep_collect), &
                new_testsuite("ocean_cor_ref_seiche", ocean_cor_ref_seiche_collect), &
                new_testsuite("ocean_bt_slow_forcing", ocean_bt_slow_forcing_collect), &
                new_testsuite("ocean_bt_baroclinic_forcing", ocean_bt_baroclinic_forcing_collect), &
                new_testsuite("ocean_bt_correction_weight", ocean_bt_correction_weight_collect), &
                new_testsuite("ocean_tides_astronomy", ocean_tides_astronomy_collect), &
                new_testsuite("ocean_tides_disabled_bitident", ocean_tides_bitident_collect), &
                new_testsuite("ocean_tidal_forcing", ocean_tidal_forcing_collect), &
                new_testsuite("ocean_tides_sal", ocean_tides_sal_collect), &
                new_testsuite("ocean_obc_tide_nodal", ocean_obc_tide_nodal_collect), &
                new_testsuite("ocean_dyn_split", ocean_dyn_split_collect), &
                new_testsuite("ocean_sponge", ocean_sponge_collect), &
                new_testsuite("ocean_surface_flux", ocean_surface_flux_collect), &
                new_testsuite("ocean_bulk_flux", ocean_bulk_flux_collect), &
                new_testsuite("ocean_surface_forcing_type", ocean_surface_forcing_type_collect), &
                new_testsuite("ocean_frazil", ocean_frazil_collect), &
                new_testsuite("ice_frazil_suspended", ice_frazil_suspended_collect), &
                new_testsuite("ocean_density_salinity", ocean_density_salinity_collect), &
                new_testsuite("ocean_ice_enthalpy", ocean_ice_enthalpy_collect), &
                new_testsuite("ocean_ice_melt_potential", ocean_ice_melt_potential_collect), &
                new_testsuite("ocean_ice_column", ocean_ice_column_collect), &
                new_testsuite("ocean_ice_coupling", ocean_ice_coupling_collect), &
                new_testsuite("ocean_ice_driver_column", ocean_ice_driver_column_collect), &
                new_testsuite("ocean_ice_snowfall", ocean_ice_snowfall_collect), &
                new_testsuite("ocean_ice_itd", ocean_ice_itd_collect), &
                new_testsuite("ocean_ice_transport", ocean_ice_transport_collect), &
                new_testsuite("ocean_ice_fold", ocean_ice_fold_collect), &
                new_testsuite("ocean_ice_evp", ocean_ice_evp_collect), &
                new_testsuite("ocean_ice_evp_fold", ocean_ice_evp_fold_collect), &
                new_testsuite("ocean_ice_diags", ocean_ice_diags_collect), &
                new_testsuite("ocean_ice_init", ocean_ice_init_collect), &
                new_testsuite("ocean_sw_penetration", ocean_sw_penetration_collect), &
                new_testsuite("ocean_restore", ocean_restore_collect), &
                new_testsuite("ocean_geothermal", ocean_geothermal_collect), &
                new_testsuite("ocean_bkgnd_mixing", ocean_bkgnd_mixing_collect), &
                new_testsuite("ocean_kpp_convective", ocean_kpp_convective_collect), &
                new_testsuite("ocean_buoyancy_flux", ocean_buoyancy_flux_collect), &
                new_testsuite("ocean_vcoord", ocean_vcoord_collect), &
                new_testsuite("ocean_vcoord_rho", ocean_vcoord_rho_collect), &
                new_testsuite("ocean_vcoord_hycom", ocean_vcoord_hycom_collect), &
                new_testsuite("ocean_vgrid_om3", ocean_vgrid_om3_collect), &
                new_testsuite("ocean_vcoord_wright_device", ocean_vcoord_wright_device_collect), &
                new_testsuite("ocean_vcoord_interface_depths", &
                              ocean_vcoord_interface_depths_collect), &
                new_testsuite("ocean_vcoord_invariants", ocean_vcoord_invariants_collect), &
                new_testsuite("ocean_vcoord_hygiene", ocean_vcoord_hygiene_collect), &
                new_testsuite("ocean_vcoord_zfixed_cavity", ocean_vcoord_zfixed_cavity_collect), &
                new_testsuite("ocean_vcoord_sigma_shelf_zstar", &
                              ocean_vcoord_sigma_shelf_zstar_collect), &
                new_testsuite("ocean_ktop", ocean_ktop_collect), &
                new_testsuite("ocean_zfixed_k_bot", ocean_zfixed_k_bot_collect), &
                new_testsuite("ocean_ktop_consumers", ocean_ktop_consumers_collect), &
                new_testsuite("ocean_zfixed_closed_faces", ocean_zfixed_closed_faces_collect), &
                new_testsuite("ocean_zstar_full_closed_faces", &
                              ocean_zstar_full_closed_faces_collect), &
                new_testsuite("ocean_zstar_closed_faces", &
                              ocean_zstar_closed_faces_collect), &
                new_testsuite("ocean_zfixed_bt_seiche", ocean_zfixed_bt_seiche_collect), &
                new_testsuite("ocean_zfixed_cor_ref", ocean_zfixed_cor_ref_collect), &
                new_testsuite("ocean_coriolis_hk_vanished", ocean_coriolis_hk_vanished_collect), &
                new_testsuite("ocean_bt_upstream_zfixed", ocean_bt_upstream_zfixed_collect), &
                new_testsuite("ocean_remap", ocean_remap_collect), &
                new_testsuite("ocean_remap_vanished", ocean_remap_vanished_collect), &
                new_testsuite("ocean_remap_stream", ocean_remap_stream_collect), &
                new_testsuite("ocean_vanished_constancy", ocean_vanished_constancy_collect), &
                new_testsuite("ocean_regrid_refine", ocean_regrid_refine_collect), &
                new_testsuite("ocean_remap_e2e", ocean_remap_e2e_collect), &
                new_testsuite("ocean_ppm_h4_remap", ocean_ppm_h4_remap_collect), &
                new_testsuite("safe_math", safe_math_collect), &
                new_testsuite("wombatlite_carbonate", wombatlite_carbonate_collect), &
                new_testsuite("wombatlite_eco", wombatlite_eco_collect), &
                new_testsuite("wombatlite_sink", wombatlite_sink_collect), &
                new_testsuite("wombatlite_gasex", wombatlite_gasex_collect), &
                new_testsuite("wombatlite_inputs", wombatlite_inputs_collect), &
                new_testsuite("wombatlite_diags", wombatlite_diags_collect), &
                new_testsuite("rdb_calendar", rdb_calendar_collect), &
                new_testsuite("regrid_latlon", regrid_latlon_collect), &
                new_testsuite("ocean_tracer_adv", ocean_tracer_adv_collect), &
                new_testsuite("ocean_conservation_salt_heat", ocean_conservation_salt_heat_collect), &
                new_testsuite("ocean_redi_obc_budget", ocean_redi_obc_budget_collect), &
                new_testsuite("ocean_budget_periodic_sponge_serial", &
                              ocean_budget_periodic_sponge_serial_collect), &
                new_testsuite("ocean_ke_probe", ocean_ke_probe_collect), &
                new_testsuite("ocean_ghost_poison", ocean_ghost_poison_collect), &
                new_testsuite("ocean_poison_btwide_serial", ocean_poison_btwide_serial_collect), &
                new_testsuite("ocean_tides_serial", ocean_tides_serial_collect), &
                new_testsuite("ocean_bt_march_serial", ocean_bt_march_serial_collect), &
                new_testsuite("ocean_vmix_kitchen_sink_serial", &
                              ocean_vmix_kitchen_sink_serial_collect), &
                new_testsuite("ocean_vmix_setup_refusals", ocean_vmix_setup_refusals_collect), &
                new_testsuite("ocean_dyn_multilayer", ocean_dyn_multilayer_collect), &
                new_testsuite("ocean_hvisc", ocean_hvisc_collect), &
                new_testsuite("ocean_hvisc_biharm_zfixed", ocean_hvisc_biharm_zfixed_collect), &
                new_testsuite("ocean_hvisc_resoln", ocean_hvisc_resoln_collect), &
                new_testsuite("ocean_leith", ocean_leith_collect), &
                new_testsuite("ocean_isopycnal_slopes", ocean_isopycnal_slopes_collect), &
                new_testsuite("ocean_slopes_datum", ocean_slopes_datum_collect), &
                new_testsuite("ocean_gm", ocean_gm_collect), &
                new_testsuite("ocean_gm_zfixed", ocean_gm_zfixed_collect), &
                new_testsuite("ocean_redi", ocean_redi_collect), &
                new_testsuite("ocean_redi_zfixed", ocean_redi_zfixed_collect), &
                new_testsuite("ocean_varmix", ocean_varmix_collect), &
                new_testsuite("ocean_mle_zfixed", ocean_mle_zfixed_collect), &
                new_testsuite("ocean_meke", ocean_meke_collect), &
                new_testsuite("ocean_meke_backscatter", ocean_meke_backscatter_collect), &
                new_testsuite("ocean_smag_ah", ocean_smag_ah_collect), &
                new_testsuite("ocean_hvisc_bih_cfl", ocean_hvisc_bih_cfl_collect), &
                new_testsuite("ocean_hvisc_leith_biharm", ocean_hvisc_leith_biharm_collect), &
                new_testsuite("ocean_hvisc_aniso", ocean_hvisc_aniso_collect), &
                new_testsuite("ocean_ideal_age", ocean_ideal_age_collect), &
                new_testsuite("ocean_wombatlite_registry", ocean_wombatlite_registry_collect), &
                new_testsuite("ocean_fail_loud_dispatch", ocean_fail_loud_dispatch_collect), &
                new_testsuite("ocean_diag", ocean_diag_collect), &
                new_testsuite("ocean_diag_reduce", ocean_diag_reduce_collect), &
                new_testsuite("ocean_porous", ocean_porous_collect), &
                new_testsuite("ocean_diag_remap", ocean_diag_remap_collect), &
                new_testsuite("ocean_gm_fgnv", ocean_gm_fgnv_collect), &
                new_testsuite("ocean_hvisc_om3_floors", ocean_hvisc_om3_floors_collect), &
                new_testsuite("ocean_hvisc_thin_layer", ocean_hvisc_thin_layer_collect), &
                new_testsuite("ocean_hvisc_kh_points", ocean_hvisc_kh_points_collect), &
                new_testsuite("ocean_hvisc_biharm_stress", ocean_hvisc_biharm_stress_collect), &
                new_testsuite("ocean_vmix_no_pp81", ocean_vmix_no_pp81_collect), &
                new_testsuite("ocean_epbl_max_shear", ocean_epbl_max_shear_collect), &
                new_testsuite("ocean_gm_work", ocean_gm_work_collect), &
                new_testsuite("ocean_gm_transport_diags", ocean_gm_transport_diags_collect), &
                new_testsuite("ocean_bbl_mixing", ocean_bbl_mixing_collect), &
                new_testsuite("ocean_tracer_ppm_h3", ocean_tracer_ppm_h3_collect), &
                new_testsuite("ocean_tracer_ppm_h3_drain", ocean_tracer_ppm_h3_drain_collect), &
#ifndef RDB_NO_NETCDF
                new_testsuite("ocean_sss_restore", ocean_sss_restore_collect), &
                new_testsuite("ocean_sw_chl", ocean_sw_chl_collect), &
                new_testsuite("static_2d_reader", static_2d_reader_collect), &
                new_testsuite("ocean_diag_netcdf", ocean_diag_netcdf_collect), &
                new_testsuite("ocean_restart", ocean_restart_collect), &
#endif
                new_testsuite("ocean_bottom_drag", ocean_bottom_drag_collect), &
                new_testsuite("ocean_top_drag", ocean_top_drag_collect), &
                new_testsuite("ocean_bt_rem_from_visc_rem", ocean_bt_rem_from_visc_rem_collect), &
                new_testsuite("ocean_bt_frhat", ocean_bt_frhat_collect), &
                new_testsuite("ocean_bl_under_ice", ocean_bl_under_ice_collect), &
                new_testsuite("ocean_cfl_trunc", ocean_cfl_trunc_collect), &
                new_testsuite("ocean_periodic", ocean_periodic_collect), &
                new_testsuite("ocean_fold", ocean_fold_collect), &
                new_testsuite("ocean_fold_plan", ocean_fold_plan_collect), &
                new_testsuite("ocean_tripolar", ocean_tripolar_collect), &
                new_testsuite("ocean_tripolar_determinism", ocean_tripolar_determinism_collect), &
                new_testsuite("ocean_stability_audit", ocean_stability_audit_collect), &
                new_testsuite("ocean_obc_baroclinic", ocean_obc_baroclinic_collect), &
                new_testsuite("ocean_obc_eta_ghost", ocean_obc_eta_ghost_collect), &
                new_testsuite("ocean_surface_stress", ocean_surface_stress_collect), &
                new_testsuite("coriolis_inertial", coriolis_inertial_collect), &
                new_testsuite("coriolis_multilayer", coriolis_multilayer_collect), &
                new_testsuite("ocean_dyn_step", ocean_dyn_step_collect), &
                new_testsuite("decomp", decomp_collect), &
                new_testsuite("driver_ocean", driver_ocean_collect), &
                new_testsuite("column_pool", column_pool_collect), &
                new_testsuite("field_pool", field_pool_collect), &
                new_testsuite("array_utils", array_utils_collect), &
                new_testsuite("remap", remap_collect), &
                new_testsuite("remap_pqm", remap_pqm_collect), &
                new_testsuite("remap_edge_cases", remap_edge_cases_collect), &
                new_testsuite("vcoord", vcoord_collect), &
                new_testsuite("profiler", profiler_collect), &
                new_testsuite("vcoord_target", vcoord_target_collect), &
                new_testsuite("vcoord_zstar_full", vcoord_zstar_full_collect), &
                new_testsuite("decomp_extras", decomp_extras_collect), &
                new_testsuite("ocean_api_heat_salt_flux", ocean_api_heat_salt_flux_collect), &
                new_testsuite("rdb_ocean_api", rdb_ocean_api_collect), &
                new_testsuite("ocean_api_p2", ocean_api_p2_collect), &
                new_testsuite("ocean_api_wind_ice", ocean_api_wind_ice_collect), &
                new_testsuite("cice_config", cice_config_collect), &
                new_testsuite("cice_state", cice_state_collect), &
                new_testsuite("cice_flux", cice_flux_collect), &
                new_testsuite("cice_restart_convert", cice_restart_convert_collect), &
                new_testsuite("cice_therm1_ledger", cice_therm1_ledger_collect), &
                new_testsuite("toml_config", toml_config_collect), &
                new_testsuite("config_schema", config_schema_collect), &
                new_testsuite("config_schema_toml", config_schema_toml_collect), &
                new_testsuite("ocean_knob_retirement", ocean_knob_retirement_collect), &
                new_testsuite("ocean_pgf_mont", ocean_pgf_mont_collect), &
                new_testsuite("ocean_surface_fw_mass", ocean_surface_fw_mass_collect), &
                new_testsuite("ocean_surface_flux_diags", ocean_surface_flux_diags_collect), &
                new_testsuite("ocean_diag_mom6", ocean_diag_mom6_collect), &
                new_testsuite("ocean_surface_flux_interval_mean", ocean_surface_flux_interval_mean_collect), &
                new_testsuite("ocean_runoff", ocean_runoff_collect), &
                new_testsuite("ocean_cavity_file_forcing", ocean_cavity_file_forcing_collect), &
                new_testsuite("ocean_pgf_gprime", ocean_pgf_gprime_collect), &
                new_testsuite("ocean_pgf_gfs_scale", ocean_pgf_gfs_scale_collect), &
                new_testsuite("ocean_vdiff_implicit_stress_drag", ocean_vdiff_implicit_stress_drag_collect), &
                new_testsuite("ocean_visc_rem", ocean_visc_rem_collect), &
                new_testsuite("ocean_vdiff_bbl", ocean_vdiff_bbl_collect), &
                new_testsuite("ocean_kv_ml_invz2", ocean_kv_ml_invz2_collect), &
                new_testsuite("ocean_dt_therm", ocean_dt_therm_collect), &
                new_testsuite("ocean_bathymetry_fill", ocean_bathymetry_fill_collect), &
                new_testsuite("ocean_topo_isomip_plus", ocean_topo_isomip_plus_collect), &
                new_testsuite("ocean_neverworld2", ocean_neverworld2_collect), &
                new_testsuite("ocean_topo_benchmark", ocean_topo_benchmark_collect), &
                new_testsuite("ocean_layer_rho_init", ocean_layer_rho_init_collect), &
                new_testsuite("ocean_thickness_config", ocean_thickness_config_collect), &
                new_testsuite("ocean_land_mask", ocean_land_mask_collect), &
                new_testsuite("ocean_epbl", ocean_epbl_collect), &
                new_testsuite("ocean_kappa_shear", ocean_kappa_shear_collect), &
                new_testsuite("ocean_tidal_mixing", ocean_tidal_mixing_collect), &
                new_testsuite("ocean_convection", ocean_convection_collect), &
                new_testsuite("ocean_double_diffusion", ocean_double_diffusion_collect), &
                new_testsuite("ocean_p_surf", ocean_p_surf_collect), &
                new_testsuite("ocean_p_surf_bitident", ocean_p_surf_bitident_collect), &
                new_testsuite("ocean_massless", ocean_massless_collect), &
                new_testsuite("ocean_vmix_assembly", ocean_vmix_assembly_collect), &
                new_testsuite("ocean_bt_cor_ref", ocean_bt_cor_ref_collect), &
                new_testsuite("ocean_bt_substep_zeta_ke", ocean_bt_substep_zeta_ke_collect), &
                new_testsuite("ocean_pred_corr", ocean_pred_corr_collect), &
                new_testsuite("ocean_step_bt_mode", ocean_step_bt_mode_collect), &
                new_testsuite("ocean_api_setter_eos_active", ocean_api_setter_eos_active_collect), &
                new_testsuite("ocean_bt_cfl", ocean_bt_cfl_collect), &
                new_testsuite("ocean_bt_cont_type", ocean_bt_cont_type_collect), &
                new_testsuite("ocean_bt_upstream_h_face", ocean_bt_upstream_h_face_collect), &
                new_testsuite("ocean_surface_freshwater", ocean_surface_freshwater_collect), &
                new_testsuite("cice_cgrid_metrics", cice_cgrid_metrics_collect), &
                new_testsuite("cice_dyn_c_kernels", cice_dyn_c_kernels_collect), &
                new_testsuite("cice_dyn_c_engine", cice_dyn_c_engine_collect), &
                new_testsuite("cice_ice_ocean_flip", cice_ice_ocean_flip_collect), &
                new_testsuite("cice_step_plan", cice_step_plan_collect), &
                new_testsuite("cice_coupling", cice_coupling_collect), &
                new_testsuite("cice_engine", cice_engine_collect), &
                new_testsuite("cice_cavity", cice_cavity_collect), &
                new_testsuite("sis2_cavity", sis2_cavity_collect), &
                new_testsuite("ice_fast", ice_fast_collect), &
                new_testsuite("ice_obc", ice_obc_collect), &
                new_testsuite("ocean_obc_data", ocean_obc_data_collect), &
                new_testsuite("cice_tripole", cice_tripole_collect), &
                new_testsuite("cice_forcing", cice_forcing_collect), &
                new_testsuite("cice_closure", cice_closure_collect), &
                new_testsuite("cice_ledger_cost", cice_ledger_cost_collect), &
                new_testsuite("ice_ledger_reset", ice_ledger_reset_collect), &
                new_testsuite("cice_stefan_column", cice_stefan_column_collect), &
                new_testsuite("cice_diags", cice_diags_collect), &
                new_testsuite("ocean_ice_restart", ocean_ice_restart_collect), &
                new_testsuite("ocean_ice_aggregates", ocean_ice_aggregates_collect), &
                new_testsuite("ocean_ice_stress_mag", ocean_ice_stress_mag_collect), &
                new_testsuite("ocean_sw_bl_coupling", ocean_sw_bl_coupling_collect), &
                new_testsuite("ocean_kpp_nonlocal", ocean_kpp_nonlocal_collect), &
                new_testsuite("ocean_validation", ocean_validation_collect), &
                new_testsuite("ocean_zfixed_stretched", ocean_zfixed_stretched_collect), &
                new_testsuite("vcoord_parse", vcoord_parse_collect), &
                new_testsuite("scratch_3d_device", scratch_3d_device_collect), &
                new_testsuite("remap_boundary_extrap", remap_boundary_extrap_collect), &
                new_testsuite("remap_nonuniform", remap_nonuniform_collect), &
                new_testsuite("ocean_min_thickness", ocean_min_thickness_collect), &
                new_testsuite("ocean_continuity_positive", ocean_continuity_positive_collect), &
                new_testsuite("ocean_hvisc_kh_bound", ocean_hvisc_kh_bound_collect), &
                new_testsuite("ocean_hvisc_stress_biharm", ocean_hvisc_stress_biharm_collect), &
                new_testsuite("ocean_passive_tracers", ocean_passive_tracers_collect), &
                new_testsuite("ocean_pseudo_salt", ocean_pseudo_salt_collect), &
                new_testsuite("ocean_eady_ic", ocean_eady_ic_collect), &
                new_testsuite("ocean_balanced_vortex", ocean_balanced_vortex_collect), &
                new_testsuite("ocean_balance_velocity", ocean_balance_velocity_collect), &
                new_testsuite("ocean_geostrophic_adjustment_ic", ocean_geostrophic_adjustment_ic_collect), &
                new_testsuite("ocean_diag_precision", ocean_diag_precision_collect), &
                new_testsuite("ocean_diag_calendar", ocean_diag_calendar_collect), &
                new_testsuite("ocean_boundary", ocean_boundary_collect), &
                new_testsuite("ocean_surface_flux_seam", ocean_surface_flux_seam_collect), &
                new_testsuite("ocean_driver_diag", ocean_driver_diag_collect), &
                new_testsuite("ocean_restart_engine", ocean_restart_engine_collect), &
                new_testsuite("ocean_double_gyre_helpers", ocean_double_gyre_helpers_collect), &
                new_testsuite("ocean_analytical", ocean_analytical_collect), &
                new_testsuite("ocean_baroclinic_geostrophic", ocean_baroclinic_geostrophic_collect), &
                new_testsuite("ocean_baroclinic_stommel", ocean_baroclinic_stommel_collect), &
                new_testsuite("ocean_baroclinic_budget", ocean_baroclinic_budget_collect), &
                new_testsuite("ocean_bottom_drag_live_kbot", ocean_bottom_drag_live_kbot_collect), &
                new_testsuite("ppm_limit_pos", ppm_limit_pos_collect), &
                new_testsuite("ocean_bt_corrector_bc_pgf", ocean_bt_corrector_bc_pgf_collect), &
                new_testsuite("ocean_bt_substep_drag", ocean_bt_substep_drag_collect), &
                new_testsuite("ocean_wave_drag", ocean_wave_drag_collect), &
                new_testsuite("ocean_wetdry", ocean_wetdry_collect), &
                new_testsuite("ocean_wetdry_driver", ocean_wetdry_driver_collect), &
                new_testsuite("ocean_wetdry_engine", ocean_wetdry_engine_collect), &
                new_testsuite("ocean_degenerate_domains", ocean_degenerate_domains_collect), &
                new_testsuite("ocean_chksum", ocean_chksum_collect), &
                new_testsuite("dc_reduce", dc_reduce_collect), &
                new_testsuite("dc_transfer_sentinel", dc_transfer_sentinel_collect), &
                new_testsuite("ocean_accel_visc_rem", ocean_accel_visc_rem_collect), &
                new_testsuite("ocean_halo_single_rank", ocean_halo_single_rank_collect), &
                new_testsuite("ocean_geometry_inject", ocean_geometry_inject_collect), &
                new_testsuite("ocean_staged_ic", ocean_staged_ic_collect), &
                new_testsuite("ocean_rebaseline", ocean_rebaseline_collect), &
                new_testsuite("cice_conversions", cice_conversions_collect), &
                new_testsuite("cice_device", cice_device_collect), &
                new_testsuite("cice_errors", cice_errors_collect), &
                new_testsuite("cice_golden", cice_golden_collect), &
                new_testsuite("cice_params", cice_params_collect), &
                new_testsuite("cice_shortwave", cice_shortwave_collect), &
                new_testsuite("cice_golden_thermo_shared", cice_golden_thermo_shared_collect), &
                new_testsuite("cice_thermo_shared", cice_thermo_shared_collect), &
                new_testsuite("cice_itd_params", cice_itd_params_collect), &
                new_testsuite("cice_lateral_melt", cice_lateral_melt_collect), &
                new_testsuite("cice_bl99_pieces", cice_bl99_pieces_collect), &
                new_testsuite("cice_golden_bl99_pieces", cice_golden_bl99_pieces_collect), &
                new_testsuite("cice_ridge_itd", cice_ridge_itd_collect), &
                new_testsuite("cice_atmo", cice_atmo_collect), &
                new_testsuite("cice_golden_atmo", cice_golden_atmo_collect), &
                new_testsuite("cice_thickness_pieces", cice_thickness_pieces_collect), &
                new_testsuite("cice_golden_thickness_pieces", cice_golden_thickness_pieces_collect), &
                new_testsuite("cice_bl99_solver", cice_bl99_solver_collect), &
                new_testsuite("cice_golden_bl99_solver", cice_golden_bl99_solver_collect), &
                new_testsuite("cice_agg_cell", cice_agg_cell_collect), &
                new_testsuite("cice_thickness_changes", cice_thickness_changes_collect), &
                new_testsuite("cice_basal_heat", cice_basal_heat_collect), &
                new_testsuite("cice_itd_linear", cice_itd_linear_collect), &
                new_testsuite("cice_new_ice", cice_new_ice_collect), &
                new_testsuite("cice_itd_cleanup", cice_itd_cleanup_collect), &
                new_testsuite("cice_transport_pack", cice_transport_pack_collect), &
                new_testsuite("cice_therm1", cice_therm1_collect), &
                new_testsuite("cice_radiation", cice_radiation_collect), &
                new_testsuite("cice_therm2", cice_therm2_collect), &
                new_testsuite("cice_sw_wiring", cice_sw_wiring_collect), &
                new_testsuite("cice_evp_c", cice_evp_c_collect), &
                new_testsuite("cice_upwind", cice_upwind_collect), &
                new_testsuite("cice_ridge_ice", cice_ridge_ice_collect), &
                new_testsuite("cice_atm_inputs", cice_atm_inputs_collect), &
                new_testsuite("cice_remap_geom", cice_remap_geom_collect), &
                new_testsuite("cice_remap_recon", cice_remap_recon_collect), &
                new_testsuite("cice_remap_flux", cice_remap_flux_collect), &
                new_testsuite("cice_evp_c_fold", cice_evp_c_fold_collect) &
                ]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      ! `parallel=.false.` is REQUIRED, not a preference.  test-drive's
      ! `run_testsuite` defaults to `parallel=.true.` and wraps the per-test-case
      ! loop in `!$omp parallel do`.  gfortran and nvfortran build this tree
      ! without any OpenMP flag, so that directive is inert there — but ifx gets
      ! `-qopenmp` unconditionally (it is how ifx maps `do concurrent` onto
      ! threads), so every test CASE in a suite ran concurrently in one process.
      ! The suites are not written for that: kernels keep module-level persistent
      ! workspaces, the profiler and the error ring are module state, and several
      ! cases share a `save`d config.  Running them serially is the contract the
      ! tests were written against.
      call run_testsuite(testsuites(is)%collect, error_unit, stat, parallel=.false.)
   end do

   ! Finalise the comm-env if a test initialised it (no-op otherwise / on
   ! serial builds) so the bundled runner exits cleanly with or without MPI.
   call comm_env_finalize()

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop 1
   end if

end program rdb_tests
