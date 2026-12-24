!! Basal heat flux and lateral-melt limiter (D3.1): closed forms, the energy cap, gates, error
!! paths, Icepack-oracle goldens, the cell entry against the column routine, and a device sweep.
!!
!! Expected values are closed forms or rows from the Icepack oracle (upstream
!! `frzmlt_bottom_lateral`, called through a renamed copy; both constant sets, nilyr = 7). Input
!! rows come from the LCG recipe `gen_row`, with a checksum guarding against recipe drift.
!!
!! Known answer (`sst - Tf = 0.5`, `tau = 0.1 N/m2`): `u* = sqrt(0.1/1026) = 9.8725e-3 m/s` and
!! `fbot = -128.17 W/m2`. At `tau = 0` the floor gives `-6.4915 W/m2` for `ustar_min = 5e-4`.
!!
!! Golden tolerances. `Tbot` and `fbot` on rows where the limiter is inactive (`xtmp = 1`) or
!! `rside = 0` are bitwise on CPU builds (1e-12 scale-aware on GPU, where FMA contraction also
!! applies to host code). The only arithmetic that differs from upstream is the real-exponent power
!! in `ice_lateral_rside` (`rdb_sm_pow` against libm `pow`), so `rside`, `wlat` and the
!! limiter-scaled `fbot` are compared at 1e-15, which covers the one-ulp power difference with
!! margin.
module test_cice_basal_heat
   use, intrinsic :: iso_fortran_env, only: int32, int64, output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
   use testdrive, only: new_unittest, unittest_type, error_type, check, test_failed
   use rdb_constants, only: wp
   use rdb_ice_errors, only: ICE_ERR_NONFINITE, ICE_ERR_AICEN_NEG
   use rdb_ice_cice_state, only: ice_cice_state_t
   use rdb_ice_flux_state, only: ice_flux_t
   use rdb_ice_step_work, only: ice_step_work_t
   use test_cice_util, only: ice_test_objects
   use rdb_ice_params, only: ice_params_t, ice_params_default, ICE_CONSTANTS_ICEPACK, ICE_CONSTANTS_CESM
   use rdb_ice_basal_heat, only: ice_frzmlt_bottom_lateral, ice_frzmlt_bottom_lateral_cell, ice_basal_heat_step, &
                                 ICE_FBOT_CH
   use lcg_deterministic, only: lcg_next, lcg_unit
   use rdb_test_clock, only: wall_seconds
   implicit none
   private

   public :: collect_cice_basal_heat_tests

   ! Only nslyr = 1 is exercisable today (the dims module has ICE_NSLYR_MAX = 1).
   integer, parameter :: NC = 5, NIL = 7, NSL = 1, NROW = 60

#ifdef RDB_GPU_OFFLOAD
   real(wp), parameter :: TOL_EXACT = 1.0e-12_wp, TOL_POW = 1.0e-15_wp, TOL_DEV = 1.0e-13_wp
#else
   real(wp), parameter :: TOL_EXACT = 0.0_wp, TOL_POW = 1.0e-15_wp, TOL_DEV = 0.0_wp
#endif

   real(wp), parameter :: G_ICE_CHK(60) = [ &
                          -8989185276.271427e0_wp, -9172615818.089857e0_wp, -9056045717.274565e0_wp, &
                          -9570473919.461346e0_wp, -9692904254.322277e0_wp, -9876333268.285332e0_wp, &
                          -9189763342.591372e0_wp, -9373193453.367796e0_wp, -10156623608.02614e0_wp, &
                          -9440051406.874893e0_wp, -9023481655.003723e0_wp, -9176911938.923641e0_wp, &
                          -8760342237.211609e0_wp, -9903772713.796015e0_wp, -9127202616.232203e0_wp, &
                          -9310632566.477299e0_wp, -9195058864.551857e0_wp, -9407490202.165987e0_wp, &
                          -8960920276.070137e0_wp, -10044350403.296041e0_wp, -10257777851.231905e0_wp, &
                          -10111208373.22569e0_wp, -9454638630.505047e0_wp, -9608068923.703262e0_wp, &
                          -9791499735.318388e0_wp, -9044929608.584654e0_wp, -9258359521.107687e0_wp, &
                          -9771789478.25286e0_wp, -9025215840.88535e0_wp, -8609646202.362225e0_wp, &
                          -9062077216.313322e0_wp, -9275507352.273909e0_wp, -9488935124.711708e0_wp, &
                          -8742365342.356258e0_wp, -8625795607.63456e0_wp, -9709223514.962477e0_wp, &
                          -9892653823.057137e0_wp, -9446086505.172472e0_wp, -9659516428.443813e0_wp, &
                          -8942944001.980892e0_wp, -8796374009.768127e0_wp, -9579804062.238026e0_wp, &
                          -9794233541.73909e0_wp, -9376661903.582605e0_wp, -8630091835.752125e0_wp, &
                          -10373522313.1156e0_wp, -9656952587.689663e0_wp, -9510380498.033684e0_wp, &
                          -8523813509.1811075e0_wp, -9007243403.578907e0_wp, -9460673340.806524e0_wp, &
                          -8774100912.36686e0_wp, -9257529825.004837e0_wp, -9440960998.995937e0_wp, &
                          -10194388703.772875e0_wp, -9178818489.048998e0_wp, -9661249049.482395e0_wp, &
                          -9244679289.616884e0_wp, -9758107168.16345e0_wp, -9011537488.48263e0_wp &
                          ]

   real(wp), parameter :: G_ICE_FBOT(60) = [ &
                          -0.614368493818705e0_wp, -23.456451049695435e0_wp, -0.0e0_wp, &
                          -1741.7660675832428e0_wp, 0.0e0_wp, 0.0e0_wp, &
                          -0.0e0_wp, -23.208887364075622e0_wp, -298.47996589050035e0_wp, &
                          -138.2621412030247e0_wp, -76.01478731087043e0_wp, -8.896445162119337e0_wp, &
                          0.0e0_wp, -0.0e0_wp, -976.9589711333981e0_wp, &
                          0.0e0_wp, -228.375418356459e0_wp, -0.0e0_wp, &
                          -703.8630845628246e0_wp, -22.71375999283599e0_wp, 0.0e0_wp, &
                          -115.78364007394194e0_wp, -62.516570021489045e0_wp, -6.445944541977053e0_wp, &
                          -0.0e0_wp, 0.0e0_wp, -1148.697370000489e0_wp, &
                          -448.72051649987344e0_wp, 0.0e0_wp, -521.7985936563723e0_wp, &
                          -640.3795135682876e0_wp, -371.01176106387396e0_wp, -233.08663454986876e0_wp, &
                          -122.20517130449701e0_wp, -49.4737939885486e0_wp, 0.0e0_wp, &
                          0.0e0_wp, -21.971068935976543e0_wp, -604.4513478733576e0_wp, &
                          -0.0e0_wp, -351.3160840174633e0_wp, -98.95898646665601e0_wp, &
                          -1278.2354348997144e0_wp, -122.68944352477678e0_wp, 0.0e0_wp, &
                          0.0e0_wp, -0.0e0_wp, -1.6674584416468032e0_wp, &
                          -2244.1779428216364e0_wp, -331.80033752931837e0_wp, -0.0e0_wp, &
                          -1120.139186893368e0_wp, 0.0e0_wp, -738.7877360585894e0_wp, &
                          -519.6464844103361e0_wp, 0.0e0_wp, -197.56624127481578e0_wp, &
                          -0.0e0_wp, -28.395519886195103e0_wp, -1.3043839337941106e0_wp &
                          ]

   real(wp), parameter :: G_ICE_RSIDE(60) = [ &
                          3.488226068393151e-05_wp, 0.000164750861452464e0_wp, 0.0e0_wp, &
                          0.00045305139890575364e0_wp, 0.0e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 8.36713338056578e-05_wp, 0.00011654972101544284e0_wp, &
                          0.0005190478298582833e0_wp, 9.635131786114633e-05_wp, 7.595497424004322e-05_wp, &
                          0.0e0_wp, 0.0e0_wp, 0.00028563550514576177e0_wp, &
                          0.0e0_wp, 0.00016334527517403413e0_wp, 0.0e0_wp, &
                          0.00046196015666485847e0_wp, 5.873515257788385e-05_wp, 0.0e0_wp, &
                          0.00041863267102097636e0_wp, 7.536546339453213e-05_wp, 5.480534710412392e-05_wp, &
                          0.0e0_wp, 0.0e0_wp, 0.00021872070042451805e0_wp, &
                          0.000219193811973063e0_wp, 0.0e0_wp, 0.00029311951810350633e0_wp, &
                          0.0003400851729965878e0_wp, 3.5147747977832674e-05_wp, 0.00031171056684701413e0_wp, &
                          0.0004149970097848133e0_wp, 5.400973831362112e-05_wp, 0.0e0_wp, &
                          0.0e0_wp, 8.615856883134433e-05_wp, 0.0001535700776532602e0_wp, &
                          0.0e0_wp, 0.00011107300692200061e0_wp, 0.00022714331563479265e0_wp, &
                          0.00023874740251699625e0_wp, 0.00013559507379836612e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 0.0e0_wp, 8.558604182885442e-05_wp, &
                          0.0005037232337908211e0_wp, 6.26631430224793e-05_wp, 0.0e0_wp, &
                          0.0006352972004845884e0_wp, 0.0e0_wp, 0.00016292392577421444e0_wp, &
                          0.0006992761331752274e0_wp, 0.0e0_wp, 0.00021680859379210384e0_wp, &
                          0.0e0_wp, 0.00012005166747692083e0_wp, 7.579391565909698e-05_wp &
                          ]

   real(wp), parameter :: G_ICE_WLAT(60) = [ &
                          1.7514089998058544e-05_wp, 3.576732465353644e-06_wp, 0.0e0_wp, &
                          1.7475013778405975e-05_wp, 0.0e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 3.5254909110896895e-06_wp, 9.776986546407242e-06_wp, &
                          1.7396930711723725e-05_wp, 3.499943698125727e-06_wp, 9.743503506089571e-06_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.710050895907462e-06_wp, &
                          0.0e0_wp, 3.4489972421967656e-06_wp, 0.0e0_wp, &
                          1.7279979909504656e-05_wp, 3.423598340370196e-06_wp, 0.0e0_wp, &
                          1.7241042752975683e-05_wp, 3.398249219262918e-06_wp, 9.609876140101237e-06_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.576545745419164e-06_wp, &
                          1.7163238254229352e-05_wp, 0.0e0_wp, 9.543246029387469e-06_wp, &
                          1.7124370961579357e-05_wp, 3.322502292199245e-06_wp, 9.509977042335568e-06_wp, &
                          1.708552700656933e-05_wp, 3.297354053875861e-06_wp, 0.0e0_wp, &
                          0.0e0_wp, 3.272256484271609e-06_wp, 9.443531457550869e-06_wp, &
                          0.0e0_wp, 3.2472097658978445e-06_wp, 9.4103549615433e-06_wp, &
                          1.696913541725724e-05_wp, 3.2222140829600986e-06_wp, 0.0e0_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.3440948182323e-06_wp, &
                          1.689165817189617e-05_wp, 3.17237656883893e-06_wp, 0.0e0_wp, &
                          1.6852954769158036e-05_wp, 0.0e0_wp, 9.277958816989661e-06_wp, &
                          1.6814274880183555e-05_wp, 0.0e0_wp, 9.244937499396256e-06_wp, &
                          0.0e0_wp, 3.098007768850262e-06_wp, 9.21194737346894e-06_wp &
                          ]

   real(wp), parameter :: G_CES_CHK(60) = [ &
                          -8989185276.271427e0_wp, -9172615818.089857e0_wp, -9056045717.274565e0_wp, &
                          -9570473919.461346e0_wp, -9692904254.322277e0_wp, -9876333268.285332e0_wp, &
                          -9189763342.591372e0_wp, -9373193453.367796e0_wp, -10156623608.02614e0_wp, &
                          -9440051406.874893e0_wp, -9023481655.003723e0_wp, -9176911938.923641e0_wp, &
                          -8760342237.211609e0_wp, -9903772713.796015e0_wp, -9127202616.232203e0_wp, &
                          -9310632566.477299e0_wp, -9195058864.551857e0_wp, -9407490202.165987e0_wp, &
                          -8960920276.070137e0_wp, -10044350403.296041e0_wp, -10257777851.231905e0_wp, &
                          -10111208373.22569e0_wp, -9454638630.505047e0_wp, -9608068923.703262e0_wp, &
                          -9791499735.318388e0_wp, -9044929608.584654e0_wp, -9258359521.107687e0_wp, &
                          -9771789478.25286e0_wp, -9025215840.88535e0_wp, -8609646202.362225e0_wp, &
                          -9062077216.313322e0_wp, -9275507352.273909e0_wp, -9488935124.711708e0_wp, &
                          -8742365342.356258e0_wp, -8625795607.63456e0_wp, -9709223514.962477e0_wp, &
                          -9892653823.057137e0_wp, -9446086505.172472e0_wp, -9659516428.443813e0_wp, &
                          -8942944001.980892e0_wp, -8796374009.768127e0_wp, -9579804062.238026e0_wp, &
                          -9794233541.73909e0_wp, -9376661903.582605e0_wp, -8630091835.752125e0_wp, &
                          -10373522313.1156e0_wp, -9656952587.689663e0_wp, -9510380498.033684e0_wp, &
                          -8523813509.1811075e0_wp, -9007243403.578907e0_wp, -9460673340.806524e0_wp, &
                          -8774100912.36686e0_wp, -9257529825.004837e0_wp, -9440960998.995937e0_wp, &
                          -10194388703.772875e0_wp, -9178818489.048998e0_wp, -9661249049.482395e0_wp, &
                          -9244679289.616884e0_wp, -9758107168.16345e0_wp, -9011537488.48263e0_wp &
                          ]

   real(wp), parameter :: G_CES_FBOT(60) = [ &
                          -0.614368493818705e0_wp, -22.22190099444831e0_wp, -0.0e0_wp, &
                          -1650.0941692893878e0_wp, 0.0e0_wp, 0.0e0_wp, &
                          -0.0e0_wp, -21.987366976492694e0_wp, -298.47996589050035e0_wp, &
                          -138.2621412030247e0_wp, -76.01478731087043e0_wp, -8.896445162119337e0_wp, &
                          0.0e0_wp, -0.0e0_wp, -925.5400779158508e0_wp, &
                          0.0e0_wp, -216.3556594955927e0_wp, -0.0e0_wp, &
                          -703.6981758868125e0_wp, -21.518298940581463e0_wp, 0.0e0_wp, &
                          -115.78364007394194e0_wp, -62.516570021489045e0_wp, -6.445944541977053e0_wp, &
                          -0.0e0_wp, 0.0e0_wp, -1088.2396136846735e0_wp, &
                          -425.10364721040634e0_wp, 0.0e0_wp, -494.3355097797211e0_wp, &
                          -640.3795135682876e0_wp, -351.48482627103846e0_wp, -233.08663454986876e0_wp, &
                          -122.20517130449701e0_wp, -49.4737939885486e0_wp, 0.0e0_wp, &
                          0.0e0_wp, -20.814696886714618e0_wp, -572.6381190379177e0_wp, &
                          -0.0e0_wp, -332.8257638060178e0_wp, -93.75061875788465e0_wp, &
                          -1210.959885694466e0_wp, -116.2321043918938e0_wp, 0.0e0_wp, &
                          0.0e0_wp, -0.0e0_wp, -1.6674584416468032e0_wp, &
                          -2126.0633142520765e0_wp, -314.33716186988056e0_wp, -0.0e0_wp, &
                          -1061.1844928463486e0_wp, 0.0e0_wp, -699.9041710028741e0_wp, &
                          -519.6464844103361e0_wp, 0.0e0_wp, -197.56624127481578e0_wp, &
                          -0.0e0_wp, -28.395519886195103e0_wp, -1.3043839337941106e0_wp &
                          ]

   real(wp), parameter :: G_CES_RSIDE(60) = [ &
                          3.488226068393151e-05_wp, 0.000164750861452464e0_wp, 0.0e0_wp, &
                          0.00045305139890575364e0_wp, 0.0e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 8.36713338056578e-05_wp, 0.00011654972101544284e0_wp, &
                          0.0005190478298582833e0_wp, 9.635131786114633e-05_wp, 7.595497424004322e-05_wp, &
                          0.0e0_wp, 0.0e0_wp, 0.00028563550514576177e0_wp, &
                          0.0e0_wp, 0.00016334527517403413e0_wp, 0.0e0_wp, &
                          0.0004678626007518932e0_wp, 5.873515257788385e-05_wp, 0.0e0_wp, &
                          0.00041863267102097636e0_wp, 7.536546339453213e-05_wp, 5.480534710412392e-05_wp, &
                          0.0e0_wp, 0.0e0_wp, 0.00021872070042451805e0_wp, &
                          0.000219193811973063e0_wp, 0.0e0_wp, 0.00029311951810350633e0_wp, &
                          0.0003400851729965878e0_wp, 3.5147747977832674e-05_wp, 0.00031171056684701413e0_wp, &
                          0.0004149970097848133e0_wp, 5.400973831362112e-05_wp, 0.0e0_wp, &
                          0.0e0_wp, 8.615856883134433e-05_wp, 0.0001535700776532602e0_wp, &
                          0.0e0_wp, 0.00011107300692200061e0_wp, 0.00022714331563479265e0_wp, &
                          0.00023874740251699625e0_wp, 0.00013559507379836612e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 0.0e0_wp, 8.558604182885442e-05_wp, &
                          0.0005037232337908211e0_wp, 6.26631430224793e-05_wp, 0.0e0_wp, &
                          0.0006352972004845884e0_wp, 0.0e0_wp, 0.00016292392577421444e0_wp, &
                          0.0006992761331752274e0_wp, 0.0e0_wp, 0.00021680859379210384e0_wp, &
                          0.0e0_wp, 0.00012005166747692083e0_wp, 7.579391565909698e-05_wp &
                          ]

   real(wp), parameter :: G_CES_WLAT(60) = [ &
                          1.7514089998058544e-05_wp, 3.576732465353644e-06_wp, 0.0e0_wp, &
                          1.7475013778405975e-05_wp, 0.0e0_wp, 0.0e0_wp, &
                          0.0e0_wp, 3.5254909110896895e-06_wp, 9.776986546407242e-06_wp, &
                          1.7396930711723725e-05_wp, 3.499943698125727e-06_wp, 9.743503506089571e-06_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.710050895907462e-06_wp, &
                          0.0e0_wp, 3.4489972421967656e-06_wp, 0.0e0_wp, &
                          1.7279979909504656e-05_wp, 3.423598340370196e-06_wp, 0.0e0_wp, &
                          1.7241042752975683e-05_wp, 3.398249219262918e-06_wp, 9.609876140101237e-06_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.576545745419164e-06_wp, &
                          1.7163238254229352e-05_wp, 0.0e0_wp, 9.543246029387469e-06_wp, &
                          1.7124370961579357e-05_wp, 3.322502292199245e-06_wp, 9.509977042335568e-06_wp, &
                          1.708552700656933e-05_wp, 3.297354053875861e-06_wp, 0.0e0_wp, &
                          0.0e0_wp, 3.272256484271609e-06_wp, 9.443531457550869e-06_wp, &
                          0.0e0_wp, 3.2472097658978445e-06_wp, 9.4103549615433e-06_wp, &
                          1.696913541725724e-05_wp, 3.2222140829600986e-06_wp, 0.0e0_wp, &
                          0.0e0_wp, 0.0e0_wp, 9.3440948182323e-06_wp, &
                          1.689165817189617e-05_wp, 3.17237656883893e-06_wp, 0.0e0_wp, &
                          1.6852954769158036e-05_wp, 0.0e0_wp, 9.277958816989661e-06_wp, &
                          1.6814274880183555e-05_wp, 0.0e0_wp, 9.244937499396256e-06_wp, &
                          0.0e0_wp, 3.098007768850262e-06_wp, 9.21194737346894e-06_wp &
                          ]

contains

   subroutine collect_cice_basal_heat_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("known_answer_ustar_fbot_rside", test_known_answer), &
                  new_unittest("ustar_min_floor_and_stress_sign", test_ustar_floor), &
                  new_unittest("frzmlt_caps_fbot", test_frzmlt_cap), &
                  new_unittest("energy_cap_basal_plus_lateral", test_energy_cap), &
                  new_unittest("energy_never_exceeds_frzmlt_random", test_energy_random), &
                  new_unittest("gates_no_ice_freezing_cold_ocean", test_gates), &
                  new_unittest("rside_clip_and_underflow_exit", test_rside_edges), &
                  new_unittest("error_paths", test_errors), &
                  new_unittest("nan_in_every_input", test_nan_in), &
                  new_unittest("huge_stress_overflow", test_huge_stress), &
                  new_unittest("golden_icepack", test_golden_icepack), &
                  new_unittest("golden_cesm", test_golden_cesm), &
                  new_unittest("cell_entry_equals_column_routine", test_cell_vs_column), &
                  new_unittest("device_sweep_every_cell", test_device_sweep), &
                  new_unittest("driver_throughput", test_throughput) &
                  ]
   end subroutine collect_cice_basal_heat_tests

   ! ------------------------------------------------------------------ helpers

   subroutine gen_state(key, ncat, nilyr, dt, frzmlt, sst, Tf, tx, ty, umin, aicen, vicen, vsnon, qicen, qsnon)
      !! Draw order is the oracle driver's (part of the contract): with `ncat = 5`,
      !! `nilyr = 7` and `key = row` it reproduces the golden inputs exactly.
      integer, intent(in) :: key, ncat, nilyr
      real(wp), intent(out) :: dt, frzmlt, sst, Tf, tx, ty, umin
      real(wp), intent(out) :: aicen(ncat), vicen(ncat), vsnon(ncat), qicen(nilyr, ncat), qsnon(1, ncat)
      integer(int64) :: st
      integer :: n, k
      real(wp) :: u1, u2, u3, u4, u5, sss, dTemp, mag

      st = lcg_next(int(key, int64)*104729_int64 + 11_int64)
      st = lcg_next(st); dt = 600.0_wp + 2400.0_wp*lcg_unit(st)
      st = lcg_next(st); sss = 30.0_wp + 5.0_wp*lcg_unit(st)
      Tf = -0.054_wp*sss
      st = lcg_next(st); dTemp = 6.0_wp*lcg_unit(st)
      if (mod(key, 11) == 3) dTemp = 0.0_wp
      if (mod(key, 11) == 7) dTemp = -0.5_wp*dTemp/6.0_wp
      sst = Tf + dTemp
      st = lcg_next(st); u1 = lcg_unit(st)
      frzmlt = -(5.0_wp + 3000.0_wp*u1*u1)
      if (mod(key, 8) == 5) frzmlt = 25.0_wp*u1
      if (mod(key, 13) == 4) frzmlt = -1.0e6_wp
      st = lcg_next(st); mag = 0.3_wp*lcg_unit(st)**2
      st = lcg_next(st); u1 = lcg_unit(st)
      st = lcg_next(st); u2 = lcg_unit(st)
      tx = mag*(2.0_wp*u1 - 1.0_wp)
      ty = mag*(2.0_wp*u2 - 1.0_wp)
      if (mod(key, 9) == 2) then
         tx = 0.0_wp
         ty = 0.0_wp
      end if
      umin = 5.0e-4_wp
      if (mod(key, 2) == 1) umin = 5.0e-3_wp
      do n = 1, ncat
         st = lcg_next(st); u1 = lcg_unit(st)
         st = lcg_next(st); u2 = lcg_unit(st)
         st = lcg_next(st); u3 = lcg_unit(st)
         st = lcg_next(st); u4 = lcg_unit(st)
         st = lcg_next(st); u5 = lcg_unit(st)
         aicen(n) = 0.02_wp + 0.2_wp*u2
         vicen(n) = aicen(n)*(0.1_wp + 3.0_wp*u3)
         vsnon(n) = 0.0_wp
         if (u4 >= 0.3_wp) vsnon(n) = aicen(n)*0.4_wp*u5
         do k = 1, nilyr
            st = lcg_next(st); qicen(k, n) = -4.0e8_wp + 3.0e8_wp*lcg_unit(st)
         end do
         st = lcg_next(st); qsnon(1, n) = -1.2e8_wp + 0.3e8_wp*lcg_unit(st)
         if (u1 < 0.25_wp .or. mod(key, 10) == 6) then
            aicen(n) = 0.0_wp; vicen(n) = 0.0_wp; vsnon(n) = 0.0_wp
         end if
      end do
   end subroutine gen_state

   subroutine run_cell(p, ncat, nilyr, dt, frzmlt, sst, Tf, tx, ty, umin, aicen, vicen, vsnon, qicen, qsnon, &
                       fbot, rside, wlat, ie)
      !! One cell through the cell entry (1 x 1 arrays).
      type(ice_params_t), intent(in) :: p
      integer, intent(in) :: ncat, nilyr
      real(wp), intent(in) :: dt, frzmlt, sst, Tf, tx, ty, umin
      real(wp), intent(in) :: aicen(ncat), vicen(ncat), vsnon(ncat), qicen(nilyr, ncat), qsnon(1, ncat)
      real(wp), intent(out) :: fbot, rside, wlat
      integer(int32), intent(inout) :: ie
      real(wp) :: a(1, 1, ncat), v(1, 1, ncat), vs(1, 1, ncat), qi(1, 1, ncat, nilyr), qs(1, 1, ncat, 1)
      real(wp) :: fz(1, 1), ss(1, 1), tt(1, 1), ux(1, 1), uy(1, 1), fb(1, 1), rs(1, 1), wl(1, 1)
      integer(int32) :: iee(1, 1)
      integer :: n, k

      do n = 1, ncat
         a(1, 1, n) = aicen(n); v(1, 1, n) = vicen(n); vs(1, 1, n) = vsnon(n)
         qs(1, 1, n, 1) = qsnon(1, n)
         do k = 1, nilyr
            qi(1, 1, n, k) = qicen(k, n)
         end do
      end do
      fz = frzmlt; ss = sst; tt = Tf; ux = tx; uy = ty
      fb = -999.0_wp; rs = -999.0_wp; wl = -999.0_wp
      iee = ie
      call ice_frzmlt_bottom_lateral_cell(1, 1, 1, 1, ncat, nilyr, 1, dt, umin, p%thermo%floediam, &
                                          p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                          a, v, vs, qi, qs, fz, ss, tt, ux, uy, fb, rs, wl, iee)
      fbot = fb(1, 1); rside = rs(1, 1); wlat = wl(1, 1); ie = iee(1, 1)
   end subroutine run_cell

   pure function melt_energy(ncat, nilyr, vicen, vsnon, qicen, qsnon) result(etotn)
      !! Per-category melt energy [J/m2], snow then ice, layer order (test copy of the formula).
      integer, intent(in) :: ncat, nilyr
      real(wp), intent(in) :: vicen(ncat), vsnon(ncat), qicen(nilyr, ncat), qsnon(1, ncat)
      real(wp) :: etotn(ncat)
      integer :: n, k
      do n = 1, ncat
         etotn(n) = 0.0_wp
         etotn(n) = etotn(n) + qsnon(1, n)*vsnon(n)/1.0_wp
         do k = 1, nilyr
            etotn(n) = etotn(n) + qicen(k, n)*vicen(n)/real(nilyr, wp)
         end do
      end do
   end function melt_energy

   subroutine simple_state(aicen, vicen, vsnon, qicen, qsnon, ice)
      !! Five categories, 7 layers, uniform deterministic state; `ice = .false.` zeroes the volumes.
      real(wp), intent(out) :: aicen(NC), vicen(NC), vsnon(NC), qicen(NIL, NC), qsnon(1, NC)
      logical, intent(in) :: ice
      integer :: n, k
      do n = 1, NC
         aicen(n) = 0.15_wp + 0.01_wp*real(n, wp)
         vicen(n) = merge(aicen(n)*(0.3_wp + 0.5_wp*real(n, wp)), 0.0_wp, ice)
         vsnon(n) = merge(aicen(n)*0.1_wp*real(n, wp), 0.0_wp, ice)
         qsnon(1, n) = -1.0e8_wp
         do k = 1, NIL
            qicen(k, n) = -2.5e8_wp - 1.0e7_wp*real(k, wp)
         end do
      end do
   end subroutine simple_state

   subroutine chk_rel(error, label, got, want, rtol)
      type(error_type), allocatable, intent(inout) :: error
      character(len=*), intent(in) :: label
      real(wp), intent(in) :: got, want, rtol
      if (allocated(error)) return
      if (.not. ieee_is_finite(got)) then
         call test_failed(error, label//": non-finite")
         return
      end if
      if (.not. (abs(got - want) <= rtol*abs(want))) then
         call test_failed(error, label//": value differs from the closed form")
      end if
   end subroutine chk_rel

   ! -------------------------------------------------------------------- tests

   subroutine test_known_answer(error)
      !! The plan's A6 numbers, recomputed by hand: `sst - Tf = 0.5`, `tau = 0.1` N/m2.
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: fbot, rside, wlat, dTemp, ustar, cpchr, Tf, sst, dt
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .false.)
      a = [1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
      Tf = -1.8_wp
      sst = Tf + 0.5_wp
      dTemp = sst - Tf
      dt = 900.0_wp
      ie = 0_int32
      call run_cell(p, NC, NIL, dt, -1.0e4_wp, sst, Tf, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fbot, rside, wlat, ie)
      call check(error, ie == 0_int32, "no error bits")
      if (allocated(error)) return
      ustar = sqrt(0.1_wp/1026.0_wp)
      cpchr = 4218.0_wp*1026.0_wp*0.006_wp
      call check(error, abs(ustar - 9.8725e-3_wp) < 1.0e-7_wp, "u* = 9.8725e-3 m/s (plan)")
      if (allocated(error)) return
      call check(error, abs(cpchr - 25966.008_wp) < 1.0e-9_wp, "1026*4218*0.006 = 25966.008 (plan quotes 25965.8)")
      if (allocated(error)) return
      call check(error, abs(fbot + 128.2_wp) < 0.03_wp, "fbot = -128.2 W/m2 (plan, to the digits quoted)")
      if (allocated(error)) return
      call check(error, ICE_FBOT_CH == 0.006_wp, "Ch = 0.006")
      call chk_rel(error, "fbot closed form", fbot, -cpchr*dTemp*ustar, 1.0e-14_wp)
      call chk_rel(error, "wlat closed form", wlat, 1.6e-6_wp*dTemp**1.36_wp, 1.0e-14_wp)
      call chk_rel(error, "rside closed form", rside, 1.6e-6_wp*dTemp**1.36_wp*dt*p%c%pi/(0.66_wp*300.0_wp), 1.0e-14_wp)
   end subroutine test_known_answer

   subroutine test_ustar_floor(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: f0, f1, f2, f3, f4, r, w, cpchr, Tf, sst
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .false.)
      Tf = -1.8_wp
      sst = Tf + 0.5_wp
      cpchr = 4218.0_wp*1026.0_wp*0.006_wp
      ie = 0_int32
      ! tau = 0: the floor; OM3's 5e-4 gives -6.4915 W/m2, the code default 5e-3 ten times that
      call run_cell(p, NC, NIL, 900.0_wp, -1.0e4_wp, sst, Tf, 0.0_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, f0, r, w, ie)
      call chk_rel(error, "tau=0, ustar_min=5e-4", f0, -cpchr*(sst - Tf)*5.0e-4_wp, 1.0e-14_wp)
      if (allocated(error)) return
      call check(error, abs(f0 + 6.4915_wp) < 1.0e-3_wp, "fbot = -6.49 W/m2 at the floor (plan)")
      if (allocated(error)) return
      call run_cell(p, NC, NIL, 900.0_wp, -1.0e4_wp, sst, Tf, 0.0_wp, 0.0_wp, 5.0e-3_wp, a, v, vs, qi, qs, f1, r, w, ie)
      call chk_rel(error, "tau=0, ustar_min=5e-3", f1, -cpchr*(sst - Tf)*5.0e-3_wp, 1.0e-14_wp)
      ! stress below the floor: sqrt(1e-8/1026) = 9.9e-7 << 5e-4
      call run_cell(p, NC, NIL, 900.0_wp, -1.0e4_wp, sst, Tf, 1.0e-8_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, f2, r, w, ie)
      if (allocated(error)) return
      call check(error, f2 == f0, "stress under the floor gives the floor value exactly")
      if (allocated(error)) return
      ! sign of the stress is irrelevant; x and y enter as a magnitude
      call run_cell(p, NC, NIL, 900.0_wp, -1.0e4_wp, sst, Tf, -0.06_wp, 0.08_wp, 5.0e-4_wp, a, v, vs, qi, qs, f3, r, w, ie)
      call run_cell(p, NC, NIL, 900.0_wp, -1.0e4_wp, sst, Tf, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, f4, r, w, ie)
      call chk_rel(error, "|(-0.06, 0.08)| = 0.1", f3, f4, 1.0e-14_wp)
      if (allocated(error)) return
      call check(error, ie == 0_int32, "no error bits")
   end subroutine test_ustar_floor

   subroutine test_frzmlt_cap(error)
      !! `frzmlt` bounds `fbot` (no lateral energy: zero volumes), then the limiter's `-puny` shaves 1e-13.
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: fbot, r, w
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .false.)
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -50.0_wp, -1.3_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fbot, r, w, ie)
      call check(error, abs(fbot + 50.0_wp) < 1.0e-9_wp, "frzmlt = -50 caps fbot (unbounded value -128.17)")
      if (allocated(error)) return
      call check(error, fbot >= -50.0_wp, "frzmlt <= fbot")
      if (allocated(error)) return
      call run_cell(p, NC, NIL, 900.0_wp, -128.0_wp, -1.3_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fbot, r, w, ie)
      call check(error, abs(fbot + 128.0_wp) < 1.0e-9_wp, "frzmlt just above the unbounded value")
   end subroutine test_frzmlt_cap

   subroutine test_energy_cap(error)
      !! With ice the lateral energy `fside` joins `fbot`: when the sum exceeds `frzmlt`
      !! both are scaled by the SAME `xtmp` and the total equals `frzmlt`; when it does not
      !! `xtmp = 1` and nothing is scaled.
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC), et(NC)
      real(wp) :: Tb, fb0, rs0, wl0, fb, rs, wl, xt, xt0, fside0, fside1, frz, dt, Tf, sst
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .true.)
      et = melt_energy(NC, NIL, v, vs, qi, qs)
      dt = 900.0_wp
      Tf = -1.8_wp
      sst = Tf + 3.0_wp
      ie = 0_int32
      ! unlimited reference
      call ice_frzmlt_bottom_lateral(NC, dt, sum(a), -1.0e12_wp, sst, Tf, 0.1_wp, 0.0_wp, 5.0e-4_wp, &
                                     p%thermo%floediam, p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                     et, Tb, fb0, rs0, wl0, xt0, ie)
      fside0 = 0.0_wp
      fside0 = rs0*sum(et)/dt
      call check(error, xt0 == 1.0_wp .and. fb0 < 0.0_wp .and. fside0 < 0.0_wp .and. rs0 > 0.0_wp, &
                 "unlimited reference: xtmp = 1, fbot < 0, fside < 0")
      if (allocated(error)) return
      call check(error, Tb == Tf, "Tbot = Tf")
      if (allocated(error)) return
      ! binding: the offered melt potential is half of what the two sinks want
      frz = 0.5_wp*(fb0 + fside0)
      call ice_frzmlt_bottom_lateral(NC, dt, sum(a), frz, sst, Tf, 0.1_wp, 0.0_wp, 5.0e-4_wp, &
                                     p%thermo%floediam, p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                     et, Tb, fb, rs, wl, xt, ie)
      call check(error, xt > 0.0_wp .and. xt < 1.0_wp, "limiter binds: 0 < xtmp < 1")
      if (allocated(error)) return
      fside1 = rs*sum(et)/dt
      call check(error, abs((fb + fside1) - frz) <= 1.0e-9_wp*abs(frz), "fbot + fside = frzmlt when capped")
      if (allocated(error)) return
      call check(error, rs == rs0*xt, "rside scaled by the same xtmp")
      if (allocated(error)) return
      call check(error, wl == wl0, "wlat is the melt SPEED, not scaled")
      if (allocated(error)) return
      call check(error, fb >= frz .and. fb <= 0.0_wp, "frzmlt <= fbot <= 0")
      if (allocated(error)) return
      ! just not binding: potential exceeds the demand
      frz = 2.0_wp*(fb0 + fside0)
      call ice_frzmlt_bottom_lateral(NC, dt, sum(a), frz, sst, Tf, 0.1_wp, 0.0_wp, 5.0e-4_wp, &
                                     p%thermo%floediam, p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                     et, Tb, fb, rs, wl, xt, ie)
      call check(error, xt == 1.0_wp .and. fb == fb0 .and. rs == rs0, "not binding: nothing scaled, bitwise")
      if (allocated(error)) return
      call check(error, ie == 0_int32, "no error bits")
   end subroutine test_energy_cap

   subroutine test_energy_random(error)
      !! Over 400 random cells (all gates, limiter on and off): `frzmlt <= fbot <= 0`, `0 <= rside <= 1`, and
      !! the total heat taken `|fbot + rside*sum(Etot)/dt|` never exceeds `|frzmlt|` (beyond the `puny` slack
      !! of the limiter).  Counts that the limiter bound, the gate closed and the clip to 1 were all exercised.
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC), et(NC)
      real(wp) :: dt, frz, sst, Tf, tx, ty, um, fb, rs, wl, Tb, xt, tot
      integer(int32) :: ie
      integer :: key, nbind, ngate, nzero

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      nbind = 0; ngate = 0; nzero = 0
      do key = 1, 400
         call gen_state(key, NC, NIL, dt, frz, sst, Tf, tx, ty, um, a, v, vs, qi, qs)
         et = melt_energy(NC, NIL, v, vs, qi, qs)
         ie = 0_int32
         call ice_frzmlt_bottom_lateral(NC, dt, sum(a), frz, sst, Tf, tx, ty, um, p%thermo%floediam, &
                                        p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                        et, Tb, fb, rs, wl, xt, ie)
         if (ie /= 0_int32 .or. .not. (ieee_is_finite(fb) .and. ieee_is_finite(rs) .and. ieee_is_finite(wl))) then
            call test_failed(error, "unexpected error or non-finite output")
            return
         end if
         if (rs < 0.0_wp .or. rs > 1.0_wp .or. fb > 0.0_wp) then
            call test_failed(error, "fbot > 0 or rside outside [0, 1]")
            return
         end if
         if (.not. (sum(a) > p%c%puny .and. frz < 0.0_wp)) then
            ngate = ngate + 1
            if (fb /= 0.0_wp .or. rs /= 0.0_wp .or. wl /= 0.0_wp) then
               call test_failed(error, "gate closed but outputs not zero")
               return
            end if
            cycle
         end if
         if (fb < frz) then
            call test_failed(error, "fbot below frzmlt")
            return
         end if
         tot = fb + rs*sum(et)/dt
         if (abs(tot) > abs(frz)*(1.0_wp + 1.0e-12_wp) + 1.0e-9_wp) then
            call test_failed(error, "basal + lateral heat exceeds frzmlt")
            return
         end if
         if (xt < 1.0_wp) nbind = nbind + 1
         if (rs == 0.0_wp) nzero = nzero + 1
      end do
      call check(error, nbind > 20 .and. ngate > 20, "limiter and gate both exercised")
   end subroutine test_energy_random

   subroutine test_gates(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: fb, rs, wl, puny
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      puny = p%c%puny
      call simple_state(a, v, vs, qi, qs, .true.)
      ie = 0_int32
      ! no ice at all
      a = 0.0_wp
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 0.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "aice = 0: all outputs 0")
      if (allocated(error)) return
      ! aice exactly puny: the gate is strict
      a(1) = puny
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 0.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "aice = puny: all outputs 0")
      if (allocated(error)) return
      a(1) = 2.0_wp*puny
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 0.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb < 0.0_wp .and. rs > 0.0_wp, "aice = 2 puny: melts")
      if (allocated(error)) return
      call simple_state(a, v, vs, qi, qs, .true.)
      ! freezing or zero potential: no basal melt, no lateral melt, even with a warm ocean
      call run_cell(p, NC, NIL, 900.0_wp, 0.0_wp, 2.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "frzmlt = 0: all outputs 0")
      if (allocated(error)) return
      call run_cell(p, NC, NIL, 900.0_wp, 40.0_wp, 2.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "frzmlt > 0 (freezing): all outputs 0")
      if (allocated(error)) return
      ! ocean at or below freezing: melt potential but nothing to transfer
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, -1.8_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "sst = Tf: no flux")
      if (allocated(error)) return
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, -2.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, fb == 0.0_wp .and. rs == 0.0_wp .and. wl == 0.0_wp, "sst < Tf: no flux")
      if (allocated(error)) return
      call check(error, ie == 0_int32, "no error bits")
   end subroutine test_gates

   subroutine test_rside_edges(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC), et(NC)
      real(wp) :: fb, rs, wl, Tb, xt, cpchr, fside
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .true.)
      et = melt_energy(NC, NIL, v, vs, qi, qs)
      ie = 0_int32
      ! rside clips to 1 (dT = 20 K and a 0.1 m floe give 4.0 before the clip)
      call ice_frzmlt_bottom_lateral(NC, 900.0_wp, sum(a), -1.0e12_wp, 18.2_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, &
                                     0.1_wp, p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                     et, Tb, fb, rs, wl, xt, ie)
      call check(error, rs == 1.0_wp .and. xt == 1.0_wp, "rside clipped to 1, unlimited")
      if (allocated(error)) return
      ! rside underflows to exactly 0 although dT > 0: upstream returns before the limiter,
      ! fbot keeps only its frzmlt bound and wlat is 0 (not the unclipped speed)
      cpchr = 4218.0_wp*1026.0_wp*0.006_wp
      call ice_frzmlt_bottom_lateral(NC, 900.0_wp, sum(a), -50.0_wp, -1.8_wp + 1.0e-250_wp, -1.8_wp, 0.1_wp, 0.0_wp, &
                                     5.0e-4_wp, p%thermo%floediam, p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, &
                                     p%c%puny, et, Tb, fb, rs, wl, xt, ie)
      fside = 0.0_wp
      call check(error, rs == 0.0_wp .and. wl == 0.0_wp .and. xt == 1.0_wp, "rside = 0 exit: rside = wlat = 0, no limiter")
      if (allocated(error)) return
      call check(error, ie == 0_int32, "no error bits")
   end subroutine test_rside_edges

   subroutine test_errors(error)
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: fb, rs, wl, big
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .true.)
      big = huge(1.0_wp)
      ! non-finite category enthalpy inside the melt gate
      qi(3, 2) = ieee_value(1.0_wp, ieee_positive_inf)
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, iand(ie, ICE_ERR_NONFINITE) /= 0, &
                 "Inf enthalpy: ICE_ERR_NONFINITE (outputs unspecified)")
      if (allocated(error)) return
      ! the same enthalpy outside the gate is never read: no error
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, 5.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, ie == 0_int32 .and. fb == 0.0_wp, "Inf enthalpy behind a closed gate: untouched")
      if (allocated(error)) return
      call simple_state(a, v, vs, qi, qs, .true.)
      ! overflowing lateral flux
      qi(1, 1) = -big
      v(1) = 1.0e30_wp
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, iand(ie, ICE_ERR_NONFINITE) /= 0, &
                 "overflowing fside: ICE_ERR_NONFINITE")
      if (allocated(error)) return
      call simple_state(a, v, vs, qi, qs, .true.)
      ! negative area beyond -puny
      a(4) = -1.0e-3_wp
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, iand(ie, ICE_ERR_AICEN_NEG) /= 0, &
                 "aicen < -puny: ICE_ERR_AICEN_NEG")
      if (allocated(error)) return
      ! a round-off negative area is not an error
      a(4) = -1.0e-20_wp
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, ie == 0_int32 .and. fb < 0.0_wp, "round-off negative area: no error")
      if (allocated(error)) return
      ! bits already in the word survive
      call simple_state(a, v, vs, qi, qs, .true.)
      a(4) = -1.0e-3_wp
      ie = 128_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
      call check(error, iand(ie, 128_int32) /= 0 .and. iand(ie, ICE_ERR_AICEN_NEG) /= 0, "prior error bits kept and OR-ed")
   end subroutine test_errors

   subroutine test_nan_in(error)
      !! A NaN or Inf in any scalar input of a cell raises `ICE_ERR_NONFINITE`, whatever the gate (outputs are unspecified on an error bit).
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: x(7), y(7), fb, rs, wl, nan, inf
      integer(int32) :: ie
      integer :: m, mode
      character(len=7), parameter :: NAMES(7) = [character(len=7) :: "dt", "frzmlt", "sst", "Tf", "tau_x", "tau_y", "aicen"]

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      nan = ieee_value(1.0_wp, ieee_quiet_nan)
      inf = ieee_value(1.0_wp, ieee_positive_inf)
      do mode = 1, 2
         do m = 1, 7
            call simple_state(a, v, vs, qi, qs, .true.)
            x = [900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, 0.1_wp, 0.05_wp, 0.0_wp]
            y = x
            if (m < 7) then
               y(m) = merge(nan, inf, mode == 1)
            else
               a(2) = merge(nan, inf, mode == 1)
            end if
            ie = 0_int32
            call run_cell(p, NC, NIL, y(1), y(2), y(3), y(4), y(5), y(6), 5.0e-4_wp, a, v, vs, qi, qs, fb, rs, wl, ie)
            if (iand(ie, ICE_ERR_NONFINITE) == 0) then
               call test_failed(error, trim(NAMES(m))//" non-finite: ICE_ERR_NONFINITE not raised")
               return
            end if
         end do
      end do
   end subroutine test_nan_in

   subroutine test_huge_stress(error)
      !! A huge FINITE stress overflows `tau**2` to Inf, `ustar` = Inf; with `sst = Tf` the product
      !! `0*Inf` is NaN and the clamp would launder it into a plausible number.  `ustar` must be tested.
      type(error_type), allocatable, intent(out) :: error
      ! Scaled to the range of `wp`: the square of the first overflows, that of the second does not.
      real(wp), parameter :: TAU_OVERFLOWS = 10.0_wp**(2*range(1.0_wp)/3)
      real(wp), parameter :: TAU_LARGE = 10.0_wp**(range(1.0_wp)/3)
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC)
      real(wp) :: fb, rs, wl
      integer(int32) :: ie

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      call simple_state(a, v, vs, qi, qs, .true.)
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, -1.8_wp, -1.8_wp, TAU_OVERFLOWS, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, &
                    fb, rs, wl, ie)
      call check(error, iand(ie, ICE_ERR_NONFINITE) /= 0, "dT = 0, overflowing tau: ICE_ERR_NONFINITE")
      if (allocated(error)) return
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, TAU_OVERFLOWS, TAU_OVERFLOWS, 5.0e-4_wp, a, v, vs, qi, qs, &
                    fb, rs, wl, ie)
      call check(error, iand(ie, ICE_ERR_NONFINITE) /= 0, "dT > 0, overflowing tau: ICE_ERR_NONFINITE")
      if (allocated(error)) return
      ! a large stress that does not overflow is fine
      ie = 0_int32
      call run_cell(p, NC, NIL, 900.0_wp, -300.0_wp, 1.0_wp, -1.8_wp, TAU_LARGE, 0.0_wp, 5.0e-4_wp, a, v, vs, qi, qs, &
                    fb, rs, wl, ie)
      call check(error, ie == 0_int32 .and. fb < 0.0_wp, "large finite tau: no error")
   end subroutine test_huge_stress

   subroutine golden(error, set, gchk, gfbot, grs, gwl)
      !! Rows are compared per class (see the module header): bitwise (GPU: 1e-12) for everything that
      !! does not pass through the power, and 1e-15 for `rside`, `wlat` and limiter-scaled `fbot`.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: set
      real(wp), intent(in) :: gchk(NROW), gfbot(NROW), grs(NROW), gwl(NROW)
      type(ice_params_t) :: p
      real(wp) :: a(NC), v(NC), vs(NC), qi(NIL, NC), qs(1, NC), et(NC)
      real(wp) :: dt, frz, sst, Tf, tx, ty, um, chk, Tb, fb, rs, wl, xt
      real(wp) :: w_rs, w_wl, w_fl, w_fx
      integer(int32) :: ie
      integer :: row, nbind, nzero, nexact
      character(len=160) :: msg

      p = ice_params_default(set, NC, NIL, NSL)
      nzero = 0
      nbind = 0
      nexact = 0
      w_rs = 0.0_wp; w_wl = 0.0_wp; w_fl = 0.0_wp; w_fx = 0.0_wp
      do row = 1, NROW
         call gen_state(row, NC, NIL, dt, frz, sst, Tf, tx, ty, um, a, v, vs, qi, qs)
         chk = sum(a) + sum(v) + sum(vs) + sum(qi) + sum(qs) + dt + frz + sst + Tf + tx + ty + um
         if (.not. (abs(chk - gchk(row)) <= 1.0e-12_wp*abs(gchk(row)))) then
            write (msg, '(a,i0)') "input recipe drifted from the oracle driver at row ", row
            call test_failed(error, trim(msg))
            return
         end if
         et = melt_energy(NC, NIL, v, vs, qi, qs)
         ie = 0_int32
         call ice_frzmlt_bottom_lateral(NC, dt, sum(a), frz, sst, Tf, tx, ty, um, p%thermo%floediam, &
                                        p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                        et, Tb, fb, rs, wl, xt, ie)
         if (ie /= 0_int32) then
            call test_failed(error, "error bit raised on a golden row")
            return
         end if
         if (Tb /= Tf) then
            call test_failed(error, "Tbot differs from Tf")
            return
         end if
         if (rs == 0.0_wp) nzero = nzero + 1
         if (rs > 0.0_wp .and. rs < 1.0_wp .and. fb /= 0.0_wp) nbind = nbind + 1
         if (.not. (ieee_is_finite(fb) .and. ieee_is_finite(rs) .and. ieee_is_finite(wl))) then
            call test_failed(error, "non-finite golden output")
            return
         end if
         if (xt == 1.0_wp .or. rs == 0.0_wp) then
            ! no power in the path: fbot is exactly upstream's
            nexact = nexact + 1
            w_fx = max(w_fx, reldiff(fb, gfbot(row)))
         else
            w_fl = max(w_fl, reldiff(fb, gfbot(row)))
         end if
         w_rs = max(w_rs, reldiff(rs, grs(row)))
         w_wl = max(w_wl, reldiff(wl, gwl(row)))
      end do
      write (output_unit, '(a,i0,4(a,es10.3))') "basal_heat golden set ", set, ": worst rel diff rside ", w_rs, &
         " wlat ", w_wl, " fbot(limited) ", w_fl, " fbot(exact class) ", w_fx
      call check(error, nzero > 15 .and. nbind > 15 .and. nexact > 15, "golden rows cover closed gates and melting cells")
      if (allocated(error)) return
      call check(error, w_fx <= TOL_EXACT, "fbot (limiter inactive or rside = 0) equals upstream")
      if (allocated(error)) return
      call check(error, w_rs <= TOL_POW, "rside within the measured power difference")
      if (allocated(error)) return
      call check(error, w_wl <= TOL_POW, "wlat within the measured power difference")
      if (allocated(error)) return
      call check(error, w_fl <= TOL_POW, "limiter-scaled fbot within the measured power difference")
   end subroutine golden

   pure function reldiff(x, y) result(d)
      real(wp), intent(in) :: x, y
      real(wp) :: d
      if (x == y) then
         d = 0.0_wp
      else
         d = abs(x - y)/max(abs(y), tiny(1.0_wp))
      end if
   end function reldiff

   subroutine test_golden_icepack(error)
      type(error_type), allocatable, intent(out) :: error
      call golden(error, ICE_CONSTANTS_ICEPACK, G_ICE_CHK, G_ICE_FBOT, G_ICE_RSIDE, G_ICE_WLAT)
   end subroutine test_golden_icepack

   subroutine test_golden_cesm(error)
      type(error_type), allocatable, intent(out) :: error
      call golden(error, ICE_CONSTANTS_CESM, G_CES_CHK, G_CES_FBOT, G_CES_RSIDE, G_CES_WLAT)
   end subroutine test_golden_cesm

   subroutine test_cell_vs_column(error)
      !! The cell entry reads the state in place; the column routine sees per-category energies.  Bitwise equal
      !! for several category / layer counts (the arithmetic order is the same by construction).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NCS(4) = [1, 3, 5, 8], NLS(4) = [1, 4, 7, 7]
      integer :: is
      do is = 1, 4
         call one_shape(NCS(is), NLS(is), error)
         if (allocated(error)) return
      end do
   end subroutine test_cell_vs_column

   subroutine one_shape(ncat, nilyr, error)
      integer, intent(in) :: ncat, nilyr
      type(error_type), allocatable, intent(out) :: error
      type(ice_params_t) :: p
      real(wp) :: a(ncat), v(ncat), vs(ncat), qi(nilyr, ncat), qs(1, ncat), et(ncat)
      real(wp) :: dt, frz, sst, Tf, tx, ty, um, fb, rs, wl, fc, rc, wc, Tb, xt
      integer(int32) :: ie, ic
      integer :: key, nact

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, ncat, nilyr, NSL)
      nact = 0
      do key = 1, 120
         call gen_state(key, ncat, nilyr, dt, frz, sst, Tf, tx, ty, um, a, v, vs, qi, qs)
         et = melt_energy(ncat, nilyr, v, vs, qi, qs)
         ie = 0_int32
         call run_cell(p, ncat, nilyr, dt, frz, sst, Tf, tx, ty, um, a, v, vs, qi, qs, fb, rs, wl, ie)
         ic = 0_int32
         call ice_frzmlt_bottom_lateral(ncat, dt, sum(a), frz, sst, Tf, tx, ty, um, p%thermo%floediam, &
                                        p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                        et, Tb, fc, rc, wc, xt, ic)
         if (ie /= ic .or. fb /= fc .or. rs /= rc .or. wl /= wc) then
            call test_failed(error, "cell entry differs from the column routine")
            return
         end if
         if (fc < 0.0_wp) nact = nact + 1
      end do
      call check(error, nact > 20, "enough melting cells in the comparison")
   end subroutine one_shape

   subroutine fill_cell_state(nx, ny, ncat, nilyr, i, j, aicen, vicen, vsnon, qicen, qsnon, frzmlt, sst, Tf, tx, ty)
      !! Random state of cell (i, j): a distinct recipe key per cell, copied into the SoA arrays.
      integer, intent(in) :: nx, ny, ncat, nilyr, i, j
      real(wp), intent(inout) :: aicen(nx, ny, ncat), vicen(nx, ny, ncat), vsnon(nx, ny, ncat)
      real(wp), intent(inout) :: qicen(nx, ny, ncat, nilyr), qsnon(nx, ny, ncat, 1)
      real(wp), intent(inout) :: frzmlt(nx, ny), sst(nx, ny), Tf(nx, ny), tx(nx, ny), ty(nx, ny)
      real(wp) :: dt, um, a(ncat), v(ncat), vs(ncat), qi(nilyr, ncat), qs(1, ncat)
      integer :: n, k

      call gen_state(i + 1000*j, ncat, nilyr, dt, frzmlt(i, j), sst(i, j), Tf(i, j), tx(i, j), ty(i, j), um, &
                     a, v, vs, qi, qs)
      do n = 1, ncat
         aicen(i, j, n) = a(n); vicen(i, j, n) = v(n); vsnon(i, j, n) = vs(n); qsnon(i, j, n, 1) = qs(1, n)
         do k = 1, nilyr
            qicen(i, j, n, k) = qi(k, n)
         end do
      end do
   end subroutine fill_cell_state

   subroutine test_device_sweep(error)
      !! Device sweep over a random multi-cell state in which EVERY cell differs (own stress, ocean, ice, melt
      !! potential): every output of every cell is compared with the host cell kernel (indices as literal loop
      !! variables) over the INTERIOR range 2:NX-1, 2:NY-1 (the ring must stay untouched).  Two cells carry injected errors (NaN `frzmlt`, negative area) so the error word is compared
      !! non-trivially (outputs of those two cells are unspecified and not compared).  Tolerance 1e-13 relative on the GPU build (FMA), bitwise on CPU builds; non-finite
      !! results fail explicitly.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 37, NY = 23
      type(ice_params_t) :: p
      real(wp) :: a(NX, NY, NC), v(NX, NY, NC), vs(NX, NY, NC), qi(NX, NY, NC, NIL), qs(NX, NY, NC, 1)
      real(wp) :: frz(NX, NY), sst(NX, NY), Tf(NX, NY), tx(NX, NY), ty(NX, NY)
      real(wp) :: fb(NX, NY), rs(NX, NY), wl(NX, NY), fbh(NX, NY), rsh(NX, NY), wlh(NX, NY)
      integer(int32) :: ie(NX, NY), ieh(NX, NY)
      real(wp) :: dt, worst, x
      integer :: i, j, nmelt, nzero, nlim
      logical :: ring(NX, NY)
      type(ice_cice_state_t) :: cice
      type(ice_flux_t) :: flux
      type(ice_step_work_t) :: work
      integer :: ierr

      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      dt = 1200.0_wp
      do j = 1, NY
         do i = 1, NX
            call fill_cell_state(NX, NY, NC, NIL, i, j, a, v, vs, qi, qs, frz, sst, Tf, tx, ty)
         end do
      end do
      frz(3, 4) = ieee_value(1.0_wp, ieee_quiet_nan)
      a(5, 2, 1) = -1.0e-3_wp
      fb = 7.0_wp; rs = 7.0_wp; wl = 7.0_wp; ie = 0_int32
      fbh = 7.0_wp; rsh = 7.0_wp; wlh = 7.0_wp; ieh = 0_int32
      do j = 2, NY - 1
         do i = 2, NX - 1
            call ice_frzmlt_bottom_lateral_cell(i, j, NX, NY, NC, NIL, NSL, dt, p%thermo%ustar_min, p%thermo%floediam, &
                                                p%thermo%floeshape, p%c%rhow, p%c%cp_ocn, p%c%pi, p%c%puny, &
                                                a, v, vs, qi, qs, frz, sst, Tf, tx, ty, fbh, rsh, wlh, ieh)
         end do
      end do
      call ice_test_objects(cice, flux, work, NX, NY, 0, p, ierr)
      call check(error, ierr, 0, "object build")
      if (allocated(error)) return
      call pack_objects(cice, work, a, v, vs, qi, qs, frz, sst, Tf, tx, ty, fb, rs, wl, ie)
      call cice%enter_data()
      call work%enter_data()
      call ice_basal_heat_step(cice, work, 2, NX - 1, 2, NY - 1, dt)
      !$omp target update from(work%fbot, work%rside, work%wlat, cice%ice_err)
      call work%exit_data()
      call cice%exit_data()
      fb = work%fbot; rs = work%rside; wl = work%wlat; ie = cice%ice_err
      worst = 0.0_wp
      nmelt = 0; nzero = 0; nlim = 0
      do j = 1, NY
         do i = 1, NX
            if (ieh(i, j) == 0_int32) then      ! outputs are unspecified on an error bit
               call chk(fb(i, j), fbh(i, j))
               call chk(rs(i, j), rsh(i, j))
               call chk(wl(i, j), wlh(i, j))
            end if
            if (fbh(i, j) < 0.0_wp) nmelt = nmelt + 1
            if (fbh(i, j) == 0.0_wp) nzero = nzero + 1
            if (rsh(i, j) > 0.0_wp .and. rsh(i, j) < 1.0_wp) nlim = nlim + 1
         end do
      end do
      if (.not. (worst <= TOL_DEV)) then
         call test_failed(error, "device driver differs from the host kernel in some cell (or is non-finite)")
         return
      end if
      call check(error, all(ie == ieh), "error words agree on every cell")
      if (allocated(error)) return
      ! the outer ring is outside the driver's range: sentinels and error words untouched
      ring = .true.
      ring(2:NX - 1, 2:NY - 1) = .false.
      call check(error, all(fb(:, :) == 7.0_wp .or. .not. ring) .and. all(rs == 7.0_wp .or. .not. ring) &
                 .and. all(wl == 7.0_wp .or. .not. ring) .and. all(ie == 0_int32 .or. .not. ring), &
                 "outer ring keeps its sentinel and a zero error word")
      if (allocated(error)) return
      call check(error, ie(3, 4) == ICE_ERR_NONFINITE .and. ie(5, 2) == ICE_ERR_AICEN_NEG .and. count(ie /= 0) == 2, &
                 "exactly the two injected errors are flagged")
      if (allocated(error)) return
      call check(error, nmelt > NX*NY/4 .and. nzero > NX*NY/10 .and. nlim > NX*NY/10, &
                 "sweep covers melting, closed-gate and lateral-melt cells (not vacuous)")
   contains
      subroutine chk(d, h)
         real(wp), intent(in) :: d, h
         if (.not. (ieee_is_finite(d) .and. ieee_is_finite(h))) then
            worst = huge(1.0_wp)
            return
         end if
         x = abs(d - h)/max(abs(h), tiny(1.0_wp))
         if (x > worst) worst = x
      end subroutine chk
   end subroutine test_device_sweep

   subroutine test_throughput(error)
      !! Throughput of the driver on 512 x 512 cells, 5 categories, 7 ice layers (cells per second; reported
      !! on the output unit; the assertion is only that the result is finite and that cells melted).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: NX = 512, NY = 512, NIT = 5
      type(ice_params_t) :: p
      real(wp), allocatable :: a(:, :, :), v(:, :, :), vs(:, :, :), qi(:, :, :, :), qs(:, :, :, :)
      real(wp), allocatable :: frz(:, :), sst(:, :), Tf(:, :), tx(:, :), ty(:, :), fb(:, :), rs(:, :), wl(:, :)
      integer(int32), allocatable :: ie(:, :)
      real(wp) :: t0, t1
      integer :: i, j, it, ierr
      real(wp) :: secs, tot
      type(ice_cice_state_t) :: cice
      type(ice_flux_t) :: flux
      type(ice_step_work_t) :: work

      allocate (a(NX, NY, NC), v(NX, NY, NC), vs(NX, NY, NC), qi(NX, NY, NC, NIL), qs(NX, NY, NC, 1))
      allocate (frz(NX, NY), sst(NX, NY), Tf(NX, NY), tx(NX, NY), ty(NX, NY), fb(NX, NY), rs(NX, NY), wl(NX, NY))
      allocate (ie(NX, NY))
      p = ice_params_default(ICE_CONSTANTS_ICEPACK, NC, NIL, NSL)
      do j = 1, NY
         do i = 1, NX
            call fill_cell_state(NX, NY, NC, NIL, i, j, a, v, vs, qi, qs, frz, sst, Tf, tx, ty)
         end do
      end do
      fb = 0.0_wp; rs = 0.0_wp; wl = 0.0_wp; ie = 0_int32
      call ice_test_objects(cice, flux, work, NX, NY, 0, p, ierr)
      call check(error, ierr, 0, "object build")
      if (allocated(error)) return
      call pack_objects(cice, work, a, v, vs, qi, qs, frz, sst, Tf, tx, ty, fb, rs, wl, ie)
      call cice%enter_data()
      call work%enter_data()
      call ice_basal_heat_step(cice, work, 1, NX, 1, NY, 1200.0_wp)                                ! warm-up
      !$omp target update from(work%fbot)
      t0 = wall_seconds()
      do it = 1, NIT
         call ice_basal_heat_step(cice, work, 1, NX, 1, NY, 1200.0_wp)
      end do
      !$omp target update from(work%fbot)
      t1 = wall_seconds()
      !$omp target update from(work%rside, work%wlat, cice%ice_err)
      call work%exit_data()
      call cice%exit_data()
      fb = work%fbot; rs = work%rside; wl = work%wlat; ie = cice%ice_err
      secs = (t1 - t0)
      write (output_unit, '(a,f9.3,a,es10.3,a)') "basal_heat driver 512x512x5x7: ", 1.0e3_wp*secs/real(NIT, wp), &
         " ms/step, ", real(NX, wp)*real(NY, wp)*real(NIT, wp)/secs, " cells/s"
      tot = sum(fb) + sum(rs) + sum(wl)
      call check(error, ieee_is_finite(tot) .and. all(ie == 0_int32), "finite results, no error bits")
      if (allocated(error)) return
      call check(error, count(fb < 0.0_wp) > NX*NY/4, "cells melted")
   end subroutine test_throughput

   subroutine pack_objects(cice, work, a, v, vs, qi, qs, frz, sst, Tf, tx, ty, fb, rs, wl, ie)
      !! The test's flat host arrays into the owning objects (host values; the caller maps them).
      type(ice_cice_state_t), intent(inout) :: cice
      type(ice_step_work_t), intent(inout) :: work
      real(wp), intent(in) :: a(:, :, :), v(:, :, :), vs(:, :, :), qi(:, :, :, :), qs(:, :, :, :)
      real(wp), intent(in) :: frz(:, :), sst(:, :), Tf(:, :), tx(:, :), ty(:, :), fb(:, :), rs(:, :), wl(:, :)
      integer(int32), intent(in) :: ie(:, :)

      cice%aicen = a; cice%vicen = v; cice%vsnon = vs; cice%qicen = qi; cice%qsnon = qs
      work%frzmlt = frz; work%sst = sst; work%Tf = Tf; work%tau_x = tx; work%tau_y = ty
      work%fbot = fb; work%rside = rs; work%wlat = wl
      cice%ice_err = ie
   end subroutine pack_objects

end module test_cice_basal_heat
