submodule(rdb_config) rdb_config_register_forcing
   !! Strict-schema registration: forcing/boundary/ice/cavity groups.
   implicit none

contains

   module subroutine register_ocean_tides(cfg, schema)
      !! `[ocean.tides]` (equilibrium astronomical body-force tide).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_tides"
      g%doc = "Equilibrium (astronomical) body-force tide (C1) + scalar SAL (C2)."

      pl => cfg%ocean%tides%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (requires a non-cartesian grid)"))
      pl => cfg%ocean%tides%use_sal
      call g%add(nml_logical("use_sal", pl, &
                             "Apply scalar self-attraction & loading (C2)"))
      pr => cfg%ocean%tides%beta_sal
      call g%add(nml_real("beta_sal", pr, &
                          "Scalar SAL factor beta (~0.085-0.12)"))
      pl => cfg%ocean%tides%add_nodal
      call g%add(nml_logical("add_nodal", pl, &
                             "Apply the 18.6-yr nodal f/u corrections"))
      ps => cfg%ocean%tides%constituents
      call g%add(nml_string("constituents", ps, &
                            "Active constituent list (e.g. 'M2 S2 K1 O1')"))
      ps => cfg%ocean%tides%ref_date
      call g%add(nml_string("ref_date", ps, &
                            "Astronomical reference date YYYY-MM-DD"))
      ps => cfg%ocean%tides%nodal_ref_date
      call g%add(nml_string("nodal_ref_date", ps, &
                            "Nodal reference date ('' => ref_date)"))

      call schema%add_group(g)
   end subroutine register_ocean_tides

   module subroutine register_ocean_psurf(cfg, schema)
      !! `[ocean.psurf]` (atmospheric surface-pressure loading / inverse barometer).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr

      g%name = "ocean_psurf"
      g%doc = "Atmospheric surface-pressure loading / inverse barometer (PR-17)."

      pl => cfg%ocean%psurf%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (split-solver only; requires "// &
                             "[ocean.forcing] enable_components=true)"))
      pl => cfg%ocean%psurf%in_eos
      call g%add(nml_logical("in_eos", pl, &
                             "Also feed the surface load to the equation of "// &
                             "state as the top-of-column pressure p_top "// &
                             "(requires enable=true; refused with the "// &
                             "unported pressure builders)"))
      pl => cfg%ocean%psurf%ice_load
      call g%add(nml_logical("ice_load", pl, &
                             "Sea-ice + snow mass loading: p_surf = p_surf_const + "// &
                             "g*(rho_i*vice + rho_s*vsno) (CICE-port ice only; "// &
                             "REQUIRED by freshwater='mass' with sea ice, refused "// &
                             "without it; requires enable=true)"))
      pl => cfg%ocean%psurf%obc_inverse_barometer
      call g%add(nml_logical("obc_inverse_barometer", pl, &
                             "Open edges: the exterior sea level of an 'open' or 'tidal' edge "// &
                             "stands at the inverse barometer of the load at the edge "// &
                             "(required by ice_load with an open edge and moving ice; requires "// &
                             "enable=true and a load; refused with tides, wetdry, 'chapman' and 'nested' edges)"))
      pr => cfg%ocean%psurf%obc_p_ref
      call g%add(nml_real("obc_p_ref", pr, &
                          "Sea-level pressure at which an open edge under obc_inverse_barometer with atm_load "// &
                          "stands at its prescribed level (the mean over the ocean)", units="Pa"))
      pl => cfg%ocean%psurf%atm_load
      call g%add(nml_logical("atm_load", pl, &
                             "Add the bulk forcing's sea-level pressure (p_surf_atm = psl) "// &
                             "to p_surf: the atmosphere's inverse barometer, seam ghosts "// &
                             "exchanged every step (requires enable=true and "// &
                             "[ocean.bulk_flux] enable). Off: p_surf stays the "// &
                             "p_surf_const seed"))
      pl => cfg%ocean%psurf%ice_load_balance_ic
      call g%add(nml_logical("ice_load_balance_ic", pl, &
                             "Cold start with ice_load: lower the initial sea surface "// &
                             "under the ice by (rho_i*vice+rho_s*vsno)/rho_0 so the start "// &
                             "is in balance with the load (never on a warm restart)"))
      pr => cfg%ocean%psurf%p_surf_const
      call g%add(nml_real("p_surf_const", pr, &
                          "Uniform atmospheric surface pressure (Pa) seeded "// &
                          "into p_surf_atm (uniform => provably inert)"))
      pr => cfg%ocean%psurf%ice_load_min_column
      call g%add(nml_real("ice_load_min_column", pr, &
                          "[m] Grounded ice: the ice weight that would press a column's resting "// &
                          "depth below this water thickness is carried by the seabed (the load in "// &
                          "p_surf is capped at rho0*g*max(H_ref - value, 0)); 0 = no cap; requires "// &
                          "ice_load when > 0"))
      pl => cfg%ocean%psurf%rigid_ice
      call g%add(nml_logical("rigid_ice", pl, &
                             "Rigid sea ice (MOM6 USE_RIGID_SEA_ICE + DYNAMIC_SURFACE_PRESSURE): "// &
                             "under a load heavier than rigid_ice_mass a dynamic surface pressure "// &
                             "c*(eta_pred - eta) damps the barotropic substeps; load mass = "// &
                             "p_surf/g (requires enable=true; refused with wetdry and bt_halo > 0)"))
      pr => cfg%ocean%psurf%rigid_ice_mass
      call g%add(nml_real("rigid_ice_mass", pr, &
                          "[kg/m2] Load mass above which the ice is rigid (MOM6 SEA_ICE_RIGID_MASS; "// &
                          "OM3 sets 100); >= 0"))
      pr => cfg%ocean%psurf%rigid_ice_kv
      call g%add(nml_real("rigid_ice_kv", pr, &
                          "[m2/s] Ice viscosity of the rigidity (MOM6 KV_SEA_ICE); > 0"))
      pr => cfg%ocean%psurf%rigid_ice_density
      call g%add(nml_real("rigid_ice_density", pr, &
                          "[kg/m3] Ice density of the rigidity (MOM6 DENSITY_SEA_ICE); > 0"))
      pr => cfg%ocean%psurf%rigid_ice_length
      call g%add(nml_real("rigid_ice_length", pr, &
                          "[m] Length at which the rigidity damps like a Laplacian "// &
                          "(MOM6 ICE_LENGTH_DYN_PSURF); > 0"))
      pr => cfg%ocean%psurf%rigid_ice_const
      call g%add(nml_real("rigid_ice_const", pr, &
                          "Fraction of the substep stability limit the coefficient may reach "// &
                          "(MOM6 CONST_DYN_PSURF); in (0, 1]"))

      call schema%add_group(g)
   end subroutine register_ocean_psurf

   module subroutine register_ocean_cavity_dyn(cfg, schema)
      !! `[ocean.cavity_dyn]` (static ice-shelf cavity geometry: the prescribed draft + the
      !! barotropic datum that absorbs it).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_cavity_dyn"
      g%doc = "Static ice-shelf cavity geometry: prescribed draft + "// &
              "barotropic datum bt_H_ref = b - z_draft."

      pl => cfg%ocean%cavity_dyn%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (split solver, fv_mom6 PGF, "// &
                             "sigma/z_fixed only; multi-rank with a few refused combinations)"))
      ps => cfg%ocean%cavity_dyn%draft_config
      call g%add(nml_enum("draft_config", ps, &
                          "Draft source: analytic shape, or 'file' (static 2-D "// &
                          "NetCDF on the model grid)", &
                          allowed=[character(len=15) :: "none", "flat", &
                                   "linear", "file"]))
      ps => cfg%ocean%cavity_dyn%draft_source
      call g%add(nml_enum("draft_source", ps, &
                          "Whether the formula gives the ice-base DEPTH or "// &
                          "an ice THICKNESS ('in_situ' isostasy is deferred)", &
                          allowed=[character(len=15) :: "draft", "thickness", &
                                   "in_situ"]))
      pr => cfg%ocean%cavity_dyn%draft_depth
      call g%add(nml_real("draft_depth", pr, &
                          "Draft amplitude (ice thickness under "// &
                          "draft_source='thickness')", units="m"))
      pr => cfg%ocean%cavity_dyn%draft_slope
      call g%add(nml_real("draft_slope", pr, &
                          "d(draft)/dx for draft_config='linear' "// &
                          "(dimensionless; converted to grid units)"))
      pr => cfg%ocean%cavity_dyn%draft_x0
      call g%add(nml_real("draft_x0", pr, &
                          "Western edge of the shelf box, and the anchor of "// &
                          "the 'linear' profile (+/-1e30 => no limit)", units="m"))
      pr => cfg%ocean%cavity_dyn%draft_x1
      call g%add(nml_real("draft_x1", pr, &
                          "Eastern edge of the shelf box = the calving front "// &
                          "(+/-1e30 => no limit)", units="m"))
      pr => cfg%ocean%cavity_dyn%draft_y0
      call g%add(nml_real("draft_y0", pr, &
                          "Southern edge of the shelf box (+/-1e30 => no limit)", &
                          units="m"))
      pr => cfg%ocean%cavity_dyn%draft_y1
      call g%add(nml_real("draft_y1", pr, &
                          "Northern edge of the shelf box (+/-1e30 => no limit)", &
                          units="m"))
      ps => cfg%ocean%cavity_dyn%draft_file
      call g%add(nml_string("draft_file", ps, &
                            "draft_config='file': NetCDF path (variable must be "// &
                            "(x,y,t) Fortran order, on the model grid; record 1 read)"))
      ps => cfg%ocean%cavity_dyn%draft_var
      call g%add(nml_string("draft_var", ps, &
                            "draft_config='file': 2-D variable name (ISOMIP+ ships "// &
                            "'iceDraft')"))
      ps => cfg%ocean%cavity_dyn%draft_sign
      call g%add(nml_enum("draft_sign", ps, &
                          "draft_config='file': sign convention of the file values "// &
                          "(ISOMIP+ iceDraft is an ELEVATION)", &
                          allowed=[character(len=14) :: "depth", "positive_down", &
                                   "elevation", "positive_up"]))
      pr => cfg%ocean%cavity_dyn%h_min_cavity
      call g%add(nml_real("h_min_cavity", pr, &
                          "Grounding cutoff: b - z_draft below this is LAND "// &
                          "(never a thin film under grounded ice)", units="m"))
      pr => cfg%ocean%cavity_dyn%grounded_max_frac
      call g%add(nml_real("grounded_max_frac", pr, &
                          "Fail loud if more than this fraction of the "// &
                          "interior columns ground"))
      pr => cfg%ocean%cavity_dyn%rho_ice
      call g%add(nml_real("rho_ice", pr, &
                          "Ice density, consulted only by "// &
                          "draft_source='thickness'", units="kg/m^3"))
      pl => cfg%ocean%cavity_dyn%trim_ic_for_p_surf
      call g%add(nml_logical("trim_ic_for_p_surf", pl, &
                             "Trim the initial column top so the displaced "// &
                             "water's weight equals the ice load (MOM6 "// &
                             "TRIM_IC_FOR_P_SURF; linear EOS + zinit "// &
                             "source='linear' only)"))

      call schema%add_group(g)
   end subroutine register_ocean_cavity_dyn

   module subroutine register_ocean_cavity_melt(cfg, schema)
      !! `[ocean.cavity_melt]` (ice-shelf basal-melt thermodynamics: the three-equation
      !! interface, its exchange law and the far-field sampling depth). The `exchange_law` and
      !! `ice_conduction` enums MIRROR `parse_cavity_exchange_law` / `parse_cavity_ice_mode` in
      !! `rdb_ocean_cavity_melt`; the lists move together, and `validate_config` re-checks them
      !! so a RESERVED law is refused by name rather than falling through the kernel's dispatch.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_cavity_melt"
      g%doc = "Ice-shelf basal-melt thermodynamics: the three-equation "// &
              "interface, its exchange law, and the far-field sampling depth."

      pl => cfg%ocean%cavity_melt%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (requires [ocean.cavity_dyn], "// &
                             "tfreeze_set='isomip' unless "// &
                             "ts_convention='cons_abs', and the surface-flux "// &
                             "component set)"))
      ps => cfg%ocean%cavity_melt%exchange_law
      call g%add(nml_enum("exchange_law", ps, &
                          "Turbulent exchange law; laws other than "// &
                          "const_gamma/hj99/yung25 are RESERVED and refused "// &
                          "at configure", &
                          allowed=[character(len=12) :: "const_gamma", "hj99", &
                                   "yung25", "jenkins91", "rosevear22", "vt19", &
                                   "mk18", "burchard22", "jenkins21"]))
      pr => cfg%ocean%cavity_melt%gamma_t
      call g%add(nml_real("gamma_t", pr, &
                          "Dimensionless heat-transfer coefficient Gamma_T "// &
                          "(ISOMIP+ starting guess; tune per coordinate)", &
                          min=0.0_wp))
      pr => cfg%ocean%cavity_melt%gamma_s
      call g%add(nml_real("gamma_s", pr, &
                          "Dimensionless salt-transfer coefficient Gamma_S "// &
                          "(negative = unset = gamma_t/35)"))
      pr => cfg%ocean%cavity_melt%cdrag_top
      call g%add(nml_real("cdrag_top", pr, &
                          "Top drag coefficient for the MELT friction velocity "// &
                          "(no momentum drag yet - that is Phase 4)", &
                          min=0.0_wp))
      pr => cfg%ocean%cavity_melt%u_tide
      call g%add(nml_real("u_tide", pr, &
                          "RMS tidal velocity in the melt u* only, never the drag", &
                          units="m/s", min=0.0_wp))
      pr => cfg%ocean%cavity_melt%ustar_min
      call g%add(nml_real("ustar_min", pr, &
                          "Friction-velocity floor (Yung et al. 2025 eq. 14)", &
                          units="m/s", min=0.0_wp))
      ps => cfg%ocean%cavity_melt%ice_conduction
      call g%add(nml_enum("ice_conduction", ps, &
                          "Ice-side conduction; 'diffusive' is RESERVED and "// &
                          "refused (it changes the melt/freeze branch logic)", &
                          allowed=[character(len=10) :: "insulating", "adv_diff", &
                                   "diffusive"]))
      pr => cfg%ocean%cavity_melt%t_ice
      call g%add(nml_real("t_ice", pr, &
                          "Ice interior temperature; read by ice_conduction="// &
                          "'adv_diff' only", units="degC"))
      pr => cfg%ocean%cavity_melt%s_ice
      call g%add(nml_real("s_ice", pr, &
                          "Ice salinity, in the model convention (SA under "// &
                          "ts_convention='cons_abs'); must stay strictly below the "// &
                          "far-field salinity", units="g/kg", min=0.0_wp))
      pr => cfg%ocean%cavity_melt%far_field_depth
      call g%add(nml_real("far_field_depth", pr, &
                          "Thickness below the ice base the far-field T/S/u are "// &
                          "averaged over (METRES, not layers)", units="m", &
                          min=0.0_wp))
      ps => cfg%ocean%cavity_melt%freshwater
      call g%add(nml_enum("freshwater", ps, &
                          "Meltwater delivery: 'virtual' (default, fixed "// &
                          "column mass) or 'mass' (real Boussinesq volume on "// &
                          "the top layer)", &
                          allowed=[character(len=8) :: "virtual", "mass"]))
      ps => cfg%ocean%cavity_melt%volume_compensation
      call g%add(nml_enum("volume_compensation", ps, &
                          "Sea-level compensation for freshwater='mass': "// &
                          "'none' (default) or 'uniform_open_ocean' (remove the "// &
                          "melt volume again over uncovered wet cells)", &
                          allowed=[character(len=20) :: "none", "uniform_open_ocean"]))

      call schema%add_group(g)
   end subroutine register_ocean_cavity_melt

   module subroutine register_ocean_forcing(cfg, schema)
      !! `[ocean.forcing]`: surface-flux component-set gate and the treatment of the fresh-water
      !! fluxes. Components are filled by fillers, not by scalar input knobs.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_forcing"
      g%doc = "Surface-flux component-set gate (PR-12): allocate the "// &
              "q_sw/evap/heat_content_*/... set and derive Q_heat/Q_salt "// &
              "from it every thermo step."
      pl => cfg%ocean%forcing%enable_components
      call g%add(nml_logical("enable_components", pl, &
                             "Allocate the surface-flux component set and run "// &
                             "the assembler (default off => byte-identical)"))
      ps => cfg%ocean%forcing%freshwater
      call g%add(nml_enum("freshwater", ps, &
                          "Surface fresh-water mass fluxes (lprec/fprec/evap/"// &
                          "lrunoff/frunoff): 'none' (default, enthalpy only), "// &
                          "'virtual' (virtual salt flux -S_surf*F, fixed column "// &
                          "mass; needs enable_components) or 'mass' (real "// &
                          "volume with the evaporation pass-down; open-ocean "// &
                          "fluxes, needs enable_components)", &
                          allowed=[character(len=8) :: "none", "virtual", "mass"]))
      pr => cfg%ocean%forcing%fw_evap_cfl_limit
      call g%add(nml_real("fw_evap_cfl_limit", pr, &
                          "freshwater='mass': largest fraction of a live layer "// &
                          "one evaporative withdrawal may take, range (0,1) "// &
                          "(OM3/MOM6 EVAP_CFL_LIMIT); the unmet remainder is "// &
                          "passed down the column"))
      ps => cfg%ocean%forcing%runoff_under_shelf
      call g%add(nml_enum("runoff_under_shelf", ps, &
                          "Runoff (lrunoff/frunoff) on a cell covered by an ice shelf: "// &
                          "the water enters under the shelf in full, 'conserve' "// &
                          "(default) with the cooling from melting frunoff, 'mom6' "// &
                          "without it (as MOM6); no effect without [ocean.cavity_dyn]", &
                          allowed=[character(len=8) :: "conserve", "mom6"]))
      call schema%add_group(g)
   end subroutine register_ocean_forcing

   module subroutine register_ocean_ice(cfg, schema)
      !! `[ocean.ice]`: sea-ice model switch + category/layer counts (SIS2 port) + the v1
      !! restoring atmospheric-forcing scalars. Default off ⇒ byte-identical.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      integer, pointer :: pi
      real(wp), pointer :: pr
      real(wp), pointer :: pra(:)
      character(len=:), pointer :: ps

      g%name = "ocean_ice"
      g%doc = "Sea-ice model (SIS2 port) master switch + category/layer counts."
      pl => cfg%ocean%ice%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch for the sea-ice slot (default off => byte-identical)"))
      pi => cfg%ocean%ice%ncat
      call g%add(nml_int("ncat", pi, &
                         "Number of ice thickness categories (cat 0 = open water)", min=1))
      pra => cfg%ocean%ice%hlim
      call g%add(nml_real_array("hlim", pra, &
                                "ITD category lower thickness edges; unset => SIS2 default table", &
                                units="m"))
      pi => cfg%ocean%ice%nk_ice
      call g%add(nml_int("nk_ice", pi, &
                         "Vertical ice layers per category (2 = Winton two-layer)", min=1))
      pr => cfg%ocean%ice%air_temp
      call g%add(nml_real("air_temp", pr, &
                          "Prescribed slab-atmosphere air temperature for the v1 restoring filler", &
                          units="degC"))
      pr => cfg%ocean%ice%restore_lambda
      call g%add(nml_real("restore_lambda", pr, &
                          "Surface-flux restoring coefficient dSF/dT (0 = passive column)", &
                          units="W/m^2/K", min=0.0_wp))
      pr => cfg%ocean%ice%sw_down
      call g%add(nml_real("sw_down", pr, &
                          "Downwelling shortwave into the ice top for the v1 filler", &
                          units="W/m^2", min=0.0_wp))
      pr => cfg%ocean%ice%snowfall
      call g%add(nml_real("snowfall", pr, &
                          "Uniform frozen-precipitation rate onto the ice top for the v1 filler", &
                          units="kg/m^2/s", min=0.0_wp))
      pl => cfg%ocean%ice%snow_ice
      call g%add(nml_logical("snow_ice", pl, &
                             "Enable Archimedes snow-ice flooding conversion "// &
                             "(SIS2 SN2IC; default off => byte-identical)"))
      pl => cfg%ocean%ice%frazil_column
      call g%add(nml_logical("frazil_column", pl, &
                             "Full-column frazil sweep with rising carry instead of the "// &
                             "surface-only clamp (OM3 FRAZIL; default off => byte-identical)"))
      pl => cfg%ocean%ice%pressure_dependent_frazil
      call g%add(nml_logical("pressure_dependent_frazil", pl, &
                             "Freezing point at layer-centre hydrostatic pressure "// &
                             "(OM3 PRESSURE_DEPENDENT_FRAZIL; needs frazil_column)"))
      pl => cfg%ocean%ice%reclaim_frazil
      call g%add(nml_logical("reclaim_frazil", pl, &
                             "Spend the standing frazil bank on a warm surface layer "// &
                             "(OM3 RECLAIM_FRAZIL; default true, used only with frazil_column)"))
      pl => cfg%ocean%ice%ledger
      call g%add(nml_logical("ledger", pl, &
                             "scheme='cice': run the named-term ice conservation ledger every step and "// &
                             "print its residual line at the console cadence (default off => bit-identical)"))
      pr => cfg%ocean%ice%hfreeze
      call g%add(nml_real("hfreeze", pr, &
                          "Depth cap of the melt-potential (frzmlt) integral, capped by the "// &
                          "boundary-layer depth where KPP/EPBL provide one; -1 = off "// &
                          "(OM3 HFREEZE = 10)", units="m"))
      pl => cfg%ocean%ice%bound_salinity
      call g%add(nml_logical("bound_salinity", pl, &
                             "Floor top-layer salinity at min_salinity after the ice salt "// &
                             "exchange (OM3 BOUND_SALINITY; non-conservative; default off)"))
      pr => cfg%ocean%ice%min_salinity
      call g%add(nml_real("min_salinity", pr, &
                          "Salinity floor for bound_salinity (OM3 MIN_SALINITY)", &
                          units="g/kg", min=0.0_wp))
      pl => cfg%ocean%ice%transport
      call g%add(nml_logical("transport", pl, &
                             "Enable horizontal category ice/snow transport "// &
                             "(default off => byte-identical)"))
      pi => cfg%ocean%ice%adv_substeps
      call g%add(nml_int("adv_substeps", pi, &
                         "Advective sub-iterations per transport call (SIS2 NSTEPS_ADV)", min=1))
      pr => cfg%ocean%ice%roll_factor
      call g%add(nml_real("roll_factor", pr, &
                          "Thin-ice rolling floor factor (SIS2 SEA_ICE_ROLL_FACTOR); 0 disables rolling", &
                          min=0.0_wp))
      pl => cfg%ocean%ice%dynamics
      call g%add(nml_logical("dynamics", pl, &
                             "Enable C-grid EVP ice dynamics (default off => byte-identical)"))
      pl => cfg%ocean%ice%a_face_stress
      call g%add(nml_logical("a_face_stress", pl, &
                             "Weight EVP wind stress + ice-ocean drag by face ice "// &
                             "concentration (closes the ice-ocean momentum exchange "// &
                             "at fixed concentration; default off => byte-identical)"))
      pr => cfg%ocean%ice%p0
      call g%add(nml_real("p0", pr, &
                          "Ice-strength pressure constant (SIS2 ICE_STRENGTH_PSTAR); read by "// &
                          "dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Pstar of [ocean.ice_ridge])", &
                          units="Pa", min=0.0_wp))
      pr => cfg%ocean%ice%c0
      call g%add(nml_real("c0", pr, &
                          "Ice-strength exponent constant (SIS2 ICE_STRENGTH_CSTAR); read by "// &
                          "dyn_scheme=sis2_c only (dyn_scheme=cice_c reads Cstar of [ocean.ice_ridge])", &
                          min=0.0_wp))
      pr => cfg%ocean%ice%ec
      call g%add(nml_real("ec", pr, &
                          "Yield-curve axis ratio (SIS2 ICE_YIELD_ELLIPTICITY); 0 = cavitating fluid", &
                          min=0.0_wp))
      pr => cfg%ocean%ice%cdw
      call g%add(nml_real("cdw", pr, &
                          "Ice-ocean drag coefficient (SIS2 ICE_CDRAG_WATER)", min=0.0_wp))
      pr => cfg%ocean%ice%rho_ocean
      call g%add(nml_real("rho_ocean", pr, &
                          "Ice-drag reference density (SIS2 RHO_OCEAN)", &
                          units="kg/m^3", min=0.0_wp))
      pi => cfg%ocean%ice%evp_sub_steps
      call g%add(nml_int("evp_sub_steps", pi, &
                         "EVP subcycles per slow step (SIS2 NSTEPS_DYN)", min=1))
      pr => cfg%ocean%ice%del_sh_min_scale
      call g%add(nml_real("del_sh_min_scale", pr, &
                          "Viscosity-floor scale (SIS2 ICE_DEL_SH_MIN_SCALE)", min=0.0_wp))
      pr => cfg%ocean%ice%tdamp
      call g%add(nml_real("tdamp", pr, &
                          "Elastic damping timescale rule (SIS2 ICE_TDAMP_ELASTIC): "// &
                          ">0 seconds, ==0 auto (0.2*dt_slow), <0 fraction of dt_slow"))
      pr => cfg%ocean%ice%cfl_trunc
      call g%add(nml_real("cfl_trunc", pr, &
                          "Transport-CFL ceiling on the final ice velocity "// &
                          "(SIS2 CFL_TRUNCATE, default 0.5 there); 0 disables", min=0.0_wp))
      pl => cfg%ocean%ice%cfl_trunc_dyn_its
      call g%add(nml_logical("cfl_trunc_dyn_its", pl, &
                             "Also clip the ice velocity every EVP subcycle "// &
                             "(SIS2 CFL_TRUNC_DYN_ITS)"))
      pl => cfg%ocean%ice%project_ci
      call g%add(nml_logical("project_ci", pl, &
                             "Project ice concentration forward within the EVP "// &
                             "subcycle loop and recompute the ice strength "// &
                             "(SIS2 PROJECT_ICE_CONCENTRATION)"))
      ! ---- CICE6/Icepack port: structure keys (inert under scheme="sis2") ----
      ps => cfg%ocean%ice%scheme
      call g%add(nml_enum("scheme", ps, &
                          "Ice model: 'sis2' (default) or 'cice' (CICE6/Icepack "// &
                          "port; see docs/CAPABILITIES_AND_LIMITATIONS.md)", &
                          allowed=[character(len=8) :: "sis2", "cice"]))
      pi => cfg%ocean%ice%nilyr
      call g%add(nml_int("nilyr", pi, &
                         "scheme='cice': ice layers per category (upstream 7; OM3 4)", &
                         min=1))
      pi => cfg%ocean%ice%nslyr
      call g%add(nml_int("nslyr", pi, &
                         "scheme='cice': snow layers per category (only 1 supported)", &
                         min=1))
      pi => cfg%ocean%ice%kcatbound
      call g%add(nml_int("kcatbound", pi, &
                         "scheme='cice': category-bound formula 0..3 (upstream 1; OM3 0)"))
      ps => cfg%ocean%ice%constants_set
      call g%add(nml_enum("constants_set", ps, &
                          "scheme='cice': physical-constants table: 'icepack' "// &
                          "(upstream) or 'cesm' (CESM-coupled override set)", &
                          allowed=[character(len=8) :: "icepack", "cesm"]))
      pr => cfg%ocean%ice%dt_ice
      call g%add(nml_real("dt_ice", pr, &
                          "scheme='cice': ice time step; <= 0 is the outer ocean step, "// &
                          "a positive value must equal [time] dt_fixed (refused otherwise)", &
                          units="s"))
      call schema%add_group(g)
   end subroutine register_ocean_ice

   module subroutine register_ocean_ice_cice(cfg, schema)
      !! `[ocean.ice_thermo]`, `[ocean.ice_sw]`, `[ocean.ice_ridge]`, `[ocean.ice_atm]` and
      !! `[ocean.ice_dyn]` (EVP + transport keys): the CICE-port thermodynamics / ITD / albedo
      !! knobs. Defaults are the upstream CICE code defaults. Spellings of options the port does
      !! not carry are accepted by the parser and refused by `validate_config` (so the message
      !! names the option and the reason).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g, gs, gr, ga, gd
      logical, pointer :: pl
      integer, pointer :: pi
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_ice_thermo"
      g%doc = "CICE-port ice thermodynamics and thickness-distribution knobs "// &
              "(scheme='cice'; upstream CICE defaults)."
      pi => cfg%ocean%ice_thermo%ktherm
      call g%add(nml_int("ktherm", pi, "Thermodynamics: 1 = Bitz-Lipscomb 1999 "// &
                         "(2 = mushy is refused)"))
      ps => cfg%ocean%ice_thermo%conduct
      call g%add(nml_enum("conduct", ps, "Ice conductivity: bubbly (Pringle 2007) or MU71", &
                          allowed=[character(len=8) :: "bubbly", "MU71"]))
      ps => cfg%ocean%ice_thermo%tfrz_option
      call g%add(nml_enum("tfrz_option", ps, "Ice-side sea freezing point (default "// &
                          "linear_salt is OM3's value, NOT upstream's mushy; mushy is refused)", &
                          allowed=[character(len=16) :: "linear_salt", "constant", &
                                   "minus1p8", "mushy"]))
      pr => cfg%ocean%ice_thermo%ice_ref_salinity
      call g%add(nml_real("ice_ref_salinity", pr, "Salt-flux reference salinity "// &
                          "(OM3 5.0)", units="ppt", min=0.0_wp))
      ps => cfg%ocean%ice_thermo%saltflux_option
      call g%add(nml_enum("saltflux_option", ps, "Salt flux: constant "// &
                          "(prognostic is refused)", &
                          allowed=[character(len=16) :: "constant", "prognostic"]))
      ps => cfg%ocean%ice_thermo%congel_freeze
      call g%add(nml_enum("congel_freeze", ps, "Congelation freezing: two-step (one-step is mushy-only and refused)", &
                          allowed=[character(len=16) :: "two-step", "one-step"]))
      ps => cfg%ocean%ice_thermo%cpl_frazil
      call g%add(nml_enum("cpl_frazil", ps, "Frazil coupling "// &
                          "(only fresh_ice_correction is supported)", &
                          allowed=[character(len=24) :: "fresh_ice_correction", &
                                   "internal", "external"]))
      pl => cfg%ocean%ice_thermo%update_ocn_f
      call g%add(nml_logical("update_ocn_f", pl, "Frazil fresh water/salt fluxes "// &
                             "to the ocean (OM3 true)"))
      pr => cfg%ocean%ice_thermo%hfrazilmin
      call g%add(nml_real("hfrazilmin", pr, "Minimum new-frazil thickness", &
                          units="m", min=0.0_wp))
      pr => cfg%ocean%ice_thermo%hi_min
      call g%add(nml_real("hi_min", pr, "Minimum ice thickness for thermodynamics", &
                          units="m", min=0.0_wp))
      pr => cfg%ocean%ice_thermo%ustar_min
      call g%add(nml_real("ustar_min", pr, "Friction-velocity floor (OM3 5e-4)", &
                          units="m/s", min=0.0_wp))
      ps => cfg%ocean%ice_thermo%fbot_xfer_type
      call g%add(nml_enum("fbot_xfer_type", ps, "Basal heat-transfer coefficient: "// &
                          "constant (Cdn_ocn is refused)", &
                          allowed=[character(len=8) :: "constant", "Cdn_ocn"]))
      pr => cfg%ocean%ice_thermo%floediam
      call g%add(nml_real("floediam", pr, "Floe diameter for lateral melt "// &
                          "(Steele 1992); must be > 0", &
                          units="m", min=0.0_wp))
      pr => cfg%ocean%ice_thermo%floeshape
      call g%add(nml_real("floeshape", pr, "Floe shape factor for lateral melt "// &
                          "(Steele 1992); must be > 0"))
      pr => cfg%ocean%ice_thermo%ksno
      call g%add(nml_real("ksno", pr, "Snow thermal conductivity", &
                          units="W/m/K", min=0.0_wp))
      pr => cfg%ocean%ice_thermo%emissivity
      call g%add(nml_real("emissivity", pr, "Surface emissivity (OM3 0.95)", &
                          min=0.0_wp, max=1.0_wp))
      pi => cfg%ocean%ice_thermo%kitd
      call g%add(nml_int("kitd", pi, "ITD conversion: 1 = linear remap "// &
                         "(0 = delta function is refused)"))
      pl => cfg%ocean%ice_thermo%calc_tsfc
      call g%add(nml_logical("calc_Tsfc", pl, "Solve for the surface temperature "// &
                             "(false is refused)"))
      pl => cfg%ocean%ice_thermo%semi_implicit_tsfc
      call g%add(nml_logical("semi_implicit_Tsfc", pl, "Semi-implicit surface "// &
                             "temperature coupling (true is refused)"))
      call schema%add_group(g)

      gs%name = "ocean_ice_sw"
      gs%doc = "CICE-port ice shortwave knobs of the CCSM3 scheme (Briegleb et al. "// &
               "2004; scheme='cice'; upstream CICE defaults)."
      ps => cfg%ocean%ice_sw%shortwave
      call gs%add(nml_enum("shortwave", ps, "Shortwave scheme: ccsm3 (Briegleb et al. "// &
                           "2004); the delta-Eddington options are refused (not ported)", &
                           allowed=[character(len=16) :: "ccsm3", "dEdd", "dEdd_snicar_ad"]))
      ps => cfg%ocean%ice_sw%albedo_type
      call gs%add(nml_enum("albedo_type", ps, "Albedo parameterisation: ccsm3 "// &
                           "(Briegleb et al. 2004); constant is refused (not ported)", &
                           allowed=[character(len=16) :: "ccsm3", "constant"]))
      pr => cfg%ocean%ice_sw%albicev
      call gs%add(nml_real("albicev", pr, "Visible albedo of cold thick bare ice, "// &
                           "in [0, 1] (OM3 0.86)"))
      pr => cfg%ocean%ice_sw%albicei
      call gs%add(nml_real("albicei", pr, "Near-infrared albedo of cold thick bare "// &
                           "ice, in [0, 1] (OM3 0.44)"))
      pr => cfg%ocean%ice_sw%albsnowv
      call gs%add(nml_real("albsnowv", pr, "Visible albedo of cold snow, in [0, 1]"))
      pr => cfg%ocean%ice_sw%albsnowi
      call gs%add(nml_real("albsnowi", pr, "Near-infrared albedo of cold snow, in [0, 1]"))
      pr => cfg%ocean%ice_sw%ahmax
      call gs%add(nml_real("ahmax", pr, "Thickness above which the ice albedo is "// &
                           "constant (OM3 0.1); must be > 0", units="m"))
      pr => cfg%ocean%ice_sw%snowpatch
      call gs%add(nml_real("snowpatch", pr, "Snow-cover patchiness length; negative "// &
                           "follows constants_set (0.02 icepack, 0.005 cesm)", &
                           units="m"))
      pl => cfg%ocean%ice_sw%sw_redist
      call gs%add(nml_logical("sw_redist", pl, "Move shortwave absorbed in a "// &
                              "near-melting layer to the surface (OM3 true)"))
      pr => cfg%ocean%ice_sw%sw_frac
      call gs%add(nml_real("sw_frac", pr, "Fraction of the internal shortwave "// &
                           "sw_redist moves to the surface; must be in (0, 1]"))
      pr => cfg%ocean%ice_sw%sw_dtemp
      call gs%add(nml_real("sw_dtemp", pr, "sw_redist temperature offset from "// &
                           "melting; must be >= 0", units="K"))
      pr => cfg%ocean%ice_sw%sw_vis_frac
      call gs%add(nml_real("sw_vis_frac", pr, "Visible fraction of the broadband "// &
                           "downwelling shortwave in a forced run (near-IR is the "// &
                           "complement); must be in [0, 1]"))
      call schema%add_group(gs)

      gr%name = "ocean_ice_ridge"
      gr%doc = "CICE-port ridging and ice-strength knobs (scheme='cice'; upstream "// &
               "CICE defaults, which OM3 also uses)."
      pi => cfg%ocean%ice_ridge%kstrength
      call gr%add(nml_int("kstrength", pi, "Ice strength: 1 = Rothrock (1975), "// &
                          "0 = Hibler (1979); other values are refused"))
      pi => cfg%ocean%ice_ridge%krdg_partic
      call gr%add(nml_int("krdg_partic", pi, "Ridge participation: 1 = Lipscomb et "// &
                          "al. (2007), 0 = Thorndike et al. (1975); other values are refused"))
      pi => cfg%ocean%ice_ridge%krdg_redist
      call gr%add(nml_int("krdg_redist", pi, "Ridge redistribution: 1 = exponential "// &
                          "(Lipscomb et al. 2007), 0 = Hibler (1980); other values are refused"))
      pr => cfg%ocean%ice_ridge%mu_rdg
      call gr%add(nml_real("mu_rdg", pr, "E-folding scale of ridged ice for "// &
                           "krdg_redist=1 (Lipscomb et al. 2007); must be > 0", &
                           units="m^0.5"))
      pr => cfg%ocean%ice_ridge%cf
      call gr%add(nml_real("Cf", pr, "Ratio of ridging work to potential-energy "// &
                           "change (Flato and Hibler 1995); must be > 0"))
      pr => cfg%ocean%ice_ridge%pstar
      call gr%add(nml_real("Pstar", pr, "Hibler (1979) strength constant, "// &
                           "kstrength=0; must be > 0.  Read by [ocean.ice_dyn] "// &
                           "dyn_scheme=cice_c (the sis2_c core reads p0 of [ocean.ice])", &
                           units="N/m"))
      pr => cfg%ocean%ice_ridge%cstar
      call gr%add(nml_real("Cstar", pr, "Hibler (1979) concentration constant, "// &
                           "kstrength=0; must be > 0.  Read by [ocean.ice_dyn] "// &
                           "dyn_scheme=cice_c (the sis2_c core reads c0 of [ocean.ice])"))
      call schema%add_group(gr)

      ga%name = "ocean_ice_atm"
      ga%doc = "CICE-port atmosphere-ice boundary-layer knobs (scheme='cice'; "// &
               "upstream CICE defaults)."
      pl => cfg%ocean%ice_atm%highfreq
      call ga%add(nml_logical("highfreq", pl, "Relative-wind (ice-velocity) stress with "// &
                              "a 0.5 m/s floor (OM3 true)"))
      pi => cfg%ocean%ice_atm%natmiter
      call ga%add(nml_int("natmiter", pi, "Monin-Obukhov iterations (Jordan et al. "// &
                          "1999); must be >= 0"))
      pr => cfg%ocean%ice_atm%atmiter_conv
      call ga%add(nml_real("atmiter_conv", pr, "Relative change in ustar that stops "// &
                           "the iteration; must be >= 0"))
      pr => cfg%ocean%ice_atm%iceruf
      call ga%add(nml_real("iceruf", pr, "Ice surface roughness for the neutral "// &
                           "drag; must be > 0 and below zref = 10 m (checked at configure); "// &
                           "the forcing reference heights must also exceed it "// &
                           "(checked at run time by the forcing input PR, not at configure)", &
                           units="m"))
      ps => cfg%ocean%ice_atm%atmbndy
      call ga%add(nml_enum("atmbndy", ps, "Boundary-layer form: similarity "// &
                           "(constant and mixed are refused)", &
                           allowed=[character(len=16) :: "similarity", "constant", &
                                    "mixed"]))
      pl => cfg%ocean%ice_atm%formdrag
      call ga%add(nml_logical("formdrag", pl, "Form drag (true is refused)"))
      pl => cfg%ocean%ice_atm%calc_strair
      call ga%add(nml_logical("calc_strair", pl, "Compute the wind stress in the "// &
                              "ice model (false is refused)"))
      pr => cfg%ocean%ice_atm%uni_tas
      call ga%add(nml_real("uni_tas", pr, "Uniform-atmosphere air temperature, used when "// &
                           "[ocean.atm_forcing] enable is off", units="K", min=1.0_wp))
      pr => cfg%ocean%ice_atm%uni_uas
      call ga%add(nml_real("uni_uas", pr, "Uniform-atmosphere eastward wind (earth-relative)", &
                           units="m/s"))
      pr => cfg%ocean%ice_atm%uni_vas
      call ga%add(nml_real("uni_vas", pr, "Uniform-atmosphere northward wind", units="m/s"))
      pr => cfg%ocean%ice_atm%uni_psl
      call ga%add(nml_real("uni_psl", pr, "Uniform-atmosphere sea-level pressure; must be > 0", &
                           units="Pa", min=1.0_wp))
      pr => cfg%ocean%ice_atm%uni_huss
      call ga%add(nml_real("uni_huss", pr, "Uniform-atmosphere specific humidity", &
                           units="kg/kg", min=0.0_wp))
      pr => cfg%ocean%ice_atm%uni_rlds
      call ga%add(nml_real("uni_rlds", pr, "Uniform-atmosphere downward longwave", &
                           units="W/m2", min=0.0_wp))
      call schema%add_group(ga)

      gd%name = "ocean_ice_dyn"
      gd%doc = "CICE-port ice dynamics and transport knobs (upstream CICE code defaults; "// &
               "the EVP keys act under dyn_scheme='cice_c' (the C-grid EVP core on the "// &
               "SIS2-derived ice state); illegal EVP values are collected by the "// &
               "configure-time check, not rejected by the parser)."
      ps => cfg%ocean%ice_dyn%dyn_scheme
      call gd%add(nml_enum("dyn_scheme", ps, "Ice dynamics core: sis2_c = the SIS2 C-grid EVP "// &
                           "(default, unchanged), cice_c = the CICE6 C-grid EVP (Lemieux et al. "// &
                           "2024) coupled to the ocean through the sea-surface tilt and the "// &
                           "ocean surface current; needs [ocean.ice] enable and dynamics, "// &
                           "nghost >= 3; runs on any rank count, a tripolar north fold included (px > 1 too)", &
                           allowed=[character(len=8) :: "sis2_c", "cice_c"]))
      pi => cfg%ocean%ice_dyn%ndte
      call gd%add(nml_int("ndte", pi, "Elastic subcycles per dynamics step; must be >= 1"))
      pr => cfg%ocean%ice_dyn%elasticdamp
      call gd%add(nml_real("elasticDamp", pr, "Damping parameter E of the classic EVP "// &
                           "(Hunke 2001, arlx = 2 E ndte); must be > 0"))
      pl => cfg%ocean%ice_dyn%revised_evp
      call gd%add(nml_logical("revised_evp", pl, "Revised EVP (Bouillon et al. 2013): "// &
                              "arlx and brlx apply"))
      pr => cfg%ocean%ice_dyn%arlx
      call gd%add(nml_real("arlx", pr, "Revised EVP stress relaxation parameter alpha; "// &
                           "must be > 0 when revised_evp"))
      pr => cfg%ocean%ice_dyn%brlx
      call gd%add(nml_real("brlx", pr, "Revised EVP momentum relaxation parameter beta; "// &
                           "must be > 0 when revised_evp"))
      pr => cfg%ocean%ice_dyn%e_yieldcurve
      call gd%add(nml_real("e_yieldcurve", pr, "Aspect ratio of the elliptical yield "// &
                           "curve; must be > 0"))
      pr => cfg%ocean%ice_dyn%e_plasticpot
      call gd%add(nml_real("e_plasticpot", pr, "Aspect ratio of the elliptical plastic "// &
                           "potential; must be > 0"))
      pr => cfg%ocean%ice_dyn%ktens
      call gd%add(nml_real("Ktens", pr, "Tensile strength fraction, T = Ktens P (Konig "// &
                           "Beatty and Holland 2010); must be in [0, 1)"))
      pr => cfg%ocean%ice_dyn%deltaminevp
      call gd%add(nml_real("deltaminEVP", pr, "Minimum Delta of the viscosities (Hunke "// &
                           "2001); must be > 0", &
                           units="1/s"))
      ps => cfg%ocean%ice_dyn%capping_method
      call gd%add(nml_string("capping_method", ps, "Viscosity capping: max (Hibler 1979) "// &
                             "or sum (Kreyscher et al. 2000); other values are refused"))
      pr => cfg%ocean%ice_dyn%dyn_area_min
      call gd%add(nml_real("dyn_area_min", pr, "Minimum concentration for the dynamics; "// &
                           "must be >= 0"))
      pr => cfg%ocean%ice_dyn%dyn_mass_min
      call gd%add(nml_real("dyn_mass_min", pr, "Minimum mass for the dynamics; must be >= 0", &
                           units="kg/m^2"))
      pr => cfg%ocean%ice_dyn%rheo_area_min
      call gd%add(nml_real("rheo_area_min", pr, "Concentration below which the internal "// &
                           "stress is dropped (free_drift_approx); must be >= 0"))
      pl => cfg%ocean%ice_dyn%free_drift_approx
      call gd%add(nml_logical("free_drift_approx", pl, "Drop the internal stress below "// &
                              "rheo_area_min"))
      ps => cfg%ocean%ice_dyn%visc_method
      call gd%add(nml_string("visc_method", ps, "Corner shear viscosity: avg_zeta (mean of "// &
                             "the T viscosities) or avg_strength (rebuilt from the mean "// &
                             "strength); other values are refused"))
      pr => cfg%ocean%ice_dyn%cdn_ocn
      call gd%add(nml_real("cdn_ocn", pr, "Ice-ocean drag coefficient (upstream dragio); "// &
                           "must be >= 0"))
      pr => cfg%ocean%ice_dyn%vel_cap
      call gd%add(nml_real("vel_cap", pr, "Face speed above which the velocity guard "// &
                           "raises ICE_ERR_DYN_VEL (never clamps); must be > 0", &
                           units="m/s"))
      pl => cfg%ocean%ice_dyn%implicit_ocean_drag
      call gd%add(nml_logical("implicit_ocean_drag", pl, "Fold the ice-ocean drag into the surface "// &
                              "row of the ocean's implicit vertical friction (lambda from the EVP's "// &
                              "last iterate) instead of an explicit one-step-lagged stress; "// &
                              "inert without the C-grid ice dynamics"))
      ps => cfg%ocean%ice_dyn%tilt_ssh
      call gd%add(nml_enum("tilt_ssh", ps, "Sea-surface height the ice tilt reads: bt_mean = time "// &
                           "mean of the step's final barotropic solve (default), snapshot = "// &
                           "end-of-step height; inert without the C-grid ice dynamics", &
                           allowed=[character(len=8) :: "snapshot", "bt_mean"]))
      ps => cfg%ocean%ice_dyn%advection
      call gd%add(nml_enum("advection", ps, "Horizontal transport: remap = incremental "// &
                           "remapping (Lipscomb and Hunke 2004; upstream default), "// &
                           "upwind = first-order upwind", &
                           allowed=[character(len=8) :: "remap", "upwind"]))
      pl => cfg%ocean%ice_dyn%transport_check
      call gd%add(nml_logical("transport_check", pl, "Run the transport checks "// &
                              "(non-finite entry, negative area, CFL, conservation of "// &
                              "area and tracers, monotonicity)"))
      pi => cfg%ocean%ice_dyn%transport_buffer_mib
      call gd%add(nml_int("transport_buffer_mib", pi, "advection='remap': memory budget [MiB] of the "// &
                          "flux and reconstruction buffers of one category batch (bigger = fewer "// &
                          "launches); at least one category index per batch whatever the budget; "// &
                          "must be >= 1"))
      pi => cfg%ocean%ice_dyn%ndtd
      call gd%add(nml_int("ndtd", pi, "Dynamics substeps per ice step; only 1 is "// &
                          "supported (refused otherwise)"))
      call schema%add_group(gd)
   end subroutine register_ocean_ice_cice

   module subroutine register_ocean_ice_fast(cfg, schema)
      !! `[ocean.ice_fast]` (landfast ice): the stop mask of grounded icebergs. Ranges are checked by
      !! `ice_config_check`, which names the reason.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps
      integer, pointer :: pi

      g%name = "ocean_ice_fast"
      g%doc = "Landfast ice: ice stopped on chosen cells inside the C-grid EVP (scheme='cice' only)."
      pl => cfg%ocean%ice_fast%enable
      call g%add(nml_logical("enable", pl, "Master switch: stop the ice on the four faces of every "// &
                             "flagged cell (the ice stays, the ocean stays open)"))
      ps => cfg%ocean%ice_fast%berg_file
      call g%add(nml_string("berg_file", ps, "Model-grid NetCDF file of the grounded-iceberg field "// &
                            "(tools/ice_bergs_to_model.py)"))
      ps => cfg%ocean%ice_fast%berg_var
      call g%add(nml_string("berg_var", ps, "Variable of berg_file: summed iceberg width per unit cell "// &
                            "area, (x, y, t), record 1", units="1/m"))
      pr => cfg%ocean%ice_fast%berg_block
      call g%add(nml_real("berg_block", pr, "Blocked fraction of the cell width, "// &
                          "berg_lambda*sqrt(area), above which a cell is flagged; must be in (0, 1]"))
      ps => cfg%ocean%ice_fast%berg_method
      call g%add(nml_enum("berg_method", ps, "Icebergs: mask = flagged cells stop the ice, force = every "// &
                          "face resists with berg_k*P*berg_lambda", &
                          allowed=[character(len=8) :: "mask", "force"]))
      pr => cfg%ocean%ice_fast%berg_k
      call g%add(nml_real("berg_k", pr, "berg_method='force': holding force per iceberg width in units of "// &
                          "the ice strength P; must be > 0"))
      pr => cfg%ocean%ice_fast%berg_u0
      call g%add(nml_real("berg_u0", pr, "berg_method='force': regularisation speed of the holding force; "// &
                          "must be > 0", units="m/s"))
      ps => cfg%ocean%ice_fast%map_file
      call g%add(nml_string("map_file", ps, "Model-grid NetCDF file of observed landfast ice "// &
                            "(tools/ice_fastmap_to_model.f90); when given the icebergs are off"))
      ps => cfg%ocean%ice_fast%map_var
      call g%add(nml_string("map_var", ps, "Variable of map_file: landfast fraction 0 to 1, (x, y, t)"))
      ps => cfg%ocean%ice_fast%map_time_mode
      call g%add(nml_enum("map_time_mode", ps, "Time-axis mode of map_file, as [ocean.dataovr] time_mode; "// &
                          "the axis counts from [time] start_date, the date in its units is not read", &
                          allowed=[character(len=8) :: "linear", "cyclic", "static"]))
      pr => cfg%ocean%ice_fast%map_cycle_period
      call g%add(nml_real("map_cycle_period", pr, "Period of map_time_mode='cyclic'; must be > 0 then", &
                          units="s"))
      pr => cfg%ocean%ice_fast%map_threshold
      call g%add(nml_real("map_threshold", pr, "Landfast fraction at which the ice stops; must be in (0, 1]"))
      pl => cfg%ocean%ice_fast%indicator
      call g%add(nml_logical("indicator", pl, "On-line landfast indicator and polynya ice production on "// &
                             "daily means; also runs with enable=false"))
      pr => cfg%ocean%ice_fast%indicator_speed_max
      call g%add(nml_real("indicator_speed_max", pr, "Daily mean ice speed below which a day counts as "// &
                          "landfast; must be > 0", units="m/s"))
      pr => cfg%ocean%ice_fast%indicator_aice_min
      call g%add(nml_real("indicator_aice_min", pr, "Daily mean concentration above which a day counts; "// &
                          "must be in [0, 1)"))
      pi => cfg%ocean%ice_fast%indicator_days
      call g%add(nml_int("indicator_days", pi, "Days that must count out of indicator_window; must be in "// &
                         "[1, indicator_window]", units="days"))
      pi => cfg%ocean%ice_fast%indicator_window
      call g%add(nml_int("indicator_window", pi, "Length of the indicator window; must be in [1, 24]", &
                         units="days"))
      pr => cfg%ocean%ice_fast%polynya_aice_max
      call g%add(nml_real("polynya_aice_max", pr, "Daily mean concentration below which the day's ice "// &
                          "production counts as polynya production; must be in (0, 1]"))
      call schema%add_group(g)
   end subroutine register_ocean_ice_fast

   module subroutine register_ocean_ice_frazil(cfg, schema)
      !! `[ocean.ice_frazil]`: suspended frazil ice. Default off = byte-identical. Ranges are refused
      !! by `ice_config_check`, together with the rest of the ice envelope.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr

      g%name = "ocean_ice_frazil"
      g%doc = "Suspended frazil ice: crystals as a rising, growing and melting tracer, "// &
              "instead of the freezing-point clamp (needs [ocean.ice] scheme='cice')."
      pl => cfg%ocean%ice_frazil%enable
      call g%add(nml_logical("enable", pl, "Carry frazil crystals as a tracer; sea ice forms where "// &
                             "they surface"))
      pr => cfg%ocean%ice_frazil%radius
      call g%add(nml_real("radius", pr, "Crystal radius, one size per run (in [1e-5, 3.5e-3])", &
                          units="m"))
      pr => cfg%ocean%ice_frazil%aspect_ratio
      call g%add(nml_real("aspect_ratio", pr, "Crystal thickness over diameter, in [1e-3, 1)"))
      pr => cfg%ocean%ice_frazil%nusselt
      call g%add(nml_real("nusselt", pr, "Heat transfer to a crystal relative to molecular diffusion "// &
                          "(0 to 1e3); 0.2 = slowed by salt rejected at the crystal"))
      pr => cfg%ocean%ice_frazil%growth_factor
      call g%add(nml_real("growth_factor", pr, "Edge-growth geometry factor (up to 1e6); -1 = from "// &
                          "aspect_ratio (Rees Jones and Wells 2015)"))
      pr => cfg%ocean%ice_frazil%rise_velocity
      call g%add(nml_real("rise_velocity", pr, "Crystal rise speed (0 to 1); -1 = from radius "// &
                          "(Morse and Richard 2009)", units="m/s"))
      pr => cfg%ocean%ice_frazil%seed
      call g%add(nml_real("seed", pr, "Crystal mass fraction assumed present in supercooled water "// &
                          "(0 < seed <= 1e-3)", units="kg/kg"))
      pl => cfg%ocean%ice_frazil%pressure_dependent
      call g%add(nml_logical("pressure_dependent", pl, "Freezing point at the layer's pressure "// &
                             "instead of the surface value"))
      pl => cfg%ocean%ice_frazil%buoyancy
      call g%add(nml_logical("buoyancy", pl, "Suspended crystals lighten the water (pressure force, "// &
                             "stratification, mixing); false = passive crystals"))
      call schema%add_group(g)
   end subroutine register_ocean_ice_frazil

   module subroutine register_ocean_ice_obc(cfg, schema)
      !! `[ocean.ice_obc]` (sea ice at open edges): the same six keys for each edge, and those of the files. Ranges and the
      !! pairing with `[ocean.bc]` are checked by `ice_config_check`, which names the reason.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      character(len=:), pointer :: ps
      real(wp), pointer :: pr

      g%name = "ocean_ice_obc"
      g%doc = "Moving sea ice at the open edges of the ocean, one mode per edge (scheme='cice' only)."
      call add_ice_obc_edge(g, "west", cfg%ocean%ice_obc%west)
      call add_ice_obc_edge(g, "east", cfg%ocean%ice_obc%east)
      call add_ice_obc_edge(g, "south", cfg%ocean%ice_obc%south)
      call add_ice_obc_edge(g, "north", cfg%ocean%ice_obc%north)
      ps => cfg%ocean%ice_obc%var_conc
      call g%add(nml_string("var_conc", ps, "Variable of the edge files: ice concentration, 0 to 1"))
      ps => cfg%ocean%ice_obc%var_vice
      call g%add(nml_string("var_vice", ps, "Variable of the edge files: ice volume per cell area, in m"))
      ps => cfg%ocean%ice_obc%var_vsno
      call g%add(nml_string("var_vsno", ps, "Variable of the edge files: snow volume per cell area, in m; empty = "// &
                            "not in the files, <edge>_h_snow on the ice"))
      ps => cfg%ocean%ice_obc%var_tsfc
      call g%add(nml_string("var_tsfc", ps, "Variable of the edge files: surface temperature, in degC; empty = "// &
                            "not in the files, <edge>_t_ice"))
      ps => cfg%ocean%ice_obc%time_mode
      call g%add(nml_enum("time_mode", ps, "Time-axis mode of the edge files; the records are read at their dates "// &
                          "with [time] start_date and dated units, else the axis counts from model time 0", &
                          allowed=[character(len=8) :: "linear", "cyclic", "static"]))
      pr => cfg%ocean%ice_obc%cycle_period
      call g%add(nml_real("cycle_period", pr, "Period of time_mode='cyclic'; must be > 0 then", units="s"))
      call schema%add_group(g)
   end subroutine register_ocean_ice_obc

   subroutine add_ice_obc_edge(g, edge, e)
      !! The keys of one edge: `<edge>`, `<edge>_conc`, `<edge>_h_ice`, `<edge>_h_snow`, `<edge>_t_ice`, `<edge>_file`.
      type(nml_group_t), intent(inout) :: g
      character(len=*), intent(in) :: edge
      type(ocean_ice_obc_edge_config_t), target, intent(in) :: e
      character(len=:), pointer :: ps
      real(wp), pointer :: pr

      ps => e%mode
      call g%add(nml_enum(edge, ps, "Sea ice at the "//edge//" edge, needed when the ocean edge is open: closed = "// &
                          "land for the ice, zero_gradient = the ice beyond is a copy of the edge cell, prescribed = "// &
                          "it is the column of "//edge//"_conc and the keys after it, file = "// &
                          "it is read from "//edge//"_file", &
                          allowed=[character(len=16) :: "unset", "closed", "zero_gradient", "prescribed", "file"]))
      pr => e%conc
      call g%add(nml_real(edge//"_conc", pr, edge//"='prescribed': ice concentration beyond the edge; in [0, 1]. "// &
                          "It enters ice-free water with the ocean's wind stress ([ocean.bulk_flux] or "// &
                          "[physics] wind_stress_x/y)"))
      pr => e%h_ice
      call g%add(nml_real(edge//"_h_ice", pr, edge//"='prescribed': its thickness; must be > 0", units="m"))
      pr => e%h_snow
      call g%add(nml_real(edge//"_h_snow", pr, edge//"='prescribed': the snow on it; must be >= 0", units="m"))
      pr => e%t_ice
      call g%add(nml_real(edge//"_t_ice", pr, edge//"='prescribed': its surface temperature (linear to the "// &
                          "freezing point below)", units="degC"))
      ps => e%file
      call g%add(nml_string(edge//"_file", ps, edge//"='file': NetCDF file of the ice along the edge "// &
                            "(tools/ice_edge_to_model.f90)"))
   end subroutine add_ice_obc_edge

   module subroutine register_ocean_obc_data(cfg, schema)
      !! `[ocean.obc_data]` (the ocean of a larger model at the open edges). The pairing with `[ocean.bc]` is
      !! checked in `validate_config`.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      character(len=:), pointer :: ps
      real(wp), pointer :: pr

      g%name = "ocean_obc_data"
      g%doc = "Temperature, salinity, velocity and sea level of a larger model at the 'open' and 'tidal' edges, "// &
              "read from files (each variable of an edge takes one of the [ocean.data] max_fields)."
      ps => cfg%ocean%obc_data%west_file
      call g%add(nml_string("west_file", ps, "NetCDF file of the ocean along the west edge "// &
                            "(tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]"))
      ps => cfg%ocean%obc_data%east_file
      call g%add(nml_string("east_file", ps, "NetCDF file of the ocean along the east edge "// &
                            "(tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]"))
      ps => cfg%ocean%obc_data%south_file
      call g%add(nml_string("south_file", ps, "NetCDF file of the ocean along the south edge "// &
                            "(tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]"))
      ps => cfg%ocean%obc_data%north_file
      call g%add(nml_string("north_file", ps, "NetCDF file of the ocean along the north edge "// &
                            "(tools/ocean_edge_to_model.f90); empty = the constants of [ocean.bc]"))
      ps => cfg%ocean%obc_data%var_temp
      call g%add(nml_string("var_temp", ps, "Variable of the edge files: temperature, in degC, of the kind the model carries; "// &
                            "empty = not in the files, <edge>_inflow_T"))
      ps => cfg%ocean%obc_data%var_salt
      call g%add(nml_string("var_salt", ps, "Variable of the edge files: salinity, in g/kg; empty = not in the files, "// &
                            "<edge>_inflow_S"))
      ps => cfg%ocean%obc_data%var_u
      call g%add(nml_string("var_u", ps, "Variable of the edge files: velocity across a west or east edge, in m/s, "// &
                            "positive along +x of the model grid; empty = not in the files"))
      ps => cfg%ocean%obc_data%var_v
      call g%add(nml_string("var_v", ps, "Variable of the edge files: velocity across a south or north edge, in m/s, "// &
                            "positive along +y of the model grid; empty = not in the files"))
      ps => cfg%ocean%obc_data%var_ssh
      call g%add(nml_string("var_ssh", ps, "Variable of the edge files: sea level, in m, without the inverse barometer; "// &
                            "empty = not in the files"))
      ps => cfg%ocean%obc_data%var_depth
      call g%add(nml_string("var_depth", ps, "Variable of the edge files: depth of the levels, in m, positive down and "// &
                            "increasing (a coordinate variable)"))
      pr => cfg%ocean%obc_data%ssh_offset
      call g%add(nml_real("ssh_offset", pr, "Added to the sea level of the files; the resting sea level of the "// &
                          "model is 0, that of a global model is not", units="m"))
      ps => cfg%ocean%obc_data%time_mode
      call g%add(nml_enum("time_mode", ps, "Time-axis mode of the edge files; the records are read at their dates "// &
                          "with [time] start_date and dated units, else the axis counts from model time 0", &
                          allowed=[character(len=8) :: "linear", "cyclic", "static"]))
      pr => cfg%ocean%obc_data%cycle_period
      call g%add(nml_real("cycle_period", pr, "Period of time_mode='cyclic'; must be > 0 then", units="s"))
      call schema%add_group(g)
   end subroutine register_ocean_obc_data

   module subroutine register_ocean_ice_ic(cfg, schema)
      !! `[ocean.ice_ic]`: sea-ice ANALYTIC initial-condition path. Default `conc_config="zero"`
      !! is byte-identical. `"file"` is deliberately NOT in the `allowed=` list (file-backed ICs
      !! are not supported).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      character(len=:), pointer :: ps
      real(wp), pointer :: pr

      g%name = "ocean_ice_ic"
      g%doc = "Sea-ice analytic initial-condition path (PR 24)."
      ps => cfg%ocean%ice_ic%conc_config
      call g%add(nml_enum("conc_config", ps, &
                          "Sea-ice initial concentration configuration", &
                          allowed=[character(len=12) :: "zero", "uniform", "latitudes"]))
      pr => cfg%ocean%ice_ic%conc
      call g%add(nml_real("conc", pr, &
                          "Uniform-mode concentration ('uniform' only)", &
                          min=0.0_wp, max=1.0_wp))
      pr => cfg%ocean%ice_ic%h_ice
      call g%add(nml_real("h_ice", pr, &
                          "Ice thickness where seeded (SIS2 ICE_INIT_MASS as a thickness)", &
                          units="m", min=0.0_wp))
      pr => cfg%ocean%ice_ic%h_snow
      call g%add(nml_real("h_snow", pr, &
                          "Snow thickness where seeded (SIS2 SNOW_INIT_MASS as a thickness)", &
                          units="m", min=0.0_wp))
      pr => cfg%ocean%ice_ic%t_ice
      call g%add(nml_real("t_ice", pr, &
                          "Ice/snow temperature fed through the exact enthalpy inversion "// &
                          "(SIS2 ICE_TEMPERATURE_IC)", units="degC"))
      pr => cfg%ocean%ice_ic%s_ice
      call g%add(nml_real("s_ice", pr, &
                          "Ice bulk salinity (SIS2 ICE_SALINITY_IC)", &
                          units="PSU", min=0.0_wp))
      pr => cfg%ocean%ice_ic%arctic_edge
      call g%add(nml_real("arctic_edge", pr, &
                          "'latitudes' Arctic ice edge (SIS2 ARCTIC_ICE_EDGE_IC)", &
                          units="degrees_north", min=-91.0_wp, max=91.0_wp))
      pr => cfg%ocean%ice_ic%antarctic_edge
      call g%add(nml_real("antarctic_edge", pr, &
                          "'latitudes' Antarctic ice edge (SIS2 ANTARCTIC_ICE_EDGE_IC)", &
                          units="degrees_north", min=-91.0_wp, max=91.0_wp))
      call schema%add_group(g)
   end subroutine register_ocean_ice_ic

   module subroutine register_ocean_restore(cfg, schema)
      !! `[ocean.restore]`: surface buoyancy restoring (MOM6
      !! `RESTOREBUOY`).  Piston-velocity relaxation of top-layer T / S
      !! toward scalar targets.  Default OFF ⇒ bit-identical.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_restore"
      g%doc = "Surface buoyancy restoring (MOM6 RESTOREBUOY): "// &
              "piston-velocity relaxation of top-layer T / S toward targets."
      pl => cfg%ocean%restore%enable_restore_temp
      call g%add(nml_logical("enable_restore_temp", pl, &
                             "Master switch for SST restoring"))
      pl => cfg%ocean%restore%enable_restore_salt
      call g%add(nml_logical("enable_restore_salt", pl, &
                             "Master switch for SSS restoring"))
      pr => cfg%ocean%restore%piston_t
      call g%add(nml_real("piston_t", pr, &
                          "SST piston velocity (MOM6 FLUXCONST_T)", &
                          units="m/day", min=0.0_wp))
      pr => cfg%ocean%restore%piston_s
      call g%add(nml_real("piston_s", pr, &
                          "SSS piston velocity (MOM6 FLUXCONST_S)", &
                          units="m/day", min=0.0_wp))
      pr => cfg%ocean%restore%restore_sst
      call g%add(nml_real("restore_sst", pr, &
                          "Scalar target SST, in the model T convention (theta or CT)", units="degC"))
      pr => cfg%ocean%restore%restore_sss
      call g%add(nml_real("restore_sss", pr, &
                          "Scalar target SSS, in the model S convention (SP or SA)", units="PSU"))
      ps => cfg%ocean%restore%sss_file
      call g%add(nml_string("sss_file", ps, &
                            "File-based SSS restoring (OM3 SALT_RESTORE_FILE): NetCDF "// &
                            "field(x,y,time) on the model grid; blank = scalar target"))
      ps => cfg%ocean%restore%sss_var
      call g%add(nml_string("sss_var", ps, &
                            "Variable name in sss_file (OM3 SALT_RESTORE_VARIABLE)"))
      pl => cfg%ocean%restore%sss_time_cyclic
      call g%add(nml_logical("sss_time_cyclic", pl, &
                             "sss_file is a climatology wrapped with sss_cycle_period"))
      pr => cfg%ocean%restore%sss_cycle_period
      call g%add(nml_real("sss_cycle_period", pr, &
                          "Climatology period for sss_time_cyclic", units="s", min=0.0_wp))
      pr => cfg%ocean%restore%max_delta_sss
      call g%add(nml_real("max_delta_sss", pr, &
                          "Cap on abs(S_target - S) (OM3 MAX_DELTA_SRESTORE); 999 = no clamp", &
                          units="g/kg", min=0.0_wp))
      pl => cfg%ocean%restore%sss_adjust_net_zero
      call g%add(nml_logical("sss_adjust_net_zero", pl, &
                             "Remove the global net restoring salt flux "// &
                             "(OM3 ADJUST_NET_SRESTORE_TO_ZERO); needs sss_file"))
      pl => cfg%ocean%restore%sss_adjust_by_scaling
      call g%add(nml_logical("sss_adjust_by_scaling", pl, &
                             "Net removal by scaling the larger of the +/- area integrals "// &
                             "(OM3 ADJUST_NET_SRESTORE_BY_SCALING); false = subtract the mean"))
      pl => cfg%ocean%restore%sss_as_sflux
      call g%add(nml_logical("sss_as_sflux", pl, &
                             "OM3 SRESTORE_AS_SFLUX; the only form here, so required "// &
                             "true with sss_file"))
      ps => cfg%ocean%restore%sss_convention
      call g%add(nml_string("sss_convention", ps, &
                            "Convention of the file: model (as-is), or practical "// &
                            "(SP, converted to SA under ts_convention=cons_abs)"))
      call schema%add_group(g)
   end subroutine register_ocean_restore

   module subroutine register_ocean_geothermal(cfg, schema)
      !! `[ocean.geothermal]`: geothermal bottom-heat-flux switch +
      !! scalar flux.  Bed-side analogue of the surface heat flux.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr

      g%name = "ocean_geothermal"
      g%doc = "Geothermal bottom heat flux (bed-side analogue of the surface heat flux)."
      pl => cfg%ocean%geothermal%enable
      call g%add(nml_logical("enable", pl, &
                             "Apply a constant geothermal bottom heat flux to the bed layer"))
      pr => cfg%ocean%geothermal%q_geo
      call g%add(nml_real("q_geo", pr, &
                          "Constant bottom heat flux (positive into the ocean from below)", &
                          units="W/m^2"))
      call schema%add_group(g)
   end subroutine register_ocean_geothermal

   module subroutine register_ocean_sponge(cfg, schema)
      !! `[ocean.sponge]`: the map-driven sponge. Default `enable = false` runs the `[ocean.bc]`
      !! band kernels unchanged (bit-identical). No `damp_max` / `idamp_file` / `*_var` keys:
      !! they would validate and do nothing (the "dead knobs" trap class).
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      integer, pointer :: pi
      character(len=:), pointer :: ps

      g%name = "ocean_sponge"
      g%doc = "Map-driven sponge: per-cell Idamp + 3-D reference state (PR-23)."
      pl => cfg%ocean%sponge%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (default off; legacy band kernels run when off)"))
      ps => cfg%ocean%sponge%damp_source
      call g%add(nml_enum("damp_source", ps, &
                          "How idamp_h/u/v are filled", &
                          allowed=[character(len=4) :: "band", "file"]))
      ps => cfg%ocean%sponge%target_source
      call g%add(nml_enum("target_source", ps, &
                          "Reference-state source", &
                          allowed=[character(len=8) :: "ic", "linear_z", "file"]))
      ps => cfg%ocean%sponge%ramp
      call g%add(nml_enum("ramp", ps, &
                          "Band ramp shape from the sponge wall inward "// &
                          "('linear' is ISOMIP+ Eq. 20)", &
                          allowed=[character(len=6) :: "cosine", "linear"]))
      pr => cfg%ocean%sponge%lin_t_ref
      call g%add(nml_real("lin_t_ref", pr, &
                          "target_source='linear_z': T at the z = 0 datum", units="degC"))
      pr => cfg%ocean%sponge%lin_dt_dz
      call g%add(nml_real("lin_dt_dz", pr, &
                          "target_source='linear_z': dT/dz, z positive UP "// &
                          "(stable => > 0)", units="degC/m"))
      pr => cfg%ocean%sponge%lin_s_ref
      call g%add(nml_real("lin_s_ref", pr, &
                          "target_source='linear_z': S at the z = 0 datum", units="PSU"))
      pr => cfg%ocean%sponge%lin_ds_dz
      call g%add(nml_real("lin_ds_dz", pr, &
                          "target_source='linear_z': dS/dz, z positive UP "// &
                          "(stable => < 0)", units="PSU/m"))
      pl => cfg%ocean%sponge%relax_uv
      call g%add(nml_logical("relax_uv", pl, &
                             "Relax u/v toward u_ref/v_ref"))
      pl => cfg%ocean%sponge%relax_tracers
      call g%add(nml_logical("relax_tracers", pl, &
                             "Relax every registered tracer toward its 3-D reference field"))
      pl => cfg%ocean%sponge%relax_h
      call g%add(nml_logical("relax_h", pl, &
                             "Interior-interface thickness damping (NOT IMPLEMENTED in v1 — "// &
                             "deferred to PR-23b, requires vcoord_type='lagrangian')"))
      pi => cfg%ocean%sponge%west_width
      call g%add(nml_int("west_width", pi, &
                         "Per-edge band-width override, cells (<0 => inherit "// &
                         "[ocean.bc] sponge_width)"))
      pi => cfg%ocean%sponge%east_width
      call g%add(nml_int("east_width", pi, "as west_width"))
      pi => cfg%ocean%sponge%south_width
      call g%add(nml_int("south_width", pi, "as west_width"))
      pi => cfg%ocean%sponge%north_width
      call g%add(nml_int("north_width", pi, "as west_width"))
      pr => cfg%ocean%sponge%west_strength
      call g%add(nml_real("west_strength", pr, &
                          "Per-edge peak relaxation-rate override (<0 => inherit "// &
                          "[ocean.bc] sponge_strength)", units="1/s"))
      pr => cfg%ocean%sponge%east_strength
      call g%add(nml_real("east_strength", pr, "as west_strength", units="1/s"))
      pr => cfg%ocean%sponge%south_strength
      call g%add(nml_real("south_strength", pr, "as west_strength", units="1/s"))
      pr => cfg%ocean%sponge%north_strength
      call g%add(nml_real("north_strength", pr, "as west_strength", units="1/s"))
      call schema%add_group(g)
   end subroutine register_ocean_sponge

   module subroutine register_ocean_tracers(cfg, schema)
      !! `[ocean.tracers]`: prognostic-tracer registry switches.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      integer, pointer :: pi
      character(len=:), pointer :: ps

      g%name = "ocean_tracers"
      g%doc = "Prognostic-tracer registry switches."
      pl => cfg%ocean%tracers%enable_ideal_age
      call g%add(nml_logical("enable_ideal_age", pl, &
                             "Register a passive ideal-age tracer"))
      pr => cfg%ocean%tracers%ideal_age_young_val
      call g%add(nml_real("ideal_age_young_val", pr, &
                          "Surface-band ideal-age Dirichlet value (0 = today's hard-coded reset)", &
                          units="s"))
      pr => cfg%ocean%tracers%ideal_age_sfc_growth_rate
      call g%add(nml_real("ideal_age_sfc_growth_rate", pr, &
                          "Exponential growth rate of the ideal-age surface value (0 = constant)", &
                          units="1/s"))
      pl => cfg%ocean%tracers%enable_pseudo_salt
      call g%add(nml_logical("enable_pseudo_salt", pl, &
                             "Register the pseudo-salt verification tracer "// &
                             "(diagnostic; seeded to S, given salinity's boundary fluxes)"))
      pi => cfg%ocean%tracers%n_load_tracers
      call g%add(nml_int("n_load_tracers", pi, &
                         "BENCHMARK: register N passive tracers seeded from salinity (transport/mixing load; "// &
                         "no surface flux, no output)", min=0, max=64))
      ps => cfg%ocean%tracers%passive
      call g%add(nml_string("passive", ps, &
                            "Passive tracers to carry, comma-separated name[:units[:initial]], e.g. "// &
                            "'dye, cfc11: mol m-3: 0.5' (units default 1, initial concentration 0; "// &
                            "at most 8). Each is also a diagnostic of its name"))
      call schema%add_group(g)
   end subroutine register_ocean_tracers

   module subroutine register_ocean_wombatlite(cfg, schema)
      !! `[ocean.wombatlite]`: the WOMBAT-lite tracer package, its source step, the sinking, sediment and burial,
      !! the air-sea gas exchange, the runoff loads and virtual fluxes, the CO2 series and the dust iron.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_wombatlite"
      g%doc = "WOMBAT-lite biogeochemistry: 13 tracers, the light + ecosystem source step, the "// &
              "particle sinking with the sediment pools and burial, air-sea gas exchange, runoff loads, "// &
              "virtual fluxes, a CO2 series and dust iron (no other external inputs yet)."
      pl => cfg%ocean%wombatlite%enable
      call g%add(nml_logical("enable", pl, &
                             "Register the 13 WOMBAT-lite tracers"))
      pl => cfg%ocean%wombatlite%sources
      call g%add(nml_logical("sources", pl, &
                             "Apply the light + ecosystem source-minus-sink step once per thermo interval "// &
                             "(sinking and the sediment come with `sinking`, air-sea gas exchange with `gas_exchange`). "// &
                             "Needs enable, split_scheme = pred_corr on the split solver, "// &
                             "enable_thermodynamics, the q_sw shortwave component and a boundary-layer "// &
                             "depth (epbl enable, or use_kpp with use_closure); refused with an ice-shelf "// &
                             "cavity (cavity_dyn enable)"))
      pl => cfg%ocean%wombatlite%sinking
      call g%add(nml_logical("sinking", pl, &
                             "Sink detritus, detrital iron and CaCO3 (speeds from surface phytoplankton, "// &
                             "CaCO3 ballast and depth), coupled into the implicit vertical diffusion, with "// &
                             "the sediment pools, their bottom fluxes and burial. Needs sources"))
      pl => cfg%ocean%wombatlite%gas_exchange
      call g%add(nml_logical("gas_exchange", pl, &
                             "Air-sea CO2 (into dic) and O2 (into o2) exchange: Wanninkhof (1992) piston velocity, "// &
                             "Wanninkhof (2014) Schmidt numbers, Garcia & Gordon (1992) O2 solubility, the carbonate "// &
                             "solve of the surface layer for CO2. Needs sources and the bulk forcing (wind, ice, "// &
                             "sea-level pressure) unless the test-only wind_const >= 0"))
      pr => cfg%ocean%wombatlite%xco2
      call g%add(nml_real("xco2", pr, "Atmospheric CO2 mole fraction (constant; gas_exchange)", &
                          units="mol mol-1", min=0.0_wp, max=1.0_wp))
      pr => cfg%ocean%wombatlite%xo2
      call g%add(nml_real("xo2", pr, "Atmospheric O2 mole fraction (constant; gas_exchange)", &
                          units="mol mol-1", min=0.0_wp, max=1.0_wp))
      pr => cfg%ocean%wombatlite%pa_per_atm
      call g%add(nml_real("pa_per_atm", pr, &
                          "Pa per atmosphere for the sea-level pressure (gas_exchange): 101325 = standard atmosphere; "// &
                          "102500 reproduces the WOMBAT-lite reference / OM3 factor 9.7561e-6", &
                          units="Pa atm-1", min=1.0e-30_wp))
      pr => cfg%ocean%wombatlite%wind_const
      call g%add(nml_real("wind_const", pr, &
                          "TEST ONLY: constant 10 m wind speed for gas_exchange without bulk forcing; "// &
                          "negative = off (wind from the bulk forcing); refused with the bulk forcing or sea ice", &
                          units="m s-1"))
      pl => cfg%ocean%wombatlite%runoff_loads
      call g%add(nml_logical("runoff_loads", pl, &
                             "Liquid river runoff carries no3, det, dic and alk (conc * the interval-mean lrunoff). "// &
                             "Needs sources, freshwater = mass and an [ocean.dataovr] lrunoff file"))
      pr => cfg%ocean%wombatlite%runoff_no3
      call g%add(nml_real("runoff_no3", pr, "Nitrate of liquid runoff (runoff_loads)", units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%runoff_det
      call g%add(nml_real("runoff_det", pr, "Detritus of liquid runoff (runoff_loads)", units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%runoff_dic
      call g%add(nml_real("runoff_dic", pr, "DIC of liquid runoff (runoff_loads)", units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%runoff_alk
      call g%add(nml_real("runoff_alk", pr, "Alkalinity of liquid runoff (runoff_loads)", units="mol kg-1", min=0.0_wp))
      pl => cfg%ocean%wombatlite%virtual_flux
      call g%add(nml_logical("virtual_flux", pl, &
                             "Virtual no3, dic and alk fluxes proportional to the salinity-restoring salt flux "// &
                             "(x_global / sal_global * F_restore, after the net-zero adjustment). Needs sources and "// &
                             "[ocean.restore] sss_file"))
      pr => cfg%ocean%wombatlite%sal_global
      call g%add(nml_real("sal_global", pr, "Global-mean salinity of the virtual flux (virtual_flux)", &
                          units="g kg-1", min=1.0e-3_wp))
      pr => cfg%ocean%wombatlite%dic_global
      call g%add(nml_real("dic_global", pr, "Global-mean dic of the virtual flux (virtual_flux)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%alk_global
      call g%add(nml_real("alk_global", pr, "Global-mean alk of the virtual flux (virtual_flux)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%no3_global
      call g%add(nml_real("no3_global", pr, "Global-mean no3 of the virtual flux (virtual_flux)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%virtual_flux_scale
      call g%add(nml_real("virtual_flux_scale", pr, &
                          "Factor on the virtual fluxes (virtual_flux). 1 takes the restoring flux in g m-2 s-1; "// &
                          "the unit OM3 passes (g or kg, a factor 1000) is unverified", min=0.0_wp))
      ps => cfg%ocean%wombatlite%co2_file
      call g%add(nml_string("co2_file", ps, &
                            "NetCDF file of an atmospheric CO2 time series (gas_exchange); blank = the constant xco2. "// &
                            "Needs [time] start_date; linear in absolute time, at the middle of the forcing "// &
                            "window each source call consumes"))
      ps => cfg%ocean%wombatlite%co2_var
      call g%add(nml_string("co2_var", ps, "Variable name of the CO2 series in co2_file"))
      pr => cfg%ocean%wombatlite%co2_scale
      call g%add(nml_real("co2_scale", pr, &
                          "Multiplier from the file values to mol mol-1 (1e-6 for ppm, 1 for mol mol-1); a scaled "// &
                          "record outside [1e-5, 1e-2] mol mol-1 (10 to 10000 ppm) is refused", min=0.0_wp))
      ps => cfg%ocean%wombatlite%co2_oor
      call g%add(nml_enum("co2_oor", ps, &
                          "Run span outside the CO2 table: refuse = fail at configure, hold = use the end values", &
                          allowed=[character(len=16) :: "refuse", "hold"]))
      ps => cfg%ocean%wombatlite%dust_file
      call g%add(nml_string("dust_file", ps, &
                            "NetCDF file of the dust iron flux on the model grid (mol Fe m-2 s-1, positive into the "// &
                            "ocean; a monthly climatology on a 365-day year, Hamilton et al. 2020); blank = no dust. "// &
                            "Needs sources and a NetCDF build; calendar-year cyclic with [time] start_date, else "// &
                            "365-day cyclic; the file axis is one year of records with CF time units, every stamp "// &
                            "mapped onto the 365-day year through the reference date"))
      ps => cfg%ocean%wombatlite%dust_var
      call g%add(nml_string("dust_var", ps, "Variable name of the dust iron flux in dust_file"))
      pr => cfg%ocean%wombatlite%dust_factor
      call g%add(nml_real("dust_factor", pr, &
                          "NET multiplier on the dust flux. +1: +SFe into the ocean. OM3's data table says -1.0, "// &
                          "which cancels the reference framework's own -1.0, so the net is also +SFe"))
      ps => cfg%ocean%wombatlite%dust_under_ice
      call g%add(nml_enum("dust_under_ice", ps, &
                          "Dust under sea ice: full = unweighted by the ice (OM3 parity), open_water = times the "// &
                          "open-water fraction of the gas exchange (needs the bulk forcing)", &
                          allowed=[character(len=16) :: "full", "open_water"]))
      pl => cfg%ocean%wombatlite%do_burial
      call g%add(nml_logical("do_burial", pl, "Permanently bury part of what reaches the sediment (Dunne et al. 2007)"))
      pl => cfg%ocean%wombatlite%do_benthic_denitrification
      call g%add(nml_logical("do_benthic_denitrification", pl, &
                             "Benthic denitrification in the sediment remineralisation (Bohlen et al. 2012)"))
      pr => cfg%ocean%wombatlite%bottom_thickness
      call g%add(nml_real("bottom_thickness", pr, &
                          "Thickness of the bottom water the sediment sees (mean of the lowest metres)", &
                          units="m", min=1.0e-6_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_det_sediment
      call g%add(nml_real("ic_uniform_det_sediment", pr, &
                          "Uniform initial sediment detritus carbon (ic_source = uniform)", units="mol m-2", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_detfe_sediment
      call g%add(nml_real("ic_uniform_detfe_sediment", pr, &
                          "Uniform initial sediment detrital iron (ic_source = uniform)", units="mol m-2", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_caco3_sediment
      call g%add(nml_real("ic_uniform_caco3_sediment", pr, &
                          "Uniform initial sediment CaCO3 (ic_source = uniform)", units="mol m-2", min=0.0_wp))
      ps => cfg%ocean%wombatlite%carbonate_ts
      call g%add(nml_enum("carbonate_ts", ps, &
                          "T/S seen by the carbonate chemistry: as_is = the model's T/S unconverted "// &
                          "(OM3 parity); convert = CT -> potential T and SA -> practical S first "// &
                          "(only differs under ts_convention = cons_abs)", &
                          allowed=[character(len=16) :: "as_is", "convert"]))
      pr => cfg%ocean%wombatlite%dt_npzd
      call g%add(nml_real("dt_npzd", pr, "Ecosystem sub-step: a source call runs max(1, nint(dt/dt_npzd)) sub-steps", &
                          units="s", min=1.0_wp))
      pl => cfg%ocean%wombatlite%do_caco3_dynamics
      call g%add(nml_logical("do_caco3_dynamics", pl, &
                             "Dynamic CaCO3 production and dissolution (off: static PIC:POC and rate)"))
      pl => cfg%ocean%wombatlite%do_colloidal_shunt
      call g%add(nml_logical("do_colloidal_shunt", pl, "Iron colloid pool and its coagulation sink"))
      pl => cfg%ocean%wombatlite%do_nitrogen_fixation
      call g%add(nml_logical("do_nitrogen_fixation", pl, "Implicit nitrogen fixation"))
      ps => cfg%ocean%wombatlite%ic_source
      call g%add(nml_enum("ic_source", ps, &
                          "Initial condition: a copy of salinity or temperature, or the "// &
                          "ic_uniform_<tracer> values", &
                          allowed=[character(len=16) :: "salinity", "temperature", "uniform"]))
      pr => cfg%ocean%wombatlite%ic_uniform_no3
      call g%add(nml_real("ic_uniform_no3", pr, "Uniform initial nitrate (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_phy
      call g%add(nml_real("ic_uniform_phy", pr, "Uniform initial phytoplankton carbon (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_phyfe
      call g%add(nml_real("ic_uniform_phyfe", pr, "Uniform initial phytoplankton iron (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_o2
      call g%add(nml_real("ic_uniform_o2", pr, "Uniform initial dissolved oxygen (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_zoo
      call g%add(nml_real("ic_uniform_zoo", pr, "Uniform initial zooplankton carbon (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_zoofe
      call g%add(nml_real("ic_uniform_zoofe", pr, "Uniform initial zooplankton iron (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_det
      call g%add(nml_real("ic_uniform_det", pr, "Uniform initial detrital carbon (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_detfe
      call g%add(nml_real("ic_uniform_detfe", pr, "Uniform initial detrital iron (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_caco3
      call g%add(nml_real("ic_uniform_caco3", pr, "Uniform initial calcium carbonate (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_dic
      call g%add(nml_real("ic_uniform_dic", pr, "Uniform initial dissolved inorganic carbon (ic_source = uniform; "// &
                          "must be > 0 with sources = true)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_alk
      call g%add(nml_real("ic_uniform_alk", pr, "Uniform initial alkalinity (ic_source = uniform; must be > 0 "// &
                          "with sources = true)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_fe
      call g%add(nml_real("ic_uniform_fe", pr, "Uniform initial dissolved iron (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      pr => cfg%ocean%wombatlite%ic_uniform_pchl
      call g%add(nml_real("ic_uniform_pchl", pr, "Uniform initial phytoplankton chlorophyll (ic_source = uniform)", &
                          units="mol kg-1", min=0.0_wp))
      call schema%add_group(g)
   end subroutine register_ocean_wombatlite

   module subroutine register_ocean_bc(cfg, schema)
      !! `[ocean.bc]`: open-boundary condition config. All defaults reproduce a closed-wall run.
      !! The `west`/`east`/`south`/`north` edge-type enum lists every arm of
      !! `ocean_bc_type_from_string` (rdb_ocean_boundary_types.F90), not just the subset named in
      !! the config-type docstring: that function is what the parsed string is fed to, so the
      !! schema must not narrow it.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      real(wp), pointer :: pr
      real(wp), pointer :: pra(:)
      integer, pointer :: pi
      logical, pointer :: pl
      character(len=:), pointer :: ps
      type(nml_real_array_key_t) :: rr_key
         !! Local materialisation for every `nml_real_array(...)` result before `g%add`: NVHPC 26.5
         !! corrupts unrelated heap state when a 4th-or-later real_array function-result temporary
         !! is passed directly to `g%add(...)` in the same subroutine (see `register_ocean_diag`).
      character(len=*), parameter :: edge_allowed(*) = &
                                     [character(len=13) :: "wall", "open", "tidal", "nested", "inflow", &
                                                           "discharge", "clamped", "sponge", "chapman", "periodic", "tripolar_fold"]

      g%name = "ocean_bc"
      g%doc = "Open-boundary condition config: per-edge BC type, clamped/inflow "// &
              "Dirichlet values, sponge band, Orlanski radiation, full Flather, "// &
              "per-edge tidal constituents, tidal-OBC nodal correction, "// &
              "wall-velocity masking."

      ps => cfg%ocean%bc%west
      call g%add(nml_enum("west", ps, "West edge boundary type", allowed=edge_allowed))
      ps => cfg%ocean%bc%east
      call g%add(nml_enum("east", ps, "East edge boundary type", allowed=edge_allowed))
      ps => cfg%ocean%bc%south
      call g%add(nml_enum("south", ps, "South edge boundary type", allowed=edge_allowed))
      ps => cfg%ocean%bc%north
      call g%add(nml_enum("north", ps, &
                          "North edge boundary type ('tripolar_fold' is meaningful "// &
                          "here only — Murray bipolar cap; requires "// &
                          "grid_config='tripolar' + periodic west/east)", &
                          allowed=edge_allowed))

      pr => cfg%ocean%bc%west_clamped_eta
      call g%add(nml_real("west_clamped_eta", pr, "Clamped SSH, west edge", units="m"))
      pr => cfg%ocean%bc%east_clamped_eta
      call g%add(nml_real("east_clamped_eta", pr, "Clamped SSH, east edge", units="m"))
      pr => cfg%ocean%bc%south_clamped_eta
      call g%add(nml_real("south_clamped_eta", pr, "Clamped SSH, south edge", units="m"))
      pr => cfg%ocean%bc%north_clamped_eta
      call g%add(nml_real("north_clamped_eta", pr, "Clamped SSH, north edge", units="m"))
      pr => cfg%ocean%bc%west_clamped_u
      call g%add(nml_real("west_clamped_u", pr, "Clamped normal velocity, west edge", units="m/s"))
      pr => cfg%ocean%bc%east_clamped_u
      call g%add(nml_real("east_clamped_u", pr, "Clamped normal velocity, east edge", units="m/s"))
      pr => cfg%ocean%bc%south_clamped_v
      call g%add(nml_real("south_clamped_v", pr, "Clamped normal velocity, south edge", units="m/s"))
      pr => cfg%ocean%bc%north_clamped_v
      call g%add(nml_real("north_clamped_v", pr, "Clamped normal velocity, north edge", units="m/s"))

      pr => cfg%ocean%bc%west_inflow_S
      call g%add(nml_real("west_inflow_S", pr, "Inflow salinity, west edge", units="PSU"))
      pr => cfg%ocean%bc%west_inflow_T
      call g%add(nml_real("west_inflow_T", pr, "Inflow temperature, west edge", units="degC"))
      pr => cfg%ocean%bc%east_inflow_S
      call g%add(nml_real("east_inflow_S", pr, "Inflow salinity, east edge", units="PSU"))
      pr => cfg%ocean%bc%east_inflow_T
      call g%add(nml_real("east_inflow_T", pr, "Inflow temperature, east edge", units="degC"))
      pr => cfg%ocean%bc%south_inflow_S
      call g%add(nml_real("south_inflow_S", pr, "Inflow salinity, south edge", units="PSU"))
      pr => cfg%ocean%bc%south_inflow_T
      call g%add(nml_real("south_inflow_T", pr, "Inflow temperature, south edge", units="degC"))
      pr => cfg%ocean%bc%north_inflow_S
      call g%add(nml_real("north_inflow_S", pr, "Inflow salinity, north edge", units="PSU"))
      pr => cfg%ocean%bc%north_inflow_T
      call g%add(nml_real("north_inflow_T", pr, "Inflow temperature, north edge", units="degC"))

      pi => cfg%ocean%bc%sponge_width
      call g%add(nml_int("sponge_width", pi, "Sponge band width in cells (0 disables)"))
      pr => cfg%ocean%bc%sponge_strength
      call g%add(nml_real("sponge_strength", pr, &
                          "Peak sponge relaxation rate at the outer face of the band", &
                          units="1/s"))
      pl => cfg%ocean%bc%sponge_relax_tracers
      call g%add(nml_logical("sponge_relax_tracers", pl, &
                             "Extend the sponge relaxation to h_layer + tracers"))

      pr => cfg%ocean%bc%res_lscale_out
      call g%add(nml_real("res_lscale_out", pr, &
                          "Outflow reservoir length scale (0 = disabled)", units="m"))
      pr => cfg%ocean%bc%res_lscale_in
      call g%add(nml_real("res_lscale_in", pr, &
                          "Inflow reservoir length scale (0 = instantaneous inflow)", units="m"))

      ps => cfg%ocean%bc%radiation_scheme
      call g%add(nml_enum("radiation_scheme", ps, &
                          "'anomaly' = v1 BT-mean + zero-gradient anomaly (default); "// &
                          "'orlanski' = per-layer implicit-upwind radiation (Orlanski 1976)", &
                          allowed=[character(len=8) :: "anomaly", "orlanski"]))
      pr => cfg%ocean%bc%orlanski_rx_max
      call g%add(nml_real("orlanski_rx_max", pr, &
                          "Clamp on the Orlanski nondimensional phase speed", &
                          units="grid cells/step"))
      pr => cfg%ocean%bc%orlanski_gamma
      call g%add(nml_real("orlanski_gamma", pr, &
                          "Running-mean weight (0=full running mean, 1=instant)"))
      pr => cfg%ocean%bc%nudge_tau_in
      call g%add(nml_real("nudge_tau_in", pr, "Inflow nudging timescale (0 = off)", units="s"))
      pr => cfg%ocean%bc%nudge_tau_out
      call g%add(nml_real("nudge_tau_out", pr, "Outflow nudging timescale (0 = off)", units="s"))

      ps => cfg%ocean%bc%flather_form
      call g%add(nml_enum("flather_form", ps, &
                          "'legacy' = v1 Flather (u_ext=0, no interior vel, default); "// &
                          "'full' = half-characteristic form (Flather 1976)", &
                          allowed=[character(len=6) :: "legacy", "full"]))
      pr => cfg%ocean%bc%west_ext_u
      call g%add(nml_real("west_ext_u", pr, "Exterior barotropic u, west edge", units="m/s"))
      pr => cfg%ocean%bc%east_ext_u
      call g%add(nml_real("east_ext_u", pr, "Exterior barotropic u, east edge", units="m/s"))
      pr => cfg%ocean%bc%south_ext_v
      call g%add(nml_real("south_ext_v", pr, "Exterior barotropic v, south edge", units="m/s"))
      pr => cfg%ocean%bc%north_ext_v
      call g%add(nml_real("north_ext_v", pr, "Exterior barotropic v, north edge", units="m/s"))

      pi => cfg%ocean%bc%west_n_tidal
      call g%add(nml_int("west_n_tidal", pi, "Active tidal constituents, west edge", &
                         min=0, max=OBC_MAX_TIDAL_CFG))
      pra => cfg%ocean%bc%west_tidal_amp
      rr_key = nml_real_array("west_tidal_amp", pra, "Constituent amplitudes, west edge", &
                              units="m")
      call g%add(rr_key)
      pra => cfg%ocean%bc%west_tidal_phase
      rr_key = nml_real_array("west_tidal_phase", pra, "Constituent phases, west edge", &
                              units="rad")
      call g%add(rr_key)
      pra => cfg%ocean%bc%west_tidal_omega
      rr_key = nml_real_array("west_tidal_omega", pra, &
                              "Constituent angular frequencies, west edge", units="rad/s")
      call g%add(rr_key)

      pi => cfg%ocean%bc%east_n_tidal
      call g%add(nml_int("east_n_tidal", pi, "Active tidal constituents, east edge", &
                         min=0, max=OBC_MAX_TIDAL_CFG))
      pra => cfg%ocean%bc%east_tidal_amp
      rr_key = nml_real_array("east_tidal_amp", pra, "Constituent amplitudes, east edge", &
                              units="m")
      call g%add(rr_key)
      pra => cfg%ocean%bc%east_tidal_phase
      rr_key = nml_real_array("east_tidal_phase", pra, "Constituent phases, east edge", &
                              units="rad")
      call g%add(rr_key)
      pra => cfg%ocean%bc%east_tidal_omega
      rr_key = nml_real_array("east_tidal_omega", pra, &
                              "Constituent angular frequencies, east edge", units="rad/s")
      call g%add(rr_key)

      pi => cfg%ocean%bc%south_n_tidal
      call g%add(nml_int("south_n_tidal", pi, "Active tidal constituents, south edge", &
                         min=0, max=OBC_MAX_TIDAL_CFG))
      pra => cfg%ocean%bc%south_tidal_amp
      rr_key = nml_real_array("south_tidal_amp", pra, "Constituent amplitudes, south edge", &
                              units="m")
      call g%add(rr_key)
      pra => cfg%ocean%bc%south_tidal_phase
      rr_key = nml_real_array("south_tidal_phase", pra, "Constituent phases, south edge", &
                              units="rad")
      call g%add(rr_key)
      pra => cfg%ocean%bc%south_tidal_omega
      rr_key = nml_real_array("south_tidal_omega", pra, &
                              "Constituent angular frequencies, south edge", units="rad/s")
      call g%add(rr_key)

      pi => cfg%ocean%bc%north_n_tidal
      call g%add(nml_int("north_n_tidal", pi, "Active tidal constituents, north edge", &
                         min=0, max=OBC_MAX_TIDAL_CFG))
      pra => cfg%ocean%bc%north_tidal_amp
      rr_key = nml_real_array("north_tidal_amp", pra, "Constituent amplitudes, north edge", &
                              units="m")
      call g%add(rr_key)
      pra => cfg%ocean%bc%north_tidal_phase
      rr_key = nml_real_array("north_tidal_phase", pra, "Constituent phases, north edge", &
                              units="rad")
      call g%add(rr_key)
      pra => cfg%ocean%bc%north_tidal_omega
      rr_key = nml_real_array("north_tidal_omega", pra, &
                              "Constituent angular frequencies, north edge", units="rad/s")
      call g%add(rr_key)

      pl => cfg%ocean%bc%obc_tidal_nodal
      call g%add(nml_logical("obc_tidal_nodal", pl, &
                             "Apply the 18.6-yr nodal factor + equilibrium/nodal phase to "// &
                             "the open-boundary tidal elevation forcing (shares the "// &
                             "[ocean.tides] astro generator); when true *_tidal_phase "// &
                             "becomes a Greenwich phase lag"))
      pl => cfg%ocean%bc%mask_wall_velocity
      call g%add(nml_logical("mask_wall_velocity", pl, &
                             "Zero the T-cell wet-mask in the ghost cells beyond every "// &
                             "solid WALL edge at setup, so wall-normal C-grid face "// &
                             "velocities are masked rather than left as garbage "// &
                             "(default ON; set false to reproduce a pre-fix legacy "// &
                             "closed-basin baseline)"))

      call schema%add_group(g)
   end subroutine register_ocean_bc

   module subroutine register_ocean_atm_forcing(cfg, schema)
      !! `[ocean.atm_forcing]`: JRA55-do-style prescribed atmospheric state. See
      !! `ocean_atm_forcing_config_t` for the per-knob docs.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      integer, pointer :: pi
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_atm_forcing"
      g%doc = "JRA55-do-style prescribed atmospheric state driving "// &
              "bulk-flux ocean/ice surface forcing (PR-C2c)."

      pl => cfg%ocean%atm_forcing%enable
      call g%add(nml_logical("enable", pl, "Master switch"))
      ps => cfg%ocean%atm_forcing%source
      call g%add(nml_enum("source", ps, "Atmospheric-state provider", &
                          allowed=[character(len=16) :: "jra55do"]))

      ps => cfg%ocean%atm_forcing%filelist_tas
      call g%add(nml_string("filelist_tas", ps, &
                            "tools/jra_filelist.py-style file list for tas "// &
                            "(air temperature); blank = fail loud when enable=true"))
      ps => cfg%ocean%atm_forcing%filelist_huss
      call g%add(nml_string("filelist_huss", ps, "File list for huss (specific humidity)"))
      ps => cfg%ocean%atm_forcing%filelist_uas
      call g%add(nml_string("filelist_uas", ps, "File list for uas (eastward 10 m wind)"))
      ps => cfg%ocean%atm_forcing%filelist_vas
      call g%add(nml_string("filelist_vas", ps, "File list for vas (northward 10 m wind)"))
      ps => cfg%ocean%atm_forcing%filelist_psl
      call g%add(nml_string("filelist_psl", ps, "File list for psl (sea-level pressure)"))
      ps => cfg%ocean%atm_forcing%filelist_rlds
      call g%add(nml_string("filelist_rlds", ps, "File list for rlds (downwelling longwave)"))
      ps => cfg%ocean%atm_forcing%filelist_rsds
      call g%add(nml_string("filelist_rsds", ps, &
                            "File list for rsds (downwelling shortwave, interval mean)"))
      ps => cfg%ocean%atm_forcing%filelist_prra
      call g%add(nml_string("filelist_prra", ps, "File list for prra (liquid precip rate)"))
      ps => cfg%ocean%atm_forcing%filelist_prsn
      call g%add(nml_string("filelist_prsn", ps, "File list for prsn (frozen precip rate)"))

      ps => cfg%ocean%atm_forcing%var_tas
      call g%add(nml_string("var_tas", ps, "Variable name inside the tas filelist"))
      ps => cfg%ocean%atm_forcing%var_huss
      call g%add(nml_string("var_huss", ps, "Variable name inside the huss filelist"))
      ps => cfg%ocean%atm_forcing%var_uas
      call g%add(nml_string("var_uas", ps, "Variable name inside the uas filelist"))
      ps => cfg%ocean%atm_forcing%var_vas
      call g%add(nml_string("var_vas", ps, "Variable name inside the vas filelist"))
      ps => cfg%ocean%atm_forcing%var_psl
      call g%add(nml_string("var_psl", ps, "Variable name inside the psl filelist"))
      ps => cfg%ocean%atm_forcing%var_rlds
      call g%add(nml_string("var_rlds", ps, "Variable name inside the rlds filelist"))
      ps => cfg%ocean%atm_forcing%var_rsds
      call g%add(nml_string("var_rsds", ps, "Variable name inside the rsds filelist"))
      ps => cfg%ocean%atm_forcing%var_prra
      call g%add(nml_string("var_prra", ps, "Variable name inside the prra filelist"))
      ps => cfg%ocean%atm_forcing%var_prsn
      call g%add(nml_string("var_prsn", ps, "Variable name inside the prsn filelist"))

      ps => cfg%ocean%atm_forcing%time_mode
      call g%add(nml_enum("time_mode", ps, &
                          "interannual (default) or repeat_year (RYF)", &
                          allowed=[character(len=16) :: "interannual", "repeat_year"]))
      ps => cfg%ocean%atm_forcing%ryf_start_date
      call g%add(nml_string("ryf_start_date", ps, &
                            "RYF window start date (time_mode=repeat_year only)"))
      pr => cfg%ocean%atm_forcing%ryf_period_days
      call g%add(nml_real("ryf_period_days", pr, &
                          "RYF window length (time_mode=repeat_year only)", units="days"))

      ps => cfg%ocean%atm_forcing%states_regrid
      call g%add(nml_enum("states_regrid", ps, &
                          "Horizontal regrid for tas/huss/uas/vas/psl "// &
                          "(only 'bilinear' is implemented)", &
                          allowed=[character(len=16) :: "bilinear"]))
      ps => cfg%ocean%atm_forcing%fluxes_regrid
      call g%add(nml_enum("fluxes_regrid", ps, &
                          "Horizontal regrid for rlds/rsds/prra/prsn", &
                          allowed=[character(len=16) :: "conservative", "bilinear"]))
      ps => cfg%ocean%atm_forcing%sw_interp
      call g%add(nml_enum("sw_interp", ps, &
                          "coszen (default, held interval + diurnal cosine-zenith "// &
                          "factor) or linear (plain time-blend)", &
                          allowed=[character(len=16) :: "coszen", "linear"]))
      pr => cfg%ocean%atm_forcing%sw_offset_s
      call g%add(nml_real("sw_offset_s", pr, &
                          "Time offset applied to the rsds query time before the "// &
                          "bracket search (sw_interp=coszen)", units="s"))
      pi => cfg%ocean%atm_forcing%orb_year
      call g%add(nml_int("orb_year", pi, &
                         "Orbital-parameter year (reserved: v1 coszen uses fixed "// &
                         "Spencer (1971) coefficients, so a non-default value "// &
                         "is refused)"))
      pl => cfg%ocean%atm_forcing%wind_relative
      call g%add(nml_logical("wind_relative", pl, &
                             "Subtract the ocean surface current from the "// &
                             "atmospheric wind before the bulk flux"))
      pr => cfg%ocean%atm_forcing%ocean_albedo
      call g%add(nml_real("ocean_albedo", pr, &
                          "Ocean surface shortwave albedo (Large & Yeager 2009)"))
      pl => cfg%ocean%atm_forcing%verbose
      call g%add(nml_logical("verbose", pl, &
                             "Log every bracket advance of the 9 underlying readers"))

      call schema%add_group(g)
   end subroutine register_ocean_atm_forcing

   module subroutine register_ocean_atm_slab(cfg, schema)
      !! `[ocean.atm_slab]`: the prognostic slab atmosphere (`rdb_atm_slab`). See
      !! `ocean_atm_slab_config_t` for the per-knob docs.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      real(wp), pointer :: pr
      character(len=:), pointer :: ps

      g%name = "ocean_atm_slab"
      g%doc = "One well-mixed layer of air with prognostic temperature and "// &
              "humidity, replacing the file tas/huss in the bulk fluxes."

      pl => cfg%ocean%atm_slab%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (needs [ocean.atm_forcing] and "// &
                             "[ocean.bulk_flux]; no SIS2 ice)"))
      pr => cfg%ocean%atm_slab%height
      call g%add(nml_real("height", pr, "Constant height of the air layer", &
                          units="m", min=1.0_wp))
      pr => cfg%ocean%atm_slab%relax_time
      call g%add(nml_real("relax_time", pr, &
                          "Relaxation time towards the file tas/huss; 0 holds the "// &
                          "slab at the file values (the prescribed atmosphere)", &
                          units="s", min=0.0_wp))
      pl => cfg%ocean%atm_slab%advection
      call g%add(nml_logical("advection", pl, &
                             "Carry the slab temperature and humidity with the file 10 m wind"))
      pr => cfg%ocean%atm_slab%wind_max
      call g%add(nml_real("wind_max", pr, &
                          "Largest wind speed the advection sub-steps are sized for; a "// &
                          "stronger wind stops the run", units="m/s", min=1.0_wp))
      pl => cfg%ocean%atm_slab%condensation
      call g%add(nml_logical("condensation", pl, &
                             "Remove humidity above saturation and warm the slab by its "// &
                             "latent heat (the water is not added to the precipitation)"))
      ps => cfg%ocean%atm_slab%flux_reference
      call g%add(nml_enum("flux_reference", ps, &
                          "none: the slab receives the whole surface flux; file: the "// &
                          "flux minus the reference in shf_ref_file and evap_ref_file", &
                          allowed=[character(len=8) :: "none", "file"]))
      ps => cfg%ocean%atm_slab%shf_ref_file
      call g%add(nml_string("shf_ref_file", ps, &
                            "Model-grid file of the reference sensible heat (W/m2, "// &
                            "positive upward); required with flux_reference=file"))
      ps => cfg%ocean%atm_slab%evap_ref_file
      call g%add(nml_string("evap_ref_file", ps, &
                            "Model-grid file of the reference vapour flux (kg/m2/s, "// &
                            "positive upward); may be shf_ref_file"))
      ps => cfg%ocean%atm_slab%shf_ref_var
      call g%add(nml_string("shf_ref_var", ps, "Variable name inside shf_ref_file"))
      ps => cfg%ocean%atm_slab%evap_ref_var
      call g%add(nml_string("evap_ref_var", ps, "Variable name inside evap_ref_file"))
      ps => cfg%ocean%atm_slab%ref_time_mode
      call g%add(nml_enum("ref_time_mode", ps, &
                          "linear: records at their dates; cyclic: one year of records "// &
                          "repeated by calendar date; static: record 1 throughout", &
                          allowed=[character(len=16) :: "linear", "cyclic", "static"]))

      call schema%add_group(g)
   end subroutine register_ocean_atm_slab

   module subroutine register_ocean_bulk_flux(cfg, schema)
      !! `[ocean.bulk_flux]`: Monin-Obukhov bulk-flux kernel knobs (`bulk_flux_config_t`,
      !! `rdb_ocean_bulk_flux`). `enable` is REQUIRED whenever `[ocean.atm_forcing] enable` is on;
      !! `validate_config` refuses atm forcing without it.
      type(config_t), target, intent(in) :: cfg
      type(nml_schema_t), intent(inout) :: schema
      type(nml_group_t) :: g
      logical, pointer :: pl
      integer, pointer :: pi
      real(wp), pointer :: pr

      g%name = "ocean_bulk_flux"
      g%doc = "Monin-Obukhov bulk-flux kernel (Large & Yeager 2004/2009)."

      pl => cfg%ocean%bulk_flux%enable
      call g%add(nml_logical("enable", pl, &
                             "Master switch (required when [ocean.atm_forcing] "// &
                             "enable is on)"))
      pi => cfg%ocean%bulk_flux%n_iter
      call g%add(nml_int("n_iter", pi, "Monin-Obukhov iteration count", min=1))
      pr => cfg%ocean%bulk_flux%z_wind
      call g%add(nml_real("z_wind", pr, "Wind reference height", units="m"))
      pr => cfg%ocean%bulk_flux%z_ta
      call g%add(nml_real("z_ta", pr, &
                          "Air temperature / specific humidity reference height", &
                          units="m"))
      pr => cfg%ocean%bulk_flux%emissivity
      call g%add(nml_real("emissivity", pr, "Longwave emissivity of seawater"))

      call schema%add_group(g)
   end subroutine register_ocean_bulk_flux

end submodule rdb_config_register_forcing
