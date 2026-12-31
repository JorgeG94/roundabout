.. _sea_ice:

-------
Sea ice
-------

.. contents::
   :local:

Roundabout carries an optional sea-ice component that sits on top of the
ocean surface and exchanges heat, salt, momentum and, with one of its two
schemes, fresh-water mass with it. It runs on the ocean's own C-grid and
domain decomposition, and lives under ``src/core/ice/``.

Two schemes sit behind ``[ocean.ice] enable``, selected by
``[ocean.ice] scheme``:

* ``scheme = "sis2"`` (the default) is a port of
  `SIS2 <https://github.com/NOAA-GFDL/SIS2>`_, the Sea Ice Simulator version
  2 from NOAA-GFDL: column thermodynamics, the ice-thickness distribution,
  category transport and the elastic-viscous-plastic (EVP) rheology. It is a
  sea-ice dynamical core and column model, **not** a complete sea-ice model:
  it has no ridging, no melt ponds, no lateral melt and no fresh-water mass
  exchange (see `SIS2 limitations`_).
* ``scheme = "cice"`` is a port of the CICE6 and Icepack sea-ice model of
  the CICE Consortium: Bitz-Lipscomb thermodynamics, a linear
  thickness-distribution remap, ridging, lateral melt, a C-grid EVP and
  incremental-remapping transport. It can hand the ocean real fresh-water
  mass and load the sea surface with the ice's weight (see
  `The CICE-derived scheme`_).

``"sis2"`` stays the default until the CICE scheme has been validated
against ACCESS-OM3.

Everything on this page is **off by default**. An input without
``[ocean.ice] enable = true`` never initialises, maps or steps the ice, and
gives byte-identical results.

.. warning::

   The sea ice is performance-tuned for global, ice-covered configurations.
   It runs every outer step over the whole grid, and the EVP subcycles many
   times per step (``evp_sub_steps = 432`` under SIS2, ``ndte = 120`` under
   CICE, by default). Expect it to be slow on a regional or coastal domain
   that is mostly ice-free. The model warns at configure under either scheme.


Choosing a scheme
=================

Use ``"sis2"`` when you need results that match earlier releases
bit for bit, a thermodynamics-only run (SIS2 can run with ``dynamics`` and
``transport`` off), the single-category lumped mode, or a domain with open,
tidal or sponge edges and no ice dynamics.

Use ``"cice"`` when the thickness distribution and the ice mass budget
matter: convergent ice that should ridge, a marginal ice zone that retreats
by lateral melt, a real fresh-water mass coupling
(``[ocean.forcing] freshwater = "mass"``, refused with the SIS2 scheme), or
a prescribed atmosphere whose wind the ice follows every step. The CICE
scheme always runs its dynamics and transport, needs closed edges (walls,
periodic edges or a tripolar north fold), and has a named-term conservation
ledger for checking the ice budgets.

The two schemes share the ocean-side frazil bank, the analytic initial
conditions, the parallel machinery and the diagnostic names. Those are
described once, after the two scheme sections.


The CICE-derived scheme
=======================

``scheme = "cice"`` ports the column physics of Icepack and the dynamics
and transport of CICE6. Every default is the upstream CICE code default,
except ``[ocean.ice_thermo] tfrz_option = "linear_salt"`` (ACCESS-OM3's
value; upstream's ``mushy`` is refused). The ice state keeps its layers
top-down, as CICE does, the one exception to the model's bottom-up layer
order.

Turning on the CICE scheme
--------------------------

The smallest shipped input is
``validation_examples/ocean/sea_ice/cice_stefan_column.toml``: a doubly
periodic 8 × 8 box of 20 m deep ocean at its freezing point under a
uniform -30 °C atmosphere for 60 days. The box is uniform, so EVP and
transport are inert and it behaves as a single column. The test
``tests/test_cice_stefan_column.F90`` builds the same input and compares the
ice thickness with an independent solution of the Stefan freezing problem,
to 2 %. Its
sea-ice part is:

.. code-block:: toml

   [grid]
      nghost = 3  # scheme = "cice" needs at least 3

   [ocean.thermo]
      enable_thermodynamics = true

   [ocean.forcing]
      enable_components = true  # the ice fluxes are surface-flux components

   [ocean.ice]
      enable = true
      scheme = "cice"
      ncat = 5
      nilyr = 4
      hfreeze = 20.0  # m, melt-potential depth; required > 0
      dynamics = true  # required
      transport = true  # required
      ledger = true

   [ocean.ice_thermo]
      update_ocn_f = true

   [ocean.ice_dyn]
      advection = "upwind"
      ndte = 40

   [ocean.ice_ic]
      conc_config = "uniform"
      conc = 1.0
      h_ice = 0.3
      t_ice = -10.0

   [ocean.ice_atm]
      uni_tas = 243.15  # K
      uni_rlds = 198.2  # W/m^2
      uni_huss = 1.87e-4  # kg/kg
      uni_uas = 5.0  # m/s

A global run uses a prescribed atmosphere and the real fresh-water mass
coupling instead. The sea-ice part of
``validation_examples/ocean/global_1deg/global_1deg_ice_om3.toml`` (the
1-degree tripolar ACCESS-OM3-style configuration, with JRA55-do forcing in
``[ocean.atm_forcing]`` and ``[ocean.bulk_flux]``) is:

.. code-block:: toml

   [ocean.forcing]
      freshwater = "mass"
      enable_components = true

   [ocean.psurf]
      enable = true
      ice_load = true
      ice_load_balance_ic = true

   [ocean.ice]
      enable = true
      scheme = "cice"
      ncat = 5
      nilyr = 4
      hfreeze = 10.0  # OM3 HFREEZE
      transport = true
      dynamics = true

   [ocean.ice_thermo]
      update_ocn_f = true

The inputs it needs, and a two-year run of it, are described in
``validation_examples/ocean/global_1deg/README.md`` (sections 8 and 9).
That run has not been compared with OM3 output.

``./rdb --validate-only case.toml`` reports every reason a CICE
configuration is refused (see `CICE limitations and refusals`_).

What the CICE scheme ports
--------------------------

* **Vertical thermodynamics** of Bitz and Lipscomb (1999): ``nilyr`` ice
  layers per category (default 7, OM3 uses 4) under one snow layer, with
  enthalpy as the prognostic and ``"bubbly"`` (Pringle et al. 2007) or
  ``"MU71"`` conductivity.
* **Shortwave**: the CCSM3 albedo and absorption scheme (Briegleb et al.
  2004).
* **Thickness distribution**: ``ncat`` categories (2 to 8) with bounds from
  the ``kcatbound`` formula (0 to 3), moved between categories by the linear
  remap of Lipscomb (2001).
* **New ice** from the ocean's frazil bank and melt potential, and
  **lateral melt** after Steele (1992), set by ``floediam`` and
  ``floeshape``.
* **Ridging**: participation and exponential redistribution of Lipscomb et
  al. (2007), with the Rothrock (1975) ice strength by default
  (``kstrength = 1``) or Hibler (1979) (``kstrength = 0``).
* **Dynamics**: the C-grid EVP (Hunke and Dukowicz 1997; Lemieux et al.
  2024), with the revised EVP of Bouillon et al. (2013) as an option
  (``revised_evp``), driven by the category ice strength, the wind, the
  sea-surface tilt and the ocean surface current.
* **Transport**: incremental remapping (Dukowicz and Baumgardner 2000;
  Lipscomb and Hunke 2004), the default, or first-order upwind
  (``advection = "upwind"``).
* **Atmosphere-ice boundary layer**: Monin-Obukhov iteration for the
  turbulent fluxes, and the wind stress computed by the ice.

One CICE ice step
-----------------

The ice steps on **every** outer step, with the ice time step equal to the
outer step (``[ocean.ice] dt_ice`` must be unset or equal to ``[time]
dt_fixed``) and one dynamics step per ice step (``[ocean.ice_dyn] ndtd =
1``). Before it, the ocean clamps any supercooling back to the freezing
point and banks the heat, exactly as under SIS2 (see `Frazil`_). The step
then runs, in this order:

1. **Ocean import**: the melt potential, integrated over
   ``min(hfreeze, boundary-layer depth)``, and the frazil bank.
2. **Atmosphere inputs**, from the uniform or the prescribed atmosphere.
3. **Radiation** (CCSM3) and the **vertical thermodynamics**.
4. Rain, the **linear ITD remap**, **new ice**, **lateral melt** and a
   clean-up.
5. **C-grid EVP** with the category ice strength.
6. **Transport** of the category state.
7. **Ridging**, on this step's deformation and the transported state.
8. **Hand-off** to the ocean.

The thermodynamics runs before the dynamics, the reference model's order.
The hand-off accumulates the ice-to-ocean fluxes on every step and applies
their window mean to the ocean on the ocean's thermodynamic step
(``[ocean.vmix] dt_therm_ratio``). The first outer step after a cold start
hands the ocean the bare wind.

The atmosphere under the CICE scheme
------------------------------------

Choose one of two atmospheres.

**Uniform.** When ``[ocean.atm_forcing] enable`` is off, the ice reads a
constant, spatially uniform atmosphere: ``[ocean.ice_atm]`` ``uni_tas``,
``uni_uas``, ``uni_vas``, ``uni_psl``, ``uni_huss`` and ``uni_rlds``, with
the shortwave and snowfall from ``[ocean.ice] sw_down`` and ``snowfall``.
The SIS2 slab knobs ``air_temp`` and ``restore_lambda`` are not used.

**Prescribed.** With ``[ocean.atm_forcing] enable`` and
``[ocean.bulk_flux] enable`` the ice reads the same atmospheric state
arrays, at the same time level, as the ocean's bulk forcing on that step,
so both follow the current wind. The prescribed atmosphere needs a
non-cartesian grid. The ocean's surface stress is the wind on the open
fraction plus the ice-ocean stress, :math:`(1 - a)\,\tau_{\mathrm{wind}} -
\tau_{\mathrm{io}}` per face with :math:`a` the current concentration, and
the ocean's other open-water fluxes are weighted by the open-water fraction.

Setting any uniform-atmosphere knob away from its default while the
prescribed atmosphere is on is refused, as are wind-stress files in
``[ocean.dataovr]``.

The hand-off to the ocean
-------------------------

The ice gives the ocean its heat, transmitted shortwave and salt as
separate surface-flux components, which is why the scheme needs
``[ocean.forcing] enable_components = true``. The under-ice shortwave joins
``sw_net``, so it penetrates below the surface layer under ``[ocean.thermo]
sw_source = "q_sw"`` with ``sw_pen_frac > 0``. How the ice's fresh water
reaches the ocean depends on ``[ocean.forcing] freshwater``:

``"none"`` (the default) and ``"virtual"``
   A virtual salt flux, :math:`Q_{\mathrm{salt}} = 1000\,f_{\mathrm{salt}} -
   S_{\mathrm{surf}}\,f_{\mathrm{fresh}}`. The ocean's volume is unchanged
   and the sea surface carries no ice load. Under ``"none"``, rain that
   falls through the ice is left out of the dilution and snow on open water
   never freshens the ocean. Under ``"virtual"`` both shares of the rain
   dilute.

``"mass"``
   Real Boussinesq mass. The ice's fresh water is spent as a thickness
   change of the first live ocean layer (growth and frazil take water out,
   melt puts it in), the salt flux is :math:`1000\,f_{\mathrm{salt}}` alone,
   and the open and ice-covered shares of the precipitation add up to the
   whole precipitation exactly once. It requires:

   * ``[ocean.ice_thermo] update_ocn_f = true``, so the frazil water and
     salt reach the hand-off;
   * ``[ocean.psurf] enable = true`` and ``ice_load = true``, so the ice and
     snow weight :math:`g\,(\rho_i v_{\mathrm{ice}} + \rho_s
     v_{\mathrm{sno}})` loads the surface pressure. Without the load, water
     frozen out of the ocean would leave a sea-surface step of the ice
     thickness that drives a spurious flow.

   ``ice_load`` is refused without ``freshwater = "mass"``.
   ``ice_load_balance_ic`` (default ``.true.``) lowers the cold-start sea
   surface under the ice by the displaced water, :math:`M_{\mathrm{ice}} /
   \rho_0`, so sea-level diagnostics under the ice read about 0.9 m low per
   metre of ice. The atmosphere's sea-level pressure joins the surface
   pressure only with ``[ocean.psurf] atm_load``.

Whatever the form, ``update_ocn_f = false`` (the upstream default) keeps
the frazil water and salt in the ice: the ice gains mass and salt that the
ocean never loses. ACCESS-OM3 sets it to ``true``. The enthalpy of rain on the
ice-covered fraction is not delivered to the ocean (0.14 W m\ :sup:`-2` in
the closure test).

**Momentum.** By default the ice-ocean drag is folded implicitly into the
surface row of the ocean's vertical friction
(``[ocean.ice_dyn] implicit_ocean_drag = true``), and the ice's
sea-surface tilt reads the time mean of the step's final barotropic solve
(``tilt_ssh = "bt_mean"``). Together they remove a two-step sea-surface
height oscillation of the explicit, one-step-lagged coupling. The cost is
that ice plus ocean momentum is not exactly conserved within a step, and
the turning-angle part of the drag stays explicit. ``tilt_ssh =
"snapshot"`` reads the end-of-step sea-surface height instead.

The conservation ledger
-----------------------

``[ocean.ice] ledger = true`` (default off) books every change of the
ice's mass, salt and heat totals to a named stage of the step: ``therm1``,
``remap``, ``newice``, ``lateral``, ``cleanup``, ``dynamics``,
``transport`` and ``ridging``. Its accumulators are restart state, and at
the status cadence the console gains a line such as:

.. code-block:: text

   Ice ledger: 144 steps, |res|/scale water  1.60E-15 (lateral), salt  2.19E-15 (lateral), heat  1.01E-09 (therm1)

Each figure is the cumulative residual of that budget relative to its
scale, with the stage that carries the largest one in brackets. Mass and
salt should sit below ``1e-11``. Heat sits in ``therm1`` at the vertical
solver's tolerance, not round-off. The sums are reproducing (EFP) sums, so
the line is the same on every rank and after a restart. ``ledger = true``
is refused under ``scheme = "sis2"``. ``docs/howto/read_ice_ledger.md``
explains how to read the line, what each stage books and which terms are
reported rather than closed.

CICE limitations and refusals
-----------------------------

* **Not ported:** mushy-layer thermodynamics, delta-Eddington and SNICAR
  shortwave, melt ponds, the floe-size distribution, seabed stress and the
  EAP and VP rheologies. Their selectors, where they exist, are refused.
* **Fixed envelope:** ``dynamics`` and ``transport`` must be on, one
  dynamics step per ice step, and the ice step is the outer step.
* **Edges:** walls, periodic edges and the tripolar north fold only. Open,
  tidal, sponge, clamped and Chapman edges are refused (an open boundary
  would be land for the ice dynamics). Across the tripolar fold
  ``advection = "upwind"`` is refused; use the default ``"remap"``.
* **Memory:** the remap transport needs a large workspace, 5.1 GB at
  1440 × 1152 with 5 categories and 7 layers. ``[ocean.ice_dyn]
  transport_buffer_mib`` caps the batch of categories processed at once.
* **Heat** closes to the thermodynamic solver's tolerance
  (``ICE_FERRMAX = 1e-3`` W m\ :sup:`-2` per unit ice area), not to
  round-off.

The configuration check refuses, among others (all are reported together):

* ``nghost < 3``; ``ndtd /= 1``; ``dt_ice`` different from the outer step;
* ``[ocean.thermo] enable_thermodynamics`` or ``[ocean.forcing]
  enable_components`` off; ``hfreeze <= 0``; ``dynamics`` or ``transport``
  off;
* ``ncat < 2``, ``nilyr < 2``, either above 8, ``nslyr /= 1``,
  ``kcatbound`` outside 0 to 3, and ``hlim`` (a SIS2 knob; use
  ``kcatbound``);
* wet/dry;
* the uniform and the prescribed atmosphere together, and wind-stress
  files;
* ``freshwater = "mass"`` without ``update_ocn_f``, ``[ocean.psurf]
  enable`` and ``ice_load``;
* every unported option value (for example ``ktherm = 2``,
  ``shortwave`` other than ``"ccsm3"``, ``calc_Tsfc = false``) and every
  out-of-range parameter.

``docs/CLOSURE_MATRIX.md`` lists every refusal by name.

CICE input reference
--------------------

The knobs a user typically sets. "OM3" gives ACCESS-OM3's value where it
differs from the default. The full list of every group is in
``docs/generated_nml_knobs.md``.

``[ocean.ice]`` (the keys that apply under ``scheme = "cice"``):

=================  =============  ====================================================
Knob               Default        Meaning
=================  =============  ====================================================
``enable``         ``.false.``    Master switch for the whole component.
``scheme``         ``"sis2"``     ``"cice"`` selects this scheme.
``ncat``           ``5``          Thickness categories, 2 to 8.
``nilyr``          ``7``          Ice layers per category, 2 to 8 (OM3 4).
``kcatbound``      ``1``          Category-bound formula, 0 to 3 (OM3 0).
``constants_set``  ``"icepack"``  Physical constants: ``"icepack"`` or ``"cesm"``.
``hfreeze``        ``-1.0``       Melt-potential depth (m); must be > 0 here (OM3 10).
``dynamics``       ``.false.``    Must be ``.true.``.
``transport``      ``.false.``    Must be ``.true.``.
``ledger``         ``.false.``    Named-term conservation ledger.
``sw_down``        ``0.0``        Uniform-atmosphere downwelling shortwave (W/m²).
``snowfall``       ``0.0``        Uniform-atmosphere snowfall (kg/m²/s).
=================  =============  ====================================================

``[ocean.ice_thermo]``:

====================  ============  =======================================================
Knob                  Default       Meaning
====================  ============  =======================================================
``update_ocn_f``      ``.false.``   Frazil water and salt reach the ocean (OM3 ``.true.``).
``conduct``           ``"bubbly"``  Ice conductivity: ``"bubbly"`` or ``"MU71"``.
``ice_ref_salinity``  ``4.0``       Salt-flux reference salinity (ppt) (OM3 5.0).
``ustar_min``         ``0.005``     Friction-velocity floor (m/s) (OM3 5e-4).
``emissivity``        ``0.985``     Surface emissivity (OM3 0.95).
``ksno``              ``0.3``       Snow thermal conductivity (W/m/K).
``floediam``          ``300.0``     Floe diameter for lateral melt (m).
``floeshape``         ``0.66``      Floe shape factor for lateral melt.
====================  ============  =======================================================

``[ocean.ice_sw]``:

===============  ===========  =====================================================================
Knob             Default      Meaning
===============  ===========  =====================================================================
``albicev``      ``0.78``     Visible albedo of cold thick bare ice (OM3 0.86).
``albicei``      ``0.36``     Near-infrared albedo of cold thick bare ice (OM3 0.44).
``albsnowv``     ``0.98``     Visible albedo of cold snow.
``albsnowi``     ``0.7``      Near-infrared albedo of cold snow.
``ahmax``        ``0.3``      Thickness above which the ice albedo is constant (m) (OM3 0.1).
``sw_redist``    ``.false.``  Move shortwave absorbed near melting to the surface (OM3 ``.true.``).
``sw_vis_frac``  ``0.52``     Visible fraction of the downwelling shortwave.
===============  ===========  =====================================================================

``[ocean.ice_ridge]``:

===============  ========  ======================================================================
Knob             Default   Meaning
===============  ========  ======================================================================
``kstrength``    ``1``     Ice strength: 1 Rothrock (1975), 0 Hibler (1979).
``krdg_partic``  ``1``     Participation: 1 Lipscomb et al. (2007), 0 Thorndike et al. (1975).
``krdg_redist``  ``1``     Redistribution: 1 exponential (Lipscomb et al. 2007), 0 Hibler (1980).
``mu_rdg``       ``3.0``   E-folding scale of ridged ice (m\ :sup:`1/2`).
``Cf``           ``17.0``  Ratio of ridging work to potential-energy change.
===============  ========  ======================================================================

``[ocean.ice_atm]``:

============  ============  ==========================================================
Knob          Default       Meaning
============  ============  ==========================================================
``uni_tas``   ``263.15``    Uniform air temperature (K).
``uni_uas``   ``0.0``       Uniform eastward wind (m/s).
``uni_vas``   ``0.0``       Uniform northward wind (m/s).
``uni_psl``   ``101325.0``  Uniform sea-level pressure (Pa).
``uni_huss``  ``0.001``     Uniform specific humidity (kg/kg).
``uni_rlds``  ``200.0``     Uniform downward longwave (W/m²).
``highfreq``  ``.false.``   Wind stress relative to the ice velocity (OM3 ``.true.``).
``natmiter``  ``5``         Monin-Obukhov iterations.
``iceruf``    ``5.0e-4``    Ice surface roughness (m).
============  ============  ==========================================================

``[ocean.ice_dyn]``:

========================  =============  =================================================================
Knob                      Default        Meaning
========================  =============  =================================================================
``ndte``                  ``120``        Elastic subcycles per dynamics step.
``revised_evp``           ``.false.``    Revised EVP (Bouillon et al. 2013), with ``arlx`` and ``brlx``.
``e_yieldcurve``          ``2.0``        Aspect ratio of the elliptical yield curve.
``cdn_ocn``               ``0.00536``    Ice-ocean drag coefficient.
``vel_cap``               ``10.0``       Ice speed (m/s) above which the run stops with an error.
``implicit_ocean_drag``   ``.true.``     Ice-ocean drag implicit in the ocean's vertical friction.
``tilt_ssh``              ``"bt_mean"``  Sea-surface height for the tilt: ``"bt_mean"`` or ``"snapshot"``.
``advection``             ``"remap"``    Transport: ``"remap"`` or ``"upwind"``.
``transport_buffer_mib``  ``1024``       Memory budget of one remap batch (MiB).
``transport_check``       ``.false.``    Run the transport conservation and monotonicity checks.
========================  =============  =================================================================

``[ocean.ice_dyn] dyn_scheme`` does not apply here: it selects the EVP core
of the SIS2 scheme (see `EVP dynamics`_). Initial conditions are
``[ocean.ice_ic]``, shared with SIS2 (see `Initial conditions`_).


The SIS2-derived scheme
=======================

``scheme = "sis2"`` is the SIS2 port, rewritten around ``do concurrent``
like the rest of the model. What it has (the column thermodynamics, the
ice-thickness distribution, transport and the EVP rheology) is tested
against analytical cases. What it lacks is mostly on the mass budget (see
`SIS2 limitations`_).

What the SIS2 model carries
---------------------------

Each ocean column holds a sea-ice state split into **thickness
categories**: category 0 is open water and categories ``1..ncat`` hold ice
of increasing thickness. Per category the model stores the area fraction
(summing to one over ``0..ncat``), the ice and snow mass per unit
ice-covered area, the ice and snow **specific enthalpy** (the
thermodynamic prognostic is enthalpy, never temperature) and the ice bulk
salinity. Ice is split into ``nk_ice`` layers (default 2) under one snow
layer. The ice velocity lives on the ocean's C-grid u- and v-faces.

**A single category is a special mode.** With ``ncat = 1`` the model runs
in a legacy *lumped* mode: there is no thickness distribution, masses are
per unit cell area, and the concentration is binary (1 wherever there is
ice, 0 elsewhere). Category transport is refused in this mode. Use
``ncat > 1`` (the default is 5) for anything realistic.

Turning on the SIS2 scheme
--------------------------

The smallest useful configuration is thermodynamics only. The block below
is the sea-ice part of
``validation_examples/ocean/sea_ice/polar_freezeup_thermo.toml``, a 40 × 30
cell, 10 km, 50 m deep f-plane basin at about 80°N that starts ice-free
just above the freezing point and is cooled at the surface:

.. code-block:: toml

   [ocean.thermo]
      enable_thermodynamics = true  # the ice thermo chain needs this
      q_heat = -60.0  # W/m^2, cools the surface to T_f

   [ocean.vmix]
      dt_therm_ratio = 1  # ice thermodynamic cadence

   [ocean.ice]
      enable = true
      ncat = 5
      nk_ice = 2
      air_temp = -20.0  # degC, slab atmosphere
      restore_lambda = 20.0  # W/m^2/K
      sw_down = 0.0  # polar night
      transport = false
      dynamics = false

Ice nucleates as frazil once the surface supercools, and the column model
then grows it over the 90-day run. To add motion, the companion file
``polar_freezeup_dynamics.toml`` applies a steady 0.05 Pa eastward wind
(``[physics] wind_stress_x``) and adds, in the same group:

.. code-block:: toml

      transport = true
      dynamics = true
      evp_sub_steps = 432
      cfl_trunc = 0.5  # SIS2's own default; Roundabout's is 0
      project_ci = true  # SIS2's own default; Roundabout's is false

To start from an existing pack instead of growing one, see
`Initial conditions`_ and ``validation_examples/ocean/sea_ice_pack/``.

.. note::

   Open water never grows ice on its own. The column thermodynamics only
   steps categories that already carry ice, so the **only** way new ice
   appears is the frazil path: the ocean surface has to supercool first.
   A run that starts ice-free and never reaches the freezing point stays
   ice-free.

One SIS2 step
-------------

The ice runs after the ocean's dynamics and tracer step, on the ocean's
final state for that step. Two parts run on **every** outer step:

1. **Frazil banking.** Any supercooling in the ocean surface is clamped
   back to the freezing point and the heat deficit is banked for the ice.
2. **EVP dynamics** (when ``dynamics = true``), followed immediately by
   the ice-to-ocean **stress blend** that the next ocean momentum step
   feels.

The rest runs only on **thermodynamic steps**, the cadence set by
``[ocean.vmix] dt_therm_ratio`` (every outer step at the default 1), and
only when ``[ocean.thermo] enable_thermodynamics`` is on. The order is
fixed and load-bearing:

3. Category **transport** (when ``transport = true``).
4. The **atmospheric forcing** seam is filled: from the scalar restoring
   knobs, or from a prescribed atmosphere (see `SIS2 atmospheric forcing`_).
5. The ocean-to-ice **basal heat flux**.
6. **Frazil uptake**: the banked heat is spent as new ice.
7. The **column thermodynamics** (conduction, growth, melt, snow).
8. The open-water share of **snowfall** is delivered to the ocean.
9. The **brine, heat and shortwave couplers** write the ocean's surface
   salt and heat fluxes.
10. The **ice-thickness distribution** is restored.

The fluxes written in step 9 are applied to the ocean over the *next*
thermodynamic window, and the stress blend in step 2 is felt on the *next*
ocean momentum step. The coupling is therefore **lagged by one step** (the
model's convention for frazil and MEKE as well). A fresh run's first step
drives the ocean with the pure wind stress.

With ``enable_thermodynamics = false`` only steps 1 and 2 run: frazil is
banked but never spent.

SIS2 physics
------------

Frazil
~~~~~~

After each outer step, wherever the surface layer is colder than its
freezing point :math:`T_f(S)`, it is raised back to :math:`T_f` and the
heat spent is banked for the ice,

.. math::

   \Delta E \;=\; \rho\, c_p\, h_{\mathrm{sfc}}\,
     \bigl(T_f - T\bigr)^{+} \qquad [\mathrm{J\,m^{-2}}] .

Under SIS2 the bank is spent as latent heat of new ice on the next
thermodynamic step, in the thinnest category (annexing open water if
needed), so energy is banked, never discarded; the ocean heat budget
includes it. Under CICE the bank is spent by the new-ice stage of every ice
step. :math:`T_f` is the equation of state's freezing point
(``[ocean.eos] tfreeze_set`` / ``tfreeze_form``) at zero pressure.

The "surface layer" is the **first live layer** from the top, not literally
``k = nz``: if the top layer has collapsed at run time, frazil, frazil
uptake and the basal flux use the first layer that still holds water.

Three knobs follow ACCESS-OM3 and apply under either scheme.
``frazil_column`` sweeps the whole column from the bed upward with a
rising heat carry (cold deep layers freeze, warmer layers above re-melt
the carry, and only what survives reaches the bank).
``pressure_dependent_frazil`` evaluates :math:`T_f` at each layer's
hydrostatic centre pressure :math:`g \rho_0 z`. ``reclaim_frazil``
(default ``.true.``) spends the standing bank on a warm surface layer
first. The last two act only with ``frazil_column``.

Column thermodynamics
~~~~~~~~~~~~~~~~~~~~~

Each category with ice runs a one-dimensional conduction and resize step
ported from SIS2: the **Winton (2000)** two-layer column, with enthalpy as
the prognostic. One simplification, a brine heat capacity equal to the ice
heat capacity, makes every temperature–enthalpy inversion an exact
closed-form quadratic. The Stefan melt problem is reproduced to under 1 %.
Shortwave is absorbed with SIS2's **CSIM4** optics (snow and ice albedo
with a melting reduction, Beer's-law penetration; delta-Eddington is not
ported); conduction is solved against the surface energy balance; ice then
grows or melts at the top and base and the layers are rebalanced.

The ocean warms the ice from below through the **basal heat flux**, the
full heat above freezing in the surface layer, uncapped and zero on
ice-free columns:

.. math::

   F_b \;=\; \rho\, c_p\, \max\!\bigl(0,\; T_{\mathrm{sfc}} - T_f\bigr)\,
     \frac{h_{\mathrm{sfc}}}{\Delta t_{\mathrm{therm}}} .

**Snow.** ``snowfall`` (kg/m²/s) accumulates as snow on ice; the share
falling on open water melts on contact and its latent heat and freshening
go to the ocean. New snow is added after the window's optics and
conduction, so its albedo and insulation act from the next window.
**Snow-ice flooding** (``snow_ice``, SIS2 ``SN2IC``) turns snow into ice
when its weight pushes the snow–ice interface below the waterline. It
exchanges nothing with the ocean, and the new ice keeps the snow's enthalpy
and zero salinity, so it is somewhat too cold and too fresh.

Ice-thickness distribution
~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``ncat > 1`` the ice is binned by thickness. After the thermodynamics
each thermodynamic step, a category whose mean thickness has crossed a bin
edge moves **all** of its area and mass into the neighbouring category,
merged by an area-weighted average. This is the scheme SIS2 actually ships
(not a Lipscomb (2001) linear remap, which the CICE scheme uses). The
thinnest category instead shrinks in area when it thins below its lower
edge.

The category lower edges default to SIS2's table,
1e-10, 0.1, 0.3, 0.7, 1.1, 1.5, 2.0, 2.5 m, extended by constant width
when ``ncat`` needs more. The top category has no upper bound. ``hlim``
overrides the table: give between 2 and ``ncat + 1`` strictly increasing
values with the first one positive, and the rest are extrapolated by
constant width, for example ``hlim = 1.0e-10, 0.2, 0.5, 1.0, 2.0``.

Transport
~~~~~~~~~

With ``transport = true`` the ice and snow are advected between columns
on each thermodynamic step, in ``adv_substeps`` sub-iterations. The scheme
is SIS2's default velocity-driven category transport: a PPM reconstruction
of the category-summed mass gives one face flux, which is split between
categories in proportion to their share, with snow on its own PPM solve.
Enthalpy and salinity ride along upwind. A ``compress_ice`` step then
removes any over-full cell by compacting categories; this is area
compaction, not ridging. ``roll_factor`` sets SIS2's thin-ice rolling
floor (0 disables it).

The velocity the transport uses comes from the EVP dynamics when
``dynamics = true``. Without dynamics it is **sampled from the ocean's
top-layer face velocities**, so the ice drifts with the surface current.
A conservation or positivity failure in the transport stops the run.

EVP dynamics
~~~~~~~~~~~~

``dynamics = true`` turns on the C-grid **elastic-viscous-plastic (EVP)**
rheology of Hunke and Dukowicz (1997), ported from SIS2, with the Hibler
(1979) ice strength and elliptical yield curve. It runs on every outer step,
independently of the thermodynamic cadence, in ``evp_sub_steps``
subcycles. The ice feels the wind stress, Coriolis, its internal stress and
a quadratic drag against the ocean's **top-layer** (``k = nz``) velocity.
An ice-free cell simply has zero strength. There is no sea-surface-tilt
term (the ice sees a flat sea surface), and landfast ice is not ported.

The rheology knobs are SIS2's: ``p0`` and ``c0`` (strength :math:`P^*`,
:math:`C^*`), ``ec`` (yield-curve axis ratio), ``cdw`` and ``rho_ocean``
(drag), ``del_sh_min_scale`` (viscosity floor) and ``tdamp`` (elastic
damping time). Three options default **off** to keep earlier results
bit-identical; SIS2 turns the first two on:

* ``cfl_trunc`` clips the final ice velocity to a transport CFL bound
  (SIS2 ``CFL_TRUNCATE``, 0.5 there); clips are logged as a warning, never
  an abort. ``cfl_trunc_dyn_its`` clips on every subcycle too.
* ``project_ci`` projects the concentration forward within the subcycles
  and recomputes the strength (SIS2 ``PROJECT_ICE_CONCENTRATION``).
* ``a_face_stress`` weights both the wind and the ice-ocean drag by the
  face concentration, so the ice–ocean momentum budget closes at every
  partial cover. The default form leaks :math:`(1-a)(\tau_a - \tau_{io})`
  per face in transients. SIS2 weights neither term.

``dynamics`` without ``transport`` is accepted with a warning: the velocity
then has no CFL backstop, and the mode is unvalidated.

**The CICE C-grid EVP on the SIS2 state.** ``[ocean.ice_dyn] dyn_scheme =
"cice_c"`` (default ``"sis2_c"``) replaces the SIS2 dynamics with the
CICE6 C-grid EVP while keeping the SIS2 thermodynamics and transport. It
adds the sea-surface tilt and the ocean surface current, reads the
``[ocean.ice_dyn]`` keys and the strength constants ``Pstar`` and ``Cstar``
of ``[ocean.ice_ridge]`` (not ``p0`` and ``c0``), and needs ``dynamics``,
``nghost >= 3`` and ``[ocean.ice_ridge] kstrength = 0``. It runs on any
rank count, a tripolar fold included.

SIS2 atmospheric forcing
------------------------

The ice surface sees the atmosphere through a linearised surface energy
balance :math:`SF(T) = sf_0 + (\partial SF/\partial T)\,T` (upward
positive), a downwelling shortwave and a snowfall rate. Two fillers supply
them.

**Scalar restoring (the default)** is a uniform, constant slab atmosphere,
:math:`SF(T) = \lambda\,(T - T_{\mathrm{air}})` with :math:`\lambda` =
``restore_lambda`` and :math:`T_{\mathrm{air}}` = ``air_temp``, plus
uniform ``sw_down`` and ``snowfall``. With ``restore_lambda = 0`` (the
default) the column feels only shortwave and the basal flux. It cannot
produce a seasonal cycle.

**A prescribed atmosphere** replaces it whenever
``[ocean.atm_forcing] enable`` is on (with ``[ocean.bulk_flux]
enable``, on a non-cartesian grid). The balance is linearised at 0 °C with
the Large and Yeager (2004, 2009) constant over-ice transfer coefficients
(:math:`C_D = C_H = C_E = 1.63\times10^{-3}`, no stability iteration), the
shortwave and snowfall are the JRA55-do ``rsds`` and ``prsn`` fields, and
the ocean's own bulk fluxes are weighted by the open-water fraction.

In either case the **wind stress** the ice feels is a snapshot of the
ocean's wind stress taken once at configure: it does not follow a
time-varying wind, and there is no ice-specific drag law.

SIS2 coupling to the ocean
--------------------------

**Salt.** Freezing seawater of salinity :math:`S` into ice that keeps a
bulk salinity of 4 psu rejects the difference as brine; melting reverses
it. It reaches the surface layer as a virtual salt flux,

.. math::

   Q_{\mathrm{salt}} \;=\; Q_{\mathrm{salt}}^{\mathrm{const}}
     \;+\; \frac{m_{\mathrm{net}}\,\bigl(S - S_{\mathrm{ice}}\bigr)}
                {\Delta t_{\mathrm{therm}}} ,

with :math:`m_{\mathrm{net}}` the net mass frozen (positive) or melted. The
ocean's volume is unchanged (a virtual-salt-flux ocean, the MOM6/SIS2
default).

**Heat.** The column's growth and melt exchange, net of the basal flux, is
added to the surface heat flux, then the shortwave transmitted through the
ice, once. The frazil latent heat is not added again: the frazil clamp
already credited it.

**Momentum** (only with ``dynamics``). Each face sees the wind and the ice
drag blended by the face concentration, and KPP and EPBL take their
friction velocity from the result:

.. math::

   \tau \;=\; (1 - a)\,\tau_a \;+\; a\,\tau_{io},
   \qquad a_u = \frac{m_{i-1,j}\,c_{i-1,j} + m_{i,j}\,c_{i,j}}
                     {m_{i-1,j} + m_{i,j}} ,

with :math:`m` the wet mask: the mean over the wet cells of the face, so a
coast or wall face takes the concentration of its one wet cell. A face
between two land cells keeps the wind. This is the blend of
``dyn_scheme = "sis2_c"``; ``"cice_c"`` and ``scheme = "cice"`` use the CICE
face concentration and leave no stress on a closed face.

Without ``dynamics`` the ocean sees the unmodified wind stress.

The constant ``[ocean.thermo]`` surface fluxes stay in
:math:`Q_{\mathrm{heat}}`/:math:`Q_{\mathrm{salt}}`; the ice terms are added
to them, not weighted by ice cover. With ``[ocean.forcing]
enable_components`` the same numbers arrive through the component set.
Under ``[ocean.eos] ts_convention = "cons_abs"`` the ice keeps potential
temperature and practical salinity and the conversion happens once at the
coupler. ``bound_salinity`` floors the top-layer salinity at
``min_salinity`` after the exchange; it is **non-conserving** (the salt it
creates is not in the budget).

SIS2 input reference
--------------------

``[ocean.ice]``:

=============================  ===========  ======================================================================
Knob                           Default      Meaning
=============================  ===========  ======================================================================
``enable``                     ``.false.``  Master switch for the whole component.
``scheme``                     ``"sis2"``   This scheme; ``"cice"`` selects the other.
``ncat``                       ``5``        Thickness categories (category 0 is open water); 1 is the lumped mode.
``hlim``                       unset        Category lower edges (m); unset uses the SIS2 table.
``nk_ice``                     ``2``        Ice layers per category (2 = Winton two-layer).
``air_temp``                   ``0.0``      Slab-atmosphere air temperature (°C), scalar forcing.
``restore_lambda``             ``0.0``      Restoring coefficient :math:`\partial SF/\partial T` (W/m²/K).
``sw_down``                    ``0.0``      Downwelling shortwave onto the ice (W/m²).
``snowfall``                   ``0.0``      Uniform snowfall rate (kg/m²/s).
``snow_ice``                   ``.false.``  Snow-ice flooding.
``frazil_column``              ``.false.``  Full-column frazil sweep (OM3 ``FRAZIL``).
``pressure_dependent_frazil``  ``.false.``  Freezing point at layer pressure; needs ``frazil_column``.
``reclaim_frazil``             ``.true.``   Spend the bank on a warm surface; only with ``frazil_column``.
``bound_salinity``             ``.false.``  Floor the top-layer salinity (non-conserving).
``min_salinity``               ``0.0``      Floor for ``bound_salinity`` (g/kg).
``transport``                  ``.false.``  Horizontal category transport.
``adv_substeps``               ``1``        Transport sub-iterations per call (SIS2 ``NSTEPS_ADV``).
``roll_factor``                ``1.0``      Thin-ice rolling floor (SIS2 ``SEA_ICE_ROLL_FACTOR``); 0 disables.
``dynamics``                   ``.false.``  C-grid EVP dynamics.
``evp_sub_steps``              ``432``      EVP subcycles per outer step (SIS2 ``NSTEPS_DYN``).
``p0``                         ``2.75e4``   Ice-strength :math:`P^*` (Pa).
``c0``                         ``20.0``     Ice-strength :math:`C^*`.
``ec``                         ``2.0``      Yield-curve axis ratio; 0 = cavitating fluid.
``cdw``                        ``3.24e-3``  Ice-ocean drag coefficient.
``rho_ocean``                  ``1030.0``   Drag reference density (kg/m³).
``del_sh_min_scale``           ``2.0``      Viscosity-floor scale.
``tdamp``                      ``-0.2``     Elastic damping time (>0 s, 0 auto, <0 fraction of the step).
``a_face_stress``              ``.false.``  Concentration-weighted wind and drag (momentum-conserving).
``cfl_trunc``                  ``0.0``      CFL ceiling on the final ice velocity; 0 disables.
``cfl_trunc_dyn_its``          ``.false.``  Also clip every subcycle; needs ``cfl_trunc > 0``.
``project_ci``                 ``.false.``  Project concentration within the subcycles.
=============================  ===========  ======================================================================

The generated map in ``docs/generated_nml_knobs.md`` is the authority if
this table and the code ever disagree.

SIS2 configuration refusals
---------------------------

Like the rest of the model, the sea ice fails loud at configure rather than
silently ignoring a knob. Under SIS2 in particular:

* ``transport`` needs ``enable``, ``ncat > 1`` and
  ``[ocean.thermo] enable_thermodynamics``.
* ``dynamics`` needs ``enable`` and every ``[ocean.bc]`` edge to be
  ``"wall"`` or ``"periodic"`` (the north edge may also be
  ``"tripolar_fold"``, which needs ``nghost >= 2``). Open, tidal, sponge,
  clamped and Chapman edges are refused. ``p0``, ``c0``, ``cdw``,
  ``rho_ocean`` and ``del_sh_min_scale`` must be positive, ``ec``
  non-negative.
* ``a_face_stress``, ``cfl_trunc > 0``, ``cfl_trunc_dyn_its`` and
  ``project_ci`` need ``dynamics``.
* ``snowfall > 0`` and ``snow_ice`` need ``enable`` and
  ``enable_thermodynamics``; ``frazil_column`` and ``hlim`` need
  ``enable``.
* ``[ocean.forcing] freshwater = "mass"`` is refused (the SIS2 coupler has
  no mass slot), and so is ``[ocean.psurf] ice_load``.
  ``freshwater = "virtual"`` is refused at ``ncat = 1`` and with
  ``snowfall`` non-zero, where the snow would be counted twice.
* ``[ocean.ice] ledger`` is refused.

The refusals that apply to either scheme are listed under
`Refused with either scheme`_.

SIS2 limitations
----------------

* **No ridging**: ``compress_ice`` thickens ice within its own category
  (SIS2 with ``DO_RIDGING = false``), so the thickness distribution and
  the EVP strength are biased under convergence.
* **No melt ponds** (summer melt biased low), **no lateral melt or
  floe-size effects** (marginal-ice-zone retreat biased).
* **No fresh-water mass exchange** and no ice load on the sea surface:
  the coupling is virtual salt only. Both need the CICE scheme.
* **Simple forcing**: a uniform slab unless a prescribed atmosphere is on,
  and a configure-time wind snapshot in every case.
* **Momentum leak at partial cover** unless ``a_face_stress`` is on.
* The ice drag and the transport sampler read the ocean's ``k = nz``
  velocity even when that layer has collapsed.


Initial conditions
==================

By default the run starts ice-free. ``[ocean.ice_ic]`` seeds an analytic
pack before the first step, under either scheme:

.. code-block:: toml

   [ocean.ice_ic]
      conc_config = "uniform"  # "zero" (default), "uniform" or "latitudes"
      h_ice = 2.0  # m, required > 0
      conc = 1.0  # "uniform" only

``"latitudes"`` covers everything poleward of ``arctic_edge`` and
``antarctic_edge`` (both default ±91°, i.e. no ice) and needs a
non-cartesian grid. ``t_ice`` must be below the freezing point at
``s_ice``, and snow needs ice under it. There is no file reader. On a warm
restart the ice IC is skipped (the restart replaces it), with a warning.

Under SIS2 the pack is binned straight into the thickness categories, so
the first ITD restore is a no-op, and with ``ncat = 1`` a uniform
concentration must be exactly 1. Under CICE each seeded cell gets one slab
of thickness ``h_ice`` and snow ``h_snow`` in the category that holds it,
with ``t_ice`` as the surface temperature and a linear profile down to the
freezing point at the base. The salinity follows the Bitz-Lipscomb
profile, so ``s_ice`` enters only the configure check on ``t_ice``.

The other keys are ``h_snow`` (0.0 m), ``t_ice`` (−4.0 °C), ``s_ice``
(4.0 psu), ``arctic_edge`` (91.0) and ``antarctic_edge`` (−91.0).


Refused with either scheme
==========================

Sea ice runs beside an ice-shelf cavity (the shelf is land to the ice;
see ``docs/CAPABILITIES_AND_LIMITATIONS.md``), but is mutually exclusive
with ``[ocean.psurf] in_eos``, and with the pseudo-salt tracer (``[ocean.tracers]
enable_pseudo_salt``). ``hfreeze > 0`` and ``[ocean.ice_ic] conc_config``
other than ``"zero"`` need ``[ocean.ice] enable``.

``./rdb --validate-only case.toml`` lists every refusal without running.


Parallel runs and restarts
==========================

The sea ice runs on the ocean's domain decomposition and halo width, and
under a tripolar north fold its fields cross the fold through the same
machinery as the ocean prognostics.

**SIS2.** The category state, flux fields, EVP velocity and the blended
surface stress are halo-exchanged, on any process grid. A decomposed run is
**bit-identical** to the single-rank run, including under a tripolar fold
split east–west; the decomposition test covers sea ice with and without EVP
and transport, with a mid-run checkpoint and resume. Restarts are bitwise,
on one rank and decomposed, including the EVP stresses and the exact
blended surface stress.

**CICE.** The whole step (ocean import, atmosphere, thermodynamics and ITD,
EVP, transport, ridging, hand-off, checkpoint and resume) runs on any rank
count on walls, periodic edges and the tripolar fold. It is bit-identical
to one rank on every split tested at 2 and 4 ranks, with the uniform and
the prescribed atmosphere and with the ledger on and off. Every stop decision
is taken on a reduced value, so all ranks stop together. Not covered by a
test: GPU and MPI together, and a SIS2 checkpoint converted on several
ranks.

A CICE restart is bitwise on the same rank count, the window-mean averager
and the ledger included. Two other starts are accepted:

* **A SIS2 checkpoint** is converted once into the CICE state. It must have
  been written with the input's ``ncat`` and ``nk_ice``; its layers are
  remapped to ``nilyr`` and its categories re-binned to the CICE bounds.
  Mass is conserved exactly and layer temperature is preserved, so the heat
  content changes; the log reports the change. Later checkpoints are CICE
  checkpoints only.
* **An ocean-only checkpoint** cold-starts the ice from ``[ocean.ice_ic]``.

A partial or mismatched set of ice variables is refused. As for the ocean,
per-rank restarts resume on the same decomposition only, and the
``restart.nc`` of ``[output] use_io_server`` on any.


Diagnostics
===========

With ``[ocean.ice] enable`` the default output gains a set of
two-dimensional sea-ice fields named after CICE's history fields, so
notebooks written for ACCESS-OM3 output read the same names. They are
time means over the output interval. Add or remove fields with
``[ocean.diag] diags`` (``name`` to add, ``name:off`` to drop); the full
catalogue and the selection syntax are on :doc:`diagnostics`.

=============  ======  ============  =====================================================================
Name           Units   Registered    Meaning
=============  ======  ============  =====================================================================
``aice``       1       ice           Ice area fraction (concentration).
``hi``         m       ice           Grid-mean (effective) ice thickness: ice mass over ice density.
``hs``         m       ice           Grid-mean snow thickness.
``Tsfc``       °C      ice           Surface temperature; the definition differs by scheme (below).
``congel``     cm/day  ice + thermo  Basal (congelation) growth rate.
``frazil``     cm/day  ice + thermo  Frazil growth rate.
``snoice``     cm/day  ice + thermo  Snow-ice formation rate.
``meltt``      cm/day  ice + thermo  Top ice melt rate (snow melt excluded).
``meltb``      cm/day  ice + thermo  Basal ice melt rate.
``meltl``      cm/day  ice + thermo  Lateral melt rate. Always zero under SIS2, which has no lateral melt.
``dvidtt``     cm/day  ice + thermo  Thermodynamic volume tendency.
``ice_conc``   1       opt-in        Alias of ``aice`` (a former default name).
``ice_thick``  m       opt-in        Alias of ``hi`` (a former default name).
``ice_speed``  m/s     opt-in        Ice drift speed at the cell centre.
``ice_u``      m/s     opt-in        Ice velocity, grid x component, at the cell centre.
``ice_v``      m/s     opt-in        Ice velocity, grid y component, at the cell centre.
``uvel``       m/s     opt-in        Alias of ``ice_u``.
``vvel``       m/s     opt-in        Alias of ``ice_v``.
=============  ======  ============  =====================================================================

"ice" means registered by default whenever ``[ocean.ice] enable`` is
on; "ice + thermo" also needs ``[ocean.thermo] enable_thermodynamics``;
"opt-in" fields appear only when named in ``diags``. All are 2-D.

**Under SIS2** the rates are the masses formed or lost over each
thermodynamic window divided by the window length and the ice density,
then averaged over the output interval, and ``dvidtt = congel + frazil +
snoice - meltt - meltb``. ``Tsfc`` is the ice-area-weighted surface
temperature with the open water counted at the freezing point, a
cell-mean quantity. The dynamical volume tendency (CICE ``dvidtd``) is not
provided.

**Under CICE** the same names follow CICE's definitions, per grid-cell
area, built from each ice step and averaged over the output interval; the
first window after a resume is partial. ``meltl`` carries the lateral melt,
and the volume identity ``dvidtt = congel + frazil + snoice - meltt -
meltb - meltl + evapi_ai*1000/rhoi`` closes to round-off. ``Tsfc`` is
CICE's: the ice-area mean of the category surface temperature, with the
freezing point only where there is no ice. The set gains:

* ``melts`` (snow melt, cm/day of snow), ``dvidtd`` (cm/day), and
  ``daidtt``, ``daidtd`` (%/day): the thermodynamic and dynamic tendencies;
* ``albsni`` (%), an ice-area-weighted albedo snapshot. Its window mean is
  not a physical albedo; form ``1 - mean(fswabs_ai)/mean(fswdn_ai)``
  instead;
* the cell-weighted fluxes ``fswdn_ai``, ``fswabs_ai``, ``fswthru_ai``,
  ``flwup_ai``, ``fsens_ai``, ``flat_ai``, ``fhocn_ai`` (W m\ :sup:`-2`)
  and ``fsalt_ai`` (kg m\ :sup:`-2` s\ :sup:`-1`), with CICE's signs;
* ``fresh_ai``, ``evap_ai``, ``evapi_ai`` and ``evaps_ai`` (cm/day water
  equivalent, ``evap_ai = evapi_ai + evaps_ai``). ``fresh_ai`` includes the
  rain that falls through the ice, so with the prescribed atmosphere and
  ``freshwater = "none"`` it is not the ocean's fresh-water input.

CICE's ``albice`` is not provided. The definitions and signs are in the
docstring of ``rdb_ocean_diag_ice_cice``.

.. note::

   ``ice_u``, ``ice_v``, ``uvel`` and ``vvel`` are the face velocities
   averaged to the cell centre along the model grid's own axes. CICE's
   ``uvel``/``vvel`` are B-grid corner values, so the staggering differs.

The console status line also gains an ice line with the ocean-area mean
concentration and thickness, for example:

.. code-block:: text

       Ice  : conc  0.4213  thick    0.8127 m  (ocean-area mean)

With ``[ocean.ice] ledger`` the CICE scheme adds the ledger line (see
`The conservation ledger`_). ``docs/CAPABILITIES_AND_LIMITATIONS.md`` and
``docs/CLOSURE_MATRIX.md`` (sections "Sea ice") carry the per-feature status
and the tests behind each piece.


Provenance and references
=========================

The SIS2 scheme follows SIS2, and its numerics are the SIS2 developers'
work. The CICE scheme follows CICE6 and Icepack, and its numerics are the
CICE Consortium's work. Roundabout's contribution is the port. Where SIS2
or CICE has a runtime parameter for a knob, the tables above name it or
use its name. Deliberate divergences are documented in the module
docstrings, rendered in the API documentation.

The SIS2 physics comes from:

* Winton (2000) — the two-layer column thermodynamics and resize step.
* Hunke and Dukowicz (1997) — the elastic-viscous-plastic rheology.
* Hibler (1979) — the ice strength, elliptical yield curve and momentum
  balance.
* Thorndike, Rothrock, Maykut and Colony (1975), *J. Geophys. Res.* 80,
  4501-4513, and Bitz, Holland, Weaver and Eby (2001), *J. Geophys. Res.*
  106, 2441-2463 — the thickness-distribution discretisation.
* Hunke et al. (2015), the CICE v5 user guide — melt-energy accounting and
  layer rebalancing.
* Leppäranta (1983), *Nordic Hydrology* 14, 59-70, and Fichefet and
  Morales Maqueda (1997), *J. Geophys. Res.* 102, 12609-12646 — snow-ice
  flooding.
* Large and Yeager (2004, 2009) — the over-ice bulk transfer coefficients.

The CICE physics comes from:

* Bitz and Lipscomb (1999), *J. Geophys. Res.* 104, 15669 — the vertical
  thermodynamics and new ice.
* Briegleb et al. (2004), NCAR/TN-463+STR — the CCSM3 shortwave.
* Lipscomb (2001), *J. Geophys. Res.* 106, 13989 — the linear
  thickness-distribution remap.
* Lipscomb et al. (2007), *J. Geophys. Res.* 112, C03S91, and Rothrock
  (1975), *J. Geophys. Res.* 80, 4514 — ridging and ice strength.
* Steele (1992), *J. Geophys. Res.* 97, 17729 — lateral melt.
* Hunke and Dukowicz (1997), Bouillon et al. (2013) and Lemieux et al.
  (2024) — the C-grid EVP.
* Dukowicz and Baumgardner (2000), *J. Comput. Phys.* 160, 318, and
  Lipscomb and Hunke (2004), *Mon. Wea. Rev.* 132, 1341 — incremental
  remapping.

The frazil options and the salinity floor follow ACCESS-OM3. See
:doc:`references` for the acknowledgement of MOM6, SIS2 and CICE and their
licensing, and :doc:`parameterizations` for the ocean-side closures the
ice feeds (KPP, EPBL, shortwave penetration).
