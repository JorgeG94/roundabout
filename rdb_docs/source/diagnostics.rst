.. _diagnostics:

-----------
Diagnostics
-----------

.. contents::
   :local:

This page lists every diagnostic field Roundabout can write and explains how
to choose them. :ref:`running_simulations` has the short version, under
"Output and diagnostics". This page is the full catalogue.

Roundabout reports in two places:

* the **diagnostic stream**: NetCDF files, one per rank, configured by
  ``[ocean.diag]``;
* the **console status line**: conservation and stability numbers printed to
  the log every ``[logging] status_interval``.

There are also some log-only forensic probes, covered at the end.


Quick start
===========

.. code-block:: toml

   [time]
      time_unit = "day"

   [ocean.diag]
      enabled = true
      filename = "tasman"
      dt_out = 1.0  # in time_unit: one frame per day
      diags = "KE:off  vorticity_z  temperature:6h:max  transport_x:mean"

   [output]
      output_dir = "./out_tasman"
      compress_output = true
      compress_level = 1

This writes the default set without ``KE``. It adds a daily snapshot of
``vorticity_z``, a 6-hourly maximum of ``temperature`` and a daily mean of
``transport_x``. Rank ``r`` writes ``./out_tasman/tasman_rank_<r>.nc``, with
the rank number zero-padded to six digits.

.. note::

   Diagnostics are **on by default** (``enabled = true``), and the default
   cadence is ``dt_out = 3600`` **in your** ``time_unit``. With
   ``time_unit = "day"`` that is one frame every 3600 days. Set ``dt_out``
   explicitly. The model warns when ``dt_out`` is longer than ``t_end``.


Choosing what is written
========================

The default set
---------------

When ``diags`` is empty (the default), the model registers the **canonical
set**. It always includes:

``SSH``, ``temperature``, ``salinity``, ``u``, ``v``, ``KE``

It also includes every canonical field whose feature is switched on:

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Fields added
     - When this is on
   * - ``age``
     - ``[ocean.tracers] enable_ideal_age``
   * - ``pseudo_salt``, ``pseudo_salt_diff``
     - ``[ocean.tracers] enable_pseudo_salt``
   * - ``MLD_EPBL``, ``Kd_EPBL``
     - ``[ocean.epbl] enable``
   * - ``Kd_KSHEAR``
     - ``[ocean.kappa_shear] enable``
   * - ``Kd_TIDAL``
     - ``[ocean.tidal_mixing] enable``
   * - ``Kd_BBL``
     - ``[ocean.bbl_mixing] enable``
   * - ``aice``, ``hi``, ``hs``, ``Tsfc``
     - ``[ocean.ice] enable``
   * - ``congel``, ``frazil``, ``snoice``, ``meltt``, ``meltb``, ``meltl``,
       ``dvidtt``
     - ``[ocean.ice] enable`` and ``[ocean.thermo]
       enable_thermodynamics`` (default on)
   * - ``atm_tas`` … ``atm_cosz`` (ten fields)
     - ``[ocean.atm_forcing] enable`` (NetCDF build)
   * - ``no3``, ``phy``, ``phyfe``, ``o2``, ``zoo``, ``zoofe``, ``det``,
       ``detfe``, ``caco3``, ``dic``, ``alk``, ``fe``, ``pchl``
     - ``[ocean.wombatlite] enable``

Every other field in the catalogue is **opt-in**: it is written only if you
name it in ``diags``. That covers the derived fields, the 2-D ``SST`` and
``SSS``, the ``ice_conc`` and ``ice_thick`` aliases, and the sea-ice drift
fields.

The ``diags`` selection list
----------------------------

``[ocean.diag] diags`` is a single string of **entries**. Separate entries
with spaces or commas. The string can hold 8192 characters, about 250 entries;
the output list of ACCESS-OM3 has about 90. Each entry has the form::

   name[:attribute[:attribute...]]

* ``name`` is a catalogue name. It is **case-sensitive**: ``SSH`` and ``KE``
  are upper case, ``vorticity_z`` is lower case. Fields with a MOM6 or CMOR
  short name also have a readable one (see `Readable names`_).
* Attributes are case-insensitive and can come in any order. Each one sets one
  of the following:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Attribute
     - Effect
   * - ``off``
     - Do not register this field. Use it to drop a field from the default
       set. On an opt-in name that was not requested, it does nothing.
   * - ``instant`` / ``mean`` / ``max`` / ``min`` / ``integral``
     - Time operation (see `Time operations and cadence`_).
   * - ``<n>s`` / ``<n>m`` / ``<n>h`` / ``<n>d``
     - Cadence for this field only, overriding ``dt_out``. ``<n>`` is a
       positive **integer**, and ``m`` means **minutes**. The cadence is in
       absolute units and does not depend on ``time_unit``. ``1.5d`` is
       rejected; write ``36h``.
   * - ``monthly``
     - One frame per calendar month. Needs ``[time] start_date``.
   * - ``layer`` / ``z`` / ``zstar`` (or ``z*``) / ``sigma`` / ``density``
       (or ``rho``)
     - Output vertical grid for this field, overriding ``vgrid``. 2-D fields
       ignore it. Note the per-field spelling ``z``: the global ``vgrid``
       knob spells the same grid ``z_fixed``.
   * - ``as=<output name>``
     - Name of this output in the file. A field that is listed more than once
       needs it on every entry after the first. The name is a letter followed
       by letters, digits or underscores, at most 63 characters, and keeps its
       case.

Examples:

.. code-block:: fortran

   diags = "SSH:1d  temperature:1d  u:off  v:off  KE:off  vorticity_z:1d"
   diags = "temperature:z:mean  salinity:z:mean  umo:density:1d"
   diags = "aice:6h  hi:6h  ice_speed:6h:mean"
   diags = "vmo:density:monthly:mean  vmo:z:monthly:mean:as=vmo_z"

A long list can be split over several lines with ``"""``. **Every line must end
in a backslash**, which joins the lines; a line break inside the value is
refused:

.. code-block:: toml

   [ocean.diag]
      diags = """\
         SST:1d  SSS:1d  zos:1d \
         temperature:z:monthly:mean  salinity:z:monthly:mean \
         umo:density:monthly:mean  vmo:density:monthly:mean \
         total_hfds:1d:mean  masso:1d \
         """

What happens to each entry:

* A **canonical** name changes that field's time operation, cadence or grid,
  or removes it with ``off``.
* A **derived** name (one not in the canonical set) registers that field.
  Derived fields default to ``instant``. Unless you give attributes, they use
  ``dt_out`` and ``vgrid``.
* A canonical name whose feature is off is **not** registered. The run goes
  ahead and logs a warning that names the switch to check. The exception is
  the 13 WOMBAT-lite tracers: naming one with ``[ocean.wombatlite] enable``
  off is refused at configure.
* A derived name whose prerequisite is off (for example an ice-shelf cavity
  field, a surface flux without ``[ocean.forcing] enable_components``, or
  ``Ahh`` without a biharmonic viscosity) is a **configure-time error** that
  names the setting to change. So is a WOMBAT-lite field whose part is off. A
  plane of missing values could otherwise end up in a figure looking like a
  real result.
* An unknown name, or an unknown attribute, stops the run at configure time.
  The error lists the valid names.

Time operations and cadence
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 14 50 36

   * - Operation
     - What is written each frame
     - Time stamp
   * - ``instant``
     - A snapshot, taken only on the step the cadence fires.
     - End of the window
   * - ``mean``
     - Average over the window, weighted by ``dt``. Sampled every step.
     - Centre of the window
   * - ``max`` / ``min``
     - Running maximum or minimum for each cell over the window. Sampled
       every step.
     - End of the window
   * - ``integral``
     - :math:`\sum(\text{sample} \cdot \Delta t)` over the window, not divided
       by the window length. Use it to close a budget. The ``units``
       attribute is **not** multiplied by seconds.
     - Centre of the window

Default operations:

* ``SSH`` is ``instant``.
* Every other canonical field is ``mean``.
* Every derived field is ``instant``.

Every field keeps its own window. A window starts at registration and closes
when the time accumulated in it reaches the field's cadence. The first frame
is therefore at :math:`t = \text{cadence}`, and the initial condition is not
written.

Fields with a time operation other than ``instant`` are filled and folded in
**every step** on the device. That costs GPU time even between frames.
``instant`` fields cost nothing between frames.

A cell that is missing in any sample of a window is missing in that frame, for
every operation above except ``instant`` (see `Layout`_).


Output vertical grids
=====================

3-D fields are computed on the model layers. You can write them on that grid
or remap them conservatively onto another vertical grid when they are output.
For a ``mean``, ``max``, ``min`` or ``integral`` field, the remap runs every
step, so the average is formed on the output grid.

.. list-table::
   :header-rows: 1
   :widths: 14 30 56

   * - Grid
     - Levels knob
     - Meaning of the levels
   * - ``layer``
     - None
     - Native model layers. **Index 1 is the bed and index nz is the
       surface** (the model's bottom-up convention).
   * - ``z_fixed`` (``:z``)
     - ``z_levels`` + ``n_z_levels``, which must be set
     - Bottom-interface depths in metres, positive down, shallow to deep,
       measured from the top of the water column. The surface interface at
       0 is implicit, so do not list it.
   * - ``sigma``
     - ``sigma_levels`` + ``n_sigma_levels``. Without them, ``nz`` uniform
       levels are used.
     - Cumulative fractions of the column depth, 0 to 1, shallow to deep.
   * - ``zstar``
     - ``zstar_levels`` + ``n_zstar_levels``. Without them, ``nz`` uniform
       levels are used.
     - Reference interface depths in metres, shallow to deep. Each column's
       grid is stretched by the ratio of the column depth to the deepest
       level. With uniform levels this grid is identical to ``sigma``. It only
       differs when you give a non-uniform (for example, fine-near-surface)
       reference.
   * - ``density``
     - ``rho_levels`` + ``n_rho_levels``, which must be set and must
       increase strictly
     - Target potential densities in kg m\ :sup:`-3`, light to dense. The
       potential density is taken at ``[vcoord] rho_ref_pressure``
       (default :math:`2\times10^7` Pa).

On every **remapped** grid, output index 1 is the **shallowest** (or
lightest) cell. That is the opposite of native layers. The file has no
vertical coordinate variable, so keep your level list with the output.

All ``density`` outputs of a step share one search for the depths of the
density classes, so a second field on the same classes costs much less than the
first. This holds for the ``pcm``, ``plm`` and ``ppm`` schemes; ``ppm_h4``
repeats the search for every field.

You can give at most 128 levels per list (the input's storage bound,
``MAX_OCEAN_DIAG_Z_LEVELS``).

The remap redistributes thickness-integrated fields (``umo``, ``vmo``) so the
column sum is preserved. It averages every other field. The reconstruction is
set by ``diag_remap_scheme``:

* ``pcm``, ``plm``, ``ppm`` (the default) and ``ppm_h4`` work.
* ``pqm`` is accepted by the input but has no diagnostic mapping. It
  silently falls back to PLM, so do not use it here.

Cells below the bottom of a shallow column read **0** by default. Set
``mask_vanished_layers = true`` to write the missing value there instead.
That applies to every grid except ``density``.


Catalogue
=========

Every field is written on the horizontal grid of the cell centres (T cells).
The **Shape** column uses these terms:

* **2-D**: one value per column.
* **layer**: one value per model layer, before any remap.
* **interface**: one value per layer, taken at the layer's **bottom**
  interface. The surface interface is dropped.
* **global**: one number for the whole ocean (see `Derived: global scalars`_).
  An output grid has no effect on it.
* **u face** / **v face**: the value on the cell's west / south face, written
  as it is. The eastmost / northmost face of the domain has no slot and is
  not written.

Other fields that live on faces or corners are averaged to the cell centre,
and the table says so.

Core ocean state (always registered)
------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 16 10 10 64

   * - Name
     - Units
     - Shape
     - Meaning
   * - ``SSH``
     - m
     - 2-D
     - Sea-surface height: total column thickness minus bathymetry depth.
       Default ``instant``.
   * - ``temperature``
     - degC
     - layer
     - Potential temperature. Under ``[ocean.eos] ts_convention =
       "cons_abs"`` it is conservative temperature, with the CF metadata to
       match.
   * - ``salinity``
     - psu
     - layer
     - Practical salinity. Under ``ts_convention = "cons_abs"`` it is
       absolute salinity in ``g kg-1``.
   * - ``SST``
     - degC
     - 2-D
     - **Opt-in.** Sea-surface temperature: the temperature of the first live
       layer at or below the column top (the layer surface fluxes land on),
       NaN on land and in a fully dry column. Same convention as
       ``temperature`` (conservative temperature under ``cons_abs``). A daily
       ``SST`` costs ``1/nz`` of a daily 3-D ``temperature``, so long runs can
       write daily surface maps with monthly 3-D means.
   * - ``SSS``
     - psu
     - 2-D
     - **Opt-in.** Sea-surface salinity, the same rule as ``SST``; absolute
       salinity in ``g kg-1`` under ``cons_abs``.
   * - ``u``
     - m s-1
     - layer
     - Eastward velocity, the 2-point average of the u faces.
   * - ``v``
     - m s-1
     - layer
     - Northward velocity, the 2-point average of the v faces.
   * - ``KE``
     - m2 s-2
     - layer
     - Kinetic energy per unit mass,
       :math:`\tfrac14(u_W^2+u_E^2+v_S^2+v_N^2)`. This is the C-grid
       stencil the Coriolis kinetic-energy term uses.

Passive tracers
---------------

.. list-table::
   :header-rows: 1
   :widths: 16 8 8 46 22

   * - Name
     - Units
     - Shape
     - Meaning
     - Requires
   * - ``age``
     - s
     - layer
     - Ideal age of sea water.
     - ``[ocean.tracers] enable_ideal_age``
   * - ``pseudo_salt``
     - psu
     - layer
     - The pseudo-salt verification tracer (Shao 2016).
     - ``[ocean.tracers] enable_pseudo_salt``
   * - ``pseudo_salt_diff``
     - psu
     - layer
     - ``pseudo_salt`` minus salinity: how far the passive-tracer transport
       has drifted from the active-tracer transport.
     - ``[ocean.tracers] enable_pseudo_salt``

Vertical-mixing closures
------------------------

Each ``Kd_*`` field below is a **single closure's own contribution**. For the
total diffusivity that is actually applied to temperature, see
``Kd_interface`` in `Derived: transports, stress and total mixing`_.

.. list-table::
   :header-rows: 1
   :widths: 14 9 11 40 26

   * - Name
     - Units
     - Shape
     - Meaning
     - Requires
   * - ``MLD_EPBL``
     - m
     - 2-D
     - Depth of the EPBL active mixing layer.
     - ``[ocean.epbl] enable``
   * - ``Kd_EPBL``
     - m2 s-1
     - interface
     - EPBL diffusivity.
     - ``[ocean.epbl] enable``
   * - ``Kd_KSHEAR``
     - m2 s-1
     - interface
     - Kappa-shear diffusivity.
     - ``[ocean.kappa_shear] enable``
   * - ``Kd_TIDAL``
     - m2 s-1
     - interface
     - Internal-tide (tidal mixing) diffusivity.
     - ``[ocean.tidal_mixing] enable``
   * - ``Kd_BBL``
     - m2 s-1
     - interface
     - Law-of-the-wall bottom-boundary-layer diffusivity.
     - ``[ocean.bbl_mixing] enable``

Sea ice
-------

These fields need ``[ocean.ice] enable``. They follow CICE's history
names, and all are 2-D at the cell centre. See :doc:`sea_ice` for the model
behind them.

.. list-table::
   :header-rows: 1
   :widths: 13 10 49 28

   * - Name
     - Units
     - Meaning
     - Registered
   * - ``aice``
     - 1
     - Total ice concentration, 0 to 1.
     - Default when ice is on
   * - ``hi``
     - m
     - Grid-cell mean ice thickness: ice mass divided by ice density. This is
       the effective thickness, not the floe thickness, so the field has no
       CF ``standard_name``.
     - Default when ice is on
   * - ``hs``
     - m
     - Grid-cell mean snow thickness.
     - Default when ice is on
   * - ``Tsfc``
     - degC
     - Aggregate surface temperature: the ice-area-weighted mean of the skin
       temperatures for each category. The open-water share of the cell is
       counted at the seawater freezing point.
     - Default when ice is on
   * - ``ice_conc``
     - 1
     - Alias of ``aice``.
     - Only when named
   * - ``ice_thick``
     - m
     - Alias of ``hi``.
     - Only when named
   * - ``congel``
     - cm/day
     - Basal congelation growth rate.
     - Default, needs thermodynamics
   * - ``frazil``
     - cm/day
     - Frazil growth rate.
     - Default, needs thermodynamics
   * - ``snoice``
     - cm/day
     - Rate of snow-ice formation by flooding.
     - Default, needs thermodynamics
   * - ``meltt``
     - cm/day
     - Top melt rate of ice, not counting snow melt.
     - Default, needs thermodynamics
   * - ``meltb``
     - cm/day
     - Basal melt rate of ice.
     - Default, needs thermodynamics
   * - ``meltl``
     - cm/day
     - Lateral melt rate. Always 0 under ``scheme = "sis2"``, which has no
       lateral melt (the name exists so tools expecting CICE names find it);
       filled under ``scheme = "cice"``.
     - Default, needs thermodynamics
   * - ``dvidtt``
     - cm/day
     - Thermodynamic ice-volume tendency:
       ``congel + frazil + snoice - meltt - meltb``. This is not the dynamic
       tendency.
     - Default, needs thermodynamics

Under ``scheme = "sis2"`` the rates are window masses from the most recent
thermodynamic interval, converted to cm/day. Under ``scheme = "cice"`` the
same names follow CICE's definitions, built from each ice step, and the set
gains ``melts``, ``dvidtd``, ``daidtt``, ``daidtd``, ``albsni`` and the
``_ai`` fluxes; :doc:`sea_ice` lists them. Land and halo cells are NaN.

The **ice drift** fields are opt-in derived fields. They are not gated: with
ice off they are written as zeros.

.. list-table::
   :header-rows: 1
   :widths: 14 10 76

   * - Name
     - Units
     - Meaning
   * - ``ice_speed``
     - m s-1
     - Ice drift speed :math:`|\mathbf{u}_{ice}|`, with face pairs averaged
       to the cell centre.
   * - ``ice_u``
     - m s-1
     - Eastward ice velocity, averaged to the cell centre.
   * - ``ice_v``
     - m s-1
     - Northward ice velocity, averaged to the cell centre.
   * - ``uvel``
     - m s-1
     - Alias of ``ice_u``. CICE's ``uvel`` is on B-grid corners, but this one
       is at the cell centre.
   * - ``vvel``
     - m s-1
     - Alias of ``ice_v``, staggered the same way as ``uvel``.

The console also prints a sea-ice line (see `Console status line`_).

Prescribed atmosphere
---------------------

These fields need ``[ocean.atm_forcing] enable`` and a NetCDF build. They
are the prescribed forcing fields copied through as they are, all 2-D.

.. list-table::
   :header-rows: 1
   :widths: 16 14 70

   * - Name
     - Units
     - Meaning
   * - ``atm_tas``
     - K
     - 2 m air temperature.
   * - ``atm_huss``
     - 1
     - 2 m specific humidity.
   * - ``atm_uas``
     - m s-1
     - 10 m eastward wind.
   * - ``atm_vas``
     - m s-1
     - 10 m northward wind.
   * - ``atm_psl``
     - Pa
     - Sea-level pressure.
   * - ``atm_rlds``
     - W m-2
     - Downwelling longwave radiation.
   * - ``atm_rsds``
     - W m-2
     - Downwelling shortwave radiation: the final field after any shaping by
       the solar zenith angle.
   * - ``atm_prra``
     - kg m-2 s-1
     - Rainfall flux.
   * - ``atm_prsn``
     - kg m-2 s-1
     - Snowfall flux.
   * - ``atm_cosz``
     - 1
     - Cosine of the solar zenith angle. It stays 0 under
       ``sw_interp = "linear"``, which never computes it.

Biogeochemistry (WOMBAT-lite)
-----------------------------

With ``[ocean.wombatlite] enable`` the 13 tracers (``no3 phy phyfe o2 zoo
zoofe det detfe caco3 dic alk fe pchl``, mol kg-1, layer) are canonical: they
are written by default, and naming one in ``diags`` sets its time operation,
cadence or grid (``no3:mean dic:z``) or drops it (``:off``).

The 32 further fields of ACCESS-OM3's WOMBAT-lite diagnostic table are
**opt-in**, under OM3's names and units: each is registered only when ``diags``
names it, and only when the part of ``[ocean.wombatlite]`` that computes it is
on; otherwise the name is refused at configure. Rates are per kg of seawater and
per second, as positive magnitudes of the budget terms.

.. list-table::
   :header-rows: 1
   :widths: 34 16 10 40

   * - Names
     - Units
     - Shape
     - Requires
   * - ``npp3d``, ``zsp3d``, ``phygrow``, ``phymorl``, ``phymorq``,
       ``pchl_mu``, ``phy_dfeupt``, ``zoograzphy``, ``zoograzdet``,
       ``detremi``, ``fesources``, ``fesinks``
     - mol kg-1 s-1
     - layer
     - ``sources``
   * - ``phy_mu``
     - s-1
     - layer
     - ``sources``
   * - ``phy_lpar``, ``phy_lnit``, ``phy_lfer``, ``pic2poc``, ``omega_cal``,
       ``omega_ara``
     - 1
     - layer
     - ``sources``
   * - ``zooeps``
     - m6 mmol-2 s-1
     - layer
     - ``sources``
   * - ``htotal``
     - mol kg-1
     - layer
     - ``sources``
   * - ``radbio``
     - W m-2
     - layer
     - ``sources``
   * - ``zeuphot``
     - m
     - 2-D
     - ``sources``
   * - ``det_vmove``, ``caco3_vmove``
     - m s-1
     - layer
     - ``sinking``
   * - ``det_sediment``, ``detfe_sediment``, ``caco3_sediment``
     - mol m-2
     - 2-D
     - ``sinking``
   * - ``pco2``
     - uatm
     - 2-D
     - ``gas_exchange``
   * - ``dic_stf``, ``o2_stf``
     - mol m-2 s-1
     - 2-D
     - ``gas_exchange``
   * - ``dic_csurf``
     - mol kg-1
     - 2-D
     - ``gas_exchange``

The meaning of each field is in the table of ``docs/REFERENCE.md`` ("WOMBAT-lite
diagnostics"), and the names, units and long names come from one catalogue,
``src/bgc/rdb_wombatlite_diags.F90``. Points to keep in mind:

* ``npp3d``, ``zsp3d``, ``fesources`` and ``fesinks`` are the mean rate over the
  source call; every other rate is the last ecosystem sub-step's value, as OM3
  sends it. ``htotal``, ``omega_*``, ``radbio`` and ``zeuphot`` are those of the
  start-of-call light and carbonate solve.
* ``dic_stf`` is OM3's ``stf``: the air-sea CO2 flux plus the runoff load and the
  virtual flux when those are on. Fluxes are positive into the ocean and sinking
  speeds positive downward.
* With no process rate requested the ecosystem step runs a separately compiled
  plain kernel and allocates no rate slab, so the diagnostics cost nothing; the
  model state is bitwise the same either way.
* The work fields behind these diagnostics are not restart state. With
  ``dt_therm_ratio > 1``, a ``:mean`` window that contains the first thermo
  interval after a cold start or a restart averages zeros for the steps before
  the first source call.
* A layer or column with no water reads NaN.
* The files are Roundabout's own: per rank, layers bottom-up, with no ``zl`` or
  ``e`` coordinate. An OM3 evaluation script needs a merge, a flip of the
  vertical axis and a rename first.

The physics behind each field is on :doc:`biogeochemistry`.

Derived: ocean state and dynamics
---------------------------------

These fields are opt-in and need no other switch.

.. list-table::
   :header-rows: 1
   :widths: 16 10 10 64

   * - Name
     - Units
     - Shape
     - Meaning
   * - ``h_layer``
     - m
     - layer
     - Layer thickness.
   * - ``rho_layer``
     - kg m-3
     - layer
     - Layer in-situ density from the equation of state. Vanished layers are
       NaN.
   * - ``vorticity_z``
     - s-1
     - layer
     - Relative vorticity :math:`\zeta = \partial_x v - \partial_y u`. It is
       the model's own corner vorticity, including the free-slip or no-slip
       treatment, averaged from the four corners to the cell centre. Land
       cells carry the missing value.
   * - ``ke_total``
     - m3 s-2
     - 2-D
     - Depth-integrated kinetic energy, :math:`\sum_k \tfrac12 h_k
       (u_c^2+v_c^2)`.
   * - ``transport_x``
     - m2 s-1
     - 2-D
     - Depth-integrated eastward transport, :math:`\sum_k h_k u_c`, at the
       cell centre.
   * - ``transport_y``
     - m2 s-1
     - 2-D
     - Depth-integrated northward transport, at the cell centre.
   * - ``mld_density``
     - m
     - 2-D
     - Mixed-layer depth from a density threshold of 0.03 kg m\ :sup:`-3`
       relative to the top live layer (de Boyer Montégut 2004). A column with
       no crossing reports its full depth.
   * - ``temperature_pt``
     - degC
     - layer
     - Potential temperature :math:`\theta`. Under ``cons_abs`` it is
       converted from conservative temperature and absolute salinity.
       Otherwise it is a copy of ``temperature``.
   * - ``salinity_sp``
     - 1e-3
     - layer
     - Practical salinity. Under ``cons_abs`` it is converted from absolute
       salinity. Otherwise it is a copy of ``salinity``.

Derived: transports, stress and total mixing
--------------------------------------------

These fields are opt-in and need no other switch, except ``uhGM`` and
``vhGM``. Their names follow MOM6/CMOR so that output can be compared with ACCESS-OM3.

.. list-table::
   :header-rows: 1
   :widths: 14 9 12 65

   * - Name
     - Units
     - Shape
     - Meaning
   * - ``umo``
     - kg s-1
     - layer, u face
     - Layer mass transport through the west face:
       :math:`\rho_0 \times` the volume flux that continuity uses. This is
       the flux from the **last** continuity call of the step, not a mean
       over the step's stages. When remapped, the column sum is preserved.
   * - ``vmo``
     - kg s-1
     - layer, v face
     - The same through the south face.
   * - ``tauuo``
     - N m-2
     - 2-D, u face
     - Zonal wind stress as applied to the momentum equation, after any
       masking by ice cover.
   * - ``tauvo``
     - N m-2
     - 2-D, v face
     - Meridional wind stress as applied.
   * - ``Kd_interface``
     - m2 s-1
     - interface
     - Total diffusivity for heat after every interior and boundary-layer
       closure has contributed (MOM6 ``difvho``).

   * - ``uhGM``, ``vhGM``
     - kg s-1
     - layer, u / v face
     - Mass transport of the Gent-McWilliams scheme, which ``umo`` and ``vmo``
       do not include. The total is ``umo + uhGM`` and ``vmo + vhGM``; compare
       that sum with ``umo`` and ``vmo`` of MOM6. Needs ``[ocean.gm] enable``.

Derived: surface heat and salt fluxes
-------------------------------------

These fields are opt-in, 2-D and positive into the ocean. Land is missing.
There are two groups, and they differ in time.

**Applied** fluxes are what the step that just ended put into the water column.
Their time integral over a window is the heat or salt the surface gave the
column in that window.

.. list-table::
   :header-rows: 1
   :widths: 18 13 39 30

   * - Name
     - Units
     - Meaning
     - Requires
   * - ``hfds``
     - W m-2
     - Net heat flux, with shortwave at every depth, restoring, sea ice,
       frazil, cavity melt and the heat content of fresh water added as mass.
       The geothermal flux and sponges are not included.
     - ``[ocean.thermo] enable_thermodynamics``
   * - ``hfsifrazil``
     - W m-2
     - The frazil part of ``hfds``.
     - ``[ocean.ice] enable``
   * - ``heat_restore``
     - W m-2
     - The temperature restoring part of ``hfds``.
     - ``[ocean.restore] enable_restore_temp`` and ``piston_t``
   * - ``salt_flux``
     - kg m-2 s-1
     - Net salt flux. It includes the virtual salt flux when
       ``freshwater = "virtual"``.
     - ``[ocean.thermo] enable_thermodynamics``
   * - ``salt_flux_added``
     - kg m-2 s-1
     - The salinity restoring part of ``salt_flux``.
     - ``[ocean.restore] enable_restore_salt`` and ``piston_s``

When ``dt_therm_ratio`` is above 1, one step takes the flux of several. The
applied fluxes, except ``hfsifrazil``, then accept only ``mean`` and
``integral``.

**Assembled** fluxes are the components as they were summed. The next
thermodynamic step applies that sum, so they lead the applied fluxes by one
thermodynamic interval. All need ``[ocean.forcing] enable_components``.

.. list-table::
   :header-rows: 1
   :widths: 30 14 56

   * - Name
     - Units
     - Meaning
   * - ``rsntds``
     - W m-2
     - Net shortwave: open water plus what passes through sea ice.
   * - ``rlntds``
     - W m-2
     - Net longwave.
   * - ``hflso``
     - W m-2
     - Latent heat of evaporation plus the melting of snow and frozen runoff.
   * - ``hfsso``
     - W m-2
     - Sensible heat.
   * - ``hfsnthermds``, ``hfibthermds``
     - W m-2
     - The snow and the frozen-runoff parts of ``hflso``.
   * - ``heat_added``
     - W m-2
     - ``[ocean.thermo] q_heat`` plus a heat flux from a data override or the C
       API.
   * - ``seaice_melt_heat``
     - W m-2
     - Heat from sea ice, without shortwave and frazil. Also needs
       ``[ocean.ice] enable``.
   * - ``salt_flux_ice``
     - kg m-2 s-1
     - Salt from sea ice. Also needs ``[ocean.ice] enable``.

Derived: MOM6 names
-------------------

These fields are opt-in and carry the names, units and signs of MOM6, so an
output list of ACCESS-OM3 can be written entry for entry. Water-column fields
are NaN on land and in vanished layers. The surface water and heat fields need
``[ocean.forcing] enable_components``. OM3's ``wfo`` is ``net_fw`` here,
``evs`` is ``evap``, ``sfdsi`` is ``salt_flux``, ``thkcello`` is ``h_layer``.

.. list-table::
   :header-rows: 1
   :widths: 22 12 14 52

   * - Name
     - Units
     - Shape
     - Meaning
   * - ``tob``
     - degC
     - 2-D
     - Potential temperature of the deepest live layer.
   * - ``pbo``
     - Pa
     - 2-D
     - Pressure at the sea floor: ``pso`` plus the weight of the water at its in-situ density. The weight of an ice shelf is not included.
   * - ``pso``
     - Pa
     - 2-D
     - Surface load on the water (sea ice, and the atmosphere when it is coupled in).
   * - ``speed``
     - m s-1
     - 2-D
     - Speed of the top layer: the root of the mean square on the faces of the cell.
   * - ``zos``
     - m
     - 2-D
     - Dynamic sea level: ``SSH`` with the depression under the surface load put back, less its global mean.
   * - ``zossq``
     - m2
     - 2-D
     - Square of ``zos``.
   * - ``rhopot0``, ``rhopot2``
     - kg m-3
     - layer
     - Potential density referenced to 0 and to 2000 dbar.
   * - ``e``
     - m
     - interface
     - Height of the bottom interface of each layer. The top of the column is ``SSH``.
   * - ``difvso``
     - m2 s-1
     - interface
     - Total vertical diffusivity for salt; ``Kd_interface`` is the one for heat (MOM6 ``difvho``).
   * - ``Kd_bkgnd``
     - m2 s-1
     - interface
     - Background vertical diffusivity.
   * - ``MEKE_KU``
     - m2 s-1
     - 2-D
     - Lateral viscosity from the mesoscale eddy energy, positive when it damps. Needs ``[ocean.meke]``.
   * - ``kv_bbl_u``, ``kv_bbl_v``
     - m2 s-1
     - 2-D, u / v face
     - Viscosity of the bottom boundary layer. Needs ``[ocean.vdiff] bbl_glue`` and a bottom drag.
   * - ``Chl_opac``
     - mg m-3
     - 2-D
     - Chlorophyll the shortwave opacity uses. Needs ``sw_scheme = "manizza05"``.
   * - ``SW_pen``
     - W m-2
     - 2-D
     - Shortwave in the penetrating bands. Needs ``sw_source = "q_sw"``.
   * - ``friver``, ``ficeberg``
     - kg m-2 s-1
     - 2-D
     - Liquid and frozen runoff.
   * - ``fsitherm``
     - kg m-2 s-1
     - 2-D
     - Water from sea-ice melt, negative where ice forms.
   * - ``precip``
     - kg m-2 s-1
     - 2-D
     - Rain plus snow that reaches the water.
   * - ``net_massin``, ``net_massout``
     - kg m-2 s-1
     - 2-D
     - Water entering and leaving (negative) the ocean. Their sum is ``net_fw`` where there is no ice shelf.
   * - ``massin_flux``, ``massout_flux``
     - kg m-2
     - 2-D
     - The same per thermodynamic step.
   * - ``hfrainds``, ``hfrunoffds``
     - W m-2
     - 2-D
     - Heat content, relative to 0 degC, of precipitation and of runoff.
   * - ``umo_2d``, ``vmo_2d``
     - kg s-1
     - 2-D, u / v face
     - Vertical sums of ``umo`` and ``vmo``.
   * - ``Khh``, ``Ahh``
     - m2 s-1, m4 s-1
     - layer
     - Laplacian and biharmonic lateral viscosity at the cell centre, as applied after the stability bounds. Where the operator works on face viscosities this is their mean over the open faces of the cell. ``Ahh`` needs a biharmonic viscosity.
   * - ``Kv_u``, ``Kv_v``
     - m2 s-1
     - layer, u / v face
     - Vertical viscosity of the last momentum solve: the mean of the couplings above and below, times the layer thickness. Zero on closed faces. Needs the bottom boundary layer, as ``kv_bbl_u``.
   * - ``taux_bot``, ``tauy_bot``
     - Pa
     - 2-D, u / v face
     - Stress of the water on the bed: the momentum the last implicit solve gave to it. Needs the bottom boundary layer.
   * - ``MSTAR``, ``MSTAR_LT``
     - 1
     - 2-D
     - ``mstar`` the mixed-layer energetics used, and the part of it from the Langmuir enhancement. Needs ``[ocean.epbl] enable``.
   * - ``Kd_Itidal_Work``
     - W m-2
     - layer
     - Power each layer takes from the internal tide. Needs ``[ocean.tidal_mixing] enable``.
   * - ``rsdoabsorb``
     - W m-2
     - layer
     - Penetrating shortwave each layer absorbs. The column absorbs all that enters. Needs penetrating shortwave.
   * - ``T_adx_2d``, ``T_ady_2d``
     - W
     - 2-D, u / v face
     - Heat the horizontal advection carries east and north, summed over the column, relative to 0 degC. The eddy-induced transport is included. The value is that of the last closed advection window. Needs ``[ocean.vmix] dt_tracer_advect_ratio > 1``.
   * - ``T_diffx_2d``, ``T_diffy_2d``
     - W
     - 2-D, u / v face
     - Heat the lateral diffusion carries east and north, summed over the column: neutral plus along-layer. Needs ``[ocean.redi] enable`` or ``[ocean.hdiff] kappa_h > 0``.
   * - ``T_varprod_adv``, ``S_varprod_adv``
     - degC2 m s-1, psu2 m s-1
     - layer
     - Spurious production of temperature and salinity variance by the horizontal advection; negative where it mixes. Needs ``[ocean.vmix] dt_tracer_advect_ratio > 1``.
   * - ``T_varprod_remap``, ``S_varprod_remap``
     - degC2 m s-1, psu2 m s-1
     - layer
     - As above, by the vertical remap. Needs a ``[vcoord] vcoord_type`` that remaps.

Derived: global scalars
-----------------------

One number per output time, with the names of MOM6. In the file each is a
variable of time alone, always in double precision. The sums run over the wet
cells of the whole domain and do not depend on the number of MPI ranks, so every
rank's file has the same values. Intervals and time operators work as for any
other field (``total_hfds:1d:mean``). A total needs what its field needs, and
takes only ``mean`` or ``integral`` where its field does.

In Python, ``model.diagnostic("masso")[0, 0, 0]`` is the value; the shape is
``(1, 1, 1)``.

.. list-table::
   :header-rows: 1
   :widths: 40 14 46

   * - Name
     - Units
     - Meaning
   * - ``masso``
     - kg
     - Mass of the ocean: ``rho0`` times its volume.
   * - ``thetaoga``, ``soga``
     - degC, psu
     - Mean potential temperature and practical salinity, weighted by volume.
   * - ``tosga``, ``sosga``
     - degC, psu
     - Mean sea-surface temperature and salinity, weighted by area.
   * - ``total_wfo``, ``total_PRCmE``
     - kg s-1
     - All the water that crosses the surface.
   * - ``total_precip``, ``total_lprec``, ``total_prsn``, ``total_evs``
     - kg s-1
     - Rain plus snow, rain, snow, and evaporation (negative when water leaves).
   * - ``total_friver``, ``total_lrunoff``, ``total_ficeberg``, ``total_frunoff``
     - kg s-1
     - Liquid runoff (first two) and frozen runoff (last two).
   * - ``total_fsitherm``, ``total_icemelt``
     - kg s-1
     - Sea-ice melt. Needs ``[ocean.ice] enable``.
   * - ``total_net_massin``, ``total_net_massout``
     - kg s-1
     - Totals of ``net_massin`` and ``net_massout``.
   * - ``total_heat_content_massin``, ``total_hfevapds``
     - W
     - Heat content, relative to 0 degC, of the water that enters and that leaves.
   * - ``total_hfds``, ``total_rsntds``, ``total_rlntds``, ``total_hflso``, ``total_hfsso``, ``total_hfsnthermds``, ``total_hfibthermds``, ``total_seaice_melt_heat``
     - W
     - Totals of the fields of the same name.
   * - ``total_lat_evap``
     - W
     - Latent heat of evaporation: ``hflso`` without the melting of snow and frozen runoff.
   * - ``total_salt_flux``, ``total_salt_Flux_In``, ``total_salt_Flux_Added``
     - kg s-1
     - Totals of ``salt_flux``, ``salt_flux_ice`` and ``salt_flux_added``.
   * - ``salt_flux_global_restoring_adjustment``
     - kg m-2 s-1
     - Mean the salinity restoring subtracts to have no net flux; 0 when it balances by scaling, as in OM3.

Readable names
--------------

The fields with a MOM6 or CMOR short name also have a longer, descriptive one.
Either can be used in ``diags``, with the same attributes, and **the output is
written under the name you asked for**::

   diags = "hfds:mean"                      # variable hfds
   diags = "net_surface_heat_flux:mean"     # variable net_surface_heat_flux
   diags = "net_surface_heat_flux:mean:as=hfds"   # variable hfds

Use the short names in runs that a MOM6 analysis script will read. The
values, units and ``long_name`` are the same either way. ``off`` with either
name drops the field, and a readable name cannot be the ``as=`` name of
another field.

Fields:

.. list-table::
   :header-rows: 1
   :widths: 62 38

   * - Readable name
     - Short name
   * - ``mass_transport_x``
     - ``umo``
   * - ``mass_transport_y``
     - ``vmo``
   * - ``gm_mass_transport_x``
     - ``uhGM``
   * - ``gm_mass_transport_y``
     - ``vhGM``
   * - ``surface_stress_x``
     - ``tauuo``
   * - ``surface_stress_y``
     - ``tauvo``
   * - ``net_surface_heat_flux``
     - ``hfds``
   * - ``frazil_heat_flux``
     - ``hfsifrazil``
   * - ``restoring_salt_flux``
     - ``salt_flux_added``
   * - ``net_shortwave_flux``
     - ``rsntds``
   * - ``net_longwave_flux``
     - ``rlntds``
   * - ``latent_heat_flux``
     - ``hflso``
   * - ``sensible_heat_flux``
     - ``hfsso``
   * - ``snow_melt_latent_heat_flux``
     - ``hfsnthermds``
   * - ``frozen_runoff_melt_latent_heat_flux``
     - ``hfibthermds``
   * - ``sea_ice_melt_heat_flux``
     - ``seaice_melt_heat``
   * - ``prescribed_heat_flux``
     - ``heat_added``
   * - ``bottom_potential_temperature``
     - ``tob``
   * - ``bottom_pressure``
     - ``pbo``
   * - ``surface_pressure``
     - ``pso``
   * - ``surface_speed``
     - ``speed``
   * - ``dynamic_sea_level``
     - ``zos``
   * - ``dynamic_sea_level_squared``
     - ``zossq``
   * - ``potential_density_0dbar``
     - ``rhopot0``
   * - ``potential_density_2000dbar``
     - ``rhopot2``
   * - ``interface_height``
     - ``e``
   * - ``vertical_salt_diffusivity``
     - ``difvso``
   * - ``background_vertical_diffusivity``
     - ``Kd_bkgnd``
   * - ``mesoscale_eddy_viscosity``
     - ``MEKE_KU``
   * - ``bottom_boundary_layer_viscosity_u``
     - ``kv_bbl_u``
   * - ``bottom_boundary_layer_viscosity_v``
     - ``kv_bbl_v``
   * - ``chlorophyll_for_opacity``
     - ``Chl_opac``
   * - ``penetrating_shortwave_flux``
     - ``SW_pen``
   * - ``liquid_runoff_flux``
     - ``friver``
   * - ``frozen_runoff_flux``
     - ``ficeberg``
   * - ``sea_ice_melt_water_flux``
     - ``fsitherm``
   * - ``precipitation_flux``
     - ``precip``
   * - ``surface_water_flux_in``
     - ``net_massin``
   * - ``surface_water_flux_out``
     - ``net_massout``
   * - ``surface_water_mass_in_per_step``
     - ``massin_flux``
   * - ``surface_water_mass_out_per_step``
     - ``massout_flux``
   * - ``precipitation_heat_content_flux``
     - ``hfrainds``
   * - ``runoff_heat_content_flux``
     - ``hfrunoffds``
   * - ``depth_integrated_mass_transport_x``
     - ``umo_2d``
   * - ``depth_integrated_mass_transport_y``
     - ``vmo_2d``
   * - ``laplacian_lateral_viscosity``
     - ``Khh``
   * - ``biharmonic_lateral_viscosity``
     - ``Ahh``
   * - ``vertical_viscosity_u``
     - ``Kv_u``
   * - ``vertical_viscosity_v``
     - ``Kv_v``
   * - ``bottom_stress_x``
     - ``taux_bot``
   * - ``bottom_stress_y``
     - ``tauy_bot``
   * - ``boundary_layer_mstar``
     - ``MSTAR``
   * - ``boundary_layer_mstar_langmuir``
     - ``MSTAR_LT``
   * - ``internal_tide_mixing_power``
     - ``Kd_Itidal_Work``
   * - ``shortwave_absorbed_per_layer``
     - ``rsdoabsorb``
   * - ``depth_integrated_advective_heat_transport_x``
     - ``T_adx_2d``
   * - ``depth_integrated_advective_heat_transport_y``
     - ``T_ady_2d``
   * - ``depth_integrated_diffusive_heat_transport_x``
     - ``T_diffx_2d``
   * - ``depth_integrated_diffusive_heat_transport_y``
     - ``T_diffy_2d``
   * - ``temperature_variance_production_by_advection``
     - ``T_varprod_adv``
   * - ``salinity_variance_production_by_advection``
     - ``S_varprod_adv``
   * - ``temperature_variance_production_by_remapping``
     - ``T_varprod_remap``
   * - ``salinity_variance_production_by_remapping``
     - ``S_varprod_remap``

Global scalars. ``total_PRCmE``, ``total_icemelt``, ``total_frunoff`` and
``total_lrunoff`` repeat ``total_wfo``, ``total_fsitherm``, ``total_ficeberg``
and ``total_friver``, so they have no readable name of their own;
``total_salt_flux`` and ``salt_flux_global_restoring_adjustment`` are readable
already.

.. list-table::
   :header-rows: 1
   :widths: 62 38

   * - Readable name
     - Short name
   * - ``total_ocean_mass``
     - ``masso``
   * - ``global_mean_potential_temperature``
     - ``thetaoga``
   * - ``global_mean_salinity``
     - ``soga``
   * - ``global_mean_surface_temperature``
     - ``tosga``
   * - ``global_mean_surface_salinity``
     - ``sosga``
   * - ``total_sea_ice_salt_flux``
     - ``total_salt_Flux_In``
   * - ``total_restoring_salt_flux``
     - ``total_salt_Flux_Added``
   * - ``total_net_surface_water_flux``
     - ``total_wfo``
   * - ``total_evaporation_flux``
     - ``total_evs``
   * - ``total_sea_ice_melt_water_flux``
     - ``total_fsitherm``
   * - ``total_precipitation_flux``
     - ``total_precip``
   * - ``total_snowfall_flux``
     - ``total_prsn``
   * - ``total_rainfall_flux``
     - ``total_lprec``
   * - ``total_frozen_runoff_flux``
     - ``total_ficeberg``
   * - ``total_liquid_runoff_flux``
     - ``total_friver``
   * - ``total_surface_water_flux_out``
     - ``total_net_massout``
   * - ``total_surface_water_flux_in``
     - ``total_net_massin``
   * - ``total_outgoing_water_heat_content_flux``
     - ``total_hfevapds``
   * - ``total_incoming_water_heat_content_flux``
     - ``total_heat_content_massin``
   * - ``total_net_surface_heat_flux``
     - ``total_hfds``
   * - ``total_net_shortwave_flux``
     - ``total_rsntds``
   * - ``total_net_longwave_flux``
     - ``total_rlntds``
   * - ``total_latent_heat_flux``
     - ``total_hflso``
   * - ``total_evaporation_latent_heat_flux``
     - ``total_lat_evap``
   * - ``total_snow_melt_latent_heat_flux``
     - ``total_hfsnthermds``
   * - ``total_frozen_runoff_melt_latent_heat_flux``
     - ``total_hfibthermds``
   * - ``total_sensible_heat_flux``
     - ``total_hfsso``
   * - ``total_sea_ice_melt_heat_flux``
     - ``total_seaice_melt_heat``

Derived: ice-shelf cavity
-------------------------

All of these are 2-D. Outside the ice-shelf cover they are written as
missing values, so a domain mean of the output is a mean over the cavity.
Asking for one without its prerequisite is a configure-time error.

Under ``ts_convention = "cons_abs"`` ``thermal_driving``, ``tbdry`` and
``tfreeze_ib`` are conservative temperatures, ``haline_driving`` and ``sbdry``
are absolute salinities, and their long and standard names say so.

.. list-table::
   :header-rows: 1
   :widths: 19 10 45 26

   * - Name
     - Units
     - Meaning
     - Requires
   * - ``melt``
     - kg m-2 s-1
     - Basal melt mass flux, positive for melting.
     - ``[ocean.cavity_melt] enable``
   * - ``melt_m_per_yr``
     - m yr-1
     - Basal melt rate in the ISOMIP+ reporting unit: metres of ice-equivalent
       freshwater per year, using a freshwater density of
       1000 kg m\ :sup:`-3` and a 365-day year.
     - ``[ocean.cavity_melt] enable``
   * - ``thermal_driving``
     - degC
     - Far-field temperature above the in-situ freezing point at the
       interface pressure. A positive value drives melting. Under
       ``cons_abs`` it is a difference of conservative temperatures. It has the
       same sign as the potential-temperature difference the melt law uses and
       differs from it by about 0.06% at practical salinity 34.5, 0.3% at 36,
       0.6% at 30, 2.2% at 20 and 4.8% at 5.
     - ``[ocean.cavity_melt] enable``
   * - ``haline_driving``
     - g kg-1
     - Far-field salinity minus the interface salinity (absolute salinities
       under ``cons_abs``).
     - ``[ocean.cavity_melt] enable``
   * - ``tbdry``
     - degC
     - Interface temperature, on the melt law's liquidus at the interface
       salinity. Conservative temperature under ``cons_abs``.
     - ``[ocean.cavity_melt] enable``
   * - ``sbdry``
     - g kg-1
     - Interface salinity. Absolute salinity under ``cons_abs``.
     - ``[ocean.cavity_melt] enable``
   * - ``tfreeze_ib``
     - degC
     - In-situ freezing point of the far field at the ice base, on the melt
       law's liquidus. Conservative temperature under ``cons_abs``.
     - ``[ocean.cavity_melt] enable``
   * - ``exch_vel_t``
     - m s-1
     - Thermal exchange velocity the melt solve converged on.
     - ``[ocean.cavity_melt] enable``
   * - ``exch_vel_s``
     - m s-1
     - Haline exchange velocity the melt solve converged on.
     - ``[ocean.cavity_melt] enable``
   * - ``ustar_shelf``
     - m s-1
     - Friction velocity in the melt law. It drives no drag, and KPP and EPBL
       do not read it.
     - ``[ocean.cavity_melt] enable``
   * - ``cavity_melt_status``
     - 1
     - Melt-solver status code for each column. 0 is OK. Any other value
       means the column fell back to zero melt.
     - ``[ocean.cavity_melt] enable``
   * - ``z_draft``
     - m
     - Ice-shelf draft below the geoid, positive down.
     - ``[ocean.cavity_dyn] enable``
   * - ``water_column``
     - m
     - Thickness of the water column under the shelf.
     - ``[ocean.cavity_dyn] enable``

``[ocean.cavity_melt]`` itself requires ``[ocean.cavity_dyn]``.

Counting names, not distinct quantities, the catalogue has **129 canonical**
and **128 derived** names, plus the 91 readable names above. Four of them are
aliases: ``ice_conc``, ``ice_thick``, ``uvel`` and ``vvel``. This page does not
describe every canonical name yet; ``rdb.available_diagnostics()`` in Python
lists them all.


Output files
============

Layout
------

Each rank writes ``<output_dir>/<filename>_rank_NNNNNN.nc``, unless an I/O
server writes one file for the run (:ref:`one-file-per-run`). If ``output_dir`` does not exist, the model creates it, but
only one level deep: a missing parent directory is still an error.

Each file is CF-1.8 and is laid out as follows:

* Every field has **its own time axis**: an unlimited dimension and a
  variable named ``time_<name>``, with units ``seconds since simulation
  start``. Fields on different cadences are therefore independent.
* A 2-D field is ``(x, y, time_<name>)``. A 3-D field is
  ``(x, y, z_<name>, time_<name>)``. A global scalar is ``(time_<name>)``,
  always in double precision, with the same values in every rank's file.
* ``x`` and ``y`` are the rank's **full local extent, halo included**, with
  ``nghost`` ghost cells on each side. There are no ``x`` or ``y`` coordinate
  variables.
* Each data variable carries ``units``, ``long_name`` and, where one
  applies, ``standard_name``.
* In a run with more than one rank, the global attributes ``px``, ``py``,
  ``i_start``, ``j_start``, ``nx_global``, ``ny_global``, ``nx_local``,
  ``ny_local`` and ``nghost`` describe where the rank's tile sits.
* The file is synced after every frame, so frames already written survive
  an aborted run.

**Missing data.** Treat both of the following as missing:

* **NaN**: vanished layers in tracer and density fields, land and halo cells
  in the default sea-ice fields (``aice`` through ``dvidtt``), and cells
  outside the cover in the cavity fields, and a ``max`` or ``min`` of a cell
  that had no finite sample;
* **1.0e20**: advertised as ``_FillValue`` and ``missing_value`` on
  ``vorticity_z``, on the cavity fields, and on remapped fields when
  ``mask_vanished_layers = true``.

A mean, integral, maximum or minimum is missing in a cell that was missing in
any sample of its window. On ``z`` levels these are the cells next to the bed
that gain and lose water as the sea level moves.

Precision and compression
-------------------------

``output_precision = "single"`` writes the data variables as 32-bit floats
and halves the bytes per frame. Time axes, restarts and console totals stay
at working precision.

``[output] compress_output = true`` turns on deflate compression, with
``compress_level`` from 1 to 9. Level 1 is usually the best trade-off.

Merging per-rank files
----------------------

.. code-block:: bash

   python3 tools/merge_output.py ./out_tasman tasman_merged.nc --prefix tasman

The tool trims each rank's halo and places it in the global array. It copies
global scalars from the first rank's file. Pass
``--prefix`` with your ``filename``: the tool's default prefix is ``output``,
which does not match the diagnostic default ``ocean_diag``. The tool imports
``netCDF4`` and ``numpy``.

.. _one-file-per-run:

One file per run
----------------

With ``[output] use_io_server = true`` the last MPI rank of every node takes no
part in the solver. The others send it their output, and it writes

.. code-block:: text

   <output_dir>/<filename>.nc     # the diagnostics, physical cells of the whole domain
   <output_dir>/restart.nc        # the restart, if [output] restart_interval is set

Start **one rank more per node** than the decomposition needs. ``px*py`` counts
the compute ranks only, so four GPUs on one node take

.. code-block:: bash

   mpirun -np 5 ./rdb case.toml   # [mpi] px = 2, py = 2

The extra rank uses no GPU. The values are the same, bit for bit, as in the
per-rank files.

* The solver copies its part of a field and goes on; the server gathers,
  compresses and writes meanwhile. The copies of one rank take at most
  ``[output] io_buffer_mb`` (default 1024 MiB). When output comes faster than the
  disk takes it, the solver waits.
* On two nodes or more there are several servers: one writes the diagnostics,
  another the restarts.
* ``restart.nc`` resumes on any number of ranks, with or without the server.
  Per-rank restarts resume on the decomposition that wrote them only. If a
  directory holds both kinds, name the file in ``restart_file``.
* A write that fails stops the job. Output still in memory when a job is killed
  or aborts is lost; a restart is written to ``restart.nc.tmp`` first, so the
  previous one survives.

The log line for each frame
---------------------------

Every frame also prints one log line, so a run without NetCDF post-processing
still shows the range of each field::

   [diag] t=<time> <name> [<units>]  min=<v>  max=<v>  mean=<v>  missing=<n>/<total>

The min, max and mean cover finite cells only. The ``missing=`` suffix
appears only when some cells were excluded.


Console status line
===================

Separately from the NetCDF stream, rank 0 prints a status block every
``[logging] status_interval``. The interval is in ``time_unit``, and 0
means every 100 steps. The block contains:

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Item
     - Meaning
   * - ``Day``, ``step``
     - Simulation time in days, and the step count.
   * - ``En``
     - Total kinetic energy per unit mass, in m\ :sup:`2` s\ :sup:`-2`. This
       is comparable to MOM6's ``En``.
   * - ``MaxCFL``
     - The largest advective CFL number, :math:`|u|\Delta t/\Delta x +
       |v|\Delta t/\Delta y`.
   * - ``Mass``
     - Total mass :math:`\sum h\,A\,\rho_0`, in kg.
   * - ``Salt``, ``Temp``
     - Volume-mean salinity and temperature. Shown when thermodynamics is on.
   * - ``Mass :`` / ``Salt :`` / ``Heat :`` lines
     - The total, and ``Error``: the change since :math:`t=0` relative to the
       initial value. When that quantity's budget is tracked, the cumulative
       boundary outflux ``out`` and surface source ``src`` are also shown, and
       ``Error`` becomes the closed-budget residual. It should stay near
       round-off.
   * - ``Age :``
     - Volume-mean ideal age, in days. Shown when ideal age is on.
   * - ``En :``
     - Absolute kinetic energy in J, and its growth relative to the initial
       KE. This tracks spin-up and is not a conservation check.
   * - ``Ice :``
     - Ocean-area mean ice concentration and thickness. Shown when ice is on.

The run **aborts** if any console total is NaN, or if ``MaxCFL`` exceeds 0.9.
The last good line is printed before the abort.

With ``[ocean.diag] reproducing_sums = true`` (the default), the totals
and budget terms are summed in fixed point. The console then prints the
**same digits on any rank count**, and a non-finite value anywhere shows up
as NaN rather than a plausible-looking number. Set it to ``.false.`` to use
ordinary floating-point sums.


Forensic probes (log only)
==========================

``[ocean.debug]`` holds three heavy debugging probes, all off by default.
They print greppable rows to the log and write nothing to NetCDF:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Knob
     - What it prints
   * - ``budget``
     - ``BT_BUDGET`` rows: for each region, the power each slow tendency
       term (PGF, Coriolis/advection, viscosity, bottom drag, surface stress)
       puts into the barotropic mode.
   * - ``ke_attr``
     - ``KE_ATTR`` rows: the change in layer KE across each segment of the
       split stage, for the whole domain, a rim band and an east band.
       Limit the steps sampled with ``ke_attr_start_step`` and
       ``ke_attr_end_step``. It is a single-rank tool.
   * - ``chksum``
     - ``CHKSUM`` rows: sum, min, max, non-finite count and a
       decomposition-invariant bit count for each field at each phase.
       Diff two logs to find the first operator where they diverge. Limit
       the steps sampled with ``chksum_start_step`` and ``chksum_end_step``.
       ``chksum_interior`` restricts the reduction to physical cells, which
       makes the bit count comparable between 1 rank and N ranks.


Knob reference
==============

``[ocean.diag]``:

.. list-table::
   :header-rows: 1
   :widths: 24 14 62

   * - Knob
     - Default
     - Meaning
   * - ``enabled``
     - ``.true.``
     - Master switch for the diagnostic stream.
   * - ``filename``
     - ``"ocean_diag"``
     - File basename. The suffix ``_rank_NNNNNN.nc`` is appended
       (``.nc`` with ``use_io_server``).
   * - ``dt_out``
     - ``3600``
     - Default cadence, **in** ``time_unit``.
   * - ``default_cadence``
     - ``"dt_out"``
     - ``"monthly"`` makes calendar months the default instead of ``dt_out``.
       Needs ``[time] start_date``.
   * - ``diags``
     - ``""``
     - The selection list (see `The diags selection list`_), at most 8192
       characters. Empty means the canonical set.
   * - ``vgrid``
     - ``"layer"``
     - Default output grid for layered fields: ``layer``, ``z_fixed``,
       ``sigma``, ``zstar`` or ``density``.
   * - ``z_levels``, ``n_z_levels``
     - none, ``0``
     - Depths in metres, positive down. Required for ``z_fixed``.
   * - ``sigma_levels``, ``n_sigma_levels``
     - none, ``0``
     - Fractions of the column depth. If unset, ``nz`` uniform levels are
       used.
   * - ``zstar_levels``, ``n_zstar_levels``
     - none, ``0``
     - Reference depths in metres. If unset, ``nz`` uniform levels are used.
   * - ``rho_levels``, ``n_rho_levels``
     - none, ``0``
     - Densities in kg m\ :sup:`-3`, strictly increasing. Required for
       ``density``.
   * - ``mask_vanished_layers``
     - ``.false.``
     - Write the missing value, instead of 0, into remapped cells below the
       bottom.
   * - ``diag_remap_scheme``
     - ``"ppm"``
     - ``pcm``, ``plm``, ``ppm`` or ``ppm_h4``.
   * - ``output_precision``
     - ``"double"``
     - ``"single"`` halves the bytes per frame. Global scalars stay double.
   * - ``reproducing_sums``
     - ``.true.``
     - Fixed-point sums for the console totals.

Related knobs in other groups:

.. list-table::
   :header-rows: 1
   :widths: 34 14 52

   * - Knob
     - Default
     - Meaning
   * - ``[output] output_dir``
     - ``"./output"``
     - Directory for the files.
   * - ``[output] use_io_server``
     - ``.false.``
     - One file for the run instead of one per rank
       (:ref:`one-file-per-run`).
   * - ``[output] io_buffer_mb``
     - ``1024``
     - With ``use_io_server``: output one rank may hold in memory, in MiB.
   * - ``[output] compress_output``
     - ``.false.``
     - Deflate compression for NetCDF.
   * - ``[output] compress_level``
     - ``1``
     - Deflate level, 1 to 9.
   * - ``[logging] status_interval``
     - ``0``
     - Console cadence in ``time_unit``. 0 means every 100 steps.
   * - ``[time] time_unit``
     - ``"s"``
     - Unit for ``dt_out``, ``status_interval`` and ``t_end``.

The diagnostic stream does not read ``[output] output_to_file``. It is
controlled only by ``[ocean.diag] enabled``.

From Python, :doc:`python_interface` covers ``rdb.available_diagnostics()``
and the ``Diagnostics`` object, which writes this input group for you.


Adding a diagnostic
===================

To add a new field to the catalogue, follow the developer recipe in
``docs/howto/add_diagnostic.md``.
