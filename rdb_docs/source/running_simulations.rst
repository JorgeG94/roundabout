.. _running_simulations:

-------------------
Running simulations
-------------------

.. contents::
   :local:

Everything about a Roundabout run is in its input. This page covers how
that file is organised, then walks through three real cases.


Anatomy of an input
=====================

A Roundabout input is a sequence of TOML tables, one per parameter group. Order does
not matter, and any group you leave out takes its defaults:

.. code-block:: toml

   [sim]
      sim_type = "ocean"

   [grid]
      nx = 50
      ny = 50
      dx = 2000.0
      dy = 2000.0
      nghost = 2

Groups fall into three families.

**Core groups** describe the run itself: ``[sim]`` (``sim_type``, whose
only accepted value is ``"ocean"``), ``[grid]`` (cell counts, spacing,
halo width), ``[time]``, ``[physics]``, ``[nonhydrostatic]``
(which, despite the name, is where ``nz_layers`` lives), ``[vcoord]``,
``[tracer]``, ``[output]`` and ``[logging]``.

**Ocean groups** are named ``[ocean.<concern>]`` and hold the physics:
``[ocean.grid]``, ``[ocean.topo]``, ``[ocean.ic]``,
``[ocean.bc]``, ``[ocean.coriolis]``, ``[ocean.pgf]``,
``[ocean.eos]``, ``[ocean.hvisc]``, ``[ocean.vmix]``,
``[ocean.vdiff]``, ``[ocean.bdrag]``, ``[ocean.bt]``,
``[ocean.thermo]``, ``[ocean.continuity]``, ``[ocean.diag]``, and
one per optional closure — ``[ocean.epbl]``, ``[ocean.gm]``,
``[ocean.meke]``, ``[ocean.foxkemper]``, and so on.

The naming rule is that the ``ocean_`` prefix is dropped from each key
inside its group: the viscosity knob is ``[ocean.hvisc] nu_h``, not
``ocean_nu_h``.

**Groups you will rarely touch** exist for machinery — the schema carries
57 groups in total.

.. note::

   The complete knob-to-default map is ``docs/generated_nml_knobs.md`` in
   the repository, produced by the ``rdb_nml_doc`` binary directly from the
   configuration schema. It is generated, so it cannot drift. Consult it
   rather than any hand-written list, this page included.

Units and time
--------------

``[time] time_unit`` — accepting ``"s"`` (the default), ``"min"``,
``"hr"``, ``"day"`` and ``"year"`` — scales several time-valued knobs:
``t_end``, ``[logging] status_interval`` and ``[ocean.diag] dt_out``.

.. warning::

   ``dt_fixed`` is **always seconds**, regardless of ``time_unit``. A
   input with ``time_unit = "day"`` and ``t_end = 10.0`` runs for ten
   days with a ``dt_fixed = 1200.0`` step of twenty minutes. Mixing the two
   conventions up is the most common input error.

The driver requires ``dt_fixed > 0``; there is no adaptive-CFL helper.

Validation
----------

The configuration is checked before anything is allocated, and the checks
are **fail-loud by design**. An unknown key, a value outside an enum, or a
combination the code cannot honour stops the run with a message naming the
problem and, usually, the fix. Nothing is silently ignored and nothing
silently falls back to a default.

This is worth leaning on. If a configuration runs, the combination of
options it names is one the code actually supports.


Case 1: an at-rest test
=======================

``validation_examples/ocean/seamount/seamount.toml``

The most informative kind of test: one where the right answer is *nothing*.

.. code-block:: toml

   [grid]
      nx = 50
      ny = 50
      dx = 2000.0
      dy = 2000.0
      nghost = 2

   [time]
      t_end = 2592000.0  # 30 days
      dt_fixed = 300.0  # 5 min outer
      cfl_interval = 1

   [physics]
      coriolis_f = 0.0
      wind_stress_x = 0.0
      wind_stress_y = 0.0

   [nonhydrostatic]
      nz_layers = 15

   [vcoord]
      vcoord_type = "zstar_sigma"

   [tracer]
      initial_temperature = 15.0
      initial_salinity = 35.0
      T_init_surface = 0.0
      T_init_bottom = 0.0

A 100 km closed basin with a single Gaussian seamount rising from 4000 m to
200 m over a 25 km half-width — a maximum slope of about 150 m/km,
comparable to a real shelf break. Fifteen layers.

Every source of motion has been removed deliberately. Temperature and
salinity are uniform, so density is uniform and there is no available
potential energy. :math:`f = 0`, so nothing can resonate. No wind, no
surface flux, no sponges, closed walls.

Therefore **any velocity the model produces is a numerical artefact**,
almost certainly in the pressure gradient over the sloping coordinate
surfaces (:ref:`pressure_gradient`). There is nothing to tune and no way
for a wrong answer to look plausible. The suite gates this case at a mean
kinetic energy corresponding to about 1 cm/s of spurious current — the
Beckmann & Haidvogel (1993) bar for sigma-coordinate pressure-gradient
error — and the current code sits about an order of magnitude under it.

The two settings that make it a *dynamical-core* test rather than a physics
test are worth noting:

.. code-block:: toml

   [ocean.hvisc]
      nu_h = 0.0
      nu_4 = 0.0

   [ocean.vmix]
      use_closure = false
      use_kpp = false

With viscosity and mixing off, nothing can damp an artefact into
invisibility.


Case 2: an analytical benchmark
===============================

``validation_examples/ocean/eady/eady.toml``

The classical Eady (1949) front: a 250 km × 250 km reentrant channel,
50 × 50 cells at 5 km, ten layers over a 1000 m flat bottom, on an
:math:`f`-plane at :math:`f = 10^{-4}\ \mathrm{s^{-1}}`.

.. code-block:: toml

   [ocean.bc]
      west = "periodic"
      east = "periodic"

   [ocean.ic]
      ic_config = "eady"
      alpha_T = 0.17
      rho_0 = 1035.0
      eady_dT_dz = 0.01
      eady_dT_dy = -2.0e-5
      eady_T_ref = 10.0
      eady_pert_amp = 1.0e-3
      eady_pert_seed = 12345

The initial condition is a meridional temperature gradient in thermal-wind
balance with a vertically sheared zonal jet, seeded with
:math:`\pm 0.5\ \mathrm{mK}` of white noise to break the symmetry.

What makes this case valuable is that **linear theory predicts the answer**.
The stratification and shear give a deformation radius
:math:`R_d = NH/f = 40.1\ \mathrm{km}` and a Richardson number of 155. In a
channel the zonal wavenumber is quantised, and the mode that grows is the
125 km one, at a predicted rate of :math:`1.98\times10^{-6}\
\mathrm{s^{-1}}`. The model produces :math:`1.93\times10^{-6}`, about 3 %
low.

Three points of practice come out of this case.

**Measure the right thing.** The cross-channel velocity :math:`v` is zero
in the basic state, so :math:`\max|v|` is a *pure* perturbation measure.
``En`` is not — it is dominated by the :math:`\pm 0.16\ \mathrm{m\,s^{-1}}`
background jet, and it actually drifts *down* by about 6 % over the first
45 days as the jet drains against the side walls, turning up only once the
instability is large. Reading ``En`` as the growth signal here gives
exactly the wrong conclusion.

**Viscosity competes with the mode you are measuring.** This file runs
``nu_h = 20``. At ``nu_h = 100`` the growth rate is only slightly lower,
but the jet drains faster and the mode needs about ten extra days to clear
the noise floor. A closure strong enough to stabilise a run is also strong
enough to suppress the physics you are trying to validate.

**Check that growth is wavenumber-selective.** Genuine baroclinic
instability picks a mode: here :math:`k_x = 2` grows while
:math:`k_x \ge 5` decay. Growth that is the *same* at every wavenumber is
not baroclinic instability, whatever its rate.

The run stops at 60 days, deliberately: the linear phase is clean to about
day 62, and the front's nonlinear collapse past that point is outside the
validated envelope at this resolution and time step. This is a
**linear-growth benchmark by construction**.


Case 3: a reference reproduction
================================

``validation_examples/ocean/double_gyre/double_gyre_mom6.toml``

A wind-driven double gyre mirroring the MOM6 ``ocean_only/double_gyre``
example: 44 × 40 cells over 22° × 20° at mid-latitude, two layers,
2000 m deep, spoon bathymetry, a two-gyre wind stress of 0.1 Pa,
:math:`\Delta t = 1200\ \mathrm{s}`, ten days.

.. code-block:: toml

   [ocean.grid]
      axis_units = "degrees"
      len_lon = 22.0
      len_lat = 20.0
      rad_earth = 6.378e6

   [time]
      t_end = 10.0
      time_unit = "day"
      dt_fixed = 1200.0
      cfl_interval = 1

   [nonhydrostatic]
      nz_layers = 2

   [ocean.pgf]
      form = "gprime"
      gprime_gfs = 0.98
      gprime_gint = 0.0098
      maxvel = 6.0

Note the grid. ``dx`` and ``dy`` are **derived** from the degree extent, not
stated — pinning them by hand once produced a 16 700 km basin that ran
perfectly happily. ``nz_layers = 2`` is not a choice: the
``gprime`` pressure-gradient form is a two-layer kernel
(:ref:`pressure_gradient`), and the configuration is refused with any other
layer count.

Reproducing another model exactly is rarely possible, and the header is
candid about where this one diverges:

* MOM6 runs this case adiabatically with thermodynamics disabled.
  Roundabout's multilayer kernel always advects :math:`T` and :math:`S`, so
  the equivalent is reached by making the linear EOS insensitive to them —
  the density then does not depend on the tracers, and any tracer drift
  cannot reach the dynamics.
* MOM6's linear drag is distributed over the bottom 10 m. The effective
  Rayleigh rate is matched,
  :math:`r = C_d \cdot U_{bg}/H_{bbl} = 2.5\times10^{-3} \times 0.1/10 =
  2.5\times10^{-5}\ \mathrm{s^{-1}}`, but the bottom-boundary-layer
  footprint differs, so bottom-current structure will not match.
* The density contrast of :math:`1.0\ \mathrm{kg\,m^{-3}}` gives
  :math:`g' \approx 0.00948` against MOM6's 0.0098 — a 3 % difference.

The general lesson is that a reference reproduction is only as good as its
list of known divergences. A case that claims to match another model and
does not enumerate where it cannot is not a validation.


Adding biogeochemistry
======================

The WOMBAT-lite biogeochemistry (:doc:`biogeochemistry`) is switched on in
stages in ``[ocean.wombatlite]``. Each stage needs the one before it, and every
missing prerequisite is refused at configure with a message naming it:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Knob
     - What it adds, and what it needs
   * - ``enable``
     - Registers the 13 tracers as passive tracers. Nothing else: with only
       this on they are transported and mixed and have no sources.
   * - ``sources``
     - The light, carbonate and ecosystem step, once per thermo interval. Needs
       ``enable``; ``[ocean.bt] split_scheme = "pred_corr"`` on the split
       solver; ``[ocean.thermo] enable_thermodynamics``; the
       ``[ocean.forcing]`` component set with ``[ocean.thermo] sw_source = "q_sw"``; a
       boundary-layer depth (``[ocean.epbl] enable``, or KPP with
       ``use_closure``); no ice-shelf cavity; and, with
       ``ic_source = "uniform"``, positive ``ic_uniform_dic`` and
       ``ic_uniform_alk``.
   * - ``sinking``
     - Sinking detritus, detrital iron and CaCO3, the sediment and burial.
       Needs ``sources``.
   * - ``gas_exchange``
     - Air-sea CO2 and O2 exchange. Needs ``sources`` and the bulk forcing
       (``[ocean.bulk_flux] enable``: wind, ice, sea-level pressure).
   * - ``runoff_loads``
     - Nitrate, detritus, DIC and alkalinity in liquid river runoff. Needs
       ``sources``, ``[ocean.forcing] freshwater = "mass"`` and an
       ``[ocean.dataovr]`` ``lrunoff`` file.
   * - ``virtual_flux``
     - Virtual nitrate, DIC and alkalinity fluxes from the salinity restoring.
       Needs ``sources`` and the file SSS restoring (``[ocean.restore]``
       ``sss_file``).
   * - ``co2_file``
     - An atmospheric CO2 series in place of the constant ``xco2``. Needs
       ``gas_exchange``, ``[time] start_date`` and a NetCDF build.
   * - ``dust_file``
     - Dust iron deposition from a monthly climatology. Needs ``sources`` and a
       NetCDF build.

A minimal ecosystem on top of a forced run with EPBL, with the uniform start
of the global example (mol kg\ :sup:`-1`). Seed the plankton as well as the
nutrients: growth and grazing are proportional to the biomass, so a pool that
starts at zero stays at zero.

.. code-block:: toml

   [ocean.wombatlite]
      enable           = true
      sources          = true
      sinking          = true
      ic_source        = "uniform"
      ic_uniform_no3   = 3.0e-5
      ic_uniform_phy   = 3.0e-7
      ic_uniform_phyfe = 3.0e-12
      ic_uniform_pchl  = 3.0e-9
      ic_uniform_zoo   = 2.0e-7
      ic_uniform_zoofe = 2.0e-12
      ic_uniform_o2    = 2.0e-4
      ic_uniform_dic   = 2.25e-3
      ic_uniform_alk   = 2.4e-3
      ic_uniform_fe    = 5.0e-10

The 13 tracers are written by default; the 32 process and flux fields are
opt-in (:doc:`diagnostics`). Check a new input with
``rdb --validate-only case.toml`` before running it. The step-by-step guide,
including the file formats of ``co2_file`` and ``dust_file``, is
``docs/howto/run_wombatlite.md``, and a full global example is
``validation_examples/ocean/global_1deg/global_1deg_ice_om3_wombatlite.toml``.


Output and diagnostics
======================

``[ocean.diag]`` controls what is written.

.. code-block:: toml

   [ocean.diag]
      enabled = true
      filename = "double_gyre"
      dt_out = 1.0  # time_unit = "day" above

   [output]
      output_dir = "./out_double_gyre_mom6"

Files are written **per rank** as
``<output_dir>/<filename>_rank_NNNNNN.nc``, with no gather;
``tools/merge_output.py`` stitches them offline. To get one file from a
multi-rank run directly, see :ref:`one-file-per-run`.

Selecting fields
----------------

``[ocean.diag] diags`` takes a token list naming what to output. Each
token may carry suffixes selecting a time operation and an output vertical
grid, so a single knob covers instantaneous values, time means, extrema and
integrals, on layers or remapped to :math:`z`, sigma, z\* or density bins.
The full list of fields you can name, with units and the knobs some of them
need, is on :doc:`diagnostics`; the sea-ice fields are also described on
:doc:`sea_ice`. It includes fields and global totals with the names of MOM6, for
comparison with ACCESS-OM3.

``vgrid`` sets the default output vertical grid for the whole stream —
``layer`` (the default, native model layers), ``z_fixed``, ``sigma``,
``zstar`` or ``density``. Remapping is done only for the output (for a time
mean or extremum, every step as the field is accumulated); the model always
computes on its own coordinate.

Cadence and cost
----------------

Diagnostics are filled **on the device** and pulled back to the host only
when the cadence fires. Pulling every step instead costs about three times
as much.

.. warning::

   ``dt_out`` is easy to underestimate. A frame of a
   :math:`600 \times 600 \times 50` case is roughly 0.9 GB; eighty frames
   of that fill a disk. Set ``dt_out`` from how much output you can store,
   not from how much you would like.

``[ocean.diag] output_precision = "single"`` halves the bytes per frame
on the diagnostic stream, which is write-bandwidth-bound. It is deliberately
scoped to that one stream: restarts and the console conservation totals stay
at working precision, so a lossy restart is not requestable. Opting in means
regenerating any baseline that byte-compares diagnostic NetCDF.

Compression is available as ``[output] compress_output`` with
``compress_level`` from 1 to 9, typically giving three- to five-fold
reduction.


.. _profiling:

Profiling
=========

The model times its main phases as named profiler regions
(``src/core/rdb_profiler.F90``). Two optional build settings send those
regions to an external profiler. Both are off by default and change no
results. The region ``ocean_diag_step`` holds the cost of the diagnostics:
filling, remapping and averaging the fields, and writing the files.

**Nsight Systems on one node.** Build with ``-DRDB_ENABLE_NVTX=ON`` and run
under ``nsys profile``. Each region shows up as an NVTX range on the
timeline.

**Caliper across ranks and nodes.** nsys does not follow a run across
nodes. For that, build with ``-DRDB_ENABLE_CALIPER=ON`` and name a
`Caliper <https://github.com/LLNL/Caliper>`_ configuration in the
environment variable ``RDB_CALIPER_CONFIG`` at run time:

.. code-block:: bash

   cmake -B build_cc90 -S . -DRDB_ENABLE_GPU=ON -DRDB_ENABLE_MPI=ON \
         -DRDB_ENABLE_CALIPER=ON
   cmake --build build_cc90 -j

   # min/avg/max time per region across ranks
   export RDB_CALIPER_CONFIG='runtime-report(profile.mpi,calc.inclusive,output=caliper_report.txt)'
   mpirun -np 8 ./build_cc90/rdb case.toml

* Without ``RDB_CALIPER_CONFIG`` a Caliper build behaves like any other.
  A configuration Caliper rejects is logged as a warning and the run
  continues unprofiled.
* The report is written at the end of the run. Every rank takes part, so
  a run that stops early writes no report.
* CMake uses an installed Caliper if ``find_package(caliper CONFIG)``
  finds one (``caliper_DIR``, ``caliper_ROOT`` or ``CMAKE_PREFIX_PATH``).
  Otherwise it fetches and builds Caliper v2.16.0;
  ``FETCHCONTENT_SOURCE_DIR_CALIPER`` points it at a local checkout
  instead. The configure summary prints which one it used on the
  ``Caliper:`` line.
* On the NVHPC GPU build, Caliper is built with CUPTI, and
  ``RDB_CALIPER_CONFIG='cuda-activity-report(output=caliper_gpu.txt)'``
  asks for GPU activity per region. CUPTI does not yet see the kernels
  NVHPC launches, so that report's GPU-time column is empty for now.
