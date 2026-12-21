.. _biogeochemistry:

---------------------------------------
Ocean biogeochemistry: WOMBAT-lite
---------------------------------------

.. contents::
   :local:

Roundabout carries an optional ocean biogeochemistry (BGC) package,
WOMBAT-lite: a nutrient-phytoplankton-zooplankton-detritus (NPZD) ecosystem
with iron, chlorophyll, oxygen, calcium carbonate and the seawater carbonate
system, plus particle sinking, a sediment, air-sea CO2 and O2 exchange and the
external inputs of river runoff, dust iron and an atmospheric CO2 series. It
lives under ``src/bgc/`` and is driven by the ``[ocean.wombatlite]`` input
group.

Everything on this page is **off by default**. An input without
``[ocean.wombatlite] enable = true`` registers no tracer, allocates nothing and
gives byte-identical results. The per-module and per-procedure detail is in the
``!!`` docstrings of ``src/bgc/rdb_wombatlite*.F90``, rendered in the API
documentation; this page describes the model those modules implement.


Origin and reference
====================

WOMBAT-lite is the World Ocean Model of Biogeochemistry And Trophic-dynamics in
its "lite" form, developed by Pearse Buchanan, Richard Matear and Matthew
Chamberlain (CSIRO) and described in Buchanan et al. (2025). Roundabout's
version is adapted from the WOMBAT-lite code of ACCESS-NRI's
`GFDL-generic-tracers <https://github.com/ACCESS-NRI/GFDL-generic-tracers>`_
repository at commit ``4d926d1`` (``generic_tracers/generic_WOMBATlite.F90``),
distributed under the Creative Commons Attribution 4.0 International licence
(CC BY 4.0). The attribution and the statement of changes are in
``LICENSES/CC-BY-4.0-WOMBAT-lite.txt``.

The seawater carbonate chemistry is ported from
`mocsy <https://github.com/jamesorr/mocsy>`_ (Orr and Epitalon 2015), MIT
License, Copyright (c) 2014 jamesorr, reduced to the option set ACCESS-OM3
uses. The pH solver is not ported: it is an independent implementation of the
Munhoven (2013) solver class for the alkalinity of Dickson (1981) and Dickson
et al. (2007).

**ACCESS-OM3 is the parity reference.** Where the model description and the
OM3 code disagree, or the description is silent, Roundabout follows the OM3
code, and each such place is marked ``Parity`` in the source. The ecosystem,
carbonate, sinking and gas-exchange kernels are checked against reference data
generated from the OM3 code (``test_wombatlite_eco``,
``test_wombatlite_carbonate``, ``test_wombatlite_sink``,
``test_wombatlite_gasex``). Every place where Roundabout departs from OM3 is
listed in `Differences from the reference`_. See :doc:`references` for the
licensing and the acknowledgement.


The tracers
===========

``[ocean.wombatlite] enable`` registers 13 tracers as passive tracers of the
ordinary tracer registry. Advection, the ALE remap, vertical, lateral and Redi
diffusion, halo and fold exchange, sponges and open boundaries, fresh-water
dilution and restarts carry them with no extra code. All 13 are stored as
concentrations in mol kg\ :sup:`-1`, as every tracer is.

.. list-table::
   :header-rows: 1
   :widths: 12 44 44

   * - Name
     - Pool
     - Notes
   * - ``no3``
     - Nitrate
     - The model's single macronutrient.
   * - ``phy``
     - Phytoplankton carbon
     -
   * - ``phyfe``
     - Phytoplankton iron
     - ``phyfe/phy`` is the phytoplankton Fe:C quota.
   * - ``pchl``
     - Phytoplankton chlorophyll
     - Carried in the carbon-equivalent mol kg\ :sup:`-1` the reference uses
       (12 g per mol), so ``pchl/phy`` is the Chl:C mass ratio.
   * - ``zoo``
     - Zooplankton carbon
     -
   * - ``zoofe``
     - Zooplankton iron
     -
   * - ``det``
     - Detrital carbon
     - Sinks with ``sinking``.
   * - ``detfe``
     - Detrital iron
     - Sinks with the detritus.
   * - ``caco3``
     - Calcium carbonate
     - Sinks at ``wcaco3/wdetbio`` of the detritus speed.
   * - ``o2``
     - Dissolved oxygen
     - Exchanged with the air under ``gas_exchange``.
   * - ``dic``
     - Dissolved inorganic carbon (DIC)
     - Exchanged with the air under ``gas_exchange``.
   * - ``alk``
     - Total alkalinity (ALK)
     -
   * - ``fe``
     - Dissolved iron (dFe)
     -

With ``sinking`` on, the slot also holds three sediment pools per column
(``det_sediment``, ``detfe_sediment``, ``caco3_sediment``, mol m\ :sup:`-2`)
and three cumulative burial ledgers (carbon, iron, CaCO3), all
restart-registered.

The tracers are **not** in the conservation ledger that the console line
reports (``budget_id = NONE``), and KPP's non-local transport is not applied to
them. With ``sources`` off they are pure passive tracers: a tracer seeded as a
copy of salinity stays bitwise equal to salinity
(``test_ocean_wombatlite_registry``).


How a step runs
===============

The source step runs **once per thermo interval**, with
:math:`\Delta t = \Delta t_{\mathrm{therm}}` (``dt_fixed`` times
``[time] dt_therm_ratio``), from one of two call sites in
``rdb_ocean_dyn``:

* **Deferred** (``dt_therm_ratio > 1`` and ``diabatic_first = false``, the OM3
  order): from ``apply_deferred_thermo``, after the surface fluxes, the
  fresh-water mass step, shortwave and restoring, geothermal heat and the
  ideal-age source, and before the vertical diffusion of the tracers. The
  sinking solve follows that diffusion.
* **In-stage** (otherwise): from the ``pred_corr`` corrector stage of the thermo
  step, after the ideal-age source; the sinking solve follows the vertical
  mixing.

``sources`` therefore needs ``[ocean.bt] split_scheme = "pred_corr"`` on the
split solver. ``ssp_rk2`` and the unsplit solver are refused at configure, and
so is every other missing prerequisite (see `Inputs and refusals`_).

Every outer step, outside the source call, the engine folds the step's inputs
into window means that the next source call consumes: the bulk forcing's wind,
open-water fraction and sea-level pressure (``gas_exchange``), the dust flux
(``dust_file``) and the liquid runoff (``runoff_loads``). Each is a running mean
:math:`a \leftarrow a + (x - a)\,w` with :math:`w = \Delta t/(t_a + \Delta t)`,
bitwise the plain value at ``dt_therm_ratio = 1``, and restart-registered so a
checkpoint inside an interval resumes bit for bit.

Inside one source call (``ocean_wombatlite_source``), in order:

#. The visible light at the surface (``par0``) and the boundary-layer depth
   (``hbl``: the EPBL mixed-layer depth, else the KPP boundary-layer depth).
#. The light sweep down each column, from the **start-of-step** pools.
#. The carbonate system of every live cell from the start-of-step pools. A
   failed solve anywhere stops every rank in the same interval.
#. With ``gas_exchange``: the air-sea CO2 and O2 fluxes from the same
   start-of-step surface state (with ``co2_file``, the CO2 series value at the
   middle of the forcing window).
#. The ecosystem: :math:`n_{\mathrm{sub}} = \max(1, \mathrm{nint}(\Delta t /
   \Delta t_{\mathrm{npzd}}))` sub-steps of
   :math:`\Delta t/n_{\mathrm{sub}}`, with ``dt_npzd`` = 900 s by default (OM3
   runs 8 x 900 s in a 7200 s interval). Light and carbonate are held at their
   start-of-step values over all sub-steps.
#. The dissolved-iron floor.
#. With ``sinking``: the sinking speeds, then the sediment remineralisation into
   the bottom water.
#. The deposits into the first live layer from the top: the gas fluxes, then
   the runoff loads and virtual fluxes, then the dust iron.

Dead layers (:math:`h \le` ``H_VANISHED``) are skipped by every kernel; the
column top and bed are the first live layers from the top and from the bed.


Ecosystem
=========

The ecosystem is cell-local (``rdb_wombatlite_eco``). The equations below are
those of the code. Inside the kernel a concentration :math:`X` in
mol kg\ :sup:`-1` is converted to mmol m\ :sup:`-3` by dividing by
:math:`c_m = 10^{-3}/\rho_0` (:math:`\rho_0 = 1035\ \mathrm{kg\,m^{-3}}`), and
iron to µmol m\ :sup:`-3` by dividing by :math:`10^{-3} c_m`; a subscript
:math:`m` marks the converted value. :math:`T` is the model temperature in °C
and :math:`S` the salinity. Rates use the pools floored at zero; a negative pool
is carried through, never clipped.

Time stepping
-------------

Each sub-step updates the pools one by one in the fixed order phy, pchl, zoo,
zoofe, det, no3, fe, phyfe, detfe, o2, caco3, dic, alk. The sources of a pool are
explicit from the sub-step-start state, and a loss that is proportional to the
pool itself is implicit (Patankar 1980; Burchard et al. 2003):

.. math::

   X^{*} = X^{n} + \Delta t_{\mathrm{sub}}\,(\text{sources} - \text{explicit losses}),
   \qquad
   X^{n+1} = \min(0, X^{*}) + \frac{\max(0, X^{*})}{1 + \Delta t_{\mathrm{sub}}\,k},

and the loss rate that later pools receive is :math:`k\,X^{n+1}`, from the new
value. :math:`k` is the quadratic mortality for phy and zoo, the
remineralisation for det, the dissolution for caco3, and coagulation plus
uptake for fe.

Temperature, light and nutrient limitation
------------------------------------------

The Eppley temperature factors are

.. math::

   f_T = b_h^{\,T}, \qquad \mu_{\max} = a\, b_a^{\,T},

with :math:`a` = ``abioa``, :math:`b_a` = ``bbioa`` and :math:`b_h` =
``bbioh``. Large phytoplankton biomass raises the half-saturations through a
size factor, and nitrate and iron limit growth (iron as a Droop quota):

.. math::

   s_f = \max\!\bigl(0.1,\ \max(0, P_m - P_{\mathrm{biot}})^{0.37}\bigr), \qquad
   L_N = \frac{N_m}{N_m + k_N s_f},

.. math::

   L_{Fe} = \min\!\Bigl(1,\ \max\!\Bigl(0,\ \frac{Q_{Fe} - Q_{Fe}^{\min}}{Q_{Fe}^{\mathrm{opt}}}\Bigr)\Bigr),
   \qquad Q_{Fe} = \frac{\mathrm{phyfe}}{\mathrm{phy}},

where :math:`Q_{Fe}^{\min}` is a minimum quota that grows with the Chl:C ratio
and with :math:`L_N` (three terms, written out in the kernel). With
:math:`\theta = \mathrm{pchl}/\mathrm{phy}` the Chl:C ratio and :math:`I` the
layer-mean PAR (`Light`_),

.. math::

   L_I = 1 - e^{-\alpha\,\max(\theta, \theta_{\min})\,I}, \qquad
   \mu = \mu_{\max}\, L_I\, \min(L_N, L_{Fe}), \qquad G = \mu\, P,

and :math:`G = 0` unless the unfloored nitrate exceeds :math:`10^{-30}`.

Chlorophyll
-----------

Chlorophyll follows phytoplankton growth and relaxes towards a photoacclimated
Chl:C ratio (Geider et al. 1997) built from the mixed-layer-mean PAR
:math:`I_{\mathrm{ml}}`:

.. math::

   \theta^{*} = \max\!\Bigl(\theta_{\min},\
     \frac{\theta_{\max}}{1 + \alpha\, I_{\mathrm{ml}}\, \theta_{\max} /
       \bigl(2\, \mu_{\max}^{\mathrm{day}} \max(0.01, \min(L_N, L_{Fe}))\bigr)}\Bigr),
   \qquad
   \frac{\mathrm{d}\,\mathrm{pchl}}{\mathrm{d}t}\Big|_{\mathrm{growth}} =
     \mu\, \mathrm{pchl} + \frac{\theta^{*} - \theta}{\tau_\theta}\, P,

with :math:`\mu_{\max}^{\mathrm{day}}` the growth rate per day. Chlorophyll
loses its share :math:`\theta` of every phytoplankton loss.

Iron
----

Uptake is semi-implicit in the dissolved iron, with up- and down-regulation by
the quota:

.. math::

   U_{Fe} = k_{\mathrm{up}}\, Fe^{n+1}, \qquad
   k_{\mathrm{up}} \propto \frac{\mu_{\max}\, Q_{Fe}^{\max} P_m\,
     \sqrt{\max(0.01, L_I)}\; r_{\uparrow}\, r_{\downarrow}}{Fe_m + k_{Fe} s_f},

.. math::

   r_{\uparrow} = 4 - \frac{4.5\, L_{Fe}}{L_{Fe} + 0.5}, \qquad
   r_{\downarrow} = \max\!\Bigl(0,\ \frac{1 - q}{|1.05 - q|}\Bigr), \qquad
   q = \frac{\mathrm{phyfe}_m}{P_m\, Q_{Fe}^{\max}},

both regulation factors being 1 when there is no phytoplankton.

The iron chemistry follows Liu and Millero (2002) for the Fe(III) solubility
:math:`Fe_{\mathrm{sol}}(T, S, [\mathrm{H^+}])`, with :math:`[\mathrm{H^+}]` from
the carbonate solve (pH 7.9 where it gave none). The colloidal iron is the
larger of 10 % of the dissolved iron and its excess over the solubility; the
rest is complexed by a strong and a weak ligand class
(``ligS`` = 0.4, ``ligW`` = 1.7 µmol m\ :sup:`-3`) whose stability constant
depends on temperature, light, pH and a dissolved organic carbon proxy
:math:`40 + 40(1 - L_N)` (after Aumont et al. 2015 and Tagliabue et al. 2023).
The free Fe(III) left by the quadratic complexation balance is scavenged onto
detritus and CaCO3,

.. math::

   S_{\mathrm{scav}} = Fe'\,\bigl(10^{-7}\,\mathrm{d^{-1}} + k_{\mathrm{scav}}
     (2 D_m + 8.3\, C_m)\bigr),

of which only the detrital share :math:`2D_m/(2D_m + 8.3C_m)` goes to ``detfe``.
Colloidal iron coagulates onto particles at a rate built from the biomass,
the DOC proxy, the detritus and the colloid aggregation term
:math:`k_{\mathrm{agg}}\,col^4/(col^4 + K_{\mathrm{col}}^4)`; one of its
biomass and detritus terms is 100 times larger in the boundary layer than below
it. ``do_colloidal_shunt = false`` removes the
colloid pool and its coagulation. After the ecosystem, every live level of a
column more than 200 m deep is raised to the dissolved-iron floor ``dfefloor``
(0.05 µmol m\ :sup:`-3`).

Mortality and grazing
---------------------

Phytoplankton die linearly, :math:`m_P f_T P`, and quadratically,
:math:`m_{P,q} P_m\, P` (implicit). Zooplankton die linearly,
:math:`m_Z f_T Z\, Z_m/(Z_m + K_Z)`, and quadratically, :math:`m_{Z,q} Z_m\, Z`
(implicit).

Grazing is a Holling type III response with prey switching (Gentleman et al.
2003) on phytoplankton and detritus. With preferences :math:`p_P, p_D`
normalised to sum to 1 and the switching exponent :math:`\sigma` =
``zoopreyswitch``,

.. math::

   \phi_i = \frac{(p_i X_{i,m})^{\sigma}}{\sum_j (p_j X_{j,m})^{\sigma}}, \qquad
   \mathcal{X} = \varepsilon_P (\phi_P P_m)^2 + \varepsilon_D (\phi_D D_m)^2,

.. math::

   g = \frac{g_{\max} f_T\, L_{O_2}^{z}\, \mathcal{X}}{g_{\max} f_T + \mathcal{X}},
   \qquad
   \mathrm{Gr}_P = g\, Z\, \frac{\varepsilon_P (\phi_P P_m)^2}{\mathcal{X}}, \quad
   \mathrm{Gr}_D = g\, Z\, \frac{\varepsilon_D (\phi_D D_m)^2}{\mathcal{X}},

with :math:`L_{O_2}^{z} = \min(1, \max(0, 1 - e^{-O_{2,m}/10}))`, and no grazing
when :math:`\mathcal{X} \le 10^{-10}`. Of what is grazed, the fraction
:math:`1 - \epsilon_{\mathrm{ing}}` is egested to detritus,
:math:`\epsilon_{\mathrm{ing}}\epsilon_{\mathrm{ass}}` is assimilated into
zooplankton and :math:`\epsilon_{\mathrm{ing}}(1 - \epsilon_{\mathrm{ass}})` is
excreted to the dissolved pools; iron is split the same way with its own
efficiencies and the prey's Fe:C ratio.

Remineralisation
----------------

Detritus remineralises at a rate quadratic in detritus, limited by oxygen:

.. math::

   R_D = r_D\, f_T\, L_{O_2}\, D_m\, D, \qquad
   L_{O_2} = \min(1, \max(0, 1 - e^{-O_{2,m}})),

implicit in :math:`D`, with :math:`r_D` = ``detlrem`` in
m\ :sup:`3` mmol\ :sup:`-1` s\ :sup:`-1`.

Calcium carbonate
-----------------

CaCO3 is produced in proportion to the quadratic mortality and to the
undissolved part of the phytoplankton grazing, at the ratio

.. math::

   R_{\mathrm{PIC}} = \min\!\Bigl(0.3,\ \bigl(f_{\mathrm{inorg}} +
     10^{\min(2,\ -3 + 4.31\times10^{-6}\,[\mathrm{HCO_3^-}]/[\mathrm{H^+}])}\bigr)
     \bigl(0.55 + 0.45 \tanh(T - 4)\bigr)\Bigr),

after Lehmann and Bach (2025), with
:math:`[\mathrm{HCO_3^-}] = \mathrm{DIC} - [\mathrm{CO_3^{2-}}] - [\mathrm{CO_2^*}]`.
It dissolves (implicitly) at

.. math::

   k_{\mathrm{diss}} = k_{\mathrm{cal}} \max(0, 1 - \Omega_c)^{2.2}
     + k_{\mathrm{ara}} \max(0, 1 - \Omega_a)^{1.5}
     + d_{\mathrm{det}}\, r_D f_T L_{O_2} D_m^2
     + \frac{f_{\mathrm{gut}}\, \mathrm{Gr}_D}{D},

the last two terms being dissolution in detrital microenvironments and in
zooplankton guts (Kwon et al. 2024). ``do_caco3_dynamics = false`` replaces this
by a fixed ratio :math:`f_{\mathrm{inorg}} + 0.025` and the fixed rate
``caco3lrem``.

Nitrogen fixation
-----------------

Nitrogen fixation is implicit: no diazotroph pool is carried. Above 15.8 °C,

.. math::

   N_{\mathrm{fix}} = \mu_{\mathrm{tri}}(T)\,(1 - L_N)\,
     \min\!\Bigl(\frac{Fe_m}{Fe_m + k_{\mathrm{tri}}},\
       1 - e^{-\alpha_{\mathrm{tri}}\theta_{\mathrm{tri}} I}\Bigr)\,
     \frac{50}{300}\, 10^{-6},

with :math:`\mu_{\mathrm{tri}}` a cubic fit in :math:`T` (per day, floored at
0). It adds nitrate and nothing else. ``do_nitrogen_fixation = false`` turns it
off.

The tendencies
--------------

With :math:`B = R_D + M_Z^{l} + E_P + E_D + M_P^{l} - G` the net
remineralisation of organic carbon (:math:`M^l` the linear mortalities and
:math:`E` the excretion), :math:`\Pi` the CaCO3 production and :math:`\Delta` its
dissolution:

.. math::

   \frac{\mathrm{d}P}{\mathrm{d}t} &= G - M_P^{l} - \mathrm{Gr}_P - M_P^{q} \\
   \frac{\mathrm{d}Z}{\mathrm{d}t} &= A_P + A_D - M_Z^{l} - M_Z^{q} \\
   \frac{\mathrm{d}D}{\mathrm{d}t} &= \mathrm{Eg}_P + \mathrm{Eg}_D + M_P^{q} + M_Z^{q} - \mathrm{Gr}_D - R_D \\
   \frac{\mathrm{d}N}{\mathrm{d}t} &= \tfrac{16}{122}\, B + N_{\mathrm{fix}} \\
   \frac{\mathrm{d}O_2}{\mathrm{d}t} &= -\tfrac{164}{122}\, B \\
   \frac{\mathrm{d}C}{\mathrm{d}t} &= \Pi - \Delta \\
   \frac{\mathrm{d}\,\mathrm{DIC}}{\mathrm{d}t} &= B - \Pi + \Delta \\
   \frac{\mathrm{d}\,\mathrm{ALK}}{\mathrm{d}t} &= -\tfrac{16}{122}\, B + 2(\Delta - \Pi)

where :math:`A` is assimilation and :math:`\mathrm{Eg}` egestion. The iron pools
follow the same fluxes times the Fe:C ratio of their source, plus uptake,
scavenging and coagulation.

Conservation
------------

``test_wombatlite_eco`` checks, over a closed cell (the dissolved-iron floor
excluded):

* carbon, :math:`\mathrm{DIC} + P + Z + D + C`, is conserved;
* nitrogen, :math:`N + \tfrac{16}{122}(P + Z + D)`, changes only by the fixed
  nitrogen;
* iron, :math:`Fe + \mathrm{phyfe} + \mathrm{zoofe} + \mathrm{detfe}`, changes only
  by the scavenging onto CaCO3 (the leak the reference has while CaCO3 > 0);
* alkalinity changes by :math:`-(\Delta N - N_{\mathrm{fix}}) - 2\,\Delta C`.

``test_wombatlite_sink`` closes the carbon, iron and alkalinity inventories of a
column with the sediment pools, the burial ledgers and the sediment iron-floor
ledger, and the nitrogen inventory when benthic denitrification is off. The
engine-level tests close the carbon budget with the integrated air-sea CO2 flux
and the runoff loads, and the iron budget with the integrated dust flux.


Light
=====

The light kernel (``rdb_wombatlite_light``) runs once per source call from the
start-of-step pools. The visible PAR at the surface is

.. math::

   I_0 = 0.42\, \max(0, \mathrm{sw\_net}),

the 0.42 being the visible share of Manizza et al. (2005). :math:`I_0` is split
evenly into a blue, a green and a red band, each attenuated in layer :math:`k`
by pure water and chlorophyll (a 61-row three-band table indexed by
:math:`\mathrm{nint}(41 + 20 \log_{10} \mathrm{chl})`, chl in mg m\ :sup:`-3`
clipped to 0.05 to 10), detritus (Dutkiewicz et al. 2015) and CaCO3
(Soja-Wozniak et al. 2019):

.. math::

   e_{b,k} = \bigl(K_b(\mathrm{chl}) + \beta^{D}_b\, D_N + \beta^{C}_b\, C_{\mathrm{mass}}\bigr)\, h_k,
   \qquad
   I_k = \sum_{b=1}^{3} \frac{I^{\mathrm{top}}_{b,k} \bigl(1 - e^{-e_{b,k}}\bigr)}{e_{b,k}},

the layer-mean PAR (Baird et al. 2020, eq. 19). The mixed-layer mean
:math:`I_{\mathrm{ml}}` averages :math:`I_k` over the layers whose lower
interface is at or above the boundary-layer depth; below it a layer uses its own
:math:`I_k`. The euphotic depth is the lower interface of the deepest layer whose
mid-point PAR exceeds 1 % of :math:`I_0` and 0.01 W m\ :sup:`-2`.


Carbonate chemistry
===================

``rdb_wombatlite_carbonate`` solves the carbonate system of every live cell at
the depth of the layer's lower interface, with phosphate taken as
:math:`\mathrm{NO_3}/16` and silicate held at
:math:`35\times10^{-3}/1035` mol kg\ :sup:`-1`. It is mocsy's ``vars`` for one
point with OM3's option set: concentrations in mol kg\ :sup:`-1`, potential
temperature, pressure from depth at 30° latitude (Saunders 1981), total boron of
Lee et al. (2010), K1 and K2 of Millero (2010), KF of Dickson and Riley (1979),
the in-situ pressure gas option and 1 atm. Calcium is
:math:`0.02128/40.078 \cdot S/1.80655` (Riley and Tongudai 1967). OM3's input
guards come first. It returns [H\ :sup:`+`] (total scale), CO2\*,
CO3\ :sup:`2-`, the calcite and aragonite saturation states
:math:`\Omega_c, \Omega_a`, pCO2 and the solubility :math:`\alpha`.

``carbonate_ts = "as_is"`` (the default, OM3 parity) hands the model's T and S
over as they are. Under ``[ocean.eos] ts_convention = "cons_abs"``,
``"convert"`` turns conservative temperature and absolute salinity into potential
temperature and practical salinity first.

A failed or non-finite solve gives NaN, never a silent bracket value, and the
count of failed owned cells is reduced over the ranks so that every rank stops in
the same interval.


Sinking and the sediment
========================

With ``sinking`` on (``rdb_wombatlite_sink``), detritus, detrital iron and CaCO3
sink at

.. math::

   w_0 = w_{\mathrm{bio}} \max(0, P_{\mathrm{surf},m} - P_{\mathrm{biot}})^{0.21}
     + 10\ \mathrm{m\,d^{-1}} \cdot \frac{C}{C + D},
   \qquad
   w(z) = w_0 + \max\!\Bigl(0,\ \frac{z}{5000\ \mathrm{m}}\,(w_{\max} - w_0)\Bigr),

with :math:`P_{\mathrm{surf}}` the phytoplankton of the first live layer and
:math:`z` the depth of the layer's lower interface; the pull towards
:math:`w_{\max}` continues below 5000 m, so it is not a cap. CaCO3 sinks at
``wcaco3/wdetbio`` of this speed. The speeds come from the end-of-step pools.

The sinking is a first-order upwind, backward-Euler term **coupled into the
vertical-diffusion tridiagonal** of the three tracers (``vmix%ks``, else
``K_v_tracer``): unconditionally positive at any Courant number, exactly
conservative, and with what leaves the bed layer becoming the deposit into the
sediment pools.

The sediment sees the thickness-weighted mean of the lowest
``bottom_thickness`` metres of live water. Each step it remineralises at
:math:`\min(1, \Delta t\, r_{\mathrm{sed}}\, b_h^{T})` of its pool and returns
nitrate, oxygen, DIC, alkalinity and iron to the bed layer, with benthic
denitrification (Bohlen et al. 2012) removing nitrate as

.. math::

   f_{\mathrm{dn}} = \min\!\bigl(0.9 \cdot \tfrac{94}{122},\ 0.083 + 0.21 \cdot
     0.98^{\,O_{2,m} - N_m}\bigr).

The sediment CaCO3 dissolves at
:math:`k_{\mathrm{sed}} b_h^{T} \max(1 - \Omega_{\max}, 1 - \Omega_{\mathrm{sed}})^{4.5}`,
with :math:`\Omega_{\mathrm{sed}}` from a pore-water carbonate solve of the bottom
water plus the sediment carbon spread over ``bottom_thickness``. In columns no
deeper than 200 m the sediment iron pool is raised to 30 µmol m\ :sup:`-2`, an
external source booked in the ledger ``fe_sed_floor``.

With ``do_burial``, a fraction of the deposit is buried for good (Dunne et al.
2007):

.. math::

   f_{\mathrm{bury}} = 0.013 + \frac{0.53\, f^2}{(7 + f)^2}, \qquad
   f_{\mathrm{bury}}^{Fe} = f_{\min} + (f_{\max} - f_{\min})
     \bigl(1 - \tanh(f/O_{2,m})\bigr),

with :math:`f` the carbon rain in mmol C m\ :sup:`-2` d\ :sup:`-1`; anoxic water
gives the minimum iron fraction.


Air-sea gas exchange
====================

With ``gas_exchange`` on (``rdb_wombatlite_gasex``), CO2 enters ``dic`` and O2
enters ``o2`` through the OCMIP-2 flux (Najjar and Orr 1999), positive into the
ocean:

.. math::

   F = k_w\,\bigl(\alpha\, x_{\mathrm{gas}}\, p_{\mathrm{atm}} - c_{\mathrm{surf}}\bigr),
   \qquad
   k_w = (1 - a_{\mathrm{ice}})\, \frac{0.31}{3.6\times10^{5}}\, u_{10}^2
     \sqrt{\frac{660}{\mathrm{Sc}}},

with the Wanninkhof (1992) coefficient and the Wanninkhof (2014) Schmidt
numbers. For CO2, :math:`\alpha` and :math:`c_{\mathrm{surf}} = [\mathrm{CO_2^*}]`
come from the carbonate solve of the surface layer, both times
:math:`\rho_0 = 1035`. For O2, :math:`\alpha` is the Garcia and Gordon (1992)
solubility per atm of O2. :math:`u_{10}^2`, the open-water fraction and the
sea-level pressure (``psl/pa_per_atm``) are interval means of the bulk forcing.
The flux is evaluated from the start-of-call surface state and deposited
explicitly into the first live layer after the ecosystem, as
:math:`c \leftarrow c + F\,\Delta t/(\rho_0 h)`. The piston velocity is capped at
:math:`h_{\mathrm{eff}}/\Delta t`, :math:`h_{\mathrm{eff}} = \max(h_{\mathrm{top}},
h_{\mathrm{bl}})` bounded by the live column, which only acts in thin layers.

The atmospheric mole fractions are ``xco2`` and ``xo2``. With ``co2_file``, a
CO2 series read at configure replaces ``xco2``, interpolated linearly in
absolute time at the middle of the forcing window each source call consumes.


External inputs
===============

All three are deposited into the first live layer at the end of the source call,
before the implicit vertical solve (``rdb_wombatlite_inputs``,
``rdb_wombatlite_dust``):

* **Runoff loads** (``runoff_loads``): liquid river runoff carries ``no3``,
  ``det``, ``dic`` and ``alk`` at the fixed concentrations ``runoff_*``,
  :math:`F_x = c_x\, \overline{\mathrm{lrunoff}}`, with the interval-mean liquid
  runoff of ``[ocean.dataovr]``. Frozen runoff carries nothing.
* **Virtual fluxes** (``virtual_flux``): ``no3``, ``dic`` and ``alk`` (not
  ``det``) follow the file SSS restoring,
  :math:`F_x = s\, (x_{\mathrm{global}}/S_{\mathrm{global}})\, F_{\mathrm{restore}}`
  after its net-zero adjustment, so each integrates to zero.
* **Dust iron** (``dust_file``): :math:`F = \mathrm{dust\_factor}\cdot
  \mathrm{SFe}` into ``fe`` on wet cells, a monthly climatology of soluble iron
  deposition such as that of Hamilton et al. (2020), as the interval mean of the
  per-step flux. ``dust_under_ice = "open_water"`` weights it by the open-water
  fraction.


Parameters
==========

The parameter values are OM3's (``wl_params_default`` in
``rdb_wombatlite_types``). Rates the code divides by 86 400 are given here per
day. Only the rows marked *knob* can be set from the input; the rest are fixed.

.. list-table::
   :header-rows: 1
   :widths: 22 18 18 42

   * - Name
     - Value
     - Units
     - Meaning
   * - ``Rho_0``
     - 1035
     - kg m-3
     - Reference density of the unit conversions and the gas flux
   * - ``dt_npzd`` (*knob*)
     - 900
     - s
     - Ecosystem sub-step
   * - ``alphabio``
     - 3
     -
     - Initial slope of the P-I curve
   * - ``abioa``, ``bbioa``
     - 1, 1.070
     - d-1, -
     - Autotrophic growth at 0 °C and its Eppley base
   * - ``bbioh``
     - 1.072
     -
     - Eppley base of heterotrophic rates
   * - ``phykn``, ``phykf``
     - 2, 1
     - mmol m-3, µmol m-3
     - Nitrate and iron half-saturations
   * - ``phybiot``
     - 0.6
     - mmol m-3
     - Biomass above which the size factor grows
   * - ``phyminqc``, ``phymaxqc``
     - 0.004, 0.030
     - mg mg-1
     - Minimum and maximum Chl:C
   * - ``phytauqc``
     - 1
     - d
     - Chl:C relaxation time
   * - ``phyoptqf``, ``phymaxqf``
     - 10e-6, 50e-6
     - mol mol-1
     - Optimal and maximum Fe:C quota
   * - ``phylmor``, ``phyqmor``
     - 0.0035, 0.05
     - d-1, m3 mmol-1 d-1
     - Linear and quadratic phytoplankton mortality
   * - ``alphabio_tri``, ``trikf``, ``trichlc``, ``trin2c``
     - 1.8, 0.125, 0.01, 50/300
     - -, µmol m-3, -, -
     - Nitrogen-fixer slope, iron half-saturation, Chl:C, N:C
   * - ``zooCingest``, ``zooCassim``
     - 0.86, 0.40
     -
     - Zooplankton carbon ingestion and assimilation
   * - ``zooFeingest``, ``zooFeassim``
     - 0.20, 0.86
     -
     - Zooplankton iron ingestion and assimilation
   * - ``fgutdiss``
     - 0.75
     -
     - Fraction of gut CaCO3 that dissolves
   * - ``zoogmax``
     - 3.3
     - d-1
     - Maximum grazing rate at 0 °C
   * - ``zooepsphy``, ``zooepsdet``
     - 0.30, 1.0
     - m3 mmol-1 d-1
     - Prey capture coefficients
   * - ``zoopreyswitch``, ``zprefphy``, ``zprefdet``
     - 1.8, 1, 1
     -
     - Prey-switching exponent and preferences
   * - ``zookz``
     - 0.25
     - mmol m-3
     - Half-saturation of the linear zooplankton mortality
   * - ``zoolmor``, ``zooqmor``
     - 0.001, 0.8
     - d-1, m3 mmol-1 d-1
     - Linear and quadratic zooplankton mortality
   * - ``detlrem``
     - 0.3
     - m3 mmol-1 d-1
     - Detritus remineralisation at 0 °C
   * - ``f_inorg``
     - 0.045
     -
     - Base PIC:POC ratio
   * - ``disscal``, ``dissara``
     - 0.10, 0.10
     - d-1
     - Calcite and aragonite dissolution
   * - ``dissdet``
     - 0.2
     -
     - Detrital-microenvironment dissolution coefficient
   * - ``caco3lrem``
     - 0.01
     - d-1
     - CaCO3 dissolution with ``do_caco3_dynamics = false``
   * - ``ligS``, ``ligW``
     - 0.4, 1.7
     - µmol m-3
     - Strong and weak ligands
   * - ``dfefloor``
     - 0.05
     - µmol m-3
     - Dissolved-iron floor in columns deeper than 200 m
   * - ``kscav_dfe``
     - 0.01
     - m3 mmol-1 d-1
     - Particle scavenging of iron
   * - ``kcoag_dfe``
     - 1e-7
     - d-1 (scaled)
     - Colloid coagulation
   * - ``kagg_col``, ``kagg_kcol``
     - 0.1, 2
     - d-1, µmol m-3
     - Colloid aggregation rate and half-saturation
   * - ``wdetbio``, ``wdetmax``
     - 25, 42
     - m d-1
     - Detritus sinking speed factor and the speed at 5000 m
   * - ``wcaco3``
     - 12.5
     - m d-1
     - CaCO3 sinking speed factor
   * - ``bottom_thickness`` (*knob*)
     - 0.1
     - m
     - Bottom water the sediment sees
   * - ``detlrem_sed``, ``caco3lrem_sed``
     - 0.01, 0.01
     - d-1
     - Sediment remineralisation and dissolution at 0 °C
   * - ``omegamax_sed``
     - 0.8
     -
     - Ceiling of the pore-water saturation in the dissolution law
   * - ``detfesedfloor``
     - 30
     - µmol m-2
     - Sediment iron floor in columns up to 200 m deep
   * - ``ffeburymin``, ``ffeburymax``
     - 0.5, 0.9
     -
     - Range of the buried iron fraction

The process switches ``do_caco3_dynamics``, ``do_colloidal_shunt``,
``do_nitrogen_fixation``, ``do_burial`` and ``do_benthic_denitrification`` are
knobs, all on by default.


Inputs and refusals
===================

The input knobs, their defaults and units are in
``docs/generated_nml_knobs.md`` (section ``[ocean.wombatlite]``), and how to
switch the package on, stage by stage, is in :doc:`running_simulations` and
``docs/howto/run_wombatlite.md``. The configuration is refused, with a message,
when:

* ``sources`` is on without ``enable``, under ``split_scheme = "ssp_rk2"``, on the
  unsplit solver, with ``[ocean.thermo] enable_thermodynamics = false``,
  without the ``[ocean.forcing]`` component set and ``[ocean.thermo] sw_source = "q_sw"``, with
  an ice-shelf cavity (``[ocean.cavity_dyn] enable``), without a boundary-layer
  depth (neither ``[ocean.epbl] enable`` nor KPP with ``use_closure``), or with
  ``dt_npzd < 1``;
* ``ic_source = "uniform"`` with ``sources`` and ``ic_uniform_dic`` or
  ``ic_uniform_alk`` not positive (the default is 0, so a uniform start must set
  both);
* ``sinking``, ``gas_exchange``, ``runoff_loads``, ``virtual_flux`` or
  ``dust_file`` is on without ``sources``;
* ``gas_exchange`` has no bulk forcing (unless the test-only
  ``wind_const >= 0``), ``xco2`` or ``xo2`` is outside [0, 1], or
  ``pa_per_atm <= 0``;
* ``runoff_loads`` lacks ``[ocean.forcing] freshwater = "mass"`` or an
  ``[ocean.dataovr]`` ``lrunoff`` file;
* ``virtual_flux`` lacks the file SSS restoring (``[ocean.restore]``
  ``sss_file``, salt restoring on, ``piston_s > 0``) or has
  ``sal_global <= 0``;
* ``co2_file`` lacks ``gas_exchange``, ``[time] start_date`` or a NetCDF build,
  its records fall outside 10 to 10 000 ppm after ``co2_scale``, or the run
  leaves the table with ``co2_oor = "refuse"``;
* ``dust_file`` lacks a NetCDF build, or ``dust_under_ice = "open_water"`` has
  no bulk forcing;
* ``[ocean.diag] diags`` names a WOMBAT-lite field whose part is off (see
  :doc:`diagnostics`).

``rdb --validate-only case.toml`` runs all of these checks without stepping.


Differences from the reference
==============================

**Where Roundabout follows the OM3 code over the model description.** Each is
marked ``Parity`` in the source.

* The chlorophyll target uses ``alphabio``, the growth rate per day, a 0.01 floor
  on the limitation and :math:`\max(\theta_{\min}, \theta^{*})`.
* The two ligand powers of ten are added, not multiplied, and the bulk ligand
  constant is the concentration-weighted mean of the two classes.
* Scavenging acts on detritus and CaCO3, but only the detrital share reaches
  ``detfe``, so total iron is not conserved while CaCO3 > 0. The background
  scavenging rate is :math:`10^{-7}` per day.
* Coagulation keeps the 1/3 floor on the biomass factor, and only the particle
  and DOC terms are multiplied by ``kcoag_dfe``.
* Bicarbonate in the PIC:POC ratio uses the sub-step's DIC with CO3 and CO2\*
  from the step start; the detrital dissolution is explicit.
* Remineralisation uses O2:C = 164/122 in the water column and the sediment (the
  description says 172/122).
* The dissolved-iron floor applies on every level of a column deeper than 200 m
  (the description says below 200 m).
* Nitrogen fixation raises nitrate but not alkalinity.
* Growth is zero unless the unfloored nitrate exceeds :math:`10^{-30}`, and
  grazing is zero when the prey-capture sum is at or below :math:`10^{-10}`.
* Light and carbonate chemistry are computed once per source call and held over
  the sub-steps; a non-positive [H\ :sup:`+`] falls back to pH 7.9.
* The sinking speed keeps increasing below 5000 m.

**Where Roundabout differs from OM3.**

* Dead layers (:math:`h \le` ``H_VANISHED``) are skipped; OM3 computes them.
* The source step sees the layer thicknesses after the fresh-water mass step.
* The visible PAR is 0.42 of the net shortwave, and the boundary-layer depth is
  EPBL's or KPP's.
* The sinking speeds are those of the end-of-step pools, and the sediment fluxes
  enter as an explicit deposit ahead of the implicit diffusion (the same
  right-hand side).
* The iron burial fraction reads the bed-layer oxygen after the sediment fluxes
  and the diffusion solve, where OM3 reads it before them; this moves the iron
  sediment pool by up to :math:`4.5\times10^{-10}` (relative) in one step of the
  reference harness.
* Both gases use the start-of-call surface state; OM3 reuses the CO2
  :math:`\alpha`/:math:`c_{\mathrm{surf}}` of one interval earlier and the O2 ones
  from the end of the previous call. The gas flux is an explicit deposit, where
  OM3 puts it in the top row of the implicit solve.
* The piston velocity is capped at :math:`h_{\mathrm{eff}}/\Delta t`; OM3 has no
  cap.
* ``pa_per_atm`` defaults to the standard atmosphere, 101 325 Pa; OM3 uses
  102 500 Pa, which makes its air partial pressure 1.15 % lower (about 4.6 µatm at
  400 ppm). Set ``pa_per_atm = 102500`` for parity.
* ``xo2 = 0.21`` against a solubility normalised to 0.20946 puts the O2
  saturation 0.26 % above the exact-fraction value (OM3 does the same).
* ``dust_factor`` is the net multiplier and defaults to +1: OM3's data table
  says -1.0, which cancels its framework's own -1.0, so the net is the same
  +SFe into the ocean.
* The runoff water and its tracer load come from windows one step apart, so with
  time-varying runoff the added water carries ``runoff_*`` only to within that
  offset.


Limits
======

* **No file initial condition.** ``ic_source`` takes ``"uniform"`` or a copy of
  salinity or temperature (meant for transport checks with ``sources`` off). A
  WOA/GLODAP start is not implemented.
* **Single nutrient.** Nitrate only: no phosphate or silicate pools
  (phosphate is :math:`\mathrm{NO_3}/16` and silicate a constant in the
  carbonate solve).
* **Not in the console budget.** The tracers are outside the conservation
  ledger; use the diagnostics and the slot's flux fields for budgets.
* **No KPP non-local transport** of the tracers.
* **Unverified unit.** The unit of OM3's restoring salt flux (g or kg, a factor
  of 1000) behind ``virtual_flux`` is not verified; ``virtual_flux_scale = 1``
  takes grams.
* **Chlorophyll table provenance.** The three-band attenuation table is copied
  from the OM3 code, which cites no source for it. It is very likely the
  NEMO/PISCES table (Lengaigne et al. 2007), but that is unverified, and whether
  it may be carried here is an open question recorded in ``NOTICE``.
* **The last steps of a run.** With ``diabatic_first = true`` and a thermo ratio
  N, the first source call holds one sample of the per-step inputs (gas, runoff
  loads, dust) for the whole interval and the last N - 1 steps of a run are never
  deposited; the total deposit time is right.
* **Not output.** The piston velocities and the load fluxes stay on the slot;
  OM3's other module diagnostics are not ported.
* **No ecosystem oracle for a global run.** The global 1° example
  (``validation_examples/ocean/global_1deg/``, section 10 of its README) starts
  from a uniform state and is a smoke and throughput case, not an evaluation.


Parallel runs and GPUs
======================

**MPI.** There is no rank-count refusal. A decomposed run equals the one-rank
run bit for bit on every split, for every restart-registry field and for the
non-restart fields behind the diagnostics: decomposition cases
``wl_transport(_fold)``, ``wl_sources(_fold,_epbl,_instage)``,
``wl_sink(_instage)``, ``wl_gasex(_instage,_ice)``, ``wl_loads(_instage)``,
``wl_dust``, ``wl_full``, ``wl_full_fold``, ``wl_ice`` and ``wl_ice_fw`` of
``tests/mpi/test_ocean_decomp_bitid_mpi``. Not covered by any decomposition case:
``co2_file`` (a rank-independent host scalar), ``dust_under_ice = "open_water"``
and ``carbonate_ts = "convert"``. Failures (carbonate, sediment pore-water and
surface solves, non-finite gas or dust fluxes) are reduced over the ranks so that
every rank stops in the same interval.

**GPU.** The kernels are written for the device (explicit-shape
``do concurrent``, the work fields mapped once, transcendentals through
``rdb_safe_math``), and the unit tests carry GPU-build branches with looser
tolerances where the device contracts FMAs. ``test_ocean_wombatlite_registry``
holds the GPU canary for the transport of the tracers. No GPU run of the full
package is recorded in this manual: the V100 timings in section 10 of the global
1° README are single runs whose input and build are not recorded, and are
indicative only. Run the unit tests on your own GPU build before relying on it.


Provenance and references
=========================

The model is Buchanan et al. (2025) as implemented in the ACCESS-OM3 code, and
its numerics are the WOMBAT-lite developers' work; the carbonate chemistry is
mocsy's (Orr and Epitalon 2015). Roundabout's contribution is the port. The
processes cite:

* Wickman et al. (2024) — nutrient limitation and the sinking-speed law.
* Geider et al. (1997) — light limitation and chlorophyll synthesis.
* Liu and Millero (2002), Aumont et al. (2015), Tagliabue et al. (2023) — iron
  solubility, ligands and scavenging.
* Gentleman et al. (2003) — prey switching.
* Lehmann and Bach (2025), Kwon et al. (2024) — CaCO3 production and
  dissolution.
* Patankar (1980), Burchard et al. (2003) — the positive semi-implicit time
  stepping.
* Manizza et al. (2005), Dutkiewicz et al. (2015), Soja-Wozniak et al. (2019),
  Baird et al. (2020) — the light model.
* Cael et al. (2021), Dunne et al. (2007), Dale et al. (2015), Bohlen et al.
  (2012), Paulmier et al. (2009) — sinking, burial and the sediment.
* Najjar and Orr (1999), Wanninkhof (1992, 2014), Garcia and Gordon (1992) — the
  air-sea gas exchange.
* Saunders (1981), Lee et al. (2010), Millero (2010), Dickson and Riley (1979),
  Riley and Tongudai (1967), Dickson (1981), Dickson et al. (2007), Munhoven
  (2013) — the carbonate chemistry.
* Hamilton et al. (2020) — the dust iron climatology.

See :doc:`references` for the licensing and the full entries, and
:doc:`diagnostics` for the output fields.
