.. _references:

-----------------------------------
Acknowledgements and references
-----------------------------------

.. contents::
   :local:


NOAA-GFDL, MOM6 and SIS2
========================

The numerical methods in Roundabout were developed at NOAA's Geophysical
Fluid Dynamics Laboratory (NOAA-GFDL) by the developers of MOM6 and SIS2.
Roundabout adapts them to GPUs. Its own work is the GPU-native design: an
architecture built from scratch around Fortran ``do concurrent``, with OpenACC
for data movement and reductions and those methods adapted to it, so the same source runs on NVIDIA GPUs and on CPUs. Full credit
for the numerics goes to the MOM6 and SIS2 developers.

Roundabout is a hobby project, written for fun and as the author's
learning project. The author is part of
`MOM6-GPU <https://github.com/MOM6-GPU>`_, the effort to port MOM6 to
GPUs. Roundabout runs in parallel to, and separately from, that work and
the GPU porting efforts at NOAA-GFDL and
`ACCESS-NRI <https://www.access-nri.org.au/>`_, and it is not part of
them.

* **MOM6**, the Modular Ocean Model version 6,
  https://github.com/NOAA-GFDL/MOM6. The ocean dynamical core follows it:
  the split-explicit barotropic solver, continuity-PPM, the finite-volume
  pressure gradient, ALE remapping, the vertical and lateral closures, and
  the vertical-friction and bottom-boundary-layer treatment.
  ``tools/om_topo_limit.f90`` is derived from MOM6 code.
* **SIS2**, the Sea Ice Simulator version 2,
  https://github.com/NOAA-GFDL/SIS2. The sea-ice component follows it:
  thermodynamics, the ice-thickness distribution, category transport, the
  C-grid elastic-viscous-plastic rheology and the ice-ocean coupling.


WOMBAT-lite and mocsy
=====================

The ocean biogeochemistry (:doc:`biogeochemistry`) is adapted from
WOMBAT-lite, the World Ocean Model of Biogeochemistry And Trophic-dynamics in
its lite form, developed by Pearse Buchanan, Richard Matear and Matthew
Chamberlain (CSIRO) and described in Buchanan et al. (2025). The code it is
adapted from is ``generic_tracers/generic_WOMBATlite.F90`` of ACCESS-NRI's
`GFDL-generic-tracers <https://github.com/ACCESS-NRI/GFDL-generic-tracers>`_
repository at commit ``4d926d1``. The ecosystem model, its parameter values and
its numerics are the WOMBAT-lite developers' work; Roundabout's own work is the
port, and any errors introduced by it are Roundabout's.

The seawater carbonate chemistry is ported from
`mocsy <https://github.com/jamesorr/mocsy>`_ (Orr and Epitalon 2015) by James
Orr, reduced to the option set ACCESS-OM3 uses. The pH solver is not ported
from mocsy: it is an independent implementation from Dickson (1981), Dickson et
al. (2007) and Munhoven (2013).


The physics oracle
==================

MOM6 is Roundabout's physics oracle. Wherever Roundabout implements an
algorithm MOM6 also has, MOM6's behaviour is the reference it is checked
against. Divergences from it are deliberate and documented in
``docs/CLOSURE_MATRIX.md`` and ``docs/CAPABILITIES_AND_LIMITATIONS.md``. MOM6
and SIS2 runtime parameters (for example ``BT_STRONG_DRAG`` or
``HVEL_SCHEME``) are named where a Roundabout option corresponds to one. The
code itself cites the physics and the paper behind each algorithm.


Licensing
=========

MOM6 and SIS2 are licensed under the Apache License, Version 2.0. The code
adapted from them is used and modified under that licence. The repository
carries a copy of it in ``LICENSES/Apache-2.0.txt``, and a ``NOTICE`` file
that states what was adapted and that it was modified. Roundabout's own code
is released under the MIT License (``LICENSE``). Neither NOAA-GFDL nor the
MOM6 or SIS2 developers endorse Roundabout, and they are not responsible for
it.

Code ported from CICE and Icepack (the CICE Consortium; sea-ice column
physics and dynamics) is used and modified under the BSD-3-Clause license.
The repository carries the notice in ``LICENSES/BSD-3-Clause-CICE.txt`` and
repeats it, with the upstream versions ported from, in ``NOTICE``. Neither the
CICE Consortium nor Triad National Security, LLC endorses Roundabout, and they
are not responsible for it. Publications that use the CICE-derived ice are
asked by the CICE Consortium Distribution Policy to acknowledge it; the
suggested text is in ``docs/howto/ported_file_header.md``.

Code adapted from WOMBAT-lite is used under the Creative Commons Attribution
4.0 International licence (CC BY 4.0), the licence declared by the
GFDL-generic-tracers repository at the commit adapted. The attribution, the
source and the statement of changes are in
``LICENSES/CC-BY-4.0-WOMBAT-lite.txt`` and repeated in ``NOTICE``. Code ported
from mocsy is used under the MIT License, Copyright (c) 2014 jamesorr; the
licence text is kept in the header of ``src/bgc/rdb_wombatlite_carbonate.F90``
and in ``LICENSES/MIT-mocsy.txt``. Their use here does not mean that CSIRO,
ACCESS-NRI or the WOMBAT-lite or mocsy authors endorse Roundabout.

The three-band chlorophyll attenuation table
(``src/bgc/rdb_wombatlite_chl_table.F90``) is copied from the WOMBAT-lite code,
which cites no source for it. It is very likely the NEMO/PISCES table
(Lengaigne et al. 2007; NEMO is CeCILL-licensed), but that is unverified, and
whether it may be carried here is an open question recorded in ``NOTICE``.


References
==========

These entries carry the bibliographic details given in the module docstrings
that use them.

* Adcroft, A. (2013): "Representation of topography by porous barriers and
  objective interpolation of topographic data." *Ocean Modelling* 67, 13-27.
  (Porous barriers.)
* Adcroft, A., Hallberg, R. and Harrison, M. (2008): *Ocean Modelling* 24,
  1-2. Analytic finite-volume pressure gradient.
* Asay-Davis, X. S. et al. (2016): "Experimental design for three interrelated
  marine ice sheet and ocean model intercomparison projects: MISMIP v. 3
  (MISMIP+), ISOMIP v. 2 (ISOMIP+) and MISOMIP v. 1 (MISOMIP1)." *Geosci.
  Model Dev.* 9, 2471-2497, doi:10.5194/gmd-9-2471-2016. (ISOMIP+.)
* Beckmann, A. and Haidvogel, D. B. (1993): *J. Phys. Oceanogr.* 23,
  1736-1753. (Sigma-coordinate slope criterion.)
* Buchanan et al. (2025): WOMBAT-lite model description. (Ocean
  biogeochemistry; the docstrings and ``LICENSES/CC-BY-4.0-WOMBAT-lite.txt``
  give no further bibliographic detail.)
* Burchard, H. et al. (2022): *Ocean Modelling* 179, 102119. (Ice-shelf
  cavity fluxes.)
* Chelton, D. B., deSzoeke, R. A., Schlax, M. G., El Naggar, K. and
  Siwertz, N. (1998): *J. Phys. Oceanogr.* 28, 433-460. (Deformation
  radius.)
* Dickson (1981): *Mar. Chem.* 10, 309-316. (Total alkalinity.)
* Dickson et al. (2007): PICES Special Publication 3, chapter 2. (Total
  alkalinity.)
* Eady, E. T. (1949): *Tellus* 1, 33-52. (Baroclinic growth rate.)
* Gill, A. E. (1982): *Atmosphere-Ocean Dynamics*.
* Hallberg, R. (2013): *Ocean Modelling* 72, 92-103. (Resolution-aware
  eddy parameterisation.)
* Hallberg, R. and Adcroft, A. (2014): "An order-invariant real-to-integer
  conversion sum." *Parallel Computing* 40(5-6),
  doi:10.1016/j.parco.2014.04.007. (Reproducing sums.)
* Hamilton et al. (2020): *Global Biogeochem. Cycles* 34,
  e2019GB006448. (Monthly soluble-iron deposition from dust and other
  aerosols.)
* Haney, R. L. (1991): *J. Phys. Oceanogr.* 21, 610-619. (Hydrostatic
  consistency.)
* Holland, D. M. and Jenkins, A. (1999): *J. Phys. Oceanogr.* 29,
  1787-1800. (Ice-shelf melt thermodynamics.)
* Jenkins, A., Nicholls, K. W. and Corr, H. F. J. (2010): "Observation and
  parameterization of ablation at the base of Ronne Ice Shelf, Antarctica."
  *J. Phys. Oceanogr.* 40, 2298-2312.
* Killworth, P. D. and Edwards, N. R. (1999): *J. Phys. Oceanogr.* 29,
  1221-1238. (Bottom boundary layer of prescribed thickness.)
* McPhee, M. G., Maykut, G. A. and Morison, J. H. (1987): "Dynamics and
  thermodynamics of the ice/upper ocean system in the marginal ice zone of the
  Greenland Sea." *J. Geophys. Res.* 92(C7), 7017-7031.
* Millero (2010): *Mar. Freshw. Res.* 61, 139-142. (Carbonic-acid
  dissociation constants K1, K2.)
* Munhoven (2013): *Geosci. Model Dev.* 6, 1367-1388. (pH solver class.)
* Murray, R. J. (1996): *J. Comput. Phys.* 126, 251-273. (Tripolar grid.)
* Orr and Epitalon (2015): *Geosci. Model Dev.* 8, 485-499.
  (mocsy, the carbonate chemistry.)
* Reichl, B. G. and Hallberg, R. (2018): *Ocean Modelling* 132. (ePBL.)
* Roquet, F., Madec, G., McDougall, T. J. and Barker, P. M. (2015):
  "Accurate polynomial expressions for the density and specific volume of
  seawater using the TEOS-10 standard." *Ocean Modelling* 90, 29-43.
* Simmons, H. L., Jayne, S. R., St Laurent, L. C. and Weaver, A. J. (2004):
  *Ocean Modelling* 6. (Tidal mixing.)
* Smith, R. D. and McWilliams, J. C. (2003): "Anisotropic horizontal
  viscosity for ocean models." *Ocean Modelling* 5(2).
* Visbeck, M., Marshall, J., Haine, T. and Spall, M. (1997): *J. Phys.
  Oceanogr.* 27, 381-402. (Eddy diffusivity.)
* White, L., Adcroft, A. and Hallberg, R. (2009): *J. Comput. Phys.* 228.
  (High-order in-layer reconstruction for the pressure gradient.)
* Yung, C. K. et al. (2025): "Sensitivity of Antarctic ice shelf melt to the
  ice-ocean boundary layer parameterisation." *The Cryosphere* 19, 5827-5861.
* Yung, C. K. et al. (2026): *The Cryosphere* 20, 2053-2088.


Also cited by author and year
=============================

The following works are cited by author and year in the module docstrings,
next to the algorithm each one describes. Their full bibliographic entries
have not yet been added to this page.

Arakawa & Hsu (1990); Balsara & Shu (2000); Bleck (2002); Bodner et al.
(2023); Borges et al. (2008); Bryan & Lewis (1979); Colella & Woodward
(1984); Egbert & Ray (2001); Ferreira, Marshall & Campin (2010); Flather
(1976); Fox-Kemper, Ferrari & Hallberg (2008); Gent & McWilliams (1990);
Gent et al. (1995); Griffies (1998); Griffies & Hallberg (2000); Hallberg
(1997); Hallberg & Adcroft (2009); Harrison & Hallberg (2008); Henyey, Wright
& Flatté (1986); Hibler (1979); Jackson, Hallberg & Legg (2008); Jayne & St
Laurent (2001); Large et al. (1994); Leith (1968); Lipscomb (2001); Losch
(2008); Millero (1978); Orlanski (1976); Pacanowski & Philander (1981); Redi
(1982); Reichl & Li (2019); Sadourny (1975); Shao (2016); Smagorinsky
(1963); St Laurent et al. (2002); Vreugdenhil & Taylor (2019); White &
Adcroft (2008); Winton (2000); Wright (1997).

The ocean biogeochemistry (``src/bgc/``) cites Aumont et al. (2015); Baird et
al. (2020); Bohlen et al. (2012); Bryden (1973); Burchard et al. (2003); Cael
et al. (2021); CODATA (2006); Dale et al. (2015); Dickson (1990); Dickson &
Goyet (1994); Dickson & Riley (1979); Dunne et al. (2007); Dutkiewicz et al.
(2015); Fofonoff & Millard (1983); Garcia & Gordon (1992); Geider et al.
(1997); Gentleman et al. (2003); Kwon et al. (2024); Lee et al. (2010);
Lehmann & Bach (2025); Lengaigne et al. (2007); Liu & Millero (2002); Manizza
et al. (2005); Millero (1995); Mucci (1983); Najjar & Orr (1999); Patankar
(1980); Paulmier et al. (2009); Riley & Tongudai (1967); Saunders (1981);
Soja-Wozniak et al. (2019); Tagliabue et al. (2023); UNESCO (1983); Wanninkhof
(1992, 2014); Weiss (1974); Wickman et al. (2024); Yao & Millero (1995).
