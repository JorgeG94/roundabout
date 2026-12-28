"""What the compatibility matrix EXPECTS to fail, and why.

`compat_matrix.py` runs a pairwise covering array of configurations.  Every
refusal and every runtime failure it meets must be explained by a row here,
or the cell FAILS.  Two classes of row:

* **PHYSICAL** -- an exclusion that is the design, forever (KPP xor EPBL, the
  Henyey latitude factor on a grid with no latitude, ...).
* **KNOWN_GAP** -- a combination that SHOULD work and does not yet, with the
  reason, an owner, and the v0.1.0 tracker item
  (`python_prototypes/design/v010_blockers.md`) that will close it.

Three kinds of row: `refused` (a configure-time refusal, `rdb
--validate-only`), `runtime` (an accepted cell that fails a check: CRASH,
NONFINITE, BUDGET, ENERGY, DECOMP, RESTART, CROSS_BACKEND -- the outcome of
each check, see `compat_matrix.OUTCOME_CHECK`), and `multirank` (a cell
that runs on one rank but whose DECOMP leg the model refuses at configure: a
single-rank feature).  A runtime row is judged only when a check it expects
ran, so a DECOMP gap neither explains nor XPASSes on a run without the MPI
leg.

A KNOWN_GAP row is an XFAIL: when the gap is fixed the cell passes, the row
turns XPASS, and an XPASS FAILS the suite until the row is deleted.  The list
can only shrink.

Rows match on FEATURES, which are read off the cell's merged input (with
the model's own defaults), never off the axis value names -- so a row still
matches when a value is renamed or a second axis value turns the same knob
on.  A `refused` row must also name the refusal: its `message` regex has to
match the line the model logged, so a cell refused for a DIFFERENT reason is
still a failure.  A `runtime` row lists the outcomes it expects (any of
`OUTCOMES`).

Adding a row: run the matrix, read the FAIL, decide whether it is physics or a
gap, and give it the narrowest `when` that explains it.  Never widen a row to
swallow a failure you have not read.
"""

import re

V010 = "python_prototypes/design/v010_blockers.md"


def _g(nml, grp, key, default=None):
    return nml.get(grp, {}).get(key, default)


def _vtype(nml):
    return str(_g(nml, "vcoord_nml", "vcoord_type", "sigma"))


# One coordinate under two names; they differ only under an ice draft.
ZSTAR_NAMES = ("zstar", "sigma_shelf_zstar")


def _edges(nml):
    return [str(_g(nml, "ocean_bc_nml", e, "wall")) for e in ("west", "east", "south", "north")]


# name -> (meaning, predicate over the merged input).  Model defaults are
# spelled out where the knob may be absent (e.g. KPP is ON unless disabled).
FEATURES = {
    # vertical coordinate
    "vc_sigma": ("sigma", lambda n: _vtype(n) == "sigma"),
    "vc_zstar": ("MOM6 z* (zstar, sigma_shelf_zstar)", lambda n: _vtype(n) in ZSTAR_NAMES),
    "vc_zstar_full": ("per-column z*", lambda n: _vtype(n) == "zstar_full"),
    "vc_zstar_sigma": ("sigma shallow / z* deep", lambda n: _vtype(n) == "zstar_sigma"),
    "vc_z_fixed": ("fixed z levels", lambda n: _vtype(n) == "z_fixed"),
    "closed_faces": ("z_fixed partial-step closed faces",
                     lambda n: _vtype(n) == "z_fixed" and bool(_g(n, "vcoord_nml", "zfixed_closed_faces", False))),
    "open_steps": ("z_fixed WITHOUT closed faces",
                   lambda n: _vtype(n) == "z_fixed" and not _g(n, "vcoord_nml", "zfixed_closed_faces", False)),
    "vc_hycom": ("hybrid z*/isopycnal", lambda n: _vtype(n) == "hycom"),
    "vc_rho": ("isopycnal targets", lambda n: _vtype(n) == "rho"),
    "vc_eulerian_z": ("eulerian z (H*dsig)", lambda n: _vtype(n) == "eulerian_z"),
    "vc_lagrangian": ("pure Lagrangian", lambda n: _vtype(n) == "lagrangian"),
    "vc_zsigma": ("smoothstep sigma->z", lambda n: _vtype(n) == "zsigma"),
    "vc_zlike_open": ("a z-like / hybrid stack with open steps (zstar, hycom)",
                      lambda n: _vtype(n) in ZSTAR_NAMES + ("hycom",)),
    "vc_terrain_following": ("a terrain-following stack (sigma, zstar_sigma, eulerian_z, "
                             "lagrangian from its sigma IC)",
                             lambda n: _vtype(n) in ("sigma", "zstar_sigma", "eulerian_z",
                                                     "lagrangian")),
    # outer split
    "pred_corr": ("predictor-corrector split",
                  lambda n: _g(n, "ocean_bt_nml", "split_scheme", "pred_corr") == "pred_corr"),
    "ssp_rk2": ("SSP-RK2 split", lambda n: _g(n, "ocean_bt_nml", "split_scheme", "pred_corr") == "ssp_rk2"),
    "rk3": ("RK3 split", lambda n: _g(n, "ocean_bt_nml", "split_scheme", "pred_corr") == "rk3"),
    "ab3": ("AB3 split", lambda n: _g(n, "ocean_bt_nml", "split_scheme", "pred_corr") == "ab3"),
    # vertical mixing
    "kpp": ("KPP boundary layer", lambda n: bool(_g(n, "ocean_vmix_nml", "use_closure", True))
            and bool(_g(n, "ocean_vmix_nml", "use_kpp", True))),
    "epbl": ("energetic PBL", lambda n: bool(_g(n, "ocean_epbl_nml", "enable", False))),
    "kappa_shear": ("JHL08 shear mixing", lambda n: bool(_g(n, "ocean_kappa_shear_nml", "enable", False))),
    "kappa_shear_vertex": ("kappa-shear at corners",
                           lambda n: bool(_g(n, "ocean_kappa_shear_nml", "enable", False))
                           and bool(_g(n, "ocean_kappa_shear_nml", "at_vertex", False))),
    "tidal_mixing": ("St-Laurent tidal mixing", lambda n: bool(_g(n, "ocean_tidal_mixing_nml", "enable", False))),
    "conv": ("convective adjustment", lambda n: bool(_g(n, "ocean_conv_nml", "enable", False))),
    "ddiff": ("double diffusion", lambda n: bool(_g(n, "ocean_ddiff_nml", "enable", False))),
    "bryan_lewis": ("Bryan-Lewis background", lambda n: bool(_g(n, "ocean_vmix_nml", "bkgnd_profile", False))),
    "henyey": ("Henyey background", lambda n: bool(_g(n, "ocean_vmix_nml", "bkgnd_henyey", False))),
    # lateral momentum
    "smag": ("Smagorinsky harmonic", lambda n: _g(n, "ocean_hvisc_nml", "lateral_closure", "none") == "smagorinsky"),
    "smag_ah": ("flow-aware biharmonic (Smagorinsky AH)", lambda n: bool(_g(n, "ocean_hvisc_nml", "smag_ah", False))),
    "leith": ("Leith harmonic", lambda n: _g(n, "ocean_hvisc_nml", "lateral_closure", "none") == "leith"),
    "leith_biharm": ("Leith biharmonic", lambda n: _g(n, "ocean_hvisc_nml", "lateral_closure", "none") == "leith_biharm"),
    "nu_4": ("constant biharmonic", lambda n: float(_g(n, "ocean_hvisc_nml", "nu_4", 0.0)) > 0.0),
    "stress_tensor": ("MOM6 stress-tensor operator", lambda n: bool(_g(n, "ocean_hvisc_nml", "stress_tensor", False))),
    "kh_aniso": ("anisotropic viscosity", lambda n: float(_g(n, "ocean_hvisc_nml", "kh_aniso", 0.0)) > 0.0),
    "meke_backscatter": ("MEKE backscatter", lambda n: bool(_g(n, "ocean_meke_nml", "backscatter", False))),
    "meke_ku_visc": ("MEKE eddy viscosity (MOM6 Ku)",
                     lambda n: float(_g(n, "ocean_meke_nml", "ku_visc_coeff", 0.0)) > 0.0),
    # eddy parameterisation
    "slopes": ("isopycnal slopes", lambda n: bool(_g(n, "ocean_slopes_nml", "enable", False))),
    "gm": ("Gent-McWilliams", lambda n: bool(_g(n, "ocean_gm_nml", "enable", False))),
    "redi": ("Redi", lambda n: bool(_g(n, "ocean_redi_nml", "enable", False))),
    "meke": ("MEKE", lambda n: bool(_g(n, "ocean_meke_nml", "enable", False))),
    "varmix": ("VarMix", lambda n: bool(_g(n, "ocean_varmix_nml", "enable", False))),
    "mle": ("Fox-Kemper MLE", lambda n: bool(_g(n, "ocean_foxkemper_nml", "enable", False))),
    "mle_mld_filter": ("MLE running-mean MLD filter",
                       lambda n: bool(_g(n, "ocean_foxkemper_nml", "enable", False))
                       and float(_g(n, "ocean_foxkemper_nml", "mld_decay_time", 0.0)) > 0.0),
    # tracers
    "ideal_age": ("ideal age", lambda n: bool(_g(n, "ocean_tracers_nml", "enable_ideal_age", False))),
    "pseudo_salt": ("pseudo-salt", lambda n: bool(_g(n, "ocean_tracers_nml", "enable_pseudo_salt", False))),
    "passive": ("passive tracers", lambda n: bool(_g(n, "ocean_tracers_nml", "passive", ""))),
    # PGF / EOS
    "pgf_mont": ("Montgomery PGF", lambda n: _g(n, "ocean_pgf_nml", "form", "mont") == "mont"),
    "pgf_fv_mom6": ("FV-MOM6 PGF", lambda n: _g(n, "ocean_pgf_nml", "form", "mont") == "fv_mom6"),
    "pgf_recon": ("in-layer T/S reconstruction for the PGF",
                  lambda n: bool(_g(n, "ocean_pgf_nml", "reconstruct_for_pressure", False))),
    "eos_linear": ("linear EOS", lambda n: _g(n, "ocean_eos_nml", "eos", "linear") == "linear"),
    "eos_wright": ("Wright EOS", lambda n: _g(n, "ocean_eos_nml", "eos", "linear") == "wright"),
    "eos_roquet": ("Roquet SpV EOS", lambda n: _g(n, "ocean_eos_nml", "eos", "linear") == "roquet_spv"),
    # Coriolis
    "cor_sadourny": ("Sadourny enstrophy", lambda n: _g(n, "ocean_coriolis_nml", "form", "sadourny") == "sadourny"),
    "cor_energy": ("Sadourny energy", lambda n: _g(n, "ocean_coriolis_nml", "form", "sadourny") == "sadourny_energy"),
    "cor_hk": ("Hollingsworth-Kallen", lambda n: _g(n, "ocean_coriolis_nml", "form", "sadourny") == "sadourny_hk"),
    "pv_weno": ("any WENO PV interpolation",
                lambda n: str(_g(n, "ocean_coriolis_nml", "pv_adv_scheme", "centered")).startswith("weno")),
    # barotropic options
    "bt_bc_pgf": ("BT corrector baroclinic-PGF retro-correction",
                  lambda n: bool(_g(n, "ocean_bt_nml", "correction_bc_pgf", False))),
    "substep_drag": ("BT substep drag", lambda n: bool(_g(n, "ocean_bt_nml", "substep_drag", False))),
    "wave_drag": ("BT linear wave drag", lambda n: bool(_g(n, "ocean_bt_nml", "wave_drag", False))),
    "h_weighted": ("h-weighted BT corrector", lambda n: bool(_g(n, "ocean_bt_nml", "correction_h_weighted", False))),
    "visc_rem": ("visc_rem chain (D1 follow-up: was correction_visc_rem, "
                 "retired 2026-10)", lambda n: bool(_g(n, "ocean_bt_nml", "visc_rem_chain", False))),
    "implicit_drag": ("implicit bottom-drag fold", lambda n: bool(_g(n, "ocean_vdiff_nml", "implicit_drag", False))),
    # geometry / grid / forcing
    "periodic_x": ("re-entrant in x", lambda n: _edges(n)[0] == "periodic"),
    "sponge": ("sponge edge", lambda n: "sponge" in _edges(n)),
    "obc_open": ("Flather open edge", lambda n: "open" in _edges(n)),
    "walls_only": ("closed basin", lambda n: all(e == "wall" for e in _edges(n))),
    "tripolar": ("tripolar fold", lambda n: _edges(n)[3] == "tripolar_fold"),
    "cavity": ("ice-shelf cavity", lambda n: bool(_g(n, "ocean_cavity_dyn_nml", "enable", False))),
    "cliff": ("10 m shelf beside 2000 m (rx0 ~ 0.99)",
              lambda n: _g(n, "output_nml", "bathymetry_file", "") == "compat_bathy_cliff.nc"),
    "cartesian": ("Cartesian grid", lambda n: _g(n, "ocean_grid_nml", "grid_config", "cartesian") == "cartesian"),
    "spherical": ("spherical sector", lambda n: _g(n, "ocean_grid_nml", "grid_config", "cartesian") == "spherical"),
    "sw_pen": ("penetrating shortwave", lambda n: float(_g(n, "ocean_thermo_nml", "sw_pen_frac", 0.0)) > 0.0),
    "cooling": ("surface cooling", lambda n: float(_g(n, "ocean_thermo_nml", "q_heat", 0.0)) < 0.0),
    "fw_mass": ("real fresh-water mass (freshwater = 'mass')",
                lambda n: _g(n, "ocean_forcing_nml", "freshwater", "none") == "mass"),
}


def features(nml):
    return {name: bool(fn(nml)) for name, (_, fn) in FEATURES.items()}


OUTCOMES = frozenset(("CRASH", "NONFINITE", "BUDGET", "ENERGY", "DECOMP", "RESTART",
                      "CROSS_BACKEND"))


class Row(object):
    """One expected failure.  See the module docstring."""

    def __init__(self, rid, cls, kind, when, reason, message=None, expect=(),
                 unless=(), owner="-", link="-", scope="cell", witness=None, backend=None):
        assert cls in ("PHYSICAL", "KNOWN_GAP"), cls
        assert kind in ("refused", "runtime", "multirank"), kind
        assert set(expect) <= OUTCOMES, "{}: unknown outcome(s) {}".format(rid, set(expect) - OUTCOMES)
        assert scope in ("cell", "any"), scope
        assert kind == "runtime" or scope == "cell", rid + ": a refusal is deterministic"
        assert (scope == "any") == (witness is not None), \
            rid + ": a scope='any' row (and only one) pins the witness cell that fails"
        assert message, rid + ": a row must name the refusal / failure text it explains"
        assert kind != "runtime" or expect, rid + ": a runtime row must list its outcomes"
        assert cls != "KNOWN_GAP" or (owner != "-" and link != "-"), rid + ": a gap needs owner + link"
        self.rid, self.cls, self.kind = rid, cls, kind
        self.when, self.unless = tuple(when), tuple(unless)
        self.reason, self.owner, self.link = reason, owner, link
        self.message = re.compile(message) if message else None
        self.expect = frozenset(expect)
        # "cell": every matching cell must fail (a passing one is an XPASS).
        # "any":  the gap bites in SOME combinations only.  The row pins one
        #         `witness` cell ({axis: value} over compat_matrix.BASE_CELL)
        #         that is evaluated on every run and MUST fail with the
        #         row's signature -- when it passes, the row is an XPASS.
        #         Other matching cells may pass or fail (XFAIL) freely.
        self.scope = scope
        self.witness = dict(witness) if witness else None
        # A backend-specific gap ("gpu" matches every gpu-* --backend): the
        # row is invisible to a run on any other backend.
        self.backend = backend

    def on(self, backend):
        return self.backend is None or str(backend).startswith(self.backend)

    def matches(self, feats):
        return all(feats[f] for f in self.when) and not any(feats[f] for f in self.unless)

    def explains(self, msg):
        return bool(self.message and self.message.search(msg))


def _gap(rid, kind, when, reason, item, message=None, expect=(), unless=(), owner="orchestrator",
         scope="cell", witness=None, backend=None):
    return Row(rid, "KNOWN_GAP", kind, when, reason, message=message, expect=expect,
               unless=unless, owner=owner, link="{}: {}".format(V010, item), scope=scope,
               witness=witness, backend=backend)


def _phys(rid, when, reason, message, unless=()):
    return Row(rid, "PHYSICAL", "refused", when, reason, message=message, unless=unless)


def _single_rank(rid, when, reason, item, message, unless=()):
    """A feature the model runs on ONE rank only and refuses, at configure,
    on more (the DECOMP leg's refusal).  Should work decomposed: a gap."""
    return _gap(rid, "multirank", when, reason, item, message=message, unless=unless)


# The remap precondition guard (`remap_check_preconditions`, ON in every
# cell) stopping the very first step: the regrid handed it a bad column.
_PRECOND_STEP1 = r"remap preconditions at step 1;"

ROWS = [
    # ===================================================================
    # PHYSICAL -- design exclusions, expected forever.
    # ===================================================================
    _phys("pv_weno_needs_sadourny", ("pv_weno",),
          "The WENO PV face interpolation is MOM6's WENOVI family, which is itself an "
          "enstrophy-form Coriolis scheme; it has no energy-form or HK counterpart.",
          r"pv_adv_scheme='weno\d' is only wired into form='sadourny'", unless=("cor_sadourny",)),
    _phys("bc_pgf_needs_fv_mom6", ("bt_bc_pgf", "pgf_mont"),
          "correction_bc_pgf's compute_pbce builds the per-layer pressure response from the "
          "FV_MOM6 interface-height stack (pgf%e_face), which no other PGF form fills; the "
          "surface-relative forms carry no free-surface term (fix/bc-pgf-needs-fv-mom6).",
          r"correction_bc_pgf=true requires \[ocean\.pgf\] form='fv_mom6'"),
    _phys("zfixed_open_steps", ("open_steps",),
          "z_fixed WITHOUT closed faces over a stepped bed pairs a live layer with a bed "
          "filler at every step face, and the staircase pressure gradient drives flow from "
          "rest; refused at configure (fix/zfixed-require-closed-faces).",
          r"zfixed_closed_faces = false is refused with vcoord_type='z_fixed' over a "
          r"stepped bed"),
    _phys("henyey_needs_latitude", ("henyey", "cartesian"),
          "The Henyey background is a latitude factor; a Cartesian grid has no latitude "
          "(geolatT = 0 would make every column equatorial).",
          r"bkgnd_henyey=true requires a non-cartesian"),

    # ===================================================================
    # KNOWN_GAP -- refusals.
    # ===================================================================
    _gap("zsigma_units", "refused", ("vc_zsigma",),
         "z_ref_global is filled dimensionless (k/nz) but the zsigma deep branch reads metres; "
         "the whole column would collapse into the bed layer.",
         "Other coordinates, 'zsigma refused (z_ref_global units defect)'",
         message=r"vcoord_type = 'zsigma' is refused on the ocean path"),
    _gap("pred_corr_eulerian_z", "refused", ("vc_eulerian_z", "pred_corr"),
         "pred_corr's v1 envelope: the legacy eulerian_z per-stage vertical-advection + "
         "h-rescale path is not wired into the predictor-corrector.",
         "NOT TRACKED (CLAUDE.md 'pred_corr v1 envelope')",
         message=r"split_scheme='pred_corr' requires an ALE vertical coordinate"),
    _gap("rk3_eulerian_z", "refused", ("vc_eulerian_z", "rk3"),
         "rk3 has pred_corr's envelope: the legacy eulerian_z per-stage vertical-advection + "
         "h-rescale path is not wired into its stages.",
         "NOT TRACKED (docs/CLOSURE_MATRIX.md section 1)",
         message=r"split_scheme='rk3' requires an ALE vertical coordinate"),
    _gap("ab3_eulerian_z", "refused", ("vc_eulerian_z", "ab3"),
         "ab3 has pred_corr's envelope: the legacy eulerian_z per-stage vertical-advection + "
         "h-rescale path is not wired into its step.",
         "NOT TRACKED (docs/CLOSURE_MATRIX.md section 1)",
         message=r"split_scheme='ab3' requires an ALE vertical coordinate"),
    _gap("mle_needs_epbl", "refused", ("mle",),
         "Fox-Kemper MLE reads epbl%mld only; MOM6 takes the mixed-layer depth from any "
         "boundary-layer scheme (KPP included).",
         "NOT TRACKED (B5 reads epbl%mld)",
         message=r"\[ocean\.foxkemper\]: enable=true requires \[ocean\.epbl\] enable=true",
         unless=("epbl",)),
] + [
    _gap("closed_faces_stress_tensor", "refused", ("closed_faces", "stress_tensor"),
         "stress_tensor's tension/shear use 2-D wet masks (kh_aniso rides on it).",
         "item 10 (queued)",
         message=r"zfixed_closed_faces does not yet compose with \[ocean\.hvisc\] stress_tensor"),
    _gap("closed_faces_bc_pgf", "refused", ("closed_faces", "bt_bc_pgf"),
         "compute_pbce / compute_gtot_faces / the bc-PGF block weight by the FULL column.",
         "item 9 (queued)",
         message=r"zfixed_closed_faces does not yet compose with \[ocean\.bt\] correction_bc_pgf"),

    # ----- under an ice-shelf cavity -------------------------------------------
    _gap("cavity_vcoord", "refused", ("cavity",),
         "Under a cavity v1 accepts sigma (it rescales the live column) and z_fixed (taught "
         "the ice base) only; the others are unvalidated or draft-following -- zstar too, "
         "since it became MOM6 z* (a geopotential z_fixed stack dilated per column).",
         "'Cavity-only refusals' (+ design/phase6_zlike_coordinates_under_ice.md)",
         message=r"\[ocean\.cavity_dyn\] enable=true accepts vcoord_type='sigma' or 'z_fixed'",
         unless=("vc_sigma", "vc_z_fixed")),
] + [
    _gap("cavity_zfixed_" + f, "refused", ("cavity", "vc_z_fixed", f),
         "Under a cavity the z_fixed top layers inside the draft are fillers, and this closure "
         "still closes its surface row on k = nz (not the first live layer k_top).",
         "'Cavity-only refusals' ({})".format(note),
         message=r"{} is refused with vcoord_type='z_fixed' under a cavity".format(msg))
    for f, msg, note in (
        ("kpp", r"use_kpp=true", "follow-up P6.4"),
        ("epbl", r"\[ocean\.epbl\] enable=true", "follow-up P6.4"),
        ("kappa_shear", r"\[ocean\.kappa_shear\] enable=true", "P6.3/P6.4"),
        ("tidal_mixing", r"\[ocean\.tidal_mixing\] enable=true", "P6.3/P6.4"),
        ("ideal_age", r"enable_ideal_age=true", "follow-up P6.3"),
        ("gm", r"\[ocean\.gm\] enable=true", "coordinate study"),
        ("slopes", r"\[ocean\.redi\] / \[ocean\.slopes\] enable=true", "coordinate study"),
        ("pgf_recon", r"reconstruct_for_pressure=true", "partial top cell reads fillers"),
    )
] + [
    _phys("fw_mass_eulerian_z", ("fw_mass", "vc_eulerian_z"),
          "eulerian_z's remap returns early and its target ignores eta: the real volume would pile "
          "up in the top layer for ever.",
          r"freshwater='mass' is refused with the 'eulerian_z' vertical coordinate"),
    _phys("fw_mass_lagrangian", ("fw_mass", "vc_lagrangian"),
          "the pure Lagrangian coordinate has no remap, so the top layer is unbounded under a "
          "persistent P - E (validation-only coordinate).",
          r"freshwater='mass' is refused with the 'lagrangian' vertical coordinate"),
    _phys("fw_mass_cavity", ("fw_mass", "cavity"),
          "the ice-shelf cover twin of the fresh-water mass step is untested.",
          r"freshwater='mass' is refused with the ice-shelf cavity"),
    Row("cavity_needs_fv_mom6", "PHYSICAL", "refused", ("cavity", "pgf_mont"),
        "The ice load enters through the FV pressure-stack top boundary condition "
        "pa(nz+1); Montgomery hard-zeroes M(nz), so it has nowhere to put it.",
        message=r"(p_top_in_bc=true|\[ocean\.cavity_dyn\] enable=true) requires "
                r"(\[ocean\.pgf\] )?form='fv_mom6'"),

    # ===================================================================
    # KNOWN_GAP -- runtime failures of accepted configurations.
    # ===================================================================
    _gap("land_column_target_zstar_full", "runtime", ("vc_zstar_full",),
         "zstar_full builds a LAND column's target as nz x zstar_h_min (1.0e-3 m) against a "
         "column of nz x H_VANISHED (1.5e-3 m): a 1/3 column-total mismatch the remap "
         "precondition guard stops at step 1.  Same land-column class as C3; new site.",
         "item C3 (NEW site: the zstar_full target builder)", expect=("CRASH",),
         message=_PRECOND_STEP1),
    _gap("rho_runtime_crash", "runtime", ("vc_rho",),
         "Pure isopycnal (rho) stops within 2-12 steps on the matrix domains: the remap "
         "precondition guard, or the console CFL panic.  Before the land-column fix (item C3) "
         "the same cells stopped at step 1; with it they run further and die later "
         "(CLAUDE.md: rho is validation-grade alone, weakly stratified columns collapse).  "
         "Under the visc_rem chain (bt=visc_rem) the barotropic friction keeps some of these "
         "cells alive the full 24 steps, at ~190x the channel PASS energy instead of stopping "
         "(c042: chain off stops on the remap guard; chain on reaches En 1.5; the same cell "
         "under ssp_rk2 runs at 1.7e-2): the same rho collapse, a later symptom.",
         "NOT TRACKED (found by this matrix, 2026-10-05)", expect=("CRASH", "ENERGY"),
         message=r"remap preconditions at step \d+|console stats: CFL > panic threshold"
                 r"|x the \w+ PASS-population reference",
         scope="any",
         # c045 of the 2026-10-05 train run (as generated, not minimised)
         witness={"vcoord": "rho", "split": "pred_corr", "vmix_bl": "epbl",
                  "vmix_extra": "ddiff", "vmix_bg": "bryan_lewis", "lateral": "nu_4",
                  "eddy": "mle", "tracers": "pseudo_salt", "pgf": "fv_mom6_plm", "eos": "linear",
                  "coriolis": "sadourny", "pv_adv": "weno7", "bt": "correction_bc_pgf",
                  "geometry": "closed", "grid": "spherical", "forcing": "cool"}),
    # `zstar_open_steps_stress_tensor` and `hycom_runtime_crash` (staircase / OBC
    # witnesses, pre-PR-4) are DELETED here: PR-4's flip (`hvel_mom6` + `bbl_glue` +
    # `visc_rem_chain` default ON together) makes both witnesses run clean (the BBL
    # glue couples the filler faces; verified against this matrix before commit), the
    # same outcome `e7feb1447`/`75f2aa6cc` recorded for the single-knob glue flip.
    # Re-pinned onto the CLIFF geometry below, where they still fail.
    _gap("zlike_cliff_linear_eos_filler_rho", "runtime", ("vc_zlike_open", "cliff", "eos_linear"),
         "zstar / hycom over the cliff with the LINEAR EOS: 3x EN_REF[cliff] against 1.2x with "
         "Wright or Roquet.  The linear EOS gives a vanished layer the reference density "
         "(`eos_linear_impl`: h <= H_VANISHED -> T_ref/S_ref, i.e. rho_0), and the layer-mean "
         "PGF paths (mont, fv_mom6 PCM) read that `rho_layer` across every live|filler face of "
         "the cliff; the in-situ Wright/Roquet branch reads the filler's donor-layer T/S instead "
         "(FV-MOM6 Pass C, 2026-10-04) and the PPM reconstruction halves it.  The BBL glue "
         "absorbs most of it (old defaults: CFL panic).  Fix: the donor concentration in the "
         "linear EOS (or in the layer-mean PGF), an answer change of its own.",
         "NOT TRACKED (found by this matrix's cliff geometry, 2026-10-05)",
         expect=("ENERGY",), message=r"x the cliff PASS-population reference", scope="any",
         # minimised 2026-10-05 from c000 (leave-one-out; every other axis at base):
         # En(24) 2.43e-2 = 3.1x EN_REF[cliff]; the same cell on the closed geometry 8.8e-3
         witness={"vcoord": "hycom", "geometry": "cliff", "eos": "linear",
                  "coriolis": "sadourny"}),
    # Sibling of `zlike_cliff_linear_eos_filler_rho` above (same family:
    # z-like open steps + cliff + linear EOS), but a harder failure mode on
    # this particular closure stack -- a CRASH instead of an inflated
    # energy ratio, so it needs its own row (the ENERGY row's `expect`
    # never reaches checks the CRASH gate stops at first).
    _gap("zstar_cliff_wave_drag_ssp_rk2_negative_h", "runtime",
         ("vc_zlike_open", "cliff", "eos_linear"),
         "zstar over the cliff (10 m shelf beside 2000 m, rx0 ~ 0.99) with the linear EOS, "
         "ssp_rk2, wave_drag, and the PLM FV-MOM6 PGF reconstruction: a column is driven to a "
         "small negative thickness (-1e-5 .. -2e-1 m, same order as the adjacent ENERGY row's "
         "cliff-with-linear-EOS mechanism) and the remap precondition guard stops at step 4-5. "
         "Attribution (frix/frhat-matrix, 2026-10-06): PRE-EXISTING, orthogonal to the "
         "frhat port and the hvel_mom6/bbl_glue/visc_rem_chain/frhat_scheme flip -- reverting "
         "each of the four new defaults individually, and all four together, still crashes "
         "(earlier, at step 2-4, with a LARGER negative thickness, -0.2 .. -2760 m, than the "
         "flipped defaults' -1e-5 m at step 5): the BBL glue net REDUCES this cliff family's "
         "instability (see the adjacent row and the ENERGY-bound section of "
         "tests/regression/README.md), it does not cause it. Not minimised below 10 axes "
         "(vcoord, split, vmix_bl, vmix_extra, vmix_bg, lateral, pgf, bt, geometry, eos all "
         "load-bearing in leave-one-out; eddy/grid/forcing/coriolis/pv_adv/tracers drop freely).",
         "NOT TRACKED (found by this matrix's cliff geometry, 2026-10-06)",
         expect=("CRASH",), message=r"remap preconditions at step \d+", scope="any",
         # minimised 2026-10-06 from c010 (leave-one-out, every other axis at base)
         witness={"vcoord": "zstar", "split": "ssp_rk2", "vmix_bl": "epbl",
                  "vmix_extra": "tidal", "vmix_bg": "bryan_lewis", "lateral": "kh_aniso",
                  "pgf": "fv_mom6_plm", "eos": "linear", "bt": "wave_drag",
                  "geometry": "cliff"}),
    # Two more cliff residuals (fix/163-cliff-energy, 2026-10-06), found by
    # the per-PR slice against origin/beta -- NEITHER is the frhat flip:
    # none of the five cells is vcoord='z_fixed_cf', the only family
    # frhat_scheme='hybrid' ever touches (`merge(..., metrics%use_closed_faces)`
    # in rdb_barotropic_coupling.F90 forces FRHAT_ARITHMETIC off it), and
    # reverting hvel_mom6/bbl_glue/visc_rem_chain to their pre-flip values on
    # each of the five FAILing cells left four of them EQUALLY hot (c026
    # 3.72e-2 old vs 3.52e-2 new; c032 9.22e-2 vs 8.98e-2; c053 3.21 vs
    # 2.68e-2 -- two orders hotter old; c072 8.16e-2 vs 5.69e-2) and made the
    # fifth (c036) CRASH outright (En diverging past 1.5 by step 18 under the
    # old defaults, where it runs the full 24 steps at 2.46e-2 under the
    # new ones) -- the same "BBL glue net REDUCES this cliff family's
    # instability, it does not cause it" finding as the adjacent row, on two
    # new mechanisms. EN_REF[cliff] itself was checked, not assumed: it was
    # measured 2026-10-05 on the narrow `domain` sweep (base closures only,
    # "the pairwise PASS population there is only 4 cells") before this
    # matrix's pairwise diversity existed; the 9 cells that now PASS the
    # ENERGY leg on cliff in a pairwise run have median En(24) 1.03e-2 (1.3x
    # the current reference) and the 16 that pass checks 1-3 outside the
    # already-tracked rho/zlike-linear families median 1.79e-2 (2.3x) --
    # recalibrating to either number still leaves c032 and c072 over the
    # 2.5x bound, so a rebased EN_REF would hide, not fix, the gap; left
    # unchanged and the gap rows carry it instead.
    _gap("kappa_shear_vertex_cliff_corner_noise", "runtime", ("kappa_shear_vertex", "cliff"),
         "kappa-shear's vertex/corner solve (`at_vertex`, MOM6 VERTEX_SHEAR) builds Kv at cell "
         "corners from the native face velocities and averages back to centres; at the cliff's "
         "10 m shelf beside 2000 m (rx0 ~ 0.99) the corner stencil straddles the near-vanished "
         "shelf-side layer, and the corner<->centre blend feeds noise into the momentum vdiff "
         "that shows up as excess En. Geometry-specific (the closed-basin twin of the minimised "
         "witness is calm, 0.89x) and NOT split- or grid-specific (an ssp_rk2 twin stays hot at "
         "3.32x, a Cartesian twin at 3.47x) -- vcoord (sigma or lagrangian) and every other axis "
         "drop freely in leave-one-out. In c035 the noise passes the CFL panic at step 17 or stays "
         "just under it, on round-off alone: the same source (314fbb66, gfortran) reports ENERGY "
         "with -ffp-contract=off and CRASH with -ffp-contract=fast.",
         "NOT TRACKED (found by this matrix's cliff geometry, 2026-10-06)",
         expect=("ENERGY", "CRASH"),
         message=r"x the cliff PASS-population reference|CFL > panic threshold", scope="any",
         # minimised 2026-10-06 from c026 (leave-one-out, every other axis at base): En(24)
         # 2.773e-2 = 3.56x EN_REF[cliff]; the same cell on the closed geometry 6.97e-3 = 0.89x
         witness={"vcoord": "sigma", "vmix_extra": "kappa_shear_vertex", "geometry": "cliff",
                  "grid": "spherical"}),
    _gap("cliff_linear_eos_shelf_filler_rho", "runtime", ("eos_linear", "cliff"),
         "Sibling mechanism to `zlike_cliff_linear_eos_filler_rho` above, but not confined to "
         "the open-step z-like families: the linear EOS gives ANY near-vanished shelf-side "
         "layer the reference density (`eos_linear_impl`: h <= H_VANISHED -> rho_0) instead of "
         "reading the filler's donor-layer T/S the way the in-situ Wright/Roquet branches do, and "
         "the layer-mean PGF reads that `rho_layer` across the live|filler face of the cliff's "
         "10 m shelf even on `zstar_sigma` and `lagrangian`, which carry no open-step filler "
         "stack of their own. Geometry-specific (the closed-basin twin of the minimised witness "
         "is calm, 1.32x) and NOT split- or grid-specific (an ssp_rk2 twin stays hot at 2.74x, a "
         "Cartesian twin at 3.14x). On `zstar_sigma` it crosses the bound alone (3.22x, c053 / "
         "c072); on `lagrangian` it alone sits just under it (2.12x) and needs the "
         "`substep_drag` piston on top to cross (2.69x, c036) -- both still PRE-EXISTING per the "
         "note above, `substep_drag` included (c036 also crashes under the pre-flip defaults).",
         "NOT TRACKED (found by this matrix's cliff geometry, 2026-10-06)",
         expect=("ENERGY",), message=r"x the cliff PASS-population reference", scope="any",
         # minimised 2026-10-06 from c053/c072 (leave-one-out, every other axis at base):
         # En(24) 2.513e-2 = 3.22x EN_REF[cliff]; the same cell on the closed geometry 1.03e-2 = 1.32x
         witness={"vcoord": "zstar_sigma", "eos": "linear", "geometry": "cliff",
                  "grid": "spherical"}),
    # `terrain_following_cliff_pgf` DELETED (PR-4, the flip): the full
    # visc_rem_chain (producer + av_rem + bt_rem + wt_u forcing + renorm --
    # strictly more bed friction reaching the barotropic mode than
    # hvel_mom6 + bbl_glue alone) runs its minimised witness (lagrangian +
    # kappa-shear on the cliff) clean. XPASS under this matrix; deleted
    # rather than re-pinned since leave-one-out found no other cliff
    # witness in this family that still fails.
    # `zstar_open_steps_stress_tensor` DELETED (feat/mom6-frhat, 2026-10-06): its
    # pinned witness ({vcoord=zstar, lateral=stress_tensor, geometry=cliff,
    # split=ssp_rk2}) now runs clean on this base -- an XPASS re-tally, not a fix
    # this branch claims.
    # `hycom_runtime_crash` DELETED (feat/mom6-frhat, 2026-10-06): its pinned
    # witness ({vcoord=hycom, geometry=cliff, lateral=meke_backscatter, eddy=mle,
    # vmix_bl=epbl}) now runs clean (real decaying En, budgets at round-off) on
    # this base -- an XPASS re-tally, not a fix this branch claims.
    # `hycom_decomp_run_fails` DELETED (PR-4, the flip): its pinned witness
    # (hycom + ssp_rk2 + kpp/ddiff/henyey/const_nu_h/gm/ideal_age/fv_mom6_plm/
    # linear/sadourny_energy/centered/correction_bc_pgf/channel/spherical/
    # cool) now runs the decomposed leg clean under the new defaults.

    # ===================================================================
    # KNOWN_GAP -- the legs (phase 3, 2026-10-04): RESTART, DECOMP.
    # ===================================================================
    # `restart_visc_rem` CLOSED by PR-2 (bt-rem-from-av-rem, 2026-10-05):
    # the root cause (`visc_rem_precompute` reading the PREVIOUS stage's
    # `vmix%kv`, which the restart registry did not carry) is fixed by
    # registering `vmix_kv` (`ocean_state_build_restart_registry`,
    # `src/core/ocean/state/ocean_state/rdb_ocean_state_restart.F90`) -- `test_engine_bit_exact_
    # visc_rem` (`tests/test_ocean_restart_engine.F90`) now runs the FULL
    # round trip (not resume-point-only) and is bit-exact.  Row deleted so
    # it does not XPASS.
    # `restart_mle_mld_filter` CLOSED (fix/restart-bbl-tidal, 2026-12-21): MLE's
    # running-mean `mld_filtered` is restart-registered as the optional field
    # `mle_mld_filtered` and copied to the device on entry, and EPBL's `b0`
    # (read by the Bodner MLE before EPBL refreshes it) as `epbl_b0`.  Its nine
    # cells restart bit-exact; row deleted so it does not XPASS.
    # `decomp_hycom_ssp_rk2_chain_crash` DELETED (feat/mom6-frhat, 2026-10-06): its
    # pinned witness decomposes clean on this base (PR-1's visc_rem halo refresh
    # already closes it here, same reason `decomp_hycom_visc_rem` below was
    # deleted) -- an XPASS re-tally, not a fix this branch claims.
    # `restart_kappa_shear_vertex_chain` DELETED (feat/mom6-frhat, 2026-10-06): its
    # pinned witness restarts bit-exact on this base -- an XPASS re-tally, not a
    # fix this branch claims.
    # `decomp_zstar_ssp_rk2_gm` DELETED (feat/mom6-frhat, 2026-10-06): its pinned
    # witness decomposes clean on this base -- an XPASS re-tally, not a fix this
    # branch claims.
    # `decomp_hycom_visc_rem` DELETED (PR-4, the flip): its witness
    # (hycom + bt=visc_rem) now decomposes bitwise -- the visc_rem halo
    # refresh (PR-1 of the plan) already closes it on this base.
    # `decomp_eulerian_z_ssp_rk2` DELETED (fix/eulerian-z-epbl-mle-decomp): not an
    # EPBL / MLE defect.  eulerian_z's per-stage vertical advection runs AFTER the
    # post-continuity halo exchange and advanced the ghost columns of h and the
    # tracers with the tile's own `flux_h_layer` (never exchanged), so ghosts
    # differed from their owners; they are now refreshed right after it (gates:
    # `eulz*` in test_ocean_decomp_bitid_mpi).

    # ===================================================================
    # KNOWN_GAP -- the GPU leg (nvfortran cc70) only.
    # ===================================================================
    _gap("gpu_eulerian_z_epbl_mle_drift", "runtime", ("vc_eulerian_z", "ssp_rk2", "epbl", "mle"),
         "eulerian_z + ssp_rk2 + EPBL + MLE ends 2e-7 (field norm) away from gfortran in 24 "
         "steps, 3000x the PASS population's spread: an order-sensitive "
         "operation amplified through the EPBL / MLE thresholds (the per-tile ghost h / "
         "tracers of the eulerian_z vertical advection may have fed it; re-test on a "
         "GPU matrix leg).",
         "NOT TRACKED (found by this matrix, 2026-10-04)", expect=("CROSS_BACKEND",),
         message=r"norm .* > band", scope="any", backend="gpu",
         # c049 of the 2026-10-04 array, as generated (not minimised: GPU-only)
         witness={"vcoord": "eulerian_z", "split": "ssp_rk2", "vmix_bl": "epbl",
                  "vmix_extra": "kappa_shear", "vmix_bg": "bryan_lewis",
                  "lateral": "meke_backscatter", "eddy": "mle", "tracers": "pseudo_salt",
                  "pgf": "mont", "eos": "linear", "coriolis": "sadourny", "pv_adv": "weno5",
                  "bt": "wave_drag", "geometry": "obc", "grid": "spherical"}),

    # (No KNOWN_GAP section for single-rank features: the last row, the
    # cavity's, was deleted when the cavity went multi-rank.)
]


# ---------------------------------------------------------------------------
# The per-PR slice: axis value -> the source paths that implement it.
#
# `compat_matrix.py run --diff-base REF` (or `--changed-files`) runs only the
# cells holding a value whose paths the diff touches.  A changed Fortran
# source NO value claims is shared code (the dynamical core, the continuity,
# the engine, the configuration) and runs the full matrix -- so a path
# missing here costs time, never coverage.  Globs are fnmatch patterns over
# repo-relative paths.  A value shared by all of an axis (the remap driver
# under every coordinate) touches every cell, which is the honest answer.
# ---------------------------------------------------------------------------
_P = "src/parameterizations/"
_VCOORD_ALL = ["src/core/ocean/vcoord/*", "src/ALE/*",
               "src/shared_module_utilities/rdb_vanished_layer.inc"]
_SPLIT = ["src/core/ocean/dynamics/split_rk2/*", "src/core/ocean/kernels/barotropic/*",
          "src/core/rdb_barotropic_workstate.F90"]
_VMIX = [_P + "vertical/rdb_ocean_vmix.F90", _P + "vertical/rdb_ocean_vdiff.F90"]
_HVISC = [_P + "lateral/rdb_ocean_horizontal_viscosity.F90"]
_PGF = ["src/pressure_force/rdb_ocean_pressure_force.F90"]
_EOS = ["src/equation_of_state/*", "src/core/ocean/state/rdb_ocean_eos_compute.F90"]
_COR = ["src/core/ocean/kernels/coriolis_adv/*",
        "src/shared_module_utilities/rdb_rel_vort_corner.inc"]
_SLOPES = [_P + "lateral/rdb_ocean_isopycnal_slopes.F90", _P + "lateral/rdb_ocean_lateral_mix.F90"]
_GMP = [_P + "lateral/rdb_ocean_gm.F90"] + _SLOPES
_MEKEP = [_P + "lateral/rdb_ocean_meke.F90"]
_VARMIXP = [_P + "lateral/rdb_ocean_varmix.F90", _P + "vertical/rdb_ocean_wave_speed.F90"]
_REDIP = [_P + "lateral/rdb_ocean_redi.F90"] + _SLOPES

VALUE_PATHS = {}
for _v in ("sigma", "zstar", "zstar_full", "zstar_sigma", "z_fixed_cf", "z_fixed_open", "hycom",
           "rho", "eulerian_z", "lagrangian", "zsigma"):
    VALUE_PATHS[("vcoord", _v)] = list(_VCOORD_ALL)
VALUE_PATHS[("vcoord", "z_fixed_cf")] += ["src/core/ocean/state/rdb_ocean_metrics.F90"]
for _v in ("pred_corr", "ssp_rk2"):
    VALUE_PATHS[("split", _v)] = list(_SPLIT)
VALUE_PATHS.update({
    ("vmix_bl", "kpp"): list(_VMIX),
    ("vmix_bl", "pp81"): list(_VMIX),
    ("vmix_bl", "epbl"): _VMIX + [_P + "vertical/rdb_ocean_epbl.F90"],
    ("vmix_extra", "kappa_shear"): [_P + "vertical/rdb_ocean_kappa_shear.F90"],
    ("vmix_extra", "kappa_shear_vertex"): [_P + "vertical/rdb_ocean_kappa_shear.F90"],
    ("vmix_extra", "tidal"): [_P + "vertical/rdb_ocean_tidal_mixing.F90"],
    ("vmix_extra", "conv"): list(_VMIX),
    ("vmix_extra", "ddiff"): list(_VMIX),
    ("vmix_bg", "scalar"): list(_VMIX),
    ("vmix_bg", "bryan_lewis"): list(_VMIX),
    ("vmix_bg", "henyey"): list(_VMIX),
    ("lateral", "meke_backscatter"): _HVISC + _MEKEP + _GMP,
    ("lateral", "meke_ku_visc"): _HVISC + _MEKEP + _GMP,
    ("eddy", "gm"): list(_GMP),
    ("eddy", "gm_meke"): _GMP + _MEKEP + _VARMIXP,
    ("eddy", "redi"): list(_REDIP),
    ("eddy", "gm_redi_meke"): _GMP + _REDIP + _MEKEP + _VARMIXP,
    ("eddy", "gm_varmix_resscaled"): _GMP + _VARMIXP,
    ("eddy", "mle"): [_P + "lateral/rdb_ocean_mle.F90", _P + "vertical/rdb_ocean_epbl.F90"],
    ("tracers", "ts"): ["src/core/rdb_tracer.F90"],
    ("tracers", "ideal_age"): ["src/core/rdb_tracer.F90", "src/tracer/rdb_ocean_ideal_age.F90"],
    ("tracers", "pseudo_salt"): ["src/core/rdb_tracer.F90", "src/tracer/rdb_ocean_pseudo_salt.F90"],
    ("tracers", "passive"): ["src/core/rdb_tracer.F90", "src/tracer/rdb_ocean_passive_tracers.F90"],
    ("pgf", "mont"): list(_PGF),
    ("pgf", "fv_mom6"): list(_PGF),
    ("pgf", "fv_mom6_plm"): _PGF + ["src/pressure_force/rdb_ocean_pgf_reconstruct.F90"],
    ("pgf", "fv_mom6_ppm"): _PGF + ["src/pressure_force/rdb_ocean_pgf_reconstruct.F90"],
    ("eos", "wright"): list(_EOS),
    ("eos", "roquet"): _EOS + ["src/shared_module_utilities/rdb_roquet_spv.inc"],
    ("eos", "linear"): list(_EOS),
    ("geometry", "channel"): ["src/core/ocean/boundary/rdb_ocean_periodic.F90",
                              "src/core/ocean/boundary/rdb_ocean_sponge.F90"],
    ("geometry", "obc"): ["src/core/ocean/boundary/rdb_ocean_obc*.F90",
                          "src/core/ocean/boundary/rdb_ocean_boundary_data.F90"],
    ("geometry", "tripolar"): ["src/core/ocean/boundary/rdb_ocean_fold*.F90",
                               "src/core/ocean/state/rdb_ocean_bipolar.F90"],
    ("geometry", "cavity"): ["src/core/ocean/state/rdb_ocean_cavity.F90",
                             "src/core/ocean/state/setup/rdb_ocean_setup_cavity.F90",
                             _P + "vertical/rdb_ocean_cavity_*.F90",
                             _P + "vertical/rdb_ocean_top_drag.F90"],
    ("forcing", "cool"): [_P + "vertical/rdb_ocean_surface_flux.F90"],
    ("forcing", "warm_sw"): [_P + "vertical/rdb_ocean_surface_flux.F90"],
    ("forcing", "fw_mass"): [_P + "vertical/rdb_ocean_surface_flux.F90",
                             _P + "vertical/rdb_ocean_surface_fw_mass.F90",
                             "src/core/ocean/forcing/rdb_ocean_data_forcing.F90"],
})
for _v in ("const_nu_h", "smagorinsky", "leith", "leith_biharm", "nu_4", "stress_tensor", "kh_aniso"):
    VALUE_PATHS[("lateral", _v)] = list(_HVISC)
for _v in ("sadourny", "sadourny_energy", "sadourny_hk"):
    VALUE_PATHS[("coriolis", _v)] = list(_COR)
for _v in ("centered", "weno3", "weno5", "weno7"):
    VALUE_PATHS[("pv_adv", _v)] = list(_COR)
for _v in ("default", "correction_bc_pgf", "substep_drag", "wave_drag", "visc_rem"):
    VALUE_PATHS[("bt", _v)] = list(_SPLIT)
VALUE_PATHS[("bt", "visc_rem")] += [_P + "vertical/rdb_ocean_vdiff.F90"]
VALUE_PATHS[("bt", "substep_drag")] += [_P + "vertical/rdb_ocean_bottom_drag.F90"]

# Paths that are the matrix itself: any change runs everything.
ALWAYS_FULL = ["tests/regression/compat_*.py", "app/main.F90", "src/driver/*"]


# ---------------------------------------------------------------------------
# Who tests the classifier (run by `compat_matrix.py self-test`).  Each takes
# the compat_matrix module and returns (ok, what).
# ---------------------------------------------------------------------------
def _t_unexplained(cm):
    cell = dict(cm.BASE_CELL)
    nml = cm.merged_namelist(cell)
    val = {"status": "refused", "rc": 3, "stage": "engine_setup",
           "messages": ["some refusal nobody wrote a row for"]}
    cls, _, _ = cm.classify(cell, nml, val, None)
    return cls == "FAIL", "an unexplained refusal is a FAIL"


def _t_validate_crash(cm):
    cell = dict(cm.BASE_CELL)
    val = {"status": "crashed", "rc": -11, "stage": None, "messages": ["Segmentation fault"]}
    cls, _, _ = cm.classify(cell, cm.merged_namelist(cell), val, None)
    return cls == "FAIL", "a crashing --validate-only is a FAIL"


def _t_runtime_unexpected(cm):
    cell = dict(cm.BASE_CELL)
    val = {"status": "accepted", "rc": 0, "stage": None, "messages": []}
    run = {"outcome": "CRASH", "detail": "x"}
    cls, _, _ = cm.classify(cell, cm.merged_namelist(cell), val, run)
    return cls == "FAIL", "an unexplained crash of an accepted cell is a FAIL"


def _t_rows_contract(cm):
    """Synthetic rows: an explained refusal is REFUSED_GAP; the same row on
    an accepted cell is XPASS; a runtime row turns a crash into XFAIL and a
    pass into XPASS; a refusal with the WRONG message stays a FAIL."""
    global ROWS
    saved = ROWS
    try:
        ROWS = [_gap("t_ref", "refused", ("closed_faces",), "t", 0, message=r"^synthetic refusal"),
                _gap("t_run", "runtime", ("closed_faces",), "t", 0, expect=("CRASH",),
                     message=r"^synthetic crash")]
        cell = dict(cm.BASE_CELL)          # z_fixed + closed faces
        nml = cm.merged_namelist(cell)
        ref = {"status": "refused", "rc": 3, "stage": "engine_setup",
               "messages": ["synthetic refusal: closed faces"]}
        wrong = dict(ref, messages=["a different reason"])
        acc = {"status": "accepted", "rc": 0, "stage": None, "messages": []}
        got = [cm.classify(cell, nml, ref, None)[0],
               cm.classify(cell, nml, wrong, None)[0],
               cm.classify(cell, nml, acc, {"outcome": "PASS", "detail": ""})[0]]
        ROWS = [ROWS[1]]
        got += [cm.classify(cell, nml, acc, {"outcome": "CRASH", "detail": "synthetic crash"})[0],
                cm.classify(cell, nml, acc, {"outcome": "PASS", "detail": ""})[0],
                cm.classify(cell, nml, acc, {"outcome": "BUDGET", "detail": "synthetic crash"})[0],
                cm.classify(cell, nml, acc, {"outcome": "CRASH", "detail": "another crash"})[0]]
        want = ["REFUSED_GAP", "FAIL", "XPASS", "XFAIL", "XPASS", "FAIL", "FAIL"]
        return got == want, ("row contract (refused / wrong message / xpass / xfail / xpass / "
                             "wrong outcome / wrong signature) {}".format(got))
    finally:
        ROWS = saved


def _t_witnesses(cm):
    """Every scope='any' row pins a real cell that its own predicate matches,
    and the row-level XPASS fires when that witness passes."""
    bad = []
    for r in ROWS:
        if r.scope != "any":
            continue
        cell = cm.witness_cell(r)
        if any(v not in cm.VALUE_NAMES.get(a, ()) for a, v in r.witness.items()):
            bad.append(r.rid + ": unknown axis/value")
            continue
        if not r.matches(features(cm.merged_namelist(cell))):
            bad.append(r.rid + ": witness does not match the row")
            continue
        saved = cm.BACKEND[0]
        try:
            # judged on the row's own backend; invisible on any other
            cm.BACKEND[0] = (r.backend + "-selftest") if r.backend else saved
            rec = {"axes": cell, "class": "PASS", "rows": []}
            if (r.rid, "PASS") not in cm.row_xpasses([rec]):
                bad.append(r.rid + ": a passing witness is not a row XPASS")
            rec = {"axes": cell, "class": "XFAIL", "rows": [r.rid]}
            if any(rid == r.rid for rid, _ in cm.row_xpasses([rec])):
                bad.append(r.rid + ": a failing witness is a row XPASS")
            if r.backend:
                cm.BACKEND[0] = "other-backend"
                rec = {"axes": cell, "class": "PASS", "rows": []}
                if any(rid == r.rid for rid, _ in cm.row_xpasses([rec])):
                    bad.append(r.rid + ": a backend row judged on another backend")
        finally:
            cm.BACKEND[0] = saved
    return not bad, "scope='any' witnesses are real, matching, and XPASS when they pass {}".format(bad)


def _t_legs_contract(cm):
    """A leg row (RESTART) is judged only when its leg ran; a multirank row
    turns a skipped DECOMP into a PASS and a DECOMP that ran into an XPASS."""
    global ROWS
    saved = ROWS
    try:
        ROWS = [_gap("t_rst", "runtime", ("closed_faces",), "t", 0, expect=("RESTART",),
                     message=r"^synthetic restart"),
                _single_rank("t_mr", ("closed_faces",), "t", 0, message=r"^synthetic single")]
        cell = dict(cm.BASE_CELL)
        nml = cm.merged_namelist(cell)
        acc = {"status": "accepted", "rc": 0, "stage": None, "messages": []}
        ok = {"outcome": "PASS", "detail": ""}
        legs = cm.PHASE_A + ("restart", "decomp")
        got = [cm.classify(cell, nml, acc, ok)[0],                       # restart not run
               cm.classify(cell, nml, acc, {"outcome": "RESTART", "detail": "synthetic restart"},
                           ran=legs, decomp={"status": "skipped", "rows": ["t_mr"]})[0],
               cm.classify(cell, nml, acc, ok, ran=legs,
                           decomp={"status": "skipped", "rows": ["t_mr"]})[0],
               cm.classify(cell, nml, acc, ok, ran=cm.PHASE_A + ("decomp",),
                           decomp={"status": "skipped", "rows": ["t_mr"]})[0],
               cm.classify(cell, nml, acc, ok, ran=cm.PHASE_A + ("decomp",),
                           decomp={"status": "accepted", "rows": []})[0]]
        want = ["PASS", "XFAIL", "XPASS", "PASS", "XPASS"]
        return got == want, ("leg rows (not run / xfail / xpass) and multirank rows "
                             "(skipped / decomposes) {}".format(got))
    finally:
        ROWS = saved


SELF_TESTS = [("unexplained", _t_unexplained), ("validate_crash", _t_validate_crash),
              ("legs_contract", _t_legs_contract),
              ("runtime_unexpected", _t_runtime_unexpected), ("rows_contract", _t_rows_contract),
              ("witnesses", _t_witnesses)]
