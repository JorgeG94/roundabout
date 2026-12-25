"""P5 D2.13 -- surface forcing and initial-condition overlays."""

from __future__ import annotations

from pathlib import Path

from ._errors import RdbIOError
from ._options import check_options, write_options

# ======================================================================
# Wind
# ======================================================================


class ConstantWind:
    """``ConstantWind(tau_x=0.0, tau_y=0.0)`` -> `[physics]
    wind_stress_x/y` with `[ocean.topo] wind_config="constant"`."""

    def __init__(self, tau_x=0.0, tau_y=0.0):
        self.tau_x, self.tau_y = tau_x, tau_y

    def apply(self, config):
        config.ocean_topo.wind_config = "constant"
        config.physics.wind_stress_x = float(self.tau_x)
        config.physics.wind_stress_y = float(self.tau_y)


class DoubleGyreWind:
    """``DoubleGyreWind(magnitude=0.1)`` -> `wind_config="2gyre"`,
    `taux_magnitude`."""

    def __init__(self, magnitude=0.1):
        self.magnitude = magnitude

    def apply(self, config):
        config.ocean_topo.wind_config = "2gyre"
        config.ocean_topo.taux_magnitude = float(self.magnitude)


class Neverworld2Wind:
    """-> `wind_config="neverworld2"`."""

    def apply(self, config):
        config.ocean_topo.wind_config = "neverworld2"


# ======================================================================
# Heat / salt / shortwave
# ======================================================================


class Thermodynamics:
    """``Thermodynamics(enabled=True)`` -> `[ocean.thermo]
    enable_thermodynamics`.

    `enabled=False` is the MOM6 `ENABLE_THERMODYNAMICS = False` analogue
    -- Roundabout's multilayer kernel always advects T/S regardless (there
    is no way to skip that), but this skips the EOS call entirely, so
    density stays at `rho_0` and T/S drift cannot reach the dynamics
    (see `double_gyre_mom6.py`'s own note on why it ALSO zeroes the
    coastal-legacy `tracer.alpha_T`/`beta_S` belt-and-braces -- those
    are dead on the ocean path either way, per the P4 dead-knob sweep).
    """

    def __init__(self, enabled=True):
        self.enabled = enabled

    def apply(self, config):
        config.ocean_thermo.enable_thermodynamics = bool(self.enabled)


class SurfaceHeatFlux:
    """``SurfaceHeatFlux(q=0.0)`` -> `[ocean.thermo] q_heat` (W/m^2,
    positive down)."""

    def __init__(self, q=0.0):
        self.q = q

    def apply(self, config):
        config.ocean_thermo.q_heat = float(self.q)


class SurfaceSaltFlux:
    """``SurfaceSaltFlux(q=0.0)`` -> `q_salt` (g of salt/m^2/s, positive
    salinifies)."""

    def __init__(self, q=0.0):
        self.q = q

    def apply(self, config):
        config.ocean_thermo.q_salt = float(self.q)


class ShortwavePenetration:
    """``ShortwavePenetration(fraction=0.0, band_ratio=0.58, zeta1=0.35,
    zeta2=23.0, source="net_heat", epbl_tke_ledger=True)``

    -> `sw_pen_frac`, `sw_band_ratio`, `sw_zeta1`, `sw_zeta2`,
    `sw_source`, `epbl_sw_ctke`. All inert at `fraction=0`.
    """

    def __init__(self, fraction=0.0, band_ratio=0.58, zeta1=0.35,
                 zeta2=23.0, source="net_heat", epbl_tke_ledger=True):
        self.fraction, self.band_ratio = fraction, band_ratio
        self.zeta1, self.zeta2 = zeta1, zeta2
        self.source, self.epbl_tke_ledger = source, epbl_tke_ledger

    def apply(self, config):
        config.ocean_thermo.sw_pen_frac = float(self.fraction)
        config.ocean_thermo.sw_band_ratio = float(self.band_ratio)
        config.ocean_thermo.sw_zeta1 = float(self.zeta1)
        config.ocean_thermo.sw_zeta2 = float(self.zeta2)
        config.ocean_thermo.sw_source = self.source
        config.ocean_thermo.epbl_sw_ctke = bool(self.epbl_tke_ledger)


class BuoyancyRestoring:
    """``BuoyancyRestoring(sst=None, sss=None, piston_t=0.0,
    piston_s=0.0, sss_file=None, **options)`` -> `[ocean.restore]`.

    ``sss_file`` restores to a salinity map ``(x, y, time)`` on the model
    grid instead of the number ``sss``; ``options`` are the other knobs of
    the group, for example ``sss_var="salt"``.

    Passing `sst`/`sss` without a matching non-zero piston raises: the
    Fortran would silently restore with zero piston velocity (a no-op
    that looks configured).
    """

    def __init__(self, sst=None, sss=None, piston_t=0.0, piston_s=0.0,
                 sss_file=None, **options):
        if sss is not None and sss_file is not None:
            raise ValueError("BuoyancyRestoring takes sss= or sss_file=, "
                             "not both")
        if sss_file is not None:
            if not Path(sss_file).is_file():
                raise RdbIOError(
                    f"BuoyancyRestoring: file not found: {sss_file}")
            # The only form the model has for a file, so it is not a choice.
            options.setdefault("sss_as_sflux", True)
        self.sss_file = sss_file
        self.options = check_options("BuoyancyRestoring", "ocean_restore",
                                     options)
        if sst is not None and piston_t == 0.0:
            raise ValueError(
                "BuoyancyRestoring(sst=...) needs a non-zero piston_t -- "
                "the Fortran would silently restore at zero rate")
        if (sss is not None or sss_file is not None) and piston_s == 0.0:
            raise ValueError(
                "BuoyancyRestoring(sss=... or sss_file=...) needs a non-zero piston_s -- "
                "the Fortran would silently restore at zero rate")
        self.sst, self.sss = sst, sss
        self.piston_t, self.piston_s = piston_t, piston_s

    def apply(self, config):
        if self.sst is not None:
            config.ocean_restore.enable_restore_temp = True
            config.ocean_restore.restore_sst = float(self.sst)
            config.ocean_restore.piston_t = float(self.piston_t)
        if self.sss is not None:
            config.ocean_restore.enable_restore_salt = True
            config.ocean_restore.restore_sss = float(self.sss)
            config.ocean_restore.piston_s = float(self.piston_s)
        if self.sss_file is not None:
            config.ocean_restore.enable_restore_salt = True
            config.ocean_restore.sss_file = str(self.sss_file)
            config.ocean_restore.piston_s = float(self.piston_s)
        write_options(config, "ocean_restore", self.options)


class Geothermal:
    """``Geothermal(q=0.0)`` -> `[ocean.geothermal] enable` +
    `q_geo`."""

    def __init__(self, q=0.0):
        self.q = q

    def apply(self, config):
        config.ocean_geothermal.enable = True
        config.ocean_geothermal.q_geo = float(self.q)


class AtmosphericPressure:
    """``AtmosphericPressure(p_const=0.0)`` -> `[ocean.psurf] enable`
    + `p_surf_const`. Requires `SurfaceFluxComponents()` in the same
    `forcing=` list (checked at compose time). Other knobs of the group are
    arguments too: ``ice_load=True`` is the weight of the sea ice,
    ``atm_load=True`` the pressure of the bulk forcing's atmosphere."""

    def __init__(self, p_const=0.0, **options):
        self.p_const = p_const
        self.options = check_options("AtmosphericPressure", "ocean_psurf",
                                     options)

    def apply(self, config):
        config.ocean_psurf.enable = True
        config.ocean_psurf.p_surf_const = float(self.p_const)
        write_options(config, "ocean_psurf", self.options)


class SurfaceFluxComponents:
    """``SurfaceFluxComponents(freshwater=None, **options)`` ->
    `[ocean.forcing] enable_components`.

    ``freshwater``: how rain, evaporation and runoff act: ``"none"`` (the
    model default), ``"virtual"`` or ``"mass"``. ``options`` are the other
    knobs of the group.

    Turning this on makes `Q_heat`/`Q_salt` DERIVED: the sum of every
    component, sea ice included. `model.Q_heat[:] = x` then sets the
    external component, held until the next write, and reading the field
    gives the sum. Partial writes are refused, since they would read the
    sum and write it back as the external flux. Needed to give a heat or
    salt flux to a model with sea ice, and to give one that varies inside a
    thermodynamic interval (`dt_therm_ratio` > 1): with this on the flux is
    averaged over the interval and spent in the next one; without it only
    the flux held at the thermodynamic step counts, for the whole interval.

    Shortwave: with ``sw_source = "net_heat"`` (default) include it in what
    you write to `Q_heat`; with ``"q_sw"`` leave out the model's own (bulk
    fluxes, through sea ice), and yours is absorbed in the surface layer.
    """

    def __init__(self, freshwater=None, **options):
        self.options = check_options(
            "SurfaceFluxComponents", "ocean_forcing",
            dict(options, freshwater=freshwater))

    def apply(self, config):
        config.ocean_forcing.enable_components = True
        write_options(config, "ocean_forcing", self.options)


class FileVar:
    """One `[ocean.dataovr]` file/variable pair.
    ``FileVar(path, var, scale=1.0, add=0.0)``."""

    def __init__(self, path, var, scale=1.0, add=0.0):
        self.path, self.var, self.scale, self.add = path, var, scale, add


def _as_filevar(value):
    if value is None:
        return None
    if isinstance(value, FileVar):
        return value
    path, var = value
    return FileVar(path, var)


class FileForcing:
    """``FileForcing(tau_x=None, tau_y=None, heat=None, evap=None,
    lprec=None, salt=None, lrunoff=None, frunoff=None, time_mode="linear",
    cycle_period=0.0, t_offset=0.0, clamp=False)`` -> `[ocean.dataovr]`.

    Each argument is a `(path, var)` pair or a `FileVar(path, var,
    scale=1.0, add=0.0)`. A missing file raises here.
    """

    _FIELDS = ("tau_x", "tau_y", "heat", "evap", "lprec", "salt", "lrunoff",
               "frunoff")

    def __init__(self, tau_x=None, tau_y=None, heat=None, evap=None,
                 lprec=None, salt=None, time_mode="linear",
                 cycle_period=0.0, t_offset=0.0, clamp=False, *,
                 lrunoff=None, frunoff=None):
        _args = {"tau_x": tau_x, "tau_y": tau_y, "heat": heat,
                 "evap": evap, "lprec": lprec, "salt": salt,
                 "lrunoff": lrunoff, "frunoff": frunoff}
        self.vars = {name: _as_filevar(_args[name])
                     for name in self._FIELDS}
        for name, fv in self.vars.items():
            if fv is not None and not Path(fv.path).is_file():
                raise RdbIOError(
                    f"FileForcing: {name} file not found: {fv.path}")
        self.time_mode = time_mode
        self.cycle_period, self.t_offset, self.clamp = (
            cycle_period, t_offset, clamp)

    def apply(self, config):
        config.ocean_dataovr.enable = True
        config.ocean_dataovr.time_mode = self.time_mode
        config.ocean_dataovr.cycle_period = float(self.cycle_period)
        config.ocean_dataovr.t_offset = float(self.t_offset)
        config.ocean_dataovr.oor_clamp = bool(self.clamp)
        for name, fv in self.vars.items():
            if fv is None:
                continue
            setattr(config.ocean_dataovr, f"{name}_file", str(fv.path))
            setattr(config.ocean_dataovr, f"{name}_var", fv.var)
            setattr(config.ocean_dataovr, f"{name}_scale", float(fv.scale))
            setattr(config.ocean_dataovr, f"{name}_add", float(fv.add))


class JRA55do:
    """An atmosphere from JRA55-do files, through the bulk formulae.
    -> `[ocean.atm_forcing]` + `[ocean.bulk_flux]`.

    ``JRA55do(filelists, *, repeat_year=None, bulk=None, **options)``

    - ``filelists``: a directory holding ``tas.txt``, ``huss.txt``, and so on
      (one file path per line in time order, as ``tools/jra_filelist.py``
      writes them), or a dict of variable name to list file. The nine
      variables are ``tas huss uas vas psl rlds rsds prra prsn``.
    - ``repeat_year="1990-05-01"``: repeat the 365 days from that date;
      without it the run follows the calendar.
    - ``bulk``: knobs of `[ocean.bulk_flux]`, for example
      ``dict(z_ta=10.0)``. ``options``: other knobs of
      `[ocean.atm_forcing]`.

    Needs ``forcing=[..., SurfaceFluxComponents()]`` and
    ``duration=Duration(..., start_date="1958-01-01")``.
    """

    VARIABLES = ("tas", "huss", "uas", "vas", "psl", "rlds", "rsds", "prra",
                 "prsn")

    def __init__(self, filelists, *, repeat_year=None, bulk=None, **options):
        if isinstance(filelists, dict):
            unknown = set(filelists) - set(self.VARIABLES)
            if unknown:
                raise ValueError(f"JRA55do: unknown variables "
                                 f"{sorted(unknown)}; it reads "
                                 f"{', '.join(self.VARIABLES)}")
            lists = {name: Path(p) for name, p in filelists.items()}
        else:
            lists = {name: Path(filelists) / f"{name}.txt"
                     for name in self.VARIABLES}
        missing = [name for name in self.VARIABLES
                   if name not in lists or not lists[name].is_file()]
        if missing:
            raise RdbIOError(
                "JRA55do: no file list for " + ", ".join(
                    f"{name} ({lists[name]})" if name in lists else name
                    for name in missing))
        given = {f"filelist_{name}": str(p) for name, p in lists.items()}
        if repeat_year is not None:
            given.update(time_mode="repeat_year",
                         ryf_start_date=str(repeat_year))
        self.options = check_options("JRA55do", "ocean_atm_forcing",
                                     dict(options, **given))
        self.bulk = check_options("JRA55do(bulk=)", "ocean_bulk_flux",
                                  bulk or {})

    def apply(self, config):
        config.ocean_atm_forcing.enable = True
        write_options(config, "ocean_atm_forcing", self.options)
        config.ocean_bulk_flux.enable = True
        write_options(config, "ocean_bulk_flux", self.bulk)


# ======================================================================
# Tides
# ======================================================================


class ScalarSAL:
    """``ScalarSAL(beta=0.09)`` MODIFIER, passed as
    `EquilibriumTide(sal=...)`."""

    def __init__(self, beta=0.09):
        self.beta = beta


class EquilibriumTide:
    """``EquilibriumTide(constituents="M2 S2 N2 K2 K1 O1 P1 Q1",
    ref_date="1900-01-01", nodal=False, sal=None)`` -> `[ocean.tides]`.

    `sal=ScalarSAL(beta=...)` -> `use_sal` + `beta_sal`. Requires a
    non-cartesian grid (checked at compose time).
    """

    def __init__(self, constituents="M2 S2 N2 K2 K1 O1 P1 Q1",
                 ref_date="1900-01-01", nodal=False, sal=None):
        self.constituents, self.ref_date = constituents, ref_date
        self.nodal, self.sal = nodal, sal

    def apply(self, config):
        config.ocean_tides.enable = True
        config.ocean_tides.constituents = self.constituents
        config.ocean_tides.ref_date = self.ref_date
        config.ocean_tides.add_nodal = bool(self.nodal)
        if self.sal is not None:
            config.ocean_tides.use_sal = True
            config.ocean_tides.beta_sal = float(self.sal.beta)


# ======================================================================
# Initial-condition overlays
# ======================================================================


class EadyIC:
    """``EadyIC(dT_dy=-2e-5, dT_dz=1e-2, T_ref=10.0, perturbation=1e-3,
    seed=12345)`` -> `ic_config="eady"` + `eady_*`."""

    def __init__(self, dT_dy=-2e-5, dT_dz=1e-2, T_ref=10.0,
                 perturbation=1e-3, seed=12345):
        self.dT_dy, self.dT_dz, self.T_ref = dT_dy, dT_dz, T_ref
        self.perturbation, self.seed = perturbation, seed

    def apply(self, config):
        config.ocean_ic.ic_config = "eady"
        config.ocean_ic.eady_dT_dy = float(self.dT_dy)
        config.ocean_ic.eady_dT_dz = float(self.dT_dz)
        config.ocean_ic.eady_T_ref = float(self.T_ref)
        config.ocean_ic.eady_pert_amp = float(self.perturbation)
        config.ocean_ic.eady_pert_seed = int(self.seed)


class GeostrophicAdjustmentIC:
    """``GeostrophicAdjustmentIC(amplitude=1.0, length_scale=5e4,
    centre=None)`` -> `ic_config="geostrophic_adjustment"` + `ga_*`."""

    def __init__(self, amplitude=1.0, length_scale=5e4, centre=None):
        self.amplitude, self.length_scale, self.centre = (
            amplitude, length_scale, centre)

    def apply(self, config):
        config.ocean_ic.ic_config = "geostrophic_adjustment"
        config.ocean_ic.ga_eta_amp = float(self.amplitude)
        config.ocean_ic.ga_length_scale = float(self.length_scale)
        if self.centre is not None:
            config.ocean_ic.ga_x_center = float(self.centre[0])
            config.ocean_ic.ga_y_center = float(self.centre[1])


class BaroclinicJetIC:
    """``BaroclinicJetIC(half_width=4e4, interface_amp=200.0,
    meander_fraction=0.2, wavenumber=3, upper_thickness=500.0)`` ->
    `ic_config="baroclinic_jet"`. `nz` must be 2 (checked at compose
    time -- the Fortran rejects otherwise)."""

    def __init__(self, half_width=4e4, interface_amp=200.0,
                 meander_fraction=0.2, wavenumber=3,
                 upper_thickness=500.0):
        self.half_width, self.interface_amp = half_width, interface_amp
        self.meander_fraction, self.wavenumber = (
            meander_fraction, wavenumber)
        self.upper_thickness = upper_thickness

    def apply(self, config):
        config.ocean_ic.ic_config = "baroclinic_jet"
        config.ocean_ic.jet_half_width = float(self.half_width)
        config.ocean_ic.interface_amp = float(self.interface_amp)
        config.ocean_ic.pert_amp_frac = float(self.meander_fraction)
        config.ocean_ic.pert_nx = int(self.wavenumber)
        config.ocean_ic.upper_layer_rest = float(self.upper_thickness)


class LayerDensities:
    """``LayerDensities([...])`` -> `[ocean.ic] layer_rho_init`.

    `k=1` BED first, `k=nz` surface last -- the same bottom-up order as
    every 3-D field. This object does NOT reverse.
    """

    def __init__(self, densities):
        self.densities = list(densities)

    def apply(self, config):
        config.ocean_ic.layer_rho_init = [float(v) for v in self.densities]


class DensityRange:
    """``DensityRange(lightest=1020.0, contrast=2.0)`` -> `rho_lightest`,
    `rho_range`."""

    def __init__(self, lightest=1020.0, contrast=2.0):
        self.lightest, self.contrast = lightest, contrast

    def apply(self, config):
        config.ocean_ic.rho_lightest = float(self.lightest)
        config.ocean_ic.rho_range = float(self.contrast)


class ZLevelInitialCondition:
    """``ZLevelInitialCondition(file, t_var=None, s_var=None,
    z_var=None, land_fill=(10.0, 35.0))`` -> `[ocean.zinit]`.
    Requires `RDB_ENABLE_NETCDF`."""

    def __init__(self, file, t_var=None, s_var=None, z_var=None,
                 land_fill=(10.0, 35.0)):
        p = Path(file)
        if not p.is_file():
            raise RdbIOError(f"ZLevelInitialCondition: file not found: "
                                 f"{file}")
        self.file = str(p)
        self.t_var, self.s_var, self.z_var = t_var, s_var, z_var
        self.land_fill = land_fill

    def apply(self, config):
        config.ocean_zinit.enable = True
        config.ocean_zinit.file = self.file
        if self.t_var is not None:
            config.ocean_zinit.t_var = self.t_var
        if self.s_var is not None:
            config.ocean_zinit.s_var = self.s_var
        if self.z_var is not None:
            config.ocean_zinit.z_var = self.z_var
        config.ocean_zinit.land_fill_t = float(self.land_fill[0])
        config.ocean_zinit.land_fill_s = float(self.land_fill[1])


class UniformInitialCondition:
    """``UniformInitialCondition(temperature=15.0, salinity=35.0)`` ->
    `[tracer] initial_temperature`/`initial_salinity`."""

    def __init__(self, temperature=15.0, salinity=35.0):
        self.temperature, self.salinity = temperature, salinity

    def apply(self, config):
        config.tracer.initial_temperature = float(self.temperature)
        config.tracer.initial_salinity = float(self.salinity)


class StratifiedInitialCondition:
    """``StratifiedInitialCondition(T_surface=None, T_bottom=None,
    S_surface=None, S_bottom=None)`` -> `[tracer] T_init_surface`/
    `T_init_bottom` and `S_init_surface`/`S_init_bottom` -- a profile
    linear in layer index, bed (k=1) at the bottom value, surface (k=nz) at
    the surface value. Temperature and salinity are independent.

    The Fortran only builds a linear profile when BOTH ends are non-zero
    AND `nz > 1` (the `stratify` condition in `ocean_state_seed_from_cfg`,
    `src/core/ocean/state/ocean_state/rdb_ocean_state_seed.F90`);
    otherwise it falls back to the UNIFORM `tracer.initial_temperature`
    (`UniformInitialCondition`). Passing `T_surface == T_bottom` (both
    non-zero) is the documented way to get a genuinely uniform T while
    still routing through the stratified code path (see
    `acc_channel_quiescent.py`).
    """

    def __init__(self, T_surface=None, T_bottom=None, S_surface=None,
                 S_bottom=None):
        for var, top, bed in (("T", T_surface, T_bottom),
                              ("S", S_surface, S_bottom)):
            if (top is None) != (bed is None):
                raise ValueError(
                    f"StratifiedInitialCondition needs {var}_surface= and "
                    f"{var}_bottom= TOGETHER; with only one the model would "
                    f"silently fall back to the uniform initial value")
            if top is not None and 0.0 in (float(top), float(bed)):
                raise ValueError(
                    f"StratifiedInitialCondition: {var}_surface and "
                    f"{var}_bottom must both be non-zero; the model reads "
                    f"zero as 'not set' and would silently fall back to the "
                    f"uniform initial value")
        self.T_surface, self.T_bottom = T_surface, T_bottom
        self.S_surface, self.S_bottom = S_surface, S_bottom

    def apply(self, config):
        if self.T_surface is not None:
            config.tracer.T_init_surface = float(self.T_surface)
            config.tracer.T_init_bottom = float(self.T_bottom)
        if self.S_surface is not None:
            config.tracer.S_init_surface = float(self.S_surface)
            config.tracer.S_init_bottom = float(self.S_bottom)
