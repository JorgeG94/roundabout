# Coastal polynya with suspended frazil, and its controls

`[ocean.ice_frazil]` lets supercooled water carry frazil crystals that grow, drift, mix down,
rise and turn into sea ice where they surface. Before a difference between a run with crystals
and a run without them is read as an effect of the crystals, the controls below say how much of
it other choices produce on their own.

`frazil_polynya.toml` is a 64 x 48 km box, 200 m deep (40 layers), coast in the south, steady offshore
wind stress (0.3 Pa), Wright equation of state, the same heat loss from the ocean everywhere (400 W/m2), five days, started at the
surface freezing point. One script writes the whole set, from this base or from any other input with
`[ocean.ice] scheme = "cice"` (for instance a regional production run):

```bash
cd validation_examples/ocean/frazil_polynya
python3 make_frazil_cases.py frazil_polynya.toml ../../../tmp_local_artifacts/frazil
cd ../../../tmp_local_artifacts/frazil
for f in *.toml; do ../../build_gfortran/rdb "$f"; done
```

| Case | Change from the base | Question it answers |
|---|---|---|
| `clamp` | none | reference: surface water is held at its freezing point |
| `column` | `frazil_column`, `pressure_dependent_frazil` | effect of the freezing criterion alone, without crystals |
| `hfrazil010`, `020`, `030` | `[ocean.ice_thermo] hfrazilmin` = 0.1, 0.2, 0.3 m (base: 0.05) | effect of the new-ice thickness, the usual tuning knob for polynyas |
| `passive` | `n_load_tracers = 1` | an extra tracer alone changes no answer |
| `frazil_r05`, `frazil_r02` | `[ocean.ice_frazil]`, radius 0.5 mm and 0.2 mm | the crystals, one size per run |
| `frazil_r05_nobuoy`, `frazil_r02_nobuoy` | the same with `buoyancy = false` | how much of it is the crystals lightening the water |

## Results (serial CPU build, gfortran 15.3, 2026-12-23)

Means over the box; "coast" is the southern quarter (12 km). Times are 6-hour means ending at the
time shown. "Depth" is where the mean crystal fraction falls below 1e-5.

| Case | Ice, day 1 (m) | Ice, day 5 (m) | Cover near the coast, day 5 | Ice in suspension, day 5 (kg/m2) | Depth, day 5 (m) | Mean salinity, day 5 |
|---|---|---|---|---|---|---|
| `clamp` | 0.147 | 0.792 | 0.42 | - | - | 34.407 |
| `column` | 0.145 | 0.790 | 0.42 | - | - | 34.407 |
| `hfrazil010` | 0.118 | 0.700 | 0.19 | - | - | 34.395 |
| `hfrazil020` | 0.100 | 0.628 | 0.75 | - | - | 34.385 |
| `hfrazil030` | 0.095 | 0.598 | 0.66 | - | - | 34.381 |
| `frazil_r05` | 0.134 | 0.763 | 0.39 | 5.2 | 30 | 34.403 |
| `frazil_r02` | 0.106 | 0.687 | 0.30 | 27.4 | 60 | 34.393 |
| `frazil_r05_nobuoy` | 0.110 | 0.716 | 0.37 | 11.6 | 65 | 34.397 |
| `frazil_r02_nobuoy` | 0.059 | 0.510 | 0.22 | 88.8 | 135 | 34.369 |

- `passive` equals `clamp`: temperature, salinity, ice thickness, cover and velocity are identical.
- The freezing criterion (`column`) moves the ice volume by less than 1%.
- **The crystals' buoyancy matters at both sizes.** Crystals gather at the top and make the water there
  lighter, which weakens the mixing that carries them down: half the depth, and less than half
  (0.5 mm) or a third (0.2 mm) of the ice in suspension. With it the suspended mass settles near 5
  and 25 kg/m2 within a day; without it, it still grows at day 5.

**The crystals do not reduce ice production for good here: they delay it.** No ice melts or leaves the
box, so the missing volume at day 5 is accounted for (m of ice):

| Part of the difference from `clamp` | `frazil_r05` | `frazil_r02` | `frazil_r05_nobuoy` | `frazil_r02_nobuoy` |
|---|---|---|---|---|
| Ice still in suspension | 0.006 | 0.030 | 0.013 | 0.097 |
| Colder ocean | 0.023 | 0.060 | 0.061 | 0.154 |
| The rest: less loss through the ice, ice of other salt and heat content | 0.000 | 0.014 | 0.002 | 0.031 |
| Total | 0.029 (3.6%) | 0.104 (13%) | 0.076 (9.6%) | 0.282 (36%) |

The ocean ends colder because crystals mixed down melt at the freezing point of their depth, which is
lower by 7.5e-4 K per metre.

## This box has the polynya feedback the wrong way round

In nature open water loses much more heat than ice-covered water, so a wider polynya makes more ice.
Here the ocean loses 400 W/m2 with or without ice, and the ice loses heat to a cold atmosphere on top
of that: more open water means LESS total loss. **Do not read the sign of an ice-volume change from
this set**, for the crystals or for `hfrazilmin`.

The same box (20 layers) with bulk fluxes from a constant atmosphere (-25 degC, 15 m/s,
`[ocean.atm_forcing]` + `[ocean.bulk_flux]`, `q_heat = 0`) gave, relative to `clamp`:

| Case | Total heat loss, day 5 / day 15 | Ice volume, day 5 / day 15 |
|---|---|---|
| `frazil_r05` | +6.1% / +3.0% | -0.6% / +0.6% |
| `frazil_r02` | +12% / +7.2% | -0.7% / +2.2% |
| `frazil_r05_nobuoy` | +6.3% / +3.1% | -2.0% / -0.2% |
| `frazil_r02_nobuoy` | +25% / +11% | -6.5% / +2.0% |
| `hfrazil030` | +16% / -16% | +14% / -16% |

Crystals raise the heat loss, but the extra heat first fills the two stores above, so ice volume lags
behind it by one to two weeks. `hfrazilmin` changes the ice volume by more than the crystals do. A
comparison against observations has to separate the two, through the profile and the timing of the
ice, not its volume.

## What limits these numbers

- **Equation of state.** The model's default linear one (`beta_S = 7.6e-4` kg/m3 per psu) hardly sees
  salt: brine then does not sink and crystals outweigh everything. The base sets `eos = "wright"`; so
  should any input used with this script (a run with crystals warns otherwise).
- **Layer thickness.** The rise is first-order upwind and spreads crystals like a diffusivity `w h/2`. Use layers thinner than `K/w`.
- **Water colder than the surface freezing point.** Crystals melting at depth leave water up to 0.05 K
  (0.2 mm; 0.02 K at 0.5 mm) below it at day 5. The mechanism is real but its size depends on the
  two points above. Such water is usually read as a sign of melting ice shelves.
- **Supercooling left** in the mixed layer is 3e-3 K (0.5 mm) and below 1e-5 K (0.2 mm), less than the few
  hundredths of a kelvin reported in polynyas. It scales as one over `nusselt * growth_factor` and one over
  the crystal mass. The lowering of the freezing point by the crystals' own curvature, a few 1e-3 K, is
  left out and is as large. Ice volume hardly depends on the growth rate.
