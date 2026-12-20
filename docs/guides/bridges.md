# The bridges

A bridge is a bundle of its own that joins falak to another AGNOS library and answers what neither answers alone
([ADR 012](../adr/012-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Feature name | Adds | Stands on |
|---|---|---|---|
| `dist/falak-stellar.cyr` | `stellar` | a planet about a real star: its light, its transits, what it does to the star, and what the ageing star does to it | tara 2.1.1 |

The thirteen `falak_bridge_*` functions are another thing: conversions between plain numbers, in the core, as 1.1.0 had them.

## Getting one

List the bridge after the core, and the library it stands on before both:

```toml
[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.1.1"
modules = ["dist/tara.cyr"]

[deps.falak]
git = "https://github.com/MacCracken/falak.git"
tag = "2.1.0"
modules = ["dist/falak.cyr", "dist/falak-stellar.cyr"]
```

Keep `dce = true` under `[build]`: it leaves out of your program what it never calls.

## stellar

```cyrius
var sun: TaraStar;
var earth: FalakOrbitalElements;
var zone: FalakHabitableZone;
var crossing: FalakTransit;
if (tara_star_sun(&sun, 0) != TARA_ERR_NONE) { return 1; }
if (falak_stellar_habitable_zone(&zone, &sun, 0) != FALAK_ERR_NONE) { return 1; }      # 0.95 to 1.68 au

# Edge on, as someone far away in the planet's plane sees it.
var edge_on: f64 = 90.0 * 0.017453292519943295;
if (falak_orbital_elements_new(&earth, FALAK_AU_METRES, 0.0167, edge_on, 0.0, 1.8, 0.0, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_stellar_transit(&crossing, &sun, &earth, 6378100.0, 0) != FALAK_ERR_NONE) { return 1; }
fmt_float(crossing.depth * 1000000.0, 0);                                              # 84
println(" ppm of the Sun's light");
```

| Function | Gives |
|---|---|
| `falak_stellar_habitable_zone` | the four limits of the zone in which a planet like the Earth keeps its water, for stars from 2600 to 7200 K |
| `falak_stellar_insolation` | the light a planet gets, in W/m², as the mean over its orbit in time |
| `falak_stellar_equilibrium_temperature` | its temperature by that light, for the share that it reflects |
| `falak_stellar_radial_velocity` | how fast the planet moves its star along the line of sight, now and at most |
| `falak_stellar_transit` | how much of the star the planet hides, for how long, how near the middle it passes, and what part of all observers see it |
| `falak_stellar_orbit_after_mass_loss` | the planet's orbit once the star has slowly lost some of its mass |
| `falak_stellar_engulfment` | the age at which the ageing star first reaches the planet; or how near it comes, and when |

- **A star** is tara's `TaraStar`: masses, radii and light in the Sun's units, temperature in kelvins. `falak_stellar_engulfment` takes its mass at
  birth and its metallicity instead, and follows tara's SSE model.
- **The sky.** For a transit and for the star's speed, the reference plane is that of the sky, and z points to the observer. An inclination
  of π/2 is an orbit edge on.
- **Tides are left out.** They pull a close planet in as a giant swells, so `falak_stellar_engulfment` says the latest that a planet can be safe. By
  it the Sun comes to two thirds of the Earth's distance and never arrives, and detailed models of the Sun with tides do take the Earth.
- **A star's edge is as bright as its middle** here. A real star is darker at its edge, so a transit is a little deeper in the middle than
  `depth` says, and less deep at its ends.

[planets.cyr](../examples/planets.cyr) does this for the Earth, Jupiter and two planets of other stars.
