# 013 — The stellar bridge: orbits about a real star

**Status**: Accepted (the maintainer, 2026-12-20: "Accept all")
**Date**: 2026-12-20

## Context

tara knows a star's mass, size, light and temperature, and how they change over billions of years. falak knows the orbit. What a planet receives, what an observer sees of
it, and what becomes of its orbit as the star ages need both.

## Decision

`src/stellar.cyr`, on tara 2.1.1, as `dist/falak-stellar.cyr`. Stars come in as tara's records; lengths are in metres and times in seconds, as everywhere in falak.

| Function | Gives |
|---|---|
| `falak_stellar_habitable_zone` | its four limits: recent Venus, runaway greenhouse, maximum greenhouse and early Mars (Kopparapu et al. 2014), for stars from 2600 to 7200 K |
| `falak_stellar_insolation` | the light a planet receives, in W/m², as the mean over its orbit in time |
| `falak_stellar_equilibrium_temperature` | its temperature by that light, for an albedo |
| `falak_stellar_transit` | whether it crosses the star as seen from here, the chance of it, the depth, and how long: from the contacts on the true orbit, not the formula for a circle |
| `falak_stellar_radial_velocity` | how fast the planet moves its star along the line of sight, at a place of its orbit, and at most |
| `falak_stellar_orbit_after_mass_loss` | the orbit once the star has slowly lost some of its mass |
| `falak_stellar_engulfment` | the age at which an ageing star first reaches a planet, its orbit widening meanwhile, or that it never does |

The probe gave, beside published values:

| | Probe | Published |
|---|---|---|
| sunlight at 1 au | 1361.2 W/m² | 1361 |
| the Earth's equilibrium temperature, albedo 0.306 | 254.0 K | 254.0 (NASA) |
| the Sun's habitable zone | 0.950 to 1.676 au | 0.95 at the inner edge, in the paper |
| the Earth crossing the Sun | 84.1 ppm, 13.10 h, a chance of 0.47 % | 84 ppm, 13 h, 0.47 % |
| what Jupiter and the Earth do to the Sun | 12.47 and 0.089 m/s | 12.5 and 0.09 |
| the Sun at its largest | 0.866 au at 12.33 billion years, with 0.763 of its mass: the Earth, at 1.31 au then, is not reached | by tara's SSE |

**How it was built** (2026-12-20), where that says more than the table:

- `falak_stellar_transit` gives the chance over all observers, and the impact parameter as the least distance on the sky, which on an eccentric orbit is not where the planet is nearest
  to us.
- **Following a star took four designs.** The first three missed a star's largest size, by up to half for massive stars, and a suite whose own search was spaced the same way did not see it. Strong winds move a star's
  phases away from those of a star that keeps its mass, and the last swelling can be a few hundred years long. The one that stands follows the star as tara does: more ages wherever its type
  or a tenth of its size changes, then one short track about each peak, then tara's answer at one age at a time.
- **What holds it**: 613,030 ages that tara was asked for one by one, for 432 stars from 0.3 to 99 solar masses at four metallicities, and 7,344 planets. No one of those ages is sooner than the one given, to a year, and none brings
  the star nearer, but for one star. There tara's own curve has two tops an instant apart, at the joints of its steps, and the lower is given, 1.9 % short. Ten of the stars are in the suites.
- It takes some 40 to 170 ms a call, nearly all of it tara's.

**Left out, and said in its comments**: tides. They pull a close planet in as a giant swells, so `falak_stellar_engulfment` says the latest a planet can be safe, and detailed models of the Sun do
take the Earth.

## Alternatives considered

- **Two stars about each other**: mass transfer, tides and gravitational waves are tara's 2.6 and 2.7, which plan to take the orbit from falak.
- **A dimmed limb in the transit's depth.** tara has the laws. The exact light curve is a subject of its own (Mandel & Agol 2002), and can follow.
- **The flux limits for other planet masses.** The paper has them at three masses only.
