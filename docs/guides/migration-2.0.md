# Migrating from falak 1.x (Rust) to 2.0.0 (Cyrius)

falak 2.0.0 is the Cyrius port of the Rust crate 1.1.0. It has everything 1.1.0 has: all 390 items of its public surface, all 403 of its
tests, its 42 benchmarks and its 5 examples. [ADR 007](../adr/007-port-api-divergences.md) lists every deliberate difference, row by row, and
the rows are cited below. The Rust crate stays on crates.io at 1.1.0 and gets no further releases.

## Getting the library

Name the bundle in your `cyrius.cyml`. `cyrius deps` vendors it into `lib/` with the stdlib modules it needs, and `cyrius build` puts it
before your program, so no `include` is needed. It needs Cyrius 6.7.24 or later. `dce = true` leaves out of your program what it never calls.

```toml
[build]
dce = true

[deps]
stdlib = ["alloc", "fmt", "string", "syscalls"]

[deps.falak]
git = "https://github.com/MacCracken/falak.git"
tag = "2.0.1"
modules = ["dist/falak.cyr"]
```

```cyrius
fn main() {
    alloc_init();
    var period: f64 = 0.0;
    if (falak_orbital_period(&period, 6778000.0, 398600441800000.0, 0) != FALAK_ERR_NONE) { return 1; }
    fmt_float(period / 60.0, 1);              # 92.6
    println(" min");
    return 0;
}
```

| Cargo feature of 1.1.0 | In 2.0.0 |
|---|---|
| `soorat-compat` | part of the one bundle |
| `logging` | build with `-D FALAK_LOGGING`, and add `sakshi` to your own stdlib list (row 14) |
| `physics` | empty in 1.1.0; since 2.1.0 a [bridge](bridges.md#physics) to impetus, a bundle of its own (row 12) |

The [examples](../examples/) are 1.1.0's five in Cyrius, and one of a [bridge](bridges.md), which 1.1.0 had none of.

## Names (row 16)

| Rust | Cyrius |
|---|---|
| a module's function, `transfer::hohmann(…)`, `ephemeris::gmst(jd)` | `falak_hohmann(…)`, `falak_gmst(jd)` |
| one of `propagate`, `nbody` or `cr3bp` | the module's name stays: `falak_propagate_cowell`, `falak_nbody_evolve`, `falak_cr3bp_lagrange_points` |
| a type, `OrbitalElements` | `FalakOrbitalElements`, the same fields in the same order |
| a method, `elements.periapsis()` | `falak_orbital_elements_periapsis(&elements)` |
| `Type::new(…)`, `Type::default()` | `falak_<type>_new(&out, …)`, `falak_<type>_default(&out)` |
| an enum's variant, `Planet::Mars` | `FALAK_PLANET_MARS` |
| a constant, `perturbation::J2_EARTH` | `FALAK_J2_EARTH` |

Names starting with `_falak_` are private to the library.

## Results and errors (rows 2, 3, 8, 18)

A fallible function returns a code, `FALAK_ERR_NONE` when it succeeded, and puts its result at its first argument. When it fails, that is as
it was. It takes an `err: *FalakError`, which may be 0, for the message:

```cyrius
var el: FalakOrbitalElements;
var why: FalakError;
var text: FalakBuf;
falak_error_init(&why, 0);
falak_buf_init(&text, 0);
if (falak_orbital_elements_new(&el, -1.0, 0.5, 0.0, 0.0, 0.0, 0.0, &why) != FALAK_ERR_NONE) {
    # why.code is the code, FALAK_ERR_INVALID_PARAMETER, and the text is 1.1.0's
    if (falak_error_display(&why, &text) != FALAK_ERR_NONE) { return 1; }
}
falak_buf_drop(&text);
falak_error_drop(&why);
```

`FalakError`'s six variants are `FALAK_ERR_INVALID_PARAMETER`, `FALAK_ERR_MATH`, `FALAK_ERR_CONVERGENCE`, `FALAK_ERR_EPHEMERIS`, `FALAK_ERR_NON_FINITE`
and `FALAK_ERR_IO`. 2.0.0 adds `FALAK_ERR_OUT_OF_MEMORY`, `FALAK_ERR_DESERIALIZE` and `FALAK_ERR_BUFFER_TOO_SMALL`. No library function aborts: where Rust's allocator would end the process, a function returns
`FALAK_ERR_OUT_OF_MEMORY`. A success is finite numbers: where 1.1.0 returned `Ok` with an infinity or a NaN, it is `FALAK_ERR_MATH` (row 24). So the integrators and the accelerations of `nbody`, which could not fail, return a code too.

## Arguments and results (rows 1, 4, 6, 10)

- **A struct** goes in by pointer, and one that comes out fills your record, which is the first argument:
  `kepler::elements_to_state(&el, mu)?` becomes `falak_elements_to_state(&state, &el, mu, err)`.
- **`[f64; 3]`** is a `FalakVec3`, with fields `x`, `y` and `z`, and the `[f64; 6]` of `cr3bp` a `FalakSynodicState`.
- **Two or three values** come back as several values, `var d_psi, d_eps = falak_nutation(jd);`, or, from a function that can fail, as
  f64s one after another: `var rates: f64[2]; falak_j2_secular_rates(&rates, …);`
- **An `Option`** is a flag and a value: `events.has_rise` and `events.rise`. `Body`'s μ is the same, `has_mu` and `mu`.
- **A slice** is a pointer and a count. A negative count, or one that the Rust type cannot hold, is `FALAK_ERR_INVALID_PARAMETER`.

## Perturbations (row 5)

A perturbation was a closure from a place, a velocity and a time to an acceleration. It is a function of your context and a
`FalakPerturbCall` now. It finds `position`, `velocity` and `time` there, adds to `acceleration`, which is 0 when it is called, and returns 0.
A closure, `|ctx, call| { … }`, does as well. For no perturbation, pass 0.

```cyrius
# The pull of the oblate Earth, for a μ that comes with the context.
fn oblateness(mu: *i64, call): i64 {
    return falak_j2_acceleration(call + offsetof(FalakPerturbCall, acceleration),
      call + offsetof(FalakPerturbCall, position), load64(mu), FALAK_J2_EARTH, FALAK_R_EARTH);
}

var mu: f64 = 398600441800000.0;
var el: FalakOrbitalElements;
var start: FalakStateVector;
var end: FalakStateVector;
if (falak_orbital_elements_new(&el, 7000000.0, 0.01, 0.9, 1.0, 0.5, 0.0, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_elements_to_state(&start, &el, mu, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_propagate_cowell(&end, &start, mu, 5400.0, 10.0, &oblateness, &mu, 0) != FALAK_ERR_NONE) { return 1; }
```

## Enums (row 9)

An enum is an integer with a fixed `FALAK_*` value, and new ones are only ever added at the end: match with a `_ =>` arm. An integer can hold
a number that is no variant, and every function that takes an enum refuses one.

## Vectors and strings (row 7)

A `Vec` or a `String` is a `FalakBuf`, whose `ptr` and `len` you may read. These records own memory: `FalakError`, `FalakSystem`,
`FalakManeuverPlan`, `FalakOrbitPath`, `FalakPlanetaryPositions` and its `FalakCelestialBody`, `FalakTransferTrajectory`, `FalakGroundTrack`, and
the `FalakBuf` that accelerations are put in. Make one with its `_init` (or `_new`, `_default`, `_clone`), and free it with its `_drop`. Every
other function replaces what such a record holds or, when it fails, leaves it as it was.

```cyrius
var el: FalakOrbitalElements;
var track: FalakGroundTrack;
falak_orbital_elements_new(&el, 6771000.0, 0.0005, 0.9, 0.0, 0.0, 0.0, 0);
falak_ground_track_init(&track, 0);
if (falak_ground_track_from_elements(&track, &el, 398600441800000.0, FALAK_J2000_JD, 2, 90, 0) != FALAK_ERR_NONE) {
    return 1;
}
var first: f64 = load64(track.points.ptr);    # the latitude of the first of 180 points, in degrees
falak_ground_track_drop(&track);
```

## JSON (rows 13, 15, 19, 20)

Every type has `_to_json` and `_from_json`. They write 1.1.0's bytes and read its documents. Three things differ:

- A float reads back to the bit. 1.1.0 read some of its own floats one unit in the last place off.
- A document nested past 128 levels, or with a lone surrogate escape in a string, is refused even in a field falak does not have.
- `Debug` text is gone. JSON is the text form of every type.

```cyrius
var planet: FalakPlanetaryPosition;
var text: FalakBuf;
falak_buf_init(&text, 0);
if (falak_planetary_position(&planet, FALAK_PLANET_MARS, FALAK_J2000_JD, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_planetary_position_to_json(&planet, &text) != FALAK_ERR_NONE) { return 1; }
if (falak_planetary_position_from_json(&planet, text.ptr, text.len, 0) != FALAK_ERR_NONE) { return 1; }
falak_buf_drop(&text);
```

## Logging (rows 14, 21 to 23)

`logging::init` is `falak_log_init`, and `init_with_level` is `falak_log_init_with_level`. Both return the level in force. They read `FALAK_LOG`
as before: a level (`debug`), or `falak=debug`. A directive for one module is refused with a warning. The spans are 1.1.0's, by the same names
and at the same levels, and go through the stdlib's sakshi.

## What comes out different

**Past the last digits, every difference is a correction.** The ADR has them as its rows A1 to A34, each with both values and their errors. If you pinned a number of 1.1.0's, look for its function here.

**The last digits of everything** (row 11). 2.0.0 rounds every transcendental function correctly, where 1.1.0 took its platform's. Results are
the same on every target, and differ from 1.1.0's in the last digits.

**Constants** (A1 to A9) come from their published sources now:

| Constant | 1.1.0 | 2.0.0 | What it moves |
|---|---|---|---|
| `FALAK_J2_EARTH` | 1.08263e-3 | 1.0826261738522225e-3 | up to 3 m a day at 7000 km |
| `FALAK_J3_EARTH` | −2.5326e-6 | −2.5324105185677225e-6 | 7.5e-5 of J3's pull |
| `FALAK_MU_SUN` | 1.32712440018e20 | 1.3271244004127946e20 | 82 m a year along the Earth's orbit |
| `FALAK_EARTH_ROTATION_RATE` | 7.292115857915991e-5 | 7.292115855306587e-5 | 14 mm a day at the equator |
| the Sun's pressure in `falak_srp_acceleration` | 4.56e-6 | 4.53980733564685e-6 | **0.44 %** of every result |
| M☉ and T☉ in `falak_temperature_to_mass_kg` | 1.989e30, 5778 | 1.9884098706980507e30, 5772 | 0.14 % of the mass |

To compare with 1.1.0, or with a program that keeps its numbers, pass its J2 or μ: the functions take them as arguments.

**Formulas** that lost digits, stopped early or missed their own documented accuracy:

- **The Moon** (A11, A12): `falak_lunar_position` has two more terms of the distance and two corrected coefficients. The distance moves by up to
  816 km, and is at most 945 km off, as 1.1.0 said it would be.
- **The obliquity and the equation of the equinoxes** (A10, A23): `falak_true_obliquity` and `falak_equation_of_equinoxes` use all 106 terms of the
  nutation, which moves them by up to 0.08″. `falak_mean_obliquity` has all six of its terms: 0.01″ at ten centuries.
- **Lambert's problem of many revolutions** (A26): 1.1.0 misses the target by 12 mm at 1,000 turns and by 1.2 m at 10,000, and refuses from 10⁶. 2.0.0 misses
  by 0.03 and 0.3 mm, and solves for every count that a `u32` holds.
- **Places near a pole, a node or an apsis** (A13 to A17, A30): `falak_ecef_to_geodetic` was up to 4.5 m off beside a pole, `falak_state_to_elements` up to 0.9 m at
  the geostationary height, and places on an ellipse of e near 1 by metres.
- **Small burns, small changes** (A20 to A22, A29): the propellant for a burn of millimetres a second, or a transfer between radii metres apart,
  keeps its digits.
- **Lambert's problem round small bodies** (A34): 1.1.0 refuses a fast pass, such as one of Bennu at 5 km/s. 2.0.1 solves it.
- **An eclipse by a body behind the Sun** (A33) is none.
- **Kepler's equation** (A27, A28): 1.1.0 gave `ConvergenceError` for some anomalies below 10⁻⁵⁶. 2.0.0 solves them.

**1.1.0's Hohmann example had a mistake of its own.** It gave `propellant_mass_fraction` the exhaust speed where the function takes the specific
impulse in seconds, and printed 12.5 %. The transfer takes 73.0 % of the initial mass, as the Cyrius example prints. If you copied it, look at
your own call.

## Speed

Correct rounding costs time. The [benchmarks](../benchmarks-rust-v-cyrius.md) set all 42 beside 1.1.0's: those that can be compared take 2 to 13.5
times as long. Integration is among the nearest: a step of Cowell's method takes 4 times as long, and the Barnes–Hut tree 2.5 times, because neither
calls a transcendental function of its own.
