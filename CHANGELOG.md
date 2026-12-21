# Changelog

## [2.1.1] - 2026-12-21

One repair, of a fault that every Cyrius release up to 2.1.0 has. The Rust crate does not.

### Security

- **owned** — a heap overflow. A `FalakBuf` that had held a text, and was then given to a function that fills it with accelerations, was written past the end of its block. Its capacity counted elements and not bytes, so a block with room for 32 bytes
  of text was taken to have room for 32 vectors of 24 bytes each. `falak_integrator_to_json` and then `falak_nbody_compute_accelerations`, with one buffer and two bodies, writes 48 bytes into 32; a longer text and more bodies write more. A
  buffer that then had to grow was also read past its end. The capacity is in bytes now.
  - **What reaches it**: any `falak_*_to_json`, or `falak_error_display`, and then, with the same buffer, `falak_nbody_compute_accelerations`, its `_into`, or either `_barnes_hut` form. Setting the buffer's `len` to 0 between the two does not help; `falak_buf_drop` does.
    A buffer that is used for one kind of thing alone was never at fault, and neither were the records that own memory.
  - **Until you have 2.1.1**, give each kind of thing its own new buffer.

### Changed

- **owned** — `cap`, the third word of a `FalakBuf`, is the bytes of its block. A program may read `ptr` and `len`, which are as they were.

### Added

- `tests/buffers.tcyr`: one buffer through all 43 public functions that fill one, the bridges' too, each after every other.

## [2.1.0] - 2026-12-20

Two bridges, each a bundle of its own that a program takes only if it wants it. The core, `dist/falak.cyr`, is 2.0.1's but for its version line.

### Added

- **The stellar bridge**, `dist/falak-stellar.cyr`, to tara 2.1.1 ([ADR 013](docs/adr/013-stellar-bridge.md), [guide](docs/guides/bridges.md)): a planet about a real star. The habitable zone's limits, the light a planet gets and its temperature by that, its
  transits from the contacts on the true orbit, the speed at which it moves its star, its orbit once the star has lost mass, and the age at which the ageing star reaches it. It is a bundle of its own, and the core keeps no dependency.
- **The physics bridge**, `dist/falak-physics.cyr`, to impetus 2.0.0's 3D bundle ([ADR 014](docs/adr/014-physics-bridge.md), [guide](docs/guides/bridges.md#physics)): a world of rigid bodies whose origin falls freely about a planet, so that craft can meet,
  dock and tumble in orbit. It gives each body the difference of gravity between its place and the origin, with the planet's bulge if wanted, and the torque of that on a long body; it takes states about the planet in and out, and gives the orbit's own directions.
- Two examples: `docs/examples/planets.cyr`, for the Earth, Jupiter, HD 209458 b and TRAPPIST-1 e, and `docs/examples/rendezvous.cyr`, a craft that drifts to a station.

### Removed

- **`rust-old/`**, the Rust crate 1.1.0 that falak was ported from. It is at the tag `1.1.0`. What the tooling needs of it is recorded in `scripts/oracle/spec_facts.txt`, and the parser that read it is gone too. The library is the same.

## [2.0.1] - 2026-12-20

The audit of 2.0.0 and its repairs: what was looked at, and how, is in the [audit's record](docs/audit/2026-12-19-audit.md). No fault in memory, no leak and no hang was found.

### Fixed

In 2.0.0 and not in 1.1.0:

- **transfer** — `falak_phasing` gave a NaN for the Δv, with success, at the largest phase angle it takes, 2πn(1 − 2^(−3/2)).
- **kepler** — `falak_solve_kepler_elliptic` gave 2π, where it promises less, for a mean anomaly a rounding below 0. It gives 0.
- **kepler** — `falak_elements_to_state` refused some orbits that `falak_orbital_elements_new` takes, within a few last places of an asymptote.
- **kepler** — `falak_state_to_elements` gave a node, a periapsis or an anomaly of −0.0, which is 0 in every comparison and not in JSON.
- **propagate** — a callback that changed the caller's own elements changed the orbit that Encke's methods were following. They keep a copy.
- **nbody** — `falak_body_new` with its two vectors inside the body it makes.
- **json** — a refused document whose reason had no memory could leave " at byte 1" for a message. It is empty.

In 1.1.0 too ([ADR 007](docs/adr/007-port-api-divergences.md), A31 to A34):

- **lambert** — fast transfers the short way round a small body are solved. They were refused from some 30,000 times the circular speed on, 5 km/s past Bennu among them.
- **ephemeris** — `falak_eclipse_conical` no longer reports an eclipse by a body that is behind the Sun.
- **frame** — `falak_ecef_to_geodetic` is right within 800 km of the Earth's centre, where it was up to 619 m off.
- **kepler** — `falak_solve_kepler_hyperbolic` gives up for an e past 9·10³⁰⁷, where it gave its first guess for the answer.
- Comments that promised more than the function does: how far a day of mean elements drifts, the width of the critical bands, the drag on a retrograde orbit, where a NaN goes in a plan, how far Lambert's solver reaches.

### Changed

- **A success is finite numbers.** 22 functions that can fail gave an infinity or a NaN with success when finite arguments were past what an f64 can follow. They give `FALAK_ERR_MATH` (ADR 007 row 24).
- **soorat** — an orbit path from elements that are none, and a transfer whose far end or velocity there is a NaN, are refused (row 25).
- **logging** — the spans are for one thread at a time, and `src/logging.cyr` says so. Without `-D FALAK_LOGGING` falak keeps no state, and any number of threads may call it.

### Performance

- The check that every validated call makes of its arguments is cheaper: `falak_orbital_elements_new` takes 34 ns in place of 58, `falak_propagate_kepler` 247 in place of 294, `falak_state_to_elements` 453 in place of 523.
- Checking that a result is finite costs `falak_hohmann` 19 ns, `falak_bi_elliptic` 27 ns and `falak_plane_change` 8 ns ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).

### Added

- The gate runs the suites with the spans compiled in, and calls every function that fills a record again with that record laid over its arguments.
- `scripts/oracle/sweep.py`, for audits: the golden corpus from other seeds, and every numeric function on extreme and random arguments.

## [2.0.0] - 2026-12-19

The port of the Rust crate 1.1.0 to Cyrius ([port plan](docs/development/falak-port-plan.md)): every public item, test, benchmark and example, correct by two accuracy gates, and the same to the bit on x86_64, aarch64 and Windows.

### Breaking

- **falak is a Cyrius library.** The Rust crate ends at 1.1.0, on crates.io. Names, results, errors and perturbations are written another way, and 30 corrections move values: the [migration guide](docs/guides/migration-2.0.md) takes them one by one, and [ADR 007](docs/adr/007-port-api-divergences.md) has both values of each.

### Added

- **M0 part 1, the scaffold** (`cyrius port`, toolchain 6.7.21): `cyrius.cyml` and its lock, the vendored stdlib leaves in `lib/`, the scaffold binary and its test, bench and fuzz stubs, and Cyrius CI and release workflows.
- **M0 part 2, the oracle core** (`scripts/oracle/`, Python and MPFR): 1.1.0's recorded facts, the generator of the golden corpus, the literal checker, and the verifier of the correctly rounded functions (7,249,229 arguments on each of three targets, all correctly rounded).
- **M0 part 3, the constants audit** (`scripts/oracle/published.py`, `constants.py`, `erfa_ref.py`; probes P3 and P8): every constant, table and polynomial of 1.1.0 against its published source, and every accuracy its documentation states against JPL's DE441 and ERFA 2.0.1. Twelve corrections are accepted ([ADR 007](docs/adr/007-port-api-divergences.md), A1–A12).
- **M0 part 4, the truth gate** (`scripts/oracle/model/`, `truth/`, `truth_check.py`; probes P4, P5 and P6): every numeric function of 1.1.0 in binary64 with correctly rounded primitives, against its exact value at 256 bits. Fourteen more corrections are accepted ([ADR 007](docs/adr/007-port-api-divergences.md), A13–A26), 1.x's JSON reads back and writes the same bytes on three targets, and 1.1.0's documented trajectory errors come out again.
- **M0 part 5, the gate** (`scripts/gates.sh`): one command for the lock, the generated files, the truth gate, the suites on three targets, the probes, hygiene, benches, fuzzing and the audit, and CI runs the same one. With it the ledgers: every test, bench and example of 1.1.0 ([rust-test-ledger.md](docs/development/rust-test-ledger.md)), every public item and its Cyrius name (`scripts/surface_parity.py --list`), and every upstream request.
- **M1 part 1, the first modules and the bundle** `dist/falak.cyr`:
  - **constants** — 1.1.0's 18 public constants and its private ones, generated. Twelve of them differ from 1.1.0's ([ADR 007](docs/adr/007-port-api-divergences.md), A1–A9).
  - **mathx** — every transcendental falak calls, correctly rounded (7,450,473 arguments on each of three targets), and Rust's float rules.
  - **vec3** — the records `FalakVec3` and `FalakSynodicState`, for 1.1.0's `[f64; 3]` and `SynodicState`.
  - The golden replay `tests/parity.tcyr`: 14,129 rows, bit for bit on three targets.
- **M1 part 2, the errors and the parts that own memory or read JSON**:
  - **error** — the `FALAK_ERR_*` codes, `FalakError` with 1.1.0's text byte for byte, and `falak_require_finite`, `falak_require_all_finite`, `falak_require_finite_vec3` and `falak_ensure_finite`.
  - **owned** — `FalakBuf`, an owned growable array. A refused allocation is a code, where Rust aborts.
  - **json** — the parts of the 32 codecs, byte-compatible with 1.x in both directions ([ADR 010](docs/adr/010-json-byte-compatible-with-1x.md)).
- **M1 part 3, logging** under `-D FALAK_LOGGING`: `falak_log_init` and `falak_log_init_with_level`, which read `FALAK_LOG`, and the spans and the event that the modules will trace. One level holds for the whole library ([ADR 007](docs/adr/007-port-api-divergences.md), rows 21 to 23).
- **M2 part 1, the elements and Kepler's equation**:
  - **orbit** — `FalakOrbitalElements`: validation, periapsis, apoapsis, semi-latus rectum, the kinds of orbit, equality and JSON.
  - **kepler** — period, mean motion, vis-viva, both solvers of Kepler's equation, the six anomaly conversions and the radius. The solvers now come to rest at mean anomalies of any size ([ADR 007](docs/adr/007-port-api-divergences.md), A27 and A28).
- **M2 part 2, state vectors** — `FalakStateVector`, `falak_elements_to_state` and `falak_state_to_elements`. Inclination, node, periapsis and anomaly keep their digits near 0 and π, where 1.1.0 was up to 2.1e-8 rad off ([ADR 007](docs/adr/007-port-api-divergences.md), A13).
- **M3 part 1, the reference frames** — perifocal, ECI, ECEF, geodetic and rotating frames, IAU 2006 precession and obliquity, and IAU 1980 nutation by 9 or 106 terms, its coefficients generated from their sources. A geodetic altitude is right beside the poles, where 1.1.0 was up to 4.5 m off ([ADR 007](docs/adr/007-port-api-divergences.md), A14), and the true obliquity uses the whole series (A23).
- **M3 part 2, the ephemeris** — Julian, modified Julian, Unix and calendar dates, sidereal time, the simplified planets and Moon, rise, transit and set, and the cylindrical and conical eclipse models, their coefficients generated from their sources. The Moon's distance meets its documented 1000 km, which 1.1.0 missed by up to 592 km ([ADR 007](docs/adr/007-port-api-divergences.md), A11 and A12), the sidereal day and the standard refraction have their sources' values (A1, A2), and a partial eclipse keeps its digits (A24). `falak_planetary_position` returns a code, since a number can be no planet.
- **M4 part 1, forces and closed forms**:
  - **perturbation** — J2 and J3, the secular rates of J2, drag and the velocity in a turning atmosphere, radiation pressure, and a third body. J2, J3, the Sun's GM and the radiation pressure have their sources' values ([ADR 007](docs/adr/007-port-api-divergences.md), A4–A7; the pressure is 0.44 % lower than 1.1.0's), and the pull of a distant third body keeps the digits that 1.1.0 subtracts away (A19).
  - **cr3bp** — the five Lagrange points, the Jacobi constant, the pseudo-potential and the equations of motion.
  - **bridge** — 1.1.0's thirteen conversions for the other AGNOS science libraries, with the IAU's and CODATA's constants (A8, A9).
- **M4 part 2, maneuvers** — burns, and plans that own and sort them, the rocket equation, escape and capture, Oberth's factor, low-thrust spirals and Edelbaum's approximation. A plan's memory is given back with `falak_maneuver_plan_drop`, and adding a burn returns a code. A tiny Δv keeps its digits in the rocket equation, as does a small change of orbit in Edelbaum's formula ([ADR 007](docs/adr/007-port-api-divergences.md), A20 and A21) and in the spiral (A29).
- **M5 part 1, transfers between circular orbits** — Hohmann's, the bi-elliptic, plane changes, phasing, and the combined maneuvers with the best split of the turn. Each burn keeps its digits for orbits a metre apart and for radii seven orders of magnitude apart, where 1.1.0 subtracts them away, and the savings are found without subtracting two totals ([ADR 007](docs/adr/007-port-api-divergences.md), A22). A transfer inwards is now the same as the one outwards to the bit.
- **M5 part 2, Lambert's problem** — `falak_lambert`, `falak_lambert_multi_rev` and `falak_lambert_min_time_of_flight`. A transfer near half a turn, near a whole one or far faster than usual keeps its digits ([ADR 007](docs/adr/007-port-api-divergences.md), A25), and one with whole turns is solved by the angle within the last of them (A26): any number that a `u32` counts, where 1.1.0 refuses about half the requests at 10⁵ turns and all from 10⁶.
- **M6 part 1, N-body systems** — `FalakBody` and `FalakSystem`, which owns its bodies; the energies, the centre of mass and the pull of every body on every other; `falak_nbody_step_leapfrog`, `falak_nbody_step_rk4`, `falak_nbody_step_adaptive` and `falak_nbody_step_adaptive_with`, and `falak_nbody_evolve`. Every result is 1.1.0's to the bit, but for the next step that an adaptive one suggests, whose fifth root is correctly rounded. The functions that allocate return a code, and one that runs out of memory leaves the system as it was ([ADR 007](docs/adr/007-port-api-divergences.md), rows 7 and 8).
- **M6 part 2, the Barnes–Hut tree** — `falak_nbody_compute_accelerations_barnes_hut` and `falak_nbody_compute_accelerations_barnes_hut_with`, with both opening criteria. Every result is 1.1.0's to the bit. The tree is one array of cells laid out in the order they are visited, in place of a heap block a cell, so walking it is a loop; 200 bodies take 470 µs, 2.5 times Rust's ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).
- **M7 part 1, propagation** — `falak_propagate_kepler`, `falak_propagate_kepler_to_state`, `falak_propagate_cowell`, `falak_propagate_two_body`, `falak_propagate_encke` and `falak_propagate_encke_rectified`. A perturbation is a function, a closure or a function with a context, called as `cb(ctx, call)` on a `FalakPerturbCall` ([ADR 011](docs/adr/011-perturbation-callbacks.md)). An orbit near its periapsis and a state far out on a long ellipse keep their digits ([ADR 007](docs/adr/007-port-api-divergences.md), A16 and A17).
- **M7 part 2, mean elements** — `FalakMeanElements`, `falak_propagate_osculating_to_mean`, `falak_propagate_osculating_to_mean_brouwer`, `falak_propagate_mean_elements` and `falak_propagate_mean_to_osculating`: the first-order map of Brouwer and Lyddane both ways, and the drift under J2. An orbit just before the periapsis of a long ellipse keeps its digits, and so does ω when Ω or ω is given many turns out ([ADR 007](docs/adr/007-port-api-divergences.md), A30).
- **M8, the soorat structs** — `FalakOrbitPath`, `FalakPlanetaryPositions` with `FalakCelestialBody`, `FalakTransferTrajectory` and `FalakGroundTrack`, each with its JSON, and `falak_orbit_path_from_elements`, `falak_orbit_path_from_elements_eci`, `falak_transfer_trajectory_from_lambert` and `falak_ground_track_from_elements`. They are in the one bundle, with no feature to turn on. A ground track far out on a long ellipse keeps its digits ([ADR 007](docs/adr/007-port-api-divergences.md), A17). With them every public item of 1.1.0 has its counterpart.
- **M9, the release** — 1.1.0's five examples in `docs/examples/`, whose output the gates compare with the accurate model's on three targets; its five integration tests and nine documentation tests, with which all 403 tests, 42 benches and 5 examples have a counterpart; the [migration guide](docs/guides/migration-2.0.md); and `scripts/doc_code.py`, which builds and runs every piece of Cyrius in the README and the guides.
- **crmath_ext** — correctly rounded `sinh`, `cosh`, `asinh` and `atanh`, which ganita does not have yet ([ADR 009](docs/adr/009-correct-rounding-and-rust-float-semantics.md)).
- **numtext** — Rust's `{}` text of an f64 in 1.1.0's messages. The stdlib's new `float_text` has the other two forms they use, `{:.N}` and `{:.Ne}`.
- ADRs 006–011: the port and its decisions, the divergence register, the two accuracy gates, correct rounding, JSON compatibility, and the perturbation callback's shape.
- `docs/benchmarks-rust-v-cyrius.md`, holding 1.1.0's recorded 42 benchmarks as the Rust column. Five of them are calls the compiler folded away, and are marked so.

### Fixed

- **examples** — `hohmann_transfer` gave `propellant_mass_fraction` the exhaust speed (m/s) where it takes the specific impulse (s), and printed 12.5 % of the initial mass. The transfer takes 73.0 %.
- **release workflow** — a release publishes the source tarball, the bundle with its dependency sidecar, and their checksums, in place of the scaffold binary. A tag with no section in this file is refused.

### Changed

- The toolchain pin is **cyrius 6.7.24** (6.7.21 through M0, 6.7.22 to M4 part 1, 6.7.23 to M8), with the stdlib in `lib/` vendored again. Every result keeps its bits, and the benches take 6 to 44 % less time ([docs/benchmarks-rust-v-cyrius.md](docs/benchmarks-rust-v-cyrius.md)). The stdlib leaf `float_text` joins, and falak's own two float printers are gone.
- The Rust 1.1.0 crate moved to `rust-old/`, unchanged. It is the port's functional spec, read as text and never built.
- ADRs 001–005 moved from `docs/architecture/adr/` to `docs/adr/`.
- `CLAUDE.md`, `CONTRIBUTING.md`, the README, the roadmap and the architecture overview describe the port. The overview no longer lists `warn!` and `error!` events, which 1.1.0 does not have.

## [1.1.0] - 2026-12-14

Implements the follow-ups deferred from the 1.0.1 audit because they needed new API. Additive release: every pre-existing function returns bit-identical results (pinned by golden-value tests) except `planetary_position`, which moves to better elements (see **Changed**). Each feature is validated against an independent reference: published examples, the SOFA/ERFA unit tests, brute-force scans, or long numerical integrations.

### Added
- **transfer** — Multi-revolution Lambert: `lambert_multi_rev(r1, r2, tof, mu, prograde, revolutions) -> LambertMultiRev` returns both N-revolution solutions (`short_period` / `long_period`, by transfer-orbit semi-major axis). `lambert_min_time_of_flight` gives the minimum time of flight t_min(N); below it the solver returns `InvalidParameter` stating t_min. The universal-variable solver finds the minimum of TOF(z) on (4π²N², 4π²(N+1)²) by safeguarded Newton on dT/dz (analytic second derivative), then solves each branch with the bracketed Newton shared with `lambert`.
  - Validated against G. J. Der, "The Superior Lambert Algorithm" (AMOS 2011), Example 1: 15 of 16 published velocity components agree to < 5e-6 m/s. The 16th differs by 5e-4 m/s, and Kepler-propagating Der's own v₁ reproduces our value.
  - t_min agrees with an independent p-iteration scan to 2e-15 relative.
  - Every solution reaches r₂ (Kepler arrival miss ≤ 3e-11 relative) after N complete revolutions.
- **transfer** — `combined_maneuver_optimal`: splits Δi between the two burns to minimise the total. The cost is not convex in general (two local minima for near-equal radii or large Δi), so the solver uses one bracketed Newton solve when the split is provably convex and otherwise a derivative scan plus refinement. LEO 6671 km → GEO, 28.5°: 2.198° at perigee, 4233.83 m/s, against 4258.44 m/s with everything at apogee. It agrees with brute force on 99 cases and is never worse than `combined_maneuver`.
- **transfer** — `CombinedManeuver` gains per-burn fields `delta_v1`, `delta_v2`, `inclination_change_1`, `inclination_change_2` (in burn order; `delta_v = delta_v1 + delta_v2`). They are `#[serde(default)]`, so 1.0.x JSON still deserializes (with these fields 0).
- **propagate** — `osculating_to_mean_brouwer` and `mean_to_osculating`: the full first-order Brouwer–Lyddane J2 map, with long-period terms (Schaub & Junkins App. F; transcription cross-checked against a port of Basilisk's `clMeanOscMap`). Together with `propagate_mean_elements` they give analytic J2 propagation.
  - Over a full 104-day apsidal cycle (8000 km, e = 0.1, i = 45°, RK4 J2 truth), the orbit-averaged Brouwer elements vary 50–190× less than the short-period-only `osculating_to_mean` ones. The removed long-period amplitude matches first-order theory to 2%.
  - Analytic propagation stays within 0.5 km of Cowell over one day in LEO, against 100–490 km for two-body.
  - Inside a band around the critical inclination, |1 − 5cos²i| < 10√γ₂′ (≈ 60.5°–66.6° at 7000 km, narrower higher up), the terms are singular and the functions return `InvalidParameter`.
- **propagate** — `encke_rectified`: Encke with re-osculation whenever |δr|/|ρ| exceeds `max_deviation`. The new reference is propagated by f and g from the actual state, which avoids the element-conversion singularities. On a 3-day 400 km LEO arc with J2 and drag at dt = 60 s, the error vs a 2 s Cowell truth is 30.3 km for `encke`, against 160 m / 51 m / 7.4 m at `max_deviation` 1e-2 / 1e-3 / 1e-4. With no rectification triggered it is bit-identical to `encke`. If re-osculation finds a non-elliptic orbit it returns `MathError`.
- **nbody** — `AdaptiveOptions` and `step_adaptive_with`: mixed absolute + relative position tolerance (|x₂ − x₁| ≤ abs_tol + rel_tol·|x|) and optional local Richardson extrapolation (x₂ + (x₂ − x₁)/15), which makes accepted steps 5th order.
  - Measured global error ratio per halving of h: 16.2–16.8 plain, 30.7–31.7 extrapolated.
  - At 1 AU, `abs_tol = 1e-9 m` collapses to the step floor. `rel_tol = 1e-12` takes 20 s steps or more, and mixed with extrapolation it holds 4.6e-4 m over 30 days in 154 steps.
  - `step_adaptive(s, dt, tol)` is now exactly `step_adaptive_with(s, dt, &AdaptiveOptions::new(tol, 0.0))`.
- **nbody** — `OpeningCriterion { Geometric, Barnes }` and `compute_accelerations_barnes_hut_with`. Barnes (1994) accepts a cell only if d > s/θ + δ (δ = offset of the μ-weighted centre from the cell centre), which removes the lopsided-cell failure: in a constructed case, 60% error with `Geometric` becomes exact.
  - On random 300-body clusters it lowers RMS error by 20–65% at θ = 0.5–1, and p99 is lower in every case measured. The single worst body is usually, but not always, better.
  - It costs 15–40% more time on 1000–5000 bodies.
  - `Geometric` is bit-identical to `compute_accelerations_barnes_hut`, which now delegates to it.
- **perturbation** — `atmosphere_relative_velocity(position, velocity, rotation_rate)`: v − ω × r for `drag_acceleration`. At 400 km equatorial, using inertial velocity would overestimate drag by 14%.
- **frame** — `nutation_iau1980`: the complete 106-term IAU 1980 series (coefficients as in SOFA/ERFA `nut80`). It matches ERFA's own `t_nut80` unit test to 1e-13 rad and Meeus Example 22.a to 0.002″. A test also bounds the 9-term `nutation` within its documented 0.2″ / 0.1″ of the full series over 1950–2050.
- Benchmarks for every new API (see Performance).

### Changed
- **ephemeris** — `planetary_position` now uses JPL's Table 1 elements (Standish, "Keplerian Elements for Approximate Positions of the Major Planets": all six elements with rates, J2000 ecliptic, fitted to 1800–2050) and the full 3-D orbit orientation.
  - `latitude` is now the true heliocentric latitude; it was always 0, which is up to 7.0° wrong for Mercury and 3.4° for Venus.
  - Longitudes change by up to 0.22° (Mercury), 0.14° (Jupiter) and 0.53° (Saturn) over 1950–2050, distances by up to 0.039 AU (Saturn).
  - JPL's nominal accuracy is 15″–600″ in longitude. Meeus Example 32.a (Venus, VSOP87) is matched to 21″ in longitude, 1″ in latitude and 1100 km in distance.
  - `Planet::Earth` is documented as the Earth–Moon barycentre.
- CI: macOS jobs (tests and the release build) pinned to `macos-15` (arm64). `macos-latest` is migrating to macOS 26 and its jobs sat unassigned long enough to block the 1.0.1 release's CI gate.
- Tests: the regression tests pinning `osculating_to_mean` and `encke` to their 1.0.1 output (renamed `osculating_to_mean_matches_1_0`, `encke_matches_1_0`) now compare to 1e-12 / 1e-11 relative instead of exact bits. Both paths go through `sin`/`cos`/`atan2`, whose last bit varies between libm builds and CPUs: on a GitHub `ubuntu-latest` runner the mean eccentricity came out one ulp from the recorded value and failed CI. The nbody golden-value tests stay bit-exact because they use only IEEE-exact operations (`+ − × ÷ sqrt`).
- Version 1.1.0. The roadmap's planned "Precision & Interoperability" milestone becomes v1.2.0 and "Mission Design & Operations" becomes v1.3.0. SECURITY.md lists 1.1.x.
- Docs: module and `MeanElements` / `propagate_mean_elements` / `encke` docs cross-reference the Brouwer and rectified variants. `drag_acceleration` points to `atmosphere_relative_velocity`, which the integration test now uses.

### Performance
Criterion, 100 samples, same machine as 1.0.1 (run marked `71a7a77-dirty` in `bench-history.csv`).
- Existing benchmarks: unchanged within noise (−4% … +3%), except osculating_to_mean 218.5 → 197.7 ns (−9.5%, shared Brouwer–Lyddane refactor) and lambert(300d;heliocentric) 421.8 → 399.7 ns (−5.2%).
- New: lambert_multi_rev(N=1;100deg) 1.12 µs; combined_maneuver_optimal(LEO->GEO;28.5deg) 383 ns; osculating_to_mean_brouwer 226 ns; mean_to_osculating 413 ns; propagate::encke_rectified(1d;dt=60;J2;1e-3) 403 µs (plain `encke` took ≈ 0.72 ms on the same arc in a separate release-build timing; re-osculated references are propagated by f and g); nutation_iau1980(106_terms) 1.46 µs (9-term `nutation` 147 ns); planetary_position(Mars) 157 ns; nbody_step_adaptive_with(2;extrapolated) 548 ns; barnes_hut_with(200;theta=0.5;Barnes) 209.9 µs (+12% vs Geometric's 186.7 µs).

## [1.0.1] - 2026-12-14

P(-1) scaffold-hardening release: toolchain and dependency refresh, and a full
correctness sweep. Four independent module reviews reproduced every finding
(Python transcriptions checked against textbook examples, ERFA/SOFA source,
brute-force root finding or numerical integration) before it was fixed, and
every fix has a regression test pinned to an independent value. No public item
was removed or changed in signature, but many results change because they were
wrong — read **Behaviour changes** and **Fixed** before upgrading.

### Behaviour changes callers will notice
- **frame** — `precess_j2000_to_date` and `precess_date_to_j2000` were swapped in effect (each applied the other's rotation); positions move by ~0.7° for a 62-year span.
- **ephemeris** — `rise_transit_set` times for fixed RA/Dec are up to ~4 min earlier (now correct). For the Sun and other moving bodies, refine once with the RA/Dec at the returned time (documented; the `celestial_events` example does this).
- **ephemeris** — `calendar_to_jd` uses the Julian calendar before 1582-10-15, matching `jd_to_calendar` (Meeus ch. 7); pre-reform JDs change by up to 10 days.
- **propagate** — `encke`, `osculating_to_mean` and the mean-anomaly rate of `propagate_mean_elements` give different (correct) results; `kepler` returns ν in [0, 2π) (was (−π, π]); `cowell`, `two_body` and `encke` propagate backward for negative `total_time` (they used to return the initial or an unperturbed state).
- **transfer** — `combined_maneuver` now models a Hohmann transfer with the plane change merged into the apoapsis burn (its 1.0.0 Δv was not physically achievable), so all its fields change; see Fixed. `lambert` succeeds for many inputs that used to fail and returns the single-revolution solution where it used to converge on a multi-revolution one.
- **orbit** — `is_parabolic` is `e == 1.0` exactly, matching `OrbitalElements::new` (was |e − 1| < 1e-10); `OrbitalElements` deserialization validates through `new`.
- **nbody** — `System::new` rejects negative softening (it was squared silently) and non-finite masses, positions, velocities and μ; `System` deserialization validates the same way.
- **NaN/∞ inputs** to fallible functions return `FalakError::NonFinite` instead of `Ok(NaN)` (see Changed).

### Added
- **kepler** — `StateVector::new(position, velocity)`. `StateVector` is `#[non_exhaustive]`, so downstream crates could not construct one to call `state_to_elements`, `cowell` or `two_body`.
- **propagate** — `MeanElements::new`, for the same reason (needed to call `propagate_mean_elements` with your own mean elements).
- README code blocks are compiled and run as doctests (`#[cfg(doctest)]` include in `lib.rs`).
- Regression tests for every fix below, each checked against an independent value (Meeus worked examples, analytic solutions, direct summation, RK4 integration, bisection references). Tests: 259 → 349 (337 unit + 5 integration + 7 doc, all features).
- Benchmarks for the reworked paths: `solve_kepler_elliptic(e=0.999;M=0.03)`, `solve_kepler_hyperbolic(e=2;M=100)`, `lambert(300d;heliocentric)`, `precess_j2000_to_date`, `nutation`, `rise_transit_set`, `osculating_to_mean`, `propagate::encke(600s;dt=10;J2)`, `barnes_hut(200;theta=0.5)`. See Performance for the 1.0.0 comparison where 1.0.0 produced a result.

### Changed
- **MSRV raised to 1.100** (edition 2024 remains the latest edition). The toolchain is stable 1.100.1; CI's MSRV job runs on 1.100.
- Dependencies set to their latest releases: serde 1.0.230, thiserror 2.0.21, tracing 0.1.44, tracing-subscriber 0.3.23. Dev-dependencies: criterion 0.8.2, serde_json 1.0.157.
- Removed the unused `hisab` dependency and the never-imported optional `impetus` dependency (cargo 1.100 flags it as unused). The `physics` feature remains as a reserved no-op, so existing feature lists still build. See ADR-002.
- Removed the redundant `package.homepage`, which cargo 1.100 lints because it equals `repository`.
- **NaN/∞ validation.** The `error::require_finite` helpers existed but nothing called them, and `x <= 0.0`-style checks let NaN (often +∞ too) through, so many fallible functions returned `Ok(NaN)` or hung. Every fallible public entry point now returns `FalakError::NonFinite` for non-finite input. Infallible functions are documented as propagating NaN.
- **orbit** — `OrbitalElements::new` also rejects open-orbit true anomalies on or beyond the asymptotes (1 + e cos ν ≤ 0). `periapsis` and `semi_latus_rectum` use the same parabolic test as `new`.
- **kepler** — `vis_viva` rejects a zero semi-major axis and radii the orbit cannot reach (r > 2a), which returned `Ok(NaN)`.
- **transfer** — `plane_change` and `combined_maneuver` require Δi ∈ [0, π] (Δi = 3π gave a negative Δv). `phasing` rejects phase angles whose phasing orbit would pass through the central body or have a non-positive period (valid range φ < 2πn(1 − 2^(−3/2)) ≈ n × 232.7°). `lambert` returns `InvalidParameter` for 0° as well as 180° transfers and `MathError` (not `Ok` with zero velocities) for a degenerate Lagrange coefficient. The `lambert` docs now say the solver is single-revolution and that `prograde` selects the direction of motion (sign of h_z, Curtis convention), not short/long way.
- **maneuver** — `edelbaum_delta_v` rejects Δi > 2 rad (114.6°), where the formula is invalid. `ManeuverPlan::add_burn` orders with `f64::total_cmp` and keeps insertion order for equal times.
- **perturbation** — `j2_secular_rates` requires e ∈ [0, 1). `drag_acceleration` documents that the velocity must be relative to the co-rotating atmosphere (v − ω × r); passing the inertial velocity overestimates LEO drag by up to ~14%. The integration test now does this.
- **integration::soorat** — `OrbitPath::from_elements[_eci]` reject open orbits up front (they failed with misleading errors before).
- **bridge** — `orbital_distance_extremes_au` returns `(|a|(e − 1), ∞)` for e ≥ 1 and `(NaN, NaN)` for e < 0 (was a negative perihelion and a finite aphelion).
- **nbody** — `step_adaptive` is documented as RK4 step doubling (it was called RK45 / Richardson extrapolation, which it never applied); tolerance is an absolute position error with a 1e-6 s step floor.
- Docs: units, domains and `# Errors` sections across all modules; `planetary_position` (Keplerian mean elements, J2000, latitude 0) and `lunar_position` (equinox of date) frames; `eci_to_ecef` needs of-date coordinates; `bi_elliptic` efficiency threshold; architecture overview validation section; README Quick Start rewritten — every example used API that does not exist (`kepler::MU_EARTH`, `hohmann::hohmann_transfer`, `lambert::solve`, `NBodySimulation`) — and hisab/impetus removed from the dependency stack.
- CI: actions updated to `checkout` v7, `codecov-action` v7, `upload-artifact` v7, `download-artifact` v8, `action-gh-release` v3; `Swatinem/rust-cache`; `llvm-tools-preview` for coverage; `fail-fast: false`; the feature matrix tests `soorat-compat` instead of the now-empty `physics`; the release workflow checks the tag against both `VERSION` and `Cargo.toml`.
- cargo-deny: config `version = 2`, `unused-allowed-license = "allow"`. SECURITY.md lists supported versions.
- `bench-history.sh` uses awk instead of `bc` (often missing; without it µs/ms results were stored unscaled) and maps commas in benchmark names to `;` so CSV rows stay well-formed. The `propagate::cowell(100s,dt=10)` benchmark is renamed `propagate::cowell(100s;dt=10)`.

### Fixed
- **frame** — Precession direction: `rotate_z`/`rotate_y` are active rotations (IERS R(−α)), so `precess_j2000_to_date` built ≈ Pᵀ. Now P = R₃(−z_A)·R₂(θ_A)·R₃(−ζ_A) with the full P03 polynomials (IERS 2010 eq. 5.40); Meeus Example 21.b matches to < 0.3″ (was 0.7° off).
- **frame** — Nutation: three of the nine terms carried other terms' amplitudes and the series mixed IAU 1980 and 2000 values. Now the nine largest IAU 1980 terms with their T-rates and ERFA `nut80` fundamental arguments; Meeus Example 22.a matches to < 0.05″ (was 0.11″ off). Accuracy is now ~0.2″ (doc said 0.5″).
- **ephemeris** — `rise_transit_set` treated one sidereal turn as one solar day (missing the 1.00273791 factor). At the pole it compared the constant altitude with 0 instead of the requested horizon. It never returned the documented `EphemerisError`; the docs now describe the `None` cases.
- **ephemeris** — `eclipse_conical` used the Sun's distance from the body centre, not the satellite, for its angular radius (L2: 0.836 → 0.853 shadow fraction), and returned `Penumbra` with a NaN fraction for points inside the body radius.
- **ephemeris** — Planetary perihelion-longitude rates: Earth's was 0.032 °/cy instead of 0.3225557 (typo), Venus's and Saturn's did not match Meeus Table 31.B either; all six now use Table 31.B (effect ≤ 0.07° over ±50 yr).
- **kepler** — `solve_kepler_elliptic` diverged (ConvergenceError) for e ≳ 0.998 with M near 0, e.g. M = 0.0318, e = 0.999. The starter was not Danby's. Now Danby's starter with a bracketed Newton/bisection on M ∈ [0, π] and a residual evaluated without cancellation; 300k random cases with e up to 1 − 1e-14 converge.
- **kepler** — `solve_kepler_hyperbolic` used an absolute 1e-15 residual test that rounding cannot meet for |M| ≳ 2 (e.g. M = 100, e = 2 failed). Now the test is relative to the rounding of its own terms, with a well-conditioned residual for e → 1.
- **kepler** — Parabolic orbits: `elements_to_state` returned a zero position and NaN velocity, and `radius_at_true_anomaly` and `OrbitalElements::semi_latus_rectum` returned 0, because they computed p = a(1 − e²) instead of using the stored p.
- **kepler** — `state_to_elements`: equatorial eccentric orbits lost the longitude of periapsis (6100 km round-trip error) and retrograde circular equatorial orbits had the wrong sense; near-parabolic states returned `Err` or a ≈ 5e22 m with e = 1; rectilinear states produced NaN elements. Singular cases now follow Vallado's RV2COE conventions.
- **orbit** — `periapsis` treated |e − 1| < 1e-10 as parabolic, so near-parabolic orbits (which store a real semi-major axis) got a/2, negative for hyperbolas.
- **transfer** — `lambert` rewritten as a bracketed, safeguarded Newton solve of the single-revolution universal-variable equation (ADR-004 update). The 1.0.0 solver:
  - returned `ConvergenceError` whenever the time of flight was at least the circular period at the mean radius (initial guess exactly 4π², giving NaN) — including the README's own example at 280–400 days;
  - cycled forever on short-way hyperbolic transfers (its y < 0 recovery mirrored z; 47% of a random sample failed) and its bracketing loop was a no-op;
  - let Newton jump past 4π² on long-way transfers, failing or silently returning a 1.28-revolution solution as `Ok`;
  - took the transfer angle from `acos`, missing r₂ by 37.6 km at 180° − 1e-6 rad (now < 1 m);
  - could not meet its tolerance near z = 0 because of cancellation in the closed-form Stumpff functions.

  Validated against Curtis Ex. 5.2 and Vallado Ex. 7-5 and by propagating every solution to r₂.
- **transfer** — `combined_maneuver` used Δv = √(v₁² + v₂² − 2v₁v₂cos Δi) with the two circular speeds, a vector difference of velocities that never coexist (it could not reach r₂, and for Δi = 0 cost more than Hohmann). Now Δv₁ = Hohmann departure burn and Δv₂ = √(v_a² + v_c2² − 2v_a·v_c2·cos Δi) at the transfer apoapsis; the baseline is Hohmann plus a separate plane change at the transfer apoapsis. LEO 6671 km → GEO with 28.5°: 4258.4 m/s (2427.8 + 1830.7), saving 428.1 m/s.
- **transfer** — `phasing` returned `Ok((NaN, …))` or a negative time for phase angles whose phasing ellipse is impossible.
- **transfer** — `bi_elliptic` docs said bi-elliptic beats Hohmann above r₂/r₁ = 11.94; that holds only for some r_b up to 15.58, and for every r_b above it.
- **propagate** — `encke` multiplied Battin's f(q) by the reference position instead of the actual position: 90 km error after 6 h in LEO with J2 (now 2 cm vs Cowell). A failed reference propagation silently reused a stale state; it now returns the error.
- **propagate** — `propagate_mean_elements` divided the J2 secular Ṁ term by η = √(1 − e²) instead of multiplying (54% too large at e = 0.6).
- **propagate** — `osculating_to_mean` short-period terms were not Brouwer's (wrong a scaling, wrong i sign, wrong argument forms); it made a, i and ω worse than the osculating values and returned NaN for e = 0. Now the first-order Brouwer–Lyddane map (Schaub & Junkins App. F with the published F.11 erratum): J2 short-period oscillations in a, e, i, Ω and ω + M drop ~900× for an 8000 km orbit and ≥ 100× for Molniya and retrograde cases.
- **propagate** — `cowell`/`encke` time loops: `total_time = ∞` (or > 2^53 steps) hung, NaN `dt` took one giant step, and a rounding sliver step was added (e.g. 1000 s at dt 0.1).
- **nbody** — Barnes-Hut recursed until stack overflow (process abort) for two bodies at exactly the same position; coincident bodies now share a leaf and are summed directly, and the tree depth is capped at 64.
- **nbody** — Barnes-Hut folded a body's own mass into a cell's monopole when θ > 1/√3 (+37% force in a two-body case at θ = 1); cells containing the body are now always opened. Pseudo-particles are centred by μ, not mass.
- **nbody** — `step_adaptive` reported a step it had not taken after exhausting its halvings, panicked (`clamp`) for negative or NaN `dt`, accepted NaN states (NaN error estimate ignored by `f64::max`) and let the step collapse geometrically below round-off. Negative `dt` now integrates backward; `actual_dt == 0.0` always means nothing changed.
- **nbody** — `evolve` hung for `total_time = ∞` or `dt` below the resolution of `total_time`, and returned Ok without stepping for NaN.
- **maneuver** — `low_thrust_spiral` revolutions were transfer time / period at the mean radius (2.8× too few); now (v₁⁴ − v₂⁴)/(8πμa), which matches direct integration of a tangential-thrust spiral to < 2%.
- **bridge** — `precession_period_years` subtracted the apsidal and axial rates; climatic precession adds them (Earth: 20,950 yr as documented, was 33,471 yr).
- **integration::soorat** — `TransferTrajectory::from_lambert` assumed equatorial prograde circular orbits for the departure/arrival Δv (an inclined 51.6° transfer cost 9333 instead of 3346 m/s); the circular velocity is now taken in the transfer plane and sense. `GroundTrack` orbit numbers rounded down at orbit boundaries (15% of boundary points mislabelled).
- **cr3bp** — `lagrange_points(NaN)` returned `Ok(NaN)`; the L3 starter had the wrong sign (Newton still converged).
- **examples** — `celestial_events` uses the refined Sun rise/set.
- **tests** — `encke_vs_cowell_combined_perturbations` ran only 500 s (4 mm discrepancy, so it could not catch the Encke bug); it now runs 6 h with a 1 cm tolerance.

### Performance
Criterion, 100 samples, same machine; 1.0.0 baseline recorded in `bench-history.csv` (commit `225dd38`), 1.0.1 run marked `225dd38-dirty`.
- solve_kepler_elliptic(e=0.99): 175.6 ns → 115.0 ns (−35%, Danby starter + bracket)
- propagate::kepler(1_period): 63.7 ns → 56.4 ns (−11%)
- propagate::encke(600s;dt=10;J2): 42.9 µs → 26.0 µs (−39%, two reference Kepler solves per RK4 step instead of four)
- lambert(90°): 80.7 ns → 95.1 ns (+18%, bracketed solver with analytic derivative; cases that used to fail now take 0.1–0.5 µs)
- osculating_to_mean: 86.1 ns → 218.5 ns (+154%, full Brouwer–Lyddane short-period map replacing incorrect terms)
- nutation: 107.2 ns → 148.2 ns (+38%, IAU 1980 cubic fundamental arguments and T-rates)
- precess_j2000_to_date: 27.7 ns → 30.9 ns (+12%, full P03 polynomials)
- barnes_hut(200;theta=0.5): 177.9 µs → 186.8 µs (+5%, query-containment flag and bucket leaves)
- Input validation adds a few ns to small functions: OrbitalElements::new 4.1 → 5.9 ns, elements_to_state 39.1 → 48.8 ns, state_to_elements 47.3 → 53.5 ns, escape_delta_v 6.4 → 7.9 ns, calendar_to_jd 8.1 → 8.8 ns. A branch-free finite-check fast path was tried and measured no gain, so it was not kept.
- All other benchmarks within ±6% (noise).

## [1.0.0] - 2026-03-31

### Added
- **kepler** — Kepler's equation solver (Newton-Raphson with Danby starter for elliptic, log starter for hyperbolic), all anomaly conversions (M↔E↔ν elliptic, M↔H↔ν hyperbolic), orbital period, mean motion, vis-viva velocity, orbital radius, `StateVector` type, bidirectional state vector ↔ orbital elements conversion
- **orbit** — Hyperbolic (e > 1) and parabolic (e = 1) orbit support in `OrbitalElements`, orbit type queries (`is_elliptical`, `is_circular`, `is_parabolic`, `is_hyperbolic`), correct periapsis/apoapsis for all orbit types
- **transfer** — Hohmann transfer, bi-elliptic transfer, plane change maneuver, phasing orbit; `HohmannTransfer`, `BiEllipticTransfer`, `PlaneChange` result types
- **frame** — Perifocal ↔ ECI transforms, ECI ↔ ECEF rotation, ECEF ↔ geodetic (WGS-84 Bowring's method), inertial ↔ rotating (synodic) frame; `Geodetic` type; WGS-84 constants
- **ephemeris** — Calendar ↔ Julian Date (Gregorian algorithm), Julian Date ↔ MJD, Julian Date ↔ Unix timestamp, GMST (IAU 1982), Julian centuries since J2000, day of year with leap year and month-day validation, simplified planetary positions (VSOP87-like truncated series for Mercury–Saturn), simplified lunar position (low-order series), ecliptic/lunar Cartesian converters; `Planet` enum, `PlanetaryPosition`, `LunarPosition` types; time constants (`J2000_JD`, `UNIX_EPOCH_JD`, etc.)
- **perturbation** — J2 oblateness acceleration, J2 secular drift rates (RAAN and argument of periapsis), J3 acceleration, atmospheric drag (exponential model with `AtmosphereParams`), solar radiation pressure, third-body gravitational perturbation; physical constants (`J2_EARTH`, `J3_EARTH`, `R_EARTH`, `MU_SUN`, `SOLAR_PRESSURE_1AU`, `AU_METRES`)
- **maneuver** — `ImpulsiveBurn` type (prograde/retrograde/normal/radial constructors), `ManeuverPlan` with `ScheduledBurn` sequencing (auto-sorted by time), delta-v budget summing, Tsiolkovsky rocket equation (propellant mass fraction ↔ max delta-v), escape/capture delta-v from circular orbit, Oberth effect factor
- **nbody** — `Body` and `System` types, `Body::with_mu` for canonical μ-based gravity (eliminates G×M drift), `compute_accelerations_into` for zero-allocation hot path, direct O(N²) gravitational acceleration, leapfrog (kick-drift-kick) symplectic integrator, RK4 explicit integrator, adaptive RK45 step (Richardson extrapolation with automatic step sizing), `evolve` convenience function, energy conservation (kinetic + potential), centre of mass, gravitational softening, `Integrator` enum
- **propagate** — Analytic two-body (Kepler) propagation with forward/backward time, Cowell's method (RK4) for perturbed propagation with user-supplied perturbation function, Encke's method (deviation from reference orbit with Battin's F(q)), `two_body` convenience wrapper
- **bridge** — Tara bridges (stellar mass → μ, luminosity → habitable zone), impetus bridges (gravity force, escape energy deficit), badal bridges (insolation, climate variation)
- **integration/soorat** — `OrbitPath::from_elements` (now returns `Result`), `OrbitPath::from_elements_eci` (full perifocal→ECI rotation), `GroundTrack::from_elements` (orbital propagation + GMST + geodetic conversion for map overlay), `PlanetaryPositions`, `CelestialBody`, `TransferTrajectory` data types
- **perturbation** — `AtmosphereParams::new` constructor for external crate usage (`#[non_exhaustive]` struct)
- **tests** — Cross-module integration tests: combined perturbations (J2 + drag + third-body), Encke vs Cowell agreement with combined perturbations, high-eccentricity Encke (e=0.74, e=0.95)
- **examples** — `orbit_propagation` (LEO with J2, secular rates) and `hohmann_transfer` (LEO→GEO, maneuver planning, rocket equation)
- **transfer** — Lambert problem solver: universal-variable method with Stumpff functions and Newton iteration, handles elliptic/parabolic/hyperbolic transfers, prograde and retrograde arcs; `LambertSolution` type; benchmark: 97 ns per solve
- **cr3bp** — Circular Restricted Three-Body Problem module: all 5 Lagrange points (L1–L5, Newton's method for collinear + analytic equilateral), Jacobi constant, pseudo-potential, zero-velocity curves, equations of motion in the synodic frame; `LagrangePoints`, `SynodicState` types
- **ephemeris** — Eclipse prediction: cylindrical shadow model (`eclipse_cylindrical`), conical shadow model with penumbra (`eclipse_conical`), `EclipseState` enum (Sunlit/Penumbra/Umbra), `EclipseInfo` type with shadow fraction
- **integration/soorat** — `TransferTrajectory::from_lambert` generates renderable transfer trajectory from Lambert solution (numerical propagation + delta-v markers)
- **transfer** — Combined plane change + altitude maneuver (`combined_maneuver`): single-impulse Δv with savings over separate Hohmann + plane change; `CombinedManeuver` type
- **ephemeris** — Rise/set/transit times (`rise_transit_set`): Meeus algorithm for horizon crossings and meridian transit; `RiseTransitSet` type; `STANDARD_REFRACTION` constant
- **frame** — IAU 2006 precession (`precession_angles`, `precess_j2000_to_date`, `precess_date_to_j2000`), IAU 1980 nutation series (9 dominant terms, `nutation`), mean/true obliquity (`mean_obliquity`, `true_obliquity`), equation of the equinoxes
- **propagate** — General perturbation theory: osculating → mean elements (`osculating_to_mean`, first-order Brouwer J2), mean element propagation with secular rates (`propagate_mean_elements`); `MeanElements` type
- **nbody** — Barnes-Hut octree O(N log N) gravity approximation (`compute_accelerations_barnes_hut`), configurable opening angle θ
- **maneuver** — Low-thrust spiral transfer (`low_thrust_spiral`, `LowThrustTransfer`), Edelbaum low-thrust Δv with combined plane change (`edelbaum_delta_v`)
- **bridge** — Tara: `stellar_luminosity` (Stefan-Boltzmann), `temperature_to_mass_kg`; Impetus: `orbital_to_gravity_force_vector`, `specific_orbital_energy`; Badal: `orbital_distance_extremes_au`, `obliquity_forcing`, `precession_period_years`

### Changed
- **orbit** — `OrbitalElements::new` now accepts all orbit types: elliptical (e < 1, a > 0), parabolic (e = 1, p > 0), hyperbolic (e > 1, a < 0); periapsis returns p/2 for parabolic; apoapsis returns ∞ for open orbits
- **bridge** — Gravitational constant `G` now sourced from `kepler::G` (removed duplication)
- **integration/soorat** — `OrbitPath::from_elements` returns `Result` instead of silently masking errors; all structs marked `#[non_exhaustive]`; orbit path generation uses `kepler` module functions
- **nbody** — RK4 integrator uses pre-allocated flat arrays and `compute_accelerations_into` instead of per-step Vec allocations (6 allocations eliminated per step)
- **nbody** — Adaptive RK45 uses manual state backup/restore instead of `system.clone()` (eliminates full system clone per attempt)
- **kepler** — `StateVector` doc comments now specify ECI coordinate frame convention
- **orbit** — `OrbitalElements::semi_major_axis` doc clarifies parabolic convention (stores semi-latus rectum p)
- **propagate** — `PerturbationFn` type alias now fully documents parameter semantics

### Fixed
- **ephemeris** — GMST formula was double-counting fractional day (T included full JD, then fractional day added again); now correctly separates 0h UT1 and fractional day
- **frame** — `eci_to_perifocal` was hardcoding W-component to 0.0, dropping out-of-plane ECI z-component; now computes full 3×3 transpose
- **orbit** — Parabolic periapsis was returning 0.0 (|a|×|1-e| = 0 when e=1); now returns p/2
- **perturbation** — Third-body test tolerance tightened from 4 to 2 orders of magnitude (1e-7..1e-5 vs 1e-8..1e-4)

### Performance
- nbody_rk4_step(2): 166 ns → 188 ns (+13%, 2-body micro-benchmark; trade-off eliminates 6 heap allocations per step, net win at larger N)
- nbody_leapfrog_step(2): 58 ns → 54 ns (−6%)

## [0.1.0] - 2026-03-25

### Added
- **error** — `FalakError` enum with `InvalidParameter`, `MathError`, `ConvergenceError`, `EphemerisError`, `Io` variants
- **orbit** — `OrbitalElements` struct with validation, periapsis/apoapsis/semi-latus-rectum
- **kepler** — module stub for Kepler's laws, anomaly conversions
- **transfer** — module stub for Hohmann, bi-elliptic, Lambert transfers
- **perturbation** — module stub for J2, drag, SRP, third-body perturbations
- **nbody** — module stub for N-body gravitational simulation
- **ephemeris** — module stub for planetary positions and Julian date
- **frame** — module stub for reference frame transformations
- **maneuver** — module stub for delta-v and burn planning
- **logging** — structured logging via `FALAK_LOG` env var (feature-gated)
- Initial project scaffold with CI, benchmarks, and documentation structure
