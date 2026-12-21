# falak — Current State

> Refreshed every milestone part. `CLAUDE.md` is preferences, process and procedures (durable); this file is **state**
> (volatile).

## Version

**2.1.1** in `VERSION`, since 2026-12-21: a heap overflow repaired in 2.1.0 (2026-12-20), which is two bridges beside the core of 2.0.1 (2026-12-20), the audit's repairs of 2.0.0 (2026-12-19), which is the port of the Rust crate 1.1.0 (tag `1.1.0`, commit a6c623a, crates.io 2026-12-14), which is
the last Rust release and the port's functional spec.

## Port progress

The plan of record is [`falak-port-plan.md`](falak-port-plan.md); its decisions D1–D20 are in
[ADR 006](../adr/006-cyrius-port-rust-spec-accuracy-reference.md).

| Part | Status |
|---|---|
| M0 part 1: steps 0–3 (freeze, scaffold, documents, ADRs 006–011, manifest) | done 2026-12-18 (5f48449) |
| M0 part 2: the oracle core (`mpfr_ref`, `golden`, `rustsrc`, `spec_facts`, `gen`, `literals`, `cr_verify`); falak's four functions; P1, P2, P7 | done 2026-12-18 (780f645) |
| M0 part 3: the constants audit P3 against its sources, and ERFA with P8 | done 2026-12-19 (5fbc7af); A1–A12 accepted |
| M0 part 4: the truth model and the conflict sweep P4, which fixes K; P5, P6 | done 2026-12-19 (7c05e81); A13–A26 accepted; the timings were taken with M2 part 1 |
| M0 part 5: `gates.sh`, the ledgers, the upstream review; CI runs the gates | done 2026-12-19 (c1f2be6). **M0 is complete** |
| M1 part 1: the constants, the math primitives, the vector records and a number's text; the first bundle; the golden replay | done 2026-12-19 (1076261) |
| M1 part 2: owned arrays, the errors with Rust's text, the JSON parts | done 2026-12-19 (e50d52f) |
| M1 part 3: logging, and the milestone's close | done 2026-12-19 (e1f3d10). **M1 is complete** |
| M2 part 1: the orbital elements, period and speed, Kepler's equation, the anomalies and the radius | done 2026-12-19 (3772e92); A27 and A28 accepted |
| M2 part 2: elements to state and back, and the milestone's close | done 2026-12-19 (a44be6b). **M2 is complete** |
| M3 part 1: the reference frames, precession and nutation | done 2026-12-19 (b96670f) |
| M3 part 2: dates, sidereal time, the planets and the Moon, rise and set, eclipses; the milestone's close | done 2026-12-19 (c26becc). **M3 is complete** |
| M4 part 1: perturbations, the circular restricted three-body problem, 1.1.0's bridge conversions | done 2026-12-19 (4d4c93a) |
| The pin to cyrius 6.7.23 | done 2026-12-19 (7ee4349) |
| M4 part 2: maneuvers, and the milestone's close | done 2026-12-19 (be39ab3). **M4 is complete**; A29 accepted |
| M5 part 1: transfers between circular orbits | done 2026-12-19 (a0d7ce6) |
| M5 part 2: Lambert's problem, single and multi-revolution, and the milestone's close | done 2026-12-19 (0f51fd8). **M5 is complete** |
| M6 part 1: bodies and systems, direct gravity, the integrators | done 2026-12-19 (c541952) |
| M6 part 2: the Barnes–Hut tree, and the milestone's close | done 2026-12-19 (b849475). **M6 is complete** |
| M7 part 1: propagation by Kepler's, Cowell's and Encke's methods | done 2026-12-19 (b79c051) |
| M7 part 2: the Brouwer–Lyddane mean elements, and the milestone's close | done 2026-12-19 (9295eb4). **M7 is complete**; A30 accepted |
| M8: the soorat structs | done 2026-12-19 (c1da6b4). **M8 is complete**, and with it the surface: 390 of 390 items |
| M9: the release | done 2026-12-19 (fb00940). **M9 is complete** |
| `VERSION` 2.0.0, by the maintainer's word | done 2026-12-19 (2c4e05c), and released. The zugot recipe and the agnosticos page followed |
| The audit of 2.0.0 and its repairs; `VERSION` 2.0.1, by the maintainer's word | done 2026-12-20 (de3b0b6), and released. The zugot recipe and the agnosticos page name it |
| 2.1.0 part 1: `rust-old/` deleted, and the bridges' designs (ADRs 012 to 014) | done 2026-12-20 (351550b); the ADRs are accepted |
| 2.1.0 part 2: the stellar bridge, to tara | done 2026-12-20 (351550b) |
| 2.1.0 part 3: the physics bridge, to impetus | done 2026-12-20 (1c45e64) |
| 2.1.0 part 4: `VERSION` 2.1.0, by the maintainer's word | done 2026-12-20 (38f5bc4), and released. The zugot recipe and the agnosticos page name it |
| 2.1.1: the capacity of a `FalakBuf`, and `VERSION` by the maintainer's word | done 2026-12-21, to be committed and tagged |

The split of M0 into parts follows the sibling ports; the plan fixes only its steps. **P3 and P4 report to the maintainer
before any module is written** (plan §5).

### 2.1.1, 2026-12-21

- **A heap overflow**, in every Cyrius release up to 2.1.0. A `FalakBuf` counted its capacity in elements, so one that had held a text was taken to have room for as many vectors as the text's block had bytes. The four functions that fill a buffer
  with accelerations wrote past it. It was found in jyotish, whose buffers are the same, and shown here on 2.1.0's own bundle: 48 bytes written into 32. The capacity is in bytes now, and what a buffer of one kind allocates is as it was.
- **Why it was missed**: no suite filled a buffer with accelerations after a text, and the audit of 2.0.0 has no word of it. `tests/buffers.tcyr` gives one buffer to all 43 public functions that fill one, each after every other, with the freelist's
  poison on: 2,304 pairs. It fails on 2.1.0.
- **Planted faults**: 11 in the repair. Ten are caught; the last only makes the first block shorter, and nothing is wrong with it.
- **The gate**: all 101 steps pass in 1470 s on a busy host, none skipped; 100 % of the 311 public functions run. No benchmark is recorded for it, since other work had most of the cores.

### 2.1.0 part 4, 2026-12-20

- **`VERSION` is 2.1.0**, by the maintainer's word. `dist/falak.cyr` is 2.0.1's but for its version line.
- **The release was rehearsed** in a scratch repository: each step of `release.yml`, the zugot recipe's build, check and install from the tarball, and a program that takes both bridges with tara and impetus through `cyrius deps`. It builds without a warning
  and prints the same on the three targets.
- **The gate**: all 101 steps pass in 639 s, none skipped; 100 % of the 311 public functions run.
- **After the tag**: the release's files match their checksums, its three bundles are this tree's and its tarball is the tag. The zugot recipe's steps pass on that tarball with no network, and a program takes both bridges from the tag.

### 2.1.0 part 3, 2026-12-20

- **The physics bridge** is `dist/falak-physics.cyr`: seven functions on impetus 2.0.0's 3D bundle ([ADR 014](../adr/014-physics-bridge.md), [guide](../guides/bridges.md#physics)). The other two bundles are the same to the byte.
- **Exact values**: six cases, the worst 2.1 of 16. **3,578 golden rows** are bit for bit the model's on three targets, among them steps of a world with one ball, impetus's arithmetic for it included.
- **Against what is known**: after a turn of the orbit a chaser is within a millimetre of where its own orbit has it, with the bulge and without. The 2 to 1 ellipse comes out, a long body swings with the period that its shape gives, to two parts in ten
  thousand, and two craft that meet at 6 mm/s, or are docked, have their middle go on as one body's would.
- **No body falls asleep**: ADR 014 had meant to give a sleeper its velocity back, which impetus does not allow. Steps shorter than half a second make it needless, and longer ones are refused.
- **Planted faults**: 54. Six were missed at first, and each has a test now.
- **The gate**: 100 of 101 steps passed in 646 s, none skipped; 100 % of the 311 public functions run. The one that failed was hygiene, for a line of the new example that was too long. With that line wrapped, hygiene and the example's six steps
  pass. The whole gate ran again for the release, above.
- **Timed** on a quiet host, the stellar bridge too ([benchmarks](../benchmarks-rust-v-cyrius.md#the-bridges)): a step of ten bodies takes 45 µs, of which impetus's own is 12.

### 2.1.0 part 2, 2026-12-20

- **The stellar bridge** is `dist/falak-stellar.cyr`: seven functions on tara 2.1.1 ([ADR 013](../adr/013-stellar-bridge.md), [guide](../guides/bridges.md)). `dist/falak.cyr` is the same to the byte.
- **Exact values**: 1,992 rows of six closed forms, none past the bound; the worst is 3.26 of 16, for a transit. **2,966 golden rows** are bit for bit the model's on three targets.
- **Published figures**: 1361 W/m² and 254.0 K at the Earth, the zone from 0.95 au, the Earth's transit of 84 ppm and 13 hours, Jupiter's 12.5 m/s, and HD 209458 b's depth, length and speed.
- **Three suites, 1,077 assertions.** `tests/stellar.tcyr` has the rows, those figures, transits and speeds against the planet followed by falak's own motion, JSON, refusals, the corners of every argument of the ageing star, and memory that runs out at
  each place. `tests/engulfment.tcyr` and `tests/engulfment_peaks.tcyr` have the ageing star. They were one suite until the gate's first run, which it made too slow for the 300 s that a suite has under qemu.
- **The ageing star was wrong three times** before it was right. A sample of ages spread by a star of constant mass missed the largest size of half the stars looked at, by up to half of it, and the suite's own search was
  spaced the same way. What holds it now is 613,030 ages that tara was asked for one by one, for 432 stars and 7,344 planets: all agree to the year but one star, 1.9 % short of a second top that tara's steps make.
- **Planted faults**: the bridge's lines were made wrong in turn, some 200 faults over the search's versions. Those that pass now change nothing: they are guards, early ends, or ways that the search recovers by.
- **Found by reading it once more**: for an orbit near the largest f64, the ageing star's function gave a success with nothing in it. It is refused now, and 54 corners of the arguments are tested.
- **ADR 012 is amended**: a bridge may use falak's own private helpers, since both come from one tag. It had said public names only, of both sides.
- **The gate**: all 95 steps pass in 802 s on a busy host, none skipped; 100 % of the 295 public functions run. The six new steps are the example on three targets.
- **Timed with part 3**, when the host was quiet: a transit takes 12.5 µs, a habitable zone 0.09 µs, and the ageing Sun 155 ms, nearly all of it tara's.

### 2.1.0 part 1, 2026-12-20

- **`rust-old/` is deleted**, by the maintainer's word. Its 37 files are at the tags `1.1.0` and `2.0.1`. The 214 facts recorded of it are the spec now, held to their sha256 by `spec_facts.py --check`, and the 550 lines
  that parsed Rust went with it. Every tool gives what it gave before.
- **Three designs**, accepted the same day: [how the bridges are built](../adr/012-how-bridges-are-built.md), [the stellar one](../adr/013-stellar-bridge.md) and [the physics one](../adr/014-physics-bridge.md). A probe built falak with tara and impetus into
  one program on three targets, with no name in common and no warning, and held the designs' formulas to published values.
- **What the probe decided**: giving impetus the pull in two halves, before and after its step, is 600 times closer over a turn than a force for the step: 2.4 mm against 1.5 m.
- **badal is still Rust**, so its bridge waits on the roadmap.
- **The gate**: all 89 steps pass in 392 s, none skipped.

### The audit of 2.0.0, 2026-12-19

The P(-1) pass. What was looked at and all 19 findings are in the [audit's record](../audit/2026-12-19-audit.md); the repairs are in the CHANGELOG, under 2.0.1.

- **No fault in memory, no leak, no hang.** Three readers who had not seen the code read every hand-written module, and each finding was shown by a program and reproduced on the released
  bundle before anything was changed.
- **Four faults came in with the port's own accuracy repairs**: a NaN from `falak_phasing` at the end of its range, 2π from the solver of Kepler's equation, orbits refused beside an
  asymptote, and an angle of −0.0. The truth gate draws the places that hid them now.
- **Four new accuracy rows**, A31 to A34, accepted by the maintainer: what 1.1.0 gets wrong too. The one that matters is A34: Lambert's problem for a fast pass of a small body, which both refused.
- **A success is finite numbers** (row 24): 22 functions could give an infinity or a NaN with success.
- **3.4 million rows** of fresh and hostile arguments, 1.2 million of them after the repairs, port against model, and 511,007 against exact values. `scripts/oracle/sweep.py` makes the first kind for the next audit.
- **Planted faults**: 41, one for each line of a repair. Five were missed at first; one of them only loosens a guard that nothing drawn reaches. The other four are caught by tests added for them.
- **Speed**, 2.0.0 and the repaired tree timed in turn: `OrbitalElements::new` takes 43 % less, `propagate::kepler` 16 % and `state_to_elements` 13 %. The check of a finite result costs `hohmann`
  19 ns, `bi_elliptic` 27 ns and `plane_change` 8 ns. Nothing else moved by more than the runs differ ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- **The gate**: all 89 steps pass in 386 s, none skipped; 100 % of the 279 public functions run. The new step runs the suites with the spans compiled in.

### M9, 2026-12-19

- **The pin moved to cyrius 6.7.24**, released the same day (D20). Of what falak vendors, `bayan` changed in its Markdown, which falak does not call, and `hashseed` took in a function. `dist/falak.cyr`
  is the same to the byte. `cr_verify.py` in full: 7,450,473 arguments on each of the three targets, 0 problems. No upstream request closed.
- **The five examples** are in `docs/examples/`, each with its `.expected` from the accurate model. They call public names alone, and the gate builds and runs each on the three targets.
- **1.1.0's Hohmann example had a mistake**: it gave `propellant_mass_fraction` the exhaust speed where it takes the specific impulse, and printed 12.5 % of the initial mass. It is 73.0 %.
- **`tests/integration.tcyr`**, 27 assertions on the bundle as a consumer takes it: the five integration tests and the code of 1.1.0's documentation. The Rust test ledger is complete, and the gate
  asks for that now.
- **The documentation's code is checked**: `scripts/doc_code.py` builds and runs the nine pieces of Cyrius in the README and the guides. On its first run it found two that did not compile.
- **The [migration guide](../guides/migration-2.0.md)** is written from ADR 007.
- **The release was rehearsed** in a scratch repository with the version at 2.0.0: each step of `release.yml`, the recipe's build and check from the tarball, and a program that takes the bundle
  through `cyrius deps`, with the spans and without. That showed that a consumer needs `dce = true` to leave out what it does not call, and the guide says so.
- **The gate**: all 88 steps pass in 435 s, none skipped; 100 % of the 279 public functions run. The 32 new steps are the examples and the documentation's code.
- **After the tag**: the release's files match their checksums and its bundle is this tree's; the zugot recipe's steps pass on its tarball.

### M8, 2026-12-19

- **`src/soorat.cyr`**: an orbit's path with its speeds, in its plane or in the inertial frame; a transfer with its burns; a track over the ground; bodies with their names. Each of the five
  records has its memory, its equality and its JSON, and a function that fails leaves the one it was given as it was.
- **A17 reaches the ground track**, which the maintainer accepted. 1.1.0 writes the two steps of `kepler_to_state` out there, so the loss that A17 repairs is in it too. The port calls the repaired function. Over 20,000 drawn
  orbits the two differ by 1.3·10⁻¹⁵ of the distance up to e = 0.8, and by 3·10⁻¹³ at most past it. The row in [ADR 007](../adr/007-port-api-divergences.md) names both functions now.
- **Measured, and ported as it is**: 500 draws a kind against exact values. A path's speeds by vis-viva are at worst 9.4 of K = 16, at e to 1 − 10⁻⁸; its points 0.9; the Δv to the circular
  orbit 3.2, also for a velocity almost the circle's own or almost along the radius.
- **1,523 more golden rows**: 916 of paths, tracks, transfers and that Δv, the long ones by a digest of every number, and 607 of the five types' JSON.
- **Planted faults**: 71. Six were missed at first. Four change no result. The other two are caught now: a burn with three numbers in its JSON, and counts whose product is 0 in a word.
- **The gate**: all 56 steps pass in 385 s, none skipped; 100 % of the 279 public functions run.
- **M8 closes** with its surface at 39 of 39 and its 13 Rust tests. 1.1.0 has no bench of these.

### M7 part 2, 2026-12-19

- **`src/mean_elements.cyr`**: mean elements and their JSON, the first-order map of Brouwer and Lyddane from an orbit to them, with and without the slow terms, their drift under J2, and the way back.
- **A new conflict, A30, accepted by the maintainer.** `mean_to_osculating` takes a small negative mean anomaly to (−π, π] by way of 2π, which leaves it only the digits that 2π has: 6·10⁻¹² rad
  of the true anomaly just before the periapsis of an ellipse of e = 0.998, 10⁴ times what the inputs leave open. It is what A16 repairs in `propagate::kepler`. And ω is the rest of a sum
  that rounds at the size of the angles given. An angle already in (−π, π] stays as it is now, and Ω and ω are taken there first.
- **The truth gate draws more**: ellipses to e = 0.999, and angles of any turn and near 0. At worst 6.4 of K = 16 over 2,868 rows of the four functions. Its own test ran again: 574 literals, none
  unexplained. The reference of Encke's method uses the same function for its angles, so its rows are new too.
- **3,766 more golden rows** for `propagate`: both sides of both critical bands to the f64, J2 up to a thousand times the Earth's and of either sign, every refusal with its text, and the map itself.
- **Against others**: 1.0.1's recorded mean elements to 10⁻¹², and an independent port of AVS Lab's Basilisk to 10⁻¹³ in e and i, both with 1.1.0's J2.
- **Against J2's motion integrated** over a whole turn of the periapsis, 104 days: Brouwer's elements vary 40 times less than the shorter theory's, as in 1.1.0. Every Rust test's bound holds.
- **Planted faults**: 78. Two change no result. Two needed a row of their own, an axis that the map takes past the largest f64; the rest were caught at once.
- **The gate**: all 56 steps pass in 374 s, none skipped; 100 % of the 245 public functions run. The first run failed on a warning, for sample arrays that the suite kept
  as static data, and on two calls that the model no longer makes as 1.1.0 does, which its check wants listed with the reason.
- **Three benches**: 1.6, 1.8 and 3.2 µs, 7.6 to 8.2 times Rust's ([benchmarks](../benchmarks-rust-v-cyrius.md)). With them all 42 have a twin.
- **M7 closes** with its surface at 28 of 28, its 59 Rust tests and its 7 benches.

### M7 part 1, 2026-12-19

- **`src/propagate.cyr`**: Kepler's motion as elements and as a state, Cowell's method, and Encke's with its reference kept or renewed on the way. Rows A16 and A17 of
  [ADR 007](../adr/007-port-api-divergences.md); no new one. A perturbation is called as [ADR 011](../adr/011-perturbation-callbacks.md) has it: the suite drives a plain function, one with a
  context, a closure with what it caught, none at all, and one that writes over what it was asked.
- **Measured, and ported as it is**: Battin's form of Encke's term is within K = 16 until the deviation is some 15 times the reference's distance, and loses digits past that. Five runs were
  stepped beside exact arithmetic to see whether it shows: where a deviation gets that far, the method's own steps miss by some 10¹⁰ m and rounding by at most 48. The plain difference, which is
  better there, is worse where the method is meant to be used. The other parts hold far past the gate's range, at worst 6.9 of 16 over 4,400 rows.
- **The model was wrong in one place**: 1.1.0 refuses an inclination outside [0, π] in `kepler_to_state`, and the model did not. Its own test ran again: 574 literals, none unexplained.
- **2,080 golden rows**: whole runs of up to 40 steps under seven perturbations, forward and back, with every refusal and its text; Encke's term and the renewed reference by themselves.
- **1.0.1's recorded runs** come out to 1.3·10⁻¹⁴ with 1.1.0's J2. The port's own J2 (A4) moves them by 9·10⁻⁷, as it should.
- **The five tests of Lambert's problem** that fly its solutions are here too. The integration that counts their turns takes steps set by the distance, where 1.1.0 takes 10,000 equal ones a turn:
  it is as strict, and the suite stays quick on the emulated targets.
- **Planted faults**: 83. Fourteen were missed at first. Six change no result. The other eight are caught now, by rows built for them: a push that is infinite in the last stage alone, a deviation
  on its bound to the last bit, and an arc whose e rounds to 1 among them.
- **The gate**: all 56 steps pass in 335 s, none skipped; 100 % of the 237 public functions run.
- **Four benches**: 306 ns for Kepler's motion, 1.8 µs for ten steps of Cowell's, 155 µs for sixty of Encke's and 3.1 ms for a day with its reference renewed, 4.2 to 7.6 times Rust's
  ([benchmarks](../benchmarks-rust-v-cyrius.md)).

### M6 part 2, 2026-12-19

- **`src/barnes_hut.cyr`**: gravity with far groups of bodies as one point, by either opening criterion. The last 8 of M6's 53 items. No new row of
  [ADR 007](../adr/007-port-api-divergences.md).
- **A node arena (D11)**: the cells are one array, and when the last body is in they are laid out in the order 1.1.0 visits them, each with the place where what comes after
  its whole subtree begins. The walk is one loop with no recursion, and one comparison serves both criteria.
- **1.0.1's bits**: the twelve digests it recorded of its own random clusters, every bit of 200 and 300 bodies' accelerations, are the port's and the model's.
- **Measured, and ported as it is**: with a θ of 0 the tree is as exact as direct summation, at worst 1.2 of K = 16. The centre that a cell keeps as a running mean drifts by up to
  43 units in the last place for ten thousand bodies far from the origin. Only a cell that counts as one point uses it, where the method itself is good to a hundredth.
- **806 golden rows** for the tree: 720 systems of up to fourteen bodies, in places of their own, sharing some, on the planes that cut the cubes, an f64 apart or nowhere; and 86 clusters of
  up to a thousand, built from a seed on both sides and compared by a digest of every bit.
- **Planted faults**: 71. Ten were missed at first. Five change no result, one of them a line that nothing read, which is gone. The other five are caught now: by an allocator that refuses
  once and gives out memory that is not clean, and by a row that the greatest depth decides.
- **The gate**: all 56 steps pass in 325 s, none skipped; 100 % of the 231 public functions run.
- **Two benches**: 470 µs for 200 bodies by the geometric criterion and 522 µs by Barnes's, both 2.5 times Rust's ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- **M6 closes** with its surface at 53 of 53, its 48 Rust tests and its 5 benches.

### M6 part 1, 2026-12-19

- **`src/nbody.cyr`**: bodies and the systems that own them, with their energies, centre of mass and JSON; the pull of every body on every other; leapfrog,
  Runge and Kutta's method, the same with its step controlled, and runs of equal steps. 45 of M6's 53 items. No new row of
  [ADR 007](../adr/007-port-api-divergences.md): the functions that allocate return a code, as rows 7 and 8 have it.
- **The formulas lose nothing.** Held to the exact values far past the gate's own range (bodies a metre apart at 10¹³ m, pulls that cancel, forty bodies, and
  sizes from 10⁻⁹⁵ to 10⁹⁶ m), the worst of 5,050 rows is 1.6 of K = 16. So 1.1.0's formulas port as they are, and the port gives the bits that 1.0.1
  recorded in its own tests: 216 controlled steps by either function.
- **Less memory, the same bits**: a Runge–Kutta step adds the stages' rates up as it goes, in 1.1.0's order, where 1.1.0 keeps all four. A run allocates once,
  not at every step, and what runs out of memory leaves the system as it was.
- **1,798 golden rows** for `nbody`, most of them an integrator's steps and runs: every branch of the step control from both sides, each refusal with its text, and runs of up to
  100 steps. The reader of a system's JSON is checked by the rules that make one.
- **Planted faults**: 100. Twenty-one were missed at first. Ten change no result. The other eleven are caught now, three of them by rows that were built for it: a
  whole step that passes through another body where its two halves do not, the reverse, and an extrapolation that overflows when neither of its two results does.
- **The gate**: all 56 steps pass in 318 s, none skipped; 100 % of the 226 public functions run.
- **Three benches**: a leapfrog step of two bodies takes 240 ns, a Runge–Kutta step 558 ns and a controlled one 2.4 µs, 3.7 to 4.5 times Rust's, with no
  transcendental but the fifth root. Lambert's three are timed too now: 1.3, 3.0 and 5.6 µs, 5 to 14 times
  ([benchmarks](../benchmarks-rust-v-cyrius.md)).

### M5 part 2, 2026-12-19

- **`src/lambert.cyr`**: Lambert's problem with no whole turn and with many, and the least time of flight with many; with their two types. Rows A25 and
  A26 of [ADR 007](../adr/007-port-api-divergences.md); no new one. **`src/lambert_data.cyr`**, generated: the four series of Stumpff's functions.
- **The forms hold far past the gate's own range**: 1,800 problems with radii up to 10⁸ apart, flights from far too fast to far too slow, and angles
  down to the collinear limit. One is past K = 16, at 17.1, and needs a speed of 10¹⁵ m/s. 1.1.0 solves none of them that the port refuses.
- **The truth gate's start was the weak part, and is mended.** For transfers with many turns it began from an f64 of z ≈ (2πN)², which cannot tell the two
  solutions apart from about 10⁷ turns on, so the gate drew no more. It starts from the angle now, found by halving, and draws up to 4,294,967,295
  turns: at worst 5.6 of K = 16 over the five cases. Its own test ran again: 574 literals, none unexplained.
- **2,793 more golden rows** for `transfer`: every branch of both solvers from each side, each refusal with its text, and problems past any mission's.
  The suite also flies most of its solutions by a Runge–Kutta integration: with no whole turn they arrive within a millimetre near the Earth.
- **Planted faults**: 68. Ten were missed at first. Six change no result, or guard what no input reaches. The other four have rows now, which land on a
  comparison to the last bit: an orbit whose y is 0, a time that the bracket tries itself, a least time in the very middle of a turn, and a velocity
  that is infinite with no NaN beside it.
- **The gate**: all 56 steps pass in 500 s on a busy host, none skipped; 100 % of the 191 public functions run. The first run failed on two
  long lines in the generated replay, which the generator wraps now.
- **Its three benches** were timed with M6 part 1, when the host was quiet.
- **M5 closes** with its surface at 42 of 42, its 52 Rust tests and its 7 benches. Five more tests of Lambert's problem fly their solutions with
  `propagate`, and come with M7.

### M5 part 1, 2026-12-19

- **`src/transfer.cyr`**: Hohmann's transfer, the bi-elliptic, a plane change, phasing, and the combined maneuver with all of the turn in one burn or
  split the cheapest way; with their four types. Row A22 of [ADR 007](../adr/007-port-api-divergences.md); no new one.
- **Two weaknesses of A22's own form, found by asking where it could fail**, and repaired within it. For radii more than about 10⁴ apart the far burn
  lost digits, as 1.1.0's does: 160 last places at 10⁶. And the bi-elliptic's middle burn divided by a product that could underflow, a NaN where 1.1.0 is
  finite. The truth gate draws radii up to 10¹⁵ apart now: at worst 2.5 of K = 16. Its own test ran again: 574 literals, none unexplained.
- **Outwards and inwards are the same to the bit**, with the burns the other way round, since a split is told by the burn at the smaller radius.
- **1,949 golden rows** for `transfer`, and 359 more documents for its codecs. The best split is also held to a search of every split, in 99 cases
  that include those with two minima.
- **Planted faults**: 55. Six were missed at first. Four change no result. The other two have rows now: a phasing ellipse that just reaches the centre,
  and a cheapest split that lies on a point of the search's grid to the last bit, which the wrong comparison would pass over.
- **The gate**: all 56 steps pass in 298 s, none skipped; 100 % of the 182 public functions run.
- **30 of M5's 52 Rust tests and 4 of its 7 benches** are ported, `maneuver.rs`'s comparison of the spiral with Hohmann's among them. The four take
  4.7 to 12.3 times Rust's time ([benchmarks](../benchmarks-rust-v-cyrius.md)); the dearest is the split's search, which is all sines.

### M4 part 2, 2026-12-19

- **`src/maneuver.cyr`**: burns, scheduled burns and plans of them, the rocket equation, escape and capture, Oberth's factor, the low-thrust spiral and
  Edelbaum's Δv. Rows A20 and A21 of [ADR 007](../adr/007-port-api-divergences.md).
- **The first type that owns memory**: a plan keeps its burns in a `FalakBuf`, sorted by time as Rust's `total_cmp` has them. With memory refused at each
  allocation in turn it stays as it was and leaves no block behind, and a burn of the plan itself can be added to it again.
- **A new conflict, A29, accepted by the maintainer.** `low_thrust_spiral` took its Δv as the difference of two nearly equal speeds: 8e-9 off for
  radii 1 to 100 m apart. It has the form of A21 and A22 now, 4e-16 off, and with no change of plane Edelbaum's Δv is the same to the bit.
- **2,795 golden rows** for `maneuver`, among them 67 plans whose burns come in any order, with ties, NaNs and infinities; and 309 more documents for its
  three new codecs. The truth gate's worst figure over its 7 cases is 3.4 of K = 16.
- **Planted faults**: 61. Eight were missed at first. Four cannot show: a linear search for a binary one, a factor of exactly ½, and the like. The other
  four were gaps in the tests: a refusal that leaves its output, the Allocator a plan keeps (twice), and a leak.
- **The leak was missed because the suite counted nothing**: `fl_live_count` is 0 unless poison mode is on, and neither this suite nor M3's
  `ephemeris.tcyr` turned it on. Both do now, `ephemeris` has no leak, and `hygiene.sh` refuses a suite that counts with the counting off.
- **The gate**: all 56 steps pass in 297 s, none skipped; 100 % of the 164 public functions run.
- **Its two benches** take 10.2 and 5.0 times Rust's time ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- **M4 closes** with its surface at 90 of 90, its 73 Rust tests and its 5 benches. One test of `maneuver.rs`, which compares the spiral with
  `hohmann`, comes with M5.

### The pin to cyrius 6.7.23, 2026-12-19

- **cyrius 6.7.23 was released the same evening**, and the pin follows releases (D20). Four vendored files are new or changed that falak compiles:
  `math`, `fmt`, `cpuid` and `float_text`. ganita, bayan and the rest are the same.
- **Every result keeps its bits**, though float expressions are compiled another way now, in registers: all 44,343 golden rows, and
  `cr_verify.py` in full, 7,450,473 arguments on each of the three targets, 0 problems.
- **falak's two float printers are gone**, 220 lines: `lib/float_text.cyr` is the resolution of falak's and its siblings' own request (L3 of plan
  §10). It gives Rust's text on P7's 23,875 values in 11 forms on each target. The fixed texts of `tests/numtext.tcyr` stay, since messages need them byte for byte.
- **Upstream**: L1, ganita's correctly rounded `sinh`, `cosh`, `asinh` and `atanh`, is the one request still open.
- **The gate**: all 56 steps pass in 295 s, none skipped; 100 % of the 128 public functions run.
- **Every bench is faster**, most by 21 to 38 %: the 21 twins now take 6.7 to 10.3 times Rust's time, and 2.0 for `calendar_to_jd`
  ([benchmarks](../benchmarks-rust-v-cyrius.md)). P1 and P6 were timed again too, and change no decision ([`port-parity.md`](port-parity.md)).

### M4 part 1, 2026-12-19

- **`src/perturbation.cyr`**: J2, J3, the secular rates, drag, sunlight and a third body. **`src/cr3bp.cyr`**: the Lagrange points, the Jacobi constant
  and the equations of motion. **`src/bridge.cyr`**: the thirteen conversions. Rows A4 to A9 and A19 of
  [ADR 007](../adr/007-port-api-divergences.md); no new one.
- **The port's own form of the third body's pull could give a NaN** where 1.1.0 is finite: a hair from the third body, 1 + q rounds below 0 and has no
  square root. It came of asking where A19's form could fail; random arguments do not find it. It is held at 0, the case is in the truth gate,
  whose samples now come as near a third body as a centimetre, and the gate's own test ran again: 575 literals, none unexplained.
- **6,121 golden rows** for the three. The truth gate's worst figure over their 26 cases is 2.6 of K = 16. The Lagrange points were also held to
  the truth at mass ratios down to 1e-45: 1.1.
- **Planted faults**: 77. Two were missed at first and have rows now: a length whose square lands on a threshold to the last bit, and a speed whose
  square overflows. Three change no result; one of them is `<` or `<=` at J2's threshold, which no f64 lands on.
- **The gate**: all 56 steps pass in 302 s, none skipped; 100 % of the 128 public functions run.
- **44 of M4's 74 Rust tests and 3 of its 5 benches** are ported. The three are timed
  ([benchmarks](../benchmarks-rust-v-cyrius.md)): 2 to 28 ns, with no Rust figure to set them against, since the compiler folded those calls away.

### M3 part 2, 2026-12-19

- **`src/ephemeris.cyr`**: the scales of days and the calendar, sidereal time, JPL's planets and Meeus's Moon, rise, transit and set, and both eclipse
  models, with their six types. Rows A1, A2, A11, A12 and A24 of [ADR 007](../adr/007-port-api-divergences.md); no new one.
- **`src/ephemeris_data.cyr`**, generated: 102 coefficients of sidereal time, the planets and the Moon, each held to its published source.
- **5,087 golden rows** for `ephemeris`. The truth gate's worst figure over its 11 cases is 4.5 of K = 16, in `gmst`. Among the rows are
  eclipses whose discs touch to the last bit, from within and from without.
- **The rows found two slips, both in the model**: it took a day of −1, which 1.1.0's `u32` cannot be, and it divided by the Sun's radius of 0 where
  1.1.0 has a check. The port had the first right. The truth gate's own test ran again over the changed model: 575 literals, none unexplained.
- **Compared with ERFA** ([P8](port-parity.md)): seven functions, and each difference has its reason. At 5e-6″ in latitude the error is ERFA's.
- **Planted faults**: 70. The first run missed seven. Five were gaps, and have a row or a test now: an hour angle of exactly half a turn, discs that
  touch, a satellite at the Sun, a date whose sum crosses 2²², and a state that is none with no memory left. Two change no result.
- **The gate** failed once, at the upstream ledger alone: cyrius 6.7.23 closed L3 while it ran, and the step asks for a look when a request closes.
  After that look all 56 steps pass in 417 s, none skipped, and 100 % of the 96 public functions run. Only the guard on staged files objected: the
  maintainer staged this part during the run.
- **M3's nine benches are timed**, on a host where others used under 1 %: 9.7 to 14.4 times Rust's time, and 3.0 for `calendar_to_jd`, which calls
  no transcendental ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- **M3 closes** with its surface at 84 of 84, its 82 Rust tests and its 9 benches.

### M3 part 1, 2026-12-19

- **`src/frame.cyr`**: perifocal, ECI, ECEF, geodetic and rotating frames; the IAU 2006 precession and obliquity; the IAU 1980 nutation by 9
  terms and by 106. Rows A3, A10, A14 and A23 of [ADR 007](../adr/007-port-api-divergences.md).
- **`src/nutation_data.cyr`**, generated: 1,083 coefficients, each held to its published source by `constants.py` and read back from the compiled
  table by the replay.
- **3,233 golden rows** for `frame`. The truth gate's worst figure over its 16 functions is 2.3 of K = 16. Altitudes from the pole to the equator
  come back to 1e-8 m, where 1.1.0 is up to 4.5 m off beside a pole.
- **The published examples hold**: Meeus 21.b and 22.a, and ERFA's own test of `nut80`.
- **Planted faults**: 40. Two were missed, and neither changes a bit: each groups the factors of a constant another way and gives the same f64.
- **The gate**: all 56 steps pass in 329 s, none skipped; 100 % of the 62 public functions run.
- **31 Rust tests and 5 benches** of M3's 82 and 9 are ported. The benches were timed with part 2's, when the host was quiet.

### M2 part 2, 2026-12-19

- **`src/kepler.cyr`, its second half**: `FalakStateVector` with equality and JSON, `falak_elements_to_state`, and `falak_state_to_elements` with Vallado's
  conventions where an element is undefined. Rows A13 and A15 of [ADR 007](../adr/007-port-api-divergences.md): every angle by `atan2`, where
  1.1.0's arccosines were up to 0.9 m off at GEO.
- **684 golden rows** for the two: each threshold from both sides at every orientation that has a convention, each input a NaN and an infinity, and
  the truth gate's own samples. 4,000 random ellipses and hyperbolas come back to 1e-11 of their distance.
- **A slip the rows caught**: in Cyrius a sum with a typed pointer is not in bytes, so the velocity's check read other memory. Such a sum takes an
  untyped copy of the pointer and `offsetof`; no other place in `src/` has one.
- **Planted faults**: 38. The first run missed six. Three were branches no row took, which have rows now: a true anomaly exactly on the asymptote, and
  an energy that underflows. Three are the same arithmetic written another way.
- **The gate**: all 56 steps pass in 345 s, none skipped; 100 % of the 43 public functions run.
- **The two benches** take 14.2 and 13.3 times Rust's time ([benchmarks](../benchmarks-rust-v-cyrius.md)), on a quiet host; the seven of part 1 came
  out again within 3 %.
- **M2 closes** with its surface at 39 of 39, its 52 Rust tests and its 9 benches.

### M2 part 1, 2026-12-19

- **`src/orbit.cyr`**: `FalakOrbitalElements` with its validation, distances, kinds, equality and JSON. A document is checked as it is read, and a
  refusal carries 1.1.0's own message.
- **`src/kepler.cyr`**, its scalar half: period, mean motion and vis-viva; both solvers of Kepler's equation; every anomaly; the radius. With
  A15 and A16 of [ADR 007](../adr/007-port-api-divergences.md).
- **Two defects of 1.1.0 that P4 had not seen: rows A27 and A28, accepted by the maintainer.** At a tiny mean anomaly the
  elliptic solver gives up and the hyperbolic one returns wrong digits. Both are termination tests. The golden rows found the first, at the smallest f64s; the truth
  gate draws anomalies of every size now, sees both in 1.1.0's forms, and passes the port's. The gate's own test ran again over the changed model.
- **The numeric functions replay from one table** (`scripts/oracle/emit/physics.py`): the arguments are the truth gate's own samples and the branch
  points of plan §6.1, and the calls are generated. 8,594 rows for the two files, and a refusal has to leave its output untouched.
- **The gate**: all 56 steps pass in 291 s, none skipped; 100 % of the 37 public functions run.
- **43 of M2's 52 Rust tests** and 7 of its 9 benches are ported.
- **The timings owed since M0 are in**: the host fell quiet after the gate. P1's and P6's figures replace the orders of magnitude, and change none of
  P1's decisions ([`port-parity.md`](port-parity.md)). The first seven twins take 9.4 to 12.3 times Rust's time
  ([benchmarks](../benchmarks-rust-v-cyrius.md)).
- **Planted faults**: 49. The first run missed five. Two needed an argument that tells, which the rows have now. Three cannot show: the last term
  of the series for x − sin x, a short cut for M = 0, and the text of a failure that the elliptic solver no longer has.

### M1 part 3, 2026-12-19

- **`src/logging.cyr`**, under `-D FALAK_LOGGING`: `falak_log_init` and `falak_log_init_with_level`, which read `FALAK_LOG`, and what the
  later modules call for 1.1.0's 41 spans and its one event. A span is three lines at the top of its function, closed by a `defer` on
  every way out.
- **One level for the whole library**, where tracing's filters take one for each module, span or field. A `FALAK_LOG` that asks for more is refused
  with a warning (rows 21 to 23 of [ADR 007](../adr/007-port-api-divergences.md)).
- **The golden module `logging`**: 548 rows, the level that each value and each default gives, by the rules of tracing-subscriber 0.3.23's own
  source. The gate's consumer program also reads `FALAK_LOG` from its environment on each target.
- **The surface gate** checks that every span is closed at its level on the next line, since sakshi holds 16 and one left open takes a place for
  good. It no longer reads comments: an example in one had counted as a span.
- **Planted faults**: 30. The first run missed five: three were gaps, closed with new tests, and two change only how `Z`, `@` and `[` are
  lower-cased, which are in no level's name.
- **The gate**: all 56 steps pass in 297 s, none skipped.
- **M1 closes** with its surface at 15 of 15 and its 10 Rust tests ported. It has none of 1.1.0's benches.

### M1 part 2, 2026-12-19

- **`src/owned.cyr`**: `FalakBuf`, an owned growable array whose refused allocation is a code, and `FalakRegion`, scratch memory that goes
  back at once. Both are tara's.
- **`src/error.cyr`**: the codes, 1.1.0's six variants and the port's three; `FalakError` with Rust's text, which is read from the spec's own
  `#[error("…")]` attributes and compared byte for byte; and the four checks of `error.rs`. A message is written as Rust has it, `"mu must be
  positive, got {}"`, with at most four values, which is the most 1.1.0 uses.
- **`src/json.cyr`**: the parts of every codec, writers and readers, by serde's rules ([ADR 010](../adr/010-json-byte-compatible-with-1x.md)).
  Fifteen of the 28 structs are numbers and vectors alone, and each of those will be one line, its shape.
- **The first nine Rust tests are ported**, `error.rs`'s. The surface of M1 stands at 13 of 15; logging has the other two.
- **The golden replay** is at 18,154 rows on the three targets. The module `json` has 3,377 documents, 1,600 of them refused; nine whole types are among
  them, read by codecs the suite writes out until their modules land.
- **Fuzzing**: 60,000 damaged documents, a quarter of them with memory that runs out. None leaves a block behind, and what is read writes back
  the same bytes.
- **Planted faults**: 64. The first run missed five. Four were gaps, closed with new tests: a size whose bytes wrap round to a few, memory that runs
  out inside a message (twice), and a variant's name with a NUL after it. The fifth removed a line that did nothing, and the line is gone.
- **Register rows 18 to 20** ([ADR 007](../adr/007-port-api-divergences.md)): an error's message without memory, and two things that serde reads and
  the port refuses.
- **The gate**: all 56 steps pass in 328 s, none skipped. It has two changes: coverage now runs (100 % of the 11 public functions), and a
  bundle that uses a name nothing defines fails. `distlib --check` only warns of one.

### M1 part 1, 2026-12-19

- **`src/constants.cyr`**, generated: 1.1.0's 18 public constants, its 28 private ones, and six that Rust's std gives. One with a
  published source is that source's exact value rounded once (A1–A9 of [ADR 007](../adr/007-port-api-divergences.md)); a threshold or a cap
  keeps 1.1.0's number.
- **`src/mathx.cyr`**: every transcendental that falak calls, correctly rounded, behind one name each; `powi` in tara's integer form; and Rust's
  float methods (`rem_euclid`, `max`, `total_cmp` and the rest). **`src/vec3.cyr`**: the vector and synodic-state records.
  `src/numtext.cyr` has `{}` too, over bayan, which joins the stdlib leaves with it.
- **`dist/falak.cyr`**, the first bundle. The gate checks that it is current, and builds and runs it alone on each target, with and
  without logging.
- **The golden replay** (`tests/parity.tcyr`): 14,129 rows, bit for bit on the three targets: the 52 constants as the compiler reads them, the
  primitives, and a number's three texts.
- **P2 ran in full through the wrappers**, which are what the formulas will call, and with `powi`: 7,450,473 arguments a
  target, 0 mismatches.
- **Planted faults**: 33 in the new code, all caught.
- **The gate**: all 55 steps pass in 318 s. The coverage step is still SKIPPED, until part 2 brings the first public function.
- The scaffold's smoke test and empty bench are gone, and its fuzz stub is a harness: 400,000 rounds of random bits through every
  primitive and printer.
- **The timings of P1 and P6 still wait**: the host's load average was 7 to 18. M1 has no bench of 1.1.0's, so the first twin is M2's.

### M0 part 5, 2026-12-19

- **`scripts/gates.sh`**: one command for everything that gates, and the same in CI. All 42 steps pass in 336 s here. A rehearsal of CI (a clean
  tree, four cores, no sources and no sibling checkouts) passes in 657 s, and GitHub's first run of it passed at c1f2be6. The bundle and the
  coverage steps were listed as SKIPPED: they need M1's `[lib]` and a public function.
- **The gate fails when it should.** In scratch copies, two faults stopped it at once (an edited `lib/`, a stale generated file), and
  sixteen more each failed their own step: a changed digest, source, spec fact, model coefficient, integrator, source literal,
  number text, JSON text, map coefficient and model term; a module marked landed with nothing in it; an upstream row closed early; a
  broken link; a badly formatted file; a float warning; a staged file.
- **It found one check that could not fail**: `cr_verify.py --tamper` planted its error only in a result between 1 and 1.0000001, so
  for `sinh`, `sin` and `ln` it planted none. It now flips a bit of the middle result, and all 20 functions report it. P2's own
  results did not depend on it.
- **The ledgers.** [`rust-test-ledger.md`](rust-test-ledger.md) holds 403 tests, 42 benches and 5 examples, each with its milestone;
  six tests call a later module than their own and wait for it. `surface_parity.py --list` gives the Cyrius name of every one of 1.1.0's 390
  public items. The benchmarks document had changed `;` to `,` in eleven bench names; they are 1.1.0's again, and gated.
- **Upstream** (plan §10): L4, array fields, shipped in cyrius 6.7.22. L3, the float text, is placed at 6.7.23 with its layout kept, so
  falak's own printers probably stay. L1 is still open in ganita.
- **The pin moved to cyrius 6.7.22**, released the same day, by the maintainer's word (D20). No line of falak's source changed. Of
  what falak calls, only `ganita_f64_pow_cr` at a signalling NaN answers differently. P2 ran again in full
  (7,249,229 arguments a target, 0 problems, the same fast-path counts), and all 42 gate steps pass.

### M0 part 4, 2026-12-19

- **The model and the truth.** Every numeric function of 1.1.0 in binary64 with correctly rounded primitives (`model/`), and its exact
  value at 256 bits from definitions and published sources (`truth/`). 190 of 213 functions have exactly the spec's literals and
  calls; the other 23 are listed with their differences.
- **P4, K = 16** ([ADR 008](../adr/008-two-gates-truth-and-bits.md)): 104 cases and 255,442 rows, none past it, the worst 14.1. 1.1.0's
  own forms fail in 21 functions, by 100 to 10³⁴. The new forms are rows A13–A26 of
  [ADR 007](../adr/007-port-api-divergences.md), **accepted by the maintainer**; A26 is a change of method.
- **1.1.0's documented trajectory errors come out again**, against `__float128` integrations.
- **The gate is tested**: 575 literals made wrong, 397 caught, 178 that cannot be, each with its reason. It found some functions and the
  integrators' stage times without a truth; they have one now.
- **P5**: 1.x's JSON reads back and writes the same bytes, 1,934 documents on three targets.
- **P6 is an order, not figures**: the host's load average was 33 to 44. Benches that call transcendentals will cost at least 6 to 18
  times Rust's time. P6 and P1's timings are to be repeated on a quiet host before the first twin is recorded (M1).
- No Cyrius source changed. ([`port-parity.md`](port-parity.md))

### M0 part 3, 2026-12-19

- **P3**: 26 constants and 1,219 numbers in 12 tables and polynomials against their published sources. 14 numbers change and 4
  are added: rows A1–A12 of [ADR 007](../adr/007-port-api-divergences.md), **accepted by the maintainer**. The rest
  is right to the digit, the 106-term nutation and the Brouwer–Lyddane map included.
- **P8**: JPL's nominal planet errors hold as rms and not as limits; the Moon's distance misses its documented 1000 km and
  meets it with two more terms (A12); the other documented accuracies hold. ([`port-parity.md`](port-parity.md))
- **The sources** are 22 files at pinned sha256, fetched once into `scripts/oracle/downloads/` and never committed. The numbers
  read from them are in `published.txt`, so the audit needs neither them nor the network. ERFA's licence is BSD 3-clause.
- **The audit reports a changed digit** in each of 3,356 numbers. The first run missed 57 and led to three fixes.
- No Cyrius source changed. The constants are generated into `src/` at M1.

### M0 part 2, 2026-12-18

- **The spec's record.** `rustsrc.py` reads 1.1.0's text and `spec_facts.txt` holds its 197 answers. Before they were recorded
  the counts were compared with the plan's, which had been made another way: 154 public functions, 28 structs, 5 enums, 18
  constants, 32 serde types, 41 spans, 42 benches and 9 doc tests agreed, and the tests did not (392 against 394). Two have an
  attribute between `#[test]` and `fn`; the reader now walks past it, and raises on anything else. With `rust-old/` moved away
  every tool still answers.
- **The generator** writes the golden modules `math` (6,184 rows) and `text` (2,946), and the series tables of
  `src/crmath_ext.cyr`. The constants and the nutation table wait for P3.
- **`src/crmath_ext.cyr`**: correctly rounded `sinh`, `cosh`, `asinh` and `atanh` (D12), and **`src/numtext.cyr`**: Rust's
  `{:.N}` and `{:.Ne}` (D8). The plan had both at M1; P2 and P7 could not run without them. They are in no bundle yet.
- **P1, P2 and P7 pass on three targets** ([`port-parity.md`](port-parity.md)). P1 found that Cyrius does not take the address
  of a field. P2's first run never made asinh's fast path decline, so arguments that must are now constructed.
- **Planted faults**: 17, all caught. The first run missed two: an error inside an accurate path, which only its unrounded
  value shows and P2 now measures, and a number just above a tie, which the suite has now.
- **P1's costs are an order, not figures**: the host's load average was 42 on 16 threads. P6 repeats them.

### M0 part 1, 2026-12-18

- **Step 0, the freeze**
  - 1.1.0 is tagged and published, and `main` differed from the tag only by the port plan. GitHub's tag tarball was compared
    with the local tag: all 51 files are equal.
  - The zugot recipe (`marketplace/falak.cyml`) moved from 1.0.0 to 1.1.0, with the tag tarball's sha256
    `0b6c2712a0095be09529e12086a98d9332402f5049d22da09e6336db9d06e39b`; zugot's validator passes. Uncommitted in that repo.
  - The 2026-12-14T10:26:59Z record (42 benches, 5 of them folded away) is the Rust column of
    [`benchmarks-rust-v-cyrius.md`](../benchmarks-rust-v-cyrius.md).
- **Step 1, the scaffold**
  - `cargo clean` removed 3.5 GB of build output, then `cyrius port .` ran at 6.7.21. `BENCHMARKS.md` and the three Rust
    scripts were moved by hand.
  - **1.1.0's `README.md` is frozen in `rust-old/` too**, because `lib.rs` compiles its four code blocks as doc tests. With
    the five in `src/`, that is the nine the ledger has to account for.
  - Every file of `rust-old/` equals the tag's, but for two that are not in it: `LINES_OF_SOURCE.txt`, which the scaffold
    writes, and `Cargo.lock`, which is only on this host and stays untracked. ADR 010 records the versions that define 1.x's
    JSON bytes.
- **Step 2, the documents**
  - 6.7.21 overwrote no project document. It did add an ignore exception that would have tracked `rust-old/Cargo.lock`;
    `.gitignore` drops it.
  - ADRs 001–005 moved to `docs/adr/`, and 006–011 are new.
  - `CLAUDE.md` and `CONTRIBUTING.md` carry Cyrius rules. The overview's list of `warn!` and `error!` events is gone: 1.1.0
    has none (D14).
- **Step 3, the manifest**
  - `[deps] stdlib` holds only what the scaffold calls. The leaves the plan names join with their first caller.
  - `[lib]` is added with the first module (M1), so the plan's step 6 build of an empty bundle does not apply.
- **Checks**, at 6.7.21: `deps --locked`, `build`, `test` and `test --bounds` on x86_64 ELF, `test` on aarch64 (qemu) and PE
  (wine), `bench`, `fuzz --poison`, `fmt --check`, `lint`, `doc --check`, `vet` and `audit` pass with no warning.

## Filed upstream

- **ganita**: `2026-12-18-correctly-rounded-sinh-cosh-asinh-atanh`, with its repro (plan §10, L1). Uncommitted in that repo.
- **cyrius**: the exponent form `{:.Ne}` added to `2026-12-03-fmt-float-buf-is-not-rusts-fixed-precision` (L3). **Resolved in 6.7.23**, whose
  `lib/float_text.cyr` took the place of falak's two printers.

## Toolchain

- **Cyrius pin**: 6.7.24 (`cyrius.cyml` `[package].cyrius`), since 2026-12-19. It follows cyrius's releases until 2.0.0 (D20)
- **Reference tooling** ([`scripts/oracle/`](../../scripts/oracle/README.md)): Python 3 and MPFR 4.2.2 through ctypes; gcc 16.2.1
  and ERFA 2.0.1 for the third references. No Rust.

## Source

- **Rust spec**: 214 recorded facts of 1.1.0, in `scripts/oracle/spec_facts.txt`. Frozen. Its 17,453 lines, of which 5,155 are library code, are at the tag `1.1.0`.
- **Cyrius port**: twenty-eight modules in `dist/falak.cyr`: `constants` and `crmath_data` (generated), `crmath_ext`, `mathx`, `vec3`, `numtext`,
  `owned`, `error`, `logging`, `json`, `orbit`, `kepler`, `nutation_data` (generated), `frame`, `ephemeris_data` (generated), `ephemeris`, `perturbation`,
  `cr3bp`, `maneuver`, `transfer`, `lambert_data` (generated), `lambert`, `nbody`, `barnes_hut`, `propagate`, `mean_elements`, `soorat` and `bridge`.
- **Bridges**: `stellar_data` (generated) and `stellar` in `dist/falak-stellar.cyr`, and `physics` in `dist/falak-physics.cyr`.

## Tests

6,921 assertions in twenty-eight suites, the same on the three targets: `barnes_hut` 518, `bridge` 35, `buffers` 6, `cr3bp` 58, `crmath` 192, `engulfment` 106, `engulfment_peaks` 154, `ephemeris` 249, `foundation` 141, `frame` 70, `integration` 27,
`kepler` 61, `lambert` 201, `logging` 48, `maneuver` 143, `mathx` 16, `mean_elements` 576, `nbody` 290, `numtext` 60,
`orbit` 62, `parity` 21, `perturbation` 48, `physics` 705, `propagate` 1,851, `soorat` 225, `state` 92, `stellar` 817, `transfer` 149. They replay 69,570 golden rows. Two fuzz harnesses. The Rust test ledger is complete: 403 of 403 (389 unit, 5 integration,
9 doc), 42 of 42 benches and 5 of 5 examples.

## Dependencies

The core, the stdlib only: string, fmt, alloc, vec, str, syscalls, io, math, ganita, bayan, float_text, freelist, sakshi; for tests, assert and bench. The stellar bridge stands on tara 2.1.1 too and the physics bridge on impetus 2.0.0, optional dependencies that `lib/` holds.

## Consumers

jyotish 1.1.0 and kiran 1.0.0 (both Rust) stay on crates.io 1.x. The port, its audit and the bridges are done, so consumer corrections
can start, each when its library is ported (plan §12).

## Next

2.2 of the [roadmap](roadmap.md), time and precision, or a consumer that is ready.
