# falak Rust → Cyrius port plan

> **Plan of record.** The maintainer accepted D1–D20 (§0.2) on 2026-12-18 ("Accept all"). ADR 006 records them at M0
> (§5 step 2). **M0 began on 2026-12-18** ("Start M0"). Progress is in [`state.md`](state.md).
>
> **Bridges and consumers wait.** The maintainer, 2026-12-18: "any bridge work or consumer work should be held back until
> port is completed, then after audit - repairs, bridges and consumer corrections can be added then". §12 has the order.
> 1.1.0's own `bridge` module is part of the Rust functionality and ports with the rest (M4).
>
> **The goal**, in the maintainer's words (2026-12-18): "The goal is the leave rust, so oracles should be in another
> language and we are going for Accuracy as oracle, rust's features and functionality with any conflicts being won by
> Accuracy. We will get the plan together first before doing any further work."
>
> **Two references, each with its own job:**
> - **Functionality** comes from Rust **1.1.0**, kept in `rust-old/` and read as text. It says which functions, types,
>   constants, defaults, guards, check orders, messages and tests exist. Nothing compiles, runs, links or edits it.
> - **Correct values** come from accuracy. No golden value is "what Rust printed". Where the two disagree, accuracy
>   wins, the port repairs it, and the divergence register (ADR 007) records it.
>
> **How this plan differs from tara's.** tara's oracle evaluates the spec's formula, in the spec's order, with
> correctly rounded primitives. That makes the bits reproducible, but it keeps a formula that loses digits. falak has
> such formulas (§3.3, measured), so falak's oracle adds a second gate: the exact mathematics in high precision.

| Thing | Value | Source |
|---|---|---|
| Rust source (spec) | falak **1.1.0** (tag `1.1.0`, commit a6c623a, which is `main`'s head; crates.io 2026-12-14)<br>• **5,155** library code lines (no tests, comments or blanks) in 16 files. `transfer` 1,041, `propagate` 948, `nbody` 711, `ephemeris` 466, `kepler` 419, `frame` 388, `maneuver` 224, `soorat` 214, `perturbation` 206, `orbit` 157, `cr3bp` 153, `bridge` 135; `error`, `lib`, `logging` and `integration/mod` 93 together<br>• **154** public functions and methods; 28 public structs; 5 public enums, one carrying data (`FalakError`, 6 variants); 18 public constants; 4 public type aliases<br>• **32** serde types (28 structs, 4 enums)<br>• 3 features: `soorat-compat`, `logging`, and `physics`, a reserved no-op | `Cargo.toml`, `src/`; counted 2026-12-18 over the non-test part of each file |
| Rust tests | **403**: 389 unit, 5 integration, 9 doc. 5 examples | `#[test]` counts; the doc-test count is the roadmap's 1.1.0 entry. Not re-run for this plan |
| Rust's math | **f64 only; no f32 anywhere.**<br>Call sites: `sqrt` 117, `sin` 54, `cos` 46, `sin_cos` 21, `powi` 17, `atan2` 12, `rem_euclid` 12, `acos` 6, `asin` 4, `tan` 3, `atan` 3, `sinh` 3, `cbrt` 3, `hypot` 3, `exp` 2, `ln` 2, `powf` 2, and one each of `cosh`, `tanh`, `asinh`, `atanh`.<br>About 2,030 float literals, 1,116 of them in `frame` (the nutation table); 88 have an exponent | pattern counts over the same text |
| Rust's text | 67 `format!` calls. Most print an f64 with `{}`; two messages use `{:.3e}` and one uses `{:.4}`. Messages contain UTF-8 (`γ₂'`, `Δν`, `≤`, `°`, `–`) | same |
| Rust's state | None global. `Vec` in `System`, `ManeuverPlan` and the soorat structs; a `Box` octree built and dropped inside each Barnes-Hut call | `src/` |
| Rust benchmark record | **42 criterion benches**, 2026-12-14T10:26:59Z, commit `71a7a77-dirty`. **5 of them are not measurements**: `perifocal_to_eci`, `gmst`, `j2_acceleration`, `stellar_mass_to_mu` and `orbital_to_gravity_force` read 0.2–0.7 ns, because the compiler folded them away. The Rust column says so for those rows | `bench-history.csv`, `BENCHMARKS.md` |
| Cyrius toolchain | **6.7.24**, the current release, since 2026-12-19, in M9. M0 was built and measured at 6.7.21, M1 to M4 part 1 at 6.7.22, and the rest to M8 at 6.7.23 | `cyrius version`, `cyrius/docs/development/roadmap.md` |
| AGNOS dependencies | **None.** The `bridge` module converts primitive values for tara, impetus and badal and imports nothing | `Cargo.toml` |
| Dependents | • **jyotish 1.1.0** (Rust, not ported) depends on `falak = "1"` through its optional `orbital` feature. It calls `elements_to_state`, `mean_to_true_anomaly` and `OrbitalElements`. Its own port will need falak 2.0; that work waits (§12).<br>• **kiran 1.0.0** (crates.io) depends on falak; no local repo. joshua has no local repo.<br>• tara, brahmanda and hisab-mimamsa name falak in their docs only.<br>• The zugot recipe (`zugot/marketplace/falak.cyml`) still names 1.0.0 as a `rust-crate` | crates.io API and `~/Repos`, 2026-12-18 |
| Oracle tooling on this host | Python 3, MPFR (`libmpfr`), gcc and gfortran 16.2.1 with libquadmath, wine, `qemu-aarch64`. Not installed: mpmath, ERFA, astropy | checked 2026-12-18 |
| Target | falak **2.0.0** in Cyrius, f64 only | this document |

---

## 0. Decisions

### 0.1 Carried from the sibling ports (already the maintainer's rules)

- **Rust 1.1.0 is the last Rust release**, and the spec is frozen. A defect is fixed in the port, never in Rust.
- **No Rust in the tooling, from day one.** Generators, models, ledgers and probes are Python (standard library plus
  MPFR through ctypes) and C.
- **Everything ports.** A Rust item leaves the 2.0 scope only for a reason written in the divergence register.
- **Correctly rounded primitives**, so x86_64 ELF, x86_64 PE and aarch64 give the same bits.
- **Three targets at every milestone**, run one at a time.
- **The range-edge sweep happens inside each milestone**, not as an audit afterwards.
- **Use only what the pin vendors.** An upstream gap gets a local stand-in marked `UPSTREAM(Ln)` and a ledger row
  (§10). It never blocks the port, and nothing is filed before the target's issues and CHANGELOG are checked.
- **Performance is measured, not gated.** The Rust column is 1.1.0's recorded run.
- **The maintainer does all git.** Each verified part ends with a summary and a request to commit. `VERSION` changes
  only with the maintainer's word.

### 0.2 Accepted 2026-12-18 (the maintainer: "Accept all")

**D3, D4 and D10 are the ones particular to falak.** The rest follow tara and bhava.

| # | Question | Decision | Not chosen |
|---|---|---|---|
| D1 | Version and precision | **2.0.0, f64 only, one tier.** 1.1.0 has no f32 to carry. | An f32 tier: that would be a new library. |
| D2 | The golden corpus in git | **Generated, not committed.** `gen.py --write` fills `tests/golden/`; its sha256 digests are committed and gated. | Commit it: trajectory rows are large and churn. |
| D3 | **The oracle** | **Two gates on every numeric function, and a third reference that is only measured** (§3.1).<br>• **Truth gate**: the exact mathematics in 256-bit MPFR, on the same binary64 inputs.<br>• **Bits gate**: the binary64 model of the port's formula with correctly rounded primitives, against the port, at 0 ulp on three targets.<br>• **Measured**: ERFA 2.0.1 (C) for time, Earth orientation, geodetic, planets and Moon; integrations in C `__float128` for the propagators. | tara's bits gate alone: it would pass a pole altitude that is wrong by metres (§3.3, R1). |
| D4 | **What "accuracy wins" covers** | **Repaired in 2.0.0:**<br>• a formula that loses digits its inputs determine;<br>• a constant or polynomial that is not its cited source's;<br>• a solver that stops before it has converged;<br>• a function that misses the accuracy its own documentation claims.<br>**Ported as it is, and measured:** a model 1.1.0 documents as simplified, if it meets its own claim (Table 1 planets, the truncated Moon, exponential atmosphere, the climate bridges). Better models come in 2.x (§12). | **Replace the simplified models too** (VSOP87, ELP, NRLMSISE-00): these are the roadmap's 1.2–1.3 features. Folding them in means new API and new data, and parity with 1.1.0 could no longer prove the port. |
| D5 | Names | `falak_*` functions, `Falak*` structs, `_falak_*` private helpers, `FALAK_*` constants. Module names stay where they carry meaning: `falak_propagate_kepler`, `falak_nbody_evolve`. No file under `~/Repos` outside falak uses any of the four forms (checked 2026-12-18). | — |
| D6 | Features → bundles | **One bundle**, `dist/falak.cyr`, with the soorat structs in it: they add no dependency and dead-code elimination drops them. `logging` becomes `-D FALAK_LOGGING`. **`physics` stays a reserved name**, as tara's three did; an impetus bridge comes after the audit and its repairs (§12). | A `[lib.soorat]` bundle: nothing to isolate. |
| D7 | JSON | **Hand-written codecs on bayan, byte-compatible with 1.x both ways**, for all 32 types. That includes `OrbitalElements`' and `System`'s validation on read, `CombinedManeuver`'s four defaulted fields, `null` for `Option`, and `(usize, f64)` as a two-element array. | `#derive` JSON: no arrays, defaults or tagged forms. |
| D8 | Errors | `FALAK_ERR_*` codes, append-only: 1.1.0's six variants in order, then the port's own (`OUT_OF_MEMORY`, `DESERIALIZE`, `BUFFER_TOO_SMALL`). A `FalakError` record holds the code, the message, the iteration count and the non-finite value. **Display text matches 1.1.0 byte for byte**, except where a repaired value is printed inside it. `From<std::io::Error>` is not carried; the `IO` code stays. | Codes with no text: the message is the only place a caller learns which argument failed. |
| D9 | Vectors and six-tuples | Inline records passed by pointer, results through an out-pointer: `FalakVec3 { x, y, z: f64 }` and `FalakSynodicState`. Written to JSON as 1.x's arrays. **No hisab dependency**: 1.0.1 dropped it because nothing used it. P1 times records against f64 locals in the N-body pair loop, and the loop uses the faster form. | hisab's vector types: one dependency for three-term sums. |
| D10 | **Perturbation callbacks** (`dyn Fn(pos, vel, t) -> [f64; 3]`) | A callee held in a variable returns one word, so the acceleration needs an out-pointer. A **capturing closure takes at most 3 parameters on Windows** (cyrius guide, Closures). So the shape is **two parameters**: `cb(ctx, call)`, where `call` is a `*FalakPerturbCall { position, velocity, time, acceleration }` and the callee fills `acceleration`. A plain function, a capturing closure and a `ctx` pointer all work on the three targets. A null `cb` is Rust's `None`. | `cb(pos, vel, t, out)`: four parameters, so capturing closures would fail to compile for Windows. |
| D11 | Collections and memory | Owned record arrays with fallible growth, `_init`, `_drop` and `_clone` (tara's `TaraBuf` rules). The Barnes-Hut octree becomes an index-based node arena with the same insertion and traversal order, so its sums are the same. Functions that allocate return a code, including those that cannot fail in Rust (`step_leapfrog`, `step_rk4`, `compute_accelerations*`). | A heap node per cell: slower, with a free per node. |
| D12 | Correctly rounded math | **ganita's `_cr` tier** through thin `_falak_*` wrappers. It covers everything falak calls **except `sinh`, `cosh`, `asinh` and `atanh`** (6 call sites), a gap ganita lists as its roadmap's G-6 and falak filed on 2026-12-18 (§10, L1). falak has its own four in `src/crmath_ext.cyr`, written at M0 so that P2 could verify them (0 mismatches on three targets), and drops them when ganita has them. `cbrt` needs nothing: `ganita_f64_cbrt` is already correctly rounded for every f64.<br>`powi` is correctly rounded, using tara 2.0.1's fast integer form. | ganita's plain four: they miss on 8 to 26 % of arguments, by up to 2 ulp, and `cosh` and `asinh` differ between x86_64 and aarch64 (measured, L1).<br>Wait for ganita 1.7: it would block M1. |
| D13 | Iterative solvers | Transcribed exactly: the same starters, brackets, safeguards and caps. Only a termination test that stops before convergence is changed, and only if the truth gate shows it (R13). | Other algorithms (Izzo's Lambert): ADR 004 chose universal variables, and the audit made them robust. |
| D14 | Logging | sakshi under `#ifdef FALAK_LOGGING`: the 41 `#[instrument]` spans (33 trace, 8 debug) and the one debug event. `falak_log_init` and `falak_log_init_with_level` read `FALAK_LOG`, as 1.1.0 does, and default to `info`. `architecture/overview.md` describes `error!` and `warn!` events that 1.1.0 does not have; M0 corrects the document and adds no events. | — |
| D15 | Freeze the spec's facts at M0 | `spec_facts.py` records every constant, table, signature, default and test name, so `rust-old/` can be deleted after 2.0 without breaking a script. | — |
| D16 | `Debug`, `PartialEq`, `Clone` | `_eq` for all 32 `PartialEq` derives; struct copies, or `_clone` for owners. `Debug` is not carried: JSON is the text form. | — |
| D17 | The 1.2 and 1.3 roadmap | **None of it folds into 2.0.0** (time scales, SGP4, higher zonals, orbit determination, DE440 and the rest). Each lands in 2.x with its own ADR and golden rows. | — |
| D18 | Order | Dependency order, with **`orbit` and `kepler` first**: everything stands on them (§7). No consumer's needs set the order. | — |
| D19 | Rust users meanwhile | crates.io keeps `falak = "1"` for jyotish and kiran. The zugot recipe moves from 1.0.0 to 1.1.0 now, and to the bundle at 2.0.0. | — |
| D20 | Pin, ADRs, start | **cyrius 6.7.21**, as tara; **6.7.22, 6.7.23 and then 6.7.24, all on 2026-12-19**, by the maintainer's word. **The pin follows cyrius's releases through the port**, and 2.0.0 ships on the current one (the maintainer, 2026-12-19). A move re-vendors `lib/`, then runs `cr_verify.py` in full and `gates.sh`, and looks at §10 again: a stand-in may be due to go. The ADRs move to `docs/adr/`, where `CLAUDE.md` puts them (today they are in `docs/architecture/adr/`), and new ones continue at **006**. No start gate: falak waits for no dependency. | 6.7.18: no correctly rounded tier in the stdlib, and no Rust float helpers. |

---

## 1. References and the language

### 1.1 Porting models

- **tara 2.0.0** is the template: the newest port, on the same pin, f64 only, with no dependency. Its
  `scripts/oracle/` (`mpfr_ref.py`, `golden.py`, `rustsrc.py`, `spec_facts.py`, `gen.py`, `cr_verify.py`), its
  `literals.py`, `surface_parity.py`, `rust_test_ledger.py` and `gates.sh`, and its `mathx.cyr`, `owned.cyr`,
  `json.cyr` and `logging.cyr` are copied and re-pointed.
- **bhava** for continuing existing ADR numbers (its 008 and 009), and for auditing in small bites after the release.
- **jivanu** for iterative and stepped code: "same operation order, tolerances, iteration caps and termination tests".
- **pramana** for shipping correctly rounded functions that ganita lacks (`src/crmath_ext.cyr`).
- **vidya** (`content/cyrius/field_notes/language/*.cyml`) for gotchas, read before each milestone's first module.

**Lessons from tara's port, adopted from the start:**
- The row writer refuses a row without outputs. A generator bug once wrote some, and only the replay caught it.
- Planted faults are run on every milestone. They found missing rows or tests in tara's M5, M6 and M7.
- Every type's JSON reader is fuzzed. tara's first harness had 3 of 26 types.
- A negative count is an error everywhere. tara 2.0.0 missed one.
- `powi` uses the fast integer form from day one. It was a tenfold speedup found only after the release.

### 1.2 Language review: Cyrius 6.7.21 against falak's Rust surface

Read on 2026-12-18. Rows marked † are re-run by P1 on three targets at M0.

| # | falak needs | Cyrius | Handling |
|---|---|---|---|
| 1 | f64 parameters, fields, returns | typed; an operator takes its **left** operand's type, so write `2.0 * x` | every float warning is an error in the gates |
| 2 | 88 exponent literals | no exponent form; a positional literal is the correctly rounded binary64 of its digits | written positionally, held to the spec's bits by `literals.py`; tables generated |
| 3 | `[f64; 3]`, `[f64; 6]` and struct returns | no fixed-array field type; at most 3 return values; a struct can be returned by a direct call; **the address of a field is not taken** (`&s.position` is refused: P1) | D9: records and out-pointers; `&s + offsetof(T, field)` for an inner vector † |
| 4 | `&dyn Fn` with captures | `callptr`; captures by value; a held callee returns one word; the 3-parameter limit on Windows | D10 † |
| 5 | recursion (octree depth ≤ 64) | supported | transcribed, over the arena † |
| 6 | `Option<f64>`, `Option<Box<_>>`, `Option<ScheduledBurn>` | value-form `Option` carries one word | presence flag plus out-pointer; arena index −1 |
| 7 | `u32`, `u64`, `usize` and `i32` arguments and casts | i64 at the core; saturating casts in `math.cyr` from 6.7.21 | range checks at entry; `jd_to_calendar` saturates as Rust's `as` does |
| 8 | `rem_euclid`, `copysign`, `total_cmp`, `min`, `max`, `clamp`, `is_finite` | in `math.cyr` with Rust's rules, as untyped words | typed `_falak_*` wrappers; ±0, NaN and the "result equals the divisor" case pinned |
| 9 | `to_radians`, `to_degrees` | none | one multiplication by the spec's rounded constant, as Rust does. The truth gate says whether that is enough |
| 10 | `{}`, `{:.3e}`, `{:.4}` | `bayan_f64_to_display` is Rust's `{}`. No Rust-exact fixed or exponent form: `2026-12-03-fmt-float-buf-is-not-rusts-fixed-precision` is resolved in 6.7.23 | `fmt_float_fixed_buf` and `fmt_float_exp_buf` of `lib/float_text.cyr`; until that pin, two printers of falak's own |
| 11 | spans | `sakshi_span_enter_at` / `sakshi_span_exit_at` | D14 |
| 12 | generics: `add_acceleration::<const BARNES: bool>` | generics over types | an integer parameter: P1 measured it at under 1 ns a test † |

---

## 2. What is different about falak

- **Accuracy problems, not only rounding.** tara's formulas are fits, so the formula is the truth. falak's are exact
  mathematics (geometry, two-body motion, root finding), so a formula can be *wrong in its digits*. §3.3 has measured
  cases.
- **Published standards to check against.** ERFA, Meeus, Vallado, Curtis, Der (2011) and the IAU and JPL tables. tara
  had one external code.
- **Trigonometry, not `pow`.** About 150 trigonometric call sites against 19 powers. `sin` and `cos` dominate the cost.
- **Caller code in the loop.** Cowell and Encke call back into the consumer (D10). No sibling port has had this shape.
- **Trees and pair loops.** Barnes-Hut and direct summation are the speed risk (§9).
- **Already audited.** 1.0.1 and 1.1.0 found and fixed the large errors (precession direction, nutation table, Lambert
  robustness, Brouwer–Lyddane). What is left is mostly conditioning and constants.

---

## 3. Accuracy

### 3.1 The two gates

1. **Truth** (`scripts/oracle/truth/`, Python and MPFR at 256 bits). For each function, the exact mathematics that its
   documentation states, on the same binary64 inputs. Roots are solved to 200 bits. Nothing is copied from Rust's
   formula; the truth is written from the definition and its cited source.
   - The **model's** error against the truth must stay within `K · (1 ulp of the result + the input spread)`. The input
     spread is how far the exact result moves when an input moves by half an ulp. An ill-conditioned question is then
     not blamed on the formula, and an unstable formula is not excused by it.
   - **P4 fixes K once**, from the measured distribution over the whole library. It is never raised for one function.
   - A row outside the bound is a **conflict**, and accuracy wins: the model's formula is changed, then the port's, and
     ADR 007 gets a row.
2. **Bits** (`scripts/oracle/model/`). The binary64 formula the port uses, with every `+ − × ÷ √` IEEE-rounded and
   every transcendental correctly rounded. The port must match it at 0 ulp on three targets.

The truth gate runs on the model, and the bits gate ties the port to the model, so the port inherits both. The
formula starts as 1.1.0's, in 1.1.0's operation order, and changes only where the truth gate or §3.3 says so.

**Trajectories** (Cowell, Encke, N-body): the method *is* the functionality. RK4 stays RK4, with its step and its
truncation error. The bits gate holds every step. The distance to the truth is measured and reported, not gated.

**Third references, measured and never gated:**
- **ERFA 2.0.1** (C, built by gcc): `cal2jd`, `jd2cal`, `gmst82`, `eqeq94`, `nut80`, `obl06`, `p06e`, `gc2gd`,
  `gd2gc`, `plan94`, `moon98`. Fetched at a pinned hash, never committed. GitHub reports its licence as unclassified,
  so M0 reads and records the terms before the fetch.
- **C `__float128`** integrations of J2 motion, for the Brouwer–Lyddane map and the propagators.
- **Published worked examples** already in 1.1.0's tests: Curtis 5.2, Vallado 7-5, Meeus 22.a and 32.a, Der (2011).

### 3.2 Who wins

1. A published definition or constant, where 1.1.0 cites one.
2. The exact mathematics of what the function says it returns.
3. Rust 1.1.0, for everything else: signatures, guards, check order, defaults, messages, special-case conventions (a
   circular orbit's argument of periapsis is 0; a parabola stores p in the semi-major axis field) and the choice of
   method.

### 3.3 The conflicts found so far

Measured 2026-12-18 with a C probe: 1.1.0's formulas as read from its text, in `double` on glibc at
`-O0 -ffp-contract=off`, against the same mathematics in `__float128`. The probe ran no Rust and was a scratch program.
**P4 repeats this in the truth model over every function**, so the list will grow.

| # | Where | What 1.1.0 does | Measured | The accurate form |
|---|---|---|---|---|
| R1 | `ecef_to_geodetic`, altitude | `p / cos φ − N`, down to `cos φ` = 1e-10 | 0.07 mm at 1e-5 rad from the pole (about 64 m), **0.74 m at 1e-9, 3.7 m at 2e-10** | `p cos φ + z sin φ − a√(1 − e² sin²φ)`: at most 2 nm everywhere tried. Latitude is already good to 1.2e-16 rad |
| R2 | `state_to_elements`, i, Ω, ω and ν | `acos` of a normalised dot product | **up to 1.5e-8 rad** near 0 (and π), 1.7e-11 at 1e-5. 1.5e-8 rad is 0.6 m at GEO. Measured for i and Ω; ω and ν use the same form | `atan2` of the sine and cosine parts: 1.4e-17 or better |
| R3 | `eccentric_to_mean_anomaly`, and through it `true_to_mean_anomaly` and `propagate::kepler` | `E − e sin E` | 2e-10 relative at e = 0.999999, E ≈ 1e-4 | `(1 − e)E + e(E − sin E)`, which 1.1.0's own solver already uses |
| R4 | `propellant_mass_fraction`, `max_delta_v` | `1 − exp(−x)`, `ln(1 / (1 − f))` | 1.6e-11 and 4.6e-11 relative at Δv = 1 cm/s (Isp 300 s) | `−expm1(−x)`, `−log1p(−f)` |
| R5 | `edelbaum_delta_v` | the law of cosines, subtracted | **9e-5 relative** at Δr ≈ 1 m, Δi = 1e-6 rad; 3.6e-6 at 100 m | `√((v₁ − v₂)² + 4v₁v₂ sin²(θ/2))`, which `transfer.rs` already uses |
| R6 | `hohmann`, and by reading `bi_elliptic`, `phasing` and the combined maneuvers | the difference of two nearly equal speeds | 3.6e-9 relative at Δr ≈ 1 m, 3.7e-11 at 100 m | `(v_t² − v_c²) / (v_t + v_c)` with the numerator in closed form: at most 4.7e-16 |
| R7 | `semi_latus_rectum` and every `1 − e·e` | `1 − e·e` | 2.7e-11 relative at e = 0.999999 | `(1 − e)(1 + e)`: 1.6e-16 |
| R8 | `mean_obliquity` | cites IAU 2006 but stops at t³ | 5e-4″ at 5 centuries, 0.01″ at 10 | the standard's t⁴ and t⁵ terms. **Confirmed by P3** |
| R9 | `true_obliquity`, `equation_of_equinoxes` | the 9-term nutation, with no accuracy stated | up to 0.2″ in Δψ and 0.1″ in Δε, by `nutation`'s own documentation | the full 106-term series the library already has. `nutation` itself stays 9-term, as documented. Costs about 1.5 µs a call in Rust's record, from 0.15 |
| R10 | `eclipse_conical`, separation | `acos` | 2.6e-11 rad at 1e-5 rad | `atan2(\|a × b\|, a · b)` |
| R11 | Constants | • `STANDARD_REFRACTION` documented as −34′ but 4e-8 relative off it<br>• `J3_EARTH` −2.5326e-6, cut where rounding gives −2.5327e-6<br>• `SOLAR_PRESSURE_1AU` 4.56e-6; the IAU nominal 1361 W/m² gives 4.5398e-6, 0.44 % less<br>• σ cut to 5.670374e-8<br>• M☉ 1.989e30 and T☉ 5778 K against 1.98841e30 and the IAU nominal 5772 K | as listed | one cited source for each constant, chosen in P3 and shown to the maintainer before M1. **This changes published constants, so each gets a register row.** Confirmed by P3, which found five more: the sidereal day with the rotation rate, J2, GM☉, and the last bit of WGS-84's f and e² |
| R12 | `powi`, and every libm call | glibc, and repeated multiplication | an ulp or so | correctly rounded (D12) |
| R13 | **To check**: Lambert stops at 1e-12 relative time of flight | Newton is often already converged when it stops, but the test does not require it | not measured | one Newton step more. **Confirmed by P4** (4e-13 of the velocity), which found two more losses in the same solver: R23, R24 |
| R14 | **To check**: the Moon's mean longitude rate in `lunar_position` | 481 267.881 343 6 °/cy | about 0.4″ a century, far below the model's documented 1° | 481 267.881 234 21. **Confirmed by P3**, against ERFA and two other transcriptions of the book |
| R15 | `lunar_position`, the Sun's-anomaly term (found by P3) | 0.186 | the book has 0.185116: 3.6″ | 0.185 |
| R16 | `lunar_position`, distance (found by P8) | three terms, documented as good to ~1000 km | up to 1592 km against DE441, past 1000 km on 4.6 % of days | two more terms of the same table: at most 945 km |
| R17 | **To check**: `gmst` after 0h UT (found by P3) | a constant sidereal rate, where the 1982 definition's rate has a term in T | 5.1 µs of time a century by the day's end, 2.4 mm at the equator. One f64 of Julian date resolves 40 µs | **Dropped by P4**: within K, since the date's own half ulp moves GMST as much |
| R18 | `radius_at_true_anomaly`, `elements_to_state` (found by P4, as are the rest) | `1 + e cos ν` beside the apoapsis of a long ellipse | 6.5 m in 6.1e9 m | `(1 − e) + 2e cos²(ν/2)` |
| R19 | `third_body_acceleration` | the difference of two nearly equal attractions | 3e-12 relative for the Sun on a low orbit, 2e-11 at worst | Battin's f(q), which `encke` uses |
| R20 | `kepler_to_state`, the arc of `encke_rectified`, `mean_to_true_anomaly` | through ν; differences of E; M wrapped to [0, 2π) | 0.05 mm at e = 0.999, metres as e → 1 | the eccentric anomaly, signed, and its difference |
| R21 | `combined_maneuver`, `combined_maneuver_optimal`: `savings`, and the choice of split | the difference of two totals that can agree to the last digit | all of it, when small | its closed form |
| R22 | `ecef_to_geodetic`, latitude | stops at 1e-12 rad | 6e-15 rad | stops at 1e-15 |
| R23 | `lambert`: the velocities near 180°, and fast or slow transfers | `(r₂ − f r₁)/g`; a long-way time of flight whose terms cancel; z beside 4π² | 1.2e-8 m/s at 179.99° | along and across the radius; the cancelling part removed; the second half of the turn from its end |
| R24 | **`lambert_multi_rev`, `lambert_min_time_of_flight`** | z ≈ (2πN)² cannot hold the angle within the last turn | misses r₂ by 12 mm at N = 1000; refuses half the requests at 10⁵ and all from 10⁶ | **another unknown: the angle within the turn. A change of method, which the maintainer accepted** |

**Measured and found good:** the Lagrange points (at most 2.1e-16 for μ from 1e-12 to 0.5) and the geodetic latitude.

**P3 (2026-12-19) opened the source of every constant**: R8, R11 and R14 hold, and the list went to the maintainer as rows
A1–A12 of [ADR 007](../adr/007-port-api-divergences.md), accepted the same day. R12 is done (D12).

**P4 (2026-12-19) ran the truth over every function.** R1 to R6, R9, R10 and R13 hold; R17 is dropped. R7 alone is no conflict,
since an e near 1 determines `1 − e·e` no better than it is computed, but R18 needs the factored form; R3 is the same, and
`propagate::kepler` needs it. R6 holds for `phasing` and `bi_elliptic` beyond the inputs' own spread. `hohmann` by itself is inside
the bound (12.7 of 16), and takes the form R6 gives it. The formulas are rows A13–A26 of ADR 007, accepted on 2026-12-19.

**A limit of the API, not a conflict.** A Julian date in one f64 resolves 40 µs, which is 19 mm of Earth rotation at
the equator. The accurate fix is a two-part date. That is new API, so it belongs to 2.2's time scales (§12).

---

## 4. Scope

### 4.1 Everything, by milestone

| Milestone | Rust modules | Code lines | Unit tests | Cyrius module(s) |
|---|---|---|---|---|
| M1 | `error`, `logging`, `lib`, `integration/mod` *(plus math, memory and JSON parts)* | 93 | 10 | `constants` (generated), `mathx`, `crmath_ext`, `vec3`, `numtext`, `owned`, `error`, `json`, `logging` |
| M2 | `orbit`, `kepler` | 576 | 52 | `orbit`, `kepler` |
| M3 | `frame`, `ephemeris` | 854 | 82 | `nutation_data` (generated), `frame`, `ephemeris` |
| M4 | `perturbation`, `cr3bp`, `maneuver`, `bridge` | 718 | 74 | one each |
| M5 | `transfer` | 1,041 | 56 | `transfer` (closed forms), `lambert` |
| M6 | `nbody` | 711 | 48 | `nbody`, `barnes_hut` |
| M7 | `propagate` | 948 | 54 | `propagate`, `mean_elements` |
| M8 | `integration/soorat` | 214 | 13 | `soorat` |
| M9 | `tests/integration.rs`, doc tests, 5 examples | — | 5 integration, 9 doc | `docs/examples/*.cyr` with `.expected` |

**Totals:** 5,155 lines; 154 of 154 public functions and methods; 389 + 5 + 9 = 403 tests; 42 benches. Each module's
JSON codecs, `_eq`, truth rows and range-edge rows land in that module's part.

### 4.2 API changes (the seed of ADR 007)

| # | Rust 1.1.0 | Cyrius 2.0.0 |
|---|---|---|
| 1 | methods, `new`, `Default` | `falak_<type>_<method>(p, …)`, `falak_<type>_new(out, …)` |
| 2 | `Result<T, FalakError>` | a `FALAK_ERR_*` code, the result through an out-pointer, and `err: *FalakError`, which may be 0 |
| 3 | `From<std::io::Error>` | not carried; the `IO` code stays |
| 4 | `[f64; 3]`, `[f64; 6]`, tuples past 3 values | records and out-pointers (D9) |
| 5 | `&PerturbationFn`, `Option<&PerturbationFn>` | `cb(ctx, call)` (D10) |
| 6 | `Option<T>` results and fields | presence flag plus value |
| 7 | `Vec`, `String` | owned arrays with `_init`, `_drop` and `_clone`; allocation failure is a code |
| 8 | `step_leapfrog`, `step_rk4`, `compute_accelerations*` cannot fail | return a code (D11) |
| 9 | `OpeningCriterion`, `Planet` and the other enums | `FALAK_*` integers, append-only. A number that is no member is refused |
| 10 | counts and revolutions as `usize` or `u32` | a negative value, or one past the Rust type's range, is `INVALID_PARAMETER` |
| 11 | `f64::powi`, glibc | correctly rounded (R12) |
| 12 | the §3.3 conflicts | repaired: one row each, with both values |
| 13 | the `physics` feature | a reserved name |
| 14 | `Debug` text | not carried |

### 4.3 Not carried

Rust mechanics only: `#[inline]`, lifetimes, `Cow`, derives (D16), `#![forbid(unsafe_code)]`. The dependencies serde,
thiserror, tracing, tracing-subscriber and criterion.

---

## 5. M0: prep

0. **Freeze the spec.** 1.1.0 is tagged and published, and `main` is at the tag. Move the zugot recipe to 1.1.0 (D19).
1. **Scaffold.** `cargo clean` first: `target/` is 3.5 GB and `cyrius port` would move it. Then `cyrius port .`. The dry
   run on 2026-12-18 showed it keeps `CLAUDE.md`, `VERSION` and the roadmap, and moves the Rust tree and both workflows
   to `rust-old/`. It does not list `BENCHMARKS.md` or the three Rust `scripts/`, so those move by hand.
2. **Documents.**
   - `CLAUDE.md`: Cyrius rules, as tara's. It also still says version 1.0.0 and MSRV 1.89.
   - Move ADRs 001–005 to `docs/adr/` (D20) and fix their links.
   - New ADRs: **006** the port and D1–D20; **007** the divergence register; **008** the two-gate accuracy rule and K;
     **009** correct rounding and Rust's float rules; **010** JSON compatible with 1.x; **011** the callback shape.
   - The roadmap is rewritten for 2.x (§12). `VERSION` stays 1.1.0 until M9.
3. **`cyrius.cyml`**: pin 6.7.21 (6.7.22 from the end of M0, 6.7.23 from M4, 6.7.24 from M9), `version = "${file:VERSION}"`, `dce = true`, one `[lib]` bundle. A stdlib leaf joins
   with its first caller.
4. **The oracle** (`scripts/oracle/`): tara's core re-pointed, plus `truth/`, the published sources and ERFA (`published.py`
   fetches and pins them, `constants.py` audits against them, `erfa_ref.py` builds and calls ERFA), `quad/` (the C integrations), `spec_facts.txt` and `gates.sh`.
5. **Probes**, each a script with a recorded result in `docs/development/port-parity.md`:

   | # | Question |
   |---|---|
   | P1 | Do the forms marked † in §1.2 compile and give the same bits on three targets? What do records cost against f64 locals in the pair loop, and an integer flag against a compile-time one in the tree walk? |
   | P2 | Is ganita's `_cr` tier correct over falak's arguments, large angles included? Is `ganita_f64_cbrt`, which its source says is? Are falak's four own functions, over their whole domains? |
   | P3 | Constants audit: every constant, table and polynomial against its published source. Includes R8, R11 and R14, and ends with a list for the maintainer |
   | P4 | **The conflict sweep**: the truth model over every function and its edges. Fixes K, confirms or drops what is open of R1–R17, and finds the rest (R18–R24) |
   | P5 | Do 1.x JSON documents read back and write the same bytes, for all 32 types? |
   | P6 | What will it cost? Primitive calls per function and per step, and `_cr` `sin`, `cos`, `atan2` and `sinh` timed on this host |
   | P7 | Do `{}`, `{:.3e}` and `{:.4}` match Rust's text? |
   | P8 | How far are the documented simplified models from ERFA? Each must meet the accuracy its own documentation claims (D4) |

6. **Verify the scaffold**: a trivial suite runs on three targets, and `gates.sh` is green and fails on planted faults. (The bundle
   comes with M1's first module.)

**P3 and P4 report before any module is written.** If P4 finds a conflict that changes an API or a method, it comes
back to the maintainer first.

---

## 6. Parity policy

### 6.1 Classes

| Class | Tolerance | Examples |
|---|---|---|
| **A, exact** | identical bits, codes and bytes | constants and tables; validation outcomes and messages; JSON; calendar dates; eclipse states; iteration counts; NaN and ±∞ outcomes |
| **B, arithmetic** | 0 ulp | accelerations, CR3BP dynamics, energies, vis-viva, the Hohmann family |
| **C, transcendental** | 0 ulp | anomalies, frames, precession, nutation, sidereal time, the rocket equation |
| **D, iterative** | 0 ulp and equal iteration counts | Kepler, Lambert, Lagrange points, geodetic latitude, the Δi split |
| **T, trajectory** | every step, bit for bit | leapfrog, RK4, adaptive, Barnes-Hut, Cowell, Encke with and without rectification |
| **V, truth** | the bound of §3.1, on the model | every function of B, C and D |
| **F, measured** | not gated | 1.1.0's bits through a glibc model; ERFA; the `__float128` integrations |

- A zero carries the reference's sign in every class.
- **Never widen a class, and never raise K, to make a row pass.**
- **Test every branch point on both sides.** falak's own: e at 0, 1e-10, 1 ± 1e-10 and 1; i at 0, 90° and 180°; the
  critical inclination band; M at 0, π and 2π, and large |M|; `|x|` = 0.5 in the series switch; z = 0, ±1 and 4π² in
  Lambert, and transfer angles near 0° and 180°; the 1582 calendar change; the poles and the Earth's centre; shadow
  tangency; coincident bodies and the depth-64 tree; θ = 0 and NaN; dt = 0, negative, and above 2⁵³ steps.

### 6.2 Functional parity with Rust, without running Rust

- **Surface parity**: every public item has a counterpart or a register row. Gated.
- **The test ledger**: 403 of 403 at M9. A Rust test whose expected value came from a formula that §3.3 repairs keeps
  its scenario and takes the oracle's value.
- **Invariants**, in the model and the port: elements → state → elements returns the orbit; Kepler's equation holds at
  every solution; a Lambert solution, propagated, arrives; energy with the J2 potential included holds along J2 motion, to the integrator's order; the Jacobi constant holds
  along CR3BP motion; leapfrog is reversible; Barnes-Hut at θ = 0 agrees with direct summation; rotations preserve
  length; osculating → mean → osculating returns to first order.

---

## 7. Milestones

**Every milestone ends with the full gate run** (`scripts/gates.sh`, from tara's, with the truth gate): build, `distlib --check`,
`cyrius test` and `test --bounds` on three targets one at a time, `gen.py --check`, `literals.py`, `cr_verify --quick`,
surface parity, the ledger, `vet`, `lint`, `fmt --check`, `doc --check`, `audit`, coverage at 80 % or more, the fuzzers
under `--poison`, planted faults, benches, the CHANGELOG and `state.md`.

| Milestone | Key work |
|---|---|
| **M0** | §5 |
| **M1 Foundation** | the `_cr` wrappers and the four missing functions; records; owned memory; errors with Rust's text; JSON parts; logging |
| **M2 Elements and Kepler** | `FalakOrbitalElements`, the elliptic and hyperbolic solvers, every anomaly, elements ↔ state. R2, R3, R7 |
| **M3 Time and frames** | Julian dates, GMST, planets, Moon, rise and set, eclipses; ECI, ECEF and geodetic; precession and nutation. R1, R8, R9, R10. Compared with ERFA |
| **M4 Forces and closed forms** | J2, J3, drag, SRP, third body; CR3BP; burns and low thrust; 1.1.0's `bridge` conversions, and no new ones. R4, R5, R11 |
| **M5 Transfers and Lambert** | the Hohmann family and the optimal Δi split (R6); then Lambert, single and multi-revolution (R13) |
| **M6 N-body** | direct summation, leapfrog, RK4 and adaptive; then the octree with both opening criteria |
| **M7 Propagation** | Kepler, Cowell and Encke with D10's callbacks; then the Brouwer–Lyddane maps |
| **M8 soorat** | orbit paths, ground tracks, transfer trajectories and their JSON |
| **M9 Release 2.0.0** | the pin at the current cyrius release (D20); the ledger at 403 of 403; 5 examples; 42 bench twins; `docs/guides/migration-2.0.md` from ADR 007; `VERSION` with the maintainer's word; the release workflow publishes the bundle, not the scaffold binary; the zugot recipe and the agnosticos page |

**Order:** M0 → M1 → M2, then M3, M4, M5 and M6, which need only M2, then M7 (after M4), then M8 (after M3, M5 and M7),
then M9.

**Size.** tara (4,459 lines) went from M0 to 2.0.0 in 15 verified parts, all on one day. falak is 16 % longer, with
twice the tests and a second gate, so expect **22 to 26 parts**: M0 in 5, M1 in 3, M2 to M7 in two or three each, M8
and M9 in one each.

---

## 8. Rust → Cyrius mapping

| Rust | Cyrius |
|---|---|
| `x: f64` | `x: f64`; bind a call's result to a typed local before using it in an operator |
| `[f64; 3]` | `*FalakVec3`, out-pointer for results |
| `Result<T>` | code, out-pointer, `err` |
| `x.sin()` … `x.atan2(y)` | `_falak_sin` … `_falak_atan2`, over ganita's `_cr` tier |
| `x.sinh()`, `.cosh()`, `.asinh()`, `.atanh()` | `src/crmath_ext.cyr` (D12) |
| `x.cbrt()` | `_falak_cbrt`, over `ganita_f64_cbrt` |
| `x.powi(n)` | `_falak_powi`; `x * x` at n = 2 |
| `6.674_30e-11` | `0.0000000000667430`, held by `literals.py` |
| `const TERMS: [(…); 106]` | generated `nutation_data.cyr` |
| `Box<OctreeNode>`, `Vec<usize>` buckets | node arena, index lists |
| `#[instrument]` | `#ifdef FALAK_LOGGING` span enter and exit |
| `#[must_use]`, `#[non_exhaustive]` | `#must_use`; append-only members with a `_ =>` arm |
| `#[test]`, criterion | a `.tcyr` row named by topic; a `.bcyr` twin |

---

## 9. Performance expectations

- The siblings measured the port at about 2 to 24 times Rust's time. jivanu's median is 5.7; most of tara's 57 benches
  fall between 4 and 23. falak should land in the same range, because correctly rounded trigonometry dominates it. P6
  gives figures before any module is written.
- **The watch list**: `barnes_hut(200)` at 187 µs in Rust, `encke_rectified` over a day at 403 µs, and the 106-term
  nutation at 1.5 µs with 106 sines and cosines.
- **Repairs are cheap** except R9: they swap one expression for another. R2 replaces `acos` with `atan2` and adds a few
  products.
- N-body has no transcendentals, so its cost is `sqrt`, memory layout and calls. P1 settles the layout.
- Speed is never gated. Five Rust rows carry no usable number (the header table).

---

## 10. Upstream ledger

Checked against ganita's and cyrius's issues and CHANGELOGs on 2026-12-18, and again on 2026-12-19, after cyrius 6.7.22, after 6.7.23, which closed L3, and after 6.7.24, which closed none. Gated by
`scripts/upstream_ledger.py`, which needs both checkouts beside this one. A request is written `I/` or `P/` for a file in
cyrius's `issues/` or `proposals/`, and `G/` for ganita's `issues/`.

| # | Upstream | Request | Existing issue | Stand-in | Status |
|---|---|---|---|---|---|
| L1 | ganita | correctly rounded `sinh`, `cosh`, `asinh`, `atanh`; its roadmap's G-6 | G/2026-12-18-correctly-rounded-sinh-cosh-asinh-atanh | `src/crmath_ext.cyr`; ganita can vendor it once falak tags it | open: filed 2026-12-18 with a 32-row repro |
| L2 | ganita | correctly rounded `cbrt` | none | none needed | not filed: `ganita_f64_cbrt` has been correctly rounded since 1.2.6. The draft of this plan was wrong |
| L3 | cyrius | fixed-precision and exponent float text with Rust's digits | I/2026-12-03-fmt-float-buf-is-not-rusts-fixed-precision | none: the two printers of `src/numtext.cyr` went when the pin moved | resolved: in 6.7.23, which falak pins, by `fmt_float_fixed` and `fmt_float_exp` of the new `lib/float_text.cyr`, with Rust's text |
| L4 | cyrius | fixed-size array fields in structs | P/2026-12-02-inline-fixed-array-struct-fields | named fields | resolved: in 6.7.22. D9's records keep their named fields |
| L5 | cyrius | more than 3 parameters for a capturing closure on Windows | none | D10's two-parameter shape | not filed: a documented limit |

---

## 11. Risks

| Risk | Handling |
|---|---|
| The truth model and the port share a misreading of 1.1.0 | the truth is written from definitions and cited sources, not from Rust's text; ERFA, the published examples and the ported tests are independent |
| P4 finds many conflicts | each is a local formula change with its own rows. Anything that changes an API or a method goes to the maintainer |
| A repair moves a value that a consumer pinned | every repair is a register row with both values; the migration guide lists them; 1.x stays on crates.io |
| K is set too loose and hides a weak formula | it is fixed from the whole library's distribution, and the worst rows are listed in `port-parity.md` whether or not they pass |
| The four new correctly rounded functions are wrong somewhere | P2 sweeps each against MPFR on three targets |
| Callbacks behave differently on PE or aarch64 | P1 runs plain, context and capturing forms on all three before M7 |
| A trajectory amplifies one ulp | expected; class T compares the port with the model, never with 1.1.0 |
| Barnes-Hut is much slower in Cyrius | measured in P1 and P6; the arena layout is chosen by time |

---

## 12. After 2.0.0

**The order is the maintainer's** (2026-12-18): the port, then the audit and its repairs, then bridges and consumers.
Steps 2 and 3 start only when step 1 is done.

1. **2.0.x, audit and repairs**: the post-release audit every sibling needed, and the fixes it calls for. Done as 2.0.1.
   `rust-old/` is deleted with 2.1.0, by the maintainer's word (2026-12-20).
2. **2.1.0, bridges.** Each gets its own ADR, golden rows and a bundle of its own beside `dist/falak.cyr`, as tara's
   ADR 006 describes:
   - `physics`, to impetus (Cyrius 2.0.0);
   - tara (Cyrius 2.1.0 in its repository);
   - badal only after its own port: it is still Rust (1.1.1), so it waits on the [roadmap](roadmap.md).

   In four parts: `rust-old/` goes and the designs are written (ADRs 012 to 014); the stellar bridge; the physics bridge; the release. Done on 2026-12-20.
3. **Consumer corrections.** jyotish's `orbital` feature, when jyotish ports; soorat, for the visualization structs;
   kiran and joshua, when they have a Cyrius repository. `docs/guides/migration-2.0.md` is what each works from. Until
   then the Rust ones stay on crates.io 1.x (D19).

**Then today's roadmap:**
- **2.2** (today's v1.2.0, time first): two-part Julian dates, UTC ↔ TAI ↔ TT ↔ TDB, UT1, polar motion and apparent
  sidereal time. Then the higher zonals, relativistic terms and event detection.
- **2.3**: TLE and SGP4, the CCSDS and SP3 formats, the orbit determination foundation, NRLMSISE-00.
- **2.4 and later** (today's v1.3.0). The simplified planet and Moon models get high-precision companions (VSOP87, ELP
  or a DE440 reader), which is where D4 sends them.

---

## 13. Tracking

`docs/development/state.md` (each part's status and gate output), `port-parity.md` (probes, row counts, the worst truth
rows, class F reports), `rust-test-ledger.md` (generated), `docs/benchmarks-rust-v-cyrius.md`, and a 2.0.0 CHANGELOG
entry built up by milestone with a **Breaking** section.

---

## 14. Decision record

- **2026-12-18**: the maintainer set the goal (quoted at the top) and asked for the plan before any further work. This
  draft followed.
- **2026-12-18**: the maintainer accepted D1–D20 ("Accept all").
- **2026-12-18**: bridges and consumers come after the port, its audit and its repairs (quoted at the top; §12), and gaps
  in ganita or cyrius are filed for a later update ("if needed file the items for later update"). Filed the same day:
  L1 with ganita, and L3 as an addition to cyrius's open issue. L2 was withdrawn, because `cbrt` is already correctly
  rounded.
- **2026-12-18**: the maintainer opened M0 ("Start M0"). Part 1 (steps 0–3) is recorded in `state.md`. It found that four of
  the nine doc tests are the README's code blocks, so 1.1.0's README is frozen in `rust-old/` too.
- **2026-12-18, P1, P2 and P7** (part 2): D9 is typed records in every loop, D11's tree walk takes its criterion as a run-time
  argument, and D10's and D12's forms hold on three targets. The constants are generated only after P3 has checked them.
- **2026-12-19, M0 and M1 are complete** ([`state.md`](state.md)). M1 took the three parts expected. The timings of P1 and P6 were
  taken the same evening, on a quiet host.
- **2026-12-19, M2 is complete**, in two parts. It found two conflicts that P4 had not, A27 and A28, which the maintainer accepted the
  same day.
- **2026-12-19, M3 is complete**, in two parts, with no new conflict. Its functions of time and frames are compared with ERFA's
  ([`port-parity.md`](port-parity.md), P8).
- **2026-12-19, M4 is complete**, in two parts, with the move to cyrius 6.7.23 between them. It found one conflict that P4 had not, A29, which the maintainer
  accepted the same day.
- **2026-12-19, M5 is complete**, in two parts, with no new conflict.
- **2026-12-19, M6 is complete**, in two parts, with no new conflict. §9's speed risk did not come true: the tree takes 2.5 times Rust's time, the least of any
  bench over 100 ns.
- **2026-12-19, M7 is complete**, in two parts. It found one conflict that P4 had not, A30, which the maintainer accepted the same day. Every bench of 1.1.0's has its twin.
- **2026-12-19, M8 is complete**, in one part, with no new conflict; A17 also covers the ground track, which writes the same two steps out. The surface stands at 390 of 390.
- **2026-12-19, M9 is complete**, and `VERSION` is 2.0.0 by the maintainer's word: the ledger at 403 of 403, the examples, the migration guide and the release workflow. The zugot recipe and the agnosticos page follow the tag.
