# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 5](falak-port-plan.md). The worst truth rows
and class F reports join as modules land.

## P1 — the language forms, and what D9's and D10's shapes cost (2026-12-18, cyrius 6.7.21)

**Forms** (`scripts/probes/p1_lang.cyr`): 40 checks on raw bits, 0 failed, with the same output on x86_64 ELF, aarch64
(qemu) and PE (wine). They cover records inside records, their sizes, copies and out-pointers; a six-value out-record and a
mixed integer and float return; recursion 80 levels deep over an arena; Rust's `rem_euclid`, `copysign`, `min`, `max`,
`clamp` and `total_cmp` rules and its saturating casts on the stdlib's helpers; positional literals; an enum with a `_ =>`
arm; and the callback of ADR 011 in every form: none, a plain function, a function with a context it writes to, a closure
that captures an f64, an address and an integer, and a closure that outlived the function that made it.

**One fact that shapes the modules: the address of a field is not taken.** `&s.position` is refused, and the compiler names
the form it wants, `&s + offsetof(P1State, position)`. Passed through a fn declared `: *FalakVec3` that returns its argument,
it is silent. So a function that takes a vector by pointer is called on a record's inner vector that way.

**Costs** (`scripts/probes/p1_layout.cyr`, `run.sh --timing`), the least of seven processes on one pinned core, each the
least of 101 alternating rounds. **The host was very busy** (load average 42 on 16 threads, other sessions' work), so this is
an order and not a set of figures; P6 times them again.

| Shape | Form | ns an operation | Spread of the minima |
|---|---|---:|---:|
| a pair of the N-body loop | typed records, `b.position.x` | 62.6 | 4.0 % |
| | raw loads and f64 locals | 65.9 | 4.5 % |
| | records, with a vector helper called twice | 68.4 | 3.7 % |
| the tree walk's opening test | one criterion compiled in | 10.1 | 5.5 % |
| | the criterion as a run-time flag | 11.0 | 8.5 % |
| | the loop alone | 4.7 | 13.1 % |
| one stage of Cowell's method | the perturbation written in | 47.2 | 2.5 % |
| | through the callback | 69.1 | 6.6 % |

Every form of a shape gave the same bits.

**Decisions.** D9: typed records everywhere, the pair loop included; raw loads buy nothing. D11 and §1.2 row 12: one tree
walk with the criterion as an integer argument, where Rust compiles two. D10's record stands: it costs about half a stage's
own arithmetic here, and nothing else gives all three kinds of callback on Windows.

## P2 — the correctly rounded functions (2026-12-18, ganita 1.5.0 in cyrius 6.7.21, MPFR 4.2.2)

`scripts/oracle/cr_verify.py`, the full run: **7,249,229 arguments on each of the three targets, 0 mismatches**, and the same
bits on every target. With the accurate paths forced and the fast paths read alone, 7,783,313 results a target.

| Whose | Function | Arguments a target | Fast path declined |
|---|---|---:|---:|
| falak | `sinh` | 1,033,657 | 458 |
| falak | `cosh` | 1,034,335 | 590 |
| falak | `asinh` | 1,033,657 | 28 |
| falak | `atanh` | 1,032,435 | 243 |
| ganita | `cbrt` | 145,020 | — |
| ganita | `sin` | 200,622 | — |
| ganita | `cos` | 200,622 | — |
| ganita | `sincos` | 200,622 | — |
| ganita | `tan` | 200,622 | — |
| ganita | `asin` | 201,223 | — |
| ganita | `acos` | 201,223 | — |
| ganita | `atan` | 200,021 | — |
| ganita | `tanh` | 200,021 | — |
| ganita | `exp` | 181,056 | — |
| ganita | `expm1` | 181,126 | — |
| ganita | `ln` | 201,022 | — |
| ganita | `log1p` | 200,622 | — |
| ganita | `atan2` | 200,441 | — |
| ganita | `hypot` | 200,441 | — |
| ganita | `pow` | 200,441 | — |

- **falak's own four** (`src/crmath_ext.cyr`) are run over their whole domains: every binade, the ends of every branch,
  short arguments, and **arguments made to land beside a rounding boundary**. The first run lacked those, and in a million
  arguments asinh's fast path never once declined, so nothing had tested its hand-over. Near 0 the functions are x ± x³/d and
  1 + x²/2, so an x that makes the second term a half-integer of ulps can be computed, and there every fast path has to
  decline. It does, and the accurate path gives MPFR's value. The accurate path was also forced on 100,000 arguments and
  every special, edge and made one.
- **The accurate paths' own error is measured before they round**, against MPFR at 400 bits: `sinh` 2^-149, `cosh` 2^-154, `asinh` 2^-146, `atanh` 2^-148, on 31,000 to 53,000 arguments each. A rounded
  result cannot show it, and a fault planted there had passed every other check. The file claims 2^-144, and the verifier
  fails above that. The hardest case expected for 2^64 arguments needs about 2^-117.
- **ganita's functions** are run on what falak passes: angles over one turn, mean anomalies up to 10⁶ rad, mean longitudes of
  up to 10⁸ degrees, the doubles next to multiples of π/2, dot products beside ±1, and the two powers 1.1.0 has. ganita's
  own runs cover each function's whole domain on x86_64 and aarch64; this one adds PE.
- `ganita_f64_cbrt` is not in the `_cr` tier, but its source calls it correctly rounded, and it is.
- The self-test (`--tamper`) reports the planted error and exits 1.
- **Planted faults**: 17 in `crmath_ext.cyr` and `numtext.cyr`. The first run, of 15, missed two, and two more were caught
  by the wide run alone. There are suite rows or a measurement for each now, and all 17 are caught: 14 by the suites, and
  the three inside the accurate paths by the verifier.

## P3 — the constants audit (2026-12-19)

`scripts/oracle/constants.py` holds one source and one exact value for each of 1.1.0's 26 constants that have one, and
compares 1,219 numbers in 12 tables and polynomials with theirs, in order and with their signs. **14 numbers change and 4
are added; every other one is its source's.** They are rows A1–A12 of [ADR 007](../adr/007-port-api-divergences.md), which wait for
the maintainer. All 1,012 float literals of the library are accounted for: a source, a guard (a threshold or a starting value,
ported as it is) or a formula's coefficient, which P4 derives again.

**What is right as it stands**

- all 106 terms of the IAU 1980 nutation, its 9-term subset and its 25 argument coefficients (ERFA `nut80`; Meeus's Table
  22.A agrees, by the rule with which it shortens the series);
- the P03 precession, 17 coefficients (ERFA `p06e`; USNO Circular 179 eq. 5.11);
- JPL's Table 1, 72 numbers; the GMST polynomial; the 38 Stumpff coefficients, each the double nearest the exact one;
- G, g₀, the au, WGS-84's a, L☉ and the date constants.

**The Brouwer–Lyddane map** (`scripts/probes/p3_brouwer.py`) is checked against the book's first author: Basilisk's
`clMeanOscMapImpl`, its C cut from the pinned file and compiled as it is. Over 40,000 element sets in both directions the two
differ by at most 3e-10 of the J2 correction. At a J2 a hundred times smaller that is 3e-8, so it is rounding: a wrong
coefficient would stay the same fraction.

**Judgements in the list**

- **J2 and J3 come from EGM2008**, the model WGS-84 uses, as published: tide-free, for a radius of 6378136.3 m. With falak's
  `R_EARTH` that is off by 2.2e-7 of J2. The IERS's zero-tide J2 is 1.0826359e-3, 9e-6 more; a model that adds no permanent
  tide could argue for it. 1.1.0's J3 could only be EGM96's, and JPL's DE440 has EGM2008's.
- **σ is the exact value** from k, h and c. tara has CODATA's ten printed digits, 3e-11 less.
- **`EARTH_TILT` stays 23.44°**: `obliquity_forcing` documents it as that.
- **`gmst`'s sidereal rate** lacks the 1982 definition's term in T: 5.1 µs a century at the day's end. It is R17, for P4.

**What was not opened.** Meeus's book and Schaub's are read through others' transcriptions, two at least for every number of
Meeus's. The paper that defines P03 refuses automated downloads, and the IERS Conventions' hosts did not answer; ERFA and USNO
Circular 179 stand for both. WGS-84's a and f are as ERFA and the Circular give them.

**The audit's own test** (`--self-test`) changes one digit of one number at a time, 3,356 in all, in 1.1.0's record and in the
sources': each is reported. Its first run missed 57. The real gap among them was that nothing held the *new* value of a changed
constant, so each is now written twice, as an expression and as a number. Every source was fetched twice with the same result
before its sha256 was pinned, and a file with one bit changed is refused.

## P7 — Rust's text of an f64 (2026-12-18, bayan in cyrius 6.7.21)

`scripts/probes/p7_text.py`: **23,875 values in 11 forms on each target, 0 differ** from `golden.py`'s exact arithmetic.
`{}` is bayan's `bayan_f64_to_display`. `{:.N}` and `{:.Ne}` are falak's `src/numtext.cyr`, held at N = 4 and 3, which
1.1.0 prints, and at 0, 1, 9 and 17. The values are the specials, every power of two and of ten, exact ties, the spec's
literals and 20,000 random ones.

## P8 — the simplified models and the documented accuracies (2026-12-19)

`scripts/probes/p8_models.py`, against JPL's DE441 through Horizons and against ERFA 2.0.1, whose own test suite passes on
this build. Against the same DE441 positions ERFA's `plan94` shows the largest errors its own documentation lists for
1800–2100 (Mars 26″, Jupiter 78″, Saturn 87″), so the comparison is sound.

**The planets**, every 7 days of 1800–2050: longitude ″, latitude ″, distance in 1000 km.

| | worst | rms | JPL's nominal |
|---|---|---|---|
| Mercury | 31.9, 3.8, 2.1 | 7.6, 0.7, 0.6 | 15, 1, 1 |
| Venus | 28.8, 1.7, 6.5 | 11.4, 0.5, 2.5 | 20, 1, 4 |
| Earth–Moon barycentre | 26.1, 7.9, 7.8 | 8.7, 2.9, 2.9 | 20, 8, 6 |
| Mars | 101.0, 3.1, 38.4 | 30.5, 0.7, 14.2 | 40, 2, 25 |
| Jupiter | 516.4, 10.5, 641.2 | 208.6, 3.4, 322.5 | 400, 10, 600 |
| Saturn | 739.2, 30.1, 2811.8 | 357.9, 11.8, 1167.2 | 600, 25, 1500 |

JPL's figures hold as rms errors. As limits they do not: the worst is up to 3.8 times as large. The elements are JPL's to the
digit, so the model ports as it is (D4), and **its documentation will give both columns**.

**The Moon**, every day of 1950–2050, and every 10 hours of 1800–2200 against `moon98` with the same result within 0.005° and
12 km: worst 0.35° in longitude and in latitude, within the documented 1° and 0.5°. **The distance misses its documented
~1000 km**: 1592 km at worst, 516 km rms, past 1000 km on 4.6 % of days. Meeus's next two terms bring it to 945 km and 271 km
rms, at two cosines a call (A12).

| Claim | Measured |
|---|---|
| `nutation`: within 0.2″ and 0.1″ of the full series, 1950–2050 | 0.101″ and 0.038″ |
| `calendar_to_jd`, `jd_to_calendar` | every day from −4712 to 9999 right both ways, 5,373,485 of them; ERFA agrees on the Gregorian ones |
| `rise_transit_set`: one refinement brings the Sun "to within a few seconds" | at most 1.6 s, for latitudes up to 60°. The exception is an event that crosses 0h UT as it is refined, 24 of 9,600: it comes back as the other day's. The documentation will say so |
| the barycentre is ≈ 4700 km from the Earth's centre | 4678 km on average, 4331 to 4942 |
| unprecessed, a point is 0.35° (39 km) off in 2025 | 0.349° as the year begins, 0.363° as it ends |
| longitudes of date run 1.397° a century ahead | 1.3972° |

The trajectory claims (mean elements, Encke, Lambert at many revolutions) are P4's, against the truth model and the
`__float128` integrations.
