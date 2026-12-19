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

## P7 — Rust's text of an f64 (2026-12-18, bayan in cyrius 6.7.21)

`scripts/probes/p7_text.py`: **23,875 values in 11 forms on each target, 0 differ** from `golden.py`'s exact arithmetic.
`{}` is bayan's `bayan_f64_to_display`. `{:.N}` and `{:.Ne}` are falak's `src/numtext.cyr`, held at N = 4 and 3, which
1.1.0 prints, and at 0, 1, 9 and 17. The values are the specials, every power of two and of ten, exact ties, the spec's
literals and 20,000 random ones.
