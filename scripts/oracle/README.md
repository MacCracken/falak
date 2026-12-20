# scripts/oracle — falak's reference

The reference is **accuracy**, by two gates ([ADR 008](../../docs/adr/008-two-gates-truth-and-bits.md)). Rust 1.1.0 says what to
port and is read as text; nothing here compiles or runs it. Python 3's standard library and MPFR through ctypes, and C
where a library or a fast integration needs it.

```sh
python3 -I -B scripts/oracle/mpfr_ref.py               # the MPFR binding's self-checks
python3 -I -B scripts/oracle/golden.py                 # the row format's and Rust's number texts' self-checks
python3 -I -B scripts/oracle/spec_facts.py --check .   # the record equals rust-old/, and rust-old/ is unedited
python3 -I -B scripts/oracle/gen.py --write .          # write tests/golden/ and the generated files
python3 -I -B scripts/oracle/gen.py --check .          # every generated file is current
python3 -I -B scripts/oracle/gen.py --digests .        # the corpus matches digests.txt
python3 -I -B scripts/oracle/mpfr_ref.py --check .     # every single-primitive class-C row against MPFR
python3 -I -B scripts/oracle/model_check.py            # the model has the spec's literals and calls, function by function
python3 -I -B scripts/oracle/truth_check.py .          # the truth gate: the model of every function against its exact value
python3 -I -B scripts/oracle/truth_check.py . --old    # the same for 1.1.0's own formulas, where the port's differ
python3 -I -B scripts/oracle/truth_mutants.py .        # the truth gate sees a coefficient that is wrong by 1e-6
python3 -I -B scripts/oracle/truth_mutants.py --check  # that run's record is of the model and the truths as they are
python3 -I -B scripts/oracle/quad_ref.py .             # the __float128 trajectories' self-checks (gcc)
python3 -I -B scripts/probes/p4_paths.py .             # P4: the documented trajectory errors (gcc)
python3 -I -B scripts/probes/p5_json.py                # P5: 1.x's JSON on three targets
python3 -I -B scripts/probes/p6_cost.py                # P6: the floor of each bench; alone on the host
python3 -I -B scripts/oracle/cr_verify.py --quick      # P2: the correctly rounded functions on three targets
python3 -I -B scripts/oracle/published.py --fetch .    # once, with the network: the published sources, at pinned hashes
python3 -I -B scripts/oracle/published.py --check .    # the record equals what the files say
python3 -I -B scripts/oracle/constants.py --check .    # P3: every constant, table and polynomial against its source
python3 -I -B scripts/oracle/constants.py --self-test  # P3 reports one digit changed anywhere
python3 -I -B scripts/probes/p3_brouwer.py .           # P3: the Brouwer–Lyddane map against Schaub's code (downloads, gcc)
python3 -I -B scripts/probes/p8_models.py .            # P8: every documented accuracy, against DE441 and ERFA (downloads, gcc)
python3 -I -B scripts/literals.py --check .            # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                             # the gated probes (P1, P7)
python3 -I -B scripts/surface_parity.py .              # every public item of a landed module has its Cyrius name (--list: all)
python3 -I -B scripts/rust_test_ledger.py .            # write the ledger of 1.1.0's tests, benches and examples (--check: the gate)
python3 -I -B scripts/upstream_ledger.py --check       # the plan's §10 against src/ and the upstream checkouts
bash scripts/gates.sh                                  # all of the above that gate, and the Cyrius side; CI runs it
```

| File | What it holds |
|---|---|
| `mpfr_ref.py` | the nineteen transcendentals 1.1.0 calls, `powi` and decimal texts, each rounded once |
| `golden.py` | the golden row format (its docstring is the specification), and Rust's `{}`, `{:.N}` and `{:.Ne}` texts by exact arithmetic |
| `rustsrc.py` | the readers of `rust-old/`: a tokenizer and an item parser that raise on any form they do not know |
| `spec_facts.py`, `spec_facts.txt` | the readers' recorded answers (D15). Every tool reads the record, so deleting `rust-old/` breaks nothing |
| `published.py`, `published.txt` | the sources of falak's constants: their addresses, terms and sha256, and the numbers read from them. The files stay in `downloads/`, never committed |
| `constants.py` | probe P3: each constant's source and exact value, each table and polynomial against its source, and every other literal accounted for. The port's constants come from here |
| `erfa_ref.py` | ERFA 2.0.1, built under `build/erfa/` and called through ctypes. Measured, never gated |
| `model/` | the bits gate's models: every function of falak in binary64, with correctly rounded primitives. `v110.py` keeps 1.1.0's own form of the functions the truth gate changed |
| `model_check.py` | the models against the recorded spec: the same literals and calls in every function, and each exception with its count and reason |
| `truth/` | the truth gate's exact values at 256 bits, from definitions and published sources. `cases.py` says what is run and on which arguments |
| `truth_check.py`, `truth_mutants.py`, `mutants.txt` | the truth gate, its own test, and the record of the last full run of that test: a digest of the files it was of |
| `milestones.py` | which milestone carries each module, test and bench, and `LANDED`: the one list a module's part edits |
| `quad_ref.py`, `quad/` | J2 motion with drag in C's `__float128`. Measured, never gated |
| `gen.py`, `emit/`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `cr_verify.py` | probe P2: every transcendental through its wrapper in `src/mathx.cyr`, against MPFR: falak's own four over their whole domains, ganita's and `powi` over falak's arguments |


**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `constants` | 1,276 | A | each constant of `src/constants.cyr` and coefficient of `src/nutation_data.cyr`, `src/ephemeris_data.cyr` and `src/lambert_data.cyr`, read back from the compiled files |
| `math` | 11,131 | A, B, C | each transcendental 1.1.0 calls, on its specials, the ends of its kernels' branches and falak's ranges; and Rust's float methods |
| `text` | 2,946 | A | `{}`, `{:.4}` and `{:.3e}` of an f64. P7 prints more values on every target |
| `error` | 648 | A | `FalakError`'s text by the spec's own attributes, the four checks of `error.rs`, and a message's placeholders |
| `json` | 4,893 | A | what serde_json writes, and what it reads and refuses, for every kind of field and twenty-three whole types |
| `orbit`, `kepler`, `frame`, `ephemeris`, `perturbation`, `cr3bp`, `maneuver`, `transfer`, `bridge` | 1,423, 7,855, 3,233, 5,087, 1,645, 2,061, 2,795, 4,742 and 2,415 | A to D | their functions on the truth gate's samples and every branch point, refusals with their text |
| `logging` | 548 | A | the level that each `FALAK_LOG` value and each default gives |

`tests/parity.tcyr` replays every module that `tests/golden/modules.txt` lists, on the three targets, but `logging`, which
`tests/logging.tcyr` replays with the logging compiled in.
