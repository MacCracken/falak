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
python3 -I -B scripts/oracle/cr_verify.py --quick      # P2: the correctly rounded functions on three targets
python3 -I -B scripts/oracle/published.py --fetch .    # once, with the network: the published sources, at pinned hashes
python3 -I -B scripts/oracle/published.py --check .    # the record equals what the files say
python3 -I -B scripts/oracle/constants.py --check .    # P3: every constant, table and polynomial against its source
python3 -I -B scripts/oracle/constants.py --self-test  # P3 reports one digit changed anywhere
python3 -I -B scripts/probes/p3_brouwer.py .           # P3: the Brouwer–Lyddane map against Schaub's code (downloads, gcc)
python3 -I -B scripts/probes/p8_models.py .            # P8: every documented accuracy, against DE441 and ERFA (downloads, gcc)
python3 -I -B scripts/literals.py --check .            # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                             # the gated probes (P1, P7)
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
| `gen.py`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `cr_verify.py` | probe P2: falak's own `sinh`, `cosh`, `asinh` and `atanh`, and ganita's functions over falak's arguments, against MPFR |

To come in M0: `truth/` (the truth gate's exact models, P4) and `quad/` (the `__float128` integrations).

**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `math` | 6,184 | C | each primitive 1.1.0 calls, on its specials, the ends of its kernels' branches and falak's ranges. M1's `mathx` replays it |
| `text` | 2,946 | A | `{}`, `{:.4}` and `{:.3e}` of an f64. P7 prints the same values on every target |
