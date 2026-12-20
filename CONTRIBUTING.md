# Contributing to Falak

Falak was ported from Rust to Cyrius in 2.0.0 ([port plan](docs/development/falak-port-plan.md)). The Rust crate 1.1.0 is at the tag
`1.1.0`; what the tooling needs of it is recorded in `scripts/oracle/spec_facts.txt`, which never changes.

## Getting Started

```bash
git clone https://github.com/MacCracken/falak.git
cd falak
cyrius deps --features stellar          # vendors the pinned stdlib, and what the bridges stand on, into lib/
cyrius build src/main.cyr build/falak
cyrius test
```

You need the Cyrius toolchain at the version pinned in `cyrius.cyml`. The reference tooling also needs Python 3 (standard
library only), MPFR (`libmpfr.so.6`) and gcc; the three-target runs need `qemu-aarch64` and `wine`. No Rust.

## Development Process

### P(-1): Scaffold Hardening

Run before any new features to establish a solid baseline.

0. Read the roadmap, the port plan, CHANGELOG, and open issues — know what was intended before auditing what was built
1. Test + benchmark sweep of existing code
2. Cleanliness check (see below)
3. Get baseline benchmarks
4. Internal deep review — gaps, optimizations, security, logging/errors, docs
5. External research — domain completeness, missing capabilities, best practices, world-class accuracy
6. Cleanliness check — must be clean after review
7. Additional tests/benchmarks from findings
8. Post-review benchmarks — prove the wins
9. Repeat if heavy

### Work Loop

1. Work phase — during the port, one part at a time in the plan's milestone order (§7)
2. Cleanliness check
3. Test + benchmark additions: truth rows, golden rows, trajectories, invariants, JSON round trips, the Rust tests ported,
   bench twins
4. Run benchmarks, recorded against the Rust record (`docs/benchmarks-rust-v-cyrius.md`)
5. Internal review — performance, memory, security, throughput, correctness, and the surface against 1.1.0's
6. Cleanliness check — must be clean after review
7. Deeper tests/benchmarks from review observations
8. Run benchmarks again — prove the wins
9. If the review was heavy, return to step 5
10. Documentation — update CHANGELOG, `state.md`, roadmap, docs
11. Version check — `VERSION`, `cyrius.cyml` (`${file:VERSION}`) and the zugot recipe all in sync
12. Return to step 1

### Cleanliness Check

One command runs everything, and CI runs the same one:

```bash
mkdir -p build/gates && bash scripts/gates.sh > build/gates/gates.log 2>&1; tail -20 build/gates/gates.log
```

It checks the lock, the generated files, the truth gate, the ledgers, the suites on three targets, the probes, hygiene, benches,
fuzzing and the audit, and it changes nothing. It takes about seven minutes on 16 cores. A step that cannot run is listed as
SKIPPED. After a change to the model or the truths, run `scripts/oracle/truth_mutants.py .` first (ten minutes): the gate checks
that its record is current. For an audit, `scripts/oracle/sweep.py` replays the golden corpus from other seeds and every function on extreme
arguments, and `truth_check.py --rows 6000` draws thirty times the gate's rows.

During the work, its parts on their own:

```bash
cyrius fmt --check <files>
cyrius lint <files>                     # exits 0 with warnings: read its output
cyrius vet src/main.cyr
cyrius doc --check <files>              # every public fn documented
cyrius build src/main.cyr build/falak
cyrius test                             # must be warning-free, not just passing
cyrius test --bounds
cyrius bench
cyrius deps --locked
cyrius distlib --all                    # writes dist/. A bridge needs the core, so it says so and exits 1
cyrius distlib --check                  # dist/ is what src/ gives: 0
cyrius audit                            # never pipe it: you would read the last command's exit status
```

The suites run on three targets, one at a time: x86_64 ELF, x86_64 PE (`cyrius test --win`, under wine) and aarch64
(`cyrius test --aarch64`, under qemu). Wine can lose output and still exit 0, so read the summary lines.

### Task Sizing

- **Low/Medium effort** — batch freely, multiple items per work loop cycle.
- **Large effort** — small bites only. Break into sub-tasks, verify each before moving on. Never batch large items together.
- **If unsure** — treat it as large. Smaller bites are always safer than overcommitting.

### Refactoring

- Refactor when the code tells you to — duplication, unclear boundaries, performance bottlenecks.
- Never refactor speculatively. Wait for the third instance before extracting an abstraction.
- Refactoring is part of the work loop, not a separate phase.
- Every refactor must pass the same cleanliness + benchmark gates as new code.

## Key Principles

- **Accuracy is the reference** (ADRs 006 and 008). Rust says what to port; the truth decides the value.
- **Never skip benchmarks.** Numbers don't lie. A claim of a speedup carries its numbers.
- **Tests + benchmarks are the way.** Minimum 80%+ coverage target.
- **Own the stack.** falak is the orbital mechanics vocabulary of the stack.
- **No magic.** Every operation is measurable, auditable, traceable.
- **No abort path in library code.** Every fallible operation returns a code.
- **Enums are append-only**, and pure functions are `#must_use`.
- **Keep the dependency list lean.** A stdlib leaf joins with its first caller.

## DO NOTs

- Do not add unnecessary dependencies.
- Do not edit `lib/` or `scripts/oracle/spec_facts.txt`.
- Do not add Rust to the tooling.
- Do not skip benchmarks before claiming performance improvements.
- Physics functions must document units in their doc comments.

## Code Style

- `cyrius fmt` decides the format.
- Every public function has a doc comment, with units.
- Use clear, imperative-mood commit messages:
  ```
  add Hohmann transfer delta-v computation
  fix Kepler equation convergence for high eccentricity
  ```

## Testing

- All public API changes must include tests, in `.tcyr` suites named by topic, never by sequence.
- A test that ports Rust tests names them in its comment: `# rust src/kepler.rs: kepler_circular, …`.
- Bug fixes require a regression test.
- Tests must validate against known physical values or the reference, not arbitrary numbers.

## Pull Request Process

1. **Fork and branch** — create a feature branch from `main`.
2. **Keep commits focused** — one logical change per commit.
3. **Write tests** — new features require tests; bug fixes require a regression test.
4. **Run the cleanliness check locally** before pushing.
5. **Open a PR** against `main` with a clear description of the change.
6. **Address review feedback** — maintainers may request changes before merging.

## License

By contributing you agree that your contributions will be licensed under GPL-3.0-only.
