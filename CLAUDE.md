# Falak — Claude Code Instructions

> **Core rule**: this file is **preferences, process, and procedures** — durable rules that change rarely. Volatile state
> (current version, port progress, test counts, consumers) lives in
> [`docs/development/state.md`](docs/development/state.md). Do not inline state here.

## Project Identity

**Falak** (Arabic/Persian: sky/celestial sphere) — Orbital mechanics and celestial dynamics for AGNOS

- **Type**: Flat library (Cyrius), being ported from the Rust crate 1.1.0 as 2.0.0
- **License**: GPL-3.0-only
- **Language**: Cyrius. The toolchain is pinned in `cyrius.cyml` `[package].cyrius`
- **Version**: `VERSION` at the project root is the source of truth. Don't inline the number here
- **Functional spec**: falak 1.1.0 (tag `1.1.0`), frozen at `rust-old/`. It says *what* to port. It is read as text: never
  compiled or run, never edited, never re-released. The maintainer deletes it after 2.0
- **Reference**: accuracy, by two gates (ADR 008). The truth is the exact mathematics in MPFR; the bits are the model's, with
  correctly rounded primitives. A golden value is never what any implementation printed
- **Precision**: f64 only
- **Plan of record**: [`docs/development/falak-port-plan.md`](docs/development/falak-port-plan.md), with the ADRs in
  [`docs/adr/`](docs/adr/)

## Consumers

kiran (orbital mechanics for space sims), joshua (celestial simulation), impetus (physics integration), jyotish, soorat.
The current list and pins are in `state.md`. **Bridge and consumer work waits** until the port, its audit and the repairs are
done (port plan §12).

**Depends on**: the Cyrius stdlib only.

## Development Reference

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development process, the cleanliness check and coding standards, and
[`docs/architecture/`](docs/architecture/) for technical details.

## Porting rules

- **Everything ports.** Every Rust module, feature, test, benchmark and example gets a Cyrius counterpart or an ADR 007 row.
  Nothing from the 1.2 and 1.3 roadmap folds into 2.0.0 (D17)
- **Accuracy wins a conflict** (D4). Where 1.1.0 loses digits, cuts a constant, stops a solver early or misses its own
  documented accuracy, the port does it right, and an ADR 007 row records both values. A model 1.1.0 documents as simplified
  ports as it is
- **The truth and the model come first.** Both are written in Python *before* the Cyrius twin. The truth comes from
  definitions and cited sources, never from Rust's formula
- **Transcribe stateful and iterative code exactly**: same operation order, brackets, caps and termination tests. An
  algebraically equal rewrite is not a transcription; a change of formula needs the truth gate's evidence
- **Never widen a parity class, and never raise K**, to make a row pass
- **Constants and tables are generated**, never typed by hand
- **One part at a time**, in the plan's milestone order (§7). Each verified part ends with a summary and a request to commit
  before the next part starts

## Cyrius rules

- **Enums are append-only** `FALAK_*` integers, never renumbered, matched with an `_ =>` arm
- **`#must_use`** on all pure functions
- **No abort path in library code**: no `+?` / `-?` / `*?`, `assert_fatal`, `panic`, `unwrap` or `vec_push` in `src/`
- **Fallible functions** return a `FALAK_ERR_*` code (`FALAK_ERR_NONE` is 0), write results through out-pointers, and take
  `err: *FalakError`, which may be 0, for the message
- **Names** (D5): `falak_*` functions, `Falak*` structs, `_falak_*` private helpers, `FALAK_*` constants
- No `src/` file includes another; the order is `[lib] modules` in `cyrius.cyml`
- A stdlib leaf joins the manifest with its first caller

### f64 hygiene

- The **left** operand types the operator: write `2.0 * x`, never `2 * x`
- Bind every call result to a `: f64` local before using it in an operator or comparison
- Wherever Rust writes `-x`, write unary minus on a typed f64, never `0.0 - x`: the two differ in a zero's sign
- Never test an f64 for truth (`if (x)`): it tests bits, so −0.0 is true
- No exponent form in literals; write them positionally
- Transcendentals go through `src/mathx.cyr`'s `_falak_*` wrappers, never the builtins (ADR 009)
- Every f64 type diagnostic is a warning, not an error, and each one is a bug

## DO NOT

- **Do not commit or push** — the user handles all git operations (commit, push, tag); this includes `git add`, `git mv` and
  anything that stages
- **NEVER use `gh` CLI** — use `curl` to GitHub API only
- **Do not touch `rust-old/`** — it is frozen, read as text, and the maintainer's to delete
- **Do not add Rust to the tooling** — no cargo step, crate or binary in `scripts/` or the gates
- **Do not commit `tests/golden/`** (generated; its digests are committed), `build/`, or ERFA's source
- Do not modify `lib/` (vendored by `cyrius deps`)
- **Do not update VERSION without explicit user permission**

## Documentation Structure

```
Root files (required):
  README.md          — status, modules, consumers, license
  CHANGELOG.md       — per-version changes (Added/Changed/Fixed/Removed)
  CLAUDE.md          — this file (Claude Code behavior constraints)
  CONTRIBUTING.md    — development process, principles, PR workflow
  SECURITY.md        — supported versions, scope, reporting
  CODE_OF_CONDUCT.md — Contributor Covenant
  LICENSE            — GPL-3.0

docs/:
  development/falak-port-plan.md — the port plan of record
  development/state.md           — live state: each part's status and checks
  development/roadmap.md         — completed, backlog, future
  development/port-parity.md     — the probes' records and class F reports (from M0 part 2)
  benchmarks-rust-v-cyrius.md    — the Rust record and the Cyrius twins
  architecture/overview.md       — module map, data flow, consumers
  adr/NNN-title.md               — architectural decision records
  guides/                        — task-oriented how-tos
  examples/                      — runnable Cyrius examples (from M9)
rust-old/ — the Rust 1.1.0 crate: the functional spec, read as text
```

ADRs follow [`docs/adr/template.md`](docs/adr/template.md).

## CHANGELOG Format

Follow [Keep a Changelog](https://keepachangelog.com/): `Added`, `Changed`, `Fixed`, `Removed`, `Security`, `Performance`.

- Every PR/commit that changes behavior gets a CHANGELOG entry
- Performance claims MUST include benchmark numbers
- Breaking changes get a **Breaking** section with migration guide
- Group by module when multiple changes in one release
- Link to ADR if a change was driven by an architectural decision
