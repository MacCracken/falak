# Getting started with falak

Falak is mid-port from Rust to Cyrius. Until modules land there is no library to call: this guide covers building the tree
and adding a module to it.

## Build

```sh
cyrius deps                              # resolve dependencies (vendors lib/)
cyrius build src/main.cyr build/falak    # compile
cyrius test                              # run tests/*.tcyr
```

## Layout

- `src/main.cyr` — the scaffold binary; it links no library module.
- `src/<module>.cyr` — library modules, listed in dependency order in `cyrius.cyml` `[lib]`. No `src/` file includes another.
- `tests/` — suites (`.tcyr`), benchmarks (`.bcyr`) and fuzz harnesses (`.fcyr`).
- `rust-old/` — the frozen Rust 1.1.0 crate: the functional spec, read as text. It says what to port. It is not the oracle:
  correct values come from the two accuracy gates ([ADR 008](../adr/008-two-gates-truth-and-bits.md)).

## Adding a module

1. Write its truth from definitions and cited sources, and its Python model from the Rust text, before any Cyrius.
2. Run the truth gate on the model. A conflict changes the model's formula and gets a row in
   [ADR 007](../adr/007-port-api-divergences.md).
3. Write `src/<module>.cyr` from the model and append it to `[lib]`.
4. Port its Rust tests and benches, and add its golden rows, JSON round trips and range edges.
5. Run the cleanliness check in [CONTRIBUTING.md](../../CONTRIBUTING.md), then update `state.md` and the CHANGELOG.
