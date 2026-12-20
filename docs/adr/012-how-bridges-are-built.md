# 012 — How the bridges are built

**Status**: Accepted (the maintainer, 2026-12-20: "Accept all")
**Date**: 2026-12-20

## Context

The port plan (§12) puts bridges to impetus, tara and badal after the audit. 1.1.0 reserved the name `physics` and never called impetus, so nothing
says what any of them was to do. impetus 2.0.0 and tara 2.1.1 are Cyrius libraries. badal 1.1.1 is still Rust. This record is about what the bridges have
in common; 013 and 014 say what each carries.

`src/bridge.cyr`, 1.1.0's thirteen conversions between plain numbers, stays as it is ([ADR 003](003-dependency-free-bridges.md)).

A probe on 2026-12-20 built falak 2.0.1 with tara 2.1.1 and impetus 2.0.0's 3D bundle, at falak's pin:

- They fit in one program, 342 KB with dead code removed, with no warning. No name of one is another's.
- It prints the same on x86_64, aarch64 and Windows. Both siblings promise the same bits on every target.
- Neither brings a library of its own: impetus's hisab is for its tests.

## Decision

As tara's ADR 006 has it:

- **A bridge answers what neither library answers alone.** It does not rename a sibling's function, nor offer a second version of one.
- **It calls public names only of the sibling.** Of falak it may use the private helpers too, since the core and its bridges come from one tag. It allocates nothing for a
  closed form. *(Amended 2026-12-20, with the first bridge: this read "of both sides, and nothing that allocates for each call". Public names alone would have had the bridge carry
  second copies of falak's checks, JSON and correctly rounded functions, and following a star through its life needs tara's track, which is memory.)*
- **The core does not change**, and keeps no dependency. Each bridge is one file and one bundle, `dist/falak-<name>.cyr`, which a program lists after
  `dist/falak.cyr`, beside the sibling. Who uses none pays nothing.
- **In `cyrius.cyml`**: an optional `[deps.<sibling>]` at a released tag, `[features] <name> = ["<sibling>"]` and `[lib.<name>]`. `lib/` holds both, about 1 MB
  more in the repository.
- **Checked as the core is**: exact values at 256 bits for each closed form and the model in binary64, golden rows at 0 ulp on three targets, published values,
  planted faults, benches, JSON for a new type, an example and a section of a guide. A success is finite numbers, and a failure a `FALAK_ERR_*` code with `out` as
  it was.
- **What waits for a port waits on the roadmap.** badal's bridge starts when badal is a Cyrius library.

## Consequences

- **Positive** — consumers get what they would each write for themselves, checked once.
- **Negative** — `cyrius distlib --all` writes the bridges' bundles and then exits 1, because a bridge does not compile without the core. `distlib --check` passes,
  and is what the gates, the release and the zugot recipe use.
- **Negative** — a sibling's new release reaches falak only when its tag is moved here.

## Alternatives considered

- **Bundles that carry the core too.** A program that wants both bridges would have the core twice.
- **The bridges in the core bundle.** Every consumer would need both libraries.
- **More plain-number conversions in `src/bridge.cyr`.** What these bridges carry needs a star's history and a world's bodies, not a number.
