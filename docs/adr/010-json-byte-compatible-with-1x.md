# 010 — JSON byte-compatible with 1.x

**Status**: Accepted (D7). P5 verified the forms on 2026-12-19 (below)
**Date**: 2026-12-18

## Context

1.1.0 derives serde on 32 types, and stored documents exist in 1.x's form. Cyrius's `#derive` JSON has no arrays, defaults,
`Option` or tagged-enum forms.

## Decision

Hand-written codecs on bayan's value tree, byte-compatible with 1.x's serde_json output in both directions, for every value
its reader keeps:

- field names and order as declared; unit enums as their variant names (`"Mercury"`, `"Leapfrog"`);
- `[f64; 3]` as an array of three, and `(usize, f64)` (`TransferTrajectory.burns`) as an array of two;
- `Option<f64>` (`Body.mu`, the three times of `RiseTransitSet`) as `null` or the number, and a missing field reads as none;
- `#[serde(default)]`: a 1.0.x `CombinedManeuver` without its four per-burn fields reads them as 0;
- **validation on read, as 1.x has it**: `OrbitalElements` goes through `new`, and `System` through its body and softening
  checks, with 1.1.0's messages;
- floats as their shortest round-trip text (`bayan_f64_to_json_serde`); a non-finite float writes `null`, which no plain
  number field takes.

`FalakError` has no JSON in 1.1.0 and gets none.

**The versions that define 1.x's bytes**, recorded from `rust-old/Cargo.lock` so they outlive it (the lockfile is not
tracked in git):

| Crate | Version | sha256 in the lockfile |
|---|---|---|
| serde | 1.0.230 | `8437a8b4601ee770ce0c773480d21c760ee62f8fd64acfa662c4ab70a984f7a9` |
| serde_json | 1.0.157 | `debc07d7854b58dfc9e9b75c1ed833dbc8fa7e5a1458fc0c7e33d217567eb9cc` |
| zmij (serde_json's float formatter) | 1.0.23 | `29666d0abbfad1e3dc4dcf6144730dd3a3ab225bbbdac83319345b1b44ccfc1b` |

## Consequences

- **Positive** — 1.x documents read unchanged, and a soorat consumer sees the same bytes.
- **Negative** — 32 codecs to write and test by hand; each type needs a byte round-trip test and a fuzzed reader.

## Alternatives considered

- **`#derive` JSON.** Rejected for the missing forms above.

## Update (P5, 2026-12-19)

Documents of all 32 types read back through bayan and write the same bytes on the three targets, 1,934 documents and 40,020
numbers in all ([`port-parity.md`](../development/port-parity.md)). 1.0.x's `CombinedManeuver` without its four later fields parses
too.
