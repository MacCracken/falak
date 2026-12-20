# Getting started with falak

## Use it

Add the bundle to your `cyrius.cyml` and call it. The [migration guide](migration-2.0.md#getting-the-library) has the manifest and a first
program, and says what each part of the Rust crate became.

The [examples](../examples/) run as they are from the root of this repository:

```sh
cyrius build docs/examples/hohmann_transfer.cyr build/hohmann_transfer && ./build/hohmann_transfer
```

| Example | Shows |
|---|---|
| `orbit_propagation` | an orbit from its elements, Kepler's motion, and a perturbation given to Cowell's method |
| `hohmann_transfer` | transfers, a plan of burns, the rocket equation and a plane change |
| `lagrange_points` | the five points of the Earth and the Moon, and the energy at each |
| `nbody_simulation` | the Sun, the Earth and the Moon for a year, and how well their energy is kept |
| `celestial_events` | the planets, an eclipse, and sunrise and sunset |
| `planets` | planets about real stars, by the [bridge](bridges.md) to tara |
| `rendezvous` | a craft that drifts to a station, by the bridge to impetus |

Each prints its `.expected` file, which comes from the accurate model, and the gates compare the two on three targets.

## Work on it

```sh
cyrius deps                              # resolve dependencies (vendors lib/)
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus the tests replay
cyrius test                              # run tests/*.tcyr
bash scripts/gates.sh                    # every gate, on three targets: what CI runs
```

- `src/<module>.cyr`: the library's modules, in dependency order in `cyrius.cyml` `[lib]`, and each [bridge](bridges.md)'s under `[lib.<name>]`. No `src/` file includes another.
  `src/main.cyr` is a binary that links none of them.
- `tests/`: suites (`.tcyr`), benchmarks (`.bcyr`) and fuzz harnesses (`.fcyr`).
- `scripts/oracle/`: the reference, in Python and MPFR.
- The Rust crate 1.1.0, which says what the port had to carry, is at the tag `1.1.0`. It is not the reference: correct values
  come from the two accuracy gates ([ADR 008](../adr/008-two-gates-truth-and-bits.md)).

To add a module:

1. Write its truth from definitions and cited sources, and its Python model, before any Cyrius.
2. Run the truth gate on the model.
3. Write `src/<module>.cyr` from the model and append it to `[lib]`.
4. Add its golden rows, tests, benches, JSON round trips and range edges.
5. Run the cleanliness check in [CONTRIBUTING.md](../../CONTRIBUTING.md), then update `state.md` and the CHANGELOG.
