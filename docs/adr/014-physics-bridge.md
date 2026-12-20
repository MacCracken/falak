# 014 — The physics bridge: a rigid-body world in orbit

**Status**: Accepted (the maintainer, 2026-12-20: "Accept all")
**Date**: 2026-12-20

## Context

impetus moves rigid bodies, with contacts and joints, in a world of some metres to kilometres. falak moves things about a planet. Two craft that meet, dock or tumble in orbit need both: the world has to fall round the planet, and its bodies have
to feel what differs from place to place in it. Three things about impetus decide how:

- Its step is semi-implicit Euler: the speed first, then the place. A force given for the step leaves a chaser 1.5 m off after one turn in 1 s steps. Half of the pull before the step and half after it, which is the leapfrog
  falak's N-body systems use, leaves it 2.4 mm off.
- Its gravity is one vector for the whole world. What bodies in orbit feel is different for each, and some 10⁻⁴ m/s² at 50 m.
- It puts to sleep a body that is slower than 1 cm/s for half a second, and drops its velocity. In orbit that is a normal speed.

## Decision

`src/physics.cyr`, on impetus 2.0.0's 3D bundle, as `dist/falak-physics.cyr`: the name that 1.1.0 reserved.

**The world is centred on an anchor in free fall, and its axes do not turn.** So there is no force but the difference of gravity between a body's place and the anchor's, which falak works out without losing its digits (Battin's form, ADR 007 row
A19). In axes that turn with the orbit, contacts, joints and spins would need forces that impetus does not know of. The turning axes are there to read places in.

| Function | Gives |
|---|---|
| `falak_physics_anchor` | an anchor, from a state in orbit and μ; with the oblateness J2 if wanted |
| `falak_physics_tide` | what a free body feels at a place of the world (m/s²) |
| `falak_physics_gradient_torque` | the torque that gravity's difference across a body puts on it, for its moments of inertia and attitude |
| `falak_physics_step` | one step of the world: half the pull, impetus's step with its contacts and joints, the anchor moved along its orbit, and the other half. A body that fell asleep keeps its velocity |
| `falak_physics_to_world`, `falak_physics_from_world` | a state about the planet as a body's in the world, and back |
| `falak_physics_orbital_axes` | the radial, along-track and normal axes there, in the world's |

**How it was built** (2026-12-20), where that differs from the table or says more:

- **No body falls asleep**, rather than waking with its velocity kept. impetus drops the velocity after the contacts have changed it and does not show what it was, so that nobody could give it back. But it counts a body's slow half
  second anew whenever the body is given its state, which the bridge does twice a step. So the step has to be shorter than half a second, and `falak_physics_step` refuses a longer one.
- The bodies that gravity is to pull are a list that the caller gives, `FalakPhysicsBody`, with each one's moments of inertia. impetus has no public way to go through a world's bodies.
- A world with a gravity of its own is refused. A refusal leaves the world and the anchor as they were. Only a body that the step itself sends past f64's range, or to the planet's centre, is reported after they have moved.
- The bulge's part of the tide is split as Battin splits the central body's, so that it keeps its digits a millimetre from the anchor too.
- The directions come with the rate at which they turn.

It moves bodies by impetus's public `get_body_state` and `set_body_state`, which need no mass. The moments of inertia are the caller's to give, since impetus does not show them; without them a body is a point and feels no torque.

**Checked against** two separate orbits by `falak_propagate_kepler_to_state`, the 2 to 1 ellipse of the Clohessy–Wiltshire equations, the period at which a long body swings about the vertical, 1/√3 of the orbit's, and a collision, whose momentum has to come
out whole.

## Alternatives considered

- **Axes that turn with the orbit** (Hill's). The forces they need depend on the velocity, so the step would no longer keep the energy.
- **Forces through `apply_force`.** They hold for a whole step, which is the 1.5 m above, and need the mass.
- **The 2D bundle.** An orbit's plane would do for it, but attitude and the normal direction are what a meeting is about. It can follow if a consumer asks.
- **Drag and sunlight on a body's faces.** falak has both for a point. By faces they need a shape, which impetus keeps to itself.
