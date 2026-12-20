# The bridges

A bridge is a bundle of its own that joins falak to another AGNOS library and answers what neither answers alone
([ADR 012](../adr/012-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Feature name | Adds | Stands on |
|---|---|---|---|
| `dist/falak-stellar.cyr` | `stellar` | a planet about a real star: its light, its transits, what it does to the star, and what the ageing star does to it | tara 2.1.1 |
| `dist/falak-physics.cyr` | `physics` | a world of rigid bodies that falls round a planet, with impetus's contacts and joints | impetus 2.0.0, its 3D bundle |

The thirteen `falak_bridge_*` functions are another thing: conversions between plain numbers, in the core, as 1.1.0 had them.

## Getting one

List the bridge after the core, and the library it stands on before both:

```toml
[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.1.1"
modules = ["dist/tara.cyr"]

[deps.falak]
git = "https://github.com/MacCracken/falak.git"
tag = "2.1.0"
modules = ["dist/falak.cyr", "dist/falak-stellar.cyr"]
```

For `physics` it is impetus, at tag `2.0.0` with `modules = ["dist/impetus-3d.cyr"]`, and `"dist/falak-physics.cyr"`. A program may use both.

Keep `dce = true` under `[build]`: it leaves out of your program what it never calls.

## stellar

```cyrius
var sun: TaraStar;
var earth: FalakOrbitalElements;
var zone: FalakHabitableZone;
var crossing: FalakTransit;
if (tara_star_sun(&sun, 0) != TARA_ERR_NONE) { return 1; }
if (falak_stellar_habitable_zone(&zone, &sun, 0) != FALAK_ERR_NONE) { return 1; }      # 0.95 to 1.68 au

# Edge on, as someone far away in the planet's plane sees it.
var edge_on: f64 = 90.0 * 0.017453292519943295;
if (falak_orbital_elements_new(&earth, FALAK_AU_METRES, 0.0167, edge_on, 0.0, 1.8, 0.0, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_stellar_transit(&crossing, &sun, &earth, 6378100.0, 0) != FALAK_ERR_NONE) { return 1; }
fmt_float(crossing.depth * 1000000.0, 0);                                              # 84
println(" ppm of the Sun's light");
```

| Function | Gives |
|---|---|
| `falak_stellar_habitable_zone` | the four limits of the zone in which a planet like the Earth keeps its water, for stars from 2600 to 7200 K |
| `falak_stellar_insolation` | the light a planet gets, in W/m², as the mean over its orbit in time |
| `falak_stellar_equilibrium_temperature` | its temperature by that light, for the share that it reflects |
| `falak_stellar_radial_velocity` | how fast the planet moves its star along the line of sight, now and at most |
| `falak_stellar_transit` | how much of the star the planet hides, for how long, how near the middle it passes, and what part of all observers see it |
| `falak_stellar_orbit_after_mass_loss` | the planet's orbit once the star has slowly lost some of its mass |
| `falak_stellar_engulfment` | the age at which the ageing star first reaches the planet; or how near it comes, and when |

- **A star** is tara's `TaraStar`: masses, radii and light in the Sun's units, temperature in kelvins. `falak_stellar_engulfment` takes its mass at
  birth and its metallicity instead, and follows tara's SSE model.
- **The sky.** For a transit and for the star's speed, the reference plane is that of the sky, and z points to the observer. An inclination
  of π/2 is an orbit edge on.
- **Tides are left out.** They pull a close planet in as a giant swells, so `falak_stellar_engulfment` says the latest that a planet can be safe. By
  it the Sun comes to two thirds of the Earth's distance and never arrives, and detailed models of the Sun with tides do take the Earth.
- **A star's edge is as bright as its middle** here. A real star is darker at its edge, so a transit is a little deeper in the middle than
  `depth` says, and less deep at its ends.

[planets.cyr](../examples/planets.cyr) does this for the Earth, Jupiter and two planets of other stars.

## physics

The origin of the world is its **anchor**, a point in free fall about the planet, such as a station's centre. The axes do not turn. So a body in the
world feels only what gravity at its place differs by from gravity at the anchor, some 10⁻⁴ m/s² fifty metres off, and falak gives it that at every step.

```cyrius
const MU_EARTH = 398600441800000.0;

var orbit: FalakOrbitalElements;
var state: FalakStateVector;
var station: FalakPhysicsAnchor;
if (falak_orbital_elements_new(&orbit, 6778000.0, 0.0002, 0.9, 0.3, 0.5, 0.0, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_elements_to_state(&state, &orbit, MU_EARTH, 0) != FALAK_ERR_NONE) { return 1; }
if (falak_physics_anchor(&station, &state, MU_EARTH, FALAK_J2_EARTH, FALAK_R_EARTH, 0) != FALAK_ERR_NONE) { return 1; }

var config: ImWorldConfig = ImWorldConfig_default();          # 1/60 s a step
config.gravity = ImVec3_zero();                               # the world falls with the station
var world: ImPhysicsWorld = ImPhysicsWorld_new(config);

var craft: ImBodyDesc = ImBodyDesc_default();
craft.position = ImVec3_new(30.0, 0.0, 0.0);
craft.linear_velocity = ImVec3_new(-0.05, 0.0, 0.0);
var body: FalakPhysicsBody;
memset(&body, 0, sizeof(FalakPhysicsBody));                   # a point: no moments of inertia, and no torque
body.handle = world.add_body(craft);
var t, hull = world.add_collider(body.handle, ImColliderDesc_new(ImColliderShape_ball(2.0)));

var code = FALAK_ERR_NONE;
var k = 0;
while (k < 600 && code == FALAK_ERR_NONE) {                   # ten seconds
    code = falak_physics_step(&world, &station, &body, 1, 0);
    k = k + 1;
}
world.free();
if (code != FALAK_ERR_NONE || is_ok(t) == 0) { return 1; }
```

| Function | Gives |
|---|---|
| `falak_physics_anchor` | an anchor, from a state about the planet; with the planet's oblateness if you give one |
| `falak_physics_step` | one step of the world, with gravity's pull on each body that you list, and the anchor moved along |
| `falak_physics_tide` | what a free body feels at a place of the world, in m/s² |
| `falak_physics_gradient_torque` | the torque by which gravity turns a long body towards the vertical |
| `falak_physics_to_world`, `falak_physics_from_world` | a state about the planet as a body's in the world, and back |
| `falak_physics_orbital_axes` | the directions up, along the track and north of the orbit, and how fast they turn |

- **The world's own gravity must be zero**, and its step shorter than half a second. impetus stops a body that has been slower than 1 cm/s for that
  long, which in orbit is a usual speed. In a shorter step none of the bodies in your list falls asleep.
- **List every body that moves freely**, once. A static or a kinematic one is yours to move. Give each its collider first: without one a body has no mass, and impetus does not
  move it.
- **The torque** needs the body's moments of inertia about its own x, y and z, which have to be its principal axes. impetus does not show the ones it has. Only
  how they compare counts: for a box of sides a, b and c they go as b² + c², a² + c² and a² + b².
- **At rest beside the station is a speed here**, since the axes do not turn with the orbit: at a place p it is the rate of `falak_physics_orbital_axes` times north × p.
- **impetus cuts speeds** to the world's `max_velocity`, 100 m/s unless you set it.
- **Left out**: drag, sunlight, and the Moon's and the Sun's pull, which differ little across a few kilometres, and the bulge's share of the torque.

[rendezvous.cyr](../examples/rendezvous.cyr) lets a craft drift to a station from a kilometre behind it.
