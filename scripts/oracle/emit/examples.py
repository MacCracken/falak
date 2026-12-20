"""What the examples print (docs/examples/*.expected): 1.1.0's five, examples/*.rs, transcribed on the accurate models, and the bridges' own.

Python's `f` format rounds a double's exact value half to even, as Rust's does. Rust's `{:.4e}` has neither a plus sign nor a leading zero in its
exponent. One thing is put right: hohmann_transfer.rs gives propellant_mass_fraction the exhaust speed where the function takes the specific impulse.
"""
import math

from model import cr3bp, ephemeris, kepler, maneuver, nbody, orbit, perturbation, physics, propagate, stellar, transfer
from model.num import asin, atan2, cos, floor, sin, sqrt, to_degrees, to_radians

MU_EARTH = 3.986004418e14


def power(x, places):
    """Rust's `{:.placese}`."""
    mantissa, exponent = f"{x:.{places}e}".split("e")
    return f"{mantissa}e{int(exponent)}"


def lagrange_points():
    mu, out = 0.012150585, ["=== Earth-Moon Lagrange Points (synodic frame) ==="]
    points = cr3bp.lagrange_points(mu)
    for k, p in enumerate(points, 1):
        out.append(f"L{k}: ({p[0]:+.6f}, {p[1]:+.6f})  C_J = {cr3bp.jacobi_constant((*p, 0.0, 0.0, 0.0), mu):.6f}")
    limit = cr3bp.zero_velocity_value(*points[0], mu)
    return out + ["", f"Zero-velocity surface at L1: 2*Omega = {limit:.6f}", f"Particles with C_J > {limit:.4f} cannot cross between Earth and Moon."]


def hohmann_transfer():
    low, high, isp = perturbation.R_EARTH + 400e3, 42164e3, 300.0
    t = transfer.hohmann(low, high, MU_EARTH)
    burns = [maneuver.burn_magnitude(dv, 0.0, 0.0) for dv in (t.delta_v1, t.delta_v2)]
    b = transfer.bi_elliptic(low, high, high * 3.0, MU_EARTH)
    word = "cheaper" if b.total_delta_v < t.total_delta_v else "more expensive"
    turn = transfer.plane_change(sqrt(MU_EARTH / high), to_radians(28.5))
    return ["=== LEO → GEO Hohmann Transfer ===", f"Δv₁ (departure burn):  {t.delta_v1:.1f} m/s", f"Δv₂ (arrival burn):    {t.delta_v2:.1f} m/s",
            f"Total Δv:              {t.total_delta_v:.1f} m/s", f"Transfer time:         {t.time_of_flight / 3600.0:.1f} hours",
            "", f"Maneuver plan: {len(burns)} burns, total Δv = {maneuver.total_delta_v(burns):.1f} m/s",
            "", f"With Isp = {isp:.0f} s: propellant = {maneuver.propellant_mass_fraction(t.total_delta_v, isp) * 100.0:.1f}% of initial mass",
            "", f"=== Bi-Elliptic (r_int = {high * 3.0 / 1e3:.0f} km) ===", f"Total Δv:      {b.total_delta_v:.1f} m/s",
            f"Transfer time: {b.time_of_flight / 3600.0:.1f} hours", f"Bi-elliptic is {word} than Hohmann by {abs(b.total_delta_v - t.total_delta_v):.1f} m/s",
            "", "=== GEO Plane Change (28.5°) ===", f"Δv = {turn.delta_v:.1f} m/s"]


def nbody_simulation():
    mu_sun, au, year = 1.3271244e20, 1.496e11, 365.25 * 86400.0
    v = sqrt(mu_sun / au)
    still = (0.0, 0.0, 0.0)
    bodies = [nbody.Body(still, still, 1.989e30, mu_sun), nbody.Body((au, 0.0, 0.0), (0.0, v, 0.0), 5.972e24, MU_EARTH),
              nbody.Body((au + 3.844e8, 0.0, 0.0), (0.0, v + sqrt(MU_EARTH / 3.844e8), 0.0), 7.342e22, 4.9028e12)]
    s = nbody.System(bodies, 0.0)
    before = s.total_energy()
    nbody.evolve(s, year, 3600.0, "Leapfrog")
    after = s.total_energy()
    return ["=== Sun-Earth-Moon N-Body (1 year, leapfrog) ===", f"Initial energy: {power(before, 6)} J", f"Final energy:   {power(after, 6)} J",
            f"Relative drift: {power(abs((after - before) / before), 2)}", f"Earth final pos: ({power(s.pos[1][0], 4)}, {power(s.pos[1][1], 4)}) m"]


def orbit_propagation():
    body, j2 = perturbation.R_EARTH, perturbation.J2_EARTH
    a, tilt = body + 400e3, to_radians(51.6)
    el = orbit.new(a, 0.001, tilt, 0.0, 0.0, 0.0)
    period = kepler.orbital_period(a, MU_EARTH)
    start = kepler.elements_to_state(el, MU_EARTH)
    half = propagate.kepler(el, MU_EARTH, period / 2.0)
    x, y, z = propagate.cowell(start, MU_EARTH, period, 10.0, lambda r, v, t: perturbation.j2_acceleration(r, MU_EARTH, j2, body)).position
    node, periapsis = perturbation.j2_secular_rates(a, 0.001, tilt, MU_EARTH, j2, body)
    return [f"Orbital period: {period / 60.0:.1f} min", f"Circular velocity: {kepler.vis_viva(a, a, MU_EARTH):.1f} m/s",
            "Initial position: [" + ", ".join(f"{c:.0f}" for c in start.position) + "] m",
            f"After half orbit, true anomaly: {to_degrees(half.true_anomaly):.2f}°",
            f"After 1 orbit (J2): altitude = {(sqrt(x * x + y * y + z * z) - body) / 1e3:.1f} km",
            f"RAAN drift: {to_degrees(node) * 86400.0:.4f}°/day", f"Arg periapsis drift: {to_degrees(periapsis) * 86400.0:.4f}°/day"]


def sun(jd):
    """The Sun's right ascension and declination, as the example has them."""
    longitude, tilt = ephemeris.planetary_position("Earth", jd).longitude + math.pi, to_radians(23.44)
    return atan2(sin(longitude) * cos(tilt), cos(longitude)), asin(sin(tilt) * sin(longitude))


def celestial_events():
    jd, out = ephemeris.calendar_to_jd(2000, 1, 1.5), ["=== Planetary Positions at J2000 ==="]
    for name in ("Mercury", "Venus", "Mars", "Jupiter"):
        p = ephemeris.planetary_position(name, jd)
        out.append(f"{name:8}: lon = {to_degrees(p.longitude):6.2f} deg, dist = {p.distance:.3f} AU")
    shadow = ephemeris.eclipse_cylindrical((-(6378137.0 + 400e3), 0.0, 0.0), (1.496e11, 0.0, 0.0), 6378137.0)
    out += ["", "=== Eclipse Check (ISS night side) ===", f"State: {shadow.state.lower()}, shadow fraction: {shadow.shadow_fraction:.2f}"]
    day = ephemeris.calendar_to_jd(2025, 6, 21.0)
    london = lambda at: ephemeris.rise_transit_set(day, *sun(at), to_radians(51.5), to_radians(0.0), to_radians(-0.8333))
    out += ["", "=== Sun Rise/Set — London, 2025-06-21 ==="]
    first = london(day)
    for what, event in (("Sunrise:  ~", "rise"), ("Sunset:   ~", "set")):
        d = ephemeris.jd_to_calendar(getattr(london(getattr(first, event)), event))[2]
        hours = (d - floor(d)) * 24.0
        out.append(f"{what}{floor(hours):02.0f}:{floor((hours - floor(hours)) * 60.0):02.0f} UT")
    return out



def planets():
    au = stellar.AU
    zone = lambda name, t, light: (lambda z: f"{name}: habitable from {z.runaway_greenhouse / au:.3f} to {z.maximum_greenhouse / au:.3f} au")(stellar.habitable_zone(t, light))
    out = [zone("the Sun", 5772.0, 1.0), zone("Kepler-186", 3755.0, 0.047), "", "planet       warmth     star moves     hidden    for       seen by"]
    sun, hd, trappist = (1.0, 1.0, 1.0), (1.119, 1.155, 1.62), (0.0898, 0.1192, 0.000553)
    for name, (mass, radius, light), a, e, tilt, size, weight in (
            ("the Earth", sun, 1.0, 0.0167, 90.0, 6378100.0, 5.9722e24), ("Jupiter", sun, 5.2026, 0.0485, 90.0, 71492000.0, 1.89813e27),
            ("HD 209458 b", hd, 0.04707, 0.0, 86.71, 97157628.0, 1.30021905e27), ("TRAPPIST-1 e", trappist, 0.02925, 0.005, 89.79, 5867852.0, 4.1327624e24)):
        el = orbit.new(a * au, e, to_radians(tilt), 0.0, 0.0, 0.0)
        t, v = stellar.transit(mass, radius, el, size), stellar.radial_velocity(mass, el, weight)
        out.append(f"{name:12}{stellar.equilibrium_temperature(light, el, 0.3):7.0f} K {v[1]:8.2f} m/s {t.depth * 1000000.0:7.0f} ppm {t.duration / 3600.0:6.2f} h {t.probability * 100.0:6.2f} %")
    later = stellar.orbit_after_mass_loss(orbit.new(au, 0.0167, 0.0, 0.0, 0.0, 0.0), 1.0, 0.54)
    return out + ["", f"the Earth about the Sun as a white dwarf: {later.semi_major_axis / au:.2f} au"]


def rendezvous():
    el = orbit.new(6778000.0, 0.0002, to_radians(51.6), 0.3, 0.5, 0.0)
    s = kepler.elements_to_state(el, MU_EARTH)
    station = physics.anchor(s.position, s.velocity, MU_EARTH, perturbation.J2_EARTH, perturbation.R_EARTH)
    axes = physics.orbital_axes(station)
    up, p = 1000.0 * axes.rate, tuple(-1000.0 * c for c in axes.along)
    v = tuple(up * a + -0.06 * b for a, b in zip(axes.radial, axes.along))
    dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    out = []
    for k in range(22201):
        if k % 2400 == 0 or k == 22200:
            axes = physics.orbital_axes(station)
            out.append(f"{0.25 * k / 60.0:5.1f} min {dot(p, axes.along):8.1f} m ahead {dot(p, axes.radial):7.1f} m up")
        station, p, v = physics.free_step(station, p, v, 0.25)
    return out


NAMES = ("celestial_events", "hohmann_transfer", "lagrange_points", "nbody_simulation", "orbit_propagation", "planets", "rendezvous")


def text(name):
    return "\n".join(globals()[name]()) + "\n"
