"""integration/soorat.rs: orbit paths, transfer trajectories and ground tracks for a renderer."""
from typing import NamedTuple

from . import ephemeris, frame, kepler, orbit, propagate
from .num import TAU, abs_, cos, div, ensure_finite, invalid, min_, powi, require_finite_vec3, shown, sin, sqrt, to_degrees


class OrbitPath(NamedTuple):
    points: list
    speeds: list
    period: float
    semi_major_axis: float
    eccentricity: float


class TransferTrajectory(NamedTuple):
    points: list
    burns: list
    total_delta_v: float
    transfer_time: float


class GroundTrack(NamedTuple):
    points: list
    altitudes: list
    orbit_numbers: list


def require_elliptical(eccentricity):
    if not eccentricity < 1.0:
        raise invalid(f"orbit path needs an elliptical orbit (e < 1), got e = {shown(eccentricity)}")


def orbit_path(elements, mu, num_points, eci):
    a, e = elements.semi_major_axis, elements.eccentricity
    require_elliptical(e)
    period = kepler.orbital_period(a, mu)
    orbit.new(*elements)                                                     # 1.1.0 draws a path of NaN from elements that are none
    points, speeds = [], []
    for i in range(num_points):
        true_anom = TAU * float(i) / float(num_points)
        r = kepler.radius_at_true_anomaly(a, e, true_anom)
        pqw = (r * cos(true_anom), r * sin(true_anom), 0.0)
        points.append(frame.perifocal_to_eci(pqw, elements.raan, elements.inclination, elements.argument_of_periapsis) if eci else pqw)
        speeds.append(kepler.vis_viva(r, a, mu))
    return OrbitPath(points, speeds, period, a, e)


def circular_departure_dv(pos, r, v_transfer, mu):
    v = v_transfer
    v_circ_mag = sqrt(div(mu, r))
    r_hat = (div(pos[0], r), div(pos[1], r), div(pos[2], r))
    h = (pos[1] * v[2] - pos[2] * v[1], pos[2] * v[0] - pos[0] * v[2], pos[0] * v[1] - pos[1] * v[0])
    h_mag = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2])
    v_mag = sqrt(powi(v[0], 2) + powi(v[1], 2) + powi(v[2], 2))
    if h_mag != h_mag or h_mag <= 1e-12 * r * v_mag:
        return abs_(v_mag - v_circ_mag)
    tangent = ((h[1] * r_hat[2] - h[2] * r_hat[1]) / h_mag, (h[2] * r_hat[0] - h[0] * r_hat[2]) / h_mag,
               (h[0] * r_hat[1] - h[1] * r_hat[0]) / h_mag)
    v_circ = (v_circ_mag * tangent[0], v_circ_mag * tangent[1], v_circ_mag * tangent[2])
    return sqrt(powi(v[0] - v_circ[0], 2) + powi(v[1] - v_circ[1], 2) + powi(v[2] - v_circ[2], 2))


def transfer_trajectory(r1, r2, solution, tof, mu, num_points):
    require_finite_vec3(r2, "transfer trajectory: r2")                       # 1.1.0 looks at neither, and gives a Δv of NaN
    require_finite_vec3(solution.v2, "transfer trajectory: v2")
    num_points = max(num_points, 2)
    dt_seg = tof / float(num_points - 1)
    dt_step = min_(dt_seg, 10.0)
    state = kepler.StateVector(r1, solution.v1)
    points = [state.position]
    for i in range(1, num_points):
        seg_time = min_(dt_seg, tof - float(i - 1) * dt_seg)
        state = propagate.two_body(state, mu, seg_time, dt_step)
        points.append(state.position)
    r1_mag = sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2])
    r2_mag = sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2])
    dv1 = circular_departure_dv(r1, r1_mag, solution.v1, mu)
    dv2 = circular_departure_dv(r2, r2_mag, solution.v2, mu)
    return TransferTrajectory(points, [(0, dv1), (num_points - 1, dv2)], ensure_finite(dv1 + dv2, "transfer trajectory"), tof)


def ground_track(elements, mu, epoch_jd, num_orbits, points_per_orbit):
    period = kepler.orbital_period(elements.semi_major_axis, mu)
    total_points = num_orbits * points_per_orbit
    total_time = period * float(num_orbits)
    dt = div(total_time, float(total_points))
    gmst0 = ephemeris.gmst(epoch_jd)
    points, altitudes, orbit_numbers = [], [], []
    for i in range(total_points):
        t = dt * float(i)
        state = propagate.kepler_to_state(elements, mu, t)                  # 1.1.0 goes by way of the true anomaly here too (A17)
        gmst_t = gmst0 + ephemeris.EARTH_ROTATION_RATE * t
        geo = frame.ecef_to_geodetic(frame.eci_to_ecef(state.position, gmst_t))
        points.append((to_degrees(geo.latitude), to_degrees(geo.longitude)))
        altitudes.append(geo.altitude / 1000.0)
        orbit_numbers.append(i // max(points_per_orbit, 1))
    return GroundTrack(points, altitudes, orbit_numbers)
