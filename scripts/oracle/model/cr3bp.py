"""cr3bp.rs: the circular restricted three-body problem in its rotating frame."""
from typing import NamedTuple

from .num import abs_, cbrt, div, invalid, shown, sqrt


class LagrangePoints(NamedTuple):
    l1: tuple
    l2: tuple
    l3: tuple
    l4: tuple
    l5: tuple


def lagrange_points(mu):
    if not (mu > 0.0 and mu <= 0.5):
        raise invalid(f"mass ratio must be in (0, 0.5], got {shown(mu)}")
    return LagrangePoints((find_collinear_l1(mu), 0.0, 0.0), (find_collinear_l2(mu), 0.0, 0.0), (find_collinear_l3(mu), 0.0, 0.0),
                          (0.5 - mu, sqrt(3.0) / 2.0, 0.0), (0.5 - mu, -sqrt(3.0) / 2.0, 0.0))


def jacobi_constant(state, mu):
    x, y, z, vx, vy, vz = state
    omega = pseudo_potential(x, y, z, mu)
    return 2.0 * omega - (vx * vx + vy * vy + vz * vz)


def pseudo_potential(x, y, z, mu):
    r1 = distance_to_m1(x, y, z, mu)
    r2 = distance_to_m2(x, y, z, mu)
    return 0.5 * (x * x + y * y) + div(1.0 - mu, r1) + div(mu, r2)


def zero_velocity_value(x, y, z, mu):
    return 2.0 * pseudo_potential(x, y, z, mu)


def equations_of_motion(state, mu):
    x, y, z, vx, vy, vz = state
    r1 = distance_to_m1(x, y, z, mu)
    r2 = distance_to_m2(x, y, z, mu)
    r1_3 = r1 * r1 * r1
    r2_3 = r2 * r2 * r2
    ax = 2.0 * vy + x - div((1.0 - mu) * (x + mu), r1_3) - div(mu * (x - 1.0 + mu), r2_3)
    ay = -2.0 * vx + y - div((1.0 - mu) * y, r1_3) - div(mu * y, r2_3)
    az = div(-(1.0 - mu) * z, r1_3) - div(mu * z, r2_3)
    return (vx, vy, vz, ax, ay, az)


def distance_to_m1(x, y, z, mu):
    return sqrt((x + mu) * (x + mu) + y * y + z * z)


def distance_to_m2(x, y, z, mu):
    return sqrt((x - 1.0 + mu) * (x - 1.0 + mu) + y * y + z * z)


def find_collinear_l1(mu):
    gamma = cbrt(mu / 3.0)
    for _ in range(50):
        x = 1.0 - mu - gamma
        f = collinear_force(x, mu)
        df = collinear_force_derivative(x, mu)
        if abs_(df) < 1e-30:
            break
        dx = f / df
        gamma += dx
        if abs_(dx) < 1e-14:
            break
    return 1.0 - mu - gamma


def find_collinear_l2(mu):
    gamma = cbrt(mu / 3.0)
    for _ in range(50):
        x = 1.0 - mu + gamma
        f = collinear_force(x, mu)
        df = collinear_force_derivative(x, mu)
        if abs_(df) < 1e-30:
            break
        dx = f / df
        gamma -= dx
        if abs_(dx) < 1e-14:
            break
    return 1.0 - mu + gamma


def find_collinear_l3(mu):
    x = -1.0 - 5.0 * mu / 12.0
    for _ in range(50):
        f = collinear_force(x, mu)
        df = collinear_force_derivative(x, mu)
        if abs_(df) < 1e-30:
            break
        dx = f / df
        x -= dx
        if abs_(dx) < 1e-14:
            break
    return x


def collinear_force(x, mu):
    d1 = x + mu
    d2 = x - 1.0 + mu
    r1 = abs_(d1)
    r2 = abs_(d2)
    if r1 < 1e-15 or r2 < 1e-15:
        return 0.0
    return x - (1.0 - mu) * d1 / (r1 * r1 * r1) - mu * d2 / (r2 * r2 * r2)


def collinear_force_derivative(x, mu):
    d1 = x + mu
    d2 = x - 1.0 + mu
    r1 = abs_(d1)
    r2 = abs_(d2)
    if r1 < 1e-15 or r2 < 1e-15:
        return 1.0
    r1_3 = r1 * r1 * r1
    r2_3 = r2 * r2 * r2
    return 1.0 - (1.0 - mu) * (1.0 / r1_3 - 3.0 * d1 * d1 / (r1_3 * r1 * r1)) - mu * (1.0 / r2_3 - 3.0 * d2 * d2 / (r2_3 * r2 * r2))
