"""nbody.rs: bodies and systems, direct and Barnes-Hut accelerations, leapfrog, RK4 and the adaptive integrator."""
from typing import NamedTuple

from .kepler import G
from .num import INFINITY, abs_, ceil, div, invalid, is_finite, max_, min_, powf, require_all_finite, require_finite, shown, signum, sqrt

BH_MAX_DEPTH = 64
ADAPTIVE_MAX_HALVINGS, ADAPTIVE_MIN_STEP, ADAPTIVE_SAFETY = 30, 1e-6, 0.9
EVOLVE_MAX_STEPS = 9007199254740992.0


class Body(NamedTuple):
    position: tuple
    velocity: tuple
    mass: float
    mu: object = None

    def gravitational_parameter(self):
        return G * self.mass if self.mu is None else self.mu

    def kinetic_energy(self):
        vx, vy, vz = self.velocity
        return 0.5 * self.mass * (vx * vx + vy * vy + vz * vz)


def validate_bodies(bodies):
    if not bodies:
        raise invalid("need at least 1 body")
    for i, b in enumerate(bodies):
        require_finite(b.mass, "nbody::System: body mass")
        if b.mass <= 0.0:
            raise invalid(f"body {i} has non-positive mass: {shown(b.mass)}")
        require_all_finite(b.position, "nbody::System: body position")
        require_all_finite(b.velocity, "nbody::System: body velocity")
        if b.mu is not None:
            require_finite(b.mu, "nbody::System: body mu")
            if b.mu <= 0.0:
                raise invalid(f"body {i} has non-positive gravitational parameter: {shown(b.mu)}")


def validate_softening_sq(softening_sq):
    require_finite(softening_sq, "nbody::System: softening squared")
    if softening_sq < 0.0:
        raise invalid(f"softening squared must be non-negative, got {shown(softening_sq)}")


class System:
    def __init__(self, bodies, softening):
        require_finite(softening, "nbody::System::new: softening")
        if softening < 0.0:
            raise invalid(f"softening must be non-negative, got {shown(softening)}")
        validate_bodies(bodies)
        softening_sq = softening * softening
        validate_softening_sq(softening_sq)
        self.pos, self.vel = [b.position for b in bodies], [b.velocity for b in bodies]
        self.mass, self.mus = [b.mass for b in bodies], [b.gravitational_parameter() for b in bodies]
        self.softening_sq = softening_sq

    def kinetic_energy(self):
        total = -0.0
        for m, (vx, vy, vz) in zip(self.mass, self.vel):
            total += 0.5 * m * (vx * vx + vy * vy + vz * vz)
        return total

    def potential_energy(self):
        n = len(self.pos)
        pe = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                dx, dy, dz = (self.pos[j][k] - self.pos[i][k] for k in range(3))
                r = sqrt(dx * dx + dy * dy + dz * dz + self.softening_sq)
                pe_ij = self.mus[i] * self.mass[j] + self.mus[j] * self.mass[i]
                pe -= div(pe_ij, 2.0 * r)
        return pe

    def total_energy(self):
        return self.kinetic_energy() + self.potential_energy()

    def centre_of_mass(self):
        total_mass = 0.0
        com = [0.0, 0.0, 0.0]
        for m, p in zip(self.mass, self.pos):
            total_mass += m
            for k in range(3):
                com[k] += m * p[k]
        return tuple(c / total_mass for c in com) if total_mass > 0.0 else tuple(com)


def compute_accelerations(system):
    n = len(system.pos)
    acc = [[0.0, 0.0, 0.0] for _ in range(n)]
    eps2 = system.softening_sq
    for i in range(n):
        for j in range(i + 1, n):
            p, q = system.pos[i], system.pos[j]
            dx, dy, dz = q[0] - p[0], q[1] - p[1], q[2] - p[2]
            r2 = dx * dx + dy * dy + dz * dz + eps2
            r = sqrt(r2)
            r3 = r2 * r
            fac_j = div(system.mus[j], r3)
            fac_i = div(system.mus[i], r3)
            a, b = acc[i], acc[j]
            a[0] += fac_j * dx
            a[1] += fac_j * dy
            a[2] += fac_j * dz
            b[0] -= fac_i * dx
            b[1] -= fac_i * dy
            b[2] -= fac_i * dz
    return [tuple(a) for a in acc]


# ── Barnes-Hut ──────────────────────────────────────────────────────────────────────────────────────────────────────

class OctreeNode:
    def __init__(self, centre, half_width):
        self.com, self.total_mu, self.half_width, self.centre = (0.0, 0.0, 0.0), 0.0, half_width, centre
        self.children, self.body_index, self.bucket, self.barnes_radius_sq = [None] * 8, None, [], INFINITY

    def octant(self, pos):
        return sum(1 << k for k in range(3) if pos[k] >= self.centre[k])

    def child_centre(self, octant):
        qw = self.half_width * 0.5
        return tuple(self.centre[k] + (qw if octant >> k & 1 else -qw) for k in range(3))

    def accumulate(self, pos, mu):
        new_total = self.total_mu + mu
        if self.total_mu == 0.0 or new_total == 0.0:
            self.com = pos
        else:
            self.com = tuple((c * self.total_mu + p * mu) / new_total for c, p in zip(self.com, pos))
        self.total_mu = new_total

    def insert(self, idx, system, depth):
        pos = system.pos[idx]
        self.accumulate(pos, system.mus[idx])
        if self.body_index is not None:
            first = self.body_index
            if depth >= BH_MAX_DEPTH or system.pos[first] == pos:
                self.bucket.append(idx)
                return
            self.body_index = None
            moved, self.bucket = self.bucket, []
            self.insert_into_child(first, system, depth)
            for m in moved:
                self.insert_into_child(m, system, depth)
        elif all(c is None for c in self.children):
            self.body_index = idx
            return
        self.insert_into_child(idx, system, depth)

    def insert_into_child(self, idx, system, depth):
        octant = self.octant(system.pos[idx])
        if self.children[octant] is None:
            self.children[octant] = OctreeNode(self.child_centre(octant), self.half_width * 0.5)
        self.children[octant].insert(idx, system, depth + 1)

    def add_acceleration(self, system, query, contains_query, barnes, theta_sq, acc):
        pos = system.pos[query]
        if self.body_index is not None:
            for j in [self.body_index, *self.bucket]:
                if j != query:
                    a = point_acceleration(pos, system.pos[j], system.mus[j], system.softening_sq)
                    for k in range(3):
                        acc[k] += a[k]
            return
        if not contains_query:
            dx, dy, dz = self.com[0] - pos[0], self.com[1] - pos[1], self.com[2] - pos[2]
            dist_sq = dx * dx + dy * dy + dz * dz + system.softening_sq
            if barnes:
                far = dist_sq > self.barnes_radius_sq
            else:
                cell_size = 2.0 * self.half_width
                far = cell_size * cell_size < theta_sq * dist_sq
            if far:
                a = point_acceleration(pos, self.com, self.total_mu, system.softening_sq)
                for k in range(3):
                    acc[k] += a[k]
                return
        query_oct = self.octant(pos)
        for octant, child in enumerate(self.children):
            if child is not None:
                child.add_acceleration(system, query, contains_query and octant == query_oct, barnes, theta_sq, acc)

    def set_barnes_radius(self, abs_theta):
        if self.body_index is not None:
            return
        dx, dy, dz = (self.com[k] - self.centre[k] for k in range(3))
        delta = sqrt(dx * dx + dy * dy + dz * dz)
        radius = div(2.0 * self.half_width, abs_theta) + delta
        self.barnes_radius_sq = radius * radius
        for child in self.children:
            if child is not None:
                child.set_barnes_radius(abs_theta)


def point_acceleration(pos, source, mu, softening_sq):
    dx = source[0] - pos[0]
    dy = source[1] - pos[1]
    dz = source[2] - pos[2]
    r2 = dx * dx + dy * dy + dz * dz + softening_sq
    r = sqrt(r2)
    r3 = r2 * r
    fac = div(mu, r3)
    return (fac * dx, fac * dy, fac * dz)


def compute_accelerations_barnes_hut(system, theta, barnes=False):
    n = len(system.pos)
    if n <= 1:
        return [(0.0, 0.0, 0.0)] * n
    lo, hi = list(system.pos[0]), list(system.pos[0])
    for p in system.pos[1:]:
        for k in range(3):
            lo[k] = min_(lo[k], p[k])
            hi[k] = max_(hi[k], p[k])
    centre = tuple((lo[k] + hi[k]) * 0.5 for k in range(3))
    half_width = max_(max_(hi[0] - lo[0], max_(hi[1] - lo[1], hi[2] - lo[2])) * 0.5, 1.0)
    root = OctreeNode(centre, half_width)
    for i in range(n):
        root.insert(i, system, 0)
    if barnes:
        root.set_barnes_radius(abs_(theta))
    theta_sq = theta * theta
    out = []
    for i in range(n):
        acc = [0.0, 0.0, 0.0]
        root.add_acceleration(system, i, True, barnes, theta_sq, acc)
        out.append(tuple(acc))
    return out


# ── integrators ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _axpy(a, s, b):
    return tuple(x + s * y for x, y in zip(a, b))


def step_leapfrog(system, dt):
    half_dt = 0.5 * dt
    system.vel = [_axpy(v, half_dt, a) for v, a in zip(system.vel, compute_accelerations(system))]
    system.pos = [_axpy(p, dt, v) for p, v in zip(system.pos, system.vel)]
    system.vel = [_axpy(v, half_dt, a) for v, a in zip(system.vel, compute_accelerations(system))]


def step_rk4(system, dt):
    pos0, vel0 = system.pos, system.vel
    kx, kv = [vel0], [compute_accelerations(system)]
    for c in (0.5, 0.5, 1.0):
        h = c * dt                                                   # 1.0·dt is dt, as 1.1.0 writes it
        system.pos = [_axpy(p, h, k) for p, k in zip(pos0, kx[-1])]
        system.vel = [_axpy(v, h, k) for v, k in zip(vel0, kv[-1])]
        kv.append(compute_accelerations(system))
        kx.append(system.vel)
    dt6 = dt / 6.0

    def combine(x0, k):
        return [tuple(x0[i][c] + dt6 * (k[0][i][c] + 2.0 * k[1][i][c] + 2.0 * k[2][i][c] + k[3][i][c]) for c in range(3))
                for i in range(len(x0))]
    system.pos, system.vel = combine(pos0, kx), combine(vel0, kv)


def options_valid(abs_tol, rel_tol):
    return is_finite(abs_tol) and is_finite(rel_tol) and abs_tol >= 0.0 and rel_tol >= 0.0 and (abs_tol > 0.0 or rel_tol > 0.0)


def _finite(system):
    return all(is_finite(x) for v in system.pos + system.vel for x in v)


def step_adaptive_with(system, dt, abs_tol, rel_tol=0.0, extrapolate=False):
    if not is_finite(dt) or dt == 0.0 or not options_valid(abs_tol, rel_tol):
        return (0.0, dt)
    sign = signum(dt)
    requested = abs_(dt)
    min_step = min_(requested, max_(requested / float(1 << ADAPTIVE_MAX_HALVINGS), ADAPTIVE_MIN_STEP))
    pos0, vel0 = system.pos, system.vel
    h = requested
    for attempt in range(ADAPTIVE_MAX_HALVINGS + 1):
        at_floor = h <= min_step or attempt == ADAPTIVE_MAX_HALVINGS
        step_rk4(system, sign * h)
        finite = _finite(system)
        full_pos, full_vel = system.pos, system.vel
        system.pos, system.vel = pos0, vel0
        step_rk4(system, sign * 0.5 * h)
        step_rk4(system, sign * 0.5 * h)
        finite = finite and _finite(system)
        within, worst_ratio, worst_err, worst_scale = True, 0.0, 0.0, abs_tol
        for b, fp in zip(system.pos, full_pos):
            for x2, x1 in zip(b, fp):
                err = abs_(x2 - x1)
                scale = abs_tol + rel_tol * max_(abs_(x1), abs_(x2))
                within = within and err <= scale
                if err > 0.0:
                    ratio = div(err, scale)
                    if ratio > worst_ratio or (ratio == worst_ratio and err > worst_err):
                        worst_ratio, worst_err, worst_scale = ratio, err, scale
        if finite and (within or at_floor):
            if extrapolate:
                system.pos = [tuple(x2 + (x2 - x1) / 15.0 for x2, x1 in zip(b, f)) for b, f in zip(system.pos, full_pos)]
                system.vel = [tuple(x2 + (x2 - x1) / 15.0 for x2, x1 in zip(b, f)) for b, f in zip(system.vel, full_vel)]
                finite = _finite(system)
            if finite:
                proposal = ADAPTIVE_SAFETY * h * powf(worst_scale / worst_err, 0.2) if worst_err > 0.0 else 2.0 * h
                nxt = max_(min_(max_(proposal, 0.1 * h), 2.0 * h), min_step)
                return (sign * h, sign * nxt)
        system.pos, system.vel = pos0, vel0
        if at_floor:
            break
        h = max_(0.5 * h, min_step)
    return (0.0, dt)


def evolve(system, total_time, dt, integrator):
    require_finite(dt, "nbody::evolve: dt")
    require_finite(total_time, "nbody::evolve: total_time")
    if dt <= 0.0:
        raise invalid(f"time step must be positive, got {shown(dt)}")
    if total_time < 0.0:
        raise invalid(f"total time must be non-negative, got {shown(total_time)}")
    steps_f = ceil(total_time / dt)
    if steps_f > EVOLVE_MAX_STEPS:
        raise invalid(f"total_time / dt = {shown(steps_f)} steps is too many to integrate")
    step_fn = {"Leapfrog": step_leapfrog, "Rk4": step_rk4}[integrator]
    for k in range(int(steps_f)):
        step_dt = min_(dt, total_time - float(k) * dt)
        if step_dt > 0.0:
            step_fn(system, step_dt)
