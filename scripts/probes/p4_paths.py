"""P4, the trajectories: what 1.1.0's documentation claims for its propagators, measured against __float128 (ADR 008).

    python3 -I -B scripts/probes/p4_paths.py .

The methods are the functionality, so nothing here is gated by K. Each claim is measured with the port's model against
quad_ref.py's integration of the same motion, and the probe fails if a claim is missed by more than a fifth:

- `encke`, `cowell` and `encke_rectified` on a 400 km orbit with J2 and drag, three days in 60 s steps;
- `osculating_to_mean`: what is left of the short-period swing over three orbits;
- `osculating_to_mean_brouwer`: the same over the 104 days of an apsidal turn, and the analytic propagation of a low orbit
  over a day.
"""
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))
import quad_ref as Q  # noqa: E402
from model import kepler, num, orbit, perturbation, propagate  # noqa: E402

MU, J2, RE = 3.986004418e14, perturbation.J2_EARTH, perturbation.R_EARTH
DAY = 86400.0
ATMOSPHERE = perturbation.AtmosphereParams(2.2, 0.02, 3e-12, 4e5, 6e4, RE)      # propagate.rs's test: drag in still air


def j2(p, _v, _t):
    return perturbation.j2_acceleration(p, MU, J2, RE)


def j2_drag(p, v, _t):
    a, b = perturbation.j2_acceleration(p, MU, J2, RE), perturbation.drag_acceleration(p, v, ATMOSPHERE)
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def miss(s, t):
    return math.dist(s.position, t[:3])


def job_encke(which):
    el = orbit.new(RE + 400e3, 0.0005, num.to_radians(51.6), 0.3, 0.5, 1.0)
    s0 = kepler.elements_to_state(el, MU)
    t = 3 * DAY
    truth = Q.orbit(s0.position, s0.velocity, [t], MU, J2, RE, (2.2, 0.02, 3e-12, 4e5, 6e4, 0.0))[0]
    if which == "two-body":
        return which, miss(propagate.kepler_to_state(el, MU, t), truth), 0
    if which == "cowell":
        return which, miss(propagate.cowell(s0, MU, t, 60.0, j2_drag), truth), 0
    if which == "encke":
        return which, miss(propagate.encke(el, MU, t, 60.0, j2_drag), truth), 0
    s, n = propagate.encke_rectified(el, MU, t, 60.0, j2_drag, which)
    return which, miss(s, truth), n


def spread(values):
    return max(values) - min(values)


def residue(ts, angles):
    """The peak-to-peak of an angle less its straight line."""
    un = []
    for x in angles:
        un.append(x if not un else un[-1] + math.remainder(x - un[-1], 2 * math.pi))
    n, mt, mv = len(ts), math.fsum(ts) / len(ts), math.fsum(un) / len(un)
    slope = math.fsum((t - mt) * (v - mv) for t, v in zip(ts, un)) / math.fsum((t - mt) ** 2 for t in ts)
    return spread([v - mv - slope * (t - mt) for t, v in zip(ts, un)]) if n else 0.0


def sampled(el, orbits, each, maps):
    """The osculating elements at `each` epochs an orbit, and each map's mean elements."""
    s0 = kepler.elements_to_state(el, MU)
    period = kepler.orbital_period(el.semi_major_axis, MU)
    ts = [period * k / each for k in range(orbits * each + 1)]
    osc = [kepler.state_to_elements(kepler.StateVector(s[:3], s[3:]), MU) for s in Q.orbit(s0.position, s0.velocity, ts, MU, J2, RE)]
    return ts, osc, [[m(o, MU, J2, RE) for o in osc] for m in maps]


def job_short(args):
    name, el = args
    _, osc, (mean,) = sampled(orbit.new(*el), 3, 120, [propagate.osculating_to_mean])
    return "short", name, [(spread([o[k] for o in osc]), spread([m[k] for m in mean])) for k in range(3)]


def job_brouwer(_):
    """104 days: the spread of e, i, Ω and ω, sample by sample and averaged over 11 orbits, for both maps."""
    orbits, each, block = 1254, 12, 11
    ts, _, means = sampled(orbit.new(8000e3, 0.1, num.to_radians(45.0), 0.5, 0.3, 0.0), orbits, each,
                           [propagate.osculating_to_mean, propagate.osculating_to_mean_brouwer])
    out = []
    for mean in means:
        raw = [spread([m[1] for m in mean]), spread([m[2] for m in mean])]
        size = block * each
        blocks = [mean[k:k + size] for k in range(0, len(mean) - size + 1, size)]
        times = [math.fsum(ts[k:k + size]) / size for k in range(0, len(mean) - size + 1, size)]

        def average(b, k):
            base = b[0][k]
            return base + math.fsum(math.remainder(m[k] - base, 2 * math.pi) for m in b) / len(b)
        out.append((raw, [spread([math.fsum(m[1] for m in b) / size for b in blocks]), spread([math.fsum(m[2] for m in b) / size for b in blocks]),
                          residue(times, [average(b, 3) for b in blocks]), residue(times, [average(b, 4) for b in blocks])]))
    return "brouwer", out


def job_leo(_):
    el = orbit.new(7000e3, 0.01, num.to_radians(51.6), 1.0, 0.5, 0.3)
    s0 = kepler.elements_to_state(el, MU)
    ts = [600.0 * k for k in range(145)]
    truth = Q.orbit(s0.position, s0.velocity, ts, MU, J2, RE)
    mean = propagate.osculating_to_mean_brouwer(el, MU, J2, RE)
    worst = two = 0.0
    for t, s in zip(ts, truth):
        o = propagate.mean_to_osculating(propagate.propagate_mean_elements(mean, MU, J2, RE, t), MU, J2, RE)
        worst = max(worst, miss(kepler.elements_to_state(o, MU), s))
        two = max(two, miss(propagate.kepler_to_state(el, MU, t), s))
    return "leo", worst, two


def main():
    Q.build()
    documented = {"two-body": 2122e3, "cowell": 19.0e3, "encke": 30.3e3, 1e-2: 160.0, 1e-3: 51.0, 1e-4: 7.4, 1e-5: 2.8}
    short = {"8000 km, e 0.1, 50°": ((8000e3, 0.1, num.to_radians(50.0), 0.5, 0.52, 0.0), (10.5, 7e-7, 3.4e-7)),
             "Molniya": ((26560e3, 0.7, num.to_radians(63.4), 0.5, 4.71, 0.0), (280.0, None, None))}
    with ProcessPoolExecutor(min(6, max(2, (os.cpu_count() or 4) // 2))) as pool:
        jobs = [pool.submit(job_brouwer, 0)] + [pool.submit(job_encke, w) for w in documented]
        jobs += [pool.submit(job_short, (n, v[0])) for n, v in short.items()] + [pool.submit(job_leo, 0)]
        got = [j.result() for j in jobs]
    ok = True

    def line(what, value, claim, unit):
        nonlocal ok
        ok &= claim is None or value <= 1.2 * claim
        print(f"  {what}: {value:.3g} {unit}" + ("" if claim is None else f" (documented {claim:.3g})"))
    print("400 km, J2 and drag, three days in 60 s steps, off the reference by:")
    for which, off, n in got[1:1 + len(documented)]:
        line(which if isinstance(which, str) else f"encke_rectified at {which:g}, {n} rectifications", off, documented[which], "m")
    for _, name, rows in (g for g in got if g[0] == "short"):
        print(f"osculating_to_mean over three orbits, {name}: peak to peak, after and (before)")
        for what, (before, after), claim in zip(("a, m", "e", "i, rad"), rows, short[name][1]):
            line(what, after, claim, f"({before:.3g})")
    print("104 days at 8000 km, e 0.1, 45°: peak to peak, Brouwer and short-period only")
    claims = ((7.9e-7, 4.2e-7), (1.0e-7, 3.1e-8, 8.7e-8, 1.1e-6))
    (raw_s, avg_s), (raw_b, avg_b) = got[0][1]
    for what, b, s, claim in zip(("e", "i"), raw_b, raw_s, claims[0]):
        line(f"{what}, each sample", b, claim, f"({s:.3g})")
    for what, b, s, claim in zip(("e", "i", "Ω", "ω"), avg_b, avg_s, claims[1]):
        line(f"{what}, over 11 orbits", b, claim, f"({s:.3g})")
    _, worst, two = got[-1]
    print("7000 km, e 0.01, 51.6°, one day by the mean elements:")
    line("at most", worst, 500.0, "m off")
    line("where two-body motion is", two, None, "m off")
    print("p4_paths: every documented figure holds to a fifth" if ok else "p4_paths: A CLAIM IS MISSED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
