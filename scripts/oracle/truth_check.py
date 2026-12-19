"""Probe P4 and the truth gate: the model of every function against its exact value (ADR 008, port plan §3.1).

    python3 -I -B scripts/oracle/truth_check.py .                  # every case; exit 1 if a row is past K
    python3 -I -B scripts/oracle/truth_check.py . --rows 200       # fewer or more rows a case (default 1500, by cost)
    python3 -I -B scripts/oracle/truth_check.py . --only kepler    # the cases whose names hold this
    python3 -I -B scripts/oracle/truth_check.py . --worst          # each case's worst arguments too
    python3 -I -B scripts/oracle/truth_check.py . --old            # 1.1.0's own formulas, where the port's differ

A row's figure is |model − exact| / (1 ulp of the exact value + the input spread), the spread being how far the exact value
moves when each input moves by half an ulp, summed over the inputs. A position, velocity, acceleration or force is measured
as a vector, since its axes are a convention. An angle is a point of the circle, so its ulp is never finer than that of π.
ADR 008 fixes the largest figure allowed, K.
"""
import argparse
import math
import os
import random
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from model.num import FalakError  # noqa: E402
from truth import cases as C  # noqa: E402
from truth import real as T  # noqa: E402

K = 16.0
CASES = {c.name: c for c in C.CASES}
SIDEREAL_DAY = 1 / 1.002737909350795


def as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


def gap(kind, a, b):
    """|a − b| as a Real; an angle's modulo a turn, a time of day's modulo a sidereal day, a vector's as a vector."""
    if kind == "v":
        return T.norm([T.Real(x) - T.Real(y) for x, y in zip(a, b)])
    d = T.Real(a) - T.Real(b)
    if kind == "a":
        d = T.wrap(d)
    elif kind == "d":
        day = T.Real(SIDEREAL_DAY)
        d = T.mod(d + day / 2, day) - day / 2
    return abs(d)


def unit(kind, value):
    """One ulp of a result: of a vector's length, and of an angle no finer than π's, since 0 and 2π are one direction."""
    if kind == "v":
        return math.ulp(float(T.norm([T.Real(x) for x in value])))
    if kind == "a":
        return math.ulp(max(abs(float(T.wrap(T.Real(value)))), math.pi))
    return math.ulp(float(value))


def group(kinds, values):
    """The outputs with each vector's three components as one."""
    out, k = [], 0
    while k < len(values):
        if kinds[k] == "v":
            out.append(("v", list(values[k:k + 3])))
            k += 3
        else:
            out.append((kinds[k], values[k]))
            k += 1
    return out


def figure(case, args, model):
    """(worst figure, its output's index, the error there, the exact value there), or why the row has none."""
    try:
        got = as_list(model(*args))
        ctx = [case.prepare(*args)] if case.prepare and not case.exact_prepare else []
    except FalakError as e:
        return f"error {e.kind}"
    kinds = case.kinds[1:] * len(got) if case.kinds[0] == "*" else case.kinds
    with T.wide_range():
        if case.exact_prepare:
            ctx = [case.prepare(*args)]

        def truth(values):
            out = as_list(case.truth(*values, *ctx))
            if len(out) != len(got):
                raise ArithmeticError(f"outputs {len(got)} and {len(out)}")
            return [v for _, v in group(kinds, out)]
        with T.holding(None) as held:
            exact = truth(args)
            count = held["count"]
        pairs = group(kinds, got)
        for k, (kind, g) in enumerate(pairs):
            if (exact[k] is None) != (g is None):
                return f"presence of output {k}: {g!r} and {exact[k]!r}"
            if kind == "s" and exact[k] != g:
                return f"state {g} and {exact[k]}"
        spread = [T.Real(0) for _ in pairs]

        def add(at):
            """Adds what one quantity's half ulp moves: up, or down for an output that is not defined there."""
            left = [k for k, (kind, _) in enumerate(pairs) if kind in "radv" and exact[k] is not None]
            for sign in (1, -1):
                if not left:
                    return
                try:
                    other = at(sign)
                except ArithmeticError:
                    continue
                undone = []
                for k in left:
                    move = gap(pairs[k][0], other[k], exact[k]) if other[k] is not None else None
                    if move is None or move.is_nan():
                        undone.append(k)
                    else:
                        spread[k] = spread[k] + move
                left = undone
        for n, x in enumerate(args):
            if isinstance(x, float) and x != 0.0 and not (n == case.e_at and x == 1.0):
                half = T.Real(math.ulp(x)) / 2
                add(lambda sign, n=n, x=x, half=half: truth((*args[:n], T.Real(x) + sign * half, *args[n + 1:])))
        for n in range(count):
            def held_at(sign, n=n):
                with T.holding((n, sign)):
                    return truth(args)
            add(held_at)
        worst = (-1.0, 0, 0.0, 0.0)
        for k, (kind, g) in enumerate(pairs):
            if kind not in "radv" or exact[k] is None:
                continue
            if kind != "v" and (exact[k].is_nan() or math.isnan(g)):
                if exact[k].is_nan() != math.isnan(g):
                    return f"NaN in output {k}: {g!r} and {float(exact[k])!r}"
                continue
            value = exact[k] + args[0] if kind == "d" else exact[k]
            err = gap(kind, g, value)
            f = float(err / (T.Real(unit(kind, value)) + spread[k]))
            if not f <= worst[0]:
                worst = (f, k, float(err), float(T.norm(value) if kind == "v" else value))
        return worst


def job(name, seed, n, old):
    case, began = CASES[name], time.process_time()
    rng = random.Random(zlib.crc32(name.encode()) * 1000 + seed)
    model = case.old if old else case.model
    out, refused = [], {}
    rows = [tuple(e) for e in case.edges] if seed == 0 else []
    for _ in range(n):
        rows.append(tuple(case.sample(rng)))
    for args in rows:
        try:
            f = figure(case, args, model)
        except ArithmeticError as e:
            f = f"the truth failed: {e}"
        if isinstance(f, str):
            refused.setdefault(f, []).append(args)
        else:
            out.append((*f, args))
    out.sort(key=lambda r: -r[0])
    return name, [r[0] for r in out], out[:3], {k: (len(v), v[0]) for k, v in refused.items()}, time.process_time() - began


def main(argv):
    p = argparse.ArgumentParser(prog="truth_check.py")
    p.add_argument("root")
    p.add_argument("--rows", type=int, default=1500)
    p.add_argument("--only", default="")
    p.add_argument("--worst", action="store_true")
    p.add_argument("--old", action="store_true")
    p.add_argument("--times", action="store_true")
    p.add_argument("--workers", type=int, default=max(2, (os.cpu_count() or 4) - 2))
    a = p.parse_args(argv[1:])
    names = [c.name for c in C.CASES if a.only in c.name and (not a.old or c.old)]
    jobs = []
    for name in names:
        n = max(60, a.rows // CASES[name].cost)
        parts = max(1, min(12, n * CASES[name].cost // 250))
        jobs += [(name, s, n // parts, a.old) for s in range(parts)]
    jobs.sort(key=lambda j: -CASES[j[0]].cost)
    got, spent = {n: ([], [], {}) for n in names}, dict.fromkeys(names, 0.0)
    with ProcessPoolExecutor(a.workers) as pool:
        for name, figures, worst, refused, cpu in pool.map(job, *zip(*jobs)):
            spent[name] += cpu
            got[name][0].extend(figures)
            got[name][1].extend(worst)
            for k, (n, ex) in refused.items():
                got[name][2][k] = (got[name][2].get(k, (0, ex))[0] + n, ex)
    bad = rows = 0
    print(f"{'case':44} {'rows':>6} {'median':>7} {'99 %':>8} {'worst':>9}  worst output, its error and value")
    for name in names:
        figures, worst, refused = got[name]
        figures.sort()
        worst.sort(key=lambda r: -r[0])
        rows += len(figures)
        odd = {k: v for k, v in refused.items() if not k.startswith("error")}
        if not figures:
            print(f"{name:44} no rows: {refused}")
            bad += 1
            continue
        w = worst[0]
        flag = " *" if K and w[0] > K or odd else ""
        bad += bool(flag)
        print(f"{name:44} {len(figures):6} {figures[len(figures) // 2]:7.2f} {figures[int(0.99 * (len(figures) - 1))]:8.2f} {w[0]:9.3g}  "
              f"[{w[1]}] {w[2]:.2e} of {w[3]:.4g}{flag}")
        for k, (n, ex) in sorted(refused.items()):
            if not k.startswith("error") or a.worst:
                print(f"      {n} rows: {k}" + (f"  {ex}" if a.worst or not k.startswith("error") else ""))
        if a.worst:
            for r in worst[:2]:
                print(f"      {r[0]:.3g} at {r[4]}")
    if a.times:
        print("CPU seconds: " + ", ".join(f"{n} {s:.1f}" for n, s in sorted(spent.items(), key=lambda x: -x[1])[:20]))
    print(f"truth_check: {len(names)} cases, {rows} rows, {bad} past the bound" + (f" K = {K}" if K else " (K is not fixed yet)"))
    return 1 if K and bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
