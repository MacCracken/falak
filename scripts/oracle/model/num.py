"""The model's primitives: what Rust's f64 methods mean at the accuracy standard (ADR 009), and falak's error values.

Three backends, chosen per process with `use`:
- "cr" (the default, the reference): every transcendental correctly rounded by MPFR, `powi` as x^n rounded once;
- "libm": 1.1.0 as it ran on x86_64 Linux: glibc's functions, and compiler-builtins' square-and-multiply for `powi`.
  Measured, never gated (class F);
- "count": "cr", counting the calls of each primitive in COUNTS (P6).

`max_`, `min_` and `clamp` follow Rust: max and min ignore a NaN operand, and of equal operands (±0 included) they give the
second. `div` gives the infinity or NaN that Python's `/` raises for. (tara 2.1.0's model/num.py, adapted.)
"""
import collections
import ctypes
import functools
import math

import golden as G
import mpfr_ref as M

PI, TAU, FRAC_PI_2, SQRT_2 = math.pi, 2 * math.pi, math.pi / 2, math.sqrt(2.0)
EPSILON, INFINITY, NAN, MIN_POSITIVE = 2.0 ** -52, math.inf, math.nan, 2.2250738585072014e-308
RADS_PER_DEG, DEGS_PER_RAD = PI / 180.0, 180.0 / PI        # f64::to_radians and to_degrees multiply by these
COUNTS = collections.Counter()
NAMES = {"sin": "sin", "cos": "cos", "tan": "tan", "asin": "asin", "acos": "acos", "atan": "atan", "sinh": "sinh", "cosh": "cosh",
         "tanh": "tanh", "asinh": "asinh", "atanh": "atanh", "exp": "exp", "exp_m1": "expm1", "ln": "log", "ln_1p": "log1p",
         "cbrt": "cbrt", "atan2": "atan2", "hypot": "hypot", "powf": "pow"}
_impl = {}


def powidf2(x, n):
    """compiler-builtins' `__powidf2`, which is also LLVM's expansion of a constant exponent: square and multiply."""
    a, k, r = x, abs(n), 1.0
    while True:
        if k & 1:
            r *= a
        k >>= 1
        if not k:
            return div(1.0, r) if n < 0 else r
        a *= a


def use(backend):
    if backend == "libm":
        lib = ctypes.CDLL("libm.so.6")
        for name, c in NAMES.items():
            fn = getattr(lib, c)
            fn.argtypes, fn.restype = [ctypes.c_double] * (2 if name in ("atan2", "hypot", "powf") else 1), ctypes.c_double
            _impl[name] = fn
        _impl["powi"] = powidf2
        return
    for name, c in NAMES.items():
        _impl[name] = getattr(M, c)
    _impl["powi"] = M.powi
    if backend == "count":
        for name, fn in list(_impl.items()):
            def counted(*args, name=name, fn=fn):
                COUNTS[name] += 1
                return fn(*args)
            _impl[name] = counted


use("cr")


def sin(x): return _impl["sin"](x)
def cos(x): return _impl["cos"](x)
def tan(x): return _impl["tan"](x)
def asin(x): return _impl["asin"](x)
def acos(x): return _impl["acos"](x)
def atan(x): return _impl["atan"](x)
def sinh(x): return _impl["sinh"](x)
def cosh(x): return _impl["cosh"](x)
def tanh(x): return _impl["tanh"](x)
def asinh(x): return _impl["asinh"](x)
def atanh(x): return _impl["atanh"](x)
def exp(x): return _impl["exp"](x)
def exp_m1(x): return _impl["exp_m1"](x)
def ln(x): return _impl["ln"](x)
def ln_1p(x): return _impl["ln_1p"](x)
def cbrt(x): return _impl["cbrt"](x)
def atan2(y, x): return _impl["atan2"](y, x)
def hypot(x, y): return _impl["hypot"](x, y)
def powf(x, y): return _impl["powf"](x, y)
def powi(x, n): return _impl["powi"](x, n)
def sin_cos(x): return sin(x), cos(x)


def sqrt(x):
    return NAN if x != x or x < 0.0 else math.sqrt(x)


def div(a, b):
    if b != 0.0:
        return a / b
    if a == 0.0 or a != a or b != b:
        return NAN
    return math.copysign(INFINITY, math.copysign(1.0, a) * math.copysign(1.0, b))


def abs_(x):
    return math.fabs(x)


def floor(x):
    return x if not math.isfinite(x) else math.copysign(float(math.floor(x)), x) if x != 0 and math.floor(x) == 0 else float(math.floor(x)) if x else x


def ceil(x):
    return x if not math.isfinite(x) or x == 0.0 else math.copysign(float(math.ceil(x)), x)


def rem_euclid(x, y):
    if not math.isfinite(x) or y == 0.0:
        return NAN
    r = math.fmod(x, y)
    return r + math.fabs(y) if r < 0.0 else r


def copysign(x, y):
    return math.copysign(x, y)


def signum(x):
    return x if x != x else math.copysign(1.0, x)


def to_radians(x):
    return x * RADS_PER_DEG


def to_degrees(x):
    return x * DEGS_PER_RAD


def max_(a, b):
    return b if a != a else a if b != b or a > b else b


def min_(a, b):
    return b if a != a else a if b != b or a < b else b


def clamp(x, lo, hi):
    return lo if x < lo else hi if x > hi else x


def is_finite(x):
    return math.isfinite(x)


# ── errors (error.rs) ───────────────────────────────────────────────────────────────────────────────────────────────

class FalakError(Exception):
    """An Err value: its variant, its message as Display writes it, and for ConvergenceError the iterations."""

    def __init__(self, kind, message, iterations=0):
        super().__init__(f"{kind}: {message}")
        self.kind, self.message, self.iterations = kind, message, iterations


def shown(x):
    """Rust's `{}` of an f64."""
    return G.rust_display(x)


def invalid(message):
    return FalakError("InvalidParameter", message)


def math_error(message):
    return FalakError("MathError", message)


def convergence(message, iterations):
    return FalakError("ConvergenceError", message, iterations)


def require_finite(value, context):
    if not math.isfinite(value):
        raise FalakError("NonFinite", (context, value))


def require_all_finite(values, context):
    for v in values:
        require_finite(v, context)


def ensure_finite(value, context):
    if math.isfinite(value):
        return value
    raise math_error(f"{context}: result is {shown(value)}")


def finite(context):
    """The port's rule (ADR 007 row 24): a function that can fail does, with ensure_finite's error, where 1.1.0 returns Ok with a NaN or an infinity in it."""
    def wrap(fn):
        @functools.wraps(fn)
        def checked(*args, **kw):
            out = fn(*args, **kw)
            flat = [out]
            while flat:
                x = flat.pop(0)
                if isinstance(x, (tuple, list)):
                    flat = [*x, *flat]
                elif isinstance(x, float):
                    ensure_finite(x, context)
            return out
        return checked
    return wrap


def require_finite_vec3(v, context):
    for c in v:
        require_finite(c, context)
