/* Two-body motion with J2 and, if asked, exponential drag in a rotating atmosphere, in __float128: the reference for the
 * trajectories (ADR 008: measured, never gated). Built and run by quad_ref.py.
 *
 * stdin:  mu j2 body  cd am rho0 h0 scale omega  x y z vx vy vz  step  n  then n times, ascending or descending from 0,
 *         every number a C hexadecimal float. A cd of 0 is no drag.
 * stdout: n lines x y z vx vy vz, rounded once to binary64.
 *
 * Gragg's modified midpoint rule over steps of at most `step` seconds, extrapolated to zero substep over 2, 4, ..., 20 substeps
 * (Bulirsch and Stoer), so it needs no table of coefficients. quad_ref.py shows that halving `step` changes nothing it uses. */
#include <math.h>
#include <quadmath.h>
#include <stdio.h>

typedef __float128 Q;
#define K 10
static Q mu, j2, body, cd, am, rho0, h0, scale, omega;

static void rate(const Q *s, Q *d) {
    Q x = s[0], y = s[1], z = s[2], r2 = x * x + y * y + z * z, r = sqrtq(r2);
    Q g = -mu / (r2 * r), c = 1.5Q * j2 * body * body / r2, w = 5 * z * z / r2;
    d[0] = s[3];
    d[1] = s[4];
    d[2] = s[5];
    d[3] = g * x * (1 + c * (1 - w));
    d[4] = g * y * (1 + c * (1 - w));
    d[5] = g * z * (1 + c * (3 - w));
    if (cd != 0) {
        Q vx = s[3] + omega * y, vy = s[4] - omega * x, vz = s[5];
        Q f = -0.5Q * rho0 * expq(-(r - body - h0) / scale) * cd * am * sqrtq(vx * vx + vy * vy + vz * vz);
        d[3] += f * vx;
        d[4] += f * vy;
        d[5] += f * vz;
    }
}

static void step(Q *s, Q h) {
    Q t[K][6], f0[6], f[6];
    rate(s, f0);
    for (int k = 0; k < K; k++) {
        int n = 2 * (k + 1);
        Q dt = h / n, a[6], b[6];
        for (int i = 0; i < 6; i++) { a[i] = s[i]; b[i] = s[i] + dt * f0[i]; }
        for (int m = 1; m < n; m++) {
            rate(b, f);
            for (int i = 0; i < 6; i++) { Q c = a[i] + 2 * dt * f[i]; a[i] = b[i]; b[i] = c; }
        }
        rate(b, f);
        for (int i = 0; i < 6; i++) t[k][i] = 0.5Q * (a[i] + b[i] + dt * f[i]);
        for (int j = k - 1; j >= 0; j--) {                /* Aitken and Neville in the squared substep */
            Q q = (Q)n / (2 * (j + 1));
            q = q * q - 1;
            for (int i = 0; i < 6; i++) t[j][i] = t[j + 1][i] + (t[j + 1][i] - t[j][i]) / q;
        }
    }
    for (int i = 0; i < 6; i++) s[i] = t[0][i];
}

int main(void) {
    double v[16];
    long n;
    for (int i = 0; i < 16; i++) if (scanf("%la", v + i) != 1) return 2;
    if (scanf("%ld", &n) != 1) return 2;
    mu = v[0]; j2 = v[1]; body = v[2]; cd = v[3]; am = v[4]; rho0 = v[5]; h0 = v[6]; scale = v[7]; omega = v[8];
    Q s[6], now = 0;
    for (int i = 0; i < 6; i++) s[i] = v[9 + i];
    double most = v[15];
    while (n-- > 0) {
        double t;
        if (scanf("%la", &t) != 1) return 2;
        Q gap = (Q)t - now;
        long steps = (long)ceil(fabs((double)gap) / most);
        for (long k = 0; k < steps; k++) step(s, gap / steps);
        now = t;
        printf("%a %a %a %a %a %a\n", (double)s[0], (double)s[1], (double)s[2], (double)s[3], (double)s[4], (double)s[5]);
    }
    return 0;
}
