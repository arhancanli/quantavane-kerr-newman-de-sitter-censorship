# Numerical test of Theorem 1 that does not use the formulas of its proof. Needs mpmath. 40 digits.
# A black hole is given by x = r_-/r_+, z = r_c/r_+ and f = a^2/(a^2+Q^2); L = 1. From the metric components on the equator the program computes
#   the angular velocity of circular null orbits and its stationary point in r_+ < r < r_c (the circular photon orbit),
#   the growth rate lambda from the second derivative of (dr/dt)^2 at fixed impact parameter,
#   the surface gravities from the norm of the Killing field d_t + Omega_i d_phi close to the horizon.
# Tests: the closed formula for lambda/kappa_-; lambda < kappa_- if Q^2 <= 2a^2 or r_- <= (2/5) r_+; lambda < kappa_+ if Q^2 <= a^2;
#        kappa_+ < (r_-/r_+) kappa_- always; the sign and the size of 1-lambda/kappa_- close to extremality (Theorem 1(d)).
# Controls: for charge-dominated black holes lambda > kappa_- occurs; 2.40 a^2 in place of 2a^2 fails, and so does 1.70 a^2 in place of a^2 for kappa_+.
import random
import mpmath as mp
mp.mp.dps = 40
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)

def hole(x, z, f):
    x, z, f = mp.mpf(x), mp.mpf(z), mp.mpf(f); R = [x, mp.mpf(1), z]; t = sum(R); p = x + z + x * z
    e4 = x * z * t; e2 = t * t - p; S = 2 / (e2 + mp.sqrt(e2**2 + 4 * f * e4)); s = mp.sqrt(S)      # a^2+Q^2 = S^2 e4, 1-a^2 = S e2
    a = mp.sqrt(f * e4) * S; Q2 = (1 - f) * e4 * S * S; M = S * s * (t * p - x * z) / 2; X = 1 + a * a
    def metric(r):
        D = (r * r + a * a) * (1 - r * r) - 2 * M * r + Q2; n = X * X * r * r
        return (a * a - D) / n, a * (D - r * r - a * a) / n, ((r * r + a * a)**2 - a * a * D) / n, D / (r * r)
    return [s * v for v in R], [a / (s * s * v * v + a * a) for v in R], metric, a, Q2

def orbit(R, metric):
    """co-rotating circular null orbit: maximum of the angular velocity"""
    def om(r):
        tt, tp, pp, rr = metric(r); return (-tp + mp.sqrt(abs(tp * tp - tt * pp))) / pp
    A, B = R[1], R[2]; G = lambda v: om(A + (B - A) * mp.sin(v)**2)                                 # smooth also at the ends
    lo, hi = mp.mpf(0), mp.pi / 2; N = 24; vals = [G(hi * k / N) for k in range(N + 1)]
    peaks = [k for k in range(1, N) if vals[k] > vals[k - 1] and vals[k] >= vals[k + 1]] or ([1] if G(hi / N / 50) > G(hi - hi / N / 50) else [N - 1])
    if len(peaks) != 1: return None
    v0, v1, e = hi * (peaks[0] - 1) / N, hi * (peaks[0] + 1) / N, mp.mpf(10)**-13
    for _ in range(40):
        m1, m2 = v0 + (v1 - v0) * 2 / 5, v0 + (v1 - v0) * 3 / 5
        if G(m1) < G(m2): v0 = m1
        else: v1 = m2
    v = (v0 + v1) / 2
    for _ in range(4): f0, f1, f2 = G(v - e), G(v), G(v + e); v -= e * (f2 - f0) / (2 * (f2 - 2 * f1 + f0))
    r = A + (B - A) * mp.sin(v)**2; w = om(r)
    def F(r):                                            # (dr/dt)^2 for the null geodesics with p_t = -w, p_phi = 1
        tt, tp, pp, rr = metric(r); det = tt * pp - tp * tp
        return -rr * (pp * w * w + 2 * tp * w + tt) / det * (det / (-pp * w - tp))**2
    e = min(r - A, B - r) * mp.mpf(10)**-6
    return r, mp.sqrt((-F(r + 2 * e) + 16 * F(r + e) - 30 * F(r) + 16 * F(r - e) - F(r - 2 * e)) / (24 * e * e)), 1 / w

def kappa(R, Om, metric, i):
    """surface gravity from N = -|K|^2:  kappa^2 = g^rr (N')^2/(4N) at the horizon"""
    h = min(abs(R[i] - R[j]) for j in range(3) if j != i) * mp.mpf(10)**-12
    def N(r): tt, tp, pp, rr = metric(r); return -(tt + 2 * tp * Om[i] + pp * Om[i]**2)
    r = R[i] + h; e = h / 1000; d = (N(r + e) - N(r - e)) / (2 * e); return mp.sqrt(abs(metric(r)[3] * d * d / (4 * N(r))))

def formula(R, a, Q2, rs, b):
    """lambda/kappa_- from the closed formula"""
    c = b - a; B = mp.sqrt(1 + c * c); k = c * c * Q2 / (B * B * rs**4); z = R[0] / rs; A = a * c / rs**2; u = rs**2 / c**2; v = mp.sqrt(3 - k)
    w = (A - z * z) / (B * (1 - z)); q = 1 + z - B * w; L = 2 * z * w + B * (1 - z * z - w * w)
    return v * q * (z * z + u * A * A) / (L * (1 + u * A)), abs(w * w - z * z - 2 * z + k)

def measure(x, z, f):
    R, Om, g, a, Q2 = hole(x, z, f); o = orbit(R, g)
    if o is None: return None
    km, kp = kappa(R, Om, g, 0), kappa(R, Om, g, 1); F, e = formula(R, a, Q2, o[0], o[2])
    return o[1] / km, o[1] / kp, kp / (km * R[0] / R[1]), abs(F * km / o[1] - 1) + e, 1 - R[0] / o[0]

random.seed(20261226); f9 = lambda v: mp.nstr(v, 9); third, tol = mp.mpf(1) / 3, mp.mpf(10)**-9
holes = [(x, z, f) for x in ('0.001', '0.4', '0.9', '0.999') for z in ('1.01', '2', '50') for f in (third, '0.5', '0.95')]
holes += [('0.4', z, f) for z in ('1.1', '3', '1000') for f in (0, '0.05', '0.2')] + [('0.999', '2', '0.1'), ('0.999', '50', '0.01'), ('0.95', '2', 0)]
holes += [(random.random(), 1 / random.random(), random.random()) for _ in range(14)]
res = [(h, measure(*h)) for h in holes]
check(all(r is not None for h, r in res), "exactly one co-rotating photon orbit for each of %d black holes" % len(res))
res = [(tuple(mp.mpf(v) for v in h), r) for h, r in res if r is not None]
check(max(r[3] for h, r in res) < mp.mpf(10)**-8, "closed formula for lambda/kappa_-: largest relative difference %s" % mp.nstr(max(r[3] for h, r in res), 2))
one = [r[0] for h, r in res if h[2] >= third - tol]; two = [r[0] for h, r in res if h[0] <= mp.mpf('0.4')]; three = [r[1] for h, r in res if h[2] >= mp.mpf('0.5')]
check(max(one) < 1, "Q^2 <= 2a^2 (%d black holes): largest lambda/kappa_- = %s" % (len(one), f9(max(one))))
check(max(two) < 1, "r_- <= (2/5) r_+ (%d black holes): largest lambda/kappa_- = %s" % (len(two), f9(max(two))))
check(max(three) < 1, "Q^2 <= a^2 (%d black holes): largest lambda/kappa_+ = %s" % (len(three), f9(max(three))))
check(max(r[2] for h, r in res) < 1 + tol, "kappa_+ < (r_-/r_+) kappa_-: largest quotient of the two sides %s" % f9(max(r[2] for h, r in res)))
check(max(r[0] for h, r in res) > 1, "control: lambda > kappa_- occurs without the conditions, largest quotient %s" % f9(max(r[0] for h, r in res)))
far = mp.mpf(10)**5                                                          # r_c/r_+; the effect of Lambda on the numbers below is about 10^-9
print("close to extremality, r_c/r_+ = 10^5: (1-lambda/kappa_-)/(1-r_-/R) at 1-r_-/r_+ = d and d/2, d = 10^-5, extrapolated linearly to d = 0, and")
print("J = (2-v)(2v^3+6v^2-5)/(v^2(5-v^2)), v^2 = 3-Q^2/a^2")
near = {}
def limit(v, five=5): return (2 - v) * (2 * v**3 + 6 * v * v - five) / (v * v * (5 - v * v))
for x in ('0.5', '1.6', '1.7', '2.3', '2.4', '2.7'):
    x = mp.mpf(x); d = mp.mpf(10)**-5; r, h = measure(1 - d, far, 1 / (1 + x)), measure(1 - d / 2, far, 1 / (1 + x)); v = mp.sqrt(3 - x)
    j1, j2 = (1 - r[0]) / r[4], (1 - h[0]) / h[4]; e = 2 * j2 - j1; near[mp.nstr(x, 2)] = (r[0], r[1], abs(e - limit(v)), abs(e - limit(v, 5.01)))
    print("  Q^2/a^2 = %s: %s, %s, extrapolated %s; J = %s" % (mp.nstr(x, 2), mp.nstr(j1, 7), mp.nstr(j2, 7), mp.nstr(e, 7), mp.nstr(limit(v), 7)))
check(max(v[2] for v in near.values()) < 5e-4, "the extrapolated values agree with J: largest difference %s" % mp.nstr(max(v[2] for v in near.values()), 2))
check(max(v[3] for v in near.values()) > 5e-4, "control: 5.01 in place of 5 in J is rejected (%s)" % mp.nstr(max(v[3] for v in near.values()), 2))
def critical(d):
    """Q^2/a^2 at which lambda = kappa_-, for r_-/r_+ = 1-d (secant method)"""
    h = lambda x: measure(1 - d, far, 1 / (1 + x))[0] - 1; x0, x1 = mp.mpf('2.34'), mp.mpf('2.36'); h0, h1 = h(x0), h(x1)
    for _ in range(12):
        x0, h0, x1 = x1, h1, x1 - h1 * (x1 - x0) / (h1 - h0)
        if abs(x1 - x0) < mp.mpf(10)**-9: break
        h1 = h(x1)
    return x1
root = mp.findroot(lambda x: 4 * x**3 - 48 * x + 61, mp.mpf('2.34')); d = mp.mpf(4) / 10**4; X = [critical(d), critical(d / 2), critical(d / 4)]
extra = [2 * X[1] - X[0], 2 * X[2] - X[1]]; extra.append((4 * extra[1] - extra[0]) / 3)                  # extrapolation of first and of second order
print("critical Q^2/a^2 at d = 4, 2, 1 times 10^-4: %s; extrapolated to d = 0: %s; root of 4x^3-48x+61: %s" % (", ".join(mp.nstr(v, 9) for v in X), mp.nstr(extra[2], 9), mp.nstr(root, 9)))
def scaling(root):
    """the deviation from root halves with d, and the extrapolated value is root"""
    e = [v - root for v in X]; return all(abs(e[i] / e[i + 1] - 2) < .05 for i in (0, 1)) and abs(extra[2] - root) < 1e-4
check(scaling(root), "the deviation of the critical value halves with d (quotients %s), and the extrapolated value agrees with the root to %s"
      % (", ".join(mp.nstr((X[i] - root) / (X[i + 1] - root), 5) for i in (0, 1)), mp.nstr(abs(extra[2] - root), 2)))
check(not scaling(mp.mpf('2.35')) and not scaling(mp.mpf('2.3435')), "control: 2.35 and 2.3435 in place of the root are rejected")
check(near['2.3'][0] < 1 < near['2.4'][0], "lambda < kappa_- at Q^2 = 2.3 a^2; control: lambda > kappa_- at Q^2 = 2.4 a^2")
check(near['1.6'][1] < 1 < near['1.7'][1], "lambda < kappa_+ at Q^2 = 1.6 a^2; control: lambda > kappa_+ at Q^2 = 1.7 a^2")
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
