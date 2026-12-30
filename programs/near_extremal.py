# Black holes close to extremality (Theorems 6, 7 and 8 of the paper). L = 1, that is Lambda = 3. Needs mpmath.
# Part 1 is exact: identities between polynomials with rational coefficients, with poly.py.
# Part 2 is numerical, without error bounds: modes are computed from the differential equations and compared with the formulas of Sections 6 and 7.
# Both equations are written as P f' = g, P g' = Q f with polynomials P, Q and solved by power series, at the poles and horizons and then step by step.
# The unknown is s = i(omega-m Omega_+)/kappa_+, so that nothing is lost by cancellation when r_- is close to r_+.
# Controls (wrong statements that must be rejected) are marked "control". The proofs do not use this program.
import cmath, math
import mpmath as mp
from poly import F, Poly, variables
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)
def same(p, q, text): check((p - q).iszero(), text)

print("1. Exact identities")
r, p, a, c, x, X, h, u, g, t = variables('r', 'p', 'a', 'c', 'x', 'X', 'h', 'u', 'g', 't')     # p = r_+ = r_-, c = r_c, x = r-r_+, X = chi
V = 1 - a**2 - 6 * p**2; D0 = p**2 + a**2; S = 4 * a**2 - p**2 * V
same(S, (4 + p**2) * a**2 - p**2 * (1 - 6 * p**2), "4a^2-r_+^2 V = (4+r_+^2)(a^2-a_c^2), with the critical rotation a_c of Hod")
check(not (S - (4 + p**2) * a**2 + p**2 * (1 - 2 * p**2)).iszero(), "control: another value of a_c is rejected")
N = (c - r) * (r + 2 * p + c)
same(N + (r + p)**2, p**2 + c * (2 * p + c), "N+(r+r_+)^2 does not depend on r (the far solution, Lemma 12)")
bracket = 2 * a * p**2 * a + a**2 * X**2 + p**4 * (1 - a**2 + X**2)                           # (U) times (D0/m)^2 at omega = m Omega_+
same(bracket, 2 * a**2 * p**2 + p**4 * (1 - a**2) + (a**2 + p**4) * X**2, "the potential of the angular equation at omega = m Omega_+")
same(p**4 * V - 4 * a**2 * p**2, -p**2 * S, "the sign of 4a^2-r_+^2 V decides whether the exponents in the throat are complex")
k, w2, t2, v = variables('k', 'w2', 't2', 'v')                                                 # k = K+Xi^2 omega^2, w2 = Xi^2 omega^2, t2 = tau^2, v = V
same((k + v / 2)**2 - (v * (k - w2) - v**2 * t2 + v**2 / 4), k**2 + v * w2 + v**2 * t2, "(k+V/2)^2-V^2 nu^2 = k^2+V Xi^2 omega^2+V^2 tau^2, where nu^2 = K/V-tau^2+1/4")
u, g = variables('u', 'g'); T = 1 + u; q2 = T**2 + 2 * g - 1
left = (T + 3)**2 * (T**2 + g - 1) * q2 - 4 * (T**2 - 1) * (T + 3) * q2 + 2 * (T**2 - 1)**2 * (T + 3) - 8 * g * (T + 1) * q2
right = 2 * (g + 4)**2 * u**2 + (14 * g + 56) * u**3 + (3 * g + 36) * u**4 + 10 * u**5 + u**6
same(left, right, "the number e in the proof of Theorem 7 is positive: all coefficients are positive")
R2, s2, q, D = variables('R2', 's2', 'q', 'D')                                                 # R2 = r^2+a^2, s2 = sigma, q = 1+chi^2, D = Delta; A and B are multiplied by D q
same(R2 * (R2 * q - D) - (R2**2 * q - s2 * D), -D * (R2 - s2), "(r^2+a^2)B-A = -(r^2+chi^2)/(1+chi^2), so B < A/(r^2+a^2) (growing modes, Lemma 14)")

print("2. Numerical part")
mp.mp.dps = 28
class Hole:
    """r_+ = p, r_- = p-d; T is the number type (mpc or complex)"""
    def __init__(self, p, a2, d, high=True):
        n = (lambda v: mp.mpf(v)) if high else float; sq = mp.sqrt if high else math.sqrt
        self.high = high; self.p = p = n(p); self.a = a = sq(n(a2)); self.d = d = n(d); self.Xi = 1 + a * a; self.D0 = p * p + a * a
        rm = p - d; s = p + rm; e = 1 - a * a + rm * p - s * s; rc = (-s + sq(s * s + 4 * e)) / 2; self.rc = rc; self.r0 = -s - rc
        self.xc = rc - p; self.e = p - self.r0; self.Np = self.xc * self.e; self.Om = a / self.D0; self.V = 1 - a * a - 6 * p * p
        self.kp = d * self.Np / (2 * self.Xi * self.D0); self.km = d * (rc - rm) * (rm - self.r0) / (2 * self.Xi * (rm * rm + a * a))
        self.S = 4 * a * a - p * p * self.V; self.I = mp.mpc(0, 1) if high else 1j; self.terms = int(3.6 * mp.mp.dps) + 8 if high else 56
def mul(P, Q):
    R = [0] * (len(P) + len(Q) - 1)
    for i, v in enumerate(P):
        for j, w in enumerate(Q): R[i + j] += v * w
    return R
def comb(K, P, W2): return [K * v - w for v, w in zip(P, W2)]
def scaled(P, Q, t): return [v * t**(j - 1) for j, v in enumerate(P)], [v * t**j for j, v in enumerate(Q)]          # step 1 instead of t; avoids overflow
def regular(P, Q, f, g, t, n):
    P, Q = scaled(P, Q, t); f, g = [f], [g]
    for k in range(n):
        J = range(1, min(k, 4) + 1); i = 1 / (P[0] * (k + 1))
        A = g[k] - sum(P[j] * (k + 1 - j) * f[k + 1 - j] for j in J)
        B = sum(Q[j] * f[k - j] for j in range(min(k, 4) + 1)) - sum(P[j] * (k + 1 - j) * g[k + 1 - j] for j in J)
        f.append(A * i); g.append(B * i)
    return sum(f), sum(g)
def singular(P, Q, rho, t, n):
    """the branch t^rho (1+...) at a simple zero of P, without the factor t^rho"""
    P, Q = scaled(P, Q, t); f, g = [1], [P[1] * rho]
    for k in range(1, n):
        J = range(2, min(k + 1, 4) + 1); s = P[1] * (rho + k)
        A = sum(P[j] * (rho + k + 1 - j) * f[k + 1 - j] for j in J)
        B = sum(Q[j] * f[k - j] for j in range(1, min(k, 4) + 1)) - sum(P[j] * (rho + k + 1 - j) * g[k + 1 - j] for j in J)
        v = (B - s * A) / (s * s - Q[0]); f.append(v); g.append(s * v + A)
    return sum(f), sum(g)
def secant(F, x0, x1, tol, n=40):
    f0, f1 = F(x0), F(x1)
    for _ in range(n):
        if f1 == f0: break
        x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
        if abs(x1 - x0) < tol * (1 + abs(x1)): return x1
        f1 = F(x1)
    return x1
def Kang(H, m, w, K0):
    """separation constant near K0, eigenfunction even in cos(theta), l = |m|; t = 1-cos(theta)"""
    a, Xi, n = H.a, H.Xi, H.terms; am = abs(m)
    P = mul([0, 2, -1], [1 + a * a, -2 * a * a, a * a]); W = [Xi * m, -2 * Xi * a * w, Xi * a * w]; W2 = mul(W, W)
    f = lambda K: singular(P, [v - K * u for v, u in zip(W2, P)], am / 2 if not H.high else mp.mpf(am) / 2, 1, 2 * n if H.high else 90)[1]
    return secant(f, K0, K0 * (1 + 1e-5) + 1e-6, mp.mpf(10)**(-mp.mp.dps + 5) if H.high else 1e-10)          # 1e-13 would be below the rounding errors
def Kguess(H, m, w): return H.Xi**2 * (m - H.a * w)**2 + abs(m) * H.Xi if abs(m) else 0
def wronskian(H, m, s, K):
    """D (f_in f_c' - f_in' f_c) at an interior point, up to a factor without zeros; s = i(omega-m Omega_+)/kappa_+"""
    I = H.I; w = m * H.Om - I * H.kp * s; W0 = -I * H.d * H.Np * s / 2; b = H.Xi * w; n = H.terms
    def loc(x):                                                                                   # the polynomials around r = r_+ + x
        P = mul(mul([x, 1], [x + H.d, 1]), mul([H.xc - x, -1], [H.e + x, 1])); W = [W0 + b * x * (2 * H.p + x), 2 * b * (H.p + x), b]; return P, comb(K, P, mul(W, W))
    xm = H.xc * .55
    P, Q = loc(0 * H.xc); P[0] = 0 * P[0]; Q[0] = -W0 * W0; x = min(H.d, H.xc) / 2; f, g = singular(P, Q, -s / 2, x, n)
    while x < xm * .999999:
        st = min(x / 2, xm - x); P, Q = loc(x); f, g = regular(P, Q, f, g, st, n); x = x + st; z = 1 / (abs(f) + abs(g)); f, g = f * z, g * z
    P, Q = loc(H.xc); P[0] = 0 * P[0]; Wc = W0 + b * H.xc * (2 * H.p + H.xc); Q[0] = -Wc * Wc; F2, G2 = singular(P, Q, I * Wc / P[1], xm - H.xc, n)
    return (f * G2 - g * F2) / (abs(F2) + abs(G2))
def mode(H, m, s, ds=1e-4):
    K = [Kguess(H, m, m * H.Om)]
    def F(v): K[0] = Kang(H, m, m * H.Om - H.I * H.kp * v, K[0]); return wronskian(H, m, v, K[0])
    s = secant(F, s, s + ds, mp.mpf(10)**(-mp.mp.dps + 9) if H.high else 1e-11); return s
class Formula:
    """the quantities of Section 6 at the extremal black hole with the same r_+ and a"""
    def __init__(self, p, a2, m):
        H = self.H = Hole(p, a2, 0); self.m = m; w0 = m * H.Om; self.tau = 2 * H.Xi * w0 * H.p / H.V; self.K = Kang(H, m, w0, Kguess(H, m, w0)); self.K = mp.re(self.K)
        self.d2 = self.tau**2 - self.K / H.V - mp.mpf(1) / 4; sc = -H.Xi * w0 * (H.rc + H.p) / ((H.rc - H.p) * (H.rc - H.r0)); s0 = H.Xi * w0 * (H.r0 + H.p) / ((H.r0 - H.p) * (H.rc - H.r0))
        self.chi = s0 - sc; self.Z = (H.rc - H.r0) / ((H.p - H.r0) * (H.rc - H.p)); self.k = self.K + H.Xi**2 * w0**2; self.res = abs(self.tau + sc + s0)
    def eta(self, L):
        """1/(Gamma(2 i delta) B) with d = exp(-L)"""
        i = mp.mpc(0, 1); de = mp.sqrt(self.d2); G = mp.gamma; V = self.H.V; hf = mp.mpf(1) / 2; q = (self.k + V / 2 + i * V * de) / (self.k + V / 2 - i * V * de)
        B = mp.exp(2 * i * de * (mp.log(self.Z) - L)) * q * (G(-2 * i * de) / G(2 * i * de))**2 * (G(hf - i * self.tau + i * de) / G(hf - i * self.tau - i * de))**2 * G(hf - i * self.chi + i * de) / G(hf - i * self.chi - i * de)
        self.B = B; return 1 / (G(2 * i * de) * B)
    def X(self, d):
        """the solution of Gamma(1/2-i delta-X)/Gamma(1/2+i delta-X) = B near 1/2-i delta"""
        i = mp.mpc(0, 1); de = mp.sqrt(self.d2); self.eta(-mp.log(d)); v = 0
        for _ in range(60): v = -mp.gamma(1 - v) / (self.B * mp.gamma(2 * i * de - v))
        return mp.mpf(1) / 2 - i * de + v
def lyapunov(H):
    """lambda/kappa_- of the co-rotating photon orbit, from the closed formula of Section 2"""
    a, D = H.a, lambda x: x * (x + H.d) * (H.xc - x) * (H.e + x); lo, hi = mp.log(H.d) - 60, mp.log(H.xc)
    f = lambda y: mp.log((H.p + mp.exp(y))**2 / (a + mp.sqrt(D(mp.exp(y)))))
    for _ in range(90):
        y = (lo + hi) / 2; e = mp.mpf(10)**-9
        if f(y + e) > f(y - e): hi = y
        else: lo = y
    x = mp.exp((lo + hi) / 2); R = H.p + x; c = R * R / (a + mp.sqrt(D(x))); b = a + c; Q2 = (H.p - H.d) * H.p * H.rc * (-H.r0) - a * a; B2 = 1 + c * c; k = c * c * Q2 / (B2 * R**4)
    return mp.sqrt((3 - k) * B2) * (R * R - a * c) / (H.Xi * R * c * b) / H.km

print("2a. The separation constant at omega = m Omega_+ and its expansion for large m")
H = Hole('.2', '.03', 0); P0 = 2 * H.a**2 * H.p**2 + H.p**4 * (1 - H.a**2); P1 = H.a**2 + H.p**4; th = H.Xi * mp.sqrt(P0) / H.D0; k0 = 3 * H.a**2 * P1 / (4 * P0); err = []
for m in (10, 20, 40): f = Formula('.2', '.03', m); err.append(m * (f.K - (H.Xi**2 * m * m * H.p**4 / H.D0**2 + th * m + k0)))
print("        m times the difference for m = 10, 20, 40: " + ", ".join(mp.nstr(v, 6) for v in err))
check(max(abs(v) for v in err) < 1 and abs(err[2] - err[1]) < .7 * abs(err[1] - err[0]) and f.res < 1e-20, "K_m = Xi^2 m^2 r_+^4/(r_+^2+a^2)^2 + theta m + k0 + O(1/m), and the three residues have the sum 0")
check(abs(20 * k0) > 30 * abs(err[2] - err[1]), "control: without the constant k0 the difference does not have this size")

print("2b. Theorem 6: modes above the critical rotation. beta = -Im omega/kappa_-; the last column is lambda/(2 kappa_-)")
print("        r_+    a^2/a_c^2  m   1-r_-/r_+     1/2-beta      formula       lambda/(2 kappa_-)-1/2")
worst = 0; below = 0; naive = 0; quot = {}; est = 0
for p, a2, m, d in (('.2', '.012', 3, '1e-5'), ('.2', '.012', 3, '1e-6'), ('.2', '.012', 3, '1e-7'), ('.2', '.0082', 16, '3e-7'), ('.2', '.0082', 16, '1e-7'), ('.2', '.008917', 8, '1.8e-9'), ('.05', '.000734', 9, '1.75e-6'), ('.3', '.045', 4, '1e-8')):
    H = Hole(p, a2, d); f = Formula(p, a2, m); X = f.X(H.d); s = mode(H, m, X + mp.mpc(0, 1) * f.tau); be = mp.re(s) * H.kp / H.km; pr = mp.re(X) * H.kp / H.km; ly = lyapunov(H) / 2 - .5
    print("        %-4s  %8.4f  %3d   %.3e   %+.7f   %+.7f   %+.3e" % (p, H.a**2 * (4 + H.p**2) / (H.p**2 * (1 - 6 * H.p**2)), m, H.d / H.p, .5 - be, .5 - pr, ly))
    e = abs(be - pr) / (H.d / H.p)**.5; quot.setdefault((p, a2, m), []).append(e); worst = max(worst, e); est = max(est, abs(be - pr) / (300 * m * m * H.d)); naive = max(naive, abs(be - .5 * H.kp / H.km)); below += (be < .5 and ly > 0)
check(worst < 4 and all(u > v for q in quot.values() for u, v in zip(q, q[1:])), "the exact modes agree with the formula: difference at most %.2f (1-r_-/r_+)^(1/2), and this factor falls when r_- goes to r_+" % worst)
check(est < 1, "the difference is smaller than 300 m^2 (r_+-r_-) in all examples (largest quotient %.2f)" % est)
check(below >= 3, "in %d of these examples lambda > kappa_-, and still a mode decays more slowly than exp(-kappa_- t/2)" % below)
check(naive > .02, "control: without the solution far from the horizon (eta = 0) the formula is wrong by up to %.3f" % naive)

print("2c. How small has r_+-r_- = exp(-L) to be, so that for every smaller distance some m is on the good side? (leading order, an estimate and not a proof)")
print("    m counts at L if cos(arg eta_m) > 0.1 and Re eta_m > 300 m^2 exp(-L); in 2b the error of the formula is smaller than 300 m^2 (r_+-r_-)")
def good_from(p, a2, m0, m1, L1):
    dat = []
    for m in range(m0, m1):
        f = Formula(p, a2, m)
        if f.d2 > 0: e = f.eta(0); dat.append((m, float(2 * mp.sqrt(f.d2)), float(mp.arg(e)), float(abs(e))))
    ok = lambda q, L: math.cos(q[2] + q[1] * L) > max(.1, 300 * q[0]**2 * math.exp(-L) / q[3])
    Ls = [10 + .01 * j for j in range(19000)] + [200 + .05 * j for j in range(int(20 * (L1 - 200)))]; last = None; tried = [0, 0]
    for L in Ls:
        n = sum(ok(q, L) for q in dat)
        if not n: last = L
        if L > L1 / 2: tried[0] += 1; tried[1] = n if tried[0] == 1 else min(tried[1], n)
    return last, tried[1], dat[0][0], dat, ok, Ls
for p, a2, m0, m1, text in (('.2', '.0082', 14, 90, "lambda > kappa_-"), ('.2', '.012', 2, 60, "lambda < kappa_-")):
    last, least, first, dat, ok, Ls = good_from(p, a2, m0, m1, 400)
    print("        r_+ = %s, a^2 = %s (%s), m = %d,...,%d: the last L without such an m is %s, that is r_+-r_- = 10^(%.1f)" % (p, a2, text, first, m1 - 1, "%.2f" % last if last else "none", -(last or 10) / math.log(10)))
    check((last or 10) < 200 and least >= 3, "for all tested L from there to 400 there is such an m; for L > 200 there are at least %d" % least)
    check(any(not any(ok(q, L) for q in dat[:3]) for L in Ls if L > 200), "control: the first three m alone are not enough")

print("2d. Theorem 7: the mode with m = 0")
print("        r_+   a^2      (1-beta)/(r_+-r_-)      the constant c")
ok = True; wrong = True
for p, a2 in (('.2', 0), ('.2', '.003'), ('.2', '.007525'), ('.2', '.03'), ('.35', '.01'), ('.1', '.002')):
    H = Hole(p, a2, '1e-6'); fq = H.p / H.D0 * (H.rc**2 - H.p**2) / (H.rc**2 + H.p**2 + 2 * H.a**2); s = mode(H, 0, 1 + fq * H.d * mp.mpf('1.01'), H.d / 100); c0 = 4 * H.p / H.V + 2 * H.p / H.D0
    v = (1 - mp.re(s) * H.kp / H.km) / H.d; print("        %-4s  %-8s %.6f              %.6f" % (p, a2, v, c0 - fq)); ok &= abs(v / (c0 - fq) - 1) < 1e-3 and v > 0; wrong &= abs(v / c0 - 1) > 1e-2
check(ok, "-Im omega = kappa_-(1-c(r_+-r_-)+...) with c > 0, below, on and above the critical rotation and without rotation")
check(wrong, "control: the constant without the last term is rejected")

print("2e. Theorem 8: below the critical rotation (r_+ = 0.2, a_c^2 = 0.007525), r_+-r_- = 1e-6, even eigenfunctions of the lowest separation constant")
def turns(F, path):
    """number of turns of F(s) around 0 along a closed path; None if a value is not a number"""
    tot = 0; old = None
    for s in path:
        v = F(s)
        if v != v or v == 0 or abs(v) == math.inf: return None
        if old is not None: da = cmath.phase(v / old); tot += da; big[0] = max(big[0], abs(da))
        old = v
    return round(tot / (2 * math.pi), 6)
def det(H, m):
    K = [Kguess(H, m, m * H.Om)]
    def F(s): K[0] = Kang(H, m, m * H.Om - H.I * H.kp * s, K[0]); return wronskian(H, m, s, K[0]) * (1 - s)          # 1-s removes a pole at s = 1
    return F
def box(x0, x1, y, n):
    c = [complex(x0, -y), complex(x1, -y), complex(x1, y), complex(x0, y), complex(x0, -y)]
    return [c[i] + (c[i + 1] - c[i]) * j / n for i in range(4) for j in range(n)] + [c[0]]
big = [0]; known = lambda s: complex(mp.rgamma(complex(1.3, .7) - s)); t = [turns(known, box(-3, x, 8, 44)) for x in (.95, 1.95, 2.95)]
check(t == [0, 1, 2], "test of the count: 1/Gamma(h-s) with h = 1.3+0.7i has 0, 1, 2 zeros in three boxes; found %s" % t)
for a2, m in ((.003, 1), (.003, 2), (.006, 1), (.006, 3)):
    H = Hole(.2, a2, 1e-6, False); f = Formula(str(.2), str(a2), m); hh = .5 + math.sqrt(-f.d2); tau = float(f.tau); F2 = det(H, m); n = turns(F2, box(-3, .95, 8, 44))
    near = turns(F2, [complex(hh, tau) + .2 * cmath.exp(2j * math.pi * j / 24) for j in range(25)])
    check(n == 0 and near == 1, "a^2 = %g, m = %d: no mode with -3 kappa_+ < -Im omega < 0.95 kappa_+, |Re omega-m Omega_+| < 8 kappa_+; one mode at -Im omega/kappa_+ near h = %.4f" % (a2, m, hh))
H = Hole(.2, .012, 1e-6, False); n = turns(det(H, 3), box(-3, .95, 8, 44)); check(n is not None and n >= 1, "control: above the critical rotation (a^2 = 0.012, m = 3) the same count finds %s mode(s)" % n)
check(0 < big[0] < 2.5, "the argument changes by less than 2.5 between neighbouring points of all these paths (largest step %.2f)" % big[0])
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
