# Exact verification of the identities used in the paper, as identities between polynomials with rational coefficients (standard library only).
# Names as in the paper. L = 1, that is Lambda = 3. B^2 = 1+c^2 is not used as a relation, except where C2 = c^2 occurs.
# The inequalities are proved by hand in the paper; this program checks the algebra between them. Controls: four wrong statements that must be rejected.
from poly import F, Poly, variables
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)
def same(p, q, text): check((p - q).iszero(), text)
def part(p, name, n):
    """coefficient of name^n"""
    i = Poly.names.index(name); return Poly({k[:i] + (0,) + k[i + 1:]: v for k, v in p.d.items() if k[i] == n})

# 1. The radial polynomial of null geodesics and the horizons
r, R, a, c, M, Q2, B, z, w, m1, m2, m3 = variables('r', 'R', 'a', 'c', 'M', 'Q2', 'B', 'z', 'w', 'm1', 'm2', 'm3')
D = (r**2 + a**2) * (1 - r**2) - 2 * M * r + Q2
P = (r**2 - a * c)**2 - c**2 * D
BB = 1 + c**2
form = (r - R)**2 * (BB * R**2 * (r**2 + 2 * R * r) - c**2 * Q2)             # R^2 B^2 (r-R)^2 (r^2+2Rr-kR^2) with k B^2 R^4 = c^2 Q^2
same(R**2 * P - form, r**2 * (3 * BB * R**4 + c**2 * Q2 - R**2 * (2 * a * c + c**2 * (1 - a**2))) + 2 * r * R * (M * c**2 * R - BB * R**4 - c**2 * Q2),
     "P has the stated form: (3+k)B^2R^2 = 2ac+c^2(1-a^2) and Mc^2 = (1+k)B^2R^3")
same(((r**2 + a**2) * (r**2 - a * c)) * c**2 + a * c * (r**2 - a * c)**2, c * r**2 * (a + c) * (r**2 - a * c), "dt/ds at the orbit, where Delta = (r^2-ac)^2/c^2")
t = m1 + m2 + m3; Df = -((r - m1) * (r - m2) * (r - m3) * (r + t))            # m1, m2, m3 = r_-, r_+, r_c
e0, e1, e2 = part(Df, 'r', 0), part(Df, 'r', 1), part(Df, 'r', 2)              # a^2+Q^2, -2M, 1-a^2
same(e0, m1 * m2 * (e2 + m1 * m2 - (m1 + m2)**2), "a^2+Q^2 = r_- r_+ (1-a^2+r_- r_+-(r_-+r_+)^2)")
same(-e1, (m1 + m2) * (m1 * m2 + m3 * t), "2M = (r_-+r_+)(r_- r_+ + r_c s)")
N = (m3 - r) * (r + t)
same(Df.diff('r').subs('r', m2), (m2 - m1) * N.subs('r', m2), "Delta'(r_+) = (r_+-r_-)N(r_+)")
same(Df.diff('r').subs('r', m1), -(m2 - m1) * N.subs('r', m1), "Delta'(r_-) = -(r_+-r_-)N(r_-)")
same(N.diff('r'), -(2 * r + m1 + m2), "N decreases")

# 2. The closed formula: at r = zR, with k = z^2+2z-w^2 and g = r^2-ac = -R^2 B(1-z)w
k = z**2 + 2 * z - w**2
dP = (B**2 * (r - R)**2 * (r**2 + 2 * R * r - k * R**2)).diff('r').subs('r', z * R)
same(dP, 2 * B**2 * R**3 * (1 - z) * (1 - z**2 - w**2), "P'(r_-) = 2B^2R^3(1-z)(1-z^2-w^2)")
L = 2 * z * w + B * (1 - z**2 - w**2)
same(4 * z * R * (-(R**2) * B * (1 - z) * w) - dP, -2 * B * R**3 * (1 - z) * L, "c^2 Delta'(r_-) = -2BR^3(1-z)L")
same(4 * z * R * R**2 * B * (1 - z) * w - dP, 2 * B * R**3 * (1 - z) * (2 * z * w - B * (1 - z**2 - w**2)), "c^2 Delta'(r_+) = 2BR^3(1-y)L_+  (z, w stand for y, W)")

# 3. The inequalities
z, w, B, v, u, s, d = variables('z', 'w', 'B', 'v', 'u', 's', 'd')
q = 1 + z - B * w; A = z**2 + (1 - z) * B * w; A1 = z**2 + (1 - z) * w; L = 2 * z * w + B * (1 - z**2 - w**2); V2 = 3 - z**2 - 2 * z + w**2; one = 1 + w - z
same(A, 1 - (1 - z) * q, "A = 1-(1-z)q")
same(V2, one**2 + 2 * (1 - A1), "v^2 = (1+s)^2+2(1-A_1), s = w-z")
same(L, q * one + (B - 1) * (1 - z) * (1 + z + w), "L = q(1+s)+(B-1)(1-z)(1+z+w)")
same(L - v * q * A, q * (one - v * A1) + (B - 1) * (1 - z) * (1 + z + w - v * q * w), "L-vqA as a sum of two terms")
same(one**2 - V2 * A1**2, (1 - A1) * (one**2 * (1 + A1) - 2 * A1**2), "(1+s)^2-v^2A_1^2 factorised")
same((z**2 + 2 * z) * (1 - z)**2 - z**4, z * (2 - 3 * z), "z^2+2z-z^4/(1-z)^2 = z(2-3z)/(1-z)^2")
W = w                                                                          # from here on w stands for W > 0
same(1 - z**2 - W**2 - v * W * z**2 - 2 * z * W - v * (1 + z) * z**2, (1 + z + W) * (1 - z - W - v * z**2), "case r_- <= 2R/5, w < 0, at B = 1")
y = z; Lp = 2 * y * W - B * (1 - y**2 - W**2); qp = 1 + y + B * W; E = y + W - 1 - v * y**2
same(Lp, qp * (y + W - 1) - (B - 1) * (1 - y) * (1 + y - W), "L_+ = q_+(y+W-1)-(B-1)(1-y)(1+y-W)")
same(Lp - v * qp * y**2, (1 + y + W) * E + (B - 1) * (W * E - (1 - y) * (1 + y - W)), "L_+-v q_+ y^2 as a sum of two terms")
same(W * E - (1 - y) * (1 + y - W), W**2 + y**2 - 1 - v * W * y**2, "WE-(1-y)(1+y-W) = W^2+y^2-1-vWy^2")
f = lambda x: (y**2 - (1 - y) * x)**2 - (y**2 + 2 * y - x**2)
same(f(2 - y), (3 * y - 2) * (3 * y - 4), "f(2-y) = (3y-2)(3y-4)")
same(2 * (1 + y) * (3 * y - 2)**2 - (y**3 + 3 * y**2 + 2 * y - 2), (y - 1) * (17 * y**2 + 8 * y - 10), "the cubic of step 2")
same(2 * (W**2 * (1 + y) - (1 + y)) - (3 + y) * y**2, y**3 + 3 * y**2 + 2 * y - 2 - 2 * (1 + y) * (y**2 + 2 * y - W**2), "step 2 in terms of k")

# 4. Close to extremality: z = 1-d, w = v-2d/v; everything to first order in d, multiplied by v
first = lambda p: part(p, 'd', 0) + d * part(p, 'd', 1)
z1 = 1 - d; q0 = 2 - B * v; vw = v**2 - 2 * d                                  # vw = v*w
same(first(vw**2), first(v**2 * (z1**2 + 2 * z1 - 3 + v**2)), "w^2 = z^2+2z-k to first order")
vL = first(2 * z1 * vw + B * v * (1 - z1**2 - v**2 + 4 * d))                    # v L, with w^2 = v^2-4d to first order
vq = v * (1 + z1) - B * vw                                                     # v q
same(first(vL - v * vq), d * (4 * B * v - v**2 - 4), "v(L-vq) = d(4Bv-v^2-4)")
J = lambda B, u: (2 + u * (2 - B * v)) * v**2 * (2 - B * v) + (4 * B * v - v**2 - 4) * (1 + u)      # J times (1+u) v^2 q
same(J(B, u), (2 + u * q0) * v**2 * q0 + (1 + u) * (4 - v**2 - 4 * q0), "two forms of J")
U = 4 - v**2                                                                  # Lambda -> 0: B = 1, u = 1/(4-v^2)
same((2 * U + (2 - v)) * v**2 * (2 - v) + (4 * v - v**2 - 4) * (U + 1), (2 - v)**2 * (2 * v**3 + 6 * v**2 - 5), "J > 0 is 2v^3+6v^2 > 5 for Lambda -> 0")
x = u                                                                         # x = Q^2/a^2 = 3-v^2
same(4 * (3 - x)**3 - (6 * x - 13)**2, -(4 * x**3 - 48 * x + 61), "squaring 2v^3 = 5-6v^2 gives 4x^3-48x+61 = 0")
g = lambda p: 4 * p**3 - 48 * p + 61
lo, hi = F(2343838, 10**6), F(2343839, 10**6)
check(g(lo) < 0 < g(hi) and lo > F(13, 6) and g(F(13, 6)) < 0 and 12 * F(13, 6)**2 > 48, "the only root above 13/6 lies between 2.343838 and 2.343839")

# 5. Modes at the orbit
om, x, a, c, R = variables('om', 'x', 'a', 'c', 'R')
same((a * c + x**2 * om)**2 - c**2 * (a**2 - x**2) * (1 + x**2), x**2 * (2 * a * c * om + om**2 * x**2 + c**2 * (1 - a**2 + x**2)), "the angular potential, c = m-a omega")
g = R**2 - a * c
same(c * g * (R**2 + a**2) + a * g * g, g * R**2 * (a + c), "g(r^2+a^2)+ac Delta = g R^2 b/c at the orbit")

# 6. The de Sitter mode, first order in M; I^2 = -1; omega = -I+M eta, a = M al, de = -(1+2 rho_c)/M
I, M, eta, al = variables('I', 'M', 'eta', 'al')
o1 = lambda p: (lambda p: part(p, 'M', 0) + M * part(p, 'M', 1))(Poly.of(p)).reduce('I', -1)
rc = 1 - M; omg = -I + M * eta; de = 2 + I * eta - I * al
Drc = -(2 * rc - 4 * rc**3 - 2 * M); G = 1 - 6 * rc**2
same(o1(Drc), 2 - 8 * M, "-Delta'(r_c) = 2-8M"); same(o1(G), -5 + 12 * M, "Delta''(r_c)/2 = -5+12M")
same(o1((omg * rc**2 - M * al) * 2), o1(-I * (2 - 8 * M) * (1 + M * de)), "W(r_c) = i D rho_c with 1+2rho_c = -M(2+i eta-i a')")
br = (2 + 2 * I * M * al) - G * (-(1 + M * de) / 2) * (-M * de) + 4 * I * (-(1 + M * de) / 2) * omg * rc
same(o1(br), M * (6 - F(3, 2) * de), "K-G rho(2rho+1)+4i rho omega r_c = M(6-(3/2)delta')")

# 7. Controls
check(not (o1(br) - M * (6 - F(3, 2) * de + I * al)).iszero(), "control 1: a rotation term in the last formula is rejected")
r, R, a, c, M, Q2 = variables('r', 'R', 'a', 'c', 'M', 'Q2'); BB = 1 + c**2
P = (r**2 - a * c)**2 - c**2 * ((r**2 + a**2) * (1 - r**2) - 2 * M * r - Q2)
form = (r - R)**2 * (BB * R**2 * (r**2 + 2 * R * r) - c**2 * Q2)
check(part(R**2 * P - form, 'r', 0).d != {}, "control 2: the wrong sign of Q^2 in Delta is rejected")
z, w, B, v = variables('z', 'w', 'B', 'v')
check(not (2 * z * w + B * (1 - z**2 - w**2) - (1 + z - B * w) * (1 + w - z) - (B - 1) * (1 - z) * (1 + z - w)).iszero(), "control 3: a changed sign in L is rejected")
check(not ((1 - z)**2 * (z**2 + 2 * z) - z**4 - z * (2 - z)).iszero(), "control 4: z(2-z) in place of z(2-3z) is rejected")
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
