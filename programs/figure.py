# Draws Figure 1 (standard library only, ordinary floating point numbers): the curves lambda = kappa_- in the plane of Theta = arctan(a/|Q|) and r_-/r_+,
# for fixed r_+/r_c, and the region of Theorem 1. The picture is TikZ code in ../paper/figure.tex.
# python3 figure.py write   computes the curves and writes the file;   python3 figure.py   computes them again and compares with the file.
# The curves are numerical; the shaded region is the one that is proved.
import math, re, sys
bad = 0
def check(ok, text):
    global bad
    bad += not ok; print(("ok      " if ok else "FAILED  ") + text)

def ratio(x, y, th):
    """lambda/kappa_- for r_-/r_+ = x, r_+/r_c = y, a = tan(th)|Q|, in units r_+ = 1"""
    z = 1 / y; s = x + 1 + z; e4 = x * z * s; e2 = s * s - (x + z + x * z); f = math.sin(th)**2
    l2 = (e2 + math.sqrt(e2 * e2 + 4 * f * e4)) / 2; a = math.sqrt(f * e4 / l2); Q2 = (1 - f) * e4 / l2                  # l2 = L^2
    D = lambda t: (1 + t - x) * t * (z - 1 - t) * (1 + t + s) / l2                                                       # Delta at r = 1+t
    dD = lambda t: (t * (z - 1 - t) * (1 + t + s) + (1 + t - x) * (z - 1 - t) * (1 + t + s) - (1 + t - x) * t * (1 + t + s) + (1 + t - x) * t * (z - 1 - t)) / l2
    lo, hi = math.log(z - 1) - 60, math.log(z - 1)
    for _ in range(70):                                                                                                 # the only critical point of c(r)
        m = (lo + hi) / 2; t = math.exp(m); d = math.sqrt(max(D(t), 0))
        if 4 * d * (a + d) > (1 + t) * dD(t): hi = m
        else: lo = m
    t = math.exp((lo + hi) / 2); d = math.sqrt(D(t)); R = 1 + t; c = R * R / (a + d); B2 = 1 + c * c / l2; k = c * c * Q2 / (B2 * R**4)
    lam = math.sqrt((3 - k) * B2) * R * d / (a + d) / (c * (a + c)); km = (1 - x) * (z - x) * (x + s) / l2 / (2 * (x * x + a * a)); return lam / km
def critical(y):
    """Q^2/a^2 at r_- = r_+ for the critical rotation a^2 = r_+^2 (1-6r_+^2)/(4+r_+^2) of Hod, r_+/r_c = y; in units r_+ = 1, l2 = L^2, r_c s = e"""
    e = (1 / y + 2) / y; a2 = .1
    for _ in range(60): l2 = 3 + e + a2; a2 = (l2 - 6) / (4 * l2 + 1)
    return e / l2 / a2 - 1
def bisect(f, lo, hi, n=45):
    """f(lo) < 1 < f(hi)"""
    for _ in range(n): lo, hi = ((lo + hi) / 2, hi) if f((lo + hi) / 2) < 1 else (lo, (lo + hi) / 2)
    return (lo + hi) / 2

W, H, TOP, LOW = 9.0, 6.0, 1.0, 0.3                                          # size of the picture in cm, range of r_-/r_+
px = lambda th: th * W / (math.pi / 2); py = lambda x: (x - LOW) * H / (TOP - LOW)
curves, ends, single = {}, {}, True
for y in (1e-6, .1, .5, .9):
    x0 = bisect(lambda x: ratio(x, y, 0.0), .4, .9999); xs = [x0 + (1 - x0) * (j / 24)**2 for j in range(24)] + [1 - 1e-3, 1 - 1e-5]; pts = [(0.0, x0)]
    for x in xs[1:]: pts.append((bisect(lambda th: 1 / ratio(x, y, th), 0.0, math.pi / 2 - 1e-6), x))
    grid = [[ratio(x, y, math.pi / 2 * j / 60) > 1 for j in range(60)] for x in (.5, .8, .95, .99)]
    single &= all(sum(g[j] != g[j + 1] for j in range(59)) <= 1 for g in grid)
    curves[y] = pts; ends[y] = 1 / math.tan(pts[-1][0])**2
    print("r_+/r_c = %g: the curve starts at a = 0, r_-/r_+ = %.4f, and ends at r_-/r_+ = 1 with Q^2/a^2 = %.4f" % (y, x0, ends[y]))
line = lambda pts: " -- ".join("(%.3f,%.3f)" % (px(th), py(x)) for th, x in pts)
T2 = math.atan(math.sqrt(.5)); style = {1e-6: "very thick", .1: "thick, dashed", .5: "thick, dash dot", .9: "thick, dotted"}
out = ["% written by programs/figure.py", r"\begin{tikzpicture}[font=\small]",
       r"\fill[black!12] (0,0) rectangle (%.3f,%.3f);" % (px(math.pi / 2), py(.4)), r"\fill[black!12] (%.3f,%.3f) rectangle (%.3f,%.3f);" % (px(T2), py(.4), px(math.pi / 2), py(1)),
       r"\draw (0,0) rectangle (%.3f,%.3f);" % (W, H)]
for v in (0, .2, .4, .6, .8, 1.0, 1.2, 1.4): out.append(r"\draw (%.3f,0) -- (%.3f,-0.1) node[below] {%g};" % (px(v), px(v), v))
for v in (.4, .6, .8, 1.0): out.append(r"\draw (0,%.3f) -- (-0.1,%.3f) node[left] {%g};" % (py(v), py(v), v))
for y in curves: out.append(r"\draw[%s] %s;" % (style[y], line(curves[y])))
crit = {y: critical(y) for y in curves}
for y in curves: t = px(math.atan(1 / math.sqrt(crit[y]))); out.append(r"\draw[thick] (%.3f,%.3f) -- (%.3f,%.3f);" % (t, H, t, H + .22)); print("critical rotation at r_- = r_+ for r_+/r_c = %g: Q^2/a^2 = %.4f" % (y, crit[y]))
out.append(r"\node[right] at (%.3f,%.3f) {$a=a_c$ for $r_+/r_c=0.9,\ 0.5,\ 0.1,\ 0$};" % (px(math.atan(1 / math.sqrt(crit[1e-6]))) + .1, H + .24))
out += [r"\node at (%.3f,-0.95) {$\Theta=\arctan(a/|Q|)$};" % (W / 2), r"\node[rotate=90] at (-1.0,%.3f) {$r_-/r_+$};" % (H / 2),
        r"\node[align=center] at (%.3f,%.3f) {$\lambda<\kappa_-$ by Theorem 1};" % (px(1.1), py(.6)), r"\end{tikzpicture}"]
text = "\n".join(out) + "\n"; path = "../paper/figure.tex"
if sys.argv[1:] == ["write"]: open(path, "w").write(text); print("written: " + path)
old = open(path).read(); num = lambda t: [float(v) for v in re.findall(r"-?\d+\.?\d*", t)]
check(re.sub(r"\d", "0", old) == re.sub(r"\d", "0", text) and max(abs(u - v) for u, v in zip(num(old), num(text))) < .004, "the file figure.tex agrees with the computed curves to 0.004 cm")
check(all(ratio(x, y, th) < 1 for y in curves for x, th in [(.4, .3 * j) for j in range(6)] + [(.02 + .97 * j / 20, T2) for j in range(21)]), "lambda < kappa_- at 108 points on the edge of the shaded region")
check(single, "at most one crossing for each of 16 horizontal lines")
check(abs(ends[1e-6] - 2.343839) < 2e-3, "end point for small Lambda: %.4f, by Theorem 1 it is 2.3438 in the limit" % ends[1e-6])
check(all(ends[y] > 2.3438 for y in (.1, .5, .9)), "the other end points are above 2.3438")
check(abs(crit[1e-6] - 3) < 1e-4 and all(crit[y] > ends[y] + .5 for y in curves), "at the upper edge the critical rotation lies on the side of larger charge: Q^2/a^2 = " + ", ".join("%.2f" % crit[y] for y in curves))
check(ratio(.95, .1, .3) > 1, "control: lambda > kappa_- at r_-/r_+ = 0.95, r_+/r_c = 0.1, Theta = 0.3 (%.3f)" % ratio(.95, .1, .3))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d FAILED" % bad)
