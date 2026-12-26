"""Numerical checks of the chart-integral claims in unequal_planar_quadruple_bubbles.tex.

Chart conventions (eq:chart-sectors): sectors G_0=(-pi/3,pi/3), G_1=(pi/3,pi), G_2=(-pi,-pi/3);
R_s = Reuleaux triangle of width s centred at 0 with vertices on the rays pi/3, pi, -pi/3;
area density |z - e^{i theta}|^{-4} (physical map Psi_theta(z) = 1/(z - e^{i theta}), scale k = 1).
"""
import math
import random
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root

S3 = math.sqrt(3)
A0 = (math.pi - S3) / 2
C2 = 2 * math.pi / 3 + S3 / 4
C3 = math.pi / 2 + 1 / S3
TOL = dict(epsabs=1e-13, epsrel=1e-12, limit=200)
SECT = {0: (-math.pi / 3, math.pi / 3), 1: (math.pi / 3, math.pi), 2: (-math.pi, -math.pi / 3)}
FAILS = []


def ok(name, cond, extra=""):
    print(("OK  " if cond else "FAIL"), name, extra)
    if not cond:
        FAILS.append(name)


def g(phi):
    """Radial function of R_1 (period 2 pi/3)."""
    phi = (phi + math.pi / 3) % (2 * math.pi / 3) - math.pi / 3
    c = math.cos(phi)
    return -c / S3 + math.sqrt(c * c / 3 + 2 / 3)


def radial(phi, theta, R):
    c = math.cos(phi - theta)
    f = lambda r: r / (r * r - 2 * r * c + 1) ** 2
    return quad(f, 0, R, **TOL)[0]


def m(k, theta, s):
    lo, hi = SECT[k]
    pts = [theta] if k == 0 else None
    return quad(lambda ph: radial(ph, theta, s * g(ph)), lo, hi, points=pts, **TOL)[0]


def fdec(theta, s):
    return sum(m(k, theta, s) for k in range(3))


def B(k, theta):
    lo, hi = SECT[k]
    return quad(lambda ph: radial(ph, theta, np.inf), lo, hi, **TOL)[0]


def r_th(theta, s):
    return 1 / s + 2 * math.cos(theta) / S3 - 2 * s / 3


def L_th(theta):
    b = math.cos(theta) / S3 + math.sin(theta)
    return 2 / (b + math.sqrt(b * b + 8 / 3))


def chart_from_pressures(p1, p2, p3):
    theta = math.atan(S3 * (p2 - p1) / (p1 + p2))
    kappa = 2 * S3 * math.cos(theta) / (p1 + p2)
    c = kappa * p3 - 2 * math.cos(theta) / S3
    s = (-c + math.sqrt(c * c + 8 / 3)) / (4 / 3)
    return theta, kappa, s


def G(t):
    return 1 / 6 if t == 0 else (2 * t - math.sin(2 * t)) / (8 * math.sin(t) ** 3)


# ---------------------------------------------------------------- lossderivative
print("== Lemma lossderivative / lossbound: d/dp2 of B_1 and M_1 at fixed p1, p3 ==")
worst_rel, worst_ratio = 0, 0
for theta in (0.05, 0.3, 0.6, 0.9, 1.0):
    for s in (0.1, 0.4, 0.7, S3 / 2):
        p1 = S3 * math.cos(theta) - math.sin(theta)
        p2 = S3 * math.cos(theta) + math.sin(theta)
        p3 = r_th(theta, s)
        h = 1e-4

        def phys(dp, which):
            th, ka, ss = chart_from_pressures(p1, p2 + dp, p3)
            return ka ** 2 * (m(1, th, ss) if which == "M" else B(1, th))

        dM = (phys(h, "M") - phys(-h, "M")) / (2 * h)
        dB = (phys(h, "B") - phys(-h, "B")) / (2 * h)
        r = s / S3
        D = 1 + 2 * r * math.cos(theta) + r * r
        beta = math.atan2(r * math.sin(theta), 1 + r * math.cos(theta))
        dM_formula = r ** 3 / (D * (1 + 2 * r * r)) + (2 * beta - math.sin(2 * beta)) / (8 * math.sin(theta) ** 3)
        worst_rel = max(worst_rel, abs(dM - dM_formula) / dM_formula, abs(dB - G(theta)) / G(theta))
        worst_ratio = max(worst_ratio, dM / dB)
ok("exactloss formula and d B_1/dp2 = G(theta) (20 points)", worst_rel < 1e-6, "max rel err %.2e" % worst_rel)
ok("ratio dM1/dB1 <= 23/56", worst_ratio <= 23 / 56, "max ratio %.4f (23/56=%.4f)" % (worst_ratio, 23 / 56))

# ---------------------------------------------------------------- threshold identity
print("== Lemma threshold-decoration: B_2 = f(L) + m_2(L) ==")
err = max(abs(B(2, th) - fdec(th, L_th(th)) - m(2, th, L_th(th))) for th in (0.0, 0.2, 0.5, 0.8, 1.0))
ok("threshold identity at 5 angles", err < 1e-8, "max err %.2e" % err)

# ---------------------------------------------------------------- dilation bound
print("== Lemma decoration-dilation: s f' > 2 f on (0, sqrt3/2] ==")
worst = math.inf
for th in (-1.0, -0.5, 0.0, 0.4, 0.8, 1.04):
    for s in np.linspace(0.05, S3 / 2, 8):
        hs = 1e-5
        fp = (fdec(th, s + hs) - fdec(th, s - hs)) / (2 * hs)
        worst = min(worst, s * fp / fdec(th, s))
ok("min s f'/f > 2", worst > 2, "min = %.4f" % worst)

# Test the integrated three-ray bound independently of the shape of R_1.
def ray_derivative(r, cosines):
    return sum(4*(x-r)/(1+r*r-2*r*x)**3 for x in cosines)/3

def radial_bound(r):
    G = 2*(3+r*r)/(3*(1+r)**2) - 1
    return 4*r**3*G/(1-r*r)**3

for R in np.linspace(0.05, 0.5, 10):
    primitive = (2/3)*R**4*(1-2*R)/(1-R*R)**2
    lower = quad(radial_bound, 0, R, **TOL)[0]
    if not lower > primitive >= 0:
        FAILS.append(("radial primitive estimate", R))
    for phi in np.linspace(0, math.pi/3, 21):
        xs = [math.cos(phi + k*2*math.pi/3) for k in range(3)]
        actual = quad(lambda r: r*r*ray_derivative(r, xs), 0, R, **TOL)[0]
        if actual < lower:
            FAILS.append(("three-ray lower bound", R, phi))

# Single rays and the angular pairs in the lower sector.
for R in np.linspace(0.01, 0.5, 25):
    for phi in np.linspace(0, math.pi, 31):
        derivative = R / (1 + R**2 - 2*R*math.cos(phi))**2
        if R*derivative + 1e-13 < (8/7)*radial(phi, 0, R):
            FAILS.append(("single-ray growth", R, phi))
    edge = radial(math.pi/3, 0, R) + radial(math.pi, 0, R)
    for theta in np.linspace(0, math.pi/3, 21):
        for alpha in np.linspace(0, math.pi/3, 21):
            pair = sum(radial(-2*math.pi/3+sign*alpha, theta, R)
                       for sign in (-1, 1))
            if pair > edge + 1e-13 or edge > R**2 + 1e-13:
                FAILS.append(("sector pair", R, theta, alpha))

# ---------------------------------------------------------------- inequalities on random sandwiches
print("== Random ordered sandwiches (scale one): ordering, saturation, K-bounds, Reuleaux ==")


def chart_areas(theta, lam, mu):
    a = [B(1, theta) - m(1, theta, lam) - m(1, theta, mu),
         B(2, theta) - m(2, theta, lam) - m(2, theta, mu),
         fdec(theta, lam), fdec(theta, mu)]
    return np.array(a)


def sandwich(theta, lam, mu):
    a = chart_areas(theta, lam, mu)
    p = [S3 * math.cos(theta) - math.sin(theta), S3 * math.cos(theta) + math.sin(theta), r_th(theta, lam), r_th(theta, mu)]
    return a, p


# Test the two intermediate-value steps on sorted targets with a2 > 0.
def prescribe(target):
    a1, a2, a3, a4 = target

    def widths(theta):
        if not a3:
            return 0., 0.
        def second(lam):
            if a4 == a3:
                return lam
            if not a4 or not lam:
                return 0.
            wanted = (a4/a3)*fdec(theta, lam)
            return brentq(lambda mu: fdec(theta, mu) - wanted, 0, lam)

        base = B(2, theta)
        def residual(lam):
            area2 = base - m(2, theta, lam) - m(2, theta, second(lam))
            return fdec(theta, lam) - (a3/a2)*area2

        # The threshold itself is the root in the tied triple case.
        end = L_th(theta)
        lam = end if a2 == a3 and not a4 else brentq(residual, 0, end)
        return lam, second(lam)

    def ratio_error(theta):
        areas = chart_areas(theta, *widths(theta))
        return areas[0]/areas[1] - a1/a2

    # This bracket suffices for the finite test set.
    theta = 0. if a1 == a2 else brentq(ratio_error, 0, math.pi/4)
    areas = chart_areas(theta, *widths(theta))
    return areas*(a2/areas[1])


for prescribed in [(3, 1, 0, 0), (3, 2, 1, 0), (1, 1, 1, 0),
                   (4, 3, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1)]:
    error = max(abs(prescribe(prescribed) - prescribed))
    ok(f"prescribed areas {prescribed}", error < 1e-9, f"error {error:.2e}")


# Recover the example in the figure from its areas at an unknown scale.
target = np.array([4, 3, 2, 1])
def residual(params):
    theta, lam, mu, scale = params
    return scale**2 * np.array(sandwich(theta, lam, mu)[0]) - target

solution = root(residual, [0.08, 0.7, 0.5, 2.2], tol=1e-11)
ok("figure area residual", solution.success and max(abs(solution.fun)) < 1e-9)
theta, lam, mu, scale = solution.x
pressures = np.array(sandwich(theta, lam, mu)[1]) / scale
values = [*pressures, 2 * pressures @ target, theta, lam, mu]
ok("figure caption rounded to four decimals",
   [round(float(x), 4) for x in values] ==
   [0.7454, 0.8205, 0.9679, 1.2543, 17.2659, 0.0829, 0.6922, 0.5114],
   " ".join(f"{x:.7f}" for x in values))

random.seed(1)
n_ord = 0
viol = {k: 0 for k in ("order", "disk", "C2", "C3", "K", "drift")}
worst_K = 0
for _ in range(120):
    th = random.uniform(0, math.pi / 3 - 1e-3)
    L = L_th(th)
    lam = random.uniform(0.02, L)
    mu = random.uniform(0.01, lam)
    a, p = sandwich(th, lam, mu)
    if not (a[0] >= a[1] >= a[2] >= a[3]):
        continue
    n_ord += 1
    if not (0 < p[0] <= p[1] < p[2] <= p[3]):
        viol["order"] += 1
    if not all(p[i] ** 2 * a[i] < math.pi for i in range(4)):
        viol["disk"] += 1
    if not p[1] ** 2 * a[1] < C2:
        viol["C2"] += 1
    if not (p[2] ** 2 * a[2] < C3 and p[3] ** 2 * a[3] < C3):
        viol["C3"] += 1
    for i in range(4):
        Ki = p[i] + sum(max(p[i] - p[j], 0) for j in range(4) if j != i)
        worst_K = max(worst_K, Ki * math.sqrt(a[i]) / (4 * math.sqrt(A0)))
        si = p[i] - sum(p[j] for j in range(4) if j != i) / 4
        if min(a[j] for j in range(4) if j != i) <= 9 * a[i] / 4 and si * math.sqrt(a[i]) > math.sqrt(C2) / 2:
            viol["drift"] += 1
    if worst_K > 1:
        viol["K"] += 1
print("     ordered samples:", n_ord)
for k, v in viol.items():
    ok("no violation of %s" % k, v == 0)
print("     max K_i sqrt(a_i)/(4 sqrt A0) = %.4f" % worst_K)

# Reuleaux inequality |T| m^2 <= A0, random half-angles
worst = 0
for _ in range(20000):
    u = sorted([random.random(), random.random()])
    al = [u[0] * math.pi / 2, (u[1] - u[0]) * math.pi / 2, (1 - u[1]) * math.pi / 2]
    if min(al) <= 1e-9:
        continue
    f = [math.sin(x) / math.sin(x + math.pi / 6) for x in al]
    Bv = 2 * math.prod(math.sin(x + math.pi / 6) for x in al) + sum((x - math.sin(x) * math.cos(x)) / fi ** 2 for x, fi in zip(al, f))
    worst = max(worst, sum(f) ** 2 * Bv / 9)
ok("Reuleaux-mean |T| m^2 <= A0 (20000 samples)", worst <= A0 + 1e-12, "max %.6f, A0 %.6f" % (worst, A0))

# ---------------------------------------------------------------- pressure gap on the middle wall
print("== Prop pressure-gap: (p3-p2) sqrt(a4) < 1/7 on the wall a2 = a3 ==")
worst = 0
for th in np.linspace(0, math.pi / 3 - 1e-3, 13):
    L = L_th(th)
    B2 = B(2, th)
    def wall(lam, mu):
        return B2 - m(2, th, lam) - m(2, th, mu) - fdec(th, lam)

    # The largest admissible mu on this wall has lambda = mu.
    end = brentq(lambda s: wall(s, s), 0, L, xtol=1e-12)
    for frac in (0.02, 0.2, 0.5, 0.8, 0.95, 1):
        mu = frac * end
        lam = end if frac == 1 else brentq(wall, mu, L, args=(mu,), xtol=1e-12)
        gap = (r_th(th, lam) - (S3 * math.cos(th) + math.sin(th))) * math.sqrt(fdec(th, mu))
        worst = max(worst, gap)
        loss = m(2, th, lam)
        if not (L/lam < 17/15 and loss <= A0*lam**2/3
                and m(2, th, L) + 1e-12 >= (L/lam)**(8/7)*loss):
            FAILS.append(("wall estimates", th, lam, mu))
ok("max gap < 1/7", worst < 1 / 7, "max sampled gap %.4f (bound %.4f)" % (worst, 1 / 7))

print("\nTOTAL FAILURES:", len(FAILS), FAILS)

if FAILS:
    raise SystemExit(1)
