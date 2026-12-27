"""Symbolic / exact-arithmetic checks of identities in unequal_planar_quadruple_bubbles.tex."""
from itertools import permutations, product

import sympy as sp

def ok(name, cond):
    if not cond:
        raise AssertionError(name)
    print("OK  ", name)

s3 = sp.sqrt(3)

# Boundaries of the planar decoration chart.
cosine = sp.symbols("cosine", positive=True)
g = (sp.sqrt(cosine**2 + 2) - cosine) / s3
ok("eq:pole-pressure: g*p(theta,1/g) = 0",
   sp.simplify(g**2 + 2*cosine*g/s3 - sp.Rational(2, 3)) == 0)
offset = sp.symbols("offset", real=True)
width = 2/(offset + sp.sqrt(offset**2 + sp.Rational(8, 3)))
ok("eq:inverse-widths", sp.simplify(1/width - 2*width/3 - offset) == 0)

ok("double transfer", 4*(sp.sqrt(2)-1) < 2)
h3 = 3*sp.sqrt(sp.Rational(4,3))-2-sp.sqrt(2)
ok("triple transfer", sp.simplify(4*(sp.sqrt(2)-1+h3)) == 8*s3-12 < 2)

# Empty labels stay fixed when averaging transfers (the exterior has vector zero).
for m in (2, 3, 4):
    targets = [sp.zeros(4, 1)] + [sp.eye(4)[:, j] for j in range(m)]
    for i, donor in enumerate(targets[1:], 1):
        mean = sum((v - donor for j, v in enumerate(targets) if j != i),
                   sp.zeros(4, 1)) / m
        expected = sp.Matrix([-1 if j == i else sp.Rational(1, m) if j <= m else 0
                              for j in range(1, 5)])
        ok(f"mean transfer m={m}, donor={i}", mean == expected)

# Every possible partition into consecutive blocks of equal areas.
# The pressure at rank 3 is always strictly higher than at rank 2.
for gaps in product((0, 1), repeat=3):
    areas = [1+sum(gaps[i:]) for i in range(4)]
    ranks = [1, 1+gaps[0], 3, 3+gaps[2]]
    orders = [order for order in permutations(range(4))
              if [areas[i] for i in order] == areas]
    for v in product((-1, 0, 1), repeat=4):
        order = sorted(range(4), key=lambda i: (areas[i], v[i]), reverse=True)
        slopes = [sum(p*v[i] for p, i in zip(ranks, perm)) for perm in orders]
        if sum(p*v[i] for p, i in zip(ranks, order)) != min(slopes):
            raise AssertionError((areas, v))
print("OK   directional minimum for 8 tie patterns and 81 directions")

# --- f(a) = sin a / sin(a+pi/6) equals 2 tan a/(1+sqrt3 tan a)
a = sp.symbols('a', positive=True)
fa = sp.sin(a)/sp.sin(a + sp.pi/6)
ok("f(a) in tan form", sp.simplify(fa - 2*sp.tan(a)/(1 + s3*sp.tan(a))) == 0)

# --- K''(a) = N(2a)/(4 sin^4 a)
g = (a - sp.sin(a)*sp.cos(a))/fa**2
K = sp.sin(2*a + sp.pi/3)/2 + g
s = sp.symbols('s')
N = s*(2 + sp.cos(s) + s3*sp.sin(s)) - 3*sp.sin(s) + 2*s3*(sp.cos(s) - 1)
lhs = sp.diff(K, a, 2)
rhs = N.subs(s, 2*a)/(4*sp.sin(a)**4)
# Reduce the numerator modulo sin(a)^2 + cos(a)^2 = 1.
sn, cs = sp.symbols("sn cs")
diff = sp.expand_trig(lhs - rhs).subs({sp.sin(a): sn, sp.cos(a): cs})
num = sp.together(diff).as_numer_denom()[0]
ok("eq:Ksecond", sp.rem(sp.expand(num), cs**2 + sn**2 - 1, cs) == 0)
b = 2*(1-sp.cos(s)) - s*sp.sin(s)
primitive_b = s*(2+sp.cos(s)) - 3*sp.sin(s)
ok("convex chord bound: initial data", b.subs(s, 0) == b.diff(s).subs(s, 0)
   == primitive_b.subs(s, 0) == 0)
ok("b''(s) = s sin(s)", sp.simplify(b.diff(s, 2) - s*sp.sin(s)) == 0)
ok("eq:Ndef: N = integral of b minus sqrt(3) b",
   sp.simplify(primitive_b.diff(s)-b) == 0 and sp.expand(N-primitive_b+s3*b) == 0)
ok("K(pi/6) = A0", sp.simplify(K.subs(a, sp.pi/6) - (sp.pi - s3)/2) == 0)
# bracket identity: 2 prod sin(A_i) = (1/2) sum sin(2A_i) when sum A_i = pi
a1, a2 = sp.symbols('a1 a2')
a3 = sp.pi/2 - a1 - a2
A = [ai + sp.pi/6 for ai in (a1, a2, a3)]
ok("eq:BsumK  2 prod sin A_i = 1/2 sum sin(2A_i)",
   sp.simplify(sp.expand_trig(2*sp.sin(A[0])*sp.sin(A[1])*sp.sin(A[2]) - sum(sp.sin(2*Ai) for Ai in A)/2)) == 0)

# --- Quadratic growth of the decoration area
r, x = sp.symbols("r x", real=True)
a, d = 1-r**2, 1+r**2-2*r*x
def weight(y):
    return 1/y + a/y**2 + a**2/y**3

ok("radial derivative identity", sp.cancel(sp.diff(d**-2, r)
   - 4*(x-r+2*r*(x-r)**2*weight(d))/a**3) == 0)
ok("orbit weight at maximal distance",
   sp.cancel(weight((1+r)**2) - (3+r**2)/(1+r)**4) == 0)
xs = [x, (-x+s3*sp.sqrt(1-x**2))/2, (-x-s3*sp.sqrt(1-x**2))/2]
ok("threefold rotation moments", sum(xs) == 0 and
   sp.expand(sum((v-r)**2 for v in xs)/3 - r**2) == sp.Rational(1,2))
ok("quadratic orbit bound", sp.expand(3*(1+2*r**2)-2*(1+r)**2) == sp.expand((1-2*r)**2))
scale = sp.Symbol("scale", positive=True)
G_rad = 2*(3+r**2)/(3*(1+r)**2)-1
rho_p = sp.Symbol("rho_p", positive=True)
kernel = sp.Function("kernel")
polar = sp.diff(rho_p*kernel(scale*rho_p), scale).subs(rho_p, r/scale)/scale
ok("polar derivative weight", sp.simplify(polar - r**2*kernel(r).diff(r)/scale**3) == 0)
line = sp.Rational(2,3) - sp.Rational(3,2)*r
Xi_rad = sp.Rational(2,3)*r**4*(1-2*r)/(1-r**2)**2
ok("radial tangent", sp.cancel(G_rad-line-(3*r-1)**2*(r+2)/(6*(1+r)**2)) == 0)
ok("radial primitive", sp.cancel(Xi_rad.diff(r)
   - 4*r**3/(1-r**2)**3*(line-r*(1-2*r**2)/6)) == 0)
ok("primitive endpoints", Xi_rad.subs(r,0) == Xi_rad.subs(r,sp.Rational(1,2)) == 0)

# Compare the two integrands after inversion of the tail of the interface.
ok("lossbound: inversion", sp.cancel((1 + 2*cosine/x + x**-2)*x**2
   - (1 + 2*cosine*x + x**2)) == 0)
ok("lossbound: pointwise difference", sp.cancel((1+x**2)/2
   - (x**2+2*r**2)/(1+2*r**2) - (1-2*r**2)*(1-x**2)/(2*(1+2*r**2))) == 0)

# --- pressure formula p(theta,s) and threshold s_theta
th = sp.symbols('theta', real=True)
cc = -s/s3   # centre of side circle facing G_0
curv = ((cc - sp.cos(th))**2 + sp.sin(th)**2 - s**2)/s
ok("p(theta,s) = 1/s + 2cos/sqrt3 - 2s/3", sp.simplify(curv - (1/s + 2*sp.cos(th)/s3 - 2*s/3)) == 0)
b = sp.cos(th)/s3 + sp.sin(th)
L = 2/(b + sp.sqrt(b**2 + sp.Rational(8, 3)))
rL = 1/L + 2*sp.cos(th)/s3 - 2*L/3
ok("p(theta,s_theta) = p2", all(abs(sp.N((rL - (s3*sp.cos(th) + sp.sin(th))).subs(th, v))) < 1e-12 for v in (0, .3, .7, 1.0)))
ok("L(0)=sqrt3/2, L(pi/3)=(3-sqrt3)/2",
   sp.simplify(L.subs(th, 0) - s3/2) == 0 and sp.simplify(L.subs(th, sp.pi/3) - (3 - s3)/2) == 0)
p1 = s3*sp.cos(th) - sp.sin(th); p2 = s3*sp.cos(th) + sp.sin(th)
ok("kappa^2(p1^2-p1p2+p2^2)=3", sp.simplify(p1**2 - p1*p2 + p2**2 - 3) == 0)
ok("p(theta,sqrt3/2) = (1+2cos)/sqrt3", sp.simplify((1/s + 2*sp.cos(th)/s3 - 2*s/3).subs(s, s3/2) - (1 + 2*sp.cos(th))/s3) == 0)

# --- pressure gap and finite transfer
A0 = (sp.pi - s3)/2; C2 = 2*sp.pi/3 + s3/4
r, R, x, u = sp.symbols("r R x u", positive=True)
D = lambda t: 1 - 2*t*x + t*t
ok("opposite ray comparison", sp.expand(
    D(r)*(1+R)**2-D(R)*(1+r)**2-2*(1+x)*(R-r)*(1-r*R)) == 0)
primitive = R**2*(3+R)/(6*(1+R)**3)
ok("opposite ray primitive", sp.simplify(sp.diff(primitive, R)-R/(1+R)**4) == 0
   and primitive.subs(R, 0) == 0)
# Compare the two scales directly on the opposite ray.
X, Y = u/(1+R), 3*u/(3+R)
ok("opposite ray ratio at R and R/q",
   sp.cancel(primitive/primitive.subs(R, R/(1+u))-(1+X)**3/(1+Y)) == 0)
ok("arithmetic mean and linear increment",
   sp.cancel((1+(1+Y)+(1+3*X-Y))/3-(1+X)) == 0 and
   sp.cancel(3*X-Y-6*u/((1+R)*(3+R))) == 0)
d = 1-R+R**2
# Reflected rays. Split the first integrand and normalize by R^3/2.
boundary = R**2/(2*d)
ok("sector primitive decomposition", boundary.subs(R, 0) == 0 and
   sp.cancel(boundary.diff(R) + R**2/(2*d**2) - R/d**2) == 0)
terms = 1/(1+R) + 1/(1+R)**2 + 2/(3*(1+R)**3)
ok("normalized deficit boundary terms",
   sp.cancel(2*(R**2-primitive-boundary)/R**3 - terms + (1-R)/d) == 0)
t = sp.symbols("t", nonnegative=True)
ok("normalized remainder after scaling",
   sp.cancel((R**2/d**2).subs(R, R*t)*R/R**3 - t**2/(1-R*t+(R*t)**2)**2) == 0)
ok("sector denominator lower bound", sp.expand(d-(R-sp.S.Half)**2) == sp.Rational(3,4))
h = terms - 4*(1-R)/3 - sp.Rational(16,27)
ok("convexity of the deficit bound",
   sp.cancel(h.diff(R,2)-2*(R**2+5*R+8)/(1+R)**5) == 0)
ok("endpoint of the deficit bound", h.subs(R,sp.S.Half) == sp.Rational(4,81)
   and h.diff(R).subs(R,sp.S.Half) == -sp.Rational(8,81))
g = u*(1-8*u/7)/(2+u)*((3+2*u)/(2*(1+u)**2))**2
ok("pressure gap factor", sp.cancel(g-(1-8*u/7)/(u*(2+u))*
   (u/(1+u)*(1+1/(2*(1+u))))**2) == 0)
ok("logarithmic derivative", sp.cancel(g.diff(u)/g -
   (1/u-8/(7-8*u)-1/(2+u)+4/(3+2*u)-4/(1+u))) == 0)
ok("pressure gap at endpoint", sp.Rational(71, 300)*g.subs(u, sp.Rational(2, 15)) < sp.Rational(1, 49))
total = 8*sp.sqrt(A0)*(sp.sqrt(2)-1)+6*sp.sqrt(sp.pi)*(2*sp.sqrt(5)-3-sp.sqrt(2))+sp.Rational(1,7)
print("     uniform transfer bound", sp.N(total, 10), "vs", sp.N(2*sp.sqrt(sp.pi), 10))

# Direct drift bounds on the ordered sandwich.
p1, p2, p3, p4 = pressures = sp.symbols("p1:5")
def drift(pi):
    return sum(pi-pj for pj in (0, *pressures))/4

ok("quadrangular drift slacks",
   sp.expand(p1-4*drift(p1)-sum(pj-p1 for pj in (p2,p3,p4))) == 0 and
   sp.expand(2*p2-p1-4*drift(p2)-(p3-p2)-(p4-p2)) == 0)
for pi, pj in ((p3,p4),(p4,p3)):
    mean = (pi + (pi-p1) + (pi-p2))/3
    ok(f"mean curvature minus drift for {pi}",
       sp.expand(mean-drift(pi)-(3*pj-p1-p2)/12) == 0)
ok("circular segment at equal pressures",
   sp.simplify((4*sp.pi/3-sp.sin(4*sp.pi/3))/2-C2) == 0)
