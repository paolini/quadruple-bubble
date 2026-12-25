"""Symbolic / exact-arithmetic checks of identities in unequal_planar_quadruple_bubbles.tex."""
import sympy as sp
from fractions import Fraction as Fr

def ok(name, cond):
    if not cond:
        raise AssertionError(name)
    print("OK  ", name)

s3 = sp.sqrt(3)

# --- Thm 2.1 (Reuleaux): f_i = 2t/(1+sqrt3 t), t1t2+t2t3+t3t1=1  =>  e2(f) = 3 sqrt3 fbar - 2
t1, t2 = sp.symbols('t1 t2', positive=True)
t3 = (1 - t1*t2)/(t1 + t2)
f = [2*t/(1 + s3*t) for t in (t1, t2, t3)]
fbar = sum(f)/3
e2 = f[0]*f[1] + f[1]*f[2] + f[2]*f[0]
ok("eq:f-e2  f1f2+f2f3+f3f1 = 3 sqrt3 fbar - 2", sp.simplify(e2 - (3*s3*fbar - 2)) == 0)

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
vals = [abs(sp.N(((lhs - rhs)/rhs).subs(a, sp.Rational(k, 20)), 60)) for k in (2, 8, 14, 20, 26, 31)]
ok("eq:Ksecond K'' = N(2a)/(4 sin^4 a)  (6 exact pts, 60 digits)", max(vals) < 1e-40)
# N derivatives
ok("N'(s) formula", sp.simplify(sp.diff(N, s) - (2*s*sp.cos(s + sp.pi/6) - s3*sp.sin(s) - 2*sp.cos(s) + 2)) == 0)
ok("N''(s) formula", sp.simplify(sp.diff(N, s, 2) - (sp.sin(s) - 2*s*sp.sin(s + sp.pi/6))) == 0)
ok("N'''(s) formula", sp.simplify(sp.diff(N, s, 3) - (-2*s*sp.cos(s + sp.pi/6) - s3*sp.sin(s))) == 0)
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
Phi_rad = sp.Rational(2,3)*r**4*(1-2*r)/(1-r**2)**2
ok("radial tangent", sp.cancel(G_rad-line-(3*r-1)**2*(r+2)/(6*(1+r)**2)) == 0)
ok("radial primitive", sp.cancel(Phi_rad.diff(r)
   - 4*r**3/(1-r**2)**3*(line-r*(1-2*r**2)/6)) == 0)
ok("primitive endpoints", Phi_rad.subs(r,0) == Phi_rad.subs(r,sp.Rational(1,2)) == 0)

# --- lossbound: derivative numerator of 6r^3/((1+r+r^2)(1+2r^2))
R6 = 6*r**3/((1 + r + r**2)*(1 + 2*r**2))
num = sp.factor(sp.numer(sp.together(sp.diff(R6, r))))
ok("lossbound derivative numerator = 6r^2(3+2r+3r^2-2r^4)", sp.expand(num - 6*r**2*(3 + 2*r + 3*r**2 - 2*r**4)) == 0)
ok("6r^3/((1+r+r^2)(1+2r^2)) at r=1/2 = 2/7", R6.subs(r, sp.Rational(1, 2)) == sp.Rational(2, 7))
ok("2/7+1/8 = 23/56 and 1-2*23/56 = 5/28", Fr(2, 7) + Fr(1, 8) == Fr(23, 56) and 1 - 2*Fr(23, 56) == Fr(5, 28))
t = sp.symbols('t', positive=True)
G = (2*t - sp.sin(2*t))/(8*sp.sin(t)**3)
ok("G'(t) formula", sp.simplify(sp.diff(G, t) - (4*sp.sin(t)**3 - 3*(2*t - sp.sin(2*t))*sp.cos(t))/(8*sp.sin(t)**4)) == 0)

# --- two-side lemma: physical third circle, k3(rho)
aa, bb, rho = sp.symbols('a b rho', real=True)
X, Y = sp.symbols('X Y', real=True)
z = X + sp.I*Y
eta = aa + sp.I*bb
w = z/(1 - sp.conjugate(eta)*z)
circ = sp.expand(sp.simplify((w*sp.conjugate(w) - rho*(w + sp.conjugate(w))/2 - rho**2/2)*(1 - sp.conjugate(eta)*z)*(1 - eta*sp.conjugate(z))))
claimed = (1 + aa*rho - (aa**2 + bb**2)*rho**2/2)*(X**2 + Y**2) + (-rho + aa*rho**2)*X + bb*rho**2*Y - rho**2/2
ok("physical third circle equation", sp.simplify(sp.expand(circ) - sp.expand(claimed)) == 0)
# curvature of circle alpha|z|^2+beta X+gamma Y+delta=0 is |2 alpha|/|grad| with |grad|^2 = beta^2+gamma^2-4 alpha delta
al = 1 + aa*rho - (aa**2 + bb**2)*rho**2/2
grad2 = (-rho + aa*rho**2)**2 + (bb*rho**2)**2 - 4*al*(-rho**2/2)
ok("|grad| = sqrt3 rho on the circle", sp.simplify(sp.expand(grad2) - 3*rho**2) == 0)
k3 = 2*al/(s3*rho)
ok("k3(rho) formula", sp.simplify(k3 - (2/(s3*rho) + 2*aa/s3 - (aa**2 + bb**2)*rho/s3)) == 0)

# --- pressure formula r_theta(s) and threshold L_theta
th = sp.symbols('theta', real=True)
cc = -s/s3   # centre of side circle facing Sigma_0
curv = ((cc - sp.cos(th))**2 + sp.sin(th)**2 - s**2)/s
ok("r_theta(s) = 1/s + 2cos/sqrt3 - 2s/3", sp.simplify(curv - (1/s + 2*sp.cos(th)/s3 - 2*s/3)) == 0)
b = sp.cos(th)/s3 + sp.sin(th)
L = 2/(b + sp.sqrt(b**2 + sp.Rational(8, 3)))
rL = 1/L + 2*sp.cos(th)/s3 - 2*L/3
ok("r_theta(L_theta) = p2", all(abs(sp.N((rL - (s3*sp.cos(th) + sp.sin(th))).subs(th, v))) < 1e-12 for v in (0, .3, .7, 1.0)))
ok("L(0)=sqrt3/2, L(pi/3)=(3-sqrt3)/2",
   sp.simplify(L.subs(th, 0) - s3/2) == 0 and sp.simplify(L.subs(th, sp.pi/3) - (3 - s3)/2) == 0)
p1 = s3*sp.cos(th) - sp.sin(th); p2 = s3*sp.cos(th) + sp.sin(th)
ok("kappa^2(p1^2-p1p2+p2^2)=3", sp.simplify(p1**2 - p1*p2 + p2**2 - 3) == 0)
ok("r_theta(sqrt3/2) = (1+2cos)/sqrt3", sp.simplify((1/s + 2*sp.cos(th)/s3 - 2*s/3).subs(s, s3/2) - (1 + 2*sp.cos(th))/s3) == 0)

# --- pressure gap and finite transfer
A0 = (sp.pi - s3)/2; C2 = 2*sp.pi/3 + s3/4; C3 = sp.pi/2 + 1/s3
ok("pressure ratio bound", sp.simplify(
    2/s3 - 1 + (1-s3/2)/3 - (s3/2 - sp.Rational(2, 3))) == 0)
x = sp.symbols("x", positive=True)
f = 4*sp.sqrt(1+x/4) - 3 - sp.sqrt(1+x)
ok("Jensen correction vanishes at zero", f.subs(x, 0) == 0)
ok("second derivative of the Jensen correction", sp.expand(
    f.diff(x, 2) - 1/(4*(1+x)**sp.Rational(3, 2))
    + 1/(16*(1+x/4)**sp.Rational(3, 2))) == 0)
for w in (0, 1):
    drift = sp.Max(sp.sqrt(C2)/2, sp.sqrt(A0)*(1-w/(6*sp.sqrt(5))))
    endpoint = 8*(sp.sqrt(2)-1)*drift + 6*sp.sqrt(sp.pi)*f.subs(x, 1)*w + sp.Rational(1, 4)
    print(f"     F({w}) =", sp.N(endpoint, 10))

# --- K lemma constants
print("     sqrt(pi)=%.4f 2sqrtC2=%.4f 3sqrtA0=%.4f 4sqrtA0=%.4f" % tuple(float(sp.N(e)) for e in (sp.sqrt(sp.pi), 2*sp.sqrt(C2), 3*sp.sqrt(A0), 4*sp.sqrt(A0))))
# --- boundary lemma: 2 prod sin(A_i) >= 1/4 for A_i in (pi/6, 2pi/3), sum = pi
print("     inf 2 prod sin A_i (boundary value at (pi/6,pi/6,2pi/3)) =", sp.N(2*sp.sin(sp.pi/6)**2*sp.sin(2*sp.pi/3)))
# --- saturation constants
rr = sp.symbols('rr', positive=True)
ok("area of D_rho with rho=2/(sqrt3 p) = C3/p^2", sp.simplify((s3/4 + 3*sp.pi/8)*(2/(s3*rr))**2 - C3/rr**2) == 0)
ok("segment of turning 4pi/3: (4pi/3 - sin(4pi/3))/2 = C2", sp.simplify((4*sp.pi/3 - sp.sin(4*sp.pi/3))/2 - C2) == 0)

# Rational certificates using the elementary bounds on pi in the paper.
pl, pu = Fr(157, 50), Fr(22, 7)
l2, u2 = Fr(140, 99), Fr(99, 70)
l3, u3, u5 = Fr(19, 11), Fr(26, 15), Fr(161, 72)
ok("radical bounds", l2**2 < 2 < u2**2 and l3**2 < 3 < u3**2 and u5**2 > 5)
ok("loss bound at r=1/2", Fr(1,48) + Fr(1,21) == Fr(23,336) == Fr(23,56)/6)
ok("pressure gap constants", u3/2-Fr(2,3) == Fr(1,5) and pu/2+1/l3 < Fr(9,4))
A_hi, C_lo, C_hi = (pu-l3)/2, 2*pl/3+l3/4, 2*pu/3+u3/4
ok("drift comparisons", max(pu/16, 9*A_hi/16, A_hi*(1-1/(6*u5))**2) < C_lo/4
   and C_hi/4 < (pl-u3)/2)
ok("upper bounds for C2, A0 and pi", C_hi < Fr(35,22)**2
   and A_hi < Fr(6,7)**2 and pu < Fr(16,9)**2)
ok("F(0) < 2 sqrt(pi)", (8*Fr(6,7)*(u2-1) + Fr(1,4))**2 < 4*pl)
ok("F(1) < 2 sqrt(pi)",
   (4*Fr(35,22)*(u2-1) + 6*Fr(16,9)*(2*u5-3-l2) + Fr(1,4))**2 < 4*pl)
