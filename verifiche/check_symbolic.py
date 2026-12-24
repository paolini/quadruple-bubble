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

# --- Lemma 4.? decoration dilation: orbit sum, H, N, factorization
r, c, phi = sp.symbols('r c phi', real=True)
D = 1 + r**6 - 2*c*r**3
Apoly = 1 + 4*r**2 + 9*r**4 + 4*r**6 + r**8 + 4*c*r**3 + 4*c*r**5
H = 3*Apoly/D**2
# numeric check of orbit identity
import math, random
mx = 0
for _ in range(200):
    rv, ph = random.uniform(0, .5), random.uniform(-math.pi, math.pi)
    lhs_ = sum(abs(1 - rv*complex(math.cos(ph + 2*math.pi*k/3), math.sin(ph + 2*math.pi*k/3)))**-4 for k in range(3))
    rhs_ = float(H.subs({r: rv, c: math.cos(3*ph)}))
    mx = max(mx, abs(lhs_ - rhs_)/rhs_)
ok("orbit sum = H(r, cos 3phi)  (200 random pts)", mx < 1e-12)
Npoly = sp.expand(sp.cancel(D**3*(H + 8*r*sp.diff(H, r))/3))
dN = 2*r**3*(97 + 206*r**2 + 135*r**4 - 146*r**6 - 127*r**8 + 184*c*r**3 + 56*c*r**5)
ok("d_c N formula", sp.expand(sp.diff(Npoly, c) - dN) == 0)
Q = 1 + 2*r + 69*r**2 - 61*r**3 - 29*r**4 - 219*r**5 - 62*r**6 - 31*r**7
ok("N(r,-1) = (1+r)(1-r+r^2)^3 Q(r)", sp.expand(Npoly.subs(c, -1) - (1 + r)*(1 - r + r**2)**3*Q) == 0)
ok("97-184/8-56/32-146/64-127/256 = 17785/256", Fr(97) - Fr(184, 8) - Fr(56, 32) - Fr(146, 64) - Fr(127, 256) == Fr(17785, 256))
# is N linear in c? (needed for N >= N(r,-1) argument only via d_c N > 0, fine either way)
print("     deg_c N =", sp.degree(Npoly, c))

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

# --- pressure gap arithmetic
q = Fr(6, 7)
ok("(1/q-1)+(2/3)(1-q)(3/4) = 5/21", (1/q - 1) + Fr(2, 3)*(1 - q)*Fr(3, 4) == Fr(5, 21))
ok("7^15 > 2^31 3^7", 7**15 > 2**31*3**7)
print("     7^15/(2^31 3^7) =", 7**15/(2**31*3**7))
ok("(3/4)^(8/15) > 6/7 numerically", (3/4)**(8/15) > 6/7)
expr = sp.sqrt(sp.pi/2 + 1/s3)*5*(s3 + 1)/(68 + 5*s3)
print("     sqrt(C3)*5(sqrt3+1)/(68+5sqrt3) =", sp.N(expr), " vs 4/15 =", 4/15)
ok("286/133 < 484/225", Fr(286, 133) < Fr(484, 225))
ok("22/15*55/307 = 242/921 < 4/15", Fr(22, 15)*Fr(55, 307) == Fr(242, 921) and Fr(242, 921) < Fr(4, 15))
ok("rho-1 = 5(sqrt3+1)/63 from 5/21 / ((3sqrt3-3)/2)", sp.simplify(sp.Rational(5, 21)/((3*s3 - 3)/2) - 5*(s3 + 1)/63) == 0)

# --- comparable drift: 659 sqrt3 > 362 pi, and derivation
A0 = (sp.pi - s3)/2; C2 = 2*sp.pi/3 + s3/4; C3 = sp.pi/2 + 1/s3
ok("(17/18)^2 A0 < C2/4  <=>  659 sqrt3 > 362 pi",
   sp.simplify(((C2/4 - sp.Rational(289, 324)*A0)*1296).expand() - (659*s3 - 362*sp.pi)) == 0)
print("     659 sqrt3 - 362 pi =", sp.N(659*s3 - 362*sp.pi), ";  C2/4 - (17/18)^2 A0 =", sp.N(C2/4 - sp.Rational(289, 324)*A0))
ok("659*19*7 > 362*22*11", 659*19*7 == 87647 and 362*22*11 == 87604)

# --- finite transfer constants
h = lambda u: 4*sp.sqrt(u + sp.Rational(1, 4)) - 3*sp.sqrt(u) - sp.sqrt(u + 1)
Cn = 4*sp.sqrt(C2)*(sp.sqrt(2) - 1) + 6*sp.sqrt(sp.pi)*h(1) + sp.Rational(4, 15)
Cf = 8*sp.sqrt(A0)*(sp.sqrt(2) - 1) + 6*sp.sqrt(sp.pi)*h(2) + sp.Rational(4, 15)
print("     C_near =", sp.N(Cn, 8), " C_far =", sp.N(Cf, 8), " 53/15 =", 53/15, " 2sqrt(pi) =", sp.N(2*sp.sqrt(sp.pi), 8))
ok("rational bounds sqrt(C2)<35/22, sqrt(A0)<6/7, sqrt(pi)<16/9, h(1)<23/396, h(2)<1/32",
   all(sp.N(e) > 0 for e in (sp.Rational(35, 22) - sp.sqrt(C2), sp.Rational(6, 7) - sp.sqrt(A0), sp.Rational(16, 9) - sp.sqrt(sp.pi),
                             sp.Rational(23, 396) - h(1), sp.Rational(1, 32) - h(2))))
ok("29/11+184/297+4/15 = 5231/1485 < 53/15", Fr(29, 11) + Fr(184, 297) + Fr(4, 15) == Fr(5231, 1485) < Fr(53, 15))
ok("20/7+1/3+4/15 = 121/35 < 53/15", Fr(20, 7) + Fr(1, 3) + Fr(4, 15) == Fr(121, 35) < Fr(53, 15))
ok("4*35/22*(99/70-1) = 29/11", 4*Fr(35, 22)*(Fr(99, 70) - 1) == Fr(29, 11))
ok("8*6/7*(29/70) < 20/7", 8*Fr(6, 7)*Fr(29, 70) < Fr(20, 7))
ok("2*161/72-3-140/99 = 23/396", 2*Fr(161, 72) - 3 - Fr(140, 99) == Fr(23, 396))
ok("(161/72)^2 > 5", Fr(161, 72)**2 > 5)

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
ok("Q lower bound on [0,1/2]", 69 - sum(Fr(v, 2**k) for k,v in
   enumerate([61,29,219,62,31], 1)) == -Fr(31,32) and 2-Fr(31,32) > 0)
ok("pressure gap factors", pu/2 + 1/l3 == Fr(286,133) < Fr(22,15)**2
   and u3 < Fr(7,4) and 5*(Fr(7,4)+1)/(68+5*Fr(7,4)) == Fr(55,307))
A_hi, C_lo, C_hi = (pu-l3)/2, 2*pl/3+l3/4, 2*pu/3+u3/4
ok("first two comparable drift comparisons", max(pu/16, 9*A_hi/16) < C_lo/4)
ok("last comparable drift comparison", 659*l3 > 362*pu)
ok("upper bounds for C2, A0 and pi", C_hi < Fr(35,22)**2
   and A_hi < Fr(6,7)**2 and pu < Fr(16,9)**2)
ok("h(1) and h(2)", 2*u5-3-l2 == Fr(23,396) and 6-3*l2-l3 < Fr(1,32))
ok("near and far contributions", 6*Fr(16,9)*Fr(23,396) == Fr(184,297)
   and 6*Fr(16,9)*Fr(1,32) == Fr(1,3))
ok("strict final margin > 1/150", (Fr(53,15)+Fr(1,150))**2 < 4*pl)
