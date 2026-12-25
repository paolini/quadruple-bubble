"""Exact checks for Appendix A.

Run with Python 3. Each label identifies an equation in the paper.
"""
from fractions import Fraction as F


def check(label, condition):
    if not condition:
        raise ArithmeticError(label)
    print("OK", label)


# eq:elementary-bounds
# pi/4 = atan(1/2) + atan(1/3). Even partial sums of the
# alternating series lie below atan(x), odd ones above.
def partial(n):
    return 4 * sum((-1)**k * x**(2*k+1) / (2*k+1)
                   for x in (F(1, 2), F(1, 3)) for k in range(n))


pl, pu = F(157, 50), F(22, 7)
l2, u2 = F("1.41421"), F("1.41422")
l3, u3, u5 = F("1.732"), F("1.733"), F("2.23607")
check("eq:elementary-bounds",
      pl < partial(6) < partial(7) < pu
      and l2**2 < 2 < u2**2 and l3**2 < 3 < u3**2 and 5 < u5**2)

# Cubic identities after clearing denominators.
points = [F(k, 6) for k in range(4)]
def line(r):
    return F(2, 3) - F(3, 2)*r

check("eq:radial-tangent", all(
    4*(3+r*r) - 6*(1+r)**2*(1+line(r)) == (3*r-1)**2*(r+2)
    for r in points))

# Differentiate Phi by the product rule and divide by 4r^3/(1-r^2)^3.
check("eq:radial-primitive", all(
    F(2, 3)*(1-2*r-r*(1-r*r)/2) == line(r)-r*(1-2*r*r)/6
    for r in points))

# Lower and upper bounds for A0 and C2.
al, au = (pl-u3)/2, (pu-l3)/2
cl, cu = 2*pl/3 + l3/4, 2*pu/3 + u3/4
check("eq:loss-constants", F(1, 48) + F(1, 21) == F(23, 336)
      and 6*F(23, 336) == F(23, 56) and 1-2*F(23, 56) == F(5, 28))
check("eq:uniform-transfer-constants", max(pu, 4*cu) < 16*al)

# Reflected rays. Clear denominators after differentiation.
points = [F(k, 8) for k in range(5)]

def opposite(r):
    # Primitive r^2(3+r)/(6(1+r)^3).
    n = r*r*(3+r)
    return ((6*r+3*r*r)*(1+r)-3*n == 6*r
            and (9-4*r)*(1+r)-3*(3+r) == 2*r*(1-2*r))

def upper(r):
    d = 1-r+r*r
    n = r*r*(9+4*r)
    return ((18*r+12*r*r)*d-n*(2*r-1)-18*r
            == r*r*(1-2*r)*(3-2*r))

def paired(r):
    d, e = 1-r+r*r, (1+r)**2
    return (6*(2*d*e-(1+4*r/9)*e-(1-4*r/9)*d)
            == r*(r+3*(r+2)*(1-2*r)**2))

check("eq:sector-opposite", all(map(opposite, points))
      and 2/(3*(1+F(1, 2))) == F(4, 9))
check("eq:sector-primitive", all(map(upper, points)))
check("eq:sector-sum", all(map(paired, points)))

u = F(2, 15)
g = u*(1-8*u/7)/(2+u)*((3+2*u)/(2*(1+u)**2))**2
check("eq:pressure-gap-constants",
      3*u*(2+u) + 8*u/7 == F(176, 175) > 1
      and 1/u - 8/(7-8*u) - F(1, 2) - 4 > 0
      and au < F(71, 100) and F(71, 300)*g < F(1, 49))

a, p, h = F("0.84"), F("1.773"), F("0.058")
bound = 8*a*(u2-1) + 6*p*h + F(1, 7)
check("eq:finite-transfer-constants",
      au < a*a and pu < p*p and 2*u5-3-l2 < h
      and bound**2 < 4*pl)
