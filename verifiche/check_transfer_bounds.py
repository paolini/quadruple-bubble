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
l2, u2 = F(140, 99), F(99, 70)
l3, u3, u5 = F(19, 11), F(26, 15), F(161, 72)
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

check("eq:pressure-gap-constants",
      u3/2 - F(2, 3) == F(1, 5) and pu/2 + 1/l3 < F(9, 4))

# The fourth-rank term at w=1 increases with sqrt(5).
check("eq:drift-constants",
      max(pu/16, 9*au/16, au*(1-1/(6*u5))**2) < cl/4
      and cu/4 < al)

c, a, p = F(35, 22), F(6, 7), F(16, 9)
h1 = F(23, 396)
check("eq:finite-transfer-factors",
      cu < c*c and au < a*a and pu < p*p and 2*u5-3-l2 == h1)

# Square the positive upper bounds for F(0) and F(1).
check("eq:finite-transfer-constants",
      8*a*(u2-1) < F(20, 7) and (F(20, 7) + F(1, 4))**2 < 4*pl
      and 4*c*(u2-1) == F(29, 11) and 6*p*h1 == F(184, 297)
      and (F(29, 11) + F(184, 297) + F(1, 4))**2 < 4*pl)
