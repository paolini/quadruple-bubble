"""Exact rational checks for the pressure and finite-transfer bounds."""
from fractions import Fraction as F
from math import pi


def check(label, condition):
    if not condition:
        raise ArithmeticError(label)
    print("OK", label)


# Only this sanity check uses floating point. The rational estimates
# assume the classical bounds on pi used in the paper.
assert 3.141 < pi < 3.142
pl, pu = F("3.141"), F("3.142")
l2, u2 = F("1.41421"), F("1.41422")
l3, u3, u5 = F("1.732"), F("1.733"), F("2.23607")
check("radical bounds", l2**2 < 2 < u2**2 and l3**2 < 3 < u3**2
      and 5 < u5**2 and F("1.772")**2 < pl < pu < F("1.773")**2)
check("eq:Ndef (chord bound)", pu/2 < l3)

al, au = (pl-u3)/2, (pu-l3)/2
cu = 2*pu/3 + u3/4
check("saturation", cu < pl)
check("three-drift", 9*au < 4*pl)
check("linear-pressure-bound", max(pu, 4*cu) < 16*al)

# The polynomial Q of the reflected density has Q'' >= 4 on r >= 0.
r = F(5, 12)
coeff = [2, -7, 2, 6, 4, 2, 4, 2]
q = sum(c*r**k for k, c in enumerate(coeff))
dq = sum(k*c*r**(k-1) for k, c in enumerate(coeff) if k)
check("eq:sector-contraction",
      2*coeff[2] == 4 and min(coeff[3:]) >= 0
      and q == F(637013, 17915904) > F(1, 32)
      and abs(dq) == F(559649, 1492992) < F(2, 5)
      and F(1, 32)-F(2, 5)**2/8 == F(9, 800) > 0)

u = F(2, 15)
g = u*(1-8*u/7)/(2+u)*((3+2*u)/(2*(1+u)**2))**2
check("eq:pressure-gap-constants",
      3*u*(2+u) + 8*u/7 == F(176, 175) > 1
      and 1/u - 8/(7-8*u) - F(1, 2) - 4 > 0
      and au < F(71, 100)
      and F(71, 300)*g == F(2167417, 106906880) < F(1, 49))

a, p, h = F("0.840"), F("1.773"), F("0.05793")
bound = 8*a*(u2-1) + 6*p*h + F(1, 7)
check("eq:finite-transfer-constants",
      au < a*a and 2*u5-3-l2 == h
      and bound == F(1239936209, 350000000) < F("3.544") == 2*F("1.772"))
