# SPDX-License-Identifier: Apache-2.0
"""Rational majorants for distant.md. Run with Python 3.11, standard library only."""
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("Distant-layer inequality failed")


def exp_interval(x):
    """Bound exp(x) using the positive Taylor series through degree 30."""
    check(0 < x < 32)
    total = term = Q(1)
    for n in range(1, 31):
        term *= x/n
        total += term
    return total, total + term*x/31/(1-x/32)


# Machin identity, alternating series on (0,1).
pi_lo, pi_hi = Q("3.14"), Q(22, 7)
a, b = Q(1, 5), Q(1, 239)
check(pi_lo < 16*(a-a**3/3) - 4*b)
check(16*(a-a**3/3+a**5/5) - 4*(b-b**3/3) < pi_hi)
root_lo, root_hi = Q("1.732"), Q("1.733")
check(root_lo**2 < 3 < root_hi**2)

amin, amax, h = Q(".96"), Q(".99"), Q(".76")
k, K, U = Q("7.32"), Q("7.57"), Q("2.5")
check(2*pi_hi/(root_lo*amin**2) < 4)
check(k < 4*pi_lo/(root_hi*amax))
check(4*pi_hi/(root_lo*amin) < K)
check(K/(4*h) < U)
check(h*k > Q("5.56") and 2*pi_lo*h/amax > Q("4.75"))
x = Q("11.12")
check(2*Q("5.56") == x < 4*Q("4.75") and x > 4)
check(pi_hi/(2*x) < Q(".38")**2)
for nu, bound in [(2, Q("1.2")), (3, Q("1.6")), (5, 4)]:
    check(exp_interval(nu**2/(2*x))[1] < bound)
b, q = Q(".00385"), Q(".009")
check(exp_interval(Q("5.56"))[0]*b > 1)
check(exp_interval(Q("4.75"))[0]*q > 1)

# First ring and the other rings, respectively.
check(4*U**3 < 120 and 5*U**3 < 240)
check(max(2*Q("1.2")*U**2/8, 4*U**5/60) < 7)
v = k/(4*h)
C1 = 3*4*Q(".38")*k**2*2*Q("1.2")*v**2*(1-v**3/120)
C2 = 3*4*Q(".38")*K**2*7
check(0 < Q(9, 4)*b < 1 and 0 < Q(9, 4)*q**2 < 1)
first = 4*b**2/(1-Q(9, 4)*b)


def rest(m):
    check(0 < Q(3, 2)**m*q**2 < 1)
    return 4*2**m*q**4/((1-Q(9, 4)*q**2)*(1-Q(3, 2)**m*q**2))


def report(name, value, limit):
    check(0 < value < limit)
    # Display an upper bound rounded upwards to one millionth.
    scaled = -((-10**6*value.numerator)//value.denominator)
    check(Q(scaled, 10**6) < limit)
    print(f"{name} <= {scaled//10**6}.{scaled%10**6:06d}")


H1, H2 = C1*first, C2*rest(8)
report("Horizontal first ring", H1, Q(".18"))
report("Horizontal other rings", H2, Q(".013"))
report("Weighted horizontal bound", H1+H2, Q(1, 5))

# In the identity U_zz = -Delta_s U + 132 G_7 - 60 G_4, keep only G_4.
zeta = sum(Q(1, j**4) for j in range(2, 9)) + Q(1, 3*8**3)
zero = 80*zeta/h**6
modes = 6*4*Q(".38")*20*Q("1.6")*U**3*(first+rest(4))
report("Weighted 60 G_4 zero mode", zero, Q("34.224"))
report("Weighted 60 G_4 remaining modes", modes, Q(".281"))
report("Weighted vertical loss", zero+modes+2*(H1+H2), Q(35))
check(Q(115-35, 2) == 40)
print("PASS")
