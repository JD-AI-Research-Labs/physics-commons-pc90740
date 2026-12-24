"""Exact rational bounds for stacking.md. Python 3, standard library only."""
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("stacking certificate failed")


def exp_bounds(x):
    # Taylor polynomial through degree 60 and geometric bound on the rest.
    check(0 < x < 62)
    term = total = Q(1)
    for k in range(1, 61):
        term *= x / k
        total += term
    return total, total + (term * x / 61) / (1 - x / 62)


# Alternating arctangent bounds and Machin's identity.
lo, hi = Q("3.14"), Q(22, 7)
a, b = Q(1, 5), Q(1, 239)
check(lo < 16*(a-a**3/3)-4*b)
check(16*(a-a**3/3+a**5/5)-4*(b-b**3/3) < hi)
g, G = Q("1.732"), Q("1.733")
check(g*g < 3 < G*G)
amin, amax, h = Q(".96"), Q(".99"), Q(".76")
kmin, kmax = Q("7.30"), Q("7.57")
check(kmin < 4*lo/(G*amax) and 4*hi/(g*amin) < kmax)
check(Q("3.6") < 2*lo/(G*amax**2) and 2*hi/(g*amin**2) < 4)
check(h*kmin > Q("5.5") and 2*lo*h/amax > Q("4.75"))
xmax = Q("12.6")
check(kmax*Q("1.66") < xmax)
check(lo/(2*xmax) > Q(".35")**2 and hi/22 < Q(".38")**2)
check(exp_bounds(Q(4,22))[1] < Q("1.25"))
check(exp_bounds(Q(25,22))[1] < 4)
check(exp_bounds(xmax)[1]*Q(".0000033") < 1)
q, w = Q(".009"), Q(".0041")
check(exp_bounds(Q("4.75"))[0]*q > 1)
check(exp_bounds(Q("5.5"))[0]*w > 1)

u, U, V = Q("2.19"), Q("2.5"), Q("1.7")
check(kmin/(2*Q("1.66")) > u)
check(kmax/(4*h) < U and kmax/(6*h) < V)
check(1-4*U**3/120 > 0)
main = 9*Q("3.6")*2*u**2*(1-4*U**3/120)*Q(".35")*Q(".0000033")
r = Q(3, 2)
check(r**6*q**2 < 1 and r*w < 1 and r*q**2 < 1)
loss = 36*Q(".38")*4*U**5/60 * 64*q**4/(1-r**6*q**2)
tail = 36*Q(".38")*(2*Q("1.25")*V**2+4*V**5/60) * (
    2*w**3/(1-r*w) + 128*q**6/((1-r**6*q**3)*(1-r*q**2)))
check(main > Q(".000172"))
check(loss < Q(".000038"))
check(tail < Q(".000016"))
check(main-loss-tail > Q(".0001"))
print("PASS: main > 172e-6, second-layer loss < 38e-6, weighted tail < 16e-6")
print("PASS: energy gain per removed ABC defect > 1/10000")
