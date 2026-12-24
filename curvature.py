"""Exact finite inequalities in curvature.md. Run with Python 3."""
from collections import Counter
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("curvature bound failed")


def A(s):
    return 12 * (s**-4 - s**-7)


def B(s):
    return 168 * s**-8 - 96 * s**-5


def near(a, h):
    t = a*a/3
    s = t+h*h
    return 3 * (A(s) + B(s)*t/2)


amin, amax = Q(".96"), Q(".99")
hmin, hmax = Q(".76"), Q(".83")
ac, hc = Q(".97"), Q(".825")
lo, hi = Q(".884"), Q("1.016")
u, ds = Q(".0001"), Q(".00012")
check(amin**2/3+hmin**2-ds >= lo and amax**2/3+hmax**2+ds <= hi)
check(8*amin**2/3 > 2*hi and hi**3 < Q(7, 4))
check(near(ac, hmax) > 33 and near(amax, hc) > 33)
check(near(amax, hmax) > Q("30.73"))

# At horizontal squared radius below 9 both integer coordinates have modulus <4.
counts = Counter(i*i+i*j+j*j+i+j for i in range(-4, 5) for j in range(-4, 5)
                 if i*i+i*j+j*j+i+j < 9)
check(counts == {0: 3, 1: 3, 2: 6, 4: 6, 5: 3, 6: 6, 8: 3})
tail = Q(4, 3)*amin**-8*Q(2, 5)**6
check(tail < Q(".008"))


def shell_checks(a, h, first, second, loss):
    total = sum4 = Q(0)
    for k, count in counts.items():
        if not k:
            continue
        q = k + Q(1, 3)
        s = a*a*q + h*h
        r = {1: first, 2: second}.get(k, Q(1, 2))
        check(hmax**2 / (a*a*q + hmax**2) <= r)
        check(amax**2*q / (2*(amax**2*q+h*h)) <= r)
        alpha, beta = 96*r-12, 168*r-12
        check(s >= Q("1.8") and 4*alpha*s**3 >= 7*beta > 0)
        total += count * (-alpha*s**-4 + beta*s**-7)
        sum4 += count*s**-4
    check(total > -loss)
    check(sum4 + tail < Q(".42"))
    print("Finite-shell loss below", loss, "for lower endpoints", a, h)


shell_checks(amin, hmin, Q(".36"), Q(".4"), Q("7.36"))
shell_checks(ac, hc, Q(".355"), Q(".386"), Q("5.97"))

# Uniform displacement loss.
check(amax**2/3 < Q(".58")**2 and 2*Q(".58")*u + u*u < ds)
check(amax**2/6 < Q(".164") and hmin**2 > amax**2/6)
check(B(lo) < 280 and 1344*lo**-9 - 480*lo**-6 < 3100)
check(B(hi) > 3100*ds)
check(3*(140*ds + 3100*ds*Q(".164") + 280*hmax*u) < Q(".31"))
check(amin**2*Q(4, 3)+hmin**2 > Q("1.34")**2)
check(1248*u*(1-u)**-9*Q(".42") < Q(".06"))
for base, loss in ((33, Q("7.36")), (Q("30.73"), Q("5.97"))):
    check(base - loss - 36*Q(".008") - Q(".31") - Q(".06") > 24)
print("Neighboring-layer Hessian strictly above 24 I.")
