# SPDX-License-Identifier: Apache-2.0
"""Rational curvature checks for shape.md. Python 3.11, standard library."""

from collections import Counter
from fractions import Fraction as F

R = 8
left, right = F(19, 20), F(21, 20)
scale = 10**12


def shells(period):
    result = Counter()
    # The sign of the horizontal shift does not affect a full layer sum.
    for j in range(2*R+1):
        s = 0 if j % period == 0 else 1
        for i in range(-2*R, 2*R+1):
            for l in range(-2*R, 2*R+1):
                m = 3*(i*i+i*l+l*l+s*(i+l))+s
                n = 2*j*j
                if 0 < m+n <= 3*R**2:
                    assert m+n >= 3
                    result[F(m, 3), F(n, 3)] += 1 if j == 0 else 2
    return result


def check(counts, k):
    p = 2*k//3
    c = F(3, k)

    def Q(z):
        return p*(p-1)-k*(4*p+2)*z+4*k*(k+1)*z*z

    vertex = F(4*p+2, 8*(k+1))
    top = Q(1)
    assert 0 < vertex < 1 and top >= max(Q(0), -Q(vertex))
    tail = (24*(1+F(1, 2*R))**(2*k)
            / ((2*k-3)*(R-F(1, 2))**(2*k-3)))
    error = c*top*right**(p-2)*left**(-2*k)*tail
    bounds = (76, 84) if k == 6 else (31, 36)
    for i in range(20):
        l = left+F(i, 200)
        r = l+F(1, 200)
        lo = hi = 0
        for (u, w), m in counts.items():
            a = u+w*l*l
            b = u+w*r*r
            y = w*l*l/a
            z = w*r*r/b
            q0 = Q(max(y, min(vertex, z)))
            q1 = max(Q(y), Q(z))
            low = scale*m*c*l**(p-2)/b**k
            high = scale*m*c*r**(p-2)/a**k
            lo += (q0*(low if q0 >= 0 else high)) // 1
            hi -= (-q1*(high if q1 >= 0 else low)) // 1
        assert F(lo, scale)-error > bounds[0]
        assert F(hi, scale)+error < bounds[1]
    assert r == right


def consequences():
    # Coarse input intervals at 1 are proved in sums.md.
    d = F(1, 20)
    ap, bp = F("0.003"), F("0.013")
    assert F("6.06")-d*ap > 6 and F("6.07")+d*ap+42*d*d < F("6.2")
    assert F("14.45")-d*bp > F("14.4") and F("14.46")+d*bp+18*d*d < F("14.6")
    assert ap+84*d < F("4.21") and bp+36*d < F("1.82")
    L = left**-2
    assert 76-36*L > 36
    lower = 12*6-2*L*F("14.6")
    upper = 4*F("4.21")+2*L*F("1.82")
    assert lower-upper**2/36 > 27
    assert L*bp/36 < F("0.00041") and bp/40 == F("0.000325")
    assert bp+36*F("0.00041") < F("0.028")
    assert F("0.028")**2/36 < F("0.000022")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for period, name in ((2, "HCP"), (3, "FCC")):
        counts = shells(period)
        for k in (6, 3):
            check(counts, k)
        print(name, len(counts), "shell pairs, both curvature bounds on 20 intervals.")
    consequences()
    print("Shape and profile inequalities passed.")
