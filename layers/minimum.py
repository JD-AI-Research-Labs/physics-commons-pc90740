# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for minimum.md. Python 3.11, standard library."""

from collections import Counter
from fractions import Fraction as F

R = 48
rho = F(45, 100)
scale = 10**24
lo = (F("0.9216"), F("0.5776"))
hi = (F("0.9801"), F("0.6889"))
centre = (F("0.943373"), F("0.628738"))
avg = (F("0.957"), F("0.650"))
radius = F("0.000032")


def shells():
    # m = 3 times squared horizontal length for side 1, n = layer squared
    result = Counter()
    span = range(-2*R, 2*R+1)
    for k in (0, 1):
        horizontal = Counter(3*(i*i+i*j+j*j+k*(i+j))+k
                             for i in span for j in span)
        for layer in range(k, 2*R+1, 2):
            n = layer**2
            for m, multiplicity in horizontal.items():
                if 0 < 3072*m+5776*n <= 10000*R**2:
                    result[m, n] = multiplicity*(1 if layer == 0 else 2)
    return result


def squared(v, m, n):
    return v[0]*m/3 + v[1]*n


def main():
    assert 4*min(lo) > 1 and lo[0]/3+lo[1] > (2*rho)**2
    assert lo[0] > (2*rho)**2 and 4*lo[1] > (2*rho)**2
    tail = (1+rho/R)**6 / (2*rho**3*(R-rho)**3)
    assert 6*tail/lo[1] < F("0.00057")
    assert 24*tail/lo[1]**2 < F("0.004")
    count = shells()
    assert count[3, 0] == count[1, 1] == 6
    lower, upper = [0, 0], [0, 0]
    general, averaged = [0, 0, 0], [0, 0, 0]
    for (m, n), c in count.items():
        direction = (m, 3*n)
        t = squared(centre, m, n)
        k = (scale*c*(t**-4-t**-7)) // 1
        for i, z in enumerate(direction):
            lower[i] += k*z
            upper[i] += (k+1)*z
        t0 = squared(lo, m, n)
        if (m, n) in ((3, 0), (1, 1)):
            t1 = squared(hi, m, n)
            assert t1**3 < F(14, 5)
            endpoints = (t1, squared(avg, m, n))
        else:
            assert t0**3 > F(14, 5)
            endpoints = (t0, t0)
        for data, t in zip((general, averaged), endpoints):
            k = (scale*c*(7*t**-8-4*t**-5)/3) // 1
            for i, z in enumerate((m*m, 3*m*n, 9*n*n)):
                data[i] += k*z

    assert sum(F(max(abs(a), abs(b)), scale)**2
               for a, b in zip(lower, upper)) < F("0.00016")**2
    assert 23*radius > F("0.00016")+F("0.00057")
    assert all(x < y-radius < y+radius < z
               for x, y, z in zip(lo, centre, hi))
    A, H = centre
    assert (H+radius)/(A-radius) < F(2, 3)-F(1, 8000)
    assert (H-radius)/(A+radius) > F(2, 3)-F(1, 4000)
    assert all((2*(x+radius)+y)/3 < z for x, y, z in zip(centre, hi, avg))

    for data, targets in ((general, (23, 23)), (averaged, (54, 42))):
        x, y, z = (F(n, scale) for n in data)
        x -= targets[0]+F("0.004")
        z -= targets[1]+F("0.004")
        assert x > 0 and x*z > y*y

    assert A-radius > F("0.97")**2 and H-radius > F("0.79")**2
    assert 54*F("1.93")**2/2 > 100 and 42*F("1.55")**2/2 > 50
    print(len(count), "shell pairs. Gradient, both Hessian bounds and location passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
