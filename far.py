# SPDX-License-Identifier: Apache-2.0
"""Integer upper sums for non-neighboring layers in far.md."""
from fractions import Fraction as F

P = 10**12
D = 9 * 10000
L = 24
J = 12


def ceil_ratio(x, y):
    return (x + y - 1) // y


def layer(j, shift):
    vertical = horizontal = 0
    for m in range(-L, L+1):
        for n in range(-L, L+1):
            u, v = 3*m + shift, 3*n + shift
            r = 96**2 * (u*u + u*v + v*v)
            x = r + 9 * (76*j)**2
            # r and x both have the common implicit denominator D.
            vertical += ceil_ratio(P * 67 * j**2 * D**5, x**5)
            horizontal += ceil_ratio(
                P * (120000*r + j*j*D) * D**4, 1000*x**5)
    return vertical, horizontal


def verify():
    ratio = F(1000, 999)
    assert 96 * ratio**8 < 100
    assert 96 * ratio**10 * F(11, 10) * F(99, 96)**2 < 120
    assert 96 * ratio**10 * 11 * F(1, 10000)**2 < F(1, 1000)
    assert 96 * F(83, 100)**2 < 67
    d, h = F(48, 100), F(76, 100)
    assert F(96, 100)**2 * F(3, 4) * (L+1-F(1, 3))**2 > 20**2
    tail_sites = (100 * (1+d/20)**8 * sum(j*j for j in range(2, J+1))
                  / (3*d**2 * 19**6))
    tail_layers = (100 * (1+d/(h*(J+1)))**8
                   / (3*d**2 * h**6 * 3*J**3))
    assert tail_sites + tail_layers < F(1, 2)
    vertical = horizontal = 0
    for j in range(2, J+1):
        cases = [layer(j, i) for i in (0, 1)]
        vertical += j*j*max(v for v, _ in cases)
        horizontal += j*j*max(u for _, u in cases)
    assert vertical < 50 * P
    assert horizontal < 18 * P
    print("Finite vertical and horizontal sums in units of 10^-12:",
          vertical, horizontal)
    print("Both omitted sums bounded by 1/2. PASS")


if __name__ == "__main__":
    verify()
