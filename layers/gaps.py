# SPDX-License-Identifier: Apache-2.0
"""Rational checks for gaps.md. Python 3.11, standard library only."""
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("Gap estimate failed")


def report(name, value, lower):
    """Display downward (lower=True) or upward rounding to six decimals."""
    check(value > 0)
    n = value.numerator*10**6
    d = value.denominator
    rounded = n//d if lower else (n+d-1)//d
    sign = ">=" if lower else "<="
    print(f"{name} {sign} {rounded//10**6}.{rounded%10**6:06d}")


def main():
    lo, hi = Q(2, 3)*Q(".95")**2, Q(2, 3)*Q("1.05")**2
    cut = Q(".14")
    radius2 = Q(1, 3)
    check(lo == Q(361, 600) and hi == Q(147, 200))
    check(lo > radius2 and 12*Q(2, 3) == 8)

    # Concavity at all lateral shifts for y >= .14.
    rho = Q(3, 8)
    check(radius2 < rho**2*4*lo)
    check(13/(cut*(4*lo)**3) < Q("6.7"))
    for v in (1, 6):
        check(Q("6.7")/v**3 - Q(8, v) + 1 <= -Q(".3"))
    check(Q("6.7") < 8 and 5 < Q(9, 4)**2)
    denom = 6-2*Q(9, 4)*rho
    check(denom > 0)
    tail = (1+rho)**8/denom**3
    check(tail < Q(".16"))
    check(Q(".3")-Q("1.3")*Q(".16") == Q(".092"))
    report("Outer weight fraction", tail, lower=False)

    # pi < 22/7 and sqrt(3) > 1.732.
    area_factor = Q("1.21")
    check(Q("1.732")**2 < 3)
    check(2*Q(22, 7)/(3*Q("1.732")) < area_factor)

    # Uniform second derivative loss for all j >= 2 and y <= .14.
    check(7*cut + (14*lo)**-3 < 1)
    zeta = sum(Q(1, j**4) for j in range(2, 5)) + Q(1, 3*4**3)
    distant = 8*area_factor*(lo-radius2/4)**-3*zeta
    check(distant < 6)
    report("Distant loss", distant, lower=False)

    # Closest three sites of the adjacent shifted plane.
    c = radius2
    check(7*lo > c)
    check(-91*lo + 21*c + cut*(hi+c)**3*28*hi < 0)
    nearest = 24*((13*hi-c)/(hi+c)**8 - cut*(7*hi-c)/(hi+c)**5)
    check(nearest > Q("118.8"))
    report("Nearest contribution", nearest, lower=True)

    # All other sites in the adjacent plane.
    cost = (14*lo)**-3 + cut*(8*hi/(hi+4*c)-1)
    check(8*hi > hi+4*c and cost < Q(".26"))
    others = 8*Q(".26")*area_factor*lo**-3
    check(others < 12)
    report("Other adjacent loss", others, lower=False)
    check(nearest-others > 106 and nearest-others-distant > 100)
    report("Curvature margin", nearest-others-distant, lower=True)
    print("PASS")


if __name__ == "__main__":
    main()
