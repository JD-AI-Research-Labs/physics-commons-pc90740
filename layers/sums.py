# SPDX-License-Identifier: Apache-2.0
"""Fixed-point enclosures for the zero-temperature stacking comparison.

All constants are integers or rational numbers. See sums.md for the bounds
on analytic truncation and the quadrature rule. Python 3.11, no packages.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt

S = 10**55


class I:
    """Closed intervals with denominator S."""
    __slots__ = ("l", "h")

    def __init__(self, x, y=None):
        if y is not None:
            self.l, self.h = x, y
        else:
            x = Q(x)
            self.l, self.h = x*S//1, -(-x*S//1)
        assert self.l <= self.h

    def __add__(self, other):
        y = interval(other)
        return I(self.l+y.l, self.h+y.h)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.l*other, self.h*other
            return I(min(a, b), max(a, b))
        y = interval(other)
        prod = (self.l*y.l, self.l*y.h, self.h*y.l, self.h*y.h)
        return I(min(prod)//S, -(-max(prod)//S))

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I(self.l//other, -(-self.h//other))
        y = interval(other)
        assert y.l > 0
        return self*I(S*S//y.h, -(-S*S//y.l))

    def __rtruediv__(self, other):
        return interval(other)/self

    def __pow__(self, n):
        if n < 0:
            return 1/(self**(-n))
        x = self
        out = I(1)
        while n:
            if n % 2:
                out = out*x
            n //= 2
            if n:
                x = x*x
        return out

    def __lt__(self, other):
        return self.h < interval(other).l

    def __gt__(self, other):
        return self.l > interval(other).h

    __radd__ = __add__
    __rmul__ = __mul__

    def bounds(self, digits):
        def show(t):
            a, b = divmod(abs(t), 10**digits)
            return ("-" if t < 0 else "")+str(a)+"."+str(b).zfill(digits)
        return show(self.l*10**digits//S), show(-(-self.h*10**digits//S))


def interval(x):
    return x if isinstance(x, I) else I(x)


def sqrt(x):
    x = interval(x)
    return I(isqrt(x.l*S), isqrt(x.h*S)+1)


def arctan_recip(n):
    v = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(52))
    return I(v)+I(0, 1)


pi = 16*arctan_recip(5)-4*arctan_recip(239)
root3 = sqrt(3)
delta = sqrt(Q(2, 3))
area = root3/2


def exp_negative(x):
    assert x.l >= 0
    if x.l >= 128*S:
        return I(0, 1)
    assert x.h <= 256*S
    z = x/256
    # Alternating exponential series through degree 50, then eight squarings.
    t = I(1)
    for k in range(50, 0, -1):
        t = 1-z*t/k
    return (t+I(-1, 0))**256


@lru_cache(None)
def cosh_grid(k):
    # cosh(k/16)
    z = exp_negative(I(k)/16)
    return (z+1/z)/2


@lru_cache(None)
def zeta(s):
    # Euler transform of the alternating series. Keep 100 terms.
    v = sum(Q(sum((-1)**m*comb(j, m)*Q(1, (m+1)**s)
                  for m in range(j+1)), 2**(j+1)) for j in range(100))
    return (I(v)+I(0, 1+S//2**100))*2**(s-1)/(2**(s-1)-1)


def pad(q):
    v = I(q)
    return I(-v.h, v.h)


def planar(n):
    value = zeta(2*n)+pi*comb(2*n-2, n-1)/4**(n-1)*area**(1-2*n)*zeta(2*n-1)
    for j in range(1, 21):
        h = area*j
        for k in range(1, 20//j+1):
            x = 2*pi*k*h
            poly = sum((2*x)**(-l)*factorial(n-1+l)
                       / (factorial(l)*factorial(n-1-l)) for l in range(n))
            value += (2*(-1)**(j*k)*pi**n/factorial(n-1)*k**(n-1)
                      * h**(-n)*exp_negative(x)*poly)
    return value+pad('1e-26')


@lru_cache(None)
def bessel_grid(xl, xh):
    x = I(xl, xh)
    assert x > 5
    values = [exp_negative(x*cosh_grid(i)) for i in range(65)]
    return {m: (values[0]/2+sum(values[i]*cosh_grid(i*m)
                                for i in range(1, 65)))/16 + pad('1e-39')
            for m in (2, 3, 5, 6)}


@lru_cache(None)
def waves(rmax):
    return Counter((u*u-u*v+v*v, (u+v) % 3 == 0)
                   for u in range(-rmax, rmax+1)
                   for v in range(-rmax, rmax+1)
                   if 0 < max(abs(u), abs(v), abs(u-v)) <= rmax)


@lru_cache(None)
def modes(n, j, t, rmax):
    """Nonconstant Fourier contributions at zero and at a hollow."""
    z = j*delta*t
    front = 2*pi/area/factorial(n-1)
    u, v = I(0), I(0)
    for (m, trivial), size in waves(rmax).items():
        k = 4*pi*sqrt(m)/root3
        x = k*z
        b = bessel_grid(x.l, x.h)[n-1]
        term = size*front*(k/(2*z))**(n-1)*b
        u += term
        v += term if trivial else -term/2
    return u, v


@lru_cache(None)
def shape(n, period, t=Q(1)):
    # Value and derivative in t at fixed x.
    zero = pi/area/(n-1)*(delta*t)**(2-2*n)*zeta(2*n-2)
    s = planar(n)+zero
    derivative = (2-2*n)*zero/t
    for j in range(1, 21):
        pos = int(j % period != 0)
        s += modes(n, j, t, 20//j)[pos]
        derivative -= 2*n*(j*delta)**2*t*modes(n+1, j, t, 20//j)[pos]
    power = 2*n//3
    return (s*t**power+pad('1e-24'),
            (derivative+s*power/t)*t**power+pad('1e-24'))


def difference(n, j, t):
    z0, z1 = modes(n, j, t, 11//j)
    return z0-z1+pad('1e-14')


def stacking():
    # Differences between a like registry and an unlike one, before subtracting.
    bounds = {}
    for j in (2, 3):
        data = [(difference(6, j, Q(t, 200)), 2*difference(3, j, Q(t, 200)))
                for t in range(190, 211)]
        for (a0, b0), (a1, b1) in zip(data, data[1:]):
            if j == 2:
                assert a1-Q(14, 100)*b0 > I('0.000010')
            else:
                assert b1-a0/Q(14, 100) > I('0.00000020')
        bounds[j] = data[0]
    bounds[4] = (difference(6, 4, Q(19, 20)), 2*difference(3, 4, Q(19, 20)))
    u, v = bounds[3]
    assert 2*(u+Q(14, 100)*v)*100/99 < I('0.000002')
    u, v = bounds[4]
    assert 4*(u/Q(14, 100)+v)*100/99 < I('0.00000003')
    p6 = planar(6)
    p3 = 2*planar(3)
    assert I('3.0049069639830') < p6 < I('3.0049069639831')
    assert I('6.3758815528298') < p3 < I('6.3758815528299')
    a = modes(6, 2, Q(19, 20), 5)[0]+pad('1e-14')
    b = 2*(modes(3, 2, Q(19, 20), 5)[0]+pad('1e-14'))
    z = Q(100, 99)**6
    assert (z*z*a+z*b)*100/99 < I('0.002')
    print("Stacking margins and tails passed.")


def enthalpy_bounds(period, X, T, pressure):
    # The decimal trial coordinates need not be the actual minimizers.
    x, p = I(X), I(pressure)
    t = Q(T)
    a, da = shape(6, period, t)
    b, db = [2*v for v in shape(3, period, t)]
    e = a*x**4-b*x**2+p/x
    dx = 4*a*x**3-2*b*x-p/x**2
    dt = da*x**4-db*x**2
    assert I("-1e-10") < dx < I("1e-10")
    assert I("-1e-10") < dt < I("1e-10")
    return I((e-I("5e-22")).l, e.h)


def transition():
    ah, ap = shape(6, 2)
    bh, bp = [2*v for v in shape(3, 2)]
    af, _ = shape(6, 3)
    bf = 2*shape(3, 3)[0]
    for v in (ah, af):
        assert I("6.06") < v < I("6.07")
    for v in (bh, bf):
        assert I("14.45") < v < I("14.46")
    assert I("-0.003") < ap < I("-0.0029")
    assert I("-0.013") < bp < I("-0.011")
    assert I("0.000206") < ah-af < I("0.000207")
    assert I("0.000976") < bh-bf < I("0.000977")
    e = Q(1, 10**11)
    assert 1/((Q(10**17, 46023935505245021)-e)*(Q("1.00000508845308431")-e)) < Q("0.4602371")
    assert Q("0.4602374") < 1/(Q(10**17, 46023750630900243)+e)
    for p in ("878.49691238522", "878.49691238523"):
        h = enthalpy_bounds(2, Q(10**17, 46023935505245021),
                            "1.00000508845308431", p)
        f = enthalpy_bounds(3, Q(10**17, 46023750630900243), "1", p)
        print("P", p, "HCP minus FCC lies in", (h-f).bounds(22))
        if p.endswith("2"):
            assert h < f
        else:
            assert f < h



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for period in (2, 3):
        for n in (6, 3):
            s, d = shape(n, period)
            if n == 3:
                s, d = 2*s, 2*d
            print(period, n, s.bounds(15), d.bounds(15))

    transition()
    stacking()
