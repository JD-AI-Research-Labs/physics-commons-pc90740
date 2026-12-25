"""Finite exact arithmetic checks for the hollow-site estimate."""
from fractions import Fraction as Q
from math import comb, isqrt, lcm

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

class P(dict):
    """Sparse polynomials in a radial variable and sigma."""
    def __add__(self, b):
        p = P(self)
        for k, v in poly(b).items():
            p[k] = p.get(k, 0) + v
            if not p[k]:
                del p[k]
        return p

    def __mul__(self, b):
        p = P()
        for (i,j), x in self.items():
            for (k,l), y in poly(b).items():
                key = (i+k, j+l)
                p[key] = p.get(key, 0) + x*y
        return P({k:v for k,v in p.items() if v})

    __radd__ = __add__
    __rmul__ = __mul__
    def __sub__(self, b): return self + (-1)*b
    def __rsub__(self, b): return b + (-1)*self
    def __pow__(self, n):
        p = poly(1)
        for _ in range(n):
            p = p*self
        return p

def poly(b):
    return b if isinstance(b, P) else P({(0,0):b})

def basis(n, a, b):
    # Substitute (a+b*r)/(1+r) and clear the denominator.
    d = lcm(a.denominator, b.denominator)
    u, v = int(d*a), int(d*b)
    return [[d**(n-i)*sum(comb(i,j)*u**(i-j)*v**j*comb(n-i,k-j)
             for j in range(min(i,k)+1)) for k in range(n+1)]
            for i in range(n+1)]

def check(poly, radius, sigma):
    n, m = map(max, zip(*poly))
    R, S = basis(n,*radius), basis(m,*sigma)
    d = lcm(*(x.denominator for x in poly.values()))
    temp = [[0]*(m+1) for _ in range(n+1)]
    for (i,j), x in poly.items():
        for k,y in enumerate(R[i]):
            temp[k][j] += int(d*x)*y
    assert all(sum(a*b for a,b in zip(row,col)) >= 0
               for row in temp for col in zip(*S)), (radius, sigma, n, m)

r = P({(1,0):1})
s = P({(0,1):1})
half = Q(1,2)
edge = Q(3,5)
H0, H1 = Q('.5776'), Q('.6889')
t0, t1 = Q('.3072'), Q('.3267')

def angular_checks():
    D = H1 + t1*(1+edge**2)
    assert (H1+2*t1)**3 < Q(14,5)
    assert 120*t0**2*D**(-6)*(Q(14,5)*D**(-3)-1) > 4
    a,b,c = Q('.85'),Q('.65'),Q('.56')
    assert H0+t0*(2-edge)**2 > 1/a
    assert H0+t0*(4-2*edge+edge**2) > 1/b
    assert H0+4*t0 > 1/c
    def h(k):
        return sum(a**i*b**j*c**(k-i-j)
                   for i in range(k+1) for j in range(k+1-i))
    assert h(6) < h(3)
    assert Q('.53')**2 < Q(100,343) < Q('.54')**2
    from collections import Counter
    counts = Counter()
    for i in range(-8,9):
        for j in range(-8,9):
            n = 3*(i*i+i*j+j*j-i-j)+1
            if n < 13:
                counts[n] += 1
            if n == 7:
                x = 1-Q(3,2)*(i+j)
                assert 4*x**3-3*n*x == 10
    assert counts == {1:3,4:3,7:6}

def fractions(kind):
    if kind == 'edge':
        # Here r = rho^2. The two conjugate factors have sum u and product v.
        u = 2+s*(2*r-1)
        v = (1+s*(r-half))**2 - 3*s**2*(r-Q(1,4))
        w = 1+s*(r+1)
        power = [poly(2),u]
        for j in range(2,7):
            power.append(u*power[-1]-v*power[-2])
        D, z = v*w, s*r
        def B(j): return power[j]*w**j+v**j-3*D**j
    else:
        # Here r = rho. The repeated factor is u.
        k = -1 if kind == 'first' else 2
        u, v = 1+s*(r*r+k*r), 1+s*(r*r-2*k*r)
        D, z = u*v, s*r*r
        def B(j): return 2*v**j+u**j-3*D**j
    return B(6), B(3)*D**3, z*D**6, s*D**6

F, G, W, V = fractions('first')
Fe, Ge, We, _ = fractions('edge')
Fs, Gs, Ws, _ = fractions('second')

def first(Xmax, c, e):
    sigma = (Q('.308'),Q('.362'))
    assert sigma[0] <= t0/(H1+t0) and t1/(H0+t1) <= sigma[1]
    for X in (H0+t0,Xmax):
        p = F-2*X**3*G-c*X**7*W
        check(p,(0,half),sigma)
        assert c > 3*(edge+3*half-half/edge**2)
        q = p+3*X**7*V*(r**3+3*half*r*r-half)
        check(q,(half,edge),sigma)
        check(Fe-2*X**3*Ge-e*X**7*We,(edge**2,1),sigma)

def second(H,t,h,T,c,e):
    X0, X1 = H+4*t, h+4*T
    sigma = (t/(h+4*t), T/(H+4*T))
    for X in (X0,X1):
        # x^7 lies above its tangent in x^3.
        L = Q(1,3)*(7*X0**4*X**3 - 4*X0**7)
        check(Fs-2*X**3*Gs+c*L*Ws,(0,edge),sigma)
    check(e*X0**4*Ws-2*Gs,(edge,1),sigma)

# Lower / upper endpoints of H and t, first gain and second loss in both ranges.
cases = [
    (H0,t0,Q('.65'),t1,8,Q('2.5'),18,Q('7.4')),
    (Q('.65'),t0,Q('.676'),t1,Q('6.8'),Q('2.1'),Q('13.5'),Q('5.6')),
    (Q('.676'),t0,H1,Q('.317'),Q('6.65'),Q('1.98'),Q('13.5'),Q('5.6')),
    (Q('.676'),Q('.317'),H1,t1,Q('6.3'),Q('1.93'),Q('13.5'),Q('5.6')),
]

def B(v):
    return ((1-2*v)**(-3)+2*(1+v)**(-3)-3)/v**2

def root(n):
    return Q(isqrt(n*10**12)+1,10**6)

def loss(H,t,T,rmax):
    n = 7
    X, s = H+n*t, T/(H+n*T)
    v = s*root(n)*rmax/(1+s*rmax*rmax)
    E = (B(v)+B(-v))/2
    O = (B(v)-B(-v))/(2*v)
    if rmax == edge:
        A = max(36,E-Q('.53')*60*v)
        extra = 4*X**(-4)*s*n*Q('.54')*s*root(n)*O
        assert extra < 1
    else:
        A = E+Q('.54')*v*O
    third = 4*X**(-4)*(s*n*A-9)
    tail = 0
    for i in range(-8,9):
        for j in range(-8,9):
            n = 3*(i*i+i*j+j*j-i-j)+1
            if 13 <= n < 100:
                X, s = H+n*t, T/(H+n*T)
                v = s*root(n)*rmax/(1+s*rmax*rmax)
                tail += Q(2,3)*X**(-4)*(s*n*B(v)-9)
    tail += Q(2,3)*t**(-4)*(B(rmax/10)-9)*Q(4,9)*Q(1,9)**6
    return third,tail
angular_checks()
sigma_bounds = (Q('.308'),Q('.362'))
repulsive = Q('4.35')*(H1+t1)**7
check(F-repulsive*W,(0,half),sigma_bounds)
check(Fe-repulsive*We,(half**2,1),sigma_bounds)
assert H1/t0 < Q(9,4) and Q(28,25)+Q(20,9) > 3
print('Pure repulsion, first shell score >= 4.35')
for H,t,h,T,c,d,e,f in cases:
    first(h+T,c,e)
    second(H,t,h,T,d,f)
    for rmax,gain,cost in ((edge,c,d),(Q(1),e,f)):
        a,b = loss(H,t,T,rmax)
        assert gain-cost-a-b > Q('2.652')
        print('H,t lower',float(H),float(t),'rho bound',float(rmax),
              'shell 7 loss, tail loss, net (rounded for display)',
              *(round(float(x),6) for x in (a,b,gain-cost-a-b)))
