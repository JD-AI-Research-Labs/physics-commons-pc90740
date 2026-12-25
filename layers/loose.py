# SPDX-License-Identifier: Apache-2.0
"""Rational lower bound for large lateral spacings in a triangular stack."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

H0, H1 = Q(361,600), Q(147,200)
R, Z = Q(3,5), Q(61,100)
Zmax = Q(100,99)**6
goal = Q('-8.58')
shells = Counter()
for i in range(-11,12):
    for j in range(-11,12):
        n = 1+3*(i*i+i*j+j*j-i-j)
        if 4 <= n < 225:
            shells[n] += 1
assert min(shells)==4 and all(k%3==0 for k in shells.values())
assert H1*3 < Q(9,4) and Q(28,25)+Q(20,9)>3
assert (H1+(1+R**2)/3)**3 < Q(14,5)*Z
tail = 2*27*Q(15,14)**6*Q(2,3)/14**4

def floor_sqrt(a):
    return Q(isqrt(a*10**16//1),10**8)

def down(x):
    return Q(x*10**10//1,10**10)

@lru_cache(None)
def coefficients(H,h,r):
    # H <= squared gap <= h, radius at most r
    A = Q('3.0049069')+Q('.0007215')/h**5
    B = Q('6.3758816')+Q('.2986357')/H**2+tail
    for n,count in shells.items():
        A += down(count/(h+Q(n,3))**6)
        D = H+(n+r*r)/3
        c = (floor_sqrt(n)+Q(1,10**8))*r/3
        assert D-2*c > 0
        triple = (D-2*c)**(-3)+2*(D+c)**(-3)
        B -= down(-Q(2*count,3)*triple)
    return A,B

def clipped_min(A,B,l,u,ranges):
    # Entries (weight,lo,hi) bound the cubed squared distance.
    assert all(isinstance(v,(Q,int)) and v>=0 for row in ranges for v in row)
    breaks = sorted({l,u}|{v for _,x,y in ranges for v in (x,y) if l<v<u})
    def segment(p,q):
        a,b,d = A,B,Q('-3.002')
        for w,x,y in ranges:
            if x>=q:
                v=x
            elif y<=p:
                v=y
            else:
                continue
            a+=w/v**2
            b+=2*w/v
            d+=w
        z=min(q,max(p,b/(2*a)))
        return a*z*z-b*z+d
    return min(segment(p,q) for p,q in zip(breaks,breaks[1:]))

def lower(H,h,l,r):
    A,B = coefficients(H,h,r)
    if l>=R:
        near=h+(l*l+Q(1,2)-floor_sqrt(3*(l*l-Q(1,4))))/3
        return clipped_min(A,B,0,Zmax,[(1,0,near**3)])
    assert r<=R
    # Repeated factor (1+rho^2-rho)/3, single (1+rho)^2/3.
    d0=max(Q(0),l-Q(1,2),Q(1,2)-r)
    d1=max(abs(l-Q(1,2)),abs(r-Q(1,2)))
    x,y=Q(1,4)+d0*d0/3,Q(1,4)+d1*d1/3
    pairs=[(2,(H+x)**3,(h+y)**3),
           (1,(H+(1+l)**2/3)**3,(h+(1+r)**2/3)**3)]
    return min(clipped_min(A,B,0,Z,[]),
               clipped_min(A,B,Z,Zmax,pairs))

def certify(H,h,l,r,depth=0):
    m=lower(H,h,l,r)
    assert isinstance(m,Q)
    if m>goal:
        return 1,depth,m
    assert depth < 22, (H,h,l,r,float(m))
    if (r-l)>4*(h-H):
        j=(l+r)/2
        a,b=(H,h,l,j),(H,h,j,r)
    else:
        j=(H+h)/2
        a,b=(H,j,l,r),(j,h,l,r)
    k,d,v=certify(*a,depth+1)
    K,D,V=certify(*b,depth+1)
    return k+K,max(d,D),min(v,V)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for l,r in [(Q(0),R),(R,Q(1))]:
        n,d,m=certify(H0,H1,l,r)
        print('rho', l, 'to', r, 'boxes', n, 'depth', d,
              'rounded down to 10 decimals', down(m), '>', goal)
