# SPDX-License-Identifier: Apache-2.0
"""Additional upper-height interval. Runs the base certificate first."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
p = run_path(str(Path(__file__).with_name("certify.py")))
H, h, t = Q(".6889"), Q(".7225"), Q(".3267")
r = Q(3,5)
assert t == p["t1"] and H == p["H1"] and r == p["edge"]
assert Q(3)*t*Q(2,3)*Q(".95")**2 >= Q(".76")**2
assert Q(3)*t*Q(2,3)*Q("1.05")**2 <= h

# The angular reserve now needs 3 + .8.
assert (h+2*t)**3 < Q(14,5)
D = h+t*(1+r*r)
assert 120*t*t*D**(-6)*(Q(14,5)*D**(-3)-1) > Q("3.8")
X = H+7*t
s, m = t/X, p["root"](7)
v = s*m*r/(1+s*r*r)
B = p["B"]
O = (B(v)-B(-v))/(2*v)
assert 4*X**(-4)*s*7*Q(".54")*s*m*O < Q(".8")

sigma = (Q(".308"),Q(".362"))
assert sigma[0] <= t/(h+t) <= t/(H+t) <= sigma[1]
assert p["H0"]+p["t0"] <= H+t
p["first"](h+t,5,10)
p["second"](H,t,h,t,Q("1.8"),Q("4.2"))
for upper, gain, cost in ((r,5,Q("1.8")), (Q(1),10,Q("4.2"))):
    a,b = p["loss"](H,t,t,upper)
    assert a+b < (Q("1.53") if upper == r else Q("3.69"))
    assert gain-cost-a-b > Q("1.65")
    print("Upper interval, rho bound", upper, "mixed score > 1.65")

# Pure repulsion.
assert h/t < Q(9,4)
f = 3*(h+t)**7
p["check"](p["F"]-f*p["W"], (0,Q(1,2)), sigma)
p["check"](p["Fe"]-f*p["We"], (Q(1,4),1), sigma)
print("Upper interval, pure repulsion >= 3")
