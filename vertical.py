# SPDX-License-Identifier: Apache-2.0
"""Verify the shell counts and rational bounds of (V1) with Python 3.11."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

shells = Counter()
for i, j in product(range(-2, 4), repeat=2):
    m = 1 + 3*(i*i + i*j + j*j - i - j)
    if m < 19:
        shells[m] += 1
assert shells == {1: 3, 4: 3, 7: 6, 13: 6, 16: 3}

t = Q(".83")**2
x = t + Q(".99")**2 / 3
X = Q("1.02")
assert x == Q("1.0156") < X and t == Q(".6889") < Q(".69")
assert Q(".76")**2 > Q(".57")
assert 252*X + Q(".57")*(480*X**3 - 1344) < 0
assert 12*(x**-4 - x**-7) + t*(168*x**-8 - 96*x**-5) > Q("41.5")

total = shells[1] * Q("41.5")
for group, y, lower in [((4,), "1.8", "-2.6"), ((7,), "2.7", "-.25"),
                        ((13, 16), "4.5", "-.01"), ((19,), "6", "0")]:
    y, lower = Q(y), Q(lower)
    assert min(group)*Q(".96")**2/3 + Q(".76")**2 >= y
    assert 12*y**-5 * min(0, y - y**-2 - 8*Q(".69")) >= lower
    total += lower * sum(shells[m] for m in group)
assert total == Q("115.11") > 115
print("PASS V1, lower bound", total)
