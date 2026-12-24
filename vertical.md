# Vertical curvature at a hollow site

For unit vectors $e_1,e_2$ making an angle of $60^\circ$, write
$\Lambda_a=a(\mathbb Z e_1+\mathbb Z e_2)$ and $w=\pm a(e_1+e_2)/3$.
For $0.96\le a\le0.99$ and $0.76\le h\le0.83$, the interaction with
one adjacent layer, per atom of the other layer, satisfies

$$
 \frac{d^2}{dh^2}\sum_{v\in\Lambda_a}
 V\left(\sqrt{|v-w|^2+h^2}\right)>115,
 \qquad V(r)=r^{-12}-2r^{-6}.
 \tag{V1}
$$

The derivative is in the physical height at fixed $a,w$. The terms and
their first two derivatives are uniformly summable by comparison with
$(1+|v|)^{-6}$. Inversion gives equal sums for both choices of sign.
For the plus choice and $v=a(ie_1+je_2)$ set
$m=3|v-w|^2/a^2=1+3(i^2+ij+j^2-i-j)$.
The pairs (shell, multiplicity) below $19$ are
$(1,3),(4,3),(7,6),(13,6),(16,3)$. Indeed $m$ is positive and
$1$ modulo $3$, so $m<19$ implies $m\le16$. Completing the square gives
$m\ge9(i-1/3)^2/4$ and likewise for $j$, leaving only $-2\le i,j\le3$
to enumerate.

Put $u=ma^2/3$, $t=h^2$ and $x=u+t$. The summand after differentiation is

$$
 F(x,t)=12(x^{-4}-x^{-7})+t(168x^{-8}-96x^{-5}).
$$

On the first shell $x<1.02$, $t>0.57$. The two derivatives of
$F(u+t,t)$ with respect to $u,t$, multiplied by $x^9$, are respectively

$$
 84x-48x^4+t(480x^3-1344),\qquad
 252x-144x^4+t(480x^3-1344).
$$

Both are below $252(1.02)+0.57(480(1.02)^3-1344)<0$.
Thus each first-shell term is at least
$F(1.0156,0.6889)>41.5$ by direct rational substitution.

For all remaining shells use $t<0.69$ and discard the positive term
$168t x^{-8}$. This gives
$F(x,t)>12x^{-5}(x-x^{-2}-5.52)$.
The bracket is increasing. Hence for $x\ge y$ a lower bound is
$12 y^{-5}\min(0,y-y^{-2}-5.52)$.
The table uses $x\ge m(0.96)^2/3+(0.76)^2$.

| $m$ | $y$ | Lower bound for $F$ |
|---|---:|---:|
| $4$ | $1.8$ | $-2.6$ |
| $7$ | $2.7$ | $-0.25$ |
| $13,16$ | $4.5$ | $-0.01$ |
| $\ge19$ | $6$ | $0$ |

In total the bound is $3(41.5)-3(2.6)-6(0.25)-9(0.01)=115.11$.
All decimals are exact. [vertical.py](vertical.py) checks the finite
enumeration and inequalities with rational arithmetic.
