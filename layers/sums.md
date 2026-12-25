# Certified layer sums

[The check](sums.py) uses only integer and rational operations. It evaluates both pure branches at unit reduced density and the costs of matching planar registries. We include the discretization and tail estimates here.

## 1. Coefficients and normalizations

Use $\mathcal A=\sqrt3/2$, $\delta=\sqrt{2/3}$ and the triangular lattice $\Lambda_1$ of side one. Put
$$
 L_n(c,z)=\sum_{v\in\Lambda_1} (|v+c|^2+z^2)^{-n},
 \qquad
 R_n=\frac12\sum_{v\in\Lambda_1\setminus\{0\}} |v|^{-2n}.
$$
The plane separation in these coordinates is $\delta t$ with $0.95\le t\le1.05$. Write $w=(e_1+e_2)/3$ for a hollow and $e_1,e_2$ for the unit basis vectors at $60^\circ$. By the [planar Fourier formula](distant.md), the constant term of $L_n$ is $\pi z^{2-2n}/(\mathcal A(n-1))$. For each nonzero reciprocal index $(m,l)$ the coefficient is
$$
 \frac{2\pi}{\mathcal A(n-1)!}
       \left(\frac K{2z}\right)^{n-1}\mathcal K_{n-1}(Kz),\qquad
 K=\frac{4\pi}{\sqrt3}\sqrt{m^2-ml+l^2},\qquad
 \mathcal K_b(X)=\int_0^\infty e^{-X\cosh u}\cosh(bu)\,du.
$$
Add these over all indices with weight one at zero. At $w$ use weight one when $3\mid m+l$ and $-1/2$ otherwise, pairing opposite indices. In particular every term in the **difference** is nonnegative and decreases with $z$. The sum with unit weights bounds the absolute oscillatory part for every shift.

For period $d$ equal to two or three set $c_j=0$ if $d\mid j$ and $c_j=w$ otherwise. Define
$$
 S_n(t)=R_n+\sum_{j\ge1}L_n(c_j,j\delta t),\quad
 A(t)=t^4 S_6(t),\qquad B(t)=2t^2 S_3(t).
$$
These are exactly the functions of [shape.md](shape.md). The summed constant term is
$\pi(\delta t)^{2-2n}\zeta(2n-2)/(\mathcal A(n-1))$.
For the derivative of the oscillatory part of $S_n(t)$ use the same sum with exponent $n+1$ and multiplier $-2n(j\delta)^2 t$ in layer $j$. This follows by termwise differentiation of $L_n$, including its zero mode on both sides. The zero mode itself can be differentiated in its explicit formula.

For completeness, write $h=\mathcal A j$ and $X=2\pi kh$ in the following formula for the half plane sum.
$$
\begin{aligned}
 R_n={}&\zeta(2n)+
 \pi\binom{2n-2}{n-1}4^{1-n}\mathcal A^{1-2n}\zeta(2n-1)\\
 &+\frac{2\pi^n}{(n-1)!}
 \sum_{j,k\ge1} (-1)^{jk} k^{n-1} h^{-n} e^{-X}
 \sum_{l=0}^{n-1}\frac{(n-1+l)!}{l!(n-1-l)!(2X)^l}.
\end{aligned}
$$
Indeed, take the axis and then the rows of positive index. On each row periodize $(u^2+h^2)^{-1}$ and evaluate at $j/2$. Its Fourier coefficients are $\pi e^{-2\pi |k|h}/h$ by the residue at the simple pole, or by integrating the cosine transform. Repeated application of $-(2nh)^{-1}\partial_h$ takes exponent $n$ to $n+1$ and yields the displayed polynomials by induction. The positive and negative frequencies give the factor two. Absolute convergence justifies these operations.

## 2. Analytic errors

**Zeta and the plane.** For integer $s\ge2$ use
$$
 (1-2^{1-s})\zeta(s)=
 \sum_{j\ge0}2^{-j-1}\sum_{l=0}^j(-1)^l\binom jl(l+1)^{-s}.
$$
The inner sum is the integral of $(1-u)^j$ against the probability density $(-\log u)^{s-1}/(s-1)!$ on $(0,1)$. Summing the geometric series gives $1/(1+u)$ in the integral and hence the alternating zeta series. The remainder after 100 terms on the right is between zero and $2^{-100}$. In $R_n$ keep $jk\le20$. For $m=jk\ge21$ the inner polynomial is below two by direct substitution of $X\ge5m$. For $n=3,6$, $2\pi^n\mathcal A^{-n}/(n-1)!<50$. Thus the omitted absolute sum is at most $100\sum_{m\ge21}m^6 e^{-5m}<10^{-26}$, allowing $m$ factor pairs at each $m$.

**Integral.** For $X\ge5$ and $b\in\{2,3,5,6\}$ use the trapezoidal rule at $i/16$, $0\le i\le64$, with half weight at zero and full weight at the far end. The error is below $10^{-39}$. To see this, extend the integrand evenly to the full line. Shift the Fourier integral one unit parallel to the imaginary axis, with sign chosen for decay. Absolute values on the shifted contour are bounded by $e^{-(X/2)\cosh u}\cosh(bu)$ since $\cos 1>1/2$. Vertical segments vanish at infinity. The integral of this majorant over the positive half-line is bounded by
$$
 \sqrt{\pi/X}\exp(-X/2+b^2/X)<100
$$
using $\cosh u\ge1+u^2/2$ and a Gaussian integral. Periodizing the original integrand at spacing $1/16$ and summing its Fourier series at zero therefore gives an error at most $200/(e^{32\pi}-1)$ on the half-line. For $u\ge4$, the original integrand is at most $\exp(-5e^u/2+6u)$, whose logarithm has derivative below $-125$. The omitted grid tail contributes less than $10^{-47}$. Both errors fit within the asserted allowance.

**Reciprocal rings.** Use $r=\max(|m|,|l|,|m-l|)$, with $6r$ indices and $2\pi r\le K\le4\pi r/\sqrt3$. For $1\le t\le1.00001$ keep $jr\le20$. In the tail $Kj\delta t>5jr$ and $\mathcal K_b(X)<e^{-X}$ by the preceding Gaussian argument on the real axis, since $X\ge105$. Also $K/(2j\delta t)<5r/j$. Including the derivative multiplier, both the value and derivative tails in each of $S_n,t^{2n/3}S_n$ for $n=3,6$ are bounded by
$$
 10^8\sum_{m\ge21}m^8 e^{-5m}<10^{-24}.
$$
Indeed the prefactor is below eight, the power at most $(5r/j)^6$ when $5r/j\ge1$ and at most one otherwise. One can use $5^6 r^6$ throughout, allow $13j^2$ for the multipliers and use $r^7j^2\le(jr)^7$ before counting factor pairs.

For the differences at $j=2,3,4$ keep $jr\le11$. In this case $Kj\delta t>4.8jr$ and $K/(2j\delta t)<2.4r$. The Gaussian bound is still $\mathcal K_b(X)<e^{-X}$ in the omitted range. The tail for either a difference or an oscillatory part at a single registry is bounded by
$$
 500\sum_{r>11/j}r^6 e^{-4.8jr}<10^{-14}.
$$
Here $n=3,6$ only. The factor 500 includes $6r$ indices, weight at most $3/2$, the factorial in the denominator and even a multiplier two for $n=3$. The displayed geometric-type tails in this section can all be bounded by twice their first terms.

## 3. Arithmetic

Every interval in [sums.py](sums.py) is closed with endpoints on the grid $10^{-55}\mathbb Z$. The operations round outward by integer division, also when the values are negative. Square roots use integer square root. For $\pi$ use Machin's identity, verified by the tangent addition formula with both angles in the first quadrant. The 52-term alternating arctangent sums for $1/5,1/239$ have positive remainders less than one grid unit. For $e^{-x}$ at $x\ge128$ use $[0,10^{-55}]$. Otherwise divide by 256, evaluate the alternating exponential through degree 50 and square eight times. The reduced argument is checked to be in $[0,1]$, so the one-sided error is less than $1/51!$. Compute hyperbolic cosines from an exponential and its reciprocal. All auxiliary decimal inequalities on exponentials in §2 also follow by this rule or by positive Taylor lower bounds for the reciprocal.

## 4. Enclosures used in the proof

In these tables each printed pair encloses the indicated value. Row H is HCP and row F is FCC. The two derivatives of FCC at one vanish by symmetry.

| Branch | $A(1)$ | $B(1)$ |
|---|---|---|
| H | [6.066146884549458, 6.066146884549459] | [14.454897277841617, 14.454897277841618] |
| F | [6.065940098272289, 6.065940098272290] | [14.453921043744471, 14.453921043744472] |

The corresponding H derivatives satisfy
$$
 -0.002953251711417<A'_H(1)<-0.002953251711416,\quad
 -0.012191278414729<B'_H(1)<-0.012191278414728.
$$
Also $3.0049069639830<R_6<3.0049069639831$ and $6.3758815528298<2R_3<6.3758815528299$.

Define
$$
 a_j(t)=L_6(0,j\delta t)-L_6(w,j\delta t),\quad
 b_j(t)=2[L_3(0,j\delta t)-L_3(w,j\delta t)],\quad
 D_j(t)=y b_j(t)-a_j(t)
$$
where $y=a^6$ for physical lattice side $a$. Thus $D_j$ is the energy of **unlike minus like** registry in units scaled by $a^{12}$. Both $a_j,b_j$ are positive and decreasing. With extrema over $0.95\le t\le1.05$ we obtain
$$
 \begin{array}{lll}
 0\le y\le0.14: & -D_2(t)>10^{-5},&
 \displaystyle\sum_{j\ge3}(j-1)\sup|D_j|<2\cdot10^{-6},\\[2mm]
 y\ge0.14: & D_3(t)>2\cdot10^{-7}y,&
 \displaystyle\sum_{j\ge4}j\sup|D_j|<3\cdot10^{-8}y .
 \end{array}                                                    \tag{C}
$$
Indeed on every interval $[t_0,t_1]$ of mesh $1/200$ the check uses $a_2(t_1)-0.14b_2(t_0)$ and $b_3(t_1)-a_3(t_0)/0.14$. For the tails start with $a_3+0.14b_3$ or $a_4/0.14+b_4$ at $t=0.95$. Increasing $j$ by one multiplies each nonconstant coefficient by at most $\exp[-(4\pi/\sqrt3)\delta\,0.95]<0.004$ directly in the integral. The ratios with the linear weights are thus below $0.006$. The program bounds each weighted tail by $100/99$ times its initial term.

There is also a bound for unrestricted shifts $s_j$ in separated layers. Let $z=a^{-6}\le0.99^{-6}$ and $t_j\in[0.95,1.05]$. In unscaled units the sum
$$
 \sum_{j\ge2}\left[z^2 L_6(s_j,j\delta t_j)-2z L_3(s_j,j\delta t_j)\right]
$$
differs from its sum of constant Fourier modes by less than $0.002$ in absolute value. Bound the first oscillatory terms using unit weights and $t=0.95$ for $j=2$ and then sum the same geometric bound.

The function **transition** uses these enclosures and the curvature bounds of [shape.md](shape.md). It evaluates energies and gradients at rational trial parameters. See [the pressure argument](pressure.md) for the minimization inequalities and their interpretation.
