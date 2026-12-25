# A global horizontal bound for two adjacent triangular layers

Use $V(r)=r^{-12}-2r^{-6}$ and the unhalved adjacent-layer sum $U(s,h)$ in [the earlier proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90740/blob/5753817141d2a76174b5a4467df20e0916644948/proof.md). For $0.96\le a\le0.99,\ 0.76\le h\le0.83$, let $d$ be the distance from $s$ to the nearest hollow $\pm w$ modulo the triangular lattice. We show for every horizontal shift that
$$
 U(s,h)-U(w,h)\ \ge\ 2.65\, d^2.
$$
All bounds use physical distances. Run **python3.11 -IB -W error certify.py** in this directory for the finite polynomial and rational inequalities. The proof uses four parameter rectangles and no spatial mesh.

## Geometry and angular comparison

By translation and inversion put $s$ in the triangle with vertices $0,ae_1,ae_2$. Its center $w$ is a nearest hollow throughout the triangle. Indeed, the difference of squared distances to any other hollow and to $w$ is affine and nonnegative at the vertices. Put
$$
 t=a^2/3,\quad H=h^2,\quad d=\sqrt t\,\rho,\quad 0<\rho\le1,\qquad T=\cos(3\theta)
$$
where $\theta$ is the angle from the radius to the vertex $0$ to the displacement $s-w$. At $\rho=0$ equality is immediate. The three barycentric coordinates are $(1+2\rho\cos(\theta+2\pi j/3))/3$. Their product gives
$$
 T\ge T_0=\max(-1,(3\rho^2-1)/(2\rho^3)).
$$
The minimum is attainable in the triangle, first on the ray to a side midpoint and then along the side itself.

The horizontal squared radii of lattice sites about $w$ are $nt$ with
$n=3(i^2+ij+j^2-i-j)+1$. Use triples under rotation through $120^\circ$. Put $X=H+nt$, $\sigma=t/X$. Each triple at angular offset $\phi$ gives squared spatial distances
$$
 Y_j=D-2B\cos(\theta-\phi+2\pi j/3),\quad
 D=X+t\rho^2,\quad B=t\sqrt n\,\rho,\quad L=\cos(3\theta-3\phi).
$$
They are the roots of $(Y-D)^3-3B^2(Y-D)+2B^3 L=0$. Write $v_j=1/Y_j$ and $h_k(v)$ for the sum of all monomials of degree $k$ in three variables, each with coefficient one. Implicit differentiation gives
$$
 \frac{d}{dL}\sum_j v_j^k
     =2kB^3\Big(\prod_j v_j\Big)h_k(v).
$$
In fact the second divided difference of $Y^{-k-1}$ is $(\prod v_j)h_k(v)$, by expanding $\prod (Y_j-z)^{-1}$ in $z$ using partial fractions. Repeated roots follow by continuity. In particular every positive integer power sum is increasing and convex in $L$. The product of reciprocals increases, and the generating function of $h_k$ is $\exp(\sum_{j\ge1} z^j\sum_i v_i^j/j)$, so each $h_k$ increases too.

Let the score of each shell be its change in energy divided by $t\rho^2$. The angular derivative of a triple's energy is $12 B^3(\prod v_j)(h_6-h_3)$.

* On shell $n=1$, $L=T$. Uniform barycentric coordinates $Z$ on the two-simplex give $\mathbb E(v\cdot Z)^k=h_k/\binom{k+2}2$ by integrating monomials. Thus $h_3\ge 10/D^3$, $h_6/h_3\ge 2.8/D^3$, and $\prod v_j\ge D^{-3}$. Since $D^3\le(0.6889+2\cdot0.3267)^3<2.8$, the first score increases with $T$. For $\rho\le0.6$ its derivative is at least $120t^2\rho D^{-6}(2.8D^{-3}-1)>4\rho$.
* On shell $n=4$ and $\rho\le0.6$, the decreasingly sorted reciprocals are bounded coordinatewise by $(0.85,0.65,0.56)$. The sorted cosines are at most $(1,1/2,-1/2)$. At these upper reciprocal bounds $h_6<h_3$. The ratio $h_6/h_3$ increases in each coordinate. To see this, the sequence $h_k$ is log-concave in $k$. Starting with one variable, adjoining a variable $v$ changes coefficients $a_k$ to $b_k=a_k+v b_{k-1}$. Then $a_{k+1}b_{k-1}\le a_k b_k$ by expanding $b$ and using log-concavity term by term, giving the induction. Now $\partial_v h_k=\sum_{i=1}^k v^{i-1}h_{k-i}$ shows each ratio $h_k/h_{k-1}$ increases in $v$, again by log-concavity. Hence the second score is bounded below by its value at $L=1$.

## The first two shells

For a triple put $S_k=\sum_j (Y_j/X)^{-k}-3$. Its score is
$$
 \frac{S_6-2X^3 S_3}{X^7\sigma\rho^2}.
$$
For any $n\ge4$ we may instead use the lower bound $-2A$ if $A\ge0$ bounds $S_3/(X^4\sigma\rho^2)$ above. Indeed expanding the square in the potential gives the tangent bound with coefficient $-2(1-X^{-3})$.

The table gives lower bounds $c+\rho(1+T),-d_2$ for the first two scores at $\rho\le0.6$, and $e,-f$ for $\rho\ge0.6$.

| $H$ | $t$ | $c$ | $d_2$ | $e$ | $f$ |
|---|---|---:|---:|---:|---:|
| .5776 to .65 | .3072 to .3267 | 8 | 2.5 | 18 | 7.4 |
| .65 to .676 | .3072 to .3267 | 6.8 | 2.1 | 13.5 | 5.6 |
| .676 to .6889 | .3072 to .317 | 6.65 | 1.98 | 13.5 | 5.6 |
| .676 to .6889 | .317 to .3267 | 6.3 | 1.93 | 13.5 | 5.6 |

Here is the complete polynomial test used in [certify.py](certify.py).

1. For the first shell evaluate at $T=-1$ with factors $Y_j/X$ equal to $1+\sigma(\rho^2-\rho)$ twice and $1+\sigma(\rho^2+2\rho)$ once. Test the score against $c$ on $[0,1/2]$. On $[1/2,0.6]$ add $3\rho(1+T_0)$ to the score before testing against $c$. The derivative bound leaves at least $\rho(1+T)$ in both cases. On $[0.6,1]$ use the actual boundary $T=T_0$, with variable $r=\rho^2$. The three factors are $1+\sigma(r+1)$ and $1+\sigma(r-1/2\pm\sqrt{3(r-1/4)})$, by the side geometry. Symmetric reduction eliminates the square root. Test against $e$.
2. In each first-shell test, after clearing denominators the dependence on $X^3$ is concave, since even the adjusted target $c-3\rho(1+T_0)$ is positive. Use endpoints $0.8848$ and $\max H+\max t$ of the enlarged interval for $X$, and $.308\le\sigma\le.362$.
3. For the second shell take $L=1$, with factors $1+\sigma(\rho^2+2\rho)$ twice and $1+\sigma(\rho^2-4\rho)$ once. Test against $-d_2$ on $[0,0.6]$. In $S_6-2X^3 S_3+d_2 X^7\sigma\rho^2$ replace $X^7$ by its lower tangent $(7X_0^4X^3-4X_0^7)/3$ at $X_0=\min H+4\min t$. Check both endpoints of $X^3$. For $\rho\ge0.6$ use the tangent bound for the potential, testing $2 S_3\le f X_0^4\sigma\rho^2$ at $L=1$ by angular monotonicity of the power sum. Throughout use the extrema of $\sigma=t/(H+4t)$ in the row.
4. Clear positive denominators and cancel the $\rho^{-2}$ in the adjustment by multiplication with $\rho^2$. For the radial variable and $\sigma$ separately, map an interval $[a,b]$ by $x=(a+bz)/(1+z)$. Multiply by $(1+z)^{\deg_x}$ and clear numerical denominators. Every resulting coefficient is nonnegative. Limits give the interval endpoints.

## The other triples

For $\rho\le R$ with $R=0.6$ or $1$ put
$$
 v=\frac{\sigma\sqrt n\,\rho}{1+\sigma\rho^2},\qquad
 B(v)=\frac{(1-2v)^{-3}+2(1+v)^{-3}-3}{v^2}.
$$
Here $B(v)$ is a new scalar function. At $L=\pm1$ the power sum $S_3$ equals $(3+v^2 B(\pm v))/(1+\sigma\rho^2)^3-3$. Convexity gives the upper chord between those endpoints. Write $E(v)$ for the even part of $B$ and $v O(v)$ for the odd part. Thus the chord uses $E(v)+L v O(v)$. The power-series coefficients of $B$ are nonnegative, beginning with $36,60$. In particular $E,O$ increase on $[0,1/2)$.

In each parameter row set $X_0=\min H+n\min t$, $s=\max t/(\min H+n\max t)$ and $V=s\sqrt n R/(1+s R^2)$, so $v\le V$. Given an upper bound $A$ for the chord factor, a loss bound per triple is
$$
 2X_0^{-4}(sn A-9)
$$
provided the bracket is nonnegative. This uses $3[(1+\sigma\rho^2)^3-1]\ge9\sigma\rho^2$ and the tangent bound above.

* For $n=7$ the two triples have opposite angular offsets with $\cos(3\phi)=10/(7\sqrt7)\in(.53,.54)$, as follows from the vertex dot product $1-3(i+j)/2$. Their mean $L$ is therefore $\cos(3\phi)T$. Use the bound twice with $A=E(V)+.54 V O(V)$ for $R=1$. For $R=.6$ use instead
$$
 A=\max(36,E(V)-.53\cdot60 V)+.54s\sqrt7\,O(V)\rho(1+T).
$$
Indeed $E(v)\le36+(v/V)^2(E(V)-36)$ and $O(v)\ge60$. Subtract $.53\cdot60 v$ and take the maximum at the endpoints of this convex quadratic. The coefficient of $\rho(1+T)$ in the combined loss is below one and cancels against the reserve in the first shell.
* For $13\le n<100$ take $A=B(V)$ and count all sites with weight $1/3$ per site. The bound $n\ge9(i-1/3)^2/4$ and its counterpart for $j$ justify enumerating indices from $-8$ to $8$. The same enumeration confirms the smaller shells. The code rounds $\sqrt n$ upwards to form $V$, so all bounds remain valid.
* For $n\ge100$ use $V=R/10$, $sn\le1$ and $X_0\ge n\min t$. In units $\sqrt t$ the lattice spacing is $\sqrt3$. Take disks of radius $\sqrt3/2$ and use the subharmonic mean inequality on $|x|^{-8}$. This gives $\sum_{n\ge100} n^{-4}\le(4/9)9^{-6}$ counting sites, by integrating outside radius $9$. The tail loss is at most $\frac23(\min t)^{-4}(B(R/10)-9)(4/9)9^{-6}$.

Combining the table with these rational inequalities gives scores above $2.65$ in every case. The smallest certified lower bound before rounding down exceeds $2.652$. This is a uniform lower bound, with no claim that its numerical constant is optimal.
