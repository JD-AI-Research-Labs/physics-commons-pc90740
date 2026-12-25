# Shape relaxation of the two pure branches

Take $t\in[0.95,1.05]$, with physical layer separation $a\sqrt{2/3}\,t$ and $x=1/(a^3t)>0$. For either alternating HCP or cyclic FCC stacking of triangular planes, write the enthalpy per particle as
$$
 H(x,t;P)=A(t)x^4-B(t)x^2+P/x,\qquad P\ge0.
$$
This uses the [PC-90740 pair potential](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741). The name FCC here also labels the branch with the same cyclic stacking but changed layer separation. At $t=1$ the structure of that branch is cubic.

## Coefficients and symmetry

Use the origin in layer zero. At $x=t=1$ each vector to another atom has squared horizontal and vertical lengths $u,w$. For each layer $j\in\mathbb Z$ set $s=0$ if $j$ is divisible by the period (2 or 3), and $s=1$ otherwise. Up to planar inversion within the sum, the positions in the two unit triangular basis directions are $(i+s/3,l+s/3)$ for $i,l\in\mathbb Z$. Thus
$$
 u=i^2+il+l^2+s(i+l)+s/3,\qquad w=2j^2/3.
$$
Omit the origin. Squared distances at general parameters are $x^{-2/3}t^{-2/3}(u+wt^2)$. With $k=6,3$ set $p_k=2k/3$ and
$$
 F_k(t)=\frac3k\sum t^{p_k}(u+wt^2)^{-k},\qquad A=F_6,\quad B=F_3.
$$
The sum includes positive and negative layers, with the factor $1/2$ for the twelfth power and one for the attractive sixth power. The terms through two derivatives are uniformly $O((u+w)^{-k})$ on the indicated interval, hence summable.

On the FCC branch $A'(1)=B'(1)=0$. Indeed in cubic axes its lattice at $x=t=1$ is $\{v\in\mathbb Z^3:\sum_i v_i\text{ even}\}/\sqrt2$. Two in-plane basis vectors and a step to the next layer are $(1,0,-1),(0,1,-1),(1,1,0)$, all divided by $\sqrt2$. Their unscaled determinant has absolute value two. The last vector projects to one third the sum of the first two in the plane and has normal component $\sqrt{2/3}$. Thus this realizes precisely the cyclic sequence. On every shell the matrix sum of outer products of the lattice vectors is scalar by coordinate sign changes and permutations. Its trace gives $\sum w=\sum(u+w)/3$ on that shell, by projection onto the unit normal $(1,1,1)/\sqrt3$. This cancels the derivative in $F_k$ shell by shell.

## Uniform second derivatives

On both branches
$$
                  76<A''(t)<84,\qquad 31<B''(t)<36.                 \tag{S1}
$$
Here are the details of the finite rational certificate [shape.py](shape.py). Put $D=u+wt^2$ and $z=wt^2/D$. The second derivative of the individual summand, before the factor $3/k$, is
$$
 t^{p_k-2} D^{-k} Q_k(z),\qquad
 Q_k(z)=p_k(p_k-1)-k(4p_k+2)z+4k(k+1)z^2.
$$
This follows by applying $t\,d/dt$ twice and subtracting one application before dividing by $t^2$. Both $D$ and $z$ are nondecreasing. Over each of 20 equal closed subintervals one can bound $Q_k$ between its maximum at an endpoint and its minimum at the vertex clipped to the range of $z$. The other two positive factors use their individual endpoint bounds. For each distinct $(u,w)$ include the multiplicity and $3/k$, taking account of the sign of each polynomial bound, then round the lower and upper values outward to multiples of $10^{-12}$.

Retain $u+w\le R^2$ with $R=8$. It suffices to enumerate $|i|,|l|,|j|\le 2R$, by projecting perpendicularly to either triangular basis vector and by the formula for $w$. There are 232 pairs $(u,w)$ for HCP and 246 for FCC. For the omitted points use disjoint balls of radius $1/2$ at the reference parameters. Indeed an adjacent layer has $u\ge1/3$ and $w=2/3$, a farther layer has $w\ge8/3$, and distinct points of one layer have distance at least one. For each omitted point $v$, every point $y$ in its ball has $R-1/2\le |y|\le(1+1/(2R))|v|$. Integrating $|y|^{-2k}$ over the exterior of radius $R-1/2$ and dividing by the ball volume gives
$$
 \sum_{u+w>R^2}(u+w)^{-k}
 \le \frac{24(1+1/(2R))^{2k}}{(2k-3)(R-1/2)^{2k-3}}.
$$
For the omitted second derivative multiply this by $(3/k)Q_k(1)1.05^{p_k-2}0.95^{-2k}$, since $\max_{[0,1]} |Q_k|=Q_k(1)$. Adding and subtracting this bound verifies (S1) throughout the strip.

## Joint curvature and minimization

We need only the following coarse enclosures from [sums.md](sums.md) at $t=1$ on both branches,
$$
 6.06<A(1)<6.07,\qquad 14.45<B(1)<14.46,
$$
and for HCP
$$
 -0.003<A'(1)<-0.0029,\qquad -0.013<B'(1)<-0.011.
$$
By (S1) and Taylor's formula, on the whole strip
$$
 6<A<6.2,\qquad 14.4<B<14.6,\qquad |A'|<4.21,\qquad |B'|<1.82.  \tag{S2}
$$
In particular $B-2A>2$. Thus $H_x=-2x(B-2Ax^2)-P/x^2<0$ for every $0<x\le1$. This excludes that entire range from minimization. A minimum exists since $H$ grows uniformly at infinity.

Let $x\ge0.95$, $\lambda=x^{-2}$, $L=400/361$ and $f(t,\lambda)=A(t)-\lambda B(t)$. For all $0\le\lambda\le L$,
$$
 f_{tt}>76-36L>36,\qquad
 f_{tt}>40\ \text{if }\lambda\le1.
$$
In particular $H_{tt}=x^4 f_{tt}$. The Schur complement of $H_{tt}$ in the Hessian is
$$
 H_{xx}-\frac{H_{xt}^2}{H_{tt}}
 = x^2\left[12A-2\lambda B-\frac{(4A'-2\lambda B')^2}{f_{tt}}\right]+\frac{2P}{x^3}
 >27x^2+\frac{2P}{x^3}.                                             \tag{S3}
$$
Indeed $72-2L(14.6)-(4(4.21)+2L(1.82))^2/36>27$. This proves strict joint convexity on the full strip $x\ge0.95$ for these two branches separately.

For each $\lambda$, $f$ has a unique interior minimizer $t_\lambda$. The first derivatives of $A,B$ at one are either both zero or both negative, hence $|f_t(1,\lambda)|\le\max(0.003,0.013\lambda)$. By (S1) the endpoint derivatives have opposite signs, and
$$
 |t_\lambda-1|<0.00041,\qquad
 |t_\lambda-1|<0.000325\ \text{if }\lambda\le1.                     \tag{S4}
$$
Here the FCC minimizer is exactly one. For HCP the sign of $t_\lambda-1$ is opposite to the sign of $A'(1)-\lambda B'(1)$, with equality at zero.

Define $g(\lambda)=f(t_\lambda,\lambda)$. The implicit equation for $t_\lambda$ gives
$$
 \frac{dt_\lambda}{d\lambda}=\frac{B'(t_\lambda)}{f_{tt}(t_\lambda,\lambda)},
 \quad g'=-B(t_\lambda),\qquad
 -0.000022<g''=-\frac{B'(t_\lambda)^2}{f_{tt}(t_\lambda,\lambda)}\le0. \tag{S5}
$$
Indeed $|B'(t_\lambda)|<0.013+36(0.00041)<0.028$. Completing the square in the strong convexity inequality at one yields
$$
 0\le f(1,\lambda)-g(\lambda)
 \le\frac{(A'(1)-\lambda B'(1))^2}{2(76-36\lambda)}.
$$
The profile in $x$ is $x^4g(x^{-2})+P/x$. Its second derivative equals (S3) at $t=t_\lambda$. Its unique minimizer $x_P>1$ depends smoothly on $P$ and obeys
$$
 P=4A(t_\lambda)x_P^5-2B(t_\lambda)x_P^3,\qquad\lambda=x_P^{-2}.
$$
If $K$ denotes the second derivative of the profile at $x_P$, then $dx_P/dP=1/(x_P^2 K)>0$. The minimized enthalpy has first derivative $1/x_P$ and second derivative $-1/(x_P^4K)$ with respect to pressure. At $P=0$ these formulas apply from the right.
