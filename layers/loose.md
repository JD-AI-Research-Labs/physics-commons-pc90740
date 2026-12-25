# Large in-plane spacings at zero pressure

Write $\Lambda_a$ for the triangular lattice of side $a$, $V(r)=r^{-12}-2r^{-6}$, $E_0(a)$ for half the nonzero same-plane sum and $U_a(s,h)$ for the unhalved sum from one other plane at lateral shift $s$ and physical height $h$. For $a\ge.99$ and $.95\le t\le1.05$ put $H=2t^2/3$, $h=a\sqrt H$, $z=a^{-6}$. For arbitrary shifts we obtain
$$
 E_0(a)+U_a(s,h)+\sum_{j\ge2}\inf_{s'}U_a(s',jh)>-8.58. \tag{L}
$$
This compares energies per particle before adding a pressure term.

## Inputs and geometry

Use [the planar and distant-layer bounds](sums.md). Specifically, with $A=\sqrt3/2$ we use
$$
 E_0(a)\ge3.0049069z^2-6.3758816z,
$$
$$
 \sum_{j\ge2}\inf_{s'}U_a(s',jh)
 \ge \frac{\pi}{A}\left[\frac{\zeta(10)-1}{5H^5}z^2-\frac{\zeta(4)-1}{H^2}z\right]-.002
 \ge \frac{.0007215}{H^5}z^2-\frac{.2986357}{H^2}z-.002 .
$$
Here $361/600\le H\le147/200$, $0<z\le(100/99)^6$.

After rescaling lengths by $a$, translation and inversion put $s/a$ in an elementary unit triangle. Take its center as origin and write its radial displacement as $\rho/\sqrt3$ with $0\le\rho\le1$. The lattice radii are $m/\sqrt3$ with $m=\sqrt n$,
$n=1+3(i^2+ij+j^2-i-j)$ for integers $i,j$. Each triple of sites related by rotation through $120^\circ$ contributes
$$
 z^2 P_6-2z P_3,\quad P_k=\sum_{\nu=0}^2 Y_\nu^{-k},\quad
 Y_\nu=D-2B\cos(\theta+2\pi\nu/3),\quad
 D=H+(n+\rho^2)/3,\quad B=m\rho/3.
$$
Here $\theta$ is the angle from a radius of that triple to the displacement.

For $L=\cos(3\theta)$, $v_\nu=1/Y_\nu$ and $h_k$ the complete homogeneous polynomial of degree $k$,
$$
 \partial_L P_k=2kB^3 \left(\prod_\nu v_\nu\right) h_k(v).
$$
Indeed the $Y_\nu$ solve $(Y-D)^3-3B^2(Y-D)+2B^3L=0$. Differentiate implicitly and take the coefficient of $u^k$ in the partial fractions of $\prod_\nu(Y_\nu-u)^{-1}$. Continuity gives the endpoint formulas. Thus $P_k$ increases in $L$, and $h_6/h_3\ge 2.8/D^3$. For the latter, uniform barycentric coordinates $W$ on the two-simplex give $\mathbb E(v\cdot W)^k=h_k(v)/\binom{k+2}2$ by monomial integration. Apply Jensen first to the cube, then to its square, using $\mathbb E(v\cdot W)\ge1/D$.

## Regular triples with $n\ge4$

The upper bound on $P_3$ at $L=1$ is
$$
 (D-2B)^{-3}+2(D+B)^{-3}.
$$
It decreases with $H$ and increases with $\rho$. For the second claim differentiate and use
$$
 \left(\frac{D+B}{D-2B}\right)^4\ge1+\frac{12m\rho}{3H+(m-\rho)^2}
 \ge\frac{m+2\rho}{m-\rho},
$$
since $4m(m-\rho)\ge3H+(m-\rho)^2$ for $m\ge2$.

Also $P_6\ge3(H+n/3)^{-6}$. Indeed at $L=-1$ the factors $Y_\nu/(H+n/3)$ are $1-u,1-u,1+v$ with $u=\rho(m-\rho)/(m^2+3H)$ and $v=\rho(2m+\rho)/(m^2+3H)$. Apply $(1-u)^{-6}\ge1+6u+21u^2$ and $(1+v)^{-6}\ge1-6v/(1+v)$. The resulting excess over 3 is at least
$$
 \frac{6\rho^2}{m^2+3H}
 \left[-3+7\frac{(m-\rho)^2}{m^2+3H}+
              \frac{(2m+\rho)^2}{(m+\rho)^2+3H}\right].
$$
The bracket is bounded below by $-3+28/25+20/9>0$ at $m=2$, $\rho=1$, $3H=9/4$, since both fractions increase with $m$ and decrease with $\rho$ and $H$.

Enumerate $4\le n<225$ using indices from $-11$ to $11$. The bound $n\ge9(i-1/3)^2/4$ and its counterpart in $j$ suffice. For $n\ge225$, use $Y_\nu\ge (14/15)^2 n/3$ and discard repulsion. In units where the radii are $m$, disks of radius $\sqrt3/2$ have disjoint interiors outside radius $14$. The disk mean inequality for the subharmonic function $|x|^{-6}$ gives $\sum_{n\ge225}n^{-3}\le (2/3)14^{-4}$ counting sites. Thus the tail costs at most $2z\cdot27(15/14)^6(2/3)14^{-4}$.

## First triple and exact minimization

Each first-triple site gives $(z/Y^3-1)^2-1$. We always include the three negative units.

* For $\rho\le.6$ and $z\le.61$ discard all three squares. For $\rho\le.6$ and $z\ge.61$, the angular derivative of $z^2P_6-2zP_3$ is nonnegative since $2.8z\ge D^3$ for $n=1$. Evaluate at $L=-1$, even if this angle is unavailable. The values of $Y$ are $H+1/4+(\rho-1/2)^2/3$ twice and $H+(1+\rho)^2/3$ once.
* For $\rho\ge.6$, keep just the square at a nearest vertex. Its $Y$ is at most
$$
 H+\left[\rho^2+1/2-\sqrt{3(\rho^2-1/4)}\right]/3 .
$$
Indeed relative to a vertex radius, symmetry puts the angle in $[0,\pi/3]$. The nearest distance increases with this angle until the circle hits the triangle side. The tangential displacement from the side midpoint there is $\sqrt{(\rho^2-1/4)/3}$. Computing the distance to the closer endpoint gives the formula. This upper bound decreases with $\rho$ up to $1$.

On each closed box in $(H,\rho)$ the preceding estimates bound the expression in (L) below by
$$
 a_2 z^2-b_1 z-3.002 +\sum_\nu \min_{x_\nu\le y\le y_\nu}(z/y-1)^2 ,
$$
where $a_2>0$, $b_1>0$ come from the inputs and regular triples, and $[x_\nu,y_\nu]$ encloses $Y^3$ for each retained square. Use zero as a lower endpoint when only the upper bound is available, with $y>0$. Each minimum vanishes for $z$ in the interval, uses $x_\nu$ below the interval and $y_\nu$ above it. Splitting at those endpoints leaves convex quadratics. Evaluate each at its unconstrained minimum clipped to that segment.

Run **python3.11 -IB -W error loose.py** for the [rational certificate](loose.py). Square roots are rounded outward on a $10^{-8}$ grid. In the regular attractive term an upper bound on $B$ suffices since the expression increases with $B$ at fixed $D$. Regular shell coefficients are rounded outwards at $10^{-10}$. Starting with the two radial ranges above, bisect the radial coordinate if its width exceeds four times the width in $H$, otherwise bisect $H$, until the lower bound exceeds $-8.58$. The 113 and 10 terminal boxes respectively give lower bounds rounded down to $-8.5797667588$ and $-8.5177704897$. There is no discretization of either the angle or the lattice scale.
