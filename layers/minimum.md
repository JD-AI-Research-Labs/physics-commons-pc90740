# Locating the comparison crystal and pricing a change of scale

Use the [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) normalization. Write $a$ for the triangular lattice spacing and $h$ for the **physical** layer separation in an alternating HCP stack. In the box $0.96\le a\le0.99$, $0.76\le h\le0.83$, the function $E_*(a,h)=\mathcal E(a,h/a)$ has a unique minimizer $(a_*,h_*)$. It is stationary in both parameters and satisfies
$$
 \|(a_*^2,h_*^2)-(0.943373,0.628738)\|_2<0.000032,\qquad
 \frac23-\frac1{4000}<(h_*/a_*)^2<\frac23-\frac1{8000}.
$$
Every point in the box satisfies
$$
 E_*(a,h)-E_*(a_*,h_*)\ge 100(a-a_*)^2+50(h-h_*)^2. \tag{M1}
$$
This box estimate and its location check are independent of [Xinyi Bai, #6779](https://github.com/OpenRSI-Foundation/physics-commons/issues/6779). The separate global result in that submission puts the unrestricted HCP minimizer inside our box by its enclosures for $a^2$ and $(h/a)^2$. Invoking that result identifies $E_*(a_*,h_*)$ with $e_{\rm HCP}$. The proof below needs no global crystallization claim. All finite inequalities are checked by [minimum.py](minimum.py) using Python 3.11 and rational arithmetic.

## Coordinates and tails

Let $A=a^2$, $H=h^2$, $P=(A,H)$ and write $E_*(a,h)=J(P)$. For layer $l\in\mathbb Z$, take $k=l\bmod 2\in\{0,1\}$. Relative to one atom in layer zero, index the atoms of layer $l$ by $i,j\in\mathbb Z$. Their planar coordinates in the two triangular basis directions are $a(i+k/3),a(j+k/3)$. Set
$$
 m=3(i^2+ij+j^2+k(i+j))+k,\qquad n=l^2,\qquad d=(m/3,n).
$$
Omit the origin. Squared distances are $t=d\cdot P$, so $J(P)=\frac12\sum v(t)$ with $v(t)=t^{-6}-2t^{-3}$. The factor $1/2$ counts unordered pairs. Use the lower and upper corners
$$
 P_-=(0.9216,0.5776),\qquad P_+=(0.9801,0.6889)
$$
of the squared box. Write $t_-=d\cdot P_-$. Since $\|d\|_2\le t_-/0.5776$, the terms through two derivatives are uniformly summable by comparison with $t_-^{-3}$. The following estimate also gives an explicit truncation error.

At $P_-$ the three-dimensional point set admits disjoint balls of radius $\rho=0.45$. Same-layer separations are at least $0.96$, vertical separations of two layers or more are at least $1.52$, and adjacent layers have squared separations at least $0.9216/3+0.5776$ since their $m$ is positive and congruent to one modulo three. Retain all $t_-\le R^2$ with $R=48$. Within each omitted ball about a point $u$ one has $|x|\le(1+\rho/R)|u|$ and $|x|\ge R-\rho$. Integrating $|x|^{-6}$ over the exterior of radius $R-\rho$ and dividing by the ball volume gives
$$
 \frac12\sum_{t_->R^2}t_-^{-3}
 \le T=\frac{(1+\rho/R)^6}{2\rho^3(R-\rho)^3}.
$$
For omitted points $0<v'(t)\le 6t^{-4}$ and $v''(t)\ge-24t^{-5}$. Hence the omitted gradient has norm at most $6T/0.5776<0.00057$, and the omitted Hessian is bounded below by $-24T/(0.5776)^2$ times the identity, thus by $-0.004 I$.

For the finite set we need only $|i|,|j|,|l|\le2R$. Indeed projection perpendicular to the second triangular basis vector gives a distance at least $0.96(\sqrt3/2)|i+k/3|$, and the same holds with the indices exchanged. The vertical distance is $0.76|l|$ at the lower corner. The retained set consists of 38112 distinct pairs $(m,n)$ with multiplicities.

## Stationarity

Let $P_0=(0.943373,0.628738)$. We use
$$
 v'(t)=6(t^{-4}-t^{-7}),\quad
 v''(t)=42t^{-8}-24t^{-5},\quad
 v'''(t)=24t^{-9}(5t^3-14).
$$
On the nearest shells $(m,n)=(3,0),(1,1)$, $v''$ decreases across the allowed interval. On every other shell it increases, since $t_-^3>14/5$ there. This is checked on the retained shells and automatic beyond them. Thus for the Hessian lower bound put $t_e=d\cdot P_+$ on the two nearest shells and $t_e=t_-$ otherwise. The finite checks give
$$
 \left\|\frac12\sum_{\rm retained}v'(d\cdot P_0)d\right\|_2<0.00016,\qquad
 \frac12\sum_{\rm retained}v''(t_e)dd^\top\succ(23+0.004)I .
$$
With the tail, $\|\nabla J(P_0)\|_2<0.00073$ and $\nabla^2J(P)\succeq 23 I$ on the whole box. A minimizer $P_*$ exists by compactness and is unique by strict convexity. The directional derivative at $P_*$ towards $P_0$ is nonnegative, so
$$
 23\|P_0-P_*\|_2^2
 \le(\nabla J(P_0)-\nabla J(P_*))\cdot(P_0-P_*)
 \le 0.00073\|P_0-P_*\|_2 .
$$
This proves the stated enclosure. It lies strictly inside the box. In particular both derivatives vanish, also in physical lengths by the chain rule. Taking the ratios of the extreme coordinates in this enclosure proves the axial bounds.

## Quadratic cost

Taylor's integral formula from $P_*$ to $P$ uses the Hessian averaged with probability density $2(1-s)$ on $0\le s\le1$ and an overall factor $1/2$. For the two nearest shells $v''$ is convex as well as decreasing, since $v^{(4)}(t)=144t^{-10}(21-5t^3)>0$ there. The mean of $s$ is $1/3$. Thus Jensen's inequality bounds the averaged $v''$ below by
$$
 v''\big(d\cdot(2P_*+P)/3\big)\ge v''(d\cdot (0.957,0.650)).
$$
The last inequality follows from the enclosure for $P_*$ and $P\le P_+$ coordinatewise. Keep the previous bound $v''(t_-)$ on all other shells. With that replacement on the nearest shells the finite Hessian sum exceeds $\operatorname{diag}(54,42)+0.004 I$. Subtract the same tail bound. Consequently
$$
 J(P)-J(P_*)\ge27(A-a_*^2)^2+21(H-h_*^2)^2 .
$$
Now $a+a_*>1.93$ and $h+h_*>1.55$, which proves (M1). In particular when comparing with the mean height $\bar h$, the term $50(\bar h-h_*)^2$ combines with the term from (D4), $40\langle(h_i-\bar h)^2\rangle$ to give $40\langle(h_i-h_*)^2\rangle+10(\bar h-h_*)^2$.

**Finite arithmetic.** For a shell of multiplicity $c$ set $e=3d=(m,3n)$. Its gradient and Hessian terms are $c(t^{-4}-t^{-7})e$ and $c(7t^{-8}-4t^{-5})ee^\top/3$. The code encloses the scalar in the gradient term between consecutive multiples of $10^{-24}$ and rounds down the scalar multiplying $ee^\top$ in each Hessian bound. The latter preserves matrix order since $ee^\top$ is positive semidefinite. The two positive-definiteness checks use the leading entry and determinant.
