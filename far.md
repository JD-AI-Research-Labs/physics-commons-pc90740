# Summing errors from layers at least two steps apart

Use the triangular lattice $\Lambda_a$ of the [main proof](proof.md) with $0.96\le a\le0.99$ and $w=a(e_1+e_2)/3$. Let

$$
 U(s,z)=\sum_{v\in\Lambda_a}V(\sqrt{|v+s|^2+z^2}),
 \qquad V(r)=r^{-12}-2r^{-6}.
$$

For $j\ge2$ consider $0.76 j\le z\le0.83 j$, $s_0=0,w,-w$ modulo the lattice and $s=s_0+b$ with $|b|\le j/10000$. There are nonnegative constants $H_j,B_j$, independent of the choices, satisfying

$$
 \nabla^2_{ss}U(s,z)\succeq -H_j I,\quad
 U_{zz}(s_0,z)\ge -B_j,\quad
 \sum_{j\ge2}j^2H_j<19,\quad
 \sum_{j\ge2}j^2B_j<51. \tag{F}
$$

The two estimates are separate. No control of a mixed second derivative is needed.

## Finite bounds

By inversion it suffices to take $s_0=0,w$. For $m,n\in\mathbb Z$ and $t=0,1/3$ respectively, use the smaller lattice spacing to define

$$
 y=0.96((m+t)e_1+(n+t)e_2),\quad R=|y|^2,\quad X=R+(0.76 j)^2.
$$

Before perturbation the horizontal vector is $a y/0.96$. The full distance $d$ after perturbation is at least $0.999\sqrt X>1$, by the reverse triangle inequality. The full Hessian for a single vector $q$ of length $d$ is
$12(d^{-8}-d^{-14})I+(168d^{-16}-96d^{-10})qq^\top$.
For the vertical bound at $b=0$ the negative part of the second derivative is therefore at most $67j^2/X^5$. For a horizontal unit vector the loss is at most

$$
 96 \frac{1.1(0.99/0.96)^2 R+11(j/10000)^2}{0.999^{10} X^5}
 \le \frac{120R+0.001j^2}{X^5},
$$

by the square bound with cross-term parameter $1/10$.

For $2\le j\le12$ sum these respective bounds over $|m|,|n|\le24$. For each derivative and each $j$ take the larger **sum** over the two shifts. The respective totals weighted by $j^2$ are less than 50 vertically and 18 horizontally. [far.py](far.py) evaluates these finite sums by rounding each upper bound upwards to a multiple of $10^{-12}$, using integer arithmetic.

## Omitted terms

In either direction an individual loss is at most $96d^{-8}\le100 X^{-4}$. The disks of radius $\rho=0.48$ about the points $y$ have disjoint interiors. If $\sqrt X\ge D$, every point $u$ in such a disk satisfies

$$
 (|u|^2+(0.76j)^2)^{1/2}\le(1+\rho/D)\sqrt X .
$$

Thus we can majorize the sum of $X^{-4}$ by integrating $(|u|^2+(0.76j)^2)^{-4}$ over the union of disks, multiplying by $(1+\rho/D)^8/(\pi\rho^2)$. The integral outside radius $r$ is $\pi/(3(r^2+(0.76j)^2)^3)$.

Outside the finite square, a perpendicular projection gives $|y|\ge0.96(\sqrt3/2)(25-1/3)>20$, so take $D=20$ and $r=19$. For $j>12$ use the whole plane with $D=0.76(13)$ and $\sum_{j>12}j^{-4}\le1/(3\cdot12^3)$. For either derivative the extra weighted loss is at most

$$
 \frac{100}{3\rho^2}\left[
 \frac{(1+\rho/20)^8}{19^6}\sum_{j=2}^{12}j^2+
 \frac{(1+\rho/(0.76\cdot13))^8}{0.76^6\cdot3\cdot12^3}
 \right]<\tfrac12.
$$

Adding these bounds to the finite sums proves (F). All series and derivatives used here converge absolutely. The same disk comparison with power three gives a uniform $O(j^{-4})$ energy bound per layer pair, also for arbitrary horizontal translates by centering disks on the actual shifted lattice.
