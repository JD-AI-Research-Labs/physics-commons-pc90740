# Curvature between two neighboring triangular layers

Let $e_1=(1,0)$, $e_2=(1/2,\sqrt3/2)$ and $L=\mathbb Z e_1+\mathbb Z e_2$. With $c=\pm(e_1+e_2)/3$, define the interaction with the adjacent layer, per site and with no half factor, by

$$
 U(u,h)=\sum_{x\in L+c} V\left(\sqrt{|a x+u|^2+h^2}\right),
 \qquad V(r)=r^{-12}-2r^{-6}.
$$

For $0.96\le a\le0.99$, $0.76\le h\le0.83$ and $|u|\le10^{-4}$ in physical units, we prove

$$
 \nabla^2_{(u,h)}U(u,h)\succ24 I_3. \tag{Cu1}
$$

In particular the horizontal Hessian has the same lower bound, and $\nabla_u U(0,h)=0$. This estimate is independent of the stacking choices at all other layers. It keeps $a$ fixed. The arithmetic below uses rational numbers, with all finite inequalities reproducible by running [curvature.py](curvature.py) with Python 3.

## At the hollow site

Reflection reduces to the positive choice of $c$. A displacement vector $z$ with $s=|z|^2$ contributes the Hessian $A(s)I+B(s)zz^{\mathsf T}$ with

$$
 A(s)=12(s^{-4}-s^{-7}),\qquad B(s)=2A'(s)=168s^{-8}-96s^{-5}.
$$

The energy and derivatives through order three converge absolutely and locally uniformly here, by comparison at large $|x|$ with $|x|^{-6}$. At $u=0$, the shell $|x|^2=q$ is invariant under rotation by $120^\circ$ since that rotation changes $c$ by a lattice vector. Thus its first horizontal moment vanishes and its horizontal second moment is isotropic. Put $t=a^2 q$, $H=h^2$, $s=t+H$. Per site of the shell the averaged Hessian is

$$
 A(s)I+B(s)\operatorname{diag}(t/2,t/2,H).
$$

The first shell has $q=1/3$ and three sites. There $B>0$, $H>t/2$ and $-B'/B\ge8/s$ from $B=s^{-8}(168-96s^3)$. The smaller eigenvalue per site $A+B t/2$ decreases in both $t$ and $H$. Its derivatives are $B+tB'/2$ and $(B+tB')/2$ respectively, both negative since $8t>2s$. Split the parameter rectangle as follows.

* In region I, $a\le0.97$ or $h\le0.825$. The first shell contributes more than $33 I$ by evaluating the two upper corners $(0.97,0.83)$ and $(0.99,0.825)$.
* In region II, $a\ge0.97$ and $h\ge0.825$. The corner $(0.99,0.83)$ gives more than $30.73 I$.

For all other shells $s\ge1.8064$ and $B<0$. With $r\ge\max(t/2,H)/s$ the lower bound per site is

$$
 A+rsB=-(96r-12)s^{-4}+(168r-12)s^{-7}.
$$

For $q<9$, write $q=k+1/3$, where $k=i^2+ij+j^2+i+j$ in the shifted lattice coordinates. The complete list of remaining $k$ is $1,2,4,5,6,8$, with multiplicities $3,6,6,3,6,3$. Indeed each of $|i+1/3|,|j+1/3|$ is less than $\sqrt{12}$ since the squared norm dominates three quarters of either squared coordinate. Use the following bounds.

| Region | Lower endpoints for $a,h$ | $r$ at $k=1$ | $r$ at $k=2$ | Other $r$ | Lower bound for these six shells combined |
|---|---|---:|---:|---:|---:|
| I | $0.96,0.76$ | 0.36 | 0.4 | 0.5 | $-7.36$ |
| II | $0.97,0.825$ | 0.355 | 0.386 | 0.5 | $-5.97$ |

To check $r$, maximize $H/s$ and $t/(2s)$ at opposite corners, using $0.99,0.83$ for the upper endpoints in both rows. For each shell the lower bound increases with $s$ because $4(96r-12)s^3\ge7(168r-12)$. Thus each sum uses only the listed lower endpoints.

For $q\ge9$ one can take $r=1/2$ and drop the positive term. Disks of radius $1/2$ about the unscaled points have disjoint interiors. The disk average of $|y|^{-8}$ dominates its value at the center by subharmonicity away from zero. Consequently

$$
 \sum_{q\ge9}s^{-4}
 \le 0.96^{-8}\frac4\pi\int_{|y|\ge5/2}|y|^{-8}\,dy
 =0.96^{-8}\frac43(2/5)^6<0.008,
$$

where sums count all sites with multiplicity. The tail loss is below $36\cdot0.008$. Adding the finite-shell sums of $s^{-4}$ also gives $\sum_{q>1/3}s^{-4}<0.42$.

## Horizontal perturbations

On the first shell the squared distances change by less than $\varepsilon=0.00012$, since $\sqrt t<0.58$. Throughout the enlarged interval $[0.884,1.016]$ we have $3100\varepsilon<B<280$ and $|B'|<3100$ by substitution at the endpoints, as $B$ decreases and $B'$ is negative and increasing. Hence $A$ loses at most $140\varepsilon$ and $B$ at most $3100\varepsilon$. The average outer product of the perturbed displacement vectors is the original diagonal matrix plus the positive horizontal term $uu^{\mathsf T}$ and the off-diagonal blocks $hu,hu^{\mathsf T}$. These blocks together have operator norm $h|u|$. Using $B-3100\varepsilon>0$, the first-shell lower bound loses at most

$$
 3(140\varepsilon+3100\varepsilon\cdot0.164+280\cdot0.83\cdot10^{-4})<0.31,
$$

since $t/2<0.164$.

On every other shell the initial length is above $1.34$. At any intermediate vector $z'$ put $s'=|z'|^2$. The Hessian derivative in an arbitrary unit direction has operator norm bounded by

$$
 3|B(s')||z'|+2|B'(s')||z'|^3\le1248|z'|^{-9}
$$

by differentiation, using $|B(s')|\le96(s')^{-5}$ and $|B'(s')|\le480(s')^{-6}$ from the displayed powers. Since $|z'|\ge(1-10^{-4})\sqrt s$ and $s>1$, the total loss there is below $1248\cdot10^{-4}(1-10^{-4})^{-9}\cdot0.42<0.06$. Combining both regions gives

$$
 \min(33-7.36,\ 30.73-5.97)-36\cdot0.008-0.31-0.06>24,
$$

as asserted.
