# A uniform penalty for changes of stacking

Use $V(r)=r^{-12}-2r^{-6}$. The planar lattice $P$ has basis $a_1=a(1,0)$ and $a_2=a(1/2,\sqrt3/2)$ and area $A=\sqrt3 a^2/2$ per site. Put $d=(a_1+a_2)/3$. Layer $i$ has planar projection $P+\sigma_i d$ with $\sigma_i$ in $\mathbb Z/3\mathbb Z$ and $\sigma_i\ne\sigma_{i+1}$. Let $h_i$ be the physical distance from layer $i$ to layer $i+1$. We assume
$$
                0.96\le a\le0.99,\qquad 0.76\le h_i\le0.83 .
$$
A defect is a triple $i,i+1,i+2$ with three distinct labels, in any order. Keep **all** the $h_i$ fixed in the comparison to alternating labels $0,1,0,1,\ldots$.

For a finite interval of layers let $E$ be the energy per planar primitive cell, counting each unordered pair once. Equivalently include half the same-layer sum per site of each layer and one full interaction sum per distinct pair of layers. If $N_D$ counts defects wholly in the interval, then
$$
                    E-E_{\rm alt}\ge 10^{-4} N_D.                 \tag{St1}
$$
This compares arbitrary sequences, including variable spacings. In particular for periodic stacks the energy per particle exceeds or equals that of the alternating comparator by at least $10^{-4}$ times the defect density. One can double an odd period for the comparison. The conclusion concerns the specified class of Barlow stacks in this parameter range.

## 1. Reduction to two layer sums

Write
$$
 E_c(z)=\sum_{x\in P} V\big(\sqrt{z^2+|x+c|^2}\big),
 \qquad D(z)=E_d(z)-E_0(z).
$$
Since $3d\in P$ and inversion preserves $P$, all unequal labels give the same sum $E_d$. With $a$ held fixed we prove
$$
 \min_{1.52\le z\le1.66}D(z)
   -\sum_{j\ge3}(j-1)\sup_{z\ge0.76j}|D(z)|>10^{-4}.               \tag{St2}
$$
The adjacent contribution is unchanged. For separation two the difference is exactly $D(h_i+h_{i+1})$ at a defect and zero otherwise. For separation $j\ge3$ the difference vanishes unless at least one of the $j-1$ internal triples is a defect, since without one the labels alternate. Its absolute value is then bounded by the corresponding supremum. A given defect belongs to at most $j-1$ such intervals of separation $j$. This proves (St1) from (St2).

For infinite sequences one can also sum the **differences of the layer-pair sums** over the full line if there are finitely many defects. The same count proves absolute convergence and (St1) for this difference. For densities take finite intervals growing in length and divide by their number of layers. Omitting interactions across either end costs $O(1)$ before division, since $|E_c(z)|\le C(1+z)^{-4}$ for $z\ge0.76$ and $c=0,d$. This bound follows by grouping planar sites by integer distance shells with $O(1+r)$ sites in the shell $[r,r+1)$, by disjoint disks. Hence whenever the averages exist the difference per particle is bounded below by the same constant times the defect density. Zero density need not imply absence of defects.

## 2. Reciprocal lattice estimate

Use the Fourier transform with phase $e^{-ik\cdot x}$. A reciprocal vector with $k\cdot a_1=2\pi m$, $k\cdot a_2=2\pi n$ has length
$$
   K=K_0\sqrt{m^2-mn+n^2},\qquad K_0=\frac{4\pi}{\sqrt3 a}.
$$
For $k\ne0$ write $X=Kz$, $u=K/(2z)$ and define
$$
   B_\nu(X)=\int_0^\infty e^{-X\cosh t}\cosh(\nu t)\,dt .
$$
The transform of $(z^2+|x|^2)^{-s}$ for $s=3,6$ is
$$
 \frac{\pi}{(s-1)!}\int_0^\infty v^{s-2}e^{-vz^2-K^2/(4v)}\,dv
       =\frac{2\pi}{(s-1)!}u^{s-1}B_{s-1}(X).
$$
Use the gamma integral and the planar Gaussian transform, then $v=u e^t$. Periodizing gives these coefficients divided by $A$, by integration over a cell. The sums defining the periodization converge locally uniformly and the Fourier series is absolutely convergent by the bounds below, so the Fourier expansion holds pointwise. Subtraction cancels the zero mode. Pairing opposite phases gives the sum over **all** nonzero vectors
$$
 D(z)=\frac{\pi}{A}\sum_{k\ne0}
       \big(1-\cos(2\pi(m+n)/3)\big)
       \left[2u^2B_2(X)-\frac{u^5}{60}B_5(X)\right].               \tag{St3}
$$

With $B_*(X)=\sqrt{\pi/(2X)}e^{-X}$ we have
$$
 B_*(X)\le B_\nu(X)\le B_*(X)e^{\nu^2/(2X)}
                           \qquad (\nu\ge1/2).
$$
For the lower bound use monotonicity in $\nu$ and evaluate $B_{1/2}$ by $w=\sinh(t/2)$. For the upper bound replace $\cosh t$ in the exponent by $1+t^2/2$ and integrate the resulting Gaussian times $\cosh(\nu t)$.

Group the vectors by $r=\max(|m|,|n|,|m-n|)\ge1$. There are $6r$ in a ring, with
$$
       \tfrac{\sqrt3}{2}r K_0\le K\le r K_0 .
$$
Indeed the symmetries permuting the three numbers $0,m,n$ and subtracting the first from all, together with sign reversal, reduce the sides to $m=r,0\le n\le r$. The quadratic form there is $(n-r/2)^2+3r^2/4$. Each side has $r$ unit steps. The phase weight is at most $3/2$, and on the first ring all six vectors have $K=K_0$ and weight $3/2$.

## 3. Rational bounds

The following estimates are checked by [stacking.py](stacking.py), with finite decimals denoting exact rationals. We have $3.6<\pi/A<4$ and $7.30<K_0<7.57$. For $z\ge0.76j$, $j\ge2$,
$$
 X\ge 5.5j\quad(r=1),\qquad X\ge4.75jr\quad(r\ge2).
$$
Thus $X\ge11$, $B_*\le0.38 e^{-X}$, $B_2\le1.25 B_*$ and $B_5\le4 B_*$. Put $q=0.009$, $w=0.0041$, $c=3/2$. Then $e^{-4.75}<q$ and $e^{-5.5}<w$.

For $1.52\le z\le1.66$ the first ring has $2.19<u<2.5$ and $X<12.6$. Its contribution is bounded below by
$$
 9\cdot3.6\cdot2(2.19)^2
 \left(1-\frac{4(2.5)^3}{120}\right)0.35\cdot0.0000033
 >172\cdot10^{-6},
$$
using $\sqrt{\pi/(2X)}>0.35$ and $e^{-12.6}>0.0000033$. On all higher rings use $u<2.5r$ and discard the positive term. The total possible loss is bounded above by
$$
 36\cdot0.38\cdot\frac{4(2.5)^5}{60}
       \sum_{r\ge2}r^6 q^{2r}
 \le 36\cdot0.38\cdot\frac{4(2.5)^5}{60}
       \frac{64 q^4}{1-c^6q^2}
 <38\cdot10^{-6}.
$$

For $j\ge3$ use $u<1.7r$ and add absolute values. The weighted tail in (St2) is bounded above by
$$
 36\cdot0.38\left(2\cdot1.25(1.7)^2+\frac{4(1.7)^5}{60}\right)
 \left[
   \frac{2w^3}{1-cw}
   +\frac{128q^6}{(1-c^6q^3)(1-cq^2)}
 \right]
 <16\cdot10^{-6}.
$$
Indeed the first ring contributes the series $\sum_{j\ge3}(j-1)w^j$ inside the brackets. Higher rings contribute at most $\sum_{j\ge3,r\ge2}(j-1)r^6 q^{jr}$. The ratio on the first ring is at most $cw$. For the higher rings the ratios for incrementing $j$ and $r$ are at most $cq^2$ and $c^6q^3$, respectively. These estimates give (St2) with room to spare.

Run `python3 -IB -W error stacking.py` to check the arithmetic. The script brackets $\pi$ using $16\arctan(1/5)-4\arctan(1/239)$ and alternating series. Indeed $4\arctan(1/5)$ has tangent $120/119$ in the first quadrant and subtracting $\arctan(1/239)$ gives tangent one. For each positive exponential it sums through degree 60 and bounds the remaining tail by its first term divided by $1-X/62$ for argument $X$. All comparisons use rational arithmetic.
