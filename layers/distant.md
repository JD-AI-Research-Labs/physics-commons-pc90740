# Distant layers with unrestricted lateral shifts

Use the [PC-90740 normalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741). The planar triangular lattice $\Lambda_a$ has spacing $0.96\le a\le0.99$ and area $A=\sqrt3 a^2/2$ per site. For physical lengths put
$$
 G_m(s,z)=\sum_{x\in\Lambda_a}(|x+s|^2+z^2)^{-m},\qquad
 U=G_6-2G_3 .
$$
For each $j\ge2$ there are nonnegative bounds $H_j,B_j$, independent of the lattice spacing, such that **for every** $s\in\mathbb R^2$ and $z\ge0.76j$,
$$
 \|\nabla_s^2 U(s,z)\|_{\rm op}\le H_j,\quad
 U_{zz}(s,z)\ge-B_j,\qquad
 \sum_{j\ge2}j^2 H_j<1/5,\quad \sum_{j\ge2}j^2 B_j<35. \tag{D1}
$$
The second bound on derivatives is one-sided. There is no restriction on the cumulative lateral drift.

## Fourier coefficients

We use the transform in [the earlier stacking proof, §2](https://github.com/JD-AI-Research-Labs/physics-commons-pc90740/blob/5753817141d2a76174b5a4467df20e0916644948/stacking.md). Write $K=|k|$, $X=Kz$, $u=K/(2z)$ for nonzero reciprocal vectors with phases $e^{ik\cdot s}$. The coefficient of $G_m$ is
$$
 \frac{2\pi}{A(m-1)!}u^{m-1} \mathcal{K}_{m-1}(X),
 \qquad \mathcal{K}_\nu(X)=\int_0^\infty e^{-X\cosh t}\cosh(\nu t)\,dt .
$$
Indeed unfolding one cell and using the gamma integral gives the coefficient as $\pi/[A(m-1)!]$ times $\int_0^\infty v^{m-2}\exp(-vz^2-K^2/(4v))\,dv$. Put $v=u e^t$ for the formula above. The zero mode is $\pi z^{2-2m}/[A(m-1)]$. Thus the nonzero coefficient of $U$ is
$$
 \widehat U_k=\frac{\pi}{A}\left[\frac{u^5}{60}\mathcal{K}_5(X)-2u^2\mathcal{K}_2(X)\right]. \tag{D2}
$$
We count **all** nonzero vectors. There is no phase difference or extra factor of two. Direct sums and their first two derivatives converge locally uniformly for $z>0$. The exponential bounds below justify the absolutely convergent Fourier series and horizontal differentiation.

For indices $(m,n)$ given by $k\cdot a_1=2\pi m$, $k\cdot a_2=2\pi n$ in the standard $60^\circ$ basis $a_1,a_2$ of the direct lattice, the radius is $K=K_0\sqrt{m^2-mn+n^2}$ with $K_0=4\pi/(\sqrt3 a)$. The ring $r=\max(|m|,|n|,|m-n|)$ has $6r$ vectors with $\sqrt3 r K_0/2\le K\le rK_0$. These follow on the side $m=r,0\le n\le r$ by completing the square and then rotating. On ring one $K=K_0$. Each ring is invariant under rotation by $60^\circ$, so its sum of $kk^{\mathsf T}$ is scalar by symmetry. Taking its trace gives, for any unit vector $e$,
$$
 \sum_{\text{ring }r}(k\cdot e)^2=\tfrac12\sum_{\text{ring }r}K^2 .
$$
This identity applies after bounding the absolute coefficient uniformly on the ring.

With $k_-=7.32,\ k_+=7.57$ we have $\pi/A<4$, $k_-<K_0<k_+$ and $u<2.5r$. Also $X>5.56j$ on ring one and $X>4.75jr$ on every later ring. In particular $X\ge11.12$. Bounding $\cosh t\ge1+t^2/2$ in the exponential and integrating the Gaussian gives
$$
 \mathcal{K}_\nu(X)\le \sqrt{\pi/(2X)}e^{-X}e^{\nu^2/(2X)}
 \le 0.38 e^{-X} c_\nu,\qquad (c_2,c_3,c_5)=(1.2,1.6,4).
$$
Also $\mathcal{K}_5\ge \mathcal{K}_2\ge\sqrt{\pi/(2X)}e^{-X}$ by monotonicity in the order and evaluation of $\mathcal{K}_{1/2}$ by $v=\sinh(t/2)$.

## Horizontal estimate

Write $b=0.00385>e^{-5.56}$, $q=0.009>e^{-4.75}$ and $R_m(j)=\sum_{r\ge2}r^m q^{jr}$.

On ring one the bracket in (D2) is negative, since $\mathcal{K}_5/\mathcal{K}_2\le4$ and $4(2.5)^3<120$. Its magnitude is at most $2\mathcal{K}_2 u^2(1-u^3/120)$. The polynomial $u^2(1-u^3/120)$ increases up to $2.5$, so one can replace $u$ there by $K/(4\cdot0.76)$. After including the $K^2$ from the Hessian, the varying factors in this upper bound are
$$
 K^4e^{-Kz}\left[1-\frac{(K/(4\cdot0.76))^3}{120}\right].
$$
Both factors are positive and decreasing in $K$ on $[k_-,k_+]$ since $k_-z>4$ and $k_+/(4\cdot0.76)<2.5$. Evaluate at $k_-$ and use $e^{-k_-z}\le b^j$.

On every later ring, use the larger of the two positive terms being subtracted. Since $r^2\le r^5/8$, the absolute bracket is bounded by
$$
 0.38 q^{jr} r^5
 \max\{2(1.2)(2.5)^2/8,\ 4(2.5)^5/60\}<0.38 q^{jr}r^5\cdot7.
$$
The multiplicity and two derivatives give three more powers of $r$. By the ring identity, a bound for the absolute second derivative in every unit direction, hence for the operator norm, is
$$
 \begin{aligned}
 H_j&=C_1 b^j+C_2R_8(j),\qquad v=k_-/(4\cdot0.76),\\
 C_1&=3\cdot4\cdot0.38\,k_-^2\cdot2(1.2)v^2(1-v^3/120),\\
 C_2&=3\cdot4\cdot0.38\,k_+^2\cdot7.
 \end{aligned}
$$

For $m=4,8$ use $\sum_{j\ge2}j^2 b^j\le P$ and $\sum_{j\ge2}j^2 R_m(j)\le Q_m$, where
$$
 P=\frac{4b^2}{1-9b/4},\qquad
 Q_m=\frac{4\cdot2^m q^4}{(1-9q^2/4)(1-(3/2)^m q^2)} .
$$
Indeed successive ratios in $j$ are at most $9b/4$ and $9q^2/4$, and the second sum has ratios in $r$ at most $(3/2)^m q^2$. Thus $\sum j^2H_j\le C_1P+C_2Q_8<0.18+0.013<1/5$.

## Vertical estimate

The three-dimensional Laplacian of $|x|^{-2m}$ away from zero is $2m(2m-1)|x|^{-2m-2}$. Consequently
$$
 U_{zz}=-\Delta_s U+132G_7-60G_4\ge -2H_j-60G_4 .
$$
For $60G_4$ the zero mode is $20\pi z^{-6}/A$. The nonzero coefficient is $(20\pi/A) u^3 \mathcal{K}_3(X)$ and each ring contributes one more power of $r$ from its multiplicity. We may therefore take
$$
 B_j=2H_j+80(0.76j)^{-6}
 +6\cdot4\cdot0.38\cdot20\cdot1.6\cdot(2.5)^3[b^j+R_4(j)].
$$
The weighted sum of the middle term is at most
$$
 80(0.76)^{-6}\left[\sum_{j=2}^8 j^{-4}+\frac1{3\cdot8^3}\right]<34.224
$$
by integral comparison. For the last term replace the weighted sum of the brackets by $P+Q_4$ to get less than $0.281$. Adding $2/5$ proves (D1).

[check_distant.py](check_distant.py) checks all numerical inequalities with rational arithmetic. It uses $3.14<\pi<22/7$ from the alternating series for $16\arctan(1/5)-4\arctan(1/239)$, which equals $\pi$ by the tangent addition formula. For $e^x$ it sums through degree 30 and bounds the rest by the first omitted term divided by $1-x/32$.

## Application to stacks

This section spells out the consequence of (D1) given a nearest-layer estimate. Fix $a$ and write $w$ for one third of the sum of the two standard $60^\circ$ lattice generators, so $3w\in\Lambda_a$. Represent each step modulo the lattice by $\epsilon_iw+u_i$, $\epsilon_i=\pm1$, choosing a nearest hollow and setting $d_i=|u_i|$. The heights satisfy $0.76\le h_i\le0.83$. Assume the adjacent-layer bound
$$
 U(\epsilon_iw+u_i,h_i)-U(w,h_i)\ge L d_i^2. \tag{D3}
$$
With $D_i=\mathbf1_{\{\epsilon_i=\epsilon_{i+1}\}}$ and $\bar h=\langle h_i\rangle$, the per-particle estimate is
$$
 E\ \ge\ \mathcal E(a,\bar h/a)
 +(L-1/10)\langle d_i^2\rangle
 +40\langle(h_i-\bar h)^2\rangle+10^{-4}\langle D_i\rangle . \tag{D4}
$$
Here $\mathcal E$ uses the proposal's HCP parameter $\Delta=h/a$. There is half a same-plane sum per site excluding the site itself and **one** full $U$ per higher layer, averaged over starting layers. This counts unordered pairs once. In HCP inversion identifies the upward and downward contributions, giving exactly the two half sums in the proposal.

For periodic steps take the average over the period, allowing a translation after one period. The same proof works with expectation for a stationary law on the steps. Use periodic or jointly stationary choices of nearest hollows, respectively. For instance, on ties choose the positive hollow class first, then the lexicographically least residual vector in fixed coordinates. This is a measurable rule depending only on the step. For either average and any scalar or vector sequence $v$ of this type,
$$
 \left\langle\left|\sum_{l=0}^{j-1}v_{i+l}\right|^2\right\rangle
 \le j^2\langle|v_i|^2\rangle
$$
by Cauchy–Schwarz and shift invariance, including repeated visits within a period.

* Set all $u_i$ to zero while keeping signs and heights fixed. The resulting lateral separation of any two layers is $0,w$ or $-w$ modulo the lattice. Rotation by $120^\circ$ fixes each of these cosets, so the horizontal gradient vanishes. At separation $j\ge2$ the actual height is at least $0.76j$. The horizontal Taylor loss along the full segment is at most $H_j|\sum_{l=0}^{j-1}u_{i+l}|^2/2$. Apply the preceding average bound and (D1), then add (D3).
* Replace the signs by alternating ones at fixed heights. The [stacking estimate (St2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90740/blob/5753817141d2a76174b5a4467df20e0916644948/stacking.md) gives the defect term. At separation two the gain occurs precisely for $D_i=1$. At separation $j\ge3$ charge possible losses to the $j-1$ internal triples. This comparison uses registry differences only, so a period of steps need not be a period of the absolute layer labels.
* Now $U_j(z)$ is $U(0,z)$ for even $j$ and $U(w,z)$ for odd $j$. Expand at $z=j\bar h$. The linear part averages to zero for each $j$, since the actual height has mean $j\bar h$. By [the vertical estimate (V1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90740/blob/5753817141d2a76174b5a4467df20e0916644948/vertical.md) the adjacent curvature exceeds 115. The remaining loss is bounded by (D1) with $v_i=h_i-\bar h$, leaving $(115-35)/2=40$.

For convergence, the number of translated lattice sites at radii in $[n,n+1)$ is $O(n+1)$ uniformly, by disjoint disks of radius $0.48$. Summing inside and outside radius $z$ gives $G_m=O(z^{2-2m})$ for $z\ge0.76$, $m\ge3$. Thus $U=O(j^{-4})$ and $U_z=O(j^{-5})$ uniformly at separation $j$. Stationarity here gives expected energy, with no ergodicity requirement.

For arbitrary deterministic sequences periodize any $N$ consecutive decorated steps, retaining the chosen ties. At separation $j$ at most $\min(N,j)$ starts can change, so the average true forward energy differs by $O(N^{-1}\sum_{j\ge1}j^{-3})$. At most one defect indicator changes. Hence (D4) holds for these block averages with an additional $-O(N^{-1})$ on the right, and in the limit whenever the relevant averages converge. Equality in energy density need not exclude sparse faults.

Finally suppose $u_i,h_i-h,D_i$ have finite support for a fixed reference height $h$. Relative to HCP with that height, sum differences of layer-pair energies over all starts and positive separations per lateral primitive cell. There are at most $O(j)$ affected starts at separation $j$, even if the two ends alternate in different phases. The excess is therefore absolutely convergent. The same proof with sums gives
$$
 \Delta E\ge
 \frac{d}{dh}\mathcal E(a,h/a)\sum_i(h_i-h)
 +(L-1/10)\sum_i d_i^2+40\sum_i(h_i-h)^2+10^{-4}\sum_iD_i .
$$
Indeed the linear term now has coefficient $\sum_{j\ge1}jU_j'(jh)$, the indicated derivative by uniform convergence. The linear contribution vanishes if the derivative is zero or if the total height change is zero.
