# A single pressure transition with independent layer shifts and spacings

This is a restricted result toward Beyond (c) in [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741). The point of the restriction is to keep a common planar lattice while allowing its scale, the stacking sequence and every gap to vary. The comparison rules out intermediate periodic polytypes in this class, including with independent axial relaxations. The particular question about intermediate stacks was raised by [Stillinger, J. Chem. Phys. 115, 5208 (2001), final discussion](https://fhstillinger.github.io/FrankStillingerWebsite/fhspapers/fhspaper258.pdf#page=4).

## Setting and statement

Lengths are in units of $2^{1/6}\sigma$ and energies in units of the well depth $\epsilon$. Use $V(r)=r^{-12}-2r^{-6}$ with no cutoff. Each plane is a translate of the same triangular lattice of arbitrary side $a>0$. Write $\delta=\sqrt{2/3}$. The step from plane $i$ to $i+1$ has arbitrary horizontal part $s_i$ and height
$$
                  h_i=a\delta t_i,\qquad 0.95\le t_i\le1.05.       \tag{1}
$$
Consider periodic steps of any period. The net horizontal drift over a period is unrestricted. Write $\langle\cdot\rangle$ for an average over starting layers. The physical volume per particle in units of $\sigma^3$ is
$$
 \sqrt2\,(\sqrt3/2)a^2\langle h_i\rangle=a^3\langle t_i\rangle .
$$
Thus the enthalpy in the chosen energy units is
$$
                E+P a^3\langle t_i\rangle,\qquad P=p_{\rm phys}\sigma^3/\epsilon\ge0 .
$$
The energy $E$ counts unordered pairs once, with half the intraplane sum and the full interaction with each plane above, averaged over starting layers. All sums converge absolutely. For each fixed $a$, the bound at separation $j$ is $O_a(j^{-4})$ uniformly in shifts and allowed gaps, by summing on annuli with $O_a(1+r)$ points at radii from $r$ to $r+1$.

**Theorem.** There is exactly one transition in this class, at a pressure satisfying
$$
              878.49691238522<P_*<878.49691238523.                 \tag{2}
$$
Below $P_*$ the unique minimizer up to isometry is axially relaxed HCP. Above $P_*$ it is cubic FCC at its optimal scale. At $P_*$ these are the two minimizers. The specific volume drops strictly at the transition. No period bound, preferred lateral registration, common gap or scale cutoff is imposed in this statement. The common triangular lattice and the relative height bounds in (1) are essential restrictions of the proof.

We first analyze the two pure branches. We then compare every stack to those branches.

## 1. Pure branches

Let $w=(e_1+e_2)/3$ for unit planar basis vectors at $60^\circ$. Ideal steps have horizontal part $\pm aw$ modulo the lattice. HCP alternates signs, FCC keeps a constant sign. Use these names also for uniform axial strains of the two sequences. For constant $t_i=t$ put $x=1/(a^3t)$, so $1/x$ is the reduced volume. From [shape.md](shape.md) the two enthalpies are
$$
 H(x,t;P)=A(t)x^4-B(t)x^2+P/x .
$$
Use subscripts H and F to distinguish their coefficients and $M_H(P),M_F(P)$ for their respective minima. By (S1)–(S5) each is attained uniquely, with $x>1$ and $t$ interior. The FCC minimizer has $t=1$. At every fixed $x\ge1$ the minimizing HCP shape satisfies $|t_H(x)-1|<0.000325$.

Let $x_F(P)$ denote the minimizing FCC density. It is strictly increasing and tends to infinity. If $x_F\le2$, evaluate HCP at $(x_F,1)$. The [coefficient enclosures](sums.md) give
$$
 0.000206<A_H(1)-A_F(1)<0.000207,\quad
 0.000976<B_H(1)-B_F(1)<0.000977.
$$
Hence $M_H<M_F$ on this range. For $x_F\ge2$ compare the derivatives of the profiles minimized in $t$, both evaluated at $x=x_F$. The bounds (S1) and the first derivatives at one give
$$
 |A_H(t_H)-A_H(1)|<0.000006,\qquad
 |B_H(t_H)-B_H(1)|<0.000007
$$
by Taylor's formula. The derivative difference H minus F is
$$
 4x^3[A_H(t_H)-A_F(1)]-2x[B_H(t_H)-B_F(1)]>0 .
$$
The F derivative vanishes there. Strict convexity of the H profile implies $x_H(P)<x_F(P)$. Thus $(M_H-M_F)'=1/x_H-1/x_F>0$ whenever $x_F\ge2$. This gives at most one crossing and the volume assertion at a crossing.

**Location.** On $x\ge1$ each joint Hessian is bounded below by $20$ times the identity. Indeed $H_{tt}>40x^4$, $H_{xx}\ge42.8 x^2$, $|H_{xt}|\le21x^3$ by (S1)–(S2). Absorbing the cross term with half the $tt$ entry leaves $42.8-2(21)^2/40>20$ in the $xx$ bound after division by $x^2$. Therefore, at any trial point in this strip,
$$
            H-\|\nabla H\|^2/40\le M\le H .
$$
Use the following exact decimal trials for both pressures in (2).

| Branch | $1/x$ | $t$ |
|---|---:|---:|
| H | 0.46023935505245021 | 1.00000508845308431 |
| F | 0.46023750630900243 | 1 |

[The rational interval calculation](sums.py) evaluates both components $4Ax^3-2Bx-P/x^2$ and $A'x^4-B'x^2$ with absolute values below $10^{-10}$. Thus $5\cdot10^{-22}$ suffices as the allowance for minimization. The resulting intervals for $10^{18}(M_H-M_F)$ are contained in $[-5.344,-5.342]$ at the lower endpoint and $[13.143,13.145]$ at the upper. This proves (2) for the pure comparison. The error analysis is given in [sums.md](sums.md). In particular no accuracy assumption on the trial points is needed.

[Stillinger's paper](https://doi.org/10.1063/1.1394922) discusses the transition numerically. Its abstract gives approximately 878.476. Table I concerns **unstrained** lattices and gives 878.486276395. The crossing in (2) minimizes in both variables and uses new enclosures for the lattice sums. Relaxing HCP can only lower its enthalpy at fixed pressure. The sign of this change is important because the volume difference is very small.

## 2. Reduction to ideal registries

For $a\ge0.99$ apply [the large-spacing bound](loose.md) to each gap. Indeed at separation $j\ge2$ use strict concavity from [gaps.md](gaps.md) with $y=a^6\ge0.14$. The interaction at the mean of the $j$ intervening reduced spacings is bounded below by the average of the interactions evaluated at these individual spacings, keeping the total lateral shift for that pair fixed. Taking an infimum over shifts in each summand and averaging over starting layers proves $E>-8.58$. Also $a^3\langle t_i\rangle\ge0.99^3(0.95)>0.92$. In contrast the HCP trial $t=1$, $x=1.09$ gives energy below $-8.60$ by [sums.md](sums.md), and volume $1/1.09<0.92$. This excludes large $a$ for every $P\ge0$.

For $a\le0.99$ choose a nearest hollow to each shift modulo the lattice and keep the resulting sequence of signs $\epsilon_i\in\{+1,-1\}$. Break ties by a fixed rule. The triangle argument in [global.md](global.md) covers the whole plane. At reference side $0.99$ the heights $0.99\delta t_i$ are in $[0.76,0.85]$. For heights up to $0.83$ apply [the mixed estimate](global.md) and [the repulsive estimate](repulsion.md). For the rest use [the additional height range](wide.md). The common lower bound for each of the two adjacent costs is $1.65$ times the squared displacement from the chosen hollow. The far bounds in [distant.md](distant.md) and [contraction.md](contraction.md) use only the minimum height and hold unchanged. The horizontal comparison there, now with $\lambda=a/0.99$, gives
$$
             E-E^0\ge1.55\lambda^{-14}\langle d_i^2\rangle
$$
with $d_i$ the actual physical displacement in our length units and $E^0$ the energy with these errors removed. This comparison preserves every gap and the pressure term. Equality of the two energies requires ideal registries.

## 3. Comparison of words in the two signs

Use units multiplied by $a^{12}$ for the layer interactions and $y=a^6$. Set
$$
 b_i=\mathbf1_{\{\epsilon_i=\epsilon_{i+1}\}},\qquad
 f=\langle b_i\rangle,\qquad \rho=\langle |b_i-b_{i-1}|\rangle .
$$
Thus $b_i=0$ is a local HCP triple and $b_i=1$ a local FCC triple. A pair of layers is either like (shift zero modulo the lattice) or unlike (shift equal to one of the two hollows). This follows from $3w\in\Lambda_1$ and inversion symmetry. Use $D_j(t)$ from (C) in [sums.md](sums.md), the unlike cost minus the like cost at separation $j$ and mean spacing parameter $t$.

### Strong compression, $0<y\le0.14$

Compare directly with constant signs at the **same spacings**. The increase at separation two is at least $10^{-5}(1-f)$ in scaled average by (C). A pair at separation $j\ge3$ has unchanged energy unless one of the intervening $j-1$ triples has $b_i=0$. Thus the total possible decrease is at most $2\cdot10^{-6}(1-f)$. Constant signs minimize for those gaps. They make the registry class depend only on $j$, so (G1) of [gaps.md](gaps.md) permits replacing all $t_i$ by their mean with a gain at least $50\langle(t_i-\langle t_i\rangle)^2\rangle$ in the scaled energy. The volume is unchanged. The result is a pure FCC-branch competitor, and equality requires constant signs and uniform spacing.

### Remaining scales, $a\le0.99$ and $y\ge0.14$

Here a comparison to only one type of word can lose its margin right at the transition. Instead compare with the following **local mixture**. For gap $i$ use weight $m_i=(b_{i-1}+b_i)/2$ on the pure FCC branch and $1-m_i$ on pure HCP. Give both branches the actual common side $a$ and uniform spacing parameter $t_i$. These weights preserve the intraplane energy and the pressure contribution exactly.

At separation $j$ apply Jensen as in §2 to the interaction for every pair. This works for $j\ge2$ by [gaps.md](gaps.md) and holds as equality for $j=1$. At gap $i$ this amounts to averaging over the $j$ strings of $j$ steps containing that gap. Write $q_{i,j}$ for the fraction of these strings producing like registry, and $r_{i,j}$ for the like fraction in the reference mixture at gap $i$. The resulting lower bound for the excess at separation $j$ is
$$
                     \langle (r_{i,j}-q_{i,j})D_j(t_i)\rangle .
$$

* At one step both fractions are zero. At two they both equal $1-m_i$.
* A string of three steps has like endpoints exactly when all three signs agree. Thus
$$
 q_{i,3}=\frac13(b_{i-2}b_{i-1}+b_{i-1}b_i+b_i b_{i+1})
 \le\frac13(b_{i-1}+\min(b_{i-1},b_i)+b_i)
 \le m_i=r_{i,3}.
$$
The mean difference is $f-\langle b_i b_{i+1}\rangle=\rho/2$. Pointwise nonnegativity allows us to use the **minimum** of $D_3$ even with independent spacings. The gain is at least $10^{-7}y\rho$.
* For $j\ge4$ consider one string from step $k$ through step $k+j-1$. If $b_{k-1},\dots,b_{k+j-1}$ are constant, the string and every local mixture in it have exactly the same type at separation $j$. Otherwise its total possible loss after distributing with weights $1/j$ is at most $\sup|D_j|$. A change of $b$ belongs to at most $j$ such tests per starting period, counting multiplicities. By (C) the total loss is at most $3\cdot10^{-8}y\rho$.

Thus for the ideal steps, and hence by §2 also for the original shifts with these nearest hollows, the enthalpy in original units exceeds or equals
$$
 \left\langle
 (1-m_i)H_H(x_i,t_i;P)+m_i H_F(x_i,t_i;P)
 \right\rangle + 7\cdot10^{-8}a^{-6}\rho,\qquad
 x_i=1/(a^3t_i).                                                   \tag{3}
$$
This bounds it below by the lesser of the pure minima. In a periodic minimizer $\rho=0$, so $b$ is constant. A constant $b=0$ forces alternating signs, whereas a constant $b=1$ forces constant signs. Every chosen pure term must attain its minimum, so all spacings agree by §1. The proof does not lose strictness for a long but finite word, even at the crossing. This finishes the theorem.

## 4. Infinite stacks

The same lower bound by the smaller pure enthalpy holds for a stationary probability law on steps at fixed $a$, with expectations in place of averages. For ties use a measurable rule applied to each step. The proof used stationarity only and the sums converge absolutely. Equality forces the same pure alternatives almost surely. Indeed a nonnegative stationary cost of mean zero vanishes at every integer position almost surely. Even at coexistence the two optimal planar sides are different. In fact, the gradient at each trial is affine in $P$, so the component bounds in §1 hold throughout the bracket (2). The Hessian bound and stationarity put each minimizer within $e=10^{-11}$ of its trial in Euclidean norm, since $\sqrt2\,10^{-10}/20<e$. Write $X_H,T_H,X_F$ for the trial densities and HCP shape from §1, with the subscript indicating the branch. Direct substitution gives
$$
 a_H^3\le\frac{1}{(X_H-e)(T_H-e)}<0.4602371
 <0.4602374<\frac{1}{X_F+e}\le a_F^3.
$$
Thus a single fixed side cannot support both minimizing phases. A law that also randomizes the common side can mix them at the crossing.

For a deterministic sequence periodize any $N$ consecutive steps. Compared with the average over their starting layers of the true forward energy, at most $\min(N,j)$ starts can be affected at separation $j$. Thus the energy difference is $O_a(1/N)$ using the uniform $O_a(j^{-4})$ bound. This gives the pure lower bound on the lower limit, including for aperiodic sequences. It is not a classification of deterministic equality cases. Defects of zero density can leave the limiting energy unchanged.

In particular this result does not compare the two branches with unrestricted three-dimensional point sets, with in-plane strains that change the triangular shape, or with gaps outside (1).
