# A uniform rigidity bound for perturbed triangular stacks

Use the [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) normalization $V(r)=r^{-12}-2r^{-6}$. Throughout, $e_1,e_2$ are unit planar vectors at $60^\circ$, $\Lambda_a=a(\mathbb Z e_1+\mathbb Z e_2)$ and $w=a(e_1+e_2)/3$. Let
$$
 U(s,z)=\sum_{x\in\Lambda_a} V(\sqrt{|x+s|^2+z^2}),\qquad
 E_0=\tfrac12\sum_{x\in\Lambda_a\setminus\{0\}}V(|x|).
$$
A step between consecutive layers is
$$
  (\epsilon_i w+u_i,h_i),\qquad \epsilon_i=\pm1,\quad
  |u_i|\le10^{-4},\quad 0.76\le h_i\le0.83,\qquad 0.96\le a\le0.99.
$$
Here $u_i$ is horizontal and $h_i$ is a physical distance. Sum the steps to locate the layers, each a translate of the same horizontal lattice. There is no bound on cumulative drift. The reference with $u_i=0$ has three possible registries since $3w\in\Lambda_a$. Two successive signs equal give an ABC-type defect, meaning three distinct successive registries in any order. Alternating signs give HCP.

## The inequality

Suppose first the steps are periodic with arbitrary period $p$, including $p=1$. A full period may have a horizontal translation. Use brackets for the average over starting steps in a period, $\bar h=\langle h_i\rangle$,
$S_{ij}=\sum_{l=0}^{j-1}(\epsilon_{i+l}w+u_{i+l})$ and $Z_{ij}=\sum_{l=0}^{j-1}h_{i+l}$. The energy per particle is
$$
 E=E_0+\sum_{j\ge1}\langle U(S_{ij},Z_{ij})\rangle .
$$
Each unordered pair of layers is counted from below. The sum is absolutely convergent by the last estimate in [far.md](far.md). Write $\mathcal E(a,\Delta)$ for the HCP energy of the proposal with physical spacing $a\Delta$. We claim
$$
 \boxed{E\ \ge\ \mathcal E(a,\bar h/a)
      +2\langle |u_i|^2\rangle
      +32\langle(h_i-\bar h)^2\rangle
      +10^{-4}\langle\mathbf1_{\{\epsilon_i=\epsilon_{i+1}\}}\rangle.} \tag{1}
$$
In particular $E\ge e_{\rm HCP}$ by the definition of the infimum. For given $a$ and $\bar h$ the only periodic equality configuration relative to the HCP energy is the alternating stack with zero shifts and constant gaps, up to isometry. The inequality for the class is sharp since these configurations are allowed. The estimates are uniform in $p$.

## Proof

**1. Remove the perturbations.** Put $S^0_{ij}=\sum_{l=0}^{j-1}\epsilon_{i+l}w$ and $b_{ij}=S_{ij}-S^0_{ij}$. Modulo $\Lambda_a$ the former is $0,w$ or $-w$. The planar gradient of $U$ is zero there for every height. In fact a rotation by $120^\circ$ fixes each of these cosets, and the only invariant planar vector is zero. Termwise differentiation is legitimate by absolute locally uniform convergence away from zero height.

For $j=1$ the [adjacent-layer curvature estimate](curvature.md) gives horizontal Hessian at least $24I$ along the segment from $\epsilon_iw$ to $\epsilon_iw+u_i$. Thus the energy increase due to the perturbations in this term is at least $12\langle|u_i|^2\rangle$. For $j\ge2$ apply [(F)](far.md), since $|b_{ij}|\le j/10000$. Taylor's inequality bounds the decrease by at most $H_j\langle|b_{ij}|^2\rangle/2$. For any vector or scalar sequence $d_i$ we have
$$
 \left\langle\left|\sum_{l=0}^{j-1}d_{i+l}\right|^2\right\rangle
 \le j^2\langle |d_i|^2\rangle \tag{2}
$$
by Cauchy–Schwarz and translation invariance. Apply this with $d_i=u_i$. The total loss from the more distant layers is at most $(19/2)\langle|u_i|^2\rangle$. The net gain covers the coefficient 2 in (1).

**2. Remove the defects.** With all $u_i=0$, retain all heights and replace the labels by alternating ones. The [stacking comparison](stacking.md) proves the last term of (1). Its Fourier estimate is applied to layer pairs at their actual distances. It charges every possible adverse change at separation $j\ge3$ to a defect in the intervening string. Thus even a sparse set of defects incurs a cost proportional to its density. The comparison works also for odd periods by averaging over a doubled period.

**3. Equalize the heights.** The horizontal separation of layers in the alternating stack now gives $U(0,z)$ for even $j$ and $U(w,z)$ for odd $j$, using inversion. Write $U_j(z)$ for that function. Expand at $z=j\bar h$. For each $j$ the average of the linear term is zero, since $\langle Z_{ij}\rangle=j\bar h$. For $j=1$ use [(V1)](vertical.md), giving a quadratic gain of at least $(115/2)\langle(h_i-\bar h)^2\rangle$. For $j\ge2$ the vertical part of (F) bounds the losses by $B_j\langle(Z_{ij}-j\bar h)^2\rangle/2$ each. Using (2) with $d_i=h_i-\bar h$ their sum is at most $(51/2)\langle(h_i-\bar h)^2\rangle$. This proves (1), including its constant 32.

## Infinite sequences and individual faults

For any stationary probability law on doubly infinite steps, (1) holds with brackets denoting expectation. The argument is unchanged, since (2) uses only translation invariance and the defect count follows by averaging (St1) over a block and sending its length to infinity. Absolute summability with one factor of $j$ follows from the uniform $O(j^{-4})$ energy bound. This version concerns expected energy. It needs no ergodic assumption.

For a deterministic sequence periodize any $N$ consecutive steps. Compared with the average over those $N$ starting layers of the true forward energy, the change is $O(1/N)$: for a separation $j$ at most $\min(N,j)$ starts can be affected, with energy change at most $Cj^{-4}$ each. The defect frequency changes by at most $1/N$. This gives (1) in the limit whenever the indicated averages converge, and a lower bound $e_{\rm HCP}$ on the lower limit in general. Isolated faults can have zero density.

For a finite set of changes in a doubly infinite stack take a constant reference gap $h$, finitely supported $u_i$ and $h_i-h$, and finitely many ABC-type defects. The signs may alternate in different phases to the left and right. Sum the differences of pair energies from the reference HCP stack over all starting layers and positive separations, per lateral cell. Denote the result by $\Delta E$. Then
$$
 \Delta E \ \ge\
 \partial_h\big[\mathcal E(a,h/a)\big]\sum_i(h_i-h)
 +2\sum_i |u_i|^2+32\sum_i(h_i-h)^2+10^{-4} N_D. \tag{3}
$$
Indeed at each separation at most $O(j)$ pairs per change have a different energy, giving absolute convergence. The same three comparisons apply with sums in (2). In the third comparison the sum of the linear terms at separation $j$ is $jU_j'(jh)\sum_i(h_i-h)$. Their series converges to the stated derivative by the disk bound applied to the first derivative, which is $O(j^{-5})$ per layer pair. The signs alone enter via (St1). In particular a single stacking fault at fixed spacing costs at least $10^{-4}$ per planar cell even allowing small lateral relaxations and finitely many gap changes of total sum zero. At a stationary HCP gap the sum constraint is unnecessary.
