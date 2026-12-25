# Pure repulsion and uniform contraction

With the notation and geometry of [the global horizontal bound](global.md), set
$$
 U_{12}(s,h)=\sum_{x\in\Lambda_a}(|x+s|^2+h^2)^{-6}.
$$
For $0.96\le a\le0.99,\ 0.76\le h\le0.83$ and every shift,
$$
 U_{12}(s,h)-U_{12}(w,h)\ \ge\ 4.35\,d^2.
$$

On the first shell the angular power sum is increasing, so use $T=T_0$. With $X=H+t$ and $\sigma=t/X$, it is sufficient to check
$$
 S_6\ge4.35\,(1.0156)^7\,\sigma\rho^2.
$$
The two direct polynomial checks in [certify.py](certify.py) use the same factors as the mixed proof, first on $0\le\rho\le1/2$ with $T=-1$ and then on $1/4\le\rho^2\le1$ with the side formula. Both use $.308\le\sigma\le.362$.

Every other triple contributes a nonnegative difference on its own. Write $m=\sqrt n\ge2$, $\sigma=1/(m^2+H/t)$ and take the lowest angular power sum $L=-1$. The three normalized factors are $1-u,1-u,1+v$ with
$$
 u=\sigma\rho(m-\rho),\qquad v=\sigma\rho(2m+\rho).
$$
Since $0\le u<1$ and $v\ge0$, use $(1-u)^{-6}\ge1+6u+21u^2$ and $(1+v)^{-6}\ge1-6v/(1+v)$, the latter by Bernoulli's inequality. Thus
$$
 S_6\ge6\sigma\rho^2
 \left[-3+7\,\frac{(m-\rho)^2}{m^2+H/t}
             +\frac{(2m+\rho)^2}{(m+\rho)^2+H/t}\right].
$$
Here $H/t<9/4$. After replacing $H/t$ by $9/4$, both fractions increase with $m$ and decrease with $\rho$ on this range. For the second, the latter sign uses $m(m+\rho)>9/4$. At $m=2$, $\rho=1$ the bracket is $-3+28/25+20/9>0$. This proves the claim.

For a common contraction $0<\lambda\le1$ of all lengths, the mixed Lennard–Jones sum for the contracted lattice satisfies
$$
 U_{\lambda a}(\lambda s,\lambda h)
 =\lambda^{-12}\big[(1-\lambda^6)U_{12}(s,h)+\lambda^6 U_a(s,h)\big].
$$
The distance to the nearest hollow is $\lambda d$. Consequently the horizontal gain per squared physical displacement after contraction is at least
$$
 \lambda^{-14}\big[4.35(1-\lambda^6)+2.65\lambda^6\big].
$$
This scaling statement concerns one adjacent-layer interaction. It does not by itself control vertical variation or the other layers.
