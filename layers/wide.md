# Upper part of the gap interval at side 0.99

For $a=.99$ and $.83\le h\le.85$, let $d$ be the physical distance from a lateral shift $s$ to a nearest hollow. In the notation of [the global estimate](global.md) and [the repulsive comparison](repulsion.md), we obtain
$$
 U(s,h)-U(w,h)\ge 1.65d^2,\qquad
 U_{12}(s,h)-U_{12}(w,h)\ge 3d^2.
$$
This uses $t=a^2/3=.3267$ and $.6889\le H=h^2\le.7225$. The [additional certificate](wide.py) runs the original checks first. Run **python3.11 -IB -W error wide.py**.

## Modified estimates

For the first triple, $(H+2t)^3<2.8$ still ensures angular monotonicity. For $\rho\le.6$ put $D_*=.7225+1.36t$. The angular derivative of its score is at least
$$
 120t^2\rho D_*^{-6}(2.8D_*^{-3}-1)>3.8\rho
$$
when $\rho>0$. Thus the compensation $3\rho(1+T_0)$ used in the radial test leaves $.8\rho(1+T)$. The angular argument for the second triple only requires lower bounds on $H,t$ and continues to hold.

Use the same polynomial tests with first-shell endpoints $.8848$ and $1.0492$ for the enlarged range of $X=H+t$, again with $.308\le\sigma\le.362$. The second shell uses the actual parameter endpoints above. In the first two shells this yields

| Range | First score at least | Second score at least |
|---|---:|---:|
| $0<\rho\le.6$ | $5+.8\rho(1+T)$ | $-1.8$ |
| $.6\le\rho\le1$ | $10$ | $-4.2$ |

The shell $n=7$ and all more distant triples use the same estimates with the new parameter bounds. In the first row the coefficient of $\rho(1+T)$ in the shell 7 loss is below $.8$. After this cancellation the combined loss beyond the second shell is below $1.53$ in the first row and $3.69$ in the second. Both give the mixed estimate stated above. For pure repulsion $H/t<9/4$ still holds, and the same two polynomial checks on the first triple give $S_6\ge 3(1.0492)^7\sigma\rho^2$. The remaining triples contribute nonnegative changes separately.

## Contraction

Together with the original bounds this covers $a=.99$ and all $h=.99\sqrt{2/3}\,\tau$ with $.95\le\tau\le1.05$, since these heights lie in $[.76,.85]$. For any $0<a\le.99$ put $\lambda=a/.99$. At the physical height $a\sqrt{2/3}\,\tau$ the mixed energy gain per squared physical displacement from the hollow is at least
$$
 \lambda^{-14}\big[3(1-\lambda^6)+1.65\lambda^6\big],
$$
by the scaling identity in the repulsive comparison. This concerns the adjacent layer at its own gap.
