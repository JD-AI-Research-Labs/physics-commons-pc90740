# Horizontal rigidity under common contraction

Use the notation of [the distant-layer estimate](distant.md), before contraction, with $0.96\le a\le0.99$ and $0.76\le h_i\le0.83$. For pure repulsion $U_{12}=G_6$, retain only the $u^5\mathcal K_5(X)/60$ term of (D2). Since $4(2.5)^5/60<7$, the estimate there for rings $r\ge2$ now works on **every** ring, using $e^{-X}\le b^j$ on ring one. In particular for $j\ge2$, $z\ge0.76j$ and arbitrary $s$,
$$
 \|\nabla_s^2 U_{12}(s,z)\|_{\rm op}
 \le H_j^{(12)}=C_2[b^j+R_8(j)],\qquad
 \sum_{j\ge2}j^2H_j^{(12)}\le C_2(P+Q_8)<1/8.
$$
Indeed, the rational expressions in [distant.md](distant.md) give $C_2<1830$, $P<0.000060$ and $Q_8<0.0000068$, with $1830(0.000060+0.0000068)<1/8$.

Let $E_\lambda$ be the mixed Lennard–Jones energy per particle after multiplying every length by $0<\lambda\le1$. Write $E_\lambda^0$ for the result of removing lateral errors relative to chosen nearest hollows, keeping signs and heights fixed. Write $d_i^{(\lambda)}$ for the actual distance of the contracted step to its nearest hollow. Using [the repulsive and mixed adjacent bounds](repulsion.md), the horizontal argument of (D4) gives
$$
 E_\lambda-E_\lambda^0
 \ge \lambda^{-14}
 \left[(1-\lambda^6)(4.35-1/16)+\lambda^6(2.65-1/10)\right]
 \left\langle(d_i^{(\lambda)})^2\right\rangle
 \ge 2.55\lambda^{-14}\left\langle(d_i^{(\lambda)})^2\right\rangle .
$$
Indeed the uncontracted far losses have Taylor factors $1/2$ and the contracted pair energy is $\lambda^{-12}$ times the convex combination of the initial pure and mixed interactions with respective weights $1-\lambda^6,\lambda^6$. The remaining $\lambda^{-2}$ converts the squared displacements. The same proof works with sums of differences for finitely supported lateral errors and with the averaging conventions of (D4). This comparison changes only lateral displacements. It makes no claim about the preferred sequence of signs after contraction.
