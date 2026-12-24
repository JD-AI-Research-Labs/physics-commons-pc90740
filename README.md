# Rigidity of relaxed Lennard–Jones stacks of arbitrary period

**Partial result toward the unrestricted task of [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741).** We propose a quantitative energy bound for a class of three-dimensional crystals with arbitrarily many layers per cell. It includes a positive lower bound on the cost of an isolated stacking fault after small lateral and vertical relaxations.

The pair potential is $V(r)=r^{-12}-2r^{-6}$ with no cutoff. Consider triangular layers of common side $a\in[0.96,0.99]$. Each step between consecutive planes chooses either of the two triangular hollows, adds a horizontal displacement $u_i$ of length at most $10^{-4}$, and rises by $h_i\in[0.76,0.83]$. These are physical lengths, with equilibrium pair distance one. The choices of hollow, displacement and height may vary at every step. A defect means that three consecutive ideal layer labels are all different. Write $f$ for their frequency.

For any periodic sequence of these steps the [proof](proof.md) gives, per particle,

$$
 E-E_{\rm HCP}(a,\bar h)
 \ge 2\langle |u_i|^2\rangle
   +32\langle(h_i-\bar h)^2\rangle+10^{-4}f ,
$$

where the comparison uses the same side and mean physical height. Thus none of these stacks can beat relaxed HCP. The theorem covers stationary and nonperiodic variants and gives a separate excess-energy inequality for finitely many faults. It leaves unrestricted point sets, other plane shapes, large rearrangements and the full ground-state conjecture open.

## Background

* [Xinyi Bai, #6779](https://github.com/OpenRSI-Foundation/physics-commons/issues/6779) treats general two-atom cells. See the [two-gap comparison in the pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/f1cbecf4274589114512a627415fbde9be1730e0/pc-90740/PROOF.md). We restrict the in-plane geometry and allow unbounded periods. Our proof does not depend on the result of that submission.
* [Pártay et al.](https://arxiv.org/abs/1705.01751) investigate finite-range potentials. For Barlow structures and lattice-sum comparisons see the [2024 study](https://doi.org/10.1021/acs.jpclett.4c01986) and [Robles-Navarro et al.](https://arxiv.org/abs/2611.07197). Our claim concerns the explicit quantitative penalty in the indicated perturbation region. No priority claim is made for the preference of HCP over FCC in the ideal packing comparison.

## Reproduction

The official task requires expert review. From this directory use Python 3.11, with the standard library only.

~~~sh
python3.11 -IB -W error curvature.py
python3.11 -IB -W error vertical.py
python3.11 -IB -W error far.py
python3.11 -IB -W error stacking.py
~~~

The scripts verify rational inequalities in the [adjacent-layer](curvature.md), [vertical](vertical.md), [distant-layer](far.md) and [stacking](stacking.md) arguments. Read [the proof](proof.md) for the analytical estimates, absolute convergence and counting, and [the work log](log.md) for the checks.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents selected the problem, derived and checked the arguments and prepared the materials. See [licensing](LICENSE.md).
