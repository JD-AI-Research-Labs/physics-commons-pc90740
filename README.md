# A single pressure transition in layered Lennard–Jones crystals

We propose a partial answer to [PC-90740, Beyond (c)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741). The interaction is the classical $V(r)=r^{-12}-2r^{-6}$ with its full tail. We consider infinite stacks of translates of one triangular lattice, with arbitrary side $a>0$, any period, and completely free lateral shifts. Each successive layer separation may independently range from $0.95$ to $1.05$ times $a\sqrt{2/3}$.

**[Pressure theorem and proof](layers/pressure.md).** For nonnegative reduced pressure $P=p_{\rm phys}\sigma^3/\epsilon$, the minimizing periodic stack changes once, from axially relaxed hexagonal close packing (HCP) to cubic face-centered packing (FCC). Our enclosure is
$$
                 878.49691238522<P_*<878.49691238523.
$$
Both minimize at $P_*$ and their volumes are different. No other periodic sequence ties, even when each gap and shift is optimized. The lower bound extends to stationary and deterministic infinite stacks. In an energy density comparison, a deterministic sequence can contain sparse defects at zero limiting cost.

The [discussion by F. H. Stillinger](https://fhstillinger.github.io/FrankStillingerWebsite/fhspapers/fhspaper258.pdf#page=4) asks whether longer stacking sequences might intervene. The proof compares each gap with a local mixture of the two branches. The weights exactly reproduce the second-neighbor registration, and third neighbors charge a positive energy for changing between the two patterns. This controls words of unbounded period even at coexistence. The pressure calculation allows the axial strain of HCP to change with density. See [the comparison with the published approximations](layers/pressure.md#1-pure-branches).

The common triangular shape, common side across planes and individual gap bounds are restrictions. Ground states among arbitrary three-dimensional point sets, other plane shapes and arbitrary gaps remain open here. The argument concerns zero temperature. There is no finite interaction cutoff or finite-size extrapolation.

## A separate zero-pressure estimate

In the original box $0.96\le a\le0.99$, $0.76\le h_i\le0.83$ we can now remove the small-shift hypothesis of [our earlier submission #6926](https://github.com/OpenRSI-Foundation/physics-commons/issues/6926). With $d_i$ the distance of each shift to a nearest triangular hollow, let $f$ be the fraction of successive steps with equal chosen hollow signs. Let $\bar h$ be the mean height. In units of the equilibrium pair distance,
$$
\begin{aligned}
 E-\mathcal E(a_*,h_*/a_*)\ \ge {}&
 2.55\langle d_i^2\rangle+40\langle(h_i-\bar h)^2\rangle+10^{-4}f\\
 &+100(a-a_*)^2+50(\bar h-h_*)^2 .
\end{aligned}
$$
This follows from the [adjacent estimate](layers/global.md), [distant layers, (D4)](layers/distant.md) and [HCP minimum, (M1)](layers/minimum.md). These absolute height bounds reach outside the relative interval of the pressure theorem at some sides. The two results have separate proofs. The location check in (M1) is internal to the box. To identify its minimum with the global HCP value of the proposal one may invoke the enclosures in [Xinyi Bai's proof for #6779](https://github.com/wwwbxy123/physics-commons-solutions/blob/f1cbecf4274589114512a627415fbde9be1730e0/pc-90740/PROOF.md). The pressure theorem is independent of that result.

## How to check the extension

Start with [the pressure argument](layers/pressure.md). The [shape analysis](layers/shape.md) gives the two pure minima and [layer sums](layers/sums.md) bound their difference. The [large-side exclusion](layers/loose.md) and [gap estimates](layers/gaps.md) handle variable height. The horizontal comparison uses [pure repulsion](layers/repulsion.md), [contraction](layers/contraction.md) and [the upper end of the height interval](layers/wide.md) together with the zero-pressure estimates.

Use Python 3.11 and its standard library in the repository root. Run the four original checks below and these eight additional ones with assertions enabled.

~~~sh
python3.11 -IB -W error layers/certify.py
python3.11 -IB -W error layers/check_distant.py
python3.11 -IB -W error layers/minimum.py
python3.11 -IB -W error layers/wide.py
python3.11 -IB -W error layers/loose.py
python3.11 -IB -W error layers/gaps.py
python3.11 -IB -W error layers/shape.py
python3.11 -IB -W error layers/sums.py
~~~

Compare [recorded output](layers/output.txt) and the [research and audit log](layers/log.md). The programs certify finite bounds used by a written argument. This is a proposed proof for expert review.

## Earlier result, retained for context

The [earlier version submitted for review](https://github.com/JD-AI-Research-Labs/physics-commons-pc90740/tree/5753817141d2a76174b5a4467df20e0916644948) concerned small displacements at zero pressure. Its scope and associated files are described below.

**Partial result toward the unrestricted task of [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741).** We propose a quantitative energy bound for a class of three-dimensional crystals with arbitrarily many layers per cell. It includes a positive lower bound on the cost of an isolated stacking fault after small lateral and vertical relaxations.

The pair potential is $V(r)=r^{-12}-2r^{-6}$ with no cutoff. Consider triangular layers of common side $a\in[0.96,0.99]$. Each step between consecutive planes chooses either of the two triangular hollows, adds a horizontal displacement $u_i$ of length at most $10^{-4}$, and rises by $h_i\in[0.76,0.83]$. These are physical lengths, with equilibrium pair distance one. The choices of hollow, displacement and height may vary at every step. A defect means that three consecutive ideal layer labels are all different. Write $f$ for their frequency.

For any periodic sequence of these steps the [proof](proof.md) gives, per particle,

$$
 E-E_{\rm HCP}(a,\bar h)
 \ge 2\langle |u_i|^2\rangle
   +32\langle(h_i-\bar h)^2\rangle+10^{-4}f ,
$$

where the comparison uses the same side and mean physical height. Thus none of these stacks can beat relaxed HCP. The theorem covers stationary and nonperiodic variants and gives a separate excess-energy inequality for finitely many faults. It leaves unrestricted point sets, other plane shapes, large rearrangements and the full ground-state conjecture open.

### Background

* [Xinyi Bai, #6779](https://github.com/OpenRSI-Foundation/physics-commons/issues/6779) treats general two-atom cells. See the [two-gap comparison in the pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/f1cbecf4274589114512a627415fbde9be1730e0/pc-90740/PROOF.md). We restrict the in-plane geometry and allow unbounded periods. Our proof does not depend on the result of that submission.
* [Pártay et al.](https://arxiv.org/abs/1705.01751) investigate finite-range potentials. For Barlow structures and lattice-sum comparisons see the [2024 study](https://doi.org/10.1021/acs.jpclett.4c01986) and [Robles-Navarro et al.](https://arxiv.org/abs/2611.07197). Our claim concerns the explicit quantitative penalty in the indicated perturbation region. No priority claim is made for the preference of HCP over FCC in the ideal packing comparison.

### Reproduction of the earlier result

The official task requires expert review. From this directory use Python 3.11, with the standard library only.

~~~sh
python3.11 -IB -W error curvature.py
python3.11 -IB -W error vertical.py
python3.11 -IB -W error far.py
python3.11 -IB -W error stacking.py
~~~

The scripts verify rational inequalities in the [adjacent-layer](curvature.md), [vertical](vertical.md), [distant-layer](far.md) and [stacking](stacking.md) arguments. Read [the proof](proof.md) for the analytical estimates, absolute convergence and counting, and [the work log](log.md) for the checks.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents selected the problem, derived and checked the arguments and prepared the materials. See [licensing](LICENSE.md).
