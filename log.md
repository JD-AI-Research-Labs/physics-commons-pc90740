# Research and review record

24 December 2026, UTC.

* 19:25–19:26. Compared the open questions. Selected [PC-90740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741). The two-atom result in [#6779](https://github.com/OpenRSI-Foundation/physics-commons/issues/6779) leaves arbitrarily long polytypes open. Looked at its two-gap comparison and the stacking literature cited in the [README](README.md). A uniform cost per fault after independent relaxation of layer gaps would rule out a family of candidate counterexamples irrespective of the period.
* 19:26–19:28. Explored Hessian sums at the corners of a box around close packing. The nearest planes dominate negative curvature from more distant planes once the horizontal and vertical relaxations are compared separately. Planned the comparison in the order of lateral shifts, stacking faults and vertical spacings. In particular this avoids a mixed Hessian estimate in the far tail.
* 19:27–19:29. Derived rational shell bounds at adjacent planes, including a separate stronger estimate on the vertical line. Computed the distant-plane losses by integer upper sums and disk integrals. Independently derived the reciprocal-lattice test for a fault and bounded all later interactions. The Fourier comparison keeps the two actual gaps, which may be unequal. The scripts use the full potential through analytical remainder estimates.
* 19:29–19:30. Completed the period-independent counting, the passage to nonperiodic sequences and the individual-fault bound with its height derivative term. Independent review checked the two weighted tail costs, the normalization of layer pairs, the constants and all four scripts.

## Final internal audit

Rechecked the source question, prior scope, Lennard–Jones units, physical spacing versus axial ratio, and the factors in the energy and Hessian. Verified the shifted shells, corner bounds, operator perturbation, area factor, reciprocal-ring count, Bessel bounds, zero mode cancellation, charge per triple and geometric tails. Checked that cumulative horizontal drift is allowed, and that periodization, stationary averages and summable excesses require distinct arguments. Rechecked the equality statement, the derivative term in (3), limitations, license attribution, links and reproduction.

All four standard-library programs passed. The two nearest-layer lower bounds exceed 24 and 115 respectively. The finite parts of the weighted losses are at most 16.926448891730 horizontally and 49.253035808771 vertically. Each remaining contribution is less than one half. The Fourier estimate certifies a net penalty greater than 0.0001. No outstanding finding in the final internal review. The proposed theorem requires expert review.
