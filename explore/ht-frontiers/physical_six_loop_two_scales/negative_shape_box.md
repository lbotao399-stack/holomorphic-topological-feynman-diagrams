# Certified negative full-dimensional box in the same averaged six-loop shape density

This is a genuinely integrated negative subdomain of the actual strict six-loop bare graph, after both complete scale eliminations. It is directly compatible with the positive averaged subdomain in wider_positive_box_and_certified_midpoint.md. The two boxes do not cover the full interior or settle the overall sign.

Use the fixed source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1), the full 16-source exterior-character average, and the same unit-last-coordinate gauges in the two branches. The asymmetric center ratios are A=(3,20,1/17,1/16,23,1) and B=(14,5,7,1/4,1/2,1), previously proved negative pointwise after scale integration. For exact arithmetic multiply each branch by 272 and 4 respectively; these positive gauge factors are undone by 272⁶·4⁶ in the final shape-density coefficient. The universal physical normalization (-1/2)^3 and source degree factor 1000^(-6) are included in the values below.

**Certified center and local absolute comparator.** The complete r-Beta and s integration at this actual source-orbit center is negative. Exact signed numerator expansion reduces it to a negative common constant times an integral with nonnegative degree-≤24 compact Bernstein form in u=s/(1+s), with positive fixed denominators from a quadratic Qtilde and an affine Ltilde. The squared rational grid u=(j/1024)² resolves the small-u concentration. On each interval, integrate the numerator exactly and bound the monotone denominators by endpoints; enclose their square-root factors with integer square roots. This gives
−1.666·10^(-15) < F_center < −1.360·10^(-15)
(recorded tighter interval [−1.6650807238461252e−15,−1.360154516671354e−15], decimals only for orientation). No floating sign test enters. Separately the same positive cofactor-semiring method as for the proved positive box gives the local coefficientwise absolute mass comparator B_center<3.28·10^(-7). The replay uses a common positive majorant for all 16 source representatives (every supported source-flow edge ≤1000 after scaling, chart flow ≤1) and the identical squared rational grid. It does not replace the signed center by its majorant. This is large compared with the signed center, reflecting severe pessimism of coefficientwise absolute bounds.

**Actual net negative box, not merely pointwise center.** Let each free ratio vary independently within relative h=1/2,000,000 of its own center, keeping the two last ratios fixed at one. This is an arithmetic-centered full ten-dimensional box in the positive shape domain. The midpoint enclosure from the positive-box note cancels the linear term under exact box integration. With
E(h)=h²(1−h)^(-88)[5700(1+h)^74+13376(1+h)^75/(1−h)+8662(1+h)^76/(1−h)^2],
the average signed density on this box is ≤F_center+B_center E(h)/2. Inserting the conservative rational bounds above gives error per volume <1.138·10^(-15); hence the box's complete signed mass is strictly less than −6.8·10^(-74). The exact volume is (2h)^10 times the product of the ten center ratios (approximately 3.1075367647·10^(-58)). This is a net signed integral over all remaining shape coordinates of that subdomain, not a claim that every individual point in the box has the same sign. The much larger certified positive-domain lower mass from the different near-uniform box cannot be used to determine the full signed sign; the unmeasured positive and negative regions remain substantial.

Exact signed center replay (the graph/Cauchy–Binet symbolic source average is reconstructed; no numerical sampler):

Standalone [exact replay](negative_center_interval_replay.py).

Exact local unsigned majorant replay (same center, positive polynomial and rational bin bounds):

Standalone [exact replay](negative_coefficient_bound_replay.py).

Final entirely rational midpoint and signed-volume comparison:

Standalone [exact replay](negative_box_volume_replay.py).
