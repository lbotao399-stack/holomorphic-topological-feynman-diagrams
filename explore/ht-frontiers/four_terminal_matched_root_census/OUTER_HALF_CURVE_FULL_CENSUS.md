# Toward full census over the outer threshold through z=1/2


Pinned density normalized polynomial z^5 Z is tensor-Bernstein nonnegative on z∈[0,2/3], t∈[4/5,1], x∈[0,1], maximum 2592/125. Thus strict on all interior inputs (some coefficient positive), and the only physical boundary t=1 is handled by the earlier exact t=1 factor. This suffices for the one-way G″ sign variation throughout the threshold tube z≤1/2. On the closed curve through z=1/2, the desired guards are G′(0)>0, G(0)+4G′(0)<0, G′(4)<0. They guarantee strict all-real threshold sign by concavity and the two tangents. Uniform compactness then gives negative amplitude on [−S_*,4] throughout a uniform thin tube; G′(0)>0>G′(4) forces one point G″<0 before phase 4 and thus G'<0 thereafter by one-way variation. The earlier uniform negative-tail escape supplies exactly one simple root below, none at/above, on a tube of uniform thickness. Here z≤1/2 means b≥2; the angular z=0 statement has its known normalization caveat. No finite-phase claim away from tube, nor that the whole threshold beyond 1/2 is covered by this replay.

## Density replay
Takes d4_finite_high_tilted.py immutable input.

## Reproduction

Use the [pinned symbolic density generator](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/workers/d4_finite_high_tilted.py) and [pinned angular coefficients](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json). Run `python check_outer_census_density.py d4_finite_high_tilted.py` and `python check_outer_census_tangents.py scaled_u.json`. Both SHA pins are checked by the respective programs. The guarded tangent run covers 567 leaves with maximum bisection depth 11. The conclusion is local in time around the monotone line, uniform in \(b\ge2\), not a complete real-root count for all times and ratios.
