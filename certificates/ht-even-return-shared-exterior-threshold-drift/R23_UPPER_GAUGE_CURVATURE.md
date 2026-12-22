# One-count extension of full upper-source gauge concavity

For the same perturbed exterior box and normalization as
LOWER_COUNT_UPPER_GAUGE_CURVATURE.md, the additional reciprocal-count
slab [1/24,1/23] satisfies

    -4 < g^3 xi_gg/(2r) < -8/25

at every finite gauge above the first onset. The six frozen reciprocal
gauge cells cover y=0 through 9/2; only the final tube must have its
height upper bound below 9/2. Strict diagonal signs and this final
cap place the crossing inside the chart; strict opposite endpoint
signs and F_h<0 give unique downward roots. Adjacent height tubes
overlap and so do all height tubes at overlapping reciprocal gauges
with the previous slab at the seam r=24. Consequently these tubes
track the same upper root. The six rational signed evaluations use
the original split formula without the optional on-root elimination.
The previous result plus this one implies strict upper-branch raw
gauge concavity for every integer r>=23. There is no claim at r=22.

Use the same sibling dependencies as the previous extension. Replay
one cell at a time with

    python r23_upper_gauge_curvature.py axis_exterior_portable.json j

where j is each integer from 0 to 5. Omitting j checks all cells in
one process. Each cell checks all frozen tube overlaps and both
diagonal and final height cap guards.
