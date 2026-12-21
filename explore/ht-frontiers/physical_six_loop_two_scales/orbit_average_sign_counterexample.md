# Even the full symmetry-averaged six-loop shape density has both signs

This removes a natural positivity route for the *complete* bare graph integral at the fixed source. It is stronger than the unsymmetrized sign-domain result in shape_signs_and_tails.md, but still does not determine the sign or value of the full integral.

The automorphism group of the strict six-loop graph has order 16, preserves chart edge b=34 as an undirected edge, and permutes the remaining edges with exterior character χ=sgn(edge permutation). Under a graph relabeling the total signed physical density transforms with this character and the covariantly transported source; both cycle-basis determinant signs cancel in the two exterior blocks. Thus one may replace the original full integral by the orbit average of the signed densities weighted by χ at any fixed positive shape. This is a statement about integrating densities, so positive branch chart Jacobians under relabeling are included by their natural pullback (one should not average numerical density values from different gauges without those factors). Computing the average by transporting sources at the *same* fixed shape avoids that ambiguity.

Starting from the exact source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1), the bare polynomial is even under total source reversal (degree six). The exact source orbit therefore reduces to eight representatives of λ↔−λ with weights, in the replay order, (2,−2,2,−2,2,2,−2,−2), divided by 16. The uniform branch shape is fixed by all graph symmetries (unit branch gauge, with branch exchange executing the same relative-scale integral); its averaged two-scale value remains the previously exact positive value 238574617830087433√3/977738065920000000000000.

For contrast, use the exact rational branch shapes in inherited order
A=(3,20,1/17,1/16,23,1), B=(14,5,7,1/4,1/2,1).
Clearing their branch denominators, choose A=(816,5440,16,17,6256,272), B=(56,20,28,1,2,4). This changes the unit-gauge two-scale fibre only by the positive factor 272^(-6)·4^(-6), via rescaling r and s, so it preserves its sign. The exact shape polynomials in this gauge are
U0=8704 s²(3567064552880 s²+213058914372 s+574291101),
K=2176 s²(52164422548 s+871415841).
Compute the full actual signed r-Beta numerator with all eight exact source representatives and their weights. Pull out s² from the U0 denominator as in the previous sign test. The denominator of the resulting rational scale factor is 77(52164422548 s+871415841)^5, with a positive constant common factor 3670117012236650104435431315229324083200000 in its numerator. The reduced polynomial has exactly degrees 1 through 23, all 23 coefficients positive, verified by the exact replay below. Its sign on every positive s is positive **before** the universal physical multiplier (-1/2)^3; the latter makes the actual two-scale average strictly negative on this entire positive s fibre. Source normalization and division by 16 are positive and do not change the sign. Thus the smooth two-scale density after *full automorphism averaging* still has open positive and negative regions; neither simple averaging nor a sign argument based on the previous asymmetric fixture resolves the full bare six-loop integral.

Exact replay (uses the pinned graph basis and exact SymPy polynomials; the earlier floating point shape search is not used in the proof):

Standalone replay: [`negative_orbit_average_replay.py`](negative_orbit_average_replay.py).
