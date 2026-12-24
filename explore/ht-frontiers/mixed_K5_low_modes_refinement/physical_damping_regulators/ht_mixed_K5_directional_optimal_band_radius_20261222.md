# Exact optimal band threshold in the fixed directional cubic family

Keep the previous negative baseline on L≤δ and its angular correction
on Rδ<L≤2Rδ, R≥1, with the same three independent Gram constraints.
Within this fixed three-dimensional polynomial ansatz the exact
maximum of the correction is

 M(R)=(3434779205/474253376) R^-5
      +(45998379/63911480) R^-7.

Consequently R=3/2 suffices with uniform retained weight >1/250
and support L≤3δ; R=2 suffices with uniform retained >96/125 and
support L≤4δ. The sharp threshold for a STRICT UNIFORM positive
retention margin within this ansatz is the unique positive root
of M(R)=1, in (1.4987,1.4988). This is not a minimum over other
angular bases, radial profiles, or all feasible directional
regulators. At threshold itself the maximum is approached at a
degenerate direction, so the statement concerns a uniform margin.

## Exact simplex Bernstein certificate

In the triangle simplex variables (a,b,c)=(1−2p,1−2q,1−2d), the
bounded correction g_R is a polynomial of degree ≤3. Write
 R^5 g_R = X + R^-2 Y, where X is from the first target RHS
and Y from the third target RHS using the already rational Gram
inverse. Convert to degree-three Bernstein coordinates by
homogenizing each monomial with (a+b+c) to total degree three,
then divide coefficient (i,j,k) by 3!/(i!j!k!). The exact Fraction
checker verifies that BOTH X and X+Y have all control values no
greater than their control at vertex (a,b,c)=(0,0,1). Thus
their convex blend X+R^-2 Y has that same property for each R≥1.
Bernstein basis functions are nonnegative and sum to one, so the
vertex gives the exact maximum, with the two rational vertex
coefficients displayed above. Strict triangle directions are dense
in the closed simplex; the maximum is also their essential
supremum. Both terms are positive and strictly decreasing in R,
which proves the unique threshold and excludes uniform positive
retention, for this explicit family only, below it.
The same exact Gram moments match the same four established
logarithms for every such R. Further logarithms are not tested.

Replay: python3 ht_mixed_K5_directional_optimal_band_radius_20261222.py
(with the earlier rational Gram helper in the same directory).
