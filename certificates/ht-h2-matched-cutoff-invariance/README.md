# Matched cutoff invariance at the imaginary H2 joint edge

This note concerns the transported local prescription at the verified imaginary-detuning joint edge, not a fresh principal branch or an identification with a physical contour. Let r be the edge-centered radial variable, let V denote the star vanishing on the interior angular ray, and use Z=V/r as exact complex angular normal coordinate. Write the local density as r^-3 Z^-11/2 B(r,Z), with B smooth and including the test function, angular Jacobian and nonvanishing factors. Use the fixed transported branch. Let T_lambda be the meromorphic continuation of the normal distribution |Z|^lambda Z^-11/2. It is regular at lambda=0.

## Only the quadratic radial jet changes the scheme difference

With independent radial regulator r^sigma, the joint integral has expansion R(lambda)/sigma + H(sigma,lambda) near zero, where both R and H are holomorphic and R(lambda)=<T_lambda,B_2>, with B_j the coefficient of r^j in B. Radial Taylor subtraction supplies this identity directly; the radial power of the j=2 term is r^(sigma-1), and the other powers have no pole at sigma=0. Replacing |Z|^lambda by |V|^lambda shifts sigma to sigma+lambda. Taking sigma=0 first in that prescription and then the lambda finite part therefore changes the independent-prescription answer by R'(0).

For a smooth multiplier C(r,Z)=C_0(Z)+r C_1(Z)+r² C_2(Z)+O(r³), the same difference is exactly

    <T'_0, C_0 B_2 + C_1 B_1 + C_2 B_0>.

Thus a finite radial cutoff interpolation preserving its quadratic jet at r=0 leaves the scheme difference unchanged. In particular this holds for arbitrary changes away from r=0 and for every finite radius of a cutoff equal to one near zero. The two finite parts can still change by the same ordinary contribution away from the edge. If the original Cartesian test has zero value and zero differential at the vertex, then B_0=B_1=0 and preserving C_0 suffices. This gives no uniformity as a finite cutoff radius tends to zero and does not apply to modifications of the physical kernel itself.

## Reflection and the signed cube

Simultaneous split complement (x,y,z) -> (1-x,1-y,1-z) exchanges U and V. The signed numerator row permutation (i,j,k,l,m,n,p,q,r,s) -> (l,m,n,i,j,k,q,p,r,s) fixes every coefficient and both channel labels. The pinned literal checker verifies all 15,842 rows:

    python ht-h2-reflected-row-replay.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv

The absolute real volume Jacobian is one. Choose reflected local charts, the reflected angular cutoff and phase, and exchange the regularized star with the chart. With this matched choice, the pair gives twice the first-chart functional on the reflection-even part of the test (and zero on its odd part). In particular the doubled scheme difference for an even test inherits the cutoff-jet invariance above. Keeping the literal |V| on both halves is not this exchanged-star prescription and supplies no factor-two conclusion.

A change of angular partition can change an individual chart's shift. Complementary cutoff changes on an overlap sum to zero by linearity when they use the same transported density and regulator. This is not a statement about mismatched prescriptions, a principal branch reset, or global physical contour selection.

For repository replay, decompress `full_T_signed_rows.tsv.gz` from the sibling full numerator certificate and use its plain TSV as the script input. An independent replay verified all signed rows.
