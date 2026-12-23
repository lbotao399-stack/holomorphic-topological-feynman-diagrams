# The degree-twelve frame coefficient of the eighth residual

Suppose the [relative fourth correction and the fixed lower solution](frame-insertion.md) extend through seventh order. For every such extension the eighth-order physical residual has zero coefficient of the product of the frame generators of degrees five and seven. In particular its scalar count-six component in frame degree twelve is zero on the mixed open. This implication is conditional on the extension.

Apply the [degree-five frame operation](frame-insertion.md#projection-to-a-group-degree) to the [degree-seven residual equation](mixed-seven-input.md#the-positive-loop-insertion). The lower relative vertices $J,K$ have no linear frame insertion after variation. The result in integrated symbols is
$$
 \Delta_5\Delta_7 R_8
 =\{J,\Delta_5\Delta_7 I_7\}
  +\{K,\Delta_5\Delta_7 I_6\}.
$$
The symbols on the right have respectively five and three remaining slots in the varied higher vertices. Their integrated weights are $65$ and $55$. In either vertex the number $w$ of form slots is odd.

For $I_6$ the three momenta have a common annihilator. Scaling a line in it would require pole order $(11+w)/2>w$ while the one-form polarizations in $F_i=p_i\wedge\alpha_i$ supply at most $w$. Thus $\Delta_5\Delta_7 I_6=0$ even on unintegrated invariant densities.

For $I_7$ first pass to conserving waves by the [five-slot momentum comparison](../curvature-coupling/third-order/uniqueness/README.md#the-few-small-arities). The argument applies with at least one derivative per vector. When a vector truncation is removed, its quotient in the full vector module has finite length. The other four slots include a form, so their Koszul lower bound is at least five. When a form coefficient is enlarged to a free one-form coefficient the quotient is the momentum ideal, adding one to the lower bound from the other four slots. Both replacements therefore inject on the total-momentum quotient. Eliminate the momentum of a free form slot. The other momenta are independent, so transverse vector polarizations detect the enlarged quotient. On these conserving waves the five momenta span at most four directions. Scaling a common annihilator line now requires pole order
$$
                     \frac{13+w}{2}>w,\qquad w=1,3,5 .
$$
Consequently $\Delta_5\Delta_7 I_7=0$ as an integrated symbol. This proves $\Delta_5\Delta_7 R_8=0$ for the stated extension.

The residual has twenty integrated slots before the two operations and eight afterwards. The [five-translation isomorphism](../curvature-coupling/third-order/constant-forms/tower/translation.md) applies at both lengths, with ordinary degrees twenty-five and thirteen. The [frame multiplication rule](origin/doubles.md#removing-the-larger-frame-degrees) identifies the computed operation with the coefficient of the product, up to its exterior sign. The support comparison in degree thirteen is injective because the degree-twelve puncture at weight $65$ uses [planar weight $26$](planar-chains.md), where all relative groups vanish. The [mixed projection](mixed-frame-image.md#an-intrinsic-projection) retains only the product of degrees five and seven at frame degree twelve. Together with the [degree-zero calculation](mixed-zero.md) and [high frame vanishing](eight-frame.md), this removes the entire count-six component of the physical restriction under the extension hypothesis.
