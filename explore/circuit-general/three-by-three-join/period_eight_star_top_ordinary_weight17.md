# Exact arithmetic of the even eight-star top-ray master

Use the convention of the top ordinary ray theorem: A0[F⁸] = ∫ F⁸ d²z/(π|z|²). This is an absolutely convergent positive master. The ordinary Fourier–shuffle–stuffle reduction produces 872 convergent descending ordinary words of weight 17, with canonical tuple/string digest `9784e750dc5309abde0ebae4f3924d59928f4e1f1eee2e2aaa6536fcec777eaf`. The authenticated ordinary BBV table `mzv17.prc.bz2` is 5,046,702 bytes and SHA-256 `f494e25799c8fd02503a4b41ae643a9bb2411eb32aac56d13a2a7fff16d7d918`. The full exact 44-term expression is pinned in `period_eight_star_top_ordinary_weight17_replay.py`.

The lower positive product span (built by stuffling all lower-degree Hoffman-word pairs) has exact rank 42. Appending ζ(17) gives 43, and appending this master gives **44**; adjoining all test polynomials to the full Hoffman coordinate span leaves rank 49, equal to the full Hoffman count. Six coordinates vanish on the product span and ζ(17) but not on this master, namely the BBV factors z11z3z3, z9z5z3, z9z3z5, z7z5z5, z5z3z3z3z3, z6z6z3z1z1. Thus this canonical master is an extra genuine arithmetic generator beyond lower weights and all odd single zetas, using the stated external numerical Hoffman theorem and Brown graded motivic structure.

The exact rational Hölder interval is between 44568.4487594815886133354665732796067 and 44568.4487594815886133354665732796086. The independent direct positive quadrature of F^8 gives 44568.44875948159. Replays are `period_eight_star_top_ordinary_weight17_Holder_interval.py` and `period_eight_star_top_ordinary_weight17_quadrature.py`.

This result determines the arithmetic of the unique possible *highest ordinary* ray for N=8 in the independent-star topology. It does not by itself show which strict scalar graph has a nonzero coefficient on that ray. It is also unrelated to evaluating the universal denominator-squared B30 of weight 16; the ordinary pole is |z|^{-2} here.

## Occurrence in an actual strict q=5 scalar graph

Take K3,8 with eight leaves all carrying position triple (1,1,4) in fixed hub order (two anchors, then the moving hub), together with unit position powers on the two moving hub edges. The fixed edge between the anchors is absent. The original Schwinger powers are 5 minus these position powers. The total position weight is 50, and every proper nontrivial induced subset passes the strict test: with s leaves and respectively 1,2,3 hubs the total is at most 4s, 5s+1, and 6s+2, strictly below 5(h+s−1) in each proper case (s≤7 in the final case).

Put A=z b, B=(z−1)(b−1), s=z−b, and U=1−A−B. The pinned integer triangle recurrence gives the grade-two part of the (1,1,4) position star as F(U³+6ABU)/(6s⁷). Indeed the F numerator in the exact star recurrence is the ten-term expansion of (U³+6ABU)/6 with denominator D³ in its T=F/s convention. Combining eight stars, the outer angular projection s⁸/1680, reciprocal Γ(5)=1/24, the eight Γ(4)=6 graph factors, and moving hub weights A⁻¹B⁻¹ gives the homogeneous rational coefficient of F⁸:
```
R(z,b) = (U³+6ABU)^8 / (40320 A B s^48).
```
At z=0 the ordinary coordinate residue is exactly 1/[40320 b^25(1−b)]; its b=0 residue is +1/40320, its b=1 residue −1/40320. Reflection gives the same-pole residue +1/40320 at (1,1). Hence the local ray formula in `period_arbitrary_star_top_ordinary_ray.md` gives **+A0[F⁸]/40320** as the graph’s top ordinary weight-17 component. The independent finite residue replay with pinned triangle normalization is `period_top_ordinary_ray_local_residues.py`. It also checks zero on both tested bare q4 eight-star inputs and on the rotation with all heavy leaf powers at the same fixed anchor while the moving hub-only edges remain fixed. Orientation of the two missing/present links matters.

All lower ordinary terms have weight at most 16, and the unresolved universal terms in this N=8 family have weight at most 16. The ordinary master’s weight-17 arithmetic therefore identifies a new primitive contribution in this actual graph. A numerical algebraic-independence statement for the **entire** graph additionally requires its lower universal constants to be promotable to the proved ordinary MZV algebra in their indicated weights, not merely numerical period membership of unspecified weight. The present exact occurrence and leading-component primitive statements do not assume that extra arithmetic compatibility.

## Fully ordinary arithmetic from a rational combination of three actual scalar graphs

Let G be the q5 moving-hub graph just specified. Let H0 and H1 be bare q4 K3,8 graphs, where H0 has all eight leaf position powers (2,2,1), and H1 changes one to (2,1,2). The actual star diagonal replay gives the unresolved universal (B21,B30) coordinates of G as
```
(-17858771531996632943729/1865748126800559665664000,
 -693417203/3598041807360).
```
Those of H0 and H1 are respectively
```
(-190764757/1771943803344000, 19721/11901391722000),
(565021/477061793208000, 45479/618872369544000).
```
Their two-by-two matrix is nonsingular. The following exact rational linear combination cancels both unresolved universal constants:
```
G − (548643337665635863333444591/11401155099263712160224) H0
  + (1320966640592340373802739299/356286096851991005007) H1.
```
In this eight-star regime all other universal constants have exact ordinary evaluations. The ordinary simple-pole Fourier theorem evaluates every remaining cell in the ordinary MZV algebra, with all lower weights ≤16. Both bare H graphs have zero top ordinary weight17 by the corner-residue condition (their highest F rational coefficients are coordinate-polynomial after dividing only by diagonal powers). Thus the combination is an ordinary MZV polynomial with weight-17 component exactly A0[F⁸]/40320. The external numerical Hoffman theorem and Brown's algebra now imply that this **particular real scalar combination** is independent of the earlier known lower-weight generators, even after adjoining all single odd zetas and π. This proves a new independent direction in the field generated by actual scalar diagrams, without implying that any specified one of the three individual graph values is itself independent. All three individual scalar graphs are strict and their ordinary leading data are independent of the external arithmetic premise. The exact cancellation and top universal coefficients replay in `period_eight_star_graph_only_weight17_cancellation.py`; the two q4 graph inputs are also checked at all six hub anchors in `period_eight_star_actual_graph_replay.py`.
