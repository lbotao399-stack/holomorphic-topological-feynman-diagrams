# Star-complement cotree shifts become rational and close the finite-packet obstruction

Let an integer-index strictly convergent tetrahedron advance from level q0 by repeating one cotree indicator. If the complementary spanning tree is a **star** at c, let σ_T denote the sum of the three fixed edge indices incident to c. Then the tetrahedron period is strictly positive rational for every integer q≥max(q0,σ_T). In fact the same sufficient rationality condition applies at any one level with a three-valent star whose incident index sum is ≤q. It is not a necessary condition for rationality.

## Independent leaf-hub residue proof

Use a leaf a of T as wheel hub; let the rim order be (b,c,d), where b,d are the other leaves and c the center of T. In the repository radial-node convention set d_i=r_i−1 (rim radii) and c_i=Σ_{j≤i}(2p_j+r_{j−1}+r_j−2q) (cumulative centers, p_j the spoke indices). The repeated cotree is the triangle on leaves a,b,d. The two short intervals from rims bc,cd have fixed radii; their centers move by +1 and −1 respectively on each shift. The third interval from rim db stays centered while its radius grows. At any fixed q, the left endpoint of interval one minus the right endpoint of interval two is
  (c_1−d_1)−(c_2+d_2)
  = 2(q−(p_2+r_1+r_2)+1)
  = 2(q−σ_T+1).
For q≥σ_T this is positive, so the short intervals have no common node, and the full histogram has multiplicity at most 2 regardless of the third interval. In the exact K4 Laurent-pair wheel formula the only possible ζ3 term now comes from pole order 3 (a pair of double poles). Its coefficient contains M(h) at an integer shift |h|≤q−2, which is zero. Higher zeta channels are also absent because pole order is at most 3, and the K4 residue formula has only rational and ζ3 channels. Thus the period is rational; strict positivity follows from the original positive integral.

A second independent reduction uses the existing weighted star-to-triangle identity: if σ_T≤q, the transformed triangle terms arise with positive integer multinomial coefficients from the degree q−σ_T factor. Each transformed edge is parallel to the original opposite edge of the rim triangle. Integrating the three pairs gives rational beta factors, and the remaining one-loop triangle has a rational Dirichlet beta period. Positivity and original convergence justify these finite reductions with no subtraction.

## Complete fixed-ray finite-packet consequence

In any finite collection of endpoint-balanced strict K3,3+e separator rays, repeat one fixed cotree per ray and preserve endpoint balances. Each completed tetrahedron has an affine positive integer label vector continuing at all q, and the nontrivial slopes are exactly a cotree indicator: convergence forces all individual slopes to be 0 or 1, their sum is 3, and their three-edge complement must have cycle rank zero because its indices do not grow while q does. A connected 4-vertex spanning tree is either a path or a star.

- In the path-complement case, the finite-defect wheel bound from period_path_cotree_finite_family_eventual_obstruction.md shows the ζ3 slope is O(q^C·4^−q) while the actual positive period has qth-root limit 1, so the rational constant eventually becomes strictly positive.
- In the star-complement case, the present theorem says the slope is exactly zero after the fixed threshold and the period is already a positive rational.

Thus **with no path/star restriction**, every source ray eventually has strictly positive constant coefficient (product of its two factor constants and a positive gamma prefactor). The maximum of the finitely many individual thresholds is uniform for the prescribed packet; beyond it no nonnegative nonzero combination can cancel the rational constant. Hence no positive pure formal ζ3 or ζ3² isolation can persist indefinitely in any finite such fixed-ray packet. This does not apply to adaptive cotree changes, varying packets, or numerical arithmetic independence.

Exact wheel regression samples for three fixed star sums (3,4,5), including a q4 nonzero slope below threshold that vanishes at q5. This is illustration, not the proof:
```python

from wheel import integrate,indices
def run(a,q0):
 k0=sum(a[:3])
 for q in range(q0,max(q0+1,k0+2)):
  p=tuple(x+(q-q0)*(i>=3) for i,x in enumerate(a))
  z=integrate(p[:3],(p[3],p[5],p[4]),q)
  if q>=k0:assert set(z)=={0}
  print(q,k0,p,z)
run((1,1,1,1,1,1),2)
run((1,1,2,2,2,1),3)
run((1,2,2,2,1,1),3)

```
The graph reduction and wheel argument are standard tools used here to certify the gap closure; no priority assertion.