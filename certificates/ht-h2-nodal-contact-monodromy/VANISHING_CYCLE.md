# The colliding-cycle period and dual monodromy at A=1

Fix E=1/2 and the stipulated local vertical description. This statement is about periods on the auxiliary compact double covers, not the marked positive-real contact arcs. A continued cycle enclosing the colliding branch pair is different from those marked paths.

## Fixing the normalization sheet and period sign

At A=1 use the normalized conics y_e²=Q_e(t) of the anchor and the positive-real lifts with Re y_e>0>Im y_e. To continue that lift from t=1 towards t=i, take t=exp(i theta), 0<=theta<=pi/2. In the anchor convention
```
Q_e(t)/t = e 3 sqrt(2) cos(theta) - 2 i (1+sin(theta)).
```
Hence W_e=Q_e/(4t) remains in the lower half-plane throughout, without crossing a prescribed slit there. The lift y_e=2 sqrt(t) sqrt(W_e), with sqrt(t)=exp(i theta/2) and continued lower-half sqrt(W_e), ends at y_e(i)=+2. This fixes the normalized point above i that is reached from the marked sheet by this explicit path. Use a small positively oriented t circle around i, accessed from this approach and containing both colliding P roots at nearby A but no Q root. Its lift closes because the enclosed number of simple branch roots is two. With the chosen sign it converges to the positively oriented circle about the normalized point (i,+2), not its opposite-sheet partner.

Let M be the compatible Euler master at T=-i/2. In the A=1 Hermite normalization put
```
p0 = sqrt(2)[10278104829/12578413021757440
                + (224971654823/264146673456906240)i],
q0 = -sqrt(2)(10158872313+24365829091 i)/17609778230460416,
g = -8^7 sqrt(32)/3.
```
The exact scaled t=i residues on the + side are p0,q0; on the - side they are their negatives, while the contour scalar also changes sign. Therefore for either side the residue of the combined contact differential divided by pi is
```
g (p0+q0 M).
```
The limiting positive lifted-cycle period of that differential divided by pi is exactly 2 pi i g(p0+q0 M). For the full differential restore the additional factor pi. The nonzero result is exact because q0 is nonzero and the compatible master is transcendental by the nonzero algebraic logarithm argument already established. Reversing orientation or moving to the opposite normalized sheet reverses the sign. The limiting statement follows by uniform convergence of the transported differential in the fixed t-circle parametrization away from the colliding poles; it is not an exchange of limits at the moving branch roots themselves.

## Local monodromy of the dual cycle

For A complex near one and E fixed, the first quadratic discriminant 8(1-A²) has a simple zero at A=1, and the other two roots stay simple and away. Thus the compact double cover has one ordinary nodal degeneration. Equivalently, upon translation to the midpoint of the two roots and dividing out the locally nonvanishing second quadratic by its analytic square root, its local equation has the form y_loc²=x_loc²-s(A), where s has a simple zero. The two factors y_loc+x_loc and y_loc-x_loc give the ordinary nodal smoothing. One circuit of A about one is one Picard--Lefschetz twist, not its square.

In compact homology the oriented vanishing cycle delta is fixed; a dual cycle with algebraic intersection one is sent to itself plus or minus delta (the sign depends on the orientation convention). One can choose dual cycles avoiding the meromorphic poles at every nonzero deformation. If lifting the homology relation to the punctured curve additionally adds small pole meridians, their periods are zero: the actual differential is second kind at the separated simple branch roots, and there are no other residues. The common sheet-normalization factor and fixed E master are single-valued in a small A-disc, so the dual period acquires the corresponding nonzero delta period for sufficiently small nonzero deformation. This proves nontrivial local monodromy of that auxiliary dual period. It neither gives a complete dual asymptotic expansion nor implies monodromy of the marked contact, whose two fixed positive arcs were independently shown holomorphic through A=1. No physical contour or arithmetic class of a definite marked value is asserted.
