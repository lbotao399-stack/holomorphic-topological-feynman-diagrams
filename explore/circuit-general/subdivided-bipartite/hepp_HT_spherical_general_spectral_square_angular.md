# General scalar spectral square and exact angular coefficients on the round sphere

Use the unit round S²×circle and the t-independent normal source V=(b_0+b(z))dt times a scalar color generator, where b_0 is constant and b(z) a real smooth perturbation profile. The gauge primitive f(z) is real. This concerns the coefficient first in b(z), with optional finite b_0 dressing, in the actual directed pointwise bulk Ward variation. The harmonic term is zero by the circle-zero rule. The results below allow arbitrary real angular profiles, not just the zonal example, and make no anomaly claim.

## Operator square, strict sign, and bilinear form

At fixed k≠0 set m=k²+b_0 q k for charge q and assume b_0 small enough that m>0. Let G_j=(Δ_j+m)^(-1) on spatial Dolbeault degree j=0,1. Define X_b=[Q_Σ,M_b]=bar∂b∧, a map from scalar functions to (0,1)-forms, and similarly X_f. The temporal exterior-degree splitting used in the unit-sphere calculation gives, after removing the common ik and color factors, the trace
Tr_0(Q^* G_1 X_b G_0 M_f^(0) − Q^* G_1 M_f^(1) G_1 X_b).
Here superscript (j) means that the same scalar f multiplies the degree-j complex. Cyclically rotate the first term and commute Q^* through the matching resolvents in the second:
the bracket is exactly Tr_0[G_0(M_f^(0)Q^*−Q^*M_f^(1))G_1 X_b]=Tr_0(G_0 X_f† G_1 X_b).
For real f the parenthesis is X_f† by the scalar Leibniz rule. Thus this is the Hilbert–Schmidt inner product of G_1^(1/2)X_bG_0^(1/2) against the analogous f operator. The product is Hilbert–Schmidt because each half resolvent lies in S⁴ in spatial dimension two and X is bounded. The same formula applies at finite common heat cutoffs, with positive matching spectral weights w/(1+b_0 q k w), w(a)=∫_ε^L exp(−ta)dt as in the unit-sphere note: Q^* still intertwines them. No neglect of a harmonic form mode was needed for this operator identity.

For f=b=Y any nonconstant real smooth profile, the square F_Y(m) is strictly positive and strictly decreasing in m>0. Indeed in spectral resolutions each term is |X_Y,ij|²/[(L_i+m)(L_j+m)]; at least one is nonzero because a real nonconstant function cannot have bar∂Y=0 on the connected compact sphere. Each nonzero term has strictly negative derivative. For a single nonzero charge this gives strict sign of the paired k and −k contribution whenever b_0≠0 in the small denominator-safe range, since the two arguments of F_Y differ by 2b_0 q k. In the earlier convention the response is −i q² Σ_k k F_Y(k²+b_0 q k), times the small perturbation coefficient and common κ. The first coefficient in b_0 is i q³ S_Y with S_Y=−Σ_(k≠0)k² F_Y′(k²)>0. A multiplet can cancel by color; no strict sign is claimed then. The upper harmonic term is still zero by the circle-zero normal-degree argument.

## Exact degree diagonalization and angular entries

Use normalized spherical area dΩ/(4π) and harmonics Y_LM orthonormal in this measure. The Gram form above is invariant under SO(3) because the Dolbeault operator, metric and resolvents are equivariant. Scalar harmonic degrees are irreducible, inequivalent, and multiplicity one. Thus the cross form is diagonal by L and M, with the same scalar F_L(m) for each M of degree L. For a real smooth profile Y, F_Y=Σ_(L,M)|Y_LM coefficient|² F_L. This diagonalization also holds for the m derivative and the paired-response bilinear.

Here is a computable exact formula. Put L_l=l(l+1) and index the (0,1) eigenbasis by positive degree l≥1 (sphere has no harmonic (0,1)). The scalar index j ranges j≥0. For any normalized Y_LM with L≥1,
F_L(m)=Σ_(l≥1,j≥0) A^L_(l j)/[(L_l+m)(L_j+m)],
A^L_(l j)=L(L+1)(2l+1)(2j+1) · ( l  L  j ; 1  −1  0 )².
The parentheses are the Wigner 3j symbol with the displayed magnetic row; changing the overall spin sign does not change its square. The entry is zero unless |l−j|≤L≤l+j. To derive, write QY_LM/√(L(L+1)) and the output form basis as normalized spin-weight-one harmonics (using the opposite sign convention gives the same square). The spin-weighted triple product with scalar Y_jn is the product of the spin 3j and magnetic 3j times sqrt((2l+1)(2L+1)(2j+1)) in normalized area. Squaring and summing output m and input n at fixed M, magnetic Clebsch–Gordan orthogonality gives 1/(2L+1); this leaves the displayed coefficient. Equivalently the triple formula follows by decomposing two normalized Wigner matrix coefficients on SO(3); the total spin weights sum to zero so the fiber integral reduces to sphere integration. All factorials involve integer angular indices; the Racah expression is a square root of a rational times a finite rational sum, so the squared entries are nonnegative rationals.

Independent row/column constraints follow immediately from the pointwise spherical addition theorem: the summed squared norm of orthonormal forms at degree l is 2l+1 in normalized area, and the summed squared norm of scalar harmonics of degree j is 2j+1. Therefore Σ_j A^L_(lj)=(2l+1)L(L+1), and Σ_l A^L_(lj)=(2j+1)L(L+1). These identities also verify the zero mode column. For L=1 the entries at (l,l), (l,l−1), (l,l+1) are respectively 2l+1,l+1,l, reproducing THREE times the previous Y=cos θ answer because its norm squared is 1/3. For L=2 the l=1 row at j=1,2,3 is (27/5,9,18/5), and l=2 row at j=0,…,4 is (6,3,15/7,12,48/7). The independent exact SymPy replay below verifies these rows and representative addition identities.

## Uniform bounds and flat torus comparison

From g_i²g_j+g_i g_j²≤g_i³+g_j³ and the row/column identities,
−F′_L(m)≤L(L+1)[Tr(G_1³)+Tr(G_0³)]≤L(L+1)[3/(2m²)+1/m³] for m≥1.
The last inequality is the same monotone comparison with adjacent intervals L_l−L_(l−1)=2l as in the zonal proof. This gives an explicit summable k-tail after multiplying by k². For exact finite angular truncation, when l>N≥L the triangle bound gives j≥l−L. Bounding each differentiated denominator by 2/(L_(l−L)+m)³ and using the row sum yields the tail bound L(L+1)(2L+3)/[2(L_(N−L)+m)²]. All these bounds are unaffected by replacing resolvent weights with the finite heat weights (and their b_0 derivatives have the same domination). Thus one can compute any fixed degree coefficient by rational angular sums with rigorous tails.

On a flat complex torus the identical Gram identity holds even though its harmonic (0,1) mode is present: the operator proof never dropped it. Translation invariance diagonalizes by Fourier covector instead of angular degree. For the normalized spatial mode e^(ipz) the eigenvalue of the square is |p|² Σ_k [ (|k|²+m)(|k+p|²+m) ]^(-1), with spatial reciprocal-lattice k and the same metric/Laplacian normalization. The p=0 mode is zero. Hence the strict spectral-square sign for real equal profiles is shared by the sphere and the flat torus; their angular/momentum denominators and harmonic spectra differ, not the positive Gram mechanism. This does not establish a statement for unrelated BV vertices or a gauge anomaly.

## Exact angular coefficient replay

```python
from sympy.physics.wigner import wigner_3j

def A(k, l, j):
    return k*(k+1)*(2*l+1)*(2*j+1)*wigner_3j(l,k,j,1,-1,0)**2

for l in range(1,8):
    assert [A(1,l,j) for j in [l-1,l,l+1]] == [l+1,2*l+1,l]
for k in range(1,5):
    for l in range(1,8):
        assert sum(A(k,l,j) for j in range(abs(k-l),k+l+1)) == (2*l+1)*k*(k+1)
    for j in range(0,8):
        assert sum(A(k,l,j) for l in range(max(1,abs(k-j)),k+j+1)) == (2*j+1)*k*(k+1)
print([A(2,1,j) for j in range(1,4)], [A(2,2,j) for j in range(5)])
```
