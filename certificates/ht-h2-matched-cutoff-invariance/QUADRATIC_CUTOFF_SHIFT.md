# No common nonzero quadratic kernel over all local cutoffs

At the fixed imaginary-detuning anchor A=1, E=1/2, take the transported slit branch in the exact normal variable Z=V/r. The verified degree-six numerator is nonzero on the V ray. In a small angular chart let c_0(Z) be the coefficient at r=0 of the smooth remaining density, including its coordinate Jacobian and the nonvanishing U/r factor, before introducing an auxiliary cutoff. Thus c_0 is nonzero in a neighborhood of Z=0. Write omega_0(Z) for the angular unit vector at r=0.

A smooth real Cartesian test with zero value and zero differential at the vertex has leading homogeneous quadratic q(X). Its order-two radial density coefficient with smooth angular cutoff chi is chi(Z)c_0(Z)q(omega_0(Z)). Denote by T_lambda the continued fixed-branch normal distribution |Z|^lambda Z^(-11/2). The difference between the |V| and |V/r| radial finite-part prescriptions on this local test is the linear functional
```
S_chi(q) = <T'_0, chi c_0 q(omega_0)> .
```
In particular, for a fixed cutoff, the real and imaginary parts give at most two independent real linear equations on the six-dimensional real space of quadratic polynomials. The kernel therefore has dimension at least four, not necessarily exactly four.

Conversely the intersection of these kernels over admissible cutoffs is zero. Take any nonzero q. Since q is homogeneous, vanishing on a spherical open set would make it vanish on the corresponding open cone and hence identically. Therefore, in any open transition patch allowed for varying the cutoff, we can choose a point where q(omega_0) is nonzero, also avoiding the slit, Z=0, and |Z|=1. Shrink an open ball about the point so that the ordinary off-zero integrand
```
c_0(Z) q(omega_0(Z)) log|Z| Z^(-11/2)
```
lies in a complex half-plane bounded away from its imaginary boundary after a fixed rotation. Choose a nonnegative smooth bump of positive integral supported in that ball. Start with a cutoff equal to one near Z=0 and strictly between zero and one on the ball. Adding a sufficiently small positive multiple of the bump is still admissible, and changes the functional by the ordinary integral against the bump. Its rotated real part is strictly nonzero. Hence at least one of the two admissible cutoffs gives a nonzero shift for q.

This is a statement about varying auxiliary cutoffs in a local component of the transported chart. It does not break partition-of-unity independence of a correctly assembled fixed-prescription global integral: the complementary chart or term changes at the same time. It gives no nonzero-shift claim for a specified fixed cutoff, the unmodified physical test, a fresh principal branch, or a full physical contour.

## Matched reflection normalization

Simultaneous split complement (x,y,z) -> (1-x,1-y,1-z) interchanges U and V. The corresponding signed numerator row permutation is (i,j,k,l,m,n,p,q,r,s) -> (l,m,n,i,j,k,q,p,r,s). A hash-pinned exact replay checks all 15,842 signed row coefficients unchanged, keeping the channel labels r,s fixed. The underlying real density is integrated with absolute Jacobian one; there is no extra minus sign from the determinant of the complement map. At a reflected edge, an edge-centered radial coordinate can be chosen identically by Euclidean norm, and a transported angular branch and cutoff can be chosen by pullback of the first edge.

Consequently, if regulators, contour branches and cutoffs are exchanged with the stars, the two related local contributions are equal for reflection-even tests, cancel for reflection-odd tests, and for general tests the sum is twice the first contribution evaluated on the reflection-even component (with its factor one-half in the even projection). In particular a symmetric test with equal prescribed common normalization has a factor two, not a cancellation. This argument does not identify a fresh principal branch with its transport, and keeping the same literal |V| rather than interchanging it with |U| on the other half is a different prescription.

Exact replay:
```sh
python ht-h2-reflected-row-replay.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv
```
