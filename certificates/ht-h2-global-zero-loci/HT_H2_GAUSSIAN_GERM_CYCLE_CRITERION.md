# What would identify the Gaussian continuation with a split-cube prescription?

## Analytic germ, path, and cycle

A registered positive-definite real Gaussian determines an analytic germ, with the positive choice of square root of its determinant on that real domain. It does not by itself determine a boundary value at complex parameters reached along unspecified paths. To compare it to a split-cube calculation, specify the path in the complex parameter space and a transported relative integration cycle, including its boundary conditions at finite faces and at infinity. A lateral prescription must be explicit if the path approaches a pinch or a degenerating face.

A sufficient identification argument would establish equality of the regulated split reduction with the Gaussian germ on an open set of the original real parameters, hence equality of their holomorphic germs by uniqueness on a totally real open set. It would then prove that both constructions are compatible with continuation along the same path and relative cycle, with the same regulator, transported logarithm, and permissible cutoff removal. The transported branch-line pairing must match on normal-chart overlaps, including the joint-edge contribution. Equality along the continuation then follows by uniqueness. Matching a pointwise phase of the determinant away from the exceptional face is not a substitute for a contour or limit argument.

## An exact moving zero at imaginary detuning

Keep epsilon>0 fixed and set w=u+i v with -1<v<1. For a=i+w and T=-i epsilon(1+w²), on the real split edge x=z=0 one has identically U=0 and
```
V = T+(a-T)y.
```
The factorization T/a=-epsilon(1+i w) yields its zero
```
y_*(u,v)=epsilon(1-v+i u)/(1+epsilon(1-v+i u)),
Im y_*(u,v)=epsilon u/[(1+epsilon(1-v))²+epsilon² u²].
```
Thus, at fixed v, the V zero approaches the real edge from opposite complex sides as u tends to zero through opposite signs. At u=0 it lies at y=epsilon(1-v)/(1+epsilon(1-v)), strictly inside the edge. This is precisely the finite-epsilon joint zero in the local imaginary-ray calculation, not a regulator-free approximation. The opposite lateral zero locations do not by themselves specify how the relative cycle bypasses that face, nor do they select a vertical or horizontal slit. The exact joint-chart divergence obstructs a common ordinary absolute majorant when attempting to take the naive unregularized real-cube limit to that point. It does not rule out a transported or renormalized lateral limit constructed by a separate argument.

The two prescribed slit pairings have different residues at the checked anchor, so they cannot both be the same transported symmetric meromorphic family there. If that physical family were separately proved regular at the anchor with the identical regulator, the horizontal prescription would be excluded by its nonzero pole, but vertical equivalence would still require equality of cycles and finite parts. No such physical regularity or equivalence follows from the moving-zero identity alone.
