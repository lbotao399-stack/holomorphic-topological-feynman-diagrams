# Exact angular-edge signs and a separated-telescoper obstruction

For the reciprocal endpoint J(0), write the signed density as sqrt(∏u_i) H(u) in rational Perron coordinates, with H continuous and real analytic on the compact simplex. Signs on faces below refer to H, the stripped radial residue, because the actual square-root-weighted density vanishes there.

Apply the exact univariate determinant-cleared radial Taylor reconstruction to each of the six edges. On the three edges with u0=0 (between e1,e2,e3), every coefficient of the degree-72 sign polynomial is strictly negative; hence H is positive along each entire closed edge. On the other three edges with ratio u=(T,0,0,1), (T,1,0,0), or (T,0,1,0) and subsequent normalization, there is exactly one positive simple root by Descartes and endpoint signs. Exact brackets respectively are (349/1024,175/512), (1/512,3/1024), and (0,1/1024); H is positive before and negative after each root as the direction approaches e0. The angular directions here are all in the fixed protected source.

In full projective ratios u=(1,T,W,Z)/(1+T+W+Z), the signed density relative to dT dW dZ is sqrt(T W Z) H(u)/(1+T+W+Z)^6. Fix any one integration ratio X among T,W,Z, let a different ratio Y tend to +infinity, and hold the remaining ratio Z0>0 fixed. Scaling X=Y x, then compactifying x=t/(1−t), gives the exact conditional asymptotic
∫_0^∞ [signed density] dX = sqrt(Z0) Y^(-4) (K_{X,Y}+O(1/Y)).
The leading coefficient is the integral of H along the corresponding u0=0 edge, oriented so that X's fraction is t, with positive Jacobi weight t^(1/2)(1−t)^(7/2). Uniform holomorphy of H at the closed simplex makes the bracket analytic in 1/Y; the leading edge has positive H, so K_{X,Y}>0. This works for all six ordered choices and yields full conditional positivity for sufficiently large Y at fixed Z0. Reversing X and Y changes the Jacobi weight orientation and need not give the same constant, but does not change positivity.

Consequently no representation of this nonzero signed density as a **single** derivative ∂_X G with equal or zero endpoint flux for every fixed pair of other ratios can hold in any of these three projective directions: such a representation would force all corresponding full conditional integrals to vanish. Likewise a fiber-preserving measure pairing cannot turn every conditional integral nonpositive. This is an obstruction to separated telescoping/pairing in this particular chart, not to general multi-coordinate integration by parts, vector-field divergences, cancellations between fibers, or a total integral sign. No total J(0) sign is inferred.

## Exact cancellation and an obstruction to plain symmetrization

Exchanging the second and third coordinates preserves the simplex measure, including the symmetric square-root weight. The coordinate box of half-width 10^-6 about (1,1000,1,1)/1003 is strictly positive. Its mirrored box about (1,1,1000,1)/1003 is strictly negative; their paired normalized densities sum to less than -7×10^13 throughout the first box. Their combined actual signed mass is less than -0.00057. This is a local pairing, not a proof on the complement.

Averaging the signed integrand over every coordinate permutation does not have one sign. At the four distinct permutations of (1000,1,1,1)/1003, the stripped sum is below -1.5×10^19. For the analogous orbit of (2000,1,1,1)/2003 the sum is above 2.3×10^19. The common square-root weight is positive on either orbit. The inequalities use exact rational radial series and outward square-root arithmetic. They exclude a simple pointwise sign proof by unweighted permutation averaging, not weighted or nonlocal cancellations.

## Reproduce

Use the authenticated inputs identified by [the global W-sheet certificate](J0_GLOBAL_W_SHEET_SIGN_BRANCH.md). Each linked checker uses Python 3 with SymPy; pass the affine JSON, layer manifest and pinned signed generator as positional arguments and the verified signed U stream on standard input. The input extracts are not redistributed. The edge, paired patch, and permutation checkers each passed independent cold replay.
- [check-J0-all-six-edges.py](check-J0-all-six-edges.py)
- [check-J0-paired-patches.py](check-J0-paired-patches.py)
- [check-J0-permutation-average-mixed.py](check-J0-permutation-average-mixed.py)
