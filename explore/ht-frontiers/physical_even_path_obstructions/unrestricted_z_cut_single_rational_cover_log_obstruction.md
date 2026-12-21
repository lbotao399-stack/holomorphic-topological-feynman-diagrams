# The actual z-cut is not a rational-cover alphabet of algebraic-linear logarithms

This is a deliberately restricted corollary to the proved post-x,y ten-loop actual z variation in the [actual genus-two cut proof](unrestricted_post_xy_actual_z_cut_genus_two_letter.md). The cut has the form A(z)+B(z)log W(z), with A,B algebraic and B not identically zero, and W generating the explicit biquadratic genus-two field over C(z). We exclude all representations
```
C(t)+Σ_i C_i(t) log R_i(t)
```
with C,C_i algebraic (arbitrary finite extension), R_i rational functions in one common genus-zero parameter t, and z=φ(t) nonconstant rational. This does not exclude algebraic letters (the actual variation has one), multiple separate rational covers, general higher-weight/ nonlinear iterated-integral formulas, or say that the remaining definite z integral is non-MPL.

## Proof by invariant divisors

Divide the hypothetical identity by the nonzero algebraic B and subtract A/B. This would give
```
log W = U + Σ_i U_i log R_i
```
on a local analytic branch, with U,U_i still algebraic over C(t). Let L be a finite Galois extension of C(t) containing all these algebraic functions and W, and let X be its smooth compact curve. Removing constants among R_i costs only an additive algebraic term. Choose a maximal rationally independent subset of the integer divisor vectors div(R_i) on the t sphere. A rational relation among these vectors can be cleared to integers. The corresponding product of R_i then has zero divisor, hence is a nonzero constant meromorphic function on the sphere. On any chosen local branches its logarithmic relation is a constant (possibly differing by an integer multiple of 2πi). The dependence can therefore be removed, absorbing the relevant algebraic coefficient times that constant into U. We may assume the remaining divisor vectors independent over Q and also over C (they are integer vectors). Their pullbacks to X remain independent because for every original point, valuations at its inverse images are multiplied by positive integer ramification indices.

For each point P of X, analytically continue around a small positively oriented puncture loop, transporting it to the common base point. U and U_i are single-valued meromorphic on X, and the logarithm jumps are exactly 2πi times the corresponding integer valuations. The identity implies
```
ord_P W = Σ_i (ord_P R_i) U_i
```
as an identity of analytic germs. The coefficient matrix contains a full rank integer minor from the above independence. Solving these linear equations shows every U_i is actually a constant. This argument is unaffected by poles of an algebraic prefactor at P, since the loop itself lies in the punctured open curve and returns that prefactor as the same germ.

Differentiate on X and subtract the same identity after any σ∈Gal(L/C(t)). Since each R_i and every U_i is fixed, we obtain
```
d log(W/σW) = d(U−σU).
```
The right side has zero residues at all points of X. The left side's residues are exactly the integer divisor of W/σW, which must therefore vanish. A nowhere vanishing meromorphic function with zero divisor on a connected compact curve is constant, so W/σW must be constant for every σ.

But W cannot itself belong to C(t): together with z it generates a genus-two function field, and its inclusion in a rational function field would give a nonconstant map P¹→that genus-two curve, impossible by Riemann–Hurwitz. Some σ thus moves W. Since it fixes z, its image is one of the three nontrivial biquadratic conjugates determined by the explicit s1,s2 square roots. Flipping only s1 multiplies W by ((1−s1)/(1+s1))², and flipping only s2 likewise multiplies W by a nonconstant square in s2 (with inverse orientation). Flipping both sends W to W^−1. Each ratio is nonconstant because s1,s2 and W are nonconstant, and stays so after finite extension. This contradicts the zero-divisor conclusion and proves the claim.

No assumption about numerical values of the logarithms or branch constants is used; the obstruction comes from actual residue-supported monodromy and divisors of an exact algebraic letter.
