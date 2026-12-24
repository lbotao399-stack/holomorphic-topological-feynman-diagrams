# First nonhorizontal shell in the infinite odd-index fourth-jet family

Use the full normalized scalar contrast C_D with fixed D and algebraic local source shape from hepp_HT_torus_infinite_odd_index_S4_exceptional_family.md. Remove the **complete horizontal reciprocal contribution**, not just its leading harmonic or Taylor coefficients. The resulting first sector is nonzero at every odd D≥7, at power 5/2. Its sign is negative for D=13,15,17,27,39 and positive at every other odd D≥7. These are signed relative coefficients of this scalar contrast, not arbitrary Ward observables.

Let S=2B−A, r=A/B, τ=S/D. The reciprocal vector at integer label (p,q) is `(p−q(A−τ)/(2τ),q/τ)`. For q=1 put 
\[
 w=\frac{rD}{2(2-r)}-\frac12,\quad p=\operatorname{nearestInteger}(w),\quad u=p-w,\quad lambda_D=\sqrt{(D/S)^2+u^2}.
\]
The cubic of r is irreducible modulo 43 (explicit reduction test below), hence r and w are irrational and the nearest integer is unique. All |q|≥2 have length at least 2D/S, strictly above λ_D, and at |q|=1 the other integer choices have strictly larger length. Thus this pair is the unique shortest in the nonhorizontal support, whether or not its length is smaller than the second horizontal harmonic. Since 44<S²<49, fixed D≥15 makes λ_D>2; exact intervals check λ_D<2 for D=7,9,11,13. No finite collection of horizontal harmonics is silently substituted for the full horizontal subtraction.

Write z=uS/D. The integer longitudinal projections along the chosen frequency are n=2p+1<0, j=p+(D+1)/2. They are nonzero with |n|<j: n+j≥D(1+r)/(2-r)−3/2>0 already at D=7, and p≤−1 because w<−1/2. Thus no resonant formula is needed. The homogeneous prescribed-pairing S2 formula can be evaluated after dividing the whole frequency frame by its positive vertical coordinate D/S, without changing S2: its numerator and denominator each have degree four in the frame entries. The resulting frame entries are
`n0=A+2z, j0=B+z, a0=−2+Az, b0=−1+Bz`.
Their determinant a0*j0−b0*n0 is −S(1+z²)<0. The exact signed coefficient is
\[
 S_{2,D}=\frac{2P(n_0,j_0,a_0,b_0)}{27(j_0-n_0)^2(a_0j_0-b_0n_0)},
\]
with the explicit homogeneous P in the checker. The finite exact interval comparison on D=7,9,…,73 finds P>0 precisely at the five stated negative indices. For all D≥75, use |z|<7/(2D)≤7/150; a single rational coefficient-majorant inequality proves P<0 throughout that interval. This is an analytic infinite closure, not a finite scan of large indices. No zero coefficients occur.

By the previously established modewise actual-minus-real-Laplace subtraction and strict-gap residue control, applied to the surviving nonhorizontal lattice modes at this fixed Gram, if H_D denotes the complete horizontal contribution then
\[
 C_D(ρ)-H_D(ρ)=\frac{π S_{2,D}}{4\sqrt{\lambda_D}}ρ^{5/2}e^{-2π\lambda_D/ρ}(1+O_D(ρ)).
\]
The exact mechanism is different from the horizontal first shell's fourth jet. No uniform asymptotic claim is made when D varies with ρ. The homogeneous coefficient normalization and cut matching are those of hepp_HT_torus_arbitrary_primitive_sources_generic_first_prefactors.md; an unnormalized torus volume factor is not included.

## Exact replay

Run `python hepp_HT_torus_infinite_odd_index_first_nonhorizontal_signed_shell_replay.py` from this directory.
