# The highest possible ordinary-weight component is one-dimensional for independent-star scalar graphs

Consider a convergent scalar graph with three hubs, N independent leaves, and optional fixed hub-only edges, in the established regime in which each integrated integer-power star is rational in A,B,s times a linear expression in the Bloch–Wigner F and X=log A,Y=log B. Set A=|z|², B=|1−z|², s=z−z̄, and F=4iD(z). For simple-pole functionals write A₀[P]=∫ P d²z/(π z z̄), A₁[P]=∫ P d²z/[π(z−1)(z̄−1)], and M[P]=∫ P d²z/[πz(z̄−1)], using the established finite-part prescription where required. Then the **formal top ordinary weight 2N+1** of the graph lies in one explicit rational ray. It can vanish. For even N≥2 the ray is A₀[F^N]. For odd N≥3 the ray is
```
E_N = A₀[F^(N−1)(X²/2−Y²)].
```
This does not bound the arithmetic dimensions of lower weights and does not evaluate the universal s^{-2} moments, which reach at most weight 2N.

## Weight separation

Assign grade 2 to F, grade 1 to X,Y. Each leaf contributes grade at most 2, so the sole possible grade-2N input is a rational multiple of F^N, with rational factors having poles at z,b=0,1 and z=b. Hub-only edges do not change this. In the plane recurrence, rational partial fraction and reflection preserve grade, whereas differentiation of a transcendental factor lowers grade by one. Ordinary higher powers of coordinate poles lower grade upon taking a rational primitive. A higher diagonal power lowers grade upon integration by parts in z; if the pole order is one there is instead the tangent primitive described below. Rational circular-boundary terms cannot reach positive top weight (the local F,X,Y logarithmic power series have rational coefficients at 0,1,∞ in this convention). The diagonal uniform universal functional has weight at most 2N in this family. Consequently the only possible contributors to ordinary weight 2N+1 come from rational simple coordinate poles at grade 2N and grade-preserving processing of a first-order diagonal pole. The ordinary simple-pole Fourier theorem gives weight grade+1 for the corresponding homogeneous words.

## Even N

Conjugation and z↦1−z express all ordinary two-coordinate simple poles of F^N by A₀ and M, with A₁=A₀. Under inversion z↦1/z the measure-weighted density of M transforms into A₀−M, while F^N is unchanged. Thus M[F^N]=A₀[F^N]/2. For a first-order diagonal pole, the combination F^N/s is odd under z↔z̄, so only the antisymmetric rational numerator contributes. Its difference quotient by s has no remaining diagonal pole; partial fraction followed by rational primitives reduces its top part to the same pole types. This proves the even ray.

## Odd N

The same-pole simple-coordinate integrals of F^N vanish by conjugation. For the mixed one, use derivative identities
```
∂_z F = X/(z−1)−Y/z,
∂_{z̄} F = −X/(z̄−1)+Y/z̄.
```
The integrated total derivative ∂_{z̄}(F^N Y/z) has zero circular boundary: F vanishes to first order times logs at 0 and 1, and decays by inversion at infinity. Hence
```
M[F^N] = N M[F^(N−1)XY] − N A₀[F^(N−1)Y²].
```
For even F-power n=N−1, the quadratic identities from inversion, reflection and conjugation give
```
A₀[F^n XY] = A₀[F^n X²]/2,
M[F^n XY] = 3 A₀[F^n X²]/4 − A₀[F^n Y²]/2.
```
Therefore M[F^N]=(3N/2) E_N.

For a first-order diagonal pole F^N c(z̄)/s, partial fraction the rational c over the two hubs. Polynomial parts or higher powers admit rational tangent primitives and lower grade; only c(z̄)=1/z̄ or 1/(z̄−1) have logarithmic primitives. For the first, denote the functional by S₀. Since F^N/s is even under conjugation, the sum of derivatives of X yields twice S₀ in the integrated tangent derivative of F^N X/s. The derivative (∂_z+∂_{z̄})F equals s[−X/((z−1)(z̄−1))+Y/(zz̄)], and the derivative of s is zero. Thus
```
S₀ = (N/2)( A₁[F^(N−1)X²]−A₀[F^(N−1)XY]) = −(N/2) E_N.
```
The tangent differentiation has no flux through the horizontal regulator boundaries, and the same endpoint estimates kill circular boundary pieces. The second hub case is −S₀ by reflection. This proves the odd ray.

## Checks and scope

For N=7 the full q5 K3,7 example has leading coefficient E₇/5760 with exact ordinary word and primitive certificates. Other checked seven-star scalar periods at q4, q5 and q6 have leading weight15 proportional to it or zero. This theorem explains why looking only at the leading weight15 in those graphs cannot reach the second available quadratic same-pole primitive direction; seeing lower weight or leaving the seven-star class may still do so. The q4 K3,7 weight13 graph is an example of a lower-weight new primitive, which does not conflict with the top-weight ray. The theorem is analytical and does not use the external numerical Hoffman theorem except when interpreting explicit ordinary coordinates as numerical algebraic independence. It is not a claim about arbitrary Feynman diagram top weights outside the independent-star reduction.

Finite checks at seven stars agree with the stated upper ray, including [the complete strict q=5 graph](period_q5_K37_full_hubs_weight15.md).

## Exact coefficient by three local coordinate residues

Write R(z,b) for the coefficient of F^N in the plane normalization, and r00,r11,r01 for the iterated rational residues Res_{b=b0} Res_{z=a0} R at corresponding (a0,b0). These are residues of the top rational density only, before inserting F^N. Then the scalar coefficient of the stated ray is

- even N: r00+r11+r01;
- odd N: N(r00−r11+3r01).

To check this, first partial-fraction R in z. The ordinary simple-coordinate contributions are the double residues; conjugate mixed poles combine using R(b,z)=(−1)^N R(z,b), so their contribution is r01 in the even case (M is half A0) and 3N r01 in the odd case (M[F^N]=(3N/2)E_N). At a common corner a, the only local terms relevant to the double residues and the first-order diagonal term have homogeneous degree −2. In coordinates b−a=v, z−a=vt they are v^−2 h(t). The only poles of h(t)dt are t=0,1,∞. Exchange z,b sends this differential under t↦1/t to its negative in the even case, forcing its residue at the fixed t=1 to be zero. For odd N the differential is invariant under inversion, so the t=0 and infinity residues agree, and the t=1 residue is −2 times that at t=0. As the simple diagonal ray coefficients are −N/2 at a=0 and +N/2 at a=1, the signs give precisely the odd formula. This constructs a rapid finite local certificate, no full lower-weight recurrence needed.

For an explicit actual N=8 application, see `period_eight_star_top_ordinary_weight17.md`. Its top rational density admits one-line corner residues, and charge-compatible graph rotations provide independent zero controls.
