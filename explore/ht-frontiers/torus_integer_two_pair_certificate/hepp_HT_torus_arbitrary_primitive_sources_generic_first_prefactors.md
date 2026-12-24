# Generic first physical prefactors for arbitrary primitive sources, including repeated integer labels

Use the same paired scalar two-source torus kernel as in hepp_HT_torus_general_primitive_sources_exact_action_gap.md, with independent primitive integer \(a,b\), arbitrary real \(d\ne0\), and the same real physical-minus-specified-Laplace average. No reflection assumption is made. Fix an open SPD chamber in which one unoriented reciprocal pair k is uniquely shortest. The pointwise reflection counterexamples on proper subvarieties are not contradicted.

Normalize the reciprocal length \(\lambda\) to one when computing relative Watson coefficients, with frame coordinates \(a=(n,A), b=(j,B), d=(D,E)\); take source covector pairings \(\alpha=d\cdot a,\beta=d\cdot b\), not both zero. For repeated or zero labels reorient and, if necessary, exchange sources so the labels become one of (1,1),(1,−1),(1,0) after division of both source vectors by the actual nonzero integer common magnitude N; multiply the frame covector by N to preserve \(\alpha,\beta\). A,B in the repeated-label formulas mean these additionally normalized transverse components. The exact endpoint formulas hold for every positive integer N by keeping \(K'=2\pi N\) until the end; all the first coefficients displayed below are independent of K′. This argument does not substitute noninteger squared phases into a physical vertex.

**Generic classification within each unique-shortest chamber.**
* Equal nonzero labels: generically the first term is at physical power \(\rho^{3/2}\) with relative coefficient
\[
S_1=-2(\alpha+\beta)/9+\frac{8(\alpha-\beta)(A+B)}{9(A-B)} .
\]
In the actual contrast the signed prefactor in front of \(\rho^{3/2}e^{-2\pi\lambda/\rho}\) is \((\pi^2\sqrt\lambda/2)S_1\).
* Opposite nonzero labels: \(S_1=0\) identically, and generically \(S_2\ne0\), with
\[
 S_2=\frac{(\alpha+\beta)[28-(A-B)^2]+4(\alpha-\beta)(A+B)(A-B)}{18}.
\]
* One zero label, say b has zero projection: \(S_1=0\) identically and the generic second coefficient is
\[
 S_2=\frac{2}{27}\left[
 \alpha(9A^2+6AB-15B^2-19)+
 \beta(-15A^2+6AB+9B^2+9+52A/B)\right].
\]
Here \(B\ne0\) by source independence.
* Distinct nonzero absolute labels: \(S_1=0\) by the two distinct-node phase identities. In this case keep the actual normalized-frame integer labels n,j without N rescaling. Let \(P(n,j,A,B)\) be the exact cubic in hepp_HT_torus_possible_larger_action_exact_audit.md. Then
\[
S_2=\frac{2[\alpha P(j,n,B,A)-\beta P(n,j,A,B)]}
           {27(j-n)^2(Aj-Bn)}.
\]
This follows by decomposing d into the two covectors with pairings (0,−1), (−1,0) and preserving the determinant sign under source exchange.

In the last three cases the signed physical prefactor is \(\pi S_2/(4\sqrt\lambda)\) multiplying \(\rho^{5/2}e^{-2\pi\lambda/\rho}\). Both labels cannot vanish by independence. There is no \(\rho^{1/2}\) term: distinct nodes give zero phase average exactly, and one repeated edge gives a purely imaginary unweighted normalized moment at the nonzero integer difference, removed by the sign/inversion average. The second circle sector only starts at \(\rho^{5/2}\).

## Why the generic claims are genuine, not observed signs

As the normalized shape varies within such a chamber, A,B vary over an open subset: their frame columns determine the normalized Gram of the two independent sources, with nonsingular transversal determinant. The displayed leading function cannot vanish identically for any nonzero d. On the equal-label curve the independent constant and transverse ratio force \(\alpha+\beta=\alpha-\beta=0\); the same argument applies to the independent monomials in the opposite-label case. In the zero-b case the A² and B² coefficients form a nonsingular matrix in \((\alpha,\beta)\) (determinant −144). In the distinct case the A³ and B³ coefficients of its cleared numerator, as linear forms in \((\alpha,\beta)\), have determinant \(144nj\ne0\). Thus all excluded leading-cancellation loci are proper real algebraic sets in their respective frames. This does not rule out a higher physical cancellation on a proper tuned locus, including the known reflection examples.

## Nonreflection examples with non-unit resonant labels

At physical Gram \(\mathrm{diag}(1,1/4)\) horizontal \(k=(1,0)\) is uniquely shortest with \(\lambda=1\).
* \(a=(3,1), b=(3,2), d=(1,0)\) are an index-three source basis with unequal source norms, \(n=j=3\), and \(\alpha=\beta=3\). The first coefficient is \(S_1=-4/3\), giving physical prefactor \(-2\pi^2/3\) at power \(\rho^{3/2}\).
* \(a=(3,1), b=(-3,2), d=(1,1)\) have determinant 9 and unequal norms, \(n=-j=3\), and \((\alpha,\beta)=(4,-1)\). The additional normalization gives \(A=1/6,B=1/3\); the first surviving \(S_2=329/72\), so the physical prefactor is \(329\pi/288\) at power \(\rho^{5/2}\).

Both demonstrate effects not limited to unit resonant labels or reflection-odd covectors. The exact null massless product identity and angular Abel-center matching extend unchanged to this paired scalar kernel: near-positive nonperpendicular cuts are uniformly separated by their nonzero integer projections; primitive perpendicular branches have the same threshold ratios as in the fixed source proofs; their fixed contour averages generate the exact subtraction. If source norms tie, the two perpendicular branches cancel before continuation because \(\eta_i p_i\) is the same positive number and the corresponding partial-fraction amplitudes have opposite weighted numerators, independently of d. These facts allow the local signed Watson values to transfer to the full real contrast when a unique shell is strictly shortest and its selected jet is nonzero.

## Exact repeated-edge replay

For repeated labels use the one-dimensional beta-density reduction with the singleton weight z. Its finite integration-by-parts endpoint series is evaluated at a nonzero integer frequency difference. For the distinct group use the differentiated simplex divided difference. The replay derives the jets directly from the exact cubic residue multiplier plus the m2 simple term rather than extrapolating a distinct-label formula through collision.

Standalone [exact replay](hepp_HT_torus_arbitrary_primitive_sources_generic_first_prefactors_replay.py).