# Sixth relative jet revives the non-60° hexagonal shortest action

Use the reflection-odd, equal-norm primitive-source hexagonal fixture of hepp_HT_torus_reflection_nonsymmetric_hex_fourth_jet_zero.md:
\[
u=(1,0),\qquad v=(3,14),\qquad
a=(4,7),\quad b=(1,-7),\quad d=(0,1),\qquad
L=\begin{pmatrix}\sqrt3&-3\sqrt3/14\\0&1/14\end{pmatrix}.
\]
The orthonormal sources are \((5\sqrt3/2,\pm1/2)\), not matched modulo the hexagonal source rotation. The geometric shortest reciprocal shell consists of three unmatched pairs, represented in eigen-coordinates by (1,3), (4,−2), (5,1), of common \(\lambda=\sqrt{28/3}\). This is an exact fixed-shape result in the generalized scalar paired kernel, not a claim about general source choices or an undeformed BV vertex.

**Result:** the exact signed S₂,S₃,S₄,S₅ sums vanish. The exact signed relative sixth Watson sum instead equals
\[
S_6^{\mathrm{shell}}=-1566924800\,K^4/27,\qquad K=2\pi .
\]
Consequently the actual physical-minus-prescribed-real-Laplace contrast has
\[
C(\rho;Q)=-\frac{391731200\pi}{27\lambda^{9/2}}\,
         \rho^{13/2}e^{-2\pi\lambda/\rho}(1+O(\rho)).
\]
The fixed geometric action survives despite four consecutive summed jet cancellations. The square nonorthogonal-source fixture in the companion note instead starts at \(\rho^{9/2}\). These are proved example-specific powers; no inference from ordinary angular order alone is made.

## Closed finite weighted computation

Use the exact cubic x-residue and Gaussian transverse normalization already derived in hepp_HT_torus_reflection_nonsymmetric_square_fourth_jet.md. The same formula is expanded through weighted \(r^{12}\) for \(r=\sqrt{\rho/(2\pi\lambda)}\). The square root in the exponent needs weighted \(r^{14}\) because the action divides by \(r^2\); the simple-pole m2 residue starts at relative \(8r^4\), and its internal weight-eight calculation includes both \(K^2r^4H_u\) with its further Taylor terms and \(K^4r^8H_{uu}/2\). This retains the full finite-radius simple-pole multiplier, not merely its unshifted value. All higher circle modes and the next reciprocal shell have strict action gap. The usual fixed-margin local residue estimates and the exact real massless subtraction then turn a nonzero finite coefficient into the claimed full physical asymptotic.

Exact simplex moments use a cached rational Laurent coefficient for each monomial. If \(t^\alpha\) is the monomial and vertex j is chosen, expand the \(j\)-th factor \((1+t_j)^{\alpha_j}\). For each resulting exponent d, differentiate the two node differences by the exact product rule and multiply by \(2(iK)^{-(|d|+2)}\), as in the previous direct moment rule. This is the same simplex endpoint identity in a sparse arithmetic form, not a different phase normalization. The lower four jets are simultaneously reproduced. The per-pair sixth values, including m2, are
\[
\begin{array}{c|l}
(1,3)&-35(675153969152K^4+87797975040K^2+1563705)/1990656\\
(4,-2)&-35(19156959232K^4+1591178240K^2-173745)/82944\\
(5,1)&-175(433165697024K^4-25197250560K^2+521235)/1990656 .
\end{array}
\]
The \(K^2\) and constant pieces cancel identically, leaving the displayed pure \(K^4\) receipt. Multiplying \(\pi/(4\sqrt\lambda)\) by \(S_6/(2\pi\lambda)^4\) gives the stated physical coefficient.

## Exact angular phase check and its proper scope

The regular-angular theorem in hepp_HT_torus_reflection_regular_angular_harmonic_selection.md gives the first hexagonal cyclic source factor \((3A^2-B^2)(A^2-3B^2)\). Here \(A^2=75/4,B^2=1/4\), so it equals exactly 1008. On the shortest eigen-coordinate direction (1,3), the phase is
\[
\sin(6\theta)=\operatorname{Im}(1+3i\sqrt3)^6/28^3
            =180\sqrt3/343\ne0.
\]
It stays unchanged under the shell's sixty-degree rotations. These facts certify both source and phase of the first permitted **regular angular** channel. The action result above uses direct Watson coefficients because coalescing shifted poles invalidate a bare transfer from ordinary u Taylor powers. In particular no universal leading S6 phase theorem across all hex sources is assumed.

## Standalone exact replay

Standalone [exact replay](hepp_HT_torus_reflection_nonsymmetric_hex_sixth_jet_replay.py).