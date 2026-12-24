# Exact anisotropic K4 Gaussian coarea constant and one-conductance elimination

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the same signed coarea and orientation conventions as [K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md](K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md). Keep local active source (-1,+1,0,0) in the native singly reflected 01 graph. Put Gaussian inverse-width vector (1,0,0) at the three sites other than articulation 0, so that the boundary weight is |x1| on x0=0. In the following formula E_unmarked is the signed ordinary detached native lone-01 coefficient, of magnitude 1/9:
\[
 T_E(1,0,0)=\frac{15}{32}E_\mathrm{unmarked},\qquad |T_E(1,0,0)|=\frac5{96}.
\]
This exactly evaluates the average coarea of the two simple physical K4 assignments with α=β=±1 and any common γ (the two have E sign − as in the parity note, and the mixed parts cancel). The individual named label remains open. The direction has one Gaussian at the active nonshared site and constant profiles at the other two; the first small-width coefficient is linear on its scalar ray. Strict active coarea sign also holds for all nonzero diagonal inverse-width vectors, as below.

## Exact endpoint factor

Delete the reflected real conductance a of edge 01, let C be the ordinary effective terminal conductance of the deletion, and integrate the two passive Gaussian coordinates conditional on real endpoints x0,x1. Their means are the ordinary harmonic interpolation of those endpoints, independent of a. Because the hol source lies solely at the endpoints, the hol voltages v,w at passive sites are the same harmonic interpolation of (0,u). Substituting the two real conditional means into E's two determinant linear factors gives zero identically, coefficient by coefficient in x0,x1. Their conditional Wick product is hence constant in the endpoints. The remaining endpoint Gaussian is exp(−a(x0+x1)^2−C(x1−x0)^2). For the unmarked normalized block its endpoint factor is π/(2√(aC)); for T_E the coarea weighs by |x1| at x0=0 and doubles the positive articulation chart, giving 2∫|x1|exp(−(a+C)x1²)dx1=2/(a+C). Their ratio is 4√(aC)/(π(a+C)). In the known exact unmarked reflected-edge integration the normalized a shape t=a/(a+C) is density 3(1−t)²dt. Thus the Wick ratio integrates to (12/π)Beta(3/2,7/2)=15/32, and the positive finite deleted-network normalization cancels. The passive-swap 2↔3 still preserves this anisotropic mark, so the two-label average reduction applies unchanged.

## Generic diagonal sign for E

In the norm Laplace formula replace H+zI by H+z diag(h1,h2,h3) with h_i≥0 arbitrary squares of inverse widths. Apply the exact polynomial test to the active case exactly as for h_i=1. The adjugate numerator with its active sign removed has 205 positive monomials; the derivative test 3ND'−2N'D has 2279 positive monomials. Its one-nonzero-direction restrictions have respectively 339,360,360 positive monomials. Thus the signed norm Wick contraction has one strict fixed sign at all positive conductances for every nonzero inverse-width direction. This is a channel statement; the full physical image sum need not be of fixed sign.

## One-axis exact reduction to a four-dimensional kernel

For arbitrary source slice of the two native E/M cases and sole coordinate j marked, let D=det H, A=adj H, and let v_n denote the three ordinary voltage numerators adj(L) times the source; use these to populate the linear rows l_n,m_n. With N=l_nᵀA m_n and P_j=N A_jj+(l_nᵀA e_j)(e_jᵀA m_n), the exact centered Gaussian integral is
\[
 \int (l_n^TX)(m_n^TX)|X_j|e^{-X^THX}d^3X
   =\frac{\pi P_j}{2D^2\sqrt{A_{jj}}}.
\]
Indeed regress both linear factors on X_j and use E|X_j|³=2 Var(X_j) E|X_j| for a centered scalar Gaussian. Thus the coarea period is
\[
 -\frac2{\pi^2}\int
 \frac{u_n P_j\prod g_e^{3/2}}{\tau_o^4D^2\sqrt{A_{jj}}}\prod_{e\ne f}d\log g_e
\]
in the common orientation, now fixing the ordinary remaining edge f=1. Here u_n is the hol voltage numerator at vertex 1. In particular for M and coordinate j=3, P_j has 242 positive monomials, proving a strict native one-axis sign. For j=0,1 the analogous monomials include both signs; no integrated sign is implied for them.

All three determinants τ_o,D,A_jj are affine in the reflected conductance a, since its real contribution restricted to the slice has rank at most one. The first two slopes are strictly positive (the deleted matrices are positive definite on the corresponding reduced spaces, and the reflected row restricts nontrivially); the last is nonnegative. Write them as τ(1+a/C), d0(1+a/J), h0(1+a/K), suppressing the last factor if its slope is zero. Set η=1/2 when present and zero otherwise. Expand u_n P_j in powers a^m; determinant replay gives maximum m=1 or 2 for active cases, 4 for all mixed cases. In the expansion each a weight reduces by s=a/(a+C) to the exact positive one-variable integral
\[
 \frac{C^{m+3/2}}{\tau^4 d_0^2 \sqrt{h_0}}
  \int_0^1 \frac{s^{m+1/2}(1-s)^{7/2+\eta-m}}
  {[1-(1-C/J)s]^2\,[1-(1-C/K)s]^\eta}\,ds.
\]
It is Beta(α,β) times [Appell F1](https://dlmf.nist.gov/16.15.E1)(α;2,η;α+β;1−C/J,1−C/K), with α=m+3/2 and β=9/2+η−m. All termwise a integrals converge at positive deleted conductances. The resulting grouped sum is an exact four-dimensional projective integral over (b,c,d,e) with f=1. We make no assertion that individually separating the finitely many polynomial terms and then integrating each over the remaining four variables is absolutely legitimate: the grouped representation is the one certified by the previous coarea bound.

The exact checker verifies the endpoint beta factor and general diagonal sign identities. The affine-det and one-axis regression formulas supply the analytic integration; there is no high-dimensional interval claim.
