# Mixed K4 transverse logarithm: exact contracted period and genuine native sign

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

This note supplies the transverse logarithmic coefficient for the native mixed term in the physical active-neighbor coarea. Use one reflected edge 01, ordinary source (-1,0,+1,0), real slice x2=0, baseline marked coordinate x0, and transverse inverse-width vector η on the other real coordinates X1,X3. All measures and global signs are as in [K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md](K4_GAUSSIAN_COAREA_NAMED_PARITY_REDUCTION.md). The named physical passive-symmetric combination remains signed and is not asserted nonzero.

Write (a,b,c,d,e,f) for the conductances and put
\[
 A=a+d+e,\quad E=c+e+f,\quad K=AE-e^2,\quad P=dE+ef,
\]
where τ_o is the ordinary three-site reduced spanning-tree determinant. The coefficient of η² log(1/η) in the native mixed coarea is exactly
\[
 -\frac1{\pi^2}\int
  \frac{P\,[a(3A+E)-2ec]}{\tau_o^4\sqrt K}
    \prod_i g_i^{3/2}\,\prod_{i\ne f}d\log g_i
\]
for passive-symmetric perturb (both mapped coordinates 1,3 have inverse width η); the projective scale f=1 is fixed. For only mapped coordinate 1, replace the bracket by aE−2ec; for only mapped 3, replace it by 3aA. These are exact convergent contracted integrals. In particular the mapped-3 term has strict nonzero native sign (fixed times), but the actual physical symmetric sum requires both. The reflected conductance can be integrated by the same Euler substitution as [K4_ANISOTROPIC_GAUSSIAN_COAREA_EXACT_ENDPOINT.md](K4_ANISOTROPIC_GAUSSIAN_COAREA_EXACT_ENDPOINT.md): τ_o and K are affine in a, the bracket is polynomial degree at most two, and P is independent of a. Thus each term gives a beta times a single Gauss hypergeometric, leaving four projective variables. No multidimensional interval sign is claimed.

## Fixed-time Gaussian calculation

On x2=0 let s=x0 and condition on it. The (x1,x3) precision (in exp(-XᵀH X) convention) is H2=[[A,-e],[-e,E]], with determinant K. Denote its covariance by Σ=H2^(-1)/2. At s=0 the two raw determinant factors from the detached block are l=(0,-v), m=(v-w,u-v) applied to the centered passive vector ξ. Ordinary passivity gives v=K/τ_o, u=P/τ_o, as well as
\[
 \Sigma l=-v(e,A)^T/(2K),\qquad
 \Sigma m=v(c,-a)^T/(2K),\qquad l^T\Sigma m=a v^2/(2K).
\]
Wick's formula with the ξ1² or ξ3² insertion now gives respectively v²(aE−2ec)/(4K²) or v²(3aA)/(4K²). The fixed-s Gaussian concentration integral from the active transverse note multiplies this result by π/√K (the two-variable Gaussian mass) and inserts precisely ξ_j² on s=0. In the original heat normalization the scalar prefactor before this contraction is −4u/π³ (half-projective doubling and raw determinant −2u). Inserting the hol weight ∏g_i^(3/2)/τ_o and u v²=P K²/τ_o³ gives the displayed result.

## Uniformity through the second concentration

The exact signed Gaussian conditional means of (x1,x3) are p s with |p_j|≤1 by the signed Dirichlet maximum principle (each passive value is a signed weighted average of its neighbors, and |s| is the max fixed absolute height). Write the conditioned fluctuations as ξ. Replacing ξ+p s by ξ in the norm increment sqrt(s²+η²||ξ+p s||²)−|s| costs at most Cη²(||ξ||+|s|). This error is integrable by the existing first-coarea absolute moment estimate: since p is bounded, the right side is bounded by Cη²||(s,ξ+p s)||. After this replacement, the s-linear term from the original quadratic determinant vanishes in the full symmetric s integral. The s² term has coefficient exactly −4a²ec v²/K² in the determinant's two linear factors: their conditional mean coefficients are 2ae v/K and −2ac v/K. Use sqrt(s²+η²||ξ||²)−|s|≤η²||ξ||²/|s| and ∫|s|e^(-S s²)ds=1/S, with S the positive Schur complement of H2 in the full grounded signed matrix. Since its determinant K S≥4aec (the unbalanced triangle 013 squared incidence minor), the extra factor a²ec/(K S) is at most a/4. This s² error is O(η²) by the time estimates below.

For the constant-in-s term the scalar concentration bound Q from the active note applies. Its absolute Gaussian centered quartic moments are bounded by a constant times
\[
 \frac{v^2}{K^2}\sqrt{A(c+a)}(A+E)
\]
before the Gaussian mass; this follows from Var(l·ξ)=v²A/(2K), Var(m·ξ)≤v²(c+a)/(2K) and tr Σ=(A+E)/(2K), and also controls standard Gaussian logarithmic moments. The logarithm from Q is bounded using S≥b (the direct edge from x0 to pinned x2) and each ξ variance ≥1/[2(A+E)]. It therefore costs at most integrable factors involving |log b|, log(1+A+E) and standardized Gaussian logs. This ensures dominated convergence once the following remaining-time bounds are established.

Use B=b+d, D=c+e, B+D=1, X=x(1−x), Y=y(1−y) with b=Bx,c=Dy, C0=BX+DY, M=(Bx+Dy)(1−Bx−Dy), J=BD+f, and C the ordinary deleted terminal conductance between 0 and 1. Then τ_o=J(a+C), C0≤C≤M, and 0<P≤J, P≤K. Factoring the positive deleted reference measure of the active unmarked channel, making a=Ct, and using P/√K≤√J leaves integrable t powers bounded by t^(1/2)(1+t)^(-4) times a polynomial growth t² (including harmless log t factors). The remaining absolute residual factor after t integration is bounded by
\[
 \frac{1+f}J\left(\sqrt{BD}+D\sqrt Y+\sqrt C+C\right),
\]
using sqrt(A(c+a))≤sqrt(BD)+D sqrt Y+sqrt a+a. For the s² error the analogous bound is (1+f)C/J, which is smaller. Since (1+f)/J≤1/(BD) and C≤M, the positive f-integrated deleted density reduces the endpoint analysis to
\[
 \frac{\sqrt{XY}}{C_0^{5/2}}[\sqrt{BD}+D\sqrt Y]
 \; +\;\frac{\sqrt{XY}}{C_0^2}.
\]
For B≤1/2, integrate in y near its two endpoints using Y comparable to its distance from each endpoint. The elementary estimates ∫√Y/(BX+DY)^2 dy ≤const (BX)^(-1/2), ∫√Y/(BX+DY)^(5/2)dy≤const (BX)^(-1), and ∫Y/(BX+DY)^(5/2)dy≤const (BX)^(-1/2) give integrable powers B^(-1/2) and at worst X^(-1/2). For B≥1/2, integrate instead in x near its endpoints; the asymmetrical D√Y term then gives a bounded result. All these estimates tolerate fixed polynomial powers of endpoint logs. Log(1+f) is similarly harmless under the exact conditional beta variable f=(BD C0/M)T/(1−T), with 0<C0/M≤1. This proves the claimed uniform reduction of the actual mixed limit; it does not presume finite moments of a separately unweighted spatial ratio.

By passive symmetry before the tree switches, the fixed physical named transverse log is the combination −(active symmetric log)+2(mixed symmetric log), with the active coefficient calculated and bounded in [K4_TRANSVERSE_GAUSSIAN_COAREA_LOG.md](K4_TRANSVERSE_GAUSSIAN_COAREA_LOG.md). Its mixed term has the rigorous reduction above; no global sign is certified.

The [exact symbolic replay](check_k4_mixed_transverse_gaussian_coarea_log.py) was independently executed; it checks the conditional contractions, signed grounded bound and reflected-edge slope. No sign of the full named mixed-plus-active sum is inferred.
