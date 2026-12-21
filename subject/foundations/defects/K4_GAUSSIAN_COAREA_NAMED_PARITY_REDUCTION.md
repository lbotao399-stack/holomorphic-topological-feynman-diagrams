# Equal-width K4 coarea: exact parity reduction and a mixed sign obstruction

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the equal-Gaussian-width leading coarea coefficient from [K4_GAUSSIAN_WIDTH_COAREA_TAIL.md](K4_GAUSSIAN_WIDTH_COAREA_TAIL.md). The numerator of the observable is the Euclidean norm of the three non-articulation coordinates. We classify two native signed terms of the actual named physical assignment (D,D,N,D,D,N), with local source (-1,1,0,0). A complete sign of the named coefficient remains open.

## Exact named parity reduction

Write T_E for the native lone-reflected edge 01 response on the x0=0 slice with the stated source, and T_M for the native lone-reflected edge 01 response on the x2=0 slice with source (-1,0,1,0). Use one common projective inward orientation, the same as the unweighted K4 sign comparison. Then the named coefficient is T_named = -T_E+2T_M. Indeed the 2↔3 reflection preserves the source and Euclidean norm on x0=0. It kills the chord classes (++−) and (−−−) and cancels the two classes (−+−) and (+−−), which have equal Walsh weights. The remaining tree-gauge class (−−+) is exactly the negative of the native lone-01 class, by the tree switch. The remaining classes (−++) and (+−+) both carry weight −1 and are equal to the native lone-12 response on x0=0. The even vertex cycle 0→2, 1→0, 2→1 maps the lone-12 representative to lone-01, moves the slice to x2=0, and maps the source to (1,0,−1,0); all reversed edges are direct. Since the hol degree is three this introduces the source reversal sign. Balanced (+++) does not enter the detached unbalanced coarea.

For comparison the second physical assignment with (α,β)=(+1,+1) and either γ gives −T_E−2T_M, so the average of these two assignments is −T_E and at least one has magnitude ≥|T_E|. This is not a sign conclusion for the fixed named assignment.

## Exact reduced six-variable formula

Let (a,b,c,d,e,f) be conductances in edge order (01,02,03,12,13,23) and fix a=1 as projective scale. For either term write the ordinary source potentials (0,u,v,w), the ordinary reduced determinant τ_o, and the signed real 4×4 Laplacian P with lone reflected 01. Put H=P restricted to the slice under consideration (delete the pinned coordinate). Let l and m be the three-component restrictions to this slice of
\[
 (v-w,0,w,-v),\qquad (0,v-w,w-u,u-v).
\]
The raw real determinant is −2u(l·X)(m·X), as in the standalone one-reflection determinant. For z≥0 define D(z)=det(H+zI) and F(z)=lᵀadj(H+zI)m/D(z)^(3/2). The signed three-dimensional norm contraction equals π/4 times
\[
 \int_0^\infty [F(0)-F(z)]z^{-3/2}\,dz.
\]
This follows from ∥X∥=(2√π)^(-1)∫[1−exp(−z∥X∥²)]z^(-3/2)dz and the ordinary centered Gaussian second moment. Fubini at each time follows by applying the same norm identity to the absolute quadratic term under the Gaussian. The complete coarea contribution is consequently
\[
 -\frac1{\pi^2}\int
   \frac{u\prod g_e^{3/2}}{\tau_o}
   \left(\int_0^\infty [F(0)-F(z)]z^{-3/2}dz\right)
   d\log b\,d\log c\,d\log d\,d\log e\,d\log f
\]
in the common determinant convention, where g denotes the six conductances. Indeed the normal half-space conversion is 2 and the original six real Gaussian edge factors supply π^(-3). Evaluating the coarea at fixed x0 or x2 in physical X coordinates gives no further Jacobian: the denominator of the ratio is exactly that coordinate, and the numerator is the Euclidean norm on its zero slice. The double integral is understood as the displayed order of integration; absolute domination of the contracted coarea over time rays follows from the log-free tail proof. A different overall orientation flips both native signs together.

## Strict active contribution and computable bound

Set the ordinary voltage numerator to adj(L) times the source at the three non-root ordinary sites, with L the ordinary reduced Laplacian. The two l,m factors populated from this numerator rather than actual voltages scale by τ_o; let N for the active slice be the negative of their adjugate contraction with H+zI. Then N has exactly 143 positive monomials and 3ND'−2N'D has exactly 900 positive monomials, in the independent positive a,b,c,d,e,f,z variables. These are exact sparse polynomial identities checked by named arithmetical replay, not floating-point power tests. Hence N/D^(3/2) strictly decreases, so the active signed F has a fixed monotone sign and T_E is strictly nonzero.

For instance integrate only a=1, b,c,d,e,f in [1,2], outer z in [1,2]. On that box u≥1/6, τ_o≤1000, ∏g_e^(3/2)≥1, and for the derivative variable s in [0,1], D(s)≤11³<2000 by row sums. The positive derivative numerator is ≥1, and actual l,m divide by τ_o². Thus |F(0)−F(z)|≥1/(2·2000³·10^6), using a deliberately relaxed bound on D^(5/2); log-volume is ≥1/32, z-weight integral ≥1/3, and π²<10. This gives |T_E|>10^(-24) with room. It is a conservative existence-scale bound, not an estimate of the actual amplitude.

## The mixed Gaussian sign is genuinely not timewise fixed

For the mixed slice define N without the active minus sign. Its 153 monomials are positive but 3ND'−2N'D has mixed coefficients. At (64,16,256,8,32,1,2) the latter equals −1926082161770496 exactly. At equal unit conductances its z coefficients are (4096,7424,4992,1472,160), hence its integrated Euclidean norm contraction of (l·X)(m·X) is strictly positive.

In the limit b→∞, a→0 with c,d,e,f fixed positive, normalize v=1 and keep only surviving x1,x3 at x2=0. The x0 Gaussian pins to zero after rescaling it by sqrt(b); the remaining positive matrix is
\[
 H_2=\begin{pmatrix}d+e&-e\\-e&c+e+f\end{pmatrix},
 \qquad u-1=-e(1-w)/(d+e).
\]
The last relation follows from ordinary passivity at vertex 1 for a=0. Now l=(0,−1), m=(1−w,u−1) and the numerator lᵀadj(H_2+zI)m=(1−u)z is strictly positive for z>0 and zero at z=0. The corresponding exact Gaussian norm contraction is strictly negative by the same Laplace identity (in two dimensions). The ordinary ratios u,w have finite limits and 0<u,w<1. For convergence at simultaneously finite b and a near these limits, make the Gaussian substitution sqrt(b)x0; the transformed 3×3 matrix tends to the direct sum of [1] and H_2, so quadratic-Gaussian domination proves that sqrt(b) times the actual norm contraction converges to the negative two-variable value times the positive decoupled Gaussian integral. Thus the mixed norm contraction has both signs on open finite conductance domains; the obstruction concerns the actual coarea kernel, not merely its auxiliary derivative. Time-projective scaling does not alter either sign.

The checker [`check_k4_gaussian_coarea_channel_sign.py`](check_k4_gaussian_coarea_channel_sign.py) constructs all polynomial inputs from small determinants, verifies the active coefficient positivity and the mixed finite obstruction exactly. The remaining actual mixed period is a single explicit resolvent integral attached to five positive projective variables, but no certified sign of its full integral, or of T_named, is asserted.
