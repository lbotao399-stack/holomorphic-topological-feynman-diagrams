# A real-source cusp and atom-annihilating test for the w-segment pair

Use the original rank-four graph, ordering and normalized inward lower chain of the mixed-label classification. The main concrete case is **only c Neumann** (all other edges D), with all ears unsourced. Take a fixed even, nonnegative, nonzero, continuous F with compact support separated from both \(u=A\) and \(u=-A\), for example support in \(2A\le |u|\le3A\). The test G at w may be any compatible odd bounded continuous profile. In this setup the c singleton leaves an atom \(-8V_F G(A)\), \(V_F=\int V_{-,A}(u)F(u)\,du>0\); all other groups except the w-segment pair vanish. In particular b and S1 vanish here because their profile factor is \(F(A)=0\), not because the broken swap is restored. The pair has an ordinary L1 density \(\mathcal D_F(w)\), and its following local expansion at the positive anchor is new:
\[
\boxed{\mathcal D_F(w)=S_F(w)-\frac{2V_F}{A^2}|w-A|+O((w-A)^2),\qquad S_F\text{ is } C^2\text{ near }A .}
\]
The density is odd in w. This isolated cusp is a real-source effect of the actual contracted pair; it is not a physical renormalized counterterm.

## Exact one-conductance reduction and cusp coefficient

Use the exact w-segment gate and original inward orientation of NONPARALLEL_RANK4_C_ONLY_COMPACT_BESSEL_PAIR.md and the general classification table. Denote the c conductance by \(g_c\), the surviving reflected L conductance by \(g_L\), and write \(P=g_b+g_X+g_Y,\ j=g_e,\ S=P+j,\ \beta=Pj/S,\ \Lambda=g_L+\beta\). Then \(Q=g_c+g_L,\ \Delta=S(g_c+\Lambda)\). Let \(d=A-w\). At fixed remaining conductances the two hol coefficients obey the exact identities
\[
\frac{a}{\Delta}=\frac1{S^2}\left[\frac1{(g_c+\Lambda)^2}-\frac{2\beta}{(g_c+\Lambda)^3}\right],\qquad
\frac{a-b_*}{\Delta}=\frac1{S^2}\left[\frac1{(g_c+\Lambda)^2}+\frac{2(P-\beta)}{(g_c+\Lambda)^3}\right].
\]
The c conductance has shape \(3/2\), so in the surviving cubic determinant polynomial its entire integral is the exact replacement
\[
\frac{z_X z_Y}{S^2}\left[(z_e+z_b)I_2(d,\Lambda)
+2(P z_b-\beta(z_e+z_b))I_3(d,\Lambda)\right],\quad
I_m(d,\Lambda)=\int_0^\infty\frac{c^{1/2}e^{-d^2c}}{(c+\Lambda)^m}\,dc .
\]
No change is made to the image factors or remaining Gaussian heat factors. This reduction holds in both signs of d and is a finite parameter formula for that hard primitive. More generally \(I_m=\Lambda^{3/2-m}\Gamma(3/2)U_{\rm Tricomi}(3/2,5/2-m,\Lambda d^2)\), by its positive Laplace representation, though the elementary estimates below suffice.

The asymptotic expansions needed at \(d=0\) are
\[
I_2(d,\Lambda)=\frac{\pi}{2\sqrt\Lambda}-2\sqrt\pi |d|+O(d^2\sqrt\Lambda),
\qquad
I_3(d,\Lambda)=\frac{\pi}{8\Lambda^{3/2}}+O(d^2/\sqrt\Lambda).
\]
For the universal I2 cusp, subtract \(c^{-3/2}(e^{-d^2c}-1)\) in the integrand; its exact integral is \(-2\sqrt\pi|d|\). The residual times \(d^2\) is majorized by integrating \(\min(c^{-1/2},2\Lambda c^{-3/2})\), by the bound \(|e^{-d^2c}-1|\le d^2c\). This gives \(O(d^2\sqrt\Lambda)\) uniformly for positive \(\Lambda\). I3 follows directly from \(\int c^{3/2}(c+\Lambda)^{-3}dc=O(\Lambda^{-1/2})\).

These estimates may be integrated in the actual quotient. Indeed F is compactly supported a positive distance away from both anchor signs. For w sufficiently close to A, the residuals on each of b,X,Y,e,L are bounded away from zero uniformly on its support, for each surviving image. They dominate the remaining conductance variables by a fixed exponential in their sum, including after w-derivatives of all smooth factors. Near conductance zero the shapes are 3/2 at b,e,L and 1/2 at X,Y. The grouped P shape is 5/2, j shape 3/2, and L shape 3/2. Factors \(S^{-2}\) are harmless after fusing P,j (total shape four). For the most singular \(\Lambda^{-3/2}\), bound by \(g_L^{-3/4}\beta^{-3/4}=g_L^{-3/4}P^{-3/4}j^{-3/4}S^{3/4}\); all resulting shape endpoints are integrable, including \(S\downarrow0\). Smooth derivatives need only polynomial conductance weights and bounded powers of u,w on the fixed supports. The two explicit asymptotic error bounds are softer. Therefore the \(I_2(0,\Lambda),I_3(0,\Lambda)\) part defines a \(C^2\) background and the cusp coefficient can be evaluated at w=A. This support separation is essential: without it the direct-e case can have another shared u/Schwinger collision, and the present proof does not characterize that situation.

At w=A, \(z_e+z_b=A-\sigma_e w\), so the direct e branch contributes no cusp and the reflected e gives 2A. For general w-pair labels the original prefactor is \(2AZ_0/\pi\), and reflected e has weight \(e_0\). The \(g_L\) integral with its residual \(2A\) is \(\Gamma(3/2)/(4A^2)^{3/2}=\sqrt\pi/(16A^3)\). Multiplying the universal I2 cusp \(-2\sqrt\pi\) and the above residual gives \(-e_0Z_0/(2A)\). The remaining b,e,x,y conductances are the c-star scalar \(4A^{-1}\int V_{X_0,Y_0,A}F\): insert \(S^{-2}=\int h e^{-hS}dh\), the two central Gamma(3/2) factors give \(\pi/4\), the two ear Gamma(1/2) factors give \(\pi\), hence \(4/A\) relative to its declared \(A\pi^2/16\) scalar normalization. Thus the general isolated cusp coefficient is
\[
-\frac{2e_0 Z_0}{A^2}\int V_{X_0,Y_0,A}(u)F(u)\,du
\]
whenever that reflected w pair is eligible and F has this separation. In c-only N the sign product is +, proving the advertised cusp coefficient \(-2V_F/A^2\); it is \(1/(4A^2)\) times the c atomic weight in this convention. The original signed orientation is inherited from the exact w pair and its pointwise reflected-L gate, not fitted from total amplitudes.

## Atom-annihilating odd source and a second label comparison

Define a compact continuous even shape \(\psi(x)=x^2(1-x^2)(x^2-3/7)\) for \(|x|\le1\), zero otherwise, and for \(0<\epsilon<A/2\) take
\[
G_\epsilon(w)=\psi((w-A)/\epsilon)-\psi((w+A)/\epsilon).
\]
It obeys \(G_\epsilon(A)=0\) and \(\int\psi=0,\int x\psi=0,\int |x|\psi=1/84\). Thus the actual c atom vanishes, the constant and linear parts of the smooth pair density vanish on both translated bumps, and only the absolute-value cusp contributes to leading order. Oddness of the density doubles the contribution from the positive bump. The complete boundary period in this real-source test is
\[
K_{\text{only c=N}}[F,G_\epsilon]
=-\,\frac{V_F}{21A^2}\epsilon^2+O(\epsilon^3)<0
\]
for all sufficiently small positive \(\epsilon\), with no oscillatory integrals or cutoff choices entering the sign. The source profile is bounded and compatible, so the same uniform affine exhaustion identifies this as the actual full lower-chain period and the local density estimate is only applied after that proof.

There is a complementary actual graph comparison: make **only the two z-ear segments N**, with every central edge D and x,y D. The same F and odd G are admissible. Now the w-pair remains eligible, but the reflected survivor weight flips from Z=D to Z=N and all its other image weights remain the same. The c atom also flips sign (its outer return z bubble now has N label), while all other groups vanish under the same F(A)=0 assumption. Thus its full period is exactly the negative of the c-only period for this class of sources; in particular the bump test is \(+V_F\epsilon^2/(21A^2)+O(\epsilon^3)\). This is a new finite-parameter source-contact comparison between two label patterns, not an extrapolation from high-z waves. The proof distinguishes the atom, the cusp, and the smooth background; no physical local counterterm is assigned.
