# Complete profile measure, high-frequency expansion, and finite-part moments

Use the exact nonparallel rank-four all-D three-wave graph, order and hol data of NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md, with \(A>0\). The two other ears x,y remain unsourced. This extends the full **corner sum** to bounded continuous joint profiles (not merely cutoff existence), and gives explicit high-frequency and moment information. It does not assert the same formula with x or y independently sourced.

## Exact joint-profile functional

Let \(\Psi(u,w,z)\) be bounded, continuous and even in each of its three real arguments separately, so it has the required vertex-switching parities. It need not factor or be a Fourier superposition. Write
\[
W_A(z)=\frac1{4A}\min\{1,(z/A)^{-2}\},
\]
using the constant branch at \(z=0\), and let \(V_A\) be the positive star density of the exact three-wave note. Then the full jointly removed functional is
\[
\boxed{\;
K[\Psi]=-\frac{4\pi^2}{9}\Psi(A,A,A)
-\frac{2\pi^2}{3}\int W_A(z)\Psi(A,A,z)\,dz
-8\iint V_A(u)W_A(z)\Psi(u,A,z)\,du\,dz .
\;}
\]
The integrals are absolutely convergent. Thus, on these even probes, the graph is the negative of a finite positive measure supported at \(w=A\) (one can symmetrize all displayed atoms to \(\pm A\) on the whole line). There is a pure atom, a junction atom times a continuous ear density, and a product of two continuous densities. Their total unsigned mass is \(16\pi^2/9\), since \(\int W_A=1,\ \int V_A=\pi^2/12\).

The affine-ratio theorem grants actual compact sector exhaustion for this \(\Psi\). The earlier orientation involutions remain exact: parallel-line swaps fix all remaining coordinates and thus any \(\Psi\) with the appropriate parity, even when nonfactorized. On total collapse and \(S_4\), all three profile coordinates are A. On \(S_2,S_3\), u,w collapse to A and z remains a return-path variable; the outer other bubble is unsourced. On singleton c, w collapses to A while the u star and the z return bubble are independent before inserting \(\Psi(u,A,z)\). Thus no new time factorization of \(\Psi\) is assumed. It remains to check the weighted z bubble and its split symmetry for any bounded continuous even z profile at fixed surviving u.

At split \(s\), in the reflected return bubble the conditional real ear coordinate at total time Z is Gaussian with center \(m=A(1-2s)\) and density \((\pi Zs(1-s))^{-1/2}\exp(-(z-m)^2/[Zs(1-s)])\). The direct image has return residual zero and contributes no time slot; the reflected image's positive normalized Z weight is \(F_Z(2A)dZ/\sqrt\pi\). Its no-ds convolution term is the conditional profile expectation times the usual \(P_Z\); the extra ds term wedges out against the holomorphic split row. Integrating Z in the positive envelope gives, for \(0<s<1\),
\[
\int_0^\infty
\frac{F_Z(2A)}{\sqrt\pi}\,
\frac{e^{-(z-m)^2/[Zs(1-s)]}}{\sqrt{\pi Zs(1-s)}}\,dZ
=\frac{2A\sqrt{s(1-s)}}{\pi[(z-m)^2+4A^2s(1-s)]}.
\]
This is an ordinary Cauchy density, obtained by \(\int_0^\infty Z^{-2}e^{-a/Z}dZ=1/a\), not a guessed analytic continuation of the ear cosine. The profile expectation is unchanged under \(s\leftrightarrow1-s\), because this negates m and the profile is even in z. Any affine low hol dependence on s therefore averages at \(1/2\) exactly, as needed in \(S_2,S_3\). Finally average s by \(t=1-2s\), \(v=z/A\):
\[
\frac1{2\pi A}\int_{-1}^{1}\frac{\sqrt{1-t^2}}{1+v^2-2vt}\,dt
=\frac{1+v^2-|1-v^2|}{8Av^2}=W_A(z).
\]
Use \(\int_0^\pi\sin^2\theta/(a-b\cos\theta)\,d\theta=\pi(a-\sqrt{a^2-b^2})/b^2\), which follows by algebra and the elementary \(\int(a-b\cos\theta)^{-1}\) integral; v=0 and \(|v|=1\) follow by direct value or continuous limit. This proves the profile formula with the same signed corner normalization as the three-wave derivation. In particular arbitrary Fourier superpositions inherit the full sum whenever they define bounded continuous even profiles, without needing an integrable spectral weight as an additional assumption.

## Exact leading powers and oscillations of the Fourier kernels

Use dimensionless variables \(P=Ap,Q=Aq,R=Ar\), \(x>0\), and \(a(x)=\operatorname{Si}(x)-\pi/2\). Repeated integration by parts of \(a(x)=-\int_x^\infty\sin t\,dt/t\) gives alternating inverse-power sin/cos terms and a uniform \(O(x^{-N})\) after any prescribed truncation (take one extra primitive for the absolute tail). In particular
\[
U(x)=\frac{\cos x}{x^2}+\frac{3\sin x}{x^3}-\frac{12\cos x}{x^4}
-\frac{60\sin x}{x^5}+O(x^{-6}),
\]
\[
\widehat V(x)=\frac{\pi^2}{16}\left[
\frac{\frac43\cos x-\pi\sin x}{x^2}
+\frac{4\sin x+3\pi\cos x}{x^3}
+\frac{-16\cos x+15\pi\sin x}{x^4}
+O(x^{-5})\right].
\]
These are even functions, so use x equal to the absolute frequency. The \(x^{-1}\cos x\) apparent in the closed \(\widehat V\) formula cancels exactly against \(xU(x)\); the mixed sine/cosine leading term is not a single rate inferred from a plot. Along oscillatory zero subsequences the first nonzero term may be a later one.

The full amplitude does **not** decay in every high-frequency limit. Its exact atomic and continuous pieces are transparent in the profile measure:
\[
K=-\cos Q\,[4\pi^2\cos P\cos R/9
+(2\pi^2/3)\cos P\,U(R)+8\widehat V(P)U(R)] .
\]
For \(|R|\to\infty\) at fixed P, subtract the undamped \(-4\pi^2\cos Q\cos P\cos R/9\); the remainder has the displayed \(R^{-2}\cos R\) and \(R^{-3}\sin R\) of U times its exact coefficient \(-\cos Q[(2\pi^2/3)\cos P+8\widehat V(P)]\). A vanishing coefficient makes this remainder identically zero. For \(|P|\to\infty\) at fixed R, both terms with \(\cos P\) are atomic in u; after subtracting them the remainder is \(-8\cos Q\,U(R)\widehat V(P)\) with the displayed phase shift. The fully continuous piece decays as \(O(|P|^{-2}|R|^{-2})\) jointly when both grow and has the product of the given leading oscillatory numerators. The q dependency is purely atomic: no decay in q is expected. This separates nondecay from insufficient oscillatory cutoff control.

## Ordinary and finite-part moment diagnostics

In dimensionless variables the unsigned z return density is \(W_1(z)=\min(1,z^{-2})/4\). For a centered symmetric coordinate truncation \(T\ge1\),
\[
\int_{-T}^T z^2 W_1(z)\,dz=T/2-1/3.
\]
So its second moment diverges linearly, and the specified finite part is \(-1/3\); equivalently the analytic \(R^2/6\) coefficient follows after retaining the unavoidable \(-\pi |R|/4\) cusp. For the star density, \(V_1(u)=\pi^2/(24u^2)+O(u^{-4})\). Its finite part in the same symmetric prescription is
\[
\lim_{T\to\infty}\left[\int_{-T}^T u^2 V_1(u)\,du-\frac{\pi^2}{12}T\right]
=-\frac{\pi^2}{36}-\frac{\pi^4}{128}.
\]
Indeed subtract \(\pi^2/[24(1+u^2)]\), whose residual second moment is ordinary; its exact transform supplies the cusp and its analytic term. The closed formula gives the analytic \(\widehat V\) coefficient \(\pi^2/72+\pi^4/256\), which is minus half of the displayed finite part. This use of the analytic coefficient is justified by the integrable second moment of the subtracted density, not by differentiating the original divergent moment.

For the unsigned graph measure of -K, the ear marginal includes atom mass \(4\pi^2/9\) at unit displacement and return density mass \(4\pi^2/3\) times \(W_1\). Its finite-part second moment cancels **exactly**, \(4\pi^2/9+(4\pi^2/3)(-1/3)=0\). The u marginal includes atom mass \(10\pi^2/9\) and \(8V_1\); its finite-part second moment is the nonzero
\[
8\pi^2/9-\pi^4/16 .
\]
Thus the first analytic quadratic coefficient of the signed p waveform, after its cusp, is \(4\pi^2/9-\pi^4/32\). The w coordinate is purely atomic and needs no finite part: its dimensionless second moment is \(16\pi^2/9\), giving ordinary analytic \(Q^2\) coefficient \(8\pi^2/9\) at P=R=0. All physical-coordinate moments scale by \(A^2\) once the dimensionless cutoff convention is restored.

These are diagnostic finite parts of an explicitly given measure, tied to a stated symmetric truncation. They do not define a physical counterterm. In particular no analytic polynomial in frequencies can cancel the local \(|P|\), \(|R|\), or axis-subtracted \(|P||R|\) cusps; and the finite-offset atomic cosines are not evidence of an uncontrolled ultraviolet divergence.
