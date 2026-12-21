# A physical double-tuned DN marker has a strictly negative cubic

For the same actual compensated equal-chord DN labels, use a broad but finite centered tanh primitive as marker A, and the remote positive-derivative primitive as marker B from [the translated marker proof](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md). For all sufficiently large (independently chosen) centered scale \(\Delta\) and translated location \(P\), there exists an exact source \(31/20<a<8/5\) and an exact *positive* mixing weight \(l\) such that the physical marker \(h_A+l h_B\) has both the linear and quadratic coefficients zero and a strictly negative cubic. In particular its full physical value is negative for all sufficiently small \(w>0\), even though lower orders vanish. For the fixed component pair the source and the positive mixing weight are unique across the physical source interval. This is not a statement about mixtures of other component pairs.

## Coefficients before taking any marker limits

Keep the exact native \(t\sim\Gamma(1/2,1),R\sim{\rm Beta}(1/2,5)\), \(b=t(1-R),L=tR\), independent \(\theta\) uniform, \(m=1-\theta,F=1+a(m-1/2)\). Bars are the same Gaussian convolution as [the separated master](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md); primes below differentiate the mean argument, evaluated at \(m\). Exact fair ear expansion has constant
\[
U_0=F^4\bar H-2atF^3\bar h,
\]
and quadratic \(E_2=U_2+2LU_1+2L^2 U_0\), where
\[
U_1=\theta F^4\bar H'-2atF^3(\theta\bar H-\bar h),\qquad
U_2=\tfrac12\theta^2 F^4\bar H''-2atF^3(\tfrac12\theta^2\bar H'-\theta\bar H).
\]
Indeed pre-phase \(U(w,\tau)=U_0+\tau w U_1+w^2U_2+\cdots\); multiplication by \(e^{2\tau w L}\) and the fair ray average cancel all odd powers. The exact native shape coefficients of \(w,w^2,w^3\) are
\[
k\sqrt b,\qquad -\tfrac{21}{25}b+\tfrac{13}{50}b^2,\qquad j b^{3/2}+l_3 b^{5/2},
\quad
\sqrt\pi(k,j,l_3)=(1024/525,\ 16384/17325,\ 2048/3465).
\]
Here \(k=4E\sqrt X/\sqrt\pi\), \(j=(16/(3\sqrt\pi))EX^{3/2}\), and \(l_3=(8/\sqrt\pi)E_{\rm aux}(c^2\sqrt X)\). The latter uses the signed auxiliary covariance law \(p_0-4p_1+4p_2\) from [the exact pin law](MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md), not independence. The erfcx Taylor expansion after the BetaPrime integration yields these constants; its remainder and the bounded cosine expansion are integrated with \(e^{-t}\) (use the same radial domination as the quadratic). The residual phase \(e^{-w^2t}\) supplies the subtraction \(-kt\sqrt b\) in the cubic. The exact cubic coefficient is therefore
\[
\mathscr R(a;h)=\frac8{189} E_{t,R,\theta}
 \left[(j b^{3/2}+l_3 b^{5/2}-kt\sqrt b)U_0+k\sqrt b E_2\right].
\]
For each finite smooth marker here the expansion through cubic has remainder \(o(w^3)\). For the shape, Taylor at \(w\sqrt b\) is controlled by a polynomial in \(b\) times \(e^{2wb}\), treating \(w\sqrt b>1\) by the same power-growth bounds as before; each finite auxiliary density is integrable. For the ear, bounded derivatives and the fair-ray identity, at fixed marker, give dominated second-order expansion, with \(e^{2wL}\). Multiplying them uses \(b+L=t\), so strict radial damping survives uniformly on a sufficiently small interval.

## Broad and remote limits with rational certificates

For A, let \(\Delta\to\infty\). The convolutions of \(h_A,H_A\) converge pointwise to \(m,1\) and their derivatives to those of the linear and constant functions. For all \(\Delta\ge1\), the bounded derivatives used above are uniformly bounded; oddness and the 1-Lipschitz property give \(|\bar h_A(m)|\le |m|\). Thus convergence of every finite source polynomial coefficient is dominated. Put \(A=\int_0^1 F^4dm\), \(B=\int_0^1 mF^3dm\), \(E=\int_0^1 F^3dm\). The limiting coefficients are \(C_A=(A-2aB)/40\), \(Q_A=(48/10395)(-2A+3aB)\), and \(\mathscr R_A\) given by the native formula with
\[
\int U_0=A-2atB,\qquad
\int E_2=2L^2(A-2atB)-4atL(E-2B)+2at(E-B).
\]
All integrations here are exact Beta/Gamma moments.

For B multiply all three coefficients by \(P^2\) before taking \(P\to\infty\). Change \(L=z/P^2\) directly inside each coefficient, not inside an interpolated finite-ratio Taylor derivative. As before \(P\bar H\to2g,\ P\bar h\to2mg\), \(g=\sqrt{z/(\pi d)}e^{-z/d}\), \(d=m(1-m)\). The scaled first and second Gaussian mean derivatives of \(\bar H\) vanish pointwise, and their weighted integrals are dominated by the uniform translated Gaussian bounds already proved. Every \(E_2\) term with factor \(L\) therefore drops out; \(P E_2\to4a b(1-m)F^3g\). Each extra native moment \(b^e,t^e\) is controlled by the remaining \(e^{-b-L}\), bounds \(1/b\) or 1 on the radial transfer, and the same translated Gaussian estimate. This proves uniform convergence on the full \(a\in[0,2]\), including all source derivatives, by finite source polynomial dependence.

For explicit domination, write \(L=z/P^2\), let \(\mu\in[0,1]\) be the smoothed mean, and take \(P\ge4\). The two reflected derivative bumps then lie at Gaussian distance at least \(P-2\) from every such mean. Hence \(P|\bar H(\mu)|\le C\sqrt{z/d}\,e^{-z/(4d)}\), and the same estimate applies to \(P|\bar h(\mu)|\) by oddness and integration from mean zero. One or two mean derivatives of the Gaussian give at most the same bound times a fixed polynomial in \(z/d\) after reducing the damping exponent slightly, and add vanishing factors \(P^{-1}\) or \(P^{-2}\) for the derivative profiles used here. The native \((t,R)\) measure in \(b,L\) is a positive constant times \(e^{-b-L} b^4(b+L)^{-5}L^{-1/2}\,db\,dL\). Bound \(b^4(b+L)^{-5}\le b^{-1}\); every relevant numerator has at least \(\sqrt b\), and the remaining \(t=b+L\) factors are polynomially bounded by \(b+z\). Thus near \(b=0\) the resulting bound is integrable, and exponential damping controls infinity. In the scaled \(z\) integral, \(z^{-1/2}\sqrt{z/d}\,e^{-c z/d}\) times any fixed polynomial in \(z/d\) has an integral proportional to \(\sqrt d\), integrable in the angular split. This gives the asserted uniform convergence of the finite source coefficients without requiring uniform large-\(P\) derivatives of the bump itself.

For compact exact formulas let \(A_s,B_s,E_s\) be the same angular integrals as \(A,B,E\), with the extra weight \(\sqrt{m(1-m)}/\pi\). Then the remote limits are
\[
C_B=\frac{256}{1260}(A_s-aB_s),\qquad Q_B=\frac5{48}(-29A_s/50+16aB_s/25),
\]
and, with \(K=\sqrt\pi k,J=\sqrt\pi j,M=\sqrt\pi l_3\),
\[
\mathscr R_B=\frac5{48}\left[
(J-K)(A_s/2-3aB_s/2)+M(3A_s/4-15aB_s/4)+a(E_s-B_s)K\right].
\]
The passive-tail formula gives \(C_B\); the last formula follows by integrating the direct scaled cubic with \(t\to b\), the displayed \(PE_2\) limit, and half-integer Gamma moments. These computations preserve the physical ear/source orientation \(F=1+a(m-1/2)\).

Run `node MIXED_EAR_DN_DOUBLE_TUNED_NEGATIVE_CUBIC_REPLAY.js` for the standalone exact rational verification. All source polynomials have degree at most four. The replay shows that \(C_A<0,\ C_B>0,\ \mathscr R_A<0,\ \mathscr R_B<0\) throughout \([31/20,8/5]\) by one exact degree-four Bernstein block for each (convex hull of its five coefficients). It shows by direct rational substitution that \(Q_A C_B-C_A Q_B\) is negative at the left endpoint and positive at the right. The strict finite margins transfer to every sufficiently broad finite A and sufficiently distant finite B by the proved coefficient convergence. At finite markers let \(l=-C(a;h_A)/C(a;h_B)>0\); then the linear coefficient cancels exactly. The finite quadratic changes sign between the two endpoints, so by the IVT it vanishes at an interior source. There the cubic is the sum of two strictly negative coefficients with positive mixing weight, and is thus strictly negative. All signs for this final physical claim concern actual finite markers; the infinite-scale marker is used only to establish the open sign margins.


## Global uniqueness for the fixed component pair

The replay also uses the degree-eight Bernstein coefficients of \(Q_A C_B-C_A Q_B\) on \([31/20,8/5]\). All eight consecutive differences are strictly positive, so its derivative is positive throughout the bracket. Finite-marker convergence is coefficientwise for the finite-degree source polynomials; hence it preserves this uniform derivative margin, as well as the endpoint signs, for every sufficiently broad and distant finite pair. The replay separately proves strict signed Bernstein blocks for the same determinant on [0,31/20] (negative) and [8/5,2] (positive). Their uniform margins likewise transfer to the finite profiles. Thus no other negative physical source can admit simultaneous cancellation. For nonnegative physical source (meaning a≤0), the normalized linear cusp for any positive mixture is strictly positive: the derivative term is positive and the odd monotone primitive contribution has the same sign, since its smoothed mean is m≥0. The source and its forced positive weight are therefore unique across the physical interval for the specified fixed components.

The standalone exact rational checker was independently cold-run: the four central sign blocks, all eight positive consecutive Bernstein gaps, and both nine-entry exterior blocks passed. The analytic coefficient limits are for the two independently scaled finite physical components, not a numerical extrapolation of the observation ratio.
