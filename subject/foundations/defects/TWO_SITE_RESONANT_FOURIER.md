# Resonant two-site Fourier removal by an Euler cancellation

This removes the nonresonance restriction in [the nonresonant estimate](TWO_SITE_NONRESONANT_FOURIER.md) for the same rank-two Neumann graph, normalized Schwinger chain, and two junction/branch cosine sources. The joint cutoff-removed formula of [the two-site Ward formula](TWO_SITE_PARALLEL_JUNCTION_WARD.md) now holds as a smooth-cutoff oscillatory spatial integral for **all fixed real \((p,q)\ne(0,0)\)**. In particular it includes \(p=\pm q\) and the one-site axes, not merely spectrally separated momenta. At \(p=q=0\) the earlier zero-normal-momentum Neumann compensation result gives the same zero by its separate closed Stokes argument.

Keep the notation \(T=(b,a,d,Y)\), \(z_a=A-x,\ z_b=A-u,\ z_d=x-\sigma u,\ z_Y=A-\tau u\). The holomorphic base coefficients in the two-site note obey the exact time-Euler identity
\[
a h_a+b h_b+d h_d=0,
\]
since this is the first row of the holomorphic Gram solve subtracted from its right-hand side. This identity holds before cutoffs and for every split s. The real residuals satisfy \(z_a+z_d=\sigma z_b+(1-\sigma)A\).

Expand a cosine pair into exponential modes \(e^{i(qx+pu)}\), using p,q here as **signed** frequencies. On the three potentially small-residual cones at spatial infinity, the old proof differentiates tangent to the relevant line. If the tangent phase vanishes, then the frequency is proportional to the spatial gradient of that small residual, and the corresponding Ward slot is zero. Combine the remaining two slots *before* estimating their time integrals. After factoring the two Gaussian spatial coefficients \(D\) of their slots, the three possible exact brackets (with irrelevant constant source factors suppressed) are:
\[
\begin{array}{c|c|l}
\text{small residual}&\text{resonance}&\text{combined bracket}\\
z_a &p=0&
h_b\,z_d/d+\sigma h_d\,z_b/b
=-z_d\,a h_a/(bd)+h_d[(\sigma-1)A+z_a]/b\\
z_b\text{ (and parallel }z_Y)&q=0&
h_a\,z_d/d-h_d\,z_a/a
=z_a\,b h_b/(ad)+h_a[(1-\sigma)A+\sigma z_b]/d\\
z_d &p+\sigma q=0&
h_a\,z_b/b+\sigma h_b\,z_a/a
=-z_b\,d h_d/(ab)+h_b[(\sigma-1)A-\sigma z_d]/a .
\end{array}
\]
All identities are algebraic, using the two constraints just displayed. In each row the factor \(a,b,d\) in the first term cancels the reciprocal small-slot time from that slot's surviving \(F_T(z)\). Among the two large residuals from a,b,d one can replace \(D_T/T\) by \(F_T/z\); the reciprocal residual supplies a factor \(O(1/r)\) on the cone, with spatial radius \(r=\sqrt{x^2+u^2}\). The numerator from the small slot now grows at most like \(C(A+|z_j|)\), where \(j\) is its label. The second term admits the same estimate directly. In both cases there is still exactly one spatial heat slot among a,b,d, so the same Laplace time bound supplies the other \(O(1/r)\) factor. Thus the finite-cutoff resonant bulk coefficient after the exact combination satisfies
\[
|K_{\varepsilon,L}(x,u)|\le C(A+1+|z_j|)/r^2
\]
on its far cone, without requiring cancellation across image patterns or a contour prescription.

For the \(z_j\) tube of width \(C(A+1)\), the bound is absolutely integrable along the cone, and its tail beyond \(r=M\) is \(O(1/M)\). In the \(z_b\) case include the parallel residual \(z_Y\) in the tube; outside it both are comparable in magnitude to \(|u|\). Outside the tube, differentiate twice **transversely** in \(\partial_x\) for \(j=a,d\), or \(\partial_u\) for \(j=b\), all with nonzero phase along the chosen direction. Use the already-combined bracket before differentiation. Its explicit small-distance numerator and all differentiated heat slots cost at most an extra factor \(|z_j|^{-1}\) per derivative, since any other residual is comparable to r. A weakened Gaussian and the same positive-time integral bound therefore give a second-derivative envelope
\[
 C(A+1+|z_j|)/(r^2|z_j|^2),
\]
with the same integrability for the derivatives of the smooth tube, cone, and spatial cutoffs. For example near the diagonal use coordinates \((u,z_d)\), where \(r\) is comparable to \(|u|\) and \(1\lesssim |z_d|\lesssim |u|\). The transverse absolute integral at fixed large radius is \(O(r^{-2}[1+\log r])\). The two oscillatory integrations by parts give a cutoff-uniform tail \(O((1+\log M)/M)\). Other cones retain the tangent estimate of the nonresonant proof. Every positive finite box has Gaussian spatial decay, so these integrations by parts have no hidden far boundary term.

The absolute compact-time errors and quantitative upper flux bound in TWO_SITE_NONRESONANT_FOURIER.md require no nonresonance; apply them unchanged. Joint removal now follows for every nonzero phase vector. With a spatial cutoff M the bulk error is bounded by the sum of \((1+\log M)/M\), \(\varepsilon^\alpha(1+M)^{1-2\alpha}\), and \(L^{-\alpha}(1+M)^{1+2\alpha}\) for \(0<\alpha<1/2\). The upper flux error is \(O(L^{-1/4}(1+\log L))\) at fixed nonzero phase vector. The result is the same compact-time angular Ward kernel from the two-site note, not a modified resonance prescription. Smooth-cutoff independence again follows from the uniform tails; no sharp circular cutoff is required.

The companion verifies all six residual-line identities exactly, and independently checks the finite-box Ward formula at \(p=q,\ p=-q,\ p=0,\ q=0\) by quadrature over all image patterns. The largest residual in those direct checks is \(7.2\times10^{-15}\). This covers the precise cases that the separate tangent estimates could not treat.


## Continuity across resonances and a nonzero genuine two-site region

The spatial tails may also be controlled locally uniformly in the frequency vector on \(\mathbb R^2\setminus\{0\}\). In a cone where a residual family w could be small, choose linear coordinates (t,w), with t tangent to its residual lines. The phase is \(\omega t+\kappa w+\mathrm{constant}\). Near a resonance \(\omega=0\) the transverse frequency \(\kappa\) stays bounded away from zero. The time-integrated Ward coefficient is linear in the two source frequencies before multiplying the spatial phase, so exactly split it into \(\kappa K_{\rm res}+\omega K_{\rm tan}\), using two fixed dual coordinate frequency vectors. The resonant part is the Euler-combined coefficient above and its narrow-tube and transverse estimates are uniform when the additional tangential phase \(\omega t\) is present.

For the other term integrate \(\omega e^{i\omega t}\) once in t, using its explicit prefactor; when \(\omega=0\) it is zero. The tangential derivative preserves the possibly small residual(s), so it costs \(r^{-1}\) and makes the tube estimate \(O(r^{-2})\), uniformly as \(\omega\to0\). Outside the tube, two additional transverse derivatives bound the integrand by \(Cr^{-2}|w|^{-2}\): the needed mixed heat derivative estimate of total order three follows from exactly the same Gaussian-polynomial argument as the order-two estimate, reserving a fixed weakened Gaussian. Smooth cone/tube/radial cutoff derivatives obey these bounds. The far integral of these two pieces is \(O((1+\log M)/M)\) locally uniformly in the frequency vector. Off the resonance neighborhoods the earlier two tangent differentiations already give uniformity. Compact spatial/time truncations are continuous functions of p,q; the local uniform tail bound and the uniform upper estimate therefore prove continuity of the jointly removed amplitude on \(\mathbb R^2\setminus\{0\}\).

This gives a nonvacuous two-site nonvanishing criterion, without depending on a numerical infinite-cutoff extrapolation. For \(A>0\) and \(\lambda_1\lambda_2\ne0\), take any sufficiently small nonzero p for which the audited one-site Neumann logarithm is nonzero. The q=0 limit is exactly that one-site kernel, since the omitted branch profile is one and all cutoff-time signs coincide. By the continuity just proved, it remains nonzero on an open neighborhood in \((p,q)\), including \(q\ne0\) and generic independent momenta. The statement is local away from the origin and does not claim joint analyticity there.


## Continuity also at the zero-frequency origin for this Neumann example

For pure Neumann, sum the signs of the unsourced branch **before** taking any absolute spatial tail bound. In the Ward bulk its only real time slot is \(F_Y(A-u)+F_Y(A+u)\); the other residuals and all holomorphic coefficients are independent of that branch image sign. Its absolute time integral is bounded by \(C\min(1,A/|u|)\), by the same central-even image estimate used in the one-site calculation. Consequently the time-integrated source coefficients on a spatial core of radius M satisfy the improved majorant
\[
 C\frac{\min(1,A/|u|)}{|A-x|+|A-u|}.
\]
For \(A=1\) its integral on \(|(x,u)|\le M\) is \(O(1+\log^2 M)\), by the integrable local reciprocal and by summing dyadic far annuli (each annulus contributes at most \(C[1+\log r]\)). The two source derivative prefactors are bounded by \(\Omega=|p|+|q|\). For the far tail separate frequency directions into those with tangent pairing comparable to \(\Omega\) and the resonance neighborhoods with transverse pairing comparable to \(\Omega\). The cutoff-uniform bounds proved above therefore give at worst \(C\Omega^{-2}(1+\log M)/M\) as \(\Omega\downarrow0\). Taking \(M=\Omega^{-3}\) bounds the full removed amplitude by \(C\Omega[1+\log^2(1/\Omega)]\). Scaling the spatial positions by A and times by \(A^2\) gives the corresponding bound \(C v[1+\log^2(1/v)]\) with \(v=A(|p|+|q|)\) at A>0. The A=0 kernel is identically zero by the unsourced Neumann branch sum. At exactly \(p=q=0\) the separate closed-chain argument gives zero. Thus the amplitude is continuous at the origin as well. This is a bound, not a two-variable leading expansion.
