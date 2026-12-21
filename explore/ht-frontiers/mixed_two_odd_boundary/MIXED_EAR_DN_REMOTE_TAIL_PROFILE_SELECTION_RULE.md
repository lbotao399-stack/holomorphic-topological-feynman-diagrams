# Remote-support selection rule for arbitrary nonnegative odd primitive profiles

The finite positive quadratic is not limited to translating one fixed compact bump. Fix \(P\ge10^6\). Let \(H\) be any nonzero integrable nonnegative even smooth derivative supported in \(|p|\ge P\), and \(h(u)=\int_0^u H(s)ds\). There is **no upper support requirement**, and no uniform bound on the smoothing derivatives of \(H\) is required. Rescale the marker so \(\int_P^\infty H(s)ds=1\); the general case follows by positive scaling. For the same actual compensated equal-chord DN labels, this profile has exactly one physical linear-cusp tuner \(a_H\), with
\[
0<2-a_H\le56/P,\qquad Q(a_H;h)>10^{-3}M_2,\qquad
M_j=\int_P^\infty s^{-j}H(s)\,ds.
\]
In particular these profiles cannot be double-tuned by varying their physical source. Their actual tuned amplitude is positive for all \(0<w\le10^{-13}\). This is a marker-class obstruction: in the negative-cubic construction the centered component is essential for moving outside the remote-support cone.

## Arbitrary remote tails and exact kernel control

Apply the uniform passive bounds in [the remote finite-width proof](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_EQUALITY_VALUE_SCALE.md) pointwise on \(p\ge P\). They give 
\[
40 C(a;h)=\lambda(a)M_2-\kappa(a)M_3+O(M_4),
\]
with error at most \(1600M_4\) and source-derivative error at most \(2000M_4\). The signs in that proof transfer without an upper support edge, since \(M_4\le M_3/P\le M_2/P^2\); \(M_2,M_3>0\) because \(H\) is nonzero. At \(a=2\) the cusp is negative, at \(a=0\) positive, and its derivative is strictly negative throughout \(0\le a\le2\) using \(\lambda'\le-3/8\), \(|\kappa'|\le27\). The earlier positive-source argument excludes \(a\le0\). The same collar bound gives \(2-a_H\le56/P\). More precisely,
\[
2-a_H=\frac{30}{7}\frac{M_3}{M_2}
 +O\!\left(\frac{M_4}{M_2}+\left(\frac{M_3}{M_2}\right)^2\right),
\]
uniformly over this class. This follows first by bounding \(2-a_H=O(M_3/M_2)\) using \(M_4/M_3\le1/P\), then Taylor expanding \(\lambda,\kappa\) at 2.

## Gaussian shell transfer and actual response

Write \(h\) as the nonnegative superposition of odd unit steps at thresholds \(s\ge P\); for the Gaussian-smoothed derivative the corresponding kernel is the sum of the two densities at \(\pm s\). This is only an integration representation, not a distributional change to the physical profile. At each shell the transformed \(L=z/s^2\) Gaussian estimates in the preceding proof apply unchanged. In fact their shift is bounded by 1 rather than the 2 allowed for a translated unit-width bump. The shape, primitive, and differentiated estimates are absolute and scale \(s^{-2}\), so Tonelli for positive envelopes and Fubini for signed amplitudes justify integrating the shell estimates against \(H(s)ds\), even for unbounded support. For the quadratic, the replacements of scaled smoothed convolutions and radial ratios cost at most \((10240+960)/(30s)\) after multiplying a shell coefficient by \(s^2\). Replacing the common source \(a_H\) by 2 instead costs \(152|2-a_H|/30\le8512/(30P)\). Thus the error from \(21/10240\) in each scaled shell quadratic is less than \(22000/(30P)\). Integrating gives \(Q(a_H;h)>10^{-3}M_2\). The uniform remainder applied shell-by-shell gives \(|xF(w)-Qw^2|\le10^9M_2w^3\) at the exact linear tuner, for \(w\le1/4\); hence strict actual positivity on the stated punctured interval. All central/radial regulator and parity conventions are unchanged.

At equality, \(h(1)=0\) and the primitive shell formula proves \(A_{\log}=0\). The same exact radial arctangent kernel as the translated proof gives
\[
A_{\rm even}=\frac7{96}M_2+O(M_3+|2-a_H|M_2).
\]
The constants in these ratios are unaffected by the remote tail shape or its total mass normalization. No claim is made about the sign of the full equality value.


For clarity, unbounded \(H\) (despite finite derivative mass) causes no hidden Lipschitz assumption at equality: all relevant means stay in \([-2,2]\) near \(w=1\). For each remote threshold \(s\) the preceding Gaussian differentiation bounds supply uniform bounded mean derivatives of the smoothed insertions (take the supremum of \(\sqrt\alpha e^{-\alpha s^2/16}\)); their integrals over the probability shell law preserve those bounds. For the plus-ray replacement by \(h(1+\delta\theta)=0\), the required bound follows directly from Gaussian leakage, \(|E h(m_+ +\sigma Y)|\le\|h\|_\infty\Pr(|\sigma Y|\ge P-2)\le C\min(1,(tR)^{-1/2})\). The minus-ray primitive remains bounded and dominated by \(e^{-4L}L^{-1/2}\). Thus the equality proof's differentiated and nondifferentiated estimates extend to this remote class without imposing bounded unsmoothed derivative norms.
