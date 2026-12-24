# All nonzero junction resonances and joint origin continuity for the nonparallel rank-four chain

Use the same nine-edge all-D graph and holomorphic data as POSITIVE_ANCHOR_NONPARALLEL_UPPER_AND_JOINT_LIMIT.md, with real anchor \(A\ge0\), two junction cosines, and unsourced ears. The full normalized lower chain admits joint cutoff removal for **every** fixed \((p,q)\), including the nonzero axes and diagonals. The earlier exact signed Ward bulk formula applies at every nonzero frequency vector, with its oscillatory meaning. No extra distribution is assigned on the resonant lines. The resulting ordinary amplitude is jointly continuous in the two momenta, including the origin. At literal zero it is \(-16\pi^2/9\); more quantitatively, for \(v=A(|p|+|q|)\) sufficiently small,
\[
\left|K(A;p,q)+16\pi^2/9\right|
\le C v^{1/3}\,[1+\log(1/v)]
\]
when \(v>0\), and equality to the constant when \(v=0\). This uses an anchor comparison on the full normalized frequency sphere, not a separated-corner sum or an extrapolation from generic frequencies at fixed angle.

## Exact cancellation of the three potentially resonant conical modes

The folded signed Ward recurrence and its cutoff-independent time majorants are those of POSITIVE_ANCHOR_NONPARALLEL_WARD_BULK_LIMIT.md. For one exponential component use signed p,q and one real representative e image \(\sigma\). Write \(z_b=A-u,z_c=A-w,z_e=u-\sigma w\). Up to the common factor i, the three b,c,e time/spatial alternatives (with shared ear factors suppressed) are
\[
q h_b D_bF_cF_e-p h_c D_cF_bF_e-(\sigma p+q)h_e D_eF_bF_c .
\]
Their hol coefficients are independent of positions and satisfy \(b h_b+c h_c+e h_e=0\) at every allowed split (and after the exact symmetric averaging). The identities below are per image and hold at finite time cutoffs.

* **p=0, u-dominant cone** \(|u|\ge2|w|\). The tangent \(\partial_u\) has zero phase. The b,e terms combine with \(D_bD_eF_c\) and bracket
\[
h_b z_e/e-h_e z_b/b
=-c h_c z_e/(be)-h_e(z_b+z_e)/b,\qquad z_b+z_e=A-\sigma w .
\]
In the first term use \(cF_c=z_cD_c,\ D_b/b=F_b/z_b,\ z_eD_e/e=F_e\). This returns the c spatial slot with gain \(|z_c/z_b|\). In the second trade \(D_b/b\) in the same way; it returns the e spatial slot with gain \(|A-\sigma w|/|z_b|\). Thus both are bounded by the ordinary time majorants times \(C(A+|w|)/|u|\) at large u.
* **q=0, w-dominant cone** \(|w|\ge2|u|\). The c,e terms combine with \(D_cD_eF_b\) and bracket
\[
h_c z_e/e+\sigma h_e z_c/c=-b h_b z_e/(ce)+h_e(\sigma z_c-z_e)/c,\qquad
\sigma z_c-z_e=\sigma A-u .
\]
Trade \(bF_b=z_bD_b,\ D_c/c=F_c/z_c,\ z_eD_e/e=F_e\) in the first term and \(D_c/c\) in the second. This gives ordinary b/e spatial slots with gain \(C(A+|u|)/|w|\).
* **q+\(\sigma p=0\), active diagonal cone** with \(|u|,|w|\) comparable and \(|z_e|\) small relative to their common large scale R. The e slot vanishes. The b,c terms combine with \(D_bD_cF_e\) and bracket
\[
\sigma h_b z_c/c+h_c z_b/b
=h_c(z_b-\sigma z_c)/b-\sigma e h_e z_c/(bc),\qquad
z_b-\sigma z_c=(1-\sigma)A-z_e .
\]
The first term trades \(D_b/b=F_b/z_b\); the second trades also \(eF_e=z_eD_e\) and \(z_cD_c/c=F_c\). They give ordinary c/e spatial slots with gain \(C(A+|z_e|)/R\). In particular both diagonal signs are covered, by the literal reflected image sign and the signed Fourier component, not by declaring a source odd.

On the respective fixed-width normal strips (bounded w, bounded u, or \(|z_e|\le1\)) the ordinary time majorant is \(C/R\) with at most integrable anchor-line factors in the bounded variable. The extra gain makes the strip contribution integrable like \(R^{-2}\). Outside these fixed strips in the corresponding relative cone, integrate twice in the nonzero transverse phase: \(\partial_w,\partial_u,\partial_u\) respectively (either junction suffices on the diagonal). Derivatives of order j give the usual inverse-small-residual factor of that order. In the axis cones choose strips covering both shifted roots \(\pm A\); all differentiated residuals are outside them, while the remaining large-coordinate residuals are of order R. On the diagonal after the trades the only potentially small differentiated residual is \(z_e\), with two powers controlled outside its unit strip. Derivatives of the explicit gain numerators lose no more than the same inverse-normal bounds, and their large denominators are safe. Therefore the fixed-R integrated transverse mass is at most \(C(1+\log R)/R^2\), uniformly in cutoffs. Other cones have nonzero protected tangents and use the earlier two-IBP estimate. In the comparable cone outside the relative diagonal strips all hub and cross-edge residuals are large, so use whichever of p and q is bounded below, rather than insisting on the u derivative at p=0. This proves full bulk convergence at each fixed nonzero resonance; the already proven upper theorem applies without any nonresonance condition.

## Uniformity near the nonzero resonances

In each possibly resonant cone split the signed frequency expression into the exact resonant contraction above and a correction proportional to the tangent frequency \(\omega\) (respectively p, q or \(\sigma p+q\)). For a compact set of full nonzero vectors, if \(|\omega|\) is small, the chosen transverse phase stays bounded away from zero. The main contraction has the uniform tail just proved. The correction, after the standard fixed transverse strips and two own-normal integrations by parts, has fixed-R mass \(C|\omega|/R\) before any tangent integration. This uses the ordinary \(C/R\) time bounds, with no resonance gain. The transverse strips can be preserved in the next step because the cone tangent protects the small residual(s).

On \(M\le R\lesssim1/|\omega|\) retain this bound. If the interval is nonempty, its contribution is \(O(|\omega|\log(1/(M|\omega|)))\), which is \(O(1/M)\). On the remaining part use two tangent integrations by parts with phase divisor \(|\omega|^{-2}\), giving \(C|\omega|^{-1}\int_{\max(M,1/|\omega|)}^\infty R^{-3}dR\le C/M\). Smooth masks at the transition scale cost the same inverse-radius factors. If \(\omega=0\) this correction is absent; if \(\omega\) is bounded away from zero one instead uses the earlier tangent estimate directly. Uniform compact frequency tails are thus \(O((1+\log M)/M)\), including resonances. Combined with compact-space domination, this proves ordinary continuity off the zero frequency vector. These statements are also uniform for A in a bounded interval in the far cones, with the fixed normal strips chosen to cover all shifted anchors in that interval.

## Uniform small-anchor comparison and the joint frequency origin

Let \(W_A(u,w)\) denote the finite sum of the absolute, already time-integrated Ward scalar **coefficient** majorants, without the bounded frequency weights. The time measures have exact scaling \(W_A(u,w)=A^{-1}W_1(u/A,w/A)\) for \(A>0\), since the three-spatial-direction slot count and effective heat scales give degree -1 in the two retained real coordinates after time integration (equivalently use the conductance density with six variables, numerator five residuals, and scale each conductance by \(A^{-2}\)). The earlier compact integrability and far estimates give \(\int_{|u|+|w|\le R}W_1\le C(1+R)\). Thus a disk \(|u|+|w|\lesssim\delta\) has mass \(O(\delta)\) uniformly for \(A\le\delta\). At A=0 the unshifted far-table integrations apply homogeneously at all nonzero u,w: because the two anchor groups have magnitudes exactly \(|u|,|w|\), including highly unequal sizes, they give \(W_0\le C/\max(|u|,|w|)\) outside null lines. This gives the same disk bound at A=0.

For \(R=|u|+|w|\gg A\), the scale-one far/axis estimate gives
\[
W_A(u,w)\le\frac C R\left(1+\mathbf 1_{|u|\le C_0 A}\sum_{\tau=\pm1}(A/|A-\tau u|)^{1/2}
+\mathbf 1_{|w|\le C_0 A}\sum_{\tau=\pm1}(A/|A-\tau w|)^{1/2}\right).
\]
For both variables outside these strips the all-large/table bound applies; inside, we harmlessly enlarge the weaker \(-1/4\) exponent to \(-1/2\) with a constant on the indicated strips. Hence on a disk of radius M the mass of the union of strips \(|u|\le C\delta, |w|\le C\delta, |u\pm w|\le C\delta\) is \(O(\delta[1+\log(M/\delta)])\) for \(A\le\delta/2\): outside the central disk, integrate the \(1/R\) along strips of fixed width \(\delta\); the added axis terms have transverse integral \(O(A)\le O(\delta)\). These are coefficient bounds, hence uniform for bounded normalized frequencies.

Outside these strips every potentially A-shifted residual has size at least a fixed multiple of \(\delta\) along interpolation from 0 to A. A derivative of any heat factor therefore costs \(C/\delta\) times the weakened version of the same coefficient envelope. Hol coefficients are independent of A. The mass of the disk is \(O(M+A)\), so the compact difference there costs at most \(C AM/\delta\) for \(M\ge1\). Use the common far tail \(C(1+\log M)/M\) over the sphere \(|p|+|q|=1\), including its exact axes and resonances. Taking \(M=A^{-1/3},\delta=A^{1/3}\) for small A proves
\[
\sup_{|p|+|q|=1}|K(A;p,q)-K(0;p,q)|
\le C A^{1/3}[1+\log(1/A)] .
\]
The actual A=0 value on this full sphere is \(-16\pi^2/9\) by the independent two-wave zero-anchor projective theorem. Finally overall spatial dilation by \(s=|p|+|q|\), time dilation by \(s^2\), pulls back the heat variables and hol differential currents exactly. After the verified joint removal it gives \(K(A;p,q)=K(sA;p/s,q/s)\) for \(s>0\). The displayed uniform estimate proves the stated origin bound. The literal zero tuple at positive A was evaluated by the separate closed-form upper-chain argument and has the same value. No contact distribution or priority claim is implied.
