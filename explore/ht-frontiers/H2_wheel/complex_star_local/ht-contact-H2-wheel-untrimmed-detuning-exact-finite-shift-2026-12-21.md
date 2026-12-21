# Exact untrimmed finite shift of the physical complete H=2 split fibre

Fix \(a=i\), let \(b=(T-i)/(1+i)\), and use the principal local finite part at the separated stars of the original real split cube, including the canonical transverse half-space pairings and radially integrable vertex completions. Let \(F_{\rm end}\) be the absolutely integrable complete **angular-limit** split density at \(T=0\) in this nonreal shape. Then the two untrimmed finite-part paths obey
\[
\boxed{\begin{aligned}
 F_{\rm fp}(T=\epsilon)&=F_{\rm end}+o(1),\\
 F_{\rm fp}(T=i\epsilon)&=
 \frac{13808\sqrt2\,\pi}{567567}\,\epsilon^{-1/2}
 +F_{\rm end}+\frac{\pi^2(109+181i)}{40320}+o(1),
 \qquad \epsilon\downarrow0 .
\end{aligned}}
\]
Thus removing the leading tilted divergence still does not give the positive-real detuning limit. This is an **untrimmed complete split fibre** at fixed outer complex rates and exact radial detuning parameter \(\epsilon=|T|\), not an outer integrated wheel period, a coordinate-free anomaly under fractional detuning reparametrization, or a claim about other contour prescriptions.

## Exact longitudinal finite coefficient

The lower weighted jets cancel as in the preceding actual detuning theorem. The regular angular branch's first relevant source polynomial is its joint degree-nine jet. The exact endpoint transverse order-ten identity implies that this degree-nine polynomial is divisible by \(T\). Hence after scaling \(w=T(u-s)\) its normal degree is at most eight, and the exact tilted polynomial master applies. At \(\theta=\pi/2\) the full signed regular trace integral, **divided by the common angular \(\pi\)** and before multiplying the coordinate Jacobian, star prefactor, and detuning phase, is the following exact Gaussian-rational polynomial in the longitudinal coordinate:
\[
 {\mathcal B}_{\pi/2}(s)=
    \frac{128(109+181i)}{11025}\,s^9(s-1)^9 .
\]
The source-reconstructing script sums the longitudinal polynomial symbolically (it is not interpolated from sample points); its fixed-center value is \(-(109+181i)/22579200\). The physical factors are the normal Jacobian \(2\), the angular \(\pi\), the star scale \([s(1-s)]^{-11/2}\), and the phase \(e^{-2i\theta}=-1\). Thus the physical finite normal shift density is
\[
 B_{\pi/2}(s)=\frac{256\pi(109+181i)}{11025}\,[s(1-s)]^{7/2}.
\]
At \(s=1/2\) it reproduces \(2\pi(109+181i)/11025\). Its integral, using \(B(9/2,9/2)=35\pi/32768\), is exactly \(\pi^2(109+181i)/40320\). For positive real \(T\) the tangent master vanishes on every polynomial of degree at most eight by its two aligned cut traces, so this regular contribution is zero there. The singular quartic tangent master gives the already proved all-\(s\) coefficient \(13808\sqrt2\pi/567567\) along \(T=i\epsilon\) and zero along \(T=\epsilon\).

## Uniform matching at finite accuracy

To justify untrimming at \(O(1)\), split the actual compact numerator into its regular degree-nine homogeneous jet plus a remainder of joint order ten; and \(T^{9/2}\) times its singular degree-four homogeneous jet plus a remainder of joint order five. Near the bright vertex \(s=z\) and \(r=|w|\le c s\), the relative polydisc estimates in the leading-order proof strengthen the remainder bounds to
\[
 |R_{\rm reg}|\le C s^{7}(\epsilon+r)^{10},\qquad
 |R_{\rm sing}/T^{9/2}|\le C s^{6}(\epsilon+r)^5.
\]
The powers of \(s\) follow by extracting the degree-ten or degree-five remainder from the same relative polydisc radii \(s\), whose regular/singular block bounds are \(Cs^{17}\) and \(Cs^{11}\). These also give derivatives for the compact scaled normal tests.

For the intermediate tube \(M\epsilon\le s\le\delta\), normalize \(w=T\zeta\), the bright star by \(s\epsilon\) and the dark one by \(\epsilon\). Their transverse distributions are then uniformly controlled: \(\epsilon/s\le1/M\) makes the scaled actual stars smooth perturbations of the separated linear pair, with the opposite factor regular near each star. The singular remainder contributes at most \(C\sqrt\epsilon\,s^{1/2}\) per \(ds\). On the bounded core this follows by scaling; in the far normal tail it is the direct bound \(\epsilon^{9/2}s^{1/2}\int_{R\epsilon}^{cs}r^{-5}dr\). The regular remainder contributes \(O(\epsilon s^{3/2})\) on the core and is dominated by \(C s^{3/2}r^{-1}\) in the unscaled far region. The latter is integrable in normal area and longitudinal \(s\), and converges to the actual angular-limit density there. Its \(T=0\) expression is also integrable at the diagonal and its vertices by this bound and the separate axis estimates.

The regular degree-nine jet carries an explicit \(T\); in the far normal region its numerator is therefore bounded by \(C\epsilon s^8 r^8\), and direct integration gives a uniform \(Cs^{5/2}\) longitudinal contribution. The same bound holds on the scaled core from the finite-part pullbacks. This permits untrimming of its exact tangent limit by dominated convergence and gives the finite integral of \(B_\theta(s)\) above.

For the singular leading jet, the actual scaled integral differs from its linear model by \(O(\epsilon/s)\) times a bounded \(s^{3/2}\) weight before its \(\epsilon^{-1/2}\) prefactor. On each bounded normal core this follows from smooth finite-part pulls; the scaled nonlinear correction is \(O((\epsilon/s)(1+|\zeta|)^2)\). In the far normal tail its relative effect is \(O((\epsilon/s)|\zeta|)\), with moving principal cut strips of that same angular width. The degree-four polynomial and inverse-star radial order eleven make this error integrable. The absent model tail beyond \(r=c s\) is \(O((\epsilon/s)^5)\). Therefore the actual-minus-model error is \(O(\sqrt\epsilon\,s^{1/2})\) after the pole prefactor, integrable all the way down to \(M\epsilon\). The omitted model mass for \(s<M\epsilon\) is \(O(\epsilon^3)\) because \(C_{\pi/2}(s)=O(s^{5/2})\), and is identically zero on the real path. These estimates show that the leading subtraction leaves no further finite boundary-dependent singular-branch constant in this prescription.

## Endpoint and off-tube checks for the two paths

The bounded \(\epsilon\)-scaled vertex charts contribute \(O(\epsilon^2)\) in both paths. For \(T=i\epsilon\) this is the exact separate star-ray/axis theorem. For \(T=\epsilon\), the bright ray is \(x=(1-\epsilon)z/(1+\epsilon)\), \(y=(1-\epsilon)z/(1+\epsilon^2)\), and its dark reflection crosses the single face \(z=0\) transversely. In the bright vertex scaling \(X=\epsilon Y\), the limiting dark line is \(Y_x=Y_z+2,\ Y_y=Y_z+1\), and the other scaled star there is \(Y_z+1-i\), nonzero and off its cut. On the limiting bright diagonal the scaled companion is \(1\). Thus the same separate-star pairing and radially integrable angular vertex estimates apply. The source row power bound \(\epsilon^2\) is path-independent between these two fixed phases.

Outside the narrow diagonal tube at a pure vertex, the previous axis estimate gives rowwise radial bounds with exponent at least \(3.5-K\) and angular rate \(O(\epsilon^{\min(K,9/2)})\). Thus all \(K>0\) contributions tend to zero there; the \(K=0\) absolute dominant is integrable and converges to its angular-limit value. Elsewhere the two axis collars are separated, uniformly absolutely integrable by the exact source pair valuations and non-antipodal phases; off these and the diagonal tube the densities are regular except for bounded moving cut jumps. Taken with their reflected copies these cover the whole cube. They prove both the absolute integrability of \(F_{\rm end}\) and that no additional \(O(1)\) endpoint term was lost by initially trimming the split ray.

The companion exact source replay verifies the longitudinal regular master polynomial and the final elementary Beta integral. The already verified lower-jet cancellation, leading all-longitudinal coefficient, and tilted plane master are required independent inputs. The formulas above define the finite comparison at fixed physical \(T\), with no unmentioned adjustment of the detuning scale.
