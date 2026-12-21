# Unbalanced radial gaps and cancellation comparison for actual local anchor pinches

Canonical equal-disk imaginary hyperbolic threshold, actual site profiles and actual finite angular kernel. This proves the logarithmic coefficient of each **compact local opposing pinch patch, including all radial-gap ratios**, and a noncancellation statement for suitable compact center cutoffs. It is not an assertion about the unrestricted global center integral or its analytic continuation.

## 1. Uniform bound including small relative gaps

Use the exact double-pinch coordinates and exponent conventions of the preceding proof. In particular \(A,B>0\) are the two radial anchor gaps, \(E=A+B\), \(\lambda=A/E\), \(\mu=1-\lambda\). Scale the transverse center and two angular coordinates by \(E\). At fixed radial gaps the opposing pair's integral is denoted \(I(A,B)\). The actual complex angle amplitude is the finite angular \(A_{\rm fin}\), not an arbitrary replacement. We show, on a fixed sufficiently small compact cutoff of the opposing pinch for any of the three anchor pairs, the uniform bound
\[
 |E^{\gamma} I(A,B)|\le
 C\left[1+\lambda^{-1/2}(1+|\log\lambda|)^2
                    +(1+|\log\mu|)^2\right],
 \qquad \gamma=P+Q-1,
\]
where \(P,Q\) are the two sums of paired site exponents minus one. The bound is integrable against \(d\lambda\) on \((0,1)\). The canonical pairs have \(\gamma=2,2,1\), respectively for \((0,3),(3,5),(0,5)\).

The basic absolute two-angle estimate is as follows. A single paired site, at scaled transverse center \(t\) and relative gap \(\omega\), has opposing real phases \(t\cos\zeta\pm c\sin\zeta/E\) (possibly with the sign of \(t\) reversed), with \(c\) bounded away from zero and \(\zeta\) the unscaled orientation displacement. Let \(R=|t|+\omega\). For exponents \(p,q\), its absolute scaled orientation integral is at most a constant times
\[
 R^{-q}\int_0^{CR}(\omega+v)^{-p}\,dv
 +R^{-p}\int_0^{CR}(\omega+v)^{-q}\,dv+R^{1-p-q}.
\]
Indeed within scaled angle \(O(R)\) one phase has modulus plus gap at least a constant times \(R\), because their sum is \(2t\cos\zeta\); the other has uniformly bounded nonvanishing angular Jacobian. Outside that angle range both phases are comparable to the scaled angle in modulus. All constants are uniform on sufficiently small original charts.

If \(\lambda\le1/2\), the \(u\) denominators are regulated on the scaled scale (\(\mu\ge1/2\)). Apply the absolute estimate to both sites. The y exponents are either \(3/2,1\) or \(1,1\); integrating the possible small-\(t\) singularity gives respectively
\(O(\lambda^{-1/2}(1+|\log\lambda|)^2)\) or \(O((1+|\log\lambda|)^2)\).
The large-\(|t|\) product is integrable: the y profile has decay at least \(t^{-1}\) up to a logarithm and the u profile at least \(t^{-1/2}\) up to a logarithm. The same tail bound holds if \(u\) does not have exponent two.

If \(\mu\le1/2\), only the exponent-two \(u\) factor needs cancellation. When it is present, use the two exact independent \(u\)-cosines as coordinates for (transverse center, \(u\)-angle), at fixed center longitudinal coordinate and \(y\)-angle. Their scaled map is a smooth diffeomorphism with Jacobian and inverse derivatives bounded uniformly on the local chart, as follows from the double-zero geometry. Integrate by parts once in the scaled exponent-two cosine, holding the other \(u\) cosine fixed:
\[
 (\,\mu+iS_u C\,)^{-2}
             =-\frac{1}{iS_u}\partial_C(\,\mu+iS_u C\,)^{-1}.
\]
The compact cutoff has no boundary term. Derivatives on \(y\) denominators are bounded by their original sizes times a uniform constant, since their scaled real gap \(\lambda\ge1/2\). Jacobian, smooth factors and cutoffs remain bounded. The actual finite angular amplitude also has bounded scaled derivative: near the diametral corner, the imaginary gap \(q\) is comparable to
\(\sqrt{E^2+w^2}\) in the relative angular separation \(w\), its \(w\) derivative is bounded, and the proven joint normal form and its positive-sector analytic collar give
\(|\partial_w A_{\rm fin}|\le C(1+|\log E|)\).
The coordinate differentiation in a scaled cosine supplies a factor \(E\). Thus no unproved smooth extension of the angular amplitude at the final corner is used.

Return to the ordinary scaled coordinates in the absolute estimate, now with \(u\)-exponents \((1,1/2)\) or \((1,1)\). After integrating the possible \(|t|\le1\) singularity they give \(O((1+|\log\mu|)^2)\), and the large-\(|t|\) tails still have integrable products with the y estimate. This proves the stated uniform, ratio-integrable bound. Factors that are not among a selected pair stay uniformly nonzero on the local chart. The argument uses the nonzero cutoff support, not a nonlinear extrapolation of the linear pinch alone.

## 2. Radial coarea, all ratios, and exact pair phases

For fixed \(\lambda\in(0,1)\), the previous comparable-gap scaling and ordinary absolute dominated convergence on compact ratio intervals give the linear pinching coefficient with the actual corner amplitude. The bound just proved dominates the \(\lambda\)-integral independently of \(E\); hence extending from compact ratio intervals to all ratios is valid by cutting two small endpoint intervals and sending their lengths to zero after the shape limit. In radial variables \(dA\,dB=E\,dE\,d\lambda\); at the actual incoming regulator \(A,B\ge A_{\min}=\cos(\alpha a)\). For \(E\gg A_{\min}\) the \(\lambda\)-interval fills \((0,1)\), and the end region \(E\le L A_{\min}\) for fixed \(L\) contributes only bounded log-length and the same ratio-integrable majorant. Thus an \(E^{-2}\) coefficient independent of \(\lambda\) gives its entire leading \(\log(1/A_{\min})\), not just the earlier factor \(1/3\) from the comparable wedge. An \(E^{-1}\) patch is uniformly integrable radially. The statement is for the actual complex amplitude, since the only nonabsolute endpoint sector was handled by the indicated exact integration by parts.

Here are the linear model constants and phases at the opposing corner, before \(128\sqrt\pi\) and before positive local center factors.
- Pair \((A_0,A_3)\): exponents y \((3/2,1)\), u \((1/2,2)\); then \(P=Q=3/2\), \(\gamma=2\). The exact two angle plus transverse convolution constant is \(2\pi^2\). Remaining exponents at \(A_5\) are \((1,1)\), giving real positive opposite-factor product. The common finite angular corner value is \((2/\pi)\log\pi+i\), nonzero. Thus the coefficient of the actual compact-patch logarithm is \(2\pi^2[(2/\pi)\log\pi+i]{\cal M}_{03}\), where \({\cal M}_{03}>0\) is the compact center weight previously defined for a nonnegative patch cutoff. The two antipodal opposing orientations give the same value for matched cutoffs, not cancellation.
- Pair \((A_3,A_5)\): exponents y \((1,1)\), u \((2,1)\); \(P=1,Q=2,\gamma=2\). The corresponding constant is \(\pi^3\), obtained by the same exact gamma convolutions. The remaining \(A_0\) exponents are \((3/2,1/2)\), so its phase at opposing directions is \(e^{-i(\pi/2)\operatorname{sgn}c_0}\), purely imaginary. Antipodal orientations with matched center weights/cutoffs cancel the **leading** log, because the common finite corner amplitude is identical and the phase reverses. This does not show that the resulting remainder is bounded.
- Pair \((A_0,A_5)\): exponents y \((3/2,1)\), u \((1/2,1)\); \(P=3/2,Q=1/2,\gamma=1\). The ratio-integrable estimate makes this patch radially integrable and there is no logarithmic leading divergence of the above type.

The factors \(dA\,dB\) exactly replace the pair of radial hyperbolic volume factors along this imaginary continuation by the elementary \(d(\cos(\alpha r_j))=-\alpha \sin(\alpha r_j)\,dr_j\). The scaled local gamma profile and weights are identical to the earlier proof; only its ratio integration has been enlarged.

## 3. A full-orientation noncancellation statement with a verified compact center cutoff

Choose a smooth nonnegative center cutoff compactly supported in a small neighborhood of a finite interior segment of the \(A_0A_3\) geodesic, disjoint from the other two ideal sides, and nonzero on a subsegment. One can now include **all angles and all radial gaps** at these centers. The only opposing double-zero patches are the two \(A_0A_3\) antipodal orientations, whose just-proved leading logarithms add. Other patches do not produce a canceling leading term:

* When the site vectors are not opposite, the common center direction may be chosen along their sum (or along the one singular site's direction if the other is nonsingular). Use horizontal transport of both angle directions together. It preserves the relative angle and all radial distances, so the actual angular kernel is constant under this center differentiation. Thus the same-sign nonstationary theorem applies to its smooth site and cutoff factors even at a coincident-size geometric cusp in the angular amplitude. Away from the antipodal double corners those angular values are uniformly bounded. A finite partition of unity on the compact center and the closed radial/angle ranges suffices.
* At an antipodal simple zero the two independent angular coordinates control the two single factors. If exponent two is present, it is only at \(u\), and one angular integration by parts reduces it to one, at cost at most \(C(1+|\log(A+B)|)\) from the actual angular derivative. The y exponent is at most \(3/2\). The remaining angular integrals are bounded radially by a product of a possible \(A^{-1/2}\), logarithmic factors of \(A,B\), and \(1+|\log(A+B)|\), which is integrable. If a site is away from zero no factor is needed. These estimates are uniform on a compact simple-zero patch with the other anchor factors separated.
* At the antipodal limit, a double zero at one site is automatically a double zero at the other (opposite vector reverses both cosines). Thus there is no additional antipodal mixed simple/double case missed by the two previous patch types. A radial variable away from its boundary simply regularizes that site's factors and is included in the bounded cases.

It follows that with this compact center cutoff the unrestricted radial/orientation integral has a genuine nonzero incoming logarithmic leading divergence, with the sum of the two \(A_0A_3\) local coefficients. This is stronger than a radially restricted sector result, but **not** a statement for the unrestricted center integration of the canonical physical problem. In particular no estimate here controls the large-center tail or its joint limits with the imaginary threshold, and the matched \(A_3A_5\) result cancels only its leading logarithm.

