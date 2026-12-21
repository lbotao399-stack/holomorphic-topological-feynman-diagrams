# Explicit finite narrow tanh onset

Use the same two physical competing DN labels and oriented normalization as MIXED_EAR_DN_TUNED_QUADRATIC_NARROW_TANH.md. If \(0<\delta=B/x\le2^{-15}\), the finite physical cusp has exactly one root in \(-51/100<\gamma<-47/100\), and at it the quadratic is strictly negative. If \(0<\delta\le2^{-32}\), this is the unique root on the full \(|\gamma|<2\) compensated-source range. The sign refers to the small-ratio quadratic, not any all-ratio statement. These are conservative sufficient scale bounds, and neither fills the remaining intermediate-scale gap to the earlier broad-marker theorem.

## Uniform finite-scale transfer

At fixed \(\theta,t,r\), write \(\sigma=\sqrt{\theta(1-\theta)/(tr)}\), \(p\) for the Gaussian density at this scale with mean \(1-\theta\), and \(Z\) for the symmetric density \(\tfrac12\mathrm{sech}^2 z\). The derivative term after dividing the finite cusp/quadratic by \(\delta\) is \(2\mathbb E p(\delta Z)\), while its narrow limit is \(2p(0)\). Since \(\|p\|_\infty\le1/\sigma\), \(\|p'\|_\infty=\sqrt{2/(\pi e)}\,\sigma^{-2}<1/(2\sigma^2)\), and \(\mathbb E|Z|=\log2<1\), its error is bounded by \(\min(2/\sigma,\delta/\sigma^2)\). The normalized primitive compares \(\tanh(u/\delta)\) to \(\operatorname{sgn}u\); the \(L^1\) distance of these functions in \(u\) is \(2\delta\log2\). Multiplying by the sharper density cap \(1/(\sqrt\pi\sigma)\) gives primitive error \(<\delta/\sigma\).

At \(\theta=\delta^2,1-\delta^2\) split the first error's integral in \(\theta\), using the first alternative in the short endpoint pieces and the second in the middle. For \(\delta\le1/4\), \((1-\delta^2)^{-1/2}<5/4\), which gives the exact transfer bounds
\[
\int_0^1 |\text{derivative error}|\,d\theta
 \le \delta[10\sqrt{tr}+4tr\log(1/\delta)],\qquad
\int_0^1|\text{primitive error}|\,d\theta\le\pi\delta\sqrt{tr}.
\]
These are applied after bounding the split polynomial prefactors by their sup norm; no assumption of independence in \(\theta\) is used.

## Explicit bounds in the tuner bracket

Put \(a=-\gamma\) and take \(47/100\le a\le51/100\). The prefactors in \(Q_0\) have absolute bounds 3 and \(3t\) for derivative and primitive respectively. Set \(\delta_0=2^{-15}\), \(r\le1\). Since \(\delta\log(1/\delta)\) is increasing on this range, it is at most \(15\delta_0\log2<(21/2)\delta_0\). For the normalized cusp \(40C/\delta\), the exponential moments satisfy \(\mathbb E\sqrt t\le1,\ \mathbb Et=1,\ \mathbb Et^{3/2}<2\), so the error is less than
\[
\delta_0[30+12(21/2)+6\pi]<176\delta_0.
\]
For the normalized quadratic \((189/8)D/\delta\), the absolute outside weight is bounded by \(w=t^2/3+t\) with Gamma shape \(1/2\). Its moments obey \(\mathbb E(w\sqrt t)\le17/16,\ \mathbb E(wt)=11/8,\ \mathbb E(wt^{3/2})\le87/32\); the two inequalities follow from \(\sqrt t\le(1+t)/2\). Thus the error is less than
\[
\delta_0[30(17/16)+12(21/2)(11/8)+3\pi(87/32)]<232\delta_0.
\]
For the derivative in \(a\) of the normalized cusp, differentiate the prefactors, bounded now by 4 and \(7t\). This gives a derivative error \(<253\delta_0\) by the same exponential moments.

The companion directed replay strengthens the previous checkpoint to exact rational endpoint assertions: the limiting cusp endpoints in its auxiliary normalization exceed \(186/100000\) and are below \(-195/100000\); the quadratic is below \(-367/100000\) on the whole bracket, and the cusp derivative is below \(-1/10\). Convert to the preceding normalized physical formulas by multiplying the cusp (including its derivative) by \(4/\mathrm B(1/2,11/2)>4\), and the quadratic by \(8/[\pi\mathrm B(1/2,5)]>3\). The transfer bounds are strictly smaller than the indicated margins. This proves endpoint opposite signs, negative derivative in the bracket, and negative quadratic everywhere in it for every finite \(\delta\le 2^{-15}\).

## Excluding all other roots at a still narrower explicit scale

For \(0\le a\le2\), write the narrow limiting normalized cusp as \(M(a)N(a)\), where \(M(a)=\mathbb E_{r,\theta}[W F^3]\) is the positive mass in the uniqueness proof and \(N(a)=1-a\mathbb E_a H\) strictly decreases. At either bracket endpoint, \(M(a)<2\pi<7\), by \(W\le[\theta(1-\theta)]^{-1/2}\) and \(F^3<2\). The normalized margins above then give \(|N|>1/1000\) at both endpoints, and outside the bracket by monotonicity. Uniformly in \(a\in[0,2]\), \(M(a)>1/2048\): restrict to \(\theta,r\in[1/4,1/2]\), where \(F\ge1,\ W>1/4\) and the beta-\(r\) density is \(>1/32\). Thus the absolute raw cusp gap outside the bracket is \(>1/2048000\).

On this full source range the prefactors of the derivative and primitive are bounded by 16 and \(32t\). With \(\delta_1=2^{-32}\), the same transfer gives error bounded by
\[
\delta_1[160+64(32)(7/10)+64\pi]<1800\delta_1<1/2048000.
\]
It cannot create an outside root with \(a\ge0\); for \(\gamma\ge0\) the finite physical cusp is already strictly positive because both original marker terms are nonnegative, with the derivative term strictly positive. Hence the stated full-range uniqueness.

Replay: save the companion JavaScript and run it in Node.js. It uses exact dyadic intervals only for pass/fail, and now asserts the stated margins including the limiting derivative bounds. All finite-scale transfer inequalities are analytical.

The same finite narrow sign also holds for a fixed positive compact old0 band if (B/\min x\le2^{-15}), with its one common integrated tuner in the bracket. The pointwise endpoints and derivative have the same strict oriented signs at every band position; their positive weighted integral therefore gives the common root. The quadratic is pointwise negative at every gamma in that bracket by the uniform certificate, so its (possibly differently weighted) integral is strictly negative there. Under (B/\min x\le2^{-32}) the uniform off-bracket signs likewise give full-range uniqueness for the integrated cusp. This argument does not identify the pointwise tuning parameters across the band.
