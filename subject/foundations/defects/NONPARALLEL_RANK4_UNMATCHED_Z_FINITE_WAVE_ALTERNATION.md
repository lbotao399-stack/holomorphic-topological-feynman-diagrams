# Unmatched z-ear source: exact finite-frequency alternating signs on the full graph

Use the same nonparallel rank-four graph and original inward time orientation. Change **only the second z segment d3 to N**; all other eight edges remain D. This is an unmatched z ear, strictly outside the earlier table with three unsourced ears. The integrated source parities are u even, w odd, and z odd; x,y even and unsourced. Write the compatible pure profiles \(F(u)=\cos(pu), G(w)=\sin(qw), H(z)=\sin(kz)\) at root height A>0. At
\[
P=Ap=\pi/3,\qquad Q=Aq=\pi/2,\qquad R=Ak=n\pi,\quad n=1,2,\ldots,
\]
the **full** normalized boundary period is
\[
\boxed{\quad K=-\frac{2\pi^2}{3}F(A)G(A)\,I(R),\qquad
I(R)=\frac32 R^2\int_R^\infty\frac{\sin t}{t^5}\,dt.\quad}
\]
It is strictly positive at odd n and strictly negative at even n, at finite parameter values and with three unequal active frequencies in every case. The result is unrelated to the high-R root-shift estimates on the opposite blocks and uses no comparison of oscillatory quadrature errors.

## Profile parity, actual exhaustion and each killed group

For the fixed edge orientation the per-vertex fold character is \((-1)^{1+\mathrm{outdeg}(v)}\prod_{e\ni v}\chi_e\). The label on d3 changes exactly w and z to odd, so the chosen bounded profiles compensate all image-switch characters. The one-anchor affine-ratio joint exhaustion applies unchanged to these profiles, independent of label signs and frequencies. Only the original nine singletons, four five-edge clusters and total collapse can occur; the anchored low representatives are direct in a tree containing their low spanning trees. The following zeros are for the actual exhausted groups, not cancellations inferred from the final total.

* The x/y segment singletons retain equal parallel forward D labels, so vanish by their original spectator swaps.
* On a3 singleton choose a tree with a3 direct; its normal evaluates \(z=A\) and \(H(A)=\sin(n\pi)=0\), even though surviving d3 now mismatches c. On d3 singleton choose d3 direct; the normal identifies \(z=w\) and surviving a3 and c are both forward D. Their swap preserves the combined profile \(G(w)H(w)\) (even), all other profiles and the full signed image sum, while reversing orientation. This is a valid zero even though the z profile itself was odd before contraction.
* The b and S1 groups still have the equal-label c/e spectator exchange; the z profile is fixed by that exchange. The e singleton has equal-label b/c exchange; the substituted junction profile is fixed and the remaining z ear stays intact. In all these swaps use the complete physical image sum, or the parity-compensated direct tree after exchange, so that a sourced odd ear cannot spoil the orientation argument. Compact symmetric spectator cutoffs suffice by absolute quotient exhaustion.
* For c singleton, w merges with the root. The z return's hol row occupies its own ds slot, so the real split differential wedges out. Its direct image has zero time residual; in its reflected image the elementary real weighted return yields \(e^{-2R\sqrt{s(1-s)}}\sin((1-2s)R)\) after the return time transform. This is antisymmetric under \(s\mapsto1-s\), so its independent return factor vanishes exactly. There is no unused hol dependence on that split in the remaining u-star, because the z cycle is a return to the fixed root after c contracts.
* Total collapse and S4 put z at the anchor in the direct low group and hence both contain \(H(A)=0\). The only surviving groups are S2,S3 with z in an uncollapsed outer return.

The absolute quotient estimates for the return with the sine profile follow by the same positive heat-time envelope as for the cosine profile. Oddness of its split factor is used only for signs and exact zeros, not to justify any non-convergent exchange.

## Signs of the two surviving five-edge terms

Use the exact same low/outer orientation as the all-D S2/S3 calculation. The original edge orders bring the low block first with four or eight inversions respectively. The low period is \(-\pi/3\) times the nontrivial effective divergence of w, which is \(-3/2+s\) for the original z first-edge split s. The other low interior has its original unit divergence. The two outer return bubbles have paired-edge sign and magnitude \(-\pi\) before the label change. Only the z return label changes: in a tree with its first edge direct, the second edge reflected changes weight from D to N, reversing its coefficient. The low group labels are still direct and the other return retains D. Thus each surviving corner is
\[
-\frac{\pi^2}{3}F(A)G(A)\int_0^1(-3/2+s)e^{-2R\sqrt{s(1-s)}}\sin((1-2s)R)\,ds .
\]
Because the sine-damped return is odd around 1/2, the constant part of \(-3/2+s=(s-1/2)-1\) averages to zero, but the split-linear term does **not**. This gives the factor \(I(R)\) and the sum of two equal \(-\pi^2/3\) prefactors. When R=pi, the integrand \(x e^{-R\sqrt{1-x^2}}\sin(Rx)\), for \(x=1-2s>0\), is positive; already \(x\in[1/4,1/2]\) gives \(-I(\pi)\ge e^{-\pi}/64\). With \(F(A)=1/2,G(A)=1\), \(K(\pi)\ge\pi^2 e^{-\pi}/192>0\).

## Closed scalar and alternating finite signs

For any \(R>0\) define \(I(R)\) by the split integral above without requiring \(H(A)=0\). The scalar has the elementary-standard-function form
\[
I(R)=-\frac1{16}\left[
\sin R+R\cos R+R^2(\operatorname{Si}(R)-\pi/2)
+\frac{2(\sin R-R\cos R)}{R^2}\right].
\]
One verification sets \(x=1-2s=\cos\theta\), giving \(I=-\frac14\operatorname{Im}\int_0^\pi \sin\theta\cos\theta\,e^{iR e^{i\theta}}d\theta\). The absolute exponential series can be integrated termwise. In its even terms only n=2 contributes to this imaginary part, giving \(-\pi R^2/8\) before the outer \(-1/4\). The odd terms have trigonometric factor \(2/(4-n^2)\) for odd n; split it as \(\frac12[(2+n)^{-1}+(2-n)^{-1}]\). The first sum is \(\int_0^1 t\sin(Rt)dt=(\sin R-R\cos R)/R^2\) and the second is \(R-\int_0^1(\sin(Rt)-Rt)t^{-3}dt=(\sin R+R\cos R+R^2\operatorname{Si}R)/2\). This directly gives the displayed expression.

At \(R=n\pi\) integrate \(\operatorname{Si}R-\pi/2=-\int_R^\infty\sin t\,dt/t\) by parts four times. Terms at R proportional to sine vanish and the cosine powers \(R^{-1},R^{-3}\) cancel the other two displayed cosine terms. What remains is \(I(R)=(3/2)R^2\int_R^\infty \sin t\,dt/t^5\). On neighboring half-wave intervals \([R+j\pi,R+(j+1)\pi]\) their absolute integrals strictly decrease and successive signs alternate. Pairing them proves this finite nonzero integral has sign \(\cos R=(-1)^n\). Multiplying the known corner sign proves the full alternating signs. For these integer frequencies no surviving term is merely small compared to another: the vanishing groups are exact, and the two surviving groups add with the same sign.

The checker compares the uncontracted **outer-return Gaussian/time** integration to the damped split and the Si formula, and checks sign pairing on several n. The analytic proof of the finite signs is by half-wave monotonicity for all n, not a numerical sign search. No renormalized physical contact distribution is inferred.


[Replay of the heat-time, split integral, and closed formula](check_unmatched_z_finite_wave_alternation.py).

