# A further below-equality Gaussian band and an exact pointwise obstruction

Keep the fixed physical Gaussian \(H=e^{-p^2}\) and reflected source \(a=-b,\ 0\le b\le.57\). The full actual DN response is strictly positive on the new observation band \(.470\le w\le.502\). Combining it with MIXED_EAR_DN_GAUSSIAN_REFLECTED_BELOW_EQUALITY.md yields \(0<w\le.502\). There is also a genuine obstruction to using the same favorable primitive sign to cover the rest: at \(w=.67\) and every reflected \(b\in[.562,.567]\), the actual physical primitive has strictly adverse sign for sufficiently small native \(L\). This is not an obstruction to positivity of the **integrated** physical amplitude.

## Two-scale exact ear boxes for the new band

As before divide the original primitive bracket before multiplying by \(a=-b\) by \((1+w)Q_0\), where \(Q_0=\sqrt{L/(L+1/4)}\). The positive mean lower uses \(f_k(\mu)=\mu-k\mu^3/3+k^2\mu^5/10-k^3\mu^7/42\), now with the actual \(k=L/(L+d)\) bounded separately in native scale and angle. On \(0\le\mu,k\le1\), \(f_k\) increases in \(\mu\) and decreases in \(k\), and \(h_L(\mu)/Q_0\ge f_k(\mu)\) by alternating Taylor and \(\sqrt{k}/Q_0\ge1\). For each closed width band with endpoints \(l,u\), the plus mean is bounded using \(w=l\), and the positive minus mean using \(w=u\) on its retained interval \([0,1/(1+u)]\). On each of 192 equal boxes of the corresponding angle range, use the lower mean at the upper angle, the lower reflected source weight \(F_e^3\) at its lower angle, and \(k_{\max}=L_{\text{hi}}/(L_{\text{hi}}+d_{\min})\) with the usual \(k_{\max}=1\) on the last unbounded scale slab. The concavity of \(d=\theta(1-\theta)\) gives \(d_{\min}\) from box endpoints. These positive sector bounds use exact rational arithmetic.

On the negative minus cap let \(p=u/(1+u)\) and set \(m=pz^2\). Its exact upper envelope is
\[
2p\int_0^1 z\,\big(u-(1+u)pz^2\big)\big(F_*-b_*pz^2\big)^3
\sqrt{\frac{L_{\rm lo}+1/4}{L_{\rm lo}+pz^2(1-pz^2)}}\,dz,\quad
b_*=.57,\ F_*=1+b_*/2 .
\]
The original negative sector domain and mean magnitude are increasing in \(w\) at fixed \(m\), so it is safe to use \(u\); the ratio decreases in \(L\), so use \(L_{\rm lo}\). In this new variable the product \(z\sqrt{(L_{\rm lo}+1/4)/(L_{\rm lo}+pz^2(1-pz^2))}\) is nondecreasing even when \(L_{\rm lo}=0\), by differentiating its square in \(z^2\). The other two factors decrease in \(z\). Thus directed endpoint boxes give a cap upper without a singular first bin. Square roots are rounded up by exact integer square roots. The retained minus attenuation is bounded above using \(e^{-4lL_{\rm lo}}\le1/\sum_{j=0}^{12}(4lL_{\rm lo})^j/j!\), only when its lower sector difference is negative. The resulting strict polynomial/attenuation lower passes every width band of length .002 in \([.470,.502]\) and every stated native scale slab, with worst margin \(>.00363\). No old width bands are recomputed. Consequently \(P_w\le0\) and the positive physical derivative and original folded shape give the asserted actual sign.

## Why favorable primitive alone cannot continue through the whole gap

For fixed \(w,b\), dominated convergence in angle as \(L\downarrow0\) gives \(\bar h_L(\mu)/\sqrt L\to\mu/\sqrt d\), using \(|\bar h_L(\mu)|/\sqrt L\le|\mu|/\sqrt d\). The original bracket before \(a=-b\) then has limit divided by \(\sqrt L\)
\[
2\pi\left[\frac{1-w^2}{2}\left(1+\frac{3b^2}{8}\right)
 -(1+w^2)\left(\frac{3b}{8}+\frac{3b^3}{128}\right)\right].
\]
Indeed the retained minus damping tends to one and the exact sum of the means with primitive coefficients is \(2(1-\theta)-2w^2\theta\). Integrate the cubic source with the arcsine moments \(\int(\theta-1/2)^2d\mu_{\rm arc}=1/8\), \(\int(\theta-1/2)^4d\mu_{\rm arc}=3/128\). The displayed polynomial decreases strictly in \(b\in[0,1]\) whenever \(0<w<1\), by direct differentiation. At \(w=.67\) it is already negative at \(b=.562\), verified by an exact rational guard; hence strictly negative throughout \([.562,.567]\). Multiplication by the actual negative \(a\) therefore makes \(P>0\) at sufficiently small positive \(L\). For each such fixed \(L\), the exact ear \(D-(v+L)P\) becomes negative for all sufficiently large \(v\). This rules out a globally favorable pointwise native-ear argument, but leaves open compensation after integration over the positive folded shape.

Replay: `node MIXED_EAR_DN_GAUSSIAN_REFLECTED_PRIMITIVE_EXTENSION_REPLAY.js`. All strict comparisons use only rational BigInt bounds; numeric decimal printouts are illustrative. The earlier exact folded-shape positivity proof is a separate prerequisite, not recomputed here.
