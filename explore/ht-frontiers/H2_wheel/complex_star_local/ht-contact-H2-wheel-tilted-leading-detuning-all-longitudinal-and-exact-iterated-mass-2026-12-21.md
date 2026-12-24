# The actual leading tilted detuning coefficient on the entire trimmed diagonal

In the fixed \(a=i\) detuning family, the exact \(T^{17/2}\) quartic source at \(\theta=\pi/2\) has **no dependence on \(\bar u\)** along the complete longitudinal coordinate \(0<s<1\); this is a polynomial identity, not a check at a few values of \(s\). All previous lower-order source cancellations and the actual local finite-part convergence from the preceding detuning theorem apply. The exact source plus tangent trace functional gives the following unphased tilted moment at \(\theta=\pi/2\):
\[
 {\mathcal M}_{\pi/2}(s)
 =\frac{262144(1+i)}{27027}\,
 s^8(1-s)^8\left(s^2-s-\frac4{105}\right).
\]
The Gaussian-polynomial coefficient in \(s\) is reconstructed directly, and its independence from \(\bar u\) is hard-checked in the exact source replay. The same source jet for another fixed detuning phase is obtained by replacing \(\bar u\) by \(s-e^{-2i\theta}(\bar u-s)\), so this holomorphic polynomial is unchanged. Its tangent moment changes only by the factor \((1-e^{2i\theta})/2\).

With the physical branch phase and normal Jacobian included, the complete leading local coefficient is therefore
\[
 C_\theta(s)
 =-\frac{2^{18}(1+i)}{27027}\,e^{-5i\theta/2}(1-e^{2i\theta})
 [s(1-s)]^{5/2}\left(s(1-s)+\frac4{105}\right).
\]
In particular for \(\theta=\pi/2\) it is
\[
 C_{\pi/2}(s)=\frac{2^{19}\sqrt2}{27027}
 [s(1-s)]^{5/2}\left(s(1-s)+\frac4{105}\right)>0
\]
for every \(0<s<1\). Thus all nonnegative nonzero smooth trimmed longitudinal tests give the same strictly positive leading divergence sign in this physical detuning. No selection of a short near-midpoint ray interval is needed; neither reflection nor integration among trimmed longitudinal patches can cancel it.

## Exact iterated longitudinal coefficient

The coefficient is integrable to either longitudinal endpoint. For \(0\le \psi_\delta\le1\), compactly supported in the trimmed interval and tending pointwise to one on \((0,1)\), first extract the leading localized detuning coefficient at fixed \(\delta\), then take \(\delta\to0\). The resulting exact number is
\[
 \int_0^1 C_{\pi/2}(s)\,ds
 =\frac{2^{19}\sqrt2}{27027}
 \left[B(9/2,9/2)+\frac4{105}B(7/2,7/2)\right]
 =\boxed{\frac{13808\sqrt2\,\pi}{567567}}.
\]
This **iterated** coefficient is not an interchange theorem for removing the longitudinal trim while detuning. Regions where \(s\) approaches \(0\) or \(1\) at a rate tied to \(\epsilon=|T|\), and the other split boundaries, may contribute and have not been matched. The full unlocalized wheel period is not assigned this number.

The theorem uses the same canonical principal finite part on each separated star and the same normalization of the exact compact source as the preceding detuning packets. The symbolic coefficient calculation uses only Gaussian rationals and complete tangent trace weights; the final one-dimensional Beta evaluation follows only after the exact source polynomial is fixed.
