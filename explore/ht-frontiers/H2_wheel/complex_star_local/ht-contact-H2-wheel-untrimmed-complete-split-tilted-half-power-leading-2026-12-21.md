# Leading half-power of the untrimmed complete split fibre on the tilted path

For the exact fixed projected H=2 wheel, \(a=i,\ T=i\epsilon,\ b=-(1-\epsilon)(1+i)/2\), define the complex complete real-cube split fibre by the principal homogeneous finite part at each separated interior star and its transverse boundary crossing, and by its radially integrable simplex completion at the two pure vertices. Away from those stars the branch is the ordinary principal density. This is the same canonical local prescription as the earlier trimmed theorem. Then
\[
 \boxed{\lim_{\epsilon\downarrow0}\epsilon^{1/2}F_{\rm complete,fp}(i,b)
       =\frac{13808\sqrt2\,\pi}{567567}.}
\]
This matches the previously proved iterated longitudinal coefficient; the longitudinal trim can now be removed **for the leading power only**. The result concerns the complete split fibre at fixed outer complex shape, not integration of the outer wheel variables or a different contour prescription. It does not claim a full-fibre finite constant.

## Source bounds used uniformly near the longitudinal endpoint

Use \(s=z\), \(w=(1+i)(x-s)/2-i(y-s)\), and \(r=|w|\), as in the trimmed detuning theorem. Let \(N=N_{\rm reg}+T^{9/2}N_{\rm sing}\) be the signed compact angular numerator (the regular block includes its constant \(\pi\) factors). The exact cold-audited joint source cancellations give orders at least nine and four in \((T,x-s,y-s)\) for \(N_{\rm reg},N_{\rm sing}\), respectively. For \(s\le\delta\) and \(|T|+r\le c s\), the same facts give the stronger uniform bounds
\[
 |N_{\rm reg}|\le C s^8(|T|+r)^9,\qquad
 |N_{\rm sing}|\le C s^7(|T|+r)^4.
\]
To see the \(s\)-dependence, complexify the three Taylor variables independently on a fixed relative polydisc of radius \(c_0s\). A compact row with outgoing degree \(d_{\rm out}=15-M-2{\bf1}_{M=4}\) has \((s+\xi)^i(s+\eta)^j s^k\) bounded by a constant times \(s^{d_{\rm out}}\), the complementary factors bounded on the small chart, and star factors \(U^pV^q\) bounded by a constant times \(s^p(|T|+r)^{p+q}\). These follow from the exact local quadratics \(U=s^2T+s w+O(Tr+r^2)\), \(V=(1-s)^2T-(1-s)w+O(Tr+r^2)\). Always \(d_{\rm out}+p\ge9\), \(K+p+q\ge8\) with \(K=k+l\), and \(p+q\ge2\) (the only potentially smaller \(K=7\) case is absent by the exact source inventory). The bounded analytic angular factors after extracting \(T^K\) from the regular branch and \(T^{9/2}\) from the singular branch therefore bound those blocks on the relative polydisc by \(Cs^{17}\) and \(Cs^{11}\). The exact cancellations and the multivariate Taylor/Cauchy bound on a smaller relative polydisc give respectively the factors \(((|T|+r)/s)^9\) and \(((|T|+r)/s)^4\). The same estimates yield bounded rescaled test derivatives on any fixed normal chart.

## Matching the intermediate endpoint tube

Consider \(M\epsilon\le s\le\delta,\ r\le c s\), with \(M\) fixed sufficiently large. In the core \(r\le R\epsilon\) with fixed large \(R\), scale \(w=T\zeta\). The stars normalized by \(s\epsilon\) and \(\epsilon\) are small smooth perturbations of
\(i(s+\zeta)\) and \(i(1-s)((1-s)-\zeta)\). The perturbations are bounded in the relevant smooth topologies by a constant times \(\epsilon/s\) on the fixed \(\zeta\) core (in addition to \(O(\epsilon)\)). These model zero centers are separated by one, transverse, and the other star is off its principal cut at either center. With \(M\) large the pullback finite-part bounds are therefore uniform also as \(s\to0\). A normal cutoff by \(w/s\) has uniformly bounded derivatives in the scaled core because \(\epsilon/s\le1/M\). Using the numerator estimates, the \(\epsilon^{1/2}\)-normalized core density per \(ds\) is bounded by
\[
 C(s^{3/2}+\sqrt\epsilon\,s^{5/2}).
\]
Indeed the area factor is \(\epsilon^2\), the two stars cost \(s^{-11/2}\epsilon^{-11}\), and the singular and regular numerator bounds in the core are \(Cs^7\epsilon^{17/2}\) and \(Cs^8\epsilon^9\).

On the remainder \(R\epsilon<r\le c s\) of the same tube the exact quadratics give \(|U|\ge c_1 s r,\ |V|\ge c_1 r\): absorb the \(O(r^2+|T|r)\) terms by the narrow tube and the \(T\) constants by large \(R\). There are no distributional star points there. The singular-branch absolute tail in the normalized integral is at most \(C s^{3/2}R^{-5}\), from \(\epsilon^5\int_{R\epsilon}^{c s}r^{-6}dr\). The regular-branch tail is at most \(C\sqrt\epsilon\,s^{5/2}\log(s/\epsilon)\). Integrating in \(s\), this entire intermediate tube has normalized limsup at most \(C\delta^{5/2}\). Reflection gives the other endpoint.

## The remaining endpoint regions and faces

The region where \(|X|=O(\epsilon)\) (and its reflected vertex) is covered by the separate bounded full-vertex scaling theorem, which gives \(O(\epsilon^2)\) before the leading normalization. Its opposite-star transverse face crossing is included; a compact test in rescaled endpoint coordinates suffices. In the remainder near the bright vertex but **outside** the narrow diagonal tube, let \(\rho=x+y+z\). Then the direction stays away from the diagonal, and \(\rho\ge c_2M\epsilon\) after excluding the bounded-vertex patch. For a fixed small vertex neighborhood,
\[
 |V|\gtrsim \rho
\]
since the linear functional \(L_0\) in the complementary star has kernel only the diagonal direction and its \(O(\rho^2+\epsilon)\) correction is smaller. The homogeneous \(U/\rho^2\) is bounded away from zero except near the coordinate axes of the positive direction simplex. At such an axis it is comparable to the sum of the two small coordinates because the two adjacent complex precursor weights are uniformly non-antipodal. The outgoing numerator pair powers after including \(U^p\) are at least five: for \(M\ge5\) this is \(10-m_i-m_j+p=5+m_k\); for \(M=4\), the raw pair valuation is at least six and the exact division by \(U\), of pair valuation one, leaves at least five. Thus the direction integral is absolutely bounded uniformly. The remaining radial exponent for an original row is at least \(3.5-K\), since \(d_{\rm out}+2p+q=18-K\) or \(19-K\), split radial measure costs \(\rho^2\), and the two inverse stars cost \(\rho^{-33/2}\). Multiply by the angular bound \(O(\epsilon^{\min(K,9/2)})\) and integrate \(\rho\) from \(c_2M\epsilon\) to a fixed small radius. For \(K\le4\) this is uniformly bounded; for \(K\ge5\) it is \(O(\epsilon^{9-K})=O(\epsilon^2)\) or better. All contributions from this non-diagonal endpoint part vanish after \(\epsilon^{1/2}\) normalization.

Outside the vertex neighborhoods and the trimmed diagonal chart, only the ordinary bright or dark coordinate axes can be zeros of a star at \(T=0\); they are disjoint there. The opposite star is uniformly nonzero along each such axis because at \(T=0\) the relevant axis coefficients \(ab+a,ab+b,a+b\) are all nonzero. The identical non-antipodal and pair-valuation estimates give uniform absolute integration in the axis collar, and the remaining compact region is regular away from bounded branch jumps. Thus these regions also vanish after normalization. The same local estimates make the stated radial/face completion of the real-cube pairing well defined: near a pure vertex the angular star finite part is paired at radial order at least nine, making its radial remainder integrable, and the single-face crossings are transverse along the ray.

Let \(\epsilon\to0\) at fixed longitudinal trim and then let \(\delta\to0\). The intermediate tube estimate just proved controls the omitted parts uniformly, so this converts the exact previously derived all-longitudinal tangent coefficient into the stated leading coefficient of the **untrimmed** complete split fibre. There is no corresponding estimate here for the subleading \(O(1)\) term.
