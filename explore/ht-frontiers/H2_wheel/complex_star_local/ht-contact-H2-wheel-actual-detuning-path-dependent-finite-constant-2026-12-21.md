# Detuning paths differ even after removing the wheel's leading half-power divergence

Use the same physical localized complete split fibre and canonical separated-star finite part as in the actual tilted detuning theorem. Fix \(a=i\), let \(T=\epsilon e^{i\theta}\), \(b=(T-i)/(1+i)\), with \(0<\epsilon\to0\), fixed \(-\pi<\theta<\pi\), and use a smooth normal cutoff equal to one near the diagonal and a trimmed longitudinal test \(\psi(s)\). The prescribed detuning parameter is exactly \(\epsilon=|T|\). The localized value has an expansion
\[
 F^{\rm loc}_\theta(\epsilon)
 =\epsilon^{-1/2}\int\psi(s)C_\theta(s)\,ds
  +F^{\rm loc}_{0,\rm angular\ limit}
  +\int\psi(s)B_\theta(s)\,ds+o(1).
\]
At positive-real detuning \(C_0=B_0=0\): the canonical local detuned value converges to the locally integrable angular-limit density. At the center of a tilted chart, the two exact coefficients are
\[
 C_{\pi/2}(1/2)=45056\sqrt2/257985,\qquad
 B_{\pi/2}(1/2)=2\pi(109+181i)/11025 .
\]
Consequently a sufficiently short nonnegative \(\psi\) near \(s=1/2\) gives a nonzero finite shift even after subtracting the tilted half-power pole. This is actual localized physical-source path dependence in the fixed \(T\) convention; it does not establish the full split boundary contribution or an invariant anomaly under fractional reparametrizations of the outer detuning.

## The two leading polynomials and direction dependence

Write \(u=s+w/T\), \(v=\bar u\), \(E=e^{2i\theta}\). In the exact weighted source Taylor expansion, the real normal coordinate dependence at a general angle is obtained from the \(\theta=\pi/2\) polynomial by the substitution \(v\mapsto s-E^{-1}(v-s)\). This follows directly from \(\xi/T=(u-s)+E^{-1}(v-s)\) and the analogous linear formula for \(\eta/T\). At \(s=1/2\) the leading singular quartic \(-11(1+i)[u^4+(1-u)^4]/8386560\) is independent of \(v\), so is unchanged by this substitution. Combining the tilted trace formula and physical phase gives the exact central directional coefficient
\[
 C_\theta(1/2)=-\frac{22528(1+i)}{257985}
                 e^{-5i\theta/2}(1-e^{2i\theta}).
\]
It is nonzero for every fixed \(0<|\theta|<\pi\); the whole tangent integral, not the source polynomial, is zero for \(\theta=0\).

For the regular analytic branch, the first gap after the proved degree-eight cancellation is the \(T^9\) jet. It has no pure transverse degree-nine monomials at \(T=0\), by the universal endpoint order-ten theorem. Thus its scaled polynomial has total degree at most eight, to which the whole-plane trace master applies. At \(s=1/2\) the exact degree-nine weighted regular jet is affine in \(v\) and its unphased trace value at \(\theta=\pi/2\), divided by the common angular \(\pi\), is
\(- (109+181i)/22579200\).
For any affine-in-\(v\) polynomial at \(s=1/2\), substitution above makes the two tilted \(v\)-traces' antiderivative difference equal to \(1-E\) times the original affine polynomial on \(v=1-u\): the midpoint of the transformed traces is \(1-u\). Thus the exact central finite shift is
\[
 B_\theta(1/2)=-\frac{\pi(109+181i)}{11025}(E^{-1}-1).
\]
The factor \(E^{-1}\) before the \((1-E)\) arises from \(T^9\) and the principal phase of the two inverse stars; the real normal Jacobian and the \([s(1-s)]^{-11/2}\) factor contribute \(4096\) at the center.

## Uniform finite-term comparison, not just a formal jet

Separate the actual normal numerator into the regular joint degree-nine polynomial plus a remainder \(O((|T|+|w|)^{10})\), and the singular branch \(T^{9/2}\) times its joint degree-four polynomial plus \(O((|T|+|w|)^5)\). The lower degrees are absent by the exact polynomial cancellations from the preceding theorem. On bounded scaled \(u\) regions the canonical finite parts converge via the local separated-star coordinate pulls. The regular remainder in the \(|w|=O(\epsilon)\) core is \(O(\epsilon)\) after area and denominator scaling. Outside that core it is dominated by an integrable \(O(|w|^{-1})\) density, hence converges to the actual angular-endpoint source, including in the fixed normal test cutoff. The singular remainder contributes \(O(\sqrt\epsilon)\) on the core and its tail: outside it the bound is \(C\epsilon^{9/2}|w|^{5-11}\) and the normal area is \(r\,dr\,d\phi\). The regular homogeneous \(T^9\) piece converges to its full tangent model because its degree at most eight gives a uniform integrable scaled tail.

It remains to check the finite accuracy of subtracting the singular leading tangent coefficient. Its rescaled actual normal integral differs from the linearized full-plane model by \(O(\epsilon)\), not just \(o(1)\). On each fixed scaled compact region, near a star use a smooth parameter-dependent coordinate pull of the same homogeneous distribution; the star stays separated from the other and the latter's cut there. Away from the zeros, moving branch rays change a bounded integrand in strips of \(O(\epsilon)\) measure, with smooth changes off them. On the far scaled region \(R<|u-s|<\rho/\epsilon\), the actual quadratic stars differ from their linear models by \(O(\epsilon |u-s|^2)\) but stay bounded below by \(c|u-s|\). On each shell the principal branch may change only in angular strips of width \(O(\epsilon |u-s|)\) near the two limiting negative-real directions; use the crude inverse-power bound there. Off those strips an ordinary derivative comparison has the same relative factor \(O(\epsilon |u-s|)\). Multiplying by the degree-four numerator and radial area gives an \(O(\epsilon)\) integrable tail error. The linear model outside the scaled fixed normal support has \(O(\epsilon^5)\) mass. Hence the singular leading mismatch contributes \(O(\sqrt\epsilon)\) after its \(\epsilon^{-1/2}\) prefactor, and cannot alter the finite constant.

The exact source arithmetic for the angle \(\theta=\pi/2\), both the singular and regular weighted polynomials, is provided in the companion source-reconstructing replay. The endpoint and positive-real comparison use the same physical local test and the same principal finite-part convention; there is no interchange assumption for the full wheel over its split boundary.
