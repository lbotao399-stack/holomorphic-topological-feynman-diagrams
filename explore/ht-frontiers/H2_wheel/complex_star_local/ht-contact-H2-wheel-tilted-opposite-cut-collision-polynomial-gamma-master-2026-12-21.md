# Exact tilted-cut tangent collision master for arbitrary polynomial insertions

The separated-star tangent model of a complex detuning need not vanish: its two principal rays can tilt relative to the line joining their endpoints. For \(-\pi<\theta<\pi\) define
\[
 g_\theta(u)=D_\alpha^{-\theta}(u)D_\beta^{-\theta}(1-u),
 \quad S=\alpha+\beta,
\]
where \(D_p^\varphi\) is the fixed branch with angle interval \((\varphi-\pi,\varphi+\pi)\), continued as the entire transverse finite-part distribution. The two cuts are \(u=-r e^{-i\theta}\) and \(u=1+r e^{-i\theta}\), \(r\ge0\). They are disjoint for this range (at \(\theta=0\) they are opposite intervals). For a polynomial insertion \(P(u,\bar u)\) of total degree \(d\), and \(\Re S>d+2\), choose a polynomial antiderivative \(A(u,v)\) with \(\partial_v A=P(u,v)\). Put \(E=e^{2i\theta}\), and define ordinary holomorphic trace polynomials
\[
 A_L(u)=A(u,E u),\qquad
 A_R(u)=A(u,E u+1-E).
\]
Then the **complete finite-part tangent-plane integral** is exactly
\[
 \boxed{\displaystyle
 \int_{\mathbb C}P(u,\bar u)g_\theta(u)d^2u
 =\pi\sum_{j=0}^{d+1}
       [u^j](A_R-A_L)\,
       \frac{\Gamma(S-j-1)}{\Gamma(\alpha-j)\Gamma(\beta)} .}
\]
Any holomorphic integration constant in \(A\) drops out. For the original principal powers of \(e^{i\theta}u\) and \(e^{i\theta}(1-u)\), multiply the right-hand side by \(e^{-iS\theta}\). Positive \(s\)-dependent factors of the wheel's linearized stars are independent of this master. No claim is made that the nonlinear split chart has this finite value or that one can interchange a corresponding detuning limit with the outer integration.

## Exact cut derivation

Rotation covariance and the fixed-cut Ward jump supply on the left ray the factor \(e^{i(\alpha-1)\theta}\sin(\pi\alpha)\) times the one-dimensional ray power \(r^{-\alpha}\); on the right there is \(-e^{i(\beta-1)\theta}\sin(\pi\beta)\) by the chain rule for \(1-u\). The other factor on each ray has positive-branch \((1+r e^{-i\theta})\) power. Stokes applied to \(\partial_{\bar u}(A g_\theta)\) leaves no infinity term because \(\Re S>d+2\). On the left ray \(\bar u=E u\), on the right \(\bar u=E u+1-E\), which explains the different traces and keeps their actual endpoint-dependent Ward terms.

For a holomorphic trace monomial \(u^j\), the left contribution to the resulting plane integral is
\(-(-1)^j\sin(\pi\alpha) B(j+1-\alpha,S-j-1)\), and the right contribution is
\(+\sin(\pi\beta) B(1-\beta,S-j-1)\).
Indeed a rotated complex Beta primitive for a power of \(1+r e^{-i\theta}\) contributes \(e^{i\theta(j+1-\alpha)}\) or \(e^{i\theta(1-\beta)}\); the cut factors and the trace powers' phase cancel it exactly. Each ray identity is first read in its own nonempty convergent Beta range, and separately continues to its ray finite part at the endpoint. The infinity condition \(S-j-1\) having positive real part holds in the indicated plane domain. There is no assumption that the two individual raw ray integrals converge in the same endpoint parameter range. Gamma reflection reduces both coefficients to the same magnitude \(\pi\Gamma(S-j-1)/[\Gamma(\alpha-j)\Gamma(\beta)]\) with opposite signs, giving the trace difference. The distributional Leibniz rule is legitimate because the other factor is analytic near each ray endpoint and smooth on that ray.

## Exact consequences for the H=2 collision model

For \(P=1\), the trace difference is the constant \(1-e^{2i\theta}\), so the scalar whole-plane master is
\[
 \pi(1-e^{2i\theta})\Gamma(S-1)/[\Gamma(\alpha)\Gamma(\beta)].
\]
The aligned result \(\theta=0\) vanishes for **every** polynomial insertion by equality of traces. Away from it the constant tangent master is strictly nonzero for all \(0<|\theta|<\pi\) at positive half-integer powers, including the physical exponent \(11/2\) on each star. The degree-nine borderline for \(\Re S=11\), overlapping-ray endpoints \(\theta=\pm\pi\), nonlinear moving-cut corrections, and graph source cancellations must be kept separate.

For the physical two-star exponent \(p=11/2\), a linear holomorphic insertion \(P=A u+B(1-u)\) simply shifts either power to \(9/2\). The unphased trace master equals
\[
 (A+B)(1-e^{2i\theta})\,\pi\,\Gamma(9)/[\Gamma(9/2)\Gamma(11/2)] .
\]
Thus the relevant source combination for this isolated tangent sector is \(A+B\), not the separate two coefficients. The physical phase is \(e^{-11i\theta}\) for this linear insertion under the original two powers. This is a way to test a computed collision source, not a proof that the actual wheel supplies nonzero \(A+B\) or that this is its leading term.
