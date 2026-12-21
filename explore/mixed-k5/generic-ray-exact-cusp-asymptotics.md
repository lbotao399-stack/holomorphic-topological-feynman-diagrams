# Exact generic physical-ray cusp phase and leading Taylor coefficients

Fix \(0<\kappa<1\), \(d=\kappa T\), and set
\[
 R=\frac{2\pi}{1+\kappa},\qquad \theta=\frac{2\pi\kappa}{1+\kappa}\in(0,\pi),\qquad T_0=iR.
\]
Let \(D(T)\) be the true moved angular deficit and \(C(T)\) its log multiplier; its finite part is \(A(T)=D(T)+C(T)\log T\) on the physical branch. Their angular parameters are \(a=1-m,\ b=1-n\), with \(m=e^{-2\kappa T}, n=e^{-(1+\kappa)T}\). This result concerns only these angular functions, not the complete collision tube or the full period.

## Exact integer winding and branch phase

The preceding local smooth-cover argument shows that the nonanalytic square-root germ of \(C\) at \(T_0\) is \(iN/\pi\) times that of \(D\), with integer \(N\). In fact \(N=2\). It is constant for \(0<\kappa<1\): take the continuation through \(\Re T>0\) from the physical ray to \(T_0\), parametrizing the approach by \(T=\epsilon+i vR\), \(v\) just below one, with small positive \(\epsilon\). The paths, local branch charts, exterior cycles, and the pair of distinguished residues move continuously as \(\kappa\) is varied in a compact subset of \((0,1)\). All branch/pole separations away from the intended endpoint are maintained; \(a_0=1-e^{-2i\theta}\) remains in the open right half-plane, so the relative branch sign with respect to \(D\)'s cusp is fixed continuously. The integer is therefore locally constant and, by connectedness, can be computed at \(\kappa=1/3\).

At \(\kappa=1/3\), one has \(n=m^2\) and \(b/a=1+m\). On the right approach \(T=\epsilon+i\tau,\ 0<\tau<R=3\pi/2\), \(m\) is in the lower half-plane and \(a=1-m\) in the upper. The log-multiplier pole-plus-cut formula starts at real physical \(T\) and continues along this path:
\[
 C=C_{\rm pole}+\frac{n m^{-1/4}}{2\pi}
     \int_0^a\frac{\sqrt{x(a-x)}}{(1-x)^{3/2}(b-x)}dx,\qquad
 C_{\rm pole}=\sqrt{\sinh((T+d)/2)}\sqrt{\sinh((T-d)/2)}.
\]
The two roots of the pole expression start positive at real \(T>0\). In the normalized cut variable \(x=a t\), both the pole \(t=b/a=1+m\) and the unrelated branch point \(t=1/a\) are below the real segment. This verifies the continuation and fixes its cut-side sign. Near the endpoint the latter branch point can be avoided by a fixed upper detour away from \(t=0\), giving a holomorphic contribution there. At \(t=0\), write \(\beta=b/a\) and keep the endpoint factor \(\sqrt t/(\beta-t)\); its elementary cutoff integral is holomorphic plus \(+\pi\sqrt{-\beta}\). With \(\beta\) below the positive axis, \(\sqrt{-\beta}=+i\sqrt\beta\). Therefore the cut contributes \(+i/\pi\) times the leading \(D\) cusp. At the pole, \(\sinh((T+d)/2)=\sinh(2T/3)\) approaches zero with its square root asymptotic to \(+i\sqrt{(2/3)(T-T_0)}\); \(\sinh((T-d)/2)=\sinh(T/3)\) approaches \(i\), with root \(e^{i\pi/4}\). This is again \(+i/\pi\) times the leading \(D\) cusp, proving \(N=2\).

## Exact full half-power germ and its phase

Put \(x=v^2\) near zero in the actual angular integral. The integrand becomes
\[
 \frac{v^2}{b+n v^2}\,F(v^2,a),\qquad
 F(z,a)=\frac{\sqrt{a+(1-a)z}}{\sqrt{1-z}} .
\]
Subtract \(F(-b/n,a)\) in the numerator; the difference is divisible by \(v^2+b/n\) and contributes holomorphically. The remaining elementary integral has the only half-power germ, so the moved \(D\) half-power part is exactly
\[
 D_{\rm sing}=\frac{\pi}{2} n^{-1/2}m^{-1/4}\sqrt{b(a-b)} .
\]
Equivalently, on the analytic approach from below the upper imaginary point it is
\(-i\pi C_{\rm pole}\), with the same sheet choices. The logarithmic multiplier's full half-power germ is \((2i/\pi)D_{\rm sing}\): the closed-cycle argument shows it comes solely from the local residue pair, whose exact residues are \(\pm\sqrt{-b}\sqrt{a-b}(1-b)^{-3/2}\); the integer just computed fixes the factor at every Taylor order. Therefore the finite part has the exact half-power germ
\[
 A_{\rm sing}=\left(1+\frac{2i}{\pi}\log T\right)D_{\rm sing}.
\]
In particular with \(s=1-T/(iR)\) it begins
\[
 A_{\rm sing}=i\,2\sqrt{\pi\sin\theta}\,\log R\,s^{1/2}
                  +O(s^{3/2}).
\]
Indeed \(b=-i(2\pi)s+O(s^2)\), \(m_0=e^{-2i\theta}\), and
\(m_0^{-1/4}\sqrt{a_0}=e^{i\pi/4}\sqrt{2\sin\theta}\); the \(\sqrt b\) phase cancels it. At the other endpoint the amplitude is its complex conjugate. In fact the entire upper half-power analytic factor has purely imaginary coefficients in \(s\), not just its first coefficient: on \(T=i\tau\) with \(\tau<R\) close to the endpoint, both pole sinh arguments are on their positive imaginary branches, so \(D_{\rm sing}=-i\pi C_{\rm pole}\) is real; also \(1+(2i/\pi)\log(i\tau)=(2i/\pi)\log\tau\). Analytic reflection of the corresponding factor gives the stated coefficient property.

## Taylor asymptotics and a larger even-part domain

Writing \(A(T)=\sum_{j\ge0}A_jT^j\), the exact leading coefficient asymptotic is
\[
 \boxed{ A_j=-2\sqrt{\sin\theta}\,\log R\,
       \sin(j\pi/2)\,R^{-j}j^{-3/2}
         +O(R^{-j}j^{-5/2}) . }
\]
To justify transfer, choose a radius strictly between \(R\) and the next possible parameter collision and slit it outward from \(\pm iR\). The earlier branch-point/pole analysis supplies analytic continuation there; the logarithm at the origin has already been subtracted. A coefficient contour may be deformed to the two slit jumps and an outer bounded contour. The local \(s^{1/2}\) terms give the binomial coefficients with their standard exact gamma asymptotic \(j^{-3/2}/\Gamma(-1/2)=-j^{-3/2}/(2\sqrt\pi)\). The residual jump is \(O(|s|^{3/2})\), whose Cauchy contour contribution is \(O(R^{-j}j^{-5/2})\) by integrating against the exponentially decaying factor \((1+|s|)^{-j-1}\). Analytic local terms have zero jump. Combining the conjugate amplitudes yields the displayed sine.

Moreover the even Taylor part \([A(T)+A(-T)]/2\) extends holomorphically through both first endpoints: the two entire opposite half-power germs cancel, not merely their leading terms. Its radius is thus at least the distance to the next branch/pole collision, namely
\(\min(2R,\pi/\kappa,2\pi/(1-\kappa))>R\).
This is an analyticity lower bound for the even part, not a claim of a further sharp singularity. The estimates concern fixed interior slopes; they are not uniform as \(\kappa\) tends to either repeated-site endpoint, and no all-order integrated period statement follows.

