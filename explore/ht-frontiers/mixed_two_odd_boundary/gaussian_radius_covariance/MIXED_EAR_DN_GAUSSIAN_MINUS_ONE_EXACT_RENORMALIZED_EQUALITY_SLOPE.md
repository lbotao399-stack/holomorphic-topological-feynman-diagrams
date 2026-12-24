# Exact finite-part formula for the fixed Gaussian reflected observation slope

Fix the physical Gaussian \(H=e^{-p^2}\) and the off-tuner reflected source \(a=-1\) in the compensated DN labels. Use \(\mathcal A=(96\sqrt\pi/5)xF_H\). The actual native density is
\[
f_w(b)=w^{-1}e^{-\alpha b}\mathcal B_w(b)U_w(b/w),\qquad
\alpha=(1-w)^2/w,\quad \mathcal A(w)=\int_0^\infty f_w(b)db .
\]
In this note \(b\) is the native shape coordinate, not source magnitude. This gives one exact fixed-geometry integral for the finite part of the observation derivative at equality. It is a precondition for practical finite-width bounds, not a numerical estimate of that finite part or a sign certificate on any additional band.

Set
\[
c=\frac4{5\sqrt\pi},\quad
K_0=\frac{5\pi}{16},\quad
H_1=h(1)\int_0^1 F_\theta^3d\theta=\frac54 h(1),\quad
U_0^-(1)=-\int_0^\infty \frac{P_{-,1}(L)}{\sqrt L}\,dL .
\]
The sign convention for \(P_-\) is exactly the original signed minus primitive, including \(e^{-4wL}\). At this reflected source \(U_0^-(1)<0\) by the angular reflection pair. Differentiate \(f_w(b)\) at fixed finite \(b\) first and only then set \(w=1\). Let
\[
\mathcal J=\int_0^\infty\left[\left.\partial_w f_w(b)\right|_{w=1}
+\frac{c H_1 K_0}{b}\mathbf1_{b\ge1}\right]db .
\]
This is a single absolutely convergent native integral. In particular it is not an integral of an unsubtracted divergent equality slope. The precise result on the left is
\[
\lim_{w\uparrow1}\left[\mathcal A'(w)+2cH_1 K_0\log\frac1{1-w}\right]
=\mathcal J+2\sqrt\pi\,c\,U_0^-(1)
+c H_1K_0\!\left(\gamma_{\rm Euler}+2\log2-\tfrac{37}{30}+2\right).
\]
The right-hand finite part is the same formula with \(2\sqrt\pi c U_0^-(1)\) replaced by its negative. Multiplying the log coefficient by \(5/(96\sqrt\pi)\) yields the independently known physical coefficient \(-25h(1)/768\). No equality-source tuning is made at \(a=-1\).

## Exact evaluation integrand and domination

Write \(U_1=U_1(b)\), and let \(\dot U_1\) differentiate \(U_w(b/w)\) at fixed \(b\). Then
\[
\left.\partial_w f_w(b)\right|_{1}
=[\left.\partial_w\mathcal B_w(b)\right|_1-\mathcal B_1(b)]U_1
+\mathcal B_1(b)\dot U_1 .
\]
The attenuation derivative drops at fixed \(b\) because \(\alpha'(1)=0\), but this drops **only at finite native \(b\)** and not in the total derivative. The ordinary Gaussian, physical shape and rational kernel derivatives in \(\dot U_1\) are the exact ones in MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md. The actual original plus contribution to \(\dot U_1\) is \(-\int_0^\infty(1+L/b)^{-4}\int F^3\bar h_L(1)d\theta\,dL/\sqrt L\), not an unregulated large-scale approximation. Its leading behavior is \(-H_1K_0\sqrt b\) and its error is uniformly bounded: replace \(\bar h_L(1)=h(\sqrt{L/(L+d)})\) by \(h(1)\), with integrable difference \(C L^{-1/2}\min(1,L^{-1})\) in \(L\). The other differentiated ear contributions are bounded in \(b\). The actual native shape \(\mathcal B_1=c b^{-3/2}+O(b^{-2})\) and its fixed-shape-coordinate width derivative is \(O(b^{-2})\), so the explicitly renormalized \(b\)-integrand is \(O(b^{-3/2})\) at infinity. At small \(b\) ordinary Gaussian angle envelopes bound the integrated ears and their exact derivatives (the plus Ray derivative is \(O(\sqrt b)\)); the native shape is bounded there. This proves absolute integrability. It also indicates that a compact check of this **one** \(\mathcal J\) integral need cut off only an integrable \(b^{-3/2}\) tail even though the unrenormalized \(\partial_w f_1\) has a logarithmic integral.

## Proof of the finite part and two-sided orientation

Use the exact two-tail subtraction from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_UNIFORM_DERIVATIVE_TAIL_SUBTRACTION.md at \(B=1\). The uniform \(O(B^{-1/2})\) bound of its differentiated remaining tail shows that its derivative converges to its pointwise equality derivative after that exact subtraction: first truncate at another finite passive cutoff, pass to the limit there, and then pass that cutoff to infinity. This argument is also valid on the right after keeping the actual opposite plus factor, since the absolute bounds depend on \(|w-1|\), not its sign. The subtracted plus part has exact sign \(+\) to the left and \(-\) to the right, i.e. it is proportional to \(-\operatorname{sgn}(w-1) Q_2\). The smooth compact \(b<1\) part passes to equality directly.

For the minus plateau write \(U_0^-(w)/w\) times \(cQ_1\). Here \(Q_1(0,1)=2\). Its coefficient derivative at equality is included already in \(\mathcal J\), while the cutoff contribution is \(2\sqrt\pi\,c\,U_0^-(1)\) on the left and its negative on the right, from \(Q_{1,\alpha}=-\alpha^{-1/2}\Gamma(1/2,\alpha)\). For the plus term the exact differentiated scalar expansion at \(B=1\) in the tail note gives its left and right derivative
\[
-2cH_1K_0\log(1/|w-1|)
+cH_1K_0(\gamma_{\rm Euler}+2\log2-37/30+2)+o(1).
\]
The sign reversal of the physical plus primitive is canceled by the sign reversal of \(d\sqrt\alpha/dw\), so that the finite constant here is the same on the two sides. At fixed \(b\), the derivative of this subtracted density at equality is \(-cH_1K_0/b\); therefore the limiting derivative of the residual is exactly the \(\mathcal J\) integrand plus the accounting adjustment for the \(Q_1\) coefficient derivative just stated. This proves the result with no differentiation of an uncontrolled small-width asymptotic.

A future practical-window proof needs a reproducible signed enclosure for \(\mathcal J\) (or for the finite-width compact residual), and a quantitative finite-width correction. The formula above isolates the part that is not supplied by the exact cusp coefficient or the closed far polynomial alone.
