# Two exact native tail subtractions for the fixed reflected Gaussian observation derivative

Fix the physical Gaussian \(H=e^{-p^2}\), original compensated DN labels, and signed source \(a=-1\). In the left observation range \(.9\le w<1\), put \(s=1-w,\ \alpha=s^2/w,\ v=b/w\), where \(b>0\) denotes native passive shape. Use the physical rescaling \(\mathcal A=(96\sqrt\pi/5)xF_H\). The exact density is
\[
f_w(b)=w^{-1}e^{-\alpha b}\mathcal B_w(b)U_w(v).
\]
The genuine positive native derivative tail identified in MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_NATIVE_TAIL_DERIVATIVE_OBSTRUCTION.md must not be discarded. Here two explicit contributions are separated, leaving a derivative tail with a **uniform** \(O(B^{-1/2})\) bound even as \(w\uparrow1\). This supplies a viable alternative to the earlier absolute large-\(b\) derivative envelope. It is not a verified sign of the total derivative on a practical width interval.

## Exact principal transforms

Let \(P_-^\flat(\infty)=\int_0^\infty e^{-s^2 L}P_{-,s}(w,L)\,dL\), where \(P_{-,s}\) means only the original signed minus primitive divided by \(\sqrt L\), with its true \(e^{-4wL}\) phase. Write \(U_0^-(w)=-P_-^\flat(\infty)\). Define
\[
H_+(w)=\int_0^1 F_\theta^3 h(1-\theta+w\theta)\,d\theta,\quad
F_*(x)=\int_0^\infty e^{-t}t^{-1/2}(1+t/x)^{-4}dt,\quad K(x)=e^{-x}F_*(x).
\]
These expressions use \(x>0\). The weak plus primitive with actual smoothed \(h\) replaced by \(h(\mu_+)\), including its signed factor \(a=-1\), gives the positive component \(H_+(w)F_*(\alpha b)\) of \(U\). This is exactly the change of variables \(t=s^2 L\) in the \(K_P=(1+L/v)^{-4}\) integral; the explicit plus primitive factor \(s\) is canceled by the \(dL/\sqrt L\) scaling. In particular
\[
U_w(v)=U_0^-(w)+H_+(w)F_*(\alpha b)+E(w,b).
\]
This is a subtraction definition; the full response is unchanged.

Put \(c=4/(5\sqrt\pi)\). For every finite \(B\ge1\), the active principal part of the observation tail is exactly
\[
\mathcal T_0(w;B)=\frac c w\left[U_0^-(w) Q_1(\alpha,B)+H_+(w) Q_2(\alpha,B)\right],
\]
\[
\begin{split}
Q_1(\alpha,B)&=\int_B^\infty b^{-3/2}e^{-\alpha b}db
=\frac{2e^{-\alpha B}}{\sqrt B}-2\sqrt\alpha\,\Gamma(1/2,\alpha B),\\
Q_2(\alpha,B)&=\int_B^\infty b^{-3/2}K(\alpha b)db
=\sqrt\alpha\int_0^\infty r^{-1/2}(1+r)^{-4}
 E_1\big(\alpha B(1+r)\big)\,dr .
\end{split}
\]
Here \(E_1(y)=\int_y^\infty e^{-t}dt/t\). The second equality uses \(K(x)=\sqrt x\int_0^\infty r^{-1/2}(1+r)^{-4}e^{-x(1+r)}dr\) and positive Fubini. Both principal terms can be differentiated as exact scalar functions for \(w<1\). In particular \(Q_{1,\alpha}=-\alpha^{-1/2}\Gamma(1/2,\alpha B)\), and
\[
Q_{2,\alpha}=\frac{Q_2}{2\alpha}-\frac1{\sqrt\alpha}
 \int_0^\infty r^{-1/2}(1+r)^{-4}e^{-\alpha B(1+r)}dr .
\]
The weak plus-ray logarithm is within this second exact scalar, not added by hand.

## Uniform differentiated remainder

For all \(b\ge1\), uniformly on \(.9\le w<1\),
\[
\mathcal B_w(b)=c b^{-3/2}+\mathcal R_w(b),\qquad
|\mathcal R_w(b)|+|\partial_w\mathcal R_w(b)|\le Cb^{-2}.
\]
The active Beta tangent has error \(O(b^{-5/2})\); its other ray decays faster. The entire correlated mixed part is bounded by the actual mixed fair CDF envelope, \(O(b^{-2})\), independently of \(\Phi\). At fixed \(b\) its width derivative uses \(|z\Phi'(z)|/w\le C\); no derivative of the remainder asymptotic is assumed.

The ear bounds needed are
\[
|U_w(b/w)|\le C,\quad |\partial_w U_w(b/w)|\le C\sqrt b,\qquad
|E(w,b)|\le C(b^{-1/2}+s),\quad |\partial_w E(w,b)|\le C .
\]
Here the derivative is at fixed \(b\) and hence includes \(v'= -v/w\). For the exact derivative ear, \(D_s\le C/\sqrt L\) and \(\int K_D L^{-1/2}dL=O(v^{-1/2})\); differentiated mean and source factors are bounded in angle by the old \(d^{-1/2}\) estimates. A derivative on \(e^{-s^2L}\) costs at most a constant after using \(s\sqrt L e^{-s^2 L}\le1\) and \(\sqrt L D_s\le C\), while the radial kernel derivative has bounded relative factor. Thus this contribution to \(E\) is \(O(b^{-1/2})\) with bounded derivative. The minus primitive's difference from its plateau uses \(|(1+L/v)^{-4}-1|\le4L/v\) and uniform exponential damping \(e^{-4wL}\), giving \(O(b^{-1})\) with bounded derivative (also after differentiating the same rational kernel). 

For the plus difference, the exact Gaussian formula is \(\bar h_L(\mu)=h(r_L\mu)\) with \(r_L=\sqrt{L/(L+d)}\). Both \(|\bar h_L-h(\mu)|\) and the absolute first mean derivative of that difference are bounded by \(C\min(1,L^{-1})\), since \(h,H,H'\) are bounded, \(|\mu|\le1\), and \(1-r_L\le d/(2L)\) for positive \(L\). Therefore the plus difference in the ear costs
\[
C s\int_0^\infty L^{-1/2}\min(1,L^{-1})\,dL\le Cs.
\]
Its derivative is bounded: differentiating \(s\), means, or the rational kernel gives an integrable expression against the same envelope, and the attenuation derivative gives \(Cs^2\int L^{1/2}e^{-s^2L}\min(1,L^{-1})dL=O(1)\). Without this subtraction the plus value is still bounded by its exact explicit factor \(s\int e^{-s^2L}L^{-1/2}dL=\sqrt\pi\). Its full derivative is bounded by \(C\int_0^\infty(1+L/v)^{-4}L^{-1/2}dL= C\sqrt v\): for the attenuation derivative use \(s^2L e^{-s^2L}\le1\). These arguments establish all four ear estimates from fixed physical Gaussian kernels.

Now write the actual omitted tail as \(\int_B^\infty f_w(b)db=\mathcal T_0(w;B)+\mathcal E(w;B)\). The integrand of the remainder is exactly \(w^{-1}e^{-\alpha b}[\mathcal R_w U_w+c b^{-3/2}E]\). The differentiated terms not involving the scalar exponential are pointwise bounded by \(Cb^{-3/2}\) after using the four ear inequalities. Differentiating the scalar attenuation gives the additional bounds \(C s b^{-1}e^{-\alpha b}+C s^2 b^{-1/2}e^{-\alpha b}\), because \(|\alpha'|\le Cs\). Since \(\alpha=s^2/w\ge s^2\), the inequalities \(s\sqrt b\,e^{-s^2 b}\le1\), \(s^2 b\,e^{-s^2b}\le1\) bound both by \(Cb^{-3/2}\). Thus
\[
\left|\partial_w\mathcal E(w;B)\right|\le C B^{-1/2},\qquad .9\le w<1,
\]
uniformly even approaching equality. The derivative follows from exact dominated residual integrands, not from differentiating an error assertion about values. A practical derivative certificate would still need the signed compact-\(b\) integral, appropriate quantified constants, and the two explicit principal tail terms. This note supplies the structural reduction, not a practical-width negative slope or bounded-root uniqueness.


For a further exact scalar check, \(\int r^{-1/2}(1+r)^{-4}dr=5\pi/16\), and the corresponding weighted mean of \(\log(1+r)\) is \(2\log2-37/30\) by the elementary differentiated Beta integral. The logarithmic subtraction therefore yields
\[
\left|Q_2-\sqrt{\alpha}\frac{5\pi}{16}
 \left(-\log(\alpha B)-\gamma_{\rm Euler}-2\log2+\frac{37}{30}\right)\right|
\le \frac{3\pi}{8}\alpha^{3/2}B.
\]
This uses \(|E_1(y)+\gamma_{\rm Euler}+\log y|\le y\), from its elementary integral of \((1-e^{-t})/t\), and the finite first moment \(\int r^{-1/2}(1+r)^{-3}dr=3\pi/8\). The exact derivative formula above, along with \(0\le1-e^{-y}\le y\), gives the corresponding error at most \((9\pi/16)\sqrt\alpha B\) after differentiation in \(\alpha\). Thus for fixed \(B\), the explicitly known plus-tail derivative retains its logarithm and a controlled finite part; no derivative of an unverified asymptotic remainder is used.
