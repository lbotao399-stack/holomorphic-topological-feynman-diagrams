# First surviving incoming finite angular average with true hyperbolic distances

Canonical mixed \(K_5\), finite moved angular function \(A(T,d)=D(T,d)+C(T,d)\log T\). This note keeps the **true hyperbolic distance** between the two radial sites. It proves an incoming angular average, and a separate bare hyperbolic relative-volume radial consequence. It does not include site weights or assert a sharp global complex radius or full-period result.

Fix positive radial lengths \(r,s\) and let \(\delta=i\alpha\) approach \(i\pi/(r+s)\) from below on the imaginary axis. Write \(T=it=i\alpha(r+s)\), \(d=it_d\) with the locally continued true hyperbolic cross distance, and set
\[
 p=\pi-t,\quad q=\pi-t_d,\quad
 K=\sin(\alpha r)\sin(\alpha s),\quad
 P=2\sin(p/2),\quad Q=2\sin(q/2).
\]
For relative angle \(\pi+w\) the exact cosine law gives
\[
 Q^2=P^2+y^2,\qquad y=2\sqrt K\sin(w/2),\qquad
 dw=\frac{dy}{\sqrt K\sqrt{1-y^2/(4K)}} .
\]
Take a fixed small symmetric cutoff \(|y|\le Y\). Its complement near the chosen radial pair is analytic at \(p=0\), so it can be separated. The dependence of this cutoff on \(w\) through the displayed change of variable is harmless, since its endpoints are away from the corner. The limit \(K_0=\sin(\pi r/(r+s))\sin(\pi s/(r+s))>0\).

## 1. Actual imaginary finite angular expansion through quadratic order

Use the already proved uniform two-gap expansions of the angular \(D,C\), now evaluated at these exact hyperbolic gaps. The branch identity \(D_{\rm R}=iD_{\rm small}(-ip,-iq)\) is exact, since \(m,n\) coincide and the physical moving exponential acquires the factor \(i\). Let \(L=p+q\), \(\lambda=2q/L\in[1,2]\). The moved small-angle form through finite quadratic order has log coefficients \(T_s/2,-d_s^2/8\) and finite functions \(L_s F(\lambda),L_s^2\Phi(\lambda)\), where \(T_s=-ip,d_s=-iq,L_s=-iL\) and
\[
 \Phi(\lambda)=\tfrac12-\tfrac{\lambda}{4}
       +\lambda^2\left(\tfrac1{64}-\tfrac{\log2}{8}+\tfrac{\log\lambda}{32}\right).
\]
The same positive-sector residual representation controls this expansion uniformly near the compact real interval \([1,2]\). Multiplication by \(i\) gives
\[
 \begin{split}
 \Im D_{\rm R}
  &=\frac{\pi p}{4}+\frac{q^2}{8}\log(1/L)-L^2\Phi(\lambda)
            +O(q^3(1+|\log q|))\\
  &=\frac{\pi p}{4}-\frac{p^2+pq}{2}
      +q^2\left(-\frac1{16}+\frac{3\log2}{8}\right)
      -\frac{q^2}{8}\log q+O(q^3(1+|\log q|)).
 \end{split}
\]
The second equality uses \(\lambda=2q/L\) exactly. On the imaginary ray the even log multiplier is real, \(C_{\rm e}=2Q_{\rm ell}(1-\sin^2(q/2))/\pi\), where \(Q_{\rm ell}\) is the elliptic function, not the geometric gap \(Q\). Thus its logarithmic term in the finite imaginary part, \((\pi/2)C_{\rm e}\), is \(+(q^2/8)\log q\), canceling the one above exactly. The odd log multiplied by \(\log t=\log(\pi-p)\) enters through its uniform joint first-order model, with no degree-two angular term before that analytic multiplication:
\[
 O_i=\pi^{-1}\{p\log8+H(p,q-p)\}+O(q^3(1+|\log q|)),\qquad
 H(p,q-p)=p\log(1/q)+\sqrt{q^2-p^2}\arccos(p/q).
\]
In the real finite part, the established joint first-order cancellation leaves the term \(-p-q/2\). Its next degree is a polynomial in \(p,q^2\) plus \((\log\pi)/(4\pi)\,q^2\log q\). In particular **the linear gap term \(-q/2\) does not cancel**. This matters on replacing the tangent angle law by true hyperbolic geometry.

## 2. Exact local angular averaging and first surviving terms

Replace \(p,q\) in homogeneous expressions by \(P,Q\) to the displayed orders, since \(p=P+O(P^3)\), \(q=Q+O(Q^3)\). For \(Q=\sqrt{P^2+y^2}\) and real incoming \(P>0\),
\[
 H(P,Q-P)=P\log(1/Q)+y\arctan(y/P).
\]
Its \(P\)-second derivative is \(-P/(P^2+y^2)\), whose integral on \([-Y,Y]\) is
\(-2\arctan(Y/P)=-\pi+2\arctan(P/Y)\). Thus its angular integral continues analytically one-sided near \(P=0\), including after multiplication by the analytic scale factor \(\log(\pi-p)\).
Similarly the integrated \(Q^2\log Q=(P^2+y^2)\log(P^2+y^2)/2\) is analytically incoming: its first derivative after integration is
\[
 2YP\log(Y^2+P^2)-2YP+4P^2\arctan(Y/P).
\]
These exact identities show why the leading angular logarithm normal forms do not survive the true geometric angle integration.

But the ordinary algebraic gap terms do survive. In the even real finite component the term \(-Q/2\) occurs, and in the odd imaginary finite component the cross term \(-PQ/2\) occurs from the exact quadratic calculation above. Since
\[
 \int_{-Y}^Y Q\,dy
   =Y\sqrt{Y^2+P^2}+P^2\log\frac{Y+\sqrt{Y^2+P^2}}{P},
\]
the first nonanalytic incoming terms of the two angular averages are
\[
 \boxed{
 \text{even real}:\quad +\frac{p^2}{2\sqrt{K_0}}\log p,\qquad
 \text{odd imaginary}:\quad +\frac{p^3}{2\sqrt{K_0}}\log p .}
\]
Regular polynomials precede these terms. Replacing \(1/\sqrt K\) by its value at \(p=0\) changes only later orders. The remaining angular Jacobian starts at \(O(y^2)\) relative to its constant, so multiplying the leading \(O(Q(1+|\log Q|))\) kernel by that correction belongs to the higher remainder, rather than creating a competing term. These signs are exact.

For rigorous remainder control, locally complexify \(p\) about a positive incoming \(p_0\) in a disc of radius \(cQ_0\), \(Q_0=\sqrt{P(p_0)^2+y^2}\), for small fixed \(c>0\). The algebraic roots at \(P=\pm iy\) lie outside this disc and \(q,p+q\) stay in the common positive branch sector, comparable to \(Q_0\). The previous angular residual and odd-integral continuation estimates therefore apply uniformly, yielding a holomorphic remainder \(O(Q_0^3(1+|\log Q_0|))\); the real and imaginary boundary components are complexified by conjugate-reflected combinations. Cauchy gives uniformly integrable angular third derivatives \(O(1+|\log Q_0|)\). Thus this residual cannot hide a \(p^2\log p\) or \(p^3\log p\) contribution. In particular the assertion is stronger than a formal substitution into an incoming leading normal form.

## 3. Optional radial integration for the bare relative volume (no site weights)

For disks of tangent base radial bounds \(a,b>0\), let \(D=a+b\), \(z=1-\delta/(i\pi/D)\downarrow0\), and divide out the common \(\delta^4\) in the two exact hyperbolic radial area elements. The regular resulting radial density is
\[
 r s\,\frac{\sinh(\delta r)}{\delta r}
        \frac{\sinh(\delta s)}{\delta s}
\]
times the two angular measures. At the diametral corner \(r=a,s=b\), its relative sinc factor is
\[
 W_0=\frac{K_0D^2}{\pi^2ab},\qquad
 K_0=\sin(\pi a/D)\sin(\pi b/D).
\]
This paragraph concerns that bare radial-volume weighted angular integral only. For radial deficits \(u=a-r,v=b-s\), the imaginary angle gap is
\(p=\pi z+(\pi/D)(u+v)+O(z(u+v))\). The total absolute-angle measure is \(2\pi\), and the local relative-angle normal form above applies uniformly near these fixed positive radii.

The real-even and imaginary-odd incoming leading nonanalytic terms after both radial integrations are respectively
\[
 \boxed{
 +\frac{\pi D^4\sqrt{K_0}}{12}\,z^4\log z,\qquad
 +\frac{\pi^2 D^4\sqrt{K_0}}{20}\,z^5\log z .}
\]
To verify the constants, differentiate the even model \(p^2\log p/(2\sqrt K)\) four times and the odd model \(p^3\log p/(2\sqrt K)\) five times. The scalar derivatives are \(-2/p^2\) and \(-6/p^2\), respectively. In the two radial deficits, the volume density for \(S=u+v\) near zero is \(S\,dS\), giving
\(\int du\,dv/[\pi z+(\pi/D)(u+v)]^2
   =(D/\pi)^2\log(1/z)+O(1)\).
Multiply by \(p_z^4\) or \(p_z^5\), by \(2\pi ab W_0\), and divide by the derivative factors \(4!\) and \(5!\) to obtain the boxed log coefficients. Smooth variations in \(K\), the normal radial density and the angle Jacobian change only bounded derivative errors; the latter has an even \(O(y^2)\) expansion. More generally the above true remainders after including the analytic angular normal forms are \(O(Q_0^3(1+|\log Q_0|))\) with \(Q_0\asymp z+u+v+|y|\). Their fourth/fifth derivatives from the collar are integrably bounded in the three shape variables, since even \(Q_0^{-2}(1+|\log Q_0|)\) is integrable there. Terms outside the diametral neighborhood are smooth on this incoming path. Thus none supplies a competing logarithmic derivative divergence.

The odd imaginary box denotes the coefficient of the imaginary boundary function; the odd angular part itself has an additional \(i\) on the incoming axis. These bare incoming cusp powers differ from the tangent \(7/2,9/2\) powers. The proof does not include canonical anchor site weights, their complex continuation, or a proof of a sharp full hyperbolic complex Taylor radius.

