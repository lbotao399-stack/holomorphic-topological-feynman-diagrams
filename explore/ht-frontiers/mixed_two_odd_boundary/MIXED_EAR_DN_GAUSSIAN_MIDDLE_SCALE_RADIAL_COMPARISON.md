# A compact radial compensation criterion for the middle native scales

Keep the original physical Gaussian compensated DN labels and reflected \(0\le b_s\le.57\). On \(1/2\le w\le3/5\) let \(\delta=1-w\), set \(v=b_{\rm shape}/w\), and define the exact positive radial weights at each \(L>0\),
\[
J_D(L)=\int_0^\infty \frac{v^4}{(v+L)^5}\mathcal B_w(wv)e^{-\delta^2 v}\,dv,\qquad
J_P(L)=\int_0^\infty \frac{v^4}{(v+L)^4}\mathcal B_w(wv)e^{-\delta^2 v}\,dv .
\]
After the \(v\)-integration the actual signed integrand is \(e^{-\delta^2 L}[J_D D_w-J_P P_w]/\sqrt L\). The two weights are not replaced or declared independent. The following conservative but uniform comparison holds:
\[
\boxed{\quad J_P(L)<54J_D(L)\quad\text{for }0<L\le1,\quad 1/2\le w\le3/5.\quad}
\]

Indeed the original physical folded shape is positive. On \(1\le v\le2\), its pin lower bound gives \(\mathcal B_w(wv)\ge e^{-2wv}\min(1,w\sqrt v)/20>1/480\); use \(e^{12/5}<12\). For \(L\le1\), \(v^4/(v+L)^5\ge1/32\) on that box: its minimum in \(L\) is at \(L=1\), and the remaining function increases for \(1\le v\le2\). Also \(e^{-\delta^2v}>1/2\). Hence \(J_D>1/30720\) on the full middle scale. On \(v\le50\) the pointwise ratio of kernels is \(v+L\le51\), so this part of \(J_P\) is at most \(51J_D\). On \(v>50\) the established exact active/mixed CDF bound gives \(\mathcal B_w(wv)\le4(wv)^{-3/2}\le4/125\). Dropping the bounded primitive radial factor, retaining \(\delta^2\ge4/25\), and integrating gives
\[
J_{P,\,v>50}\le \frac4{125}\frac{25}4 e^{-8}<\frac1{14500}<3J_D .
\]
The elementary exponential inequalities can be checked using \(19/7<e<11/4\): \((11/4)^{12}<12^5\), \((19/7)^8>2900\).

For the Gaussian, on the plus ray restricted to \(\theta\in[1/2,1]\) one has \(F_\theta\ge1\), \(d\le1/4\), \(L\le1\), \(|\mu_+|\le1\). Retaining its fair factor and \(e^{-1}>1/3\) yields \(D_w(L)/\sqrt L>1/15\). Thus the complete \(v\)-integrated density on a middle scale is strictly positive whenever the adverse primitive satisfies \(P_w(L)^+/\sqrt L\le 1/810\). More generally an adverse middle strip costs at most
\[
54\int_{\text{strip}} e^{-\delta^2 L} J_D(L)\, P_w(L)^+/\sqrt L\,dL
\]
in the normalized actual total, with complete exterior shape weighting kept. Above \(w=.502\) up to \(.6\), the preceding exact localization restricts any such strip to \(10^{-8}<L<1\). This furnishes a radial compensation criterion rather than a falsely pointwise favorable sign. It does not establish that the primitive meets the numerical criterion across any new complete width band.
