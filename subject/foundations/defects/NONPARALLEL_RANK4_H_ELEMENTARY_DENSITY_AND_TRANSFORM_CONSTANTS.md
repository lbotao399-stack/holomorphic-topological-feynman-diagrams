# Elementary H outer folds and exact low-frequency finite parts

This note evaluates only the reusable one-junction scalar density \(H_{\chi,A}\) in the [unsourced-ear classification](NONPARALLEL_RANK4_ALL_UNSOURCED_EAR_LABEL_CLASSIFICATION.md). It does not evaluate the complete general mixed amplitudes or the hard u/w-segment templates. Here \(\chi=-1\) is the odd D fold, \(\chi=+1\) the even N fold. By rescaling \(H_{\chi,A}(w)=A^{-1}H_{\chi,1}(w/A)\); frequency Q below is dimensionless \(Aq\).

## Exact elementary density

For real a,b, not both zero, define
\[
I(a,b)=a\int_0^\infty\frac{h\,dh}{(h+a^2)^2(h+b^2)^{3/2}} .
\]
Let \(D=a^2-b^2,\ B=|b|\). For nonzero a and \(D\ne0\), put \(J=\int_B^\infty dt/(t^2+D)\). Then
\[
I(a,b)=\frac{a}{D^2}\{(a^2+2b^2)J-3|b|\},\qquad
H_{\chi,A}(w)=A[I(A-w,A+w)+\chi I(A+w,A-w)].
\]
Here \(J=D^{-1/2}\arctan(\sqrt D/B)\) if \(D>0\) (at B=0 use \(\pi/2\)), and \(J=(-D)^{-1/2}\operatorname{artanh}(\sqrt{-D}/B)\) if \(D<0\). At \(a=0,b\ne0\) take I=0 by continuous extension; at \(a^2=b^2\ne0\), \(I=4a/(15|a|^3)\). No actual density at A=0 is defined by this A>0 formula.

To derive it set \(t=\sqrt{h+b^2}\). The rational integrand after taking out \(2a\) is
\[
-\frac{B^2}{D^2t^2}+\frac{B^2}{D^2(t^2+D)}+\frac{a^2}{D(t^2+D)^2}.
\]
Use \(\int_B^\infty(t^2+D)^{-2}dt=J/(2D)-B/(2Da^2)\). The continuity at a=0 follows from \(a\log(1/|a|)\to0\); the equal-square value follows directly by Beta integration. Thus the radial quadrature is fully eliminated.

## Two exact finite parts

In the following formulas the spatial height is one. Put
\[
C_-=\lim_{R\to\infty}\left[\int_0^R uH_{-,1}(u)\,du+\tfrac8{15}\log R\right]
=\frac8{15}\log2-\frac{98}{225},
\]
\[
C_+=\lim_{R\to\infty}\left[\int_0^R u^2H_{+,1}(u)\,du-\tfrac{32}{105}\log R\right]
=\frac{4334}{11025}-\frac{32}{105}\log2.
\]
Here \(\int H_{+,1}=4/3\), by the usual half-square integral of \(\xi+\eta\). The positive-u tails are
\[
H_{-,1}(u)=-\frac8{15u^2}+O(u^{-4}),\qquad
H_{+,1}(u)=\frac{32}{105u^3}+O(u^{-5}).
\]
The first is the earlier odd tail. For the second scale \(h=u^2 y\): the first nonzero term of its angular plus-fold factor is \(2u^{-1} y(1+y)^{-3/2}\), so the coefficient is \(2\mathrm B(3,3/2)=32/105\). In both cases the Taylor parity in \(1/u\) and fixed integrable derivatives of the rescaled radial integrand give the stated remainders.

Here is an elementary replay of both **constant** terms, not just a tail estimate. For u positive let \(t=\sqrt u\),
\[
L(t)=\log\frac{1+t}{|1-t|},\qquad W(t)=\arctan(\min(t,1/t)).
\]
In the odd first-moment measure \(uH_{-,1}(u)\,du\), the coefficients of L,W in t coordinates are
\[
a(t)=(-3t^4+t^2-1+3/t^2)/16,\quad
b(t)=(-3t^4-t^2-1-3/t^2)/8.
\]
The rational term is zero for t<1 and \(f(t)=(3t^3-3/t)/4\) above one. For the even second-moment measure the L,W coefficients are \(t^2 a(t),-t^2 b(t)\); its rational term is \((3t^5-3t)/4\) below one and zero above it. These signs follow from the \(|1-u|\) term of the swapped I, and are essential for the finite parts.

In each case invert t in the part above one. For \(0<t<1\) the combined L,W coefficients are \(a_{\rm low}(t)+a_{\rm high}(1/t)/t^2\) and likewise b; write them as \(\widetilde a,\widetilde b\). Let \(P_a'\!=\widetilde a,\ P_b'\!=\widetilde b\), with \(P_a(1)=0\), and choose the termwise rational primitive for \(P_b\) (constant zero). Then an antiderivative of the combined moment integrand is \(P_aL+P_b\arctan t+R\). Elementary rational integration after differentiating L and atan gives respectively
\[
R_-(t)=-t^2/30-(16/15)\log t+(8/15)\log(1+t^2)-3/(20t^4),
\]
\[
R_+(t)=3t^6/28-187t^2/420+(64/105)\log t-(32/105)\log(1+t^2)+1/(70t^4).
\]
At t=1 the complete antiderivative is respectively \(-11/60+(8/15)\log2\) and \(-34/105-(32/105)\log2\); the divergent L is suppressed by \(P_a(1)=0\), and \(P_b(1)=0\). At t=0 its expansions are respectively \(227/900-(16/15)\log t+O(t^2)\) and \(-7904/11025+(64/105)\log t+O(t^2)\). For an original upper spatial cutoff R, the inverted lower endpoint is \(t=R^{-1/2}\). Adding the artificial very small lower interval on the non-inverted half changes the limit by zero, since the moment is locally integrable at zero. These expansions give exactly the two displayed finite parts.

## Transform laws including the tame coefficients

Define the real odd sine and even cosine pairings over the whole line. The exact low-Q laws are
\[
\int_{\mathbb R}H_{-,1}(u)\sin(Qu)\,du=
-\frac{16}{15}Q\log(1/|Q|)
+\left[\frac{16}{15}(\gamma+\log2-1)-\frac{196}{225}\right]Q
+O\!\left(|Q|^3\log(1/|Q|)\right),
\]
\[
\int_{\mathbb R}H_{+,1}(u)\cos(Qu)\,du=
\frac43-\frac{32}{105}Q^2\log(1/|Q|)
+\left[\frac{32}{105}(\gamma+\log2-3/2)-\frac{4334}{11025}\right]Q^2
+O\!\left(Q^4\log(1/|Q|)\right).
\]
For the odd case subtract the signed positive-u tail \(-8/(15u^2)\mathbf1_{u\ge1}\). The remaining first moment is \(C_-\); the exact tail integral is \(\int_1^\infty \sin(Qu)du/u^2=\sin Q-Q\,\mathrm{Ci}(Q)\) for \(Q>0\). The remaining Taylor error has order \(|Q|^3\log(1/|Q|)\) by splitting at \(1/|Q|\) and using the O(u^-4) remainder. In the even case subtract the positive-u \(32/(105u^3)\mathbf1_{u\ge1}\) and work with cosine minus one. Its exact tail integral is \((\cos Q-1-Q\sin Q+Q^2\mathrm{Ci}(Q))/2\), and the remaining second moment is \(C_+\). The O(u^-5) remainder similarly proves the quartic log error. Use \(\mathrm{Ci}(Q)=\gamma+\log Q+O(Q^2)\) at positive Q and extend by parity.

The elementary closed density gives a single real quadrature at every finite frequency. The standard cosine integral in the displayed derivation treats the extracted exact tails; no global finite-frequency special-function formula for the **full** sine or cosine transform is claimed here. The finite tame coefficients above are exact, not fits to an oscillatory integral.


[Exact rational integration and independent radial replay](check_h_elementary_density_and_transform_constants.py).
