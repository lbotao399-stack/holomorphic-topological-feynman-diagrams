# Exact two-moment near-origin equality source and a positive native folded shape

At observation equality \(w=1\), in the threshold-zero equality limit of the actual compensated DN physical labels, the full source polynomial is determined by two scalar moments of the exact signed native old shape. The calculation is at positive observation width. It is not a Taylor calculation for a singular zero-threshold marker at \(w=0\). The two-moment identity transfers by the established positive-width dominated shell continuity to determine the limiting source root of compact smooth near-origin profiles; the root of each such actual smooth profile remains a distinct physical quantity.

## The exact equality ear collapses to an affine polynomial in one ratio

Use the common normalization \(xF_{\rm DN}\), the original \(F(m)=1+a(m-1/2)\), \(m=1-\theta\), and the equality ear of MIXED_EAR_DN_ZERO_SHELL_EQUALITY_LAPLACE_EAR.md. Put \(y=2/\sqrt{t+4}\) for the positive scalar Laplace variable \(t\), and \(\widehat A_D=\sqrt{\pi}A_D,\ \widehat A_P=\sqrt{\pi}A_P\). Then
\[
\frac{t\widehat A_D-4\widehat A_P}{\pi}
=2(1-y)+\tfrac32 a^2(1-2y)+\tfrac1{64}a^4(3-8y).
\]
For the derivative pairing the variable \(x=2m-1\) on the positive half gives paired source polynomial \(1+\frac32a^2 x^2+\frac1{16}a^4x^4\). Set \(\eta=x^2\). The arcsine moments \(m_j(y)\) of \((1-\eta)/(1-\eta+y^2\eta)\), for \(j=0,1,2\), are \(1/(1+y)\), \(1/[2(1+y)^2]\), \((y+3)/[8(1+y)^3]\) by the exact recurrence in MIXED_EAR_DN_CLOSED_FAR_SOURCE_AND_CORRECTION.md. This gives
\[
t\widehat A_D/\pi=2(1-y^2)(m_0+\tfrac32a^2m_1+\tfrac1{16}a^4m_2).
\]
For the physical primitive, the paired angular difference is \(3ax+a^3x^3/4\). In the original inner \(s\) integral set \(s=v\sqrt{1-x^2}\), cancelling the exterior angular inverse square root. Swap to \(x\ge v/\sqrt{1+v^2}\); the \(x\) and \(x^3\) integrals give \(1/[2(1+v^2)]\) and \((1+2v^2)/[4(1+v^2)^2]\). The remaining Cauchy denominators are \(t+4+4v^2\) and \(1+v^2\), with the second primitive piece including its square. With \(q=\sqrt{t+4}/2=1/y\), use
\[
\int_0^\infty\frac{dv}{(v^2+1)(v^2+q^2)}=\frac{\pi}{2q(1+q)},\qquad
\int_0^\infty\frac{dv}{(v^2+1)^2(v^2+q^2)}=\frac{\pi(q+2)}{4q(1+q)^2}
\]
(the second is a derivative in the first quadratic's constant). Consequently
\[
4\widehat A_P/\pi=3a^2 y^2/(1+y)+a^4y^2(3+2y)/[16(1+y)^2],
\]
giving the stated cancellation.

Set \(R(t)=A_5(t)-M_5(t)\) with the original fair active inverse fifth and exact correlated mixed inverse fifth minus \(10u\) times inverse sixth; \(u=1/z\) at equality. Put \(L_k=\int_0^\infty t^3y^kR(t)dt\), \(k=0,1\). The physical normalization is
\[
xF_{\rm DN}(1;a)=\frac5{96}\left[(2+\tfrac32a^2+\tfrac3{64}a^4)L_0-(2+3a^2+\tfrac18a^4)L_1\right].
\]
This follows also by using \(\int b^4 e^{-tb}\mathcal B_1(b)db=24R(t)\). In particular the formerly used \(I=(96\pi/5)xF_{\rm DN}\) gives \(I(0)=2\pi(L_0-L_1)\), with no orientation-dependent sign or missed angular \(\pi\).

## Positivity of the actual native shape before its Laplace transform

Write \(c_A=1-2Q\), \(Q\sim{\rm Beta}(3/2,7/2)\), and \(c_M=1-2V\) in the mixed native law. The exact covariance-pin law gives the first six even moment pairs:
\[
\begin{array}{c|cc}
n&E[c_A^{2n}]&E[c_M^{2n}]\\\hline
1&3/10&17/100\\
2&13/80&181/2800\\
3&17/160&439/13440\\
4&49/640&2029/105600\\
5&15/256&4553/366080\\
6&957/20480&80141/9318400
\end{array}
\]
All inequalities are strict. For all higher \(n\), MIXED_EAR_DN_NATIVE_SHAPE_SMALL_LAPLACE_DOMINANCE.md bounds the mixed fair CDF by \((7/25)x^2+(7/20)x^{5/2}\). Thus for \(0<s<1\),
\[
\Pr(|c_M|>1-s)\le(56/25)s^2+(14\sqrt2/5)s^{5/2}.
\]
On the active side, retain just \(Q<s/2\) and lower bound \((1-q)^{5/2}\) using its tangent at zero, or first use \((1-q)^{5/2}\ge(1-s/2)^{5/2}\). This gives
\[
\Pr(|c_A|>1-s)\ge
\frac{s^{3/2}}{3\sqrt2 B(3/2,7/2)}(1-5s/4).
\]
The bound is allowed to be negative very near \(s=1\). Integrate each tail against \(k(1-s)^{k-1}\) and divide by \(kB(5/2,k)\), \(k=2n\). The lower active factor increases with \(k\), and the mixed upper decreases: this uses the decreasing expectation of \(\sqrt{s}\) under \({\rm Beta}(5/2,k)\) and the exact mean ratio \(B(7/2,k)/B(5/2,k)\). At \(k=14\), multiplying both sides by \(\sqrt2\), the strict inequality follows using \(\pi<22/7\), \(\sqrt2<99/70\): the rational lower and upper respectively are \(11984/5445\) and \(112433859271/55364812800\). Hence all the even moments are ordered. The positive cosh series gives \(E_A\cosh(2b c_A)>E_M\cosh(2b c_M)\) for every \(b>0\). Since the actual correlated multiplier \(\Phi(b/z)\le1\) pointwise, the full scaled covariance-paired shape \(\mathcal B_1(b)\) is strictly positive for every \(b>0\). This argument does not replace \(V,z\) with independent marginals and in fact is unchanged if the positive mixed pin argument is multiplied by any nonnegative scalar. It improves the earlier small-Laplace shape sign, without asserting dominance of an unrelated boundary family.

## Native moments, exact a=0 scalar, and analytic source orientation

Denote \(g_2=\int_0^\infty\mathcal B_1(b)db\) and \(g_1=\int_0^\infty\mathcal B_1(b)db/b\), both finite by the original small/large-shape envelopes. Then \(L_0=g_2/4\), equivalently
\[
L_0=\frac14\left[\frac65-E_M\!\left(\frac1{v+u}-\frac{2u}{(v+u)^2}\right)\right].
\]
Define the elementary scalar
\[
f(s)=512\int_0^1\frac{y^2(1-y^2)^3}{[4+(s-4)y^2]^5}\,dy
 =\int_0^\infty\frac{2t^3}{\sqrt{t+4}(t+s)^5}\,dt,\qquad s>0.
\]
The substitution \(t=4(1-y^2)/y^2\) directly gives the first form. Conditional integration of either fair rate shows
\[
L_1=E_A f(r)-E_M[f(v+u)+2u f'(v+u)].
\]
For an independent active normalization check set \(t=x^2\): the known active \(t^3 A_5(t)dt\) density becomes \(2[(x^2+2)^2+4]/(x^2+4)^{7/2}dx\). Multiplying by \(y\), substitution \(x=2\tan\varphi\) gives integral \(9\pi/128\) by the elementary Beta integrals. The unweighted native active value \(E_A(1/r)/4=3/10\) also follows directly by averaging the two active Beta inverses. In particular with \(h(s)=1/(4s)-f(s)\),
\[
xF_{\rm DN}(1;0)=\frac5{48}\left[\frac3{10}-\frac{9\pi}{128}
-E_M[h(v+u)+2u h'(v+u)]\right]>0.
\]
The strict sign comes from the positive exact shape and the positive \(a=0\) ear, not a numerical inequality between these mixed terms.

Put \(\chi=L_1/L_0\). The exact shape positivity gives an ordinary positive probability law: first draw \(b\) with density \(\mathcal B_1/g_2\), then \(t\mid b\sim{\rm Gamma}(4,\text{rate }b)\). Marginally \(\chi=E[(1+t/4)^{-1/2}]\) and \(E[t/4]=g_1/g_2\). The strict exact bound \(g_1<2g_2\) from MIXED_EAR_DN_REMOTE_EQUALITY_ALL_PHYSICAL_SOURCES_POSITIVE.md, together with Jensen, gives
\[
1/\sqrt3<\chi<1 .
\]
The threshold ratio is
\[
\chi_{\rm eq}(x)=\frac{2+3x/2+3x^2/64}{2+3x+x^2/8},\qquad x=a^2.
\]
Its derivative numerator over the positive squared denominator is \(-(3x^2+20x+192)/64\). It decreases from \(1\) at zero to \(35/64<1/\sqrt3\) at \(x=4\). Therefore the threshold-zero equality source has one simple positive root in the physical magnitude interval and positive equality value below, negative above. This is an equality **source** orientation; the observed-ratio crossing at a fixed source comes from the distinct physical equality cusp theorem. The sharper interval \(.568<a_{\rm eq}<.75\) still uses the separate directed source bracket, not the Jensen bound. For sufficiently near-origin smooth profiles all endpoint signs (and the sharper bracket when invoked) transfer by the established uniform positive-width continuity, and their exact even source quartic then has one simple root by degree and the endpoint signs. The two-moment formula itself is only for the threshold-zero kernel, not a claim of an identical polynomial ratio for every nonzero support.

No assumption of independence can replace the mixed residual in \(L_1\): for example the exact covariance-pin marginal yields \({\rm Cov}(c_M^2,u^{1/4})=E[T^{1/4}](-57088/8701875)\ne0\) under the auxiliary \(u=XT\), \(T\sim{\rm BetaPrime}(1/2,1/2)\), even at this elementary fractional moment. It compares the conditional polynomial density against the genuine pin marginal; \(E[T^{1/4}]<\infty\). This obstructs naive factorization, not every possible closed form. The remaining physical challenge is evaluating the correlated expectation of the single scalar \(f\) (or closing tighter analytic moment inequalities), not any angular computation.

Run `node MIXED_EAR_DN_ZERO_SHELL_EQUALITY_TWO_MOMENT_REPLAY.js` for the exact rational angular, moment, all-higher comparison, nonfactorization and source identities. The prior strict \(g_1<2g_2\) is a separate exact scalar estimate needed only for the upper-source endpoint orientation, not for equality at \(a=0\) or the positive shape theorem.


## Actual no-source zero-free branch at all observation ratios

The even active-mixed moment comparison above is independent of the observation \(w\). In the exact separated finite-width formula its whole scaled folded shape is \(\mathcal B_w(b)=e^{-2b}[E_A\cosh(2bc_A)-E_M\Phi(wb/z)\cosh(2bc_M)]\). Since \(\Phi(s)\le1\) for all \(s\ge0\), the argument proves \(\mathcal B_w(b)>0\) for every \(w,b>0\) in this actual named DN shape. At the exactly fixed original source \(a=0\), \(P_w\) vanishes identically and \(D_w(L)>0\) for every \(L>0\) and every smooth nonnegative nonzero even derivative profile with bounded anchored primitive. This gives strict positivity of the whole actual physical response for **all** \(w>0\), with the usual absolute integrability for compact smooth profiles. At \(w=1\), ordinary equality integrability follows from the derivative radial/shape bounds and there is no primitive cusp. This is an actual zero-free physical source branch; it is not a statement that the amplitude at a positive or reflected source is always positive, where the retained primitive can change signs.
