# Exact joint finite tame term with three comparable waves, only e Neumann

Use the actual mixed three-wave amplitude of [the single neumann broken swap three wave calculation](NONPARALLEL_RANK4_SINGLE_NEUMANN_BROKEN_SWAP_THREE_WAVE.md): only e Neumann; u,w odd sine waves and z even cosine wave; x,y unsourced. Let the three dimensionless frequencies be **equal** and positive,
\[
Ap=Aq=Ak=t>0.
\]
As \(t\downarrow0\) the fully summed inward period, with all three frequencies active at comparable size, has expansion
\[
\boxed{K(t,t,t)=
-\frac{32\pi^2}{45}t^2\log(1/t)
+\pi^2\left[-\frac{10}{9}+\frac23(B_-+\mathcal J)\right]t^2+o(t^2),}
\]
where \(B_-=\frac{16}{15}(\gamma+\log2-1)-196/225\) is the exact unweighted H tame coefficient, and \(\mathcal J\) is a positive, explicit compact two-variable integral below. The entire tame coefficient is **strictly negative** by elementary analytic bounds, not the quadrature. Numerically \(\mathcal J\approx1.12856675638\) and the coefficient evaluated as a whole is approximately \(-7.37472623161\); these numerical values are not interval claims. In particular \(\mathcal J\) is the actual joint w/z modulation at order t² in the full period, not the result of adding two small-source axes.

## Compact exact shape of the joint contribution

Write \(\ell=3/2-s,\ a=\sqrt{s(1-s)},\ b=sx,\ d_\pm=x\pm b\), with \(x,s\in(0,1)\). Define the exact elementary radial moments
\[
\begin{split}
I_1(x,a,b)&=\int_0^\infty\frac{\sin(x\rho)\,[e^{-a\rho}\cos(b\rho)-1]}{\rho^2}\,d\rho\\
&=x\log x-\frac14\sum_\pm d_\pm\log(a^2+d_\pm^2)-\frac a2\sum_\pm\arctan(d_\pm/a),\\
I_2(x,a,b)&=\int_0^\infty e^{-a\rho}\frac{\sin(x\rho)\sin(b\rho)}{\rho}\,d\rho
=\frac14\log\frac{a^2+(x+b)^2}{a^2+(x-b)^2}.
\end{split}
\]
For \(I_1\), expand the sine product into two sines \(d_\pm\), integrate by parts using \(\rho^{-2}\), and subtract the corresponding multiple of the undisplaced sine before sending the lower limit to zero. The two logarithmic constants cancel. For \(I_2\), expand the product into a difference of cosines and do the elementary damped log integral. Then
\[
\mathcal J=2\int_0^1\!dx\int_0^1\!ds
\left[-4x(1-x^2)\ell I_1(x,a,b)
+(1-x^2)^2\ell^2 I_2(x,a,b)\right].
\]
The prefactor two is essential: the weighted star density is odd in w and the sine is odd, so this is twice the positive-w calculation.

## Derivation from the already exhausted three-wave amplitude

Scale A to one. In the exact weighted H quotient \(\mathcal T_1(G;k)\), take \(G(w)=\sin(tw)\) and \(k=t\), and subtract the same \(G\) quotient with \(k=0\):
\[
\mathcal T_1(\sin(t\,\cdot);t)-\mathcal T_1(\sin(t\,\cdot);0)
=t\,\mathcal J+o(t).
\]
Indeed on the positive w half-line set \(y=tw,\ H=t^2h\). The scaled residuals and squared denominators are \(d_\tau^*=t-\tau y,\ D_\tau^*=(t-\tau y)^2+H\), with phase \((1-s)t+s\tau y\), \(\tau=\pm1\). Put \(W=y^2+H\). At \(t=0\), the ordinary folded difference of the sourced and unsourced kernels tends to \(-2y[ e^{-a\sqrt W}\cos(s y)-1]/\sqrt W\). The sine split kernel divided by \(t^2\) tends to \(e^{-a\sqrt W}\sin(s y)/\sqrt W\). The common scaled measure and ordinary/split Laplace powers produce overall factor t in their difference. Finally \(y=\rho x,\ H=\rho^2(1-x^2)\) has Jacobian \(2\rho^2\); the radial integrands become exactly those shown for \(I_1,I_2\). This uses the nonconstant real split contribution of the weighted e-only graph; dropping that split contribution would erase the second positive term of \(\mathcal J\).

For rigor first remove bounded \(0<w\le2\): before scaling, using \(|\sin(tw)|\le 2t\) and the bounded-w elementary heat estimates of the previous weighted-star proof gives \(O(t^2)\) there for the difference. For \(w>2\), the scaled domain has \(y>2t\), hence \(D_\tau^*\asymp y^2+H=\rho^2\) uniformly and the scaled linear phases are at most \(C\rho\). In the ordinary difference the damping/cosine factor minus one is at most \(C\min(1,\rho)\); the factor \(|\sin(y)|\) also supplies \(\min(1,\rho)\). The radial bound is \(C\rho^{-2}\min(1,\rho)^2\). In the sine split term the bound is \(C\rho^{-1}\min(1,\rho)e^{-c\sqrt{s(1-s)}\rho}\). For large rho its integral in s gains \(C/(1+\rho^2)\) by the square-root endpoint estimate, and it is integrable near zero as written. These bounds are uniform in the scaled domain t and justify the joint limit by dominated convergence, including the moved anchor neighborhoods. The Cutoff/normal orientation signs remain those already verified in the exact e-only graph and are not reintroduced in this calculation.

The exact full amplitude at these frequencies is
\[
\pi^2\sin t\,\left[-\sin t\left(\tfrac49\cos t+\tfrac23U(t)\right)
+\tfrac23\mathcal T_1(\sin(t\,\cdot);t)\right].
\]
Insert \(U(0)=1\), the exact odd H sine expansion from [the h elementary density and transform constants calculation](NONPARALLEL_RANK4_H_ELEMENTARY_DENSITY_AND_TRANSFORM_CONSTANTS.md), and the joint difference proved above. Since \(t^3\log t=o(t^2)\) here, the boxed expression follows. A one-site or independent-axis calculation cannot supply the compact \(\mathcal J\).

## Rigorous sign of the complete tame coefficient

For \(0<s,x<1\), \(I_2>0\), and \(I_1<0\). For the latter, at \(a=0\) its negative is \(x\{(1+s)\log(1+s)+(1-s)\log(1-s)\}/2>0\); its derivative in a is \(-[\arctan(d_+/a)+\arctan(d_-/a)]/2<0\). Moreover
\[
-I_1\le x\frac{(1+s)\log(1+s)+(1-s)\log(1-s)}{2}+\frac{\pi}{2}a,\qquad
I_2\le \tfrac12\log((1+s)/(1-s)).
\]
The needed split integrals are elementary:
\[
\int_0^1 \ell\,a\,ds=\pi/8,\quad
\int_0^1\ell\,\frac{(1+s)\log(1+s)+(1-s)\log(1-s)}2\,ds=-2/3+(7/6)\log2,\quad
\int_0^1\ell^2\log((1+s)/(1-s))\,ds=-8/3+(31/6)\log2.
\]
Multiplying by the x integrals gives
\[
0<\mathcal J\le
2\left[\frac{\pi^2}{16}+\frac8{15}\left(-\frac23+\frac76\log2\right)
+\frac4{15}\left(-\frac83+\frac{31}6\log2\right)\right]<1.91 .
\]
For the last bound one may use \(\pi<22/7,\log2<0.7\). Also \(\gamma<0.6\) (e.g. the decreasing sequence \(H_n-\log n\) at n=64, with \(\log2>0.693\)), so \(B_-<-0.55\). Thus \(B_-+\mathcal J<1.36<5/3\), which proves the claimed negative sign of the exact tame coefficient.

The first checker uses independent three-variable raw radial Sobol integration after scaling, including positive t=.04,.02,.01,.005, before the elementary radial elimination, and separately integrates the compact two-variable expression. This is a functional normalization cross-check, not the sign proof. The purely symbolic/rational checker verifies the split moments and strict bound. No physical local contact interpretation is inferred.

