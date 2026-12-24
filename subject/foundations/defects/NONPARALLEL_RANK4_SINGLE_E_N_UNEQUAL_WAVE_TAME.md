# Unequal comparable rays in the actual single-e Neumann graph

Keep only the central edge e Neumann and all others Dirichlet. The two junctions have real sine profiles; z has an independent even cosine, with x,y unsourced. In the notation of the previous mixed three-wave results take
\[
P=\lambda t,\qquad Q=t,\qquad R=\kappa t,\qquad t\downarrow0,
\]
for positive \(\lambda,\kappa\). This is the same normalized signed boundary period, not a conjecture about physical contact subtractions. The exact expansion is
\[
\boxed{K(\lambda t,t,\kappa t)=
-\frac{32\pi^2}{45}\lambda t^2\log(1/t)
+\pi^2\lambda\left[-\frac{10}{9}+\frac23(B_-+\mathcal J(\kappa))\right]t^2+o(t^2).}
\]
The little-o is uniform for bounded \(\lambda,\kappa\) in compact subsets of their nonnegative ranges. The constant \(B_-=(16/15)(\gamma+\log2-1)-196/225\) is the odd H tame coefficient. Define the standard elementary functions \(I_1,I_2\) as in [the single e n equal wave exact tame calculation](NONPARALLEL_RANK4_SINGLE_E_N_EQUAL_WAVE_EXACT_TAME.md), now allowing \(b>x\) and letting \(\arctan(d_-/a)\) use its ordinary real signed value. The exact ray function is
\[
\mathcal J(\kappa)=2\int_0^1dx\int_0^1ds\
\left[-4x(1-x^2)\ell I_1(x,\kappa\sqrt{s(1-s)},\kappa sx)
+\kappa(1-x^2)^2\ell^2 I_2(x,\kappa\sqrt{s(1-s)},\kappa sx)\right],\qquad
\ell=3/2-s.
\]
In particular \(\mathcal J(0)=0\), and the existing comparable case is \(\mathcal J(1)\). Two new rigorous consequences are:

* The **full finite tame coefficient**, after subtracting the negative logarithmic term in the box, is strictly negative for \(0\le\kappa\le1\) and strictly positive for \(\kappa\ge16\), at every fixed \(\lambda>0\). This is a sign change of the finite coefficient, not the sign of the entire low-t amplitude; the leading log stays negative on both fixed-ratio regimes. By continuity there is at least one ratio between 1 and 16 where the full finite coefficient vanishes; uniqueness is not claimed.
* There is an exact sequential large-ratio constant:
\[
\mathcal J(\kappa)=\frac{16}{15}\log\kappa+\frac{26}{25}+o(1)\quad(\kappa\to\infty).
\]
Here the tame coefficient has already been extracted for fixed ratio; the statement is not a uniform two-parameter assertion for \(\kappa t\) outside the low-frequency regime.

## Exact unequal-ray scaling

From the already exhausted oriented e-only graph, the amplitude is
\[
\pi^2 \sin P\left[-\sin Q\left(\tfrac49\cos R+\tfrac23 U(R)\right)+\tfrac23\mathcal T_1(\sin(Q\,\cdot);R)\right].
\]
Rescale \(w=y/t,h=H/t^2\) in the positive-w half of the star difference with \(R=\kappa t\) minus R=0. Then polar \(y=\rho x,H=\rho^2(1-x^2)\) produces the same ordinary and real-split terms as in the equal-wave calculation, but with damping \(a=\kappa\sqrt{s(1-s)}\), phase \(b=\kappa sx\), and extra factor \(\kappa\) from the real split sine insertion. Consequently the star difference is \(t\mathcal J(\kappa)+o(t)\); the outer factor of two again comes from odd density times odd sine. The \(I_1\) integration-by-parts identity remains valid at \(d_-=x-b<0\): the sine integral and \(d_-\log(a^2+d_-^2)\) are signed, and the arctangent is odd. No artificial replacement by \(|d_-|\) occurs.

For compact ratio ranges, the ordinary scaled difference has majorant \(C\rho^{-2}\min(1,\rho)^2\). At large rho the sine-split integrand is bounded by \(C/(\sqrt{s(1-s)}\,\rho^2)\), using \(\sup_{\kappa\ge0}\kappa e^{-c\kappa \sqrt{s(1-s)}\rho}\le 1/(ce\sqrt{s(1-s)}\rho)\); at small rho its compact-ratio bound is uniform. These are integrable even approaching \(\kappa=0\). Bounded unscaled w gives \(O(t^2)\) for the difference as before. The scaled integrand converges jointly along any convergent bounded \(\kappa\) sequence, proving compact-uniformity by dominated convergence and compactness. Expand \(\sin P,\sin Q,U(R)\) and insert the exact H sine law to obtain the box. All sign and normalization factors are inherited from the already checked e-only contractions.

## Rigorous sign change as a function of the frequency ratio

Both elementary terms in \(\mathcal J(\kappa)\) are nonnegative: \(I_2\ge0\), and \(-I_1(a,b)\) increases with b from its nonnegative value at b=0, since \(\partial_b(-I_1)=I_2\). Its a derivative is half the sum of the two signed arctangents, nonnegative (because \(d_+\ge|d_-|\)). The integral is strictly positive for \(\kappa>0\). For \(0\le\kappa\le1\), bound
\[
-I_1 \le \frac x2[(1+s)\log(1+s)+(1-s)\log(1-s)]+\frac\pi2\sqrt{s(1-s)},\qquad
\kappa I_2\le \frac12\log\frac{1+s}{1-s}.
\]
The resulting uniform bound is \(\mathcal J<1.91\) by the moments checked in the equal-wave result; \(B_-<-0.55\), so their sum is less than \(5/3\). This proves the first sign.

For arbitrary \(\kappa>0\), \(-I_1(a,b)\ge-I_1(a,0)=\frac x2\log(1+a^2/x^2)+a\arctan(x/a)\ge x\log(a/x)\). The split term is nonnegative, thus
\[
\mathcal J(\kappa)\ge\frac{16}{15}\log\kappa-\frac{112}{225}.
\]
For the constant here use \(\int\ell\log\sqrt{s(1-s)}\,ds=-1\) and \(\int x^2(1-x^2)\log x\,dx=-16/225\). At \(\kappa\ge16\), use \(\log2>0.69\) and \(\gamma>0.5\) (e.g. \(H_{15}-\log16>0.5\) with \(\log2<0.7\)), to obtain \(B_-+\mathcal J>5/3\) strictly. Continuity is given by the same compact-ratio dominated bound or the exact compact elementary integral.

## Exact large-ratio constant

Put \(a_0=\sqrt{s(1-s)},\ b_0=sx,\ r=x/\kappa,\ S=a_0^2+b_0^2=s(1-s+s x^2)\). Define \(F_a(d)=d\log(a^2+d^2)/2+a\arctan(d/a)\), an odd function with derivative \(1+\log(a^2+d^2)/2\). The exact centered difference for the ordinary term gives
\[
-I_1-x\log\kappa=-x\log x+\frac x2\int_{-1}^1[1+\tfrac12\log(a_0^2+(b_0+rv)^2)]\,dv.
\]
The exact centered difference for the split term is
\[
\kappa I_2=\frac x2\int_{-1}^1\frac{b_0+rv}{a_0^2+(b_0+rv)^2}\,dv.
\]
For \(\kappa\ge1\), the first is dominated by an integrable constant plus \(x|\log x|+x|\log a_0^2|\). The second is dominated by \(x/(2a_0)\). These bounds handle both s endpoints, including the \(s\to1,x\to0\) corner. The limits are \(x[1+\frac12\log S-\log x]\) and \(x b_0/S\), respectively. After removing the integrated \(x\log\kappa\), the residual exact constant is
\[
8\int_0^1x^2(1-x^2)\left[1-\log x+\frac12\int_0^1\ell\log S\,ds\right]dx
+2\int_0^1 x^2(1-x^2)^2\int_0^1\frac{\ell^2}{1-s+sx^2}\,ds\,dx.
\]
To integrate, write \(z=1-x^2\). The necessary s primitives are
\[
f(z)=\int_0^1\ell\log(1-zs)\,ds=\frac{(4z^2-6z+2)\log(1-z)-5z^2+2z}{4z^2},\quad
g(z)=\int_0^1\frac{\ell^2}{1-zs}\,ds=\frac{10z^2-4z-(3z-2)^2\log(1-z)}{4z^3}.
\]
Their combination simplifies **exactly**:
\[
4x^2 z f(z)+2x^2 z^2 g(z)=-x^2 z\log x.
\]
Together with \(\int\ell\log s=-5/4\), the constant is
\[
8\int x^2(1-x^2)(3/8-\log x)\,dx-\int x^2(1-x^2)\log x\,dx=26/25.
\]
This cancellation is an elementary relation between the ordinary and real-split slots; dropping the real-split insertion would change the constant. The exact checker exercises the elementary s integrals, cancellation and both rational sign bounds; the quadrature independently checks the values of the compact integral on finite rays.

