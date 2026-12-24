# Sharp full moved angular log bounds on all physical distances

Use \(T=h_{xy}+h_{xu}\), \(d=h_{yu}\), \(T\ge d\ge0\), and physical angular parameters \(m=e^{-2d}\), \(n=e^{-(T+d)}\). Denote by \(C(T,d)\) the local single-log multiplier of the true angular deficit after the canonical moving factor \(n m^{-1/4}\). The coefficient formula extends to the full real physical distance cone via its convergent angular series. It is a function associated with the angular kernel, not an evaluation of the full-period integral or a claim that a global distance expression is asymptotic to its logarithmic term.

Set \(x=\sinh(T/2)\), \(k=\sinh(d/2)\), \(A=\sqrt{1+x^2}\). The full exact formula is
\[
 C(T,d)=x-\frac1\pi\int_{-k}^k
 \frac{\sqrt{k^2-t^2}}{\sqrt{1+t^2}}
 \left[1-\frac{x}{A+\sqrt{1+t^2}}\right]dt .
\]

### Derivation on the physical cone

Write \(a=1-m,\ b=1-n\); then \(0\le a\le b<1\) by the triangle inequality. Start from the convergent Laurent residue
\[
 B=-\frac12\operatorname{Res}
 \left[(1+u)^{-3/2}\frac{\sqrt{u(u+a)}}{u+b}\,du\right]
\]
on any circle with radius between \(b\) and one, with branch \(\sqrt{u(u+a)}\sim u\) outside the short cut. This is the same angular logarithm generating series previously derived for small distances, and its Laurent residue is well-defined throughout the real physical cone. For \(0<a<b\), deform to the pole at \(-b\) and the cut \([-a,0]\). The normalized pole contributes \(\sqrt{(\cosh T-\cosh d)/2}\). The upper bank of the cut at \(u=-z+i0\) has square root \(+i\sqrt{z(a-z)}\), and the positive orientation traverses that bank right to left, giving the sign
\[
 C_{\rm cut}=\frac{nm^{-1/4}}{2\pi}
 \int_0^a\frac{\sqrt{z(a-z)}}{(1-z)^{3/2}(b-z)}dz .
\]
With \(z=1-e^{-d-s}\) this becomes
\[
 \frac1{2\pi}\int_{-d}^d \sqrt{(\cosh d-\cosh s)/2}
         [\coth((T-s)/2)-1]\,ds .
\]
The constant piece is even under common sign reversal after rescaling \(s=dv\); the coth piece and the signed analytic pole branch are odd. Symmetrize the coth part using
\((\coth((T-s)/2)+\coth((T+s)/2))/2=\sinh T/(\cosh T-\cosh s)\).
Now substitute \(t=\sinh(s/2)\). The even part is exactly
\[
 C_{\rm even}=-\frac1\pi\int_{-k}^k\frac{\sqrt{k^2-t^2}}{\sqrt{1+t^2}}\,dt ,
\]
in agreement with the earlier all-order \(d\)-only residue. The odd term is
\[
 \sqrt{x^2-k^2}
   +\frac{x}{\pi}\int_{-k}^k
         \frac{\sqrt{k^2-t^2}}{x^2-t^2}
                   \frac{\sqrt{1+x^2}}{\sqrt{1+t^2}}\,dt .
\]
The elementary semicircle identity
\(x\int_{-k}^k\sqrt{k^2-t^2}/(x^2-t^2)\,dt/\pi
=x-\sqrt{x^2-k^2}\) and the rationalization
\[
 \frac{\sqrt{1+x^2}}{\sqrt{1+t^2}}-1
 =\frac{x^2-t^2}{\sqrt{1+t^2}(\sqrt{1+x^2}+\sqrt{1+t^2})}
\]
cancel the pole complement and give the regular positive odd expression. Adding the even expression proves the boxed-in-text full formula, without any remaining singularity at \(x=k\). Endpoint cases follow by continuity, or directly by the pole when \(d=0\). The semicircle identity follows by \(t=k\sin\theta\), using the elementary integral of \(1/(x^2-k^2\sin^2\theta)\); the boundary is its continuous limit.

### Optimal constants and useful monotonicity

For \(x>0\) the bracket in the full formula is strictly positive. Therefore \(C\le x\), with equality exactly at \(k=0\); at fixed \(x\), it strictly decreases as the disk parameter \(k\) increases in the physical range \([0,x]\). This follows because \(\sqrt{k^2-t^2}\) grows at every fixed interior \(t\), and the integration interval grows. At fixed \(k>0\) within the physical range, the derivative with respect to \(x\) exceeds one and decreases to one: for every \(c_0=\sqrt{1+t^2}\), the derivative of \(x/(A+c_0)\) is \((1/A+c_0)/(A+c_0)^2>0\) and is strictly decreasing in \(x>0\). Hence the full function is also strictly concave in \(x\) at fixed \(k>0\); equality case \(k=0\) is exactly linear.

Its minimum at fixed \(x\) is the cone boundary \(k=x\). Recombine the positive odd expression and the even expression at that boundary, and scale \(t=xu\), to get
\[
 \frac{C(T,T)}x
  =\frac1\pi\int_{-1}^1
       \frac{A-x+xu^2}{\sqrt{1+x^2u^2}}\,
       \frac{du}{\sqrt{1-u^2}}.
\]
The exact identity
\[
 (A-x+xu^2)^2-u^2(1+x^2u^2)=(A-x)^2(1-u^2)
\]
implies the angular integrand ratio before the arcsine measure is strictly larger than \(|u|\) for interior \(|u|<1\). Indeed the numerator is positive. Since the arcsine mean of \(|u|\) is \(2/\pi\),
\[
 \boxed{\frac{2}{\pi}\sinh(T/2)<C(T,d)\le\sinh(T/2)\quad(T>0,\ 0\le d\le T).}
\]
Both multiplicative constants are optimal. On the boundary the exact square of the ratio inside the integral equals
\[
 u^2+\frac{(A-x)^2(1-u^2)}{1+x^2u^2}.
\]
It strictly decreases on the open interval in \(u\) as \(x\) increases; it is at most one and tends to \(u^2\). Thus \(C(T,T)/\sinh(T/2)\) strictly decreases from \(1\) to \(2/\pi\), the sharp large-distance lower ratio. No asymptotic extrapolation or numerical input is needed. At the all-zero point \(C=0\).

The accompanying small exact replay checks several Taylor coefficients with rational polynomial arithmetic, including the boundary-square identity at rational points on \(A^2-x^2=1\). All results concern the physical moved angular log multiplier only.

