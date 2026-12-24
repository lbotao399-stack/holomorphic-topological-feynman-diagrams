# Next equal-disk correction and all-aspect tangent even angular log asymptotics

This note concerns only the true moved **even angular logarithmic multiplier** on scaled Euclidean tangent disks. It adds the next relative coefficient correction for equal disks and the sharp integrated radius and first correction for any fixed positive disk-radius ratio. It does not evaluate the angular finite part, the odd angular kernel, geometry-dependent series coefficients, or the overall mixed period.

Let \(a,b>0\) be the tangent-disk radii, \(D=a+b\), and
\[
 {\cal L}_{a,b}(\delta)
 =\int_{a\mathbb D\times b\mathbb D} C_{\rm e}(\delta|A-B|)\,dA\,dB,
 \qquad C_{\rm e}(d)=\frac2\pi Q(-\sinh^2(d/2)).
\]
Thus its even coefficient of degree \(n=2j\) is the bare angular \(c_n\) times the exact moment of distance to the power \(n\).

## 1. Next bare angular endpoint term

Near \(d=i\pi\) let \(s=1-d/(i\pi)\) and \(q=\sin^2(\pi s/2)\). The exact complementary connection
\(Q(1-q)=\text{holomorphic}+Q(q)\log q/\pi\),
with \(Q(q)=\pi q/4+\pi q^2/32+O(q^3)\), gives the log germ
\[
 C_{\rm e}(d)=\text{holomorphic}+
           \left(\frac{\pi}{4}s^2-\frac{5\pi^3}{384}s^4+O(s^6)\right)\log s .
\]
Indeed its coefficient of \(\log s\) is \((q+q^2/8+O(q^3))/\pi\).
The conjugate endpoint is identical. For even \(k\),
\([z^n](1-z)^k\log(1-z)=-k!/[n(n-1)\cdots(n-k)]\) when \(n>k\), by multiplying the log series by the binomial polynomial. Direct transfer of both endpoints therefore gives
\[
 c_{2j}=(-1)^{j+1}\pi\,\pi^{-n}n^{-3}
   \left[1+\frac3n+\frac{7-5\pi^2/8}{n^2}+O(n^{-3})\right],\qquad n=2j .
\]
A slit disk past the first endpoints is available by the elliptic ODE; the \(s^6\log s\) endpoint residual has strictly smaller coefficient order than needed. The \(7\) comes from expanding the first rational binomial denominator, and \(-5\pi^2/8\) from the new \(s^4\) germ.

## 2. Exact second correction after equal-disk integration

For \(a=b=1\) the distance moment is the exact overlap/beta moment
\[
 M_n=\frac{2^{n+4}\pi}{n+2}
       {\rm B}\!\left(\frac{n+3}{2},\frac32\right).
\]
The gamma-ratio expansion through its second relative term gives
\[
 M_n=
 2^{n+9/2}\pi^{3/2}n^{-5/2}
 \left[1-\frac{29}{4n}+\frac{1209}{32n^2}+O(n^{-3})\right].
\]
For a direct algebra check, write \(x=n/2\); the log ratio
\(\log\Gamma(x+3/2)-\log\Gamma(x+3)\) has corrections
\(-21/(8x)+19/(8x^2)\) from Bernoulli polynomials \(B_2,B_3\).
Exponentiation gives \(745/(128x^2)\) at the second order, and multiplying by \(1/(n+2)\) yields the displayed numbers. Thus the complete tangent integrated even log coefficient has the exact second correction
\[
 [\delta^n]{\cal L}_{1,1}
 =(-1)^{j+1}2^{9/2}\pi^{5/2}(2/\pi)^n n^{-11/2}
  \left[1-\frac{17}{4n}
        +\frac{737/32-5\pi^2/8}{n^2}
        +O(n^{-3})\right],\quad n=2j .
\]

## 3. Unequal disks: sharp radius and first aspect-sensitive correction

Let \(U(r)\) be the area of intersection of disks of radii \(a,b\) whose centers are separated by \(r\). Near external tangency \(r=D\) its derivative is minus the length of the common chord:
\[
 -U'(r)=\frac1r
    \sqrt{[(a+b)^2-r^2][r^2-(a-b)^2]} .
\]
One verification differentiates the two circular segment areas at separation \(r\): their separation derivatives add to one and each area derivative per offset is minus the common chord. The displayed length follows from the triangle with sides \(a,b,r\).
Putting \(h=D-r\) and using \(U(D)=0\), the endpoint expansion is
\[
 U(D-h)=\frac43\sqrt{\frac{2ab}{D}}\ h^{3/2}
 \left[1+\left(\frac{9}{20D}-\frac{3D}{20ab}\right)h+O(h^2)\right].
\]
This follows by expanding the chord length first: its relative linear coefficient is \(3/(4D)-D/(4ab)\), and radial integration multiplies that coefficient by \(3/5\). In the convolution measure \(2\pi r U(r)dr\) the relative linear coefficient thus becomes \(-11/(20D)-3D/(20ab)\). Integrating the endpoint powers against \(r^n\) by beta moments and bounding the interval away from \(D\) exponentially gives
\[
 M_n(a,b)=2\pi^{3/2}\sqrt{2ab}\ D^3D^n n^{-5/2}
 \left[1-\frac{23/4+3D^2/(8ab)}{n}+O(n^{-2})\right].
\]
For clarity the \(h^{3/2}\) beta term contributes \(-35/(8n)\) from
\(\Gamma(n+1)/\Gamma(n+7/2)\); the linear density correction contributes
\(-[11/8+3D^2/(8ab)]/n\). Constants are for fixed \(a,b>0\), not uniform as either tends to zero.

Multiplying by the true angular \(c_n\) gives
\[
 [\delta^n]{\cal L}_{a,b}
 =(-1)^{j+1}2\pi^{5/2}\sqrt{2ab}\ D^3
      (D/\pi)^n n^{-11/2}
 \left[1-\frac{11/4+3D^2/(8ab)}{n}+O(n^{-2})\right],\qquad n=2j .
\]
Hence the sharp radius is \(\pi/D\) and the same soft \(9/2\)-power integrated cusp persists for all fixed positive aspects. Its incoming-axis leading amplitude, with \(z=1-\delta/(i\pi/D)\), is
\[
 \frac{32\pi^3\sqrt{2ab}\,D^3}{945}\ z^{9/2}
\]
after regular terms. This follows directly by differentiating the integrated local \(s^2\log s\) germ five times as in the equal-disk proof, with endpoint density
\((8\pi/3)\sqrt{2ab}\,D^3 y^{3/2}\,dy\) in \(y=(D-r)/D\).
The bare endpoint coefficients and the lens moment both verify the same amplitude. Shape degeneracy \(\min(a,b)/\max(a,b)\to0\) cannot be read uniformly from this asymptotic: its prefactor vanishes and its first relative correction diverges. The result concerns the integrated tangent even logarithm only.

