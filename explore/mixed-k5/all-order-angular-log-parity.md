# All-order true angular single logarithm and exact even part after moving factors

Canonical mixed \(K_5\) physical angular factor \(J\), with its exact moving exponential. This concerns angular logarithmic multipliers in an infinitesimal collision direction. It is not an all-order claim for the integrated collision tube or for the full undamped physical period.

### Convergent one-log decomposition

Put \(a=1-m,\ b=1-n,\ \lambda=a/b\). In the physical region \(0\le\lambda\le1\). The positive variable \(u=(1-v^2)/v^2\) puts the actual deficit in the form
\[
 1-J=\frac12\int_0^\infty (1+u)^{-3/2}
       \left[1-\frac{\sqrt{1+\lambda b/u}}{1+b/u}\right]du.
\]
Define \(f_n(\lambda)\) by
\[
 \sum_{n\ge0}f_n(\lambda)t^n=\frac{\sqrt{1-\lambda t}}{1-t}.
\]
For \(n\ge1,\ 0\le\lambda\le1\), these coefficients lie in
\([\sqrt{1-\lambda},1]\): the coefficient is one minus a partial sum of nonnegative binomial terms, bounded by their complete sum. In particular the bounds are uniform even at both direction endpoints.

For real \(0<b<1/8\), split the integral at \(4b,1/2\). In the first piece the exact rescaling \(u=bw\) yields a factor \(b\) and no \(b\)-dependence in the singular angular ratio, which becomes \(\sqrt{w(w+\lambda)}/(1+w)\). The remaining factor \((1+bw)^{-3/2}\) is analytic uniformly for \(|b|<1/4\) and \(0\le w\le4\). In the last piece the ordinary \(b/u\) expansion is uniformly integrable. In the middle piece expand both \((1+u)^{-3/2}\) and the angular ratio. A term of indices \(k\ge0,n\ge1\) is proportional to \(b^n u^{k-n}\). Only \(k=n-1\) produces a logarithm. The nonlogarithmic endpoint terms are analytic sums: at the upper endpoint they scale like \(b^n(1/2)^{k-n+1}\), at the lower endpoint like \(4^{k-n+1}b^{k+1}\); the denominators \(k-n+1\) are nonzero integers. Binomial coefficients of \((1+u)^{-3/2}\) grow at most linearly, and the preceding \(f_n\) bound ensures absolute uniform convergence on compact subdiscs \(|b|<1/4\). This shows exactly
\[
 1-J=A(b,\lambda)+B(b,\lambda)\log(1/b),\qquad
 B(b,\lambda)=\frac12\sum_{n\ge1}
     \frac{(3/2)_{n-1}}{(n-1)!} f_n(\lambda)b^n .
\]
Here \(A,B\) are \(b\)-analytic on the stated uniform disc and continuous in physical directions \(\lambda\), not merely formal asymptotic series. The expansion agrees with the real physical integral initially on \(0<b<1/8\) (and on the overlap by real analytic continuation). There are no higher powers of the logarithm. For any fixed \(\lambda>0\) the same argument gives local analytic \(\lambda\)-dependence near it (with slightly smaller complex discs if needed), since the inner \(\lambda+w\) branch has positive real part.

The exact recurrence is
\[
 f_0=1,\quad f_1=1-\lambda/2,\qquad
 (n+1)f_{n+1}=[(1+\lambda)n+1-\lambda/2]f_n
                   -\lambda(n-\tfrac12)f_{n-1}.
\]
It follows by multiplying the derivative of the displayed generating function by \((1-t)(1-\lambda t)\). Therefore the full moved angular log coefficient in a fixed shape ray can be extracted using only finite polynomial work at each order: multiply \(B\) by \(n\,m^{-1/4}\) and substitute \(m=e^{-2d},n=e^{-(T+d)}\), where \(T=h_{xy}+h_{xu}\), \(d=h_{yu}\). In this last sentence \(n\) in the moving multiplier is the angular parameter, not the recurrence index. Under a fixed physical direction \(T,d\) scaled together, \(\log(1/b)\) differs from the logarithm of the scaling parameter only by analytic terms. At the repeated-site endpoint \(d=0\), \(\lambda\) is identically zero, so that endpoint also has the exact one-log expansion. No uniform analyticity in the direction variable through \(\lambda=0\) is claimed.

### Exact parity under reversal and disappearance of T from all even coefficients

For the algebraic argument write \(m=1-a,\ n=1-b\), and define
\[
 {\cal C}(a,b)=n\,m^{-1/4}B(b,a/b).
\]
The residue encoding the same explicit \(B\) is
\[
 B=-\tfrac12\operatorname{Res}_{u=0}
 \left[(1+u)^{-3/2}\frac{\sqrt{1+a/u}}{1+b/u}\right] .
\]
Here the residue is a Laurent coefficient on a fixed small annulus \(\max(|a|,|b|)<|u|<1\), or equivalently the formal residue at each homogeneous degree in \(a,b\); no branch of an integral through its poles is required. In physical distances sign reversal \((T,d)\mapsto(-T,-d)\) corresponds to
\[
 a'=-a/(1-a),\qquad b'=-b/(1-b).
\]
Substitute \(w=-u/(1+u)\) in the residue differential. Its transformed version acquires \(-(\sqrt m/n)(1+w)\), times the same differential with \(a',b'\). Consequently
\[
 {\cal C}(a,b)+{\cal C}(a',b')
 =\frac{m^{1/4}}2\operatorname{Res}_{w=0}
       \left[w(1+w)^{-3/2}\sqrt{1+a'/w}\right].
\]
Indeed the factor in the combined residue is \((1+w)-1/n=w+b'\), which cancels the denominator \(1+b'/w\) exactly. Residue invariance applies termwise to a meromorphic differential in the formal expansion, since the change of variables has nonzero derivative at zero. Therefore **every even homogeneous logarithmic coefficient of the physical moved angular kernel depends only on \(d\)**, not \(T\).

An exact expression for the entire even part (half the sum above) is
\[
 {\cal C}_{\rm even}
  =-\frac{m^{1/4}(a')^2}{32}\,
      {}_2F_1(\tfrac32,\tfrac32;3;a')
  =-\frac{\sinh^2 d}{\pi}\int_0^1
       \frac{\sqrt{t(1-t)}\,dt}{[\cosh d+(2t-1)\sinh d]^{3/2}} .
\]
The first equality follows from the binomial series in the one residue with index \(j\ge2\); the second is the Euler beta integral (its normalization is \(B(3/2,3/2)=\pi/8\)). This expression is manifestly even by \(t\mapsto1-t\), and strictly negative for real \(d\ne0\) in its analytic continuation. This is a statement about the sum of the even Taylor terms, not a claim about each higher even Taylor coefficient's sign.

As low-degree exact checks, the full moved logarithmic multiplier (with degrees by \(T,d\)) begins
\[
 T/2,\qquad -d^2/8,\qquad
 T(2T^2+3d^2)/96,\qquad -5d^4/768 .
\]
The second and fourth terms confirm the all-order even-sector restriction. Finite angular terms, geodesic and volume corrections, and site profiles may change what remains after integration; the parity result alone does not give an all-order collision-tube expansion or a global physical period enclosure.

