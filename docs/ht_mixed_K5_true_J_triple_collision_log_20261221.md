# Uniform logarithmic cusp of the true elliptic factor at triple collision

For physical moving distances \(h_{xy},h_{xu},h_{yu}\), put \(L=h_{xy}+h_{xu}+h_{yu}\),
\(m=e^{-2h_{yu}}\), and \(n=e^{-L}\). The exact angular kernel includes
\[
 J(m,n)=\int_0^1\frac{\sqrt{(1-v^2)(1-mv^2)}}{1-nv^2}\,dv .
\]
The following estimates are for this actual elliptic factor, independently of the far-distance expansion or global positive-measure estimate.

Write \(a=1-m,\ b=1-n\). By the triangle inequality \(h_{yu}\le L/2\); in particular the weaker condition \(n\le\sqrt m\) holds and gives \(0\le a\le2b\). In fact the bound below holds for *every* \(0<b\le1,\ 0\le a\le\min(1,2b)\):
\[
 \left|J(1-a,1-b)-1+\frac{b-a/2}{2}\log(1/b)\right|
 \le \frac52 b .
\]
To prove it use \(y=v^2/(1-v^2)\) to express the given integrand as \(\sqrt{1+ay}/(1+by)\), a positive number at most one. Split at \(v_b=(1+b)^{-1/2}\), where \(by=1\). On the first interval let \(E=1+ay/2-\sqrt{1+ay}\). By rationalization or the second derivative bound, \(0\le E\le a^2y^2/8\le b^2y^2/2\). Exact subtraction gives
\[
 \frac{\sqrt{1+ay}}{1+by}-1+(b-a/2)y
 =\frac{(b-a/2)b y^2-E}{1+by}.
\]
The absolute value is at most \(b^2y^2\). Because \(y\le[2(1-v)]^{-1}\) and \(1-v_b\ge b/4\), the integrated error on the first interval is at most \(b\). The second interval loses at most its length \(1-v_b\le b/2\). Finally
\[
 \int_0^{v_b} y\,dv =
 \tfrac12\log(1/b)+\log(\sqrt{1+b}+1)-v_b,
\]
whose last two terms have absolute difference below one. Multiplication by \(0\le b-a/2\le b\) finishes the bound.

In physical distances, \(b-a/2=h_{xy}+h_{xu}+O(L^2)\), \(b=L+O(L^2)\). Thus uniformly over every hyperbolic triangle shape as \(L\to0^+\),
\[
 J(m,n)=1-\frac{h_{xy}+h_{xu}}2\log(1/L)+O(L).
\]
The half-power edge distance affects the perimeter inside the logarithm but cancels out of its linear prefactor. Since \(L/2\le h_{xy}+h_{xu}\le L\), the log suppression is genuine in every shrinking nonzero physical triangle, including coincidence of two sites at every stage. Along any directional family with \((h_{xy}+h_{xu})/L\) convergent the normalized logarithmic coefficient lies in \([1/4,1/2]\); both endpoints occur in the limiting repeated-site cases \(x=y\) and \(y=u\), respectively. For the latter \(m=1\) and one can also verify directly from \(J(1,n)=1/n-(1-n)\operatorname{atanh}\sqrt n/n^{3/2}\). Nothing about the unconditioned global period or its enclosure follows from the local cusp alone.

