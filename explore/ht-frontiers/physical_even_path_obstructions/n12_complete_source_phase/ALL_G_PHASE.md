# Complete positive-source phase of the actual definite twelve-loop HT graph

For \(r=2\) (four added paths, twelve loops) all thirteen retained Schwinger widths are independently integrated over their full positive axes, with the old held and gauge widths fixed. Put \(w=\xi/2\) and \(y=1/g_0>0\). The normalized complete signed result is
\[
 A(w,y)=\mathbb E P(w+y X),\qquad X=\frac{1}{2}\sum_{i=1}^4U_i,\qquad P(z)=\sum_{k=0}^7 c_k z^k ,
\]
where the \(U_i\) are independent uniforms on \((0,1)\). The normalization removes the known nonzero parity and scalar factors only. This is the signed physical source after the exact cube average, not an unintegrated source kernel. The exact directed \(c_k\) enclosures are obtained from the separate original lattice replay and pinned high-degree identities; the independent anchor closes all 83,521 aligned coefficients. No spectral energy gap, positivity of the unsigned graph, or arbitrary loop extension is asserted here.

There are two actual simple positive boundary roots \(0<y_l<y_h\) of \(B(y)=A(0,y)\), with
\[
         .00196<y_l<.00198,\qquad 7.7<y_h<8.2 .
\]
The number of **positive** physical source zeros is exactly two for \(0<y<y_l\), one for \(y_l\le y<y_h\), and zero for \(y\ge y_h\). Equivalently, as \(g_0\) increases through \(1/y_h\) and \(1/y_l\), it has zero, one, and two, with the equality cases on the lower-count side. Each counted source zero is simple. Both present positive branches are strictly increasing in \(g_0\). The two boundary entries are transverse; there is no positive source-root collision.

## Finite exact coefficient checks

Use \(\delta=1/250\) and \(Y=36/5\). Directed rational Bernstein conversion with the frozen coefficient intervals proves:

1. \(P'(z)>0\) for \(0\le z\le3\delta\), \(P(0)<0<P(\delta)\); \(P>0\) on \([\delta,21/2]\). On \(0\le s\le2/21\) the derivative of \(s^7P(1/s)\) is strictly positive. Since \(P(56/5)<0\), the sign on \(z\ge\delta\) is strictly positive and then strictly negative with one simple crossing \(H\), where \(21/2<H<56/5\).
2. \(B'(y)>0\) for \(0\le y\le\delta\), and exact opposite signs bracket \(y_l\) as above.
3. \(A(w,y)>0\) on the entire rectangle \(0\le w\le\delta,\ \delta\le y\le Y\) via two certified cells.
4. For \(y\ge Y\), all seven nonconstant coefficients of \(A\) as a polynomial in \(w\) are strictly negative. For the coefficient of \(w^k\), divide by \(y^{7-k}\) and take an outward Bernstein box on \(s=1/y\in[0,1/Y]\). The derivative of \(s^7 B(1/s)\) on this interval is positive, and the opposite signs at 7.7 and 8.2 certify its single boundary root there. The two-variable derivative \(\partial_s[s^7 A(w,1/s)]\) is strictly positive as well for \(0\le w\le\delta,\ 0\le s\le 1/Y\).

All signs above are strict from exact rational bounds, not root estimates at the coefficient midpoints. The check computes the four-uniform moments from elementary convolution, then scales to \(X\). Products with positive Bernstein weights preserve the stored coefficient directions. The displayed margins are diagnostic, not data used for acceptance.

## Positive translates with strictly increasing scores

Let \(f(u)\) be the four-uniform density on \((0,4)\). On \(0<u<1\) it is \(u^3/6\). On \(1<u<2\) it is \((u^3-4(u-1)^3)/6\), and the remaining pieces follow by reflection about 2. Thus \(f\) is \(C^2\) and positive in its open support; it vanishes to order three at both endpoints. It is strictly log concave. On \((0,1)\) this follows directly, and on \((1,2)\) the exact replay proves \((f')^2-ff''>0\) using Bernstein coefficients; reflection handles \((2,4)\). Continuity of \(f'/f\) across the knots gives a strictly decreasing score \((\log f)'\) throughout the open support.

The density of \(z=w+yX\) is \(\rho(z)=2 f(u)/y\), with \(u=2(z-w)/y\). At a zero of \(A(w,y)\) with \(w\ge\delta\), the support must straddle \(H\); otherwise \(P\) has just one strict sign throughout it. Differentiate the translate in \(w\), evaluating via \(z\); the score is \(\partial_w\log\rho=-2(\log f)'(u)/y\), strictly increasing in \(z\). Its value at \(H\) can be subtracted in the derivative integral because \(A=0\). The integrand has strict negative sign on both sides of \(H\): the sign of \(P\) is positive below \(H\) and negative above \(H\). The score product is integrable (the density vanishes cubically at the moving endpoints), and there are no boundary terms. It follows that every zero with \(w\ge\delta\) is simple with \(\partial_w A<0\). A continuous differentiable function whose zeros all cross strictly downwards has at most one zero on this region. Existence follows whenever \(A(\delta,y)>0\), since the leading \(w^7\) coefficient is strictly negative.

For monotonicity on this branch the scale score \(\partial_y\log\rho=-(1+u(\log f)'(u))/y\) is nondecreasing in \(z\), strictly increasing for \(u>1\). Indeed \(u(\log f)'(u)=3\) for \(0<u<1\). For \(1<u<2\), write \(k=1-1/u\in(0,1/2)\); the same expression is
\[
  3-\frac{12 k^2(1-k)}{1-4k^3},
\]
strictly decreasing since the numerator in the subtracted fraction strictly increases and the positive denominator decreases. On \(u>2\) the expression decreases strictly by log concavity and \((\log f)'(u)\le0\). Subtract the score at \(H\) once again. Strict negativity now holds on a nonempty upper portion of the support, so \(\partial_y A<0\) at the root. Consequently \(dw/dy<0\) for the positive upper branch wherever \(w\ge\delta\).

## Assemble the phase

For \(0<y\le\delta\) and \(0\le w\le\delta\), all arguments \(z=w+yX\) lie in \([0,3\delta]\), where \(P'>0\). Thus \(\partial_w A>0\), \(\partial_y A=\mathbb E[XP'(w+yX)]>0\), and \(A(\delta,y)>0\). A unique simple lower positive crossing exists exactly when \(B(y)<0\), with \(dw/dy<0\); at \(B=0\) the boundary zero is excluded. The higher crossing exists and is simple by the translate argument.

For \(\delta\le y\le Y\) there is no low-\(w\) zero and \(A(\delta,y)>0\) by the exact rectangle check, hence exactly one simple higher crossing. For \(y\ge Y\) all nonconstant \(w\) coefficients are strictly negative, so \(A_w<0\) for \(w\ge0\). The last crossing is present exactly when \(B(y)>0\). At any part of this branch with \(w\le\delta\), the positive reciprocal derivative in check 4 implies \(A_y<0\) at the zero and hence \(dw/dy<0\). This joins the monotonicity proved by the score argument for \(w\ge\delta\). The boundary roots have nonzero \(\partial_y B\); at each, \(A_w\) also has the strict sign from its low- or high-\(y\) regime, so entry through zero is transverse. There is no remaining region where an additional positive root can appear.
