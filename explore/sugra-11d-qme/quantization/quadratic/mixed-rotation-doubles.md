# First passive doubles at every rotation pole

Keep the [ordinary global input](mixed-rotation-edge.md) of weight $55$, before multiplying by the two rotation powers. Suppose its noncube scalar representative starts with three higher factors. On that graded piece allow
$$
          \frac{1}{f^r h^s\gamma^u},\qquad
             u\ge3,\quad r,s\ge1,\quad r+s\le3 .
$$
These poles are preserved by the [passive transformation](mixed-trace-pair.md#the-whole-passive-transformation) modulo rotation poles one and two. The image of this source in the joint count-four group at these two output poles is zero under the global hypothesis.

Here the ordinary contribution $\partial_0 u_{11}$ is treated on the indicated graded piece. The assertion does not include the varied terms in the [three equations](mixed-four.md), changes from lower higher-factor count, passive orders $r+s\ge4$ or the higher graded pieces.

## Source and tests

For a triple of higher degrees the [weight equations](mixed-trace.md#supported-coefficients) give
$$
 n_1+n_2+n_3=40-2r-s-3u,\qquad
 m=r+3s+2u-9,\qquad N=23-2(r+s+u).
$$
Each $n_i$ is at least four, so the rotation poles stop at eight and the largest individual degree is twenty. We include $(u,r,s)=(8,1,2)$ with degrees $(4,4,4)$. Its level $N=1$ gives no ordinary support column, but it still has transitions to lower poles.

Use the [Taylor bound](mixed-rotation-source.md#the-tests-at-d0) with free denominator $d^l$, where $l=14+s-r$. For a word of normalized weight $w$ count the regular terms $I^iJ^j$ and strictly negative terms $I^{-i}J^{-j}$ of degree $m+l-w$ on the punctured plane. At retained indices $h_1,h_2,h_3$ the required Taylor order at $I=1,J=2$ is
$$
             \max\left(0,\left\lceil
                 \frac{l-h_1-h_2-h_3}{2}\right\rceil\right).
$$
The regular terms have independent images in these Taylor coefficients, as verified by modular pivots. As in the original argument, this gives the overlap bound by adding the negative terms and Taylor orders, then subtracting the number of regular terms. It also gives zero count-two cohomology on each profile, both on the two-open union and on the noncubes.

For the supports use the [three-variable lift](mixed-rotation-edge.md#hessian-linear-term-and-rotation-together), now retaining $\bar h^a\bar f^b\gamma^g$ with $a+b\le1$, $0\le g\le5$. On the profile $(u,r,s)$ take the numerator $d^p\Delta^q$ with
$$
       (r,s;p,q)=(1,1;0,7),\ (2,1;1,7),\ (1,2;1,8).
$$
The Laurent expansion has just its constant term since $s\le2$. When going to poles $(v,r',s')$ sum the orders of the three factors to $(s-s',r-r',u-v)$ in the variables $(\bar h,\bar f,\gamma)$ before the displacement on the Hessian term. Equivalently on the support compute the shifted Hessian row as the sum of the normalized change and the displacement of the original arguments. This includes mixed orders of the rotation term on all three factors.

Use also the [global two-translation restriction](mixed-rotation-translation.md#restriction-to-two-translations) at $f^{-1}\alpha^{-1}\beta^{-1}I^{-1}J^{-1}$. If the resulting rotation pole is $v$, set $r'=s'=1$ in the order sums. There is no displacement on this chart. Put $d=1$, and include $(-1/(2I))^{s-1}$ for the Hessian pole. On a word of original weight $w$ the denominator $I^xJ^y$ satisfies
$$
                    2x+3y=w+6q-m-l.
$$
On the three original jet indices after variation, denoted by $i_1,i_2,i_3$, the coefficient before the denominator has weight
$$
          w+6q-i_1-i_2-i_3-4(s-1)-2(u-v).
$$
Thus the two negative simple exponents require
$$
 i_1+i_2+i_3=14+2v,\qquad
       \sum_{j=1}^3 (n'_j-i_j)=23-5v .
$$
The sum counts the $t$ powers of the three jets of degrees $n'_j$ after variation. Only $v=3,4$ contribute. In both cases take the quotient by $D_0$ exactly as in the [translation test](mixed-rotation-translation.md#one-laurent-coefficient-modulo-the-derivative).

## Simultaneous rank

At each profile keep independent ordinary pivots and choose trial additional rows. To select them we can use the negative Laurent coefficients and the truncated Taylor coefficients of the part regular in $J$ modulo the regular words. In particular after inverting $d$ the factor on a row is
$$
                    (J^2-4I^3)^q I^{-x}J^{-y}
$$
up to its fixed nonzero normalization. Its part regular in $J$ at $I=1$ is the sum of $\binom qj(-4)^{q-j}J^{2j-y}$ for $2j\ge y$. These additional coefficients only select rows. The joint lower rank uses the support and translation columns alone.

Eliminate the ordinary pivot columns in increasing order of the rotation pole and then increasing $r+s$, recording the effect of those substitutions on each later incoming row. Keep every nonpivot support column as well as both sets of translation columns. The [calculation](mixed-rotation-doubles.py) uses the prime $1000003$ with denominator checks. The [replay](mixed-rotation-doubles.log) gives the following cumulative bounds, after both passive doubles when present.
$$
\begin{array}{c|r|r|r|r}
 u\text{ through}&\text{overlap bound}&\text{ordinary pivots}&
       \text{support}&\text{support and translations}\\\hline
 3&12038&11953&11994&12037\\
 4&16592&16488&16543&16591\\
 5&18295&17922&18246&18294\\
 6&18835&18251&18786&18834\\
 7&18954&18288&18905&18953\\
 8&18966&18289&18917&18965
\end{array}
$$

There is thus at most one class satisfying the two tests together. The [Hessian witness](mixed-rotation-edge.md#the-one-dimensional-kernel) at pole three still represents a nonzero class. Indeed the quotient by pole three has zero count-two cohomology by the individual Taylor tests and its finite pole filtration. Hence inclusion of pole three induces an injection in count three. Its witness has the same zero support and translation tests in the enlarged problem. No choice of a Laurent coordinate on the lower pole is required for arbitrary representatives of the enlarged source. The [common primitive](mixed-rotation-edge.md#lower-poles) of this single witness therefore suffices for the whole indicated global contribution.

Run with Python FLINT via `python3 -IB mixed-rotation-doubles.py | cmp - mixed-rotation-doubles.log`.
