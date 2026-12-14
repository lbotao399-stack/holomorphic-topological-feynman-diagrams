# Graph 3 by reversed integration

I checked the [two adjacent-square reductions](../../explore/line-defects/4d-cs-crossing/chambers/square-adjacent/README.md)
starting again at the resistance polynomials. The signed inverse Jacobian
of the triangle is $-L^3/(uvw)^2$. Indeed the reciprocal coordinates
give a transposition followed by three reciprocals, then common
multiplication by $L$. In logarithmic coordinates this last
rank-one change to the negative identity acts by $-1+2=1$
along the radial vector. The second triple inversion acts by
$1-2=-1$ there. These signs agree with twelve direct determinant
tests including the two additional rescalings of $u,v$. Homogeneity
of the slice function is $-1$ and differentiating $j+1/h$ contributes
$h^2$, as used in (3).

For the powers $c^i d^l$ I integrate $c$ first. Write $b=Q/k$.
With $z=D\sqrt{1+bd}$ the common factor is
$$
 2 b^{i-l}\,\frac{i!\,2^{i+1}}{\prod_{j=1}^{i+1}(q-2j)}.
$$
The remaining integrand, with $x=z^2$ but measure $dz$, has
denominator $x^m(1+x)^{m+1}$ and numerator
$$
 \sum_{a=0}^l(-1)^{l-a}\binom la D^{2m-1-2(i+a)}
                 x^{i+a}(1+x)^{m-i}.
$$
Equating polynomial coefficients gives the primitive in the basis
$z^{1-2n},z/(1+z^2)^n$ for $1\le n\le m$, and $\arctan z$.
The rational terms vanish at infinity. For $j$ I use ordinary
division followed by a single linear solve for the three towers
of inverse affine powers with a polynomial identity check. This
independently gives the six full eight-entry vectors, also after
exchanging the legs with the $k$ Jacobian. There are 138 distinct
transverse solves and 1,944 divisions in the [receipt](2026-12-13-square-adjacent.json).

I checked the moving letters and endpoint argument as follows.

* In the $R$ row the only logarithm has roots $0,-V/(1+V)$.
  For a finite pole other than $F_*$, the value of $F_*$ needed
  there is a resultant divided by the chosen pole's slope.
  This excludes a standalone $V_*$ there. Conversely at $F_*$
  only that pole, logarithm roots and endpoints enter the words.
  The polynomial part uses slopes in place of finite poles.
  This justifies the two distinct rows used in the division checks.
* On the tilted $k$ path the argument of $Z/W$ is positive and
  at most $3\arctan(1/4)$. In particular the two moving $V/Z$
  letters $W/Z$ and $W/(Z+W)$ stay below the interval. The
  three small $U/W$ letters have a common leading scale $-V/W$.
  Splitting the interval at $\sqrt{V/Z}$ after endpoint shuffle
  reduces their lower constants to the letters $0,-1$. No
  differences between their higher coefficients are needed.
* At the lower $k$ endpoint the approaches to one have scales
  $Qx/(1-x)$ and $-Z/(Z+W)$. For the latter the distance
  coordinate divided by $Z/(Z+W)$ runs below one, giving the
  stated detour. At $D=0$ only the positive square root of $Q$
  yields an interior limiting $x$ letter, namely $1/2$. The
  chosen contour avoids it. Holomorphy across spurious positive
  $D$ letters belongs to the sum by the common positive-sector
  majorant. The six-letter upper bound therefore applies to
  both complete coefficients.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-square-adjacent.py | cmp - 2026-12-13-square-adjacent.json
~~~
