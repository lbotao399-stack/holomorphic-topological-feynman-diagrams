# Complementary convergence inequalities and the parallel-pair integral

I checked the [Wilson core pole shifts](../../explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles/README.md).
The [replay](2026-12-13-wilson-sectors.py) enumerates bounded arrays of
exponents at fixed total degree and filters them by **lower** bounds
on subsets. It reproduces all 42 counts and lexicographic hashes,
[155,766 entries](2026-12-13-wilson-sectors.json) altogether.

For a proper nonempty set $T$ let $c_X(T),c_H(T),c_Y(T)$ be the
numbers of independent cycles in those edges in each of the three
vertex conventions. Any maximal forest there extends to a spanning
tree. Thus each cycle number is the minimum number of edges of
$T$ omitted by a tree. With $\nu(T)$ the sum of the monomial's
exponents, my test is
$$
  |T|+\nu(T)>
      p c_X(T)+(r+1/2)c_H(T)+(m+3/2)c_Y(T).
$$
The full set gives equality by projective degree. Complementing
therefore gives exactly (3). Component merging suffices to compute
all these cycle numbers. The ordered-sector proof uses the same
greedy edge order in all three vertex conventions, with a separate
forest in each. For signed polynomials on a dyadic box, the ratio
between the integral of the absolute value on its unit rescaling
and the sum of absolute coefficients has a positive minimum on
the coefficient unit sphere. This justifies monomial separation.

## Changes of powers

With $n=m+r$ and $k=n+p$ I obtain the following.

* On the adjacent square the prefactors before substituting
  $S=R^2/(MNj)$ are
  $R^3(Nj)^{-2}M^{-5}(1-j)^{-2}$,
  $(Mj(1-j)/A)^p$ and
  $(M(1-j)/S)^{n+2}D^{-2r-1}$. Their product gives the stated
  $M^{p+2n-1}N^n j^k(1-j)^k/(D^{2r+1}A^p R^{2n+1})$.
  Both squares use the same transverse moments at $q=2m+3$,
  where both exponents are at most $m$. The radial beta arguments
  are strictly positive even at the upper bound.
* The opposite square has exponent $k+2-3=k-1$ on each
  inverted quadratic. After division by the two linear slopes
  the first radial power is $n-1-\alpha$, with extra power
  $\min(0,k-e-f)$ from integrating the pole stack. Its lower
  bound $-1$ follows respectively from $\alpha\le n$ or
  $\alpha+e+f\le2n+p$. The angle powers remain nonnegative.
  The other corner has the identical argument. This also checks
  the endpoint integrability of the folded terms at fixed
  positive $D$ since the two corners stay separated.
* The prism gives $3-2(k+2)+g+h+i=g+h+i-2k-1$ on its
  quadratic. The order in the contour coordinate is
  $3+2(2+2k-h-i-(2k+1-g-h-i)+e+\gamma)$, equal to
  $5+2(g+e+\gamma)$. The bipartite graph has exponent $k-1$
  on both inverted quadratics before the star powers. The
  $R$ exponent after scaling all variables is
  $1+(\mu+k-1)+(\nu+k-1)-2\mu-2\nu=2k-1-\mu-\nu$.
  The outer Jacobian supplies two powers of $D$. Corner
  convergence follows from $h\le k$ or $d+f+h\le 2k$
  and the corresponding pair for the other star.

Hence these shifts change rational exponents while preserving
the alphabets and branch choices of the four original reductions.

## Graph zero by the opposite triangle order

For the numerator $abf$ at $(p,r,m)=(0,0,1)$ put $s=a+b$,
$w=a/s$. Integrating **first** $e$, then $s$, then $w$, leaves
$$
 \frac{4f}{3\sqrt X\,(H')^2\sqrt T}.
$$
The $e$ primitive contributes $2/(3H')$ and the $s$ primitive
$2/(w(1-w)H'\sqrt T)$. The original factor $w(1-w)$ cancels.
The triangle inversion and the section $P_1+P_2=1$ give
$4AB/(3R^2\sqrt{P_1P_2+C})$. For general shifts the three beta
integrations give $X^{-p-r-1/2}(H')^{-u-\eta-1}T^{-v}$, with
total power $-(k+2)$ on $X$ after the section. This checks (4),
including the powers of the three reciprocal variables.

In the example put $A=P_1a_0$, $B=P_2b_0$, $C=P_1P_2z$ as in
the reduction and use its positive $l,h_0$. The integral over
$P_1$ follows by differentiating with respect to the
positive arguments in
$$
    \int_0^\infty\frac{dt}{(t^2+1)(l^2 t^2+h_0^2)}
    =\frac{\pi}{2h_0(l+h_0)} .
$$
In fact just the negative derivative in $l^2$, times two,
gives $\pi/(2lh_0(l+h_0)^2)$. In the subsequent variables
$x=1/l$, $y=1/h_0$ keep $0<y<x<1$. The $z$ integral is
$2(1/x-1)$, so the overall factor is $32\pi/3$.

I integrate $x$ before $y$ in the remaining triangle. Its inner
integral after extracting $y^2/(1-y^2)$ is
$$
 \int_y^1\frac{x\,dx}{(1+x)(x+y)^2}
     =\frac{\log((1+y)^2/(4y))}{(1-y)^2}
       -\frac1{2(1+y)}.
$$
Put $t=(1-y)/(1+y)$. Eight times the triangle integral is
$$
 \int_0^1\frac{(1-t)^2}{1+t}\,dt+
 \sum_{j=2}^{\infty}\frac1j\left(
       \frac1{2j-2}-\frac2{2j-1}+\frac1{2j}\right).
$$
This uses the positive series of $-\log(1-t^2)-t^2$.
The rational integral equals $4\log 2-5/2$. The three sums
are $1/2$, $2-4\log2$ and $(\zeta(2)-1)/2$ by partial
fractions. Restoring the factor gives
$32\pi(\pi^2-6)/(3\cdot96)=\pi(\pi^2-6)/9$.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-wilson-sectors.py | cmp - 2026-12-13-wilson-sectors.json
~~~
