# Holomorphic curve defects on the threefold

Take a chain between two points on a nonsingular holomorphic
curve in $\mathbb C^3$. Allow $n\ge2$ integrated bulk vertices,
$n-1$ marked antiholomorphic one-forms and arbitrary finite
holomorphic endpoint jets. The chain extends the
[straight two-vertex box](../README.md#schwinger-currents-with-fixed-defect-vertices).
We compute the full two-endpoint form, then every holomorphic
pole on a shrinking circle, using the component along the
common endpoint parameter as in that box.

* The exact separated kernel needs one determinant of size
  $n+2$, simplex factorials and elementary scale moments.
  An exponential integral records possible infrared logarithms
  at a finite heat cutoff.
* Every holomorphic pole vanishes for $n\ge3$. For $n=2$
  a two-derivative operator on the **tangent line at the
  midpoint** gives the complete polar part, including the
  polynomial test and the endpoint jets.
* The separated kernel detects curvature even when all its
  holomorphic poles vanish. On the parabola there is a
  nonzero term with angular dependence $\bar h/h^2$,
  where $h$ is the endpoint separation in the curve parameter.

The [arbitrary graph calculation](all-graphs.md) extends the
pole prescription to all loop orders. It includes the shorter
chain with one bulk vertex and no marks, where curvature alone
can produce a double pole. The [support proof](support.md) tests
integrated nonvanishing by an incidence count.
The [series and parallel recursion](series.md) integrates
that family completely.

For a curve at a fixed point of the real coordinates,
the [mixed calculation](mixed.md) includes real Wick
contractions. In two complex directions and one real
direction, the [sharp general bound](mixed_all.md) is
strictly larger than the series and parallel bound starting
at three loops. A seven-edge replacement yields exact
integrated examples at every odd loop count.
The [complete bipartite example](mixed_cubic.md) gives
an independent three-loop shape and a positive integral
for both sequences of derivative coefficients.

Here a marked form is an external insertion of antiholomorphic
degree one at a bulk vertex. Repeated marks are permitted.
The answer is for this family of defect kernels, with the
specified ordered forms and heat prescription. No gluing
across several graph shapes or contact prescription on the
endpoint diagonal is used.

## Kernel, orientation and periods

Put $X_0=A,\ X_{n+1}=B$ for distinct points in $\mathbb C^3$.
Use the forward differences $Z_e=X_e-X_{e-1}$ for
$1\le e\le n+1$. In coordinate order $0,1,2$ take the
angular propagator
$$
   P(Z)=\frac{\iota_{\bar Z}
         (d\bar Z^0\wedge d\bar Z^1\wedge d\bar Z^2)}
                   {2\pi^2 |Z|^6}.
$$
Here insertion of the vector in the first slot of the
volume form leaves a two-form. Use the ordered product
$$
 \left(\prod_{e=1}^n P(Z_e)\right)P(-Z_{n+1})\,
            \bigwedge_{r=1}^{n-1}\chi_r(d\bar X_{i_r})          \tag{1}
$$
times a holomorphic polynomial $F(X_1,\ldots,X_n)$.
Each $\chi_r$ is a constant covector and $1\le i_r\le n$.
This includes polynomial holomorphic coefficients by taking
linear combinations. The last propagator points from the
defect to the bulk. Pull back all differentials first. Take
the coefficient with all integrated antiholomorphic
differentials first in vertex order, then the remaining
endpoint differential. Use the scalar volume
$\prod_{i=1}^n\prod_{a=0}^2(dX_i^a\wedge d\bar X_i^a)$
in that same order. Thus a single complex Gaussian of
precision one has integral $-2\pi\mathrm i$.

Insert
$$
  |Z|^{-6}=\tfrac12\int_0^\infty t^{-4}\exp(-|Z|^2/t)\,dt .
$$
First do the bulk Gaussian at fixed positive resistances
$t_e$. Retain total resistance $T=\sum_e t_e\le R$ and
take the lower cutoff on the individual resistances to
zero after the Gaussian. Divide the result by the constant
$$
              -\frac{(-2\pi\mathrm i)^{3n}}{(4\pi^2)^{n+1}}    \tag{2}
$$
to define the reduced form. The minus sign uses
$P(-Z)=-P(Z)$. At $n=2$ (2) is one. In that case the
[straight gauge box convention](../chain.py) multiplies
the reduced form by $1/(16\pi^2)$. Section 4 verifies the
normalization at every transverse jet.

### Ordered simplex

Use $u_e=t_e/T$ and $s_i=\sum_{e\le i}u_e$, so that
$0<s_1<\cdots<s_n<1$. Set
$$
 \Delta=B-A,\qquad \delta=\bar B-\bar A,\qquad
            \rho=\delta(\Delta)=|B-A|^2 .
$$
Use the Euclidean pairing in these coordinates. To evaluate
the remaining form take arbitrary barred tangent vectors
$a,b$ at its two endpoints. Write $\nabla_i$ for the column
of holomorphic derivatives at $X_i$. It pairs with
antiholomorphic covectors by the flat metric. Define
$$
       K_e=\delta+T\sum_{i=1}^n
                      (\mathbf1_{e\le i}-s_i)\nabla_i .
$$
The determinant below has $n+1$ edge columns followed by
one extra column. The top block has three rows. The bottom
block has one row for each mark, in the order of (1):
$$
 \mathcal D(T)=
 \det\begin{pmatrix}
    K_1&\cdots& K_{n+1}& b-a\\
    -\mathbf1_{1\le i_r}\chi_r(K_1)&\cdots&
    -\mathbf1_{n+1\le i_r}\chi_r(K_{n+1}) &\chi_r(a)
 \end{pmatrix}.                                                \tag{3}
$$
Take the determinant in commuting polynomial differential
operators. Apply it to $F$ and evaluate at **all** the
positions $X_i=A+s_i\Delta$ after differentiation. For each
power $T^k$ integrate the resulting polynomial in the $s_i$
over the ordered simplex, writing $P_k$ for its value.
For example in the increments the monomial rule is
$$
   \int\prod_e u_e^{j_e}\,ds_1\cdots ds_n
                     =\frac{\prod_e j_e!}{(n+\sum_e j_e)!}.
$$

Then the reduced form evaluated on $(a,b)$ is
$$
 \boxed{\displaystyle
       \sum_{k=1}^{n+1} P_k\,\rho^{k-3}
                    \Gamma(3-k,\rho/R).
 }                                                             \tag{4}
$$
The upper incomplete gamma function here is
$\Gamma(j,x)=\int_x^\infty t^{j-1}e^{-t}dt$.
Only $\Gamma(0,x)$ is needed in addition to elementary
functions, by $\Gamma(1,x)=e^{-x}$ and
$\Gamma(j+1,x)=j\Gamma(j,x)+x^je^{-x}$.
Formula (4) retains the cut at large resistance. Arbitrary
holomorphic derivatives on the endpoint propagators mean
the corresponding derivatives of (4) before restriction to
the curve, treating barred data as independent. Ordinary
Taylor coefficients divide those derivatives by their
multi-index factorials.

## 2. Derivation

For the exterior contraction first orient all differences
forward, accounting for the last reversal in (2). Add an
auxiliary column for each edge. In the three rows of that
edge place $\bar Z_e$ in its auxiliary column, zero in the
others, then the coefficients of $d\bar Z_e$ in internal
vertex order and on $(a,b)$. Append the $n-1$ mark rows,
zero in all auxiliary columns. Its determinant is exactly
the differential numerator of (1) in the forward convention.
Expanding the auxiliary columns inserts $\bar Z_e$ in the
first slot of the volume on that edge. Each such column
crosses two surviving differentiated slots per preceding
edge, with even sign.

Replace the edge rows by their successive prefix sums.
In the first $3n$ rows the internal variables now have an
identity matrix and the endpoint column is $-a$ at each
vertex. The last three rows have zero internal block and
column $b-a$. Move the internal columns to the front with
sign $(-1)^{3n(n+1)}=1$. Eliminate the internal entries
of the mark rows. The result is (3) with $\bar Z_e$ in
place of $K_e$. This derivation does not divide by a
barred determinant.

To integrate, the ordered heat increments are independent
complex Gaussians before fixing their sum $\Delta$.
Completing the square with this one constraint gives
the mean $u_e\Delta$ and centered covariance in each
coordinate between $\bar Z_e$ and $X_i$ equal to
$$
          T u_e (\mathbf1_{e\le i}-s_i).
$$
For example the covariance between the increments is
$T(\delta_{ef}u_e-u_e u_f)$, whose prefix sums give
the formula. The boundary exponent is $-\rho/T$.
The Gaussian integral for the $n$ internal vertices
in each complex coordinate is
$(-2\pi\mathrm i)^n(\prod_e t_e)/T$ after dropping this
exponent. This follows also by Gaussian convolution,
successively combining two resistances by addition.

There are no pure holomorphic or pure barred centered
pairings. Thus in the numerator each $\bar Z_e$ becomes
$u_e K_e$ acting on $F$. To see the simultaneous rule,
take an exponential of independent holomorphic sources
in place of $F$. Each barred mean shifts by the indicated
covariance times its source, and the remaining exponential
is evaluated at the means. Differentiate in the sources.
The distinct edge columns remove exactly $\prod_e u_e$
from the denominator, for **any** mark pattern. After
(2) the remaining measure is
$$
  T^n\left(\prod_e(Tu_e)^{-4}\right)
  \left(T^n\prod_e u_e\right)^3\prod_e u_e
                  =T^{-4}.
$$
The constant coefficient of (3) vanishes since its top
three rows then have rank at most two, and its degree is
at most $n+1$. Integrating $T^{k-4}e^{-\rho/T}$ to $R$
gives (4). At separated endpoints this is justified
coefficientwise on the closed simplex by polynomial
boundedness and exponential decay at zero resistance.
The same proof allows every finite holomorphic endpoint
derivative locally uniformly off the diagonal.


## 3. Every holomorphic pole on a curve

Let $C$ be a holomorphic immersion on a disk and choose
two sufficiently close parameters $w,z$. Set
$$
 h=z-w,\qquad r=(z+w)/2,\qquad
 A=C(w),\qquad B=C(z).
$$
Use the coefficient of $d\bar r$ at fixed $\bar h$.
This means $a=\overline{C'(w)}$ and $b=\overline{C'(z)}$
in (3). A pole coefficient of order $l\ge1$ means the
limit of the integral of this component times
$h^{l-1}dh/(2\pi\mathrm i)$ on the positively oriented
circle $|h|=\varepsilon$ as $\varepsilon$ decreases to
zero at fixed $r$. The kernel itself need not be meromorphic.
Let $\mathcal P$ be any polynomial in the holomorphic endpoint
derivatives. Apply it before imposing the endpoint positions.

**For $n\ge3$ all these pole coefficients vanish.**
For $n=2$ let $\chi$ be the unique mark, on either vertex,
and put $N=\overline{C'(r)}$. In the following expression
$N$ is held fixed, including under differentiation. The
complete set of pole coefficients is that of the meromorphic
function
$$
 \boxed{\displaystyle
 \left.
 \chi(N)\,\mathcal P
 \left[
  \frac{1}{N(B-A)}
  \int_{0<s_1<s_2<1}
       \big(\det(N,\nabla_1,\nabla_2)F\big)
         (A+s_1\Delta,A+s_2\Delta)\,ds_1 ds_2
 \right]\right|_{A=C(w),\,B=C(z)} .
 }                                                             \tag{5}
$$
Here $N(B-A)=\sum_j N^j(B^j-A^j)$, whose zero is simple
since the derivative in $h$ at zero is $|C'(r)|^2>0$.
Thus if $\mathcal P$ has degree $k$ the pole order is
at most $k+1$. Formula (5) keeps the actual holomorphic
chords under jets. The barred tangent determines the
two-derivative operator and denominator. Finite Taylor
expansion in $h$ therefore suffices for all the coefficients.

### Proof

Write $p=\bar h$. Then $\delta=p N+O(p^3)$,
$a=N+O(p)$, $b=N+O(p)$ and $b-a=O(p)$.
In each $P_k$ precisely $n+1-k$ edge columns use $\delta$,
so their product supplies $p^{n+1-k}$. For $k=1$ the
top block needs the last column as well, supplying one
more $p$. For $n=2,k=3$ all edge columns would have to
supply derivatives. If the last column uses a bottom
entry, the three derivative columns in the top block have
zero determinant, being combinations of just $\nabla_1,\nabla_2$.
Thus this coefficient has a further factor of $p$ as well.

After any holomorphic endpoint differentiations the scale
moments for $k=1,2$ are the derivatives of
$\rho^{-2},\rho^{-1}$ respectively, plus regular terms.
Indeed the cutoff subtracts the analytic function obtained
by integrating from $R$ to infinity. In the pole terms each
derivative in $\rho$ introduces another denominator matched
by one factor of $\delta$. Thus the net powers of $p$ are
at least $n-1$ and $n-2$. For $k\ge3$ the scale moment near
$\rho=0$ is an analytic function plus a constant times
$\rho^{k-3}\log\rho$, by the defining recurrence.
Holomorphic derivatives of the analytic part stay regular.
Those of the logarithmic part retain at least
$p^{n+1-k+k-3}=p^{n-2}$ with the determinant coefficient.
In the exceptional case $n=2,k=3$ there is the additional
factor of $p$ just proved. These estimates are termwise
in convergent expansions, since $\rho=ph$ times a real
analytic unit with positive constant term.

Any term with a positive power of $p$ has zero limiting
circle coefficient. In fact $h^i p^j(\log |h|^2)^k$ can
contribute to order $l$ only if $i+l=j$. Its surviving
radial factor is then $\varepsilon^{2j}(\log\varepsilon^2)^k$.
The pole orders are bounded for fixed input, so the argument
also applies to the analytic tails. The sole possible
contribution is $n=2,k=2$. In it use the bottom entry of
the last column, giving $\chi(N)$. A top entry $b-a$
would supply a further factor of $p$. Since
$K_1-K_2=T\nabla_1$ and $K_2-K_3=T\nabla_2$,
$$
 \det(K_1,K_2,K_3)=T^2\det(\delta,\nabla_1,\nabla_2).
$$
After removal of $p$ the leading ratio is precisely (5).
This proof also shows why the pole answer is unchanged
for any positive upper scale, or an upper cutoff varying
over the simplex within fixed positive bounds. Differences
of such prescriptions contribute analytic functions.
For a divergent upper limit one can subtract its explicit
power and logarithmic terms from (4). These terms have no
poles by the same argument.

## 4. Straight specialization at every jet

Take $C(w)=(w,0,0)$, $\chi=d\bar X^0$ in the sense of
the constant covector selecting the tangent coordinate,
and $X=X_1,\ Y=X_2$. In the common tangent component
$b-a=0$, so at $n=2$ only $k=2$ is present. At infinite
upper resistance (5) is then also the separated answer.
For $F=X^0 X^2Y^1$ and no endpoint derivatives the
two-derivative determinant gives $-X^0$. Restoring the
gauge factor yields exactly
$$
 \frac{1}{16\pi^2(w-z)}
      \int_{0<s_1<s_2<1} ((1-s_1)w+s_1 z)\,ds_1ds_2
           =\frac{2w+z}{96\pi^2(w-z)} .
$$
Dropping $X^0$ gives $1/(32\pi^2(w-z))$.

To compare arbitrary normal endpoint jets, put
$u=s_1$, $v=s_2-s_1$, $s=1-s_2$. Differentiating the
means at the two ends gives the two operators
$(1-u)\nabla_1+s\nabla_2$ and $u\nabla_1+(1-s)\nabla_2$.
The denominator has no normal dependence in this component.
Multiplying these operators by $u$ and $s$ respectively
gives exactly the two columns of the
[bridge covariance](../chain.py) divided by total resistance.
Thus repeated applications, with the ordinary Taylor
factorials, give every transverse box coefficient, with
arbitrary holomorphic test powers at both bulk positions.

## 5. The full curvature term at every length

Choose the graph parameterization $C(w)=(w,H(w))$ with
two holomorphic normal components in $H$. At each vertex
except $j$ mark $d\bar X_i^0$ in increasing vertex order.
Suppose first that $F$ depends only on the two normal
coordinates at each vertex. Put $g_i=(\partial_{X_i^1},
\partial_{X_i^2})^t$. Write $\delta_\perp$ for the two normal
entries of $\delta$ and similarly for $b-a$.
For **arbitrary** barred endpoint variations $a,b$, (3)
on these polynomials is
$$
 \boxed{\displaystyle
 (-1)^{n+j}p^{n-1}T\det\Big(g_j,\,
   (b^0-a^0)\delta_\perp-p(b-a)_\perp
      -T\sum_{i=1}^n((1-s_i)a^0+s_i b^0)\,g_i\Big) .
 }                                                             \tag{6}
$$
Consequently the upper scale can be removed entirely,
replacing the terms in $T,T^2$ by $1/\rho^2,1/\rho$.
This works for all endpoint derivatives, since the
operator $g_i$ never differentiates the tangent coordinate.

For (6), transform the first $n+1$ columns to the successive
differences $K_i-K_{i+1}$ and the last $K_{n+1}$.
The first row has zeros, $p$ and $b^0-a^0$. Each bottom
row has a single $-p$ in its marked column and $a^0$ in
the endpoint column. Permute columns to put the last edge,
the unmarked column $j$, and the endpoint column first,
followed by the marks. The permutation sign is $(-1)^j$.
Eliminating the first and last diagonal blocks gives the
factor $p(-p)^{n-1}$. The remaining two columns are
$Tg_j$ and the negative of the displayed second column
divided by $p$. This gives (6) as a polynomial identity.

For example take $H(w)=(\kappa w^2/2,0)$,
$F=X_j^2$ (the second normal coordinate), and common
tangent variation. Then $(b-a)_\perp=(\bar\kappa p,0)$
and the exact reduced answer is
$$
          \frac{(-1)^{n+j}\bar\kappa\,p^{n+1}}{n!\,\rho^2},
 \qquad
 \rho=|h|^2(1+|\kappa r|^2).
$$
Already at $n=2$ the full separated answer has a term as
singular in absolute value as a simple pole, but with zero
holomorphic contour coefficient. For $\kappa\ne0$ this
also tests the last-column terms of (3) independently of
the straight normalization.

Allowing tangent dependence of $F$ can really introduce a
large-resistance logarithm. At $n=2,j=2$ take the same
parabola with $F=(X_1^0)^2 X_2^2$. Expanding the last
row gives
$$
 \mathcal D(T)=a^0\det(K_1,K_2,K_3)
             +K_1^0\det(b-a,K_2,K_3).
$$
The coefficient of $T^3$ on this polynomial is
$-2\bar\kappa p\,s_1(1-s_1)$. Its simplex integral equals
$-\bar\kappa p/6$, multiplying $\Gamma(0,\rho/R)$ in (4).
It vanishes in every limiting holomorphic pole test.
Thus dropping all infrared terms without a prescription
would lose part of the curve dependence.

[Replay](replay.py) · [Output](replay.json)
