# Three-link convolutions before the last plane integral

## Domain and normalization

Let the Euclidean dimension be $2q$ with integer $q\ge2$, and put
$\lambda=q-1$. The scalar period with Schwinger powers $\alpha_j$ has
position powers $\beta_j=q-\alpha_j$. In the
[position-space normalization](../graphical/REPORT.md) every internal
integration uses $d^{2q}x/\pi^q$ and the overall scalar factor is
$\prod_j\Gamma(\beta_j)/\Gamma(q)$. This factor includes an edge between
the fixed unit-separated hubs even though its position factor is one.

For a unit vector $p$, the three-link integral evaluated by
[spectral.py](spectral.py) is
$$
 J_q(a,b,c,d,e)=
 \int\frac{d^{2q}u\,d^{2q}v}{\pi^{2q}}\,
 \frac{1}{|p-u|^{2a}|u-v|^{2b}|v-z|^{2c}|u|^{2d}|v|^{2e}} .
$$
Thus the arguments of `spec` are the three path powers followed by
the two powers at the common center 0. This differs from the
interleaved order in the [independent Poisson proof](identities.md).
All five powers lie between $1$ and $q-1$. The additional strict bounds are
$$
 a+b+d>q,\qquad b+c+e>q,\qquad b+d+e<2q,\qquad
 a+b+c+d+e>2q .
$$

Write $X=z\cdot p+i|z-(z\cdot p)p|$, $Y=\bar X$, $W=X-Y$,
$A=XY$, $B=(1-X)(1-Y)$ and $L=\log A$. We derive the formulas first
for $0<A<1$ and $W\ne0$. Positive squared separations give real
analyticity away from the external collisions. Indeed the positive
Schwinger representation after integrating $u,v$ depends on the
three squared separations by a positive linear form in its exponential.
A small complex neighborhood is dominated by uniformly decreasing
all three separations by the same positive factor, which preserves
finiteness by scaling. Thus equality extends on the upper half-plane.
The lower half-plane follows by reflection.

## Radial and angular transforms

Let $C_\ell^\lambda$ denote the Gegenbauer polynomial and use
$Y_\ell(n)=C_\ell^\lambda(n\cdot p)/C_\ell^\lambda(1)$ on the unit
sphere with probability measure $d\sigma$. Its solid harmonic is
$H_\ell(x)=|x|^\ell Y_\ell(x/|x|)$. In the variable $t=|x|^2$ the
normalized measure is $t^{q-1}\,dt\,d\sigma/\Gamma(q)$.
The convolution with $|x-y|^{-2b}$ uses the identity
$$
 \int \frac{d^{2q}y}{\pi^q}
 \frac{H_\ell(y)}{|y|^{2v}|x-y|^{2b}}
 =
 \frac{\Gamma(q-b)}{\Gamma(b)}
 \frac{\Gamma(q+\ell-v)\Gamma(v+b-q)}
      {\Gamma(v)\Gamma(2q+\ell-v-b)}
 \frac{H_\ell(x)}{|x|^{2(v+b-q)}}.
$$
To see it, introduce Schwinger parameters $R(1-s),Rs$.
The shifted Gaussian average of a harmonic polynomial is its value
at the mean $sx$, giving $s^\ell H_\ell(x)$. The $R$ integral gives
$\Gamma(v+b-q)[s(1-s)|x|^2]^{q-v-b}$. The remaining beta integral
gives the formula above.

Take the Mellin transform of the angular coefficient of the output,
$$
 \int_0^\infty t^{s-1}\int Y_\ell(n) f(\sqrt t\,n)\,d\sigma(n)\,dt .
$$
The transform of a point mass at $p$ normalized for $d^{2q}x/\pi^q$
is $\Gamma(q)$. For a convolution of power $b$, set
$v=q-s+\ell/2$ in the harmonic identity. The result is the input
transform at $s+q-b$, multiplied by
$$
 \frac{\Gamma(q-b)}{\Gamma(b)}
 \frac{1}{(s+\ell/2)_{q-b}\,(b-s+\ell/2)_{q-b}} .
$$
Here $(x)_n=x(x+1)\cdots(x+n-1)$. Multiplication by
$|x|^{-2d}$ subtracts $d$ from the Mellin argument.

Set
$$
 h_1=q-a,\quad h_2=h_1-d+q-b,\quad h_3=h_2-e+q-c,
$$
and let $\mathcal H$ be the multiset union of the inclusive integer
intervals
$$
 [1,h_1],\qquad[h_1-d+1,h_2],\qquad[h_2-e+1,h_3].
$$
For the final transform at $s=\sigma-h_3$ take
$\max\mathcal H<\Re\sigma<\lambda+\min\mathcal H$.
This interval is nonempty exactly under the strict bounds above,
as follows by comparing the three upper and three lower endpoints.
At each convolution the outgoing Mellin argument then has real part
strictly between zero and its edge power. The $\ell=0$ calculation
bounds all interchanges absolutely since $|Y_\ell|\le1$.

Write $N=\ell+\lambda$ and $\xi=\sigma+\ell/2$. Removing the three
gamma ratios, the transform divided by $\Gamma(q)$ is
$$
 \prod_{h\in\mathcal H}\frac{1}{(\xi-h)(N+h-\xi)} .
$$
Mellin inversion contributes $A^{h_3+\ell/2-\xi}$.
For $A<1$ close to the left. There are only finitely many poles
and the rational transform decays at least as $|\xi|^{-6}$.
The angular reconstruction factor is
$N C_\ell^\lambda((X+Y)/(2\sqrt A))/\lambda$ by the spherical
addition theorem. Hence the remaining normalization is
$\Gamma(\lambda)N$. After taking residues the angular coefficients are
bounded by a polynomial in $\ell$ times $A^{\ell/2}$ on compact subsets
of $0<A<1$. The resulting series converges absolutely and reproduces
every angular coefficient.

## Residues and polylogarithms

Compute the partial fractions
$$
 \prod_{h\in\mathcal H}(\xi-h)^{-1}=
 \sum_{p,i}c_{pi}(\xi-p)^{-i}.
$$
Every order is at most three. In the second factor use the same
coefficients with powers $(N+r-\xi)^{-j}$ and sign
$(-1)^{|\mathcal H|+j}$. The residue of a pair at $p$ has terms
$$
 c_{pi}c_{rj}(-1)^{|\mathcal H|+j}\,
 A^{h_3-p}\frac{(-L)^d}{d!}
 \binom{i+j-2-d}{j-1}\frac{1}{(N-m)^n},
\quad
 \begin{cases}
 0\le d<i,\\
 m=p-r,\\
 n=i+j-1-d .
 \end{cases}
$$
The radial factor $A^{\ell/2}$ is included in the angular sum below.
Translating every element of $\mathcal H$ and $h_3$ by the same integer
leaves the result unchanged. This is used by [paired.py](paired.py).

At fixed $A$, the operator $-\partial_B$ equals
$(X\partial_X-Y\partial_Y)/W$. The Gegenbauer differentiation formula
gives
$$
 \Gamma(\lambda) A^{\ell/2}
 C_\ell^\lambda\!\left(\frac{X+Y}{2\sqrt A}\right)
 =(-\partial_B)^{\lambda-1}\frac{X^N-Y^N}{W}.
$$
Consequently the angular sum with $N/(N-m)^n$ is
$$
 (-\partial_B)^{\lambda-1}\!
 \frac{X^m[\operatorname{Li}_{n-1}(X)+m\operatorname{Li}_n(X)]
       -Y^m[\operatorname{Li}_{n-1}(Y)+m\operatorname{Li}_n(Y)]}{W}.
$$
Indeed $N\ge\lambda$ and $|m|<\lambda$. Extending $N-m$ down to 1
only introduces terms with $|N|<\lambda$. For positive $N$ in this
range $(X^N-Y^N)/W$ is a polynomial of degree $N-1$ in $B$ at fixed
$A$, for zero it vanishes, and for negative $N$ use the positive
formula multiplied by $-A^N$. Every such term is killed by the displayed
derivative.

The implementation evaluates this derivative by partial fractions of
the generating function $(1-Xt)^{-\lambda}(1-Yt)^{-\lambda}$.
For $k=0,\ldots,\lambda-1$ the $X$ half of its coefficient of
$t^\ell$ is
$$
 (-1)^k\binom{\lambda+k-1}{k}
 \frac{Y^k X^N}{W^{\lambda+k}}
 \binom{N-k-1}{\lambda-k-1}.
$$
The $Y$ half interchanges $X,Y$. Expand
$\Gamma(\lambda)N\binom{N-k-1}{\lambda-k-1}$ at $N=m$.
Positive remaining polylogarithm orders give $\operatorname{Li}_s(X)$.
For the others use $\operatorname{Li}_0(X)=X/(1-X)$ and successive
applications of $X\partial_X$. Thus the common denominator divides
$A^{q-2}B^{q-1}W^{2q-3}$. The factor $B^{q-1}$ is needed only for
the rational and pure logarithmic terms coming from nonpositive orders.

## Single-valued conversion and the weight bound for every integer q

Put
$$
 S_n=\operatorname{Li}_n(X)+
 \sum_{k=1}^n(-1)^{k-1}
 \frac{L^{n-k}}{(n-k)!}\operatorname{Li}_k(Y)
 =-P_{1\,0^{n-1}} .
$$
The last equality follows by expanding a single-valued word with
one letter 1. In particular $S_1=-\log B$.
Here is a direct proof that the two analytic halves combine this way.
Pair the ordered residue $(p,i),(r,j)$ with the reversed one.
The prefactor of the holomorphic polylogarithm agrees with its
reversed antiholomorphic partner because
$A^{h_3-p}X^m=A^{h_3-r}Y^{-m}$.
Put $M=i+j-1$. For the term containing $m\operatorname{Li}_{M-d}$,
the substitution $\operatorname{Li}_n(X)\mapsto S_n$ yields the
antiholomorphic binomial sum
$$
 \sum_d(-1)^d\binom{M-k}{d}\binom{M-1-d}{j-1}
 =\binom{k-1}{i-1}.
$$
Extract the coefficient of $t^{j-1}$ in
$t^{M-k}(1+t)^{k-1}$ to see this identity. The resulting sign is
$(-1)^{k-1}$, exactly that of the reversed term including the change
of $m$ to $-m$. For $\operatorname{Li}_{M-1-d}$ replace $M-k$ by
$M-1-k$ in the first binomial. The answer becomes $\binom{k}{i-1}$,
with the same sign from the reversed term. These identities apply for
$k\ge1$. Order zero is rational and kept separately.

Differentiation preserves this single-valued span since
$\partial_XS_n=S_{n-1}/X$ for $n>1$ and
$\partial_YS_n=L^{n-1}/[(n-1)!(1-Y)]$.
The implementation additionally checks every antiholomorphic coefficient
after the angular sum.

Count each logarithm with weight one and $S_j$ with weight $j$.
A residue has weight at most $i+j-1\le5$. Weight five requires $i=j=3$
and the $m\operatorname{Li}_{n}$ term. Its two ordered contributions
have identical logarithmic and binomial factors. The $X$ polylogarithm
then has the combined coefficient
$$
 m A^{h_3-p}\frac{X^m-Y^m}{W},
$$
up to factors independent of $B$ at fixed $A$. Since $|m|<\lambda$,
$(-\partial_B)^{\lambda-1}$ kills this coefficient just as it killed
the omitted finite tail. Any derivative landing on a polylogarithm
has already lowered the weight. This proves a maximum of **four** for
the path at every integer $q\ge2$, independently of the finite
[Poisson checks](identities.md).

## Last vertex, orientations and scalar normalization

For $V=\log B$ the plane factors are
$$
 F=2S_2+LV,\qquad G=2S_3-LS_2,\qquad
 K=6S_4-3LS_3+\tfrac12L^2 S_2 .
$$
Under $X\leftrightarrow Y$ the signs are $-,+,-$ respectively.
Their derivatives are
$$
 \partial_XF=\frac{L}{X-1}-\frac{V}{X},\qquad
 \partial_XG=\frac{F+LV}{2X},\qquad
 \partial_XK=\frac{3G/2-LF/4-L^2V/4}{X}.
$$
The same symbols have [shuffle expressions](boundary_words.md).
For each path edge of position power $b$, the harmonic convolution
supplies $\Gamma(q-b)/\Gamma(b)$. Its gamma factor in the scalar
dictionary is therefore replaced by $\Gamma(q-b)$. Every radial,
triangle and direct edge retains $\Gamma(b)$.
The normalized plane measure is $d^2X/\pi$ times
$(-1)^{q-1}\Gamma(q)W^{2q-2}/\Gamma(2q-1)$. This cancels the
$\Gamma(q)$ divisor in the dictionary. The original archive denominator
is retained once.

The edge matches in [multiply.py](multiply.py) and [paired.py](paired.py)
are bijections on the entire ordered edge list. No multiplicity for
the choice of orientation is inserted.

* A zigzag has a path from 1 to $z$ centered at 0, a triangle on
  $0,1,z$, a direct unit edge and a direct power of $B$. Its integrand
  has weight at most six since the [triangle](../three-stars/triangles.md)
  has weight at most two.
* The seven-vertex graph `V7_3` has a path centered at 0 and two
  independent triangles. Its weight is at most eight.
* In `V7_2` the two paths both go from 1 to $z$ centered at 0. The
  direct edge has squared length $B$. The two path factors commute.
* In `V7_0` the first path goes from 1 to $z$ centered at 0 and the
  second goes from 0 to $z$ centered at 1. The direct edge has squared
  length $A$. Reflect only the second path by
  $(X,Y)\mapsto(1-X,1-Y)$. This swaps $A,B$ and $L,V$, reverses $F$
  and sends $G,K$ to $g=G(1-X)$ and $k=K(1-X)$. It also changes the
  sign of that path's denominator $W^{2q-3}$. The minus sign in
  `paired.numerator` accounts for it. In particular
  $\partial_Xg=(-F+LV)/(2(X-1))$ and
  $\partial_Xk=(3g/2+VF/4-V^2L/4)/(X-1)$.
  The real area measure is unchanged.

In both paired cases the weight is at most eight. The common diagonal
denominator power after multiplying by the plane measure is $2q-4$.
The actual powers may be smaller after collecting terms.
Both `from_record` functions return rows $[i,j,k,l,r,n,p,s,h,c]$.
Their sum is integrated against $d^2X/\pi$ with entries
$$
 c X^i(X-1)^jY^k(Y-1)^lW^{-r}F^n L^p V^s h .
$$
Here $h$ denotes the product encoded by the string of ladder letters,
with the empty string representing one. These are terms of a single
integrable expression. The separate rows can have poles.
The weight bounds here concern the integrand. Passing to the
[plane integral](integrate_z5.py) requires the endpoint and diagonal
analysis as well.


## From the spectral bound to the zigzag channels

For the zigzag the [diagonal argument](diagonal.md) removes all simple
diagonal poles after the higher poles have been reduced. The factor
count is at most two. Taking a rational primitive either lowers the
power of a pole or differentiates a transcendental factor, decreasing
its weight. Thus the [Stokes boundaries](boundary_words.md) need
words of weight at most six. The [ordinary final primitives](ordinary_words.py)
append at most one letter and need weight at most seven. These bounds
do not depend on the starting rational powers or on $q$.

The single-valued endpoint algebra through weight seven has rational
span
$$
 1,\qquad \zeta(3),\qquad \zeta(5),\qquad
 \zeta(3)^2,\qquad \zeta(7).
$$
The endpoint computation uses the [word and zeta rules](../graphical/REPORT.md)
at this fixed weight bound, with the [complete endpoint check](dual.md)
for all 255 words through length seven. In particular this is an upper bound for
every strictly convergent integer zigzag period in the stated domain,
without assuming independence of any of the real numbers. The
[finite controls](z5_controls.json) concern complete scalar evaluations
at the tabulated levels. They are separate from the argument at arbitrary
$q$.
