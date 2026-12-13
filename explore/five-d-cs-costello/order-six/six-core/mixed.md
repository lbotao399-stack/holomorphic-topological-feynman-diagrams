# The nine contacts with two odd arms

The [two-arm table](two.json) has two strictly half-integral Schwinger
indices per scalar period. The other seven are positive integers.
After separating the original arm factor $\pi^2$, each scalar
period admits the following reduction.

* For the $K_{3,3}$ geometry it equals $\pi$ times an integral on
  a unit cube of dimension at most four.
* For the prism it equals $1/\pi$ times such an integral.

At every rational interior point of the cube the integrand is a finite
rational combination of $1$, logarithms of positive rationals, products
of two such logarithms and real dilogarithms at rational arguments.
The formulas give the **entire** angular integral at that point. For
ten rows the remaining integration reduces to iterated integrals at
fourth roots of unity. For the other rows an auxiliary integral remains. Membership in the two scalar
channels $\mathbb Q\pi^2+\mathbb Q\pi^4$ of the integer-power problem
does not follow from this reduction.

| First graph | Scalar requests | Two auxiliary variables | Four auxiliary variables | Positive terms before angular integration |
|---|---:|---:|---:|---:|
| 59 | 433 | 10 | 423 | 31,219 |
| 286 | 640 | 0 | 640 | 3,289 |
| 383 | 405 | 0 | 405 | 2,141 |

The [implementation](mixed.py) applies at any admissible half-integral
pole $q$. Finite original current insertions shift the indices and $q$
by integers, preserving the parity pattern.

## Mixed stars

Follow the [position representation](../../../circuit-general/three-point-periods/README.md)
in dimension $2q$. In the bipartite case take vertices $6,7,8$ as
terminals and $1,2,3$ as the integrated vertices. Each position power
is $\beta_e=q-\alpha_e$ for Schwinger index $\alpha_e$. In the prism
take the planar dual. The two stars are the triangles $(1,3,8)$ and
$(7,6,2)$ of the original labelling, with aligned slots matched by
the three edges $17,36,82$. The dual position powers equal the
original $\alpha_e$. In either case each odd arm meets its own star.
On each of the two affected stars the three powers have parities
integer, half-integer, half-integer in the bipartite case and the
opposite pattern on the dual prism.

For one integrated vertex let $a_i$ be the distance between the
other two terminals, opposite terminal $i$. For its three position
powers $\beta_i$ put $b=2q-\sum\beta_i$ and
$\nu_i=\sum_j\beta_j-\beta_i-q$. The gamma-normalized integral
including $\prod_i\Gamma(\beta_i)$ is
$$
 J=\int_{s_i>0}
 \prod_i\left(s_i^{\nu_i}e^{-a_i^2s_i}\frac{ds_i}{s_i}\right)
 \left(\sum_i\frac1{s_i}\right)^{-b}.
$$
When $b<0$ put $l=\lceil-b\rceil$ and otherwise put $l=0$.
Extract $(\sum 1/s_i)^l$ and expand by the multinomial theorem.
For each allocation $l_i$ summing to $l$, use the coefficient
$l!/\prod l_i!$ and replace $b,\nu_i$ by
$b'=b+l,\ \mu_i=\nu_i-l_i$. All terms are nonnegative, so convergence
holds individually. At $b'=0$ the result of that term is the product
$\prod_i\Gamma(\mu_i)a_i^{-2\mu_i}$ with the stated coefficient.

At $b'>0$ use a gamma integral with parameter $v^2/4$ and integrate
all three $s_i$. Since $2b'+\sum\mu_i=q+l$ the result, before the
multinomial coefficient, is
$$
 \frac{2^{4-q-l}}{\Gamma(b')}\prod_i a_i^{-\mu_i}
 \int_0^\infty v^{q+l-1}\prod_i K_{\mu_i}(a_iv)\,dv .
$$
Here $K$ is the modified Bessel function. Call the slots of strictly
half-integral order $H$ and those of integral order $E$. There are
either one or three slots in $H$. On such a slot put
$m_i=|\mu_i|-1/2$ and use
$$
 K_{\mu_i}(w)=\sqrt{\frac{\pi}{2w}}e^{-w}
 \sum_{k_i=0}^{m_i}\frac{(m_i+k_i)!}{k_i!(m_i-k_i)!(2w)^{k_i}} .
$$
For $i\in E$ set $m_i=|\mu_i|$ and use the positive representation
$$
 K_{\mu_i}(w)=\int_0^\infty e^{-w\cosh t}\cosh(m_i t)\,dt
 =\int_0^1 e^{-w(1+x_i^2)/(2x_i)}
 \frac{1+x_i^{2m_i}}{2x_i^{m_i+1}}\,dx_i .
$$
Write $j=\sum_{i\in H}k_i$ and $D=q+l-|H|/2-j$, an integer.
The small-$v$ integral gives $D>\sum_{i\in E}m_i$.
For each choice of the $k_i$ the $v$ integral therefore gives the
positive rational integrand with coefficient
$$
 \frac{2^{1-2j}\pi^{|H|/2}\Gamma(D)}{\Gamma(b')}
 \prod_{i\in H}\frac{(m_i+k_i)!}{k_i!(m_i-k_i)!}
 \prod_{i\in H}a_i^{-\mu_i-1/2-k_i}
 \prod_{i\in E}a_i^{-\mu_i}.
$$
The accompanying factor under the cube integral is
$$
 \frac{\prod_{i\in E}x_i^{D-1-m_i}(1+x_i^{2m_i})}
 {\left(2\prod_{i\in E}x_i\sum_{i\in H}a_i+
   \sum_{i\in E}a_i(1+x_i^2)\prod_{j\in E,\ j\ne i}x_j\right)^D}.
$$
For $E$ empty this is $(2\sum_i a_i)^{-D}$. Thus a mixed star costs
at most two cube coordinates. The third, ordinary bipartite star
costs none. The bipartite stars contribute $\sqrt\pi,\sqrt\pi,\pi$
respectively, up to rational factors. Both prism stars and the three
direct edge gamma factors contribute only rational prefactors.

## Last triangle

Set $p=q-3/2$ and $a_i=t_j+t_k$ for the two indices different from $i$,
using three positive projective coordinates $t$. Restore the direct
edge factors on the prism. On the side opposite slot $i$ the direct
edge is the matching edge in that slot, contributing
$\Gamma(\beta_i)a_i^{-2\beta_i}$ with its own power $\beta_i$.
The remaining projective measure multiplying the star product is
$$
 \frac{2^{2p+2}}{\sqrt\pi\,\Gamma(q)\Gamma(q-1/2)}
 (a_0a_1a_2)\left((t_0+t_1+t_2)t_0t_1t_2\right)^p\,\Omega_t.
$$
Indeed the side transformation has determinant two and Heron's
identity gives the squared altitude $4(\sum t_i)\prod t_i$ when
$a_2=1$. The projective density is homogeneous of degree $-3$ and
the prefactor above contributes the remaining $1/\pi$.
All angular denominators are now linear forms with nonnegative
coefficients. Positivity and the original strict inequalities
justify the changes of order. For each fixed interior auxiliary
point, the new Bessel denominators are strictly positive on the
closed section $\sum t_i=1$. The side exponent $e_i$ after including
the measure obeys $e_i+2p+2>0$ at the only corner where $a_i=0$.
This follows from convergence on an interior patch of auxiliary
coordinates and is checked on every term.

## Exact integration of both angular variables

Take the larger of $t_1,t_2$ as gauge one, and call the other $y$.
Write $x=t_0$ in that gauge. This gives two regions with
$0<x<\infty,\ 0<y<1$. The following prescription is over the field
of rational functions of the auxiliary coordinates, or over the
rationals at a fixed rational point. Equal linear factors are combined
first. The partial fractions in $x$ have the form
$$
 \sum_{i,k}\frac{A_{ik}(y)}{(x+L_i(y))^k}.
$$
Here $L_i$ are affine and positive on $0<y<1$. There is no polynomial
part and $\sum_i A_{i1}=0$ by convergence at infinity. The Taylor
coefficients at $x=-L_i(y)$ introduce only powers of affine differences
$L_j-L_i$ in the denominators. Integrating from zero to infinity gives
$$
 \sum_{i,k>1}\frac{A_{ik}(y)}{(k-1)L_i(y)^{k-1}}
       -\sum_i A_{i1}(y)\log L_i(y).
$$
For each rational multiplier of a logarithm write it as a rational
derivative plus simple poles by partial fractions in $y$. The
derivative integrates by parts with only rational integrands left.
For a simple pole at $d$ multiplying $\log L(y)$, a nonconstant
$L$ and $L(d)\ne0$, the primitive is
$$
 \log L(y)\log|1-L(y)/L(d)|+
 \operatorname{Li}_2^{\mathbb R}(L(y)/L(d)).
$$
The real dilogarithm is defined by integrating
$-\log|1-z|/z$ from zero. If $L(d)=0$ use $\log^2 L(y)/2$ instead.
A constant $L$ needs only $\log L\log|y-d|$.

Interior coincidences are removable in the sum. On a compact
subinterval of $0<y<1$ the original $x$ integral is smooth, since
each denominator involving $x$ is uniformly comparable to its value
at the midpoint. The primitives above have expansions in integral
powers and real $\log|y-d|$, with identical constant terms on both
sides. Hence they introduce no jump. At either endpoint retain the
constant coefficient in the common expansion of the entire primitive.
For instance a pole of order $k$ multiplying $\log L$ takes the
degree-$k$ Taylor coefficient of that logarithm if $L$ is nonzero
there. This is exactly the ordinary endpoint difference because the
unexpanded integral converges. The cube integration must keep the
resulting angular expression together. No assertion of separate
integrability of the logarithmic summands is required.

## The ten two-variable cases

For these ten requests the scalar divided by $\pi$ is a real part
of a $\mathbb Q(i)$-linear combination of iterated integrals of
length at most four on $[0,1]$, with forms $dy/(y-r)$ for
$r\in\{0,1,-1,i,-i\}$. Use the constant terms at logarithmic endpoints.
Here is a reduction to this finite space. The replay checks its
singular polynomials. It does not tabulate the iterated integral
coefficients.

Use the same two angular primitives with the unsplit gauge $t_2=1$
and both remaining coordinates positive and unbounded. At infinity
use the real dilogarithm inversion
$\operatorname{Li}_2^{\mathbb R}(z)+\operatorname{Li}_2^{\mathbb R}(1/z)
=-\log^2|z|/2+\pi^2/3$ for $z>0$, and replace $\pi^2/3$ by
$-\pi^2/6$ for $z<0$. This avoids introducing an artificial cut at
$t_1=t_2$. Permute the sides so the single active mixed star has its
half-integral Bessel slot first. In the two auxiliary coordinates $x,y$
its denominator has coefficient row
$$
 ((x+y)(1+xy),\ x(1+y)^2,\ y(1+x)^2)
$$
on $t_0,t_1,t_2$. All fixed angular forms are among the seven nonzero
zero-one rows of length three.

All nonconstant factors of the resulting rational denominators,
logarithm arguments, and dilogarithm arguments and their complements
come from the three-row determinants. Indeed at a pole of a given
first-variable form, the remaining forms restrict to affine functions
on that line. Their coefficients are two-row minors divided by the
pivot. The factors from evaluating at zero are included by taking the
coordinate forms. Keep each first pole's contribution separate during
the second integration. The difference of two second poles comes
from the determinant of the first row and the two restricted rows,
divided by the two leading minors and multiplied by the pivot.
The logarithm of the first pole uses the restriction of $t_0$ itself,
so the same argument applies to the second primitive's two
dilogarithmic factors. Leading coefficients account for the endpoint
at infinity. Smaller minors occur by adjoining coordinate rows.

The [checked list](mixed.json) of irreducible factors, including the
cube endpoints, is
$$
 x,\ y,\ 1\pm x,\ 1\pm y,\ 1+x^2,\ 1+y^2,\
 x\pm y,\ 1\pm xy .
$$
Scalar factors in the minors have absolute value $1,2,4$. Over
$\mathbb Q(i)$ the poles in $x$ therefore lie among
$0,\pm1,\pm i,\pm y,\pm1/y$. Their pairwise differences have zeros
and poles in $y$ only at $0,\pm1,\pm i,\infty$.

For completeness, an iterated integral here is a repeated primitive
of the indicated simple-pole forms, starting with the constant one.
Logarithms give length one. The defining derivative of the real
dilogarithm gives length at most two because its argument and its
complement factor on the list. Products are sums over orderings of
the integration variables. In a rational multiple of such an
integral, partial fractions and integration by parts remove polynomial
and higher poles, differentiating the shorter nested integrals.
A simple pole increases length by one. Thus integration in $x$
increases length to at most three.

The additive constants of the dilogarithms require a boundary
check too. Take the one-sided value at $x=0$ or $x=y$ for the
chamber in question, then at $y=0$. On the diagonal the surviving
factors and the leading coefficients of vanishing factors belong
to the multiplicative group generated by $-1,2,y,1\pm y,1+y^2$.
The same is true at $x=0$. Thus the derivative in $y$ of any
nonconstant limiting dilogarithm uses only the indicated letters.
When both the argument and its complement have finite nonzero
limits at the final endpoint they are signed powers of two summing
to one. Clearing denominators and removing a common power of two
shows the only arguments are $-1,1/2,2$. Their real dilogarithms
are respectively $-\pi^2/12$, $\pi^2/12-(\log 2)^2/2$ and
$\pi^2/4$, by the inversion above and the reflection identity
obtained by differentiating
$\operatorname{Li}_2(t)+\operatorname{Li}_2(1-t)+\log t\log(1-t)$
on $0<t<1$ and evaluating at zero. Arguments tending to zero
or one give $0$ or $\pi^2/6$. At infinity the same inversion
reduces the constant term to these constants and logarithms.

To see that the same procedure works in $y$, split the $x$ interval
at $y$ and use common logarithmic constant terms. Differentiating
a moving form in $y$ gives a total derivative in its integration
variable. Integrate it by parts against the two neighboring forms.
Partial fractions leave deleted-entry integrals multiplied by
logarithmic differentials of pairwise differences, including the
endpoints. This is also valid for coincident entries by first
separating them by constant multiples of a common infinitesimal
and taking the constant term. The checked difference list thus
supplies the five finite $y$ poles.

The integration constants at $y=0$ use the same five fixed poles.
For the moving integrals split the path at $\sqrt y$.
On the outer part the poles $\pm y$ coalesce at zero and
$\pm1/y$ drop out. On the inner part rescale $x=yX$. The finite
poles there are $0,\pm1$. The interval above $X=1$ can be inverted
by $X\mapsto1/X$. In both limits replacing the remote forms by
zero or the coalescing forms by the zero-pole form costs
$O(\sqrt y)$ in integrated absolute difference, times at most
a fixed power of $|\log y|$ from the remaining forms. At fixed
singular endpoints this estimate follows after extracting pure
endpoint logarithms by the ordered-product identity. Thus the
logarithmic constant terms are products of fixed-pole integrals.
The other elementary constants $\log 2$, $i\pi$ and $\pi^2$ belong
to the same algebra, using the poles $-1,\pm i$ and products.
One last integration in $y$ reaches length at most four.

For two active mixed stars, the second moving row introduces
quadratic factors in $x$ by the same determinant calculation.
One further integration can still be expressed by length-three
iterated integrals with algebraic poles at fixed remaining variables.
The fourth-root closure argument above applies to the single active
row. Extending it to two rows would require additional reductions.

## Replay

Run from this directory with Python, SymPy and python-flint.

~~~sh
python -B mixed.py
~~~

The [checks](mixed.json) compare every distinct sorted set of side
powers at unit auxiliary arguments with the independent
[triangle moments](../../../circuit-general/cores/odd_three_point.py).
At this specialization every Bessel denominator is a multiple of the
perimeter. Sixteen further derivative identities test the primitives
on distinct and coinciding auxiliary arguments. The star calculation
includes 712 comparisons with the ordinary integer and half-integer
star formulas, covering negative $b$ as well.

For a row in the table, pass its base graph number, ordered edge list
and doubled Schwinger indices to the function scalar. The default last
argument is the full dimension $2q=13$. The last entry of each output
key lists the mixed denominators. Supply two auxiliary coordinates per
such denominator to angular_density along with the same three inputs.
Its dictionary keys denote a rational term for the empty tuple, a
product of real logarithms for a tuple of positive rational strings,
and a real dilogarithm for a pair beginning with the string Li2. The
scalar prefactor in the opening paragraph is still to be applied.
