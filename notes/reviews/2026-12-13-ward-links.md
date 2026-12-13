# Independent check of the ordered Ward links

[Ordered calculation](../../explore/line-defects/4d-cs-crossing/chambers/links.md) ·
[Verification](2026-12-13-ward-links.py) · [Exact checks](2026-12-13-ward-links.json)

I recover the two-slot zero, the full order-four inventory, and the
bare fourth-order difference. The three simplex moments obtained by
varying which power sits on the middle point have an additional
ordering and rank property proved below. This calculation leaves
the individual bare fourth-order values and the numerical fourth jet
coefficient open.

## Sign and projective normalization

The two test flags must come after the paired flags. With $e$ edges,
$v$ bulk vertices and $l$ Wilson slots, the edge signs, bulk orientation
and initial-end derivatives give $(-1)^{e+v+J_+}$ in addition to the
flag sign. When fixing the span after the first parameter, its
differential passes $l-2$ intermediate positions. Including both
differentials as the first two determinant rows already performs this
move.

There are $D=2v+l-1$ horizontal variables after removing translation.
The density after spectral and heat-scale integration has horizontal
degree $v-2e=1-D$. The largest-gap chart therefore initially carries
one reciprocal span. For span $R$ and selected gap $g$, wedging with
$g\,dR-R\,dg$ kills the original form, since the weighted radial
kernel vector annihilates this one-form and its product would be top
degree. At $g=1$ this cancels the reciprocal span. The dyadic proof
must still cover the one power lost in shifting the depths. In the
notation of the ordered calculation, let $d_0=\min b'_j$. On the
interval of strong thresholds of length $2d_0$ a missing horizontal
rank contributes half a unit of slack by the assigned gap inequality.
If no horizontal rank is missing the prefix is connected on every
vertex and has full spectral rank too. Since it is proper its margin
is at least $3/2$. Either alternative recovers $d_0$ beyond the usual
half-unit margin. This gives the claimed joint bound. The Cramer
numerator estimate holds coefficientwise, because adding the edge
to a contributing two-component forest is injective at fixed edge.
It absorbs every extra heat factor from a line derivative.

## Graph and Gaussian checks

I fixed the two ordered test vertices to labels 0 and 1, then gave
the other Wilson vertices canonical names in line order. I enumerated
all labelled internal graphs by completing each successive vertex's
prescribed degree, grouping only by permutations of the unnamed
vertices. The connected and induced bulk checks gave these counts
before the remaining one-line and color tests.

| Undeformed order | Two slots | Three slots | Four slots | Five slots |
|---:|---:|---:|---:|---:|
| 1 | 2 | 0 | 0 | 0 |
| 2 | 3 | 6 | 0 | 0 |
| 3 | 12 | 30 | 24 | 0 |
| 4 | 81 | 192 | 288 | 120 |

Three of the 81 have stabilizer two. Every other entry has trivial
stabilizer.

For two slots let $D$ now denote the incidence with both prescribed
positions removed, $T$ the heat diagonal and $c$ the vector of
edge offsets from the prescribed abscissae 0 and 1. The full edge
covariance on each axis and the mean on the first axis are
$$
 K=\tfrac12D(D^{\mathsf T}TD)^{-1}D^{\mathsf T},\qquad
 h=c-2KTc .
$$
Then $h^{\mathsf T}TD=0$ and
$(K-\tfrac12 T^{-1})TD=0$. For a barred numerator set $A$, restrict
the determinant to the kernel of $D_A$. The two identities still hold
on the remaining rows after that restriction. Each row contributes
one Gaussian factor, so subtracting a diagonal does not affect any
Wick pairing. The remaining horizontal determinant has a common left
null vector of heat parameters, including the nonzero affine mean.
This holds at every heat point and all test and derivative degrees.

The check also evaluates the unmodified Gaussian moments directly.
It expands the horizontal determinant by its two blocks. For every
complement $M$ of $A$ with $\det D_M\ne0$, it sums the contributions
of complementary minors on $A\cup X$ and $A\cup Y$, where $X,Y$
partition $M$ equally. Offsets are retained on the first axis.
At heat parameters $3,5,7,\ldots$ every signed sum vanishes. At
order four this checks 17,458 choices of $M$ and 261,408 nonzero
minor products.

## Outer convolution

Use the central spectral variable $z$ and the outer line value
$z_b$. For heat parameters $\alpha,\beta$ on the outer attachment
and adjacent bulk edge put $s=\alpha+\beta$ and $u=\beta/s$. The
mean of the outer point is the affine interpolation with parameter
$u$. In the exterior numerator the mean vector parallel to the
edge displacement drops out. Contracting the centered barred
coordinate against a holomorphic polynomial $f$ gives
$2 f'(z_b+u(z-z_b))/s$, including the factor two of the barred
numerator. The heat factor $s^3u(1-u)$, four-dimensional Gaussian
$\pi^2/s^2$ and this covariance leave $u(1-u)\,ds\,du$ apart from
the common normalization. The radial integral cancels $u(1-u)$.
Thus the scalar replacing the unit first-jet test is exactly
$$
 \int_0^1 f'(z_b+u(z-z_b))\,du=\frac{f(z)-f(z_b)}{z-z_b}.
$$
For $f(z)=z^p$, differentiating $i$ times at $z_b=0$ including the
remaining denominator gives
$$
 i!\sum_{k=0}^{\min(i,p-1)}
 \frac{z^{p-1-k}\bar z^{i-k}}{H_b^{1+i-k}},
 \qquad H_b=(x-b)^2+y^2+|z|^2 .
$$
On the opposite end use indices $r,q,l$ in place of $i,p,k$.
The central derivative $j$ contributes
$(j+1)!\bar z^j/H_d^{j+2}$. Consequently for $p+q=i+j+r+2$
the remaining numerator is $y^2|z|^{2n}$ with
$n=i+j+r-k-l$. Its translated Gaussian integral is
$\pi^2 n!/(2s^{n+3})$. The three denominator powers add to $n+4$,
so radial integration leaves the reciprocal variance. With the
[one-word orientation](../../explore/line-defects/4d-cs-crossing/fourth/variation/signs.md#the-ordered-two-input-chain)
the weight of each simplex moment is
$$
 \frac{i!r!n!}{16\pi^2(i-k)!(r-l)!},
$$
with powers $i-k,j+1,r-l$ permuted in Wilson order.

## Independent Fourier moments and strict ordering

For nonnegative integer powers write
$$
 J(a,b,c)=\int_0^1 dp\int_{\alpha+\beta+\gamma=1}
 \frac{\alpha^a\beta^b\gamma^c\,d\alpha\,d\beta}
 {\alpha\beta p^2+\alpha\gamma+\beta\gamma(1-p)^2}
$$
over the positive simplex. Set $\beta=u^2$,
$\alpha=(1-u^2)\sin^2\phi$, $\gamma=(1-u^2)\cos^2\phi$.
Integration in $p$ gives the integral on $0<u<1,0<\phi<\pi/2$ of
$$
 4u^{2b}(1-u^2)^{a+c}\arctan(u\tan\phi)
 \left(\sin^{2a}\phi\cos^{2c}\phi+
       \sin^{2c}\phi\cos^{2a}\phi\right).
$$
Expand the parenthesis in cosines of $2k\phi$. Reflection removes
odd $k$. For $k>0$ integration by parts in $\phi$ gives the
corresponding angular integral
$$
 -\frac{u}{2k}\int_0^1
 \frac{U_{k-1}(1-2t)}{1-(1-u^2)t}\,dt,
 \qquad U_{k-1}(\cos s)=\frac{\sin(ks)}{\sin s}.
$$
For each monomial $t^l$ use $w=1-u^2$. The integral in $t$ is
$w^{-l-1}(-\log(1-w)-\sum_{j=1}^l w^j/j)$.
Since $l+1\le k\le a+c$, the remaining integral involves only
polynomial and polynomial times logarithm moments and is rational.

For the constant mode let $I(u)$ be the integral of
$\arctan(u\tan\phi)$ in $\phi$ over the same interval.
Differentiation gives $I'(u)=-\log u/(1-u^2)$ and $I(1)=\pi^2/8$.
Integration by parts yields
$$
 \int_0^1 u^{2j}I(u)\,du=
 \frac{\pi^2/12+\tfrac14\sum_{m=1}^j m^{-2}}{2j+1}.
$$
Taking the constant Fourier coefficient and the beta integral in
$u$ therefore gives
$$
 [\pi^2]J(a,b,c)=
 \frac{\Gamma(a+1/2)\Gamma(b+1/2)\Gamma(c+1/2)}
      {3\pi\Gamma(a+b+c+3/2)} .
$$
The coefficient is symmetric. Also, extending $p$ to the real line
gives $\pi/\sqrt{\alpha\beta\gamma}$ after integrating the quadratic.
On $p<0$ change to $-p/(1-p)$ and on $p>1$ to $1/p$.
The Jacobians cancel the squared spans. Thus
$$
 J(a,b,c)+J(b,a,c)+J(a,c,b)=3\pi^2[\pi^2]J(a,b,c).
$$
Finally interchanging $\alpha,\beta$ changes the variance by
$(\alpha-\beta)\gamma p(2-p)$, original minus interchanged.
Antisymmetrizing the weight now gives
$$
 \operatorname{sgn}(J(a,b,c)-J(b,a,c))=\operatorname{sgn}(b-a).
$$
The three placements span exactly $\mathbb Q+\mathbb Q\pi^2$ unless
all three powers agree. In that case their span is $\mathbb Q\pi^2$.
The check compares 286 simplex moments through total power ten and
840 individual ordered derivative words through total derivative
degree four.

## Fourth-order difference

For the degree-$m$ symmetric or exterior action put
$A=m^2+\varepsilon(m-1)N$ as in the ordered calculation. The two
reflected outer color pairs agree even for unequal tests. Their
difference contracts the chain tensor against
$\rho([d,[c,e]])$ for the three summed line letters. This gives a
symmetric bilinear operation into the Lie algebra. Trace contractions
leave only the traceless symmetrized product, which changes sign under
comparison with the outer automorphism $X\mapsto-X^{\mathsf T}$,
so the operation is zero. The [power contraction check](2026-12-13-crossing-powers.md)
then gives $N^2+2A$ for the middle color pair and $2A$ for each
other pair. The one-second-derivative multipliers at test degrees
$(1,3)$ and $(2,2)$ are respectively
$$
 \frac{N^2}{20}+\frac{43N^2}{288\pi^2}+\frac{3A}{10},
 \qquad
 \frac{N^2}{36}+\frac{11N^2}{144\pi^2}+\frac A6 .
$$
The second test also has the tree contribution $4e_2^2$. Subtraction
using the equality of the two trial operations gives the bare
difference in the ordered calculation,
$e_2(N^2/180+N^2/(96\pi^2)+A/30)\rho([a,b])$.

Replay here with Python, python-flint, SymPy and NetworkX.

~~~sh
python3 -B 2026-12-13-ward-links.py | cmp - 2026-12-13-ward-links.json
~~~
