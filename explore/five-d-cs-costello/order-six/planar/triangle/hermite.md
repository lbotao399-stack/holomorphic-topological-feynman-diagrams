# Planar odd-degree multigraphs for the static mean

The [sign-change law](chambers.md) isolates one mean $C_h$ at each
even order $h$. Here is an expansion of that mean. Each coefficient
can be evaluated by signed counts of **linear** systems on bounded
real integration domains. At fixed distinct interior positions the
series converges geometrically. We also prove absolute summability
after integrating the positions, with an explicit tail independent
of any separation assumption. The [sharper tail estimate](laplace_tail.md)
uses only linear systems and gains the full exponent $5/2$ without a
polynomial loss. The [height-coordinate transform](height_degree.md)
evaluates the signed Laplace integral on all the cones at once
and the Gaussian response differentiated in every label.
The sign at order six remains open.

## Formula

Fix an even $h\ge2$. Use all $h!$ assignments to each of the
triangulations of the labelled exterior triangle. For each resulting
disk $T$ and positions $Y$ let $\mathcal C_T(Y)$ be the cone of
strictly positive lengths satisfying the two blocks of mean
equations at these positions. This is the unnormalized cone over
the [oriented fiber](chambers.md#the-oriented-fibers). Put the
outward radial vector first and then use the fiber orientation.
Empty cones contribute zero. Retain the disk sign $\sigma(T)$.

For interior labels $i$ use $m_i=M_{ii}=\sum_j t_{ij}$, summing
also over attached exterior corners. Choose arbitrary independent
positive offsets $D_i$. For interior edges put
$$
 P_{ij}=\frac{t_{ij}}{m_i+D_i}.
$$
Use nonnegative integer multiplicities $q_{ij}=q_{ji}$ on these
edges. Write $G$ for their positive support, with $e$ edges, and
$d_i=\sum_j q_{ij}$. Retain exactly those arrays with every $d_i$
odd. Define
$$
 r_i=\prod_{j:q_{ij}>0}P_{ij}^{q_{ij}/2},\qquad
 a_q=\left(\frac2\pi\right)^{h/2}
       \frac{\prod_i(d_i-2)!!}{\prod_{ij\in G}q_{ij}!},
 \qquad (-1)!!=1 .
$$
The denominator here uses undirected edges. With the wedge in
interior label order the identity is
$$
 \boxed{\displaystyle C_h(Y)=(-1)^{h/2}
   \sum_T\sigma(T)\sum_q a_q
    \int_{\mathcal C_T(Y)}\!dr_1\wedge\cdots\wedge dr_h .}       \tag{1}
$$
It holds at almost every $Y$. Averaging independent uniform $Y_i$
gives $2^h h! A_h$. In particular the right side at $h=6$ carries
an overall minus and its average contributes with factor $1/46080$
to [the sixth coefficient](chambers.md#order-six).

## Gaussian derivation

Write $W_i$ for the rows of the [static Gaussian](static.md),
with the same edge Gaussian entering adjacent rows with opposite
signs. Add independent scalar Gaussians of variances $D_i$,
obtaining $Z_i$. A fixed nonzero target $b$ off the coordinate
planes has signed preimage count under $W$ on the cone equal to
the degree on the sphere. Indeed the positive length scale is
uniquely determined by the magnitude and its derivative is positive.
The negative of the added vector gives each orthant equal
probability. Thus by (3) of [the sign calculation](chambers.md#an-ordinary-signed-degree)
the desired expression for a disk, before $\sigma$, is
$$
 2^h\int_{\mathcal C_T(Y)}
     \mathbb E[\delta(Z)dZ_1\wedge\cdots\wedge dZ_h].
                                                               \tag{2}
$$
This use of the signed area formula is absolutely integrable.
The [regular-root estimate](static.md#fixed-position-estimate)
bounds the mean absolute count for either ray, uniformly in the
direction. Alternatively condition on all edge Gaussians and apply
the area formula for the smooth map $W$ on an exhaustion, with
the target Gaussian density.

Give the $h$ rows temporarily independent length arguments in the
same cone, retaining shared edge Gaussians. In the expectation of
the product of their signs differentiate once in each argument,
alternate these derivatives in the tangent columns and set the
arguments equal. This gives the form in (2). Indeed integrating
over the independent added Gaussians first replaces each sign by
a smooth function whose derivative is twice its Gaussian density.
On compact positive charts all required interchanges follow by a
Gaussian bound times a polynomial.

The standardized covariance has diagonal one and off-diagonal
entries $-\sqrt{P_{ij}P_{ji}}$ with the first factor using row $i$'s
argument. These conventions give the expansion
$$
     \mathbb E\prod_i\operatorname{sgn}Z_i
       =(-1)^{h/2}\sum_q a_q\prod_i r_i .
$$
To see this, differentiate the Gaussian density in covariance
entry $ij$, varied symmetrically. This is the mixed spatial
derivative $\partial_i\partial_j$ by the Gaussian Fourier transform.
At the identity covariance the sign integral of the $d$-th
derivative of the standard one-dimensional density is zero for
even $d$ and equals
$(-1)^{(d+1)/2}\sqrt{2/\pi}(d-2)!!$ for odd $d$, by integration on
the two half-lines. Each covariance factor costs one minus, giving
the displayed total sign. The Taylor series is valid locally with
all derivatives used above. At equal positive arguments the
nonnegative matrix of absolute off-diagonal entries has norm
strictly below one, by diagonal similarity to the substochastic
matrix $P$ with strict row loss. This persists in a neighborhood.
Complex covariance perturbations with entries in a slightly larger
polydisk still have norm below one after subtracting the identity,
so the inverse has uniformly positive real part there. Gaussian
integration is holomorphic on that polydisk, using the square root
continued from the identity. This justifies the series and gives
(1) locally. The bounds below justify integration on whole cones.

## Evaluating a term by linear systems

For every ordered incidence $ij$ of $G$ draw $s_{ij}$ independently
in $(0,1)$ with density $q_{ij}s_{ij}^{q_{ij}-1}$. Equivalently use
the product of these polynomial densities on a cube. The signed
integral in (1) equals the expected signed count of solutions of
$$
 t_{ij}\ge s_{ij}^2(m_i+D_i),\qquad
 \text{for each } i \text{ equality holds for some }j .       \tag{3}
$$
Take one tight neighbor per row and solve the resulting $h$
linear equations together with the $2h$ mean equations. Keep
positive solutions obeying the other inequalities. For the sign
use the determinant of the tight differences in row order followed
by the two mean blocks, in the original edge order, and separately
multiply by $\sigma(T)$. The mean rows agree with the position
differentials up to two negative metric blocks, of positive combined
determinant. This also explains why the determinant convention
already includes the radial orientation.

Indeed expand each $dr_i$ by the product rule, choosing one
differentiated incidence. Represent all undifferentiated factors
by probabilities of the corresponding lower tests. For the chosen
incidences use the signed change of variables
$s_{ij}=\sqrt{P_{ij}}$. The derivative of this map is the derivative
of the tight difference at fixed threshold times a positive scalar.
Regular solutions are unique per choice by linearity. Singular
values are null by Sard's theorem. A second tight neighbor has
conditional probability zero by independence. This proves the
count formula and in particular represents every integrated
coefficient, apart from $a_q$, by bounded integrals of polynomial
weights over domains specified by polynomial signs in $Y,s$.
The equations use no square roots in these variables. One could
bound any particular integral to arbitrary rational accuracy by
subdividing boxes and testing the finitely many determinant signs,
removing identically zero polynomials first. The unresolved boxes
shrink to a finite union of null zero sets.

## A multiplicity bound independent of the powers

We give explicit constants to cover arbitrarily large multiplicities.
For the fixed $h$ define
$$
 \begin{aligned}
 R(n,0,d)&=d^n,\\
 R(n,p,d)&=R(n,p-1,nd+4h)+(3h+1)R(n-1,p-1,d)
                         \qquad(1\le p\le n).
 \end{aligned}
$$
The map with rows $r_i$ has at most $R_h=R(h,h,1)$ regular
preimages of a positive value. Here is a direct Rolle argument.
The log rows are linear combinations of logarithms of at most $4h$
positive affine functions on the cone in $h$ linear coordinates.
Exhaust it by compact polyhedra with $t_e\ge\epsilon$ and
$\sum_e t_e\le 1/\epsilon$. On a polytope of dimension $n$
with at most $3h+1$ facets, consider $p$ such logarithmic equations
and $n-p$ ordinary polynomial equations of degrees at most $d$.
For $p=0$ the stated bound follows by the [polynomial
deformation proof](../../logarithmic/count.md#counting-positive-roots)
with powers $x_i^d$ replacing squares and reduction through degree
$n(d-1)+1$.

For the induction take any finite set of regular interior roots.
Put a logarithmic equation last. Perturb the constant right sides
slightly to retain those roots in disjoint neighborhoods and to
make the first $n-1$ levels regular simultaneously on all open
faces. This is possible by Sard's theorem, choosing the last
value regular on the resulting compact curve and avoiding its
endpoints. The curve misses faces of codimension at least two.
On each circle and each interval use the cofactor tangent of the
first $n-1$ equations. The last derivative has opposite signs at
consecutive simple crossings. After clearing all logarithmic
denominators by a positive factor, this derivative is a polynomial
of degree at most $nd+4h$. In the determinant expansion no affine
logarithm contributes twice because its differential would repeat.
A sufficiently small regular level of this polynomial therefore
hits every gap between successive crossings, including the closing
gap on circles. This is bounded by the first term of the recurrence.
Intervals need at most one further root each, bounded by counting
their endpoints on the facets via the second term. This proves
the bound for all finite sets and hence on the exhaustion.

Consequently the integral of the absolute wedge is at most $R_h$
times the volume of any rectangular box containing the range.
Below all box bounds hold independently for each row, even if the
suprema occur at different lengths.

## Two convergence estimates

For fixed distinct $Y$ let $\delta>0$ be the least distance
between any two of the positions and the three exterior corners,
and put $f(y)=2-|y|^2$. Complete the probabilities $P_{ij}$ to
all neighbors by assigning the exterior corners their original
$t_{ij}/(m_i+D_i)$ and adding there the barycentric fractions of
$Y_i$ times $D_i/(m_i+D_i)$. Absent edges have length zero.
The distribution has mean $Y_i$. Its support excludes $Y_i$,
so over interior neighbors alone
$$
 \sum_j P_{ij} f(Y_j)/f(Y_i)\le 1-\delta^2/2.
$$
The factors $f(Y_j)/f(Y_i)$ cancel in the product of row powers.
Use the multinomial theorem row by row with these modified
probabilities. The remaining row constants are
$\sqrt{2/\pi}(d_i-2)!!/\sqrt{d_i!}\le1$. This proves
$$
 a_q\prod_i \sup r_i \le (1-\delta^2/2)^{\sum_{ij\in G}q_{ij}},
$$
hence geometric convergence at fixed $Y$ by the preceding
multiplicity estimate.

For the integrated estimate the gap $\delta$ cannot be held fixed.
Write $\lambda_{ij}=q_{ij}/d_i$ on interior edges and zero elsewhere.
For the completed probability row,
$$
 \sum_j \lambda_{ij}\log(\lambda_{ij}/P_{ij})
 \ \ge\ \sum_j(\sqrt{\lambda_{ij}}-\sqrt{P_{ij}})^2
 \ \ge\ \tfrac14\left|Y_i-\sum_j\lambda_{ij}Y_j\right|^2 .
$$
The first inequality follows from $-\log x\ge 1-x$ at the square
root of the ratio, the second from Cauchy–Schwarz and $|Y_j|\le1$.
Terms of zero numerator are zero on the left. Let $L$ have diagonal
$d_i$ and off-diagonal $-q_{ij}$. We obtain
$$
 a_q\prod_i \sup r_i\le
 8^h \prod_{ij\in G}q_{ij}^{-1/2}\prod_i d_i^{-1/2}
 \exp\left(-\sum_i\frac{|(LY)_i|^2}{8d_i}\right).              \tag{4}
$$
Indeed replace each probability product by its value at
$\lambda$ times the exponential loss above. The remaining factors
follow from
$\sqrt n(n/e_0)^n\le n!\le3\sqrt n(n/e_0)^n$ for $n\ge1$,
where $e_0=\exp(1)$, and
$(d-2)!!\le8d^{-1/2}(d/e_0)^{d/2}$ for odd $d$ by the factorial
ratio (check $d=1$ separately). For the factorial bounds the logarithm
of $n!/(\sqrt n(n/e_0)^n)$ starts at one and decreases by
$\sum_{j\ge1}(2n+1)^{-2j}/(2j+1)\le1/(12n(n+1))$.

Choose one root in each connected component of $G$ and let $S$
be the remaining vertices. Integrate (4) by dropping the root
terms from the exponential and extending the nonroot positions to
the plane, retaining density two. The Gaussian integral contributes
at most
$$
 (16\pi)^{|S|}\prod_{i\in S}d_i/(\det L_{SS})^2.
$$
By the incidence determinant expansion the minor is at least
$\prod_{ij\in F} q_{ij}$ for any spanning forest $F$ with one tree
per component. This step retains the loss even close to diagonals
of the positions.

## A uniform integrated tail

Write $k_{ij}=\lfloor\log_2 q_{ij}\rfloor$ and $k_i$ for the
largest incident level. Choose roots of maximal $k_i$ and a
spanning forest by taking the edges of highest level first,
omitting cycles. Bin the arrays by their edge levels. The product
of edge bin sizes and the estimate just proved leave a power of two
with exponent
$$
 \tfrac12\sum_{ij\in G}k_{ij}+\tfrac12\sum_i k_i
 -\sum_{i\notin S} k_i-2\sum_{ij\in F}k_{ij} .
$$
The remaining constant per bin and disk is at most
$R_h(8\cdot51)^h(2h)^{h/2}$, using $16\pi<51$ and
$2^{k_i}\le d_i\le2h\,2^{k_i}$.
At each positive level through the maximum $K$, let $v$ vertices,
$e'$ edges and $c$ components occur among edges at least that high,
ignoring isolated vertices. The forest uses $v-c$ of those edges,
and at least one original root is active. The exponent contributed
at this level is at most
$$
 (e'-3v+4c)/2-1\le-3/2.
$$
Indeed simple planarity gives $e'\le3v-5c$, using one edge on
two vertices and at most $3v'-6$ on $v'\ge3$ in each component.

Let $m=\max(1,3h-6)$ and $t_h$ be the number of unlabelled-interior
disks in [the enumeration](low.md#enumeration-and-signs). At fixed
support the number of level lists with maximum $K$ is at most
$m(K+1)^{m-1}$. There are at most $2^m$ supports per disk. Summing
gives the following bound on the **integrated absolute tail** of
(1) over all terms with some $q_{ij}\ge 2^N$, $N\ge0$:
$$
 \boxed{h!t_h R_h(8\cdot51)^h(2h)^{h/2}4^m m!
                  (N+1)^{m-1}2^{-3N/2}.}                     \tag{5}
$$
Here use $(N+j+1)\le(N+1)(j+1)$ and
$\sum_{j\ge0}(j+1)^{m-1}2^{-j}\le2^m(m-1)!$ by the binomial
series. This proves the required absolute convergence across the
full domain, without a lower cutoff on any angle or any length.
For example the [receipt](hermite.json) gives a bound below
$10^{-6}$ for the sixth-order mean at $N=236$. Such a cutoff
is too large for direct evaluation.

## All integrated coefficients at two positions

Here $G$ consists of one edge, with $q=2j+1$. Write $u,v$ for
the two positions in barycentric coordinates, and
$k_u=\min_a u_a/v_a$, $k_v=\min_a v_a/u_a$.
At prescribed $P_{uv}=p,P_{vu}=r$ the common edge length $t$
forces the three exterior lengths at $u$ to be
$$
 t(u_a/p-v_a)-D_u u_a .
$$
There is the analogous formula at $v$. Exactly one exterior
attachment must be missing, so for $0<p<k_u,0<r<k_v$ take
$$
 t=\max\left(\frac{D_u}{1/p-1/k_u},
             \frac{D_v}{1/r-1/k_v}\right).
$$
Away from a tie this gives precisely one positive solution. Its
support embeds. For instance if the missing corner at $u$ is $a$,
then $u=k_u v+(1-k_u)y$ with $y$ interior to the opposite side,
so $u$ was inserted in that triangle. Outside the rectangle no
solution exists. The orientation including $\sigma$ is positive.
Indeed on the [two-point chart](low.md#two-interior-vertices)
with $v$ the inserted vertex, restore the positive scale $t$
on the two-point edge. The fractions are
$p=t/(D_u+t(\tau+\kappa^2)/\kappa)$ and
$r=t/(D_v+t/\kappa)$, so $dp\wedge dr$ is positive in
$dt\wedge d\tau$. To read the position orientation,
$dx\wedge dr_{\rm pos}\wedge dy\wedge ds_{\rm pos}$ for
$u=(x,y)$ and $v=(r_{\rm pos},s_{\rm pos})$ has positive
coefficient $(1-\kappa)(1-x-y)$ in
$d\kappa\wedge dx\wedge dt_{\rm side}\wedge dy$.
Here $t_{\rm side}$ denotes the side fraction of the cited chart.
The projective and disk signs there are both negative. Cyclic
permutation and simultaneous label exchange preserve the combined
sign.

The integral summed over disks for this multiplicity is therefore
$(k_u k_v)^{q/2}$. In particular
$$
 C_2(Y)=-\frac2\pi\arcsin\sqrt{k_u k_v}.
$$
For arbitrary $b>0$ the two-position moment is
$$
 \begin{aligned}
 \mathbb E(k_u k_v)^b
 &= b^2\int_0^1\int_0^1
   p^{b-1}r^{b-1}\frac{(1-p)^2(1-r)^2}{(1-pr)^2}\,dp\,dr\\
 &=4b^2\sum_{k\ge0}\frac{k+1}{[(k+b)(k+b+1)(k+b+2)]^2}\\
 &=6b^2+3b+1-6b^3\sum_{k\ge0}\frac1{(k+b)^2}.
 \end{aligned}
$$
For the first equality change the two uniform points to
$(u-pv)/(1-p)$ and $(v-ru)/(1-r)$, required to be in the triangle.
The inverse is a pair of convex combinations. The Jacobian on two
coordinates per point gives the displayed probability. The second
equality follows by expanding the nonnegative series and the last
by partial fractions. At $b=j+1/2$ the remaining sum is
$\pi^2/2-\sum_{i<j}4/(2i+1)^2$. Multiplying this moment by
$-2\binom{2j}j/(\pi 4^j(2j+1))$ gives the corresponding
integrated coefficient in (1). The first is $-8/\pi+3\pi/4$.
The full integrated sum equals $-1/5$ by the independent identity
$\mathbb E C_2=8A_2$.

## Replay

The [rational test](hermite.py) checks the intercepts and powers
of the two-position partial fractions. It also tests the normalized
density at orders two, four and six, using disks $0,9,15$ respectively
in the zero-based order of [tri](tri.py). There is an independent
finite Taylor test at each sample. Deform the negative off-diagonal
entries of $M+\operatorname{diag}(D)$ by a common factor $z$.
Take the positive offsets so that all diagonal entries at the
sample equal 81, keeping the offsets fixed in derivatives. Write
$N$ for this deformed covariance. The coefficient of $z^k$ in
$$
 \frac1{\sqrt{\det N}}\operatorname{Pf}
     \left(\tfrac14 dN\,N^{-1}\wedge dN\right)
$$
must agree with the wedge sum for $\sum q_{ij}=k$ after dropping
the common factor $(-1)^{h/2}(2/\pi)^{h/2}$ in the density.
Indeed give the two ends of each edge standard Gaussian inputs
of correlation $z$ before the incidence signs. The doubled
derivative covariance through the Gaussian value is
$dN\,N^{-1}\wedge dN$ and the unconditional derivative covariance
vanishes as a wedge. Conditioning at zero gives the stated
Pfaffian with the removed sign and density factors. The calculation
alternates on the full kernel of the prescribed positions, **including**
radial scale, and uses the inverse series and logarithmic derivative
of the determinant. The second side differentiates the monomials
$r_i$ directly. The [receipt](hermite.json) records the leading
rational and a digest through the stated Taylor order in each case.

~~~sh
python3 -B hermite.py | cmp - hermite.json
~~~
