# Two exact integrals and the law of a random interior point

For any one oriented [triangle disk](README.md#disk-formula)
with $h>0$ even, let $AB$ denote moving corner $A$ away from
corner $B$. Use the original signed density $f_{AB}$ of
[the chord calculation](disk_marginal.md). We also treat
the [single marked vertex](marked.md), with no motion.

**Two integrations.** There is a single positive chart on all
disks in which two of the $3h-1$ directions integrate in
rational functions, logarithms and dilogarithms. They preserve
the [full density ranks](disk_support.md) over the constants
as functions on the remaining $3h-3$ variables. These directions
rescale whole sets of incident lengths.

**After all integrations.** At any positions $Y_i$ draw independent
gamma variables of shape three and common rate one, divide by
their sum to obtain shares $\lambda_i$, and observe
$$
                         Z=\sum_i\lambda_i Y_i .
$$
For each directed motion the signed measure of $Z$ equals its
full signed period times a probability law. In barycentric
coordinates at $A,B,C$ the law is Dirichlet with parameters
$(h+1,h-1,h)$. On a marked disk the three parameters are all
$h$. This works separately on each sign region and on the
absolute measure. Degree-three position tests recover all six
periods separately from the sum of their densities. In particular
at sixth order they suffice for the full rank on **every open
joint sign region**, including for the 23
[sign-changing oriented disks](../../cartan/signs.md).

## Covariance with insertions

Take nonnegative integer powers $k_v$ of the oriented face
areas $\Delta_v$. Put
$$
 W=\prod_v\Delta_v^{k_v},\qquad
 m_i=3+\sum_{v\ni i} k_v,\qquad
 b_j=h+\sum_{v\not\ni j} k_v,\qquad
 \alpha_j=b_j+\mathbf1_{j=A}-\mathbf1_{j=B},
$$
using $i$ for an interior vertex, $j$ for an exterior one.
In the marked case take $\alpha_j=b_j$. Then
$n=\sum_i m_i=\sum_j\alpha_j$. Let $\mu$ denote either full
density including the factor $W$ and radial measure.

Given positive numbers $d_0,d_1,d_2$, extend to the interior by
$d_i=d\cdot Y_i$ in barycentric coordinates. The change of
lengths $\phi_d(t)_{ij}=d_i d_j t_{ij}$ acts by
$Y'_{ij}=d_j Y_{ij}/d_i$, writing $Y_{ij}$ for the
$j$th barycentric coordinate of $Y_i$. It has inverse with
reciprocal exterior factors. By
[projective covariance](disk_marginal.md#projective-covariance)
and the transformation of the three-row barycentric determinant
of a face,
$$
            \phi_d^*\mu
        =\left(\prod_j d_j^{\alpha_j}\right)
         \left(\prod_i d_i^{-m_i}\right)\mu .                 \tag{1}
$$
Indeed the face multiplier is $\prod_j d_j$ over all three
corners divided by the three factors at the vertices of that face.

For the marked version the primitive is evaluated at fixed
positions after wedging with their full volume form. On those
directions the metric changes by congruence with
$D=\operatorname{diag}(d_i)$, constant on the fibre. The
[Gaussian primitive](static.md#smoothness-and-signs) is unchanged
since this rescales its marked axis positively. Equivalently the
conditional Gaussian and its differentiated wedges in
[the marked computation](marked_blocks.md#the-marked-determinant)
transform by the same constant diagonal matrix. Thus the only
multipliers on the form are the planar position Jacobians and
the face factors. This proves (1) also for a mark.

The formulas apply as well with $\mu$ replaced by its variation
or multiplied by any bounded invariant function of the lengths,
including any combination of sign indicators. The integrals
are absolutely convergent by the
[sector estimate](disk_marginal.md#full-length-convention-and-convergence)
and [marked bound](static.md#fixed-position-estimate).

## Removing two variables

Put $r_i=\sqrt{M_{ii}}$ for the grounded metric. Use variables
$$
  c_{il}=t_{il}/(r_i r_l),\qquad
  U_{ij}=t_{ij}/r_i,\qquad
  a_j=\sum_i U_{ij},\qquad
  x_{ij}=U_{ij}/a_j,
$$
with $i,l$ interior and $j$ exterior, zero on absent edges.
The symmetric matrix $c$ has diagonal zero. Retain $c$ and
the three columns of $x$ as invariant coordinates, because
$r'_i=d_i r_i$ by harmonicity. The parameters $a'_j=d_j a_j$
give the rescaling directions. Their common multiple accounts
for the ordinary radial variable.

The domain consists precisely of positive coordinates on
the indicated supports with each column of $x$ summing to
one and $I-c$ positive definite. Indeed
$$
               r=(I-c)^{-1}x a .
$$
The inverse is nonnegative by the geometric series, since
for symmetric nonnegative $c$ the absolute Rayleigh quotient
is bounded by its maximum on nonnegative vectors. Every
interior component touches an exterior vertex. Hence $r>0$,
and restoring the edges gives the required diagonals $r_i^2$.
The inverse reconstruction of the harmonic rows is
$Y=\operatorname{diag}(r)^{-1}(I-c)^{-1}x\operatorname{diag}(a)$.

Write $\mu=g(t)\prod_e d\log t_e$ with contraction by common
log dilation understood, choosing the signed coefficient with
respect to positive measure. The log Jacobian from $t$ to
the list of positive entries of $(c,U)$, counting each edge
once, is $2^{-h}\det(I-c)$. In fact if $S$ is the unsigned
interior incidence and $T=\operatorname{diag}(t)$, the matrix
is
$$
 I-\tfrac12 S^{\mathsf T}\operatorname{diag}(r^{-2})ST .
$$
Exchanging the rectangular factors gives a matrix similar to
$(I-c)/2$. Each exterior column gives $d\log a_j$ and ordinary
simplex measure divided by the product of its positive $x_{ij}$.
Log dilation acts on all $a_j$ at speed $1/2$ in log units.

Choose any one representative at each $(c,x)$ and compute
$g(t),Y$ there. Thus $a'_j=d_j a_j$ in the following integral.
By (1) the reduced density for the invariant coordinates is
$$
 \frac{2^{h-1}g(t)}{\det(I-c)}
 {\cal J}_\alpha(Y)
 \prod_{i<l}d\log c_{il}
 \prod_j \frac{dx_{\cdot j}}{\prod_i x_{ij}},\qquad
 {\cal J}_\alpha(Y)=
 \int_{\substack{d_j>0\\\sum d_j=1}}
 \frac{\prod_j d_j^{\alpha_j-1}\,dd_0\,dd_1}
      {\prod_i(d\cdot Y_i)^{m_i}}.                            \tag{2}
$$
Products over edges omit zeros, and $dx_{\cdot j}$ uses all
but one positive share. The two-variable measure follows by
setting $\sum d_j=1$ after contracting log volume. Dependence
of the chosen representative on the invariant coordinates
adds only differentials killed by their volume form.

The last integral is strictly positive and real analytic
on **all** interior position lists, including coincident
positions. On compact subsets all its denominators are
uniformly positive on the closed simplex. To compute it,
integrate $d_0$ first over $[0,1-d_1]$. The factors are
affine with constant slopes. Drop factors constant in $d_0$
from the partial fraction step and combine identical roots.
The result is rational plus rational multiples of logarithms
of positive affine functions in $d_1$. The remaining poles
are from affine factors and pairwise differences of affine
roots. Rational primitives and integration by parts at
multiple poles leave only integrals of
$\log(a+bz)\,dz/(z-p)$. On dividing the affine argument by
its value at $p$ these give a logarithm term and
$-\operatorname{Li}_2(-b(z-p)/(a+bp))$ by differentiation.
At $a+bp=0$ one uses a squared logarithm instead. Use continuous
branches on the open integration intervals. At apparent poles
evaluate with a common cutoff and add before taking limits.
The original inner integrals are continuous there, so the
Laurent and logarithmic divergences in the sum cancel.
Equivalently take the combined constant term. This proves
the two-variable reduction, also for degenerate slopes.

## Full rank after the two integrations

Take first an elementary disk. A constant relation between the
six reduced densities means a relation on the original orthant
between the six $f_{AB}(t){\cal J}_{\alpha(AB)}(Y)$ with the
same coefficients, by (2). Strip off the common area factor.

Use the [signed pressure test](disk_support.md#the-leading-term-of-the-curvature).
The test still works with these analytic multipliers. Here are
the continuation details. Take all the interior positions as
independent variables and let the remaining $h$ weights be
coordinates on the kernel of the two planar force blocks.
One can solve the force equations rationally by choosing
an invertible minor. At prescribed positions the motion
tangent is obtained with the same minor. The relation on the
restricted Pfaffians, after using the adjugate in place of
the inverse and clearing denominators, is polynomial in
positions and the free weights times the six analytic factors.
It holds on an open set because positive weights give full
position rank, and positivity is open. Any minor nonzero at
a test is a nonzero polynomial and so is available on an
open subset of these positive data. The identity therefore
extends by real analyticity to the product of the open
triangles and the full space of free weights. In particular
we may allow crossing straight edges and signed stresses.

Take the [singular realization](disk_support.md#six-nonzero-loads-on-one-singular-realization)
with nonzero exterior pressures $c_{AB}$ and exterior heights
zero. Its interior heights $v_i$ are all nonzero by independence
of every four homogeneous rows. For any interior point $p$
apply the invertible homogeneous change that replaces the three
barycentric homogeneous entries by $Y_i+s v_i p$, keeping the
height entry. It fixes the exterior rows and has exterior
denominators one. Thus all six pressures are unchanged by
[the flex transformation](disk_support.md#independence-by-changing-the-affine-chart).
The projected positions are
$$
                   Y_i(s)=\frac{Y_i+s v_i p}{1+s v_i}.
$$
For all sufficiently large positive $s$ these lie inside the
exterior triangle. Noncollinearity of face triples fails only
at finitely many $s$ since it holds initially. The singular
test gives a relation with the original constant coefficients
on $c_{AB}{\cal J}_{\alpha(AB)}(Y(s))$. Send $s$ to infinity.
All interior positions tend to $p$. The limiting factor is
$$
 \frac{\prod_j\Gamma(\alpha_j)}{\Gamma(n)}
                 \prod_j p_j^{-\alpha_j},
$$
by diagonal rescaling of the simplex. After removing a common
factor, we get a relation on the six distinct Laurent monomials
$p_B/p_A$, multiplied by nonzero constants. They are independent
by homogeneity and freedom of $p$. This gives rank six.

For one odd separating cut, use
[the two-factor formula](disk_support.md#one-separating-triangle).
When just one corner is on the cut, varying the outer heights
at fixed positions already separates the two motions. With
two exterior corners on the cut and more than one inner
vertex, the single-height tests there likewise work at fixed
positions. Multiplication by the two positive factors does
not affect either argument. With a single inner vertex,
its two factors are its conductances to the two exterior
corners. Take one of these to zero, fixing the other two
inner weights and keeping the outer effective weights fixed
by compensation. Take the inner scale small enough to do
this in the positive region. The inner point tends to a
point strictly inside the exterior triangle, on the open
segment from the other exterior corner to the interior cut
vertex. Both integral factors stay finite positive there.
Removing the common nonzero factors before the limit thus
isolates one coefficient, and exchanging the roles isolates
the other. This proves rank two whenever the cut has support.
All unsupported motions remain zero.

## The position version

One can use the two integrations **after** the
[marked relative scales](marked_blocks.md#separating-all-scales).
In fact push $\mu$ first onto the $h$ planar positions,
writing its density there as $W Q(Y)$ with $W$ evaluated
at those positions. This is an ordinary density by the full
rank of the position rows. For the directed case the position
map here is evaluated at the original fixed exterior triangle.
By (1) and the planar Jacobians,
$$
                  Q(Y')=\frac{d_A}{d_B}Q(Y)
$$
in the directed case, with multiplier one for a mark.
This uses only the change of variables in the original
absolutely convergent integral. Thus all shape integrations,
in particular the gamma probabilities for the relative scales,
can be taken before the rescaling. The same identity holds
for the measure disintegrated over the position coordinates
if the remaining positive shape parameters on each fibre are
transported by $\phi_d$.

Fix one interior label $r$ and take its representative position
to be the centroid. On all other positions use the ordinary
planar area elements. Then the reduced density, after the two
integrations, is
$$
                \frac1{27} W Q(Y)\, {\cal J}_\alpha(Y).       \tag{3}
$$
Indeed the new $r$th position is $d/\sum_j d_j$. Relative
to the two exterior log ratios its Jacobian is the product of
its three shares, equal to $1/27$ at the centroid. Other
positions give their own planar Jacobians in a triangular
determinant. This proves (3) by (1). For a density specified
only almost everywhere, take the representative value by
transport from almost any rescaling. This is well-defined by
Fubini, since in log-ratio coordinates the transformation is
a translation and the identity holds almost everywhere in
the old coordinate and the translation together.

## The exact law

A Dirichlet vector with parameters $\beta_i>0$ is obtained
by dividing independent rate-one gamma variables of shapes
$\beta_i$ by their sum. Its density on the ordinary simplex
is $\Gamma(\sum\beta_i)\prod_i(x_i^{\beta_i-1}/\Gamma(\beta_i))$,
where the product includes the gamma denominators.
Draw the shares $\lambda$ independently of the disk using
parameters $m_i$. Then for every bounded measurable test $q$,
$$
    \int {\mathbb E}_{\lambda}\, q(Z)\,d\mu
    =\left(\int d\mu\right){\mathbb E}_{\alpha}\, q .          \tag{4}
$$
The last expectation is on the exterior simplex. Indeed
for $q(z)=(d\cdot z)^{-n}$, the inside expectation on the
left is $\prod_i d_i^{-m_i}$ by the same diagonal simplex
integration as above. On the right it is
$\prod_j d_j^{-\alpha_j}$. Equality follows from (1).
Expand about $d=(1,1,1)$ to obtain all polynomial moments,
hence equality of finite measures on the compact triangle.
In particular for any integrable invariant multiplier, the
same identity follows by truncating. The random point is
independent of every invariant observable under normalized
absolute measure.

For a multi-index $p=(p_j)$ of nonnegative integers the
test $\prod_j Z_j^{p_j}$ on the right gives
$\prod_j(\alpha_j)_{p_j}/(n)_{\sum p_j}$ with
$(x)_k=x(x+1)\cdots(x+k-1)$ and $(x)_0=1$. The left test
is a polynomial in the actual positions by the same formula
for the shares $m_i$. For instance unweighted sixth-order
disk 1385 with motion $10$ has
$$
 \int\sum_{i=1}^{6}(Y_{i1}-Y_{i0})\,d\mu =
 \frac23\left(
 \frac{66299461}{13791878100000}
 -\frac{198413239}{1506440871936000}\pi^2
 -\frac{741019}{20404701757440}\pi^4\right)
$$
in the [original normalization](../../cartan/disk_map.md).
Here the interior sum runs over the six interior labels.
More generally with any marked area insertions the exact
first moments are $\int\sum_i m_iY_{ij}\,d\mu=b_j\int d\mu$.

## Recovering separate periods

Fix the area powers and use the same invariant restriction
for each directed density. In the six exterior laws
$\delta_j=\alpha_j-b_j$ permutes $1,-1,0$. On these six
points the polynomial
$$
               \frac12(\delta_A^2+\delta_A)(1+\delta_C)
$$
is the indicator of motion $AB$. Expand it in the basis
$\prod_j(\alpha_j)_{p_j}$ and replace each basis term by
$(n)_{\sum p_j}\prod_j Z_j^{p_j}$. By (4) its share average
tested against the **sum** of all six densities gives precisely
the $AB$ period. This is a degree-three position test, with
no unknown periods in the coefficients.

More precisely, among a list of motions with $s$ nonzero
periods, the ranks using position tests from the law through
degrees $0,1,2,3$ are
$$
                  \min(s,1),\quad\min(s,3),\quad
                  \min(s,5),\quad s .
$$
Indeed the rising factorials and ordinary powers span the
same filtered polynomial spaces. The six points are on the
circle $\sum\delta_j=0,\sum\delta_j^2=2$. Degree $k$
polynomials restrict to the span over the complex numbers
of powers $-k$ through $k$ of the circle coordinate.
The Vandermonde determinant gives the claimed ranks,
unchanged over the reals.

On any nonempty open invariant region with fixed signs
for all supported columns, all those periods are nonzero
by analyticity and [exact support](disk_support.md). This
proves the rank assertion there, including when all signs
are reversed on another region. For unrestricted signed
periods this gives the criterion in terms of $s$ and does
not decide vanishing when an individual density changes sign.

There is a converse test for a fixed sign of a linear
combination. Its pushed density is a common positive factor
on the open simplex times
$$
          \sum_{A\ne B}\frac{w_{AB} I_{AB}}
                        {\prod_j\Gamma(\alpha_j(AB))}
                            \,\frac{Z_A}{Z_B},
$$
with $w_{AB}$ its coefficients and $I_{AB}$ the corresponding
periods. Each Laurent monomial can dominate all others by
taking $Z_A,Z_C,Z_B$ in ratios $1,\epsilon,\epsilon^2$.
Hence a combination with both positive and negative
$w_{AB}I_{AB}$ must change sign already on the length domain.
For components with individually fixed signs, this condition
is also necessary.

In fact apply the argument separately on each open joint sign
region, which is invariant by (1). Equivalently, at any
individual length list use (1) itself with
$d_A,d_C,d_B=1,\epsilon,\epsilon^2$ to make its $AB$ term
dominate. Hence a linear combination on the original length
domain is everywhere nonnegative **if and only if each
weighted component is everywhere nonnegative**. The
coefficient of each individual sign-changing motion must
vanish.

## Exact controls

First take the octahedron at unit lengths with a mark and
no area powers. This uses the odd-size extension of
[the primitive](marked_blocks.md#the-marked-determinant).
With opposite corners paired, the diagonal entries of $Y$
are $1/5$ and all other entries are $2/5$. In the convention
$\operatorname{Li}_2(x)=\sum_{k\ge1}x^k/k^2$ for $|x|\le1$
put
$$
 L=\operatorname{Li}_2(-1/2)-\operatorname{Li}_2(-1)
   +\operatorname{Li}_2(2/3)-\operatorname{Li}_2(1/3)
   -\log(2)\log(9/4).
$$
Then (2) has the exact factor
$$
  {\cal J}_{(3,3,3)}=
  5^9\left(-\frac{217}{2500}+\frac{847}{9375}\log 2
                               +\frac{1354}{15625}L\right).
$$
To verify, remove $5^9$ and integrate the product of three
copies of $f(x)=x^2/(2-x)^3$ on the simplex. At fixed last
coordinate $z$, put $u=2-x$. The two remaining factors are
$f(2-u)f(u-1-z)$ for $1+z\le u\le2$. Write their partial
fractions as
$\sum_{k=1}^3 b_k(z)(u^{-k}+(3+z-u)^{-k})$.
The resulting integrand in $z$ is
$R+S\log(2/(1+z))$, with
$$
 \begin{aligned}
 R&=2f(z)\left[b_2\left(\frac1{1+z}-\frac12\right)
     +\frac{b_3}2\left(\frac1{(1+z)^2}-\frac14\right)\right],\\
 S&=2f(z)b_1=H'(z)+\frac{1354}{15625}
                   \left(\frac1{z+3}-\frac1{z-2}\right)
 \end{aligned}
$$
for a rational $H$. Integration by parts gives the elementary
term $\int_0^1(R+H/(1+z))\,dz-H(0)\log2$. For the simple
poles put $w=(1+z)/2$. Their logarithmic integral becomes
$\int_{1/2}^1\log(1/w)\,d\log((1+w)/(1-2w/3))=L$.

As a separate test take the disk with two interior vertices
$u,v$ and $v$ inserted in $BCu$. Use the
[independent beta integrals](low.md#two-interior-vertices)
in that calculation for $B$ moving away from $A$ alone.
In the position determinant the dilation factor from the
motion is replaced by $t$ times that factor, since
$v-\kappa u=(1-\kappa)(0,t,1-t)$ in barycentric coordinates
and only the middle component is varied. Thus $t$ now has
beta parameters $(2,1)$ after normalization. The mass is
$-1/20$. Explicitly, let $X$ be uniform on the triangle and
$P=(0,t,1-t)$, and set
$$
    u=(1-\ell)X+\ell P,\qquad v=\kappa u+(1-\kappa)P
$$
with independent beta variables $\ell,\kappa$ of parameters
$(1/2,3),(1/2,5/2)$, respectively. The ordered areas
$u_B,u_C,v_A,(1-\kappa)t u_A,(1-\kappa)(1-t)u_A$
are used for $W$. Expand their powers times both position
monomials by the binomial theorem and take ordinary beta
and triangle moments. Averaging the share powers last gives
a direct test of (4).

The [program](disk_law.py) takes all area monomials of degree
at most four and all three-coordinate tests through degree
four, giving 4,410 exact comparisons. It checks all subsets
of directed motions at two shifts of the exterior parameters,
and the rational reduction of the octahedral integral above.
It also verifies the full log Jacobian and harmonic rescaling
on all 2,530 disks with six interior vertices, using lengths
$k^2+k+1$ in sorted chord order starting at zero and exterior
factors $2,5,7$. The [receipt](disk_law.json) includes the
digests of both large tables.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B disk_law.py | cmp - disk_law.json
~~~
