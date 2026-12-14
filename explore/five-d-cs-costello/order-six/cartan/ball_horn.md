# Common positive hypergeometric functions for all three sixth-order powers

The [stereographic formula](sphere.md) replaces all radial indices
by a finite insertion. Its eighteen outer sums have a second
expansion using at most 47 unrestricted indices.

Use the [shifted trivalent formula](shift.md#formula), including its
finite column $F$ and all 1,293 rows. This note gives a finite
special-function expression for the entire column $(c_2,c_4,c_6)$.
Every graph uses the **same functions for all its rank powers**.
Only a polynomial in Euler derivatives changes. The functions are
multiple hypergeometric series in at most 74 indices. Within each
parity choice every summation variable independently runs from zero
to infinity and its unit increment has rational coefficient ratio.
There are no sector limits, subtractions between divergent terms
or continuations of the series. The coefficients of the common
functions are positive and rational. Signs enter through the
physical polynomial.

This result reduces the number of functions by keeping the
numerator as a differential operator. It does not evaluate their
high derivatives numerically or reduce the three physical values
to simpler periods. In particular summing this representation can
be expensive. The [earlier logarithmic series](../logarithmic/README.md)
has a different advantage, a geometric tail.

## The prescription for the full column

On one row $[j,g,m,D,W]$, use the 18 ordered resistances, positive
cycle orientation and three velocity arrays as in the
[full routing rule](soft.md#explicit-six-loop-formula). Write
$\Psi$ for the cycle determinant, $\Omega$ for contraction of edge
volume by the radial field, and $P_d$ for the polynomial
$$
 P_d(t)\Omega(t)=\Psi(t)^{15/2}\rho_6\wedge
                \iota_{\dot Y(W[d])}\Theta_6,\qquad d=2,4,6.
$$
Take the three rows of $W$ in that order. All signs, the curvature
factor and the soft insertion are included here. Use coefficient
extraction $P_{d,p}=[t^p]P_d(t)$. Only
$$
                   0\le p_e\le6,\qquad \sum_e p_e=27             \tag{1}
$$
are needed. One completely finite way to extract the coefficients
is interpolation in the individual variables on $1,\ldots,7$
using the displayed formula at positive resistances. The
[sharp determinant calculation](poles.md#a-local-bound-valid-at-every-even-loop-number)
applies before any position integrations. It gives polynomiality.
Homogeneity gives $6(15/2)-18=27$.

Choose a ground vertex $o$ of the 13-vertex graph as specified in
the [table](ball_horn.json) and let $E_*$ consist of edges missing
$o$. For edge parameters $z_e$ put $\vartheta_e=z_e\partial_{z_e}$
and use $(x)_k=x(x+1)\cdots(x+k-1)$ with $(x)_0=1$. Define
$$
 \mathcal P_d(\vartheta)=
 \sum_p P_{d,p}\,2^{\sum_{e\in E_*}p_e}
            \prod_e (1/2+\vartheta_e)_{6-p_e}.                  \tag{2}
$$
The product has total degree 81. For each choice of a vertex
$b\ne o$ the common series $H_{jb}$ is given below. The result is
$$
 \boxed{\displaystyle
 c_d= F_d+
 \frac1{6}\left(\frac{128}{135135}\right)^{12}
 \sum_{[j,g,m,D,W]}\frac{2^{-13|E_*|/2}}{D}
      \sum_{b\ne o}
      \left.\mathcal P_d(\vartheta) H_{jb}(z)\right|_{z=\mathbf1}.} \tag{3}
$$
Only the indicated products of derivatives are required at the
boundary point. Evaluate first in the open polydisk and then at
one by absolute convergence of the resulting coefficient sum.

## From lengths to balls

Absolute convergence of the shifted densities follows by the
[soft differentiation argument](tripod.md#determinant-degree-and-convergence).
For each nonzero $P_{d,p}$ it holds separately for the monomial.
Indeed independently dilate all lengths by factors between one
and two. Positivity of the tree expansion keeps the changed
determinant within fixed factors, and every changed numerator is
still absolutely integrable by change of variables on the
projective cone. Finite interpolation in the dilation parameters
isolates each term. Sending one length to infinity with the others
in compact positive intervals proves the upper bound in (1), since
the determinant is at most linear in that length.

Invert all 18 lengths. The cycle polynomial becomes the ordinary
spanning tree polynomial $U$ divided by the product of the new
variables, by complementary tree minors. In a section with one
length fixed to one, the Jacobian and numerator now give exactly
the monomial integral $I$ of the [Riesz formula](riesz_mesh.md)
with
$$
            q=15/2,\qquad a_e=13/2-p_e,\qquad \sum a_e=90 .
$$
The integral here has twelve free point positions before removing
the overall scale. Invert with the positive scalar measure on the
section, after extracting the orientation into $P_d$.

As in the [Gaussian derivation](riesz_mesh.md#proof-of-the-two-bounds)
place $x_o=0$ and choose the largest squared radius for the scale.
The vertex realizing this maximum is $b$, unique up to a null set.
Use $x_i=\sqrt{R_i}\,\omega_i$ with $R_b=1$, $0<R_i<1$ otherwise
and independent uniform unit vectors in dimension 15. Then
$$
 I=\frac{\prod_e\Gamma(a_e)}{\Gamma(q)^{12}}
    \sum_{b\ne o}
     \int_{(0,1)^{11}}\prod_{i\ne o,b}R_i^{q-1}\,dR_i\
       \mathbb E\prod_{e=ij}|x_i-x_j|^{-2a_e}.                   \tag{4}
$$
Indeed each normalized Gaussian volume in squared radius is
$R^{q-1}dR/\Gamma(q)$ times angular probability. Removing the
maximum absorbs its scale into all Schwinger parameters with unit
logarithmic Jacobian. There is no ordering among the other radii.

## Independent directional variables

Remove $o$. In each connected component choose a pivot and
repeat on the components after deleting it. The successive pivots
on the path to a vertex $i$, including $i$ itself, form an ordered
list $L_i$ of length $h_i$. Every edge of $E_*$ joins comparable
vertices in this forest. Its common list $L_i\cap L_j$ ends at
the earlier endpoint. The order used here has $h_i\le6$.

At each pivot choose the next orthogonal axis along the residual
direction of the pivot vector perpendicular to its preceding
axes, with an additional independent fair sign. A zero residual
has probability zero. For vertex $i$ use coordinates $Z_{ik}$
on its path axes, $k\in L_i$. Thus
$$
 \omega_i\cdot\omega_j=\sum_{k\in L_i\cap L_j}Z_{ik}Z_{jk}
              \quad(ij\in E_*).
$$
There is no need to compare axes of unrelated subtrees.
All coordinate signs are independent fair signs. The squared
coordinates are independent **between vertices**, with Dirichlet
parameters
$$
 \gamma_{ik}=\begin{cases}
  1/2 & k\ne i,\\
  q-(h_i-1)/2 & k=i.
 \end{cases}
$$
In fact given the earlier axes each still unexamined vector is
uniform on the sphere, independent of the vectors used to choose
those axes. The squared first $h_i-1$ coordinates and the residual
squared length have precisely this law by normalizing independent
Gaussians. The last coordinate has the extra fair sign. This
conditional distribution is independent of the earlier choices,
which proves the joint assertion.

## Coefficient of the common function

Each edge $e$ has a nonnegative integer $b_{ei}$ at each
endpoint $i$ other than $o,b$. Take omitted indices to be zero.
For $e=ij\in E_*$ also introduce a nonnegative integer $m_{ek}$
on each common path axis. Write
$$
 n_e=\sum_i b_{ei}+\sum_k m_{ek},\qquad
 B_i=\sum_{e\ni i}b_{ei},\qquad
 M_{ik}=\sum_{e\ni i}m_{ek}.
$$
Require each $M_{ik}$ even and put $L_i^*=\sum_k M_{ik}/2$.
Use $\mathrm B$ for the beta function. The series $H_{jb}(z)$
is the sum over these indices of
$$
 \frac{\prod_e (1/2)_{n_e} z_e^{n_e}}
      {\prod_{ei} b_{ei}!\prod_{ek}m_{ek}!}
 \ 2^{-\sum_{e\in E_*}\sum_i b_{ei}}\,
 \prod_{i\ne o}
       \frac{\prod_{k\in L_i}(\gamma_{ik})_{M_{ik}/2}}{(q)_{L_i^*}}
 \prod_{i\ne o,b}
       \mathrm B(q+L_i^*,1+B_i).                              \tag{5}
$$
All entries in (5) are rational apart from the formal variables,
since $\mathrm B(x,1+B)=B!/(x)_{1+B}$. To obtain unrestricted
series write $m_{ek}=2u_{ek}+\epsilon_{ek}$, using one choice of
binary solution $\epsilon$ at a time. Every factorial and rising
factorial argument now changes by an integer under a unit increment.
This proves the multiple hypergeometric assertion.

Indeed on an edge of $E_*$ expand in powers of
$$
 1-\tfrac12|x_i-x_j|^2=
        \tfrac12(1-R_i)+\tfrac12(1-R_j)
           +\sqrt{R_i R_j}\sum_{k\in L_i\cap L_j}Z_{ik}Z_{jk}.
$$
On a ground edge use $1-R_i$. The binomial expansion gives
$2^{-a_e}(a_e)_{n_e}$ on an edge of $E_*$ and $(a_e)_{n_e}$
otherwise, divided by the individual multinomial factorials.
The sign average gives exactly the parity tests. The Dirichlet
moments give the first product over vertices in (5), and the
remaining eleven radii give its last product. With (4) use
$$
  \Gamma(a_e)(a_e)_{n_e}
     =\sqrt\pi\,(1/2)_{n_e}(1/2+n_e)_{6-p_e},
   \qquad \Gamma(q)=135135\sqrt\pi/128 .
$$
All powers of $\pi$ cancel against the denominator in the
[shifted formula](shift.md#formula). Applying the Euler operators
in (2) therefore gives precisely (3).

## Convergence and a quantitative tail

Taking absolute values before angular integration replaces each
coordinate by its magnitude. The resulting expansion variables
are nonnegative and less than one almost everywhere, since
absolute dot products of the coordinate magnitudes are bounded
by one and equality of two radii is a null event. The absolute
sum is just the original distance product evaluated on the sign
choice with all coordinates positive. That choice has positive
constant conditional probability given the magnitudes. The full
nonnegative position integral bounds its integral times this
probability. This proves absolute convergence of the expansion
for each contributing monomial. The undifferentiated series
without a physical numerator also converge on the closed
polydisk. For example their distance exponents are all $1/2$.
The following argument gives the required local integrability
on the ball even without scale balance. Eliminate a free point
of incident degree at most three. By Hölder with exponent the
number of its neighbours, the integral is uniformly bounded by
the largest integral of a distance power of order at most three
over a ball of radius two in dimension fifteen. Repeat down to
the unit-radius point and ground.

Here is an effective bound after angular averaging. Truncate at
$n_e<M$ for all edges, $M\ge1$. Use $\eta=1/4$. In (4) denote by
$I(a)$ the full integral with all position normalizations included.
For each nonzero physical monomial, choose paths from the ground
to all twelve leaders $b$. For $e$ and an edge $f$ on that path,
write $a'=a+\eta\mathbf1_e-\eta\mathbf1_f$. A bound for the
omitted part of $I(a)$ in its positive series is
$$
 \sum_b\sum_e 2^\eta\left(\frac{a_e+\eta}{a_e+\eta+M}\right)^\eta
 \sum_{f\text{ on path to }b}
       \frac{\prod_i\Gamma(a_i)}{\prod_i\Gamma(a'_i)} I(a').      \tag{6}
$$
Each $I(a')$ can be replaced by the terminating
[Riesz bound](riesz_mesh.md). For the signed sum apply (6)
with the absolute numerator coefficients and the prefactors in
the shifted formula. No estimate of cancellation is required.

To prove (6), increase $a_e$ by $\eta$ in the series on that
ball. Retained parity terms are positive. The ratio of rising
factorials for $n\ge M$ is bounded by
$$
 \frac{(a_e)_n}{(a_e+\eta)_n}
 \le \exp\left(-\sum_{j=0}^{M-1}\frac{\eta}{a_e+\eta+j}\right)
 \le\left(\frac{a_e+\eta}{a_e+\eta+M}\right)^\eta .
$$
The additional cost on a nonground edge is $2^\eta$. Since
the path spans unit distance, the sum of its edge distances
raised to $2\eta$ is at least one. Multiplication by this sum
gives the stated compensation at $f$ before applying (4)
backwards. This argument also proves integrability on the ball
at the increased exponent, justifying its expansion.

For completeness the shifted integrals converge by a strict
test. For any nonempty proper edge subset $S$, send just those
log conductances along their positive indicator ray. By the
[Riesz proof](riesz_mesh.md#why-a-simultaneous-choice-exists)
the maximum number of edges of $S$ in a tree times $q$ exceeds
$a(S)$, by at least $1/2$ since all powers are half-integral.
The shift loses at most $1/4$, and all powers remain positive.
Order any log vector in decreasing entries. A greedy spanning tree
attains **all** the nested prefix maxima by adding each edge
unless it closes a cycle. Resolve the vector into its minimum
constant plus the successive nonnegative gaps times prefix
indicators. The strict ray condition follows in every nonconstant
direction, hence coercivity with a linear lower bound on a section.
This gives integrability and proves (6).

## Discrete bounds across the census

For fixed ground the number of radial indices at $b$ is
$36-\deg(o)-\deg(b)$. In each connected residual component
a pivot costs one angular index for every current edge. Recurse
on the components after deleting that pivot. At each common
axis the binary equations are precisely even incidence, giving
$e-v+1$ free bits for a component with $v$ vertices and $e$
edges. The [program](ball_horn.py) minimizes the angular count
over pivots, using fewer free bits and then smaller depth to
break ties. It minimizes the worst combined count over grounds
and checks all parity dimensions by a second, binary elimination.
Each [row](ball_horn.json) gives the shifted graph index, worst
count, free bits, maximum path length, ground, angular count and
parent list in vertex order. The ground has parent $-1$.

| Worst number of indices | 67 | 68 | 69 | 70 | 71 | 72 | 73 | 74 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rows | 17 | 85 | 47 | 329 | 487 | 192 | 120 | 16 |

There are six to eight parity bits. Counting every leader and
parity choice even if a particular operator vanishes gives
2,034,432 series shared across all monomials and all three powers.
Here the individual terms and the tail algorithm are specified
by finite operations. The very high number of mixed derivatives
in (2) is a limitation for actual arithmetic.

~~~sh
python3 -B shift.py --rows /tmp/shifted.jsonl | cmp - shift.json
python3 -B ball_horn.py /tmp/shifted.jsonl | cmp - ball_horn.json
~~~
