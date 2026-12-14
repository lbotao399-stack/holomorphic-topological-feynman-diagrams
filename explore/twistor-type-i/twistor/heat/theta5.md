# The first curvature coefficient and the five-site theta

In [the graph theorem](all_uv.md) take $k=1$ and open lines.
One can sum the placements of the heat mark in a single
projective integral, even with individual holomorphic derivatives
on the flags. For the theta with five sites this gives finite
rational answers for every choice of disks, with two arbitrary
moving trivalent multipliers. We give the geometric coefficient
in the [ordered convention](theta6.md#edge-and-slot-order),
before colour, couplings, Wick permutation and symmetry factors.

Use paths in nondecreasing length from $A$ to $B$, three
interior sites in path order. At every site use the complete
multiplier including its scalar factors. Denote holomorphic
jet covectors by $k_1,k_2,k_3,k_B$ in this order, at fixed
$A$. Use relative exterior generators in that order, leaving
the common generator triple $\Theta$ of $A$ last. Write
$[u,v,w]=\det(u,v,w)$ and let an entry $\Theta$ in the
determinant mean the resulting linear form in the three
generators. Two further antiholomorphic degrees are supplied
by the exterior slots. With no disks the results are
$$
\begin{array}{c|l}
\text{path lengths}&
\text{geometric sum multiplied by }288\pi^6\\ \hline
1,1,4&0\\
1,2,3&-[k_1,k_2,k_3]\,[k_1,k_B+(k_2+2k_3)/3,\Theta]\\
2,2,2& [k_1,k_2,k_3]\,[k_1+k_2+k_3,k_B,\Theta] .
\end{array}                                                            \tag{1}
$$
For instance the $2,2,2$ answer vanishes after integration by
parts with identical commuting endpoint coefficients. The last
bracket becomes $-[k_A,k_B,\Theta]$. The constant determinant
tensor and metric contraction at the centre are parallel. Thus
the derivative sum rule holds for the integrated expression,
using pure covariant jets, equal there to pure coordinate jets
since the metric connections and their holomorphic jets vanish
at that point.

## All open graphs at curvature order one

Use a directed step from input $w$ to output $z$ with barred
difference $s=\bar z-\bar w$, midpoint $p=(z+w)/2$ and time $t$.
For this paragraph use the density in ordinary $dt$, so the
Gaussian-free kernels are the volume on the exterior difference
for the mark, and its contraction by $s/t$ for an ordinary line.
At the required relative order two the full exterior calculation
is as follows. On each edge make the formal substitution
$$
    \theta_v-\theta_u\ \longmapsto\
           \theta_v-\theta_u+\xi\,\phi_e\Theta,
       \qquad \phi_e=-p\cdot s ,                                       \tag{2}
$$
and retain only first order in the commuting parameter $\xi$.
Use the uncorrected Gaussians. Holomorphic derivatives on
individual edges apply to both the Gaussian and its shift
before identifying positions at the sites.

To prove (2), only a term supplying a common generator can
survive by [the exterior count](all_uv.md#rank-of-the-curvature-terms).
For open lines the diagonal first heat correction is scalar.
Therefore the only relevant term of exterior transport is the
matrix $C$ there. Its action in the difference is precisely the
shift in (2) plus $-\xi s (p\cdot\Theta)$, since any replacement
by a difference instead of a common generator is killed. In an
ordinary contraction the latter shift gives zero, by the repeated
$s$. The derivative of the transport inside $h$ is a multiple of
the unshifted contraction as proved there. For the mark the
extra shift would put $\iota_s$ on its volume. Then all factors
annihilate the common vector of relative barred positions, so
their top relative exterior coefficient is zero. All these
identities hold under additional holomorphic endpoint derivatives,
since the barred directions remain fixed.

To compare marks use the shifted volumes $V_e$ and contractions
$P_e=\iota_{s_e/t_e}V_e$. Write $W_i=V_i\prod_{e\ne i}P_e$.
Contract the full product by the relative barred positions
taking $A$ as zero, annihilating $\Theta$. This gives
$t_i\prod_e P_e$. At first order in $\xi$ the relative degree
of $W_i$ is top, on which contraction by a generic nonzero
vector is injective. Thus $[\xi]W_i/t_i$ is independent of $i$.
The same identity holds when the $\phi_e$ are independent formal
scalars. Multiplying by the common Gaussians therefore preserves
the identity even with separate holomorphic derivatives at each
edge end. This argument assumes at least two vertices as
automatic here for a graph with a cycle.

The time density after Gaussian integration and division by
the marked time is homogeneous of degree minus the edge count.
Indeed (5)–(7) of [the short-time proof](all_uv.md) give total
weight zero with the ordinary time measures after keeping the
specified Taylor and curvature terms. The faces with marked
time one and all other times at most one hence join to the
whole positive projective orthant, once for each geometric
point with a unique largest time. Concretely the common
integrand in logarithmic measure is multiplied by $\prod t_i$,
and fixing any one logarithm gives the same absolute Jacobian
on changing this section. Thus for the rational calculations
below it suffices to use the common integrand. Absolute convergence
holds separately in the original mark sectors by the graph
theorem.

## Exterior coefficients on the three paths

Divide $W_i$ by $t_i$ as above, extracting $1/\prod_e t_e$.
Use $\bar z_A=0$, $\bar z_B=Z$, and write $b_1,b_2,b_3$ for
the three barred interior positions in path order. The remaining
coefficient of the ordered relative volume at first order is
$$
                 \sum_{j=1}^3 J_j(b,Z,\Theta)\sum_{e\in j}\phi_e .      \tag{3}
$$
For $1,1,4$ all $J_j=0$. For $1,2,3$ put
$$
 D=[b_1,Z,\Theta][b_2,b_3,Z],\qquad (J_1,J_2,J_3)=(D,-D,0).
$$
For $2,2,2$ put
$$
 \begin{aligned}
 P&=[b_1,b_3,Z][b_2,Z,\Theta],\qquad
 Q=[b_1,b_2,Z][b_3,Z,\Theta],\\
 (J_1,J_2,J_3)&=(P-Q,-P,Q).
 \end{aligned}
$$

Here are the signs. Use the mark on the last edge of the first
path. Change the interior relative generators by the cumulative
shifts along their path. Each path then sees an endpoint triple
$T_j=T+\xi\Theta\sum_{e\in j}\phi_e$ where $T$ is the relative
triple of $B$. On a two-step ordinary path with barred interior
position $b$, extracting the interior generators first leaves
$[b,Z,T_j]$. On a three-step ordinary path the corresponding
scalar is $[b,b',Z]$ by the
[six-site extraction](theta6.md#reduction-of-the-exterior-polynomial).
A longer ordinary path has fewer generators than its interior
volume and gives zero. In $1,2,3$ the marked first volume crosses
one odd interior triple and a group of six, giving a minus.
It sets the common endpoint variable by $T_1=0$ in all
remaining factors, so the result is $-D$ times the second
shift minus the first.

For $2,2,2$ the first path after interior extraction gives
**minus** the contraction by $b_1$ on the volume of $T_1$.
Indeed for interior triple $X$ the last volume is on $T_1-X$,
with top $X$ coefficient $-1$, and sets $X=T_1$ in the
preceding two-form. A second minus arises moving the third
interior triple past the remaining one-form of path two.
Put $T_1$ first as endpoint variable. Only one of the last
two one-forms can use its relative shift. If the second path
uses it, the common generator crosses the third one-form and
gives $-P$. If the third uses it, the coefficient is $Q$.
This proves (3).

## Gaussian calculation with disks

Let path $j$ have $n_j$ edges of times $t_{ja}$, sum $S_j$,
fractions $y_{ja}=t_{ja}/S_j$. Write
$$
 x_j=\frac{1/S_j}{\sum_i 1/S_i},\qquad
 Y_{jl}=\sum_{a\le l} y_{ja}.
$$
Take the projective section $\sum_i1/S_i=1$ so $S_j=1/x_j$.
Write $k_{jl}$ for the covector at the $l$th interior site of
path $j$ (the same three labels as in (1)). Define
$$
 \begin{aligned}
 m_j&=\sum_{l<n_j}Y_{jl} k_{jl},&
 H&=k_B+\sum_j m_j,\\
 w_{ja}&=\sum_{a\le l<n_j}k_{jl}-m_j+x_j H,& Z&=2H .
 \end{aligned}                                                         \tag{4}
$$
Here $Z$ now denotes the mean of the barred endpoint variable
in (3). Write $\sigma_{ja}$ for the barred step differences.
The means of these are $2t_{ja} w_{ja}$, by
[the path mean calculation](theta6.md#reduction-of-the-exterior-polynomial).
Equivalently each interior position has a part $Y_{jl}$ times
the endpoint plus a centred bridge variable. Before inserting
the holomorphic Taylor exponential the bridges are mutually
independent and independent of the endpoint. This follows by
substituting the linear interpolation in the quadratic form.
On each bridge the step covariance between a holomorphic and
antiholomorphic displacement is
$2S_j(\delta_{ac} y_{ja}-y_{ja}y_{jc})$ times the identity
in coordinates, by conditioning independent steps on zero sum.
The endpoint covariance is two on our section.

Under the substitution of the means each $J_i$ in (3) becomes
$$
       L J_i(k,Z,\Theta),\qquad
       L=\prod_j(2S_j)^{n_j-1}\prod_{j,a} y_{ja}.                      \tag{5}
$$
Indeed on a two-step path the first barred displacement modulo
$Z$ has mean $2S_j y_{j1}y_{j2}k_{j1}$. With two interior
sites the determinant of the bridge covariance matrix is
$(2S_j)^2 y_{j1}y_{j2}y_{j3}$, by the same step formula.
Every bracket in (3) contains $Z$.

At each chosen disk $d=(j,l)$ put the vector $U_d$ first, then
the flag towards $A$, then the one towards $B$. As in
[the six-site rule](theta6.md#all-derivative-inserts) the
half-difference of flag derivatives, positive on the next
line, gives the multiplier
$$
 f_d=\tfrac12 U_d(w_{jl}+w_{j,l+1}).
$$
Before taking means this is
$U_d(\sigma_{jl}/t_{jl}+\sigma_{j,l+1}/t_{j,l+1})/4$.
There is an additional term from differentiating the shift
in (2), computed below. The sets of chosen disks may be empty.
The identities use formal holomorphic jet covectors, so each
formula specifies a differential operator on the full smooth
multipliers prior to imposing any momentum relation.

Since $\sum J_i=0$, one may add $z_B\cdot Z/2$ to the sum of
the shifts on each path in (3), at the common positions.
When taking flag derivatives one must differentiate the original
individual shifts **first**. The adjusted sum for a path of
length one is zero. For length three $J_i=0$. Thus only paths
$i$ of length two need to be treated. Put
$$
 a=y_{i1},\quad b=y_{i2},\quad q_i=2ab/x_i,\quad
 R_i=q_i k_{i1}.
$$
Writing $z$ for the point at $B$ and $u$ for the interior
displacement from its linear interpolation, the adjusted shift
is $(z\cdot\bar u-u\cdot\bar z)/2$. The tilted means of
$\bar z,\bar u$ are $Z,R_i$ respectively, and their original
covariances are $2,q_i$. Hence multiplication by the adjusted
shift acts on the polynomial of barred positions by the
derivation
$$
           Z\longmapsto R_i,\qquad R_i\longmapsto-q_i Z/2,              \tag{6}
$$
killing all other centred bridge variables. Indeed one
holomorphic variable pairs with one barred factor. There is
no internal pairing in the shift itself. On (5) only the first
operation matters, since replacing the interior barred bridge
by $Z$ gives a repeated entry. Thus take the directional
derivative in $Z$ with $k$ fixed.

On a disk $d=(j,l)$ the first operation in (6) contributes
$x_j U_d(R_i)/2$ by the endpoint part of the steps. If $j=i$
the second adds $(a-b)U_d(Z)/4$, since the bridge parts on
the two steps are opposite. Differentiating the shift on the
two incident flags instead of a Gaussian gives a further
$U_d(\sigma_{i1}-\sigma_{i2})/4=U_d(R_i)/2+(a-b)U_d(Z)/4$
at the means. For $j\ne i$ there is no such derivative on
this shift. The total replacement of the single disk factor
for path $i$ is therefore
$$
     g_{id}=\tfrac12 U_d\big((x_j+\delta_{ij}) R_i
                               +\delta_{ij}(a-b) Z\big).                \tag{7}
$$
There are no terms with two replacements. The original shift
is affine in holomorphic positions, and additional holomorphic
derivatives on a Gaussian multiplier do not change its barred
factor.

## Finite rational moments

Let $\mathcal D$ be the chosen set of disks. In $J_i$ substitute
$k,Z,\Theta$ as in (5). The answer including its sign is
$$
 \frac1{8\pi^6}\int
       \prod_j x_j^{3-n_j}
       \sum_{i:n_i=2}
       \left(
       (\partial_{Z,R_i}J_i)\prod_{d\in\mathcal D}f_d+
       J_i\sum_{d\in\mathcal D}g_{id}
                      \prod_{d'\in\mathcal D\setminus\{d\}} f_{d'}
       \right)\,dx\,\prod_jdy_j .                                    \tag{8}
$$
All simplex measures here are ordinary, omitting the last
coordinate. The $1,1,4$ answer is zero before using (8).
For the other two shapes the only possible denominator of an
individual summand is $x_i$ with $n_i=2$, cancelled by the
measure. Replace every simplex monomial with exponents
$r_1,\ldots,r_s$ by
$\prod r_i!/(s-1+\sum r_i)!$. This gives a finite rational
evaluation in the stated units at all choices of input jets.

For normalization the Gaussian mass is
$(2\pi)^{-6}(S_1S_2+S_2S_3+S_3S_1)^{-3}$, by convolution.
In logarithmic measure the line denominators from (3) cancel
against $\prod t_e$. On introducing the three path sums and
fractions, each logarithmic path volume gives $dS_j/S_j$ times
$dy_j/\prod_a y_{ja}$. The fractions cancel against (5).
Inverting the sums and taking the projective section in (4)
converts the remaining logarithmic measure to
$dx/(x_1x_2x_3)$. The denominator in the mass now uses
$S_1S_2S_3$, giving exactly (8).

For the first nonzero row of (1), only $i=2$ contributes
and $\partial_{Z,R_i}J_i=-q_i[k_1,Z,\Theta][k_2,k_3,k_1]$.
After the factor $1/x_i$ the $x$ integral is $1/12$.
The two-step factor $ab$ integrates to $1/6$ and the
three-step simplex has area $1/2$ with mean cumulative
fractions $1/3,2/3$. Substitution gives the displayed
coefficient. For the last row the three derivatives are
$$
        \partial_{Z,R_i}J_i
              =q_i[k_1,k_2,k_3]\,[k_i,Z,\Theta].
$$
For $i=1$ this follows by expanding $Z$ in the basis
$k_1,k_2,k_3$ and cancelling the two terms in $k_1$.
For $i=2,3$ differentiate the first determinant in $P,Q$,
respectively. The $x$ integral after $1/x_i$ is $1/24$.
Each $ab$ again gives $1/6$, and the other paths have
mean cumulative fraction $1/2$. In the sum the bracket
of $\sum k_i$ with itself drops out. This proves (1).

## Checks

The [calculation](theta5.py) expands the thirteen remaining
exterior generators after evaluating the common triple on
a test vector times one generator. It checks every choice of
shifted edge and heat edge independently, on all three shapes.
A second calculation of the Gaussian symbols uses the inverse
grounded Laplacian on four sites before any path reduction.
For each edge the midpoint in (2) is paired by differentiating
the whole polynomial of barred coordinates. The directional
derivative after separating the divergence of the barred step
is computed by eight exact forward differences, since the two
determinants have total degree five and at most three disks
remain. All eight disk choices are compared at unequal rational
times with (6)–(8). The [receipt](theta5.json) gives the
integrated coefficients in units of $\pi^{-6}$, mask bit zero
for the first interior disk and so on, and the pointwise
Gaussian checks divided by $L$ of (5), before scalar mass
and time denominators.

~~~sh
python3 -B theta5.py | cmp - theta5.json
~~~
