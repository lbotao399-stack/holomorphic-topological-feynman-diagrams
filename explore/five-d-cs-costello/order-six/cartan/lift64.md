# Six simultaneous integrations on the symmetric disk

For disk 1153, the only member of [class 2135](signs.md),
the orientation moves corner 1 away from 0. We reconstruct its
full signed numerator from **five integer polynomials** with
$4973,2771,3274,3274,3487$ terms. Six of its seventeen projective
variables can be integrated with at most six successive algebraic
one-forms. The resulting density takes both signs. Below we
give a two-parameter negative family and a positive example.

## Three centres

Use the [chord convention](../planar/triangle/README.md#disk-formula).
The core vertices are $u_0,u_1,u_2=4,5,8$ in that order.
They form a triangle, with each $u_i$ also joined to corner $i$.
The three further vertices have neighbour lists $(i,j,u_j,u_i)$
with the following indices.

| Centre | $(i,j)$ |
|---:|:---|
| 3 | $(1,0)$ |
| 7 | $(1,2)$ |
| 6 | $(0,2)$ |

Use [rectangular coordinates](rectangle.md) at each centre.
Thus the four lengths are $S r_k$, with $S=\sum r_k$ and
$$
 a=r_1 r_3,\quad b=r_2 r_4,\quad z=r_1r_2,\quad w=r_1r_4.
$$
After simultaneous elimination let $h_{ij}$ be the effective
length between $u_i,u_j$ and $B_{ij}$ the one from $u_i$ to
corner $j$. Thus $a=B_{ji}, b=B_{ij}$. The new grounded
matrix $M$ has off-diagonal entries $-h_{ij}$ and diagonal
entries $d_i$ determined by $M\mathbf1=B\mathbf1$. Put
$\delta=\det M$. The original determinant is
$U=\delta\prod S^2$, with the product over the three centres.
Write $w_{ij}=w, w_{ji}=ab/w$. The full domain in positive
variables is given by
$$
            z_{ij}>ab/h_{ij},\qquad
            \sum_{j\ne i}w_{ij}<B_{ii}.                         \tag{1}
$$
Indeed subtract the side increments from each effective weight.
On the core triangle each side receives $ab/z$ and on the
three direct spokes each receives two increments. The exterior
side has no weight. The transformation from effective totals
to the six direct lengths has unit Jacobian at fixed stars.

Use the numerator $P$ equal to the original scalar density
times $8\pi^3 U^{15/2}$. Then the exact formula is
$$
 \frac{P}{\prod S^8}
      =C+D w_{10}+ E z_{12} w_{12}/B_{12}+ F z_{12}+ G w_{12}
      =:L .                                                     \tag{2}
$$
Here $C,D,E,F,G$ depend only on $B,h$. The density in the
new variables is
$$
 \frac{L}{8\pi^3\delta^{15/2}}
     \prod_{(i,j)}\frac{d\log z_{ij}\,d\log w_{ij}}{S_{ij}^3}     \tag{3}
$$
against radial volume on the twelve effective lengths. This
uses the three independent spoke Jacobians $S^4$.

To see the restriction in (2), use the triangular frames
in the [one-centre proof](rectangle.md#the-polynomial) simultaneously.
The three centres are independent, so all their mixed blocks
with the common core have the same formulas as before. An
additional mixed curvature entry between centres $s,t$ is,
up to the same constant and sign, $S_s S_t\,d\lambda_s^t
M^{-1}\wedge d\lambda_t$ after removing the two factors
$1/S_s,1/S_t$. Here $\lambda=r/S$ and the entries used in
this block are those at the core neighbours. Thus each centre
still supplies at least one $d\lambda$ in its curvature row and
at least one in its two position rows. Extra pairs in the core
block vanish as there are only three independent $d\lambda$'s
at each centre. Taking both log variables gives the same
$S^{-3}$ as in the one-centre calculation.

The motion differential occurs just once. If taken at a centre,
one additional factor $r_1 r_k$ can occur there. At centre 6
there is no such term. At centre 3 the motion is parallel to
the first two neighbours' line. Hence both remaining
$d\lambda$ factors can use only indices 3 and 4, one from
the position and one from the curvature. The corresponding
$r_1\,dS\wedge dr_3\wedge dr_4$ and its radial contraction
can only yield $r_1 r_3$ or $r_1 r_4$, since the omitted
coordinate differentiates $a$ or $b$. Absorb $r_1r_3=a$ into
$C$. Centre 7 admits all four possibilities. This proves (2).

## Six integrations and strict signs

First integrate each $z$ from $ab/h_{ij}$ to infinity using
the [two primitives](rectangle.md#integrating-the-two-variables).
Each resulting factor is an algebraic one-form in $w$ times
at most one arctangent. The radicals needed are
$\sqrt w,\sqrt{(w+a)(w+b)}$. Reversal $w\mapsto ab/w$
preserves their field.

Index cyclically modulo three. Set $x_i=w_{i,i+1}$,
$A_i=B_{ii}$ and $k_i=B_{i,i+1}B_{i+1,i}$. Put
$f_i(t)=A_i-k_{i-1}/t$. The conditions are $0<x_i<f_i(x_{i-1})$.
For $x=x_0$ in $(0,A_0)$ let $g=f_0^{-1}(x)$. The nested
ranges are
$$
       g<A_2,\qquad f_2^{-1}(g)<x_1<f_1(x),\qquad
                       g<x_2<f_2(x_1).                        \tag{4}
$$
Retain precisely those $x$ with the $x_1$ interval nonempty.
Its endpoints solve a quadratic after clearing denominators.
Indeed at the possible endpoint $g=A_2$ the lower $x_1$
bound tends to infinity and near zero the upper one is
negative. All retained closures have each $x_i$ bounded
above and away from zero by (1).

For the inner integral, subtract the primitive at $g$ from
its value at $f_2(x_1)$. With the former term the $x_1$
primitive is evaluated at each of its two endpoints. With the
latter term take an $x_1$ primitive with the $f_2(x_1)$
factor already inserted. On each interval choose basepoints
at its left endpoint and the induced endpoints for $x_1,x_2$,
where both choices agree. By pullback and the shuffle product
this yields iterated integrals in $x$ of length at most six.
An arctangent starts with its endpoint constant and requires
one extra algebraic letter. In each term the three maps for
$x_0,x_1,x_2$ form a chain of two adjacent fractional linear
relations $x_i=f_i(x_{i-1})$, omitting one of the three cycle
relations. Their simultaneous radical cover has degree at most
64. Each map gives at most four branch values, and at each
of the two joins the predecessor's zero is the successor's
pole. Hence there are at most ten branch values, with inertia
at most two. Riemann–Hurwitz gives genus at most 97 per term.
All paths in (4) stay on positive branches.

To see the negative family take $B_{ii}=p>2$, all off-diagonal
$B_{ij}=1$ and all $h_{ij}=q>0$. The five polynomials below
specialize to
$$
 \begin{aligned}
 &(C,D,E,F,G)=
 -(p^2+2p+3)(p-1)(p+3q+2)^2(q+1)^4(p+2)^4\,\times{}\\
 &\hspace{45mm}(p-1,0,p+3q+2,p+3q+2,p-1).
 \end{aligned}
$$
All $w=1$ are feasible. For a positive case take
$$
 B=\begin{pmatrix}5&2&2\\1&6&4\\1&4&6\end{pmatrix},
 \qquad (h_{01},h_{12},h_{02})=(1,2,1).
$$
Here $w_{ij}=B_{ij}$ is feasible. Now
$$
 (C,D,E,F,G)=295936(16944438,-1688797,112936,112936,14117).
$$
As $w_{10}<6$, we have $L>C+6D=2015814230016$.
In both cases the sign holds throughout each fibre, hence
survives all six integrations. These examples give no sign
claim on the full eleven-dimensional remaining period.

## Bounding the interpolation space

First $P$ is an integer polynomial of degree 27. Use the
[determinant pole bound](poles.md#a-local-bound-valid-at-every-even-loop-number)
with the motion column marked. As in the
[edge estimate](edge_poles.md#the-polynomial-with-the-insertion-length-removed),
a section omitting an arbitrary length $t_s$ gives a factor
$U^5/t_s$ times a sum over curvature six-sets. Each summand
uses an incidence determinant, three inverse-metric pairings
of incidence columns and a holomorphic determinant with the
motion and eleven ordinary columns. The motion here is linear
in the three lengths incident to corner 1. All denominators
before cancellation are products of primitive integer polynomials,
since $U$ has coefficients one on grounded trees. The pole
bound and section independence therefore give integer coefficients.

The coefficients in (2) are themselves integer polynomials
in $B,h$. Indeed the frame calculation uses only $\delta$
in denominators apart from powers of $S$, with $S^{-3}$
already extracted in (3). To see integrality, take independent
$x=r_1,y=r_2$ at each centre, setting $r_3=a/x,r_4=b/y$.
The original $P$ is an integer Laurent polynomial in these
variables with coefficients in $\mathbb Z[B,h]$. The factors
$S=x+y+a/x+b/y$ are primitive over this coefficient ring.
By Gauss's lemma (2) is integral as a Laurent polynomial, and
the two terms with $w$ have just an extra factor $b$ to
remove. This division preserves integrality because $b$ is
a variable and $\delta$ is coprime to it. Homogeneity gives
degree 15 for $C$ and 14 for the other four.

Together the three $h$ variables have degree at most eight
in each coefficient. Hold the stars fixed and scale the three
direct triangle lengths by $R$ tending to infinity. The three
incidences have rank two, so $U$ has degree two in $R$.
Omit one triangle differential. Then $U^5/t_s$ grows at
most as $R^9$. Each other triangle differential used in
a pairing gives a factor bounded by a constant times $1/R$
per affected pair, by the inverse block estimate in
[the edge proof](edge_poles.md#a-degree-bound-for-every-subset).
In an ordinary column its potential difference also has
this bound by the same inverse block, since the forcing
is fixed. The motion column stays fixed. The two remaining
triangle differentials therefore gain at least one power
in all. Translation by the star increments does not change
the top homogeneous part in $h$, and the five Laurent monomials
in (2) are independent. This proves the joint bound.

## Independent diagonal variables

Now free the three $d_i$. For each of $C,D,E,F,G$ write $H$
for that coefficient in physical variables. For $M$ with
independent diagonal and off-diagonal $-h_{ij}$ put
$$
 v=M^{-1}B\mathbf1,\quad V=\operatorname{diag}(v),\quad
 \widehat H=\delta^2
   \frac{H(VB,(v_i v_j h_{ij})_{i<j})}{\prod_i v_i^{p_i}}.       \tag{5}
$$
The normalized matrix $VMV$ indeed has row sums $VB\mathbf1$.
Use the following weights $p$ for the three core vertices and
$\beta$ for the exterior ones.

| Coefficient | $p$ | $\beta$ |
|---|---|---|
| $C$ | $(7,7,7)$ | $(2,4,3)$ |
| $D,G$ | $(7,6,7)$ | $(2,3,3)$ |
| $E$ | $(7,7,7)$ | $(2,2,3)$ |
| $F$ | $(7,7,7)$ | $(2,3,2)$ |

Under $M\mapsto RMR$, $B\mapsto RBL$ for independent positive
diagonal $R,L$, the weights of $\widehat H$ are $p_i+4$ on
$R$ and $\beta_j$ on $L$. The first follows immediately
from $v\mapsto R^{-1}v$ at $L=I$. For the second, extend
the exterior multipliers in $L$ harmonically on the normalized
graph. At core $i$ the extension is
$(M^{-1}BL\mathbf1)_i/v_i$. Harmonic rescaling acts on each
star by multiplying $S$ by the extension at the centre and
each $r_k$ by the extension at the corresponding neighbour.
It thus acts on all effective weights by the two endpoint
multipliers, giving exactly the normalized graph for $BL$.

By [projective covariance](../planar/triangle/disk_marginal.md#projective-covariance)
and the factor $U^{15/2}$, $P$ has weight $12-\deg i$ at
each interior vertex and weights $(2,4,3)$ at the corners.
Here each centre has degree four and each core degree five.
Dividing by $\prod S^8$ removes the centre weights. Removing
the relevant product of two $r$'s in (2) yields the table.
This proves the transformation for $L$ on a positive open
set, and hence as rational functions.

In fact (5) is polynomial over the integers. For a term of
degree $n$ with $k$ copies of $h$ the possible power of
$\delta$ in the denominator is
$n+k-\sum p_i-2\le0$ since $k\le8$. The remaining possible
denominator factors are
$(\operatorname{adj} M\,B\mathbf1)_i$. Each is irreducible,
being linear in $B$ and primitive by the coprime cofactors
in the corresponding row. None is homogeneous under the
independent column scalings of $B$. Yet a reduced denominator
of (5) must be homogeneous by uniqueness of reduced fractions,
and so must each factor by comparing largest and smallest
degrees in each column. Thus none survives. All factors
removed are primitive over the integers.

## Exact reconstruction and height check

Set $h_{ij}=1$ and the last row of $B$ to one. The weights
determine every missing exponent uniquely. The last-row
exponents complete the $\beta_j$. If the remaining core
weights after removing $B$ and powers of $d$ are $a_i$,
then the exponent of $h_{ij}$ is $(a_i+a_j-a_k)/2$ for
the other index $k$. Each $d_i$ has degree at most five.
Take $d_i=3,\ldots,8$. For column $j$ take the first two
entries $1+i,1+l$ with $i,l\ge0$ and $i+l\le2,4,3$
respectively. This gives $6^3\cdot6\cdot15\cdot10=194400$
settings. All six interpolation matrices are inverted exactly.

On the normalized graph sample (2) with $r_1=r_2=1$
at each centre. Next change centre 3 to $(1,2)$, then
separately centre 7 to $(2,1),(1,2),(1,3)$ from baseline.
Subtract baseline to recover the four nonconstant terms.
The three differences at centre 7 are in the basis
$r_1^2,r_1r_2,r_1/r_2$. For the two $w$ terms one divides
by the appropriate $b$ of the normalized graph, so after
multiplication by the common $\delta^2/\prod v_i^7$ the
division uses just $B_{10},B_{12}$ of the unnormalized graph.

Some direct lengths in this grid can be negative. To bound
the samples, $M^{-1}$ is nonnegative with row sums at most one
by diagonal dominance. Hence $3/8\le v_i\le12$ and
$0<\delta\le512$. The normalized $B$ has entries at most
60. Thus $S\le126$, every length has absolute value at most
8000, and the last chord $(7,8)$ used for the section has
length at least $1/3$. The harmonic positions are still
barycentric, first on the effective graph and then at the
centres by their convex combinations. Every pairing of
incidences by the full inverse has absolute value below 30.
Indeed the centre residual part contributes at most one.
The remaining core incidence after substitution has one-norm
at most two, with inverse $V^{-1}M^{-1}V^{-1}$.

Each ordinary column has Euclidean norm at most two and the
motion column norm is at most 24000. Each incidence determinant
is zero or a unit. Hadamard's inequality and fifteen pairings
per curvature set bound (5) at every grid point by
$$
  3\binom{17}{6}\cdot15\cdot30^3\cdot2^{11}\cdot24000
       \cdot512^7\cdot126^6\cdot12^9\cdot50 .
$$
Indeed $U^5$ contributes $(\delta\prod v_i^2)^5\prod S^{10}$
before dividing by $\prod S^8$. The five-sample linear solve
costs at most 50 in maximum norm including division by the
unnormalized $B$ entries, which are at least one. In detail,
for samples bounded by one the $w_{10}$ contribution at
baseline is bounded by 4 and the three centre-7 contributions
by $11,11,18$ respectively, giving a constant at most 45.

The reconstructed integer polynomials divide exactly by
$\delta^2$, leaving the following data. For physical evaluation
set $d_i=\sum_j B_{ij}+\sum_{j\ne i}h_{ij}$ in these quotients.

| Term | Count | Minimum | Maximum | Sum of absolute coefficients |
|---|---:|---:|---:|---:|
| $C$ | 4973 | −73 | 62 | 31986 |
| $D$ | 2771 | −49 | 56 | 15448 |
| $E$ | 3274 | −53 | 38 | 13532 |
| $F$ | 3274 | −53 | 38 | 13532 |
| $G$ | 3487 | −35 | 46 | 15148 |

The [replay](lift64.py) uses the [modular chord contraction](lift64.cpp)
and the Pfaffian evaluation from [values.cpp](../color-spans/values.cpp)
with the motion column inserted and $U^5/t_s$ as scale.
The latter convention uses the negative of both the ordinary
and motion rows of the [direct expansion](../planar/triangle/moving_sign.py),
so the twelve row signs cancel. The eight distinct primes give
identical centred interpolation coefficients. Each proposed
grid value before division is bounded by the last table column
times $5^{\sum\beta_j}8^{n-\sum\beta_j}512^2$. The sum of this
bound and the original bound is below the product of the
eight primes. Thus every grid equality holds over the integers.
The degree and weight argument then proves (2) with exactly
the reconstructed coefficients. The [receipt](lift64.json)
includes hashes of the prime grids and of the five quotient
polynomials, three direct chord controls, and the two sign tests.

Run from this directory with Python, NumPy, SymPy, python-flint and
a C++17 compiler. The optional directory argument caches the
eight raw grids. Omit it for a fresh calculation.

~~~sh
python3 lift64.py | diff -u lift64.json -
~~~
