# A scalar equation in the physical terminal voltage

The [two remaining ratios](chains5.md) on marked five-loop
cores 1 and 2 can be included by finite differential equations
in the terminal voltages. For each of the 62 marked terms
we give a construction of a scalar linear equation over
algebraic rational functions of **one physical voltage** $f$.
The initial data are values on fixed voltage slices. We
give a way of computing the slices with the previous logarithmic
systems and a convergent formula for the full integral with
explicit truncation bounds. The method uses the physical
determinant throughout. It is independent of the
[auxiliary deformation](recurrence.md).

The construction is finite but can require large linear
systems. We have not formed the scalar operators or evaluated
the physical initial values for the 62 numerators. The last
section evaluates an auxiliary positive test in the same
coordinates.

## Four orders and three paths on each exterior

Keep $h=1$ on the [seven-edge exterior](diagonal5.md#coordinates-and-marks).
Drive unit current into vertex 6 and out at 7, with 7 grounded.
The inverse grounded Laplacian restricted to the terminals is
$H$ by the Schur complement. Its last column gives the voltages
$g,f,1$ at $2,2+k,6$ respectively on core $k=1,2$.
Every vertex other than 6 and 7 has voltage strictly between
zero and one by harmonic averaging and connectivity. In this
section work with the original seven resistances before any
star transformation.

Order the four internal voltages increasingly. Orient all
edges from higher to lower potential. At each internal vertex
there is an entering and a leaving edge. Conversely if this
condition holds then each edge is on a directed path from
6 to 7 by strict ordering. A positive combination of the
path flows gives positive currents. Positive voltage drops
divided by these currents give resistances realizing the
specified potentials with unit total current, provided the
coefficients sum to one.

The [order enumeration](voltage5.json) is short.

| Core | Orders for $g<f$ | Orders for $f<g$ |
|---|---|---|
| 1 | $1243,2143,2413,2431$ | none |
| 2 | $1243,2143,2341$ | $1423$ |

Here $2143$, for example, places vertex 2 lowest and vertex
3 highest among the four. Enumerating the 24 orders on each
of the two seven-edge lists gives exactly **three** directed
paths in each admissible order. These chambers are full
dimensional as verified below. Equalities between two voltages
can thus occur only on proper algebraic sets by rationality of
the inverse Laplacian.

Write the three path vectors in oriented edge coordinates as
$I_1,I_2,I_3$. Every positive unit current is uniquely
$$
        I=r I_1+s I_2+(1-r-s)I_3,\qquad r,s>0,\quad r+s<1 .
$$
Indeed repeatedly subtract the least current along a positive
directed path, removing at least one edge each time. This
expresses the flow as a convex combination. The three distinct
zero-one vectors are affinely independent, and the positive
solutions of current conservation form the relative interior
since there is one positive solution. Use $B$ for the five-row
incidence matrix with ground deleted, $+1$ at a tail. Let $P$
be the five voltages, including $h$ before the choice of scale,
and $T_e=(B^{\mathsf T}P)_e/I_e$ the exterior lengths. Put
$C=(I_1-I_3,I_2-I_3)$. The absolute Jacobian is
$$
 \frac{|\det[B^{\mathsf T},-\operatorname{diag}(T)C]|}
      {\prod I_e}
  =\frac{U_{\rm ext}(T)}{\prod I_e}.
 \tag{1}
$$
Here $U_{\rm ext}$ is the sum of the products of the two
omitted lengths over spanning trees of the exterior. The
first equality with the Jacobian follows by differentiation.
For the numerator expand in the last two columns. The minor
from $B$ is nonzero exactly on a tree and then is a unit.
The [replay](voltage5.py) checks the signed products of minors
for every pair on the eight orders. In each order they have
a common sign and absolute value one on the 15 trees.
They vanish on the other six pairs. This proves (1), in
particular local nonsingularity. The radial coefficient at
$h=1$ is one. Drop $dh$ in (1) and use the ordinary inner
length measure.

## Uniform slices

For either ordering of the two terminals set
$$
 t=g/f\quad(g<f),\qquad
 t=(g-f)/(1-f)\quad(f<g).
$$
The variables $t,f$ independently range over $(0,1)$.
Include the Jacobian $f$ or $1-f$ respectively. Denote the
density after the other integrations by $J(t,f)$, and write
$$
                  H(f)=\int_0^1J(t,f)\,dt.
$$
Use these formulas per chamber of $g,f$ and sum the two
when present. This $H$ is a scalar, distinct from the
response matrix above. The voltages other than the two fixed
terminals lie in ordered gaps. Scale each group to the
unit ordered simplex in that gap. The Jacobian is a product
of powers of the gap lengths. The three gaps are
$$
        ft,\ f(1-t),\ 1-f
     \quad\text{or}\quad
        f,\ (1-f)t,\ (1-f)(1-t).
$$
All positive drops are sums of these gaps times nonnegative
factors independent of $t,f$. The flow simplex and five
inner lengths also have domains independent of $t,f$.

Work one monomial at a time, keeping the distinguished
root. Absolute convergence holds by
[dilation and interpolation](direct.md#two-separate-ratio-integrations).
At any interior $t,f$, replacing either variable by a nearby
value changes every length and the gap Jacobian by bounded
factors uniformly in all remaining coordinates. Positivity
of the cotree coefficients gives the same comparison for the
determinants. Together with Fubini this proves convergence
at every interior setting. For complex variations in disks
of radii $\eta\min(t,1-t),\eta\min(f,1-f)$ a fixed sufficiently
small $\eta>0$ makes the relative variation of each length
uniformly small. Hence the positive sum defining the
denominator stays away from zero relative to its real value.
Uniform domination proves real analyticity on the whole
open square. In particular the individual order and branch
choices of the [logarithmic calculation](chains5.md) introduce
no interior singularities of the summed density.

On compact subintervals of $f$ there are uniform bounds
$$
 |\partial_t^i\partial_f^j J(t,f)|
           \le C_{ij}\,\frac{J_+(t,f_*)}{\min(t,1-t)^i} ,
 \tag{2}
$$
where $f_*$ is a fixed interior voltage and $J_+$ is computed
with absolute monomial coefficients. These follow by the disk
estimate and Cauchy's formula, then comparison in $f$. Also
$J_+(t,f_*)=o(1/\min(t,1-t))$ at the endpoints. Indeed the
positive density is comparable throughout an interval of
length a fixed fraction of the endpoint distance, and its
integral there tends to zero. This proves all differentiations
under the $t$ integral used below.

## Finite rational equations for the two-variable density

We give details of how to convert the logarithmic systems
in $w$ to a finite system for $J(t,f)$. This includes the
endpoint terms at the moving $w$ limits.

First recall an elementary bound for rational row reduction.
Use one variable $x$ over a field $K$ of characteristic zero.
Let $\mathcal A$ be the ring of rational functions with
poles allowed at infinity and at a finite list of irreducible
polynomials $P$ over $K$. Take a matrix $A$ of size $b$ over
this ring, and write
$$
 \nabla R=\partial_x R+R A
$$
on rows. For each finite $P$ use $\delta_P$ equal to the
maximum of one and the pole orders of the entries of $A$.
At infinity take $\delta_\infty$ to be the maximum of zero
and the pole orders there. Then
$$
 \dim_K \mathcal A^b/\nabla\mathcal A^b
 \le b\left(1+\delta_\infty+\sum_P\delta_P\deg P\right).
 \tag{3}
$$
Indeed bound all pole orders in the target by $N$. In the
domain bound them by $N-\delta_P$ and $N-\delta_\infty$.
For large $N$ the difference of these finite dimensions is
$b(\delta_\infty+\sum\delta_P\deg P)$ by partial fractions.
The kernel has dimension at most $b$, by uniqueness for the
first-order homogeneous equation at any regular point over
an infinite field. The bound holds for any finite collection
of classes by taking $N$ large enough. No assumption on the
orders at infinity is needed.

On a regular piece of the $w$ calculation stack the functions
**before** integrating in $w$. Use the moment columns of
[the transfer equations](chains5.md#a-transfer-with-no-nonresonance-hypothesis),
including all lower columns, instead of multiplying out their
solutions. They have total derivatives with coefficients
algebraic over $\overline{\mathbb Q}(w,t,f)$ by (1)–(5) of
that calculation. Include a constant entry for scalar terms.
The list is finite for any fixed numerator. Work over
$K=\overline{\mathbb Q}(t,f)$. All the algebraic coefficients,
including those of the outside row, lie in one finite extension
of $K(w)$. This extension is closed under the three derivatives
by implicit differentiation of minimal polynomials. Multiply
the list of functions by each element of a basis of that
extension over $K(w)$. The resulting column $Z$ satisfies
$$
 \partial_i Z=A_i Z,\qquad i=w,t,f,\qquad
                   A_i\in\operatorname{Mat}_b(K(w)).
$$
The desired integrand is a rational row times $Z$. Include
all its denominator factors and those of the matrices in
$\mathcal A$ for $x=w$. Differentiation in $t,f$ preserves
the ring.

Apply (3) with $A=A_w$. Start from the integrand row and
apply $R\mapsto\partial_iR+R A_i$ for $i=t,f$, keeping
the resulting rows modulo $\nabla$. A finite list suffices
for closure. More explicitly, take the span in the quotient
of **all** words of derivatives of the original row. A basis
can be chosen among those words and the initial row can
always be included at a cost of one extra row. Both derivatives
of a selected row lie in the same span modulo $\nabla$.
To find such a list by finite operations, try finite subsets
through increasing word length and simultaneously increase
a common partial-fraction degree bound for the certificates
$S$ in the relations
$$
       \partial_i R+R A_i=\sum_j c_j R_j+\nabla S,
              \qquad c_j\in K .
 \tag{4}
$$
At each bound this is linear algebra over $K$. Termination
follows by the finite basis argument. This search does not
require the chosen redundant matrix representation to be
flat on arbitrary formal columns. The actual columns satisfy
the three derivative identities.

Integrate (4) over the regular $w$ interval. The term
$(\nabla S)Z$ is the exact derivative of $SZ$. Include
the endpoint values of $SZ$ and those of $RZ$ times the
endpoint velocities. Use the same additive cutoff for all
rows at a given finite endpoint and its reciprocal at infinity.
Take the constant terms as in the
[endpoint argument](chains5.md#initial-values-and-limits).
Only the two derivatives of the finitely many selected rows
need these terms. Apparent poles of the algebraic basis
inside the interval are handled by splitting there.

To see explicitly that a finite list of boundary coefficients
closes as well, return to the original logarithmic blocks.
At an algebraic endpoint $p(t,f)$ use $w=p+\epsilon^d$
in a local branch, allowing a constant phase in the power,
or $w=\epsilon^{-d}$ at infinity. Take $d$ divisible by
the finite ramification indices. An algebraic coefficient
has a Laurent series with algebraic coefficients in $t,f$.
Each diagonal logarithmic derivative along fixed $\epsilon$
has only nonnegative powers. Therefore the derivatives of
a coefficient need only its own order and smaller exponents
in the same block plus finitely many coefficients in strictly
lower blocks. Exponents are bounded below in real part and
belong to a finite union of integer progressions by the
[series proof](chains5.md#initial-values-and-limits).
This closes a finite list by induction, even for the off-diagonal
poles. Multiply by a field basis once more to obtain rational
matrices over $K$. This argument uses the expansion of the
original functions, so possible apparent higher poles in
$A_w$ cause no problem. The integrated rows can themselves
be defined as constants of primitives at common cutoffs, since
their integrands have the same power and logarithm expansions.
All identities first hold at finite cutoffs.

Add the finitely many interval contributions. This gives a
rational system in $t,f$ containing $J$. It suffices to work
on any one open parameter piece. Starting with the row for
$J$, take successive derivatives of the rows by the two
rational matrices and retain linearly independent rows until
both derivatives close. The resulting column $W$ consists
of **actual mixed derivatives of $J$**, and includes $J$
unless its row is zero. The resulting identities
$$
              \partial_tW=B_t W,\qquad
              \partial_fW=B_f W
 \tag{5}
$$
extend after clearing denominators to the full open square
by analyticity. In particular every entry satisfies (2).
This last choice of rows is important for the endpoint proof.

## A scalar equation and its initial values

Use (3) a second time, now in $x=t$ over
$\overline{\mathbb Q}(f,s)$ with $s$ an auxiliary moment
parameter independent of $f$. Let
$$
 m_s(t)=[t(1-t)]^s,\qquad
             A=B_t+s(1/t-1/(1-t))I .
$$
Include $0,1$ and the denominator factors of (5) in the
pole list. The right-hand side of (3), with $b$ now the
size of (5), gives an order bound $N$. Express the first
$N+1$ rows for $\partial_f^jJ$, starting with $j=0$, by
(5). They are dependent modulo $\nabla$. Thus there is a
nonzero polynomial operator and a rational row $S$ with
$$
 m_s\sum_{j=0}^N p_j(f,s)\partial_f^jJ
                  =\partial_t(m_s SW).
 \tag{6}
$$
For computation enlarge the partial-fraction bounds for $S$
until a dependence is found. Clear parameter denominators
and remove any common power of $s$ from the polynomial
coefficients, dividing the certificate by the same power.
At least one $p_j(f,0)$ is then nonzero.

All integrals needed in this argument converge. For a generic
fixed interior $f$ and sufficiently large $\operatorname{Re}s$
the two boundary values on the right are zero by (2), since
the certificate has finite pole orders. At an interior pole
the primitive is meromorphic locally, and its derivative is
analytic by the left side. Its pole is therefore removable.
Consequently the left side integrates to zero. Its integral
is holomorphic on $\operatorname{Re}s>0$ by (2) and continuous
as real $s$ decreases to zero by domination. The identity
theorem and this ordinary limit give
$$
               \boxed{\sum_{j=0}^N p_j(f,0)H^{(j)}(f)=0.}
 \tag{7}
$$
Extend across exceptional interior voltages by analyticity.
In particular (6) never requires evaluating a divergent
endpoint expression at $s=0$.

Choose a rational $f_0$ close to $1/2$ at which the leading
coefficient of (7) is nonzero and the rational equations
are generic as functions of $t$. Only finitely many exclusions
are necessary. For an equation of order $a$ take the first
$a$ initial values
$$
       \int_0^1\partial_f^j J(t,f_0)\,dt,\qquad 0\le j<a .
$$
For order zero the answer is zero. Use (5) on each regular
$t$ interval at $f_0$, initializing at an ordinary algebraic
point by the integrated $w$ rows and the endpoint functions
of (4). If that point uses a different parameter piece,
compute the **same derivatives** there with its own local
version of (4). Only finitely many derivatives are needed,
computed by the rational equations before taking that point.
The shorter calculations are initialized as in
[the physical logarithmic systems](chains5.md#initial-values-and-limits).
Thus one can use a sequence of univariate equations at fixed
parameters, with no unknown full-graph coefficients as initial
conditions. The actual functions in (5) continue across
interior apparent singularities. At $0,1$ take the integrated
initial values as ordinary one-sided limits by (2).
All subsequent Taylor coefficients at $f_0$ use (7).

### A single convergent series and explicit truncation

At fixed $t$ and other normalized coordinates each exterior
length is of the form $f a+(1-f)b$, $a,b\ge0$, and the inner
lengths are constant. This holds for all orders above. Thus the
cycle matrix for $U$ has the form $fM_1+(1-f)M_0$ with
positive semidefinite real matrices $M_i$ and positive definite
sum. For $z=2f-1$, divide the determinant by its value at
$z=0$. It is a product of five factors $1+\lambda_i z$,
$-1\le\lambda_i\le1$, by diagonalizing $M_1-M_0$ relative
to $M_1+M_0$. The same bound holds on a single length ratio.
The physical $H((1+z)/2)$ therefore extends analytically
to the plane cut along $(-\infty,-1]$ and $[1,\infty)$.
Indeed these factors are uniformly bounded away from zero
on each compact subset and the other factors grow at most
polynomially there. Use the branch at zero for the roots.
The series at $f_0$ hence computes any desired derivative
at the centre, for $|f_0-1/2|<1/4$. Write
$$
                  H((1+z)/2)=\sum_{n\ge0}a_n z^n .
$$
The following bound gives a rule for the full integral,
including the ends. Write the marked density before any change
of coordinates as $\pi\sqrt{T_*}\sum_\nu c_\nu T^\nu/U^{15/2}$
on the positive projective measure. Put
$$
 B=\pi\,12!\,4^{11}\sum_\nu |c_\nu|,\qquad
 M_\rho=2B(2+2\rho)^{61/2}
                  \left(\frac{3}{2(1-\rho)}\right)^{75/2}.
$$
For any $0<r<\rho<1$ and integer $n\ge1$,
$$
 \boxed{
 \left|\int_0^1 H(f)\,df-
       \sum_{j=0}^{n-1}\frac{a_{2j}r^{2j+1}}{2j+1}\right|
 \le B\left(\frac{35(1-r)}2\right)^{1/12}
      +\frac{M_\rho\,r(r/\rho)^{2n}}
                    {(2n+1)(1-r^2/\rho^2)} .}
 \tag{8}
$$
The same bound works separately on either order of $g,f$.

To prove it temporarily choose maximum original length one
and call the minimum $\mu$. In each ordering of the twelve
lengths use the eleven successive ratios. The
[greedy tree](recurrence.md#ordered-lengths) gives a lower
bound on the determinant by one monomial attaining the least
exponents simultaneously. For each nonzero numerator monomial
the resulting exponents in log measure are positive multiples
of $1/2$ by absolute convergence and the denominator power.
Since $\mu$ is the product of the ratios, inserting
$\mu^{-1/4}$ still gives at most $4^{11}$ for the eleven
ratio integrations. Thus $B$ bounds the absolute monomial
integral even with that insertion.

The voltage $f$ is the weighted fraction of spanning two-forests
separating 6 from 7 that put its vertex on the 6 side. Use
products of edge conductances as weights. Indeed for an
internal vertex the weighted Laplacian of this fraction vanishes.
Adding a cross edge to the forest gives a tree. In each tree
the two edges at the vertex on the path from 6 to 7 contribute
opposite signs, or neither occurs if it is off the path.
The boundary fractions are one and zero, proving the formula.
Multiplying numerator and denominator by all seven resistances
gives products of three omitted lengths. There are at most
$\binom73=35$ terms. There is at least one forest on each
side by strict interior voltage. It follows that
$f,1-f\ge\mu^3/35$. The omitted ends in (8) therefore contribute
at most the first bound.

For $|z|\le\rho$ the absolute monomial integrand relative
to its positive centre is bounded by
$(1+\rho)^{61/2}(1-\rho)^{-75/2}$. In the numerator the
degrees are at most 25 for the polynomial, $1/2$ for the
mark, two for (1) and three for the three scaled voltages
besides $f$. The five determinant factors give the stated
denominator exponent. On $|z|\le1/2$ real the positive
integrand is at least $2^{-61/2}(3/2)^{-75/2}$ times its
central value. Integrating over this interval of width $1/2$
in $f$ bounds the absolute central integral and proves
$|H((1+z)/2)|\le M_\rho$ on the full disk. Cauchy's bound
on $a_{2j}$ gives the second term of (8). One may first choose
$r$ for the endpoint tolerance and then $\rho$ and the
truncation index. This controls the Taylor truncation for
exact initial data.

## Full control with a nonconstant moment

On either exterior take the order $2143$, so $g=ft$. Use
$z,y$ in $(0,1)$ for the two remaining voltages. Vertex 1
has voltage $b=g+(f-g)z$. The other free voltage is
$b+(f-b)y$ on core 1 and $f+(1-f)y$ on core 2. Accordingly
the volume factor in $(t,z,y)$ is $f(f-g)$ times $f-b$ or
$1-f$. For an explicit auxiliary positive test, take
$-\partial_{t_1}\partial_{t_2}\partial_{t_3}
\partial_x\partial_y U^{-5/2}$ in the five inner lengths
(the derivative in $y$ here denotes the second adjacent
length in the original notation). Its integral is $V^{-5/2}$
by the [five lower endpoints](diagonal5.md#a-positive-test-through-the-three-remaining-variables).
It is nonnegative by the Gaussian integral for five copies
of the cycle metric. Choose the exterior test weight to be
$$
          \frac{2t}{(1-tz)(1-ft)}
$$
divided by $V^{-5/2}$, the distinguished square root, (1)
and the preceding voltage volume factor. This is a prescribed
algebraic weight with no physical bracket or common $\pi$.
The current simplex has area $1/2$. After integrating it
and the two free voltages the remaining density is
$$
 J(t,f)=\frac{-\log(1-t)}{1-ft}.
$$

Here is an exact instance of the certificate. Set
$Y=1/(1-ft)$, $L=-\log(1-t)$ and define
$$
 \mathcal D_s=f(1-f)\partial_f+1+2s-(1+s)f,\qquad
 \nabla_t=\partial_t+s(1/t-1/(1-t)).
$$
Straight differentiation gives
$$
 \begin{aligned}
 \mathcal D_s Y&=1+2s-f\nabla_t[t(1-t)Y],\\
 \mathcal D_s(LY)&=(1+2s)L+Y-1-f\nabla_t[t(1-t)LY].
 \end{aligned}
$$
Multiply by $m_s$, integrate and pass to $s=0$ as above.
The integral of $L$ is one. Thus
$\mathcal D_0^2 H=1$ with $\mathcal D_0 H=-\log(1-f)/f$.
At zero $H(0)=1$. The recurrence gives
$[f^n]H=(\sum_{j=1}^{n+1}1/j)/(n+1)$.
Integrating instead first in $f$ by positivity checks the
complete value directly,
$$
 \int_0^1 H(f)\,df
 =\int_0^1\frac{\log^2(1-t)}{t}\,dt
 =2\sum_{n=1}^\infty\frac1{n^3}
 =\boxed{2\zeta(3)} .
$$

The [replay](voltage5.py) checks the eight chambers, tree
minors, full Jacobians against direct inversion, the two
certificates and twenty Taylor coefficients of the control.
See the [receipt](voltage5.json).

~~~sh
python3 -B voltage5.py | cmp - voltage5.json
~~~
