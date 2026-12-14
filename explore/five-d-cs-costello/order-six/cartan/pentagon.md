# A five-sided centre and two rectangular centres

The two sign-changing orientations in [class 1196](signs.md)
have three pairwise nonadjacent centres, of degrees four,
five and four. The middle star has five independent diagonals.
Keeping its arms as coordinates gives a polynomial with a
restricted set of powers in two of the variables. We give
an exact reconstruction for each orientation.

## Coordinates

Use disk 1151, moving corner $m$ away from 0. Motion $m=1$
is the given one. For $m=2$ disk 1213 maps to these labels
by sending vertices $0,\ldots,8$ to $0,2,1,6,4,8,3,5,7$.
The two orientation factors, including chord and interior
permutation signs, are both $-1$. The core vertices are
$u_0,u_1,u_2=4,5,8$. Write $P$ for the original density
multiplied by $8\pi^3 U^{15/2}$ as in
[the three-star formula](lift64.md#three-centres).

At each centre write its spoke lengths as $S r_i$, with
$S=\sum r_i$, indexed by neighbours. Use the centre label
as subscript on $S$ when distinguishing the stars. At centre
6 take the arms towards $0,2,4,5,8$ to be
$$
                   R_0,R_2,X,Y,Z
$$
in that order. For centres 3 and 7 use
[rectangular coordinates](rectangle.md), with arms
$x,y,a/x,b/y$ in the indicated orders.

| Centre | Neighbours | $a$ | $b$ |
|---:|---|---|---|
| 3 | $1,0,4,5$ | $B_{01}$ | $B_{10}-YR_0$ |
| 7 in motion 1 | $1,2,8,5$ | $B_{21}$ | $B_{12}-YR_2$ |
| 7 in motion 2 | $2,1,5,8$ | $B_{12}-YR_2$ | $B_{21}$ |

Here $B$ is the final effective spoke matrix from the core
to the exterior. Each $B_{ii}$ includes its direct spoke.
Of the triangle weights $h_{ij}$, only $h_{01},h_{12}$
have direct edges. The other effective quantities are
$$
     B_{02}=R_2 X,\qquad B_{20}=R_0 Z,\qquad h_{02}=XZ .
$$
The independent variables are thus the seven remaining $B$
entries, $h_{01},h_{12}$, the five middle arms and four
rectangular parameters. Positivity is imposed on the original
lengths after subtracting all increments from the stars.

As usual let $M$ have diagonal $d$ with $M\mathbf 1=B\mathbf 1$
and off-diagonal entries $-h_{ij}$. Then
$U=\delta S_3^2 S_6^2 S_7^2$ with $\delta=\det M$.
For the two rectangles use subscripts on $x,y$. We claim
$$
 \frac{P}{S_3^8 S_6^7 S_7^8}=\sum_j H_{m,j} L_{m,j},\qquad
 \begin{aligned}
 L_1&=(1,x_3/y_3,x_7^2,x_7 y_7,x_7/y_7),\\
 L_2&=(1,x_7^2,x_7 y_7,x_7/y_7).
 \end{aligned}                                                    \tag{1}
$$
The $H$ are integer polynomials in the other fourteen variables.

## The five-arm factor

Use the [simultaneous frames](lift64.md#three-centres).
At either rectangular centre the contributions have the
same form as in [the repeated-diagonal case](repeat.md),
now including its $b$ factor in the coefficient of $x/y$.
At centre 3, motion 1 is parallel to the exterior side,
so only $x_3/y_3$ is needed besides the constant term.
Motion 2 does not involve that centre. No two motion terms
can occur together.

At the middle centre write $S=S_6$, $\lambda_i=r_i/S$,
and $E=\sum r_i\partial_{r_i}$. The absolute spoke Jacobian
against $d^5r$ is $2S^5$. Since the grounded determinant
contributes $S^{15}$ to the denominator, (1) requires exactly
a factor $S^{-3}$ in the differential after this substitution.
We verify it at fixed effective lengths. As in
[the local frame calculation](rectangle.md#the-polynomial),
the centre's curvature row uses at least one $d\lambda$
and the two position rows use two more unless one is the
motion. The sum of all $d\lambda_i$ is zero.

When the motion is elsewhere, the possible factors at this
centre are $dS\wedge d\lambda^3$ and $S d\lambda^3$, using
the wedge of three distinct entries. After removing $S^{-3}$
these are
$$
                 dS\wedge dr^3
        \quad\text{and its contraction with }E .
$$
If the motion is at this centre, necessarily $m=2$,
the corresponding factors are $\lambda_2 dS\wedge d\lambda^2$
and $S\lambda_2 d\lambda^2$, with index 2 denoting the exterior
vertex. There can now also be one extra pair of $d\lambda$
from the lower curvature block with factor $S^2$.
After the same removal the forms are
$$
          R_2\, dS\wedge dr^2,\qquad
          R_2\, dS\wedge dr^4
        \quad\text{and their contractions with }E .
$$
The formulas follow by $dr_i=S d\lambda_i+\lambda_i dS$.
Mixed curvature entries between two centres use $S d\lambda$
on each incident centre and so are included here.

This establishes (1) with denominators from the effective
matrix only. In particular each rectangle uses either both
diagonal differentials or their radial contraction. For
its motion term replace the four-form in the arms by
$r_1 dS\wedge dr_i\wedge dr_j$ or its radial contraction
as in [the rectangular proof](rectangle.md#the-polynomial).
After taking the two logarithmic directions the missing
arm gives the derivative of one of $a,b$ in that arm.
Thus in either case each diagonal occurs at most once,
counting its differential as well. For example the $x/y$
term already carries $b$, so no further $b$ or $db$ can occur.

Finally $P$ is integral by the
[original pole argument](lift64.md#bounding-the-interpolation-space).
It remains integral Laurent after substituting the star
coordinates. The removed $S_3,S_7$ are primitive Laurent
polynomials in their own rectangular parameters, while
$S_6$ is a primitive linear polynomial coprime to $\delta$.
Indeed $\delta$ contains the monomial $B_{00}B_{11}B_{22}$
with coefficient one. Since none of these factors is a
remaining denominator, Gauss's lemma proves the asserted
integer coefficients.

## Two restricted powers

At fixed aggregate $B,h$ vary the arms by
$$
  (R_0,R_2,X,Y,Z)\longmapsto
  (w R_0,w^{-1}R_2,wX,tY,w^{-1}Z).                           \tag{2}
$$
In particular the two repeated diagonals of the rectangular
stars adjust as in the table. If $w^k t^l$ occurs in any
$H_{m,j}$ then
$$
   0\le l\le 2,\qquad
   -1-\mathbf 1_{l=1}-2(m-1)\le k\le1+\mathbf 1_{l=1}.         \tag{3}
$$
To see this use log coordinates on $R_2X,R_0Z,XZ,w,t$
for the five arms, taking $w,t$ relative to a representative
at the given three products. The log determinant is a nonzero
constant. Thus to recover the coefficient in $d^5r$ divide
by the product of the five arms, up to a constant. This
subtracts one from the power of $t$ and leaves the power
of $w$ unchanged.

Among the middle forms without motion there is one product
of four distinct arms per term, also after contraction by
$E$. Its two powers $(k,l)$ are $(0,0)$ or $(\pm1,1)$.
For motion there, the form with three distinct arms and
factor $R_2$ gives $(-2,0),(0,0)$ or $(-3,1),(-1,1),(1,1)$.
The form with five arms gives $(-1,1)$. The only other
dependence comes from the two repeated diagonals in the
rectangular forms. Each can contribute at most one copy
of the corresponding $YR_i$, also for a differential in
log coordinates. Add $(1,1)$ or $(-1,1)$ or both and
subtract one from $l$. Negative $l$ is excluded by polynomiality.
This proves (3).

## A polynomial in free diagonals

As in [the preceding lift](lift64.md#independent-diagonal-variables)
first free the three $d_i$. Write $v=M^{-1} B\mathbf1$.
Define the normalized variables by multiplying each core
row of $B$ by $v_i$, each $h_{ij}$ by $v_i v_j$, and
$(X,Y,Z)$ by the three corresponding $v_i$, leaving
$R_0,R_2$ fixed. Use
$$
              \widehat H=\delta^2
              \frac{H(\text{normalized variables})}
                   {v_0^8 v_1^6 v_2^8}.                       \tag{4}
$$
The weights of $P$ at the three core vertices are $(8,6,8)$,
by $12-\deg$ there. The other interior weights are removed
by the corresponding powers of $S$ in (1). Thus (4) has
core weights $(12,10,12)$ under independent row and column
scaling. Each $d_i$ has weight two at its index. The corner
weights before removing $L_{m,j}$ are $(2,4,3)$ in motion 1
and $(2,3,4)$ in motion 2. Remove the weights of the actual
rectangular arm products or ratios. This follows by the
same harmonic extension as in the preceding lift since $r_i$
scales by the multiplier of its neighbour.

To bound the denominator of (4) use the simultaneous dilation
$$
 h_{01},h_{12}\mapsto s h_{01},s h_{12},\qquad
 (X,Y,Z)\mapsto\sqrt s(X,Y,Z),\qquad
 (R_0,R_2)\mapsto (R_0,R_2)/\sqrt s .
$$
Then $h_{02}$ also scales by $s$. The effective spokes and
both rectangular stars stay fixed. As $s$ increases the
grounded determinant grows at most as $s^3$, by the core
rank two in the triangle lengths and the factor $S_6^2$.
Choose the spoke from 6 to 4 for section. In the
[original contraction](lift64.md#bounding-the-interpolation-space)
the prefactor $U^5/(t_{46} S_3^8 S_6^7 S_7^8)$ therefore
grows at most as $s^{21/2}$.

Of the five original edges on $4,5,6,8$ there remain four
differentials. Each ordinary column on one of them costs
a factor $O(1/s)$. Indeed core differences are $O(1/s)$
by inversion on the two triangle differences. The barycentric
weights at 6 on the two exterior neighbours are also $O(1/s)$.
Each affected inverse pairing costs $O(1/s)$ by the same
block decomposition, since the centre residual variance
is $1/S_6^2$ and each affected effective incidence on the core
has component sum $O(1/s)$. This gains at least two powers
altogether. The length in each term of the motion column
stays bounded, including at centre 6. Hence every coefficient
in (1) grows at most as $s^{17/2}$, by independence of the
rectangular Laurent monomials.

For an original monomial give each arm degree one, the
remaining lengths degree two. Then its degree is at most 31,
and the excess
$$
   2\deg_{h_{01},h_{12}}+\deg_{X,Y,Z}-\deg_{R_0,R_2}
$$
is at most 17. Half the sum of the degree and the excess
counts the $v$ factors introduced by normalization, at most
24. This suffices for $\delta^2$ since $8+6+8=22$.
The only remaining possible denominators are the three
numerators of $v_i$. They are primitive irreducible linear
polynomials in the independent entries of $B$ including the
three $B_{ii}$. The three cofactor coefficients in each row
are coprime. Indeed a diagonal cofactor $d_j d_k-h_{jk}^2$
is irreducible and cannot divide either other coefficient.
Each numerator uses multiple exterior weights, hence is
excluded from the reduced denominator by homogeneity as in
[the original argument](lift64.md#independent-diagonal-variables).
Thus (4) is integral polynomial. Moreover (2) leaves $M,B,v$
unchanged, so the restriction (3) survives.

## Sparse interpolation and verification

The following dimensions count all monomials allowed by
the six weights and (3), before any further cancellation.
Use the order in (1), counting from zero.

| Motion | Slot | Corner weights | Dimension | Quotient terms |
|---:|---:|---|---:|---:|
| 1 | 0 | $(2,4,3)$ | 314106 | 12176 |
| 1 | 1 | $(3,3,3)$ | 359773 | 8848 |
| 1 | 2 | $(2,2,3)$ | 162438 | 12108 |
| 1 | 3 | $(2,3,2)$ | 159363 | 5903 |
| 1 | 4 | $(2,3,4)$ | 319080 | 11597 |
| 2 | 0 | $(2,3,4)$ | 438285 | 27578 |
| 2 | 1 | $(2,3,2)$ | 213608 | 5903 |
| 2 | 2 | $(2,2,3)$ | 220665 | 12108 |
| 2 | 3 | $(2,4,3)$ | 425064 | 13591 |

Set $h_{01}=h_{12}=B_{11}=1$ and take
$(R_0,R_2,X,Y,Z)=(w,1/w,w,t,1/w)$. Use the exponents
in the variables
$$
 d_0,d_1,d_2,B_{00},B_{10},B_{01},B_{21},B_{12},B_{22},w,t .
$$
Their mixed radices, least significant first, are
$7,6,7,4,4,5,5,5,5,7,3$ after adding 4 to the $w$ exponent.
The resulting codes are distinct, also checked by enumeration.
Indeed the three corner weights recover the missing exponents
of $R_0,R_2,B_{11}$. The $w$ exponent then gives the difference
of the exponents of $X,Z$ while that of $Y$ is known.
The three core weights now determine $h_{01},h_{12}$ and
the missing sum for $X,Z$.

Undo the common offset from the $w$ exponent in the code,
and let $z$ denote a primitive root raised to this signed
code modulo the chosen prime. Every code difference has
magnitude less than the prime minus one. At sample number
$k=1,2,\ldots$ each monomial therefore contributes $z^k$
times its coefficient, by taking each variable at the
primitive root raised to $k$ times its place value.
The [sample program](pentagon.cpp) uses the same rectangular
variations as [the repeated-diagonal case](repeat.md), now
retaining $x/y$ rather than dividing the corresponding
coefficient by $b$.

For $n$ possible monomials the first $n$ samples give an
invertible Vandermonde system. The [replay](pentagon.py)
solves it at the first prime by setting $D(X)=\prod_z(X-z)$.
Multiply the sample series, constant term first, by
$X^n D(1/X)$ modulo $X^n$ and reverse the result through
degree $n-1$. Its value at $z$ equals the coefficient times
$zD'(z)$, by summing the geometric series. The proposed
centred integers divide exactly as polynomials by $\delta^2$.
For every prime the replay evaluates the proposed quotient
by adding series $c_z z/(1-zX)$ in a product tree and
restores $\delta^2$ at each point. It checks the allowed
support and every sample. The same determinant kernel
and section as in [the earlier interpolation](repeat.md)
apply, including the negative orientation here.

## Integer height by a complex torus

Use independent variables **before** the mixed-radix
substitution. Give the $d_i$ and the $B_{ii}$ modulus 64,
$Y$ modulus 24, and every other variable modulus one.
The inverse of $M$ has infinity norm at most $1/62$ by
diagonal dominance. Thus $|v_i|\le66/62$ and
$64|v_i|\ge62-2\cdot66/62$, giving
$9/10<|v_i|<11/10$. The inverse of the normalized core
has infinity norm below $1/50$ and the absolute values
of the harmonic coordinates there are below $6/5$ by
$66/(62\cdot 9/10)<6/5$.

The two repeated diagonals after normalization have
moduli between $20.7$ and $27.5$. In each rectangular
sample the arm using this diagonal has modulus at least
$20.7/3=6.9$. The sum of the other moduli is at most
$5.1$. In the middle star the dominant arm has modulus
at least $21.6$ and the other four sum to at most $4.2$.
Thus each $|S|\ge1.8$ and the ratio of the sum of arm
moduli to $|S|$ is at most $12/1.8=20/3$. Each sum of
moduli is below 32 by the listed sample pairs. All
harmonic coordinates are therefore bounded by 8.
Every ordinary column has Euclidean norm at most 32
by the two-entry incidence and two coordinate differences.
In the triangular frame a substituted incidence has
one-norm at most 14 on the core. Its inverse pairing
with another incidence has modulus below $6$ from
$2+14^2/50$. All original lengths have modulus below
1024, including direct lengths after subtracting two
arm products. The motion column norm is at most 3072.
The section length at $7,8$ has modulus above $1/2$,
using the corresponding arm bound $0.9/3$ and $|S_7|\ge1.8$.

In (4) use $|\delta|\le66^3$. After clearing the original
determinant factors the remaining vertex multipliers
have product bounded by $(11/10)^8<3$ and the star factors
by $32^7$. The rectangular linear solves cost at most 50
as in [the first height proof](lift64.md#exact-reconstruction-and-height-check).
The resulting bound per coefficient by the Cauchy integral
formula, since all radii are at least one, is
$$
 2\binom{17}6\cdot15\cdot6^3\cdot32^{11}\cdot3072
       \cdot66^{21}\cdot32^7\cdot3\cdot50 .
$$
Adding the largest candidate coefficient still gives less
than the product of the nine primes. Consequently agreement
of the finite-field grids proves the integer identities.

## Reconstruction results

In the order of (1) the following are the counts before
and after dividing by $\delta^2$. The middle column bounds
the absolute values of the recovered coefficients of (4).

| Disk | Candidate monomials in (4) | Largest absolute coefficient | Terms after division |
|---:|---:|---:|---:|
| 1151 | 314106 | 1176 | 12176 |
| 1151 | 359773 | 1416 | 8848 |
| 1151 | 162438 | 1478 | 12108 |
| 1151 | 159363 | 732 | 5903 |
| 1151 | 319080 | 1200 | 11597 |
| 1213 | 438285 | 1652 | 27578 |
| 1213 | 213608 | 732 | 5903 |
| 1213 | 220665 | 1478 | 12108 |
| 1213 | 425064 | 1004 | 13591 |

Index the slots from zero. The lifted polynomials agree
between slots $(1,2)$ and $(2,2)$, and between $(1,3)$
and $(2,1)$, where the first index is the motion. The
[receipt](pentagon.json) records the complete digests
and checks on the original eighteen edges. At unit lengths
the two signed numerators are $-162681258000$ and
$-333301680000$. The [angular calculation](mass1196.md)
uses all nine slots, including these two coincidences.

The replay uses a little-endian machine with a C++17 compiler,
NumPy, SymPy, python-flint and the [previous dependencies](repeat.md#lift-and-replay).
An optional existing directory stores the prime grids. The replay
verifies all samples even when loading them from that directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 pentagon.py | diff -u pentagon.json -
~~~
