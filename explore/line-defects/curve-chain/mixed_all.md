# The mixed pole at all orders

Use the fixed-real-coordinate curve, normalizations, common
motion $p=0$ with one tangent mark, and relative motion $p=1$
without a mark from [the mixed calculation](mixed.md).
Again $q=E-n=\ell+1$ for $E$ edges and $n$ internal vertices.
Take $T=1$, $H\ge2$ and **any connected graph**, including
graphs without a two-terminal series and parallel construction.
Allow any holomorphic polynomial test and any $k$ holomorphic
propagator derivatives.

* For separated endpoints the heat integral after taking
  the internal Gaussian is absolutely convergent. Every
  pole coefficient reduces to regular cube integrals with
  rational integrands.
* At even loop count the result vanishes. At odd loop count
  the pole order is at most
  $$
                            q-1+p+k.                           \tag{1}
  $$
* In $\mathbb C^2\times\mathbb R$ this bound is attained
  for **every** odd loop count, both motions and every $k$.
  The examples have finite closed evaluations. In particular
  the series and parallel bound $q/2+p+k$ fails in general,
  by an arbitrarily large integer.

The construction uses a seven-edge network whose integral
is exactly a twice-differentiated propagator times
$1/(80\pi^4)$, at arbitrary complex and real endpoints.
Section 4 gives all its higher derivative constants.
All results concern the ordered, individually normalized
scalar kernels. We impose no choice of color factors or
interaction vertices.

## 1. Wick pairs on an ordered sector

Write $D=H+1$, $b=H+1/2$, so $E=Dq-p$.
Use the notation of [the complex Gaussian calculation](all-graphs.md#1-evaluation-before-taking-the-pole)
with the internal incidence denoted here by $B$. In particular
$t$ is the diagonal matrix of heat resistances,
$L=B^t t^{-1}B$, $U=\det(L)\prod t_e$, $U_0$ is the original
tree polynomial and $\mathcal R=U/U_0$. Keep
$2^{-q}\pi^{-bq}$ outside, as in (3) of the mixed calculation.
For each complex insertion use
$$
                 \frac{I_e}{\mathcal R}\delta
                         +\sum_i J_{ei}\nabla_i ,
     \qquad J=t^{-1}B L^{-1},\qquad
     \delta=\overline{B_{\rm end}-A_{\rm end}} .
$$
Here $I$ is the unit endpoint current and the test is
evaluated at the harmonic positions after differentiation.
An edge derivative uses the negative of the same expression
in its specified direction. For the $q$ real insertions
use ordinary Wick pairs, each supplying
$$
                \tfrac12(J B^t)_{ef}/t_f
                       =\tfrac12(J B^t)_{fe}/t_e .             \tag{2}
$$
These prescriptions follow from the joint Gaussian by
dividing the inserted vectors by their edge times. The
remaining density is
$U^{-b}\exp(-|\delta|^2/\mathcal R)\prod_e dt_e$.
If $q$ is odd there is no pairing.

Order the times increasingly. A prefix of $i$ edges has
cycle rank $\ell_i$, and $a_i=1$ if it connects the two
terminals, zero otherwise. Write
$$
             k_i=\ell_i+a_i,\qquad
             \beta_i=i-D k_i+p a_i .
$$
In the [complex sector argument](all-graphs.md#2-the-ordered-sectors-and-the-two-excess-counts)
use $D$ exterior directions, with the common dilation
applied before the Gaussian and the factors of two already
removed. Thus $\beta_i\ge1$ before connection and
$\beta_i\ge0$ afterward. Equality to zero forces one
connected component with edges, containing both terminals,
which fills all its available exterior slots. In fact a
connected subgraph with $v$ vertices and $s$ edges uses
$(D-1)s$ slots and can use at most $D(v-1)-1$ by dilation,
or $D(v-2)+p$ when connecting the terminals. Sum the
inequalities on components. The full graph has $\beta_E=0$.

Use ratios $x_i=t_i/t_{i+1}$, $i<E$, and scale $t_E$.
Set $s_E=1$, $s_e=t_e/t_E$, and
$X=\prod_{i<E,\ a_i=1}x_i$. Then
$$
 U=t_E^q\psi\prod_{i<E}x_i^{k_i},\qquad
 \mathcal R=t_E X\,B_* .
$$
$\psi$ and $B_*$ are positive rational functions regular
and bounded away from zero on the closed cube. All
$J,I$ and harmonic voltages are regular there by the
same greedy-tree argument. In each pair use the larger
time in the denominator of (2). Let $j_i$ count pairs
both of whose edges are in the prefix.

**Counting the possible losses.** There are at least
$H k_i-p a_i$ complex insertions in the prefix. Indeed
the complex differential slots used on its edges have
rank at most $H(i-k_i)+p a_i$. For a component with only
one terminal or none, use incidence rank per coordinate,
since even a moving single terminal introduces no new
independent difference. In a connecting component one
has the internal slots and at most the relative motion.
It follows that the real insertions number at most
$i-H k_i+p a_i=k_i+\beta_i$. In particular
$2j_i\le k_i+\beta_i$.

For a term with $m$ complex endpoint factors
$\delta/\mathcal R$ pull out those denominators and
the relative factor of order $\bar h^p$ as in the
complex argument. At fixed shape, integration in scale
uses
$$
 \int_0^\infty t_E^{-m-p}
       e^{-|\delta|^2/(t_E X B_*)}\,\frac{dt_E}{t_E}
    =\Gamma(m+p)\left(\frac{X B_*}{|\delta|^2}\right)^{m+p}.
                                                               \tag{3}
$$
Here $E-bq-q/2=-p$. The coefficient $m=0$ vanishes
before this integration. Indeed in the generating polynomial
for the test derivatives, setting the complex endpoint
vectors to zero makes all inserted vectors exact differences
with zero endpoint values, including each realization of
the real variables. A nonzero such vector gives an internal
dilation killing the top coefficient. This also applies if
any inserted vector vanishes, since then the product is zero.

In logarithmic measure $dx_i/x_i$ the remaining power at
each proper ratio is at least
$$
        i-b k_i+p a_i-j_i=\beta_i+k_i/2-j_i\ \ge\ \beta_i/2 .
                                                               \tag{4}
$$
To see the $p a_i$ term, the $m$ denominators supply
$X^{-m}$ and (3) supplies $X^{m+p}$.

**The zero exponents.** At $\beta_i=0$ a zero exponent
requires even $k_i$ and exactly $k_i$ real insertions in
the prefix, all paired there. No pair crosses its boundary.
Multiply the coefficient by the indicated ratio powers,
retaining all terms at the given $m$. Its restriction to
$x_i=0$ is zero. Here are details of the cancellation.

The prefix fills all its internal differential slots and
the relative slot if present. Outside, the unit current
vanishes at this face and the complex source currents
are the grounded currents of the contracted graph, by the
tree formulas. A source in the prefix gives no outside
current. The real covariance on outside edges is exactly
the contracted covariance, by (2) with the prefix columns
removed. Indeed the corresponding columns of $J$ vanish
on those edges. Thus after summing the outside pairings
one has a Gaussian of real differences with the contracted
vertex grounded. Inside, the rescaled covariances depend
only on the prefix data, since the tree on the identified
prefix spans it and all paths to prefix sources stay there.
All real insertions in the prefix are already paired inside.
The outside product must fill exactly $D$ slots per
new internal vertex. At fixed outside real realization
the inserted vectors multiplied by their outside times are
differences with the contracted vertex fixed. Their dilation
therefore kills this product, including the case of a zero
edge. This proves the restriction claim before taking the
test coefficient. Equivalently one may keep a common
formal scalar for the endpoint factors throughout.

After $x_i=u_i^2$ the powers in (4) are nonnegative
integers. The remaining rational functions have common
denominator regular and nonvanishing on the closed cube.
Vanishing on each threatened face gives divisibility by
the product of its variables. This deals also with
intersections of faces and proves absolute convergence
of the Gaussian coefficient, without requiring absolute
convergence of separately signed Wick summands there.
Equation (3) and the [circle limit](all-graphs.md#taking-the-contour-limit)
now apply on the whole positive orthant. After the ratio
substitution the polynomial test and curve jets multiply
regular rational integrals on the cube, which can for
example be evaluated by the [geometric series with remainder](all-graphs.md).
A fixed derivative at an external endpoint also costs at
most one extra pole order by differentiation of the mean
and exponential.

## 2. The lost endpoint power

Let $C$ be a $q$-row basis of $\ker B^t$ as in the
[mixed Wick proof](mixed.md#wick-contraction-in-all-real-directions).
At the chosen times take its first row to be the unit
endpoint current $I^t$, the others any cycles in the
original graph. Write $\psi_e$ for the anticommuting
auxiliary column variables and set
$$
      M=C\,\operatorname{diag}(I_e\psi_e) .
$$
In this section the $q$ odd linear forms of interest are
the **row sums** of $M$, written $M\mathbf1$.

Choose a complex basis with the endpoint difference in
the first direction. For relative motion take the other
direction of variation in the second direction. Collinear
variations follow by continuity from independent ones.
After removing the internal incidence columns in the
first direction, choosing all $q$ complex endpoint
factors requires the product of these $q$ row sums, up
to an ordinary scalar. But the real rows have Wick
matrix
$$
 -\tfrac12 C\,\operatorname{diag}(\psi)\, C^t
       (CtC^t)^{-1} C\,\operatorname{diag}(\psi)\, C^t .
                                                               \tag{5}
$$
This follows from (2) because its diagonal correction is
killed by $\psi_e^2=0$. Every term pairing the first
real row contains another of the very same row sums,
using $C_{1e}=I_e$. Its product with all $q$ is zero.
The $k$ propagator derivatives can add only $k$ powers.
Thus $1\le m\le q-1+k$. With (3) this proves (1).

## 3. A two-loop replacement in two complex dimensions

Use endpoints numbered $0,1$ and internal vertices in order
$2,3,4,5$. Use the following oriented edges indexed from
zero in the displayed order.
$$
       (0,4),\ (0,3),\ (2,1),\ (3,5),\ (2,3),\ (4,2),\ (5,1).
                                                               \tag{6}
$$
The two first entries of each vertex position are
the complex coordinates $X_i^0,X_i^1$. Insert the test
$X_4^1 X_5^1$ and take $k$ derivatives in complex
direction zero on edge zero. In this section the endpoint
positions, including the real ones, are arbitrary.
Let $\mathcal P$ be the [normalized propagator](mixed.md#1-normalization-and-zero-tests)
and $\partial_0$ differentiation in direction zero of its
oriented argument. The output two-form is exactly
$$
       \boxed{\quad
       \frac{M_k}{80\pi^4}\,\partial_0^{k+2}\mathcal P ,
       \qquad
       M_k=\frac{k!}{(7/2)_k}\!
       \left(\frac83-
       \left(4-\frac4{3(k+2)}\right)
                 \frac{(1/2)_{k+1}}{(k+1)!}\right) .
       \quad}                                                   \tag{7}
$$
$(a)_j=a(a+1)\cdots(a+j-1)$, including $(a)_0=1$.
All $M_k$ are positive and $M_0=1$. Equality holds as
a density in the **effective resistance**, after integrating
only its shape variables. This lets one substitute (6)
on an individual edge even when the two endpoints are
later integrated. We justify that use below.

### The full two-form at fixed times

Temporarily use vectors $(\bar Z,x)$ as in the mixed
recursion. For the endpoint differences write $(\delta,x)$.
The output two-form is killed by this vector. Indeed lift
the endpoint variation to the dilation of the actual
internal variables relative to the first endpoint. Each
edge form is annihilated. With every internal slot already
present the added internal variation gives zero on its own.
The identity persists under the Gaussian integral and
also follows by the generating polynomial of the test.
It suffices to compute the coefficient of
$d\delta^1\wedge dx$, which determines the form on the
open set $\delta^0\ne0$ and hence everywhere by polynomiality.

The three complex slots in direction zero give only
endpoint currents, since the test has no derivative
in that direction. Thus the three odd row sums of
Section 2 are present. In each of the other two
directions the remaining auxiliary rows are the
**cycle** rows alone, because there is one additional
endpoint differential in each. Any endpoint mean in
these rows, real or complex, would repeat one of the
three row sums. Consequently both normal factors have
to hit the test, and both real factors have to form
one covariance pair. The extra $k$ derivatives contribute
exactly $(-I_0\delta^0/\mathcal R)^k$.

Here is the fixed-time minor identity used for the
remaining coefficient. It also gives a short polynomial
certificate for the sign. Write $D_{ei}$ for the full
incidence of (6), positive at the head. For each partition
of the seven edges into $X,Y,Z$ of sizes $3,2,2$, select
their auxiliary rows on axes zero, one and real
respectively. Define $\epsilon(X,Y,Z)$ by deleting
these seven rows, in the block incidence on internal
vertices followed by endpoint columns $(1,1)$ and
$(1,\mathrm{real})$. Take the determinant of the resulting
matrix times $(-1)^{21+\sum r}$ where $r$ ranges over
the **zero-based** deleted row indices. For $Y=\{i,j\}$,
$Z=\{s,t\}$ use
$$
 A_e=U I_e/\mathcal R,\qquad L_{ea}=U J_{ea},\qquad
 P_{st}=U (C^t(CtC^t)^{-1}C)_{st} .
$$
In the expression for $P$ the middle $t$ in $CtC^t$
is the diagonal matrix of times. The off-diagonal
covariance is $-P_{st}/(2U)$. The identity is
$$
 -\sum_{X,Y,Z}\epsilon(X,Y,Z)
     \Big(\prod_{e\in X} A_e\Big)
      (L_{i4}L_{j5}+L_{j4}L_{i5})P_{st}
                        =U^4 U_0 .                              \tag{8}
$$
For reproducibility, one expansion procedure is the following.
Take integral cycles and one path from 0 to 1 forming a
unimodular basis for the rows of $C$, so $\det(CtC^t)=U$.
Expand $P=C^t\operatorname{adj}(CtC^t)C$ by two-row
minors. Then $A=PD_{:1}$ and $L_{:a}=U p_a-Pt p_a$
where $p_a$ is a path to $a$ from 0. The latter expression
has the required divergence and zero resistance sum on
all rows of $C$. Insert these polynomials in the left of
(8) and collect. The [replay](mixed_all.py) uses all
210 partitions and compares every coefficient to the
right with the tree polynomials computed independently
by complementary incidence minors.

Thus the coefficient before $U^{-5/2}$ and the exponential
is $(\delta^0)^3 U_0/(2U^2)$ times the extra derivative
factor. The omitted normalization on this coefficient
is $2^{6-1-7}\pi^{-15/2}$ by (3) of the mixed calculation,
and on a single edge it is $\pi^{-5/2}$. Restoring the
factors of two on the other coefficients changes the
annihilating vector to $(2\delta,x)$ on both sides, so
the ratio calculated on $d\delta^1\wedge dx$ applies
to the whole form.


## 4. Resistance integral and iteration

Write $t_e=\lambda s_e$ with $\sum s_e=1$ and use the
ordinary simplex measure $ds$ in six independent entries.
Let $r=\mathcal R(t)=\lambda U(s)/U_0(s)$. The scalar
density from (8) transforms as
$$
 U(t)^{-9/2}U_0(t)\prod_e dt_e
             =r^{-11/2}dr\, U_0(s)^{-7/2}ds .
$$
The exponential becomes $e^{-(|\delta|^2+x^2)/r}$.
Together with $(\delta^0)^3$ this is precisely the
twice-differentiated edge density in the component
under consideration. The $k$ extra derivatives leave
$I_0(s)^k$ in the simplex integral. The constant ratio,
including the $1/2$ of (8), is therefore
$$
           \frac{1}{8\pi^5}\int I_0(s)^k U_0(s)^{-7/2}ds .
                                                               \tag{9}
$$

The underlying theta graph has branch lengths
$$
       a=s_0+s_5+s_1,\qquad b=s_2+s_6+s_3,\qquad c=s_4 ,
                   \qquad U_0=ab+bc+ca .
$$
Indeed a complementary pair of edges omits one edge
on each of two different branches. Splitting the two
length-three branches contributes $a^2 b^2/4$ times
independent uniform probability on two triangles.
Write
$$
          R=s_1/a,\quad S=(s_3+s_6)/b,\quad Z=bc/U_0 .
$$
The moments on the triangles are
$\mathbb E R^j=2/((j+1)(j+2))$ and
$\mathbb E S^i=2/(i+2)$. If $u$ is the current
departing 0 toward 4 and $v$ the current arriving at
1 from 2, equality of the voltage drops gives
$$
        (a+c)u-cv=aR,\qquad -cu+(b+c)v=bS .
$$
Hence $I_0=u=(1-Z)R+ZS$.

Apply the reciprocal simplex change
$(a,b,c)\mapsto(bc,ca,ab)/U_0$. It is its own inverse.
Its Jacobian in independent coordinates is $abc/U_0^3$.
In the new variables $(z_1,z_2,z_3)$ the density
$a^2b^2\,da\,db/(4U_0^{7/2})$ is
$$
            \frac14 z_1^{-1/2}z_2^{-1/2}z_3^{3/2}
                                   \,dz_1\,dz_2 .
$$
This has mass
$\Gamma(1/2)^2\Gamma(5/2)/(4\Gamma(7/2))=\pi/10$.
In particular the integral is absolutely convergent,
$Z=z_1$ has beta parameters $(1/2,3)$ and is independent
of $R,S$. Thus the normalized moment in (9) is
$$
 \sum_{i+j=k}\binom{k}{i}
 \frac{(1/2)_i (3)_j}{(7/2)_k}
       \frac{2}{(j+1)(j+2)}\frac{2}{i+2}
  =\frac{k!}{(7/2)_k}
       \sum_{i=0}^k\frac{(1/2)_i}{i!}\frac2{i+2} .
$$
For $f_i=(1/2)_i/i!$ the last summand is
$(4-4/(3(i+1)))f_i-(4-4/(3(i+2)))f_{i+1}$.
This proves (7), including strict positivity.

**Substitution.** At fixed times the joint internal
Gaussian is absolutely integrable on each coefficient.
Take the four new vertices first. The identity just
proved before the simplex integral is proportional to the
differentiated edge at resistance $r$, with the entire
dependence on the shape in (9). The four new vertices
have even total exterior degree, so their block can be
moved past the other slots without a sign. This proves
substitution in the stated Gaussian-first prescription,
including the common case with the original tangent mark.
The parent integral is absolutely convergent by Section 1
and the separate shape integral by (9).

**Sharp examples.** Start with the incoming-tail and
both-tail graphs of [the mixed calculation](mixed.md#4-graphs-attaining-the-bound).
On the edge there carrying $k$ derivatives perform the
replacement (6), placing all derivatives on its edge
zero. Repeat on that edge $s$ times in total. Keep the
old tests, add the two normal tests at every replacement,
and keep the old mark only for common motion.
Each replacement adds four internal vertices, six edges
and two loops. At $q=2+2s$ put
$$
       K=k+2s,\qquad
       W=\frac{\prod_{i=0}^{s-1} M_{k+2i}}{(80\pi^4)^s},
       \qquad C_K=\mathrm B(3/2,3/2+K).
$$
Applying (7) from the inside out gives respectively
$$
         W\frac{(-1)^K(K+1)! C_K}{4\pi^5 h^{K+2}},
              \qquad
         W\frac{(-1)^{K+1}K! C_K}{6\pi^5 h^{K+1}} .
                                                               \tag{10}
$$
These are nonzero for every $s,k\ge0$. Their orders
are exactly (1). At $s=1,k=0$ they give
$3/(4096\pi^8 h^4)$ and $-1/(6144\pi^8 h^3)$,
respectively.

The [record](mixed_all.json) also checks the beta moments
in (7) by direct expansion through $k=40$ and records
the two coefficients of (10) for the first several
orders.

~~~sh
python3 -B mixed_all.py | cmp - mixed_all.json
~~~
