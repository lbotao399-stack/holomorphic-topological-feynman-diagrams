# Holomorphic poles of arbitrary two-point graphs on a curve

Let $G$ be a finite connected graph on two distinguished points
$A,B$ and $n$ integrated points of $\mathbb C^3$, with $E$
oriented edges and $\ell=E-n-1$ loops. Insert the full angular
propagator of [the chain calculation](README.md) on each edge.
Take $r$ marked antiholomorphic one-forms at integrated vertices,
with a holomorphic polynomial test. We take the component with
one remaining antiholomorphic differential, so
$$
                 r=3n+1-2E=E-3\ell-2\ge0 .
$$
The two points are on one smooth holomorphic curve $C$.
We compute the common tangent component and take **all**
its small-circle holomorphic poles as in
[the curve convention](README.md#3-every-holomorphic-pole-on-a-curve).
Allow any $k$ holomorphic derivatives on the two endpoint
positions before restriction to the curve.

**Result.** Every pole coefficient at upper total resistance
$R$ is an explicit polynomial in $R$. It is computed on
compact rational cubes with no denominator zeros, using just
the last saturated connecting edge set in each ordering of
the resistances. Section 4 gives a convergent rational series
with explicit geometric error for every such scalar cube.
The constant coefficient in $R$ has the following sharp rule.

| Marks $r$ | Term producing the constant | Maximum pole order |
|---:|---|---:|
| 0 | change of the two endpoint tangents | $\ell+2+k$ |
| 1 | common endpoint tangent | $\ell+1+k$ |
| $\ge2$ | none | no pole |

For a fixed graph, the [support theorem](support.md) gives a
necessary and sufficient count for some test to detect a pole.

Both nonempty bounds are attained for **every** loop count
and derivative order. When $r=0$ the curvature factor vanishes
on an affine line. Each contribution in the middle column
has an absolutely convergent integral on the entire positive
heat domain after the Gaussian, for separated endpoints.
The full pole polynomial also includes terms of positive
degree in $R$. They are given explicitly below. In particular
the constant term is a statement about the specified
large-resistance convention. No freedom of adding local
distributions at the diagonal is being fixed.

## 1. Evaluation before taking the pole

Use nonzero separations $B-A$, denoted by $\Delta$,
and write $\delta=\bar B-\bar A$,
$\rho=\delta(\Delta)$. Let $D$ be the incidence matrix
of the oriented differences, with head positive. Write
$D_I$ for its internal columns. For positive resistances
$t_e$ let $t$ be their diagonal matrix. Define
$$
 L=D_I^t t^{-1}D_I,\qquad
 U=\det(L)\prod_e t_e,\qquad U_0=\sum_{T}\prod_{e\notin T}t_e ,
              \qquad \mathcal R=U/U_0 .
$$
The sum is over spanning trees of the original graph.
By expansion in minors $U$ is the analogous sum after
identifying $A,B$. Indeed each maximal incidence minor
has determinant $\pm1$ for a spanning tree with one grounded
vertex, by leaf elimination, and zero otherwise. Equivalently
$U$ uses the spanning two-forests separating the endpoints.
Let $v$ be the harmonic voltage with values $0,1$ on $A,B$.
A further Schur complement including $B$ gives the energy
$\sum_e (Dv)_e^2/t_e=U_0/U$. Thus
$$
           I=\mathcal R\, t^{-1}Dv,\qquad
           J=t^{-1} D_I L^{-1}
$$
are the unit endpoint current and the currents from internal
sources with both endpoints grounded. Use the unambiguous
empty matrices when $n=0$. A graph with a zero or repeated
difference gives zero by the exterior product and can be
removed immediately.

Write $\eta$ for the differential that evaluates the chosen
variation at the endpoints. For fixed barred endpoint
vectors $a,b$, the differentiated edge differences in (1)
of the chain calculation are now the columns of one-forms
$$
             W_e=\sum_i (D_I)_{ei}d\bar X_i+
                              (D_{eA}a+D_{eB}b)\eta .
$$
In each edge take the two-form obtained by inserting
$$
             Y_e=\frac{I_e}{\mathcal R}\delta+
                                 \sum_i J_{ei}\nabla_i           \tag{1}
$$
in the first slot of the three-coordinate volume form
on $W_e$. Multiply those even forms and then the $r$ marks
in their specified order. Take the coefficient of the
internal three-forms in vertex order followed by $\eta$.
Apply this polynomial differential operator to the test
and evaluate at
$$
                       X_i=A+v_i\Delta .
$$
Write $P$ for the resulting scalar.

After extracting $(-2\pi\mathrm i)^{3n}/(4\pi^2)^E$
the full finite-cutoff answer is
$$
            \int_{\sum t_e\le R} U^{-3}
                       e^{-\rho/\mathcal R} P\,\prod_e dt_e .
                                                               \tag{2}
$$
The orientations here use the actual edge differences.
To compare directly to the **reduced** chain form orient
all its edges forward, since its last reversal and the
extra minus in its normalization cancel. For a numerical
evaluation the exterior coefficient is the determinant
with one auxiliary column per edge, as in
[the chain proof](README.md#2-derivation), inserting
$Y_e$ in those columns.

Indeed the Gaussian covariance at internal vertices is
$L^{-1}$, and its mean is the displayed harmonic extension.
The exponential-source argument of the chain calculation
replaces a barred edge by $t_e Y_e$. These factors and the
three inverse Gaussian determinants convert the Schwinger
powers exactly into $U^{-3}$. Each endpoint derivative on
the test is now the sum of $(1-v_i)\nabla_i$ at the first
end or $v_i\nabla_i$ at the second. A derivative on the
exponential contributes respectively $\delta/\mathcal R$
or $-\delta/\mathcal R$ in its direction. Thus every
endpoint word still uses (2), with the resulting polynomial
as numerator. All these operations are first performed at
fixed positive times.

## 2. The ordered sectors and the two excess counts

Use $h$ for the separation of the two curve parameters and
$h_0$ for their midpoint. Near $h=0$ define
$$
 \begin{aligned}
 \delta &=\bar h\,N,\qquad
 a=\overline{C'(h_0-h/2)},\qquad b=\overline{C'(h_0+h/2)},\\
 b-a&=\bar h\,K,\qquad H=N(\Delta/h),\qquad
                             \rho=|h|^2 H .
 \end{aligned}
$$
These are analytic expressions in $h,\bar h$ after removing
the indicated differences. In particular $H$ at zero is
$|C'(h_0)|^2>0$. The endpoint vector enters the coefficient
of $\eta$ linearly. Split it into the common motion $(a,a)$,
indexed by $d=0$, and the relative motion $(0,K)$, indexed
by $d=1$ with one factor $\bar h$ outside.

In each motion replace $\delta/\mathcal R$ in (1) and in
endpoint derivatives by $yN$ and call the coefficient of
$y^m$ in the resulting scalar $P_m$. Thus the factor to
restore is $\bar h^{m+d}/\mathcal R^m$. All dependence
of $P_m$ on the times is through $v,I,J$.

Order the edges so $t_1<\cdots<t_E$. For each nonempty
prefix $S_i$ of the first $i$ edges let $\ell_i$ be its
cycle rank and $a_i=1$ if the two endpoints are connected
in it, zero otherwise. Set
$$
                    \beta_i=i-3\ell_i-a_i(3-d).                \tag{3}
$$
The following two statements are crucial.

1. For a nonzero motion, $\beta_i\ge1$ before connection
   and $\beta_i\ge0$ afterward. When $\beta_i=0$ the edges
   form a single connected graph containing both endpoints.
   We call that prefix saturated.
2. If $S_i$ is saturated and some larger prefix is also
   saturated, $P_m$ vanishes at the face
   $t_i/t_{i+1}=0$ in the ordered sector.

Here are the proofs. In a connected subgraph with $k$ edges,
$v_*$ incident vertices and cycle rank $l$, its product of
edge forms uses $2k$ slots. Its relative differences have
dimension $3(v_*-1)$ and all two-forms annihilate the same
dilation, so $2k\le3(v_*-1)-1$, or $k\ge3l+1$.
One can prove this before taking the Gaussian. It also
holds directly on the generating polynomial in (1),
since the $t_eY_e$ are exact differences of vertex
potentials. A nonzero difference in the subgraph supplies
the dilation vector and a zero edge insertion already
kills the product. When both endpoints are in the component,
only $3(v_*-2)+d$ slots are available. For common motion
this follows by subtracting $a\eta$ from all internal
$ d\bar X_i$. For relative motion there is just the one
additional direction $\eta$. Thus $k\ge3l+3-d$ in the
connecting component. Summing gives the first assertion,
including connectedness at equality.

### Coordinates at a face

In the ordered sector put
$$
 t_e=(R/S)x_E s_e,\qquad
 s_e=\prod_{e\le i<E}x_i,\qquad S=\sum_e s_e,\qquad 0<x_i<1 .
$$
Use $x_E=\sum t_e/R$. The absolute volume is
$(R/S)^E\prod_i x_i^{i-1}\,dx_i$. It follows by using $t_E$
first as the common scale and rescaling it at fixed ratios.
The greedy spanning trees of the original and identified
graph give
$$
 \begin{aligned}
 U&=(R/S)^{\ell+1}\prod_i x_i^{\ell_i+a_i}\,\psi ,\\
 U_0&=(R/S)^\ell\prod_i x_i^{\ell_i}\,\psi_0 ,\\
 \mathcal R&=(R/S)\,X\,B,\qquad X=\prod_{a_i=1}x_i,\qquad
                    B=\psi/\psi_0 .                           \tag{4}
 \end{aligned}
$$
Here $B$ in (4) and the sector formulas denotes the positive
ratio alone. Both polynomials have positive coefficients and
a nonzero constant term. Indeed on every prefix a greedy tree
takes a maximal forest, so its complement has the minimum
cardinality there simultaneously. Identification increases
the prefix cycle rank precisely by $a_i$.

All entries of $v,I,J$ are rational functions regular on the
closed cube with denominator $\psi$ or $\psi_0$. For $I$ take
the signed unit path in each original tree, averaged with
its cotree weight in $U_0$. For each column of $J$ do the
same with the path from the identified ground to the
source in a tree of the identified graph. For $v_i$ use
the indicator of attachment to endpoint $B$ in the
corresponding two-forest. To verify the path formula, the
tree paths have the required divergence. In a cycle sum
of resistance times path current, removing the path edge
produces a separating two-forest whose cotree weight now
includes that edge. The signed crossings of the same cut
by a cycle cancel. The voltage formula follows by the same
cut argument, or by solving the internal Dirichlet equation
by minors. Canceling the common monomials in (4) proves
regularity.

### Nested saturated prefixes

Take a saturated $S_i$ at $x_i=0$, holding the other ratios
positive. Every surviving original tree contains a spanning
tree of this prefix, hence $I_e=0$ outside it. In the
identified graph each surviving tree contains a spanning
tree on the identified prefix. On edges outside the prefix
the $J$ columns therefore give exactly the grounded
currents of the graph after contracting this prefix to its
ground. Indeed tree choices there and inside the prefix
are independent and their weights multiply. A source
inside the prefix gives zero outside. In particular on
the outside edges the inserted vectors are exact differences
of potentials for which **all** prefix vertices agree,
after multiplying by the positive outside resistances.

If $S_j$ with $j>i$ is also saturated, the first product
uses every internal slot on $S_i$ and, for $d=1$, the
endpoint slot. In common motion use the shifted differentials
as above, in which all edge differentials omit $\eta$.
The remaining edges of $S_j$ must fill exactly the new
internal slots relative to the contracted ground:
$$
 2(j-i)=3\big(|V(S_j)|-|V(S_i)|\big).
$$
The contracted current differences just described give
a nonzero common dilation annihilating all these forms
unless some inserted vector is zero, which already gives
vanishing. Their product thus cannot fill these slots.
This proves the second assertion before extracting any
$y$ coefficient. Since the denominators are regular, the
numerator of $P_m$ is divisible by the product of all these
earlier saturated $x_i$.

One more consequence is useful. When a saturated prefix
exists, the coefficient with **no** endpoint-current
factor on its edges vanishes. With those factors absent,
the inserted vectors there come from exact potential
differences with both endpoints at zero, so the same
dilation is an internal variation. It kills the top
product even in the relative motion. In particular
$P_0=0$ in any sector with a saturated prefix.

## 3. Formula for every pole

If there is no saturated prefix, the sector contributes
zero to every pole. Otherwise let $j$ be the **largest**
index with $\beta_j=0$. For $m\ge1$ set $b=m+d$.
The contribution to the meromorphic polar part is the
principal part at $h=0$ of
$$
 \boxed{\displaystyle
   \frac{(b-1)!}{h^b H^b}
   \int_{[0,1]^{E-1}}
       \left.
       \left((R/S)^{r+d-1}\,
             \frac{B^d}{\psi^3}\,P_m\right)
       \right|_{x_j=0,\ \bar h=0}
       \prod_{i\ne j} x_i^{\beta_i-1}\,dx_i .
 }                                                             \tag{5}
$$
Here evaluation of $H$ outside the integral also sets
$\bar h=0$, so $H=\overline{C'(h_0)}(\Delta/h)$.
This uses $B$ in the sense of (4). The $h$ dependence of
$P_m$ through the two original endpoint positions is still
retained. Cancel each apparent negative exponent at an
earlier saturated face by the divisibility just proved.
A pole coefficient of order $l\ge1$ uses the Taylor
coefficient of degree $b-l$ of the expression after
removing $h^{-b}$. Sum over the sectors, both motions
and the finitely many powers. The $d=0$ terms require
$r\ge1$ and the $d=1$ terms have power $R^r$.

This algorithm also allows holomorphic derivatives directly
on **any** propagator, before assembling (1). A derivative
in its oriented difference gives the corresponding component
of $-Y_e$ as an extra factor, by differentiating the heat
exponential. All barred occurrences use the same shifted
means since centered barred covariances vanish.
Include these derivatives in $k$. Neither additional current
powers nor the differentiated tests change the preceding
exterior vanishing proofs.

### Taking the contour limit

Substituting (4) into (2), a term at $m,d$ has density
$$
  h^{-b}\, (|h|^2/X)^b
      e^{-|h|^2 H S/(RXB)}
      (R/S)^{r-1-m}\frac{P_m}{\psi^3 B^m}
                 \prod_i x_i^{\beta_i-1}\,dx_i .               \tag{6}
$$
At separated points this is absolutely integrable:
before connection all exponents exceed $-1$ and after
connection the exponential beats any inverse power.
Thus the integrations at fixed total upper resistance
are limits of the stated positive-time Gaussian prescription.

For the limit, in the expression after $h^{-b}$ replace
$|h|^2$ by an independent positive parameter $s$ and
treat $h,\bar h$ as two independent complex variables
on a small bidisk. There $\operatorname{Re}H$ is
uniformly positive. If every $\beta_i>0$,
$(s/X)^b e^{-sHS/(RXB)}$ is uniformly bounded,
and goes to zero pointwise in the interior for $b>0$.
For $b=0$ there is no possible negative power of $h$.
With a saturated face, $m=0$ is absent and $b\ge1$.
Use $X'=X/x_j$ and substitute
$$
                         t=s/(X'x_j).
$$
Then $(s/X)^b\,dx_j/x_j$ gives $t^{b-1}dt$ with
reversed endpoints. The lower endpoint $s/X'$ tends
to zero. All other singular powers have been canceled,
so a constant times $t^{b-1}e^{-\epsilon t}$ for some
$\epsilon>0$ is a majorant, uniform on the bidisk.
Taking $s$ to zero sets $x_j=0$ in all the smooth factors,
and the remaining integral is
$(b-1)!(RB/(HS))^b$. This proves the density in (5).

The convergence is locally uniform with all Taylor
coefficients on the bidisk, by the same estimates.
On the actual circle set $s$ to the square of its radius.
For the coefficient of order $l$, a term
$h^{a-b}\bar h^v$ survives angular integration only if
$a+l-b=v$. Its remaining factor is $s^v$.
The uniform Taylor bounds thus leave only $v=0$,
proving (5) for all the contour coefficients, including
when high derivatives are present.

### Constant term and sharp degree

If $r+d=1$ the full graph is saturated, so $j=E$ and the
scale factor in (5) is one. In fact here the integral in
(6) extends absolutely through $0<x_E<\infty$ with $R$
held fixed in the coordinates. Make the same substitution
$t=|h|^2/(X' x_E)$ over that whole half-line. All the
remaining factors are independent of the common scale,
and the same majorant proves absolute convergence for each
separated pair of endpoints. Thus no subtraction at either
end is needed for this contribution. For $r+d>1$ (5) has
strictly positive degree in $R$. The table concerns the
constant in the resulting polynomial of pole coefficients.
It does not assume convergence of unrelated nonlocal terms.

To bound $m$ in the constant term, for common motion
subtract $a\eta$ from the internal differentials. Only
a mark can supply $\eta$, leaving the edge product in
the internal coordinates alone. For relative motion no
mark is present. In either case the determinant with one
auxiliary column per edge contains the $3n$ internal
incidence columns. The edge columns supplying $y$ all
lie in the $E$-dimensional space with edge vectors parallel
to $N$. It contains the $n$ independent incidence columns
in that same direction, by applying $D_I$ to scalar
potentials times $N$. Hence at most $E-n=\ell+1$
independent $y$ columns can occur. The extra derivatives
supply at most $k$ further powers. This proves the
two upper bounds of the table.

## 4. Scalar evaluation and sharply nonzero graphs

The scalar factors in (5) are integrals of rational
functions on the compact cube with denominators that
are powers of $\psi,\psi_0,S$. All other coefficients
can be kept as polynomials in external data.
The canceled monomial factors are removed by exact
division of the numerator. This gives a geometric
series evaluator even with large current powers.
For example combine the denominators into $Q$, with
$1\le Q\le M=Q(\mathbf1)$ by the positive coefficients.
Use
$$
     Q^{-1}=\frac1M\sum_{j=0}^{\infty}(1-Q/M)^j.
$$
Each term times a polynomial numerator integrates by the
product of $1/(a_i+1)$ on monomials of degrees $a_i$.
After $J$ terms the absolute error is at most the sum of
absolute numerator coefficients times $(1-1/M)^J$.
The statement is coefficientwise for formal external
data. It supplies an exact convergent algorithm
independently of any finite period reduction of that cube.

### The first curvature pole

For one internal point $X$ there are two forward
propagators and no marks. Their determinant in the
[chain coordinates](README.md#ordered-simplex) is
$$
   \det(K_1,K_2,b-a)=T\det(\nabla_X,\delta,b-a).
$$
Thus the normalized uncut result at the common variation is
$$
 \frac1{\rho^2}\int_0^1
   \big(\det(\nabla_X,\delta,b-a)F\big)(A+u\Delta)\,du .
                                                               \tag{7}
$$
Here $K_1,K_2,T$ refer to the two-edge chain only.
The coefficient of the double pole is
$\det(\nabla_X F,\overline{C'(h_0)},
\overline{C''(h_0)})/|C'(h_0)|^4$ at the midpoint.
For $C(w)=(w,\kappa w^2/2,0)$ and $F=X^2$,
the second normal coordinate, the entire answer is
$$
                   \frac{\bar\kappa}
                        {h^2(1+|\kappa h_0|^2)^2}.
$$
This is distinct from the contribution of the longer
chains with a mark. It comes from the changing tangent
of the two endpoints.

### Every loop count

Take the same parabola at midpoint zero. Use $\ell+1$
internally disjoint ordered paths between the same two
points, with edges forward and internal vertex order along
each path. An unmarked path with two internal vertices
$X,Y$ has degree zero left at the endpoints. Its determinant
is $\det(K_1,K_2,K_3)=T^2\det(\delta,\nabla_X,\nabla_Y)$.
For the test $X^1Y^2$ it gives $1/(2h)$ after the simplex
and unbounded scale integrations. For a path with one
tangent mark at $X$ use the common motion alone. Its
edge determinant is unchanged since the extra slot comes
from the mark. It gives the same $1/(2h)$.

For $r=1$ take one marked and $\ell$ unmarked such paths.
For $r=0$ replace the marked path by (7). Take the product
of the indicated polynomials. Since the unmarked paths
fill all their internal slots and are even, the integrals
in the constant sector factor with the stated signs.
At $k=0$ the two highest coefficients are respectively
$$
                        2^{-\ell-1},\qquad 2^{-\ell}\bar\kappa .
$$
Indeed at these symmetric points $\delta=(\bar h,0,0)$
and $b-a=(0,\bar\kappa\bar h,0)$. Before holomorphic
endpoint differentiation the powers of $h$ in the two
answers come solely from $\Delta^0$. Applying $k$
derivatives at $A^0$ multiplies these coefficients by
$(\ell+1)(\ell+2)\cdots(\ell+k)$ and
$(\ell+2)(\ell+3)\cdots(\ell+1+k)$ respectively, with
the empty product one. This proves sharpness including
arbitrarily many endpoint derivatives.


## 5. Exact checks

The [replay](all_graphs.py) uses the connected simple graphs in
the graph atlas through seven vertices, identifying internal
relabelings and exchange of the two distinguished vertices.
There are respectively $2,6,27,112,927$ cases at
$(n,E)=(1,2),(2,3),(3,5),(4,6),(5,8)$. On each graph it
compares a grounded Laplacian solve with independent sums over
trees and two-forests at positive rational data. It computes the
exterior polynomial directly by the full determinant. On all 62
nested saturated faces passing the counting tests it restricts
the forest sums to maximal prefix rank and obtains zero on the
whole polynomial in $y$ by interpolation. These are checks at
the specified other ratios, independent of the proof of
divisibility for arbitrary ratios.

For the sharp families it checks 175 full determinants through
six loops. Splitting the derivatives among branches and doing
the individual scale and simplex integrations gives 266 checks
of both highest coefficients through derivative order 18.
The [output](all_graphs.json) can be replayed here with

~~~sh
python3 -B all_graphs.py | cmp - all_graphs.json
~~~

For all graphs built by series and parallel joins the
[conductance recursion](series.md) evaluates the constant
contributions by **finite rational operations**, including
each propagator derivative.
