# Finite angular systems for individual Wilson chambers

Fix a graph and the two prescribed orders on transverse straight Wilson lines in four-dimensional Chern–Simons theory. Allow **all holomorphic derivative orders independently** on the endpoint propagators. Use the compact positive heat prescription and scalar normalization of the [individual chamber series](../../../line-defects/4d-cs-crossing/chambers/README.md). Put $c=\cos\theta$, with $-1<c<1$.

After extracting the stated powers of $\sin\theta/(2\pi)$ and the spectral separation, all such individual coefficients belong to a computable finite-dimensional space over $\mathbb Q(c)$ of analytic functions, interpreted meromorphically when multiplied by rational functions. The space is closed under $d/dc$. Thus there is a finite rational differential system for **each ordered graph**, and all of its jet assignments reduce to that same system. At any fixed rational $c$ there is a finite rational spanning list of scalar periods at that angle. One can alternatively compute all angular Taylor series from finitely many scalar periods at the perpendicular angle.

The result applies before any colour, Ward or graph cancellation. It supplies finite reduction and does not identify the resulting constants with a prescribed list of zeta values.

For the particular case of direct exchanges, see the [perpendicular evaluation](perpendicular/README.md) and [checks of both reductions](../../../../notes/reviews/2026-12-13-wilson-jets.md).

For **any number of direct exchanges** at every transverse angle,
the [finite reduction](hyperlogs/README.md) gives convergent multiple
polylogarithms, with the same bound for all angular derivatives.
The [three-exchange formula](cubic/README.md) is elementary and the
[even four-exchange series](even/README.md) has four explicit constants
at arbitrary endpoint orders. Independent checks cover the
[angle formulas](../../../../notes/reviews/2026-12-13-wilson-angle.md) and
[regularization](../../../../notes/reviews/2026-12-13-wilson-hyperlogs.md).

## Two projective scalings

Use $v$ bulk vertices, $l$ endpoint slots, $E=(3v+l)/2$ edges, $h=E-v$, and $D=2v+l$ horizontal coordinates. Exclude the empty graph. Denote the endpoint orders by $j_e$ after summing them on each edge and put $J=\sum_e j_e$. First perform the full exterior contraction. Use only the surviving graphs in the [original chamber derivation](../../../line-defects/4d-cs-crossing/chambers/README.md#1-coordinates-and-signs). That calculation proves that every component touches both lines and that, term by term after spectral Gaussian integration, the subsequent heat and gap integrals converge absolutely. In particular the strong- and weak-edge estimates there apply separately with absolute forest and gap coefficients. This permits the independent exhaustion of the compact heat ranges. There is no new subtraction, distribution on a collision face or separate exchange of a possibly divergent bulk integral with a jet expansion.

Keep one of the two-axis order pairs: sort all free coordinates on each axis with the origin subject to the specified Wilson order. Write $g$ for the $D$ positive gaps and $t$ for the $E$ heat weights. Let $U,T$ be the separating forest and tree polynomials of the spectral network, and $M_e$ the signed forest numerator of the voltage on edge $e$. Write $X_e,Y_e$ for its horizontal differences, each a signed sum of consecutive gaps on its own axis. Set
$$
 H_0=\sum_e t_e(X_e^2+Y_e^2),\qquad H_1=2\sum_e t_e X_eY_e,\qquad
 H(c)=H_0+cH_1.
$$
After the two scale integrals the [ordered form](../../../line-defects/4d-cs-crossing/chambers/README.md#2-two-independent-scales) has denominator $U T^{h+J} H(c)^E$. Its numerator has factors $\prod_e t_e^{1+j_e}$, $\prod_e M_e^{b_e+j_e}$ with $\sum b_e=h$, and $v$ horizontal differences. The signed determinant, factorials and extracted powers are unchanged.

The bidegrees in heat weights and gaps of the numerator and denominator are
$$
 (E+J+v(h+J),\,v),\qquad
 (v+(v+1)(h+J)+E,\,2E).
$$
Their difference is $(-E,-D)$. Including ordinary measures therefore gives two independent scaling invariances. In logarithms the ratio density times $\prod t_e\prod g_i$ is invariant along the two constant vectors in the respective blocks. Instead of summing cubes with the largest heat weight and gap each set to one, fix **any** one heat weight and **any** one gap to one and integrate all others over the entire positive orthant. To verify equality, divide this chart according to the two maxima and subtract each maximal logarithm from its block. In either block the change of logarithmic differences has an integer matrix with integer inverse, so its absolute determinant is one. The regions tile the original charts and ties have zero measure. Absolute convergence was established before making this change.

## The common polynomial

In this chart with $m=E+D-2$ remaining variables use
$$
                     F(c)=U T H(c).
$$
Take the common pole $q=\max(1,h+J,E)$ and multiply the numerator by $U^{q-1} T^{q-h-J}H(c)^{q-E}$. Include one factor of each free variable to use logarithmic measures. Only integer monomials remain, for all jets. For each edge, the absolute-coefficient polynomial of $2X_eY_e$ is bounded on positive inputs by $X_e^2+Y_e^2$, since each difference has constant sign within its gap interval. Thus even with complex $|c|<1$,
$$
 |F(c)|\ge(1-|c|)\,UT H_0,\qquad
 \sum_{\alpha}|[x^\alpha]F(c)|\,x^\alpha \le (1+|c|)\,UT H_0 ,
$$
where $x$ denotes all free variables. The convex hull $P$ of the exponent support is independent of $c$. Indeed applying the bounds on logarithmic rays shows that the support functions equal that of $F(0)$ in every direction. Equivalently each cross term lies halfway between two diagonal exponents and the hull is unchanged. This also applies when an individual coefficient vanishes. If a numerator term survives, $P$ is full dimensional by the logarithmic convergence test. Each surviving monomial lies strictly inside $qP$ by the [signed numerator argument](../README.md#1-convergence-and-a-fixed-congruence-class) at any generic real angle. Thus it also converges at every interior angle, even where the physical polynomial specializes to zero.

### Reduction and differentiation

The [finite reduction](../README.md) works for this support with the following changes.

* Use all supported integral exponents, allowing entries greater than one, and the coefficient field $\mathbb Q(c)$. If a term has coefficient $a_v(c)$, multiply its deformed weight by $a_v(c)$. The deformation is only required to be analytic near unit deformation parameter. On any compact subdisk of $|c|<1$ the absolute-coefficient bound above controls its relative perturbation uniformly. No integral needs to be continued to zero deformation parameter.
* The convergence test and logarithmic integration by parts are unchanged. Multiply each left term in the affine relations by $a_v(c)$. The triangular determinant has nonzero diagonal $a_{v_0}(c)$ over the field. The proof uses the dimension $m+1$ of the homogenized support in place of the edge count. The [normalized-volume argument](../../../../notes/reviews/2026-12-13-rational-poles.md) applies verbatim to these integral exponent columns, including nonvertices. A generic lifted support may leave some interior columns unused.
* The indicial polynomials in the deformation parameter have coefficients rational in $c$. Clear parameter denominators and take the common nonnegative integer roots of the coefficient polynomials in the Taylor index. Formula (5) of the reduction additionally multiplies a sequence of shifts by the product of its $a_v(c)$. Consequently the exceptional Taylor coefficients are finite combinations over $\mathbb Q(c)$ of the original moments. The same recurrence gives identities of meromorphic functions on the disk, since the needed finite operations hold away from their finite exceptional sets.
* For each original moment of pole $q$, $d/dc$ multiplies its integrand by $-qH_1/H(c)$. The new monomials shift exponents by elements of $P$ and raise the pole by one, preserving strict interior membership. This differentiation is valid on compact subdisks by the same domination. Express the derivatives of the finite list through that list to obtain the stated rational differential system. The dimension argument uses $\mathbb Q(c)$ as the constant field for differentiation **in the deformation parameter**.

Per order pair, the dimension is at most $m!\operatorname{vol}_m(P)$. The heat block and gap block lie in coordinate simplices of respective degrees $2v+2$ and $2$, giving the explicit bound
$$
              \binom{m}{E-1}(2v+2)^{E-1}2^{D-1}.
$$
Take the sum of the bounds over all order pairs. For direct exchanges alone one may instead begin with the unintegrated endpoint densities. Each denominator is an integer power of $1+X_e^2+Y_e^2+2cX_eY_e$, after rescaling endpoints by the spectral modulus. For $n$ exchanges the common product then has degree $2n$ in $2n$ positive gaps. Hence $(2n)^{2n}$ is a further bound per order pair in that representation.

### Exceptional angles and perpendicular initial data

At an individual rational $c$ one may redo the deformation over $\mathbb Q$, discarding zero coefficients. For the angular solution, apply the scalar-equation argument of [Section 4](../README.md#4-recovering-the-unit-coefficient-periods-without-genericity-at-one) a second time, now at $c=0$ with $c$ itself the expansion variable, to the finite list of analytic moment functions. Their exceptional Taylor coefficients are just convergent moments at zero with polynomial factors from $H_1$. Thus finitely many perpendicular periods determine every Taylor coefficient and hence all values on the open interval. A meromorphic representation with an apparent pole at a requested angle is evaluated by removing the pole through the required finite derivative order. Equivalently use the Taylor series of the original target moment, for which the same scalar-equation algorithm applies.

For a single moment with pole $q$ and positive monomial numerator the tail of its series after degree $K$ is bounded absolutely by its perpendicular value times
$$
 (1-|c|)^{-q}-\sum_{j=0}^K\binom{q+j-1}j |c|^j .
$$
Indeed $|H_1/H_0|\le1$ under that positive integral. A polynomial prefactor requires only finite shifts. This bound and the [original dyadic enclosure](../../../line-defects/4d-cs-crossing/chambers/README.md#4-rational-series-and-explicit-truncation) apply also when the differential equations have singularities inside the disk.

## A sharp two-dimensional angular example

With one exchange and one sign choice the reduced moments take the form
$$
 R_a(q)=\int_0^\infty\frac{u^{a-1}du}{(1+2cu+u^2)^q},\qquad
                   0<a<2q,\qquad a,q\in\mathbb Z .
$$
The support interval has length two. The first value is $R_1(1)=\arccos(c)/\sqrt{1-c^2}$, with $(1-c^2)R'_1(1)=cR_1(1)-1$ where the prime differentiates the angle parameter. Reflection gives $R_{2q-a}(q)=R_a(q)$. At level two direct differentiation of the reciprocal quadratic, retaining its value one at zero, gives
$$
 R_2(2)=\frac{1-cR_1(1)}{2(1-c^2)},\qquad
 R_1(2)=R_1(1)/2-cR_2(2).
$$
For $1\le a<2q-2$ the two regular equations are
$$
 R_a(q)+2cR_{a+1}(q)+R_{a+2}(q)=R_a(q-1),\qquad
 cR_{a+1}(q)+R_{a+2}(q)=\frac{a}{2q-2}R_a(q-1).
$$
At adjacent values of $a$ these determine the interior entries with determinant $1-c^2$, then the first and last by substitution and reflection. The span is exactly two-dimensional over $\mathbb Q(c)$ since $R_1(1)$ has a nonintegral singularity exponent at $c=-1$ and the second-level relation recovers one. At $c=0$ the individual moments equal $\mathrm B(a/2,q-a/2)/2$.

[The exact checks](checks.py) test 1,728 moment reductions, including 576 beta values, and the bidegrees, support rank, cross-term hull and two scale changes in 684 gap orderings. These comprise all 600 ordered gap choices across four direct exchanges with nonuniform jets, 36 for a five-exchange example and 48 in four connected examples including a ring and a five-order path. The large systems themselves are not tabulated. [Receipt](checks.json)

~~~sh
python3 -B checks.py | cmp - checks.json
~~~
