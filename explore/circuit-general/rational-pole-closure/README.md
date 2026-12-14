# Effective finite reduction at every rational pole on a fixed graph

Fix a connected graph and a common positive denominator for the rational Schwinger powers and pole. There is a **terminating rational algorithm** producing a finite list of absolutely convergent scalar integrals on the original graph through which every such integral reduces. The algorithm gives an upper bound on the stabilization level. In particular it applies with half-integral poles and integer powers, and also to mixed integer and half-integral powers. No assumption on the arithmetic independence of periods enters the reduction.

The [earlier fixed-core theorem](../core-period-stabilization/README.md) gives eventual stabilization at integer poles by finiteness of relative cohomology on sectors. It leaves the level existential. Here all integrations by parts use convergent integrands on the original graph. The finite generators themselves have the original, undeformed Kirchhoff denominator, with no new face or auxiliary periods. The bound can be large and gives neither a minimal basis nor an evaluation in named constants.

The same construction gives [finite angular systems](wilson/README.md) for Wilson chambers with independent jet orders. At right angles the [four-exchange calculation](wilson/perpendicular/README.md) reduces arbitrary derivatives to three explicit constants.

The [initialized equation](initial.md) evaluates all levels and
all source words at once. Its size bound is the normalized volume,
and its initial vector uses gamma derivatives at rational arguments.
The nilpotence index is determined exactly by the lower faces.

The [graph heights](seeds.md) reduce the initial constants to
ordinary zeta values at integer pole, with powers of $\pi$ and
$\log 2$ at strictly half-integral pole and integral edge powers.
The [equation for nonzero displacements](displacement.md) covers
all admissible local bulk graphs. It gives a closed theta
family with sharp differential orders.

## 1. Convergence and a fixed congruence class

Let $E$ be the number of edges and $n$ the loop number. Write $v$ for the $E$-component indicator vector of a tree complement, also called a cotree. In the [projective normalization](../core-period-stabilization/DERIVATION.md#1-statement-and-normalization) put the last resistance equal to one. Denote the remaining $m=E-1$ coordinates by $t$, and omit the last component of each exponent in this chart. Write $V$ for the set of these shortened vectors, so
$$
 U(t)=\sum_{v\in V} t^v,\qquad
 I(q,a)=\int_{(0,\infty)^m} t^a U(t)^{-q}
                              \prod_{i=1}^m \frac{dt_i}{t_i}.
$$
The missing edge power is $nq-\sum_i a_i$. All powers in this note are the Schwinger powers, before subtracting one for ordinary Lebesgue measure. With $E=1$ the chart is a point and the period is one when the specified powers are allowed. Assume $E>1$ and $q>0$.

Let $P$ be the convex hull of $V$. Absolute convergence means precisely
$$
                    a\in\operatorname{int}(qP)                         \tag{1}
$$
in the full space $\mathbb R^m$. Indeed, in logarithms $x_i=\log t_i$ the positive integrand is bounded above and below by positive constants times
$\exp(a\cdot x-q\max_{v\in V}v\cdot x)$. Interior membership gives uniform exponential decay. Otherwise there is a ray with nonnegative growth exponent. The exponent is Lipschitz, so even a tube of fixed radius about that ray gives divergence. In particular a lower-dimensional polytope gives the empty family. Interior points have strictly positive full edge powers since every cotree coordinate is nonnegative and no coordinate is constant on a full-dimensional $P$.

For signed finite numerators collect equal powers first. Absolute convergence of the whole integrand implies (1) for every surviving monomial. In a violating direction take the terms with largest growth. Their restriction to transverse translations is a nonzero linear combination of distinct exponentials, since equal growth along the ray makes distinct exponents distinct on the transverse space. Choose a bounded open transverse patch where that sum is bounded away from zero. The smaller terms decay relative to it. This contradicts integrability on the tube.

Work separately at fixed residues modulo one of $q$ and of the entries of $a$. The missing power's residue is then fixed too. There are finitely many such choices. At each level the finite set of admissible exponents is obtained by (1), using rational inequalities. Addition of any $v\in V$ maps these exponents to admissible exponents at $q+1$. In particular
$$
                 I(q,a)=\sum_{v\in V} I(q+1,a+v).                    \tag{2}
$$

## 2. Deforming the coefficients

Choose nonnegative integer heights $w_v$ so that for each affinely dependent subset of $V$ its heights do not agree with an affine function on that subset. It suffices to avoid one nonzero rational linear relation per dependent subset. These finitely many conditions are decidable by rational elimination. For example enumerate $V$ and try heights $w_j=B^j$ at increasing positive integers $B$. Each forbidden relation then excludes only finitely many $B$.

For a positive real parameter $s$ define
$$
 F_s(t)=\sum_v s^{w_v}t^v,\qquad
 I_s(q,a)=\int t^a F_s^{-q}\prod_i\frac{dt_i}{t_i}.
$$
Convergence is unchanged. Near any positive $s$ the ratios of the individual terms to the sum are uniformly bounded and the relative perturbation of $F_s$ is uniformly small. The binomial series proves analyticity and permits termwise differentiation. In particular $I_1=I$.

At two successive levels $q-1>0$ and $q$, take any admissible $b$ of the lower level and any rational affine function $L$ of the cotree coordinates. Then
$$
 \sum_{v\in V} L(v)s^{w_v} I_s(q,b+v)
                 = L\big(b/(q-1)\big) I_s(q-1,b).                     \tag{3}
$$
The constant equation is multiplication by $F_s$. For each linear coordinate use the corresponding logarithmic derivative of $t^b F_s^{1-q}$. The primitive decays exponentially in logarithms, and the differentiated terms are all absolutely integrable by (1). There are no face contributions. No step of the reduction below lowers $q=1$.

## 3. Why the rows have full rank above the edge count

**At every $q>E$, the left sides of (3) span all admissible columns over $\mathbb Q(s)$.** The height choice is made once for the graph.

For a column $a$ minimize $\sum_v w_v c_v$ over
$$
          c_v\ge0,\qquad \sum_v c_v=q,\qquad \sum_v c_v v=a.
$$
Denote the minimum by $h(q,a)$. The feasible set is nonempty and compact. The support $S$ of an optimizer is affinely independent. Otherwise a relation among the supported vectors, with coefficients summing to zero, allows variations in both directions. Optimality forces the heights to annihilate every such relation, contrary to the height choice. The optimizer is unique, since the average of two distinct optimizers would have affinely dependent support.

Now $|S|\le m+1=E$, so some $v_0$ has $c_{v_0}>1$. Take $b=a-v_0$. Reducing that coefficient by one preserves the support. The point $b/(q-1)$ is interior in $P$, because a supporting hyperplane containing it would contain $S$ and hence $a/q$. Thus the lower row exists and lies in the correct congruence class. Its minimizing coefficients are the ones just obtained, since any improvement also improves the optimizer for $a$. Take $L(v_0)=1$ and $L=0$ on $S\setminus\{v_0\}$, possible by affine independence.

Choose this row for each column. Multiply row $a$ by $s^{h(q-1,b)}$ and column $a'$ by $s^{-h(q,a')}$. The resulting entry at $a'=b+v$ has exponent
$$
                   h(q-1,b)+w_v-h(q,b+v)\ge0.
$$
The diagonal entry is one. Off the diagonal, a nonzero entry of exponent zero must use $v\notin S$ and has optimizer supported on $S\cup\{v\}$, by uniqueness. Ordering by increasing optimizer support size therefore yields an upper triangular limit with diagonal one as $s$ decreases to zero. This proves the full-rank assertion for the original polynomial matrix. Only the proof uses these possibly fractional scaling exponents. For computation it suffices to generate (3) for $L=1,v_1,\dots,v_m$ and use ordinary rational-function row reduction.

## 4. Recovering the unit-coefficient periods without genericity at one

Take the finite column $Y(s)$ listing all admissible $I_s(q,a)$ of the fixed residues at $0<q\le E$. Write $R$ for its length. If $R=0$ there are no higher admissible columns by the subtraction argument. Otherwise (3) expresses any higher integral as a rational row times $Y(s)$. This holds as a meromorphic identity near one even if a chosen minor vanishes there.

Differentiating each low entry gives
$$
 \frac{d}{ds} I_s(q,a) =
     -q \sum_v w_v s^{w_v-1} I_s(q+1,a+v).
$$
Lower only the highest resulting level by (3). This finite calculation produces $Y'=A(s)Y$ with a rational $R$ by $R$ matrix. The following step is essential when $A$ has a pole at $s=1$.

For each component $f$ take its coordinate row $u_0$ and form $u_{i+1}=u_i'+u_i A$. The first dependence among $u_0,\ldots,u_R$ over $\mathbb Q(s)$, after clearing denominators, gives a nonzero equation with polynomial coefficients for $f$. Write $z=s-1$ and expand the equation as
$$
                       \sum_{i,j} d_{ij} z^j f^{(i)}=0 .
$$
Let $h$ be the largest $i-j$ with nonzero coefficient. Form the polynomial
$$
      B(k)=\sum_{i-j=h} d_{ij}\, k(k-1)\cdots(k-i+1),                  \tag{4}
$$
using one for the empty product. It is nonzero because the falling factorials have distinct degrees. For $f=\sum_{k\ge0}f_k z^k$, comparison at $z^{k-h}$ gives $B(k)f_k$ plus only earlier coefficients. Negative powers of $f$ are taken as zero. If $k<h$ all indicated leading factorials vanish, as required for this convention.

It follows that all Taylor coefficients are determined by those indexed by the **nonnegative integer roots** of (4). They form a finite computable set, of size at most $R$ for this component. Each exceptional coefficient at index $k$ uses only original graph periods by the exact formula
$$
 f_k=\sum_{\ell=0}^k \binom{-q}{\ell}
      \sum_{v_1,\ldots,v_\ell\in V}
      [z^k]\prod_{j=1}^{\ell}\big((1+z)^{w_{v_j}}-1\big)
      I\big(q+\ell,a+v_1+\cdots+v_\ell\big).                           \tag{5}
$$
All satisfy (1). The formula allows $k=0$ and zero heights. Only finitely many Taylor coefficients are required for any particular target. In its rational row times $Y(s)$, expand the row at one and take the constant term of the product, using the Taylor recurrences up to the pole order of that row. Analyticity guarantees cancellation of the negative powers.

Let $K$ be the largest nonnegative exceptional index over all components, including zero in taking the maximum. The union of the periods in (5) is a finite, explicit spanning list using only poles **at most $E+K$**. By (2) the full levels of these residues are equal from the first allowed $q\ge E+K$ onward. Taking the maximum over all relevant residues gives a simultaneous bound, with levels compared in unit steps. This gives a genuine stopping rule. Equal ranks at two consecutive levels alone would not suffice.

### Dimension bound

In fact the rational dimension is at most $R$. Every original period is in the rational span of the exceptional Taylor coefficients and (5) proves the reverse inclusion. Take a rational basis $\lambda_1,\ldots,\lambda_d$ of this space. Expand $Y=\sum_i\lambda_i Y_i$ formally at one, where $Y_i$ are columns of rational power series. The columns are linearly independent over $\mathbb Q$, since the exceptional coefficients occur among the entries' Taylor coefficients. Each solves $Y_i'=A Y_i$ by independence of the $\lambda_i$. They are independent even over the rational Laurent series field $\mathbb Q((z))$. In a shortest dependence divide by one coefficient and differentiate. Subtracting $A$ times the dependence leaves a shorter one unless all remaining coefficients have zero derivative, in which case they are rational constants. Both possibilities are excluded. Thus $d\le R$.

The [half-open simplex refinement](../../../notes/reviews/2026-12-13-rational-poles.md) uses a smaller list of low deformed periods, bounded by the normalized volume of the cotree polytope.

## 5. Scope

For the one-topological-direction kernel, the elementary Gaussian calculation supplies a rational polynomial numerator at a half-integer pole. Each original holomorphic current is a tree-flow average with denominator $U$. Thus arbitrary finite current words on the fixed graph only shift the pole and powers by integers. The same argument covers any series reduction with fixed residual rational edge powers and fixed normalized denominator. Keep any scalar gamma or heat normalization outside the statement. The theorem also applies to the mixed edge powers of the [two odd arms](../../five-d-cs-costello/order-six/six-core/mixed.md).

The theorem gives effective finite **scalar reduction**, including when no wheel or three-terminal representation is available. It does not give an elementary or zeta evaluation of the finite list. For explicit named constants on the known families use the more specialized [wheel](../half-integer-wheels/README.md) and [three-terminal](../three-point-periods/README.md) calculations. The proof concerns one fixed graph, or a finite union of fixed graphs. It does not require any bound on the holomorphic derivative order. Arbitrary new moving denominators, logarithmic regulators and unbounded rational denominators of the powers are outside this statement.

## 6. Exact checks

[The reduction code](reduce.py) takes full cotree indicators of a graph, a valid height list and fixed congruence representatives in $(0,1]$. The level enumeration uses the [strict subset test](../core-period-stabilization/DERIVATION.md#2-every-sector-has-one-fixed-positive-denominator), equivalent to (1) by logarithmic integration or by ordering the parameters. The matrix solve, scalar differential equations, exceptional indices and finite-part extraction use exact rational functions. The implementation is intended for small examples. Large systems can be much more expensive than specialized graph reductions.

Use the cycle on three edges at $q=1,2,\ldots,9$ with each edge power congruent to $1/3$. All 165 reductions agree with $\prod_i\Gamma(a_i)/\Gamma(q)$ after removing the common gamma factors, including the bottom row at one.

For a nonregular specialization double one edge of a triangle. In edge order $1,2,3,4$ use
$$
 F_s=t_1t_2+t_1t_3+t_1t_4+t_2t_3+s t_2t_4.
$$
The last four cotrees form an affine circuit and their heights violate its linear relation, as needed. The corresponding face polynomial factors at $s=1$. Write the full powers as $a,b,c,d$. In the gauge $t_2=1$, integration in $t_3,t_4$ by the beta integral gives
$$
 I_s=\frac{\Gamma(c)\Gamma(d)\Gamma(q-c-d)}{\Gamma(q)}
 \int_0^\infty
 \frac{x^{q-b-1}\,dx}{(x+1)^c(x+s)^d}.
$$
Thus $I_1$ equals the prefactor times $\Gamma(q-b)\Gamma(q-a)/\Gamma(c+d)$, and $[z^k]I_{1+z}/I_1$ equals
$$
 \frac{(-1)^k (d)_k(q-a)_k}{k!\,(c+d)_k},
 \qquad (x)_k=\prod_{j=0}^{k-1}(x+j).
$$
These formulas check each scalar recurrence independently. In the following table powers are given by congruence representatives. The generator count is the number of distinct original integrals appearing in (5), before identifying any dependencies.

| $q$ | $a,b,c,d$ | $R$ | $E+K$ | Generators | Higher-level checks |
|---|---|---:|---:|---:|---:|
| 1 | $1,1,1,1$ | 6 | 5 | 9 | 190 |
| $1/2$ | $1,1,1,1$ | 10 | 6 | 19 | 242 |
| $1/2$ | $1/2,1,1/2,1$ | 6 | 5 | 9 | 190 |
| $2/3$ | $1/3,1/3,1/3,1/3$ | 20 | 6 | 38 | 316 |

[The checks](checks.py) recover the first fourteen Taylor coefficients of each low entry from its exceptional data and verify all 938 higher-level reductions. Rational rows at one have poles through order four. Each negative Laurent coefficient of their products with the low column vanishes, and each constant matches the separate beta formula. [Exact record](checks.json)

### Mixed six-loop inputs

[The mixed test](mixed.py) checks the 433, 640 and 405 scalar powers appearing in the [two-arm calculation](../../five-d-cs-costello/order-six/six-core/two.json) against all 510 proper nonempty edge sets. It then counts the entire low family of each geometry at $q=1/2,3/2,\ldots,17/2$, retaining the prescribed two strictly half-integral edges and seven positive integer edges. For this enumeration, after $0<a_e<q$ and the total equality, sets with a bridge may have the bridge removed and sets admitting an extra internal edge may have it added. Removal preserves cycle rank and decreases the power sum. Addition raises rank by one and increases the sum by less than $q$. Either step strictly decreases the convergence margin. Thus the reduced tests suffice.

| First graph | Low count $R$ | Normalized volume |
|---|---:|---:|
| 59 | 5,032,318 | 8,923 |
| 286 | 3,097,900 | 6,418 |
| 383 | 3,191,437 | 6,418 |

For a check of the volume bound, let $N_j$ be the count at level $1/2+j$. The coefficients through degree eight of $(1-x)^9\sum_j N_j x^j$ count the fundamental parallelepiped points by level in the half-open decomposition of the [refinement](../../../notes/reviews/2026-12-13-rational-poles.md). Indeed, after these representatives the nine nonnegative integer shifts of a simplex each contribute $1/(1-x)$. Representatives have level at most nine, so none occur above degree eight. Summing gives the volume column. The two prism parity assignments have different low counts and the same volume. These are dimension bounds across **all** pole shifts. The large differential systems and numerical stabilization levels for these three families have not been computed. [Counts](mixed.json)

Run from this directory with Python, SymPy, python-flint and NumPy.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B checks.py | cmp - checks.json
OPENBLAS_NUM_THREADS=1 python3 -B mixed.py | cmp - mixed.json
~~~

The [mixed two-loop formula](elliptic_theta.md) uses at most one
elliptic curve per triple of segments. Paired residues give a
polynomial bound for all displacement orders on every theta shape.
