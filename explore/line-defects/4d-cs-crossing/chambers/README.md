# Individual ordered Wilson graphs at arbitrary order

The [finite Horn formula](horn.md) evaluates each specified
two-line chamber and each one-line Ward link at **every
order**, including all endpoint derivatives. Its scalar
equation uses rational initial coefficients. The
[independent replay](../../../../notes/reviews/2026-12-14-horn.md)
checks all 5,040 two-square sectors. The convergent
series below is a second method with explicit bounds.

For [ladders of any length](ladder.md), a rotation in the
horizontal Gaussian gives a finite iterated integral at every
transverse angle, with letters independent of the length
and derivative orders. The
[independent moments](../../../../notes/reviews/2026-12-14-ladder.md)
check the signs also away from the right angle. The
[two-square interaction](fifth.md)
at order five has a closed ordinary right-angle coefficient
in powers of pi. The [independent check](../../../../notes/reviews/2026-12-14-fifth.md)
uses the full determinant and a convergent telescope.

For every transverse angle and all endpoint jets, the
[twelve paths](path_angle.md) and the [eighteen individual mixed
chambers](mixed_individual.md) now have finite evaluations.
Together with the [three rings](ring_jets.md) and the
[direct exchanges](../../../circuit-general/rational-pole-closure/wilson/hyperlogs/README.md)
they cover all 57 [fourth-order orderings](../fourth/census.md).

At fourth order the [Taylor calculation](path_taylor.md) gives
finite iterated integrals at every angular order for every endpoint
derivative word. See the independent [odd path](../../../../notes/reviews/2026-12-13-odd-path.md)
and [two-angle checks](../../../../notes/reviews/2026-12-13-path-taylor.md).

For the [two transverse straight lines](../README.md) at $0<\theta<\pi$ and $z=z_A-z_B\ne0$, fix **one** graph, both Wilson orderings and any nonnegative holomorphic derivative order at each attachment. Keep the complete propagator forms and compact positive heat prescription. Consider the scalar before the color, inverse automorphism order and coefficients of the chosen endpoint couplings.

**Result.** Every such scalar is zero or given by the convergent series below, with finite rational operations at rational $\cos\theta$ after extracting a power of $\sin\theta/(2\pi)$ and the specified spectral homogeneity. Both truncations have explicit geometric bounds. In particular the series applies to bare diagrams individually before any Ward or color cancellation. At the monomial level a dyadic box of maximum depth $M$ costs at most its stated graph constant times $2^{-M/2}$, independently of jet orders in this exponent.

For the [two-vertex graph](pair.md) we additionally evaluate every derivative word separately by elementary functions at every transverse angle. Its right-angle values, after extracting the spectral power, belong to $\mathbb Q+\pi^{-2}\mathbb Q$ and every one is nonzero. [The independent review](../../../../notes/reviews/2026-12-13-ordered-jets.md) includes the unique acute zero of each same-order graph after choosing the derivative word.

[Independent fifth-order sum](../../../../notes/reviews/2026-12-13-chamber-order-five.md) · [Wilson connection](links.md) · [Independent ordered moments](../../../../notes/reviews/2026-12-13-ward-links.md)

The [two-vertex density](pair_density.md) gives exact angular ranks
four and seven for a single chamber and the pair. The
[extremal zero calculations](../../../../notes/reviews/2026-12-13-wilson-density.md)
also give the rates at the two boundaries.

The [joint differential systems](joint.md) recover arbitrary endpoint
orders from finite data for each individual diagram. The
[elimination check](../../../../notes/reviews/2026-12-13-wilson-joint.md)
derives the scalar order bound and checks the shift identities.

At fourth order, the [two rings](ring_jets.md) and
[paths and interleaved exchanges](path_jets.md) give finite period
expressions for every derivative assignment at right angles.
The [ring calculation](../../../../notes/reviews/2026-12-13-ring-jets.md)
also treats all angular Taylor coefficients.

## Wilson connection coefficients

The [recurrences in the derivative orders](arbitrary-poles/shift.md)
and the [joint test-power argument](../../../../notes/reviews/2026-12-13-wilson-shift.md)
use the actual integrated moments at fourth order.

The [path sum](path-ward.md) is rational for each derivative order.
[Individual chambers](../../../../notes/reviews/2026-12-13-Ward-path.md)
have a strict sign or vanish by the paired endpoint degrees.
The [power polynomial](degree.md) at order $2k$ is determined by
$k^2$ samples after its leading term is fixed. The [path color
rank](color-rank.md) before fixing that term is exactly $k^2+1$.
See the [independent matrix calculation](../../../../notes/reviews/2026-12-13-Wilson-degrees.md).

The [Gaussian reduction](gaussian.md) bounds the number of signs
needed at fixed distance from the leading power. At fourth
order 335 ordered contributions survive the geometric and
alternating color tests on the indicated split. This is a count
of integrands. The [finite expression](horn.md) applies to
them individually. A shorter evaluation of their total
in familiar constants remains open.
The [complementary minor check](../../../../notes/reviews/2026-12-13-Ward-Gaussian.md)
also gives a vanishing theorem for attached squares.

## 1. Coordinates and signs

Write $v$ for the number of bulk vertices, $l$ for the number of line slots, and use
$$
 E=(3v+l)/2,\qquad h=E-v,\qquad D=2v+l
$$
for the numbers of propagators, undeformed powers of $\hbar$ and real horizontal variables. The total endpoint derivative order is $J$. For an edge $e$, let $j_e$ count the derivatives at both ends. We exclude the empty diagram. Orient the edges and choose ordered bulk triples as in the [flag convention](../fourth/variation/signs.md#sewing-a-line-face). Let $\epsilon$ be the sign from ordered oriented edge flags to the two Wilson lists followed by the bulk triples. For each line slot at the initial end of its edge, count its derivatives in $J_+$. Write $c=\cos\theta$.

Use oblique coordinates $x,y$ with unit basis vectors along the two lines, in that order. On A we have $y=0$ and on B we have $x=0$. An edge difference uses initial point minus final point. A common factor $\sin\theta$ comes out of each two-form. The remaining numerator for the edge is
$$
 (\Delta x\,d\Delta y-\Delta y\,d\Delta x)\wedge d\Delta\bar z
            +2\Delta\bar z\,d\Delta x\wedge d\Delta y .
$$
Extract the top coefficient in Wilson parameter order followed by the triples $dx_i,dy_i,d\bar z_i$ in bulk vertex order. Each nonzero term has exactly $v$ horizontal numerators and $h$ barred ones. Factor out $2^h$. Thus a term selects one of $\Delta x,\Delta y,\Delta\bar z$ on each edge with coefficient given by the signed determinant of the remaining incidence rows and a minus per $\Delta y$ choice. Write $b_e=1$ for a barred numerator, zero otherwise. The determinant is zero or $\pm1$ by splitting its rows into the three grounded incidence matrices.

**Perform the exterior zeros first.** For any subset of $w$ bulk points with no Wilson point, $k>0$ internal edges require $2k<3w-3$. For $w$ bulk points and $m>0$ slots on just one line they require $2k<3w+m-1$. Relative partial differentials have exactly the indicated dimensions. The common vector with horizontal weights one and barred weight two annihilates every internal form, so equality also gives zero. Derivatives add scalar factors only. In particular every remaining component must touch both lines, and single-line and vacuum components give no terms. These tests are applied to induced subsets, hence hold for every nonempty edge subset using those vertices.

The overall sign is
$$
 \epsilon(-1)^{E+v+J_+}.
$$
Indeed each edge gives $-P$, with the orientation sign already in $\epsilon$. Moving all $dz_i$ from the end to just before the respective $d\bar z_i$ costs $v+3v(v-1)/2$ transpositions. Combining with the bulk prefactor $(-1)^{v(v-1)/2}$ leaves $(-1)^v$. The bulk measure $i\,dz_i\wedge d\bar z_i/(2\pi)$ becomes positive area divided by $\pi$. One derivative on a heat edge adds $-t_e\Delta\bar z$ at its initial end or $+t_e\Delta\bar z$ at the other, with $t_e>0$ the Schwinger parameter. The full undifferentiated weight on that edge is $t_e\,dt_e$ times its Gaussian. At a single exchange these signs give the positive undifferentiated density.

## 2. Two independent scales

Identify the Wilson slots on each line for the spectral network only. Use the following polynomials in $t_e$, with a subgraph weighted by the product of its edge parameters.

* $U$ sums spanning two-component forests separating A from B.
* $T$ sums spanning trees.
* $M_e$ sums the same forests as $U$, weighted by the difference of the indicators that the initial and final points of $e$ belong to the A component.

Completing the spectral Gaussian gives $\exp(-|z|^2T/U)/U$. The grounded Laplacian determinant and the determinant with one extra terminal column give $U,T$ by incidence minors, since a grounded spanning forest has unit absolute determinant. The mean at a vertex is the B value plus $z$ times the weighted A membership divided by $U$. Indeed the membership expression takes the required boundary values and is harmonic. In a current sum at an internal vertex, adjoining an edge between the two forest components gives a tree whose terminal path contributes once entering and once leaving the vertex. The same bijection gives the useful absolute inequalities
$$
 |M_e|_{\rm abs}\le U,\qquad t_e|M_e|_{\rm abs}\le T ,
$$
where the subscript sums the absolute coefficients before evaluation at positive parameters. A centered complex Gaussian has zero moments of all positive purely barred degrees. Therefore the replacement $\Delta\bar z_e\mapsto\bar z M_e/U$ is valid for the entire numerator including every derivative.

Sort the free $x$ coordinates together with the origin, preserving the given A order, and likewise sort $y$ with the origin preserving the B order. Sum over all such order pairs. In each pair the $D$ successive gaps $g_i$ are independently positive with absolute Jacobian one. Each $\Delta x_e,\Delta y_e$ is a signed sum of consecutive gaps or zero. Define
$$
 H_0=\sum_e t_e\big((\Delta x_e)^2+(\Delta y_e)^2\big),\qquad
 H=H_0+2c\sum_e t_e\Delta x_e\Delta y_e .
$$
The coefficients of $H_0$ are nonnegative, and $(1-|c|)H_0\le H\le(1+|c|)H_0$. The horizontal quadratic form is positive definite because constant coordinates on a component must lie on both transverse lines.

Choose the largest $t_e$ as one radial variable and the largest gap as a second. Divide each family by its maximum, so one parameter in each family is set to one and the other variables lie in the unit cube. Sum once over each pair of maxima. The common horizontal scale occurs with exponent $D+v=2E$ in logarithmic measure. Its integral gives $\Gamma(E)/2$ times the horizontal energy, including the heat scale, to power $-E$. The remaining heat scale has exponent $2E+J-v-E=h+J$ and integrates to $\Gamma(h+J)(|z|^2 T/U)^{-h-J}$. Since $\sum_e(b_e+j_e)=h+J$, this cancels all the $U$ factors from the barred means.

With the determinant signs of Section 1, each term is therefore the integral on the cube of
$$
 \boxed{\displaystyle
 \frac{\prod_e t_e^{1+j_e}
       \prod_e M_e^{b_e+j_e}
       \prod_{b_e=0}\text{chosen horizontal difference}_e}
      {U\, T^{h+J}\,H^E}}
$$
times the common factor
$$
 \epsilon(-1)^{E+v+J_+}
 \frac{2^{h-1}(E-1)!(h+J-1)!}{z^{h+J}}
 \left(\frac{\sin\theta}{2\pi}\right)^E.
$$
The scale calculation may first be performed on nonnegative terms with absolute forest and gap coefficients. The bounds below prove finiteness even for each such term. At fixed compact positive heat intervals the Gaussian integrations were ordinary integrals. Dominated convergence after the spectral integration identifies the formula with independent exhaustion of those intervals.

## 3. Uniform decay of every monomial

This strengthens the [Gaussian rank bounds](../../../../notes/reviews/2026-12-13-angular-regularization.md#2-crossing-graphs) to include all positive gap variables, so no numerical angular integration is needed. Use dyadic intervals $[2^{-a_e-1},2^{-a_e}]$ for the heat variables and $[2^{-b_i-1},2^{-b_i}]$ for gaps. The fixed unit coordinates have depth zero. In this section $b_i$ indexes **gap depth** and we refer to numerator types in words.

Let $\mu_P$ be the minimum of the linear depth of a monomial of $P$ over its support. The linear depth is the sum of exponents times depths. For a numerator monomial its net depth $L$ is its own depth plus the sum of all variable depths from the measure, minus $\mu_U+(h+J)\mu_T+E\mu_{H_0}$. These expressions include both fixed variables with their zero depths. Homogeneity separately in the two sets makes $L$ invariant if a constant is added to all depths of either set, including the corresponding fixed variable. Use
$$
 \nu=\mu_T-\mu_U,\qquad a'_e=a_e-\nu,\qquad
 b'_i=b_i-\frac{\mu_{H_0}-\nu}{2}.
$$
Now the shifted $\mu_T,\mu_U$ coincide and the shifted $\mu_{H_0}$ is zero. We have $0\le\nu\le\max_e a_e$. Indeed, deleting an edge of the terminal path in a minimum tree gives a separating forest, and adding a joining edge in a minimum forest gives a tree. Also no path from A to B consists entirely of edges with $a'_e<0$. Such a path would have a strictly negative joining edge for the minimum forest in the shifted weights.

For each of the three coordinate incidences choose a row basis greedily in increasing $a'_e$. In every strict prefix its number of selected rows is the corresponding rank there. The sum of selected spectral depths is the shifted $\mu_U$ by the minimum weight basis property. Each selected horizontal row is an edge difference in its axis. The change to gaps is invertible on that axis, so a nonzero term of the basis determinant assigns each selected horizontal row to a distinct gap in its support, exhausting the gaps. Write $e(i)$ for the assigned edge. Since the minimum horizontal energy depth is zero,
$$
 b'_i+\tfrac12 a'_{e(i)}\ge0,\qquad
 s=\sum_i\big(b'_i+\tfrac12 a'_{e(i)}\big)\ge0 .
$$
In fact the same inequality holds on **every** row and gap in its support, also for the horizontal numerators. The absolute forest inequalities give depth at least $\max(0,-a'_e)$ for each barred numerator relative to the shifted $\mu_U$. They give nonnegative depth for every derivative including its heat parameter. Thus in $L$ one may retain $s$, charge half the negative of the selected horizontal row depths for the remaining gap measure, and charge the negative of the selected spectral row depths for $1/U$.

For clarity, split these linear bounds into level sets of $-a'_e>0$ (strong prefixes) and of $a'_e>0$ (weak suffixes). The heat measure with its single undifferentiated factor contributes $2a'_e$. Adding the horizontal or barred numerator as above gives at least $3a'_e/2$ on a horizontal edge, $a'_e$ on a strong barred edge and $2a'_e$ on a weak barred edge. Write $R$ for twice the spectral rank plus both horizontal ranks.

* On a nonempty strong prefix $P$, the coefficient per unit depth besides $s$ is at least
  $$
  \big(R(P)-3|P|+\#\{\text{barred numerators in } P\}\big)/2 .
  $$
  For a connected piece of $P$ with $k$ edges, the horizontal numerators use distinct independent barred differentials, so the number of barred numerators is at least $k$ minus the spectral rank there. No piece meets both lines. The doubled bound for a pure bulk piece with $w$ vertices is at least $3w-3-2k$, and on one line with $m$ slots it is at least $3w+m-1-2k$. These are positive by Section 1.
* On a nonempty weak suffix $W$ the coefficient is at least
  $$
  \big(3|W|-R(\mathrm{all})+R(\mathrm{all}\setminus W)\big)/2 .
  $$
  In the complement include isolated vertices. Each pure bulk piece costs four ranks, and each one-line piece one. The pieces meeting both cost none. A pure bulk piece has at least three outgoing flags by trivalence and the exterior bound, and a one-line piece at least one by connectivity to the other line in the original graph. A missing edge supplies two flags. Thus $3|W|$ is strictly greater than the rank loss when there is any loss. If there is none, the bound is positive directly.

Each nonempty level therefore has coefficient at least $1/2$. The total lengths of the strong and weak levels add to $\max_e a_e$, because $\min_e a_e=0$ and $\nu$ is between the two extremes. Finally the gap assignment gives $\max_i b_i=\max_i b'_i-\min_i b'_i\le s+\max_e a_e/2$. We obtain
$$
 \boxed{L\ \ge\ s+\tfrac12\max_e a_e\ \ge\
        \max\{\tfrac12\max_e a_e,\ \max_i b_i\}.}
$$
This holds before combining numerator monomials. It supplies a summable bound in every dimension.

## 4. Rational series and explicit truncation

Write $d=E+D-2$ for the cube dimension. The three denominators have integer powers $1,h+J,E$. At maximum box depth $k$, a numerator monomial with coefficient $f$ has absolute integral bounded by
$$
 |f|\,2^{-d} 2^{v+(v+1)(h+J)}
 \left(\frac8{1-|c|}\right)^E\,2^{-k/2}.
$$
Indeed the box volume supplies $2^{-d}$ besides its linear depth, and the three positive denominators at the lower corner have at least one minimum-depth term of coefficient at least one and degrees at most $v,v+1,3$, using $H\ge(1-|c|)H_0$. For all boxes past depth $M$ replace $2^{-k/2}$ in this bound by
$$
 (M+2)^d d!\,4^{d+1}(3/4)^{M+1}.
$$
This follows by bounding the box count at $k=M+1+j$ by $(M+2)^d d!\binom{j+d}{d}$, and summing. One can sum positive and negative numerator coefficients separately for one-sided bounds.

On a retained box let $U,T$ use their lower and upper corner values as bounds. For $H$ take lower bound $(1-|c|)H_0$ at the lower corner, and upper bound $H_0+|H-H_0|_{\rm abs}$ at the upper corner. For any factor $P^{-p}$ with bounds $L_0,B_0$, put $\rho=1-L_0/B_0$ and take
$$
 B_0^{-p}\sum_{j=0}^K\binom{p+j-1}{j}(1-P/B_0)^j .
$$
The retained fraction of the exact factor lies between
$$
 (1-\rho)^p \sum_{j=0}^K\binom{p+j-1}{j}\rho^j
 \quad\text{and}\quad 1 .
$$
Differentiating the expression in $\rho$ gives $-(p+K)\binom{p+K-1}{K}\rho^K(1-\rho)^{p-1}$, proving monotonicity. The ratios $1-\rho$ are uniformly bounded below by $2^{-v},2^{-v-1}$ and $(1-|c|)/[8(1+|c|)]$ respectively. Hence the error decreases geometrically up to a fixed polynomial in $K$. Multiply the three retained fractions. Integrate the resulting truncated polynomial exactly by ordinary monomial moments. For positive numerator coefficients divide the truncated integral by the lower retained fraction for an upper bound, reversing bounds for negative coefficients. These two explicit truncations can achieve any prescribed positive absolute tolerance. For exact trigonometric parameters the same proof uses their ordered real values. Rational bounds on $c$ separated from $\pm1$ give uniform tail bounds on a closed angle interval.

## 5. Computation and examples

[Reference evaluator](chamber.py) · [Checks](checks.py) · [Exact outputs](checks.json)

~~~python
from fractions import Fraction
from chamber import Graph

g = Graph((0,), (0,), (), (4, 1))
lo, hi = g.enclose(Fraction(3, 5), depth=90, degree=8)
~~~

The constructor takes line A and B edge lists in increasing Wilson order, the bulk triples of labels and the derivative orders along A then B. Each edge label occurs twice. Internally edges run from first occurrence to second occurrence. The result bounds the scalar with $(\sin\theta/(2\pi))^E z^{-h-J}$ removed. Here the known normalized result is $240\pi/\sin\theta$. The checks enclose it at two angles, compare complete two-vertex polynomial evaluations on both orders against a separate inverse and factored determinant, and integrate a strictly positive lower bound from the first box on **all** 1,800 charts of one ordinary five-exchange chamber. The method has high cost. Even the number of order pairs grows factorially, and a direct sparse expansion on a large graph can exceed practical memory. No output is inferred from an incomplete truncation without its error bounds.

### An integrated series term on a connected order-five graph

[Separate computation](path5.py) · [Exact rational term](path5.json)

Take A and B orders $(0,1,2)$ and $(3,4,5)$, with bulk triples
$$
 (0,3,6),\quad(1,6,7),\quad(4,7,8),\quad(2,5,8).
$$
This is an undecorated four-vertex path with $E=9$ at $\theta=\pi/2$. We compute the complete term for all box depths zero and all three binomial orders zero. It includes $2^h$ and the orientation sign. There are $8!/3!=6720$ orders on each axis after adjoining the origin and the four corresponding bulk coordinates. With nine heat and fourteen gap maxima this makes $5\,689\,958\,400$ charts. The 44 exterior terms are evaluated by grouping these charts exactly.

At the unit corner $U=55,T=75$, and $H=H_x+H_y$ where each axis gives the sum of squared signed interval lengths in the sorted order. All free coordinates of this box lie between $1/2$ and $1$. For a heat variable with $r$ additional powers from forest polynomials use $(1-2^{-2-r})/(2+r)$. Sum over the choice of the fixed heat variable by replacing one such factor by one. The script packs monomial exponents in base six since there are five forest factors.

On one axis each term has a product of two signed interval sums. With coefficient vectors $u,w$ on the seven gaps write $S=(\sum u_i)(\sum w_i)$ and $B=\sum u_iw_i$. In units of $1/48$ the expectation for independent uniform gaps is $27S+B$ by the first two moments $3/4,7/12$. Summed over all seven choices of one gap fixed at one it is $(72+27\cdot5)S+(48+28\cdot6-72-27\cdot5)B$. Multiply the first expression on one axis by the second on the other and add the reverse placement, restoring the volume $2^{-13}/48^2$ with the integer numerators. Grouping by $H_x+H_y$ now leaves 183 possible energies. The resulting signed rational term after extracting $(2\pi)^{-9}z^{-5}$ has floor after multiplication by $10^{40}$ equal to
$$
 -4777323612725835621019548 .
$$
The number here is one integrated term of the series. It does not determine the sign of the complete path.

~~~sh
python3 -B checks.py | cmp - checks.json
python3 -B path5.py | cmp - path5.json
python3 -B pair.py | cmp - pair.json
~~~
