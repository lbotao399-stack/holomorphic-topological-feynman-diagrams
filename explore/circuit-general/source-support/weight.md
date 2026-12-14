# A multiple zeta bound for spatial ladders at every depth

For the [three-dimensional ladder](ladder.md), the bare period at
$n=d+1$ loops, $d\ge3$, belongs to the rational span of multiple
zeta values of weight at most
$$
                              2d-3=2n-5 .
$$
The same bound holds for every power of either direct dipole reading
by the single-edge identity. The two-loop period is rational and the
three-loop bound is three. Weight means the sum of the exponents of
a convergent nested zeta sum, with weight zero allowed for rationals.
These are upper bounds and make no independence assertion.

The main step below is a dimension shift for one link of a path.
In dimension $2q$ the inverse Laplacian uses a distance power
$q-1$, meaning the factor $|x-y|^{-2(q-1)}$. Our links have
power $q-3$. Replacing one by three successive inverse Laplacians
would allow six extra units of weight. The shift below costs at most
two, including for longer chains of such links.

## A path between two fixed hubs

Let the hubs be $0,e$ with $|e|=1$ in $2q$ dimensions, $q\ge2$
an integer. Consider $m$ points joined in a path, each allowed edges
to the two hubs, with positive integer powers on the edges present.
Each integral has measure $d^{2q}y/\pi^q$. Assume the integral is
absolutely convergent. Then the result is a multiple zeta combination
of weight at most $2m-1$ for $m\ge1$.

Leave the last point $x$ free. A function of $x$ is recorded by
$z=x\cdot e+\mathrm i|x-(x\cdot e)e|$ and its conjugate. We prove
that the resulting graphical function is a generalized single-valued
hyperlogarithm in the letters $0,1,\bar z$ of weight at most
$2(m-1)$. Here we use two results from Borinsky and Schnetz,
[Graphical functions in even dimensions](https://arxiv.org/abs/2105.05015),
specifically the unit-edge step and the last integration in the
proof of Theorem 45, with Lemma 97 and Section 25.

* A convergent attachment of a single edge of power $q-1$ to such
  a graphical function increases weight by at most two. The integral
  operator in equation (139) uses two single-valued primitives.
  In that equation $k,\ell\le q-2$, so the inner divisor
  $(z-\bar z)^\ell$ acts on an input already multiplied by
  $(z-\bar z)^{q-1}$. It creates no pole on the real line.
  The homogeneous correction in Section 25 uses the endpoint
  coefficients of these primitives, preserving the bound with
  constant weights counted. External distance powers are rational
  functions of $z,\bar z$ and cost zero.
* For the last point, the convergent plane integral with measure
  factor $(z-\bar z)^{2q-2}$ uses one single-valued primitive and
  residues. This raises the weight by at most one and gives multiple
  zeta values.

We use the first step on an actual graph whose **input function**
is already in that alphabet. Its earlier links need not have unit
weight. We supply the log-Laurent endpoint bounds needed in that
step below, so neither Conjecture 6 nor Conjecture 46 of that article
is used. In particular we do not assume that attaching an arbitrary
integer power has the same weight cost.

### Angular identity

Write $x=(x_0,x_\perp)$ and $y=(y_0,y_\perp)$ along and
perpendicular to the hub axis. Put $R=|x_\perp|$, $s=|y_\perp|$,
$a=|x|^2+|y|^2-2x_0y_0$, $b=2Rs$. If $u$ is the cosine between
the transverse vectors then $|x-y|^2=a-bu$. For an axial function
$f$ define $T_{q,j}f$ as convolution with the link of power
$q-1-j$, $0\le j\le q-2$. In a shifted dimension evaluate the
same function of $y_0,s$. For $j\ge1$ one has
$$
 T_{q,j} f=T_{q,j-1}(a f)-2(q-j)R^2 T_{q+1,j-1} f .             \tag{1}
$$
In the first term $x$ in the multiplier $a$ is held fixed.
Indeed the normalized angular measure is
$$
 \frac{2}{\pi(q-2)!} s^{2q-2}\,dy_0\,ds\,(1-u^2)^{q-2}\,du.
$$
Write $a-bu$ in the numerator. For the term containing $u$,
integrate $\partial_u(1-u^2)^{q-1}$ by parts against
$(a-bu)^{-(q-j)}$. The extra multiplier is
$-b^2(q-j)/(2(q-1))$. Absorb $s^2$ and the new angular measure
to get (1). The boundary calculation uses $a>b$, which excludes
only a null set of $y_0,s$ for fixed $x$.

After $j$ steps every term uses $T_{q+r,0}$ for $0\le r\le j$,
multiplied by $R^{2r}$ and a polynomial of degree $j-r$ in $a$.
Expand the latter using $2y_0=1+|y|^2-|y-e|^2$. In the input
only monomials $|y|^{2v}|y-e|^{2w}$ with $v+w\le j-r$ occur.
All coefficients at $x$ are rational polynomials in its two
squared hub distances.

For a positive input arising from the preceding path, these terms
converge separately. Compared with the original measure the radial
factor gains $s^{2r}$ and the angular factor $(1-u^2)^r$.
At infinity the raised kernel gains decay of order $2(j+r)$,
covering the polynomial growth of at most $2j$ including the new
radial factor. On bounded sets away from $x$ the added factors are
bounded. Near $x$ away from both hubs the input is locally bounded,
and the unit kernel is locally integrable in its own dimension.
Local boundedness of finite path functions away from the hubs
also follows inductively by splitting off a ball at the evaluation
point and comparing all tails to one finite evaluation. Positivity
and Fubini give such a finite evaluation at every path stage.

### Realizing the shifted input

The earlier internal integrations defining $f(y)$ still have
dimension $2q$. Keep its external factors separate and assign a
positive Schwinger variable $t_e$ to every edge meeting an internal
vertex. If $L$ is the internal block of the conductance Laplacian,
Gaussian integration produces
$$
 \det(L)^{-q}\exp(-E_{\min})
 \prod_e\frac{t_e^{\alpha_e-1}dt_e}{\Gamma(\alpha_e)} .
$$
The minimized energy depends on the external distances alone.
Write $\det(L)^{-q}=\det(L)^r\det(L)^{-q-r}$.
By Cauchy–Binet, $\det L$ is a sum of square-free monomials with
nonnegative integer coefficients. A term $c\prod t_e^{h_e}$
in its $r$th power thus gives the same earlier graph in
dimension $2(q+r)$ with edge powers $\alpha_e+h_e$ and multiplier
$$
                   c\prod_e(\alpha_e)_{h_e},\qquad
 (\alpha)_h=\Gamma(\alpha+h)/\Gamma(\alpha).
$$
Every $h_e\le r$, so all path links still have powers at most
$q+r-1$. The original upper limit $q-1$ follows from local
integrability at an isolated pair coincidence. The shift is a
finite **positive** sum, so each shifted graph is convergent
even inside each of the monomial integrals above.

Induct on the number of path points simultaneously for all even
dimensions. One free point gives only rational external factors.
For a step ending at $x$ apply (1) to the edge from its predecessor
$y$ after factoring out any hub powers at $x$. Realize the shifted
functions of $y$ by the preceding determinant formula. By induction
each has weight at most $2(m-2)$. The external monomials in $y$
can change those two hub powers to arbitrary integers. Apply the
unit-edge step once to each resulting function. The new weight is
at most $2(m-1)$ as claimed. Only after recombination do we
integrate the last point, giving $2m-1$.

### Endpoint justification for the unit-edge step

For this paragraph only one can replace a positive link of smaller
power by a finite chain of unit links, using the convergent
two-point convolution (Proposition 39 of the same reference).
All factors are positive, so convergence persists. The purpose
here is local regularity, with no weight estimate from this longer
chain. At interior points away from the hubs a unit convolution
solves the Poisson equation locally with real analytic input.
Analytic elliptic regularity gives a real analytic output there
by induction. Restriction to an axial plane preserves analyticity
and reflection symmetry, including across its real axis away
from the hubs.

For a unit convolution in $2q$ dimensions put $\lambda=q-1$.
At zero use polar radius $r$ and the cosine $v$ with the hub
axis. A positive input, starting with integer powers of the two
hub distances, has a local expansion of the form
$$
 \sum_{s\ge 2M}r^s\sum_k (\log r)^k P_{s,k}(v),
 \qquad \deg P_{s,k}\le s-2M .
$$
Here $M$ is an integer, the polynomials have parity $s$, the log
degree is bounded and the leading radial degree is $2M$. The
series converges with polynomial coefficients bounded exponentially
in $s$ on $[-1,1]$. This holds initially by the binomial series.
Multiplication by either hub distance to an even integer power
preserves the assertion, shifting $M$ at zero only for the
distance to zero. Local integrability requires $M\ge1-q$.

Expand each angular polynomial in $C_\ell^\lambda(v)$.
For the coefficient $f_\ell(t)$ of the input the output
coefficient is
$$
 \frac{2}{(\lambda-1)!(\lambda+\ell)}
 \left[
 r^{-2\lambda-\ell}\int_0^r t^{2\lambda+1+\ell}f_\ell(t)\,dt
 +r^\ell\int_r^\infty t^{1-\ell} f_\ell(t)\,dt
 \right].                                                     \tag{2}
$$
This is the spherical addition theorem applied at fixed unequal
radii. It follows by integrating the output against the corresponding
angular polynomial first. Absolute integrability against each bounded
harmonic justifies this step, with no interchange of an infinite
angular series across the coincident radii.

For a small fixed $R_0>r$ inside the convergence radius, integrate
the given series on the two intervals below $R_0$. The powers
produced are $s+2$ and $\ell$, with an extra logarithm possible
at $s+2=\ell$. The tail above $R_0$ contributes only $r^\ell$.
These operations preserve convergence on a smaller disk. Indeed
the norms of the Gegenbauer polynomials and the reciprocal
orthogonality factors grow at most polynomially in $\ell$.
The nonzero integer integration denominators have magnitude at
least one. The terms at $R_0$ are bounded by a polynomial in
$\ell$ times $R_0^{-\ell}$ using the absolute series at $R_0$.
For the tail use the same bound times the integral of the input
against $|y|^{-2\lambda}$ outside that ball, finite by convergence.
Thus the reconstructed sum converges and gives the function by
angular orthogonality. Parity and the degree bounds are preserved
with $M'=\min(0,M+1)$. The leading degree is attained by the
positive spherical mean in (2), since a nonzero leading angular
polynomial of fixed sign has nonzero mean. This proves the
expansion inductively. In particular $M'\ge2-q$ for the output.

The same argument centered at the other hub treats one. For
infinity invert both variables in the unit sphere. The output is
$|x|^{-2\lambda}$ times the inverted convolution with input
$|y|^{-2q-2}f(y/|y|^2)$. The inverted chain still has unit
links and integer hub powers, so the same bound applies at zero.
Since $2rv=z+\bar z$ and $r^2=z\bar z$, parity and degree give
convergent log-Laurent series with each exponent at least $2-q$
at the finite hubs and at most $-1$ at infinity for the unit
output. These are the endpoint bounds used by the unit-edge
algorithm. The reasoning also permits negative integer hub powers
introduced at the last input.

## Application to the spatial ladder

Use the signed reduction in [Three scalar terms](ladder.md#three-scalar-terms)
at $q=d+3$, $d\ge2$. The metric becomes a weighted Laplacian on
two hubs and a path of $d$ vertices. Here the scalar powers in the
conductance integral are the **same** powers in position space.
The common factor is
$(-1)^d((d-1)!)^d(d!)^2/(2q\Gamma(q))$.
Write $u,v$ for the last two spokes, $h$ for the hub edge.
The triples are $(d+1,d+2,2)$, $(d+2,d+1,2)$ and $(d+2,d+2,1)$
with relative signs $+,+,-$.

For completeness the three scalar terms converge separately at
every $d\ge2$. Take a proper subset of at least two vertices.
Let it contain $m$ path vertices in $c$ nonempty consecutive
runs, and let $l,r$ indicate inclusion of the first and last.
The margin is $q$ times the subset size minus $q$, less the sum
of its internal powers. With no hub it is
$q(m-1)-d(m-c)>0$. With one hub it is bounded below by
$$
               2m+dc-dl-(d+1)r.
$$
When both ends occur in one run, $m=d$ gives $d-1>0$.
For two or more runs the lower bound is at least $2m-1$,
and with a single end it is at least $2m-1$ as well.
With both hubs the exact margin is
$$
        m+dc+d+3-h-dl-(2d+3-h)r.
$$
For $r=0$ this is positive. For $r=1$ it is $m+d(c-1-l)$,
positive because the full vertex set is excluded. These are
the strict spanning-tree inequalities. The total power is
$q(d+1)$ in each case.

At $d=2$ use the path theorem directly, giving weight at most
three. At $d\ge3$ first eliminate the last vertex with edge powers
$(u,v,d)$ to the two hubs and its predecessor. Their sum is at
least $2q$, with equality possible at $d=3$. This costs zero
weight. Indeed for any such triangle let $p_1,p_2,p_3<q$ be
its positive powers, $S=\sum p_i$ and $L=S-2q\ge0$. Its exact
integral is
$$
 \sum_{k_1+k_2+k_3=L}
 \frac{L!}{\prod_i k_i!}
 \prod_{i=1}^3\frac{\Gamma(\gamma_i)}{\Gamma(p_i)}
        d_{jl}^{-\gamma_i},\qquad
 \gamma_i=S-q-p_i-k_i,\qquad \{i,j,l\}=\{1,2,3\},
$$
where $d_{jl}$ is the squared distance opposite edge $i$.
For a derivation integrate the Gaussian at the vertex and take
out the common Schwinger scale. In projective variables the
numerator contains $(t_1+t_2+t_3)^L$ and the denominator is
$(\sum_i d_{jl}t_jt_l)^{S-q}$. Expand the numerator, then
take reciprocals of the three parameters. The resulting powers
$\gamma_i$ sum to $S-q$ and satisfy $\gamma_i\ge q-p_i>0$.
The Dirichlet integral cancels the scale Gamma factor and gives
the displayed expression. All terms are positive, so each
shortened path converges individually. Its $d-1$ remaining points
now give weight at most $2d-3$. The case $d=1$ is the separate
signed Dirichlet value $-1/288$.

## Arbitrary words of original currents

For rational data in the same source frame, every finite product
of original currents on this ladder has weight at most $2d-1$
for $d\ge1$. At word length $j\le d-3$ the improved bound
$2d-3$ still holds. This statement permits any original edges and
components.

Start from the positive terms of the [two-forest expansion](../../../notes/reviews/2026-12-13-support-period.md#positive-scalar-expansion)
before integration by parts. Every current is a weighted average
of its values on the original spanning trees, with weights the
complement monomials divided by $U$. This follows by the
[tree formula](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).
Each such ratio is between zero and one. The two-forest expansion
has fixed overall sign and the full bare integral converges
absolutely, hence every product term converges separately.

In a complement at most one edge from a bivalent chain appears,
since two omitted segments disconnect its interior. The selected
cycle columns are independent, hence after merging the paths
they form a spanning tree of the two-hub graph, whose grounded
incidence columns are precisely those cycle columns up to signs.
Thus integrating the series shares against the additional
monomials gives rational Dirichlet factors and adds one power
on each edge of that tree. The new position integral using
the two-forest numerator has $q=d+4+j$, the same path and $d$
free points. This proves the first bound.

For the sharper estimate at $d\ge3$, keep the polynomial $N$
unexpanded. On a fixed tuple of $j$ trees, use integration by parts
on the same three variables as for the bare ladder, now with the
enhanced powers. In these variables the powers remain at least two
and at most $d+2+j$, so the endpoints again vanish. With
$q=d+3+j$ each of the three lowered integrals is a convergent
bare scalar term times the product of $j$ spanning-tree ratios,
each at most one, up to a constant. The last path vertex now has
incident power at least $3d+3+j$ since every tree meets it.
This is at least $2q$ for $j\le d-3$, proving the improved
bound by triangle elimination. For direct
dipole powers the exact single-edge reduction gives the sharper
bare bound independently of $j$.

## Arithmetic checks

The [replay](weight.py) compares angular Taylor coefficients
by beta moments, checks the determinant shift by enumerating
rooted forests, tests every strict subset through the tabulated
depths and compares the terminal expansion to [the signed
calculation](ladder.json). It also checks the four lower-loop
answers against [the independent forest method](../../../notes/reviews/2026-12-13-support-period.jsonl).
See [the receipt](weight.json).

~~~sh
python3 -B weight.py | cmp - weight.json
~~~
