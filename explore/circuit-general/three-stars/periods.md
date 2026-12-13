# The integer periods of the bipartite graph with one extra edge

## Theorem

Add an edge joining two vertices in the same part of the complete bipartite
graph $K_{3,3}$. Let $U(t)$ denote its sum of monomials in the resistances
**outside** a spanning tree, one monomial per tree. At an integer level $q$
consider the projective periods
$$
 I_q(\alpha)=\int_{t_e>0}
       \frac{\prod_e t_e^{\alpha_e-1}}{U(t)^q}\,\Omega,
 \qquad \sum_e\alpha_e=5q .
$$
Here $\Omega$ is the positive projective measure obtained by fixing any
one resistance to one and integrating the nine others. Require positive
integer powers and absolute convergence, equivalently the strict
[proper-subgraph inequalities](triangles.md).

For **every integer $q\ge3$** their rational span is exactly
$$
 \operatorname{span}_{\mathbb Q}\{1,\zeta(3),\zeta(5),\zeta(3)^2\}.
$$
The equality refers to spans of numbers. No assertion of linear
independence is needed. At level two the only period is $36\zeta(3)^2$.
There is no positive solution at level one.

For the [three original graphs](README.md), series integration on each
scalar tree term puts every finite word of original holomorphic currents
in this same span at rational sources. In particular this replaces the
alternating Euler-sum upper bound for those graphs. The argument uses the
[original-current expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).
It retains the injection on the subdivided edge. Each edge insertion
supplies a tree current and one further factor of the spanning-tree
denominator. Affine independence in the Jacobian enforces strict
convergence on each proper edge subset before the positive series
integrations. Integrating the split fraction term by term gives rational
beta factors and preserves convergence. The lower bound in the theorem is
for scalar periods, without a sharpness assertion for a prescribed current
word.

## A coefficient of the triangle function

Fix the two endpoints of the added edge at $0,1$ in position space.
The [three independent stars](triangles.md) give a product of three
one-loop triangle functions integrated over the third hub. Write $z$
for its complex coordinate after the angular integration, $b=\bar z$,
$s=z-b$, $A=zb$, $B=(1-z)(1-b)$, $X=\log A$, $Y=\log B$ and
$F=P_{01}-P_{10}$ in the [single-valued convention](ordinary.md).
The measure includes
$$
 \frac{(-1)^{q-1}(q-1)!}{(2q-2)!}s^{2q-2}\frac{d^2z}{\pi}.
$$

Each triangle $H_q(u,v,w)$ with powers at $0,1,z$ is a rational
linear combination of $1,X,Y,F$. Its only possible denominators are
powers of $A,B,s$. More precisely the coefficient of $F$ is
$$
 \frac{P(A,B)}{s^{2q-3}},\qquad
 P\in\mathbb Q[A,B],\qquad \deg P\le 2q-3-w.
$$

**Proof.** The four-dimensional unit triangle is $F/s$. The
higher-dimensional equal-power seeds have $P=0$. In the
[dimension recurrence](star.py) a derivative in $A$ or $B$ raises
the denominator power by two and increases the numerator degree by at
most one, since $s^2=(1-A-B)^2-4AB$. Differentiating $F$ only produces
logarithms. The incident power $w$ increases by one as $q$ increases
by one. A derivative in the squared hub separation uses homogeneity
and the two Euler derivatives, increasing the degree by at most two
with $w$ fixed. This proves the degree bound for these steps.

For $t=2q-u-v-w=q-1$ and $w<q-1$, the inversion about $z$ of the
triangle with final power $t$ interchanges $A,B$ and supplies
$A^{v-1} B^{u-1}$. The change $z\mapsto1-z$ reverses both $F$ and
$s$. The new degree is at most $(q-2)+(q-1-w)$ as required.
If $t=w=q-1$ then $u=v=1$. Inversion about zero gives the polynomial
$A^{q-2}P(1/A,B/A)$ from the triangle with powers $(q-1,1,q-1)$.
Its degree bound $q-2$ prevents negative powers. In both cases the
inverted triangle is already covered by the derivative steps at this
level or the seed. This finishes the induction.

## A residue test with a shifted dilogarithm

The separate terms in a triangle expansion can be singular on the
real axis. To control those singularities we first work with formal
Laurent series in $s$, holding $b$ fixed, with coefficients rational in
$b$ and polynomial in two independent constants $X_0,Y_0$. Use
$$
 X=X_0+\log(1+s/b),\quad Y=Y_0+\log(1+s/(b-1)),\quad
 \partial_sF=\frac{X}{b+s-1}-\frac{Y}{b+s},\quad F(0)=0.
$$

Every unshifted triangle is regular in this ring. To see this, first take
a real $x$ strictly between zero and one. The original triangle is bounded
for its third hub in a compact neighborhood of $x$. Indeed one can use
disjoint balls about the three hubs with integrable radial powers there
and the integrable large-distance power outside a fixed compact set.
The actual logarithm constants on the diagonal are $2\log x$ and
$2\log(1-x)$. Local complexification gives the displayed Taylor series
since the single-valued $F$ vanishes there. If there were a leading
negative Laurent power, take $b=x-i y$ and $s=2i y$ and let $y$ tend to
zero. Boundedness forces its coefficient to vanish for these logarithm
constants at every $x$. Continue the resulting identity about zero and
one. The two logarithms acquire independent integer multiples of
$4\pi i$. A polynomial vanishing on that product of two infinite sets
vanishes identically, contradicting the choice of the leading power.

Now replace $F$ by $F+h$ for an independent constant $h$. This change
commutes with $\partial_z$ at fixed $b$. In
$$
 s^{2q-2}\prod_{j=1}^3 H_q(u_j,v_j,w_j)
$$
the coefficient linear in $h$ has **no negative power of $s$**. In
each of its three summands the two unshifted triangles are regular,
and the remaining factor has at most $2q-3$ powers of $s$ in the
denominator. The coefficient cubic in $h$ has no denominator other
than a power of $s$.

## Reduction of the plane integral

All integrations by parts use the same cutoffs. Remove disks of radius
$\epsilon$ about zero and one, restrict $|z|<1/\epsilon$ and delete
$|\operatorname{Im}z|<\delta$. Extract the constant in powers and
logarithms of $\delta$ first and $\epsilon$ second. The sum before
splitting converges absolutely and this operation recovers its integral.
The [boundary calculation](boundary.md) gives every derivative term
explicitly, including the finite parts at the ends of the deleted strip.
They are rational. The reductions below can equivalently be applied
on the common cut domain first, so no convergence of the separated
integrals is assumed.

Partial fractions in $z$ give ordinary factors with poles only at
$0,1,\infty$ and diagonal factors $R(b)s^{-r}$ with $R$ rational
and poles only at $0,1,\infty$. Let $M=F^n X^p Y^l$, with
$n+p+l\le3$. For $r>1$ use
$$
 \frac{R M}{s^r}=
 \frac{R\partial_z M}{(r-1)s^{r-1}}
 -\partial_z\!\left(\frac{R M}{(r-1)s^{r-1}}\right).
$$
The first term has smaller weight $2n+p+l$, since
$\partial_z X=1/z$, $\partial_z Y=1/(z-1)$ and
$\partial_z F=X/(z-1)-Y/z$. Repeating partial fractions and this
identity leaves only simple diagonal poles.

The residue in $s$ of any formal derivative at fixed $b$ is zero,
including after the shift by $h$. Each ordinary term is regular at the
generic diagonal. The coefficient of $h$ in the remaining residue
is therefore both zero and the sum of $R(b)X_0^pY_0^l$ over the
terms with $n=1$. Independence of the two formal constants forces
each combined coefficient to vanish. For $n=3$ the coefficient $R$
is polynomial in $b$, since partial fractions of a polynomial in $z,b$
divided by a power of $s$ introduce no other poles and differentiation
of $M$ lowers $n$ in this case.

For even $n$ reflect $z$ and $b$ in the symmetric cut domain. The average
has the ordinary rational factor $(R(b)-R(z))/(2s)$ whose diagonal
singularity is removable. For $n=3$ choose a polynomial primitive
$J'(b)=R(b)$. Then
$$
 \frac{R(b)F^3}{s}=(\partial_z+\partial_b)\frac{J(b)F^3}{s}
 -\frac{3J(b)F^2}{s}(\partial_z+\partial_b)F .
$$
The last derivative is $X(1/(z-1)-1/(b-1))-Y(1/z-1/b)$,
divisible by $s$. Thus it remains to integrate ordinary terms alone.

Finally take partial fractions separately in $z$ and $b$. For any
factor other than a simple pole take a rational primitive in that
variable and integrate by parts. Each derivative hitting $M$ lowers
the weight. All ordinary cubic terms have polynomial rational
coefficients, so none can survive at weight six. Every integral left is
in the [simple-pole table](ordinary.md#simple-pole-table) with $n\le2$.
Its entries use only $\zeta(3),\zeta(5),\zeta(3)^2$. This proves the
upper bound. The [implementation](plane.py) groups operations by
descending weight. Its reflection step creates no diagonal term and
the cubic step creates only ordinary or even terms, so both commute
with the linear residue test. It rejects any nonzero combined linear
residual and any cubic simple-pole pair.

## Lower bound

At $q=3$ the [four scalar witnesses](controls.json) have coefficient
matrix in the stated order
$$
 \begin{pmatrix}
 -1/36&2&-5/3&0\\
 11/36&-1/3&0&1/2\\
 -7/12&1&0&0\\
 1/18&-1/3&0&1/2
 \end{pmatrix}
 \qquad\text{with determinant }-5/24.
$$
The same calculation gives $36\zeta(3)^2$ for the unit vector at
$q=2$. The controls compute these integrals directly from the triangle
products. At each successive level multiply by $U/U$ and expand the
numerator. Every term is convergent by positivity, since it is bounded
by the original integrand, and has strictly positive integer indices.
Thus each period is a finite sum of periods at the next level, giving
the claimed equality for all $q\ge3$.
