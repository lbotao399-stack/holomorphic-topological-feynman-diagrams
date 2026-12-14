# Two fourth-order tests in relative degree three

Use [the exact two-loop row](pure_three_resonance.md), the same
real charge assumptions, $q_1=1,q_2=b=v/u$ and $n=J-a$.
Put $\eta=1$ at $b=\pm2,\pm1/2$ and zero elsewhere.
At **every** $a\ge8$, coefficientwise in $t$,
$$
 \sum_n t^n\dim(E_5^{3,a})_{a+n}
 \ \le\ \frac{t^5+(1+\eta)t^6}{1-t}.
 \tag{1}
$$
In particular the fourth differential from this row has rank
at least four at each $n\ge7$ outside the four ratios.
This is an upper bound on the next cohomology, leaving open
further losses even at order four.

## Descent on poles

All calculations use divided powers of $B=B_0$ and ordinary jets.
Write $D$ for the classical differential at zero level and
$Q_2,Q_4$ for the rational operators in [the fourth-order
normalization](fourth.md). On the interval of counts $a-4$
through $a$ use the [two-pole comparison](pure_bound.md#localizing-the-two-scalar-constants).
The fourth operator also extends by differentiating fractions.
The identities up to order four extend by normal ordering,
as for the second operator. The comparison in degree three is
an isomorphism and that in degree four is injective, by filtering
the localized columns by count since $a-4\ge4$. In particular,
vanishing of the ordinary fourth obstruction implies solvability
on poles. Explicitly, a leading class with zero fourth obstruction
lifts to a degree-three cycle on the count interval. The isomorphism
there and at the leading count gives the same lift on poles.
We can keep only counts of the chosen parity.

Thus for a chosen degree-one pole representative $X$ surviving
$d_4$ one can solve
$$
 D Y=Q_2X,\qquad Q_4X-Q_2Y=D Z.
 \tag{2}
$$
A change of $X$ by a leading boundary is harmless by subtracting
a full boundary. For these counts no incoming differential into
degree three for $d_4$ remains from degree two. When working
modulo the incoming $d_2$ images one can likewise change $X$
by $Q_2$ of a classical cycle from count $a+2$ by taking its
full differential and truncating.

## Two partner slots

Use the [source representatives](pure_three_rank.md#restricting-the-source)
and their overall derivatives. For a single undifferentiated
partner generator the partner term is
$$
 \frac{B^{a-1}}{(a-1)!p_1p_2}\sum_i\psi_{i,1}F_i.
$$
Write $\lambda_i=\phi_{i,1}$, $\mu_i=\phi_{i,2}$,
$C=-\lambda_2 F_1+\lambda_1 F_2/b$ for its curl and put
$K_i=q_{3-i}^2F_i/6$. For a pure one-ghost term take $F_i=0$.
The part of $Y$ needed to account for the ghost-free equation
$DY=Q_2X$ is the [explicit primitive](pure_three_rank.md#removing-the-two-partner-output)
$$
 Y_*=
 \frac1{p_1p_2}
 \left(\frac{B^{a-4}B_2}{(a-4)!}
 -\frac{B^{a-3}}{(a-3)!}\sum_l\frac{\mu_l}{p_l}\right)
 \sum_i\psi_{i,1}K_i.
$$
The remaining partner part of $Y$ is a $\delta$-cycle, with
$\delta$ denoting the partner replacement of $B$. It follows
that the double curl of the ghost-free part of
$$
 Q_4X-Q_2Y_*                                                     \tag{3}
$$
must belong to the span of total derivatives of simple terms
divisible by $\lambda_1\lambda_2$. Indeed a $\delta$-boundary
has zero double curl. On a one-partner $\delta$-cycle the
three-$B$ fan has double curl
$$
 -\frac{b^2-1}{3}\lambda_1\lambda_2
       \big(C_Y(z_2)-C_Y(z_1)\big)
 \tag{4}
$$
for a simple representative, using divided powers. This is
[the two-curl formula](pure_three_d2.md#the-source-and-the-two-curls),
which only needs $\delta$-closedness for this component since
the ghost-free pieces anticommute with $\delta$. Here $z_1,z_2$
are the two marked momenta and $C_Y$ is the single curl. The
classification of one-partner $\delta$-cycles supplies simple
representatives and their derivatives.

We compute the coefficient $L$ of $z_1$ of degree zero in
$z_2$ for (3), suppressing the common simple poles and divided
power. The answer at the two scalar specializations is
$$
 \begin{aligned}
 L\big|_{\lambda_1=0}
  &=\left.\frac{(b^2-1)(4b^2-1)}{90}\mu_1\lambda_2 C
                      \right|_{\lambda_1=0},\\
 L\big|_{\lambda_2=0}
  &=\left.-\frac{(b^2-1)(b^2-4)}{90}\mu_2\lambda_1 C
                      \right|_{\lambda_2=0}.
 \end{aligned}                                                  \tag{5}
$$

Here are details including the extra pole in the primitive.
In a slot put $\bar i=3-i$, $e_1=-1$, $e_2=1$. The curls
on partner indices one, two and three, up to constants in
the third that cancel under exchange, are
$$
 U_i=\frac{e_i}{q_i}\lambda_{\bar i},\qquad
 V_i(z)=\frac{e_i}{q_i}(2z\lambda_{\bar i}+\mu_{\bar i}),\qquad
 W_i(z)=\frac{3e_i}{q_i}(z^2\lambda_{\bar i}+z\mu_{\bar i}).
$$
For the order-four term all five spokes consume undifferentiated
$B$. The [bare coefficient and sign](special_fourth.md#operators-on-the-required-cells)
give $-q_l^5/180$, with the emitted partner first.
For $Q_2Y_*$ with $B_2$ consumed, sum the three positions of
the differentiated spoke in the fan. The coefficients for
output indices $(3,1),(2,2),(1,3)$ are $1/5,1/6,1/5$
before the overall minus sign. With $B_2$ untouched the
double curl is zero because both partner indices equal one.
On the extra pole $\mu_l/p_l$ the zero-order scalar operator
in a marked slot differentiates the pole variable, giving
$V_i(0)z$ instead of $U_i$ in that slot. Only one such
differentiation can occur. The untouched extra-pole term
cancels by antisymmetry. Thus the result is simple and is
obtained by subtracting the exchange of $z_1,z_2$ from
$$
 \sum_{l,i}\left[
 -\frac{q_l^5}{180}\mu_l V_l(z_1)U_i F_i
 + q_l^3\left(\frac{\lambda_l}5 W_l(z_1)
              +\frac{\mu_l}6 V_l(z_1)\right)U_i K_i
 -\frac{q_l^3\lambda_l}3
    (V_l(0)z_1 U_i+U_l V_i(0)z_2) K_i
 \right].
$$
The $(1,3)$ term had no momentum dependence and canceled.
Expansion gives (5).

This test applies separately at each overall derivative order.
All expressions before differentiating are simple and depend
on the two marked slots but no free slot. The largest overall
derivative order is distinguished by its highest power of the
total symbol in the free slots, as in [the previous two-curl
proof](pure_three_d2.md#the-source-and-the-two-curls).
There are at least two free slots. Equating coefficients
therefore requires equality of the simple terms at that order,
after which their full derivatives can be subtracted. This
justifies testing divisibility before differentiating.

## The two lowest curl degrees

For $n=6$, divisibility of $C$ by $\lambda_1$ is precisely
annihilation of the dual monomial $p=X_1X_2$. Indeed without
$\lambda_1$ the two scalar slots of that species must both have
index two, exhausting the two units of excess degree.
For $\lambda_2$ the analogous monomial is $q=Y_1Y_2$.
In the [zero-marked-variable quotient](pure_three.md#the-five-variable-quotient)
one has
$$
 p=b(b+1)w^2/2-bq,\qquad w=Y_1+Y_2.
$$
Thus $p,q$ are independent in degree two. Both conditions
in (5) together kill the two curl generators, except that at
the four ratios of (1) they impose just one independent condition.

For $n=7$ the degree-three quotient has dimension one,
with
$$
 pw=b(2b+1)w^3/6,\qquad qw=(b+2)w^3/6 .
$$
Divisibility by $\lambda_1$ would force annihilation of $pw$,
and divisibility by $\lambda_2$ would force annihilation of $qw$.
Whenever a degree-seven generator is possible by
[the two-loop result](pure_three_resonance.md), the ratio is
neither $-2$ nor $-1/2$. At least one applicable test has
nonzero right hand monomial. Thus no nonzero degree-three
curl survives this test. In total the possible contribution
of the quotient by the one-ghost subspace is at most
$\eta t^6/(1-t)$.

## A one-ghost test

Now let $X$ have a pure one-ghost representative. There is
no ghost-free output of $Q_4X$. Thus (4) must vanish on the
partner component of $Y$, forcing its curl to be independent
of the marked variable. In the one-ghost component of the
first equation of (2), pass to $\delta$-cohomology. This asks
for the corresponding gauge primitive **within** the space
of curls independent of the marked variable. The right hand
side is multiplication of the scalar coefficient of $X$ by
$\lambda_1\lambda_2$ with the indicated ghost carried along,
times the common nonzero scalar from (4). The equations
again separate by overall derivative order, since the gauge
operators commute with differentiation with ghosts included.

The dual gauge sequence is now on the separately symmetric
polynomial ring with $z=0$ modulo $pq$. Its elements are
$h_j=X_1^j+X_2^j+b(Y_1^j+Y_2^j)$. Here
$$
 h_4+(b-1)w h_3+2(b+1)pq\in(h_1,h_2).
$$
This follows by putting $X_1+X_2=-bw$ and
$p=b(b+1)w^2/2-bq$. Every $h_j$ with $j\ge5$ also belongs
to $(h_1,h_2,h_3)$ modulo $pq$ by the recurrence of the
monic quartic with these four scalar roots. Thus for every
$j\ge4$ there is a dual Koszul cycle with ghost index $j$
corrected using only indices one through three. Pair these
cycles and their multiples by $X_1+X_2$ with the proposed
gauge image. By [the evaluation map](pure_three_d2.md#the-one-ghost-subspace)
the leading coefficients give both basis tests $1,X$ for
the dual one-ghost coefficient ring. Therefore a solution
is determined, at most, by its ghost-index-three coordinates.
Equivalently the one-ghost contribution is bounded by
$(t^5+t^6)/(1-t)$. In particular the $A_0c_4$ generator
survives two loops but fails at order four.

Adding this bound to the possible curl contribution proves
(1), without any assumption that a mixed representative splits
into separate survivors.

The [exact check](pure_three_four.py) sums the raw fan moments,
computes both double curls and verifies the gauge substitutions.
See the [receipt](pure_three_four.json).

~~~sh
python3 -B pure_three_four.py | cmp - pure_three_four.json
~~~
