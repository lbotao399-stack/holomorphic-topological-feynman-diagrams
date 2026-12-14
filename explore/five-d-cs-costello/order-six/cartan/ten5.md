# A one-dimensional formula for all 58 marked terms on core 3

The [nine integrations](nine5.md) on this five-loop core can be
followed by one more. The three ordered sums keep just **one**
positive ratio integral. Its integrands are given by successive
meromorphic differentials on algebraic curves, with initial values
on fixed curves. The tenth integration uses at most eight successive
differentials in the moving ratio. This is an upper bound including
products by shuffle. No independence of the resulting values is used.

## Arrange the single root

Only one length carries a square root. We can relabel the polynomial
by a graph automorphism, then select the apex of the triangle
$\{1,4,6\}$ independently of the original elimination order.
The cotree polynomial and positive length measure are invariant.
Move the **entire** ordered integrand with its labels and sign.
This is a change of variables and gives no symmetry factor.

| Original root | Count | New root | Role |
|---:|---:|---:|---|
| 2 | 4 | 2 | exterior |
| 6 | 9 | 11 | opposite |
| 7 | 14 | 4 | opposite |
| 8 | 9 | 5 | outgoing |
| 9 | 4 | 9 | outgoing |
| 10 | 18 | 11 | opposite |

The three terminal vertices $0,3,7$ attach to $6,4,1$ respectively.
Call the equivalent exterior star lengths at the two ends of the
opposite side $a,b$, with length one at the apex terminal by
homogeneity. Choose the second end at the marked outgoing edge
when there is one. We will integrate $b$ at fixed $a$. In terms of
$E_0=ab+a+b$, each terminal conductance equals the length at the
third terminal divided by $E_0$. In the external measure the
absolute Jacobian for all three lengths before fixing one is
$E_0^{-3}$ by the determinant lemma. Radial contraction then drops
the fixed unit length.

## Exterior integrals depend on the star by conic transport

Use the [core 3 chart](nine5.md#core-3-one-shared-conductance).
Here and only here write $D,C,u$ for the conductances on pairs
$03,07,37$. Put
$$
 R=uv+(u+v)w,\quad B=D-w,\quad K=D+v+vw/u,\quad
 N=uD+vD+uv,\quad uK+vB=N .
$$
Use $S=C-v$ unless the root is on edge 2, in which case $S=1$.
The key simplification is that **no other exterior edge is marked**.
The first exterior integration in $z$ produces rational multiples of
$$
 \sqrt{S R B},\qquad
 \sqrt{Suv R K}\,\theta,\qquad
 \theta=\arctan\sqrt{\frac{uK}{vB}} .
 \tag{1}
$$
Indeed the outside radical before that integration is
$\sqrt{SuvR}$, while the two endpoint types in the conic calculation
add $\sqrt{(R/u)B(R/v)}$ or $\sqrt K$ respectively.
The rational poles in $w$ are confined to $R,B,K$ and infinity,
allowing also zero without changing the argument. To see the list,
write $\Delta=K(z+(R/u)B/K)$ and $E=R/v$. In the rational
reduction on the two-root conic, denominators can come only from
leading coefficients, endpoints, and the separation
$E+(R/u)B/K=EN/(uK)$.

Apply the [conic transport rule](three_stars.md#a-conic-transport-rule)
in $w$. A square root or its reciprocal represents the same
type with rational factors allowed. The total differential of
$\theta$ is rational times the ratio of the two roots in (1),
by $\tan^2\theta=uK/(vB)$. Thus the angle differentiates into the
first type. Normalize the simple poles in $w$, including the
infinite pole. The table gives the square classes for their
coefficients and endpoint evaluations. **Multiply every entry by
$S$**. Constants in the conductances and rational squares in $v$
are suppressed. A dash denotes a branch point.

| Squared root before $S$ | $0$ | $D$ | $R=0$ | $K=0$ | infinity |
|---|---|---|---|---|---|
| $R B$ | $v$ | — | — | $1$ | $u+v$ |
| $uv R K$ | $D+v$ | $v$ | — | — | $u+v$ |

For instance, at $K=0$ we have $R=-uB$. At infinity use the
leading quadratic coefficient. At $w=D$ the angle has constant
term $\pi/2$ with odd corrections in $\sqrt B$, which do not
contribute constant terms against integer Laurent powers.
At $w=0$ its derivative is rational times the ratio of the
two endpoint roots. At a branch point the algebraic primitive
has half-integral powers. There is no extra simple-pole residue there.

More explicitly, a normalized pole integral of the angle has
derivative given by its endpoint evaluations and integrals of
the differentiated angle, by transport. The latter use $RB$,
with the coefficient of the original normalized pole in the
numerator and the new normalized coefficient in the denominator.
The same description with constant angle gives only endpoint
terms. Consequently the resulting list satisfies the triangular
differential rule with squared roots precisely of the displayed
types times $S$. All have degree at most two in $v$. This argument
tracks a separate radical per state and never requires their common
cover to be rational. A second application in $v$ on $0<v<C$
gives a triangular system in the terminal parameters with algebraic
one-forms, of length at most three. In particular it can be
transported as $b$ varies at fixed $a$.

## Inner integrals depend on the second arm by the same rule

Revert to [triangle notation](triangle5.md), so
$A=a+y,\ B=b+s,\ C=1$ with $s$ the outgoing length at the
second end. The normalized determinant of the inner network
is independent of $b$ at fixed $B$. Expand any polynomial in
$s=B-b$ before integrating. The two possible inner roots need
different treatments.

**Opposite root.** The last $B$ integral in the
[opposite-root calculation](triangle5.md#ten-opposite-roots)
uses only letters in $B$ and $a$ after taking out rational
coefficients in $b$. In particular both fields with three affine
radicals are fixed when $a$ is fixed. The lower endpoint $b$
moves on a fixed curve. Differentiation in $b$ just uses this
endpoint, besides differentiating the coefficients. Thus the possibly elliptic
cases give at most four successive differentials as functions of $b$.
The opposite length and first arm use up to three letters before
the second arm integral.

**Outgoing or no inner root.** Put $L=B-b$ for a root on $s$,
and $L=1$ otherwise. Use the [six-length formula](six_lengths.md)
with the [vanishing residue](periods.md#which-logarithms-survive)
at the whole shift. We show that before integrating $B$ each
state can be assigned a radical of the form
$$
                         \sqrt{L p(B)}
 \tag{2}
$$
where $p$ is constant or affine, up to a rational factor over
algebraic functions of the arms. This suffices to vary $b$ by
conic transport, even when the total field has positive genus.

For the algebraic terms use the rational variable $A$ or its
shifted square root $\sqrt{A+B}$ or $\sqrt{A+1}$. Rational
integration in $A$ contributes at most the original single
affine multiplier besides $\sqrt L$. For each shifted square
root the differential is an **even** rational function of
that root. A primitive consists of an odd rational function
and logarithms paired at opposite simple poles. At an endpoint
$t$ and a pole $q$ the odd primitive has square class $t^2$,
and the logarithm has coefficient of class $q^2$ as a rational
multiple of
$$
                     q\log((t-q)/(t+q)).
$$
Both $t^2$ and $q^2$ reduce individually to constants or affine
factors up to squares, by the [squared pole list](six_lengths.md#integrating-the-algebraic-terms).
The total differential of the logarithm is rational times $t/q$.
Hence it connects exactly the two states (2) for $q^2,t^2$.
At a collision use the one-sided logarithmic expansion in the
original length. The two square classes then agree up to squares.
At infinity the odd powers supply no extra algebraic constant.
The term that would have required the fourth substitution
$\sqrt{D/h}$ is absent by the vanishing residue.

At the angle boundaries put $h_0=B+a$ and $k=B+1$. Here are the
squared multipliers before $L$, followed by the classes reached
on differentiating the indicated function, with rational squares
removed.

| Function | Initial | After one derivative |
|---|---|---|
| $f_1(a,B)$ | $h_0$ | $1$ |
| $f_2(a,B)$ | $h_0$ | $k$ |
| Three summands of $f_3(a,B)$ | $B$ | $h_0,1,k$ respectively |
| Exceptional integral $J(B)$ | $B$ | $h_0,k$ |

For the first two rows use the logarithm and inverse hyperbolic
tangent in the [boundary calculation](six_lengths.md#removing-the-last-angle-integrations).
The three arctangent arguments have squares $aB/h_0$,
$a/(B(a+1))$, $ak/B$. For the last row use
[the derivative of $J$](six_lengths.md#the-exceptional-simple-fraction).
Its second logarithm at class $k$ differentiates to class $1$.
Only $B$ and $b$ derivatives are needed since $a$ is fixed.
The boundary constants at infinity have class $k$ or are rational.
This proves (2). The transport rule therefore gives at most three
successive differentials for the inner factor also in these cases.

## Final transport and convergence

The polynomial numerator is a finite sum of products in the two
sets of lengths. At fixed terminal response the denominator splits
as in [the nine integrations](nine5.md#common-convention).
Use the coefficient integrability argument there in the exterior
variables. More formally take a minimal separated decomposition of
the numerator over the field of rational functions of the response.
Each list of factors is independent. Evaluation at an invertible
set of regular points in one list expresses the other factors as
linear combinations of integrable slices by Fubini, in both
directions. Exceptional terminal parameters of measure zero do not
affect the integral. Local removals of apparent poles in each
variable use the same physical cutoff for the whole expression.

At fixed $a$, take the product of the two triangular systems in
$b$. The product rule lowers the sum of the two lengths. Algebraic
multipliers are kept outside the states. Append the $b$ differential
with its algebraic coefficient on the common finite algebraic cover,
using at most $3+4+1=8$ successive differentials. Use regular
interior initial values from the two shorter calculations.
There are finitely many collisions of algebraic divisors after
identically coincident ones are merged. At an endpoint or collision
use Puiseux and logarithmic expansions in the same $b$ coordinate
for every term, including the endpoint-velocity contributions of
[conic transport](three_stars.md#a-conic-transport-rule).
Ordinary convergence follows almost everywhere from the initial
absolute integral. The sum of all negative powers and divergent
logarithms therefore cancels on each side. The remaining integration
in $a$ is open.

## Positive ten-dimensional control

Use the terminal lengths $(a,b,1)$ at $0,3,7$ in order.
Thus $D=1/E_0,C=b/E_0,u=a/E_0$ in the exterior notation.
Use the inner controls of [the marked triangle](triangle5.md#two-definite-controls),
including their derivatives on the normalized determinant.
Multiply by $E_0^{-5}$, by the response Jacobian and
$\tau^{-15/2}$ with $\tau=1/E_0$, and by the following exterior
test density in $z,w,v$.
$$
 \frac{vN}{2uR^2}\sqrt{uv(C-v)R}\,
 \left(-\partial_z\sqrt{\frac{E-z}{(R/u)B+Kz}}\right).
$$
This is a positive rational multiple of $JV^{-15/2}$ on the
open chart. It tests the change of measure and endpoint integrations
without a claim about the physical numerator. The $z$ boundary
gives $\sqrt{u/(vB)}$. Use
$-\partial_w\sqrt{B/R}=N/(2\sqrt B R^{3/2})$
to obtain $\sqrt{Dv(C-v)/u}$. The $v$ integral gives
$\pi C^2\sqrt{D/u}/8$. The inner factor is either
$8/45$ or $\pi^2/40$ divided by $(a+1)^2 E_0^{3/2}$.
Finally
$$
 \int_0^\infty \frac{b^2\,db}{(a+(a+1)b)^4}=
 \frac{1}{3a(a+1)^3}.
$$
The two values after ten integrations at fixed $a$ are therefore
$$
     \frac{\pi}{135a^{3/2}(a+1)^5},
     \qquad \frac{\pi^3}{960a^{3/2}(a+1)^5}.
$$
The test uses $a>0$ fixed. For an integrable eleven-dimensional
control include one additional factor $a$ in the test density.
The last beta integral gives $35\pi/128$ times each constant,
so the results are $7\pi^2/3456$ and $7\pi^4/24576$.
The [replay](ten5.py) checks all four automorphisms on the 336
cotrees, the three triangle choices at 192 multilinear nodes, the
transport square classes and [both pairs of controls](ten5.json).

~~~sh
python3 -B ten5.py | cmp - ten5.json
~~~
