# Nine integrations for all 87 marked triangular terms

The [29 and 58 terms on cores 0 and 3](triangle5.md) have
**two-dimensional formulas**. Integrate the whole six-edge exterior
network at fixed terminal conductances, leaving only the two
ratios of those conductances. In these coordinates three exterior
integrations are independent of the six integrations meeting the
triangle. The three need at most three successive meromorphic
differentials per word, in addition to the inner six-length answer.
This does not evaluate either remaining ratio integral.

## Common convention

Use the edge order, transfers, normalizations and root assignments
in the [marked calculation](triangle5.md). Delete the triangle and
its three outgoing edges. Let $V$ be the product of the six
remaining lengths times the internal Laplacian determinant on the
two nonterminals. Write $\tau$ for the tree sum of the three-terminal
response in conductances, so $V\tau$ is the exterior cotree
polynomial. As in [the four-terminal calculation](seven5.md#four-terminal-network),
$U/(V\tau)$ for the full cotree polynomial $U$ depends only on
the six inner lengths and the three terminal conductances.
It is exactly the normalized triangle determinant with the star
arms obtained from those conductances.

Use the first two independent terminal conductance ratios as the
remaining data, fixing a third conductance at one. More explicitly,
retain all three conductances during the calculation and put one
at one in the final expression. Denote by $J$ the absolute Jacobian
of the six exterior lengths with the three conductances included.
The component of the radial field at the fixed conductance is
$-1$ on the section. Thus the same $J$ gives the positive measure
after dropping that differential.

With the six inner variables held fixed the $z,w,v$ integrand
in each chart below is
$$
              J V^{-15/2}\,P(T)\,\eta .
 \tag{1}
$$
Here $T$ denotes the six exterior lengths and $P$ is polynomial
in them, with arbitrary coefficients independent of $z,w,v$.
The factor $\eta$ is either 1 or the square root of the
distinguished exterior length. In the first case keep the inner
square root in the [six-length rule](triangle5.md). In both cases
keep the common $\pi$, $\tau^{-15/2}$ and all inner factors outside
(1). No product with a second square root is needed.

The [incident and individual degree bounds](poles.md#the-shortened-rule)
apply to (1). In particular an exterior length has degree at most
six, or at most five if it carries the square root, by integrating
that length to infinity with other lengths fixed in an open set.
The coefficient integrations are valid as in
[the interpolation argument](seven5.md#the-first-exterior-integral).
Indeed the normalized inner determinant is fixed on these fibers,
so absolute integrability at a full set of inner settings gives it
for each polynomial coefficient by finite interpolation. The
result retains the inner degree bounds. We always use a common
cutoff on a split interval, taking constant terms only after all
primitives have been put back in the same coordinate.

## Core 0, two stars

The exterior is a pair of stars with centers 0 and 1 and terminals
5, 6, 7. Index each conductance in the terminal triangle by the
opposite terminal. Split the three positive values $H,G,K$ into
$$
       (z,v,w),\qquad (H-z,v',w'),\qquad v'=G-v,\quad w'=K-w.
$$
The split variables run over $0<z<H$, $0<v<G$, $0<w<K$.
For an exterior root put its star first and its opposite
conductance first by permuting the two stars and the three labels,
then undo the terminal permutation in the final data. This puts
the marked length at $z/\Delta_1$. Write
$$
 \begin{aligned}
 A&=v+w,& B&=v'+w',& a&=vw/A,& L&=H+v'w'/B,\\
 \Delta_1&=A(z+a),& \Delta_2&=B(L-z),&
 Q&=AB(L+a).
 \end{aligned}
$$
The original lengths are the two triples divided by
$\Delta_1,\Delta_2$ respectively. By the [inverse star formula](seven5.md#core-1)
$$
 V=(\Delta_1\Delta_2)^{-1},\qquad J=V^3 .
$$
These are bijective positive coordinates. The first factor in
(1) is $(\Delta_1\Delta_2)^{9/2}$ after combining $J$ and $V$.

We use the following elementary reduction several times. For a
square-free polynomial $F$ of degree one or two, an integrand
$R(z)/\sqrt F$ with rational $R$ can be reduced by subtracting
derivatives of $\sqrt F\,g$. On the numerator this subtracts
$Fg'+F'g/2$. At a root of $F$ remove each pole of order $n$
with a multiple of $(z-b)^{-n}$, since the leading multiplier
is $(1/2-n)F'(b)$. At other points remove orders $n\ge2$ with
$(z-b)^{1-n}$. Reduce the polynomial part by powers $z^m$ whose
leading degrees are $m+\deg F-1$. Only simple fractions away
from roots and, for degree two, a constant can remain.

### The 15 inner roots

First integrate in $z$ with $F=(z+a)(L-z)$. The only poles
are roots of $F$ and infinity. The constant multiplying
$1/\sqrt F$ is determined by the coefficient of $1/z$ in the
original differential at infinity, since derivatives have zero
residue there. Up to $\sqrt{AB}$ it is rational with denominators
only from $A,B$. Indeed at infinity the two linear polynomials
$\Delta_1,\Delta_2$ have leading coefficients $A,-B$.
No root separation is needed to obtain the constant.

At an endpoint $b=0,H$ write
$$
  D_b=AB(b+a)(L-b),\qquad
  \theta_b=\arctan\sqrt{\frac{b+a}{L-b}} .
$$
Thus $D_0=vw(HB+v'w')$ and $D_H=(HA+vw)v'w'$ are quadratic
in $w$ for fixed $v$. The subtracted primitive gives rational
multiples of $\sqrt{D_b}$. The angle part is twice the constant
times $\theta_H-\theta_0$.

For the $w$ integral use the same reduction with $F=AB$ on
the angle coefficient. The only residual angle integrals are
$$
              \int_0^K \theta_b\,\frac{dw}{\sqrt{AB}} .
 \tag{2}
$$
Integrate the derivatives by parts. Differentiating $\theta_b$
in either variable gives a rational multiple of
$1/\sqrt{AB D_b}$. Thus after multiplication by $\sqrt{AB}$
the new integral uses just the conic $\sqrt{D_b}$, giving
algebraic terms and logarithms. To differentiate (2) in $v$
use $W=\partial_v-\partial_w$ which fixes $A$ and $B$.
The derivative is the upper minus lower boundary of
$\theta_b/\sqrt{AB}$ plus the integral with $\theta_b$
replaced by $W\theta_b$. Again this uses only $\sqrt{D_b}$.
This proves that the derivative of (2) needs at most one logarithm.

### The 14 exterior roots

Here the original $z$ factor including the square root, before
the polynomial multiplier, is
$$
               \sqrt z\,\Delta_1^4\Delta_2^{9/2}.
$$
Use $F=z(L-z)$. There can now be a simple fraction at $-a$ in
addition to the constant. The two basic integrals on $[0,H]$ are
$$
 \int\frac{dz}{\sqrt F}=2\theta,\qquad
 \int\frac{dz}{(z+a)\sqrt F}=\frac{2\phi}{\sqrt{a(L+a)}},
$$
$$
 \theta=\arctan\sqrt{\frac{HB}{v'w'}},\qquad
 \phi=\arctan\sqrt{\frac{H Q}{vw v'w'}}.
$$
Both follow by $\sqrt{z/(L-z)}$. The algebraic boundary terms
are rational multiples of $\sqrt{v'w'}$ since the original
multiplier besides $\sqrt F$ is rational times $\sqrt B$.
At zero the primitive has no pole there and vanishes.

Set $v=r w$, with Jacobian $w$, so
$0<w<b(r)=\min(K,G/r)$ and $0<r<\infty$. Split at $r=G/K$.
Then
$$
 Q=w(\Phi-\Psi w),\quad
 \Phi=(1+r)(H(G+K)+GK),\quad \Psi=H(1+r)^2+r^2 K+G.
$$
Two pole restrictions are important for the next integration.

1. The coefficient of $\theta$ is $\sqrt B$ times a rational
   function with $w$ poles only at $0$ and $B=0$. As before use
   the expansion at $z=\infty$ with the two leading coefficients
   $A,-B$, now $A=(1+r)w$.
2. The coefficient of $\phi$ is $\sqrt Q$ times a rational
   function of $w$ with poles only at roots of $Q$, allowing
   algebraic constants in $r$. Indeed the residue of the
   $z$ differential at $-a$ equals the surviving simple fraction
   coefficient divided by $\sqrt{-a(L+a)}$. Compute this residue
   before reducing. In the local expansion at $-a$ the only
   divisions are by $A,a,\Delta_2(-a)=Q/A$, since
   $\Delta_1=A(z+a)$ there. The square root is, up to a constant
   phase,
   $\sqrt{aQ/A}=\sqrt{rQ}/(1+r)$. This proves the restriction
   even when the pole before reduction has high order.

Apply the elementary reduction in $w$ to each multiplier. This
leaves just the two integrals
$$
 K_0(r)=\int_0^{b(r)}\frac{\theta-\theta(0)}{w\sqrt B}\,dw,\qquad
 K_a(r)=\int_0^{b(r)}\frac{\sqrt\Psi\,\phi}{\sqrt Q}\,dw ,
 \tag{3}
$$
where $\theta(0)=\arctan\sqrt{H(G+K)/(GK)}$ is independent of
$r$. Integrate its omitted term separately by a logarithm with
the common lower cutoff. The first reduction has degree one and
one possible simple fraction at zero. The second has degree two
with both finite poles at roots. After integration by parts every
new integral uses only the conic $\sqrt{v'w'}$, since the angle
derivatives are rational multiples of $1/\sqrt{B v'w'}$ and
$1/\sqrt{Q v'w'}$, respectively.

For the derivatives of (3), write $h$ for the displayed measure
coefficient and use $W=\partial_r+E\partial_w$. Take
$$
 E=-w/(1+r)\quad\text{for }K_0,\qquad
 E=w\,\partial_r\log(\Phi/\Psi)\quad\text{for }K_a .
$$
In either case $\partial_r h+\partial_w(E h)=0$.
In the second case $h=1/\sqrt{w(\Phi/\Psi-w)}$.
For either angle numerator $f$ the derivative therefore equals
$$
        (b'-E(b))h(b)f(b)+\int_0^b h\,Wf\,dw .
$$
The lower term is zero using the subtraction for the first
integral. In the second, $E h$ vanishes there as $\sqrt w$.
Only $\sqrt{v'w'}$ remains in each new integral, so a single
logarithm again suffices.

### Endpoint and transport details for core 0

At a regular interior setting, the integrals (2) and (3) converge.
In (3) the first angle difference is divisible by $w$ near zero
and the second angle is bounded there. The upper endpoint is a
simple zero of $v'w'$ in (3) and $B,Q$ there are positive.
In (2) $A,B$ are positive at both endpoints. The angle expansions
are analytic in a square root of endpoint distance, using the
reciprocal argument when necessary. Thus derivatives near an
upper endpoint are bounded by a constant times the inverse
square root of distance. At the lower endpoint in (3) the
subtracted first numerator stays divisible by $w$ under transport,
and the second transported derivative is bounded. These estimates
are locally uniform away from the stated split values. They justify
the differentiation formulas by truncation, including the moving
upper limit.

Initialize each integral at a regular point by its displayed
formula, writing the angle as an initial value plus the integral
of its logarithmic derivative representation. This uses at most
two successive differentials. The two square roots for each word
branch over at most four points in total including infinity, by
the displayed quadratics or affine factors. Hence a curve of
genus at most one suffices for each initial value. The derivatives
found above have algebraic coefficients times at most a single
logarithm of an algebraic function. Integrating these derivatives,
then the remaining variable $v$ or $r$, uses at most three
successive meromorphic differentials on finite algebraic covers.
Algebraic boundary terms and the separate logarithm from the
subtraction above also meet this bound.

## Core 3, one shared conductance

The terminals are $0,3,7$ with conductances $D,C,u$ on pairs
$03,07,37$ respectively. Eliminate 5 first, then 2. The second
star supplies $w,v,u$ on the three pairs. Use
$$
 R=u(v+w)+vw,\quad A=R/u,\quad B=D-w,\quad E=R/v,\quad
 K=A+B,\quad \Delta=AB+Kz .
$$
The first star supplies $z,A,B$ on pairs $23,02,03$. The
original six lengths are
$$
 (T_0,T_7,T_{10})=(z,B,A)/\Delta,\quad
 T_2=1/(C-v),\quad T_6=1/(E-z),\quad T_8=w/R.
$$
Thus $0<v<C$, $0<w<D$, $0<z<E$ give exactly the positive
domain. The two pivots and Jacobian give
$$
 V=\frac{R}{uv(C-v)(E-z)\Delta},\qquad
 J=\frac{R}{u^2v^2\Delta^3(C-v)^2(E-z)^2}.
$$
Indeed the first pivot times its three lengths is $1/\Delta$.
The second pivot is $R^2/(uvw)$. For the Jacobian combine
$\Delta^{-3}$, the two reciprocal derivatives and
$|\partial(A,E,w/R)/\partial(u,v,w)|=R/(u^2v^2)$.

Keep $v$ fixed during the $z,w$ integrations. Set $a=AB/K$ and
$N=uD+vD+uv$. Crucially
$$
              uK+vB=N,\qquad E+a=EN/(uK).
$$
Besides factors independent of $w,z$ and rational factors, the
measure in (1) before $\eta$ has square root
$\sqrt{R\Delta(E-z)}$. Its exact powers are
$$
 \frac{(uv)^{11/2}(C-v)^{11/2}}{R^{13/2}}
                  \Delta^{9/2}(E-z)^{11/2}.
$$
The following cases exhaust the 58 terms.

* For the four inner roots or the roots on edges 2 and 8,
  let $P=R$ except on edge 8 where $P=w$. Up to rational
  factors the outside root is $\sqrt P$. Use the quadratic
  $(z+a)(E-z)$ as before. Only roots and infinity can be poles.
  Its endpoint angle is $\arctan\sqrt{E/a}=\arctan\sqrt{uK/(vB)}$.
  Thus the $w$ terms are rational multiples of
  $\sqrt{PB}$ or $\sqrt{PK}\arctan\sqrt{uK/(vB)}$.
  For the algebraic endpoint use $KaE=ABE$.
* For edge 6 the factor $(E-z)$ now has exponent five before
  multiplying by the polynomial. The degree in $T_6$ is at
  most five. Thus the $z$ integral involves only polynomials
  times half-integer powers of the affine $\Delta$. Its two
  boundaries use $\sqrt{RAB}$ and $\sqrt{R E N/u}$, hence
  only $\sqrt B$ in $w$ besides constants.
* For edges 7 and 10 put $P=B$ and $P=A$ respectively. After
  the marked root only $\sqrt{RP}$ remains outside the square
  root of $E-z$. Substitute $t=\sqrt{E-z}$. The exponent
  $11/2$ and degree at most six in $T_6$ give a regular even
  rational integrand at zero. Its only other finite poles are
  $t^2=E+a$. Partial fractions therefore give rational multiples
  of $\sqrt E$ and
  $(E+a)^{-1/2}\operatorname{artanh}\sqrt{E/(E+a)}$.
  Restoring the outside root gives the two types
  $\sqrt P$ and $\sqrt{PK}\operatorname{artanh}\sqrt{uK/N}$.

Each $w$ term is a rational differential times at most one
logarithm on a rational curve. For the first case the two roots
are $\sqrt{PK},\sqrt{BK}$. Divide by $K$ and use $1/K$ as
parameter. The squared roots $P/K,B/K$ are affine in that
parameter, so the two roots rationalize together by a conic.
For the last case the roots reduce to $\sqrt P,\sqrt K$.
Single quadratic roots in the algebraic terms also rationalize.
Integrate in $w$ by partial fractions and integration by parts
for higher poles. This gives logarithmic words of length at most
two with algebraic letters in $v$. The [moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants)
now integrates $v$ with at most three successive meromorphic
differentials.

For both cores take logarithms by continuation on the stated
intervals. Split at collisions and singularities, using the
[common endpoint convention](adjacent.md#the-alphabet-and-the-genus-bound)
with local parameters on finite covers. The original absolute
convergence and the fixed-response coefficient argument ensure
cancellation of divergent parts. The two remaining integrations
are over terminal response ratios alone.

## Positive nine-dimensional control

On core 0 take $H=G=K=1$, hence $\tau=3$ and the equivalent star
has all lengths $1/3$. Let $M=U/(V\tau)$ and use the inner
variables of [the six-length control](triangle5.md#two-definite-controls),
renaming the last outgoing length $s$ to distinguish it from the
exterior coordinate $z$. Use the following polynomial over $U^{15/2}$
with the extra root $\sqrt{z/\Delta_1}$ and the exterior Jacobian
$$
 \Delta_1^{-4}\Delta_2^{-5}\frac{1-z}{\Delta_2}
 \cdot x x_2 s\, M^{15/2}
       \partial_{x_1}\partial_{x_3}\partial_y\partial_s M^{-7/2}.
$$
Indeed each $\Delta_i^{-1}$ is the sum of products of two lengths
of that star, and $(1-z)/\Delta_2$ is its indicated spoke.
The inner factor integrates after division by $M^{15/2}$ to
$9\pi\sqrt6/20$, by the same two beta moments there with both
extra exponents zero. Including $\tau^{-15/2}$ gives
$\pi\sqrt2/4860$. The four derivatives have positive sign by
the same Gaussian argument.

The remaining integral on the unit cube has density
$\sqrt z(1-z)\Delta_2^{-3/2}$. Put $a=1-z$. Integrating first
in $v',w'$ gives
$$
     4\sqrt z\left(2\arctan(1/\sqrt a)
                         -\arctan(\sqrt{1+2a}/a)\right).
$$
For instance integrate in $v'$ by the primitive
$-2/((a+w')\sqrt{\Delta_2})$, then use $\sqrt{w'}$ and
$\sqrt{a+(1+a)w'}$ in the two terms. The derivative of the
bracket in $a$ is
$(1/\sqrt{1+2a}-1/\sqrt a)/(1+a)$.
Integrating by parts in $z$ gives $4\pi/3$ plus $8/3$ times
the second minus the first of the following integrals
$$
 \int_0^\infty\frac{2t^4\,dt}{(2+t^2)(1+t^2)^2},
 \qquad
 \int_0^1\frac{18t^4\,dt}{(2+t^2)(1+2t^2)^2}.
$$
Use $t^2=z/(1-z)$ and $z/(3-2z)$ respectively. Partial fractions
give the full nine-dimensional value
$$
        \boxed{\displaystyle
 \frac{\pi\sqrt2}{4860}
          \left(8\pi+\frac43-18\sqrt2\arctan\sqrt2\right)} .
$$
The [replay](nine5.py) checks this value, the charts and mark
counts, the pole and transport identities, and 64 multilinear
determinant tests per core against 363 and 336 cotrees. See the
[receipt](nine5.json).

~~~sh
python3 -B nine5.py | cmp - nine5.json
~~~
