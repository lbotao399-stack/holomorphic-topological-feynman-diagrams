# All twelve ordered path periods at finite angle

Take the [twelve ordered paths](../fourth/path.md) with any
nonnegative holomorphic derivative counts at their five endpoints.
Use $c=\cos\theta$ with $-1<c<1$, $\sigma=\sqrt{1-c^2}$ and
$\xi=z_A-z_B$. Each individual scalar, multiplied by
$\pi^3\xi^{4+J}$, has a **finite** expression in iterated
integrals of length at most six. Here $J$ counts all endpoint
derivatives. The coefficient field allows algebraic functions
of $c$. The paths used are on the following curves.

* A rational line suffices for all but the last integration in
  each sector.
* The adjacent pair uses the elliptic curve
  $y^2=(1+a^2)^2-4c^2a^2$ for $c\ne0$.
* The opposite pair uses the quartic
  $y^4=1-c^2 a^4$.
* The original long-gap angle uses a finite algebraic cover
  given by the polynomial lists in Section 4.

These are upper bounds. The construction below specifies the
poles, branches and paths independently of $J$. The angular
Gaussian reduces to just three faces. The remaining five
integrations have explicit elimination orders, including the
case where the discriminants on two different faces cannot
be rationalized in the same variables. At zero cosine use
the [perpendicular formula](path_jets.md), with its stronger
level and length bounds. All statements concern the ordered
scalar before the color contraction, coupling constants and
corrections to the operators on the lines.

## 1. Three faces of the Gaussian

Keep the notation of the [path recurrence](path_taylor.md#1-the-path-recurrence),
in particular its table for $M,f$, and $L=f/\sqrt Y$.
Use $\lambda=\tau c$ for either short-line orientation.
Set
$$
 \alpha=L^tM^{-1}L=\frac{v b_1+x a}{QY}
        =1-\frac{G}{QY},\qquad H=1-\lambda^2\alpha,
 \qquad r_j=\frac{f_j}{\sqrt{Y M_{jj}}}\quad(j=1,2).
$$
The identity for $\alpha$ follows by expanding $G$.
Thus $0<\alpha<1$ and $|r_j|\le\sqrt\alpha$ by
Cauchy–Schwarz. The principal values of $\arccos$ are
between zero and $\pi$. Write
$$
 \begin{aligned}
 B&=\sum_{\{i,j\}=\{1,2\}}
       \frac{(M^{-1}f)_i}{4\sqrt{Y M_{jj}}}\,
          \frac{\arccos(\lambda r_j)}
               {\sqrt{1-\lambda^2 r_j^2}},\\
 C&=\frac1{4\sqrt{GQ}}\arctan\frac{\sqrt{GQ}}h,
          &D&=D_0+D_1 .
 \end{aligned}
$$
The sum is over both orders. Define the following finite
kernel with ordinary differentiation in $\lambda$ at fixed
resistances,
$$
 \boxed{\displaystyle
 \mathcal K=D\,\frac{B-\lambda\alpha C}{H}
      +D_1\frac{\partial}{\partial\lambda}
              \frac{(1-\lambda^2)(C-\lambda B)}H .
 }                                                             \tag{1}
$$
Then the scalar for the chosen ordered diagram is
$$
 \boxed{\displaystyle
 \frac{(-1)^{J_A}(3+J)!\,\sigma}{16\pi^3\xi^{4+J}}
     \int_{\rm pr}\int_0^y\frac{\mathcal K}{G^3}
         \prod_i (H_i/G)^{j_i}\,\mathrm d d .
 }                                                             \tag{2}
$$
Use the [five current numerators](path_jets.md#3-the-twelve-paths)
with $d+e=y$, distinct from $H$ above. The sign uses the
number $J_A$ of derivatives on line A even when this is the
two-slot line. The split integral replaces $d^i e^j$ by
$y^{i+j+1}i!j!/(i+j+1)!$.

Indeed take the unnormalized Gaussian on $u_1,u_2,t>0$ with
density
$$
            \exp(-u^tMu-t^2-2\lambda t L^t u),
$$
where $t$ in this proof of (1) denotes the short gap alone.
Let $J_L,J_t$ be its integrals of $L^tu,t$, respectively.
The numerator in the [original scalar (2)](../fourth/path.md#exact-evaluation-series),
after restoring the long gaps as in the path recurrence, is
$$
    D L^tu -2 D_1(1-\lambda^2)t^2 L^tu-2\lambda D_1 t .
$$
Its integral is therefore $D J_L+D_1\partial_\lambda
((1-\lambda^2)J_t)$. Integration by parts in the long gaps
in direction $M^{-1}L$ and then in the short gap gives
$$
         J_L+\lambda\alpha J_t=B,\qquad
                  \lambda J_L+J_t=C.
$$
For example at $u_i=0$ the remaining two-variable integral
is the angle $\arccos(\lambda r_j)$ divided by
$2\sqrt{M_{jj}(1-\lambda^2 r_j^2)}$. The derivative of the
Gaussian gives the other two in the denominator. At $t=0$
the angle is $\arctan(\sqrt{GQ}/h)$. Solving gives (1).
At $c=0$ the kernel is $D_0 B$, recovering (10) of the
perpendicular calculation, including the factor $1/(128\pi^2)$.

For any closed subinterval of $(-1,1)$ each summand of $B$
or its derivative is bounded by a constant times
$|(M^{-1} f)_i|/\sqrt{Y M_{jj}}$. All $H^{-1}$ factors are
uniformly bounded. The coefficient of $C$ is
$$
        -\lambda\alpha D/H-2\lambda(1-\alpha)D_1/H^2 .
$$
This is bounded by a constant times $\alpha D_0+D_1$.
Consequently all the [separate convergence estimates](path_taylor.md#1-the-path-recurrence)
apply before choosing a numerator expansion, since the
currents are in $[0,1]$. The Gaussian differentiations are
at positive fixed resistances and use $|\lambda|<1$.

## 2. The adjacent contribution to $B$

We specify the integration conventions used from this point.
Use [partial fractions and variation of ordered words](path_jets.md#1-two-projective-families).
Length counts ordinary iterated differentials, allowing
meromorphic differentials on the final curve. Products add
lengths. Count an angle including $\pi$ as length one.
At an intermediate rational step from a lower to an upper
endpoint one uses the poles and both endpoints, with the
reciprocal coordinate at infinity. For the next step use the
zeros and poles of the leading factors, pairwise differences
and existing coefficients. A rational integration costs at
most one letter by partial fractions and integration by parts.
Variation of a simple-pole word with moving arguments reduces
the length by one and gives logarithmic differentials of
differences. Hence its length is preserved when expressed in
the new variable. A primitive angle has this same property by
writing it as a logarithm, or by using its differential and
one initial angle.

For definiteness one may use any generic interior base point
over the algebraic closure of $\mathbb Q(c)$ in each variable.
Values needed there are lower integral words on rational
lines with endpoints and letters over that field. One can use
affine or fractional linear normalizations of the intervals
to choose rational base points generically. Keep these values
as initial constants. Continue through apparent singularities
by a common small detour, as justified below, and take endpoint
limits of the combined expression. This prescription avoids
any requirement that a tangential value at a degeneration
be of a specified level. At the last curve, zeros and poles
of the named functions include points over infinity. Take
the branch reached from positive real roots, continuing the
other roots from a generic base point. A point where the
real integral is regular can be crossed after combining all
terms or by continuing all terms along the same local detour.
A common endpoint cutoff is understood inside each integration,
with the constant term taken in powers and logarithms. Rational
expansions and integration of the letters recursively give
these expansions. At a branch endpoint use a local parameter
on the curve. In a convergent sum this gives its ordinary limit.

By the table the two possible adjacent ratios are
$-a/\sqrt{YZ}$ and $-b_1/\sqrt{Y R_1}$. The exchange
$(x,s)\leftrightarrow(v,z)$ fixes $Q,G,Y$ and takes the
second pair to the first. Set $W=1$ and use the
[triangle of the two actual roots](path_taylor.md#adjacent-edges-with-both-triangle-denominators).
In this paragraph $A=\sqrt Y,\ B_*=\sqrt Z$,
$$
 p=t/A,\quad q=v/B_*,\quad r=a/(AB_*),\qquad
       0<r<1,\quad q>0,\quad 0<p<r/q .
$$
Then $G=Y Z(1-r^2)$ and $Q=Z(1+q^2)$, so that
$$
 r_j=-r,\qquad
     H=\frac{1-c^2 r^2+\sigma^2 q^2}{1+q^2}.                    \tag{3}
$$
The new factors are independent of $A,B_*,p$. Integrate
these variables in the given order on exactly the triangle
and interval of that proof. This adds length at most three
and leaves just its old $q$ letters and the two poles
$\pm\mathrm i\sqrt{1-c^2r^2}/\sigma$ in (3).
The new angle and square root depend only on $r$.

To see the last curve explicitly put
$$
 r=2a_0/(1+a_0^2),\qquad q=2b_0/(1-b_0^2),
                  \qquad 0<a_0,b_0<1.
$$
Use the [old $b_0$ letters (6)](path_jets.md#2-adjacent-edges)
with $w=a_0$ there and adjoin
$$
 \frac{\pm\mathrm i\pm\sqrt{k^2-1}}k,
 \qquad k=\sqrt{1-c^2r^2}/\sigma,\qquad
 \sqrt{k^2-1}=\frac{|c|(1-a_0^2)}{\sigma(1+a_0^2)} .
$$
Here and below independent signs take both values. Thus all
letters, $H$ and the differential of $\arccos(-\lambda r)$
are rational on
$$
                 y_0^2=(1+a_0^2)^2-4c^2a_0^2 ,
$$
where the statement about $H$ includes the rational variable
$b_0$. The $b_0$ integral is ordinary, and the last integral
uses this curve with the old poles (7), zeros and poles of
$y_0$ and the new differences. All new poles in $b_0$ are
off the open real interval. Coalescence with other nonreal
letters is harmless by local analyticity before the final
partial fractions. The four branch points are distinct at
$0<|c|<1$. The total length is at most six.

## 3. The opposite contribution to $B$

Here $M_{jj}=T$ and $f_j=\pm(a-b_1)=\pm(xs-vz)$.
Use [the opposite-edge chart](path_jets.md#opposite-edges)
at $Q=1$, retaining its variables $P,B_*,E,R$ where $B_*$
is called $B$ there. Call its signed variable $\gamma$ so as
to keep $\sigma$ for the physical sine. In its four charts
$0<|\gamma|<g<1$. The additional coordinate to use is
$$
       r=P|\gamma|B_*,\quad 0<r<Pg,\qquad
       K=\sqrt{1-c^2r^2}/\sigma .
$$
Indeed $(xs-vz)^2/(YT)=P^2\gamma^2 B_*^2$, with
$xs-vz$ of sign opposite to $\gamma$. The [old identity (3)](path_jets.md#opposite-edges)
gives
$$
       r_j=\pm r,\qquad
       G/Y=\frac{1-r^2}{1+E^2P^2},\qquad
       H=\frac{\sigma^2(K^2+E^2P^2)}{1+E^2P^2}.                \tag{4}
$$

Integrate in $B_*$ first, at $r/(Pg)<B_*<1$.
The change of variables uses
$|d\gamma|=dr/(P B_*)$ at fixed $P,B_*$. Only Laurent
monomials in $B_*$ occur since the old denominator
$1-P^2\gamma^2 B_*^2$ is constant in this integration.
This step gives at most a logarithm of $r/(Pg)$.
The $E$ parity of the old proof is unchanged, giving a
rational integration in $E^2$ from zero to infinity with
poles
$$
           0,\ -1,\ -1/P^2,\ -K^2/P^2,\qquad
                  -g^2\ \text{or}\ -1/g^2.
$$
Its logarithms involve only $P,K,g$.

Reorder the remaining three integrations as
$0<r<1,\ r<P<1,\ r/P<g<1$, taking $g$ first.
Its letters and endpoints are contained in
$$
       0,\ \pm1,\ \pm P,\ \pm1/P,\ \pm K/P,\ \pm P/K,\ r/P .
$$
A collision on the open $g$ interval here comes from a pair
of negative $E^2$ poles. The combined integral extends
analytically there by the subtraction of its endpoint
Laurent tails at zero and infinity. Thus one can take
a detour for the combined expression or use constant terms
on both sides of the apparent singularity.
In $P$ the differences, coefficients and endpoints give
only
$$
     0,\ \pm1,\ \pm\mathrm i,\ \pm r,\ \pm K,\quad
     \{P:P^2\in\{\pm K,\pm K^2,\pm r,\pm rK\}\}.
$$
Use the same prescription for any apparent collisions.
The $P$ interval has regular interior before splitting
the $E^2$ partial fractions, since $Pg\le P<1$ and
$r/P<1$. The regularized integrations vary analytically
on compact subintervals there by the same subtractions.

All these $P$ positions lie in the field generated by
$\sqrt r,\sqrt K$ over the constant field, once $K$ is
also retained. With
$$
                 r=a_0^2,\qquad y_0^4=1-c^2a_0^4
$$
the field is rational in $a_0,y_0$ subject to this equation.
In particular $\sqrt K=y_0/\sqrt\sigma$. Integrate from
$a_0=0$ to $1$ on the positive branch. The differential
of $\arccos(\pm\lambda r)$ also lies in this field.
This proves the length-six upper bound on the stated
quartic, using the zeros and poles of the coefficients,
differences, $y_0$ and the displayed positions.

## 4. The contribution of $C$

The remaining angle uses the
[one-angle coordinates](../../../../notes/reviews/2026-12-13-odd-path.md#simultaneous-rational-coordinates-for-all-three-angles)
at $Q=1$. Recall their five positive variables
$u,w,P,R,\tau_*$, where $\tau_*$ is the quantity called
$\tau$ in that proof. Locally write
$$
       A=1-uw>0,\qquad D_*=1+(P+u)^2,\qquad
       s_*=\sigma^2,\qquad J_*=P+R+u+w .
$$
We have $0<u,w$, $uw<1$, $P,R>0$ and
$\tau_*>\max(P/u,R/w,PR/A)$. The substitutions there give
$$
 \sqrt G=\frac{(u+w)\tau_*}{J_*^2},\qquad
 Y=\frac{(u+w)^2\tau_*(D_*+\tau_*)}{J_*^4},\qquad
 H=\frac{s_* D_*+\tau_*}{D_*+\tau_*}.
$$
The angle of $C$ is one of $\arctan(1/u)$,
$\arctan(1/w)$ or $\arctan u+\arctan w$.
Thus the new pole in the first integration is
$\tau_*=-s_*D_*$. Keep both values $l=1,s_*$ for the
poles $-l D_*$. The other finite pole is zero.

Use these four separate sectors for the first two integrations.

| $P$ | $R$ | lower $\tau_*$ | extra $R$ poles |
|---|---|---|---|
| $(0,A/w)$ | $(0,wP/u)$ | $P/u$ | none |
| $(0,A/w)$ | $(wP/u,\infty)$ | $R/w$ | $-l w D_*$ |
| $(A/w,\infty)$ | $(0,A/u)$ | $P/u$ | none |
| $(A/w,\infty)$ | $(A/u,\infty)$ | $PR/A$ | $-l A D_*/P$ |

Besides the last column, use $0,-P-u-w$ and the indicated
endpoints. Taking all differences separately within each row
gives the old [list (2)](../../../../notes/reviews/2026-12-13-odd-path.md#integrating-the-three-inner-variables)
$$
      0,\ -u,\ -u-1/u,\ -u\pm\mathrm i,\ -u-w,\ 1/w-u
$$
and the roots in $P$ of the following quadratics, with
$\ell=P+u$ and $k=2\sigma|c|$.

| polynomial | rows | discriminant in $P$ |
|---|---|---|
| $s_*u(1+\ell^2)+P$ | all | $1+k^2u^2$ |
| $\ell+w-s_*w(1+\ell^2)$ | second | $1+k^2w^2$ |
| $s_* A(1+\ell^2)-P(\ell+w)$ | fourth | $(u+w)^2+k^2 A^2$ |

For example the first quadratic at the upper endpoints
$R=wP/u$ or $A/u$ results from pairing that endpoint with
the extra pole. The other two quadratics result from pairing
the extra pole with $-P-u-w$. Comparing the two new and old
extra poles to one another introduces only $D_*$ and
existing factors. The first quadratic is strictly positive.
On $P<A/w$ one has $\ell<1/w$, so
$\ell+w-w(1+\ell^2)=\ell(1-w\ell)>0$.
On $P>A/w$ the expression
$A(1+\ell^2)-P(\ell+w)=(A-wP)(uP+1+u^2)$
is negative. Replacing $1$ by $s_*<1$ in front of the
$D_*$ terms preserves both signs. Thus none of these
extra roots is in its open integration interval.
The old switch is handled by combining the partial fractions
of the negative $R$ poles as in the one-angle proof.

The last two discriminants never occur together. This gives
the following rationalizations after the $P$ step.

* For the first three rows put
  $u=2a_0/(k(1-a_0^2)),\ w=2b_0/(k(1-b_0^2))$.
  The positive square roots become $(1+a_0^2)/(1-a_0^2)$
  and $(1+b_0^2)/(1-b_0^2)$. Take $a_0$ from zero to one
  and $b_0$ from zero to the positive solution below one of
  $2u b_0=k(1-b_0^2)$.
* In the fourth row retain $u=2a_0/(k(1-a_0^2))$ and put
  $t=(u+w)/(1-uw)=k(1-b_0^2)/(2b_0)$. Then
  $w=(t-u)/(1+tu)$ and the third root is
  $A k(1+b_0^2)/(2b_0)$. The $w$ interval runs in decreasing
  $b_0$ from the same positive solution to zero. Use the
  absolute Jacobian.

In the last two variables the coefficients, $P$ positions,
and differentials of all three original angles are now
rational. To specify the finite cover more precisely, form
the following list of rational functions of $a_0,b_0$.
Use only the row being integrated.

1. Take $a_0,b_0,1\pm a_0,1\pm b_0,u,w,u+w,A,1+u^2,1+w^2$
   and the two Jacobian factors $\partial u/\partial a_0$,
   $\partial w/\partial b_0$.
2. Include the old and new $P$ letters of that row, their
   pairwise differences and the leading coefficients in $P$
   of the displayed quadratics. Include also the leading
   coefficients in $P$ of the polynomials obtained by
   clearing the listed $R$ positions and their pairwise
   differences, using the displayed denominators.
3. Adjoin the roots in $b_0$ of the nonzero numerators
   and denominators on this list to the field of rational
   functions in $a_0$. Include the two endpoints of the
   $b_0$ integral. Take any common splitting field and the
   corresponding curve, using the specified real branch
   of the endpoint. Its last differential poles are among
   poles and zeros of these roots, their differences, the
   leading coefficients, the $a_0$ factors and points above
   infinity, with branch points also allowed.

This recipe includes the possible constants in the variations
of words. Indeed before the first integration the only
denominators, after substituting the rational resistances,
are powers of $u+w,J_*,\tau_*,D_*+\tau_*,s_*D_*+\tau_*$.
The endpoints and differences add the leading factors just
listed. Alternatively the list may be enlarged by retaining
all the intermediate polynomial factors from the indicated
differences, without canceling common factors. These data are
independent of the powers on the original denominators.
A degenerate specialization is handled by taking distinct
letters at the given $c$ and omitting identically zero
functions.

For clarity about parameter variation, after the $P$ step
the integral is a sum of rational functions times iterated
words with $P$ letters rational in $a_0,b_0$ and one
angle. At fixed $a_0$ the words therefore become ordinary
words in $b_0$, by logarithmic differentiation and the
initial values at an interior $b_0$. Such initial values
may be carried as shorter or equal length words evaluated
at that base point. One can take a constant rational base
point locally. Its letter differences must then be included
as well, obtained from items 1 and 2 by setting $b_0$ to
this constant. Equivalently take the midpoint of the
$b_0$ interval as base point, adjoining its specialized
differences on the same cover. The remaining variation in
$a_0$ now uses only meromorphic differentials on that
curve, including the variations of these initial words.
No implicit integration with a moving nonrational curve
is needed.

Colliding poles of partial fractions over the interior of
the $u,w$ domain are removable in the combined formula.
For a direct justification keep the four sectors separate.
Map each of the positive ranges successively to a fixed
interval or half-line. Scale $P$ by $A/w$ on the lower
interval and subtract $A/w$ on the upper one. Use the same
operations on $R$ with the stated switch, and translate
$\tau_*$ by its lower endpoint. All denominators above
become polynomials with nonnegative coefficients in these
new coordinates. Nonzero coefficients stay positive for
real interior parameters, with constant monomial supports.
The numerators are bounded by nonnegative sums with the
same property. Indeed keep the original positive resistances
unexpanded. The factors representing $t,s,z$ are multiples
of $u\tau_*-P,w\tau_*-R,A\tau_*-PR$. At the lower endpoint
their differences from zero can be factored on each sector
using $P$, its distance from $A/w$, $R$, and its distance
from the indicated switch. For example in the second
row $A\tau_*-PR=R(A/w-P)$ there, and in the fourth row
$u\tau_*-P=P(uR/A-1)$ there. On bounded lower intervals
include the distance to the upper endpoint as a separate
nonnegative factor. All other positive factors are sums of
products by the tree formula for $G$, the explicit formulas
for the currents and $D_0,D_1$, and
$\alpha=(v b_1+x a)/(QY)$. Apply this to the two absolute
majorants $\alpha D$ and $(1-\alpha)D_1$ in the coefficient
of $C$, with $1-\alpha=G/(QY)$.
Thus on small complex neighborhoods the full density is
bounded by a constant times its absolute majorant at a
fixed nearby generic real point. By the convergence proved
above one can take a point with finite inner integral.
This proves local analyticity before partial fractions,
so all detours may be taken in common. The final endpoint
limits exist by absolute convergence.

The five integrations and one initial angle give total
length at most six. This finishes the evaluation of (2)
at every transverse angle and derivative order.

[Algebraic replay](path_angle.py) · [Recorded checks](path_angle.json)
