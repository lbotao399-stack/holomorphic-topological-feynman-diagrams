# Two diagonal translations on marked cores 1 and 2

The [62 marked terms](seven5.md) on these two cores admit
**three-dimensional formulas**. Five integrations are used at
one adjacent pair. The next one uses fixed terminal data. For
the final two, translate two diagonal entries of the inverse
terminal response. One integration produces meromorphic
differentials on double covers of genus at most three. The
next uses a finite system with complete periods of the same
curves as coefficients. We describe these coefficients and
their motion explicitly. The three remaining variables have
not been integrated.

## Coordinates and marks

Use the [terminal order and exterior convention](seven5.md#four-terminal-network),
including the same ordered signs, powers and $\pi$ from the mark.
By a change of variables with a graph automorphism one can move
every distinguished edge on core 1 to edge 3. On core 2 one may
use edges 3 and 4. Apply this to the entire numerator. The
[permutations](diagonal5.json) give the counts below, with no
symmetry multiplier.

| Core | Edge 3 | Edge 4 | Scalar sums |
|---:|---:|---:|---:|
| 1 | 17 | 0 | 3 |
| 2 | 29 | 16 | 2 |

Write the inverse grounded terminal response in the order of the
first three terminals as
$$
 H=\begin{pmatrix}u&w&g\\w&\ell&f\\g&f&h\end{pmatrix},
 \qquad D=\det H=1/\tau .
$$
In lexicographic pair order let the six conductances be
$a,b,e,G,c,d$. A bar denotes multiplication by $D$. Then
$$
 \begin{aligned}
 \bar a&=hw-fg,& \bar b&=g\ell-fw,&
 \bar G&=fu-gw,\\
 \bar e&=(h-g)\ell-f^2+fg+fw-hw,&
 \bar c&=(h-f)u+fg-g^2+gw-hw,\\
 \bar d&=(u-g)(\ell-f)-(w-g)(w-f).
 \end{aligned}
$$
These are the off-diagonals with sign reversed and row sums of
the adjugate. Direct multiplication gives
$$
 \bar b\bar c-\bar e\bar G=(g-f)D,\qquad
 \bar a\bar d-\bar e\bar G=(w-f)D.
 \tag{1}
$$

Keep all six entries until taking the Jacobian. Passing from the
six conductances to $H$ contributes $D^{-4}$ to the measure in
$H$, by the linear grounded Laplacian map followed by inversion
on symmetric matrices of size three. For the original exterior
lengths compose with the [two inverse charts](seven5.md#core-1).
Equivalently take the absolute determinant of all seven lengths
in the seven variables below, including the indicated split.
Set $h=1$ by homogeneity, dropping that differential with unit
radial factor. The three variables we retain at the end are
$w,g,f$. Use all regular intervals consistent with positive
terminal conductances, the inequalities of the respective
inverse chart and positive definite $H$. Exceptional algebraic
subsets are excluded only off the full-dimensional regular
pieces. In the following calculations ignore rational squares
when recording a square class.

## The split on core 1

Set
$$
 \rho=\frac{eG}{bc},\qquad M=\frac{ad}{bc},\qquad
 k=c/a,\qquad Q=ab/G,\qquad z=Q\zeta .
$$
These are $P/Q,m,k,Q$ and the split $z$ of the earlier chart.
Use $1<\zeta<\rho$, $M>1$. The two other parameters of that
chart divided by $Q$ are
$$
   F=\frac{G(a+b)}{b(a+c)},\qquad
   S=\frac{G(c+d)}{c(b+d)} .
$$
The shape $(g-f)/(w-f)$ is fixed. By (1), $M$ is fixed at
fixed $\rho$. Trade $\ell$ for $\rho$, integrating first in $u$
and then in $\rho$. Indeed the equation
$\bar e\bar G=\rho\bar b\bar c$ is bilinear in $u,\ell$.
It gives $\ell$ as a fractional linear function of $u$ with
affine denominator $N$ at fixed $\rho$. Include
$|\partial_\ell\rho|^{-1}$ if using the Jacobian via $H$.
The [test point](diagonal5.json) verifies generic invertibility.

The inner denominator is normalized by dividing the full cycle
determinant by $V\tau$ as in the five-length rule. Thus the
square class for the exterior factors is $V\tau T_3$.
The formulas for $V,T_3$ give, up to rational squares,
$$
     (M-1)D\,\zeta(\zeta-1)(\rho-\zeta).
$$
Indeed the two star factors in the denominator of $V T_3$
are squared, and its dependence on $z$ outside them is
$Q z^3/((P-z)(z-Q))$. The only possible finite poles besides
the three roots are $-F,-S$. Use the [complete elliptic rule](elliptic0.md#transport-on-the-moving-cubic)
with $q=(\zeta-1)/(\rho-1)$ and parameter $1-\rho$.
Exact primitives have zero endpoint constants in this coordinate.
Thus after extracting $D$ as a common square class, at fixed
$\rho$ the exterior functions are

* the two complete elliptic integrals, independent of $u$, of
  class one,
* a normalized simple pole integral for each $p=-F,-S$ in the
  original coordinate $\zeta$, of class
  $U_F=F(F+1)(F+\rho)$ or $U_S=S(S+1)(S+\rho)$ respectively.

Here class $U$ means that the multiplier of the function is
rational in $u$ divided by $\sqrt U$, with algebraic factors in
the other parameters allowed. The pole integrals have total
differentials in $u,\rho$ equal to $\sqrt U$ times rational
one-forms times the two complete integrals, by the same rule.
In this description and below any factor independent of $u$
can be extracted for the $u$ integration.

## The split on core 2

Keep $\ell$ and integrate first in $u$ and then in $\ell$.
In the [second chart](seven5.md#core-2) use
$$
   0<z<G,\qquad L_1=cd+(c+d)z,\quad L_2=ab+(a+b)(G-z).
$$
Let $j=d,c$ for mark 3 or 4 respectively. The exterior
square class is $D(j/e)L_2$. There is only one possible
nonbranch finite pole, $p=-cd/(c+d)$, since the length of the
distinguished edge here equals $j/L_1$ and $V=1/(e L_1 L_2)$.
The [conic rule](three_stars.md#a-conic-transport-rule)
therefore gives two algebraic terms and one normalized simple
pole integral. After extracting $D$ their classes are
$$
 U_s=(j/e)L_2(s),\qquad s=0,G,p .
$$
For example use the normalizing numerator $\sqrt{L_2(p)}$
against $dz/((z-p)\sqrt{L_2(z)})$. Its total differential in
$u,\ell$ uses the two endpoints with multipliers rational times
$\sqrt{U_p}/\sqrt{U_s}$ for $s=0,G$.

## The translated inner lengths

Use $x,y$ for the two lengths at vertex 5 and $t_1,t_2,t_3$
for the other incident lengths as before. Put
$$
 X=x+u-w,\quad Y=y+\ell-w,\quad A=X+Y,\qquad
 B=wA+XY,\quad W=fX+gY,\quad R=hA-(g-f)^2 .
$$
By the [grounded formula](../../../../notes/reviews/2026-12-13-cartan-adjacent.md#a-four-terminal-calculation)
the three arm numerators are $(B-W,R-W,W)$, their complementary
pair sums are $(R,B,B+R-2W)$ and the normalized determinant is
$$
   \frac{BR-W^2}{A}+Rt_1+Bt_2+(B+R-2W)t_3
                +A\sum_{i<j}t_it_j .
$$
In particular, **$u,\ell$ enter only through $X,Y$**.
Expand $x,y$ powers in these translated variables. The
five-dimensional inner integrals of the translated monomials
have class one. Their total differentials in $u,\ell$ are
the negatives of the integrals on the $x=0$ and $y=0$ faces,
respectively, since these are the two lower limits.

Here and subsequently, the original monomials are integrable by
[dilation and interpolation](direct.md#two-separate-ratio-integrations).
After normalization the determinant has positive coefficients
on the subsets of the five edges that may be omitted from a
tree of the enlarged terminal network. If a subset occurs then
all its subsets occur. Indeed the five edges form a tree, so
any additional required edges among them extend the required
forest and can still be completed using the terminal network
and the other retained edges. More explicitly, for a subset
of omitted edges to occur every component of the remaining
five-edge forest must contain a terminal. This criterion is
preserved on restoring edges, since the four terminals have
all six positive conductances. Hence replacing any length in
$[0,1]$ by any other there changes the determinant by bounded
factors uniformly in the other lengths. This proves convergence
for the lower powers created by translation and for the face
integrals, also locally uniformly as long as all six
conductances stay positive. It justifies moving the lower
limits, including when $X$ or $Y$ is negative.

For the first face set $r=u$, $i=g$, $j=f$, and for the
second $r=\ell$, $i=f$, $j=g$. Write
$$
    A_*=u+\ell-2w,\qquad
    B_1^*=(r-w)(r-w-i+j)/(r-i),\quad
    B_2^*=r-w-i+j,\qquad B_3^*=r-w.
$$
The following table gives all required inner classes $P$.
The normalized moving angles $K_i$ are those of the
[adjacent rule](adjacent.md#isolating-just-three-moving-moments),
now integrating the remaining one of $x,y$.

| Function | Class $P$ |
|---|---|
| Five-dimensional integral | $1$ |
| Three normalized moving angles on a face | $B_1^*, B_2^*, B_3^*$ respectively |
| Angle at the common corner | $A_*$ |
| Three logarithms from pair-sum poles | $1,r,r+h-2i$ |
| Algebraic corner term | $D$ |

To verify this, the three squared normalizations obtained by
evaluating $A$ at each arm zero are exactly
$B_1^*, (j-i)B_2^*/(h-i),(i-j)B_3^*/i$. The
[residue cancellation](periods.md#which-logarithms-survive)
removes logarithms at $A=0$ and the arm zeros.
The only remaining logarithms have squared normalizations
of the classes of the three pair-sum slopes $h,r,r+h-2i$
by the resistance identity. At $x=y=0$, $A=A_*$ and
$(BR-W^2)/A=D$. The boundary at infinity of the angle primitive
has no constant by its half-integral powers.

Thus each term is rational times its indicated function divided
by $\sqrt P$. The [normalized angle derivative](adjacent.md#differentiating-while-fixing-the-two-roots)
works for either parameter. It gives only the endpoint angle
and pair-sum logarithms, multiplying the respective lower
functions by the ratio of the original to the lower radical.
The same rule takes the angle or logarithm to the algebraic
corner term by ordinary differentiation. All these equations
are triangular, with longest downward chain of length three
from the first row.

## No more than eight branch points per state

Take products of the inner and exterior functions, called states
here. Keep factors independent of $u$ outside the integral.
For either parameter derivative they descend by the same ratio
rule, with the class of each state
$$
                          Z=D U P .
 \tag{2}
$$
For core 1 extract the complete elliptic integrals before doing
this, retaining their appearance as coefficients on differentiating
a pole integral. They are independent of $u$. For core 2 the
algebraic terms carry the constant function. Thus the longest
descending chain for a product has length at most four.

On core 2 the barred conductances $\bar a,\bar b,\bar e$ are
independent of $u$, the others and $D$ are affine. In $L_2$
discard $D^{-2}$. Then the numerator at $0,G$ is affine or
constant, and at the pole it is quadratic divided by affine.
The factor $j/e$ is affine. Consequently $D U$ has square class
of degree at most five, and $P$ has degree at most three. Here
degree refers to a polynomial representative, using the product
of numerator and denominator and dropping squares. An odd
degree contributes one more branch point at infinity.

For core 1 solve the fractional linear equation for $\ell$.
Then $\bar b$ is a scalar times $\bar G/N$ and $\bar e$ a
scalar times $\bar c/N$, since $\bar e,\bar b$ are affine in
$\ell$. By (1), $D$ thus has class $\bar G\bar c N$.
Both $F,S$ are ratios of affine polynomials in $u$ since
$$
 F=\frac{\bar G(\bar a+\bar b)}{\bar b(\bar a+\bar c)},\qquad
 S=\frac{\bar G(\bar a+M\bar b)}{\bar b(\bar a+M\bar c)} .
$$
In the numerators of $F+1,F+\rho,S+1,S+\rho$ the following
factors occur in that order.
$$
 \bar c,\quad \bar G,\quad u-w,\quad N(\ell-w+g-f).
 \tag{3}
$$
Indeed the first two shifted ratios are
$gD/(\bar b(\bar a+\bar c))$ and
$(h-f)\bar G D/(\bar b\bar c(\bar a+\bar c))$.
The others are
$(u-w)D/(\bar c(\bar b+\bar d))$ and
$(\ell-w+g-f)\bar G D/(\bar b\bar c(\bar b+\bar d))$.

Before the inner factor $P$ the classes $D,D U_F$ therefore
have degree at most three, since the first two factors in (3)
cancel in $D U_F$. For $D U_S$ the polynomial representative
is a product of at most seven affine factors including $N$
and the last two factors in (3). The polynomial representatives
for $A_*,D$ have degree at most three with a factor $N$.
The representative for $B_1^*$ has degree three on the first
face, sharing the factor $u-w$, and degree four on the second
face, sharing both $N$ and $N(\ell-w+g-f)$. Every other
nonconstant class in the table is affine or a product of $N$
with an affine factor. This proves the bound eight in (2).
Use the products before removing squares so accidental collisions
can only decrease the bound.

The [receipt](diagonal5.json) tests the branch counts at positive
networks. The thirteen entries in each row correspond to
$1,A_*,D$, then $B_1^*,B_2^*,B_3^*,r,r+h-2i$ on each face.
Eight occurs on the first core in this list of allowed classes.
This does not establish a nonzero period of that genus in a
physical sum.

## Complete periods for a single letter

Call the parameter integrated after $u$ by the name $v$, so it is
$\rho$ or $\ell$ respectively. We give the transport in $v$ of
the $u$ integrals. In each state (2) the curve is a double cover
of the sphere with at most eight simple branch points. Its genus
is at most three by the Euler characteristic. Move one branch
point to infinity by a fractional linear change of coordinate
and absorb square factors and a leading scalar. In this section
let $t$ be the resulting coordinate and write the curve as
$$
          Y^2=P(t)=\prod_{j=1}^n(t-r_j),\qquad n\le7
          \quad\text{odd}.
$$
Both the change and the roots can be taken algebraic in $v$.
The complete-period construction and parameter variation below
work unchanged for any odd $n$. The bound seven specializes
them to the present two networks.
For square classes with no branching use ordinary rational
integration.

By [pole descent](paired8.md#the-fixed-curve-and-moving-poles)
any rational differential in $t$ divided by $Y$ reduces to
exact derivatives of $Y$ times rational functions, normalized
simple poles $Y(p)\,dt/((t-p)Y(t))$, and the forms
$$
                 \omega_k=t^k\,dt/Y,\qquad 0\le k\le n-2.
$$
For a derivative in $v$ of a normalized simple pole the reduction
has no simple poles. The two residues are constant and the branch
points have only even Laurent powers in a square-root coordinate
in the differential. This argument includes infinity, using its
square-root coordinate. Equivalently expand directly at a moving
pole, where differentiation of its principal part contributes
only a double pole and a regular series. Thus its derivative
needs just exact forms and the $\omega_k$.

For $n>1$ define a square matrix $\mathcal B$ by integrating the
column of $\omega_k$ over $n-1$ closed cycles. These complete
periods are the additional coefficients allowed in the
$v$ integration. Take the closed double lifts of the successive
segments of a simple path through the $n$ finite roots, running
out on one sheet and back on the other. Use no other branch
point on the open segments. Their oriented intersection matrix
is skew tridiagonal with neighbouring entries of absolute value
one. Indeed the only intersections are at the common ends,
transverse in the local square-root coordinate for a smooth
path. Its determinant is one by expansion in the first row
and column. As the first homology has dimension $n-1$ these
cycles span over the rationals.

The matrix is invertible. A linear combination with zero periods
would have a single-valued primitive off infinity, since the
forms are regular elsewhere and have zero residues at infinity.
The primitive extends meromorphically by integrating its Laurent
series. Choose its odd part under the sheet involution. Dividing
by $Y$ gives a rational function of $t$ without finite poles,
including at branch points by oddness. A nonzero polynomial
times $Y$ has derivative with numerator of degree at least
$n-1$ over $Y$, impossible for this combination.

Here the determinant of $\mathcal B$ is even **constant** along
each continuous choice of cycles. To see this, put
$P_j=P/(t-r_j)$ and
$$
 R_j(t)=\frac{P_j'(t)-(P_j(t)-P_j(r_j))/(t-r_j)}{2P_j(r_j)} .
$$
Then modulo exact differentials
$$
 \partial_{r_j}\omega_k\equiv
 \left(\frac{t^k-r_j^k}{2(t-r_j)}+r_j^k R_j(t)\right)\frac{dt}{Y}.
 \tag{4}
$$
Subtract the derivative of
$-r_j^kY/((t-r_j)P_j(r_j))$ to get this identity.
The two polynomial operators have traces zero and
$R_j(r_j)=0$ respectively, the latter by the rank-one
evaluation formula for the trace. To differentiate periods
use locally deformed closed cycles staying off the roots.
The derivative of their paths adds only an exact differential.
Thus $\mathcal B'=\mathcal M\mathcal B$ with
$\mathcal M$ the sum of the matrices (4) weighted by $dr_j/dv$.
Its trace vanishes, proving constancy of the determinant.
In particular $\mathcal B^{-1}$ uses only polynomial products
of complete periods and a fixed nonzero constant.

## Reduction of the parameter dependence

For a state function $F$ of class $Z$ integrate a rational
multiplier of $F\,du/\sqrt Z$. Reduce the differential as above,
integrating the exact terms by parts. All new integrals are
strictly lower in the list of states. Indeed a primitive has
the class $\sqrt Z$ and $dF$ carries the original radical
divided by the next one. Their product therefore needs only
the next class. All operations may be pulled back to $u$ to
change charts between states.

For the column $I$ of integrals of $\omega_k F$ over a moving
interval, (4) gives
$$
 I'=\mathcal M I+J,\qquad
 I(v)=\mathcal B(v)
 \left(\mathcal B(v_0)^{-1}I(v_0)
       +\int_{v_0}^{v}\mathcal B(s)^{-1}J(s)\,ds\right).
 \tag{5}
$$
Here $J$ uses endpoint terms and strictly lower integrals only.
For an explicit prescription, in the $t$ coordinate add the
endpoint velocities times $\omega_k F/dt$ and the boundary
values of the exact primitive in (4) times $F$. Integrate
$\omega_k\partial_v F$ and subtract the integral of that
primitive times $d_t F$. When $t$ depends on $v$ the derivative
of $F$ here is the total derivative at fixed $t$, so the same
class cancellation applies. Reduce these lower integrals
recursively. The derivative of a normalized pole integral has
the same rule with the basis part a linear combination of $I$
instead of its own value. Thus solve it after (5) by one more
integration. In genus zero there is no column in (5). An
ordinary rational simple pole obeys the same rule by
$\partial_p(dt/(t-p))=-d_t(1/(t-p))$.

This construction uses at most **eleven successive differentials**
in $v$. Indeed at depth zero the column costs one and the simple
poles at most two. Each higher state costs at most two more.
Endpoint values of functions of depth $j$ cost at most $j$
by their total differentials. Use $j\le4$ and finally include
$dv$ with the remaining factors. Each differential has algebraic
coefficient times polynomial products of the specified complete
periods, allowing also the two [Legendre integrals](elliptic0.md#transport-on-the-moving-cubic)
at $1-\rho$ for core 1. Initial values are at ordinary parameter
settings, using the [five-length integration](periods.md) and the
split formulas above. At an ordinary $v_0$ one can compute the
$u$ primitives by integrating the downward equations first and
then the meromorphic kernel, starting at interior $u$ points on
each regular interval. This uses only meromorphic differentials
on finite covers at the initial settings.

For precision, use regular intervals in the order $u,v$ obtained
from the rational inequalities, with further divisions at changes
of pole or branch configuration. These are finite after merging
identically coincident divisors, by polynomial elimination. Work
locally with continuous cycles and positive physical square roots.
At apparent intersections use the common physical coordinate for
all endpoint constants. Equivalently first truncate the $u$
interval, retaining the endpoint velocities in (5). Its local
expansions have Laurent powers on finite covers times polynomials
in logs by the downward equations. Coefficients needed for a
constant are finite in number. Derivatives of such coefficients
are obtained from the same downward equations including the
cutoff velocity. They involve lower functions only. The combined
limit is justified by absolute integrability before the changes
of variables. For $v$ work first on compact subintervals. At an
exceptional value take the one-sided limit of the **combined**
primitive. This needs no separate integrability of a product of
periods at a singular curve. Fubini gives convergence almost
everywhere in $w,g,f$.

## A positive test through the three remaining variables

On core 2 take mark 4. Use the inner test
$$
 -\partial_{t_1}\partial_{t_2}\partial_{t_3}
       \partial_x\partial_y U^{-5/2}
$$
with the **full** cycle determinant $U$. It has a polynomial
numerator over $U^{15/2}$ and is nonnegative by five Gaussian
copies of the cycle metric. Its five lower endpoints give
$V^{-5/2}$. In the exterior measure in $z,u,\ell,w,g,f$,
choose a rational test weight so that after multiplying by the
mark $\sqrt{T_4}$, including the Jacobian and $V^{-5/2}$,
the $z$ density is
$$
         \sqrt{c/e}\,\partial_z\frac{z}{\sqrt{L_2}} .
$$
The weight is precisely the quotient by those three factors.
It is rational since $(V T_4)/(c/e)=1/(L_1^2 L_2)$.
The positive density integrates in $z$ to
$$
     G\sqrt{\frac c{eab}}
       =\bar G\sqrt{\frac{\bar c}{\bar e\,\bar a\,\bar b}}.
$$

Take $h=1$, $0<g<f<1$ and $w>f$. Write $u_0,u_1$ for the
zeros of $\bar c,\bar G$ and $\ell_0,\ell_1$ for the zeros
of $\bar e,\bar b$, respectively. Then
$$
 u_0-u_1=\frac{(f-g)(w-fg)}{f(1-f)},\qquad
 \ell_1-\ell_0=\frac{(f-g)(w-fg)}{g(1-g)} .
$$
In this chamber the domain is the rectangle $u>u_0,\ell>\ell_1$.
Indeed $u_0>g,\ell_0>f$ and
$(u_0-g)(\ell_0-f)=(w-g)(w-f)$ imply $\bar d>0$ there.
All six bars are positive, hence the adjugate is positive
definite as a grounded Laplacian. This forces positive definite
$H$ since all three eigenvalues have the same sign and $h=1$.
Conversely positivity of the conductances requires both lower
bounds.

Include the additional rational multiplier
$$
       \frac{1}{(u-u_1)(1+u-u_0)^2(\ell-\ell_0)} .
$$
Using the four affine factors with slopes $1-f,f,1-g,g$
respectively, the two beta integrals are
$\mathrm B(3/2,1/2)=\pi/2$ and
$\mathrm B(1/2,1)/(\ell_1-\ell_0)=2/(\ell_1-\ell_0)$.
The eight-dimensional answer is
$$
     \frac{\pi f\sqrt{(1-f)g(1-g)}}{(f-g)(w-fg)^{3/2}} .
$$
Finally include $f-g$ in the test. The $w$ integral yields
$2\pi\sqrt{f(1-f)g}$ and the $g$ integral gives
$4\pi f^2\sqrt{1-f}/3$. Thus for this complete positive test
on the stated chamber the value is
$$
            \boxed{\displaystyle\frac{64\pi}{315}} .
$$
The control checks the length and measure operations. It makes
no identification of its test weight with a physical numerator.
The [replay](diagonal5.py) checks the chart identities, both face
lists, all 64 determinant tests, the allowed branch counts, the
complete-period reductions and the scalar control.

~~~sh
python3 -B diagonal5.py | cmp - diagonal5.json
~~~
