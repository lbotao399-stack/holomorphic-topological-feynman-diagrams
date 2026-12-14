# One remaining ratio for the fourteen exterior marks on core 0

The fourteen [marked exterior terms](nine5.md#the-14-exterior-roots)
on this five-loop core have **one-dimensional formulas**. This
completes the tenth integration for core 0 together with the
[fifteen inner marks](conjugate.md). The function class here is
larger. In addition to meromorphic differentials on algebraic
curves we allow a differential multiplied by a complete elliptic
integral of the first or second kind, defined below. At most one
such factor occurs in any word. A length bound is ten in the last
integrated ratio, with fixed initial values. No necessity of the
elliptic factor for the physical numerator is asserted.

## Sector and scale

Apply a graph automorphism to move the marked root to edge zero,
permuting the whole ordered numerator with its sign. This is a
change of variables with no counting factor. Use the [two-star
network](nine5.md#core-0-two-stars) and its exterior measure. Put
$v=r w$, with Jacobian $w$, and take the sector
$$
      0<w<K,\qquad 0<r<G/K,\qquad 0<z<H .
$$
Obtain the complementary sector by interchanging $G,K$ and
$v,w$ first, with the same interchange on the second star and
the terminal data. Sum the two answers.

Choose the equivalent exterior star lengths $1,a,b$ at terminals
$5,6,7$ respectively. Use the first as the apex arm in the inner
triangle. Define
$$
 x=1+a,\qquad y=1+b,\qquad c=xy,\qquad E_0=c-1.
$$
As in the [response calculation](ten5.md#arrange-the-single-root),
$$
 (H,G,K)=(1,a,b)/E_0,\qquad \tau=1/E_0.
$$
The three-length to conductance Jacobian before radial contraction
is $E_0^{-3}$. Include $\tau^{-15/2}$ and drop the fixed unit
length. Use $b=c/x-1$, so $da\,db$ becomes $da\,dc/x$. We will
integrate $a$ on $(0,c-1)$ holding $c>1$ fixed. Set
$$
        r=x t,\qquad 0<t<t_*=\frac{a}{xb}.
$$
Include $dr=x\,dt$ at fixed response. All positive measures use
absolute Jacobians.

## The two angle integrals

In the exterior calculation put
$$
 \begin{aligned}
 A&=(1+r)w,& B&=G+K-(1+r)w,& C&=(G-rw)(K-w),\\
 W&=(1+r)H+rw,& Y&=HB+C,& h&=rw/(1+r),\\
 L&=Y/B,& \Delta_1&=A(z+h),& \Delta_2&=B(L-z).
 \end{aligned}
$$
Write
$$
 T=H(G+K)+GK,\quad \Psi=H(1+r)^2+G+r^2K,\quad
 Q=AY+rw^2B=w((1+r)T-\Psi w).
$$
The marked root is $\sqrt{z/\Delta_1}$. The
[first integration](nine5.md#the-14-exterior-roots) in $z$
gives rational multiples of three functions
$$
  \sqrt C,\qquad
  \sqrt B\,\theta,\qquad
  \sqrt{rQ}\,\phi,
 \qquad
 \tan^2\theta=\frac{HB}{C},\quad
 \tan^2\phi=\frac{HQ}{rw^2 C},
 \tag{1}
$$
with angles in $(0,\pi/2)$. The only finite poles of the rational
angle multipliers in $w$ are among $0,B=0$ for the first angle
and roots of $Q$ for the second, by the respective residues at
infinity and $-h$. For the first type in (1) allow also roots
of $C,W,Y$. Indeed the conic in $z$ has roots $0,L$ with the
additional pole $-h$. Only leading coefficients, root and pole
separations, and endpoint factors are needed. Use
$L+h=Q/(AB)$ and $H+h=W/(1+r)$.

Apply the [conic rule](three_stars.md#a-conic-transport-rule) in
$w$. Differentiating either angle, including variation of $t,a$,
connects its type in (1) to $\sqrt C$ with rational factors
over algebraic functions of the response. This follows by
$d\arctan\sqrt f=\sqrt f\,d\log f/(2(1+f))$ and
$$
                  HQ+rw^2 C=w W Y .
$$
The only two normalized angle integrals are
$$
  F_\theta=\int_0^K
      \frac{\sqrt{G+K}\,\theta}{w\sqrt B}\,dw,\qquad
  F_\phi=\int_0^K \frac{\sqrt\Psi\,\phi}{\sqrt Q}\,dw .
 \tag{2}
$$
Take the constant term at the lower cutoff in the first integral.
Equivalently subtract $\theta(0)$ as in the nine integrations
and include its separate elementary integral. The respective
squared multipliers of the two integrals, up to rational squares,
are $G+K$ and $r\Psi$. For the second this comes from the
coefficient of $w^2$ in $rQ$, up to a constant phase.
In either case the normalized kernel is preserved under a change
of the response or $t$ by the velocity
$w\,\partial\log d$ for $d=(G+K)/(1+r),(1+r)T/\Psi$ respectively.

## The list after integrating in the second variable

Use a separate squared multiplier $P$ for a function $F$, meaning
that its term is rational times $F/\sqrt P$. Scalar factors
algebraic in $a,c$ can be omitted. The differential of a
normalized function of class $P$ involves lower functions of class
$P'$ times $\sqrt P/\sqrt{P'}$ and rational one-forms. This is the
[transport rule](three_stars.md#a-conic-transport-rule). It
applies also to all the pole integrals for $C$ below, working
over a pole field when the pole is a root of $Y$. In particular
after integration by parts a derivative of an angle uses the
**lower** class, with no extra angle root.

For the algebraic type in (1), the normalized simple poles of
$dw/\sqrt C$ have the following squared multipliers $C(p)$,
using the leading coefficient for infinity. Put
$M=(H+G+rH)(H+(H+K)r)$.

| Pole $p$ | Squared multiplier |
|---|---|
| $0$ | $GK$ |
| $\infty$ | $r$ |
| $B=0$ | $-(G-rK)^2/(1+r)^2$ |
| $W=0$ | $M/r$ |
| $Q=0,\ p\ne 0$ | $-(G-rK)^2 M/\Psi^2$ |
| $Y=0$ | $-H(G-rp)^2/(G+H-rp)$ |

At $w=0$ the algebraic endpoint uses $GK$, and $w=K$ is a
branch point with no constant in a primitive of the algebraic
type. Each normalized simple integral for $C$ has derivative
given by endpoint terms alone. The lower endpoint root is
independent of $t$ and the upper endpoint velocity agrees with
the branch velocity. The same statement for constant terms at a
pole at zero follows by expanding the transported kernel at the
cutoff.

For the angles the lower endpoint $\theta(0)$ depends only on
the response. The root $Q(0)=0$ is simple. The expansion of
$\phi$ there is $\pi/2$ plus odd powers of $\sqrt w$.
Against a rational multiple of $\sqrt{rQ}$ the constant angle
therefore makes no constant term there. The odd correction is
obtained from the reciprocal argument, so after multiplication
by $\sqrt{rQ}$ its coefficients use only the lower algebraic
class $GK$ besides rational and response factors. At $K$ the two
angle constants are $\pi/2$ and the odd corrections in
$\sqrt{K-w}$ cannot give constants against integer powers.
The squared multipliers at $K$ are
$$
       G-rK,\qquad rQ(K)=rK(H+(H+K)r)(G-rK).
 \tag{3}
$$
These endpoint classes apply also to derivatives of (2), with
the original normalizing root in the numerator as specified
above. The lower cutoff term for $F_\theta$ must be retained,
since the velocity vanishes only to first order at zero.

The choice $r=xt$ gives the identities
$$
 \Psi=Hx(1+2t+ct^2),\qquad M=H^2 x(1+t)(1+ct).
$$
Hence the class of $F_\phi$ is the fixed cubic $t(1+2t+ct^2)$,
and the $W$ and nonzero $Q$ poles give the fixed cubic
$t(1+t)(1+ct)$ and quadratic $(1+t)(1+ct)$ respectively.
All these curves are fixed as $a$ varies. The last row of the
table is used separately for each of the two roots. Put
$s=p/(Hy)$ and $j=1-yts$. On $Y(p)=0$,
$$
 c j(1-s)=1,\qquad t=\frac{c j(1-j)}{y(cj-1)},\qquad
 G+H-rp=Hxj .
$$
Thus on this row alone change from $t$ to $j$. The only
radical up to squares is $\sqrt j$, and the pole and both
branch points of $C$ are rational in $j$ over the response.
In particular no conjugate-pole multiplier has to be adjoined
to another row. Split the path at critical points of the change.

This leaves one moving cubic, the second class in (3).
Crucially, its function is **constant**, so the cubic is used
only in a pure meromorphic integral. The other class in (3) is
affine and also carries a constant.

## Transport on the moving cubic

Here
$$
 rQ(K)=H^3x^2 b^2 t(1+ct)(t_*-t).
$$
Use $q=t/t_*$ and $m=-ct_*<0$. Write $D(q)=q(1-q)(1-mq)$.
The complete elliptic integrals used in the answer are
$$
 \mathbb K(m)=\frac12\int_0^1\frac{dq}{\sqrt{D(q)}},\qquad
 \mathbb E(m)=\frac12\int_0^1\frac{1-mq}{\sqrt{D(q)}}\,dq .
$$
Use the positive root. For rational $R$ in
$R(q)\,dq/\sqrt{D(q)}$ subtract derivatives of $\sqrt D$
times rational functions by [pole descent](paired8.md#the-fixed-curve-and-moving-poles).
This leaves $1,q$ over $\sqrt D$ and normalized simple poles
$$
 I(p,m)=\int_0^1\frac{\sqrt{D(p)}\,dq}{(q-p)\sqrt{D(q)}}.
$$
The first two integrals are $2\mathbb K$ and
$2(\mathbb K-\mathbb E)/m$. The others satisfy
$$
 \boxed{\displaystyle
    \partial_p I=\frac{(1-mp)\mathbb K-\mathbb E}{\sqrt{D(p)}},
 \qquad
    \partial_m I=\frac{\sqrt{D(p)}\,\mathbb E}{(1-mp)(1-m)}.}
 \tag{4}
$$
Indeed for the first identity subtract the derivative in $q$ of
$-\sqrt{D(q)}/((q-p)\sqrt{D(p)})$. The remaining multiplier
of $dq/\sqrt{D(q)}$ is $m(q-p)/(2\sqrt{D(p)})$. For the second,
logarithmic differentiation cancels the simple fraction and
leaves $\sqrt{D(p)}/(2(1-mp)(1-mq))$. Use
$$
 \frac{1}{1-mq}-\frac{1-mq}{1-m}
    =-\frac{2m}{1-m}\sqrt{D(q)}\,
       \partial_q\frac{\sqrt{D(q)}}{1-mq}.
$$
Both exact corrections vanish at both endpoints. Thus the only
additional moving kernels required are meromorphic differentials
times $\mathbb K$ or $\mathbb E$, including for a pole that
moves at the same time as $m$.

Use the full $t$ interval for these pure integrals. In its
interior $B,C,Q$ are nonzero for $0<w<K$, and no nonzero pole
in the table meets the open $w$ path. At a collision of auxiliary
poles outside the path the original $w$ expression is regular in
$t$ locally, using the algebraic endpoint expansions with
$G-rK>0$. One may detour around any such interior $t$ value on
the same side for every summand before splitting into partial
fractions. This leaves the combined integral unchanged. Use
the same convention for introduced poles of exact primitives.
For (4) continue each pole off the detoured path. Deformation
of that path back to the interval for the two regular forms
adds nothing. A crossing for a normalized simple pole introduces
only a constant residue contribution. At the two branch endpoints
take one-sided constants of the exact primitives. They have
only odd powers of the local square root, so there is no
extra constant there.

## The bound on the last integrated ratio

Use the [fixed-curve reduction](paired8.md#the-fixed-curve-and-moving-poles)
for the $t$ integration, using the $j$ chart instead in the last
row of the table. On each fixed curve subtract exact derivatives,
leaving fixed forms and normalized simple poles. The derivative of
a normalized pole is exact plus fixed forms. When a lower function
is present integrate the exact correction by parts. The same rule
works on a rational base and for the affine class in (3) by the
conic rule. In detail, the following bounds count successive
integrations in $a$ with fixed initial values, using (4) for the
moving cubic.

* Pure meromorphic integrals on the fixed curves cost at most
  two. A fixed form costs one by endpoint motion, and a moving
  normalized pole adds at most one. On the moving cubic the
  result is an algebraic combination of $\mathbb K,\mathbb E$
  and functions of cost at most one by (4).
* The normalized pole functions from the table have algebraic
  derivatives. Integrating against a fixed form costs at most
  three since the derivative gives only endpoint values and
  pure meromorphic integrals. A normalized moving pole adds one,
  so the bound is four. This also suffices for terms with
  $\theta(0)$. For the $Y$ row take total derivatives after the
  change to $j$. The rational pole chart and class $\sqrt j$
  ensure that each differentiated pole function reduces to
  endpoint classes with the same rule.
* A fixed form against (2) costs at most five. Its derivative
  has only endpoint terms and the preceding integrals, since
  the ratio of the two roots in the transport rule cancels
  the original denominator radical. A moving pole against (2)
  adds at most one. In reducing an exact term by parts the
  primitive is a rational multiple of the same radical, so
  this cancellation still applies. A pole in $t$ may be
  algebraic in $a$ and is just a scalar in this reduction.

For instance, terms carrying the moving cubic can appear on
differentiating $F_\phi$ but never multiply another pole
function from the table. Their complete periods are used only
as coefficients of the next differential. Thus a differential
involving a complete period occurs at most once per word, even
after this last step.

For the six inner lengths use the [unmarked triangular
transport](ten5.md#inner-integrals-depend-on-the-second-arm-by-the-same-rule)
with both lower arms allowed to vary. Here no inner square root
is present. To check the additional variation, let $B$ in this
paragraph be the second shifted arm and $h_0=a+B$, $k=B+1$.
The [exceptional integral](six_lengths.md#the-exceptional-simple-fraction)
satisfies
$$
             \partial_a J=-\frac{\sqrt B}{a\sqrt{h_0}}f_1(a,B).
$$
This goes from class $B$ to $h_0$ as before. In the two boundary
functions use
$f_1=\operatorname{artanh}(a/\sqrt{h_0(a+1)})$ and
$f_2=\operatorname{artanh}(B/\sqrt{h_0 k})$.
Their differentials in $a$ use the same pairs of classes as
their differentials in $B$. The same holds for each arctangent
by taking the logarithmic derivative of its squared argument.
The odd rational primitives and paired logarithms depend on both
parameters by the same total differential rule. The vanishing
residue used in that calculation applies before either arm
varies. Thus this factor costs at most three, using only
meromorphic differentials.

Separate the polynomial factors by the
[fixed-response argument](ten5.md#final-transport-and-convergence).
Taking products by shuffle and including the last $da$
differential costs at most $6+3+1=10$. The remaining integration
is over $1<c<\infty$. For initial values use the shorter
integrals above at an ordinary point on each regular interval.

At singular endpoints take all constants in the same physical
cutoff before assigning a value to the sum. For the $t$ step one
can first use moving cutoffs in (2) and in all lower equations.
Expand the transported endpoint values recursively from their
total differentials. These have Laurent and logarithmic
expansions on finite covers, with the endpoint velocities included
before taking coefficients. Derivatives of their constants thus
still involve only lower functions. For the last integration the
elliptic factors also have expansions of this kind. At $m=0$ this
follows by the binomial series. At $m=-\infty$ reverse $q$ to
replace $m$ by $m/(m-1)$ and multiply $\mathbb K,\mathbb E$
respectively by $(1-m)^{-1/2},(1-m)^{1/2}$. Direct differentiation
and the exact derivative following (4) give
$$
 \mathbb E=(1-m)\mathbb K+2m(1-m)\mathbb K',\qquad
 2m\mathbb E'=\mathbb E-\mathbb K .
$$
Consequently $m(1-m)\mathbb K''+(1-2m)\mathbb K'-\mathbb K/4=0$.
At one this equation has the analytic nonvanishing solution
$\mathbb K(1-m)$ by symmetry. A second solution is this solution
times a primitive of $1/(m(1-m)\mathbb K(1-m)^2)$, proving
the logarithmic expansion there. The original absolute
convergence ensures cancellation of divergent parts on each
combined side almost everywhere in the remaining ratio.

## A positive control with a moving complete integral

Take a test density on the indicated sector in $dz\,dw\,dr$
including its sector Jacobian. Use
$$
  \partial_w\partial_z\left[
      \frac{w}{\sqrt{rQ}}
         \arctan\sqrt{\frac{z(L+h)}{h(L-z)}}\right].
$$
It is a rational multiple of the exterior radical. Indeed the
$z$ derivative is
$$
           \frac{w}{2(1+r)(z+h)\sqrt{z\Delta_2}} .
$$
It increases with $w$ because $w/(z+h)$ increases and $\Delta_2$
decreases. Integrate over rectangles and take limits, or
integrate first in $w$ at fixed interior $z$. The lower
contribution vanishes and the upper one integrates in $z$ to
$\pi K/(2\sqrt{rQ(K)})$. Thus the sector gives
$$
 \frac{\pi}{\sqrt H}\,\mathbb K(-u),\qquad
 u=\frac{G(H+K)}{HK}=\frac{ca}{c-1-a}.
$$
For the inner factor take the [positive control](triangle5.md#two-definite-controls)
without either of its optional square roots. Its two beta
moments have factors $\mathrm B(1/2,3/2)$ and $3\mathrm B(2,2)$.
Including the common $4/15$ gives $\pi/(15x^{3/2} E_0^2)$.
Use the positive test weight
$$
                  \frac{8}{3\pi}\sqrt{\frac{E_0}{x}}\,
                         x^3\frac{\partial_a u}{1+u}.
$$
Here the first factor depends only on the outer response. It
brings the inner control to $8/(45x^2 E_0^{3/2})$ while retaining
a single distinguished edge in the exterior. Include the response
measure $E_0^{-3}\tau^{-15/2}/x$. The required
elliptic moment is
$$
 \int_0^\infty\frac{\mathbb K(-u)}{1+u}\,du
  =\int_0^1\frac{\mathbb K(m)}{\sqrt{1-m}}\,dm
  =2\int_0^1\frac{\operatorname{artanh} t}{t\sqrt{1-t^2}}\,dt
  =\frac{\pi^2}2 .
$$
The first equality uses $m=u/(1+u)$ and reflection of $q$.
For the second integrate first in $m$ using the primitive
$-2\operatorname{artanh}\sqrt{q(1-m)/(1-mq)}/\sqrt q$
for $1/\sqrt{(1-m)(1-mq)}$, then set $q=t^2$.
For the last replace $t$ in the inverse hyperbolic tangent
by $\ell t$ and differentiate in $\ell$. Substitution
$j=t/\sqrt{1-t^2}$ gives twice the integral of
$1/(1+(1-\ell^2)j^2)$ on the positive ray, hence
$\pi/\sqrt{1-\ell^2}$. All changes of order here use positive
integrands.

The result after ten integrations is
$4\pi^3(c-1)^{7/2}/45$. Include $c^{-5}$ to make a complete
test. The last integral gives the beta factor $35\pi/128$, hence
$$
                  \boxed{\displaystyle\frac{7\pi^4}{288}} .
$$
This checks the integration route, without assigning this
test numerator or value to the Cartan sum. The
[replay](elliptic0.py) checks all twelve automorphisms against
363 cotrees, the mark counts, square classes, normalized pole
identities and the control. See the [receipt](elliptic0.json).

~~~sh
python3 -B elliptic0.py | cmp - elliptic0.json
~~~
