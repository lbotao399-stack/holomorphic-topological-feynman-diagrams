# Quantum cohomology classes missed by bounded tangent spin

There is an obstruction even when one may change the classical
representative, correct it at every order and identify quantum
cochains modulo arbitrary quantum boundaries. We give explicit
linear functionals on the quantum cohomology of the D3 theory
which vanish on every class admitting a representative computed
from the assigned fields.

Take $N\ge2$, $g\ne0$, and use the
[absolute fan differential](../../../../sources/LLC_main.tex#L3972)
$\mathbf Q=\sum_{j\ge0}\hbar^j Q_j$ on polynomial jet cochains.
We work coefficientwise over formal power series or Laurent
series with a finite lower bound. The construction applies to
both the traceless and full matrix versions.

A representative **computed from the fields** means that its
value on any D3 configuration depends only on the assigned fields
and fixed input labels. We make the [same assumptions](field-spin.md)
on the assignment. It is defined on polynomial superfields over
finite exterior algebras, commutes with linear substitutions of
the odd constants, is invariant under constant color conjugation
and intertwines tangent translations and the rotation
$(x,y)\mapsto(sx,s^{-1}y)$ for $|s|=1$. The absolute values of
the tangent component weights of the assigned fields are bounded by
$w$. This permits all ordinary fivefold polyvector and Dolbeault
field types with $w=2$. The computation on their values may be
nonlinear, nonlocal and order dependent. It has no extra access
to the D3 variables. The assertion is a restriction on realizing
a class by such a representative. An abstract map of cohomology
groups need not supply one.

## Statement and first coefficient

For $r\ge1,s\ge0$ put
$$
 G_r=\frac1{2r}\operatorname{Tr}((\gamma^1)^{2r}),
 \qquad
 J_s=\operatorname{Tr}(\beta_1(\gamma^2)^{2s+1}).
$$
These are single gravitons. In particular $J_s$ is the
$\theta_3$ coefficient of
$\operatorname{Tr}((\partial_{\theta_2} C)^{2s+2})$
divided by $-(2s+2)$. Write $J_s(t)$ for its translate by
$(t,0)$ and $[t^D]$ for ordinary Taylor coefficient extraction.
Use the [marked quantum product](../../../../sources/LLC_main.tex#L2849)
to form the classes
$$
       \left[ G_r\star [t^D]J_s(t)\right],
             \qquad D>w,\quad D\ \text{even}.                   \tag{1}
$$
They exist by the [single-graviton identity](../../../../sources/LLC_main.tex#L4125)
and the marked Leibniz rule. The classical representative is the
ordinary product $O_{r,s,D}=G_r [t^D]J_s(t)$.

**Theorem.** The classes (1) are linearly independent even over
$\mathbb C((\hbar))$. No nonzero finite linear combination admits
a representative computed from the fields. At each indicated
order $D$ this excludes infinitely many independent classes.
The [descendant version](#independent-translated-descendants) also
excludes infinitely many at each higher odd total order.
In fact even a first-order lift of **any** cohomologous classical
representative of $O_{r,s,D}$ requires a first correction outside
the assigned data.

The test is a classical variation. In the first full-field example
$r=1,s=0,D=4$, it reads the following coefficient of the marked
class on a family defined below, in the exterior order $\xi\eta\Omega$:
$$
                       \frac{\hbar g^2\lambda\mu}{384\pi^2}.
$$
The coefficient is unchanged by adding an arbitrary $\mathbf Q$-boundary.
This is a test of an actual quantum class, distinct from the
[higher-contact obstruction](classical-defect.md) with earlier
orders of the differential fixed.

## A family invisible to the fields

Fix one even $D>w$. Set $L=D+1$ and take the odd affine product
$R(x)=\prod_{j=1}^L(\alpha_j+x\beta_j)$ on $2L$ independent
odd constants. With two more independent odd constants $a,b$,
put $A=aR$, $B=bR$. These are even since $L$ is odd. Define
$\Omega$ by
$$
                   A(P)B(Q)=(Q-P)^L\Omega .
$$
Each pair of affine factors contributes $(Q-P)\alpha_j\beta_j$
in the chosen order, so $\Omega$ is nonzero.
In one two-color block write $t_i$ for the Pauli matrices divided
by two, $\tau=\operatorname{Tr}(t_i^2)=1/2$. With independent
complex parameters $\lambda,\mu$ and further independent odd
constants $\xi,\eta$ take
$$
       \gamma^1=\lambda t_3,\qquad \gamma^2=\mu t_3,
       \qquad c=(\xi A(x)+\eta y B(x))t_1 .                     \tag{2}
$$
All omitted components vanish. Compare $C$ in (2) with $C_*$,
the configuration obtained by setting $c=0$.

The assignment takes identical values on
$$
             C+\epsilon C^2,\qquad C_*+\epsilon C_*^2=C_*       \tag{3}
$$
where $\epsilon$ is an additional odd constant and
$Q_0 C=C^2$. Indeed, precomposing the assignment with this
shift preserves the hypotheses for substitutions fixing
$\epsilon$. For the test at zero replace $\eta y$ by $e_0+e_1y$.
Reciprocal rescalings force $\xi,a$ to occur together and $b$
to occur with precisely one $e_j$. Conjugation by
$\operatorname{diag}(\mathrm i,-\mathrm i)$ on the two-color
block enforces joint occurrence of both groups in any term
distinguishing the configurations. Scaling $\alpha_j,\beta_j$
together while inversely scaling $a$ and $b$ then requires both
members of **every** affine pair. Such a term has weight
$L$ or $L-1$, always at least $D$. The weight bound rules it
out. Linear substitutions $\alpha_j\mapsto\alpha_j+u\beta_j$,
$e_0\mapsto v\eta$, $e_1\mapsto\eta$ give the result at every
translated point $(u,v)$. This also covers distributional
components by the [polynomial translation argument](field-spin.md#why-all-assigned-fields-agree).

For a cochain $Y$ let $\overline Y$ be its average under the
circle of constant conjugations generated by $\mathrm i t_3$.
This simple average over one angle acts on polynomials by
integrating finitely many exponentials. On an invariant cochain
it is the identity. Consider the polynomial
$$
            \mathcal L_D(Y)=[\xi\eta\Omega]\,(Q_0\overline Y)|_{(2)}
                          \quad\text{in }\lambda,\mu .          \tag{4}
$$
The left coefficient of $\epsilon$ in (3) computes precisely
the classical variation. Hence (4) is zero whenever $Y$ can be
computed from the fields. This argument only uses equality of
the assigned values, without differentiating the calculation
on the space of assigned fields.

## Why (4) kills every quantum boundary

All $Q_j$ commute with constant color rotations, so it suffices
to use $X$ invariant under this circle. In particular the
quarter turn $\exp(\mathrm i\pi t_3/2)$ exchanges $t_1$ and $t_2$
up to one minus sign, and fixes $t_3$.

The coefficient $Q_0^2 X$ vanishes. For $j\ge2$ the term
$Q_0Q_j X$ also vanishes on (2). Each fan has $j$ tangent
$y$ derivatives among its two endpoints. Transferring input jets
only adds derivatives. The classical action distributes the
derivatives by Leibniz, preserving their total. A product on (2)
can support at most one $y$ derivative, as every such derivative
uses $\eta$. Equivalently the shifted profiles (3) have the same
bound.

For $Q_0Q_1 X$ use (3) directly. In (2), $c^2=0$ and the
scalars commute. Only the scalars vary, by
$\delta\gamma^i=\mathrm i g[c,\gamma^i]$ in the
[superfield convention](../../../../sources/LLC_main.tex#L4774).
Each endpoint of the triangle must be differentiated at least
once. Thus in the coefficient of $\epsilon\xi\eta$ one endpoint
is a ghost of color $t_1$, the other a rotated scalar of color
$t_2$. Every unhit spectator has to be an undifferentiated
diagonal scalar. This argument permits arbitrarily many
spectators and arbitrary input jets.

Before applying the two spinor derivatives, write $H_{DE}(p,q)$
for the two-hit tensor with endpoint colors $D,E$ and the
$x$ orders of the two hit jets recorded by $p,q$. Explicitly,
at the common odd coordinate it is, up to a common sign,
$$
  H_{DE}(p,q)
  =\sum_{A,B,R} C_{ADR}C_{BER}\,
    \nabla_A(p)\nabla_B(q)X\big|_{\rm spectators}.
$$
Here $\nabla_A(p)$ replaces an order-$i$ jet in direction $x$
by $p^i$ times the [even variational derivative](../../../../sources/LLC_main.tex#L4790).
Only first-axis jets need be included, because the basic spin
contraction has already used the single available $y$ derivative.
The substitutions for the spectators leave a polynomial in
the common odd coordinate. The commuting even hits give
$H_{DE}(p,q)=H_{ED}(q,p)$. Rotation invariance at the spectator
values gives $H_{12}(p,q)=-H_{21}(p,q)$. Thus
$$
                       H_{12}(p,q)=-H_{12}(q,p).                \tag{5}
$$
The same identity holds for the reverse color pair.

The product of the endpoint profiles gives $(Q-P)^L\Omega$
or its reverse, so only total $x$ order $L$ survives at the origin.
One derivative is supplied by the spin contraction, leaving
the homogeneous part of $H$ of degree $D$. The remaining
endpoint derivatives in the first axis act as opposite momenta
because $(\partial_P+\partial_Q)(Q-P)^L=0$. The
[triangle transfer](handle-descent.md#recovering-the-two-contracted-letters-from-one-loop)
takes $p,-p$ to $(1-u-v)p,-(1-u-v)p$ at every integration
point $(u,v)$. On this line (5) in even degree gives zero,
since swapping the variables negates both. This proves
$$
                   \mathcal L_D(\mathbf Q X)=0.                \tag{6}
$$
In particular the test descends through boundaries even if
$X$ includes negative powers of $\hbar$. The quarter turn alone suffices for the opposite-momentum
argument on invariant representatives.

## Evaluation on the marked classes

For any invariant quantum cycle $Y$, the higher $Q_j$ with $j\ge2$
vanish on (2) by the same $y$ count. Thus
$\mathcal L_D(Y)=-\hbar[\xi\eta\Omega](Q_1Y)|_{(2)}$.
Alternatively, for the marked class one can read the orders
of $Q_0Y$ directly. The constant term vanishes and its first
order is $-Q_1O_{r,s,D'}$ for the class with index $D'$.
In fact the marked product in (1) stops at order one. The
[component count](../../../../sources/LLC_main.tex#L4827)
applies separately to each normal index. Each of the $j$ cubic
vertices supplies one occurrence of $\theta_3$ and each of the
$2j$ physical edges consumes one. The initial count is one, from
$\beta_1$, leaving $1-j$ occurrences at order $j$. For the first order,
the $x$ count forces $D'=D$.

The common odd coordinate forces one scalar hit in $G_r$ and
one $\beta_1$ hit in $J_s$. This consumes all three odd
coordinates, leaving the ghost outputs. The two color
spectators are
$$
  (\lambda t_3)^{2r-1}=4^{1-r}\lambda^{2r-1}t_3,
    \qquad
  (\mu t_3)^{2s+1}=4^{-s}\mu^{2s+1}t_3 .
$$
The first trace derivative cancels $1/(2r)$. For the unscaled
spectators the color chain is
$\operatorname{Tr}(t_1[t_3,[t_3,t_1]])=\tau$.
Equivalently the raw fan contraction is
$\sum_R C_{31R}C_{3R1}=-1$, the two spectator traces each
give $\tau$, and the two ghosts give $-g^2$.
The two negative hit signs multiply to a positive sign.
The fan factor is $1/(2(32\pi^2))$ before summing endpoint
orders.

For endpoint $x$ coordinates $P,Q$ the coefficient in the
spin contraction is
$$
        A'(P)B(Q)+A'(Q)B(P)
                  =-2(D+1)(Q-P)^D\Omega.
$$
The spin sign in the second term cancels the sign of
interchanging $\xi,\eta$. For displacements $0,t$ the two
path assignments cover the two triangles of the unit square
in $P/t,Q/t$, by the [endpoint formula](../../../../notes/reviews/2026-12-13-fan-chambers.md).
Thus the integral of $(Q-P)^D$ is $2t^D/((D+1)(D+2))$.
Combining all factors gives
$$
 \boxed{\displaystyle
 \mathcal L_D\left(G_r\star[t^{D'}]J_s(t)\right)
    =\mathbf 1_{D=D'}\,
      \frac{2\hbar g^2}{(D+2)\,4^{r+s}\,32\pi^2}
                   \lambda^{2r-1}\mu^{2s+1}.}                  \tag{7}
$$
Indeed $\tau^2 4^{1-r-s}=4^{-r-s}$. The monomials in (7)
are distinct for all the pairs $(r,s)$. Equations (4), (6)
and (7) prove both independence and the assertion about
representatives.

If one starts from $O_{r,s,D}+Q_0X$, a first correction $Z$
must satisfy
$Q_0 Z=-Q_1 O_{r,s,D}+Q_0Q_1 X$
by the first-order identity. Averaging $X$ over the same
circle suffices here too, since for invariant $Z$ the
displayed $Q_0Q_1 X$ must be invariant. The last term has
zero test coefficient, while the first gives (7) divided by
$\hbar$. Therefore even a first correction alone cannot be
computed from the assigned fields.

## Independent translated descendants

One can move both inputs along the first tangent axis.
The obstruction persists under every number of common tangent
derivatives, so it also gives examples at odd total input order
in the traceless theory. We give the exact rank of these tests
on the two-position Taylor coefficients.

Let $d>w$ be even, $k\ge0$, $L=d+1$. Use (2) with $A(x)$
replaced by $x^k A(x)$ and call (4) on this family
$\mathcal L_{d,k}$. To prove (3) first allow
$\sum_{j=0}^k f_j x^j$ in place of $\xi x^k$, with independent
odd constants $f_j$. Reciprocal rescaling with $a$ requires
precisely one $f_j$ in a distinguishing term. Its weight $j$
is nonnegative. Translations act by linear substitutions,
and one can then set all but $f_k=\xi$ to zero.

For the boundary test one needs a version of (6) without
opposite endpoint momenta. The following argument uses
the constant-conjugation identity of the
[independent calculation](../../../../notes/reviews/2026-12-13-quantum-class.md).
At the common odd coordinate write
$M=\theta_1\lambda t_3+\theta_2\mu t_3$. On (2), including the
new profile, $C=M+\mathrm i g c$, $M^2=c^2=0$. For any
positive tangent derivative $\partial$ we have exactly
$
     \partial(C+\epsilon C^2)=
           (1+\epsilon M)(\mathrm i g\,\partial c)(1-\epsilon M).
$
Indeed $\epsilon M$ is even and squares to zero. Both
differentiated endpoints use a ghost profile. Thus the coefficient
of $\xi\eta$ forces every unhit spectator to take its value at
$M$, unchanged by this conjugation. The full two-hit tensor
at each choice of positions is invariant under simultaneous
constant conjugation by the circle fixing $M$. Differentiating
that identity and multiplying by the even nilpotent parameter
in $\epsilon M$ gives invariance under the displayed pair
of conjugations. The coefficient of $\epsilon\xi\eta$ vanishes.
The previous $y$ count handles all higher fans. This proves
$\mathcal L_{d,k}(\mathbf Q X)=0$ for all $k$.

Put $G_r(a)$ and $J_s(b)$ at two formal displacements on the
first axis, with $a,b$ here commuting position variables.
Using (7) with the modified profile now gives
$
 \mathcal L_{d,k}\big(G_r(a)\star J_s(b)\big)
   =\frac{\hbar g^2\lambda^{2r-1}\mu^{2s+1}}{4^{r+s}\,32\pi^2}
       \frac{(a^k+b^k)(b-a)^d}{d+2}.                            \tag{8}
$
Indeed the two orientations give equal integrated answers.
In one orientation the integral over the translated square is
$
 \frac1{(b-a)^2}\int_a^b\!dQ\int_a^b\!dP\,
       \partial_P\big(P^k(Q-P)^{d+1}\big)
       =-\frac{(a^k+b^k)(b-a)^d}{d+2}.
$
All identities are polynomial after cancellation, including
at $a=b$.

At total input order $D$ these tests span exactly the symmetric
homogeneous polynomials in $a,b$ of degree $D$ vanishing to
order greater than $w$ at $a=b$, apart from the common
nonzero factor in (8). Indeed put $a=z-t/2$, $b=z+t/2$.
The test with $k=D-d$ starts with $2z^{D-d}t^d/(d+2)$
and only contains even powers of $t$ no lower than $d$.
Thus for each $(r,s)$ the rank is
$
                   \max(0,\lfloor D/2\rfloor-\lfloor w/2\rfloor).
$
In particular **all** the classes
$
  [z^k t^d]\left[G_r(z-t/2)\star J_s(z+t/2)\right],
       \qquad k\ge0,\quad d>w\text{ even},                     \tag{9}
$
are independent over Laurent series and their span intersects
the classes computed from the fields only at zero. The coefficient
$[z^k]$ takes the $k$th ordinary derivative of the entire product
divided by $k!$. At each fixed $D$ the matrix pairing (8) with
(9) is triangular with nonzero diagonal, and the parameters
$\lambda,\mu$ separate the powers. This rank statement concerns
the displayed tests. It asserts no realizability for the
undetected coefficients.

## A central spectator in the full matrix theory

For the full matrix version we may also multiply each marked
representative by $\partial_x\operatorname{Tr}\gamma^3$ as
an ordinary product. The center is killed on all fan spokes
and by $Q_0$, so these are cycles. Include
$\gamma^3=a_0(b_0+x b_1) I$ in both profiles with three new
independent odd constants. Translations act linearly on
$b_0,b_1$ and the new weights are zero or positive. Thus (3)
still holds. A central endpoint gives zero by the structure
constant. Unhit central spectators can contribute factors of
$a_0 b_j$ but cannot change (5) or the order of the derivatives
on the two charged profiles. The test and its boundary
vanishing apply coefficientwise in the new constants.
The central multiple gives (7) times $N a_0 b_1$. Consequently
the union of the original and the centrally multiplied
families remains independent and disjoint from the realizable
classes except at zero. This includes examples of odd total
input tangent order $D+1$.

## Reproduction

The [program](quantum-class.py) integrates the expanded
two-triangle response through $D=32$, including the vanishing
odd moments, and checks 960 nonzero trace coefficients.
The two-position replay integrates the centered power expansion
before applying the boundary formula in (8), checking the
triangular ranks at $w=2$ through $D=32$.
It also tests the opposite composition $Q_1Q_0$ directly on
2,385 invariant cubic primitives in the two-color sector
through even $D=16$. The code first splits one letter by $C^2$,
then applies both hit orders, the signed odd-coordinate rule
and the three-color adjoint contraction. The two endpoint
momenta are opposite. The triangle transfer therefore gives
the common nonzero factor $1/((D+1)(D+2))$ before cancellation.
All 5,184 nonzero summands cancel in their respective columns.

~~~sh
python3 -B quantum-class.py | cmp - quantum-class.json
~~~
