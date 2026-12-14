# After two loops, relative degree three has bounded generator weights

Use [the one-partner calculation](pure_three.md) and its
assumptions. Let $a\ge6$, $n=J-a$, $b=v/u$ and
$\epsilon=\mathbf1_{(2u+v)(u+2v)=0}$. Use $\le$ coefficientwise
on Hilbert series. Then
$$
 \frac{t^5+2t^6}{1-t}
 \ \le\
 \sum_n t^n\dim (E_3^{3,a})_{a+n}
 \ \le\
 \frac{t^5+4t^6+2t^7+t^8}{1-t}
    +\epsilon\frac{t^9}{(1-t)^2}.                              \tag{1}
$$
Moreover if $\epsilon=0$, this row is free under total
differentiation, generated in $n\le8$. In particular its dimension
is constant for $n\ge8$, between three and eight. The dimensions
for every $a\ge16$ in this case agree with those at $a=16$.
The statement concerns the page just after $d_2$.

## The source and the two curls

Let $A_m$ be the double-pole representatives of the
[degree-two calculation](pure_bound.md#the-double-pole-kernel),
using the count appropriate to each input. Identify the source
$H^3(V_a)$ with $H^1(L_a)$ by that calculation. Both the map and
the operations on double poles use the full $\widehat Q_2$.
In the outgoing target $H^2(L_{a-2})\to H^4(V_{a-2})$ is
injective, including $a=6$. Thus nonvanishing on poles suffices,
and vanishing there implies vanishing in the original image by
naturality.

The one-ghost part of the source is free under $\partial$ on
$A_0 c_j,A_1 c_j$ for $j\ge3$. Indeed the dual Koszul generators
in [the proof of (2)](pure_three.md#reduction-to-two-scalar-poles)
have only corrections in the first two indices. The quotient
of the source by this part embeds by the curl into a direct
sum of the polynomial spaces described in that proof, one for
each power of $\partial$. For a term with one partner we can use
a representative built from
$$
 \frac{B^{a-1}\psi_{i,d}W_i}{p_1p_2}
$$
and total derivatives, allowing an added one-ghost correction.
Denote its simple-pole curl by $C(\zeta)$ with the four scalar
variables suppressed. The marked slot has momentum $\zeta$.

For a two-partner component take the same curl in each marked
slot. The resulting antisymmetric tensor vanishes on any
$\delta$-boundary, since applying the curl on a gradient slot
gives zero by commutation of its two operators. Thus if the
two-loop output is $D$-exact, this tensor vanishes on the
component without ghosts. Only the three-$B$ fan contributes
to that component because any other matching emits at least one
ghost. A spectator ghost cannot be consumed.

For explicit signs, in the one-mark tensor use coefficients
$F_{j,i}$ as in (3) of [the curl argument](pure_three.md#classifying-the-one-partner-terms)
with factor $1/q_i$ on a $\psi_i$ mark. Sum the signed assignments
of the ordered marks to the distinguished slots, averaging only
the unmarked $B$ positions. On an undifferentiated simple-pole
representative as above, the no-ghost output in slots $j,k$
and species $l,i$ is
$$
 -\frac{(a-1)(a-2)(a-3)}{3}
 \big(
  q_l^2\phi_{l,1} z_j F_{k,i}
   - q_i^2\phi_{i,1} z_k F_{j,l}
 \big).
$$
Here the new odd partner from the fan precedes the one left at
the root. Placing it second changes sign once. Each new mark
reduces the original charge cube by one factor, and the overall
factor is the [three-$B$ coefficient](pure_bound.md#detecting-every-source-with-at-least-five-counted-letters).
Taking both curls therefore gives
$$
 -\frac{(a-1)(a-2)(a-3)}{3}(v^2-u^2)
       \phi_{1,1}\phi_{2,1}\big(C(z_k)-C(z_j)\big).             \tag{2}
$$
All the terms here have simple poles. The differentiation at
a marked slot acts only on that position, and the scalar jet
multiplication is the ordinary product before polarization.
For total derivatives the two curls commute with differentiation.
Their leading terms carry the corresponding powers of the total
symbol $Z$, independent of $z_j,z_k$ since at least one other
slot is free. One can therefore compare the largest overall
derivative first and descend. Multiplication by the two positive
scalar jets has no kernel.

Thus a class in $\ker d_2$ can have only curls independent
of $\zeta$. In the dual ring of
[the five-variable quotient](pure_three.md#the-five-variable-quotient)
this sets $z=0$. The quotient has basis
$$
 1,\quad w,\quad w^2,q,\quad w^3,\quad w^4,\qquad
 \{w^k:k\ge5\}\text{ only if }\epsilon=1.
$$
This follows either by putting $z=0$ in the relations or directly
from the overlap calculation with $z=0$. The incoming images of
$A_0,A_1$ at count $a+2$ have curl a common nonzero multiple of
$\phi_{1,1}\phi_{2,1}$ times the corresponding $W_0,W_1$.
That is the one-slot version of (2). These span the first two
degrees with their derivatives. They have no linear combination
in the one-ghost subspace. Thus the contribution of the quotient
by the one-ghost subspace to the right side of (1) is bounded by
$$
 \frac{2t^6+t^7+t^8}{1-t}
    +\epsilon\frac{t^9}{(1-t)^2}.                             \tag{3}
$$

## The one-ghost subspace

Consider first a source with a ghost representative. Its output
has at least one ghost. For a target class with such a representative,
the one-ghost term gives a well-defined class in
$H^1_G(H^1_\delta)$, using the notation $G,\delta$ of
[the degree-three calculation](pure_three.md). Indeed this term
is $\delta$-closed, the next equation makes its class $G$-closed,
and changing the representative by a boundary with zero
ghost-free term changes it only by a $\delta$-boundary or the
$G$ of a $\delta$-cycle.

Under this test the two-loop action on $A_i c_j$ is the one-slot
formula from the preceding paragraph, now carrying $c_j$ along
on the right. Thus on the coefficient modules, up to the common
nonzero scalar, the map is multiplication by
$\phi_{1,1}\phi_{2,1}$ followed by the two scalar symmetrizations,
independent of $\zeta$. It commutes with the positive gauge
operators and all overall derivatives. On the dual Koszul
complexes it is exactly the evaluation
$$
 (X_1,X_2,Y_1,Y_2,z)\longmapsto(X,0,Y,0,0).                    \tag{4}
$$
Write $S$ for the separately symmetric polynomial ring modulo
$M$, **before** dividing by the gauge power sums $h_j$,
and $R=\mathbb C[X,Y]$. We use the induced map from the first
Koszul homology on $h_j$ in $S$ to that on $X^j+bY^j$ in $R$.
The letter $e_j$ is dual to the ghost $c_j$ with the factorial
rescaling that removes $j!$ from the coefficient operator.
Only nonzero rational rescalings are involved.

In $R$, subtracting the first two generators leaves the first
homology free over $R/(X+bY,X^2+bY^2)$ on
$e_j$ corrected in indices one and two for $j\ge3$. This quotient
ring has basis $1,X$. In $S$, each $h_j$ for $j\ge5$ belongs
to $(h_1,h_2,h_3,h_4)$ by the elimination in the five-variable
calculation. Subtract this expression in indices one through
four from $e_j$ to get a cycle in $S$. Its image under (4)
is the desired class with possible lower corrections only in
indices three and four. Multiplying by $X_1+X_2$ before
evaluation supplies the $X$ multiple. Consequently the
annihilator of the image, on the original cochain side, has
at most four dimensions before overall differentiation,
corresponding to
$$
 e_3,\ Xe_3,\ e_4,\ Xe_4 .
$$
Their source shifts $n$ are respectively $5,6,6,7$.
The overall derivative is independent in the gauge complexes
on both sides by the leading powers of $Z$. The one-ghost
contribution to the upper bound is therefore at most
$(t^5+2t^6+t^7)/(1-t)$. Combining this with (3), by first
taking the kernel on the one-ghost subspace and then its
possible quotient, proves the upper bound. This procedure does
not require separating a nonzero two-loop image of a mixed
representative into two independent images.

For the lower bound, at $n=5,6$ the target gauge homology
test of the one-ghost term vanishes in coefficient degrees
$n-2=3,4$. Indeed modulo $h_1,h_2$ the polynomial $h_3$ is
nonzero of degree three, and $h_4$ is independent of linear
multiples of $h_3$ modulo $M$, as witnessed by the two different
$w^3z$ coefficients in the elimination. The first two are a
regular sequence in $S$: the quotient of the ambient polynomial
ring by the two substitutions is a polynomial ring in $w,q,z$
and $M$ remains nonzero, so these three form a homogeneous
regular sequence in either order. There are no first homology
classes in degrees three and four. The two-ghost residual target
after eliminating the first term starts at derivative degree
nine, whereas $n+2\le8$. Thus the three classes
$A_0 c_3,A_1 c_3,A_0 c_4$ all have exact image. The preceding
incoming curl test shows that they and their derivatives remain
independent after taking the quotient by incoming images. This
proves the lower bound.

## Generation and stability

The kernel and quotient operations commute with total derivatives.
In the source the incoming images form a direct summand over
$\mathbb C[\partial]$, since their curls form precisely a free
basis on the two lowest generator degrees. In particular the
quotient of the entire source by these images is free over
$\partial$. Its kernel under the outgoing map is likewise free.

Suppose $\epsilon=0$ and $n>8$. By (3) a kernel class, modulo
incoming images, has curl divisible by $\partial$. Choose a lift
of its curl in the count-$a$ source of the form $\partial V$.
The difference $U$ has a one-ghost representative, and
$$
 d_2 U=-\partial\, d_2 V .
$$
This equality holds in the double-pole target by injectivity.
The subspace of that target represented by terms with at least
one ghost is saturated under $\partial$. Indeed it is stable
under both $\partial$ and the lowering derivation
$L(F_j)=j(2h_F+j-1)F_{j-1}$ from
[the injectivity argument](pure_bound.md#the-count-four-endpoint-and-the-final-three-ghost-series).
The derivation kills the scalar denominators, preserves the
single-pole subspaces, and preserves ghost count. On the quotient
the same commutator $[L,\partial]=2J$ and the positive lower
spin bound $J\ge a-2$ prove injectivity of $\partial$ there.
Thus $d_2 V$ itself has such a representative. The test in
$H^1_G(H^1_\delta)$ now shows that the one-ghost image of $U$
is divisible by $\partial$. Since the test (4) has zero kernel
on undifferentiated generator degree $n>7$, the class $U$ was
itself divisible by $\partial$. The resulting primitive of the
whole source class still has zero image by injectivity of
$\partial$ on the target. This proves generation through degree
eight. The dimensions stabilize because multiplication by
$\partial$ is also injective on the quotient source.

Finally use ordinary-jet bases, writing all occurrences of the
zero jet $B$ as $B^f/f!$. A word in degree $R$, count $h$ and
derivative degree $d$ has at most $R$ partners and at most $d$
positive jets of $B$. Hence the remaining word is unrestricted
by $h$ once $h\ge R+d$. Both $D$ and $\widehat Q_2$ consume at
most three such zero jets and never emit them. The falling
factorials for their ordered choices cancel against the
normalization. For the required row $R=3,n\le8$ the two-loop
block out of count $a$ uses the classical source and target at
$a$ and $a-2$, the latter with $d=n+2$ and $R$ at most four.
Thus $a\ge16$ suffices, including the inputs in the previous
degree and the incoming two-loop map. Equivalently every input
from which a zero jet might be removed has enough copies at
that threshold. All corresponding matrices after deleting
the zero jets are then constant in $a$. Together with the
generation bound this proves stability.
