# Ten constant field strengths

Keep the common seventh-order representatives after the
[eleven-constant change](../normal/). In this calculation $A$
denotes the remaining thirteen-form defect, including the transport
of the partial thirteen-form input. It obeys
$$
                 d_0 A=0,\qquad I_{11}A=0 .
$$
Here $I_s$ is the coefficient of $t^s$ under $F\mapsto F+tf$
for arbitrary constant two-form $f$. At unit cubic coupling one
can choose a further polynomial change of the **thirteen-form
input alone** so the new defect satisfies $I_{10}A=0$.

## The coefficient and the allowed changes

Set $C=I_{10}A$, $P=I_9 A$. The shifted equations, with
$D_f^- F=-\partial\iota_X f$, give
$$
             D_f^- C=0,\qquad d_0C+D_f^-P=0 .
$$
The five vector and three form slots of $C$ are all positive
by polarization of $I_{11}A=0$ and the
[positive module comparison](../normal/#actual-changes-and-the-extra-linear-tests).
The origin bound five there is unchanged at eight slots.
The vector and form input counts refer to the divergence-free
$X$ and closed two-form $F$ in the integrated complex.

First use a polynomial $T(f)$ on four vector and three form
slots, with ten explicit copies of $f$, momentum degree $43$,
all seven slots positive, and $D_f^- T(f)=0$. Substitute $F$
for the ten copies and write $Z$ for that thirteen-form
coefficient. In particular $I_{10}Z=T$, $I_{11}Z=0$.
The change of the defect is
$$
 \begin{aligned}
 A&\longmapsto A-d_0Z,\\
 I_{11}d_0 Z&=D_f^-T=0,\qquad I_{12}d_0 Z=0,\\
 I_{10}d_0 Z&=d_0 T+D_f^- I_9 Z .
 \end{aligned}                                                   \tag{1}
$$
We choose several such $Z$ successively, always using the
changed $C,P$ in the following tests.

## Stabilizer restrictions

Take $f$ nonzero decomposable. Its kernel $K$ has dimension
three. Use the [normal vector labels and Hamiltonians](../normal/#ordinary-waves-and-the-two-induced-operations).
In particular a form restricts to the contraction of the normal
volume with $W$. First insert only vertical vectors, then one
and two plane Hamiltonians in turn. All these vectors preserve
$f$. The term $D_f^-P$ therefore vanishes on them. The orbit
complex in [polynomial detection](../normal/detection.md#single-slots-on-the-rank-two-orbit)
identifies the form tests with $W$. In a bracket involving a
Hamiltonian the result uses fewer Hamiltonians, as does its
action on a form. Hence on each successive test the remaining
equation is ordinary normal transport closure. The second term
in the last line of (1) is zero on these same tests.

By [normal transport](transport.md) and the
[constant insertion argument](positive.md), there is an
invariant primitive $B$ with $d_0 B=C$ on the current test,
positive on all moving labels and satisfying $\kappa_b B=0$
for every normal vector $b$, where $\kappa_b W=[b,X]$.
The proof of transport uses the action on both frozen waves.
In strict degree five the [joint rank](two-waves.md) is $69$
on $70$ directions. Its only missing direction is the
[polynomial incoming differential](two-waves.md#the-incoming-polynomial).

For zero Hamiltonians the [four-vector extension](../normal/extension.md)
lifts $B$ to $T$ as in (1). For one Hamiltonian it gives such
a lift with zero vertical restriction. In the latter case
the horizontal scalar has order at least two at the Hamiltonian
momentum as required. Thus these two changes remove the
corresponding restrictions. With two Hamiltonians $B$ has
five normal slots, with three $W$. On the spanning open the
joint kernel of the three contractions on three markers is
the third exterior power of a space of dimension $5-3=2$,
so $B=0$. Polynomial detection on the normal incidence then
gives $C=0$ on this test too.

## Extra linear fields

Let $L,M$ be traceless linear vector fields. Write $J_L$ for
insertion of $L$ in a positive vector slot, and $R_M$ for
$\{J_M,d_0\}$. On the variable $X$ this is $-[M,X]$.
Write $\iota_{\mathcal L_M f}$ here for constant insertion on
the active two-forms. We have
$$
 \begin{aligned}
 [R_M,J_L]&=J_{[M,L]},&
 \{J_M,D_f^-\}&=-\iota_{\mathcal L_M f},&
 R_M C&=\iota_{\mathcal L_M f}P .
 \end{aligned}
$$
The third identity is simultaneous special-linear invariance
and differentiation of the shift. In particular it includes
the binomial multiplicity. The trace term in the integrated
action is zero. Commuting one or two insertions through the
equation for $C$ yields
$$
 \begin{aligned}
 d_0J_L C+D_f^-J_L P&=0,\\
 d_0J_M J_L C+D_f^-J_M J_L P&=J_{[M,L]} C .
 \end{aligned}                                                    \tag{2}
$$
Likewise $J_L I_{10}d_0 Z=-d_0J_L T-D_f^-J_LI_9Z$.
This sign is needed when using (1) on the linear restriction.

Once the ordinary tests vanish, the extra argument enters
through $\mathcal L_L f$ by the [linear slot description](../normal/detection.md#single-slots-on-the-rank-two-orbit).
Use first its plane-area line, then the mixed quotient. Within
each test first take all remaining vectors vertical and then
allow one Hamiltonian. The first equation of (2) is ordinary
normal closure after the previous restrictions. The primitive
given by [transport](transport.md) has six moving labels. It is
already positive and killed by $\kappa_b$ by [constant insertion](positive.md).
With no Hamiltonian prescribe $J_L T=-B$ via the
[linear extension](../normal/extension.md#hamiltonians-and-the-additional-linear-field),
keeping both ordinary lower restrictions of $T$ zero.
The two-Hamiltonian restriction of $T$ is then zero by the
same three-marker argument. Subtracting (1) kills this
one-linear restriction of $C$. With one Hamiltonian the
primitive again has only five normal slots, so vanishes.
These operations respect the triangular action of the shear
on the two parts of the linear argument.

For the two-linear test the right side of the second equation
of (2) now vanishes. Both arguments enter through the same
tangent quotient, since fixing a stabilizer insertion is the
linear specialization of the previous tests. Use the successive
components of the exterior square of that quotient. Each
component has a transport primitive on five moving labels.
It vanishes by the [horizontal shape](transport.md#descent-through-the-shear-degree).
This exhausts the tests with two extra labels.

## Returning to the physical coefficient

The [eight-slot detection theorem](../normal/extension.md#eight-and-nine-slots)
now gives $C=D_f^- T(f)$ for a positive polynomial $T(f)$
on four vectors and four forms, with **nine** explicit copies
of $f$. Let $Z$ in this last step denote its polarization with
the nine copies replaced by $F$. Then
$$
 I_9 Z=T(f),\qquad I_{10}Z=0,\qquad
 I_{10}d_0 Z=C,\qquad I_{11}d_0 Z=I_{12}d_0 Z=0 .
$$
Subtract $Z$ from the thirteen-form input. Every change above
leaves the first six equations intact. Its $d_2$ term goes
to fifteen field strengths and is retained there. The resulting
closed thirteen-form defect has at most nine constant slots.
No ordinary transport primitive at nine constants is used here.

## Replay

The [strict upper bounds](../normal/five.md) are due to the
independent reviewer `mt_scale_review`. The normal transport
reduction and four-vector calculation were developed with
`mt_five_review`. The [incoming pairing](two-waves.md#the-incoming-polynomial)
was checked independently by `ten_check`. Run the following command with Python 3.11 or
later, python-flint and a C++20 compiler for the strict ranks,
rational witnesses and corrected wave actions at both primes.

~~~sh
sh replay.sh
~~~

Use `sh replay.sh --frames` to check the witnesses and wave
actions separately, omitting the larger strict rank calculation.
