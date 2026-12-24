# Two ordered spin pairs in the third derivative

Write $F$ for an ordered four-spinor coefficient in formal
Clifford tensors. Use the two negative transposes, including
momentum exchange, and symmetry of the pairs. No relation exchanging
only the middle two slots is imposed. On actual tensors the
[ordered extension](../four-spin/jacobi.md#an-arbitrary-four-spinor-input)
uses simultaneous reflection and zero mixed chiralities.
Write $B$ for the pure hexagon on a spin pair, $G$ for the
four-to-two hexagon, and $T_2^{[0]}(0,-)$ for the pure second
derivative on a spin pair. The two pure operations take half the
Dirac trace and $G$ takes the full one.

There are ordered lifts $C(F),\Theta(F)$ of the pure third
derivative and the two-spinor second derivative on this input.
For a formal ordered tensor lifting the actual extension,
$C(F)$ evaluates to the reflected pure answer, and $\Theta(F)$
evaluates to the actual answer on positive spinors. The latter
statement uses all exterior degrees. In formal traces one has
$$
  d C(F)+C(d_S F)+B\Theta(F)+T_2^{[0]}(0,GF)
                                  +\mathcal J(F)=0.              \tag{1}
$$
The last term is an ordered Jacobi Hessian specified below.
In particular the [low Laurent moves](../four-spin/output-maps.md#a-low-meromorphic-comparison)
satisfy
$$
  C(F)=C(d_S F)=\mathcal J(F)=T_2^{[0]}(0,GF)=B\Theta(F)=0          \tag{2}
$$
on the finite residue of the moved principal parts, after the paired
projections. This is a test before evaluation and includes every
distribution of ordinary transport sites.

## Two copies of the spin representation

To define the contractions take two orthogonal copies of the Dirac
representation in large orthogonal dimension divisible by eight.
The skew algebra acts diagonally, the bracket is the metric transpose
of its action and the bracket between different copies is zero.
This is just a device for differentiating the heat identity. No
spinor Jacobi identity is imposed. Use the original metric on each
copy. Insert $F$ on two flags of each copy, with the remaining slot
orders given by alternation. Thus in Taylor coefficients the divisor
for the spin flags is $2!2!$ in place of $4!$ on a fully alternating
one-copy coefficient.

Take $G$ and $\Theta$ with both external spinors in the first copy.
Take $C$ to be **one quarter** of the resulting pure third derivative.
All operations sum the original labelled heat graphs before division
by their graph symmetries. In particular the two internal flags on
one closed path of the marked spinors must be from the same pair,
even for an insertion with arbitrary derivatives. In each fixed
exterior degree use the [formal large-dimension argument](../spin-contact.md#why-the-identity-is-formal)
and specialize the dimension to sixteen and the Dirac dimension
to $256$. Only bounded degrees enter closed traces at a fixed
arity. For meromorphic coefficients the empty mixed bridges raise
the two degrees together, so bounding the closed degree also bounds
the other one at fixed pole and jet orders.

Here are the multiplicities. Each ordered partition of four labelled
flags into the two prescribed species has $2!2!$ permutations in the
Taylor coefficient, cancelled by its divisor, with both odd signs
included. The [valence and topology tests](../four-spin/third-contact.md#topology)
give the following exhaustive list.

* In $G$ and $\Theta$ exactly one spin path joins two old flags,
  and the two other old flags connect to the output. For $G$ this
  is the spin hexagon. For $\Theta$ it is an all-open theta. Indeed
  an open forest cannot remove a pair, and an internal valence of
  at most three leaves at least one spinor external at the mark.
  At a bivalent mark on the theta one other arm is spin and one
  skew. At a trivalent mark one can cut two spin flags and one
  skew flag, or three spin flags. In the latter case two spin
  arms join at the opposite cubic. The third arm changes from spin
  to skew at the unique further external spinor. There are no
  other closed spin components. Thus the closed pair uses the
  second copy uniquely. Restricting the other pair to positive
  chirality selects the correct chiral trace on that closed pair.
  The changed arm acts by ordinary open Clifford multiplication.
* In $C$ all four spin flags are internal and the ordinary core
  consists of two cubics. Two parallel arms go to each cubic and
  the joining arm is skew. There are two assignments of the copies
  to the two closed paths. By pair symmetry their values agree.
  The net operation is half the product of **full** Dirac traces.
  In the ordered extension only the two equal-chirality blocks
  contribute. Thus this gives the desired reflection average,
  retaining a possible product of two volume tensors.

For (1) use the [signed differentiated identity](../four-spin/second-spin.md#the-signed-correction)
at relative order three, divided by four on pure output. The
underlying heat identity is valid with arbitrary input. Every
positive-order Hessian defect leaves at most two loops to consume
four spin flags at $F$, which is impossible. On the order-zero
defect the surviving term is
$$
 \mathcal J(F)=\tfrac14[\eta]\big(
     \mathcal F'_{\text{three loops}}(A_0+\eta F)D_0^{[4]}
                                      \big)^{[0]} ,
$$
where $A_0$ is the original wall input with these two copies,
$D_0^{[4]}$ its spinor Jacobi defect, and $\eta$ is an odd
parameter extracted on the left. Both quartics have four
internal spin flags. Thus four parallel spin arms join the two
vertices. There are six assignments of two arms to each copy.
For each assignment only the bracket pairing joining the two
flags of the same copy at the Jacobi vertex survives. It is
essential to include all six assignments.

For the composition of derivatives the pure operations of orders
one and two cannot consume $F$. The spinor-bracket change of $F$
has six flags and cannot enter the pure third derivative either.
The intermediate spin pair in each remaining composition has two
choices of copy, contributing equally. Its outer pure contraction
uses one full Dirac trace. Hence after division by four one obtains
$B\Theta(F)$ and $T_2^{[0]}(0,GF)$ with the stated half traces.
The other two terms are exactly $d C(F),C(d_S F)$. This proves
(1) without transferring the one-species Jacobi cancellation to
an arbitrary ordered lift.

## Filtering the finite residue

On a pair with exterior degree $2m$ let $u$ count powers of its
relative momentum at fixed pair sum. Suppose in each term **some**
pair has $m-u\ge7$. This is preserved by $d_S$. Indeed variations
of the undifferentiated flags act by commutator, and a relative
momentum derivative can lose at most one Clifford half-degree per
derivative. A differentiation of the pair sum alone acts on both
slots by the same skew element. Transport does not increase either
relative order. The hypothesis holds for the finite residue of
$\operatorname{pp}Y$ when $Y$ is low at infinity, also for the
Laurent polynomial used to move a low pole. By the [transition
formula](../four-spin/ten-grade.md#local-primitive-and-the-paired-residue)
the pair in question has $17-g_i+2u_i$ ends, where the local
grade $g_i\le6$. The count is odd or at least $12+2u_i$.
The negative transpose forces $m-u$ odd in centered momenta,
with $u\le u_i$. This gives the stated bound.

In $C$ both pairs are traced at ordinary cubic endpoints.
The [parallel action estimate](../four-spin/four-arms.md#the-relative-action)
allows at most $4+1+u$ actions opposite the specified pair.
The identical estimate holds in $\mathcal J$ since the
same-copy bracket at the Jacobi vertex supplies one plane action.
All other arms, the sum on the pair and the two skew indices of
that plane can be held fixed during the estimate. This proves the
first three zeros in (2). In $GF$ the specified pair either vanishes
against the five actions or remains external with $m-u\ge7$.
Thus the [pure theta bound](../four-spin/four-arms.md#the-two-loop-cutoff)
gives the fourth zero. Equation (1) gives the last one.

In $\Theta$ itself the bound on a closed pair is $4+2+u$ at
an interior mark or $4+1+u$ at the trivalent mark. An untouched
external pair is still discarded in the two-spinor quotient.
Only the changed third arm can therefore contribute to
$\Theta(F)$ in this quotient. It must be retained there.
Equation (2) permits deleting its subsequent pure hexagon.
The argument applies to the indicated residues even though a
general high pair alone need not have zero physical evaluation.

For example, on an ordinary four-spinor expression with one
path of exterior degree $d$ and relative momentum order $u$
satisfying $d+2u\le5$, use the [signed principal parts](../four-spin/finite-pair.md)
and move the infinite pole. In $C$ the parallel finite root has
weight one half, so gives $(256/2)^2$ on the two separate scalar
traces. The finite crossings give the inverse Dirac trace tensor,
so the joined word has trace dimension $256/2$. These are just
the ordinary contractions. The same comparison on a single closed
pair works for $\Theta$ **before** the Laurent move. After it the
possible extra term is the changed-arm term just described. Its
pure hexagon is zero.

The [replay](ordered.py) checks the labelled core multiplicities,
normalization and signed grade inequalities in the indicated finite
range. The inequalities above hold without a jet cutoff.

~~~sh
python3 -IB ordered.py | cmp - ordered.log
~~~

## The Jacobi term on ordinary pairings

For an ordinary four-spinor expression with at least one path
satisfying $d+2u\le5$ in each term, the same finite-root
comparison gives
$$
                   \mathcal J(\operatorname{res}\mathcal P F)=0
$$
also after a low Laurent move. Here $\mathcal P$ includes signed
alternation and $\operatorname{res}$ the paired projections.
Indeed fix one of the three bracket pairings at the opposite
quartic. Precisely two assignments of the copies select that
pairing. The factor $2/4$ leaves half the product of full Dirac
traces, so the parallel root and the two crossings give exactly
the ordinary scalar contraction with this fixed opposite pairing.
Sum over all three opposite pairings. On two parallel arms
joining the small path there are at most $4+u+d/2\le6$ Lie
actions in the returning kernel, before contracting the other
two arms or identifying any old skew labels. Its skew part
thus has exterior degrees two, six or ten. The [plane
sum](../four-spin/jacobi.md#contraction-with-the-jacobi-tensor)
kills all three. Equation (2) makes the result independent of
the low move. This argument does not apply to an arbitrary
ordered gauge cocycle in the two-pair quotient.
