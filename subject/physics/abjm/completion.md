# The level-two monopole puzzle at order $x^3$

Consider compact $U(N)_2\times U(N)_{-2}$.
Use $x^{\Delta+J_3}$, with spin component $J_3$, and the sign
of topological charge in [BSVZ, Table 5 and Appendix D](https://arxiv.org/abs/2512.04146).
A $B$ doublet on a brane has charge $1/2$, an $A$ doublet $-1/2$
in the diagonal description. Their odd duals have opposite charges.

There are three different calculations below.

* Localization gives the signed character, including the modes
  lost on keeping only massless fields in a flux background.
* In the unitary $\mathcal N=8$ theory, the scalar counting input,
  current multiplets and charge selection separate both parities.
* The enhanced flavour orbit of the perturbative diagonal operators
  gives explicit symbols. Identifying these with microscopic
  operators requires an equivariant restriction to the separated
  branch. The calculation does not postulate a differential on a
  fixed magnetic array.

| rank | $x^3$ chiral scalars | derivatives of $x$ scalars | spin-one primaries | odd states | index |
|---|---|---|---|---|---|
| 1 | 84 | 10 | 12 | 80 | 26 |
| 2 | 434 | 10 | 6 | 230 | 220 |
| at least 3 | 654 | 10 | 6 | 220 | 450 |

At rank two the two accidental-current dressings in Appendix D
enter the diagonal flavour orbit with relative coefficient
$\boxed{1:-3}$ for the current on the flux brane versus the other
brane. The spectrum allows only one additional charged triplet
per sign beyond the ordinary products and traceless single traces.
The extra spin-one singlet per sign of the abelianized count
is absent.

## 1. Localization without a massless truncation

Take the integer flux arrays $m,\widetilde m$ in a Weyl chamber,
with common sum $T$ by the central Gauss law.
Use [Kim (2.30)–(2.38)](https://arxiv.org/abs/0903.4172)
with the sign of the magnetic labels chosen as above.
Put $t=\sqrt x$ in this section. The bare cost in powers of
$t$ is $2\epsilon_0$ with
$$
 \epsilon_0=\sum_{\substack{j\in\mathbb Z\\\mathrm{flux\ thresholds}}}
 \left(\#\{i:m_i\ge j\}-\#\{i:\widetilde m_i\ge j\}\right)^2
$$
by [counting separated pairs](massive.md). This integer is even,
as the differences sum to zero.

For a left-right pair with gap $g=|m_i-\widetilde m_j|$ the
scalar and conjugate fermion degrees are $1+2g+4l$ and
$3+2g+4l$ respectively for derivative number $l\ge0$.
Take geometric factors for the scalars and exterior factors
with a minus sign for the fermions. A broken root within one
node has factor $1-t^{2g}z_i/z_j$, with $z_i$ holonomies
and $g$ their nonzero flux gap. The roots with zero gap supply
the Haar projection for each unbroken unitary group. The left
and right required flows are $2m_i,2\widetilde m_j$ when the
bifundamental flow counts $B$ positively on both lists.

At either node sum Gauss laws within each equal-flux block.
A matter letter supplies at most one unit of absolute block
charge, a broken root at most two at cost at least two. Thus
$$
 2\epsilon_0+2\max\left(
 \sum_{\substack{i=1\\\mathrm{left\ colours}}}^N |m_i|,
 \sum_{\substack{i=1\\\mathrm{right\ colours}}}^N |\widetilde m_i|
 \right)\le 6 .
$$
Unequal arrays would require $\epsilon_0\ge2$, hence absolute
sums at most one. Equality of $T$ then forces equal arrays.
For matched arrays the common absolute sum is at most three.

The result stabilizes at rank three. For a fixed list of
nonzero fluxes of absolute sum $h$, at least $2h$ colour slots
are needed in nonzero blocks at **each** node. Each matter letter
uses one slot per node and a broken root uses two at one node.
The zero block therefore uses at most $6-2h$ slots at either
node, paired into at most $3-h$ contractions by its centre.
This statement applies before the unbroken Haar projection.
The dimension of the zero block is at least $3-h$ for $N\ge3$.
All permutations of that many contractions are independent.
In imposing Bose or Fermi symmetry, the permutation action on
these pairings is also independent of the dimension. With no
zero slots the zero block gives one even if absent. This proves
stabilization for every Cartan coefficient.

The [constant-term calculation](completion.py) uses the alternating
Weyl numerator once for each unbroken group. One of the two
determinants of the Haar measure can be replaced by its identity
term times the Weyl order by permuting all holonomies in that
block. This cancels the factorial denominator. The program then
sums all matter flows matching the two residual arrays.
For comparison it independently counts [diagonal free jets](index.py)
and makes the representation subtractions of §3.
The [replay](completion.log) checks all weights in the two
$SU(2)$ groups and $T$, including coefficients zero on either side.

| $[x^3]$ by $T$ | $-3$ | $-2$ | $-1$ | $0$ | $1$ | $2$ | $3$ |
|---|---|---|---|---|---|---|---|
| $N=1$ | 7 | 4 | 0 | 4 | 0 | 4 | 7 |
| $N=2$ | 22 | 36 | 36 | 32 | 36 | 36 | 22 |
| $N\ge3$ | 32 | 60 | 87 | 92 | 87 | 60 | 32 |

**Where the missing two units come from.** In the matched array
$(1,0,\ldots,0)$ let $v$ be the Cartan fugacity of the $B$ doublet.
At $t^6$ the total flow requires at least two matter letters.
A root costs two and moving a scalar across the gap costs an
extra two. An isolated crossing or root cannot balance the two
block centres. Two crossings without roots would have to be
two positive $B$ flows, impossible with zero demand at the zero
blocks. The nontrivial possibilities exhaust the four spare units.

* One root and one crossed scalar reroute one of the two $B$
  letters at one node. Either node works and the scalar modes
  are distinct. This gives $-2(v+v^{-1})^2$.
* Two opposite roots at one node have one invariant contraction
  at the zero block, leaving the symmetric square of the two
  identical flux-block scalars. This gives $2(v^2+1+v^{-2})$.
* A root at each node transfers one $B$ to the zero block.
  This gives $(v+v^{-1})^2$.

Consequently the omitted terms give exactly
$$
 \boxed{-2(v+v^{-1})^2+2(v^2+1+v^{-2})+(v+v^{-1})^2
 = (v^2+1+v^{-2})-1.}
$$
At rank two the massless contribution 19 becomes $19-8+10=21$.
The array $(2,-1)$ contributes the remaining $5\cdot3=15$ at
its first allowed order. Their sum is $36$.
This accounts in the index for removing one fermionic triplet
and one bosonic singlet from the naive abelian dressing count.
In particular the signed correction is entirely due to modes
linking different fluxes.

## 2. Separating parities by unitarity

Use the following physical inputs. Take the standard unitary
$\mathcal N=8$ fixed point with integral fluxes for the two
unitary groups, the [scalar prescription](relations.md) including
its dimension assertion, and the superconformal multiplets of
[Córdova, Dumitrescu and Intriligator, §§2.1.7 and 5.4.8](https://arxiv.org/abs/1612.00809)
(CDI). The $R$ charge in the BPS equality
$\Delta=J_3+R$ is the selected $\mathcal N=2$ charge.
In CDI triality the supercharges transform in
$8_v=1_1+6_0+1_{-1}$ under $SU(4)\times U(1)_R$.
The two spinors have a $4$ or $\overline4$ at $R=1/2$
and its dual at $R=-1/2$.

Positivity forces a BPS state to have $J_3$ equal to its spin
$j$, since a higher component would violate the bound. At
$x^s$ one therefore has
$$
 \Delta=s-j,\qquad R=s-2j .
$$
For $s\le3$ an even state is a chiral scalar or, only at
$s=3$, a spin-one state of dimension two. An odd state can only
have spin $1/2$. Indeed a conformal primary with spin $j\ge1$
has $\Delta\ge j+1$, a spinor has $\Delta\ge1$ and a nonidentity
scalar has $\Delta\ge1/2$. A derivative raises dimension by one
and spin by at most one. For spin $3/2$ at $s=3$ even a derivative
of a spinor would require spinor dimension $1/2$. Spin two or
higher is excluded already by the scalar bound and derivative
cost. A spin-one state of dimension two is a derivative of a
dimension-one scalar or a conserved conformal primary.

At $N\ge2$ the scalar multiplicities at $x,x^2$ are
$10,35+55=90$. The corresponding indices are $10,75$.
Thus **all** 15 spinors at $x^2$ are already supplied by the
stress multiplet. To see this at the level of characters, the
ten scalars at $x$ are $\overline{\mathbf{10}}$. The stress
multiplet in CDI (5.73) or (5.74) has precisely such a top-charge
spinor-square scalar. Its spin-$1/2$ operators of dimension $3/2$
are in $(0,0,1,1)$, the product of the two different $SO(8)$
spinors minus $8_v$. At charge one this gives
$4\otimes\overline4-1=15$. No second stress multiplet fits.
In particular this reasoning does not require a separate
irreducibility conjecture for the theory.
Exhaust the current multiplets in CDI (5.71)–(5.79).

1. Free singleton multiplets would require scalars at $x^{1/2}$.
   The other $B_1$ candidates with dimension-one bottom in
   $(0,0,1,1),8_v$ or the adjoint would add a scalar at charge
   one in $15,1$ or $6$, respectively. The scalar count at $x$
   leaves no such states.
2. The $A_2$ singlet of dimension one in (5.78) would supply a
   charge-one spinor in $8_v$ at $x^2$, in addition to the
   fifteen just counted. This excludes it.
3. For $A_1$ in (5.79) primary spin greater than one is too
   high in dimension. At spin one the primary is $R$ neutral.
   At spin $1/2$ the possible spin-one descendant of charge one
   would be an $SU(4)$ singlet. It is excluded by the charge
   rule below. Even without this last rule it cannot affect
   either charged sector.
4. The stress multiplet has the $SO(8)$ adjoint current. Since
   this is $\Lambda^2(1_1+6_0+1_{-1})$, the charge-one part
   is exactly a six.

For the charge rule use the standard radial monopole vacuum
charges [CMZ (2.6), (3.2), (4.4)](https://arxiv.org/abs/1607.05728).
Denote the $A$ flavour spin by $j_A$ and the spacetime spin by $j$.
On local gauge singlets at level two,
$$
 e^{\mathrm i\pi R}(-1)^{2j_A}(-1)^{2j}=(-1)^T .
$$
Indeed on elementary modes in zero flux the left side acts
as a left central gauge transformation with phase $-\mathrm i$
on $A$ and $\mathrm i$ on $B$. The $R$ shift of a fermion is
cancelled by its spin parity. Vector multiplet letters give
one. In flux, a monopole harmonic of gauge weight $\rho$ picks
up an additional $(-1)^{\rho(m,\widetilde m)}$ under a full
rotation. This follows by tensoring the monopole line of
degree $\rho(m,\widetilde m)$ with the ordinary spin bundle.
The product of the extra phases is one by the Cartan Gauss
laws, since the required electric weights are twice integral
fluxes. Here the opposite matter weights cancel vacuum electric
shifts and the roots occur in opposite pairs. Equivalently one
can impose the Cartan laws on dressed states before averaging
over unbroken gauge transformations. The rotationally and
flavour invariant bare vacuum has $R=\epsilon_0$ even, including
for unequal arrays. Finally the total required left charge is
$\pm2T$, so the central phase on the dressing is $(-1)^T$.
This proves the rule with the stated monopole input. A spin-one
$SU(4)$ singlet would have $j_A=T=0$, impossible at $R=1$.

This fixes all even states at $x^3$. The scalar multiplicities
are $84+35\cdot10=434$ for two colours and
$434+\binom{12}{3}=654$ for at least three, by [the trace basis](relations.md).
There are ten non-null translation descendants and six spin-one
primaries. Subtracting the signed index gives
$$
 434+10+6-220=230,\qquad 654+10+6-450=220 .
$$
At rank one use the [free orbifold](index.md) directly. There are
$16$ ordered scalar-derivative bilinears and $6$ odd-odd
bilinears, including ten translation descendants. In this case
the $x^2$ spinors number sixteen, so the exclusion of (5.78)
would fail, as it must.

## 3. The flavour orbit and the linear combination

Now work on separated symbols. The additional physical hypothesis
for interpreting these symbols is that the protected neutral
representatives used in [the perturbative calculation](cubic.md)
restrict with their indicated diagonal values in the compact
theory, and that restriction respects the enhanced $SU(4)$,
multiplication and translation. The following linear algebra
determines the **smallest** subalgebra generated by these values
and their flavour rotations. It tests this hypothesis against
the full refined counts without assuming injectivity.

Use one independent sign for each brane, acting on the four
$Y_I$ and their four odd duals, followed by brane permutations.
At order $x^2$ the closed one-fermion currents for $N\ge2$
generate the fifteen traceless matrices. Indeed the neutral
traceless generators preserve $W$ and their $SU(4)$ orbit spans
the adjoint. The trace has collision trace four for the identity
variation. At order $x^3$ all one-fermion symbols for $N\ge2$
have dimension
$$
 4\binom{6}{3}+4^2\binom{5}{2}=80+160=240 .
$$
These are one occupied brane with the fermion and three scalars,
or a fermion and one scalar on one brane and two scalars on
another. The trace of the relative Jacobian commutes with a common
flavour transformation, since the Jacobian is conjugated.
Its target consists of quadratics at coincidence, and for
$N\ge3$ also sums of quadratics on the spectators. This follows
by direct substitution into the two types of symbols.
The [accidental-current calculation](cubic.md) attains the
entire target of dimension ten or twenty. Products of a closed
current with a scalar sum remain in its kernel because the
first variation of the scalar sum under the split is zero.

The kernel is filled as follows.

* On one brane, contraction from
  $\mathbf4\otimes\operatorname{Sym}^3\overline{\mathbf4}$
  onto $\operatorname{Sym}^2\overline{\mathbf4}$ leaves
  $80-10=70$. This kernel is irreducible. In Dynkin labels
  with $\overline4=[0,0,1]$, the highest weight $[1,0,3]$
  has dimension $2\cdot1\cdot4\cdot3\cdot5\cdot7/12=70$.
  The neutral closed field varying $A_2$ by $A_1 B_1 A_1$
  is a nonzero member, so its orbit spans the kernel.
* Products of the fifteen currents and ten quadratics give
  $15\cdot10=150$. They are independent by the component with
  two distinct branes, which reads the tensor product without
  any symmetrization between its odd and even factors.
* At rank two the neutral [BSVZ (4.28) symbol](cubic.md) generates
  a further ten, since the quadratics form an irreducible
  representation. These have a trace in the current on the first
  brane in the two-brane component. That trace vanishes on the
  previous 150, and the first 70 have no two-brane component.

Thus the orbit algebra yields $70+150+10=230$ or
$70+150=220$ and saturates the collision kernel. For the
spin-one symbols the neutral derivative and antisymmetric
combinations in [the cubic calculation](cubic.md) rotate into
a ten and a six. Indeed the antisymmetric scalar-derivative
and two-dual contributions are related by the $SU(4)$ volume
form, as their neutral $A_i,B_p$ components in the BSVZ
combination require. The two copies of the six in the free
diagonal space reduce to one. More explicitly, the scalar and
derivative letters make $\overline4\otimes\overline4$ and the
two odd duals make $\Lambda^2 4$. Removing one of the latter
two isomorphic exterior powers removes precisely six.

This also describes the independent character comparison in
[completion.py](completion.py). Relative to the symmetric
product of the rank-one jets, add a singlet at $x^2$ for $N\ge2$.
At $x^3$ add the quadratic character once at $N=2$ or twice
at $N\ge3$, and subtract the exterior square once. These are
signed corrections. The scalar orbit is unchanged. The two
calculations agree on every Laurent coefficient through $x^3$.

For $N=2$ the resulting charged component with a positive
unit on brane one is, in the normalization of (4.28),
$$
 \frac14\, B_p^{(1)} B_q^{(1)}(C_1-3C_2),
 \qquad C_s=\epsilon^{ij}
    (\psi^A_i A_j+\psi^B_i B_j)^{(s)} .
$$
Add its brane exchange for the invariant symbol. Exchange $A,B$
for negative charge. The counting problem in
Appendix D thus has a solution at the level of the spectrum
and a specified line in the two-dimensional dressing space
under the equivariance hypothesis. The calculation does not
construct the disorder insertion at the origin or determine
its renormalization in a nonabelian monopole background.

As a check specific to $T=1$ at $N=2$, the 89 scalars from
[the trace relations](relations.md), three derivatives and one
current give 93 even states. Thus $93-36=57$ are odd. Keeping
only the abelian blocks in the array $(1,0)$ instead gives
$74+5=79$ even and $60$ odd. These counts follow by multiplying
the two [one-colour jets](index.py) at fixed charges $1,0$.
Adding the fifteen scalars of $(2,-1)$ leaves exactly the
surplus one even and three odd states of Appendix D.

Run `python subject/physics/abjm/completion.py` with Python 3.11
or later.
