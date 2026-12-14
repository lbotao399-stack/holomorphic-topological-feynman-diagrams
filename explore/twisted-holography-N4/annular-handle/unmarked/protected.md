# Protected flavour currents on the punctured fivefold

There is a protected comparison that distinguishes two kinds of
bulk input. It uses a *regular symmetry* and a normalizable state.
The ordinary Taylor operation on two normalizable states would
miss even the order-zero term.

Use the [D3 normalization](../../annular-ward/README.md#1-the-insertion-and-its-classical-companion)
and the [unit angular form and Schouten signs](../../annular-ward/backreaction.md#1-the-bulk-boundary-condition).
For a traceless three by three matrix $A=(A_{ij})$ put
$$
 J_A=\frac1{\tau}\sum_{ij}A_{ij}\operatorname{Tr}(\gamma^i\beta_j),
 \qquad V_A=-\sum_{ij} A_{ij} w_j\partial_{w_i},
 \qquad \tau=\tfrac12.
$$
The comparison will identify the secondary action of $J_A$ on
single gravitons in the normal directions with the action of a
closed lift of $V_A$ at arbitrary D3 flux. Both actions are
independent of positive loop orders in the output sector below.
The comparison is of operations in the specified linear state
dictionary. It does not assert that finite-rank trace identities
hold on the vector space of bulk fields.

## Absolute secondary bracket

Use the [interaction-dressed bracket](../../../../sources/LLC_main.tex#L2813)
without an auxiliary pair. At order zero the inverse matter pairing
is minus the two cross derivatives. The odd first input $J_A$
has an additional minus from the bracket convention. Moving the
fermion derivative past this input in the second cross term gives
$$
 \{J_A,\gamma^k\}_0=\sum_i A_{ik}\gamma^i,
 \qquad
 \{J_A,\beta_k\}_0=-\sum_j A_{kj}\beta_j.
$$
The inverse color metric contracts the functional derivative of
the trace with $1/\tau$, giving the displayed unit coefficients.
Both the top and constant ghost letters are inert.
Consequently $\{J_A,J_B\}_0=J_{[A,B]}$.

Here is an all-order vanishing test for the unmarked secondary
bracket of **any two single gravitons**, even allowing tangent
jets. Retain the full odd coordinates at the two inputs and
polarize their commuting differentials $d\theta$ by two generic
vectors $u,v$. The other terms of $dC$ give tangent derivatives.
A direct contraction of the two inputs is an odd delta on three
differences, differentiated at most once in each of the two
directions. Every term is divisible by
$\ell(\theta_1-\theta_2)$ for any linear covector $\ell$ killing
both $u$ and $v$. Fix one nonzero such covector.

At order $n>0$ there are $n$ ordinary interactions and $2n+1$
physical edges. Parallel edges vanish by the relative barred forms.
Deleting the inputs leaves a forest since a cycle of ordinary odd
deltas vanishes. If it has $s$ components, collapsing the deltas
gives one ordinary odd triple per component. Two spokes to the
same graviton in one component vanish, since each contains the two
odd differences annihilating that graviton's direction. The
$n-s$ internal edges therefore leave room for at most $2s+1$
further edges, counting a possible direct input pair. Thus $s=n$,
the direct pair must occur and every ordinary vertex has one spoke
to each graviton. At each such vertex the two spoke factors include
$\ell(\theta_1-\vartheta)$ and $\ell(\theta_2-\vartheta)$.
Their product is killed by $\ell(\theta_1-\theta_2)$ from the
direct edge. This proves the vanishing on the polarized expressions
and hence on every coefficient. The proof uses that a holomorphic
jet acts only on the even variables.

The corresponding product with a distinguished auxiliary pairing
has degree at most one on two gravitons. See the
[sharp result on arbitrary numbers of gravitons](../../../../notes/reviews/2026-12-13-graviton-order.md).
The secondary bracket and that product are different operations.

## Normal Laurent modes and their coefficient pairing

Keep only normal exterior differentials for the rest of this note.
Write $\eta_i=d\theta_i$ for three commuting variables and
$d=\sum_i\eta_i\partial_{\theta_i}$ with left odd derivatives.
Let $\Psi(\theta,\eta)$ be closed of $\eta$-degree $p\ge2$.
Closedness implies exactness by the homotopy
$\sum_i\theta_i\partial_{\eta_i}$ divided by total degree.
In particular the $\theta$-degree $l$ is at most two. The dimensions
of the three closed pieces in order $l=0,1,2$ are
$\binom{p+2}{2},p(p+2),\binom{p+1}{2}$ by exactness.
Use ordered exterior coefficients and the factorial pairing on
commuting variables,
$$
 \langle\theta_I\eta^\alpha,\theta_J\eta^\beta\rangle
    =\delta_{IJ}\delta_{\alpha\beta}\,\alpha!,
 \qquad
 O_\Psi=\left\langle\Psi,\operatorname{Tr}((dC)^p)\right\rangle .
$$
Here the odd variables of the traced expression are moved to
the left of the physical coefficients before extraction. The
pairing restricts nondegenerately to closed polynomials because
they have a real basis with positive definite Gram matrix.
Thus it accounts for the linear dependence of component extractions
from the closure identity. It does not remove additional identities
in a given matrix rank.

On the generating superfield the displayed action of $J_A$ is
$\sum A_{ij}\theta_j\partial_{\theta_i}$. Indeed the top
coordinate volume is invariant and the complementary two-forms
give exactly the negative action on the fermions. The action on
the generating form extends by the same rule on $\eta$. In the
coefficient pairing its adjoint is
$$
 T_A=\sum_{ij} A_{ij}
   (\theta_i\partial_{\theta_j}+\eta_i\partial_{\eta_j}).
$$
This preserves closedness. The single-graviton identity and the
secondary test give the cochain equality
$\{J_A,O_\Psi\}_{\mathcal I}=O_{T_A\Psi}$.

For the current itself, introduce the closed forms
$$
 F_{ij}=\sum_{k,l}\epsilon_{jkl}\theta_k\eta_l\eta_i .
$$
Their sum along the diagonal vanishes. In the term linear in
$\theta$ of the quadratic generating form, the coefficient of
$\operatorname{Tr}(\gamma^i\beta_j)$ is $2F_{ij}$.
Their Gram matrix is
$3\delta_{ia}\delta_{jb}-\delta_{ij}\delta_{ab}$ at $ij,ab$.
Thus with $F_A=\sum A_{ij}F_{ij}$ one has
$O_{F_A}=6\tau J_A$. This also proves that the current is a genuine
single graviton. All these cochains are closed by the
[single-graviton identity](../../../../sources/LLC_main.tex#L4119).

The corresponding Laurent mode in the
[linear state convention](../../NOTE.md#2-bulk-single-particle-states-drv-chk-at-t0) is
$$
 L_\Psi=\Psi(\xi_w,\partial_w)\,U P,\qquad
 P=\xi_{z_1}\xi_{z_2},\quad
 U=-2|w|^{-6}\iota_{\bar E}d^3\bar w,\quad
 \bar E=\sum_i\bar w_i\partial_{\bar w_i}.
$$
The holomorphic derivatives of $U$ correspond to $\eta^\alpha$
because differentiating the reciprocal Laurent monomial gives
$(-1)^{|\alpha|}\alpha!$ times the higher pole. The minimal
polyvector rank limit four is respected. The divergence
$\Delta=\sum\partial_x\partial_{\xi_x}$ acts by $d$, and the
flux bracket with $UP$ vanishes. At fixed flux $N$ the full
differential is
$$
 D=\bar\partial+t\Delta+N\{UP,-\}.
$$
Hence $D L_\Psi=0$. The normal classes at $p\ge2$ survive this
differential. In fact reduce a proposed primitive modulo $t$.
In normal degree two only a regular degree-zero primitive can add
a flux term beyond the Dolbeault boundary. Its coefficient is
holomorphic and extends across the missing normal origin.
The bracket differentiates the angular form at most once and
multiplying by a regular coefficient can only lower its Laurent
pole orders. It cannot give a nonzero homogeneous pole of degree
$p\ge2$ in the derivative variables.

## From a current to its regular symmetry

We specify the distinction between a current acting as a
symmetry and its state. On the eight-dimensional current sector
contract the normal volume by the rule
$$
 \theta_k\eta_l\eta_i\longmapsto
 \sum_a (\epsilon_{akl}w_a\partial_{w_i}
                 +\epsilon_{aki}w_a\partial_{w_l}).
$$
The image of $F_{ij}$ is
$3w_j\partial_{w_i}-\delta_{ij}\sum_a w_a\partial_{w_a}$.
This is equivariant for the volume-preserving normal linear
transformations. The nonzero equivariant map between the two
adjoint modules is unique up to a scalar by simplicity.
To obtain a Lie action the scalar on $J_A$ is fixed. Indeed
$A\mapsto (Aw)\cdot\partial_w$ reverses the ordinary matrix
bracket, so the nonzero Lie map must have the minus sign and unit
coefficient. Equivalently use the displayed volume map times
$-2\tau$ on $F_A/(6\tau)$. This fixes the comparison by the
current algebra, independently of any test state. It uses the
identification of the nontrivial flavour symmetry with normal
linear transformations. No two-state product of Laurent modes
has been used.

The identification on state labels can be checked on the brane
resolution itself. With exterior multiplication $e_j\wedge$ and
contraction $\iota_i$, the operator
$$
 V_A-\sum_{ij} A_{ij} e_j\wedge\iota_i
$$
commutes with the Koszul differential $\sum_i w_i\iota_i$,
since $[e_j\wedge\iota_i,\iota_k]=-\delta_{jk}\iota_i$.
On the contraction generators $\theta_j=\iota_j$ it acts
by $\sum_i A_{ij}\theta_i$. Hence it preserves the ordered trace
by tracelessness and induces exactly $T_A$ on differential forms.
This is the action on state labels. On the generating expression
one uses the factorial adjoint as in the preceding calculation.

On the puncture put
$$
 W_A=\sum_{ij}A_{ij}\bar w_i\partial_{\bar w_j},\qquad
 b_A=\iota_{W_A}U,\qquad
 \widehat V_A=V_A-N b_A P .
$$
The differential form $U$ is invariant under $V_A+W_A$ since
this preserves $|w|^2$, the barred radial field and the barred
volume. Hence $V_A U=-\bar\partial b_A$ by Cartan's identity.
The Schouten convention is $\{V,f\}=V(f)$. Thus
$\{UP,V_A\}=+\bar\partial b_A P$. The two terms of
$\widehat V_A$ have zero divergence. Two occurrences of $P$
in a bracket vanish here since at most one vector is removed.
This proves $D\widehat V_A=0$. The bracket of two lifts satisfies
$$
 \{\widehat V_A,\widehat V_B\}
  =\widehat V_{[A,B]}+N D((\iota_{W_A}\iota_{W_B}U)P).
$$
Indeed $V_B b_A-V_A b_B+b_{[A,B]}$ is
$\bar\partial(\iota_{W_A}\iota_{W_B}U)$ by the same Cartan identity.

The regular part acts on both $\partial_{w_j}$ and $\xi_{w_j}$
by the $j$-th column of $A$. Its action on $U$ is the exact
correction just computed. Thus for homogeneous $\theta$-degree $l$
$$
 \boxed{\displaystyle
 \{\widehat V_A,L_\Psi\}
  =L_{T_A\Psi}+(-1)^{l+1}
       D\big(\Psi(\xi_w,\partial_w)b_A P\big) .}
$$
Here $\Psi(\xi_w,\partial_w)$ acts on the coefficient $b_A$.
Moving $\bar\partial$ past the $l$ odd vectors gives the indicated
sign. Closedness of $\Psi$ kills the divergence of the primitive,
and the flux bracket again vanishes. The response thus agrees
with the secondary action, including its normalization, on these
linear labels at every flux.

## Higher orders and a nonzero test

For the unmarked cyclic bulk operation use the
[degree hypotheses](README.md#degree-and-symmetry-hypotheses)
with the two displayed lifts as inputs and a third slot testing
the output. A primary output of rank $2+l$ and form degree two
comes from the Euler derivative of rank $3+l$ and form degree
two before the final divergence. The complementary test therefore
has rank $2-l$ and form degree three, of total degree $5-l$.
The three slots require at least
$$
 1+(4+l)+(5-l)=10 .
$$
The flux part of the symmetry lift raises this by two.
At genus $g$ with $b$ explicit fluxes the available degree is
$10-4g-2b$. Therefore every positive-order graph vanishes in this
output sector, even allowing the homogeneous internal descendant
choices of the degree bound. The extra explicit term of the lift
has already been seen to vanish by the repeated $P$. This test
is at the primary output on the specified lifts. It imposes no
condition on an independently corrected map of operators.

For example take $A=E_{21}$ and $\Psi=\eta_1^2/2$. On the D3 side,
$$
 \left\{\frac{\operatorname{Tr}(\gamma^2\beta_1)}{\tau},
              \operatorname{Tr}((\gamma^1)^2)\right\}_{\mathcal I}
  =2\operatorname{Tr}(\gamma^1\gamma^2).
$$
The regular vector $-w_1\partial_{w_2}$ sends
$\partial_{w_1}^2 U P/2$ to $\partial_{w_1}\partial_{w_2} UP$
modulo the explicit boundary. The right side survives in every
rank $N\ge2$. Set both scalar matrices to
$\operatorname{diag}(1,-1,0,\ldots)$ and all other letters and
all jets to zero. The value is four and every classical boundary
vanishes there because the odd diagonal superfield squares to zero.
A formal quantum boundary would have a classical boundary as its
constant term.

If instead the current slot were its **bare Laurent state**, the
classical Taylor bracket would vanish by normal degree and by the
two tangent bivectors. This conflicts already with the preceding
protected example. The regular symmetry comparison gives no
prescription for a general composite source and does not turn
the charged [one-handle result](../README.md) into an unmarked
two-point amplitude.

The [higher-degree test](higher.md) shows exactly where the same
regular symmetry prescription fails on another protected family.

## Checks

[Symbolic replay](protected.py) · [Receipt](protected.json)

~~~sh
python -B protected.py | cmp - protected.json
~~~

The replay checks all 81 current Gram and volume contractions, the
64 angular brackets in a basis of the traceless matrices, the
factorial adjoints and commutation with the exterior differential
through degree eight, and 48 direct exterior tests on two spokes
and the direct edge.
