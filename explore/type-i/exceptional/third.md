# Third-order master equation on the exceptional pair

On the flat fivefold use the [order-two representative](README.md), with the two primary closed fields, positive gauge jets above the first disks and the exchange symmetry. The integrated heat equation has a local solution through **order three** at all momenta. The order-three interaction is unique modulo the leading differential for those lower vertices. One can keep the [five-trivector interval coupling](../../sugra-11d-qme/walls/chains.md#coefficients), the vector cubic and the two-vector part of the [mixed wall quartic](../../sugra-11d-qme/walls/slab.md#strict-interval-action) simultaneously.

This is an existence argument for the full order-three interaction. The argument fixes the indicated terms without evaluating the ten-gauge primitive coefficient by coefficient. Use the [Hamiltonian sign](tree.md), the ordinary coefficient $1/2$ on $\mu B(A,\partial A)$ and the cubic giving the Lie action on the two-form. If the closed kernel has multiplier $\lambda$ the latter cubic has coefficient $1/(2\lambda)$.

## The three-loop obstruction

For a vertex of order $n$ let $m$ be its number of closed fields and $s$ its number of gauge fields plus twice its number of vectors. Its length is $s+m=2n+3$ and weight $5n$. A contact at this order has length $2n+4$. In a connected contact with $l$ loops and $c$ closed edges one has
$$
 n=\sum_{\substack{i\\\text{vertices}}} n_i+l-c,\qquad
 s=\sum_{\substack{i\\\text{vertices}}}s_i-2(5l+1).
$$
Both follow from the [edge counts](../../taxonomy/10d-order-three/exchange/primary/recursion.md#order-of-a-contact), independently of how the colour tensor is presented. For interactions of count $s_i\ge3$ one has $m_i\le2n_i$ and $l\le n$. Except at order at least two, $m_i\le n_i$.

In a loop graph fix vertex $i$. Among the others let $r$ count vertices with $m_j>n_j$. The induced graph on those vertices and $i$ has at most $l+r$ edges, and every remaining closed edge uses a closed flag at one of the other vertices. Thus $n-n_i\ge 2r-r=r$. For $r=0$ one has the stronger bound $n-n_i\ge l$ since there is no self-edge. Hence every loop uses only lower orders. In a tree the terms linear in the new interaction are the gauge cubic through an open edge and the first disks through a closed edge. These act by $Q_0+\delta$ of [the positive complex](columns.md). The same count works with one obstruction vertex in place of an interaction.

The [integrated quadratic identity](../../../subject/foundations/bv/marked/README.md#order-by-order-anomaly-classes) now gives closedness of the residual contact under $Q_0+\delta$, since the lower equations vanish. The [endpoint derivative argument](../../taxonomy/10d-order-three/exchange/primary/recursion.md#closedness-and-positivity) applies here. Each divergence on a closed edge is a constant-coefficient derivative on a flag. At a collapse it differentiates the surviving product, including every outer spoke. Its square vanishes on an identically constrained flag. The ordinary invariant pairing and alternating signs require no matrix realization of the gauge algebra.

For positivity, the higher vertices of [the explicit solution](README.md) have all gauge fields differentiated. For the [interval response](../../sugra-11d-qme/walls/chains.md) above the first disk, move the outer derivative onto the first current to exhibit two differentiated currents. On a first disk with an internal gauge flag choose it as spectator by integration by parts. With only its closed flag internal, divergence differentiates the spectator. At loop level a bridge vanishes, while an undifferentiated external gauge field on a cubic has two internal edges. At zero external momentum the consecutively oriented edges have identical cycle columns and currents, killing the projective cofactors even with other current words. This proves the individual zero-slot conditions. Replacing positive ideals one at a time after balancing is legitimate at weight fifteen because the [possible positive Koszul homology](columns.md#passing-to-the-integrated-equation) has weight at most five. Thus the contact lies in the complex of [the three-column calculation](three.md).

That calculation gives, at weight fifteen,
$$
                  H^{10}(Q_0+\delta)=H^9(Q_0+\delta)=0 .
$$
The first equality supplies a primitive for the negative contact. The second removes the ambiguity in the primitive modulo boundaries. In particular the [extra invariant at length fifteen](review/AUDIT.md) does not obstruct this equation.

## Keeping the interval interaction

Include the term of degree five in $b$ from the [interval response](../../sugra-11d-qme/walls/chains.md) before solving the remaining equation. It has count four and length nine. The [endpoint Ward proof](../../sugra-11d-qme/walls/ward.md) kills every remaining contact of count at most six. All other order-two terms have count at least six. The residual has count at least seven and hence at most three closed slots at length ten.

The subcomplex of at most three closed slots is preserved by the differential. The [comparison by the mapping cone](three.md#from-the-point-to-the-integrated-equation) still applies with that bound, since its first page is computed separately for each number of closed slots. Its only discrepancy is at length fifteen. In the free current complex each $D_i$ counts two, $B_\mu$ counts two and $b$ counts zero. The total count is even. At length ten with at most three closed slots there can therefore be only zero or two. The differential $\delta$ lowers the number of closed slots by **exactly one**. Each of these two components of a closed contact is separately closed and has an unrestricted current preimage by acyclicity. Its component with one more closed slot is already a preimage. Both use at most three. This argument uses the original currents, before the shift of $B_\mu$.

It follows that the negative residual admits a primitive at length nine with at most three closed slots, hence count at least six. In particular no count-five interaction is needed. This proves compatibility with the fixed response, including the coefficient ratio $63$ at order three.

## The vector cubic measured on a null gauge line

In the sector $\mu^2 A^4$ there are six external fields. The loop term is the mixed cubic hexagon. On a tree the two valences are three and five. The [quintic argument](../gravity/classification.md#graphs-and-local-vertices) leaves the two vector inputs either in a vector cubic or in a quintic $\mu^2\eta A^2$. The latter must sew to a gauge pair by the kinetic form $B=B_1+B_2$.

Use a rotation $T=E_{12}-E_{21}$ in the $\mathfrak{so}_{16}$ root subalgebra and the gauge argument $Z=(T,iT)$ on all four slots. Then the two quadratic root arguments are $-1,1$. In particular
$$
 B(Z,Z)=0,\qquad F_4(Z)=3,\qquad
                 \operatorname{Tr}_{\rm ad}((\operatorname{ad}Z)^4)=72 .
$$
Choose $p_0,\ldots,p_4$ to be the five coordinate covectors and $p_5$ their negative sum. The vector polarizations $e_2,e_1$ on the first two slots give reciprocal product one. The scalar moment is $-1/12$. If $b_2$ is the vector cubic coefficient in [the source ordering](../gravity/wick.md#type-i-comparison), the whole equation on this input is
$$
              -\frac{72}{24}-\frac{6b_2}{2}\,3=0,\qquad
                   \boxed{b_2=-\frac13}.
$$
This uses neither an assumption about the remaining quintic tensor nor an extension to the six-vector equation.

## Keeping the mixed quintic

At $\mu^2\eta A^3$ no lower loop can contribute. A six-cycle would require one cubic with one more vector than trivector and otherwise only gauge cubics. The cubic supplying the external trivector would have to be $\eta\mu^2$ and would have no internal legs. There is no lower tree in this projection either. Thus the $\mu^2\eta A^2$ correction is $Q_0$-closed. In this sector a positive primitive cannot carry one gauge input, since there is no invariant linear form. By [the current comparison](three.md#from-the-point-to-the-integrated-equation) for $Q_0$, the closed coefficient therefore has an actual expression in the jets of one $D_i$, two vectors and $b$, modulo total derivatives. Exchange selects $P=D_1+D_2$.

The [linear wall quintic](../../sugra-11d-qme/walls/slab.md#strict-interval-action) in this sector is also a current expression. Its gauge dependence can be written as $b\wedge P\wedge\operatorname{tr}(J\mu\,\partial J\mu)$ with the coefficient obtained from the displayed quartic there by parts. With $b_2=-1/3$ it solves the $\mu^2 A^4$ equation by the six-field factorization. Hence the difference from the chosen primitive is killed by $\delta b=\lambda P$. The equality holds in the integrated free current complex by the same $Q_0$ comparison at four gauge slots.

For this difference alone use the derivation sending $P$ to $b/\lambda$ and killing the other generators. Its anticommutator with the variation of $b$ counts the two factors $P,b$. Applying half this derivation therefore gives a generator with two trivectors and two vectors. Subtract its full $(Q_0+\delta)$ variation. This sets the desired quintic, and the extra variation of a vector has four gauge slots, two trivectors and one vector. It changes neither the vector cubic nor the count-four terms.

## Checks with different colours

In [mixed.py](mixed.py) the active rotations lie in a five-coordinate block of each $\mathfrak{so}_{16}$. The adjoint of $E_8$ on this block consists of ten rotations, eleven defining representations, 55 singlets and 32 spin representations of dimension four. The spin actions are $\Gamma_i\Gamma_j/2$ on $E_{ij}-E_{ji}$. In an even Clifford word only the scalar part contributes to the trace. The test symmetrizes the noncommuting actions, uses the [direct simplex integration](../gravity/waves.py) and separately sums the fifteen tree pairs and the 24 orders on the remaining four slots.

On the first set of waves the four reduced wheel coefficients at zero, two, four and six vector slots are
$$
                  282,\qquad 77/2,\qquad 5/24,\qquad 3/2 .
$$
The four tree contributions are their negatives. The last two projections check the indicated wall couplings at orders five and seven only, since six external slots with $u$ vectors have length $6+2u=2n+4$. They do not settle those complete equations. [All twelve tests and the null line](mixed.log). Run `./replay.sh` in this directory.
