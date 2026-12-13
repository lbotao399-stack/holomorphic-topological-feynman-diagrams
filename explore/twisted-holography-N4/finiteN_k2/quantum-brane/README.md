# The gauged quantum differential on the relative meson complex

The [ghost contact](../../quantum_bulk_effects/branes/AUXILIARY_GAUGE_TERM.md) forces a correction to the ordinary auxiliary gauge action. In the absolute heat prescription of [Li–Liu–Chang](../../../../sources/LLC_main.tex#L3969) we determine it in every order. It acts on the original trace and meson chains, including both types of antifield, and commutes with stabilization after taking the relative quotient. In the range of the [classical comparison](../determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range), Berezin integration is a quantum quasi-isomorphism. In particular the rank-two level-24 threshold class lifts **with all four quantum corrections** for two or more flavours.

At one flavour the [quantum charge classification](persistence/README.md) determines which of the 1,995 charges through level 24 are isomorphisms. Two independent corrections to the prescribed threshold lift have identically zero image. At every rank at least two and every positive number of flavours, [injectivity fails at every level from onset](persistence/axes.md). See the [independent character and minor calculation](../../../../notes/reviews/2026-12-13-persistence.md).

This constructs a quantization of the gauged auxiliary complex using the absolute boundary supercharge as input. An independent derivation from a bulk brane action, or a choice among extensions of a differential known only on physical invariants, would require additional information.

## Extracting the contact

Use the Taylor coefficients of the odd matrix superfield $C$ in the [original convention](../../../../code/holography/bg_words.py), so $Q_0 C=C^2$. Write $c=c^A t_A$ for its constant coefficient, in a basis $t_A$ of the matrix algebra. This absorbs the factor $ig$ of the [component convention](../../../../sources/LLC_main.tex#L4771). Other letters include all positive jets of the ghost. Let $L_A$ act on each of these other letters $X$ by $[t_A,X]$. All differentiations of odd variables act on the left. Write $q$ for the terms of the absolute differential $Q$ that neither contain nor differentiate $c$.

We use the absolute rooted local operation. Its square vanishes on all polynomials before taking invariants. To specify the input to this statement, in the [one-insertion quadratic identity](../../../../sources/LLC_main.tex#L2731) the distinguished local polynomial can have free colour indices. The identity sums insertions into that polynomial and interaction-only collapses. The former give $Q^2$ with the two factorials from the binomial coefficient. The latter vanish here. In fact tree collisions give the Jacobi identity. In any interaction-only contact of positive loop number the odd supercoordinate deltas around a cycle have product zero. To see this, take the deltas on a spanning tree first. The two ends of every additional edge then have equal odd coordinates. No interaction differentiates an odd coordinate. This specializes the cited local bracket identity to the absolute action, without invoking any physical cohomology comparison for gauge-variant inputs.

The [full fan](../../../../sources/LLC_main.tex#L3972) differentiates both output superfields in the holomorphic directions at every positive order. It never produces $c$. Consuming $c^A$ uses the entire odd volume element of a spoke. A second such consumption is zero. Consequently there are even operators $F^A$ independent of $c$ such that
$$
 Q=(c^2)^A\partial_{c^A}+c^A L_A+q+F^A\partial_{c^A}.               \tag{1}
$$
Here $F^A$ has positive loop order. Its coefficient in order $n$ acts by summing the $n+1$ choices of a constant ghost spoke in the original fan. Every other spoke must differentiate a jet of the top coefficient of $C$ and both outputs must be differentiated ghost letters. Equivalently, on any $c$-free polynomial $v$, take the $c$-free coefficient of $Q(c^A v)$.

It follows that the operators $F^A$ commute pairwise since their derivatives never hit each other's outputs. The terms independent of $c$ in $Q^2 v$ and $Q^2(c^A v)$ give respectively
$$
 q^2=-F^A L_A,\qquad [q,F^A]=0.                                   \tag{2}
$$
In the second identity the two contributions are $qF^A v$ and $-F^A qv$. The terms quadratic in $c$ cannot contribute. Thus using $q$ on the physical letters of a meson can fail even when the whole meson is invariant.

## The auxiliary Hamiltonian and the two squares

Use the [original endpoints](../../../../code/holography/bg_complex.py), odd $\psi,\bar\psi$ and even $u,\bar u$, the two latter of ghost number $-1$. The flavour index runs from $1$ to $k$. Write $L_A^{\rm aux}$ for the action of $t_A$ on columns and of $-t_A$ on the right of rows. For the auxiliary Batalin–Vilkovisky differential and the odd multiplication operator put
$$
 \Delta=\sum_r\left(\partial_{\bar\psi_r}\partial_{u_r}
                    +\partial_{\bar u_r}\partial_{\psi_r}\right),
 \qquad
 J_A=\sum_r(\bar u_r t_A\psi_r-\bar\psi_r t_A u_r).
$$
Matrix indices in each pair of derivatives are contracted. Both traces in $\Delta J_A$ cancel. The cross terms of the graded commutator with multiplication by $J_A$ send $\psi,u$ to $-t_A\psi,-t_Au$ and $\bar\psi,\bar u$ to $\bar\psi t_A,\bar u t_A$. Hence
$$
 [\Delta,J_A]=-L_A^{\rm aux}.
$$

**Theorem.** The corrected absolute operator and its restriction to constant-ghost-free joint invariants are
$$
 \widehat Q=Q+\Delta+c^A L_A^{\rm aux}+J_A F^A,\qquad
 \boxed{D=q+\Delta+J_A F^A}.                                      \tag{3}
$$
They both square to zero. The sign is fixed by cancellation with the actual cross-contraction.

**Proof.** The square of $Q+\Delta+c^A L_A^{\rm aux}$ is $F^A L_A^{\rm aux}$. Indeed $Q_0 c=c^2$ cancels the two successive auxiliary actions, the endpoint pairing is invariant, and the remaining anticommutator comes from $F^A\partial_{c^A}$. The square of $J_A F^A$ vanishes by odd multiplication and the pairwise commutations. The total gauge action commutes with this contracted expression by covariance, and $q$ commutes with each $F^A$. The only new term in the square is therefore $[\Delta,J_A]F^A=-L_A^{\rm aux}F^A$. This also gives the separate relative check
$$
 D^2=-F^A(L_A+L_A^{\rm aux})=0
$$
on joint invariants. In particular at order one $[Q_0+\Delta+c^A L_A^{\rm aux},J_B F_1^B]$ cancels the full gauge cross term, including the one on the field strength times a fundamental endpoint. Here $F_1^B$ denotes the one-loop coefficient. The [independent proof](../../../../notes/reviews/2026-12-13-quantum-brane.md) realizes the same correction by conjugation. $\square$

## Descent before imposing physical trace identities

Use (3) first on free products of traces and mesons, with a formal value for the empty trace. In $q$ and $J_A F^A$ take the original matrix index contractions, using the trace-dual basis. Cutting and reconnecting matrix lines gives traces and the four kinds of meson. For the correction the open generator index is paired with the new endpoint factor. Central parts of a spoke vanish by the commutator. This construction uses no finite-rank trace reduction.

Every fixed coefficient is a polynomial in the empty trace. The identities checked with matrix entries hold in this free presentation. Indeed polarize the physical slots and all endpoint occurrences with independent labels first. For colour dimension at least the number of contracted pairs, assign distinct indices to the pairs of any desired matching. The corresponding entry monomial separates this matching from every other one. Restoring repeated labels takes signed permutation invariants over the rationals, preserving the independence modulo graded symmetries. Thus each identity holds at arbitrarily large ranks and hence polynomially, including at the prescribed value $N$ of the empty trace. This argument is made **before** imposing the flavour character.

In the relative presentation remove the empty one- and two-antifield mesons and take coinvariants of their actions with the two Berezinian characters. The old $Q_0+\Delta$ descends by the original relative equations. Every extra physical operator uses no endpoint derivative. The new multiplication factor commutes with the even flavour actions since its two types of endpoints pair within their respective flavour groups. The action generated by $\bar u_a u_d$ turns the two terms of $J_A$ into opposite copies of $\bar u_a t_A u_d$ with the corresponding flavour indices. All scalar characters commute. Multiples of the removed empty generators remain multiples. This proves descent of every coefficient on the actual quotient.

Berezin integration sets antifields to zero and integrates the odd endpoints in the original orientation. It kills the correction and $\Delta$, the latter by Berezin integration by parts. It intertwines the remaining terms with the physical $q$. In particular it gives the same integration map at every order.

**Stabilization.** In the [full coinvariant presentation](../determinant-sector/general-flavour-endpoint/recovered_comparison.md#11-the-original-inter-flavour-stabilization) multiply by $m^N$ with $m=\bar\psi\psi$ of a new flavour. The classical terms commute with this map and so do the purely physical fans. The difference in the correction on an old chain $v$ is
$$
 m^N(\bar u t_A\psi-\bar\psi t_Au)F^A v .
$$
Apply the new empty two-antifield action to $m^N(\bar\psi t_A\psi)F^A v$. Hitting $m$ produces only removed empty generators. Hitting the next factor gives exactly the displayed difference, while the last factor has no new endpoint. Thus stabilization intertwines (3) in the relative quotient with the same unnormalized Berezin multiplier $N!$.

## Quantum comparison with the physical complex

The physical colour rank is $N$. For a monomial let $w_i$ count occurrences of the $i$th odd coordinate and $p_1,p_2$ count Taylor derivatives in the two holomorphic directions. Fix the six integers $w_i+p_j$. Both quantum terms of order $n$ lower each $w_i$ by $n$ and increase each $p_j$ by $n$. For the contact this follows directly from the top-spoke description. For the ordinary fan it follows by balancing the three odd integrations against the spoke derivatives, and from the two sets of $n$ paired holomorphic derivatives. The extra displaced derivatives redistribute the input jets. In particular the decrease in the total odd weight is exactly $3n$. The loop variable $\hbar$ has ghost number $-2$ in the convention in which a letter has ghost number one minus its odd weight.

**Comparison theorem.** Suppose that the maximum physical letter number in this collection of charge sectors is strictly below
$$
 (k+1)(N+k+1).
$$
Then integration from the relative meson complex with differential (3) to physical invariant polynomials with differential $q$ induces an isomorphism of cohomology. It holds over $\mathbb Q[\hbar]$ in rational fan units and over $\mathbb Q[[\hbar]]$. It also holds at a fixed numerical loop parameter over a characteristic-zero field with the grading reduced to parity.

**Proof.** Filter by increasing total odd weight. There are finitely many steps, and every positive-order operation strictly decreases this weight. The graded comparison is the classical $Q_0+\Delta$ comparison on each separate charge, proved in [Section 10 of the arbitrary-flavour theorem](../determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range). Extension of scalars from rational vector spaces is exact. The graded mapping cone is acyclic, hence so is the filtered cone by finite induction. $\square$

Here is a finite formula giving **the prescribed chain** as image, including choices of quantum representative. At each charge let $s$ be a linear section of normalized integration. For example express an invariant as a sum of traces by polarization and matrix index contractions, choose a linear lift of the resulting trace relations, then multiply by $(\det m)^N$ for the full matrix of empty mesons. Normalize the integral by $\prod_{j=0}^{k-1}(N+j)!/j!$. The integration kernel for $D_0=Q_0+\Delta$ is acyclic by surjectivity and the classical comparison. Choose a rational contracting homotopy $h$ on this kernel at each charge, so $D_0h+hD_0=1$ there. Such a choice can be made by choosing preimages of a basis of boundaries and sending those preimages to zero. For any physical cycle $v$ the element $Dsv$ lies in the integration kernel. With $T=D-D_0$, a closed preimage is
$$
 sv-h\sum_{j\ge0}(-Th)^j Dsv .                                   \tag{4}
$$
In fact $D(1+Th)=(1+Th)D_0$ on the kernel by $D^2=0$ and the contraction. Hence $(1+Th)^{-1}Dsv$ is $D_0$-closed, and differentiating its $h$-primitive gives $Dsv$. All sums terminate by the odd weight. This construction uses the full relative chain space and keeps the original representative after integration.

At rank two use the [rational threshold cycle](../threshold-quantum/REPORT.md) in the traceless variables, with the central part decoupled. Its five sets of weights have
$$
 (w_1,w_2,w_3;p_1,p_2)=(4-r,4-r,4-r;r,r),\qquad 0\le r\le4 .
$$
Each physical letter costs at least one unit of $\sum_i w_i+p_1+p_2=12-r$. Thus $12<15$ suffices already for $k=2$. Formula (4) has at most five terms in its sum and gives a quantum lift through order four. It cannot be a boundary since its image is not. The lifting theorem uses the [existing boundary coefficients](../threshold-quantum/s6_exact_lift.json) of supports $2122,4391,1397,19$. It gives no conclusion about a one-flavour quantum lift at these charges.

## A nonzero contact in each order

For an explicit coefficient use the [Taylor moment and colour conventions](../threshold-quantum/qn.py) with rational weights $(-2)^{n-1}$. In the rank-two basis $H=\operatorname{diag}(1,-1)$, $E=E_{12}$ and $F=E_{21}$, let $b^H$ be the $H$ coordinate of the top Taylor letter and $c^E_{n,0},c^F_{0,n}$ the indicated ghost jets **as Taylor coefficients**. The coefficient of the ordered product $c^E_{n,0}c^F_{0,n}$ in $F^H_n((b^H)^n)$ is
$$
 \boxed{(-2)^n}.
$$
Indeed the dual $H/2$ acts by $1,-1$ on the two root spaces. In the indicated root order the nested commutator trace is one. Reversing it gives $(-1)^{n+1}$, compensated by $(-1)^n$ from the antisymmetric spinor pairing and $-1$ from the odd output order. The basic fan moment is $1/((n!)^3(n+1))$. The two extremal derivatives give $(n!)^2$ and the assignments give $(n+1)!$. In the repository left-derivative convention the top letter has sign $+1$ and the constant ghost has sign $-1$. Thus the two orders sum to $-2$ before multiplying by the rational weight. This is an identity of operators before the empty-mode quotient. The [independent meson computation](../../../../notes/reviews/2026-12-13-quantum-brane.md) detects nonzero curvature in the relative problem itself.

Run `python3 -B fan.py` in this directory. The [receipt](fan.json) includes all nonzero horizontal tests. Restoring the missing ghost in the existing Taylor evaluator gives the following exact checks.

| Order | Absolute squares | Monomials in summands before summing the square | Inputs with nonzero horizontal square | Monomials cancelled by the curvature term |
|---:|---:|---:|---:|---:|
| 0 | 60 | 0 | 0 | 0 |
| 1 | 60 | 16,496 | 45 | 246 |
| 2 | 24 | 4,224 | 6 | 45 |
| 3 | 9 | 976 | 3 | 16 |

The test also replays the two extremal spinor terms through order fifteen, using the entire fan polynomial through order three. The all-order assertion follows from (1)–(3) and the moment formula.

## The sharp endpoint

The [first quantum kernel](onset.md) is at exactly twice the auxiliary letter threshold in physical level. At rank two the complete rectangular kernel survives at every flavour number. The proof tests all possible incoming classes and distinguishes the kernel on cohomology from cohomology of the kernel.
