# Lifting the exceptional solution to closed descendants

Use the type I projection of [Costello–Li (76)](https://arxiv.org/pdf/1905.09269#page=32) on flat $\mathbb C^5$ with gauge algebra $\mathfrak e_8\oplus\mathfrak e_8$. The closed field $B_{r,\ell}$ is the form dual by volume to a polyvector of rank $k=5-r$ and level $\ell\ge0$, with $k+\ell$ odd. Its weight is $r$ and length $r-1-2\ell$. On each diagonal $s=r-\ell$ this retains all its components. The primary vector, trivector and constant rank-five field occur at $s=4,2,0$.

**The local integrated solution through order five extends to these fields.** It retains the [exceptional terms](order5.md), any exchange-symmetric [top sextic](top.md), and the [mixed trace disks](descent.md) with independent coefficients for every $s<0$. The proof applies through any order for which the underlying two-primary solution is known. For $s<0$ the choice of first disks matters. The [higher primitive calculation](higher/README.md#criterion-for-all-ordered-trace-disks) classifies the ordered trace choices through fifth order. Precisely the two primitive octic coefficients must vanish.

## First disks

Use the ordered [one-disk operations](../../taxonomy/10d-order-three/exchange/primary/onedisk.md) including the closed momentum, with the spectator and cyclic denominator. Each representation $\rho$ used in the trace satisfies $\rho(A^2)=\rho(A)^2$ for odd $A$ because this product is half the graded bracket. Thus the identity merging neighbouring letters applies before evaluating the trace, with no need for the gauge algebra to equal a full matrix algebra. On each diagonal use the same linear combination of representations throughout. Each representation below is orthogonal, so the [reversal sign](../orthogonal/descendants.md#reversal-of-the-one-disk-operation) is the required one.

In the spectator-first convention with $Q_0 c=-c^2$ the ordered coefficients obey $d_{k-1,\ell+1}=-d_{k,\ell}$. The substitution $c=-A$ multiplies a disk by $(-1)^{k+2\ell+1}$. Thus with $Q_0 A=A^2$ the spectator-first coefficients agree on adjacent entries. With the closed coefficient first, moving its parity $k$ past the spectator instead gives a minus on adjacent entries. This last convention is used for the [ten-gauge measurement](descent.md#a-ten-gauge-measurement).

Write $V_i$ for the adjoint of factor $i$ and $X_i$ for a colour in that representation. Use the two traces on $V_1,V_2$ and the trace on $V_1\otimes V_2$ with $248$ times the two single traces subtracted. On the tensor product the action is $X_1\otimes1+1\otimes X_2$. In the [quadratic normalization](README.md#order-two) the symmetric tensors evaluated on equal colours are

| Degree | Sum of single traces | Subtracted tensor trace |
|---:|---|---|
| 2 | $60(a_1+a_2)$ | 0 |
| 4 | $36(a_1^2+a_2^2)$ | $6\cdot60^2 a_1a_2$ |
| 6 | $30(a_1^3+a_2^3)$ | $15\cdot36\cdot60(a_1^2a_2+a_1a_2^2)$ |

The entries follow by the binomial theorem and the three [adjoint moments](measure.md#two-mixed-experiments). Thus the kinetic form uses the first entry divided by 30. The exceptional quartic uses the first degree-four entry divided by 36 minus the second divided by $21600$. The two degree-six entries span the exchange-even sextics. These are colour identities, keeping the cyclic, exterior and disk factors of the original vertices. At $s<0$ choose the subtracted tensor trace starting at $k=5$, $\ell=-s$. Only level zero enters a closed edge, so the annulus equation remains exactly [the measured one](tree.md).

## Restriction at finite colour

In addition to $Q_0$ keep the free variation and the two level-zero variations
$$
 \begin{aligned}
 Q_{\rm free} B_{r,\ell}&=-d B_{r-1,\ell-1}\qquad (r,\ell>0),\\
 \delta B_{2,0}&=\lambda P,\qquad
 \delta B_{4,0}=\tau(P^2+3R^2).
 \end{aligned}
$$
Other variations on these generators are zero. The currents are those of [the top calculation](top.md#the-sextic). A divergence correction on a first disk contributes a second divergence on its sewn flag and vanishes. Both currents are closed. Thus the sum of the three operations squares to zero and raises length by one at fixed weight. The free variation is compatible with contacts because internal closed lines have level zero and are divergence-free at both ends.

Restrict positive diagonals to their closed level-zero forms. On each nonpositive diagonal keep just the holomorphically constant $B_{0,-s}$, killing all other entries. This is a map of complexes, and restriction commutes with every graph. In particular it retains a different constant for every nonpositive diagonal. Simply deleting all positive levels would miss these constants.

Allow unrestricted open jets on both sides of restriction. At a point first fix the closed count and use $Q_{\rm free}+Q_0$. On linear coefficients of one closed field the free complex down a diagonal is the momentum Koszul complex in exterior degrees $5,\ldots,\max(0,s)$. Indeed inserting $d$ in the field contracts one index against momentum on coefficients. Exactness of the polynomial Koszul resolution leaves the $s$th syzygy for $s>0$, and just the residue field in degree zero otherwise. These are precisely the linear coefficients on restriction. Tensoring with the identical open complex gives a quasi-isomorphism. Ordering the closed slots and then taking graded symmetric powers preserves it. Finally $\delta$ lowers the number of closed fields by one, so the comparison persists for the full leading differential. No free-trace calculation of exceptional gauge cohomology enters this argument.

At fixed weight $w$ and length $t$ there are at most 496 undifferentiated gauge letters, since they are odd. There are at most $w$ other positive-weight letters, each of length at most four. Consequently the sum of the absolute values of all negative lengths is at most $496+4w-t$. This bounds the levels and the number of zero-weight closed slots as well. For instance a constant rank-five disk with $1+2\ell>496$ undifferentiated letters is identically zero. The parameters on the diagonals need not be independent as evaluated interactions. In particular these filtrations are finite.

## After integration

As in [the translation comparison](columns.md#passing-to-the-integrated-equation), resolve total momentum with five exterior letters, each of weight one and length minus one. Taking the field differential first gives a quasi-isomorphism of the two total complexes by the point calculation. In the reverse filtration, a single unrestricted factor is free over its own momentum ring and makes the ordered product free over total momentum by a linear change of variables. Exact projections to permutations and invariants preserve vanishing of positive homology. For a product entirely of constrained factors with total form degree $R$ on restriction, the [successive Koszul shifts](../../taxonomy/10d-order-three/exchange/primary/modules.md#freeness-of-the-quotient) put positive homology of index $i$ at weight $i+R\le5$. A constant has shift zero. Above weight five the only row is therefore the ordinary quotient by total derivatives.

It follows that integrated restriction is a quasi-isomorphism above weight five. It is surjective on cochains by right exactness of the quotient, so its kernel is acyclic there. The graph estimate in [the marked calculation](top.md#the-correction-at-higher-orders) uses only contractible flags. In particular $l\le n$ and every loop contact uses lower orders even for vertices with arbitrarily many passive inputs.

At order one the specified disks solve the free and open equation and the annulus. On restriction the [constant-mode constructions](descent.md#an-explicit-primitive) supply all higher interactions through fifth order. At each $n\ge2$ lift that interaction arbitrarily. By the integrated quadratic identity the residual is closed, and by restriction it belongs to the kernel at weight $5n>5$. Subtract a primitive in that kernel. This keeps the prescribed interactions on restriction, including the two-loop gauge terms and the [curvature measurement](measure.md). The argument gives local existence without selecting a unique representative for unrestricted descendants.

Run `./replay.sh` in this directory. The [ordered disk and transgression test](descent.log) and the independent [ten-wave calculation](review/degree5/ten.log) can also be replayed with `python3 -IB descent.py` and `python3 -IB review/degree5/ten.py`.
