# The exceptional pair through order five

The [constant rank-five disk](top.md) extends for every exchange-even sextic. The [closed descendants](descendants.md) include a family on all negative diagonals, with a [ten-gauge disk of value 50](descent.md#a-ten-gauge-measurement) at level two in the stated trace convention.

The [six higher primitive disks](higher/) coexist through order five, including their mixed terms. This gives a [necessary and sufficient condition](higher/README.md#criterion-for-all-ordered-trace-disks) for the ordered trace family. The [smallest nontrivial representation](higher/trace.md) has dimension 8091. [All seven primitive Fourier series](higher/series.md).

At [order five](order5.md) the two integrated differential ranks are $3,67$ in a space of dimension 70. The [colour calculation](fifth.md) proves the reduction to these currents. [Two mixed hexagons](measure.md) fix the pure gravitational quintic in the chosen mixed representative. With the strict interval vertices they reproduce the eleven-dimensional bulk coupling independently of the downstairs normalization.

At [order four](ward4.md) the obstruction space has dimension four. A fifth-order identity forces the four graph coefficients to vanish. The seven-trivector interval coupling stays fixed. [Colour tensors through length thirteen](fourth.md), [direct trace separation](fourth.md#restriction-to-sixteen-dimensional-rotations), [integrated dimensions](current4.log) and [Ward determinant](ward4.log).

The [third-order equation](third.md) has a local solution with the five-trivector coupling from the interval and the mixed gauge and gravity coefficient. The [three-column theorem](three.md) gives a single extra class at length fifteen, while the required interaction has length nine. [Independent character and minor checks](review/AUDIT.md). The explicit lower terms are given below.

The [level-two disk test](octic/) separates the primitive octic from those mixed terms. Precisely the products of quadratics extend past order two. [Two ten-gauge measurements](octic/waves.md) extract the forbidden coefficient on each factor. For [heterotic index colours](octic/index.md) this coefficient is $E_4$.

## Order two

Take the odd gauge field $A$ of $\mathfrak e_8\oplus\mathfrak e_8$, the divergence-free vector $\mu$ and the divergence-free trivector $\eta$ on flat $\mathbb C^5$. Use the [primary grading](../../taxonomy/10d-order-three/exchange/primary/recursion.md#order-of-a-contact), the heat contacts, the holomorphic divergence on the closed edge and the [Hamiltonian convention](../README.md#signed-primary-bv-sewing) $Q_0 A=+A^2$. The integrated local master equation has a solution through order two with the ordinary gauge cubic and Lie action. The vector cubic paired with the trivector has tensor $\eta\mu^2/2$ at unit closed kernel and its coefficient scales inversely with the kernel. In particular the two-loop theta graphs with exceptional colour do not eliminate the second solution of the [six-field test](../gravity/classification.md).

On factor $i$ use $B_i=\operatorname{Tr}_{\rm ad}/30$ and let $B=B_1+B_2$. If $X$ is a gauge argument, write $a_i=B_i(X,X)/2$. The first disk linear in the trivector uses the polarization of
$$
              F_4(X)=a_1^2-a_1a_2+a_2^2 .
$$
Indeed $\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^6)=30(a_1^3+a_2^3)=15B(X,X)F_4(X)$. For the two-form $b=B_\eta$ dual to the trivector, let $\lambda$ be the coefficient of its two-gauge variation and $\kappa$ the ordered four-gauge disk coefficient in [the tree convention](tree.md). In reduced units $\lambda\kappa=1/2$. Each physical loop restores $-1/(2\pi i)^5$.

In addition to the standard closed cubic, the order-two interaction is the following sum. Use the three alternating seven-input tensors $P_i^{(j)}$ and the one-trivector tensor $H$ in [the colour and momentum table](eight.md#three-seven-gauge-preimages). Write $d$ for holomorphic exterior differentiation, $D_i=B_i(dA\wedge dA)/2$, $P=D_1+D_2$, $R=D_1-D_2$, and $U_D$ for the odd vector dual to $b\wedge D$ by volume. The first line gives polarized cochains and the last line a polynomial functional.
$$
\begin{aligned}
 &\sum_{\substack{i=1,2\\\mathrm{simple\ factors}}}
  \left(-\frac{P_i^{(1)}}{9216}
        -\frac{5P_i^{(2)}}{995328}
        +\frac{41P_i^{(3)}}{2488320}\right)
       -\frac{H}{34560\lambda}\\
 &\qquad+\frac{\kappa^2}{23040\lambda}
          \int\left[b(U_P,U_P)+15b(U_R,U_R)\right].
\end{aligned}
$$

The [eleven-dimensional interval](../../sugra-11d-qme/walls/slab.md) determines the last line independently. [The whole response](../../sugra-11d-qme/walls/chains.md) at four gauge inputs ends at seventeen trivectors. The [six-gauge Ward identity](../../sugra-11d-qme/walls/ward.md) holds at every order.

## Exhaustion of the contacts

Count the lengths of $A,\eta,\mu$ as $1,1,3$ and their weights before holomorphic derivatives as $0,2,4$. The obstruction at order $n$ has length $2n+4$ and weight $5n$. At order zero use Jacobi. At order one the tree equations with one closed field are gauge invariance and the cyclic multiderivation identity. For the latter, varying a differentiated input gives the bracket with $A$ and varying the spectator gives $A^2$. Moving one derivative off a differentiated slot by parts gives the remaining spectator term, with no derivative of the closed form. The six-gauge cancellation is the [disk product](tree.md).

At order two the number of external fields is $8-2u$ for $u$ external vectors. Every loop graph has at least $2L+4$ external fields for $L$ loops since there are $4L+2$ vertices and $5L+1$ edges. For a tree the two valences sum to the number of external fields plus two. In this solution only the following projections can contribute.

| External slots | Contact and cancellation |
|---|---|
| $A^8$ | [Four thetas, mixed hexagon and two tree variations](eight.md). The [five probes](eight.log) separate the full one-factor positive tensor space. |
| $\eta A^7$ | [Hexagon and gauge variation](tree.md#one-external-trivector). The identity $d_{\rm CE}H=-6W$ holds on [all 210 coefficients](signed.log). |
| $\eta^2 A^6$ | [Open sewing of the two quartics](tree.md#two-external-trivectors) and $\delta b=\lambda P$ on the last line of the interaction. |
| $\eta^3 A^5$ | Gauge variation of the last line, zero by invariance of each $D_i$. |
| $\mu A^5$ | [Cyclic sum](tree.md#vector-projections-at-this-order) and gauge invariance. |
| $\mu\eta A^4$ | Lie derivative of the integrated first disk. |
| $\mu^2 A^2$ | Commutator of two Lie derivatives on functions. |
| $\mu^2\eta A$ | No invariant linear gauge tensor. |

For clarity, the bracket of the closed cubic with itself would have three vectors, one trivector and weight fifteen, at order three. At order two only its sewing to a first disk occurs. With eight external slots a two-loop cubic graph cannot leave any trivector when no vector survives. For the one-loop graph the sole quintic is $\eta A^4$ and thus at most one trivector survives. The two-quintic tree uses an open edge. The cubic-septic trees are the two variations in the table. With six external slots a cubic wheel cannot leave a trivector alongside one vector, since each cubic with a trivector has two vectors. The trees use one cubic and the quintic. With four external slots the trees use two cubics. These counts use that each closed edge removes exactly one field of each closed type.

[The Cartan test](tree.md#a-test-forcing-a-nonzero-correction) forces a nonzero three-trivector interaction even allowing other local representatives. In the exchange-invariant complex with all gauge slots differentiated, [the two-column calculation](columns.md) proves that the length-seven and length-eight cohomologies both vanish at this weight. Thus for fixed first couplings this correction is unique modulo $Q_0+\delta$ in that complex. The calculation uses only these two closed fields. The [marked variation](top.md) and [relative lift](descendants.md) extend the specified data. The full higher equation above order five is open.

## Replay

Use a C++17 compiler and install the repository package with NumPy, SymPy and python-flint, then run `./replay.sh` in this directory.
