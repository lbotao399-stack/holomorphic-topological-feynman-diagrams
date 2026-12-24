# Removing the pure evaluation ambiguity in the actual equation

Use the [common lower inputs](../../thirteen.md#wall-identity-and-changes).
Restrict the output to skew matrices, and take the part even under
orthogonal reflection in dimension sixteen. Keep this projection
**after** each whole contraction. In particular a product of two
orientation tensors contributes. The projection commutes with the
pure differential $d=d_g+d_X$, the sum of gauge splitting and
transport, and fixes the metric star $\Phi$.

For the derivative $T_j$ of the wall identity at order $j$, with
$T_1=T$, lift the reflected pure output of the following sum to a
formal trace cochain $W$:
$$
             TH_{12}+T_2 H_{11}+T_3 H_{10}+T_4 H_9 .
$$
The $H_i$ are the actual wall defects. Lift the same part of $H_{13}$
to $\widetilde H$. Such lifts exist before taking momentum relations.
Indeed the metric first fundamental theorem on the two endpoints of
each skew matrix gives products of cycles. Project the skew and slot
symmetries, and pass to integrated coefficients. Equivalently take
the same colour lifts on independent jet coefficients after integration.
The reflected colour projection preserves the positive jet condition.
The spinor bracket cannot contribute to the zero-spinor output of
the order-zero differential. Thus on this output that differential
really is $d$.

## The inhomogeneous error

Work in the quotient through six vectors. This is a differential
quotient since $d$ cannot decrease the vector degree. Suppress the
common power of $t$ and write $K$ for the [pure evaluation kernel](README.md).
For the actual interior defect $R_{13}$ one has
$$
       R_{\rm err}=d\widetilde H+W+\Phi(R_{13})\in K^{31},
       \qquad dR_{\rm err}=dW\in K^{32}.                         \tag{1}
$$
The first inclusion is the [actual identity](../../thirteen.md).
For the second equality use the [first two bulk solves](../../../odd/through-thirteen.md#from-the-auxiliary-equations).
Through six the star has only the five-vector term
$R_{13,5}(D^{13})$ on the closed metric two-form $D$.
It is gauge closed, and its transport differential is
$(d_0R_{13,5})(D^{13})=0$ by naturality of $D$. In particular (1)
does not require a formal two-spinor lift or a closed formal $W$.

Take any solution in the pure kernel of
$$
                    dC=dW,\qquad C\in K^{31}.                     \tag{2}
$$
This uses only the four lower contacts. For example, at the fixed
degrees take the images under $d$ of a maximal independent set of
columns of $d|_{K^{31}}$, and return the corresponding source columns
with the coefficients of $dW$ in this basis. There are finitely many
jet monomials at each of the seven vector counts. Equation (1) proves
membership in the column space for the **actual** $W$. No value of
$R_{13,5}$ is needed to perform (2).

By [pure exactness](README.md#closing-at-six-vectors) there is
$Y\in K^{30}$ satisfying
$$
        R_{\rm err}-C=dY\qquad(0\le h\le5).
$$
Indeed this difference is closed at $h=0,\ldots,6$ by (1) and (2).
Replace $\widetilde H$ by $\widetilde H-Y$. Its evaluation is
unchanged. This removes the entire homogeneous error. The forcing
$dW$ has been retained in (2), including its sixth equation
$$
           d_g C_6+d_X C_5=d_g W_6+d_X W_5 .
$$
In general it is unjustified to set either $C=0$ or $W_6=0$.

## The remaining class

Let $\pi_{13}$ select precisely thirteen cyclic factors of Lie degree
two. This [commutes with both differentials](../../projection.md#returning-to-the-bulk).
In total degree thirty-one each term at six has only twenty-five
skew slots, hence has zero projection. Therefore
$$
 \begin{aligned}
 d\,\pi_{13}(W-C)&=0\qquad(h\le6),\\
 \pi_{13}(W-C)+R_{13,5}(D^{13})
                   &=-d\,\pi_{13}(\widetilde H-Y)\qquad(h\le6).
 \end{aligned}                                                    \tag{3}
$$
At seven the differentiated equation has fewer than twenty-six
skew slots. This exhausts the projected equation, including the
outgoing vector count.

A different solution of (2) changes $C$ by a kernel cocycle through
six. Its projection is exact by the same argument. Replacing $W$ by
$W+V$ for $V\in K^{31}$ allows $C+V$ in (2). Changes by a full
differential in $W$ leave (2) unchanged. Thus the cohomology class in
(3) is independent of all pure lifts, bases and choices in (2).

The [free-current comparison](../../projection.md#returning-to-the-bulk)
has gauge cohomology only at twenty-six skew slots here. Remove the
lower vector counts by gauge primitives, retaining their transport
terms. In the remaining five-vector transport group (3) gives
$$
                 [R_{13,5}] (F^{13})=-[\pi_{13}(W-C)] (F^{13}).
$$
Here $F$ is the bulk closed two-form, replacing the free current.
The internal spinor terms must still be compared on the chosen
representatives to calculate this class. Pure exactness alone gives
no vanishing of the right hand side.

## Internal spinors

The [twelfth spinor source](source.md) uses a lift in all Clifford
degrees before the derivative. The [ordered contact](ordered.md)
and the [formal derivative](variation.md) keep the Jacobi Hessian
on the ordered coefficient. With the [two independent skew
labels](dvol.md) the product of the two volume traces cancels in
the consistency equation. Its value in the original four-loop
insertion is retained.

The [homogeneous spinor calculation](../spin-twelve/) removes
a closed two-spinor error through five. For a coupled source
the [seventh-vector inflow](inflow.md) specifies the correction
in the thirteen-current projection if the remaining formal
equations hold. The source calculation does not yet establish
those equations. In particular a zero evaluation of the
eighteen-label terms in the consistency equation does not imply
a zero formal trace.

## The projected equation with the earlier sources

For the two eighteen-label cuts the
[exterior-power lift](bridge.md) kills the next spinor hexagon on
formal traces. The [reflection-odd input](odd-input.md) also admits
such a lift. The [metric contraction](channels.md) eliminates the
six-vector pole correction in the thirteen-current projection.

The [ordered Jacobi calculation](jacobi-triple.md) keeps the higher
Clifford terms in the [three differentiated equations](coupled.md).
The [homogeneous fifth equation](tail.md) and its
[inhomogeneous version](forced.md) determine the ambient pair
through five modulo boundaries from the inputs through four
and a point inverse on its image. In particular both lowering
terms on the old sixth source survive at five.

For the pure kernel the [projected outgoing condition](endpoint.md)
reduces (2) to
$$
 C\in K^{31},\qquad dC=dW\quad(0\le h\le5),\qquad
           d_X\pi_{13} C_5=d_X\pi_{13} W_5 .
$$
This retains the outgoing equation without choosing sixth
coefficients of either lift. Passing the ambient corrections to
the required evaluation kernel and evaluating the resulting
class in (3) remain separate tests.

These calculations are due to the independent reviewer
`mt_orbit_review`. Run the following sign, grade and contraction
checks here with Python 3.11 or later.

~~~sh
sh projected.sh
~~~
