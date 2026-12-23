# The two-spinor source at determinant ten

Use the [closed pair](../../eleven.md#a-closed-pair-in-all-grades-at-nine) at nine, with pure input $P$, two-spinor input $Z$ and the actual four-spinor coefficient $C$. Let $G$ take four spinors to two by the hexagon, with the pairing choices below. Use $T^{[2]}$ for the two-spinor output of the first contact on the pair, and $T^{[0]}$ for its reflection-even pure output. Put
$$
          V=T^{[0]}(P,Z),\qquad S=T^{[2]}(P,Z)+G(C).
$$
At all vector counts through six, with $2m$ the Clifford degree and $l$ the relative spinor momentum degree, the following equations hold modulo $m-l\ge7$ on a two-spinor output:
$$
 \begin{aligned}
  \operatorname{ev}S&=(T H_9)^{[2]},&
             d_S S&=-\beta V,\\
  T^{[0]}(0,G(C))&=0 .
 \end{aligned}
$$
Here $H_9$ is the actual ninth wall defect after the simultaneous changes, $d_S$ is the abelian-spinor differential and $\beta$ inserts the spinor bracket in a skew slot. The last identity is an identity of formal pure traces. The filtration quotient is allowed there because the scalar trace with at most five skew actions vanishes on every discarded term.

## Simultaneous lifts

Use the [free four-vector coefficient](four-vectors.md), the [two metric variations](five-vectors.md) and the [residue construction](six-residue.md). In the notation of the metric variations,
$$
 C(h)=0\quad(h<4),\qquad C(5)=Z_5^{(1)},\qquad
 C(6)=P_6^{(2)}+\big(C(6)-P_6^{(2)}\big).
$$
On the last summand choose the representative constructed using the seven-vector equation. In every gauge or transport adjustment use the [full three wall changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine), before lifting the tenth coefficients. In particular the gauge-closed five-vector primitive for the last summand can change the actual tenth two-spinor coefficient.

For the first four-spinor input take the marked lifts of the free equation, with all old currents left as spectators. For the next two metric variations use the original spin metric in each inserted slot, with the Hessian on every choice of the contracted pair. For the last summand take the sum of the paired and crossed contractions of the residue construction. The two successive contacts cancel separately on all those choices by exchanging the two hexagons, as in [the paired identity](jacobi.md#an-arbitrary-four-spinor-input). In a metric variation the scalar spin metric adds no skew action to a parallel trace. A crossed contraction is an open product. Thus every choice evaluates correctly on the required output. No higher-spinor term can enter at this order, since only the two internal flags of a hexagon may be consumed.

## Differential through six

On the chosen lifts the four-spinor equation through three is zero. At four only the gauge test on the first representative occurs. For the next two counts the contributions to the four-spinor differential before the first contact are
$$
\begin{array}{c|ll}
 h&d_X C(h-1)&d_g^{\rm spin} C(h)\\\hline
 5&-(\beta-\beta_D)Z_5&-\beta_D Z_5\\
 6&-\beta_4 Z_6&-\beta_D Z_6+d_g^{\rm spin}(C(6)-P_6^{(2)}).
\end{array}
$$
The first three entries use the free equation and its first metric variation. The fourth uses the second metric variation. Its last summand has zero formal gauge differential **after** contraction in the required quotient by [the six-vector proof](six-residue.md#two-classes-of-representatives). The other terms agree with the original three pairings of the bracket substitution. At six $Z_6=P_6^{(1)}$ has no explicit skew letters outside the old currents, so $\beta Z_6=\beta_4Z_6+\beta_DZ_6$.

Apply the [oriented differential identity](jacobi.md#an-arbitrary-four-spinor-input) to these lifts. The contact can add vector arguments and cannot remove any. In particular at six this uses also the one- and two-transport contributions from the lower counts. It gives $d_S G(C)=G(\beta Z)$. The [Jacobi contraction](jacobi.md#contraction-with-the-jacobi-tensor) gives
$$
             d_ST^{[2]}(P,Z)=-\beta V-G(\beta Z),
$$
proving the source equation.

Consequently, for the [pure tenth lift](../../eleven.md#the-tenth-pure-equation-with-its-source) $J_0$ and any lift $J_2$ of the actual tenth two-spinor coefficient, the error
$$
                    d_S J_2+\beta J_0+S
$$
is in the evaluation kernel through six and is closed there. Apply the [kernel comparison](../spin-ten/comparison.md#the-vector-cutoff) to change $J_2$ in the kernel. This kills the error through five. The action of the pure hexagon on the remaining six-vector error is a separate equation.

The [finite checks](six-residue.py) for the residue, active singletons and seven-vector inputs are reproduced by
~~~sh
python3 -IB six-residue.py | cmp - six-residue.log
python3 -IB jacobi.py | cmp - jacobi.log
~~~
