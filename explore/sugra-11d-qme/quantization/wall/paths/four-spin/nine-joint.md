# One tenth pair for the nine-current equation

Take the [corrected formal lift through nine](../../eleven-nine.md#the-joint-insertion-and-the-trace-error), after the [ten-current bulk change](ten-bulk.md). Denote the first and second wall contacts by $T,T_2$ and their pure output by a superscript $[0]$. The two-spinor output has superscript $[2]$. On the tenth pair $J=(J_0,J_2)$ the order-zero operator is
$$
              \delta J=(dJ_0,d_SJ_2+\beta J_0).
$$
Write $H_9$ for the ninth input with pure, two- and four-spinor terms $P,Z,C$. In particular $T^{[2]}H_9$ includes the four-to-two loop. The formal object to calculate is
$$
             W=T^{[0]}J+T_2^{[0]}(P,Z).
$$
After the closed seven-metric adjustment described below, there is a polynomial primitive
$$
                           \pi_9 W=dU_9\qquad(h\le9).
$$
Here $\pi_9$ takes nine cyclic Lie-degree-two factors. The calculation keeps the first equation $\delta J=-TH_9$ through eleven vectors in its pure part and through nine in its two-spinor part, the latter modulo the Clifford cutoff.

## The changes in the first source

For a primitive $U$ of part of the first source use the identities
$$
 \begin{aligned}
      \delta(J+U)&=-(TH_9-\delta U),\\
      W&=T^{[0]}(J+U)+T_2^{[0]}(P,Z)-T^{[0]}U .
 \end{aligned}                                                     \tag{1}
$$
Only the first two spinor counts are retained in the first line. Thus the correction to the last two contacts has the opposite sign to the change of the pair. These identities do not replace an actual wall input by an unevaluated formal polynomial.

Subtract the spin metric completions of $P$ and $Z'$ when listing independent marks. Use the [simultaneous solution](six-free.md) with $C'(5)=C'(7)=0$. In the table, $s,r$ count old $D,C_4$ and $B_j$ is the single bracket against $j$ exterior skew jets. The subscripts on $P,Z',C'$ count vector arguments. All derivatives of the indicated whole marks are allowed.

| Inputs | Change used in (1) | Contribution of the last two terms in (1) modulo boundaries after $\pi_9$ |
|---|---|---|
| $P_6$, $Z'_5$, $C'(4)$ | [Two marks and old currents](two-mark.md), including $B_3 B_5$ and all higher $r$ | $0$ |
| $P_8$ at $r\ge2$, $Z'_7$ at $r\ge1$ and partners in $C'(6)$ | [Lower spectator counts](seven-rest.md#one-old-fourth-trace) | $0$ |
| $P_8$ at $(s,r)=(5,1)$, $Z'_7=B_3$ at $(5,0)$ and its partner | [Independent forms](seven-cartan.md) and [old-current correction](seven-old.md) | $-\pi_9 U_0[\omega^\#]$ |
| $Z'_7=B_5$ at $(4,0)$ and its partner | [Quintuple](seven-rest.md#four-old-two-forms) | $0$ |
| $Z'_9$, remaining paired coefficient starting at seven | [Ordered primitive](nine-high.md) | $0$ |
| $P_{10}$ through the cutoff | No primitive required | $0$ |

To check exhaustion, use $h+2s+4r=22$ on $P$ and $h+2s+4r+3b+5c=20$ on $Z'$ for triple and quintuple counts $b,c$. The [direct second contact](ten-pure.md#direct-contact) has just the two candidate cuts on the third row. In the first contact a tree can lower vector count by one, and a loop cannot lower it. Thus $P_{10}$ contributes through nine only by a tree retaining a fourth trace, including on its spin metric completion. No other higher input enters the two-spinor equation through nine. For the pure equation through eleven include also the higher terms of $V=T^{[0]}(P,Z)$ as in the [seven-metric calculation](seven-rest.md#the-seven-metric-change). They have zero pure metric projection on seven or more factors. The [paired equations](nine-high.md#the-paired-equations-hold-before-taking-the-loop) retain the seven-vector evaluation-kernel term even though the actual $C'(7)$ vanishes. The outgoing test on those operators is at ten, before specialization.

## A single closed adjustment

Use the **sum** of the changes $U$ in the table first. Denote the pure term so obtained by $J_0+U_0$. All added pure components have at most seven cycles. At seven cycles the derivative of the changed pure component has no metric projection by the [seven-metric change](seven-rest.md#the-seven-metric-change). Thus
$$
                     d\pi_7(J_0+U_0)=0\qquad(h\le11).
$$
The last possible count of a pure seven-cycle cochain in degree twenty-five is $25-14=11$. Hence the [free-current comparison](../../projection.md#returning-to-the-bulk) supplies a closed representative on ten vectors and seven independent two-forms. Choose its negative in the actual bulk interaction at determinant ten, with the fixed inverse metric factor and [all inverse gravitational replacements](ten-pure.md#the-closed-adjustment). The component with $i$ replacements has
$$
      (h,w,m)=(10+2i,7-i,14+i),\qquad 0\le i\le7 .
$$
Here $w$ counts field strengths and $m$ is auxiliary power. Its full wall substitution is exactly the negative chosen current representative, including the metric partner. The difference from the desired subtraction on the pure term is a boundary, removed with its full pair differential. By the [first derivative identity](../spin-contact.md) this latter change costs only a boundary in the contact.

The bulk addition is closed for $d_0$. Recompute the actual defect and its lift, incorporating this addition in $J$ **before** applying (1) to the recomputed $W$. The ninth input and the indicated $U$ do not change. One may use the previous lift plus the substitution of the closed addition, since the metric partner has the correct bracket differential. The lift of the eleventh identity uses the same trace-kernel comparison again. Through nine at determinant eleven the only interior change is
$$
                \Delta R_{11,9}=d_2\Delta I_{10,10}.
$$
In particular the seven-vector equation still holds. The new term starts at ten vectors, so a first contact on it cannot affect the preceding projection through seven. No ten-current vanishing on an auxiliary $U$ alone is needed.

## Cancellation with the sourced first contact

Use (1) with the recomputed pair. At eight cycles and above the pure equation has the old [current representatives](ten-pure.md#the-inhomogeneous-term). At seven only nonmetric terms are left. The two-spinor equation on subtracting the metric completion now has, besides the variations of the pure fourth traces, one remaining source in the [reduced quotient](nine-spin.md#pure-input). With $F=\partial A$, $Q=[\Psi,\Psi]/2$ and $B_3=[Q,F,F,F]_4$ it is
$$
        -4\int\omega^\#\wedge B_3,\qquad
        \omega^\#=\big(T_{\rm tree}(\sigma\omega)
                    -\iota_R(\sigma\eta)\big)_{\text{seven metric currents}}.
$$
Here $\sigma$ substitutes the actual coefficients of the [single-mark equation](seven-cartan.md), and $R$ is the vector inserted by the first tree. In particular the [old-current terms](seven-old.md#proof-of-2) with one triple and six arbitrary cycles already have open Lie degree three at the last level. The [higher residues](nine-high.md#primitive-and-projected-image) have no positive-order error at this level. All terms excluded from the equation are killed by the same quotient.

The [two coupled cuts](nine-spin.md#the-last-symbol-and-the-two-cuts) applied to this one pair therefore give
$$
 \begin{aligned}
        \pi_9 T^{[0]}(J+U)&\equiv +\pi_9 U_0[\omega^\#],\\
        \pi_9\big(T_2^{[0]}(P,Z)-T^{[0]}U\big)&\equiv-\pi_9 U_0[\omega^\#]
                                              \pmod{\operatorname{im}d}.
 \end{aligned}
$$
In these two lines $U_0[\omega^\#]$ denotes just the oriented derivative linear in the indicated coefficient, with the same ordering in both lines. The second equality uses the [spatial derivative on the rank-two support](seven-support.md#injectivity-of-the-next-differential). Adding the two identities gives the asserted primitive. In particular neither line requires the isolated tree discrepancy to represent a closed class.
