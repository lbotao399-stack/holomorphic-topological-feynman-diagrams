# The index-five test at order twelve

In the [twelfth-order bound](twelve-pencil.md), the repeated-root chart has a single normal line at $R=5$. The frame-free coefficient would need relative planar degree fourteen and weight thirty-two. This relative group vanishes, as do all higher degrees at this weight.

Use the [two-translation row](../planar-chains.md#keeping-both-translations) and its [invariant chain tests](../planar-chains.md#the-higher-boundaries) without changing the evaluator. For a boundary from degree $n$, write $C_n$ for the number of columns with two translations, $M_n$ for the dimension after the translation differential and $R_n$ for the modular rank on one- and two-translation targets. The outgoing rank in the integrated chain complex is at least $R_n-C_n+M_n$. At weight thirty-two all $M_n$ above sixteen vanish and [the ranks](plane-thirty-two.log) give
$$
\begin{array}{c|rrr|rr}
 n&C_n&M_n&R_n&\text{incoming}&\text{outgoing}\\ \hline
 16&133&57&133&0&57\\
 15&2261&735&2204&57&678\\
 14&15671&3786&14993&678&3108
\end{array}
$$
In particular $14993-15671+3786=3108$ and $3108+678=3786$. The modular lower bounds exhaust each characteristic-zero middle dimension.

The [positive-frame calculation](physical-twelve.md) removes the possible absolute degree-fourteen partner of relative degree eleven for an actual residual with the indicated prefix. Thus the remaining physical bound on the invertible three-space pencil open is
$$
                             2 b_{12,34},
$$
where $b_{12,34}$ is the relative plane cohomology dimension in degree twelve and weight thirty-four. Only the two index-four cycles remain. The positive-frame conclusion still requires the solved prefix through eleven.

Run `python3 -IB plane-thirty-two.py | cmp - plane-thirty-two.log` for the [tail calculation](plane-thirty-two.py).
