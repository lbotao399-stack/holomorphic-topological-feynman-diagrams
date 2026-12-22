# Exact physical gap from the .95 terminal seam to the upper ε-end of the certified deep tube
Author directed arithmetic EXIT0; no GitHub. Inputs: terminal branch t=19/20, z∈(.9230080672,.9230080673), and deep actual-fold tube ε∈[.0099,.0231] with Θ∈[.08,.17], v∈[.35,.46]. At the upper ε-end, η=5693/30000=.1897666..., δ_c bracket is from exact AGM. This is a comparison of endpoints, not an intervening continuation or a claim of topological separation.

| Quantity | Deep upper ε-end | Terminal t=.95 |
|---|---|---|
| t | [.999903177486,.999903187597] | .95 exact |
| η | [.189766666666,.189766666667] | [.333035224711,.333035225145] |
| δ=1−z | [.000255095090,.000255121732] | [.0769919327,.0769919328] |
| b | [1.000255160180,1.000255186835] | determined by pinned z |
| ξ | [−739.220139918543,−427.906480180573] | (−9.6305767951,−9.6305767950) |

Thus deep minus terminal Δt∈[.049903177486,.049903187597]; terminal minus deep Δη∈[.143268558044,.143268558478] and Δδ∈[.076736810968,.076736837710]. The δ scales differ by a factor [301.785082645420,301.816599514474], the distances to t=1 by a factor [516.408820676390,516.462748454023]. Also the endpoint δ/ε²∈[.478055303700,.478105228697], despite the effective exact 26-jet guard. Thus a *leading* Watson O(δ_c/ε²) approximation cannot be used as a small numerical bridge there without an explicit much sharper constant. Nothing here prevents a bridge through a substantially different intermediate chart.

## Exact endpoint replay
See [`check_watson_deep_t095_gap.py`](check_watson_deep_t095_gap.py).

Independent arithmetic replay `python check_watson_deep_t095_gap.py` passed. The brackets compare the [bounded finite continuation](TERMINAL_MINIMUM_THROUGH_T_0_95_AND_WATSON_SCOPE.md) and [the verified deep continuation](WATSON_DEEP_BROAD_FOLD_TUBE.md). A gap between presently checked ranges is not a disconnection theorem.
