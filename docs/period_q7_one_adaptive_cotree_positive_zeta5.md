# One adaptive cotree restores positive ζ(5) at q=7

Use K3,3+e edge order (01,03,13,23,04,05,14,15,24,25). Keep the first two fixed-ray children X7=(6,1,1,5,2,4,6,3,2,5), Y7=(6,1,4,2,3,5,3,5,4,2) from the previous obstruction note. From q6 Z=(4,2,2,2,3,5,3,4,3,2), use zero-based cotree {0,2,7,8,9} instead of {1,5,6,7,8}. Its child is Z'=(5,2,3,2,3,5,3,5,4,3), also with vertex-3 star sum 7. Then
  1653845605 I_X7 + 111741672 I_Y7 + 73435887 I_Z' = (5529/20) ζ(5).
All coefficients are positive, so the common-chart integrand is strictly positive. This does not undo the fixed-ray obstruction; it gives a single adaptive selection recovering the cone.

Only three exact archived prism rows are needed, from explore/circuit-general/cores/tables/prism_q7.json. Match using the same one-term star-to-triangle and 01 beta formula, followed by planar duality and prism automorphisms:
- X7: reduced (1,6,6,2,4,6,3,2,5); prism (1,5,5,4,2,3,1,6,1); beta 1/5; raw (rational,ζ3,ζ5) = (97/111974400,0,0).
- Y7: reduced (4,3,6,3,5,3,5,4,2); prism (2,2,5,4,4,3,3,1,4); beta 1/2; raw (4069/57736800,12017/59875200,−5/16632).
- Z': reduced (3,4,5,3,5,3,5,4,3); prism (2,2,4,4,4,3,4,2,3); beta 1/6; raw (−165313/479001600,−6857/7484400,29/20790).
After beta multiply and sum with the stated positive integer vector, the coefficient tuple is exactly (0,0,5529/20). All source, reduced, and prism minima are exactly 1 by exhaustive proper subgraph cycle margins. Exact 0.2s replay checked all maps, all nine minima, and provenance of each label as a child. No new q7 relation system was solved. The witness uses only one changed cotree of the original three ordered q6 parents and makes no statement about irrationality or arithmetic independence.

Tiny coefficient replay:
```python
from fractions import Fraction as F
raw=[(F(97,111974400),0,0),
     (F(4069,57736800),F(12017,59875200),F(-5,16632)),
     (F(-165313,479001600),F(-6857,7484400),F(29,20790))]
weights=(1653845605,111741672,73435887)
beta=(F(1,5),F(1,2),F(1,6))
assert tuple(sum(x*w*b for x,w,b in zip(row,weights,beta)) for row in zip(*raw)) == (0,0,F(5529,20))
```
For full graph-side replay, use verify.py definitions and the value(a) routine from period_q6_sparse_positive_zeta5_and_cotree_selection.md with q=7 and just the three listed archived rows. Verify cotree complements via cotrees(G) and strict margins via margin(subgraphs(graph),label,7).