# A scoped Gamma-normalized balancing family and exact counterexamples

Let the doubled pole be n=2m+1, m≥3, use the lexicographic order on the ten edges of K5, and let the vertex deficit be its star index sum minus n. Denote the standard scalar projective period by I(a), and define the Gamma-normalized value I(a)/prod_e Gamma(a_e). This normalization is only used to state the equalities and is different from the Gamma(beta) factor in the direct position evaluator.

## The symmetric-tip shape

Use three unit-deficit low vertices 0,1,2 and high vertices 3,4 of deficits m−2,m, with a_{34}=m. Fix the low triangle a_{01}=a_{02}=2, a_{12}=m−1. At its tip 0 the two high spokes must then both have index m−1. With p=a_{13}, the full index labels are
`A_p=(2,2,m−1,m−1,m−1,p,m+1−p,m−p,p+1,m)`;
`B_p` raises a_{03} by one and lowers a_{04} by one. Thus the high deficits become (m−1,m−1). Positivity and the edge caps force 1≤p≤m−1. Swapping low siblings 1 and 2 sends p to m−p. These are all the orbits of the specified rooted directed shape; use 1≤p≤floor(m/2). The required strict triangle and K4 inequalities follow directly from the index labels and their deficit bounds for every m≥3. The edge-Gamma ratio for this move is Gamma(m)Gamma(m−2)/Gamma(m−1)^2=(m−1)/(m−2).

## All-pole direct-boundary sum, and what it does not prove

Starting from A_p, reduce a_{01} from 2 to 1 and increase a_{03} from m−1 to m, producing a source S. If p=1, first exchange the low siblings so that the reference low sibling has p'=m−1; otherwise keep p'=p. Integrate tip 0 and use reference 1. Its deficit is zero, while the integrated tip has deficit one. The three plus shifts donate from the tip and are direct; the minus shift donating from sibling 2 is also direct. The two other minus successors are exactly A_p and B_p. The original row is strict: all four reference spokes are ≤m−1, all lowered spokes at the tip are ≥2, each tip-containing triangle avoiding the reference has weight ≥m+2, and increasing the zero reference deficit cannot violate the K4 cap. No nonconvergent term is removed in this identity.

Writing G=2m−3, the source, direct minus successor, A_p, and B_p all carry coefficient −G. The three plus successors carry 1, 2m−2p'−1, and 2p'−3 for donors 2,3,4. This is one original strict IBP row fixing A_p+B_p in terms of five direct periods, uniformly in m. It does not by itself fix the quotient B_p/A_p.

An exhaustive finite candidate enumeration reverses each possible one-edge transfer from A or B, requires a directly evaluable source and strict original row, and retains only rows whose positive support lies inside {A,B}. For every p at doubled poles 7,9,11,13,15,17,19,41 it finds exactly the projected line (1,1). A complementary exact source-local check takes the 11 ordinary and marked shift rows from every strict directly evaluable predecessor of A or B at the previous pole, and eliminates all other positive columns. For every p at doubled poles 7 through 19, it finds no nonzero vector supported only on the pair. These are narrowly scoped finite negatives, not exclusions of mixed paths or all-pole identities.

## Exact directed family results

Every canonical p passes the Gamma-normalized equality in both coordinates for m=3,4,5,6,9, a total of 12 cases. Lower-pole values come from four pinned independent exact tables, then the q19 range is completed by the explicit original-row arithmetic below. The all-m Gamma ratio remains a conjecture, not a consequence of the uniform sum.

At q19/2, p=1,2 are the previously evaluated pairs 1289889282→1289989272 and 2288828739→2279837829. The remaining exact q19 pairs are:

| p | Label | pi^5 coefficient | pi^7 coefficient |
|---|---|---:|---:|
| 3, A | 2288837649 | -56018104063/12333508617830400 | 229015093405/497647758824439808 |
| 3, B | 2279846739 | -56018104063/10791820040601600 | 32716441915/62205969853054976 |
| 4, A | 2288846559 | -203270015833/12333508617830400 | 537715744405/322007373356990464 |
| 4, B | 2279855649 | -203270015833/10791820040601600 | 76816534915/40250921669623808 |

The exact original direct-boundary paths have 1,2,3,4 strict position rows for A3,B3,A4,B4 respectively, with independent proper-cut checks of every original base and shift. The flattened physical RHS list `k5-q19-gamma-family-extra-rhs.tsv` has SHA256 1f789aecac3f72b2ff13b6d504cc23ca041b7eb45c37232dcf5b2cfd70dcee2f. These four labels were already in the original membership set; they add coefficient values, not new span memberships.

The two p=3,4 ratio defects can be reduced further without any positive seed inputs. Substitute the explicit marked identity for 2288837739 and the already established p=2 ratio. The only remaining positive expression is a rational multiple of 2288828739+2288828829, removed by a separately evaluated original strict direct row. The resulting RHS lists have 55 q19 direct terms plus one q17 direct term and 71 q19 direct terms plus one q17 direct term, respectively. Their combined manifest `k5-q19-gamma-p3-p4-direct-defects.tsv` has SHA256 d7479746efcfefcac0055c02e58c3a8a939e8d9319bddff9e344adf37558220a. A cold exact direct-only recomputation returns the zero pair for both. A simple factor equivalence test for the zero-deficit direct terms, using the remaining triangle and two star-factor triples up to simultaneous spectator permutation and exchange of the two factors, finds no cancellation between classes in these particular defect recipes. Thus the equality here is a nontrivial evaluated boundary identity, not a relabeling equality of individual terms.

## Counterexamples to broader rules

1. At q19/2, 2288828829→2279828829 also transfers adjacent indices (8,8)→(9,7) at the tip, with the same low triangle and high-high index, but **unbalances** the high deficits (8,8)→(9,7). Its exact defect B−(8/7)A has coordinates (26210666987/824102621282304000, −2149995991/669910444571361280), both nonzero. Thus the Gamma-factor ratio alone does not imply equality.
2. Keeping the direction but changing the tip’s equal low spokes (2,2) to unequal spokes (1,3) is also insufficient. Keep the other low edge m−1, high-high edge m, and initial tip-to-high α pair (m−1,m−1). The other spokes are (p,m+2−p) and (m−p,p). All ten convergent such cases in the pinned tables at doubled poles 7,9,11,13 fail in exact arithmetic. For the clean q9/2 example 1234333242 (canonical 1333324224)→1234432242 the high deficits balance from (2,4) to (3,3) while the expected Gamma-factor ratio is 3/2; the exact defect is (−25603/967680, 2767/1032192). This shows that the equal low-tip spokes are a necessary restriction in this nearby control family, not just the direction of the high-deficit transfer.

Replay: `k5_q19_gamma_balancing_family_exact.py <477 seed labels>` computes the additional four q19 values; `k5_q19_gamma_defects_direct_only.py <gamma-family RHS> <marked 2288837739 RHS> <second value-layer RHS> --evaluate` independently verifies the two direct-only defects. `k5_gamma_balancing_uniform_sum.py` checks the uniform sum and finite pair-only strict-position scope. `k5_gamma_balancing_direct_marked_scope.py` checks the corresponding direct marked local spans. `k5_gamma_balancing_lower_table_controls.py <q7 TSV> <q9 TSV> <q11 TSV> <q13 TSV>` fixes the four table hashes and tests all symmetric and convergent asymmetric controls.

For the direct-only replay use the existing `k5-q19-exact-marked-2288837739-rhs.tsv` and `k5-q19-second-value-layer-rhs.tsv`. The four additional values replay with `k5-q19-pocket-477-labels.txt`. The equality along this entire all-pole family is not asserted.
