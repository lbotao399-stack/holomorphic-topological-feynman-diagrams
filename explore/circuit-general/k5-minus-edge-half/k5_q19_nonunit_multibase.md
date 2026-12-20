# Multibase strict-position reductions for no-unit-deficit K5 periods

Use the same scalar period normalization and strict original position rows as in the preceding work. An index tuple is projected to zero in the quotient by a chosen lower-minimum subspace when its minimum deficit lies below the specified threshold. This quotient is only a device for organizing exact reductions; the lower-minimum periods need not already be numerically evaluated or known to lie in the two-channel span.

## Uniform two-successor relation from a different base

For an integer r≥2, start at deficits (r−1,r,r,h,k) with h,k≥r+1 and choose as reference the unique (r−1) vertex. Integrate a vertex of deficit r. Every plus shift then decreases that r to r−1. The minus term donating from the other r vertex likewise decreases it to r−1. The two minus shifts donating from h,k are the only terms that survive in the quotient by minimum below r. Both carry the same nonzero coefficient −(n−2a_vj−2), since n is odd. Thus their sum is zero in the quotient. Their sorted deficit profiles are (r,r,r,h−1,k) and (r,r,r,h,k−1), after sorting the higher pair. If they alias canonically the same row is a singleton. This construction is not covered by the prior obstruction because the base has smaller minimum and the reference is its minimum, not its maximum.

## q19 minimum-three graph

For r=3 at doubled pole 19, source profiles (2,3,3,4,7) and (2,3,3,5,6) give 3,434 and 3,677 distinct edges. Their quotient relations join the three consecutive target profiles in the table below. Seed the graph by the 178 independently proved strict lowering rows from profile (3,3,3,3,7). Every edge negates its neighbor in the quotient, hence every vertex in an anchored component reduces. Breadth-first reconstruction gives all 3,073 anchored labels in the 3,077-incident-vertex graph; at most nine edges plus one seed row are required. The first forward layer reduces 745 profile-(3,3,3,4,6) labels; the following forward layer covers 613 profile-(3,3,3,5,5) labels. Full undirected traversal yields the stronger counts below.

| Profile | Reduced to minimum ≤2 | Sorted label SHA256 |
|---|---:|---|
| (3,3,3,3,7) | 447 | e428d4c4d211c856d5c09a8c23d5b9591a0752c94b1e1355ccac35c9b4cbaf6f |
| (3,3,3,4,6) | 1,690 | d2977f5b72a545b4cee120511028d6bc75f5f3c9bceece562ba0959653cb5ae7 |
| (3,3,3,5,5) | 936 | 1ed0390303d39aa8e8a981037b48b2614b3728105f9d4d79d743db0f7157703b |

Examples: 1678778454 follows from original sources 1678768455 (integrated 2, reference 4) and 1668778455 (2,0) with weights 1/3 and −1/5, leaving seven lower-minimum terms. Label 5566656657 follows from 5557557666 (0,4), 4566657576 (1,0) and 5556566667 (1,0) with weights 1,1/9,−1/7, leaving eight lower-minimum terms. The standalone witness executable reconstructs all unprojected coefficients.

## q19 minimum-two graph

For r=2 the same construction with source profiles (1,2,2,5,9), (1,2,2,6,8), (1,2,2,7,7) gives 1,964, 2,228, 1,119 distinct edges. The equal-donor profile also yields 100 original singleton rows from 71 sources with 72 distinct singleton targets. With any anchor the relations force its entire component; any odd cycle likewise forces all vertices in its component because an odd sequence of negations makes a value equal to its negative in a rational vector quotient. There are 3,037 incident vertices, 36 odd components and 42 anchored components (not necessarily disjoint), and 144 neither anchored nor odd. Their forced-union counts are:

| Profile | All orbits | Reduced to minimum ≤1 | Sorted label SHA256 |
|---|---:|---:|---|
| (2,2,2,4,9) | 978 | 641 | 15bd252ad47fe237cad36e4df848bb2490b93f5d63cd247e072ab8fa42d0ea57 |
| (2,2,2,5,8) | 1149 | 742 | 551aa67949def8f9df2318894b3471e86ebe22cf4ecbc343676a4d9951b0b021 |
| (2,2,2,6,7) | 1240 | 797 | 7385881e072d99f12aa2a18b1c1fb4bff4d3b1a6c625ffd482a1e3d111cd193a |

An exact singleton example is the unprojected row `−11 I(2288766666)+2 I(2289765666)−26 I(2388766566)=0`, original source 2288766666, integrated 1/reference 0. The first two labels have minimum one, while the last has exactly three vertices at minimum two. After increasing every edge by 3t and n by 10t, its diagonal remains −11 and its other coefficients are 2+8t and −26−8t. The integer translation preserves all strict term inequalities and orbit aliases.

An exact triangle certificate for 3477567576 instead uses 3377567676 (1,0), 3477477576 (0,2), and 3377567766 (1,0) with weights −1/22,−1/18,+1/22. Its proof needs no external seed and leaves nine minimum-one terms. There are 141 triangles in this finite graph. The same uniform integer translation preserves the triangle at every n=19+10t with weights −1/(22+8t),−1/(18+8t),+1/(22+8t), giving a genuine multibase lowering family. All original terms of both explicit families and both minimum-three witnesses were checked by independent union–find enumeration of all 1,022 proper nonempty edge-subsets. Uniform translations were cold controlled through n=219 in addition to the all-pole convergence proof.

Replay files: `k5_q19_nonunit_multibase_graph.py`, `k5_q19_nonunit_min2_graph.py`, `k5_q19_nonunit_multibase_witnesses.py`. All graph edges come from explicit position rows; none is inferred from empirical sampling, a modular rank, or the previous 31,220 period-span membership seeds. The reductions are relative to smaller minimum and do not imply that every lower term is in the previously established two-channel span.

The full source-independent target-domain counts for those three minimum-three profiles are 448, 1,797 and 1,003. Thus the anchored two-successor graph alone misses 1, 107 and 67 labels respectively; the unique missed four-minimum label is 1489894194.

## Final minimum-three residual closure

Take the 175 missing canonical labels after the anchored graph and reverse all six possible index-transfer types (equivalently, all oriented transfers between two edges meeting at a vertex) to obtain their candidate original position bases, along with the missing labels as bases. Test all ordered integrated/reference pairs and retain a row only when its full coefficient support at minimum ≥3 stays within the three specified target profiles. The 3,382 candidate roots give 2,144 eligible rows. After removing all graph-reduced coordinates, exact singleton elimination gives 147 then 26 new labels. There is no nonzero remaining row supported on the last two. This is a local rational elimination, not a global phase of the two-channel search.

The final counts and sorted label digests are:

| Profile | Relative reduction count / total | SHA256 |
|---|---:|---|
| (3,3,3,3,7) | 448 / 448 | bc21668a0b285de4cb157d4f081ad10e8a7647317048f646ae4fd9efc8f22aec |
| (3,3,3,4,6) | 1796 / 1797 | 340f1e67fb9475dd66d5b5df8bcb032e248a57b42fb55c863401c3bb4e7ebe67 |
| (3,3,3,5,5) | 1002 / 1003 | 5a5b8133e6d00dc207fd8358c96e0ece0957ea2c57450f9c826478cf19b9e9b4 |

The remaining labels 1399939914 and 2299929924 both have exactly two saturated edges at every vertex, hence are precisely saturated pentagons. The existing all-pole argument forbids either label in the support of any strict position row. This makes the q19 relative lowering complete for all position-visible labels in these three minimum-three profiles, with two genuine strict-position structural exceptions. It does not exclude marked-shift resolutions of those exceptions. Replay: `k5_q19_nonunit_multibase_residual.py`.

The final graph-missed (3,3,3,3,7) label 1489894194 is reached from the original row with source 1488948951, integration 2/reference 0. Its two other projected minimum-three labels are already graph-reduced; the exact unprojected row is emitted in the replay.


For a cold replay, put `../cores` on `PYTHONPATH`, then run the attached minimum-three, minimum-two and witness programs. The witnesses enumerate each of the 1,022 proper nonempty edge subsets independently of the profile sweep.

