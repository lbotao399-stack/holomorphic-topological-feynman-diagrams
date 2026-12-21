# Exact strict cross-pole Kirchhoff recurrence and a measured q=21/2 fibre

## Statement and normalization

Use the unweighted-parameter Schwinger-projective integral I_q(α)=∫ Ω ∏_e x_e^(α_e−1)/U(x)^q on the positive projective domain, with the gauge x_f=1 and its positive induced measure. Here U is the sum of ∏_{e∈C}x_e over complements C of spanning trees, each of cardinality six for K5. The α_e are ordinary powers (the integer-code digits in the present lattice); use sum α_e=6q. This equation concerns Schwinger normalization with no separate edge Gamma or dimension prefactors. If a graph convention has them, first undo those factors.

For every proper nonempty edge subgraph A let h(A)=|A|−rank(A). If α is strict at q (α(A)>q h(A)), every α+1_C is strict at q+1: a spanning tree meets A in a forest, i.e. |C∩A|≥h(A). These shifted inputs are still balanced. Multiplication by U gives ∑_C I_(q+1)(α+1_C)=I_q(α).

For an edge e choose a gauge x_f=1, f≠e. The pointwise-in-the-other-variables boundary function x_e^α_e/U^q tends to zero at both ends. Indeed α_e>0 by the singleton cut, and α_e<q since the complement cut has five loops; U=u_0+u_1x_e with both coefficients positive. Integrating its derivative proves
∑_{C containing e} I_(q+1)(α+1_C)=(α_e/q) I_q(α).
Fubini is valid because the two terms are absolutely integrable: the logarithmic derivative x_e ∂_eU/U lies in [0,1]. No boundary omission or unproved continuation is needed.

Let S=∑_{e incident to v}α_e, and F_r denote the sum over cotrees with precisely r edges incident to v. A tree contains at least one edge at v, hence 0≤r≤3. Adding the marked equations over the star gives ∑rF_r=(S/q)I_q. Eliminating F_1 gives F_0=(1−S/q)I_q+F_2+2F_3. F_0 is one value: its cotree includes precisely all six edges off v, possible via the unique star tree. This marked reduction only needs the r=2,3 tiers, not r=1.

## Exact fibre: q=19/2 source 3488488563

The label is a string of ordinary integer powers on lexicographically ordered edges 01,02,03,04,12,13,14,23,24,34. Its minimum-deficit star is vertex 2, with S=19, so S/q=2. The 125 cotrees give exactly 63 distinct q=21/2 canonical orbits. Labeled multiplicities in groups r=0,1,2,3 are 1,12,48,64. The 63 exact Schwinger periods are encoded as pairs (A,B) for Aπ^5+Bπ^7 in k5_q21_cotree_fiber_3488488563_exact.tsv (SHA-256 99fcfa9f4b4679ed8152fb5b8a909a58fce6ecece84e5822ac129be87f605973). Direct evaluations: 24/7/1 nonpositive effective numerator degrees 0/1/2 and 26/5 positive direct gaps 0/1. The independently implemented checker k5_q21_cotree_fiber_independent_verify.py (argument: TSV path, or stdin) regenerates all tree multiplicities and canonical maps, tests all 1,022 proper cuts of all 63 orbits (doubled minimal slack 3), and verifies all 11 marked/unmarked identities exactly in both coefficients. The input q19 pair is independently pinned from the completed min-zero table. The unique r=0 orbit 4456499994 has exact value
(1000447682153/1245808951296000)π^5 − (7693409395035441/94553074176643563520)π^7.
It is both directly evaluated at effective degree 2 and recovered without the degree-1 tier by F_0=−I_q+F_2+2F_3.

## Geometry and what is still missing

The exact geometry census at q=21/2 measures 169,247,430 admissible labeled points and 1,424,162 canonical orbits (Burnside); it independently regenerates all q19 minimum-deficit tier counts. The q21 positive sector has 384,279 orbits, of which 384,149 meet a positive direct-gap geometry criterion and 130 do not (28,89,13 in minimum-positive classes 2,3,4). The nonpositive sector has 1,039,883 orbits: 718,249 with effective h≤2, 311,397 with h≥3 and depth at most 8, and 10,237 at depth at least 9. This is a census, not a complete exact coefficient computation.

For doubled pole n=2m+1, increasing all six complementary weights by one (in ordinary integer powers) preserves the incident-star sum unchanged and raises the corresponding depth by two. The strict deepest-tier geometry bijection applies with star sum S≤m+2; thus q19 depths 8–15 match q21 depths 10–17. At boundary S=m+3 there are five additional orbits at q21 depth 9. Given the shallow q21 tiers, 10,232 deeper matched values follow by the marked recursion; the five unmatched boundary cases use a separate same-pole lowering argument. No equality of corresponding period values or automatic shallow/high-h completion is inferred.
