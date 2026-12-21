# Exact linear contact-space table for all simple H=T=1 four-loop graphs

The SymPy exact-rational checker four_loop_exact_arm_contact_space_table.py enumerates every connected simple six-vertex nine-edge graph up to relabeling, obtains 20 representatives, and works in the 70-dimensional space of quartic polynomials in five independent holomorphic relative coordinates. It reports upper bounds on the dimension of admissible contact tensors (linear functionals), not the number of nonzero graph-specific periods. Next to each graph we keep separately the proper Euler-zero obstruction, which forces zero regardless of the symmetry dimension.

## Reusable row construction

1. For a vertex automorphism σ, represent relative substitution by z_i→z_(σ(i))−z_(σ(0)). The target character is the sign of its permutation on the nine unordered edges, since H=1 edge reversal is invariant on the primitive, and holomorphic and real vertex determinant signs cancel in the functional. For each quartic monomial impose Λ(T_σ f−sgn_edges(σ) f)=0. Ordinary group generators suffice; exact automorphism groups are found by enumeration of the 720 vertex permutations.
2. At each degree-two vertex a with neighbors u,v, impose the edge-increment swap z_a→z_u+z_v−z_a with all other actual positions held fixed, and then rebase at vertex 0. Its sign on Λ is −, by the primitive swap, holomorphic sign and real orientation. This fixes the relevant odd centered coordinate without requiring all such shears jointly preserve one cutoff: the already-proved compact bump independence permits using a separate invariant bump for each involution.
3. Set C_a=2z_a−z_u−z_v and P_a=z_v−z_u. The exact centered cubic short-arm relation is Λ[(C_a³−C_a P_a²)Q]=0 for each core-relative linear Q independent of a; scaling C_a=2A removes the 1/4. It applies in general after removing that bivalent arm: the remaining graph is still critical, the cubic angular symbol is the linear one times z_p²/4, and the extra differentiated-cutoff term has O(R^−1) in every fixed compact endpoint derivative norm by the prior phase subtraction. The same decorated core current bounds therefore justify these relations simultaneously as linear equations, not by assuming a universal smooth compact family is invariant under every arm symmetry.

Every row is integral in rooted coordinate monomials and ranks are evaluated exactly with a SymPy DomainMatrix. The three columns are dimensions after automorphisms alone (d₀), after arm involutions as well (d₁), and after also cubic-arm contraction (d₂). Aut is order of graph automorphism group, arms is number of degree-two vertices, and * flags a proper connected induced Euler-zero set (K4 or a five-vertex set with at least eight edges).

```
Edges                         Aut arms d0 d1 d2  status
01 02 03 04 05 12 13 14 15    48   4    8  1  1  exact nonzero, hub
01 02 03 04 05 12 13 14 23     2   1   46 16 13  * zero
01 02 03 04 05 12 13 14 25     2   3   46  2  2  exact nonzero, triangle + 3 arms
01 02 03 04 05 12 13 23 45    12   2    9  0  0  * zero
01 02 03 04 05 12 13 24 34     8   0    3  3  3  * zero
01 02 03 04 05 12 13 24 35     2   2   38  5  4  NEW exact nonzero, doubled adjacent spokes
01 02 03 04 12 13 14 23 25     2   1   24  8  7  * zero
01 02 03 04 12 13 14 23 45     4   0   16 16 16  * zero
01 02 03 04 12 13 14 25 35     4   2    8  1  1  exact nonzero, cross-arm
01 02 03 04 12 13 15 23 45     4   2   20  1  0  * zero
01 02 03 04 12 13 15 24 25     6   3   14  0  0  zero, 3-sun
01 02 03 04 12 13 15 24 34     2   0   24 24 24  * zero
01 02 03 04 12 13 15 24 35     2   2   38  5  4  undecided
01 02 03 04 12 13 15 24 45     1   2   70  8  6  undecided
01 02 03 04 12 13 24 35 45     2   1   38 12 10  undecided
01 02 03 04 12 13 25 35 45     2   1   24  8  7  undecided
01 02 03 04 12 15 25 34 35     2   1   46 16 13  undecided
01 02 03 04 12 15 25 35 45     8   2   20  4  3  exact nonzero, double tip bridge
01 02 03 12 14 25 34 35 45    12   0    5  5  5  undecided, triangular prism
01 02 03 14 15 24 25 34 35    72   0    0  0  0  zero, K3,3
```

There are now nine established zero classes, five exact nonzero classes and six undecided classes. The dimensions of the remaining possible tensor spaces after all implemented constraints are 4,6,10,7,13,5; they do not establish nonvanishing. Known tensors hit or sit inside their exact allowed spaces. The new adjacent-spokes graph is completely evaluated in WORLDLINE_L4_DOUBLE_ADJACENT_SPOKE_TENSOR.md: for blocks (y,x,w,a,b) and centered A,B, the four allowed witnesses AB z_y², AB z_y(z_x+z_w), AB(z_x+z_w)², AB(z_x−z_w)² have coefficients iπ^(19/2) times (4/15,4/45,4/45,−4/45), and the cubic sector vanishes by relation and moment cancellation. All statements are for the undecorated ordered exterior Leibniz contact, not generic weighted graphs.