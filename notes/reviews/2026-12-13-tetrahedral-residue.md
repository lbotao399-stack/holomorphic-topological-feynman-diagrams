# Independent wheel calculation and a six-vertex symmetry

This checks the [determinant theorem](../../explore/circuit-general/tetrahedral-residue/README.md) by a second calculation. Among the admissible labels through $q=19$, the first six exceptional classes form **one free orbit of the symmetric group on six letters**. They give fifteen distinct positive rational periods.

## Enumeration without the determinant

Use the theorem's completed edge labels, $n=q-2$, with ten entries between zero and $n$ and incident sums $2n$. To enumerate without a power recurrence, take the lexicographic maximum among all vertex permutations. In lexicographic edge order write the labels as $(a,b,c,d,x,y,z,f,g,h)$. Necessarily $a$ is largest, $a\ge b\ge c\ge d$, and
$$
 d=2n-a-b-c,\quad z=2n-a-x-y,\quad
 f=n+d-x-y,\quad g=2n-b-x-f,\quad h=2n-c-y-f .
$$
Loop over $a,b,c,x,y$, retaining just the maxima. In the finite chart omitting $i$, assign power one plus the label of the opposite edge. The triangle leaving out $j$ then has sum $2q-1-m_{ij}>q$, and every single power is strictly below $q$.

Use the [wheel formula](../../explore/nonSP/verify/full_ward/README.md) with node frequencies $N_j$ and factor $t=\prod_{\rm spokes}(q-a_e-1)!\prod_{\rm rim}(a_e-1)!$ from the radial indices. Write $A_i,B_i$ for the Laurent coefficients of orders three and two at $i$ of $\prod_j(w-j)^{-N_j}$. The harmonic multiplicity is
$$
 M(s)=\frac{2s^2}{(2q-2)!}\prod_{j=1}^{q-2}(s^2-j^2).
$$
A pair of depths $k,l$ contributes at $s=i-j$ with denominator power $k+l-1$ and multiplier $(-1)^{\sum N_j+l}\binom{k+l-2}{k-1}$. Since $M(i-j)=0$ and both depths are at most three, only $(3,2),(2,3),(3,3)$ contribute to the order-three pole. Combining opposite orientations by parity gives
$$
 [\zeta(3)]I_q=t(-1)^{\sum N_j}
 \sum_{i,j}\big(6A_i B_j M'(i-j)-3A_i A_j M''(i-j)\big).
$$
Divide by the factor $6\prod_e(a_e-1)!/((q-1)!(2q-3)!)$ of the determinant theorem and denote the result by $u(m)$. This computation uses no Gram determinant. For all **15,974** classes through $q=19$, representing **1,676,541** labelled configurations, all five charts give the same integer. For each $q$ the counts and labelled sums of $u^2$ match the determinant enumeration.

As a separate completeness check of that enumeration, every loopless $2n$-regular multigraph admits an Euler orientation. Splitting each vertex into a source and a target gives an $n$-regular bipartite graph. Hall's criterion decomposes this into perfect matchings, each a derangement, hence a five-cycle or a triangle with a doubled edge. These are exactly the supports of the one-step polynomial. Thus generating repeated sums while **retaining zero coefficients** reaches every permitted exponent. Multiplying an orbit sum by the one-step polynomial can distribute the total mass from one representative since that polynomial is permutation invariant.

## Six letters from inversion

For a vertex $i$, let $T_i$ leave its four incident labels fixed and send each other label $m_{ab}$ to $n-m_{cd}$, where $a,b,c,d$ are the four finite vertices in the chart omitting $i$. This preserves the bounds and degrees. Indeed the triangle on finite vertices other than $j$ has label sum $3n-(2n-m_{ij})=n+m_{ij}$, so the new finite sum at $j$ is $2n-m_{ij}$.

In this chart $T_i$ replaces $a_e$ by $q-a_{\bar e}$ where $\bar e$ is opposite $e$. The **entire** integral is unchanged. In gauge $t_{e_0}=1$, inversion of each positive variable takes $t_e^{a_e}\,d\log t_e$ to the same positive measure with exponent $-a_e$. Planar self-duality gives
$$
 U(1/t)= U((t_{\bar e})_e)/\prod_e t_e .
$$
Relabel opposite edges and use projective invariance to restore the gauge. It follows, since the four omitted labels were fixed, that $u(m)\prod_{a<b}m_{ab}!$ is invariant under every $T_i$. It is also invariant under all five-vertex permutations by the determinant theorem. The script checks both assertions by the wheel computation.

The five involutions are permuted by relabelling. On any pair of distinct vertices $i,j$, the composite $T_i T_j T_i$ fixes $m_{ij}$, interchanges $m_{ia},m_{ja}$ for all other $a$, and fixes each $m_{ab}$ disjoint from $ij$. Thus it acts as $(ij)$. Together with the four adjacent transpositions of the five labels, $T_4$ satisfies the adjacent transposition relations on six letters, where it represents $(45)$. Indeed it commutes with the first three, and $T_4(34)T_4=T_3=(34)T_4(34)$.

At $q=19$ precisely six of 4,347 classes have $u=0$. Each has 120 distinct labellings. Acting on any one by the five $T_i$ reaches the other five distinct classes, as checked explicitly in the receipt. The orbit therefore has size $6\cdot120=720$, giving the asserted free action. The thirty choices of class and omitted vertex pair up by inversion, one for each unordered pair of the six classes.

For the six classes the full wheel residue sum gives a strictly positive rational with no other channel in **all 720** ordered charts. The direct harmonic-sector calculation independently reproduces each of the thirty values. For instance, label vector $(15,13,4,2,0,10,9,9,12,11)$ omitting vertex 4 gives $19/123245693835264000$. The [receipt](2026-12-13-tetrahedral-residue.json) records all fifteen distinct values, each twice, and their zero-based partners.

## Analytic checks on dimension shifting

The two transverse vectors in dimension $D-1$ have directional factor
$\pi^{D-3/2}/(\Gamma((D-1)/2)\Gamma((D-2)/2))$ in squared lengths and inner product. Dividing by $\pi^D$ and replacing the transverse determinant by $P/4$ gives the prefactor at $D=4$ of $1/(2n+1)!$. Reversing the four old vertices and assigning opposite edges sends the cut powers to $(f,a,c,b,h,e)$, agreeing with the variable order. For a missing propagator with fixed numerator degree, the four remaining powers may first be taken near $3D/10$ for sufficiently large $D$, so the tensor bubble reduction has a common convergence region. In the resulting gamma products each bubble loses any second pole to a reciprocal gamma factor. In the shifted product the displayed gamma ratio in the theorem has logarithm with vanishing linear and quadratic coefficients, since $2-4-2+1+3=0$ and $4+8-2-1-9=0$. Double poles therefore do not contaminate the finite part. The positive-index recurrence has divisor $D-a-b-2e$ away from zero at $D=4$ after choosing a side containing a raised index or with $e>1$. Each positive child raises $a+b$ and decreases $c+h+e$, preserving this property. Only the unit kite remains.

Run from this directory with Python and python-flint.

~~~sh
python3 -B 2026-12-13-tetrahedral-residue.py | cmp - 2026-12-13-tetrahedral-residue.json
~~~
