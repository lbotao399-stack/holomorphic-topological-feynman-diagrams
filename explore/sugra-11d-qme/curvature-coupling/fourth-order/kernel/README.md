# The tenfold product kernel beyond fourth order

Use the [relative positive quotient](../support/horizontal.md) $B$ by total derivatives and the ten single constant-form images. Its differential $q_+$ uses the positive brackets. Let $S$ be the strict simultaneous Ward complex with the integrated differential. At order $k$ put $T=2k-3$ and $m=T+7=4+2k$, the defect length. Write $K$ for the kernel of
$$
 D_1\cdots D_{10}:B_{5T}\longrightarrow S_{5T+10}.
$$
Here $K$ is a complex, distinct from the second correction to the action. In this note all cohomology of $B,S,K$ is relative to the linear fields.

**Comparison.** For $k\ge6$ the possible failure of the tenfold map to induce an isomorphism at the defect is controlled by just two planar cohomology groups. More precisely, let $M$ denote the traceless three-by-three normal matrix and take invariant polynomials in $M$ of degree $2k-1$. Then
$$
\begin{aligned}
 H^m(K)&\cong
 \mathbb C[\operatorname{tr}M^2,\operatorname{tr}M^3]_{2k-1}
 \otimes H^7(\mathfrak{ham}_2,\mathfrak{sl}_2)_{4k-6},\\
 H^{m+1}(K)&\hookrightarrow
 \mathbb C[\operatorname{tr}M^2,\operatorname{tr}M^3]_{2k-1}
 \otimes H^8(\mathfrak{ham}_2,\mathfrak{sl}_2)_{4k-6}.
\end{aligned}
$$
The Lie algebra here consists of formal Hamiltonians on the plane modulo constants, with quadratics as its linear subalgebra. Its weights count degree minus two per Hamiltonian.

The [fifth-order argument](fifth.md) gives $H^m(K)=H^{m+1}(K)=0$ there too. The following exact-rank checks remove the first group through $k=16$ and the second through $k=9$. Thus
$$
 H^m(B)_{5T}\longrightarrow H^m(S)_{5T+10}
$$
is **an isomorphism for $5\le k\le9$ and injective for $10\le k\le16$**. At four see the [separate proof](../support/refinement.md). These statements concern the existence and ambiguity of a closed positive seed of a product defect. They do not prove that the seed is exact. They are also separate from the punctured difference group for the absolute test at five.

## Fixed-length calculation at shift minus one

At length $l$ use ordinary degree shifted down by $l+5$. By the [fixed-length cone](../support/seed.md#the-image-and-the-kernel), $K^l$ is shifted degree $-1$ of the relative puncture. The proof there applies in this range without a full-weight puncture vanishing hypothesis. The support top row is $B^l_{5T}$, the polynomial row is $S^l_{5T+10}$ and the polynomial complex has no negative cohomology by momentum depth. The connecting map identifies the first length differential with $q_+$ up to sign.

Set $l=T+\delta$ for $\delta=6,7,8$. At shifts $s=-1,0,1$ use the [orbit equations and branching](../planar-bracket/quotient.md#the-fixed-length-comparison) with $n$ planar slots, $2-j$ planar translations, $u$ shear letters, $c$ normal letters, $a'$ the sheaf degree and $r$ the positive planar weight. They read
$$
 D=\delta-1-s-n-j,\quad a=6-a'=3D-2u,\quad
 r=2T+D-u-j,\qquad u+c=T+1+s+D .
$$
Here the last equation uses $j=0$, after the transport exclusions. For $T\ge7$ the minimum of $r$ over the relevant indices is greater than one. Zero and one planar slot are excluded by the two-variable transport, and at two or more slots only $j=0$ survives. For two slots the required highest weight $r+4$ exceeds $u+\min(a,6-a)$.

For $n\ge3$, the branching case with first selected index greater than one again gives $D=2,u=0,a'=0$. In the other case the largest partition part is bounded by $u-b$ with trace drop $b=0,1$. For each allowed partition the size fixes $T=|\lambda|+b-1-s-D$. The [finite enumeration](branches.py) tests every case and gives just one possible exception for odd $T\ge7$,
$$
 (\delta,s,n,T,u,a',\lambda)=(8,-1,3,7,6,3,(6,4,2)).
$$
In particular for $k\ge6$ only degree-zero sections occur. No higher sheaf arrow can enter them or leave them for shift zero. For shift $-1$ the surviving data are
$$
 n=\delta-2,\qquad r=2T+2=4k-4,\qquad c=T+2=2k-1.
$$
The normal invariant dimension is $1+\lfloor(k-2)/3\rfloor$ by counting $2i+3j=2k-1$.

By the [filtered evaluation on the puncture](../support/seed.md#the-small-sheaf-calculation) the length differential on the sections is the planar bracket, with $M$ a spectator. The proof of evaluation uses only the restriction to planar Hamiltonians and linear normal forms with the chosen constant plane, so also gives the necessary projection at $\delta=9$ without requiring any degeneration there. Thus at lengths $m-1,m,m+1$ one has the full planar complexes in lengths $4,5,6$ respectively tensored with the normal factor. This proves the first formula by the [two-translation comparison](../planar-bracket/vanishing.md#translations). It also proves the injection in the second. A closed element in length $m+1$ projects to a planar cycle, and if the projection is a boundary, lift its planar primitive at length $m$ and use injectivity of the projection at $m+1$.

Finally, the quotient of $S$ by the product image is [exact at lengths $m-1,m$](../planar-bracket/quotient.md). Thus the inclusion of the product image induces an isomorphism at $m$. The cohomology sequence of the kernel now gives the claimed comparison when the indicated planar groups vanish. In the surjective case a closed seed may be chosen with product equal to a specified product defect. Indeed a primitive of a difference of such products already belongs to the product image by injectivity on the action quotient.

## Planar rank certificates

Let $V_n$ be alternating balanced planar symbols of positive weight $4k-4$ on $n$ Hamiltonians with at least three powers of each momentum before balancing. Dimensions are the weight-zero minus weight-two characters after the two translations, as calculated by [branches.py](branches.py) using the established character routines. The five-input replay also computes the exterior character directly by multiplying the factors for the individual weights. The [three- and four-input proof](../planar-bracket/vanishing.md) gives $\dim V_3=1$, injectivity there and exactness at four. Thus the upper bound at five and, once attained, the upper bound at six are
$$
 \dim V_5-\dim V_4+1,\qquad
 \dim V_6-\dim V_5+\dim V_4-1.
$$

For each lower bound take a multigraph on $n$ vertices with $2k-2+n$ edges and all valences at least three. For a list of planar covectors $p_i$ put $[p_i,p_j]=p_{i,1}p_{j,2}-p_{i,2}p_{j,1}$. Alternate the product of the corresponding determinants over all $n!$ permutations, without division. This is an integer lift of a symbol in $V_n$, since its total degree minus $2n$ is $4k-4$. Evaluate its [full differential](../planar-bracket/vanishing.md#the-induced-bracket-differential) on balanced lists of $n+1$ momenta,
$$
 \sum_{i<j}(-1)^{i+j}[p_i,p_j]\,
 C(p_i+p_j,p_0,\ldots,\widehat p_i,\ldots,\widehat p_j,\ldots,p_n).
$$
The fusion position is first and the remaining arguments retain their order. The low-degree terms cancel on invariant balanced symbols as in the cited proof. The evaluations at $n=5,6$ use the primes $127,1009$ respectively. For $n=6$ evaluation on the first fused list is a preliminary screen only. Every retained column is evaluated with all 21 fusions. The generator need not span the source. The rank of the resulting integer matrix modulo a prime is a lower bound on the rational rank by its pivot minors.

| $k$ | Five-input rank | Six-input rank |
|---:|---:|---:|
| 5 | 7 | 17 by the weight-fourteen calculation |
| 6 | 20 | 64 |
| 7 | 39 | 178 |
| 8 | 70 | 406 |
| 9 | 116 | 824 |
| 10 | 174 | |
| 11 | 255 | |
| 12 | 359 | |
| 13 | 486 | |
| 14 | 647 | |
| 15 | 844 | |
| 16 | 1075 | |

All recorded lower bounds attain their respective upper bounds. A blank denotes an uncomputed rank. For $n=5$ signed sums over permutations are bounded by $120\cdot126$ in signed 16-bit storage, followed by at most 15 products by a signed field residue in signed 32-bit storage. For $n=6$ each modular triple product is below $1009^3<2^{32}$, each permutation sum below $721\cdot1009$, and after reduction each evaluation sums at most 21 products bounded by $1009^2$.

Run from this directory with Python 3.10 or later and GCC with C++17. OpenMP is optional.

~~~sh
python3 -IB branches.py | cmp - branches.log
g++ -O3 -std=c++17 -march=native -fopenmp five.cpp -o /tmp/planar-five
g++ -O3 -std=c++17 -march=native -fopenmp six.cpp -o /tmp/planar-six
OMP_NUM_THREADS=6 /tmp/planar-five | cmp - five.log
OMP_NUM_THREADS=6 /tmp/planar-six | cmp - six.log
~~~

[Branching and dimensions](branches.log) · [Five-input calculation](five.cpp) · [Ranks](five.log) · [Six-input calculation](six.cpp) · [Ranks](six.log)
