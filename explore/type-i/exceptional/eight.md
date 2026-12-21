# The eight-gauge equation for two E₈ factors

Keep the [two-loop heat units, signs and full exterior polarization](../README.md#the-eight-gauge-input-two-loop-ward-equation). Use the primary fields $A,\mu,\eta$ of [Costello–Williams (37)–(44)](https://arxiv.org/pdf/2110.14616v1#page=12). Use the invariant form $B_i=\operatorname{Tr}_{\rm ad}/30$ on factor $i$ and write $B=B_1+B_2$, extending each form by zero on the other factor. On the $D_8$ root subalgebra $B_i$ is the vector trace. The eight-gauge projection admits a local primitive. It involves three pure-gauge terms on each factor and one term linear in $\eta$ shared by both. No Chan–Paton representation of $E_8$ is assumed.

## Graphs and the quartic colour tensor

An interaction of arity $r$ with $u$ vectors and $v$ trivectors has length $r+2u=2n+3$ and derivative count $5n-4u-2v$ at order $n$. In particular it has odd valence. With $L$ cycles a tight contact has $4L+2$ vertices and $5L+1$ edges, so eight external slots require $2L+4\le8$.

* For $L=2$ all vertices are cubic. Closed edges pair $\mu$ with $\eta$. The only cubic containing $\eta$ is $\eta\mu^2$, so all-gauge output forces all vertices to be open. This gives the four [theta graphs](../README.md#two-loops-eight-external-gauge-fields) on a single simple factor.
* For $L=1$ there is one quintic. The absence of bridges forces two internal ends per vertex. A quintic without $\eta$ needs five momentum directions after pairing all vectors, while only four are independent. In $\eta\eta A^3$ the only derivative gives a volume pairing of the two dual closed two-forms and one momentum. A derivative on a closed input gives zero by closedness. A derivative on an open input gives a tensor symmetric in the two odd closed slots. The term $\eta\mu A^3$ would need a symmetric kinematic tensor on the three gauge slots, since the only invariant trilinear form of $E_8$ is alternating. The trivector evaluates three of the remaining four momenta, giving the alternating sign under gauge permutations, and the last vector contraction belongs to the permutation representation on those three momenta, with no alternating line. This leaves $\eta A^4$ paired with $\mu A^2$ and four open cubics.
* For $L=0$ a pair of quintics is excluded by the same no-$\eta$ argument. The cubic and septic give exactly the gauge differential of a seven-open term and the closed insertion in an $\eta A^6$ term.

For an argument with squared lengths $a,b$ in the [root convention](../gravity/classification.md), $B(X,X)=2(a+b)$. The sixth adjoint trace is $30(a^3+b^3)=15B(X,X)F_4(X)$, where
$$
       F_4(X)=\tfrac14\big(B_1(X,X)^2-B_1(X,X)B_2(X,X)+B_2(X,X)^2\big).
$$
This fixes the symmetric quartic tensor in the same units as the orthogonal defining quartic. The $\eta A^4$ tensor is symmetric because the alternating three-momentum contraction on the four open slots already supplies the exterior sign.

For open labels $0,\ldots,7$ denote the nested commutator by
$$
              N=[X_4,[X_3,[X_2,[X_1,X_0]]]] .
$$
Let $M_{ij}$ be the unnormalized alternation over the eight labels of
$$
 \det(p_0,\ldots,p_4)
 \det(p_0,p_5,p_6,p_7,3p_1+2p_2+p_3)
         B_i(N,X_5)B_j(X_6,X_7).
$$
In the polarized $F_4$ the coefficients per metric pairing are $1/12$ when $i=j$ and $-1/24$ otherwise. The three choices of partner for $N$ contribute equally. Thus the [mixed hexagon](../README.md#the-eight-gauge-input-two-loop-ward-equation) with coefficient $-1/8640$ gives
$$
 -\frac1{23040}\sum_{\substack{i=1,2\\\mathrm{simple\ factors}}}M_{ii}
 +\frac1{69120}\sum_{\substack{i,j=1,2\\\mathrm{simple\ factors}}} M_{ij}.
$$

Let $B_\eta$ be the two-form dual to $\eta$ under the fixed volume form. In the last term replace $p_6\wedge p_7$ by $B_\eta$, replace the colour tensor by $B(N,X_5)$, and alternate just the six open slots. Call the resulting multilinear cochain $H$, with $\eta$ first. Denote by $\lambda$ the actual coefficient of the closed variation on two labelled inputs,
$$
      (\delta B_\eta)(X_6,X_7)=\lambda(p_6\wedge p_7) B(X_6,X_7).
$$
Then $\delta H=(\lambda/2)\sum_{\substack{i,j=1,2\\\mathrm{simple\ factors}}}M_{ij}$, since each unordered pair occurs twice in the full alternation. The preimage of the second term is $H/(34560\lambda)$. In the [disk convention](../README.md#the-eight-gauge-input-two-loop-ward-equation) $\lambda=-2c$.

## Three seven-gauge preimages

For consecutive blocks of lengths $\ell$ use the product of the tensors
$$
       B_i(Y_1,[Y_2,[\cdots,[Y_{\ell-1},Y_\ell]\cdots]]) ,
$$
using $B_i(Y_1,Y_2)$ at length two. Denote by $P_i$ for each row the product times the two indicated five-minors, alternated **without division** over all seven labels. Write $\Theta_i$ for the pure theta sum on factor $i$. With $d$ the Chevalley–Eilenberg differential inserting $[X_r,X_s]$ in front with sign $(-1)^{r+s}$ for $r<s$ and merging momenta, the identity is
$$
   \Theta_i-\frac{M_{ii}}{23040}
     =d\!\left(-\frac{P_i^{(1)}}{9216}
        -\frac{5P_i^{(2)}}{995328}
        +\frac{41P_i^{(3)}}{2488320}\right).
$$

| Row | Block lengths | First minor | Second minor |
|---|---|---|---|
| 1 | $2,2,3$ | 01245 | 02346 |
| 2 | $3,4$ | 01235 | 01246 |
| 3 | $7$ | 01235 | 01346 |

These are preimages in the ordinary Chevalley–Eilenberg convention. In the [Hamiltonian convention](tree.md) $Q_0A=+A^2$ acts by $-d$ on a pure gauge cochain. Thus the action uses the displayed pure-gauge combination with its given sign and $-H/(34560\lambda)$ for the closed insertion. The [equations with external closed fields](tree.md) fix additional terms.

## Why five evaluations prove the identity

All terms on one factor are invariant alternating tensors in the colours and positive momentum polynomials of determinant weight two, modulo conservation. Positivity means every input occurs at least once. It holds for the graph numerators directly. In $dP$ the terms with an undifferentiated new input cancel by colour invariance.

For $s$ slots let $W_s$ be the permutation representation modulo its constant line. Without positivity the weight-two determinant multiplicity is the Schur module $S_{(2^5)}W_s$, by the polynomial Cauchy formula. On a permutation of cycle lengths $m$ its character is $e_5^2-e_4 e_6$ by the dual Jacobi–Trudi identity, where $e_j$ is the coefficient of $t^j$ in
$$
             \frac{\prod_{\substack{m\\\mathrm{cycles}}}(1-(-t)^m)}{1+t}.
$$
Use zero if $s<6$.

To impose positivity resolve the tensor of positive ideals by tensoring the elementary resolutions given by all polynomials mapping to evaluation at zero. Imposing total momentum preserves this computation at weight ten. A free slot makes the tensor free over total momentum. A tensor of $s$ positive ideals has positive Koszul homology in degree $j$ equal to exterior degree $s+j$ on five generators, of weight $s+j\le5$, by the successive [Koszul shifts](../../taxonomy/10d-order-three/exchange/primary/modules.md#freeness-of-the-quotient). The all-zero evaluation has the same bound. Thus at weight ten take inclusion–exclusion after balancing. Only unions of cycles contribute to the trace of a permutation, with one minus sign for each removed cycle from the alternating resolution and its slot permutation.

The trace of a slot permutation on the invariant colour tensors is the trivial multiplicity in the product over its cycles of $\chi_{\rm ad}(g^m)$, by compact averaging. Each factor has eight zero weights and the 240 roots multiplied by $m$. [characters.py](characters.py) computes the product by Weyl character straightening. Add each weight to the highest weight shifted by the Weyl vector, reflect to the dominant chamber with its reflection sign, and discard walls. The inner product of the two partial products extracts the trivial multiplicity since all $E_8$ representations are self-dual. For two factors distribute each cycle wholly to one of the two copies.

Average the product of the colour and positive characters against the permutation sign. The [character table](characters.log) gives

| Arity | Unrestricted momentum | Positive momentum | Positive alternating on one $E_8$ | On two copies |
|---:|---:|---:|---:|---:|
| 6 | 1 | 1 | 0 | 1 |
| 7 | 21 | 14 | 3 | 12 |
| 8 | 196 | 56 | 5 | 18 |
| 9 | 1176 | 84 | 2 | 8 |
| 10 | 5292 | 42 | 0 | 2 |

The five columns used in [eight.py](eight.py) are the differentials of the three rows and two additional eight-input cochains defined in the same way with data $(2,6;01236,23457)$ and $(8;01236,01457)$. For probes in the $D_8$ root subalgebra use consecutive cycles of rotations $T_{ij}=E_{ij}-E_{ji}$ in matrix units on disjoint coordinate sets. A two-cycle uses $T_{ij},T_{ji}$. The two momentum lists are in the replay. The evaluation matrix has determinant
$$
                    85815628963652419848155588198400 .
$$
Hence these probes separate the entire one-factor space, including invariant tensors that do not arise from defining traces. As a further check the differentials of the two extra columns on the nine-input probes $(2,7)$ and $(9)$ give $\operatorname{diag}(-5875968,-5530112)$. Thus in this single-factor positive complex the degree-eight cohomology vanishes.

## The spin contribution to the theta graphs

Under $D_8$, the adjoint decomposes as the 120 rotations and one 128-dimensional chiral spinor. The integral roots and the half-integral roots give these two summands. In the chiral spin representation use $\rho(T_{ij})=\Gamma_i\Gamma_j/2$ for $i\ne j$, with Clifford generators squaring to one and mutually anticommuting for distinct labels. The invariant metric on the rotations is $\operatorname{tr}_{16}$, by the second root moment. Use an orthonormal spinor basis for the invariant form restricted to spinors. The action matrices are then skew.

The all-rotation contraction is read from the [orthogonal table](../open_theta.json) at rank sixteen. The remaining possibilities have one rotation path $L$ and two spinor paths $P,Q$ in cyclic order at the endpoints. Write $P,Q$ also for the products of spin matrices acting along those paths, with the first action on the right. Write $L(T)$ for the successive adjoint actions on a rotation $T$. Summing the spinor indices at the two trivalent vertices gives the colour factor before the common Wick sign
$$
       \frac12\sum_{\substack{i<j\\\mathrm{rotation\ basis}}}
           \operatorname{tr}_{128}\!\big(\rho(T_{ij})Q^t\rho(L(T_{ij}))P\big).
$$
Indeed the inverse rotation metric is $-1/2$ and transposing the first skew action gives the other minus sign. There are three choices of rotation path. The external and edge-slot order gives the same Wick sign as in the all-rotation term.

Expand the adjoint actions as commutators. For a Clifford word $U$ of reduced grade $k$,
$$
 \sum_{\substack{i<j\\\mathrm{rotation\ basis}}}\rho(T_{ij})U\rho(T_{ij})
         =\frac{16-(16-2k)^2}{8}\,U .
$$
Each pair with exactly one label in the reduced word contributes $+1/4$, the others $-1/4$. The remaining eight rotations have Clifford product equal to a scalar times the identity since every cycle label occurs twice. Their sign is the parity of interchanges of pairs sharing just one coordinate. The replay checks the contraction also by direct summation over 120 rotations on selected terms, and computes the gauge differential both before and after deleting the undifferentiated terms.

The [five evaluations](eight.log) use all $8!$ assignments and the [same signed graph kernels](../open_theta.py) as in the orthogonal calculation. At cycles $(2,6)$ the pure theta sum equals $-179669/720$ and the diagonal mixed wheel gives $+179669/720$. The three differential columns vanish on that probe.

Run `python3 -IB characters.py | cmp - characters.log` and `python3 -IB eight.py | cmp - eight.log` in this folder after installing the repository package, NumPy and SymPy.

Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
