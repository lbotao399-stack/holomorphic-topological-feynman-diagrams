# Point transport at determinant nine

Use $s$ symmetric copies of the free closed two-form $D$ with all Taylor coefficients. In positive vector degree $h$ use $45+h$ spatial indices, including the undifferentiated covariant tensor at the point. This tensor has the ordinary Jacobian action. Write $E$ for the five-dimensional space of first derivative symbols. The following point transport groups vanish.

| $h$ | $s$ | Undifferentiated tensor |
|---:|---:|---|
| 3 | 6 | Scalar |
| 3 | 5 | $\Lambda^2 E$ |
| 4 | 6 | $E$ |
| 4 | 5 | $\Lambda^3 E$ |
| 4 | $7-t$ | Every Schur type $\mu$ of size $2t$ and width at most $t$, $1\le t\le4$ |

The first four rows are used in the [spatial descent](../one-mark-descent.md). The last tests all possible unsourced first-jet tensors on $2t$ open letters with the remaining letters in metric currents. It does not treat derivatives on a product of two marked traces.

## The quadratic complex

For a passive type $\mu$ padded to length five, keep highest weight
$\tau=(9-\mu_5,\ldots,9-\mu_1)$ on the remaining symbols. The scalar has $\mu=0$. In the split linear and nonlinear vector algebra the positive linear cohomology can contribute only its degree-three generator on relative degree zero or one. The [rank-four contraction](../../marked-scaling.md#point-assertion) removes these terms on the symmetric coefficients. Indeed the marked type embeds in a product of at most four exterior powers, by its columns. For $v$ vertical ghosts and $b$ vertical marked indices the base degree is
$$
                         90+10v-10b\ge50 .
$$
Restriction is injective in these low degrees since the complement has codimension three. The relative and absolute groups agree there.

Filter the remaining relative problem by the sum of vector orders minus one per vector. The [passive calculation](../passive.md) puts the entire middle term at excess $h$. Test the first differential on the quadratic rows at $h-1,h,h+1$. Let $X$ be the dual of the divergence-free quadratics and $K_j^*$ the [exterior quotient](../../../../odd/quartic/bracket.md) by the transposed bracket. The symbol of a closed two-form with $m-1$ additional derivatives is
$$
 T_m=\ker\big(\operatorname{Sym}^m E\otimes E
                 \longrightarrow\operatorname{Sym}^{m+1}E\big),
 \qquad m\ge1,\qquad T_0=0 .
$$
The [quadratic action](../../../../odd/sextic/#the-quadratic-action) on label $i$ lowers $m_i$ by one and multiplies by $X$ on the first factor of
$$
 K_j^*\otimes T_{m_1}\otimes\cdots\otimes T_{m_s},
 \qquad j+s+\sum_{\substack{1\le i\le s\\\mathrm{form\ labels}}} m_i=|\tau| .
$$
These actions anticommute. Each squares to zero in the quotient. After proving vanishing on an intermediate permutation projection, average a primitive over all the labels. All operations preserve the spatial highest weight.

## Two constant currents

In degree three use the [successive labelled calculation](../../../../odd/sextic/#taking-the-labels-successively). In degree four make the following change before the successive calculation. Denote by $d_i$ the quadratic action on the $i$th label. Project to $(m_1,m_2)=(1,1)$ modulo
$$
          d_1(2,1)+d_2(1,2)
$$
where the pairs on the right indicate the incoming spaces in the preceding cochain degree. This is a surjective chain map. The remaining label actions descend, by anticommutation. The kernel agrees with the original complex away from $(1,1)$ and there consists of the displayed sum.

First take $d_1$ on the kernel by filtering by the sum of the other momenta. At $(2,1)$ its nullspace is unchanged. At $(1,1)$ its cohomology is the image of $d_2(1,2)$ modulo the intersection with $d_1(2,1)$. On this first cohomology take $d_2$ by the same procedure. The map from $(1,2)$ is onto the new $(1,1)$ term and has exactly its original kernel, since the latter target embeds into the original $d_1$ cohomology. Thus the twice reduced kernel agrees with the original successive calculation off $(1,1)$ and is zero there. The identification commutes with all further label actions. In particular the test at $(1,2)$ **retains** its entire outgoing map. It suffices to show vanishing on this kernel with all labels distinguished.

For the projected complex impose symmetry of the first two currents. With $\sigma$ their transposition, its coefficients can be taken as
$$
 (K_j^*\otimes T_1\otimes T_1)/
        \big(d_1(2,1)+\operatorname{im}(1-\sigma)\big).
$$
The other incoming image is the transpose of the first. Coinvariants equal invariants since two is invertible. Multiplication by $X$ on the left descends through both relations. Taking symmetric parts of the short exact sequence and then its cohomology proves the required reduction.

The [exchange calculation](pair.py) first divides out $d_1(2,1)$, then projects all raw transposition relations, including those from discarded columns. To compute $\sigma$ on an initial weight and a final weight, append two exterior pairs successively in the highest-vector basis, retaining all intermediate weights. Exchange their two pairs of leading indices. Solve in the original basis and check the exchanged vectors in every component as well as the involution. Independently the alternating multiplicity after an initial type is obtained by adding vertical strips of sizes three and one and subtracting a vertical strip of size four, since
$$
 \Lambda^2(\Lambda^2 E)=S_{(2,1,1)}E,\qquad
 \Lambda^3 E\otimes E=S_{(2,1,1)}E\oplus\Lambda^4 E .
$$
The [independent check](exchange.py) agrees on all [4292 blocks](exchange.log) of the initial quadratic types through degree five, before pruning. At $j=4$ the two successive divisions in the target range leave $311$ out of $600$ and then $600$ out of $2116$ highest coordinates.

## Ranks

The [driver](test.py) uses the union of the necessary Pieri bounds for every target. At each successive label it checks any target ending there before going to a longer target. The two degree-three weights and the twenty-three degree-four weights have the following [transcript](rank.log). The sums are over the indicated successive stages, counting highest multiplicities before the remaining labels. The final column counts coordinates passed to further tests.

| Degree and branch | Stages | Blocks | Middle | Incoming | Outgoing | Passed on |
|---|---:|---:|---:|---:|---:|---:|
| 3, labelled | 45 | 2342 | 37223 | 3958 | 33019 | 246 |
| 4, kernel | 106 | 5108 | 201367 | 29167 | 171565 | 635 |
| 4, symmetric quotient | 22 | 1258 | 126910 | 13683 | 113188 | 39 |

For example the quotient at third momenta six and seven gives
$$
          3160+19511=22671,\qquad 3182+23829=27011 .
$$
The only continuations of that quotient have third momentum $1,4,5$ with middle remainders $37,1,1$. The fourth label removes them all. Across all branches every terminal remainder is zero. The finite filtrations therefore prove vanishing of the quadratic test.

The original quadratic products have the [rational comparison](../../../../odd/sextic/replay.py). Both primes exceed the tensor degrees here, also after replacing the at most five dual slots by exterior fourth powers. Thus the original weight and permutation projections split over the local rings at these primes. Vanishing on the reduction of the **original** quadratic complex implies vanishing in characteristic zero by the two rank inequalities. No lifting assertion for a basis in a successive quotient is used.

## Replay

With Python and python-flint, the [short check](check.py) audits the saved arithmetic only. The rank computation uses [the pure Python recoupling](../../../../odd/sextic/marked.py) with `--python`. Otherwise the [native code](hook.cpp) replaces the single quadratic-prefix recoupling, with a [sample comparison](speed.py) at the chosen prime.

~~~sh
python3 -IB check.py
python3 -IB exchange.py 1009 | cmp - exchange.log
python3 -IB exchange.py 1013 | cmp - exchange.log
python3 -IB test.py --prime 1009 --python | cmp - rank.log
python3 -IB test.py --prime 1013 | cmp - rank.log
~~~
