# Independent review of one-flavour lifts through level 24

**Result.** I find the [one-flavour cycle](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/README.md), its [prescribed representative](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/prescribed.md) and the [five-charge theorem](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/family.md) valid in the absolute boundary fan prescription. The physical ranks in the five charges are 1,333 for traceless matrices and 75,531 for full matrices. Normalized integration is onto **closed physical cochains** in this family already with one auxiliary flavour. The [extension through level 24](#extension-to-all-levels-through-24) gives 104,021 and 4,485,151 physical classes respectively, including the vacuum. This conclusion leaves the cohomology of the kernel open. It uses the [gauged relative differential](2026-12-13-quantum-brane.md) and gives no independent derivation from bulk dynamics.

The [replay](2026-12-13-one-flavour.py) uses Python's standard library. Its only mathematical inputs on disk are the [classical primitive](../../explore/twisted-holography-N4/finiteN_k2/threshold/primitive.json) and [first-order correction](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/primitive.json). It imports no repository solver or rank tables. Reproduce the [receipt](2026-12-13-one-flavour.json) in this directory with

```sh
python3 -B 2026-12-13-one-flavour.py > /tmp/one-flavour-review.json
cmp /tmp/one-flavour-review.json 2026-12-13-one-flavour.json
```

## Contact, marked operations and the corrected chain

The marked identities used here are the [Leibniz rule](../../sources/LLC_main.tex#L2849) and [common-root identity](../../sources/LLC_main.tex#L2979) for the absolute local operations. The extra gauge contribution must be accounted for when a meson has colour indices. The following facts suffice.

* A cycle of interactions annihilates itself by the redundant odd-coordinate delta. For a component with $v$ interaction vertices and $v-1$ internal edges the valence bound gives at least $2v-2(v-1)=2$ spokes to insertions. In the subspace without the top letter, each spoke contributes at least one odd variable, leaving at most one for all the surviving fields on that component. A direct contraction contributes no new letter.
* A surviving cubic field at a bivalent interaction cannot be a bare ghost. At zero momentum the two incident currents depend on the incident lengths only through their sum. A relative variation of the lengths at fixed sum annihilates the current measure even in the presence of polynomial current insertions. This part of the argument remains valid with top letters.
* On a joint invariant without top letters the extra absolute term at the grounded insertion is $c^A L_A$ acting on its physical part. A spoke consuming the bare ghost $c$ saturates the entire odd volume. A direct contraction of it requires a top letter. The grounded position gives no displacement to differentiate an untouched ghost. Thus this term has zero ghost-independent part in the product. The contact $J_A F^A$ also vanishes in the subspace. The auxiliary differential and the empty-generator relations pass through a physical left factor with the ordinary graded sign.
* For invariant physical products which do use top letters, the absolute product still produces no bare ghost. For a free physical cycle $V$ the extra $m^2J_AF^AV$, where $m=\bar\psi\psi$, is the empty two-antifield action on $m^2(\bar\psi t_A\psi)F^AV$ modulo the removed empty products. This is the vacuum calculation, so it does not require the stronger meson Leibniz rule in this larger space.

I evaluated the differential by assigning row and column indices to each individual token. Each matrix entry with indices $a,b$ has trace-dual matrix unit $E_{ba}$. The script identifies equal indices, follows the remaining cycles and open chains, and supplies a factor two for each free summed index absent from all remaining factors. The signed odd list includes endpoints and both output letters. It therefore checks the orientation independently of the production reconnection algorithm. For the derivative-free triangle the two derivative assignments on the output and first insertion have signs $-,+$. The check against the first fan on all 36 ordered off-diagonal pairs gives 24 nonzero defects, each cancelled by the tree variation of the triangle.

The classical and corrected equations pass separately for all three rotations. The support sizes before the final sum are

| Antifield count | Tree on correction | First fan on old column | Auxiliary differential on next correction | Empty action |
|---:|---:|---:|---:|---:|
| 0 | 14 | 0 | 0 | 0 |
| 1 | 0 | 206 | 206 | 0 |
| 2 | 60 | 347 | 505 | 427 |
| 3 | 0 | 0 | 0 | 0 |

The first row gives exactly the intended 14-term triangle sum. The other rows cancel. The first correction to the primitive has first odd-coordinate count zero in this orientation, excluding further terms. Centering the bilinear changes it only by central products, whose tree and fan variations vanish.

The sign for a swap after $s$ preceding odd factors is $(-1)^s$ in the chosen homotopy, cancelled by the Leibniz sign on differentiation. Including the common-root sign, each differentiated swap is the sum of the original and swapped word. The three weights $1,-1,1/2$ therefore retain the original word alone when the last swap interchanges equal factors. The other two cyclic reorderings use two swaps each. The thirteen swaps leave only the sum of the three diagonal differences multiplying the same suffix, hence zero. A marked product of order $n$ has $n$ cubic vertices and $2n$ physical contractions. The corresponding two-mark homotopy has $n-1$ and $2n-1$. Both lower each odd count by $n$, and the two length changes are $-n$ and $-n-1$. The $n$ chord measures add $n$ jets in each direction, with displaced input derivatives preserved. Thus the completed threshold image stops at order four and has length $7-r$ at order $r$.

The replay constructs all 8,610 leading terms. Removing the antifields and dividing the integral by $2!$ leaves 24 trace terms. On traceless Pauli matrices these give 81 nonzero coefficients, zero tree variation and an increase in incoming rank from 47 to 48. With generators $\sigma_i/2$ the two bilinears contribute $(\mathrm i/2)^2$, and the cubic contributes $\mathrm i^3\mathrm i/4=1/4$ in the scalar-vector convention of the threshold calculation. The product gives $-1/16$ times the threshold operator. Each additional stabilized flavour multiplies the unnormalized result by $2!$.

## Independent cohomology calculation

I used the Pauli multiplication law $\sigma_a\sigma_b=\delta_{ab}1+\mathrm i\epsilon_{abc}\sigma_c$. At each multiset of Taylor labels I computed the exact number of colour singlets by coupling spin-one representations. An even label of multiplicity $m$ has spins $m,m-2,\ldots$ down to zero or one. An odd label of multiplicity one or two has spin one, and multiplicity zero or three has spin zero. Each tensor product of spins $a,b$ contributes one copy of every spin from $|a-b|$ to $a+b$. The matrix of contraction tensors uses metric pairs and, in odd length, one alternating triple. At every multiset these columns reach the singlet count modulo $1{,}000{,}003$.

The differential is evaluated backwards on independent output coefficients. Merge two distinct colours with disjoint odd labels, retaining the remaining colour with the alternating symbol. The reverse ordering contributes equally, giving a factor two. The overall $\mathrm i$ is common to the whole differential and can be dropped. Move the two factors to the front with their graded signs, then move the merged letter into its sorted position. For a repeated even ancestor include its full derivative multiplicity. The ordered tree split for coordinate monomials of parities $a,b$ has sign $(-1)^{a+ab}$ times the odd-coordinate sorting sign. These entries yield modular rank lower bounds by sparse elimination.

For the independent cycle lower bounds I generated all Taylor coefficients of $\operatorname{tr}((\partial_i C)(\partial_j C))$ by differentiating both monomials. I checked their tree variations in free words and their first fan using rational simplex integrals. For example powers $u^i v^j$ in the expanded two-variable displacement contribute $i!j!/(i+j+2)!$. This gives 17, 97, 241, 257 and 16 independent quadratic generators in the five charge boxes.

The [all-jet proof](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/quadratic.md) also passes a sign check. On ordered input monomials of parities $a,b,d$, the three polarized cyclic terms have sign exponents $b+ab+ad+bd$, $b+bd$, $b+ab$. The resulting functional on one-forms kills exact forms. Positive-degree Euler contraction identifies it with a functional of the exterior derivative. For coordinate parities $u,v$ the relative sign between the polarized derivative trace and that two-form coefficient has exponent $a+b+v+uv$, constant in the fixed charge. With two equal odd derivatives there is an additional factor two. In the fan the two differentiated odd delta kernels together have degree at least four in the three odd differences and vanish. This also explains closure beyond the finite tests.

Diagonal evaluation kills tree boundaries because the odd superfield squares to zero there. The replay adjoins the generators one at a time with all their powers and eliminates the resulting diagonal scalar polynomials. Their rank and the two adjacent differential ranks exhaust the exact dimension at every length, with precisely the one extra length-seven class verified above. The shifted boxes contain 111 sorted subcharges. Including the unshifted box adds 15, and the replay computes all 126 directly. Every modular lower bound is thus sharp in characteristic zero.

For the full matrix count, the scalar letters split as a free graded-commutative factor. If $c_n(q)$ counts scalar monomials of length $n$ and charge $q$, the logarithmic derivative of the length generating series gives
$$
 n c_n(q)=\sum_{j=1}^n\sum_X (-1)^{(j-1)|X|}c_{n-j}(q-jw_X).
$$
Here $X$ runs over the scalar Taylor letters, $|X|$ is parity, $w_X$ its charge, and only $c_0(0)=1$ is nonzero at length zero. Convolving with the traceless rows gives

| Shift | Traceless cohomology | Full matrix cohomology |
|---:|---:|---:|
| 0 | 11 | 1,757 |
| 1 | 291 | 25,134 |
| 2 | 792 | 40,070 |
| 3 | 234 | 8,445 |
| 4 | 5 | 125 |
| Total | 1,333 | 75,531 |

As a further check, in the prescribed lengths I independently solved the free quadratic kernel and adjoined the products to the incoming matrix on all Pauli colours. The incoming, augmented and outgoing ranks are respectively $(870,1042,2171)$, $(1929,1929,4411)$, $(329,510,1397)$ and $(10,10,19)$. Thus the possible new centered classes at these stages have dimensions $172,0,181,0$.

## Passage to the full differential

The order-$n$ differential increases the shift by $n$ and changes length by $1-n$. Filter by minimum shift. Every graded cohomology basis element now has a quantum cycle with that leading term, using marked quadratic and central products or the exceptional corrected primitive. Mapping this graded basis with zero differential to the chosen cycles is a quasi-isomorphism on each graded piece. The five successive exact sequences of filtered complexes imply the same for the full map. This argument works over the polynomial and power series rings because the classical complexes split over the ground field. The alternating sums in length plus shift are 281 and 279.

For a prescribed representative subtract the indicated combination of integrated cycles. If the remainder is the physical boundary $qP$, choose a free expression for $P$ by invariant traces. The relative boundary of its product with $m^2$ has exactly this normalized image by the chain map. To keep a fixed leading threshold lift one can do this at consecutive positive shifts, using centered trace representatives throughout. This proves surjectivity on representatives. The replay verifies the spanning and correction mechanisms and does not reconstruct every term of the 75,531 completed representatives. The separate archive check is provided by the production `prescribed.py --archive`.

## Extension to all levels through 24

For a Taylor letter with odd-coordinate subset $S$ and jet orders $x,y$, its level is $2|S|+3(x+y)$. The preceding argument extends to every charge through level 24. Here is an independent justification of the reduction to balanced counts.

Fix word length, total odd-coordinate count $a$ and total jet count $b$. The change of coordinates in the three odd and two even variables preserves the tree differential and the subspace of products of quadratic cycles. Consider the quotient of traceless tree cohomology by this subspace. All its weights are ordinary coordinate counts, choosing the action on coefficient labels. If a nonzero weight vector has counts $w_i-w_j\ge2$ within either group of coordinates, the elementary lowering matrix $E_{ji}$ acts injectively on this weight. Indeed the corresponding $\mathfrak{sl}_2$ Cartan weight is positive, and the lowering operator has kernel only at the lowest weight in each irreducible string. The resulting nonzero weight has one fewer unit at $i$ and one more at $j$. The sum of squares of counts decreases. Repeating in each group reaches a weight with all counts differing by at most one within that group. Permutations put them in increasing order. Thus any nonzero quotient is detected in the balanced weight. This argument uses the symmetry of the **classical** differential only.

There are 61 pairs of nonnegative totals with $2a+3b\le24$. The 126 previously tested charges include 57 of their balanced weights. For the other four the independent replay gives the following traceless cohomology. The last row checks the adjacent weight of the exceptional class separately. All unlisted lengths vanish.

| Charge | Length 2 | Length 4 | Length 6 | Length 8 | Length 10 | Length 12 |
|---|---:|---:|---:|---:|---:|---:|
| $(3,3,4;0,1)$ | 0 | 0 | 23 | 26 | 6 | 0 |
| $(2,2,3;1,2)$ | 0 | 30 | 341 | 46 | 0 | 0 |
| $(1,1,2;2,3)$ | 1 | 173 | 109 | 0 | 0 | 0 |
| $(0,0,1;3,4)$ | 2 | 14 | 0 | 0 | 0 | 0 |
| $(3,4,5;0,0)$ | 0 | 0 | 1 | 4 | 4 | 1 |

At $(3,4,5;0,0)$ the two adjacent ranks at length seven add to $28+68=96$, the entire cochain dimension. Each of the six root operators therefore kills the balanced length-seven class at $(4,4,4;0,0)$. Its line transforms by the fourth power of the determinant in the coefficient-label convention. Remove this stable line in the quotient. No balanced weight remains, so there are no further classes. In particular the only traceless odd-length class through this level is the threshold class. The same balancing argument gives injectivity of restriction to the diagonal on even-length cohomology, since its kernel is stable and all balanced even classes are separated by that restriction.

As an independent count I used the Euler characteristic by **word length**. For a letter $X$ of level $d_X$ put one factor at each of the three colour Cartan weights $m=-1,0,1$. In the formal series in level variable $t$ and weight variable $z$ the factors are
$$
 \begin{cases}
 (1+t^{d_X}z^m)^{-1} & X\text{ even},\\
 1-t^{d_X}z^m & X\text{ odd}.
 \end{cases}
$$
For their product, the coefficient of $z^0$ minus that of $z^1$ counts signed singlets. Add $2t^{24}$ for the unique odd-length class. This gives unsigned traceless dimensions. Multiply by the ordinary unsigned central series with one factor $(1-t^{d_X})^{-1}$ per even letter and $1+t^{d_X}$ per odd letter. This last multiplication is after correcting the odd-length class, since central monomials can have either length parity.

| Scope | Traceless | Full matrices |
|---|---:|---:|
| Level 23 | 23,406 | 1,091,004 |
| Level 24 | 35,076 | 1,814,578 |
| Levels 0 through 24 including the vacuum | 104,021 | 4,485,151 |

The [receipt](2026-12-13-one-flavour.json) gives every level separately. Every marked lift preserves the level. The same finite filtration by decreasing odd-coordinate count and the same normalized preimage of a boundary apply to this enlarged set. These are therefore physical quantum dimensions, and one-flavour surjectivity holds throughout this range.
