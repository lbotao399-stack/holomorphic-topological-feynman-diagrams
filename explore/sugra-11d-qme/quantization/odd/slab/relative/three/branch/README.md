# Ordered tests at relative degree three

Work first on the primary quotient at $r=0,1,2$ in [the pairing filtration](../../pairings.md). For an ordered basis $e_i$ with dual $e^i$, take $k=e^5$, $u=e^3$, $v=e^4$. Use $r$ primary polarizations with $k(X)=1$. Of the others use $p$ with $(u(X),v(X))=(1,0)$ and $q$ with $(u(X),v(X))=(0,1)$, where $p\ge q$. The remaining $n=h-r-p-q$ ordinary polarizations are in the first two directions. All vectors are transverse to their momenta. Denote by $D_j$ the determinant of the first $j$ coordinates of $j$ momenta in their indicated order. Write $\Omega$ for the volume form of the ordered basis.

The integer stored for a test sector is $100r+10p+q$. Within the sector a shape gives the nondecreasing excesses in each of the four lists, in the order ordinary, $u$, $v$, $k$. The sum of the excesses is fifteen. The [sampling table](branch.table) prescribes trial sizes. The [branching calculation](branch.cpp) distributes each [primary dimension](../primary.log) over the rows of this table, using the successive third and fourth row increments of a Young diagram starting at $(1,1)$. The grid uses the field of order $100000193$ and nineteenth roots. No upper bound is inferred from that calculation. The ranks below are tested on actual columns over the field of order seventeen.

## Columns and their support

Use $r$ factors $k(X)$ on the primary slots. Use also the bivector $\beta=(k\wedge u\wedge v)^\sharp$, where $\sharp$ is contraction with the inverse volume. At this frame $\beta$ is the wedge of the first two basis vectors. For $p=0$ contract $\beta$ with two momentum labels. For $p>0$ make $p$ exterior products of vectors, each of length three or four. Put two horizontal entries in each product, using the two slots of $\beta$ and $2p-2$ distinct ordinary slots. The two slots of $\beta$ may be in separate products, with antisymmetrization. Put one $u$ slot in each product and one $v$ slot in each of $q$ distinct products. In each product the ordinary excesses must be at most the $u$ excess, in turn at most the $v$ excess when present. Contract each exterior product with the same number of momentum labels.

Complete the column with $2-r$ determinants containing $k$, another $1+r$ determinants of five momenta, and one momentum pairing for each unused ordinary polarization. Use every vector momentum of excess $a$ exactly $a+1$ times. Alternate the vector arguments, keeping the prescribed multidegrees in each term. There are three occurrences of $k$, the potentials are alternating and transverse, and the determinant weight is four. These constructions are full symbols before restriction to the chosen frame.

Test smaller $p+q$ first and then smaller $q$ at the same sum. More generally any order consistent with increasing $p+q$ and $q$ in the product order suffices. Indeed, each exterior product of length three needs an active vector since the common kernel of $k,u,v$ has dimension two. Each product of length four needs two active vectors, one of each kind. At the first possible counts the assignment maximizes the total active excess, and then the $v$ excess, by using the largest entries of each product. In the test order use decreasing total marked excess, then decreasing primary excess, then decreasing $v$ excess. At equal weights only the original three marked lists can occur. This follows product by product since each chosen excess sum is bounded above by its original value.

The strict bracket preserves these tests. At fixed primary count the primary bracket just transports a primary slot or acts away from the primary slots. At fixed $p+q$ and $q$, any bracket of two additional active vectors loses an active argument. A bracket between an additional active vector and a primary vector likewise loses an active or a primary argument. An ordinary vector of excess $a$ acting on any mark of excess $b$ tests a slot of excess $a+b$ at the source. Only the bracket of two ordinary vectors leaves all marked excesses unchanged. Hence a delayed source column has zero entries on earlier tests whenever its first possible bracket contribution has not been reached.

## Evaluation

Take the ordinary polarization at momentum $l$ to have components $(-l_2,l_1,0,0,0)$. The samples have $(l_1,l_2)\ne(0,0)$, so marked polarizations can also be made transverse by adjusting a horizontal component. At the first possible active counts all horizontal corrections to marked polarizations drop out. In a length-three product the three directions are $1,2,3$, and in a length-four product they are $1,2,3,4$. The ordinary pairings and the horizontal two-vector determinants each give $D_2$ on the corresponding two momenta. Splitting the two slots of $\beta$ between products gives the same two-vector determinant by antisymmetrization.

Thus each term is a product with the following multiplicities.
$$
\begin{array}{c|rrrr}
& D_2&D_3&D_4&D_5\\\hline
 & n+1-p&p-q&2+q-r&1+r
\end{array}
$$
To evaluate on another marked list of the same counts, assign polarizations of each kind to the roles above. In each exterior product the multiset of excesses must be unchanged. Sum over the internal assignments of momenta realizing the original excesses. These assignments have positive sign since their signs from alternation and from the exterior product cancel. Keep the sign of the outer permutation of the roles. Arrange the horizontal entries in each exterior product in increasing order of input position, so each physical assignment is counted once.

For ordinary input $i$ and input $j>i$ write $l_i,l_j$ for their momenta. Replace the fused momentum by $z l_i+l_j$. For ordinary $j$ the bracket polarization is
$$
 l_j(X_i)X_j-zl_i(X_j)X_i
   =D_2(l_i,l_j)(X_j+zX_i).
$$
The vector in parentheses is exactly the normalized polarization at the fused momentum. For marked $j$ the marked component is multiplied by the same $D_2(l_i,l_j)$. Compute the coefficient of $z^{a_i+1}$ by averaging against $z^{-a_i-1}$ over a power-of-two subgroup of $\mathbb F_{17}^\times$ of order strictly larger than both $a_i+1$ and $a_j+1$. The degree is at most $a_i+a_j+2$, which excludes a second congruent exponent. The numerical comparison [expands the determinants and permutations](literal.cpp) independently using all sixteen nonzero field elements. At seven and eight slots [284 comparisons](literal.log) agree, including 73 nonzero cases with reassigned roles. Use the bracket sign $(-1)^{i+j}$ with positions starting at zero, then the sign of restoring the shape order.

## Rank bounds

For the incoming test and separately for the outgoing test, add fresh columns only once they vanish on all preceding rows. For a matrix of tested columns $M$ keep any rows $K$ satisfying $MK^{\mathsf T}=0$. In a larger matrix with bottom blocks $B,C$ and new columns zero on the preceding rows, the next increment is at least $\operatorname{rank}(BK^{\mathsf T}\mid C)$. A subsequent kernel row $(P,R)$ is stored as $(PK,R)$. The number retained can be chosen using the incoming counts, or the previous rows can all be dropped. Neither choice presumes a completeness or a maximality assertion.

The [matrix assembly](outgoing.hpp) adds all fusion profiles reaching a column, including contributions to a newly introduced column. The products contain at most twelve determinants before the numerical coefficient. The logarithms modulo seventeen sum to at most $13\cdot15<255$ and the zero argument is represented by 255 with saturated addition. Accumulation before reduction uses at most $4095\cdot16<2^{16}$ per unsigned 16-bit lane. The panel products have inner dimension at most $60000$, with $60000\cdot16^2<2^{24}$. Each rank lower bound therefore concerns an actual minor modulo seventeen. To lift the trial arguments to characteristic zero take integral momenta lifting the samples, normalized horizontal polarizations and transverse corrections for marks over the localization at seventeen. The coefficient extraction and the signed contractions have these reductions. No lifting of a computed kernel vector as a kernel vector in characteristic zero is used.

## Checking the middle space

For every list of excesses at eight slots the [basis test](span.cpp) constructs independent columns using only rows of the same lists and the first possible active counts. Place the lists in the order above. The resulting evaluation matrix is block triangular. Distinct lists with the same weights do not interact on a diagonal block, since equality in all three excess inequalities forces the same excesses in each product. At the three primary counts the independent column totals are
$$
\begin{array}{c|r|r}
 r&\text{blocks}&\text{independent columns}\\\hline
 0&548&689605\\
 1&998&1606232\\
 2&1060&862378
\end{array}
$$
The totals equal the [independent character dimensions](../#relative-degree-three) of the primary quotients. Thus [at zero](span0.log), [at one](span1.log) and [at two](span2.log) these columns are bases over the rationals. This argument uses no spanning claim about seven or nine slots. The columns used for separate bracket lower bounds can be sampled independently.

## Two primary pairings

On $F_2/F_3$ write $b_h$ for the strict vector bracket out of $h$ vector slots. Each column of the [incoming](incoming.hpp) and [outgoing](outgoing.hpp) tests is lifted before taking a bracket. The resulting lower bounds are

| Sector | Middle dimension | Incoming | Outgoing |
|---|---:|---:|---:|
| 200 | 38806 | [9511](u200.log) | [29287](o200.log) |
| 210 | 264461 | [42930](u210.log) | [221531](o210.log) |
| 211 | 239101 | [24217](u211.log) | [214884](o211.log) |
| 220 | 193764 | [14474](u220.log) | [179290](o220.log) |
| 221 | 122428 | [3903](u221.log) | [118525](o221.log) |
| 222 | 3818 | 0 | [3818](o222.log) |
| Total | 862378 | 95035 | 767335 |

Order sector 220 before 211. In 211 one length-four product requires both extra directions. It vanishes on every 220 probe.

For a second test use all 200 probes in the outgoing calculation and only 210 probes with $u$ excess at least five. Let $T$ denote this combined evaluation, $I$ the image of $b_8$ and $J$ the part of that image obtained by applying $b_8$ to the subspace vanishing on 200. All 200 source coordinates of such a cochain vanish by the basis test above. At 210 the unique additional active vector occurs in the exterior product with $\beta$. Its excess cannot increase under the bracket. All later sectors vanish on this test. Thus the second part of $T$ on $J$ factors through just $4983$ middle coordinates. The [incoming cut](cut.cpp) uses the same restriction on the source and gives [rank at least 1457](cut.log) in those coordinates. By $b_8 b_7=0$,
$$
                 \dim T(J)\le 4983-1457=3526 .
$$

The [joint test](link.cpp) keeps 24 combinations annihilated by the 200 rows modulo seventeen. For the 210 rows it [evaluates the full bracket](cross.hpp) on those columns. In particular when the extra active vector fuses with an ordinary vector both parts of the bracket polarization enter its pairing. The [literal comparison](both.cpp) agrees on [630 trials](both.log), of which 558 are nonzero. The [joint transcript](link.log) gives rank $3526$ on the projected 210 columns and $3534$ with the 24 additional columns. This lower bound again lifts by a minor of the original test. The retained combinations are only used in the modular elimination.

Since $J\subset I$ the kernel of $T$ in $I$ contains the kernel in $J$. Using the remaining five outgoing ranks on $J$ gives
$$
\begin{aligned}
\dim I &\ge \dim T(I)+\dim J-\dim T(J)\\
 &\ge 29287+3534+(767335-29287)-3526=767343,\\
\dim H^8(F_2/F_3)&\le862378-95035-767343=0 .
\end{aligned}
$$

The ordered columns and the diagonal literal test are due to `mt_five_review`. The [replay](replay.py) requires C++20 and Accelerate or CBLAS. Run `python3 -IB replay.py --check` for table regeneration, both literal comparisons, the incoming cut and transcript arithmetic. Use `--span 2` for the basis at primary two, `--single 8 210` for a diagonal test or `--joint` for the coupled calculation. The default runs every test in this directory sequentially.
