# Coupled incoming rank at relative degree three

Use the [ordered tests](../branch/) with $r$ primary pairings and $p,q$ vector slots detected by the third and fourth coordinate covectors. Write the sector as $100r+10p+q$, keeping the leading zeros below. At eight vector slots the [primary dimensions](../) are $689605$ at $r=0$ and $1606232$ at $r=1$. In this calculation $b_h$ denotes the strict bracket from $h$ to $h+1$ vector slots.

## Rank entering eight slots

The [separate tests](diagonal.log) have the following incoming ranks. Every rank given by the tests is a lower bound over the rationals.

| Sector at $r=0$ | $b_7$ | Sector at $r=1$ | $b_7$ |
|---:|---:|---:|---:|
| 000 | 3452 | 100 | 12551 |
| 010 | 29635 | 110 | 80393 |
| 020 | 40096 | 120 | 61925 |
| 011 | 26810 | 111 | 56259 |
| 030 | 3772 | 130 | 0 |
| 021 | 32438 | 121 | 29919 |
| 031 | 0 | 122 | 774 |
| 022 | 2146 | | |
| Sum | 138349 | Sum | 241821 |

In the [joint calculation](incoming.log), evaluate the retained kernel rows from $000$ also at $010$, then the joint retained rows at $020$. In sector $010$ the group with marked excess five contributes $1150$ ranks in place of $1149$. In $020$ the group with marked excesses $(2,7)$ contributes $16$ in place of $15$. The final ranks in these three sectors are
$$
 3452+29636+40097=73185.
$$
The columns for every later sector vanish on all three earlier tests. Thus, for the quotient at $r=0$ and then the quotient at $r=1$,
$$
 \operatorname{rank} b_7\ge 138351,\qquad
 \operatorname{rank} b_7\ge 241821
$$
respectively. No assertion about the span of the trial columns is needed.

## The extra evaluations

Use the dual basis $e^1,\ldots,e^5$, with $k=e^5$, $u=e^3$ and $v=e^4$. A horizontal polarization at momentum $l$ is $(-l_2,l_1,0,0,0)$ in the dual vector basis. A slot marked by one of the three indicated covectors has the corresponding unit vector corrected in the first available horizontal direction so that $l(X)=0$. At a target with $r$ primary pairings and exactly zero, one or two further marked slots, evaluate columns from a lower number of further marks as follows.

For a bracket at positions $i<j$, assign to the surviving position $j$ the momentum $z l_i+l_j$ and the full polarization
$$
            l_j(X_i)X_j-z l_i(X_j)X_i .
$$
For two horizontal inputs this is the horizontal polarization at the new momentum multiplied by the two by two determinant $D_2(l_i,l_j)$. For a primary slot $j$ only the fifth component is used, giving $l_j(X_i)$. A pair of primary slots loses a primary mark and gives zero.

For a source in $000$ or $100$ every other polarization enters through its ordinary pairing, even if it has a nonzero third or fourth component in the new test. For a source in $010$ or $110$ choose each possible remaining slot with a nonhorizontal component for the exterior product with $(k\wedge u\wedge v)^\sharp$, where $\sharp$ contracts with the inverse volume. On momenta $m_1,m_2,m_3$ and a chosen vector $X$ this product evaluates to
$$
  X^3 \det[(m_i)_j]_{i=1,2,3\,;\ j=1,2,3}
 +X^4 \det[(m_i)_j]_{i=1,2,3\,;\ j=1,2,4}.
$$
All remaining polarizations outside the primary slots enter through ordinary pairings. This accounts for both ordinary and marked assignments of the fused slot. Use the sign $(-1)^{i+j}$ for slots numbered from zero, the sign of restoring slot order, and the coefficient of $z^{a_i+1}$ for excess $a_i$. The [literal check](literal.cpp) expands all allowed permutations and uses all sixteen nonzero elements of the field. The [compressed test](crossing.hpp) uses the same root extraction as the [ordinary bracket](../branch/maps.hpp).

The [stage calculation](stream.hpp) admits an untested source at the first target group on which it can contribute. Separate fusion terms add modulo seventeen. Previous rows are carried by the [factored kernel](../branch/chain.hpp). At a transition between sectors of the joint incoming test, retain at most twenty-four of those rows. Each row is a combination annihilating the earlier test matrix over the field. These combinations certify the rank of the uncompressed test, so only the original columns and probes need to lift to characteristic zero.

## Replay

Use C++20 and Accelerate or CBLAS. Run `python3 -IB replay.py --check` for the scalar comparison and transcript arithmetic, `python3 -IB replay.py --joint incoming` for the joint test, or `python3 -IB replay.py --single 7 121` to recompute one diagonal entry. Running without arguments checks the full set of recorded tests.

## Rank leaving eight slots

For the first two sectors at primary zero, [the joint outgoing calculation](outgoing.log) uses all 32 retained rows from $000$ at the start of $010$. Its rank is at least
$$
                  4354+57029=61383.
$$
Restrict the incoming calculation to these first two sectors. The two bounds leave
$$
          7822+86757-3452-29636-61383=108
$$
as an upper bound on cohomology in this quotient. Higher active counts still impose constraints. Replay this calculation with `python3 -IB replay.py --joint outgoing`.

At primary zero every sector with at least three additional marks is exact at eight slots. This follows from the [diagonal tests](diagonal.log) and the ordered basis at eight slots,
$$
\begin{array}{c|r|r|r}
\text{sector} & \dim & b_7 & b_8\\\hline
030&45677&3772&41905\\
021&219562&32438&187124\\
031&20659&0&20659\\
022&29817&2146&27671
\end{array}
$$
In particular the subcomplex vanishing on all tests with at most two additional marks has vanishing cohomology at eight slots. At primary one the last two sectors are exact by $36243=0+36243$ for $130$ and $27507=774+26733$ for $122$.

For a bound independent of any assertion about intermediate sector dimensions, use only the full primary dimension, the joint incoming and outgoing ranks and triangular addition in the remaining sectors. A rank obtained inside one quotient is still a lower bound on the full bracket after adding the earlier ranks. The vanishing on earlier rows is a property of the actual trial symbols.

## The mixed test at three marks

The two sectors $011$ and $021$ together have zero cohomology at eight slots. Here and in the dimension counts below use the [square blocks at eight slots](../branch/span0.log). The blocks give independent columns by the triangular order. Their sum is the entire primary dimension, so they form a basis over the rationals.

For a column in $011$, the unique length-four exterior product contains both entries of the bivector and two polarizations $X,Y$. Its value on four momenta is
$$
              (X^3Y^4-X^4Y^3)D_4.
$$
A test at $021$ has two $u$ slots and one $v$ slot. Use the $v$ slot and each of the two $u$ slots in turn in this product after fusion. The remaining active polarization, if any, is used in an ordinary pairing. If the fused vector has both third and fourth components, take its full determinant with the other chosen vector. Sorting the two chosen positions by excess changes both the alternating sign and their two by two determinant by the same sign. The [permutation check](literal.cpp) compares the resulting rule with the full contraction on 310 samples at both primary counts, of which 282 are nonzero.

In the diagonal $021$ test retain just rows with $v$ excess at least five. At equal counts the length-four product has to take the only $v$ slot. Within it the largest allowed excess is the original $v$ excess. Also an ordinary vector acting on this slot can only lower the excess from source to target. Hence columns below the cutoff vanish on the retained rows. This gives a quotient complex. The eight-slot basis has $5507$ columns in that quotient. The [projected incoming test](mixed.log) gives rank at least $1417$. The rank of the **projected diagonal** outgoing map is therefore at most
$$
                             5507-1417=4090.
$$

The same transcript tests $011$ first and then the projection of $021$ using the retained kernel rows of $011$. This gives joint outgoing rank at least $81330+4110$. Returning to the full $021$ rows adds at least $187124-4090$ dimensions. Indeed, on the image of the full $021$ map the projection has rank at most $4090$, and the kernel of that projection is contained in the kernel on the full joint image. The rank bound over the rationals is therefore
$$
 81330+4110+187124-4090
   =268474
   =108160+219562-26810-32438 .
$$
The incoming ranks on the right are the separate lower bounds. This proves exactness of the pair. To add $030$ independently, test it before $011$. A length-four product vanishes without a $v$ slot, and three length-three products vanish with just two additional marks. Run `python3 -IB replay.py --joint mixed` to reproduce the joint test.
