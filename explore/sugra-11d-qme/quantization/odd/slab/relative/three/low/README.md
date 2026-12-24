# Coupled ranks at relative degree three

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
In particular the subcomplex vanishing on all tests with at most two additional marks has vanishing cohomology at eight slots. At primary one all sectors with at least three additional marks are also exact, by $36243=0+36243$ for $130$, $392205=29919+362286$ for $121$ and $27507=774+26733$ for $122$.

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

## Combined bound at primary zero

The diagonal outgoing test at $020$ gives rank at least $131044$. Combining the two joint tests and the independent sectors gives
$$
\begin{aligned}
 \operatorname{rank} b_8 &\ge 61383+131044+41905+268474+20659+27671=551136,\\
 \dim H^8 &\le 689605-138351-551136=118 .
\end{aligned}
$$
Here $H^8$ is the strict bracket cohomology on the primary quotient at $r=0$. In particular, every class is detected in the quotient on $000,010,020$, since the subcomplex vanishing on those three sectors is exact at eight slots.

## Combining the two extensions

Use the columns already retained at $010$ and the same test matrix at $011$ as in the mixed calculation. The two additional marks can be evaluated with either assignment of the third and fourth coordinate axes. Taking half the difference at fixed momenta preserves the columns of $011$. At fixed active count the horizontal corrections to the two transverse vectors drop out and this projection commutes with the bracket. The only interactions involving the marks that survive at the same count are ordinary vectors acting on individual marks, with the same scalar factor for either coordinate.

For $020$ fix the position occupied by an active vector in each of its two exterior products. The two remaining ordinary vectors, with labels $i,k$, give a factor $D_2(l_i,l_k)$, including the case where the bivector is split. Write $D_{123}$ and $D_{124}$ for determinants formed from the indicated components. If $I,J$ are the ordered momentum triples, the alternating part uses
$$
\begin{aligned}
 D_{123}(I)D_{124}(J)-D_{124}(I)D_{123}(J)
   &= \sum_{j\in\{1,2,3\}\ \mathrm{positions}}(-1)^{j+1}
        D_2(I\setminus I_j)D_4(I_j,J),\\
 D_2(l_i,l_k)D_2(s,t)
   &=D_2(l_i,s)D_2(l_k,t)-D_2(l_i,t)D_2(l_k,s).
\end{aligned}
$$
Expand the determinant of size four on its first row to obtain the first identity. Its first two terms vanish by repeated columns. Use the second identity with the two remaining momenta $s,t$ of $I$. The resulting free pairings and the product of the bivector with the two active vectors are columns of $011$ after the outer alternation. This preserves each momentum multiplicity. The square blocks at eight slots are invertible modulo seventeen, so the corresponding column operation can be made over the localization at seventeen. It makes $020$ zero on these alternating probes and does not change any all-$u$ row, since $011$ vanishes there.

For a column from $010$ the two evaluations needed in the alternating projection amount to averaging the original momenta and the momenta with components three and four exchanged everywhere. Under a simultaneous change of coordinates, each of the three determinants of size four or five changes sign. The contraction of a single marked vector with the bivector and three momenta is preserved. Directly interchanging the two transverse polarizations checks this rule.

For the rank calculation, pad each diagonal block of $011$ with zero columns up to the next full elimination panel. Append the surviving directions from $010$, corrected by earlier $011$ columns. Choose the diagonal pivots first and use the original combinations of their free columns. The free coordinates among the appended columns give the surviving directions and their new corrections by back substitution. Appending columns leaves the choice of diagonal pivots and the original retained rows unchanged.

The calculation first retains $125$ rows from testing $000$ and $010$. Their projection onto the $32$ retained coordinates of $000$ has rank $16$. Taking combinations with zero coefficients there leaves $109$ rows made entirely from $010$ columns. Test these on the alternating rows described above. Modulo the chosen diagonal pivots, the kernel is the span of the [remaining coefficient rows](coefficients.log). Indeed, at each step the new diagonal pivots vanish on all earlier probes, where the old pivot coefficients have already been fixed. Back substitution on the next block gives one independent direction per free appended coordinate.

The remaining coefficient rows have rank $24$, so the rank increases by $109-24=85$. The $011$ kernel rows used for $021$ still vanish on the enlarged test. The rank of the projected overlap on $021$ is at most $4090$ over the field, since the lifted matrix has rank at most $4090$ over the rationals. The corrected $020$ columns are zero on the alternating test and agree with their original values on all-$u$ rows. Hence the separate diagonal $020$ and $030$ ranks also add. Combining the rank increments over the field and lifting a minor gives
$$
  \operatorname{rank} b_8\ge551136+85=551221,\qquad
  \dim H^8\le689605-138351-551221=33.
$$
Run `python3 -IB replay.py --joint alternating` for the coupled calculation. Its ordinary rank transcript must agree with the earlier outgoing and mixed tests, including the $021$ continuation. The [matrix check](free_check.cpp) compares the retained rows directly with the [ordinary solver](../branch/null.hpp) and checks the appended kernel on fifty matrices.

## Matching the two sets of coefficients

Run the [all-$u$ test](coupled.log) at $020$ on the same $109$ retained combinations at $010$ together with new columns from $020$. This gives $131137$ further pivots. Of the $43$ retained rows, keep the [first $109$ coordinates](matched.log) in each row and call the resulting matrix $R$. Call the earlier matrix of $24$ rows on the alternating test $P$. Over the field of order seventeen,
$$
  \operatorname{rank}R=16,\qquad
  \operatorname{rank}P=24,\qquad
  \operatorname{rank}\begin{pmatrix}R\\P\end{pmatrix}=27.
$$

After the column subtraction above, the $020$ columns give zero on the alternating test. A retained row can be corrected by the chosen $011$ pivots precisely when its first coordinates lie in the row span of $P$. Thus the alternating test adds the dimension of the image of the row span of $R$ in the quotient by the row span of $P$, namely $27-24=3$. Since the all-$u$ test already includes the $010$ combinations, this changes the outgoing lower bound to
$$
  551136-131044+131137+3=551232.
$$
Run `python3 -IB replay.py --joint coupled` to check both matrices.

## Three active slots in the same direction

Taking the kernel of the horizontal concatenation of $R^{\mathsf T}$ and $P^{\mathsf T}$ gives $43+24-27=40$ coefficient vectors. The first $43$ coefficients of each vector choose a combination of the retained rows from the all-$u$ test. The other coefficients ensure that a correction by $011$ columns exists. Every such correction vanishes at $030$.

Use $030$ rows whose largest $u$ excess is at least five. The bracket cannot increase the largest $u$ excess from source to target. In each of the three exterior products the largest excess of the source is assigned to its active position before restriction. The action of an ordinary slot on a marked slot also decreases the marked excess. Hence the other $030$ columns vanish on these rows. For the [projected calculation](projection.hpp), generate a square invertible evaluation block for each of the fourteen remaining eight-slot lists. Together with the unaltered blocks of the [full basis](../branch/#checking-the-middle-space) these are still a basis over the rationals, with evaluation determinant invertible modulo seventeen. Every integral trial column from $030$ is therefore in their span over the localization at seventeen, allowing columns of later sectors, which vanish here. Its reduction on these probes is spanned by the $3594$ selected columns.

For a column at $020$, assign a marked position to each of its two exterior products. If the third marked polarization $X$ occurs in an ordinary pairing, keep it in full. If it occurs in a horizontal pair with the ordinary polarization at momentum $l$, the horizontal determinant is
$$
    \det\begin{pmatrix}X^1&-l_2\\X^2&l_1\end{pmatrix}
     =X^1l_1+X^2l_2 .
$$
Reverse its sign for the opposite order. The transverse component is already supplied by the chosen marked vector. Sum over both choices if two marked positions occur in one exterior product. This also covers the terms where the bivector is split. For a column at $010$, both unchosen active positions occur in ordinary pairings. The [permutation test](literal.cpp) checks these rules on $346$ and $84$ samples respectively.

In the [same matrix](highest.log), eliminate the selected $030$ columns first. Their rank on $5718$ probes is $3049$. The forty matched combinations give $19$ additional pivots. They vanish on the preceding tests after correction. The added pivots are independent of the entire $030$ image since the selected columns span its projection on these probes over the field. The later mixed calculation still uses the original $011$ kernel, which vanishes on every all-$u$ row. Thus
$$
  \operatorname{rank} b_8\ge551232+19=551251,\qquad
  \dim H^8(F_0/F_1)\le689605-138351-551251=3.
$$
This uses a single modular rank bound before lifting by a minor. Run `python3 -IB replay.py --joint highest` for the calculation.

## The joint test with high excess

Keep the same $030$ probes and add the $011$ and $021$ probes with $v$ excess at least five. In a length-four product both transverse directions must occur. For a source at $011$ the test at $021$ must still use the only $v$ slot in that product, even if that slot has been fused. The largest original excess in the product is the original $v$ excess. Thus the $011$ columns with smaller $v$ excess vanish on all the selected probes. The same argument applies to $021$ at equal counts. Each of the three length-three products in a column at $030$ requires one active position at $021$, so its largest original $u$ excess is at least the tested $v$ excess. The $031$ and $022$ columns vanish on every selected probe.

For a triple of momentum covectors, let $D_{134}$ and $D_{234}$ denote the three-row determinants in the indicated coordinate columns, in the same order as $D_{123}$. With one chosen transverse slot $X$, its length-three product supplies
$$
  X^3 D_{123}+X^4 D_{124}.
$$
When an unchosen marked slot $Y$ occurs in the same product, write the effective horizontal pair with $Y$ first and the ordinary polarization at $l$ second. Replace the pair and its triple by
$$
\begin{aligned}
 &(Y^1l_1+Y^2l_2)(X^3D_{123}+X^4D_{124})\\
 &\qquad + \tfrac12(X^3Y^4-X^4Y^3)(l_1D_{234}-l_2D_{134}).
\end{aligned}
$$
For the opposite order reverse the sign. To obtain the second term, put both transverse entries into the determinant on the three vectors $Y,(-l_2,l_1,0,0,0),X$. The two choices of which marked position is designated transverse give that same term, accounting for the half. When the bivector is split, antisymmetrizing its two entries gives the same horizontal determinant. The literal evaluations include $340$ comparisons for $020$ at $021$, $318$ of them nonzero.

The [joint matrix](quotient.log) uses all the basis columns on these restrictions. It reaches each of the $44$ square block sizes, so, as in the preceding test, these columns span the projected image of every trial column in the five sectors $011,030,021,031,022$ modulo seventeen. Write $V$ for the span of those sectors, and $T$ for the selected additional probes composed with the outgoing bracket. The forty combinations used above are corrected by columns in $V$ to annihilate the earlier $000,010,020$ and alternating $011$ tests. The corrections do not affect their images modulo $T(V)$. Thus we can evaluate the original combinations directly. In one matrix the ordinary columns are eliminated first, followed by these forty combinations.
$$
\begin{array}{c|r|r}
 \text{sector}&\text{middle columns}&\text{test rows}\\\hline
 030&3594&5718\\
 011&5163&3861\\
 021&5507&6939\\\hline
 \text{total}&14264&16518
\end{array}
\qquad
\begin{aligned}
 \dim T(V)&=10019,\\
 \operatorname{rank}\text{ of joint test}&=10040.
\end{aligned}
$$
The $21$ final pivots are independent modulo the projected image of $V$. In particular they add to all the remaining bracket ranks proved inside $V$ on the kernel of the earlier tests. These include the projected mixed calculation with the original $011$ kernel. Since this joint test already includes the $030$ probes, its $21$ pivots replace the previous $19$. Hence
$$
  \operatorname{rank} b_8\ge551232+21=551253,\qquad
  \dim H^8(F_0/F_1)\le689605-138351-551253=1 .
$$
Run `python3 -IB replay.py --joint quotient` for the joint calculation.

## The two lowest sectors at primary one

The sector $100$ has $37669$ eight-slot basis elements and $110$ has $335032$. For these sectors the [joint outgoing test](primary.log) retains $66$ kernel rows at the transition. The two rank bounds leave at most
$$
   37669+335032-12551-80393-25068-254636=53
$$
cohomology classes in the quotient by all sectors with at least two additional marks. This is a bound for the quotient. The higher sectors still impose equations on its representatives. Run `python3 -IB replay.py --joint primary` to repeat the calculation.

To close the full primary-one quotient these tests require
$$
 1606232-241821-(25068+254636)-(36243+362286+26733)=659445
$$
additional outgoing pivots at the two-mark sectors and their extensions.

## From zero pairings to one

In the calculation at zero pairings, retain the first of the $125$ combinations at the end of $010$ before removing the $000$ coefficients. Append this combination to the $109$ combinations made entirely of $010$ columns. All $110$ vanish on the $000$ and $010$ probes modulo seventeen. Test them at $100$ along with the ordinary $100$ columns.

For the lift of a $000$ column to this test, keep the full polarization $X$ of the fifth-direction slot in every ordinary pairing. For $010$ the only transverse vector in the length-three product must be $X$. On momenta $m_1,m_2,m_3$ this gives
$$
           X^5\det[(m_i)_j]_{i=1,2,3\,;\ j=1,2,5} .
$$
Keep the full fused vector when this slot is bracketed. The two determinants containing $k$ and the determinant on five momenta remain unchanged. The [direct calculation](literal.cpp) checks $38+46=84$ contractions against permutations with all sixteen nonzero values of the extraction parameter. Of these $34+34=68$ are nonzero.

The [joint test](crossing.log) adds a pivot at primary excess two. At the end of $100$ the kernel on the appended coefficients is the row span of
$$
                    \begin{pmatrix}I_{109}&0\end{pmatrix}.
$$
The [calculation](solve.cpp) checks every entry of this matrix and compares all $66$ ordinary retained rows and their basis columns with the separate $100$ test. The two ranks on these probes are $25068$ and $25069$.

To add these ranks, use $000,010$ first and then $100$. Each of the $109$ old combinations now has a correction by $100$ columns annihilating the $100$ test. These corrections vanish on every primary-zero probe. Every primary-zero column with two or more additional marks already vanishes on the $100$ test, since there is only one polarization outside the horizontal plane, also after fusion. Thus the rest of the primary-zero calculation still contributes $551253-61383$ ranks. All $66$ ordinary rows at $100$ are available for $110$, and these and the later primary-one columns vanish on every primary-zero row. In particular the joint gain of one adds to both earlier bounds. This argument concerns the complex modulo $F_2$. It does not imply exactness of $F_0/F_1$ by itself.

Run `python3 -IB replay.py --joint crossing` for the two primary counts together.

## Mixed directions at one pairing

The [ordinary test](diagonal.log) at $111$ gives rank $285621$ and retains $17$ rows. Use the [projection of $121$](primary-mixed.log) with $v$ excess at least six. As in the mixed test at zero pairings, a length-four product must use the only $v$ slot. Its excess cannot increase. The eight-slot basis on this projection has $395$ columns. Thus the rank contributed by the full $121$ image on these probes is at most $395$. The projected joint test with the retained rows has rank $396$.

The full $121$ calculation therefore adds at least $362286-395$ more ranks on the kernel of these probes. Consequently
$$
 285621+396+362286-395
 =647908
 =341881+392205-56259-29919 .
$$
The last two subtractions are the separate incoming ranks. This calculation adds to the all-$u$ probes of $120$ and $130$, since each $111$ and $121$ column requires both transverse directions. The $122$ columns vanish on the mixed probes since two length-four products require two $v$ slots. Run `python3 -IB replay.py --joint primary-mixed`.

## Two slots in the same direction at one pairing

The joint test at $100,110$ retains $125$ combinations at $110$. Their projection onto the $66$ retained $100$ coordinates has rank $16$. Keep its kernel of dimension $109$ and append the resulting pure $110$ combinations to the [test at $120$](extension.log), using diagonal pivots first as in the alternating calculation. The [increments](primary-steps.log) are
$$
\begin{array}{c|r|r}
  u\text{ excesses}& k\text{ excess}&\text{additional pivots}\\\hline
  (3,5)&1&1\\
  (2,6)&1&2\\
  (1,7)&1&1\\
  (1,1)&6&8\\
  (2,5)&1&3\\
  (1,6)&1&38
\end{array}
$$
At the last of these groups $73370$ ordinary columns have given $48014$ pivots. The [surviving coefficient matrix](primary-coefficients.log) has rank $56$ on $109$ coordinates. Thus the additional rank is
$$
               109-56=1+2+1+8+3+38=53.
$$
Discard the surviving appended directions and continue with the ordinary kernel. The subsequent ordinary columns and retained rows vanish on all earlier probes, so the $53$ ranks remain independent of those added later. Run `python3 -IB replay.py --joint extended`.

## Exactness at relative degree three

For $120$ the [complete test](extension.log) on $435695$ middle columns has $373770$ ordinary pivots. The incoming rank is $61925$, so
$$
                        435695=61925+373770 .
$$
The rank leaving the eight-slot space at primary one is at least
$$
 \begin{aligned}
    &(25068+254636+53)+373770+36243+647908+26733\\
    &\hspace{2cm}=1364411=1606232-241821 .
 \end{aligned}
$$
It follows that $H^8(F_1/F_2)=0$. On the joined quotient $F_0/F_2$ the [additional pivot](crossing.log) gives
$$
 \begin{aligned}
    \operatorname{rank} b_7&\ge138351+241821=380172,\\
    \operatorname{rank} b_8&\ge551253+1+1364411=1915665,\\
                     380172+1915665&=2295837=689605+1606232 .
 \end{aligned}
$$
Both bounds are equalities by $b_8 b_7=0$. Hence $H^8(F_0/F_2)=0$. With [the result at two or more pairings](../#coupled-tests-at-two-pairings), the exact sequence gives $H^8(F_0)=0$.

For a closed degree-three symbol solve its seven-slot primitive modulo $F_2$, lift it and subtract its whole strict bracket. Solve the remainder in $F_2$ by the previous two steps. Lift the sum by [the two-momentum formula](../../four/lift.md) with $d=3$. The resulting change of the power-seven generator includes the transport terms of lower relative degree, including the marked-vector term. This is exactness of the degree-three symbol. The equations in lower relative degrees still have to be imposed after the change.
