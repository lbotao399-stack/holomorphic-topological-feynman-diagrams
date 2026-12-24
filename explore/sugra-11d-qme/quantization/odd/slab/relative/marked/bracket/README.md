# Exactness of the last relative symbol modulo pure-vector changes

Assume the [relative degree](../../) of the quadratic coefficient has been reduced to at most one. For the [marked vector](../) defined by $\iota_Y\Omega=F\wedge F/2$, every closed eight-slot coefficient can then be removed by a two-form-count primitive and a closed pure-vector generator. This includes terms supported at the zero vector and at multiple eigenvalues of its linear part.

## Joint test

Use the [translation lift](../connecting.md). Move all derivatives off the even mark $Y$ by integration by parts. The four-index coefficient $J_i$ pairs with $Y^i$ and has eight strict vector ghosts of total excess sixteen. The scalar connecting coefficient $S$ has nine strict ghosts of excess fifteen. Here excess is derivative order minus one in a vector slot. After the allowed pure-vector change the conditions on the pair are
$$
             b_8 J_i-\partial_i S=0,\qquad b_9 S=0,\qquad e[S]=0 ,
$$
where $b_h$ is the strict bracket out of $h$ slots, $\partial_i$ total differentiation and $e$ integration on cohomology. For the last condition we use only the necessary balanced evaluations in the [horizontal](../gradient/) and [single transverse](../gradient/transverse.md) tests. The allowed boundaries are
$$
       (b_7J'_i,0),\qquad (\partial_i S_0,b_8 S_0).
$$
Their span has dimension at least the sum of the two incoming bracket ranks, by projection to the scalar factor. Both types solve the equations by the square-zero identity and commutation with total differentiation on invariants. A change by the gradient alone in the four-index coefficient is zero after integration against $Y$.

The [character calculation](../dimensions.py) gives the middle dimension $465380+197563$. We obtain
$$
\begin{aligned}
 \operatorname{rank}(\text{incoming})&\ge 54158+47719=101877,\\
 \operatorname{rank}(\text{equations})&\ge
   411220+149725+3+90+10+18=561066,\\
 662943-101877-561066&=0 .
\end{aligned}
$$
Consequently every such pair is a boundary over the rationals after scalar extension to the field of its coefficients. In particular the result also holds for arbitrary complex coefficients. No vanishing of the entire scalar cohomology is needed.

## Determinants and bracket

At momentum $q_i$ choose a vector polarization $X_i$ with $q_i(X_i)=0$. Use an ordered volume frame $(e_j)^a$, with dual $(e^j)_a$. The four-index argument is dual by the volume to a test vector. Evaluate it at the first frame vector. In both [four-index](m4/bases.log) and [scalar](m5/bases.log) columns take three full determinants of momentum covectors, then contract all vector arguments with other momentum covectors. A contraction of $j$ vectors as an exterior product is the determinant of the $j$ by $j$ matrix of their evaluations. Each remaining vector has one pairing. The test vector, when present, can be in one product or in one pairing. Use the prescribed derivative orders on each momentum and alternate the ghosts, including the sign when restoring the profile order.

In sector $100r+10p+q$ take $p-q$ products of length three, $q-r$ of length four and $r$ of length five. Use $p,q,r$ polarizations in directions three, four and five respectively, each corrected in the first two directions for transversality. The other polarizations at momentum $l$ are $(-l_2,l_1,0,0,0)$. The first two components of $l$ do not vanish together in these tests. Order sectors by increasing
$$
                        (p+q+r,\ q+r,\ r).
$$
Every product needs at least its length minus two transverse slots, at least its length minus three outside the first three directions and at least its length minus four outside the first four. Negative lower bounds impose no condition. Thus later columns vanish on all earlier tests. This holds also under the bracket, since the fused polarization lies in the span of the two input vectors. The scalar gradient leaves the polarizations unchanged.

In each product assign the largest excess to the last transverse slot, the next largest to the preceding one, and continue. The test vector has no excess to assign. For nonzero evaluation on the same sector each product uses exactly the minimum number in every transverse suffix. Reassignment cannot increase the sorted excesses in any suffix. Equality of their three sums forces equality of all three multisets of transverse excesses, since within each product each suffix must attain its maximum. For equal sector, order by **decreasing** total excess on those three suffixes successively and separate equal weights by the three sorted lists. Under fusion, a horizontal slot merged with a transverse slot increases the transverse excess in the source. Two transverse slots cannot fuse on the same sector. This proves triangularity for the [ordered bracket](maps.hpp).

The [trial tables](table.py) and [branching calculation](branch.cpp) only prescribe sample sizes. On first possible tests the [basis construction](basis.hpp) attains the full independent dimensions
$$
 \begin{array}{c|rr}
  &\text{source}&\text{middle}\\\hline
  J_i&57262&465380\\
  S&55495&197563
 \end{array}
$$
by triangularity. This verifies the dimensions used in restricting to horizontal waves. No individual target profile is required to give a basis for a rank lower bound.

For slots $i<j$ numbered from zero insert at the front with sign $(-1)^{i+j}$ the momentum and polarization
$$
            zq_i+q_j,\qquad q_j(X_i)X_j-zq_i(X_j)X_i.
$$
Extract $z^{a_i+1}$ where $a_i$ is the excess in slot $i$. The [coefficient extraction](../../two/planes/#bracket-evaluations) uses the smallest power of two strictly greater than $\max(a_i+1,a_j+1)$ among the divisors of sixteen. On first possible tests two horizontal slots reduce to the horizontal vector at the fused momentum times the two-row momentum determinant. One transverse input gives this same factor on its transverse component. The product of the sign of a permutation within an exterior product and the ghost alternation is one.

For [crossings](crossing.hpp) retain both terms of the fusion and evaluate full exterior products on the additional transverse slots. In choosing the minimum transverse slots in a product of length $j$, if $t$ of its inputs are transverse there are $\binom{t}{j-2}$ choices. Divide by this multiplicity when several choices give the same full determinant. For the crossings used in the ranks only the third transverse coordinate direction is needed outside the horizontal plane. The [direct expansion](literal.hpp) alternates assignments of the prescribed orders and uses all sixteen units in the coefficient extraction. The [four-index](m4/trial.log) and [scalar](m5/trial.log) comparisons agree on $3720$ and $3242$ cases, including $3181$ and $2829$ nonzero values.

## Ranks before the gradient

The entries below are rank increments, including retained combinations from earlier sectors in the [incoming](m5/incoming.log) and [four-index outgoing](m4/outgoing.log) tests. They need not be the ranks of the corresponding diagonal maps. The scalar bracket in $010$ uses [33116 trial columns](m5/pure10.log) of the $33117$ available. The rank lower bound uses only the columns tested.

| Sector | Four-index dimension | Incoming | Outgoing | Scalar dimension | Incoming | Outgoing |
|---|---:|---:|---:|---:|---:|---:|
| 000 | 11594 | 3409 | 8180 | 3223 | 1737 | 1483 |
| 010 | 92590 | 18055 | 74538 | 33117 | 13488 | 19539 |
| 020 | 108385 | 11913 | 96472 | 44737 | 11223 | 33506 |
| 011 | 99410 | 12571 | 86839 | 42495 | 11962 | 30515 |
| 030 | 8224 | 0 | 8224 | 3988 | 0 | 3988 |
| 021 | 106157 | 6100 | 100057 | 50186 | 6885 | 43301 |
| 111 | 20161 | 1721 | 18440 | 9821 | 1876 | 7945 |
| 022 | 7205 | 139 | 7066 | 3742 | 197 | 3545 |
| 121 | 11202 | 250 | 10952 | 5982 | 351 | 5631 |
| 122 | 452 | 0 | 452 | 272 | 0 | 272 |
| Total | 465380 | 54158 | 411220 | 197563 | 47719 | 149725 |

For an old matrix $M$ with columns the trials keep any rows $K$ satisfying $MK^{\mathsf T}=0$. On adjoining new tests and new columns vanishing on the old tests,
$$
 \operatorname{rank}\begin{pmatrix}M&0\\B&C\end{pmatrix}
 \ge \operatorname{rank}M+\operatorname{rank}[BK^{\mathsf T}\ C].
$$
A right kernel row $(P,R)$ of the second test gives $(PK,R)$ on the original columns. The [calculation](stream.hpp) may discard rows and defer new columns until their first possible fusion. The incoming ranks guide the number of rows to retain and supply no extra outgoing pivots.

As a separate check the four-index calculation alone gives
$$
                    465380-54158-411220=2 .
$$
On the [projection to $020$](m4/match8.log) with transverse excess at least eight the ordinary rank is $2047$. Adding the retained $000,010$ rows gives $2049$. The projection includes a full basis of the $3158$ possible $020$ columns at those excesses. Smaller excesses vanish. Thus these two ranks add even if all ordinary probes are kept, by projecting the full ordinary image to the same tests. This proves vanishing of four-index cohomology in degree eight. **Omit this gain of two** in the joint calculation.

## Adding the gradient and integration

Start with the [horizontal tests](../gradient/), keeping the $9515$ four-index probes of the ordinary calculation. This gives $9897-231-8180-1483=3$ additional ranks. All retained ordinary rows with scalar part zero still annihilate this first matrix. The [single transverse test](../gradient/transverse.md) contributes
$$
                 (170-83)+(2583-2580)=90 .
$$
The $231$ dimensions for horizontal boundary sources are charged once on the two sets of balanced probes together. The $2580$ additional boundary columns are zero on the first set of probes. The dimension costs are deducted over the rationals after forming the combined modular rank.

On $020,011$ use the [dual probes](../gradient/pair.md) instead of adding an independent estimate for the four-index bracket. They give the same ordinary ranks $96472,86839$ and detect ten and eighteen additional scalar gradients. In particular
$$
 \begin{aligned}
 11594+92590-3409-18055-8180-74538&=2,\\
 44737-11223-33506-10&=-2,\\
 42495-11962-30515-18&=0.
 \end{aligned}
$$
The first two lines cancel in the joint rank. In higher sectors the scalar bracket uses only scalar columns and the four-index bracket on four-index columns is unchanged. Thus the two ranks there add by triangularity with respect to coefficient type.

All tests are reductions of rational polynomial evaluations. Lift the momentum components and solve transversality with a horizontal unit modulo seventeen. The root averages compute actual coefficients after reduction. Each nonzero product uses at most thirteen logarithms bounded by fifteen, below the zero marker $255$. Decoded sums are reduced in batches of $4095$ terms. The [elimination](null.hpp) and [row products](product.hpp) have inner lengths at most $60000$, with $60000\cdot16^2<2^{24}$. Hence the integer products and partial sums in binary32 are exact. Only minors of the combined original matrix are lifted.

## Replay

Use Python 3, C++20 and Accelerate or CBLAS. The first command checks the saved rank arithmetic and small gradient matrices. The other commands rebuild the rank tests in temporary directories.

~~~sh
python3 -IB replay.py --check
python3 -IB replay.py
python3 -IB ../gradient/replay.py
python3 -IB ../gradient/transverse.py
python3 -IB ../gradient/pair.py
~~~

The [bracket replay](replay.py) also accepts `--part tables`, `--part basis`, `--part coupled` or `--part diagonal`.
