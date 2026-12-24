# Two transverse vectors

Use the strict equations of the [connecting map](../connecting.md) after the [single transverse calculation](transverse.md). In the two next sectors one can test the gradient against functionals that annihilate the four-index bracket. No further integration test is needed for these sectors.

## Current probes

Fix the sector and use [the order of marked excesses](../bracket/maps.hpp), smallest first. A bracket from a source profile can be tested only at a level less than or equal to that source level. Indeed fusing two horizontal slots preserves the marked excesses, and fusing one horizontal slot into a marked one increases the marked total when going from the test back to its source. In each exterior product reassignment the marked suffixes of the source dominate the corresponding suffixes after reassignment. Equality in all the weights requires the same marked profile. Thus earlier current columns vanish on fresh probes.

Write the transposed matrix of the bracket at one more level as
$$
                    \begin{pmatrix}A&0\\ B&C\end{pmatrix}.
$$
The top rows are earlier current columns, and the left columns are earlier probes. Let $K$ consist of retained combinations of earlier probes with $AK^{\mathsf T}=0$. Then
$$
 \operatorname{rank}\begin{pmatrix}A&0\\ B&C\end{pmatrix}
 \ \ge\ \operatorname{rank}A+\operatorname{rank}[BK^{\mathsf T}\ C].
$$
In fact the second rank is obtained by restricting probes to the kernel of the top rows. If $(P,Q)$ are retained rows of the transposed right kernel of the second matrix, take $(PK,Q)$ on the original probes for the next step. The [calculation](pair.cpp) retains at most 640 rows. Discarding rows preserves the lower bound. The seeds for the current columns and the probes are 2714562 and 49320017, respectively.

| Sector | Current dimension | Incoming | Bracket | Probes | Retained |
|---|---:|---:|---:|---:|---:|
| [020](dual20.log) | 108385 | [11913](../bracket/m4/incoming.log) | 96472 | 109488 | 618 |
| [011](dual11.log) | 99410 | [12571](../bracket/m4/u11.log) | 86839 | 99590 | 627 |

## Pairing with the scalar gradients

Take the retained combinations of scalar columns annihilating the [nine-slot scalar bracket probes](../bracket/standalone.cpp). Apply the [total gradient](lifted.hpp) by raising the excess in each slot in turn, multiplying by the first momentum component of that slot and alternating in the raised profile. The separate literal test lowers one target excess and evaluates the original monomial. In [020](pair20.log) the calculations agree on 770 comparisons, 413 with nonzero sum, with 230 nonzero terms on transverse slots. In [011](pair11.log) the corresponding numbers are 918, 424 and 210.

Pair each scalar gradient with the final rows $K$. The rank of this matrix adds to the scalar and current bracket ranks. The chosen scalar combinations vanish on the scalar bracket probes, and the current corrections vanish on $K$. All these operations take place over $\mathbb F_{17}$. Only a minor of the combined original test has to lift to characteristic zero.

| Sector | Scalar dimension | Incoming | Bracket | Pairing size | Rank |
|---|---:|---:|---:|---:|---:|
| 020 | 44737 | [11223](../bracket/m5/incoming.log) | [33506](pure20.log) | [104 by 618](G20.log) | 10 |
| 011 | 42495 | [11962](../bracket/m5/u11.log) | [30515](pure11.log) | [114 by 627](G11.log) | 18 |

Higher sectors vanish on all earlier probes by the polarization restrictions. Raising a momentum order in the gradient leaves the exterior products of the ghost polarizations unchanged. Thus scalar probes and the joint bracket probes at the two levels can be adjoined successively, with the earlier integration costs unchanged.

The [ordinary four-index ranks](../bracket/m4/outgoing.log) on 000 and 010 leave
$$
           11594+92590-3409-18055-8180-74538=2 .
$$
Omit the [separate gain of two](../bracket/m4/match8.log) on 020. Use two of the ten joint pivots to cover this deficit. Since the four-index ranks above already exhaust their own dimensions, the two remaining bounds are
$$
\begin{aligned}
 44737+2-11223-33506-10&=0,\\
 42495-11962-30515-18&=0 .
\end{aligned}
$$

## Replay

The [recorded check](pair.py) reconstructs the probe counts and rank arithmetic and computes both pairing ranks by ordinary elimination. The full calculation rebuilds the retained scalar rows and current functionals in a temporary directory and compares every matrix entry. Use Python 3, a C++20 compiler and BLAS.

~~~sh
python3 -IB pair.py --check
python3 -IB pair.py
~~~

Either command accepts the additional option `--sector 20` or `--sector 11`.
