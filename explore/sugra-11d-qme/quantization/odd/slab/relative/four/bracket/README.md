# Degree-four bracket ranks

Use the [two filtrations](../) at relative degree four. At fixed primary count $r$ and secondary index $s$, the middle dimension counts eight vector slots. Incoming and outgoing entries give characteristic-zero rank lower bounds. The last column bounds the dimension of the cohomology of this quotient.

| $r$ | $s$ | Middle dimension | Incoming | Outgoing | Upper bound |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 28991 | 11693 | 17287 | 11 |
| 0 | 1 | 105509 | 34203 | 71305 | 1 |
| 0 | 2 | 95898 | 23501 | 72397 | 0 |
| 0 | 3 | 8622 | 983 | 7639 | 0 |
| 1 | 0 | 173475 | 51570 | 121905 | 0 |
| 1 | 1 | 550962 | 126411 | $125453+299097=424550$ | 1 |
| 1 | 2 | 390522 | 63665 | $54970+271887=326857$ | 0 |
| 1 | 3 | 15001 | 652 | 14349 | 0 |
| 2 | 0 | 168174 | 37386 | $25055+105733=130788$ | 0 |
| 2 | 1 | 559124 | 91394 | $97326+370404=467730$ | 0 |
| 2 | 2 | 315574 | 34162 | $104921+176491=281412$ | 0 |
| 2 | 3 | 3492 | 0 | 3492 | 0 |

The outgoing sums separate the direct tests from the fixed-momentum tests below. The direct ranges use the total marked excess $w$.

| $(r,s)$ | Direct outgoing profiles |
|---|---|
| $(1,1)$ | $w\ge5$, also $22$ |
| $(1,2)$ | $w\ge7$ |
| $(2,0)$ | $w\ge5$ |
| $(2,1)$ | $w\ge7$, also $222$ |
| $(2,2)$ | $w\ge8$ |
| All others | Every profile |

At $(2,1)$ the extra profile contributes $97326-79937=17389$. Its independent scalar rank is $387791-370404=17387$. Keeping the coupling therefore recovers two additional ranks. The [last primary subcomplex](../tail/) is separate from this table.

## Projection and support

Choose a basis with $k=e^5$, $u=e^4$. In a [trial](coupled.hpp) at $s\le2$ use unmarked slots first, then $s$ secondary slots with $u(v_i)=1$, then $r$ primary slots with $k(v_i)=1$. All other pairings with $k$ vanish and unmarked pairings with $u$ vanish. The primary slots may have arbitrary pairings with $u$. The determinant factors or pairings involving $u$ are as in the [lifting calculation](../#why-the-second-restriction-works). For $s=3$ use the determinant on four vectors and two secondary pairings there. In this case all nonprimary vectors are tested with $u(v_i)=1$, and the whole list of nonprimary slots is alternated at equal orders. At $r=0$ all covector determinants contain $k$ and the fifth momentum coordinate can be set to zero.

The [action](maps.hpp) takes the signed bracket of two waves and extracts the required order before evaluation. At $s\le2$ an unmarked vector must participate. Merging two marked slots lowers at least one of the two marked counts. At $s=3$ the restriction concerns only the primary count. The [direct comparison](project.cpp) enumerates all pairs, assignments of marked slots and all sixteen nonzero field elements. It uses Leibniz determinants on individual columns and checks the terminal vanishing at secondary count two. It covers all twelve blocks, using the outgoing map for $(r,s)=(2,3)$ because the incoming source is zero.

A [stage](solve.cpp) chooses tests by total marked excess $w$, by the two lists of marked excesses and sometimes by the ordinary excesses. Concatenate the two marked lists with the secondary list first. At $s=3$ only the primary list remains. A source can be added only when every previous probe vanishes on it. The [layout test](stage.hpp) enumerates the possible fusions to verify this support condition. The [retained kernel rows](linear.hpp) propagate as at [degree five](../../five/low/#finite-field-verification).

## Fixed marked momenta

At fixed $w$ only the ordinary bracket acts. Thus the lists of marked excesses are preserved and the marked momenta are spectators. With $V$ of dimension five, a marked slot of excess $a$ supplies the factor $S^{a+1}V$ of the [slot resolution](../../pairings.md#the-resolution). For two slots of the same type and order $j$, take
$$
 \Lambda^2 S^j V
   =\bigoplus_{\substack{1\le i\le j\\i\ \mathrm{odd}}} S_{(2j-i,i)}V.
$$
Indeed the highest polynomial has $i$ alternating pairs of the two momentum arguments, hence exchange sign $(-1)^i$. Apply Pieri multiplication to the other factors. The [multiplicity calculation](multiplicities.py) uses
$$
 [S_{(a,b)}V]=[S^a V][S^b V]-[S^{a+1}V][S^{b-1}V]
$$
in the representation ring for $b\ge1$.

For each resulting partition $\lambda$ use one auxiliary momentum $A_i$ per row. In a polynomial of multidegree $\lambda$ impose invariance under $A_j\mapsto A_j+c A_i$ for $i<j$. By the Cauchy identity, this highest-weight space is one copy of $S_\lambda V$ on the momentum side. To construct [trial columns](coupled.hpp), place the row labels of each nonsingleton Young column in the same determinant. If a fifth pair occurs, use
$$
 A_1(v_i)A_2(v_j)-A_2(v_i)A_1(v_j)
$$
on two ordinary slots. All other occurrences of $A_1$ are free. These polynomials satisfy the required invariance identically. The stored order codes $\lambda_i-1$ can include $-1$ for padding. These auxiliary slots never enter a bracket.

Taking the prescribed determinant weight and the ordinary alternating factors commutes with the marked decomposition over $\mathbb C$. Each scalar bracket therefore repeats with the computed multiplicity. The [scalar test](schur.cpp) gives a lower bound on its rank by a lifted minor, before weighting. This argument uses semisimplicity only over $\mathbb C$. The [trial sizes](shapes) fix sampling budgets. The multiplicity check reconstructs every ordinary profile at $h=8,9$ in the low range from the [independent table](../secondary).

The direct tests of higher $w$ can be added to the fixed-$w$ bounds because increasing $w$ from source to target is impossible. A direct test continued into one lower profile must exclude that profile from the scalar sum. This subtraction occurs **before** weighting the ranks. The [scalar transcript](schur.log) records $r,s,w$, the row lengths of $\lambda$, the full multiplicity, the number of columns, the number of probes and the unweighted rank.

## Coupling the three lowest secondary counts

Set $r=0$. Evaluate the same columns at $s=0,1,2$ in succession, retaining kernel rows between counts. A column with zero explicit secondary pairings uses every vector as an ordinary slot even when a probe has one or two nonzero $u(v_i)$. Sort by the derivative orders of all slots after fusion.

For a column with one explicit pairing tested on two nonzero pairings, number the nine slots from zero and put the two active vectors last. For each bracket $i<j$ replace $j$ by the fused slot and delete $i$. Assign the explicit pairing to each surviving label in $\{7,8\}$. In particular the pair $7,8$ gives the single factor
$$
                    q_8(v_7)u(v_8)-q_7(v_8)u(v_7).
$$
Move the assigned label last and sort all other labels by excess, including the permutation sign. The [assignment rule](joint.hpp) agrees with the literal alternating expansion in the [independent comparison](project.cpp). This checks all three off-diagonal types. The previously introduced columns are evaluated on the new probes. A new column with more explicit pairings vanishes on the earlier probes, since fusion cannot increase the number of nonzero pairings.

The [joint rank](joint.log) at successive secondary counts is
$$
 \begin{array}{c|r|r|r}
  s&\text{separate increment}&\text{joint increment}&\text{joint cumulative}\\\hline
  0&17287&17287&17287\\
  1&71305&71316&88603\\
  2&72397&72398&161001
 \end{array}
$$
The increments are ranks on retained combinations and fresh columns. This recovers eleven constraints at $s=1$ and one more at $s=2$. The $s=3$ columns vanish on all these probes, so their $7639$ outgoing ranks add. The incoming diagonal ranks add by the same filtration. Thus
$$
      (11693+34203+23501+983)+161001+7639=239020.
$$
This proves exactness at eight slots for the entire primary-zero quotient.

## The final one-pairing constraint

Fix one primary pairing. For the two-secondary quotient project to primary excess at least five. This is a quotient complex. The marked order can only stay fixed or decrease when passing from a source to a target. In eight slots the [character table](../secondary) gives $3146$ dimensions in this projection. The [incoming calculation](extra.log) gives rank $1086$, hence the projected outgoing rank is at most
$$
                         3146-1086=2060.
$$
Now retain the last $160$ kernel rows from the direct one-secondary block. On the same two-secondary probes apply the [assignment rule](joint.hpp) to these columns, keeping the primary slot last. Two primary slots cannot be produced. A secondary pairing on the fused slot contributes both terms in the bracket. The lift of $u(v_i)D(k)$ has correction $-k(v_i)D(u)$, which vanishes after alternation on the one-primary projection because there is already one other explicit primary pairing. The [scalar check](project.cpp) compares the assignments with the full alternating expansion.

The [extra matrix](extra.hpp) on $2962$ rows has rank $2060$ on the two-secondary columns and rank $2061$ with the retained rows. The ordinary one-secondary block and this augmentation give a single lower bound $125453+2061$ by a minor modulo seventeen. Every one-secondary source meeting the extra probes has total marked excess at least six, since it retains the primary excess and at least one positive secondary excess. The one-secondary scalar columns below five, excluding profile $22$, vanish on the extra probes and on the direct tests. Hence the scalar bound $299097$ adds by triangularity.

Let $I$ be the outgoing image on secondary counts one and two together, $J$ the image on count two alone. Let $T$ use the full one-secondary target and the projection just tested in the two-secondary target. In characteristic zero,
$$
\begin{aligned}
 \dim T(I)&\ge125453+2061+299097,\\
 \dim T(J)&\le2060,\qquad \dim J\ge326857,\\
 \dim I&\ge\dim T(I)+\dim J-\dim T(J)\ge751408,\\
 550962+390522&=126411+63665+751408.
\end{aligned}
$$
This proves exactness of the two counts together. No retained finite-field kernel vector is asserted to lift to a cycle.

## Replay

Run `python3 -IB replay.py` here with C++20 and Accelerate or CBLAS. It compiles into a temporary directory and checks both [direct](verify.log) and [scalar](schur.log) transcripts. Use `--joint` for the primary-zero calculation alone. The command `python3 -IB replay.py --block 8 1 1` also recomputes [the last constraint](extra.log). Use `--check` for the scalar arithmetic, projection, support and multiplicity checks or `--block 8 1 2` to replay a single block including its scalar terms. The three arguments give the source vector count, primary count and secondary index.
