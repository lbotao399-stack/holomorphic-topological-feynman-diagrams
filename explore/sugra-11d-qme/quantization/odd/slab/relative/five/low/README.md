# One, two and three distinguished vectors at degree five

Use the [relative symbol](../../#relative-symbols) of two potential momenta at degree five. A vector of derivative order $a_i+1$ has excess $a_i$. In every trial the excesses sum to thirteen. Order the vector slots as in [degree seven](../../seven/). The last $r$ vectors enter only through $g_i=k(v_i)$, with $1\le r\le3$. Put the remaining $5-r$ copies of $k$ in distinct determinants. One determinant contains the alternating triple $k,u,v$, where $u,v$ are the two potentials. The columns are transverse in both potentials and alternate in the two potential slots.

The tests have exactly $r$ nonzero $g_i$. The bracket on a pair of ordinary vectors leaves the distinguished slots unchanged. Action on a distinguished slot of excess $b$ by an ordinary vector of excess $a$ tests a source slot of excess $a+b$. Thus source excess on the distinguished slots can only decrease on passing to a target. This gives the order of the [stages](solve.cpp). Use the [kernel propagation](../../six/three/#retaining-the-coupling) of degree six, allowing a stage to discard all previous kernel rows.

The [rank witnesses](verify.log) give lower bounds for the two maps at eight vector slots. The [quotient dimensions](../#dimensions-on-the-filtration) give the last column by subtraction.

| Distinguished slots | Incoming | Outgoing | Middle dimension | Upper bound on cohomology |
|---:|---:|---:|---:|---:|
| 1 | 60342 | 129196 | 189543 | 5 |
| 2 | 92622 | 306521 | 399143 | 0 |
| 3 | 37597 | 184862 | 222459 | 0 |

Together with the [two higher counts](../high/) this proves $H^8(F_2)=0$. Every class therefore injects into $H^8(F_1/F_2)$. The difference $5$ gives no lower bound on the dimension of that image. The [five wave evaluations](detect.md) detect this possible image. The [joint test below](#coupling-the-first-two-counts) forces all five to vanish.

## Refining the outgoing test

At fixed distinguished excesses, an ordinary bracket combines two ordinary slots. The [stage routine](stage.hpp) admits a trial source at the first target order profile on which the [bracket](maps.hpp) can use it. In two cases a further restriction of the probes delays some trials. The layout check enumerates all six schedules and checks that every newly admitted source with support at an earlier order profile is one of these delayed trials.

* For $r=1$ with distinguished excess one or two let $A$ be its momentum. First set $u=A$. Then use unrestricted $u$. A trial with $A$ in the determinant containing $k,u,v$ vanishes in the first test.
* For $r=2$ with distinguished excesses $(1,2)$ let $A,B$ be their respective momenta. A target entry $P(A,B)$ has bidegree $(2,3)$. Order the tests by the coefficient of $t^j$ in $P(B+tW,B)$ for a test covector $W$ and $j=0,1,2$. The three functionals are
$$
 P(B,B),\qquad
 \frac{P(B+W,B)-P(B-W,B)}2,\qquad P(W,B).
$$
  In group $j$ use trial contractions with $j$ determinants containing both $A$ and $B$. Such a trial has a factor $t^j$ after the substitution. For $j=1$ one can evaluate its linear coefficient directly. Use $W$ for $A$ in the shared determinant and $B$ for its other occurrence. The labels are adjacent, so replacing $A$ by $B$ in the latter determinant, if present, preserves its sorted order.

These restrictions commute with the ordinary bracket, which is the only bracket at fixed distinguished excesses. The distinguished polarizations enter only through $g_i$, even after an ordinary slot acts on a distinguished one. They can be chosen transverse anew with $g_i=1$ after changing the momenta. The [projection test](project.cpp) checks the required zeros and compares direct linear extraction with the central difference on samples.

## Finite-field verification

For probes as rows and trial columns as columns write the previous test as $M$ and store rows $K$ with $MK^{\mathsf T}=0$ over $\mathbb F_{17}$. In the enlarged test
$$
 \begin{pmatrix}M&0\\B&C\end{pmatrix}
$$
one may add $\operatorname{rank}(BK^{\mathsf T}\mid C)$ to the previous lower bound. For kernel rows $(P\mid R)$ of the latter matrix store $(PK\mid R)$. The program can keep these products factored, applying the successive matrices to a batch of probes. Discarding $K$ simply uses the rank of $C$. No kernel basis is required.

The [sampler](coupled.hpp) uses the [shared trial sizes](../high/d5) and the additional [one-slot](one.in) and [two-slot](two.in) trial sizes. Their numerical values affect only the chosen tests. In the latter files the first field of an ordinary profile is preceded respectively by the restriction flag $j$, or by the letter d and a three-digit label whose middle digit is $j$. The two-slot excesses are fixed. In the one-slot file they follow the ordinary profile. Trial selection may itself be incremental, by projecting further sampled rows against a kernel of the rows retained so far. Only genuine trial contractions are selected. No completeness assumption on the sampler enters the bound.

Each contraction uses four determinants, ordinary vector pairings, and the product of the nonzero $g_i$. Repeated products are tabulated in four groups. A zero logarithm argument is represented by the byte 255, preserved by saturated addition. Nonzero logarithms, including the coefficient, add to at most $12\cdot15<255$. The [panel elimination](null.hpp) and kernel propagation use integer products exact in binary32. Reduction uses inner dimensions at most $60000$, with $60000\cdot16^2<2^{24}$. The [small comparison](check.cpp) checks scalar ranks, independent rows, annihilation, and factored versus expanded propagation. The finite-field rank lower bound on the original uncompressed matrix lifts by a nonzero minor, as in [degree seven](../../seven/#rank-witnesses).

## Coupling the first two counts

Use one nonzero pairing on the first block of tests. In the two-pairing block retain only targets on which the larger of the two distinguished excesses is at least three. On the two-pairing quotient the projection to these excesses commutes with the bracket, in the sense that a term discarded at the source has zero projection at the target. Indeed the only change in the distinguished orders splits one of their excesses. The [dimensions](../high/d5) and [incoming test](verify.log) in this projection give
$$
\begin{aligned}
\dim C^8&=13169+16900+29197+34480+27750=121496,\\
\operatorname{rank} b_7&\ge7740+6056+10918+16319=41033,\\
\operatorname{rank} b_8&\le121496-41033=80463.
\end{aligned}
$$
Here $C^8$ denotes the projected two-pairing space with eight vector slots and $b_h$ is the strict bracket out of $h$ vector slots. The last inequality uses $b_8 b_7=0$.

For the [joint test](joint.log) keep the last 64 kernel rows of the one-pairing calculation. Apply the full bracket to their original symbols, with the signs for all ways to select one distinguished slot. In the [substitution](crossed.hpp) a fused slot retains the second slot of its pair and has the sum of the two excesses. Its polarization includes both terms of the vector bracket, also when the result is an ordinary slot. For the last three groups take both distinguished polarizations to be the fifth basis vector, $k$ the fifth coordinate covector, and set only one ordinary momentum's fifth coordinate to one, the others to zero. This preserves transversality. The bracket of the two distinguished vectors then vanishes. If the remaining ordinary slot carrying a distinguished polarization has not fused with the exceptional momentum, its pairing must use that momentum or the slot it enters. Indeed all $k,u,v$ are already used by the four determinants and the one distinguished pairing. If they fuse, keep the full contraction. The [scalar comparison](crossed.cpp) checks the signs, coefficient extractions and restricted products by explicit summation.

Let $I$ be the full image of $b_8$ on $F_1/F_3$, $J$ the image on $F_2/F_3$, and $T$ the collection of these one- and two-pairing tests. Kernel propagation gives
$$
 \dim T(I)\ge129196+5170+10951+18403+18603+27341
             =129196+80468.
$$
This is a lower bound on the rank of the original tests by a minor modulo seventeen. Only the two-pairing block detects $J$, so $\dim T(J)\le80463$ in characteristic zero. Since $J\subset I$, the kernel of $T$ in $I$ contains its kernel in $J$. Consequently
$$
 \dim I\ge\dim T(I)+\dim J-\dim T(J)
 \ge129196+306521+5.
$$
Including the incoming maps, the remaining bound is
$$
 189543+399143-60342-92622-129196-306521-5=0.
$$
The higher counts are already exact in degree eight. Thus every closed degree-five symbol in eight vector slots is a bracket boundary.

The joint calculation is due to `mt_five_review`. Run `python3 -IB replay.py --joint` to recompute it.

## Replay

Run `python3 -IB replay.py` to rebuild all six tests against the [rank transcript](verify.log) and the [joint transcript](joint.log). Only the former is printed in the full run. This requires C++20 and Accelerate or CBLAS. The command runs the blocks sequentially without cached matrices. Use `python3 -IB replay.py --check` for the small comparisons and layout checks, or `python3 -IB replay.py --pair 7 3` to replay a single incoming block. The two arguments specify the source vector count and the number of distinguished slots.
