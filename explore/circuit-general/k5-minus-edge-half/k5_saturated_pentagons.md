# Saturated pentagons: a persistent obstruction to strict position-only IBP

Let \(q=m+1/2\) with integer \(m\ge2\). On one of the pentagons \(C_5\) in \(K_5\), set all five Schwinger indices to their upper positive integer bound \(m\). On the complementary pentagon assign any five positive integer indices summing to \(m+3\). Then:

1. Every such scalar period is strictly convergent.
2. None of these indexed orbits can occur in a same-pole position IBP row whose terms are all separately admissible and generated in the original chart by the vector \(x_v-x_j\).
3. The number of such orbits is
\[
 \frac1{10}\left[{m+2\choose4}+4\,\mathbf1_{5\mid m+3}
                  +5{\lfloor(m-2)/2\rfloor+2\choose2}\right].
\]
For \(m=2,3,4,5,6\), the counts are \(1,1,3,5,10\). At \(q=13/2\) the ten orbits are exactly the ten isolated vertices in the verified residual position-row support graph. The eleventh free coordinate of that residual system belongs instead to the large connected component.

## Strict power counting

The total index sum is \(5m+(m+3)=6q\). The complementary indices are at most \(m-1\), so only the prescribed pentagon is saturated. For any proper nonempty edge subset, let \(h,l\) be its high/low edge counts and let \(L\) be its loop number. If \(l=5\), the low pentagon already has one loop and adding \(h\le4\) high edges raises the loop count by at most \(h\). The strict margin is at least
\[
m(h+1)+3-(m+1/2)(h+1)=3-\tfrac12(h+1)\ge\tfrac12.
\]
If \(l<5\), the low edges form a forest, so \(L\le h\), and the margin is at least \(m(h-L)+l-L/2\). For \(h>L\) this is positive: when \(l\ge1\), \(L\le5\) for a proper subset, and when \(l=0\) the high pentagon alone gives \(L\le1\). For \(h=L\), all high edges must join vertices already connected by the low forest. If \(l=0,1\), no nonempty subset of high edges can do this; if \(l=2\), at most one high edge can do so (the only possibility is the third edge closing a length-two low path). Finally \(l=3,4\) gives \(l-h/2\ge1/2\) because \(h\le5\). This covers all proper subsets.

## Why the strict row method misses them

In the exact [position identity](k5-position-ibp.md), the off-diagonal terms raise one Schwinger index by one. For any fixed reference vertex \(j\), every one of its four incident edges is raised in at least one term with nonzero coefficient: these are the edge \(vj\) and the three edges \(jk\), and their gamma-normalized coefficients contain \(\beta_{vj}-1\) or \(\beta_{jk}-1\), never zero at half-integral \(q\) and integer \(\alpha\). Thus no edge incident to \(j\) can already be saturated in the base row if all terms are required to be separately admissible.

A base label whose row could contain a saturated-pentagon target differs from that target by at most one unit shift in each of two edges. It can lose saturation on at most one edge. Removing one edge from a pentagon still leaves every vertex touching a saturated edge. Hence no such base has an allowable reference vertex. These orbits are also outside the previously used zero-edge or polynomial-numerator direct contexts at every order: at each vertex the position-completion deficit is \(\sum_{e\ni v}\alpha_e-2q=\ell_1+\ell_2-1\ge1\), where \(\ell_1,\ell_2\) are the two low indices. There is no zero or negative deficit to trigger those contexts.

This is an obstruction only to this termwise-convergent original-chart identity set. It does not say analytically continued IBP, other charts, or cotree/contracted boundaries cannot recover these periods.

## Orbit count

The saturated set is intrinsic, so after fixing its pentagon, the orbit problem for the positive composition on the complementary pentagon is the action of its dihedral group \(D_5\). The identity fixes \({m+2\choose4}\) compositions. Each nonidentity rotation fixes one precisely when \(5\mid m+3\), otherwise none. A reflection consists of one fixed coordinate and two paired coordinates. Removing the five unit parts leaves \(A+2(B+C)=m-2\); hence the number it fixes is \(\sum_{s=0}^{\lfloor(m-2)/2\rfloor}(s+1)={\lfloor(m-2)/2\rfloor+2\choose2}\). Burnside gives the stated count.

The exact low-pole replay `python3 k5_saturated_pentagons.py` checks the orbit count, all subset margins, and the admissibility obstruction on all candidate inverse shifts. It does not use the values of any periods.

## Marked cotree bypass for every isolated period

For \(m\ge3\), pick a complementary edge \(e\) of maximal low index, which is at least 2. Decrement the five saturated indices and the index at \(e\), obtaining a lower vector \(b\). Its high indices are \(m-1\); all low indices are at most \(m-2\) (if the old maximal index was \(m-1\), it was unique and has just been decremented). Their sum is \(m+2\), so the lower vector is another convergent saturated pentagon at \(q-1\).

The marked identity is
\[
\sum_{C\ni e} I_q(b+\mathbf1_C)
=\frac{b_e}{q-1} I_{q-1}(b).
\]
The tree complement of \(C_5^{\mathrm{high}}\cup\{e\}\) is the complementary pentagon with \(e\) removed, a spanning path; hence this is a legitimate cotree among the summands. It shifts back to the target, with multiplicity one. No other marked cotree can do so: low edges of \(b\) start at most \(m-2\), so reaching five saturated edges at \(q\) requires raising all the high edges, and marking \(e\) then determines the entire six-edge cotree. Consequently all remaining terms are nonsaturated. Once the nonsaturated upper and the saturated lower pairs are known, one marked relation determines each isolated target independently. The special first pole \(m=2\) requires another input.

This is a bypass within the exact scalar moment problem, not proof that a particular physical weight projects onto all these isolated values.
