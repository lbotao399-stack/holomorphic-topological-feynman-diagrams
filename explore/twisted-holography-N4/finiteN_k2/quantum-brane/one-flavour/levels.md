# All rank-two charges through level 24

**Theorem.** In physical colour rank two, at every level through 24, normalized Berezin integration from the [gauged relative complex](../README.md) with **one auxiliary flavour** is onto quantum cocycles, including prescribed representatives. Stabilization gives the same result at every positive flavour number. The physical quantum cohomology at level 24 has dimension **35,076 for traceless matrices** and **1,814,578 for full matrices**. Through level 24 including the vacuum, the corresponding sums are **104,021** and **4,485,151**.

The statement uses the absolute boundary supercharge as in the [five-charge theorem](family.md). It gives no conclusion on injectivity. There is no assumption about equivariance of any homotopy chosen to lift a cycle.

## Balancing the charges

Write $w$ for the sum of the three odd-coordinate counts, $p$ for the sum of the two jet counts and $\ell$ for the word length. The level is $2w+3p$. At fixed $w,p,\ell$ the traceless classical cohomology carries the action of $SL_3\times SL_2$ by linear substitution in the odd and even coordinates of $C$. This follows from $Q_0 C=C^2$. The span of products of quadratic trace cycles is stable under this action. The kernel of evaluation on traceless diagonal matrices is also stable. The latter evaluation is well defined on classical cohomology because every classical boundary vanishes there.

Every nonzero subquotient of these classical spaces contains the weight
$$
 \left(\left\lfloor\frac w3\right\rfloor,
       \left\lfloor\frac{w+1}3\right\rfloor,
       \left\lfloor\frac{w+2}3\right\rfloor\,;\,
       \left\lfloor\frac p2\right\rfloor,
       \left\lfloor\frac{p+1}2\right\rfloor\right).
$$
Indeed, if two entries in one factor differ by at least two, consider their $\mathfrak{sl}_2$. On positive weights its lowering operator is injective by the finite-dimensional weight strings. Moving one unit from the larger to the smaller entry therefore gives another nonzero weight. The sum of squares strictly decreases. Permutations up to sign within the two special linear groups give the displayed order. At fixed totals the differences of entries determine the weights uniquely. This argument uses the classical action only.

There are 61 pairs of nonnegative totals with $2w+3p\le24$. The [five-charge calculation](family.md) and its derivative-free input cover 57 of the balanced weights, counting the vacuum. Four more, all at level 23, are needed. The last row below is a neighbouring weight at level 24. The table gives the traceless classical cohomology. All odd lengths in these five rows are zero.

| Charge | Length 2 | Length 4 | Length 6 | Length 8 | Length 10 | Length 12 |
|---|---:|---:|---:|---:|---:|---:|
| $(3,3,4;0,1)$ | 0 | 0 | 23 | 26 | 6 | 0 |
| $(2,2,3;1,2)$ | 0 | 30 | 341 | 46 | 0 | 0 |
| $(1,1,2;2,3)$ | 1 | 173 | 109 | 0 | 0 | 0 |
| $(0,0,1;3,4)$ | 2 | 14 | 0 | 0 | 0 | 0 |
| $(3,4,5;0,0)$ | 0 | 0 | 1 | 4 | 4 | 1 |

For each row the [extra rank calculation](levels.py) tests the incoming and outgoing differentials and the diagonal images of the quadratic products. The same rank equalities as in [the shifted sectors](family.md#proof-of-the-classical-spanning-statement) holds. At derivative-free balanced weights the original [rational calculation](../../threshold/README.md#cohomology-and-surjectivity-in-the-charge-sector) gives the product span with the sole threshold exception. To verify diagonal detection at these weights one can also use the Cartan alternating dimension and the diagonal ranks in the [all-charge file](levels.json). The known odd cohomology there is one at threshold and zero elsewhere. Thus the alternating dimension fixes the total even dimension, and the diagonal rank reaches it.

Apply the balancing argument first to the quotient of **even-length** cohomology by the span of quadratic products and then to the kernel of diagonal evaluation in even length. Both vanish at every balanced weight, so both vanish everywhere. Consequently the diagonal rank is the full even cohomology dimension at each charge and length.

Odd cohomology vanishes by the same argument except possibly at $w=12,p=0,\ell=7$. There the balanced weight $(4,4,4;0,0)$ has one class, the threshold. Every root operator applied to it lands in a permutation of $(3,4,5;0,0)$. The last row has incoming and outgoing ranks $28$ and $68$ at length seven in dimension $96$. Thus all root operators kill the balanced class. It spans an invariant line. The quotient by this line has no balanced weight and must vanish. This proves the uniqueness of the odd-length traceless class over the entire range.

## Numerical dimensions and quantum comparison

For each charge, the [diagonal computation](levels.py) multiplies the free quadratic generators in scalar variables, starting with the constant one. At fixed charge and length the recurrence spans all products by removing one factor. The only possible limitation of a modular diagonal rank would be a drop modulo the prime. This is excluded independently at each charge by the following count.

Give a Taylor letter the monomial $x^a$ recording its five charges and let $y$ record the colour Cartan weight. For each letter and each $j=-1,0,1$ multiply by $1-x^a y^j$ if the letter is odd and by $(1+x^a y^j)^{-1}$ if it is even. In the resulting product take the coefficient of $y^0$ minus that of $y^1$. It counts the alternating dimension with sign $(-1)^\ell$. Adding one at the threshold weight gives the exact total even dimension. This agrees with the sum of the modular diagonal ranks in every charge. Each separate lower bound is therefore exact. Add the one odd threshold class, then multiply by the unsigned central algebra character with its length recorded to obtain full matrix counts.

All these classical representatives have homogeneous quantum lifts. Quadratic generators lift by [the all-jet identity](quadratic.md) and the marked product. The remaining threshold class lifts by [the corrected primitive](README.md). Pure central letters are closed at all orders. The filtration by minimum total jet count is finite. On its graded pieces the differential is $Q_0$, and the constructed images give bases there. The [filtered comparison and boundary correction](family.md#quantum-lifts-and-absence-of-further-relations) now apply to every level in the range. This proves the theorem, including over polynomial or formal power series coefficients with dimensions interpreted as free ranks.

The quantum grading used below is $\ell+\lfloor p/2\rfloor$. It increases by one under every fan because the order-$n$ shift is $(1-n,2n)$ on $(\ell,p)$. The five charges of [the earlier calculation](family.md) account for 75,531 of the 1,814,578 full matrix classes at level 24.

| Degree at level 24 | Traceless | Full matrices |
|---:|---:|---:|
| 4 | 0 | 33 |
| 5 | 68 | 3,896 |
| 6 | 2,299 | 58,080 |
| 7 | 6,325 | 282,010 |
| 8 | 17,200 | 569,349 |
| 9 | 6,387 | 545,595 |
| 10 | 1,893 | 272,529 |
| 11 | 813 | 73,736 |
| 12 | 91 | 9,350 |

| Level | Traceless | Full matrices |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 0 | 0 |
| 2 | 0 | 3 |
| 3 | 0 | 2 |
| 4 | 6 | 15 |
| 5 | 6 | 18 |
| 6 | 9 | 51 |
| 7 | 18 | 90 |
| 8 | 30 | 195 |
| 9 | 40 | 362 |
| 10 | 66 | 699 |
| 11 | 120 | 1,308 |
| 12 | 198 | 2,431 |
| 13 | 324 | 4,434 |
| 14 | 537 | 8,046 |
| 15 | 822 | 14,346 |
| 16 | 1,257 | 25,434 |
| 17 | 1,944 | 44,544 |
| 18 | 2,959 | 77,442 |
| 19 | 4,476 | 133,386 |
| 20 | 6,834 | 228,021 |
| 21 | 10,352 | 386,898 |
| 22 | 15,540 | 651,843 |
| 23 | 23,406 | 1,091,004 |
| 24 | 35,076 | 1,814,578 |

## Reproduction

Run `python -B levels.py` to replay the [dimension file](levels.json), or add `--write` to regenerate it. The five controls give length, cochain dimension and outgoing rank. The 480 sorted charges cover all 2,978 ordered charges in the level range. Each charge row gives its permutation multiplicity, then nonzero pairs of length and dimension for traceless and full matrices. Charge rows refer to leading terms. Each level row gives the two total dimensions followed by nonzero degree and dimension pairs. See [the independent Pauli tensor and character test](../../../../../notes/reviews/2026-12-13-one-flavour.md#extension-to-all-levels-through-24).
