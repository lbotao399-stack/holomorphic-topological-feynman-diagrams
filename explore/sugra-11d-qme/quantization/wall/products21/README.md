# Separating the remaining products at twenty and twenty-one letters

Work on the [remaining supports](../minimal/#relation-quotients-and-remaining-tests) with the [five shear exclusions](../sixshear/). Write $C_r=(\operatorname{Sym}^r L)_L$, $M_\lambda=(S_\lambda L)_L$ for diagonal adjoint coinvariants on free Lie words $L$. The following sum injects into the formal symmetric algebra of cyclic skew traces under reflection-even restriction:

* Products of the metric $C_2$ with at most one of $C_8,C_{12},C_{14},M_{(6,6)},M_{(10,4)},M_{(5,5,5)}$, allowing no metrics as well.
* Retain at most nineteen **initial** slots, counted before substituting Lie words.

The third row is at most three at twenty letters and two at twenty-one. Thus $M_{(5,5,5)}$ times two metrics cannot occur. Starting at nineteen each bracket could reduce its third row by at most one. Below, a signature such as $(10,2)$ gives the cyclic degrees. A length counts the original letters on a block, including those inside brackets. Lie substitutions preserve the signature and can increase the lengths.

## Which multiplication maps are needed

The [branching check](check.py) removes a horizontal pair for one external metric of length two, a vertical triple for length three, and allows every subshape for length at least four. The first two rules follow from invariance and symmetry of the metric, since its first bracket is alternating on three letters. The check uses the [action bounds](../action/) for the internal multiplicities. Before multiplying by the external metrics use the following tests.

* For $M_{(6,6)}$ the two sixes and the three fours suffice internally through eighteen by the [initial tests](../sixteen/#products-and-two-row-projections), [five brackets](../seventeen/#five-brackets-on-66) and [height-eight tests](../sixpairs/). At nineteen use the [new ranks](replay.log) below.
* For $M_{(5,5,5)}$ with any external metric the only internal types are $(8,8,2)$ at eighteen and $(9,8,1,1),(9,9,1)$ at nineteen, once each. Use $(6,4,4)$ by [three](../triples/) and [four](../lower19/#the-new-ranks) substitutions respectively.
* For $M_{(10,4)}$ through seventeen use $(10,4),(8,6)$ by the [tests through sixteen](../sixteen/#products-and-two-row-projections) and [three brackets](../seventeen/#three-brackets-on-104). The one exceptional type $(10,4,1,1,1)$ at seventeen is absent under branching. At eighteen with an external metric of length three, the [two highest signatures](../h1/#the-formal-cyclic-projections) cover all thirteen internal types, with 71 copies. The only remaining products have exactly one metric of length two.

For that last case add the [lower $(10,2)$ projection](../h119/#the-lower-projection-of-the-octic-gradient-pairing) with the **internal** two-block of length strictly greater than two. The two metric factors in $(10,2,2)$ are then distinguished by length. Perform this test only after the terms with a longer external metric have vanished. Indeed these would allow the two roles to be interchanged.

| Internal letters | Initial shape | Types | First signature | Both high signatures | Including restricted lower signature |
|---:|---|---:|---:|---:|---:|
| 18 | $(10,4)$ | 53 | 714 | 750 | 758 |
| 19 | $(10,4)$ | 31 | 694 | 746 | 755 |
| 19 | $(6,6)$ | 17 | 906 | 931 | 931 |

For each high test the internal blocks are all distinct in degree from the external metrics. Multiplication therefore tensors the internal map with the identity on the symmetric algebra of metrics. The length restriction gives the same assertion for the lower test after taking the kernel of both high tests. In particular one does not assume injectivity under multiplication of two indistinguishable copies of a two-block.

## Order of elimination

Apply these tests to a formal relation. Use the [nonzero single-trace coefficients](../../../../type-i/exceptional/fourth.md#restriction-to-sixteen-dimensional-rotations) for degrees fourteen, twelve and eight. A symmetric initial factor has only its top total cyclic degree, since on coincident entries it is a symmetric invariant and polarization precedes Lie substitution. For $M_{(5,5,5)}$, at total degree fourteen one bracket is available, so an eight-block or longer would contain at least seven singletons and violate the five-column bound. At degree twelve there are only three excess letters, excluding a ten-block or longer. These bounds apply on the initial inputs, before all further substitutions.

1. At total degree eighteen take $C_{14}$ and $M_{(10,4)}$ each with two metrics, then $C_{12}$ and $M_{(6,6)}$ with three, then $C_8$ with five and pure metrics. Use the single high block for a symmetric factor, and the two high signatures above for each Schur factor. A nonsymmetric initial factor has no single block of its own initial degree.
2. At degree sixteen first take $(14,2)$ and the high signatures $(10,4,2),(8,6,2)$. This leaves at most the length-two external metrics on $M_{(10,4)}$. Before using their lower signature, take $(14)$ and the two bare high signatures $(10,4),(8,6)$ at degree fourteen. Also take $(12,2)$, removing $C_{12}$ with a metric. Indeed $C_{12}$ on fourteen letters has no $(10,4)$ type by the [character test](check.py), and the product of symmetric powers of degrees twelve and two cannot contain $(10,4)$ by Pieri.
3. Take $(10,2,2)$. The bare $M_{(10,4)}$ contribution factors through its already zero $(10,4)$ projection. In fact $\operatorname{Sym}^2(\operatorname{Sym}^2)=S_{(4)}\oplus S_{(2,2)}$, and $S_{(10)}\otimes S_{(2,2)}$ has no $(10,4)$ by the horizontal strip rule. The symmetric splitting of four slots into two traces of degree two descends from $C_4$ by simultaneous adjoint invariance. It commutes with Lie substitution. Also $M_{(6,6)}$ cannot contribute with one metric by Pieri on $(10,2)$, or with two since $C_{10}$ on twelve letters has no $(6,6)$ by the same character test. All remaining contributions here therefore come from $M_{(10,4)}$ with one metric. The restricted lower test removes them.
4. Return to degree sixteen. Use $(6,4,4,2)$ on $M_{(5,5,5)}$ with a metric, then the single twelve and the two tests on $M_{(6,6)}$ each with two metrics. Finish with the octic and pure metrics. As at degree eighteen their signatures have no competition left.
5. Take the single twelfth trace. At $(10,2)$ the two exclusions for the sixes from step 3 still apply, now with one fewer metric. The [bare lower test](../lower21/) completes $M_{(10,4)}$. Remove the bare $M_{(5,5,5)}$ on $(6,4,4)$ by the [three-row ranks](../three21/). Now $M_{(6,6)}$ with a metric separates on $(6,6,2),(4,4,4,2)$. Remove the remaining octic and pure metrics at degree fourteen.
6. For the bare $M_{(6,6)}$ use $(6,6),(4,4,4)$ and [the lower $(6,4)$ test](../lower21/). At this stage the octic and pure metric products cannot contain $(6,4)$. They separate at each remaining total degree by taking the octic block first.

This proves the injection. For the [columns on fourteen slots](pairs.txt) and [twelve slots](sixes.txt) use the [bare replay convention](../lower21/) with the external-metric option in the [same program](../lower21/cyclic.cpp). It rejects the lower test for the sixes and drops precisely the terms with two singleton partners on the short trace of the unequal pair. The column factorial bound is unchanged. Each pivot modulo $1009$ is a lower bound over the rationals.

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17.
