# The last three degrees without cycles

Let the cohomological degree be $q$ in the [path resolution](README.md), and let $E$ be the five first-jet directions. In the quotient by cycles the following point cohomologies have zero multiplicity of the indicated determinant character after tensoring with the listed additional factors.

| $q$ | Determinant power $N$ | Additional tensor factors |
|---:|---:|---|
| 23 | 9 | none |
| 22 | 10 | $\Lambda^3 E$ |
| 21 | 11 | $\Lambda^3 E\otimes\Lambda^4 E\otimes E^{\otimes j}$ for $j=0,1,2$ |
| 21 | 9 | $\Lambda^2 E$ |

The [endpoint comparison](endpoint.md) reduces the proof to the symmetric-lowering quotient, including the preceding degrees at higher head excess. Only the first linear strand enters. In particular the computation below tests a finite complex of exterior jet words. It uses neither a cut on individual scalar momenta nor a division by a physical field strength.

## The four independent columns

Use the [mark filtration](endpoint.md#filtration-by-the-other-paths). Fix a distribution of marked paths. Retain the exterior jet word of each as a separately labelled tensor and ignore its colour for the diagonal differential. A product of $b$ copies of the one odd variable $\Theta$ is one exterior word of length $b$. All symmetry conditions between the other marks are ordinary permutation summands, so exactness before those projections suffices. Include the additional tensor factors of the table among these labelled words.

Write $m$ for the number of holes in $\Xi$, $d$ for the number of doubletons $D$, and $L$ for the list of lengths of the labelled words. Remove the determinant cube of $\Xi$ and set $n=N-3$. Use directions $0,1,2,3,4$. Write $e_1,e_2,e_3$ for the upper, diagonal and lower generators of traceless two-by-two matrices, with
$$
               [e_1,e_3]=e_2,\qquad [e_2,e_1]=2e_1,\qquad [e_2,e_3]=-2e_3 .
$$
Take the commuting columns $2s,U^1,U^2,U^3$ of the mixed singletons, where $U_i=U_i^\alpha e_\alpha$. Fix these four columns to the first four coordinate vectors in order. This gives $2s_0=1$ and $U_i=e_i$ for $1\le i\le3$. On the frame the three exterior relations reduce to
$$
                    \chi^0=\sum_{i=1}^3 [e_i,\chi^i] .
$$
The sum pairs the three nonzero $U_i$ with the dual spatial directions of the holes. This identity follows by invariance of the trace pairing in $l_v$. It eliminates the three components of $\chi^0$ with no denominator. The independent-column locus is dense and the [polynomial quotient test](endpoint.md#filtration-by-the-other-paths) makes restriction injective for equivariant tensors in the degrees at issue.

Let $a=d+|L|-n$, where $|L|$ here counts words. To have direction-four weight $n$, exactly $a$ of the following events must occur, counted with multiplicity.

* A doubleton does not use direction four.
* A labelled exterior word does not use direction four.
* A hole uses dual direction four.

The [enumeration](frame.py) forms all multisets of paths of length $k\ge2$ and charge $c=1,0,-1$ according to their two ends, with $\sum(k-1)=q-\ell$ over those paths. For each $b=0,\ldots,5$ it sets $m=15+\sum c-b-\ell$, and includes the length-$b$ word when $b>0$. The only unmarked nonsingleton is the charge-one path of length two, counted by $d$. At $\ell=17,18,19$ the nonempty lists all have $a=0$ or $1$. The table with $q=21,N=11,j=0$ therefore gives no source, since its required weight is already too large. The number of mixed singletons is fixed by the total spatial weight, so restricting them has no free degree parameter.

The incoming diagonal differential uses $(m-1,d-1,L)$, hence $a-1$. Every candidate there has $a-1=0$. **All** these frame monomials extend to polynomial covariants. For each exterior factor of length $k$ including direction four, append the $5-k$ frame columns complementary to its other labels and take the five-dimensional determinant, with its orientation. This also handles a $D$. Every hole is paired with the corresponding mixed column and contributes no determinant. Their product extends the monomial, with precisely $n$ determinants. Its projection to the exterior quotient gives the prescribed frame value. This explicit lift is needed for the lower bound on incoming rank.

## Equations at the frame

Let $E_{ij}$ act on the remaining jet labels, replacing $j$ by $i$ on a word and $i$ by minus $j$ on a dual hole label. For $i=0,1,2,3$, differentiation with respect to entry $j$ of frame column $i$ is represented on determinant vectors by
$$
                          n\delta_{ij}-E_{ij}.
$$
For $i=4$ this expression must vanish. Indeed apply the infinitesimal character equation before restriction, as in the [order-eight frame](determinant.md#restriction-to-a-frame). In the exterior quotient the individual column derivatives are used only in the combination
$$
     \sum_{\substack{\alpha=1,2,3\\\mathrm{traceless\ basis}}}
                   \chi^{i,\alpha} D_{ij}(n\delta_{\alpha j}-E_{\alpha j}).
$$
It descends because the underlying differential annihilates the three relations. Equivalently the combined frame operator annihilates their ideal modulo itself. To verify this, apply it to $\chi^0-\sum_{\alpha=1}^3[e_\alpha,\chi^\alpha]$ with determinant weight zero. The only terms are a symmetric pair of hole labels contracted against skew $D$, by the bracket and the odd sign. The stabilizer acts on the ideal as well. One can thus eliminate $\chi^0$ before the test and substitute the same formula again in the output. The left exterior multiplication, dual replacement sign, word signs and all doubleton multiplicities are included in the script.

Normally we test the full weight-zero component for the traceless colour group acting on the holes and the three traceless columns. This suffices to test all spatial coefficients before applying any colour condition to the spectator paths. Indeed these representations are built from copies of the three-dimensional adjoint and trivial modules. Every irreducible has integral spin and contains weight zero. We measure weight by half the eigenvalue of the diagonal generator. In the frame give the spatial labels $0,1,2,3,4$ weights $0,-1,0,1,0$ on words. Use the opposite on dual directions, and add $1,0,-1$ on the three components of each hole. The frame weights follow by compensating conjugation of the three fixed columns by the inverse spatial action. The operation named “up” in the script acts on the hole components and makes the same compensation by the infinitesimal character formula on the columns. It raises the indicated weight by one.

There are two tests where the only mark is a power of $\Theta$, with no outside factors. In these tests we may impose diagonal invariance, by adjoining “up” to the weight-zero equations. This only uses the ordinary $\mathfrak{sl}_2$ action. The invariant dimension of the incoming space is its weight-zero dimension minus its weight-one dimension. The calculation uses injectivity on the entire incoming weight zero before taking this difference.

## The coupled equation

At $q=23,\ell=17$ the cost-one markers in decreasing number of odd ends are $\Theta$, a mixed doubleton and an even-even triple. All have $m=3$. For the first mark there are six $D$'s. On its own the scalar test leaves at most $8716-8692=24$ vectors. The incoming invariant rank is $304-284=20$. One must also use the equation with the mixed doubleton.

Joining $X$ with $\Theta$ removes one even and one odd endpoint and leaves a mixed doubleton. Its coefficient is a nonzero traceless matrix in the remaining endpoints. Indeed the two orientations of the symmetric pair and the two orientations of the odd-odd pair give the symmetric two-by-two tensor multiplied by the alternating matrix on one side. In particular taking the $11$ component of the symmetric input and the two different odd labels gives a nonzero off-diagonal output. In the hole coordinates the coefficient is the traceless hole, up to a common nonzero scalar by irreducibility. With $\Theta$ in direction $j$ the operation sends it to
$$
                    \chi^{i,\alpha} T_{ij}
$$
for the selected traceless component $\alpha$ of the mixed doubleton, with $T_{ij}$ its exterior jet pair. This is the contraction of the two orientations of that pair. The remaining equation adds the diagonal differential of the corresponding mixed-marker coefficient. A common nonzero rescaling can be absorbed in this second unknown. No other merger reaches the equation from a mark with as many or more odd ends, at this cost.

Take just $\alpha=1$, of weight one. Allow all $2464$ weight-one frame coordinates in the second unknown, with $m=3,d=5,L=(2)$. Even without its highest or stabilizer equations the stacked test gives
$$
                  8716+2464-11160=20.
$$
The twenty true incoming invariants project to twenty independent leading terms and solve these equations, since the full differential squares to zero. Thus the leading $\Theta$ term is exact. Subtract its full boundary, then treat the mixed and triple markers separately with their own diagonal tests. The other invariant test, $m=2,d=6,L=(2)$, is the mark $\Theta^2$, and gives $10406-10380=320-294=26$.

## Rank and reproducibility

The [receipt](frame.log) lists each distinct frame calculation once. In every row the incoming rank equals the required upper bound on the kernel. Ignoring any further constraints on the target or on the source frame can only weaken the bound. Each modular pivot is a lower bound over the rationals for the corresponding integer matrix. In particular the computation uses no assumption that invariant spaces or the polynomial exterior quotient have the same dimensions in finite characteristic. Across the 54 tests the check is
$$
                          137330-136686-644=0 .
$$
The [elimination](frame.cpp) reduces after at most 500 additive updates of at most $1008^2$ in any entry, within signed 32-bit arithmetic. The [script](frame.py) generates the matrices and builds the eliminator in a temporary directory. Run
~~~sh
python3 -IB frame.py | cmp - frame.log
python3 -IB frame.py 997 | sed '1s/997/1009/' | cmp - frame.log
~~~
Both primes give the same receipt apart from the first line. This completes the tests in the exterior quotient. The finite filtrations and exact sequences of the [endpoint argument](endpoint.md) give the no-cycle vanishing in the table.
