# Two-edge cuts and signed color ranks at order six

The [bubble stream](../bubbles/reduce.py) is restricted to targets outside the three ladders, the twelve original [tetrahedral indices](../k4/original.py) and the [six-vertex terminal list](../six-core/classify.py). Indices 62 through 68 stay in this calculation. Earlier values are untouched. All numbers below refer to the fixed four-source detector in [the orbit audit](../../../../notes/reviews/verify_20261213_bare_orbits.py).

| Quantity | Before the cut test | After |
|---|---:|---:|
| Reduced target graphs | 4,135 | 4,135 |
| Signed source requests | 41,238 | 37,809 |
| Nonzero coefficients in the rank polynomial | 103,334 | 96,732 |

Exactly 1,991 targets have a two-edge cut separating the four source slots into two pairs. On 76 of them no chain has two marks. These 76 account for 236 of the 3,429 additional zeros. A second test at positive integer resistances proves that **every surviving request is a nonzero density**. No claim of nonzero integrated periods follows.

## Vanishing theorem

Take a graph in this census with a two-edge cut separating momenta 0,1 from 2,3. The latter two are collinear. Use \(A,B\) for the respective connected sides, with cut edges \(e,f\) directed into and out of \(B\). Denote the original resistances by \(t\), a cycle matrix by \(C\), the metric by \(M=C\operatorname{diag}(t) C^T\), and the two Kirchhoff currents by \(y^a\). In [the original signed formula](../k4/original.py), the relevant exterior product is

\[
 \bigwedge_{a=1}^2\bigwedge_{j=1}^6
    (C\operatorname{diag}(y^a)\,dt)_j
 \;\wedge\;
 \operatorname{Pf}\!\left(-\tfrac12 dM\,M^{-1}\wedge dM\right).
\]

The Kirchhoff equation \(C\operatorname{diag}(t)y^a=0\) and \(dM(t)=M\) give a radial null vector. If the twelve one-forms are dependent there is nothing to prove. Otherwise restrict the Pfaffian to their seven-dimensional common kernel. One extra common null vector for its matrix of two-forms makes the degree-six product vanish there.

Work at a fixed positive point. Choose cycles internal to each side and one crossing cycle \(\gamma\) of value 1 at both cut edges. Add internal cycles of \(B\) to make its restriction \(\gamma_B\) orthogonal to those cycles in the resistance metric. This is a constant frame change for the pointwise calculation. In particular the frame change is **not differentiated**. Then \(M\) splits into the internal \(B\) block and the rest.

Set \(y^-=y^1-y^2\). The sources on \(B\) have zero difference, so the two cut values of \(y^-\) coincide, say at \(Y\). On \(B\) the current equals \(Y\gamma_B\) by conservation and orthogonality. Suppose first that \(Y\ne0\). Every tangent \(v\) in the common kernel satisfies

\[
 dM_{B,\gamma}(v)=C_B\operatorname{diag}(\gamma_B)v_B
 =Y^{-1}C_B\operatorname{diag}(y^-_B)v_B=0.
\]

Here \(C_B\) consists of the internal cycle rows on the edges of \(B\). The entries between the two internal blocks vanish by disjoint support. Thus every such \(dM(v)\) also splits off the \(B\) block.

Choose a tangent \(D\) by setting \(D_A=0,D_B=t_B\), and solve the two crossing one-form equations for \(D_e,D_f\). This is possible because in coordinates \((y^-,y^2)\) the cut vectors have common first entry \(Y\ne0\) and second entries differing by a unit, the total second source on \(B\) up to sign. The internal one-forms already vanish by Kirchhoff. The crossing difference equation gives

\[
 D_e+D_f=-\sum_{j\in B} t_j\gamma_j^2.
\]

Hence \(dM(D)\) equals \(M_B\) on the internal \(B\) block and vanishes elsewhere. Contracting the matrix of two-forms with \(D,v\) gives, up to the common factor,
\[
 dM(D)M^{-1}dM(v)-dM(v)M^{-1}dM(D)=0
\]
by block multiplication. Both connected sides have internal edges, so \(D\) is independent of the radial vector.

If \(Y=0\) and \(B\) has an internal cycle, an internal difference row is zero. If \(Y=0\) and \(B\) has no cycle, use the whole three-dimensional space of variations of \(t_e,t_f\) and simultaneous scaling of \(t_B\). The internal rows and the crossing difference vanish there. Impose the other crossing equation and \(dM_{\gamma\gamma}=0\), leaving a nonzero vector with \(dM=0\) independent of the radial vector. This finishes the proof at all positive points.

For a bridgeless graph two edges form a cut exactly when their cycle columns are equal up to sign in the integral fundamental basis. Indeed, a cut makes their cycle coordinates agree after orienting them consistently around a crossing loop. Conversely, if deleting both leaves a connected graph there is a cycle through one avoiding the other. The verifier checks that no column is zero, groups equal columns up to sign and recovers each partition by connectivity. At each of the twelve paired source placements it compares this test with the nonzero witnesses below.

## Three cyclic words and the exact dimension of the colored densities

Use the matrix units \(E_{12},E_{23},E_{34},E_{41}\) in label order. Only a full cyclic trace contributes. Reverse words give identical coefficients in the census, checked term by term. A cyclic word up to reversal is specified by its opposite-slot matching. This gives three rank polynomials per graph. Transport them through [the split-pair moves](../bubbles/reduce.py), including the original automorphism divisor. If a term sends an old assignment \(p\) to \(p\circ\sigma\) with coefficient \(c\), send its matching through \(\sigma^{-1}\) and multiply the polynomial by \(c\operatorname{sgn}(\sigma)\). This folds the permutation sign into the transported color. In particular the two terms of one move have effective multipliers \(-1/3,-1/3\) on their respective matchings.

For a target let \(W\) denote these three accumulated polynomials, indexed by matchings. For an assignment \(p\) from slots to labels denote the matching pairing labels \(a,b\) and their complement by \(m_{ab}(p)\). Exchanging 0 and 1 exchanges the two momentum coordinates, giving sign \((-1)^6=1\) on the density and a minus sign on the permutation weight. The paired coefficient is therefore
\[
 \operatorname{sgn}(p)\left(W_{m_{02}(p)}-W_{m_{12}(p)}\right).
\]
The three possible differences sum to zero with cyclic orientation. Taking signed orbit sums and deleting zero rows preserves this two-dimensional bound. Rebuilding the stream this way agrees exactly with every input coefficient. The calculation keeps the four rank powers \(0,2,4,6\) throughout.

For each graph, form the matrix of surviving densities at twelve resistance points and multiply it by the surviving rational weight matrix with four columns. Its rank modulo \(1\,000\,000\,007\) equals the exact rational rank of the original weight matrix on **every** graph. This proves that the rank bound is sharp for the coefficient functions of the colored density. The rank is one on 524 targets and two on 3,611 targets. The sum of these graphwise dimensions is 7,746. This is a statement before integration, with no independence assertion between different graphs.

## Verification

Run from this directory with Python, python-flint, NetworkX and a C++17 compiler. The first command may be skipped when the archived bubble stream is already available.

```sh
python -B ../bubbles/reduce.py --emit /tmp/htf-bubbles.jsonl
python -B verify.py /tmp/htf-bubbles.jsonl --emit /tmp/htf-cut.jsonl
```

[verify.py](verify.py) checks the input hash and [counts.json](counts.json). The optional output preserves all survivor weights, slot orders and graph indices. The verifier constructs a positively oriented integral cycle basis and three tree flows with return at vertex 13. [values.cpp](values.cpp) solves Kirchhoff's equations and computes the signed coefficient after multiplying by the common square root of the determinant. It uses facet 18, the factor \(-1/(8t_{18}\det(M)^2)\), the signed pivot minor of the twelve one-forms, all 15 Pfaffian pairings and 90 ordered wedges. It checks that every inverted element is nonzero. The first sample on each of graphs 62, 70 and 426 is also checked at all twelve placements by the original rational implementation.

The 595,440 finite-field values certify lower bounds only. A nonzero minor modulo the prime lifts to a nonzero rational minor because the matrices at those positive integer points have invertible denominators modulo the prime. For the uncolored surviving densities this gives a sum of graphwise lower bounds of 37,765. The 44-column gap on 22 targets is itemized in the receipt. The output stream prunes only the exact cut zeros. No linear combination is counted as an evaluated integral.
