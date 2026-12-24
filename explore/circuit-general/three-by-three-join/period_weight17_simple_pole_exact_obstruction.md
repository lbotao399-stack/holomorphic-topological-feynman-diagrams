# Ordinary weight-17 simple-pole masters miss exactly one primitive direction

Consider the fixed-letter ordinary simple-pole masters \(A_n[X^pY^q]\), \(M_n[X^pY^q]\), with weight \(2n+p+q+1=17\) and the usual normalized holomorphic simple-pole conventions. Modulo all lower positive-weight ordinary products and ζ(17), the ambient ordinary weight-17 quotient has dimension 6 (ordinary Hoffman-coordinate dimensions \(49-42-1\)). The span of **all** these simple-pole masters in that quotient has **exactly dimension 5**.

To reduce the finite test, mixed even-\(F\) masters are same-pole combinations by conjugation and inversion: \(M\) has symmetric kernel \((A^{-1}+B^{-1}-(AB)^{-1})/2\), and inversion takes the last kernel to a same-pole kernel while linearly transforming the coordinate logarithms. Odd-\(F\) same-poles vanish by conjugation. Odd-\(F\) mixed-pole with nonzero log degree reduces to an even-\(F\) family by the fixed-letter harmonic derivative identities; at weight 17 an odd power cannot be bare. The zero-dilogarithm cells consist of single odd zetas and their products by the exact normalized gamma calculation, hence vanish in the quotient. It is sufficient to test all \(p,q\ge0\) for \((n,p+q)=(8,0),(6,4),(4,8),(2,12)\), exactly 28 cells. No reflection restriction on the log exponents is used in the complete replay.

## Exact coaction certificate

The six degree-minus-17 scalar nested commutators in row-functional order are
\[
[D_3,[D_3,D_{11}]],\quad
[D_3,[D_5,D_9]],\quad [D_5,[D_3,D_9]],\quad
[D_7,[D_3,D_7]],\quad [D_5,[D_5,D_7]],\quad
[D_3,[D_3,[D_3,[D_3,D_5]]]] .
\]
Each lower primitive cut is normalized by the single-zeta coefficient, checked to annihilate lower products. For weights 5, 7 and 9 this uses exact finite ordinary duality and extended double shuffle spanning bases with no assets. Weight 11 uses only the 6,883-byte authenticated Nikhef mzv11.prc.bz2 asset (SHA-256 e04871a5322d8566af5b7ab5ecf4fc1dc2c8c58676f81f7a630b42a9754b4439), embedded in the script; its product annihilation is checked over \(\mathbb Q\). Weight 3 is normalized directly. The exact computation clears the denominators of each length-\(r\) functional by scales \(1,2,16,144,3840\) for \(r=3,5,7,9,11\), respectively. Every displayed coordinate below uses products of these row scales, with no finite-field reduction. Array arithmetic is guarded by exact overflow bounds.

On these six scaled cuts, all 28 exact column vectors lie in the kernel of the rational functional
\[
\phi=\left(-\frac{429}{8371784},\,\frac{1310}{1046473},\,
\frac{115830}{723112843},\,-\frac{405}{8371784},\,
-\frac{164430}{723112843},\,1\right).
\]
The five independently spanning rows are \(A_8[1],A_6[X^4],A_6[X^2Y^2],A_4[X^8],A_4[X^6Y^2]\). Adjoining the convergent descending \(\zeta(2,1,14)\) gives six rows and nonzero exact determinant \(-83634615958499387492043967931734643923691938800205824000000000\). Its six-vector is \((61440,2304,3456,2048,256,0)\), with \(\phi\)-value \(138240/1046473\). All six derivations annihilate the positive-weight product span and ζ(17); this nonzero determinant proves injectivity on the 6-dimensional ambient quotient. Thus rank five on the explicit cells is an **upper as well as lower** bound, not simply a modular sample failure.

The result is a precise obstruction to spanning ordinary arithmetic with only fixed-letter simple-pole cells at this weight. It is not an obstruction for the diagonal universal periods or for complete graph integrals, whose lower sectors and diagonal masters are separate. Numerical interpretation of the homogeneous quotient uses the independently replayed external numerical Hoffman theorem; the exact cut certificate is motivic/formal and does not assert algebraic or ungraded independence of graph scalars.

Replay: period_weight17_simple_pole_exact_obstruction_replay.py (Python, NumPy and SymPy; no network or external file required).

## Fully table-free replay

The [standalone exact replay](period_weight17_simple_pole_tablefree_replay.py) obtains all 512 weight-eleven indecomposable word coordinates by extended double shuffle. It removes the auxiliary authenticated table from this proof, checks annihilation of the weight-eleven product space, and independently cold-reproduces all 28 columns, rank five and the full six-dimensional determinant after appending the missing direction.
