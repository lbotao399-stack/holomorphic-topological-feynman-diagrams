# Genuine-point monodromy of the rational angular systems

Use the rational rank-eight original angular observable and the rational rank-seven algebraically normalized observable in K5_MIXED_CYCLE_POSITIVE_FIBER_RATIONAL_T_ORDER.md. Their cyclic rank proofs ensure that the following local Jordan forms of the first-order systems are the full local solution monodromies of their respective minimal scalar equations. They are not statements that a particular physical branch alone displays every Jordan block, and not statements about any subsequent multidimensional integration.

| True location | Rank-eight monodromy Jordan form | Rank-seven normalized form |
|---|---|---|
| \(t=0,\ \pm2i\), each | \(J_2(1)^{\oplus2}\oplus 1^{\oplus4}\) | \(J_2(1)^{\oplus2}\oplus1^{\oplus3}\) |
| Each root of \(t^2+2t+5\) or \(t^2-2t+5\) | \(1^{\oplus4}\oplus(-1)^{\oplus4}\) | \(1^{\oplus4}\oplus(-1)^{\oplus3}\) |
| \(t=\infty\) | \(J_2(1)^{\oplus2}\oplus1^{\oplus4}\) | \(J_2(1)^{\oplus2}\oplus1^{\oplus3}\) |

Thus the four twist branch points are semisimple; at the elliptic degenerations the unipotent part has rank two, square zero, and no length-three Jordan block.

## Finite places

The rank-eight rational system is the direct sum of the rank-three blocks \((U_{b,0},U_{b,1},X_a)\), \((U_{a,0},U_{a,1},X_b)\), and the scalar blocks \(1,\Delta\). Write \(d=t^2\). The elliptic connection entries are \(K=t,\ L=-1/[t(t^2+4)]\). At \(t=0\), the residue of L is \(-1/4\); both anchor twist functions are regular and nonzero. The only additional residue in each rank-three block is from the coupling of the X row to elliptic index 1: \(a^2w_1\) or \(b^2w_1\) has residue \(1/8\), since \(w_1=t(3d^2+8d+5)/(8d\Delta^2)\). Thus each block residue has just its second column populated, with zero entry in its second row, and has rank one and square zero. At \(t=\pm2i\), the residue of L is \(+1/8\) and all additional X couplings are regular. All residue eigenvalues at these places are zero, so no positive-integer resonance can modify the pure-residue normal form. The normalized block \((\Delta\Pi_0/\pi,\Delta\Pi_1/\pi,X)\) behaves identically, except its index-1 coupling residue at zero is \(1/40\), also yielding the same Jordan type block by block.

At a root of \(a^2\), the rank-eight block involving \(U_b\) is elliptically ordinary; X_a alone has residue eigenvalue 1/2, because its extra couplings contain \(a^2w_i\), which are regular. In the other block both entries of \(U_a\) have residue 1/2, X_b has residue zero, and any off-diagonal coupling residue is between these distinct eigenspaces. The residues are therefore semisimple. The separate Δ factor contributes one further −1, and the constant contributes +1. Exchange a and b at the other two points. In the normalized system the Δ-twisted elliptic block contributes −1 twice and only one of the two separate a,b factors contributes another −1. All these residue eigenvalue differences are zero or ±1/2; they provide no positive-integer resonances.

## Infinity: the possible length-three resonance cancels exactly

Put \(z=1/t\), \(Q_s=1+2sz+5z^2\) for \(s=\pm1\), \(D=Q_+Q_-=1+6z^2+25z^4\), \(L_s=(1+sz)/Q_s\), and \(J=(1+4z^2)^{-1}\). For the block whose X is \(X_a\) if \(s=+1\) and \(X_b\) if \(s=-1\), scale the other twisted elliptic index one by \(z^2\) and scale the X variable by \(z^4\). In the \(z\partial_z\) equation the elliptic part becomes
\[
 \mathcal A_s=\begin{pmatrix}-L_{-s}&J\\-1&2-L_{-s}\end{pmatrix},
\]
and the X quotient has coefficient \(\mathcal D_s=4-L_s\), with coupling row
\[
 \mathcal C_s=\frac{Q_s}{8D}
    \left(3+12z^2+17z^4,\,-3-8z^2-5z^4\right).
\]
At zero the elliptic residue is a rank-one nilpotent, and the quotient exponent is 3. This difference permits a resonance at order 3 and might in principle produce a Jordan block of length three. But adding \(U_s(z)\) times the elliptic pair to the scaled X, with \(U_s=Q_s(1,-1)/8\), gives the exact new coupling
\[
 zU_s'+U_s\mathcal A_s-\mathcal D_s U_s+\mathcal C_s
 =\left(-\frac{Q_s z^4}{D},\
          \frac{Q_s z^4(3-5z^2)}{2D(1+4z^2)}\right).
\]
This identity follows by multiplying the displayed rational functions and using \(L_++L_-=(2+6z^2)/D\), or by the companion exact script. Thus the entire potentially resonant obstruction vanishes. Corrections to the gauge starting at order 4 uniquely remove the remainder by Frobenius recursion: at each order n≥4 the coefficient matrix is \((n-3)I+\mathcal A_s(0)\), invertible because the latter summand is nilpotent. The resulting convergent analytic gauge is the usual regular-singular reduction; equivalently it follows by a standard convergent majorant of the recursion, whose inverse is \(O(1/n)\). The elliptic block has a single unipotent Jordan block of size two, and the integer exponent-three line contributes a separate +1. Δ is meromorphic single-valued near infinity, so its line and the constant line contribute +1.

For the normalized block use the Δ twist on the elliptic pair, scale its index one by \(z^2\), and scale \(X=\Delta W/\pi+1/2\) by \(z^2\). The same formulas hold with \(L_{-s}\) replaced by \(L_\Delta=(2+6z^2)/D\), \(\mathcal D=2\), \(Q_s\) replaced by 1 in the coupling, and \(U=(1,-1)/8\). The identical residual shows that its resonance (quotient exponent 2, elliptic residue eigenvalue −1) also vanishes. The other elliptic block gives the second size-two Jordan block; a,b are meromorphic single-valued at infinity. This completes the normalized contrast without a separate scalar determinant computation.
