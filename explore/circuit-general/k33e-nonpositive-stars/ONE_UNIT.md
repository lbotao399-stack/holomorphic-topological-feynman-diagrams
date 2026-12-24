# One-unit conformal imbalance: reduction to tetrahedron moments

Continue [weighted three-point factorization](WEIGHTED_SEPARATOR.md). Keep its \(K_{3,3}+e\) and edge order, position weights \(b_e=q-\alpha_e\), and position-projective normalization \(I_q=(\prod\Gamma(b)/\Gamma(q))J\). Replace the two endpoint balances by \(\sum_{e\ni0}\alpha_e=2q-1\), \(\sum_{e\ni1}\alpha_e=2q\). We give a finite reduction for the positive, absolutely convergent tetrahedron subfamily specified below; it is not a claim about arbitrary imbalances.

## Moment identity

Invert around \(x_5\). The conformal weights at both integration vertices again cancel their volume Jacobians, except for the factor \(|y_0|^2\) at vertex 0. Set \(z=y_0-y_3\), \(u=y_4-y_3\), \(d=|u|^2\), and \(w_i=b_{0i}+b_{1i}\) for \(i=3,4,5\). Define \(h=2q+1-b_{01}-w_5\). Let \(A_0,A_3,A_4\) be the position integrals of the inverted two-point graph at unit separation with respective insertions \(1,|z|^2,|z-u|^2\). They are \(K_4\) position integrals: for \(A_0\) add dummy edge \(34\) of power \(q-h\); for \(A_3,A_4\) lower power \(03,04\) respectively by one and raise the dummy power by one. Its unit separation makes each dummy edge identically one. All six tetrahedra in this section are required to have powers in \(\{1,\ldots,q-1\}\), correct homogeneity and convergent projective power counts. These checks suffice for each position integral to exist absolutely by the preceding normalization.

The inverted \(|y_0|^2\) insertion splits into \(|z|^2+|y_3|^2+2z\cdot y_3\). Rotations fixing the two anchors force the integral of \(z\) to be parallel to \(u\). Contract with \(u\) and use \(2z\cdot u=|z|^2+d-|z-u|^2\). The whole inner integral after inversion, before the external multipliers, is
\[
 \frac{d^{-h}}{2}\big[
 d(A_3-A_0+A_4)
 +|y_3|^2(A_0-A_3+A_4)
 +|y_4|^2(A_3+A_0-A_4)
 \big].
\]
The scale powers follow from the \(2q\)-dimensional measures of two integration variables and their five edge weights \(4q+1-b_{01}-w_5=2q+h\). For clarity, terms may have either sign; no cancellation of divergent integrals is used.

Multiply by the external inversion factors \(|x_3-x_5|^{-2w_3}|x_4-x_5|^{-2w_4}\). Set \(p=(h,w_3-h,w_4-h)\) in triangle order \(34,35,45\). The three terms contribute corrections to \(p\) of \((-1,1,1)\), \((0,1,0)\), and \((0,0,1)\), respectively, because \(d=|x_3-x_4|^2/(|x_3-x_5|^2|x_4-x_5|^2)\) and \(|y_i|^2=|x_i-x_5|^{-2}\). Denote these three outer \(K_4\) position integrals (retain \(2i\) for \(i=3,4,5\)) by \(B_1,B_2,B_3\). The original position integral is
\[
 J_G=\tfrac12\big[(A_3-A_0+A_4)B_1+(A_0-A_3+A_4)B_2+(A_3+A_0-A_4)B_3\big].
\]
Apply the same position-projective normalization separately to each factor. This puts the covered subfamily in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(3)^2\).

## Exact witness and observed scope

At \(q=3\) take \(\alpha=(1,1,2,1,1,2,2,1,2,2)\), in order \(01,03,13,23,04,05,14,15,24,25\). The trivalent sums \(4,5,5,5\) are all strictly above \(q\). One endpoint has incidence sum 5 and the other sum 6, so neither of the two previous reductions applies. The exact normalized position integrals from the wheel residue evaluation are
\[
 (A_0,A_3,A_4)=(1,\zeta(3)-1/3,\zeta(3)-1/3),\qquad
 (B_1,B_2,B_3)=(\zeta(3)-1/3,1,\zeta(3)-1/3).
\]
Thus the original **scalar** period is
\[
 I_3(G;\alpha)=\frac12\zeta(3)^2-\frac13\zeta(3)+\frac{11}{36},
\]
which exceeds the endpoint-balanced path-pair witness in the preceding packet by exactly \(1/4\). This exact cancellation is a period identity, not an independence claim.

For a fixed imbalanced endpoint 0 and fixed inversion about 5, the number of input tuples where all six scalar reductions pass the stated positive convergence test is 3, 101, 999 at \(q=3,4,5\), of which 3, 90, 868 lie outside the nonpositive-star slice. No count for other inversion choices is needed for the claim.

Run python3 verify_one_unit.py with the companion verify_weighted.py in the same folder. The script checks the reduction indices and their sector margins; the analytic rotation/inversion argument supplies equality. It recomputes the six tetrahedron evaluations using the exact residue formula.
