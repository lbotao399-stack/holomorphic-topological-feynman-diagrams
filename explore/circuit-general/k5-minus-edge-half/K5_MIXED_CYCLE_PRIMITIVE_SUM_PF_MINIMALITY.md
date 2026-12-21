# Exact order-three minimality for the normalized physical even fiber

Use the normalization Y and the explicit order-three operator of K5_MIXED_CYCLE_PRIMITIVE_SUM_PICARD_FUCHS.md, with \(h=s^2,\ d=h(h-5)/(h-1)\) and residue-normalized form \(\Omega\). This note proves minimality over the algebraic function field, including any finite algebraic extension of \(\mathbb C(h)\). It concerns the physical **even angular fiber** along the one-parameter shape deformation, not an equation for a fully integrated constant or a statement about unrestricted analytic equation coefficients.

## Elliptic quotient remains irreducible on finite covers

The rank-two residue-free block is the elliptic curve \(v^2=u(u-d)(u-d-4)\). At a nonsingular real base point \(d\in(-4,0)\), the intervals \([d,0]\) and \([0,d+4]\) lift to simple vanishing cycles for \(d=0\) and \(d=-4\), respectively. Their intersection is ±1: on the branched double cover the two adjacent intervals meet at the shared branch point, where their lifts cross once (or equivalently perturb locally to a transverse intersection). The two nodal monodromies are nontrivial powers of their Picard–Lefschetz transvections; each fixes precisely its own vanishing-cycle line. One can also see nontriviality without assigning the power: the local dual period \(\int du/v\) has a nonzero logarithm when the adjacent roots collide, whereas the interval vanishing-cycle period remains finite and nonzero. Hence these two monodromies have no common invariant line.

The rational map \(h\mapsto d\), and subsequently any finite algebraic base change, gives a finite covering after deleting branch points and singularities. In a finite-index subgroup some positive power of each original loop survives. Powers of the two nontrivial unipotents still have distinct fixed lines. Thus the elliptic block is irreducible over all such finite covers. The physical cycle between \(d\) and \(d+4\) has nonzero elliptic projection; its orbit therefore spans the full two-dimensional elliptic homology. In particular a residue-free algebraic differential class whose period over this cycle vanishes identically must be zero, by continuation and nondegeneracy of the period pairing. The two cohomology classes \(\omega_0=du/v,\ \omega_1=u\,du/v\) are independent: a meromorphic primitive of a nonzero combination would either have a single simple pole at infinity (impossible on genus one) or be a global primitive of a nonzero holomorphic form. These arguments also show \(Y'\) has genuine elliptic order two, using the nonzero cyclic determinant of its evaluation rows derived previously.

## No horizontal lift of constant residue

The explicit connection is
\[
 \omega_0'=L\omega_1,\quad \omega_1'=K\omega_0,\quad
 \omega_2'=r_0\omega_0+q_0\omega_1,
\]
with the rational coefficients in the previous note and \(\omega_2\) of residues ±1. A horizontal residue-one lift over \(\mathbb C(h)\) would be \(\omega_2+U\omega_0+V\omega_1\) for rational U,V satisfying
\[
 U'+K V+r_0=0,\qquad V'+L U+q_0=0 .
\]
There can be no poles at an ordinary finite point by comparing the maximal pole order of the vector with its derivative. At \(h=0,5\) and the two roots of \(h^2-h-4\), the homogeneous coefficient matrix has at most a simple pole and its residue is nilpotent (only the L entry may have a pole); the inhomogeneity has at most a simple pole. A vector pole of order \(n\ge1\) would require the leading vector to have a nonzero integer residue eigenvalue, impossible.

At \(h=1\), write \(x=h-1\). Then \(K=2/x^2+1/2,\ L=-1/8+O(x)\), \(r_0=1/(2x)\), and \(q_0\) is regular. If U or V has a pole, both do: the first equation excludes a V pole with U regular, and the second excludes a U pole with V regular. For pole orders \(m,n\ge1\) respectively, the first equation requires \(m=n+1\) and \(m\,U_{\rm lead}=2V_{\rm lead}\). The second requires \(-n V_{\rm lead}-U_{\rm lead}/8=0\), hence \(n(n+1)=-1/4\), impossible. Thus both are regular at 1, and the first equation's double and simple poles require \(V(1)=0\) and \(V'(1)=-1/4\).

It follows that U,V are polynomials, and \(n=\deg V\ge1\). At infinity \(K=1/2+O(h^{-2})\), \(L=-1/(2h^2)+O(h^{-3})\), \(r_0=O(h^{-1})\), \(q_0=O(h^{-2})\). The first equation requires \(m=\deg U=n+1\), \(m\,U_{\rm lead}=-V_{\rm lead}/2\); then \(n\,V_{\rm lead}-U_{\rm lead}/2=0\) by the second. Again \(n(n+1)=-1/4\), a contradiction. No rational horizontal residue-one lift exists. If such a lift existed over any finite extension of \(\mathbb C(h)\), average the traces of U,V over that extension. Derivation commutes with trace in characteristic zero, and the rational inhomogeneous terms are unchanged after averaging. This would give the forbidden rational lift. The obstruction therefore holds also after passing to the physical algebraic t-cover.

## Consequence for scalar order

Suppose \(Y\) satisfied a homogeneous scalar differential equation of order at most two over a finite algebraic coefficient field. If the coefficient of Y were zero, it would give order at most one for \(Y'\), impossible by the irreducible elliptic block and the nonzero cyclic determinant. Otherwise one can solve it in the form \(Y=R Y'+S Y''\) with R,S algebraic. Then
\[
 \beta=\Omega-R\Omega'-S\Omega''
\]
has constant residue one and identically zero period along the physical cycle. Its Gauss–Manin derivative is residue-free and has zero period on that cycle. By elliptic irreducibility and continuation it must vanish in cohomology. This would make β a horizontal residue-one lift, contradicted above. Therefore the exhibited scalar order three is minimal over every finite algebraic coefficient extension.

The normalization relating Y to the physical even angular fiber is a nonzero algebraic factor, so it preserves this minimal order. Likewise the shared subtraction is identically zero on the local deformation used here. Subtracting the odd elementary fiber changes the scalar observable and is not included in this minimality statement. No conclusion about the integrated multivariate period or its arithmetic is implied.
