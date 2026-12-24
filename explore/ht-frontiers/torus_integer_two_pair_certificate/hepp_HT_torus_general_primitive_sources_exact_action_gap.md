# A true fixed-shape action gap for another primitive source pair

The complete no-gap theorem is specific to the original source and covector choices. This note gives a strict counterexample to its naive extension for the **same paired scalar torus kernel family**, replacing only the two source vectors and the linear external covector. It does not claim that this modified scalar observable is an undeformed BV graph.

For compact clarity write \(a',b'\) for the source vectors in orthonormal spatial coordinates, \(d'\) for the transformed covector, \(J_m=|w|^2+m^2\), \(J_\pm=|w|^2+(m\pm1)^2\), \(x_i=w\cdot i'\), and
\[
P_i=(J_m+\rho^2|i'|^2)^2-4\rho^2 x_i^2 .
\]
Use the exact paired scalar link
\[
f_{m,\rho}(w)=
-\frac{2m^2(d'\cdot w)\left[(J_m+\rho^2|a'|^2)x_b+(J_m+\rho^2|b'|^2)x_a\right]}
{P_aP_bJ_-J_+}.
\]
This displays source-exchange symmetry and linearity in d explicitly, and agrees for the original sources with the paired kernel whose m1 split and Taylor coefficients are used in the campaign. In particular no additional term declared zero by a fixed-source relation has been removed. Define the physical lattice amplitude, origin omission, and real lateral-average subtraction using the same normalizations as before.

Take
\[
a=(3,1),\quad b=(3,4),\quad d=(-5,6),\qquad
L=\begin{pmatrix}1&0\\-5/12&1/2\end{pmatrix},\quad Q=L^{\mathsf T}L .
\]
Both source vectors are primitive; their determinant is 9. Then \(a'=(3,-3/4)\), \(b'=(3,3/4)\), and \(d'=L^{-\mathsf T}d=(0,12)\). In the transverse real reflection \(w_y\mapsto-w_y\) the source vectors exchange and \(d'\) changes sign. Thus the full scalar kernel is reflection-odd, for every m and ρ. The reflection does not preserve the dual lattice: on integer reciprocal labels it sends \((p,q)\mapsto(p+5q/3,-q)\).

## Geometric shells and exact vanishing

A reciprocal vector \((p,q)\) has squared length \((p+5q/6)^2+4q^2\). The unique geometric shortest pair is \(\pm(1,0)\), of length 1. In fact **every horizontal reciprocal Fourier coefficient vanishes**, at all masses, because the Fourier factor is fixed by the transverse reflection whereas the scalar kernel changes sign. The exact same reflection cancels their real massless Fourier pieces at each pair, including the local angular term, so that subtraction does not reintroduce a horizontal sector. This is an exact fixed-shape disappearance, not just two short-radius jets or cancellation with longer lengths.

The unique first nonhorizontal pair is \(\pm l\), \(l=(-1,1)\), of length \(\lambda_l=\sqrt{145}/6\). For q=1, minimizing over the integer p gives p=−1; the next value p=0 has length 13/6. For |q|≥2 the length is at least 4. Thus other nonhorizontal modes have a strict gap above \(\lambda_l\); the intervening horizontal pair of length 2 also vanishes exactly.

## Exact surviving physical prefactor

Orient the orthonormal frame along l, and normalize its reciprocal length to one as in the usual saddle formulas. The longitudinal/transverse projections are
\[
(n,A)=(-2,-47/8),\quad
(j,B)=(1,-49/8),\qquad
(d_x,d_y)=(864/145,-72/145).
\]
The distinct integer-label phase selection kills the first relative Watson coefficient without any restriction on d: both triangular label groups have distinct nodes, and their zero/linear/variance moments vanish as in general-shortest-first-saddle-selection.md. At the next order the direct second Watson expansion (see exact Python replay below) gives the two m1 group contributions \(-43314/145\) and \(46898/145\), plus the m2 simple-pole contribution \(-256/145\). Thus \(S_2=3328/145>0\). As another exact check, let \(d_A\) satisfy \(d_A\cdot a'=0,d_A\cdot b'=-1\), and \(d_B\) the swapped equations. Then \(d'=-9d_A+9d_B\). The established distinct-label S₂ formula at d_A and d_B gives respectively \(-263327/93960,-23711/93960\), hence the same total. The direct replay uses the displayed general kernel and does not require trusting this decomposition alone.

The final actual-minus-prescribed-Laplace asymptotic is
\[
C(\rho;Q)=\frac{832\pi}{145\sqrt{\lambda_l}}\,
\rho^{5/2}e^{-2\pi\lambda_l/\rho}(1+O(\rho)),
\qquad\lambda_l=\sqrt{145}/6>1.
\]
In particular the first nonzero action is **strictly larger** than the geometric shortest reciprocal action \(2\pi\). Unlike a reflected lattice, the present lattice does not make the whole amplitude zero.

## Why the subtraction does not leave other terms

The angular Abel-center identity, exact per-mode massless/Laplace product match and contour comparison of hepp_HT_torus_negative_hex_equal_norm_uniform_massless_subtraction.md are branchwise statements about the displayed kernel. Their ingredients remain valid for these independent integer sources: nonperpendicular branch separations use nonzero integer projections, the two literal null poles are simple/distinct at u=0, and the angular theta bound requires only a traceless homogeneous angular term and the same origin omission. The orthonormal continuum term is separately zero by reflection. For any positive-axis perpendicular branches, exact source reflection maps the entire a-perpendicular reciprocal family to the entire b-perpendicular family despite not preserving the full lattice: the primitive \((1,-3)\) maps to \((-4,3)\), opposite to the primitive \((4,-3)\), and the inverse map is the same reflection. Thus their branch pieces are exactly opposite with common endpoints and cancel before continuation. The positive-axis Laplace integral here therefore already equals the specified real average; no hidden real-axis obstruction or extra term arises. For horizontal modes the massless expression including its angular projection is itself reflection-odd before pairing; its real contribution vanishes. All surviving longer pair contours can use any fixed submass depth σ with \(\sqrt{145}/13<\sigma<1\), and their strict gap survives the lattice sum. The retained l has nonzero projections for both sources, and its local triple/simple saddles use the standard strict-gap residue isolation.

## Independent exact coefficient replay

Use \(K=2\pi\) symbolically, \(c\) the weighted center, \(V\) the variance, \(e=K^2V/2\); \(H,U,D\) are defined explicitly below. At second order the independent retained expression is
\[
K^2(c\nabla)^2H/2-K^2VD-K(c\nabla)U-e(U-K(c\nabla)H)+e^2H/2.
\]
The unshifted higher Watson term has zero phase average and drops. This formula follows by Taylor multiplying the shifted triple multiplier/first correction and the variance exponential, with the normalized simplex moment identity at distinct true integer nodes. The m2 unshifted simple residue contributes \(8d_x(n+j)/27\) in the same relative units.

Standalone [exact Watson coefficient replay](verify_general_source_strict_action_gap.py).

## Exact covariance scope

The no-gap theorem automatically transfers to every **unimodular** integer source basis (a,b) with the same covector pairings d·a=0 and d·b=−1: take the unique integer unimodular basis transformation sending the original ordered source basis to the new one, transport Q as a Gram matrix and d contragrediently, and change lattice variables. There is no separate phase or saddle assumption. The counterexample above has determinant 9 and different pairings, so it does not disprove a conjecture imposing those pairings for nonunimodular bases. It can nonetheless be written with the covector's coordinate vector exactly (1,−1): set M=[[1,−7],[1,−6]] (determinant one) and use w_old=M w_new. Then a_new=(−11,−2), b_new=(10,1), Q_new=MᵀQM and d_new=Mᵀ(−5,6)=(1,−1), preserving all actions and prefactors. Both new sources remain primitive. Thus the source generalization fails even when the named covector's coordinates are held fixed, though not its source pairings.
