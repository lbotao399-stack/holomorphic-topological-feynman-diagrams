# Positive two-jet covector discriminant for equal-norm, distinct-label shells

Fix the generalized paired scalar torus kernel, independent primitive sources of equal Gram norm, and arbitrary covector \(d=\kappa_+(a+b)+\kappa_-(a-b)\) in normalized orthonormal reciprocal coordinates. Fix a geometric shortest shell in which all constituent source projections are nonzero and distinct in absolute value. No odd-reflection assumption is imposed on d. In each frame put \(a+b=(p,S)\), \(a-b=(q,T)\), \(P=|a+b|^2=p^2+S^2\). All \(\kappa_\pm\) are common to the shell. The lower relative prefactor S1 is zero throughout this distinct-label sector.

**Positive exact identity.** For each shell pair,
\[
S_3-\frac{15}{8}S_2=
 \frac{2\kappa_+P}{27}
 \left(13+18\frac{p^2}{S^2}
             +9\frac{p^4}{S^4}\right).
\]
Here S cannot vanish: \(S=0\) would imply \(pq=0\) since \(a+b\perp a-b\), a repeated-absolute-value label. The shell sum consequently has the same strict sign as \(\kappa_+\) whenever \(\kappa_+\ne0\). No cancellation of the bracket is possible across reciprocal pairs. This is a statement about the paired scalar real contrast, not a gauge Ward identity.

The already-known odd-covector formulas are \(S_2^-=-104pq/27,\ S_3^-=(15/8)S_2^-\). For \(d=a+b\), the complete second and third coefficients are
\[
 S_2^+=\frac{2}{27}\left(21S^2-34p^2-3p^4/S^2\right),\qquad
 S_3^+=\frac{419S^6-262S^4p^2+171S^2p^4+72p^6}{108S^4}.
\]
Subtracting them gives the identity by elementary factor. The third formula uses the exact weighted cubic-residue replay below. It includes the m2 simple pole at this order; at zero finite-radius, its multiplier on the pole has even Taylor term \([p^2+(p^2-S^2)y^2]/27\), giving the m2 relative coefficient \((7p^2-8S^2)/27\). Source scaling permits q=1 in the replay. At S3 the distinct-node phase degree bound, even K parity and vanishing K⁻² established in the previous exact lower-jet analysis imply that only K⁰ occurs; source scaling then restores the degree-two homogeneous formula for arbitrary q.

## Exact rank and tuning statements

Write \(E=\sum S_2^+\), \(O=\sum S_2^-\), and \(R=\sum (S_3^+-15S_2^+/8)>0\). Then
\[
\begin{pmatrix}S_2\\ S_3-15S_2/8\end{pmatrix}
=\begin{pmatrix}E&O\\R&0\end{pmatrix}\begin{pmatrix}\kappa_+\\\kappa_-\end{pmatrix}.
\]
If O≠0 the two-jet map has rank two. The fixed tuning line \(S_2=0\) changes the first power to \(\rho^{7/2}\), never raises the action; its sign is \(\operatorname{sgn}\kappa_+\). If O=0 the common vanishing line is precisely \(\kappa_+=0\), and the prior reflection-family analysis decides further odd-covector behavior. In particular generic fixed covectors may be classified directly by this two-jet matrix even when the even S2 happens to vanish.

For a two-pair nonorthogonal shortest tie with both modes unmatched under source exchange, O cannot vanish. Indeed \(pq\) is a constant times \(\sin2\theta\). For the two first-mode directions, a zero sum forces either an orthogonal pair or opposite angles modulo π (a reflected partner). Both are excluded by the hypotheses. This gives a robust rank-two result on the entire equal-norm all-unmatched nonorthogonal two-pair stratum, not merely an isolated construction. Square and hexagonal shortest shells instead have O=0 and the earlier explicit tuned line \(d\cdot(a+b)=0\).

## Exact nonorthogonal fixture

Take direct eigenvectors \(u=(1,0)\), \(v=(2,7)\), and primitive sources \(a=u+v=(3,7)\), \(b=u-v=(-1,-7)\). Set \(Lu=(\sqrt{8/3},0)\), \(Lv=(0,1)\). Reciprocal coordinates \(X=k\cdot u,Y=k\cdot v\) satisfy \(Y\equiv2X\bmod7\) with squared length \(3X^2/8+Y^2\). The centered candidates X=1,2,3 have Y=2,−3,−1; the shortest two are (1,2),(3,−1), exactly \(\lambda^2=35/8\), inner product −7/8 and cosine −1/5. Nonzero X divisible by 7 or X=0 give longer vectors. All projected labels are distinct nonzero since p=2X,q=2Y and \(X\ne\pm Y\). With normalized \(P=140/3\), the signed coefficients are
\[
E=-1615/36,\quad O=416/27,\quad R=6846595/10368.
\]
The tuned fixed covector \(\kappa_+=1,\kappa_-=4845/1664\) thus has \(S_2=0,\ S_3=R>0\), giving \(C\sim R/(8\lambda^{3/2})\ \rho^{7/2}e^{-2\pi\lambda/\rho}\). The actual moving real null has \(\kappa_-/\kappa_+=4845/1664-(R/O)\rho/(2\pi\lambda)+O(\rho^2)\) by exact linearity and the nonzero odd leading term. Fixing the limiting covector and following the moving exact null are distinct operations.

## Standalone exact residue and coefficient replay

Standalone [exact replay](hepp_HT_torus_equal_norm_shell_covector_two_jet_criterion_replay.py).

**Primitive integer covector version of the nonorthogonal fixture.** Transporting the normalized tuned (d=(a+b)+(4845/1664)(a-b)) to lattice coordinates gives ((70/3,-60445/19968)), since the transport is (lambda^2Q_mathrm{Gram}) applied to the stated source combination. Multiplying by the positive scalar (19968/35) gives the primitive integer covector ((13312,-1727)), preserving the exact S₂ cancellation and the sign of the nonzero S₃.


## Completion across all resonant labels at equal source norm

The same even-covector E₂ and E₃ polynomials extend to the two formerly excluded S1-zero resonance types, by a direct **repeated-edge** residue calculation, not by substituting a colliding node into the distinct phase formula.

* With one zero projection normalize \((n,j)=(1,0)\), so \(p=1\), \(A=(S-1/S)/2,B=(S+1/S)/2\), and \(d^+=a+b=(1,S)\). The exact r⁴/r⁶ residue replay below yields E₂ and E₃ exactly as the displayed rational polynomials specialized to p=1.
* With opposite projections normalize \((n,j)=(1,-1)\), so \(p=0,A=B=S/2\) and \(d^+=(0,S)\). The same replay gives \((E_2,E_3)=(14S^2/9,419S^2/108)\), again exactly the p=0 values.

The actual label magnitude N rescales sources by \(1/N\), d by N and \(K\) by N after the integer endpoint replacement; the above coefficients do not depend on K and are homogeneous as required to restore the formulas at original scale. In the odd sector, opposite labels lie on a reflection eigenline and vanish singly. The one-zero-label pairs are in the two entire primitive perpendicular families, which reflect into each other within the shell and cancel exactly for odd covector (primitivity ensures the primitive directions are mapped to each other). Thus they introduce no odd-sector defect in the summed \(15/8\) identity.

If the shortest shell contains the equal nonzero label mode, it lies on the unique primitive line perpendicular to a−b, and no other constituent can contribute at S1. In that frame \(n=j=N\), \(S=0\), and \(d_x=2\kappa_+N\); the general equal-label first formula gives \(S_1=-8\kappa_+N^2/9\), nonzero for any even component. If no such mode is present, S1 vanishes everywhere, \(S\ne0\) in every frame, and the strictly positive summed E₃−15E₂/8 identity holds on the complete shortest shell, including the resonances just proved.

**Complete actual-action implication at equal source norm:** for any covector with \(\kappa_+\ne0\), the geometric shortest action survives: first power \(3/2\) if the equal-label pair is shortest; otherwise \(5/2\) if the signed S₂ sum is nonzero and \(7/2\) if it is tuned to zero. For \(\kappa_+=0\), use the separate complete reflection-odd first-unmatched classification, including its exact full-vanishing rotational cases. This supplement strengthens the previous all-distinct restriction; nothing here asserts a rank criterion for unequal source norms.

Independent complete weighted residue replay through r⁶, with exact beta-density moments on a repeated phase edge:

Standalone [exact replay](hepp_HT_torus_equal_norm_shell_covector_two_jet_criterion_replay_2.py).
