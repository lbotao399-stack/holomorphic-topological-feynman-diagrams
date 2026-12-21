# Cold minimality stress and exact order of the original angular difference

Scope: the one-parameter physical shape \(a=(1+t)/2,\ b=(1-t)/2,\rho=\sigma=1\), with \(h=s^2\), not the fully integrated P+Q. All orders below are over \(\mathbb C(h)\) or a finite algebraic coefficient extension. The portable independent rational check is k5_mixed_cycle_pf_odd_stress.cjs. It reconstructs the rational connection's cyclic rows, checks leading balances and determinant, and explicitly applies the monic order-three operator to the elementary shift.

## Cold checks of the residue extension

Use \(D=h^2-h-4\). The coefficients \(K,L,r_0,q_0\) are
\[
 K=\frac{h^2-2h+5}{2(h-1)^2},\quad
 L=-\frac{h^2-2h+5}{2h(h-5)D},\quad
 r_0=\frac1{2(h-1)},\quad
 q_0=\frac{9-h}{2(h-5)D}.
\]
At h=0, \(\operatorname{res}L=-1/8\) and \(q_0\) is regular. At h=5, their residues are respectively \(-1/8,+1/8\). At a root \(\alpha\) of D, \(\operatorname{res}L=-(9-\alpha)/[2\alpha(\alpha-5)(2\alpha-1)]\) and \(\operatorname{res}q_0=-\alpha\operatorname{res}L\); the latter relation also follows identically from \(q_0+hL=-1/[2(h-5)]\). Thus the homogeneous residue in the horizontal-lift equations \(U'+KV+r_0=0,\ V'+LU+q_0=0\) is nilpotent at all these points; the inhomogeneous residue is at most simple and cannot balance the derivative of a genuine pole in a rational lift.

At h=1, write x=h−1: exactly \(K=2/x^2+1/2\), \(r_0=1/(2x)\); \(L(1)=-1/8,\ q_0(1)=1/4\). If either U or V has a pole then both do. The pole orders m,n must obey m=n+1, and the leading coefficients u,v obey \(mu=2v,\ nv=-u/8\); this is impossible for nonnegative integer n. Regularity forces \(V(1)=0,V'(1)=-1/4\). At infinity \(K=1/2+O(h^{-2}), L=-1/(2h^2)+O(h^{-3})\), while \(r_0=O(h^{-1})\) and \(q_0=O(h^{-2})\). For polynomial U,V with n=deg V≥1, the degrees must obey m=n+1 and leading \(mu=-v/2,\ nv=u/2\), again impossible. This confirms nonsplitting including both potential non-Fuchsian presentation points. Trace of a hypothetical lift over a finite algebraic extension again rules out such a lift over that extension.

For the elliptic irreducibility check, on real d between −4 and 0 the lifted intervals [d,0] and [0,d+4] meet once transversely: the local coordinate \(\sqrt u\) sends the two adjacent intervals to imaginary and real axes. Near d=0 divide v by the nonzero local square root \(\sqrt{u-d-4}\) to get \(w^2=u(u-d)\); completing the square shows that its local nodal smoothing parameter is proportional to \(d^2\). Near d=−4 use \(\sqrt{u-d}\) instead, and obtain smoothing parameter \((d+4)^2\). Thus the two loops give nontrivial squares of nodal transvections with different fixed lines; finite-cover powers still have different fixed lines. The physical cycle has nonzero elliptic projection. Its continuation spans absolute elliptic homology, and hence no nonzero residue-free algebraic class can have identically zero period on that orbit.

The independently rebuilt cyclic determinant is exactly \(N/[32h^2(h-5)D]\), with \(N=3h^4-28h^3+72h^2-112h-15\). A putative homogeneous relation of order ≤2 for Y either gives order ≤1 for the genuine elliptic derivative or produces a residue-one class with zero period, whose derivative is forced horizontal. Both options are excluded. This confirms minimal order three for the even scalar.

## Adding the odd fiber raises the order exactly to four

The symmetric angular odd sum is elementary:
\[
 O_{\rm sum}=\pi\left[h-d-2-\sqrt{(h-d)(h-d-4)}\right]
             =2\pi\frac{\sqrt h-1}{\sqrt h+1}
\]
on the branch near h=5. This follows from \(h-d=4h/(h-1)\) and \(h-d-4=4/(h-1)\). Under the same physical even normalization its shift becomes
\[
 A=\frac{h-1}{4\sqrt h}O_{\rm sum}
   =\frac\pi2\left(\sqrt h+\frac1{\sqrt h}-2\right).
\]
Let \(L_3\) be the monic even operator from the Picard–Fuchs note, and \(F=Y-A\) the normalized actual positive angular kernel. Since \(L_3\) kills constants, direct rational calculation gives
\[
 L_3 A=\frac{\pi}{2\sqrt h}G(h),\qquad
 G(h)=
 \frac{3h^8-26h^7+380h^6-2170h^5+5790h^4-8518h^3+8436h^2-2710h-225}
      {2h^3(h-1)(h-5)D\,N}.
\]
The script calculates this independently by acting on h+1 with \(\partial_h-1/(2h)\) in place of each derivative, and equality checks the displayed rational numerator and denominator. In particular the forcing is nonzero, and the explicit scalar order-four operator is
\[
   \left[\partial_h+\frac1{2h}-\frac{G'(h)}{G(h)}\right]L_3 .
\]

To show this is minimal, let \(\mathcal M=\mathrm{span}(Y,Y',Y'')\) over an algebraic coefficient field. Its elliptic submodule \(\mathcal N=\mathrm{span}(Y',Y'')\) is irreducible of rank two and contains no nonzero algebraic function (after adjoining that function, its presence would put the trivial submodule spanned by 1 inside \(\mathcal N\)). Nor can a combination involving Y be algebraic: solving such a relation for Y would give a residue-one class β with algebraic period f. Its derivative lies in the elliptic submodule and has algebraic period f'; hence f'=0 by the preceding fact. Elliptic continuation then forces \(\nabla\beta=0\), contradicting nonsplitting. Thus \(\mathcal M\) and the trivial module spanned by 1 intersect only at zero.

Since \(L_3 F=-L_3 A\) is nonzero algebraic, the derivative span of F contains 1 after at most a finite algebraic extension. As \(Y=F+A\), it then contains the whole \(\mathcal M\) and hence has rank four, not three. Conversely all derivatives of F are in \(\mathcal M\oplus\langle1\rangle\). Any smaller equation over any finite algebraic field would still hold after adjoining the elementary shift, so this proves exact order four throughout this coefficient convention. Algebraic rescaling to undo the common normalization does not change minimal order. This is a statement only about the local-in-shape odd-subtracted angular function, not its integration over any further shape variables.
