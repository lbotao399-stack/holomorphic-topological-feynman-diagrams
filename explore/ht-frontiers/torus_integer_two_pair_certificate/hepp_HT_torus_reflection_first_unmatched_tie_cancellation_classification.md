# Exact leading and next-coefficient cancellations at first unmatched reflection shells

Use the reflection-odd, equal-source-norm generalized paired torus family of hepp_HT_torus_reflection_invisibility_classification_and_generic_action.md. The two sources are primitive and independent, the external covector is nonzero with opposite pairings, and the reflection is not a lattice symmetry. Let M be the matchable reciprocal sublattice. Every M mode has already canceled exactly. Take \(\lambda\) to be the least length of an unmatched mode. For a normalized reciprocal frame \(S_2=-(104/27)d_x(n+j)\); in orthonormal reflection-axis coordinates k=(x,y), its nonzero coefficient is a common nonzero multiple of xy over the shell, because \(a'+b'\) lies along one eigenaxis and \(d'\) along the other, and scaling normalizations cancel in their product. The entire leading sum therefore vanishes exactly when the signed sum of xy over the unoriented unmatched pairs at length λ vanishes.

**Theorem.** That signed sum vanishes precisely in either of these cases:
* the full geometric shortest shell is square and both of its pairs are unmatched;
* the full geometric shortest shell is hexagonal and all three of its pairs are unmatched.

In those cases also the entire third Watson coefficient vanishes: for each unmatched mode individually \(S_3=(15/8)S_2\). In either geometric case the first unmatched length is the geometric shortest length. This classifies vanishing of these two jets, not all possible action gaps at these tied shapes. Two special fixtures below do vanish to all orders and exactly by rotation; no general such assertion is made.

## Geometry of the signed cancellation

Suppose a reciprocal \(w\) with \(0<|w|<\lambda\) exists. It belongs to M by minimality. For each unmatched first-shell k, both \(k\pm w\) remain unmatched; hence \(|k\cdot w|\le |w|^2/2\). Orient all first-shell pairs into the same cone around one direction perpendicular to w. Their arguments are in an arc of width \(2\arcsin(|w|/(2\lambda))<\pi/3\). Every difference of two representatives then is shorter than λ, and the representatives are congruent mod M. Three different axes in the arc would give three representatives U,W,V in angular order, and \(U+V-W\) in the same unmatched coset. But
\[
|U+V-W|^2=\lambda^2+2(U-W)\cdot(V-W)<\lambda^2 .
\]
To check the strict sign let the angles relative to W be −a and b with a,b>0, a+b<π/3. The inner product divided by \(\lambda^2\) is \((1-\cos a)(1-\cos b)-\sin a\sin b<0\), from \(\tan(a/2)\tan(b/2)<1\). Contradiction. Thus at most two first unmatched pairs coexist if a shorter matched vector exists.

For two equal-length vectors, vanishing sum of xy forces them to be either reflected or orthogonal, up to inversion. Indeed \(x_1^2+y_1^2=x_2^2+y_2^2\) and \(x_1y_1=-x_2y_2\) imply \(\{x_1^2,y_1^2\}=\{x_2^2,y_2^2\}\); same placement gives reflected partners, switched placement gives a quarter turn. Reflected partners cannot be unmatched, and orthogonal vectors cannot fit in the arc above. Thus with any shorter vector cancellation is impossible.

Without shorter vectors, the full lattice shortest shell has at most three pairs, by the centered-coset/Gauss argument in hepp_HT_torus_complete_shortest_shell_first_action_theorem.md. A single unmatched pair has nonzero xy. With two, cancellation forces orthogonality as above, hence a square lattice (the pairs form its basis). With three, the shell is hexagonal; three unoriented axes spaced 60° have sum of their rank-one projectors equal to \(3\lambda^2 I/2\), giving zero off-diagonal entry. Conversely in the square case the orthogonal pair projectors sum to \(\lambda^2 I\). Hexagonal with only two unmatched cannot cancel because its pairs are not orthogonal. No angle or denominator approximation enters.

## Exact universal identity at third order

Take the full homogeneous S3 numerator established for arbitrary distinct integer labels in hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md, before substituting the specific d used for those seams. In its \(n=j+1\) notation let P be the displayed raw polynomial in A,B,dx,dy,m, with normalized m=j; replace a monomial \(cA^iB^k d_x^r d_y^s m^e\) by \(cA^iB^kd_x^r d_y^s(n-j)^e j^{5-i-k-e}\) to form T. The relative coefficient is \(S_3=-T/[108(n-j)^4]\); the sign is the signed kernel coefficient (also verified by the direct fixtures below). On the reflection family \(d_y=-d_x(n+j)/(A+B)\); the denominator is nonzero for unmatched modes. Exact polynomial division by \(A^2-B^2+n^2-j^2\) gives
\[
(A+B)T\equiv(A+B)\,780 d_x(n+j)(n-j)^4 .
\]
This yields \(S_3=-(65/9)d_x(n+j)\), hence the ratio \(15/8\) identically. This argument includes the m2 simple term; the homogeneous denominator use is valid only for fully distinct nonzero labels, which holds for all unmatched modes.

Independent direct weighted-simplex controls: a square reciprocal fixture of the type below, but with orthonormal sources (4,1),(4,−1), gives S3 values −1040/9,+1040/9. A hexagonal reciprocal fixture of the type below, but with sources \((5\sqrt3/2,1/2),(5\sqrt3/2,-1/2)\), gives −325/2,+1300/3,−1625/6 on the three pairs. These sources do not have the matching source rotation symmetries of the all-order examples. Neither zero sum is evidence of all-order vanishing there. Direct replays are separate from the symbolic homogenized identity.

## Exact all-order square and hexagonal fixtures

Use primitive direct eigenvectors u,v and integer reciprocal coordinates \(X=k\cdot u,Y=k\cdot v\).

* **Square:** \(u=(1,0),v=(2,5)\), \(a=u+v=(3,5),b=u-v=(-1,-5),d=(0,1)\), and \(L=[[1,-2/5],[0,1/5]]\). The reciprocal lattice in eigen-coordinates is \(Y\equiv2X\pmod5\) with norm \(X^2+Y^2\). The primitive first unmatched representatives are (1,2),(2,−1) at squared norm 5, both unmatched; congruence minimization over \(X=1,2\) after centering proves completeness. The quarter-turn \((X,Y)\mapsto(-Y,X)\) preserves the congruence. Orthonormal sources \((1,1),(1,-1)\) have their unoriented lines exchanged by the same rotation, while the equal-norm numerator is proportional to xy, which changes sign. Hence the entire exact rotation average vanishes for each m,ρ and every w, giving physical and formal amplitude zero separately.

* **Hexagonal:** \(u=(1,0),v=(3,14)\), \(a=(u+v)/2=(2,7),b=(u-v)/2=(-1,-7),d=(0,1)\), and \(L=[[\sqrt3,-3\sqrt3/14],[0,1/14]]\). The reciprocal lattice is \(Y\equiv3X\pmod{14}\), norm \(X^2/3+Y^2\). Matchable iff \(7\mid X\). For centered positive X=1,…,6 the least \(X^2+3Y^2\) values are 28,112,84,28,28,84; the first unmatched axes are (1,3),(4,−2),(5,1). Nonzero matched vectors have greater length, so these are the geometric hexagonal shortest axes. The 60° rotation \((X,Y)\mapsto((X-3Y)/2,(X+Y)/2)\) preserves the congruence: integrality follows from \(X\equiv Y\pmod2\), and the transformed Y−3X equals \(-X+5Y\), divisible by 14. Orthonormal sources are \((\sqrt3/2,\pm1/2)\); their two axes and the omitted axis \(a'-b'=(0,1)\) cycle under this rotation. The common rational denominator of the rotated exact kernels is \(P_aP_bP_{a-b}\) times common radial factors. For each of the three cosets of the rotation modulo inversion, the numerator is a radial scalar times \(\sin(2(\theta-\theta_j))P_j\), where \(\theta_j\) is the omitted axis angle. This uses precisely that the unrotated xy harmonic is the sine quadrature of the omitted vertical axis. Since \(P_j=C_0-C_1\cos^2(\theta-\theta_j)\) with common radial \(C_0,C_1\), the rotation sum is a linear combination of the sums of \(\sin(2(\theta-\theta_j))\) and \(\sin(4(\theta-\theta_j))\), both zero over the three axes. Thus here too the full exact rotation average vanishes for every m and ρ; physical and formal amplitude vanish separately. For this fixture direct S3 values −65/2,260/3,−325/6 give a finite check of the exact cancellation.

## Executable polynomial identity

Standalone [exact replay](hepp_HT_torus_reflection_first_unmatched_tie_cancellation_classification_replay.py).