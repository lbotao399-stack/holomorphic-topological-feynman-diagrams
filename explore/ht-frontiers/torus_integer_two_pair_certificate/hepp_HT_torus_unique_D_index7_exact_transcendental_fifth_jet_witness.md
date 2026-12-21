# Exact index-seven unique shortest witness whose first nonzero jet is S5

Use the normalized paired scalar torus contrast at fixed geometry. Choose independent primitive integer source columns $a_{\rm int}=(2,1)$ and $b_{\rm int}=(1,4)$, determinant 7 in the reciprocal basis. The unique shortest oriented pair k has longitudinal labels (2,1), so this is fully distinct (D). There exists a real fixed Gram and a nonzero real covector for which $S_1=S_2=S_3=S_4=0$, but $S_5\ne0$. This gives relative radius power $11/2$ at the geometric action, and proves that the new all-real/nonalgebraic cap of 5 is sharp. No uniqueness of this geometry is claimed.

For transverse normalized entries A,B with B>0, let r=A/B, v=B². Let F be det(S2,S3)/B and let C0d,C2d be det(S2,C0)/B, det(S2,C2)/B, respectively. These are the exact signed rows including both light circle modes, with S4=C0+(2π)²C2. For each $r\in[-303/1000,-302/1000]$, F has precisely one positive v root in (8,9). This follows from opposite signs of the leading and constant coefficients of the v quadratic and opposite signs at v=8,9; the positive root v(r) is simple and continuous.

On this whole branch C2d is nowhere zero: replace C2d by its exact linear v-remainder modulo F, and take its resultant with F. A rational Sturm count excludes all projected roots in the interval (and verifies that the denominator never vanishes). The exact endpoint signs, proved in isolated rational intervals for v, give C2d>0 at the left, and

$$
-\frac{C0d}{C2d}>40\quad\hbox{at }r=-303/1000,\qquad
-\frac{C0d}{C2d}<39\quad\hbox{at }r=-302/1000.
$$

Since $39<4π^2<40$, a real $r_*$ strictly between the endpoints has $-C0d/C2d=4π^2$. At that point S2 is a nonzero row (because C2d≠0). Choose any nonzero d in its null line. The exact determinants make S3 and S4 vanish on that same line; S1 vanishes in every D shell. At least one of r,v must be nonalgebraic, because otherwise the exact rational-polynomial quotient $-C0d/C2d$ would be algebraic in contradiction to $4π^2$. Apply the [all-real distinct-label theorem](hepp_HT_torus_unique_D_all_real_jet5_projection_and_jet24_closure.md): on a nonalgebraic shape a nonzero relative jet occurs by 5. Thus S5 is nonzero.

To realize this local shape with the stated primitive integer sources, let $k=(1,0)$, let $\ell=(x,y)$ be the second reciprocal basis vector, and put

$$
 x=\frac{B-4A}{2B-A},\qquad y=\frac{7}{2B-A}.
$$

Then $a_{\rm frame}=(2,A)$ and $b_{\rm frame}=(1,B)$ have exact projection labels 1 and 4 on $\ell$. Here $B<3$ and $2-r<2.303$, so $2B-A=B(2-r)<6.909<7$ and $y>1$. Every reciprocal vector with a nonzero $\ell$ coefficient has length strictly greater than 1; the sole shortest unoriented pair is ±k. The reciprocal Gram is the Gram of (k,$\ell$), and its inverse is the direct lattice Gram. This proof establishes geometry and primitive label integrality, rather than treating local reciprocal-frame symbols as independent shape data.

## Replay

The exact SymPy replay computes the lower rows and both fourth marker rows, and certifies the interval with rational Sturm isolation. Its cold run was 18.30 s wall (7.90 s CPU), EXIT0. The sign of S5 depends on the chosen sign of d and is not needed for sharpness.


[Standalone exact Python/SymPy replay](verify_unique_D_index_seven_sharp_fifth_jet.py).
