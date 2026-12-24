# Exact variation of the full five-wave amplitude away from the x node

Use the sourced-x mixed assignment with **only e and d1 Neumann**, both other ear profiles also independently active. The graph, physical wave parities and original orientation are as in NONPARALLEL_RANK4_ALL_FIVE_WAVE_SIGN_WITNESS.md. Write \(R_x=Ak_x,R_y=Ak_y,R_z=Ak_z\), \(F(u)=\cos(pu),G(w)=\sin(qw)\), \(H_x=\sin(k_x x),H_y=\cos(k_y y),H_z=\cos(k_z z)\). Then over the full real x-frequency axis
\[
\boxed{K(R_x)=C_5\sin R_x+D_5 I(R_x)}
\]
with all coefficients below independent of \(R_x\):
\[
\begin{split}
D_5&=\frac{\pi^2}{3}F(A)G(A)\cos R_z\,U(R_y),\\
C_5&=\mathcal A_1[F,G;H_y,H_z]
-\pi^2F(A)G(A)\left[\frac{\cos R_y\cos R_z}{9}+\frac{U(R_y)U(R_z)}3\right]
+\frac{\pi^2}{6}F(A)\cos R_y\,\mathcal T_A(G;k_z).
\end{split}
\]
Here \(I\) is the exact sine-integral scalar of the unmatched-z theorem and \(\mathcal T_A\) is exactly the weighted c/e/z outer quotient scalar of NONPARALLEL_RANK4_SINGLE_NEUMANN_BROKEN_SWAP_THREE_WAVE.md. The remaining coefficient \(\mathcal A_1\) has the explicitly factorized single-normal weighted determinant below. No x-phase numerical interpolation or statement about a local physical subtraction is used.

## Actual corner assignment away from the node

The original joint affine exhaustion applies for every fixed five-wave profile; all lower block orientations and inward normals are those already checked. In the node proof most zeros did **not** rely on the node, only on either the profile parity or the parallel spectator swap. In detail b’s independent odd x return still integrates to zero, e still has its preserved b/c D swap, y/z segment swaps still preserve their even collapsed profiles, d1 still has its a1/b D swap after substituting F(u)H_x(u), and c's weighted star still has odd u parity after the two opposite remaining ear factors. S3 still has the independent odd x return; its linear hol source couples only to the z split. Thus only the following actual groups appear:

| Group | Full contribution |
|---|---|
| total comparable collapse | \(-\pi^2 F(A)G(A)\sin R_x\cos R_y\cos R_z/9\) |
| S1 | \(+\pi^2 F(A)\sin R_x\cos R_y\,\mathcal T_A(G;k_z)/6\) |
| S2 | \(-\pi^2 F(A)G(A)\sin R_x\,U(R_y)U(R_z)/3\) |
| S4 | \(+\pi^2 F(A)G(A)\cos R_z\,U(R_y)I(R_x)/3\) |
| singleton a1 | \(\sin R_x\,\mathcal A_1[F,G;H_y,H_z]\) |

At S1, x and y are anchored in the direct low block; the outer weighted c/e/z quotient is precisely the e-only weighted quotient, multiplied by the same low period \(-\pi/3\). Its outer sign \(-\pi/2\) is already included in the displayed product. At S2, x anchored and the two even weighted returns preserve the exact split midpoint of the linear hol source: the signed low/outer product remains \(-\pi^2/3\). At S4 the previous two-source return proof still applies for arbitrary x sine frequency, giving I rather than a midpoint. On a1 the x source is evaluated at the direct normal coordinate x=A, but generically the remaining N survivor cannot be exchanged with b. Keeping it explicitly is essential: the sine term is not given just by the already known cluster/outer scalars. All groups use the absolutely exhausted original quotient, not a postulated sum of local models.

## Exact factorization of the doubly sourced a1 quotient

After the direct a1 normal write L for surviving d1; Y,Z for total y,z times and \(s,t\) for their respective first-edge split fractions. The residual time order after splitting is \((s,t,b,L,Y,c,e,Z)\), spatial order u,w. The adapted direct tree before taking the normal fixes b,c and the two other first paths; \(\sigma_L,\sigma_y,\sigma_e,\sigma_z\) can range over signs, with e,L N and y,z second edges D. Residuals in effective edge order are
\[
z_b=A-u,\quad z_L=A-\sigma_Lu,\quad d_y=A-\sigma_yu,\quad z_c=A-w,\quad
z_e=u-\sigma_e w,\quad d_z=A-\sigma_z w .
\]
Let \(P_c=1/b+1/L+1/Y,\ Q_c=1/c+1/Z,\ j=1/e,\ \Delta=P_cQ_c+j(P_c+Q_c)\).
The source potentials \((U_*,W_*)\) solve the two-node resistor system with effective sources \(s,-3/2+t\), respectively; explicitly
\[
U_*=\{(Q_c+j)s+j(-3/2+t)\}/\Delta,\qquad
W_*=\{j s+(P_c+j)(-3/2+t)\}/\Delta .
\]
To avoid ambiguity U_* is a hol potential, not the return transform \(U(R_y)\). In the cycle order y,z,L,b+e-c (a cyclic even reordering from L,y,z,b+e-c), the four hol rows are
\[
Yds+U_*(dY/Y-db/b),\quad Zdt+W_*(dZ/Z-dc/c),\quad
U_*(dL/L-db/b),\quad U_*db/b-W_*dc/c-(U_*-W_*)de/e .
\]
Their wedge is divided by \(M=bLYceZ\Delta\) by the graph-tree identity. Neither of the first two rows may be dropped outside its split term because a real split may be occupied as well.

The two inserted ear real rows are \(C_yP_Y(d_y)+D_Y(d_y)N_y\,ds\) and \(C_zP_Z(d_z)+D_Z(d_z)N_z\,dt\), before their common Gaussian convolution negatives are absorbed in the orientation factor. Here \(C_y\) is the Gaussian expectation of \(H_y\) at mean \((1-s)A+s\sigma_yu\) and variance \(Y s(1-s)/2\); \(N_y=\mathbb E[(y-\mathrm{mean})H_y(y)]/[2s(1-s)]\); z is defined likewise with \(w,t,Z\). The single-edge forms \(P_T\) are the same closed surrogate, whose time slots are \(-F_T(z)dT/2\). In particular the normalized cosine moments are
\[
C_y=e^{-k_y^2 Y s(1-s)/4}\cos(k_y[(1-s)A+s\sigma_y u]),\quad
N_y=-\frac{k_yY}{4}e^{-k_y^2 Y s(1-s)/4}\sin(k_y[(1-s)A+s\sigma_y u]).
\]

Extract all real spatial differentials and factor out one \(D_T\) from each real row. In column order \((du,dw,ds,dt,db,dL,dY,dc,de,dZ)\), the combined four-hol/six-real determinant, before division by M, is exactly
\[
\boxed{\frac{A(1-\sigma_L)}{16 b L Y c e Z}
\left(YC_y d_y+2N_y U_*\right)\left(ZC_z d_z+2N_z W_*\right)
U_*[\,\sigma_e U_*z_c+W_*(u-\sigma_e A)\,].}
\]
Thus **even with both simultaneously sourced real split insertions, only reflected L survives**. In particular applying the old unweighted midpoint prematurely would lose the mixed \(N_yN_z\) slot. One can check the factorization by expanding in the four \(C_y/N_y,C_z/N_z\) choices and using the central two-row minor identity \(z_L-\sigma_L z_b=A(1-\sigma_L)\); the exact replay evaluates all sixteen image alternatives symbolically in the residual coordinate and moment variables at distinct rational times. In the constant-profile specialization \(N_y=N_z=0\), both split slots are hol and the formula reduces to the already checked unmatched-x single a1 determinant.

The coefficient \(\mathcal A_1\) is the integral of this determinant times \(\prod D_T(z_T)F(u)G(w)/M\) in the stated chart, with image weight \(\sigma_y\sigma_z\) and retained original a1 normalization \(-16/\pi\). For the sign: original a1 has index one, real normal \(-dx\) and inward normal sign minus, with x restored after u,w; the y/z convolution coordinate crossings \(2+5\) and the two hol and real time-split reordering parity \(2+5\) cancel. The real conversion factor before the Gaussian contractions remains the previously audited \(2^4\), not a new slot-dependent normalization. The determinant has the heat row factors removed only for the symbolic check. The full density is integrable: on compact positive times it is exactly the physical contracted form, and from the affine joint exhaustion its oriented limit has finite total variation. Factorization is used inside that quotient, and no independent integrability of every separated expanded monomial is assumed.

## Closed node derivative and root consequences

Differentiate only the separated x-source frequency in the exact full formula, keeping y,z and the junctions fixed. The explicit derivative at the chosen node or any positive integer node is
\[
\boxed{K'(n\pi)=(-1)^n C_5+
D_5\left[\frac{2 I(n\pi)}{n\pi}-\frac{(-1)^n}{2(n\pi)^2}\right],}
\]
where the prime is with respect to \(R_x\) (the derivative in \(k_x\) is A times this). This follows directly from
\(I'(R)=2I(R)/R-\cos R/(2R^2)+\sin R/(2R^3)\). Thus the off-node variation is a genuine exact finite-frequency formula in the demanded independently sourced geometry; no numerical sign of \(C_5\) or of the derivative at the named phases is asserted. If \(D_5\ne0\), the earlier scalar proof for \(I/\sin\) applies verbatim with level \(-C_5/D_5\): exactly one simple x-wave root per \((n\pi,(n+1)\pi)\) for \(n\ge1\), and the existing strictly concave first-lobe level classification. If \(D_5=0\), this formula instead reduces to a pure sine. All these claims concern the full normalized boundary period, not a physical renormalized contact.


[Exact replay of all 16 weighted image determinants and the node derivative](check_all_five_wave_generic_variation.py).
