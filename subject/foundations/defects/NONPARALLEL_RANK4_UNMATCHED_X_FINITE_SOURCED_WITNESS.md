# Sourced unmatched x ear: exact finite signs in a new mixed graph

Use the same original nonparallel rank-four graph, edge order and holomorphic divergences. Set **only e and d1 Neumann**; every other edge is Dirichlet. The first x segment a1 is D, its second d1 is N, and x is genuinely sourced. The y,z ears remain unsourced. This is not the unmatched-z geometry and is not one of the three-unsourced-ear assignments. At root height A>0 write
\[
F(u)=\cos(pu),\quad G(w)=\sin(qw),\quad H(x)=\sin(kx),\qquad
P=Ap,\ Q=Aq,\ R=Ak.
\]
The exact rooted switching parities are u even (b,e,d1,d2 labels \(-,+,+,-\)), w odd (c,e,d3 labels \(-,+,-\) and no outgoing edge), x odd (a1,d1 mismatch); the three displayed profiles obey them. At the named wave values
\[
P=\pi/3,\qquad Q=\pi/2,\qquad R=n\pi\quad(n\ge1),
\]
all three frequencies are nonzero and pairwise unequal. Then the **full** normalized inward lower period satisfies
\[
\boxed{\quad
K=\frac{\pi^2}{3}F(A)G(A)\,I(R),\qquad
I(n\pi)=\frac32(n\pi)^2\int_{n\pi}^\infty\frac{\sin t}{t^5}\,dt.
\quad}
\]
It is strictly negative at odd n and positive at even n. In particular \(K(\pi)\le-\pi^2 e^{-\pi}/384<0\). The sign is the opposite of the earlier sourced-z node geometry, because a different anchored five-edge block carries the single odd-source split moment. These are finite exact signs, not inferred from a high-frequency expansion.

## Group analysis in the actual signed cutoff limit

The bounded odd/constant/even profiles satisfy the switching compensation in the signed image fold, so the original one-real-anchor affine ratio theorem gives the actual joint lower removal for every fixed R. The finite list of low prefixes is the same (singletons, four balanced five-edge groups and total collapse). Perform local contractions first on compact positive spectator charts and then use the theorem's absolute exhaustion; no extra cutoff relation or sum of conjectural corner models enters.

* **a1,d1 singleton:** a1 contracts x to A in the normal direct gauge, carrying H(A). At the nodes this is exactly zero even though the surviving N segment d1 is not interchangeable with b. On d1 the surviving a1 equals the D label of b, and the parallel swap is exact; it fixes the substituted product F(u)H(u), the other profiles and the signed image sum. This product is odd, in agreement with its merged-vertex character, so the original gauge-switch compensation remains valid.
* **Other ear singletons and e:** y/z segments have their original equal parallel D labels. On e the b/c swap is still between two forward D edges; u=w on the direct normal, so only the junction profiles merge and the sourced x interior stays fixed. Use the image-summed, orientation-reversing swap in each case.
* **b singleton:** after contracting b, the u junction merges into the root. The x and y loops are separate rooted return bubbles, with no hol feedback from their split into the remaining w quotient. For x the hol return occupies its split differential, so the extra real split term wedges out. The direct return is zero and the reflected one is weighted by \(e^{-2R\sqrt{s(1-s)}}\sin((1-2s)R)\). Its integral in s is exactly zero by midpoint antisymmetry. Thus b vanishes for all R, even though c/e now have different labels.
* **c singleton:** w contracts to the root. The x/y weighted star scalar of NONPARALLEL_RANK4_FIVE_PROFILE_STRUCTURAL_FORMULA.md applies with the actual second-edge image coefficients \(+,-\) on x,y, respectively (the star determinant and proof that e must reflect are independent of these weights). In each of its four split/spatial-slot alternatives the central Gaussian and conductance factors are invariant under \(u\mapsto-u,\ b\leftrightarrow e\) after the forced reflection. Each x/y ear residual, Gaussian mean profile and real split moment is unchanged if u and its remaining image sign are both reversed; the folded character is the second-edge BC coefficient. Thus the product of these two characters is \(-1\). The weighted star density is odd in u, including its real x split term, and the even F pairs to zero. The independent z return and G(A) do not affect this cancellation.
* **Total collapse, S1, S2:** x belongs to the anchored compatible low block, so all these groups carry H(A), and vanish at the nodes. Their generic coefficients are recorded below.
* **S3:** x and z are outer return bubbles. The low effective source of the surviving relevant junction is \(-3/2+s_z\), independent of the x split. Thus the odd x return integrates to zero, exactly as for b. This vanishes for all R, not just the nodes.
* **S4:** the low distinguished central edge is c (exact original edge-block reorder, including its extra odd permutation). The effective u divergence is \(s_x+s_y\); the low orbit is entirely direct. The original S4 low signed factor is \(+\pi(s_x+s_y)/3\). In the outer two-return product the y pair keeps D while reflected d1 is now N (a1 remains in the direct tree), so the original normalized outer \(-\pi\) changes to \(+\pi\). The x real weighted return gives the same exact sine-split function above, with its real ds insertion wedged out by the outer hol return slot. The y split averages to 1/2; since the x split weight is odd, only \(s_x-1/2\) survives in the paired integral. Thus S4 is exactly \(+(\pi^2/3)F(A)G(A)I(R)\), with
\[
I(R)=\int_0^1(s-\tfrac12)e^{-2R\sqrt{s(1-s)}}\sin((1-2s)R)\,ds .
\]

The return-time envelopes and the weighted-star reduction are absolutely convergent by the prior quotient estimates, or by applying the affine-ratio absolute majorant channelwise. Using a symmetric compact time split in the stated midpoint arguments is legitimate; the subsequent removal is in the exhausted quotient. At the specified nodes only S4 remains. The exact \(\operatorname{Si}\) expression and paired-half-wave tail for \(I(n\pi)\) are in NONPARALLEL_RANK4_UNMATCHED_Z_FINITE_WAVE_ALTERNATION.md; the same scalar is used here but with independent group orientation. For R=pi use \(x=1-2s\) and \(x\in[1/4,1/2]\) to get \(-I(\pi)\ge e^{-\pi}/64\). Multiplication by the actual positive prefactor \(\pi^2 F(A)G(A)/3=\pi^2/6\) proves the explicit negative bound.

## Generic sourced-x separation and exact one-normal structural kernel

The same calculation at arbitrary finite R gives
\[
K=\sin R\left[\mathcal A_1[F,G]-\frac{4\pi^2}{9}F(A)G(A)
+\frac{\pi^2}{6}F(A)\int H_{-,A}(w)G(w)\,dw\right]
+\frac{\pi^2}{3}F(A)G(A)I(R).
\]
Here total collapse plus S2 give the displayed \(-4\pi^2/9\) part; S1 retains the verified e-only outer \(H_-\) quotient and now multiplies the anchored x profile value. Its local five-edge block is entirely direct. The b singleton remains zero even though its e-only unsourced counterpart was not zero. The R-independent coefficient \(\mathcal A_1\) is the following absolutely integrated **single** transverse normal, not the old derivative difference of an unsourced segment pair.

Use the transverse u gate of NONPARALLEL_RANK4_ALL_UNSOURCED_EAR_LABEL_CLASSIFICATION.md with residual order \((b,L,Y,c,e,Z)\), survivor L=d1, and normal a1 direct. The original a1 inward real sign is minus (normal at zero-based index one with \(-dx\), two earlier retained real coordinates in its spatial restore); the y,z convolution and split reorders cancel one another just as in that proof. The gate forces reflected L; its weight here is +, so the overall gated prefactor is \(-2A/\pi\), unlike a guessed central D reflection sign. Other surviving image labels are D for y,z and N for e. At fixed times let \(l=s_y,\ \mu=-3/2+s_z\) be the effective u,w sources after x contracts into the root. Their means are \(1/2,-1\) and independent variances \(1/12,1/12\). For \(P_c=g_b+g_L+g_Y,\ Q_c=g_c+g_Z,\ j=g_e,\ \Delta=P_cQ_c+j(P_c+Q_c)\) the single-normal hol coefficients are therefore
\[
a_1=\overline{U^2}=
\frac{(Q_c-j)^2/4+[(Q_c+j)^2+j^2]/12}{\Delta^2},\quad
b_1=\overline{UW}=
\frac{-(Q_c-j)(P_c+j/2)/2+j(P_c+Q_c+2j)/12}{\Delta^2}.
\]
Here \(U=((Q_c+j)l+j\mu)/\Delta,\ W=(jl+(P_c+j)\mu)/\Delta\). Use the transverse gate scalar \(z_Yz_Z[b_1 z_e+\sigma_e(a_1-b_1)z_c]/\Delta\), integrate with the conductance shapes of the classification and the Gaussian residuals \((A-u,A+u,A-\sigma_yu,A-w,u-\sigma_e w,A-\sigma_z w)\), and sum with weights \(\sigma_y\sigma_z\) (e weight +). This gives an exact finite parameter kernel for \(\mathcal A_1\). The Beta/standard Gaussian/scale-Bessel transform of the transverse template applies unchanged at complex plane wave arguments for the two retained junctions; it provides at most four-dimensional compact projective integrals, with algebraically substituted coefficients \(a_1,b_1\). The absence of a direct L channel prevents the zero Gaussian-rate defect. No central frequency sign change conjecture is needed for the finite node result.

The checkers cold-replay the grounded hol covariance formulas and reduce the actual odd return by raw heat-time integration independently of its oriented sign algebra. These are normalized boundary amplitudes and not renormalized counterterm claims.


[Exact orientation, split moments and original heat-time replay](check_unmatched_x_finite_sourced_witness.py).
