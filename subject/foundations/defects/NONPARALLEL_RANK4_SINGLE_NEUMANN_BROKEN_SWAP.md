# Breaking the central parallel swap: exact single-Neumann-edge two-wave period

Use the same nonparallel rank-four graph, original order, root height A>0, holomorphic divergences and normalization as NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md. Change only edge e from D to N. Put bounded continuous odd profiles F and G at u and w, and leave all three ears unsourced. These are the compatible profile parities: the changed edge is incident only to u,w, and both previously had even profiles. For \(d_\pm=A\mp w\) and \(D_\pm=d_\pm^2+h\), define the signed odd, absolutely integrable density
\[
H_A(w)=A\int_0^\infty
\frac{h}{(D_+D_-)^{3/2}}\left(\frac{d_+}{\sqrt{D_+}}-\frac{d_-}{\sqrt{D_-}}\right)\,dh .
\]
The full jointly removed normalized boundary period is
\[
\boxed{K=\pi^2F(A)\left[-\frac{10}{9}G(A)+\frac23\int_{\mathbb R}H_A(w)G(w)\,dw\right].}
\]
Both previously vanishing groups b and S1 now give nonzero integrated contributions for suitable profiles, not just a nonzero facet density. At A=0 joint removal gives zero by the homogeneous profile evaluation at zero. This is not an identification with a physical renormalized contact distribution.

## Outer c,e,z quotient and its exact signed value

Both groups leave a two-loop quotient with c,e now parallel forward from the anchor to w. Its order is \((c,e,a_3,d_3)\); use tree c,a3 direct. The z ear images have D weights and e has N reflection weight +1. Let \(\sigma\) be the e image, \(\tau\) the z ear image, \(Z=a_3+d_3\), \(s=a_3/Z\), \(g=1/c+1/e+1/Z\), \(\phi=(-3/2+s)/g\). The surviving original cycles are z path minus c and e minus c. Their hol rows in order are \(Z\,ds+\text{base-time terms}\) and \(\phi(de/e-dc/c)\), divided in the wedge by \(ceZg\). The z split must be taken by the hol first row because the z profile is constant. In the split-first chart \((s,c,e,Z)\) the determinant accompanying the w real contraction is
\[
\frac{A(1-\sigma)\phi}{4ce}(A-\tau w) .
\]
Heat factors \(D_c(A-w)D_e(A-\sigma w)D_Z(A-\tau w)\) and the hol denominator are not included in that coefficient. One obtains this determinant in column order \((dw,ds,dc,de,dZ)\) with the two hol rows before the real rows c,e,Z. In particular only reflected e survives. The z image sum produces precisely the difference of residuals folded into H_A. The average hol source is \(-3/2+1/2=-1\); it is not an absolute value.

The outer hol complementary incidence sign is +: in column times e,d3 both the oriented incidence-plus-time determinant and the corresponding cycle minor equal -1. Edge-major reordering gives + for four edges. The outer real normalization \(4/\pi\) multiplies the convolution \(-\sqrt\pi\) and the spatial reorder sign - (z initially crosses two preceding real edges, then w is restored first). Passing to the displayed split-first chart costs two swaps, hence no extra sign. The common prefactor is \(+4/\sqrt\pi\). Substituting \(\phi\), doing the split mean and the elementary Laplace transform of \(g^{-2}\) gives the outer quotient
\[
Q_{\rm out}[G]=-\frac{\pi}{2}\int H_A(w)G(w)\,dw .
\]
The sign is specific to our time and spatial orders; it would reverse if e were reflected with the D rather than the N coefficient, but G would then not have its current odd compatibility. The Laplace exchanges are absolute: replace the one residual difference by two absolute residual factors, and use \(|d_\pm|/\sqrt{D_\pm}\le1\). The resulting integrated h density is bounded near \(w=\pm A\) and is O(w^-2) at infinity.

## Different inner groups, no double counting

* **S1.** The low cluster (b and four x/y segment edges) is anchored and wholly direct in its compatible tree. Its canonical low order is already first among the nine original edges. Its rank-two low period is \(-\pi/3\), since the two interior hol divergences are 1 at x and y and the outer currents touch only the terminal u. The phase at u is \(F(A)\). Thus S1 is \(-(\pi/3)F(A)Q_{\rm out}[G]\). The relative orientations of outer hol and real spatial orders agree with the specified quotient: any reordering to move remaining w,z after the low block occurs in both directions, and the low time degree is four.
* **b singleton.** In the original first row contract the heat normal \(-du\) at u=A. The two x/y ears become outer D return bubbles. To audit without any product convention, the low normal has real sign -, the three remaining Gaussian convolutions and spatial extraction give \(-(\sqrt\pi)^3\) (ear crossings \(0,1,4\), followed by w moved across three positions). The resulting real coefficient is \(+16/\sqrt\pi\) before moving split slots first; this last change crosses \(0+1+4=5\) positions and changes the sign. In the original hol cycle basis the two return hol splits lead, with unit divergences; the last two rows are exactly the z and e residual rows above. Their hol complementary incidence sign is the original +. In the real product the two time-only return slots have D folded coefficients \(F_X(2A)/2,F_Y(2A)/2\), with no further cross sign (their real degrees total two). Their total time/split integral is \(\pi/4\). The resulting outer coefficient \(-4\sqrt\pi\) is \(-\pi\) times the standalone \(+4/\sqrt\pi\). Hence the b group is \(-\pi F(A)Q_{\rm out}[G]\), exactly three times S1. This calculation uses the b normal group, not an inferred balance against the known total.
* **All others.** The ear singletons retain their equal parallel labels, so vanish by the contracted physical image swap. The e singleton retains its parallel b,c D labels; it also vanishes per image by the exact unsourced split mean after the e direct contraction. The c singleton star retains identical D x/y ears and thus an even u density despite the changed sign of reflected e, so pairs to zero with odd F. For S2,S3,S4 and total collapse, e is in the entirely direct anchored cluster. All remaining return labels are D, and these groups give the same atomic weights \(-\pi^2/3\) three times and \(-\pi^2/9\), times F(A)G(A).

These are all groups after the affine-ratio joint cutoff exhaustion. In particular b and S1 represent distinct scaling prefixes, not two uses of a single limiting domain. Sums give the displayed formula.

## Analytic bounds and explicit sine benchmark

Under the half-square Laplace coordinate change of the all-D c star (but with first rather than second power of the difference), the measure \(A h(D_+D_-)^{-3/2}\,dw\,dh\) maps to \(d\xi\,d\eta\) on \((-1,1)^2\cap\{\xi+\eta>0\}\), and the residual difference becomes \(\xi-\eta\). Its sign is fixed by w alone for each h and is negative for w>0. Thus
\(\int |H_A|=\int_{\rm half\ square}|\xi-\eta|=4/3\).
For F(u)=sin(pu), G(w)=sin(qw), choose \(pA=qA=\pi/2\). Then \(|\int H_A G|\le4/3\), so \(K\le-2\pi^2/9<0\). If one uses complex projected plane waves, both odd wave factors bring i and the overall answer flips sign.

The actual removed b and S1 wave profiles are nontrivial. For example a continuous odd \(G\) that is positive on w>0 gives strictly negative \(\langle H_A,G\rangle\); also for sine waves with sufficiently small positive qA this pairing is strictly negative by the following tail calculation. For \(|w|>2A\), rescale \(h=w^2y\). The integrand is even in \(A/|w|\) after factoring \(A\operatorname{sgn}(w)/w^2\), its derivatives are uniformly integrable by powers of \(1+y\), and at zero ratio its integral is \(-2\int y(1+y)^{-7/2}dy=-8/15\). Therefore
\[
H_A(w)=-\frac{8A\operatorname{sgn}(w)}{15w^2}+O(A^3/w^4).
\]
After subtracting this odd tail for \(|w|\ge A\), the remainder has finite first absolute moment. Hence for \(Q=Aq\) the sine transform is \(-16 Q\log(1/|Q|)/15+O(Q)\). This follows by integrating the leading \(\sin(qw)\) from A to \(1/|q|\), with a Taylor error of order \(|Q|\), and bounding the remaining tail absolutely. The new groups give the full leading low-Q coefficient \(-32\pi^2F(A)/45\) multiplying \(Q\log(1/|Q|)\), while the atom is only O(Q). This nonanalytic odd frequency law is absent in the already solved two-block assignment with its central swaps.
