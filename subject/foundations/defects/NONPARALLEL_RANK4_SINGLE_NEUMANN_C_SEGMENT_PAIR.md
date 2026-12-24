# Single-Neumann c control: exact z-segment pair reduction and two-wave asymptotic benchmark

Use c=N and all other edges D in the original rank-four nonparallel graph and orientation. The compatible profiles are even F(u), odd G(w), and even at the three ears; leave all ears unsourced. The exact summed result has just one new integrable remainder \(\mathcal Z\), given by a finite original-sector determinant below:
\[
K=-G(A)\left[\frac{10\pi^2}{9}F(A)+8\int V_{-,A}(u)F(u)\,du\right]
-\frac{2\pi^2}{3}F(A)\int H_A(w)G(w)\,dw+\mathcal Z[F,G].
\]
Here \(V_{-,A}\) is the all-D c star density, and \(H_A\) is the odd density of NONPARALLEL_RANK4_SINGLE_NEUMANN_BROKEN_SWAP.md. This is an exact reduction at every bounded continuous compatible F,G, not a closed elementary formula for \(\mathcal Z\).

## Contributions other than z segment singletons

Both b and S1 are swap-unprotected. Their quotient signs are opposite those for e=N: c is chosen direct, hence the N label on c produces no edge coefficient in the adapted gauge, while reflected e now has D coefficient -1. No other effective sign or normalization changes, and x,y return labels are D. Thus their relative 3:1 contributions sum to the displayed negative H term. The c singleton still has c direct; every remaining edge is D, and F is now even, so the all-D c scalar is retained, multiplied by the odd profile evaluated at \(w=A\). At e the failed b/c swap is replaced by the imagewise split mean zero exactly as in the mixed two-block proof (all ears unsourced). The four protected x/y segment singletons vanish individually. S2,S3,S4 and total collapse have fully direct low anchored blocks containing c, and only D returns, so their atomic coefficients are unchanged. This leaves precisely a3,d3.

## Inward orientation and exact common quotient determinant for a3,d3

Let L be the survivor of the z path. Choose a rooted tree with b,c, the x/y first edges, and the chosen z normal direct. On a3, \(z=A\) and the surviving d3 real residual is \(A-\sigma_L w\). On d3, \(z=w\) and the surviving a3 real residual is the same, in the normal-adapted tree. The survivor's BC is D in either calculation. The quotient hol source at w is \(-3/2\) on a3 and \(-1/2\) on d3. The first case merges the unit z charge into the fixed root; the second adds it to the surviving w divergence.

For the real normal, a3 has original zero-based index seven and normal \(-dz\); moving it ahead of its seven preceding edge factors and then restoring z after the four other integrated coordinates, with the inward face sign, yields -. The d3 index is eight and the normal is \(dz-dw\); the same calculation yields +. With either normal removed, the two x/y convolutions yield \(-\pi\) including spatial reorder: extracting the two interior spatial slots crosses one and two earlier factors respectively, and restoring u,w first costs even parity. The real normalization after the normal Gaussian is \(16\pi^{-2}\). The split-first chart crosses \(1+2=3\) positions from the residual original edge order. Its sign is negative, and the hol complementary incidence sign remains + in the original cycle basis. Thus the effective a3,d3 coefficients in the identical determinant chart are \(-16/\pi,+16/\pi\), respectively. The residual order is \((b,X,Y,c,e,L)\) after the two split slots.

For an explicit determinant let
\[
P=1/b+1/X+1/Y,\quad Q=1/c+1/L,\quad j=1/e,\quad
\Delta=PQ+j(P+Q),\quad
Z=dL/L-dc/c,\quad B=db/b-de/e,\quad C=de/e-dc/c .
\]
The letter Z here denotes only the listed log-time form, not the former ear coordinate. For \(x/y\) split fractions s,t, the two effective hol potential sources are \(l=s+t\) and \(\mu=-3/2\) or \(-1/2\). The solved potentials are
\[
U=((Q+j)l+j\mu)/\Delta,\qquad W=(jl+(P+j)\mu)/\Delta .
\]
After filling both hol split slots, the residual hol numerator is \((WZ)\wedge(UB+WC)\), over \(bceL\Delta\). This follows from the original z-path-minus-c and b+e-minus-c cycle rows and the tree identity \(\det M=bXYceL\Delta\); the two filled split slots supply XY. The residual numerator is quadratic in l,\(\mu\). Thus at fixed base times the signed difference of d3 minus a3, averaged over s,t, is **exactly** its \(\mu\) derivative at \(l=1,\mu=-1\), not a general midpoint replacement for the separate quadratic groups. Define that resulting two-form by
\[
J=\frac{PQ+j(Q-P)}{\Delta^2}Z\wedge B
-\frac{2P(P+j)}{\Delta^2}Z\wedge C .
\]

In the effective time chart \((b,X,Y,c,e,L)\), take signs \((\sigma_x,\sigma_y,\sigma_e,\sigma_L)\in\{\pm1\}^4\), with image weight \(\sigma_x\sigma_y\sigma_e\sigma_L\). Define the six residuals in this order:
\[
A-u,\ A-\sigma_xu,\ A-\sigma_yu,\ A-w,\ u-\sigma_e w,\ A-\sigma_Lw .
\]
All these signs correspond to the stated tree; c=N is direct. Put \(P_T(z)=D_T(z)dz-F_T(z)dT/2\) for the closed surrogate. Then the exact sum of the two z singletons is
\[
\mathcal Z[F,G]=\frac{16}{\pi}
\sum_{\sigma}\sigma_x\sigma_y\sigma_e\sigma_L
\int \frac{F(u)G(w)}{bceL\Delta}
\left[J\wedge\iota_{\partial_w}\iota_{\partial_u}
\bigwedge_{T=b,X,Y,c,e,L} P_T(z_T)\right]du\,dw ,
\]
where the bracket is integrated in the indicated six-time orientation over all positive base times. The contraction order extracts \(du\wedge dw\). This formula evaluates the split integrals and reduces the two different normal models to one explicit determinant. It does not claim that this remaining integral is zero.

Absolute convergence of this reduced formula and its partial spatial pushforward follows by the actual affine-ratio exhaustion. Indeed each singleton channel is on a distinct low prefix in that theorem and its absolute limiting mass is bounded by the termwise chart majorants. On compact positive spectator times the chart limit equals its explicitly contracted Gaussian density used above. Exhausting these compact charts bounds the total variation of the absolute density and proves L1 of the full quotient and of its w marginal. The polynomial source difference integrates exactly on each such compact chart before final exhaustion. In particular \(\mathcal Z\) has no concealed atom at \(w=A\); it is an ordinary L1 Fourier contribution in that variable for fixed bounded F.

## A two-wave nonzero benchmark proved by separation from the atomic weight

Fix \(F(u)=\cos(pu)\) with \(Ap=1/10\). Take \(G_n(w)=\sin(q_nw)\) where \(Aq_n=\pi/2+2\pi n\), so each has \(G_n(A)=1\). The H term and the new segment quotient both tend to zero by the ordinary Riemann–Lebesgue lemma, not by a presumed cancellation of the two segment densities. Consequently this explicitly indexed family has the exact nonzero limit
\[
\lim_{n\to\infty}K(F,G_n)=
-\frac{10\pi^2}{9}\cos(1/10)-8\widehat V_-(1/10)<0.
\]
To see the strict sign without numerical integration, in the closed all-D transform \(U(1/10)\ge 1-2/10\), while \(|(x\cos x-\sin x)/x^2|\le x/3\) follows from integrating \(-x\sin x\). This gives \(\widehat V_-(1/10)>0\). Thus every sufficiently large n gives a true negative period with two nonzero wave frequencies. This argument is an exact asymptotic benchmark, not a numerical bound naming the first admissible n. At zero u frequency the easier atomic limit is \(-16\pi^2/9\). At A=0 the homogeneous profile evaluation kills the odd w source and gives zero. No physical contact interpretation is asserted.
