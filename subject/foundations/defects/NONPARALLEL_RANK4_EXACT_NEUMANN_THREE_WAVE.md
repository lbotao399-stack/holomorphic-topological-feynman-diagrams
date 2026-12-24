# Exact all-Neumann three-wave period of the nonparallel rank-four graph

Use the identical graph, edge order, holomorphic divergences, oriented inward lower chain and closed-surrogate normalization as NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md. The real labels here are all Neumann, not the all-Dirichlet labels in that note. Work at root height A>0. The admissible real profiles are even at u,x,y,z and odd at w. Take u,z cosines and the real sine at w (multiply the result by i if using the odd projection of a complex plane wave); x,y unsourced. Set P=Ap,Q=Aq,R=Ar and let U, Vhat_- mean the all-D even functions in the preceding note. Then the full jointly removed result is
\[
K_N=-\sin Q\left[\frac{4\pi^2}{9}\cos P\cos R+
\left(\frac{2\pi^2}{3}\cos P+8\widehat V_+(P)\right)U(R)\right],
\qquad
\widehat V_+(P)=\frac{\pi^2}{6}U(P)-\widehat V_-(P).
\]
In particular \(K_N(A;0,\pi/(2A),0)=-16\pi^2/9\). Both nonzero real momenta on u,z are allowed. For example \(P=Q=R=\pi/2\) gives \(K_N=-8\widehat V_+(\pi/2)U(\pi/2)\) and is strictly negative by the calculation below. This is a normalized boundary-period result, not a physical counterterm.

## Fold and compatibility

Let \(\chi_e=+1\) for N, \(-1\) for D, and \(\chi_e^{(1-\sigma_e)/2}\) the reflected image weight for the edge \(i\to j\) with residual \(x_i-\sigma_ex_j\). Flipping an integrated vertex v switches each incident \(\sigma_e\). The pullback contributes a real heat-variable minus for each outgoing edge because \(P_T(-z)=-P_T(z)\), and the pullback orientation on the integrated real line is negative. Hence the profile parity required so that the switched channel contributes equally is
\[
\epsilon_v=(-1)^{1+\operatorname{outdeg}(v)}\prod_{e\ni v}\chi_e.
\]
This agrees with the cancellation at a parallel junction in PARITY_PARALLEL_JUNCTION_WARD.md. In the present graph the N outdegrees in order u,w,x,y,z are (1,0,1,1,1), giving (+,-,+,+,+); when all labels are D the degree parity of (4,3,2,2,2) changes only w, giving all +. This proof also gives the selection rule for independent mixed labels: at any site the projection onto the opposite parity is annihilated, even at finite cutoff. Correctly projected profiles cancel the switching character of the channel; the folding normalization cancels the \(2^5\) channels per rooted tree representative. A chosen direct tree carries no BC-dependent phase. In particular with an odd w profile one must not use an all-cosine projection.

The finite-box signed channel set and the affine greedy-coordinate proof of joint lower removal depend on incidence and bounded profiles, not on the weights apart from their unit absolute values. Hence the same list of possible low clusters, and the same absolutely integrable exhaustion in each contracted quotient, apply. The comparison below is made in a normal-adapted direct tree for each group; changing tree requires exactly the parity compensation above. It is not an assertion that a fixed signed integrand is unchanged by changing labels.

## Termwise comparison with all D

In total collapse choose an all-direct rooted tree; all signs on other edges are direct in the one balanced representative compatible with A>0. Thus the value \(-\pi^2/9\) multiplies the five profile values at A, including \(G(A)=\sin Q\). At A=0, all surviving limiting profiles evaluate at zero by the homogeneous chart, so \(K_N=0\) for bounded continuous admissible profiles. For fixed momenta the stated positive-height formula tends to zero as A decreases to zero.

The six ear singletons, b, e, and the five-edge S1 cluster still vanish. In an ear normal gauge one can put the contracted first or second edge direct; the ear profile is even, and after contraction the surviving segment and its central parallel edge are both forward and now both N. For b or S1 the surviving c,e are both forward N; for e choose b,e and the first edges direct, so u=w on the normal and surviving b,c are both forward N. In all cases the parallel swap fixes vertex coordinates and every profile (also the substituted coincident one) in the complete physical image sum, while reversing time orientation. If a swap changes the chosen direct tree, the compatibility calculation, or equivalently the unfolded image sum, proves the same cancellation. The proof is on symmetric compact spectator exhaustion, then in the already controlled absolute quotient limit.

For S2,S3,S4 choose a direct normal tree containing a low-cluster spanning tree and both spectator first-ear edges. The low cluster contains the root, so its signed compatible representative is entirely direct. Its Gaussian normalization, local hol feedback and time orientation coincide with the all-D case. The outer two paths are return bubbles to that anchor. For each bubble the direct term has zero time part and the surviving reflected term changes sign relative to D. The total sign from the two bubbles is therefore unchanged. The projected ear cosines are even, so the split reflection \(s\leftrightarrow1-s\) still gives the same midpoint where needed. The resulting terms are exactly the three five-edge terms of the all-D graph with \(\cos Q\) replaced by \(\sin Q\).

For c singleton choose the tree b,c and the three first ear edges. After the normal contraction w=A, its profile is \(\sin Q\), and the z return gives minus its old D factor. For the remaining e edge in original direction, Neumann to effective forward replaces
\[
P_e(u-A)+P_e(u+A)=-[P_e(A-u)-P_e(A+u)].
\]
Its direct branch and overall reversal sign are unchanged relative to the all-D computation; its reflected coefficient changes sign. The real/hol determinant identity that kills the direct e term is purely algebraic and survives this label change. Thus the e reflection sign cancels the z return sign. The only other change is that each x/y ear time fold is a sum rather than a difference. Both star residuals are already in the same gauge and neither convolution orientation changes. This gives
\[
V_{+,A}(u)=\frac{A\pi^2}{16}\int_0^\infty
\frac{h[(A-u)/\sqrt{(A-u)^2+h}+(A+u)/\sqrt{(A+u)^2+h}]^2}
{[(A-u)^2+h]^{3/2}[(A+u)^2+h]^{3/2}}\,dh.
\]
The c singleton value is \(-8\sin Q\,U(R)\widehat V_+(P)\). Absolute convergence follows from the same majorant obtained by replacing the two folded ear terms by sums of absolute values; no cancellation at infinity is needed. Adding all classified groups proves the result without using a sum-to-known-answer argument.

## Exact Fourier elimination and benchmark

Write \(V_{-,A}\) for the density with a difference instead of a sum. Their sum has no cross term. With \(a=A-u,b=A+u\) and \(g=[(h+a^2)(h+b^2)]^{-3/2}\), the two square terms integrate using \(2hg+(2/3)h^2g'\) as in the all-D calculation. The resulting pointwise identity is
\[
V_{+,A}(u)+V_{-,A}(u)
=\frac{A\pi^2}{12}\int_0^\infty hg\,dh
=\frac{\pi^2}{24 A}\min(1,A^2/u^2).
\]
The transform of the last dimensionless piece is \((\pi^2/6)U(P)\), proving the boxed transform relation. Independently, the half-square change of variables brings \(\int V_{+,A}\) to \(\pi^2/16\) times the integral of \((\xi+\eta)^2\) over \((-1,1)^2\cap\{\xi+\eta>0\}\); by simultaneous negation this is half the full square integral, \(4/3\). Thus \(\widehat V_+(0)=\pi^2/12\) and the asserted sine benchmark does not depend on a numerical Fourier integration.

The N star has a finite second absolute moment: its plus factor is \(O(A/|u|)\) after rescaling \(h=u^2y\), and its \(O(y/(1+y)^4)\) scaled majorant can be used after a mean value bound. In particular the two marginal linear cusps cancel in \(\pi^2 U/6-\widehat V_-\). This is a genuine label-dependent property. The fully summed u-junction waveform at fixed q,r is therefore differentiable at P=0, in contrast with the all-D waveform where the nonanalytic P term survives. No differentiability in R at zero is claimed.


## A benchmark with three nonzero independent site momenta and a third-order cusp

Take \(P=Q=R=\pi/2\), i.e. a nonzero wave independently at each retained site. The first two groups of terms proportional to \(\cos P\) drop and the result is precisely \(-8\widehat V_+(\pi/2)U(\pi/2)<0\). Indeed \(U(\pi/2)>0\) by the positive split cosine integral on \(0<s<1\), and our closed transform becomes
\[
\widehat V_+(\pi/2)=\frac{\pi^2}{16}\left[(4/3+\pi^2/8)U(\pi/2)+1/\pi\right]>0 .
\]
The all-N star has a higher cusp in the u direction. The even expansion from the exact formula is
\[
\widehat V_+(P)=\frac{\pi^2}{12}
-\frac12\left(\frac{\pi^4}{128}-\frac{\pi^2}{36}\right)P^2
+\frac{\pi^3}{480}|P|^3+O(P^4).
\]
Thus at \(\sin Q\,U(R)\ne0\) the **full** u waveform is twice differentiable with first nonanalytic coefficient \(-\pi^3\sin Q\,U(R)/60\), rather than the all-D first-order cusp. The density independently predicts exactly that star cubic coefficient: at \(A=1\), rescale \(h=u^2y\) and expand the even rescaled square to get \(V_{+,1}(u)=\pi^2/(80u^4)+O(u^{-6})\). The leading y integral is \(4\int_0^\infty y^3(1+y)^{-6}dy=1/5\) times the prefactor \(\pi^2/16\). This scales to the coefficient \(A^3\pi^2/80\) at height A. The replay numerically checks the independent raw radial integral against the exact Fourier formula and the second moment. It also exhaustively verifies the switch character for all 512 label choices and 32 switches, rather than testing only the two uniform label cases.
