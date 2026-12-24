# A compact-box lower bound for the individually labeled rank-five coefficient

Use the actual rank-five DDNDDN core, NN sourced ear, and N,N,D exterior of SIMPLE_RANK5_NAMED_LABEL_NARROW_TERMINAL.md. That theorem established \(|K(L)|\sim [C/(2A)]L\log(A/L)\), with C the strictly positive normalized coarea sum, no average over labels. Here
$$
 C>10^{-14}.
$$
Consequently for every fixed allowed δ, sufficiently small L>0 satisfies \(|K(L)|>10^{-14} L\log(A/L)/(4A)\). This lower bound on C is explicit; the sufficiently-small-L threshold is not made numerical.

## Why a single compact active contribution suffices

In the coarea, E−2J12 is positive without cancellation, and the active E and signed −J12 are separately positive. Lower bound only E in its native singly reflected 01 core with pin x1=0. Define a,b,c,d,e,f as the old six conductances, C_d as the ordinary effective terminal conductance with a deleted, \(J=(b+d)(c+e)+f(b+c+d+e)\), \(G=a+C_d\), \(u=1/G\), \(\tau_o=JG\). At fixed real endpoints the two determinant linear factors have zero conditional means and covariance \(-u^2 C_d/(2J)\). Multiplying by −2u gives \(u^3 C_d/J\), and passive Gaussian integration multiplies by \(\pi/\sqrt J\). The originally normalized hol-plus-real scalar factor before this passive integration is \(\pi^{-3}\prod g_i^{3/2}/\tau_o\). As a normalization cross-check, performing the *unmarked* endpoint integration after this factor indeed produces the original standalone reflected-a scalar C_d³ da/(a+C_d)^4 against the usual deleted-law measure and common 1/(2π). No extra gluing factor enters here.

On x1=0, the two real effective ear image residuals are both −x0. The computational sign(x0), coarea factor |x0| and the two N image contributions yield an absolute scalar \(2x_0^2/\sqrt{\lambda+x_0^2}\) (the old tree switch reverses the single native global sign). The absolute active integrand used for the lower bound, with the Gaussian concentration factor and source split, is
$$
 \sqrt\pi\frac54\;
 \frac{\prod_i g_i^{3/2}}{\pi^2\tau_o}\,
 \frac{u^3 C_d}{J^{3/2}}\;
 e^{-Gx_0^2}\;
 \frac{2x_0^2}{\sqrt{\lambda+x_0^2}}\;
 \frac{p^3e^{-p}}6\,dx_0\,dp\,\prod_{i\ne 01}d\log g_i,
 \qquad \lambda=p/G.
$$
Both old real half-spaces were included in the derivation of the coarea formula, so restricting x0>0 here simply drops a positive part. The Γ(4) auxiliary density is normalized and no scale appears outside the displayed factors.

Choose a=1 and restrict b,c,d,e,f∈[1,2], x0∈[1/2,1], p∈[1,2]. Effective-conductance monotonicity gives \(1\le C_d\le4\): two constant-disjoint-internal series paths contribute at least 1; the smaller terminal cut is at most 4. Thus u≥1/5, G∈[2,5], \(J\le32\), \(J^{3/2}<192\), \(\tau_o\le160\); every conductance factor is at least one. On the box e^(−Gx0²)>1/200 (e<11/4), the ear factor exceeds 1/4 because λ≤1, and p³e^(−p)/6>1/50. Also π²<10, sqrtπ·5/4>1, each old log interval is log 2>1/2, and the spatial interval has length 1/2. Summing only this box gives
$$
 C>\frac1{10\cdot125\cdot192\cdot160\cdot200\cdot4\cdot50\cdot32\cdot2}
   >10^{-14} .
$$
No cancellation from other old time rays can reduce it. This is deliberately conservative and not an approximation of C.

## Graph visualization artifact

RANK5_NAMED_NARROW_TERMINAL_GRAPH.tex is a standalone TikZ figure specification with all actual label colors, directed edges, registered vertex labels, root height, hol source placement, and real measurement-profile assignments. It shows the **global** hol sources: −1/2 at old 0, +1/2 at old 1, +1 at ear site s, −1 at r, and zero at 2,3,u. The local old source at 0 is −3/2 after separating out the quotient injection +1; these are not two different source choices. Red dashed is D, blue solid is N. In particular the exterior chord r→0 is D, with both path legs N, as required by physical parity.
