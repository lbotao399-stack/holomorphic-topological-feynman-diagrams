# Two explicit physical witnesses and an endpoint reduction for sourced two-ear K4

Use the simple rank-six geometry, sources and cutoff conventions of [SIMPLE_SOURCED_EARS_EXACT_NONARTICULATED_BLOCK.md](SIMPLE_SOURCED_EARS_EXACT_NONARTICULATED_BLOCK.md), k=2, γ1=γ2=1/2. Both edges of both ears and all exterior triangle edges are N. At fixed marker width 0<δ<A, choose either of these explicit physical core labelings in local order (01,02,03,12,13,23):
\[
 L_-=(D,D,N,D,D,N),\qquad L_+=(D,N,D,N,N,N).
\]
The complete normalized physical response average of these **two** assignments is exactly the signed native-core result, of magnitude
\[
 \frac{5A}{672}\left|\int_0^\infty\frac{g(A+y)-g(y)}{(A+y)^2}\,dy\right|.
\]
Consequently at least one of the two specified actual physical labels has this magnitude or greater, for example ≥5(1−log2)/672 under g=tent_A. This does not yet select which one. For fixed source, the displayed common exterior profile factor multiplies both old coefficients, so a single winning choice works throughout all allowed old widths and for every g with nonzero exterior functional.

## Why two labels suffice

Fix direct core star tree and direct front-ear images. Both N on each ear make the ear weights unit in this gauge. Let `I_{s12,s13,s23}` denote the old core channel after the full uniform ear image sum and normalized source split integral. The passive 2↔3 exchange leaves the hol sources, ear endpoints, effective ear images, and full limiting profiles unchanged. Like the stand-alone K4 identity, its induced edge reversal is only on 23 and the reversal acts by the sign of that image. Thus (++−) and (−−−) vanish, (−+−) and (+−−) are negatives, and (−++) and (+−+) coincide. The all-direct core (+++) need not be rejected on the signed rank of the **full** old graph alone; instead, after sourced ear replacement the old six core real rows and three core hol rows live on the old 4+5 variables, and translated real core alone has tangent kernel. All k effective ear rows must use their exclusive ds_i time slots. Hence (+++) indeed vanishes for arbitrary ear images. The surviving (−−+) core is the fixed native lone-reflected01 channel, with its common tree-gauge sign accounted once. At α=β=±1 and γ=+1 the two possible `I_{−+−}` and `I_{+−−}` terms have equal character weights and cancel. The weight of (−−+) is +1 in both assignments, while those of (−++) and (+−+) are both α. Thus the two physical coefficients are E±2J with E the already exact 5/336 old signed result. The old proper-prefix elimination and exterior multiplication are both exact independently of core labels by the general radial proof. This yields the bound without deciding J.

## Exact residual Gaussian reduction for J

Use the native singly reflected 01 representative for the remaining mixed orbit after relabeling, with hol active sink at 0, source at 2. Write x=x0,y=x2, and let (a,b,c,d,e,f) be its six positive conductances in standard order. Condition the centered signed real Gaussian on these two terminal coordinates. The other real variables at sites 1,3 have covariance (1/2)[[A_1,-e],[-e,E_1]]^(-1), where A_1=a+d+e, E_1=c+e+f, K=A_1 E_1-e². Their conditional mean vector solves
\[
 (\mu_1,\mu_3)^T=H_2^{-1}(-ax+dy,cx+fy)^T .
\]
If (0,u,v,w) are the active ordinary voltages (with still only the old network, before adding new terminal conductances), then the source-at-2 voltages satisfy (u/v,w/v)=H_2^(-1)(d,f)^T. For the two linear factors in the raw determinant, conditional means are exactly 2aev x/K and −2acv x/K; all y terms cancel. The conditional centered contraction is a v²/(2K). Hence the full conditional Wick contraction prior to the raw −2u factor is
\[
 \frac{a v^2}{2K}\left(1-\frac{8aec}{K}x^2\right).
\]
This identity remains valid up to a positive scaling when the ordinary terminal load changes by adding ear conductances: the fixed old active source voltage vector simply scales as a whole. The remaining signed pair Gaussian uses the genuine positive Schur complement in both terminal coordinates; no independence of x,y is presumed.

Let G be the ordinary old effective conductance between active terminals 0 and 2 in this mixed representative (it is not in general a+C for the reflected edge). Sourced-ear Gram plus old hol current factors give attenuation G⁴/(G+c1+c2)⁴ exactly as in the native active case, since the added links have the active terminal pair. Use its Laplace representation G⁴/(G+c1+c2)^4=(G⁴/6)∫_0^∞ λ³ e^(−λ(G+c1+c2))dλ. For either ear integrate its effective real time exactly:
\[
 \frac1{\sqrt\pi}\int_0^\infty c^{-1/2}q\,e^{-c(q^2+\lambda)}dc
   =\frac{q}{\sqrt{\lambda+q^2}}=f_\lambda(q).
\]
After summing the two NN images for each ear, q=y−x or q=−y−x, so the joint scalar is precisely
\[
 [f_\lambda(y-x)-f_\lambda(y+x)]^2.
\]
The finite split source factor is common to both mixed and active core types; for the assigned γ's it is (1/4)(9/8). This yields a two-terminal positive weight multiplying a single signed scalar (1-8aec x^2/K), with remaining old projective time integration. It neither proves that this mixed moment has one fixed sign nor that one explicit L_± is nonzero separately. All raw changes can be performed on absolutely integrable combinations supplied by the homogeneous chart theorem; for exchanging the positive auxiliary Laplace integration with the signed mixed determinant one may dominate by the sum of the four absolute fixed-ear Gaussian integrands.

The [check_sourced_ears_two_physical_labels.py](check_sourced_ears_two_physical_labels.py) replay verifies the two label vectors, exact character cancellations, and Schur conditional formula. The actual strict finite-width lower bound is the two-label average, not an asymptotic or a claim about which label wins.

The label, Schur and Laplace normalization replay was independently executed.
