# Nonzero antisymmetric proper-prefix response on the rank-six twin graph

Use [the rooted-twin obstruction note](RANK6_ROOTED_TWIN_BROAD_SITE_OBSTRUCTION.md)'s directed graph and original order:
\[
(ru,rw,uv,wv,uz,wz,rv,rx_1,x_1v,rx_2,x_2v,rx_3,x_3z).
\]
Here change **only \(rx_3\) to Neumann** and leave all other physical labels D. This fixed edge is not moved by the twin involution. Take \(\lambda_u=\lambda_w=\lambda_v=\lambda_{x_3}=0,\lambda_z=1,\lambda_{x_1}=\lambda_{x_2}=1\). Of the free profiles only x3 is odd; the twins, z,v,x1,x2 are even by the original orientation character. Set \(A>0\); dimensionless spatial coordinates below use \(A=1\). Narrow **only v,x1,x2** to the anchors by the previous double-peak Gaussians with width \(\epsilon\), and keep u,w,z,x3 broad on the disjoint radii specified below.

There is a single proper prefix in the narrowing limit. Its outer density has an explicitly **nonzero antisymmetric** large-z coefficient, proving opposite full period signs on twin exchange for admissible concrete profiles. This is a proof of response beyond the previous obstruction with all neighbor sites narrowed. It is not an extrapolation from the involution, and all sign statements concern the normalized boundary period.

## Exact isolation of one proper prefix

Take arbitrary fixed compact supports for the absolute values of u,w,z,x3, mutually disjoint and away from 1. Any low signed edge touching a broad site fails its required equality of absolute position to an anchored site or to the other broad endpoint. Thus when v,x1,x2 are all anchored, such an edge contributes zero in the transformed affine limit. If one of v,x1,x2 is not anchored it is either fixed at zero by an unbalanced detached component or has an independent high pivot coefficient; its narrowed Gaussian then gives the established \(O(\sqrt{\epsilon/A})\) after the fixed-affine Gaussian clipping and ratio estimate. This is at fixed compact broad supports, and follows from the original termwise absolutely exhausted lower chain. It does not assume that all times outside an iterated box can be neglected.

The low rank therefore equals three and only the five edges of the block \((rv,rx_1,x_1v,rx_2,x_2v)\) can occur. Low degree requires at least \(2\cdot3-1=5\) edges, so the whole block must be present and the set is proper. The total-collapse atom is also excluded by the broad support choices. The low signed rank-two direct period is \(-\pi/3\), at the prescribed two unit ear divergences, independent of the hol terminal source at v (both hol slots are the two ear splits). For one direct proof set \(rv=1\) on the radial slice, use the low cycle order (x1 path −rv, x2 path −rv), and convolve both ears. Their hol split prefactor is \(1/(1+g_1+g_2)\), while the normalized real Gaussian moment produces \(1/(2(1+g_1+g_2)^{3/2})\). The conductance exponents are \(g_i^{-1/2}\). The ordinary incidence/complement sign is +; the two real convolution spatial crossings and leading b spatial sign cancel, and moving split slots first crosses 1+2 positions, giving the total minus. Thus the direct integral is \(-\frac12\pi\,B(1,3/2)=-\pi/3\). Bringing this contiguous five-edge block ahead of the first six original edges makes 30 crossings. Moving low spatial coordinates ahead of the broad block occurs in both directions; the low/high cross-direction degrees are even in this separation. Consequently this **single** exact normalized prefix contribution is \(-\pi/3\) times the outer quotient below, with no unknown relative sign.

## Exact outer determinant and orientation

Collapse the low rooted block. Use effective outer edge order \((b,c,e,f,a,d,h,k)=(ru,rw,uv,wv,uz,wz,rx_3,x_3z)\) and spatial order \((u,w,z,x)\), \(x=x_3\). The original e,f edges are now backward from u,w to the anchor; turn both forward for calculation. For each, the original D image coefficient cancels the reflection sign of the backward real residual, leaving effective N image weights and a uniform minus on the one-edge real form. The product of these two uniform reversals is positive; the two hol direction reversals likewise multiply to +. Choose b,c,h,k direct in the outer rooted tree. This includes the N-labeled h edge but its tree representative has direct weight one; x's profile is still odd.

Let \(U,W,Z,X\) be hol voltage potentials and \(\sigma_e,\sigma_f,\sigma_a,\sigma_d\) the four remaining image signs, respectively. Use the hol cycle order \((e-b,f-c,b+a-h-k,c+d-h-k)\) in the forward-edge chart. The log-time hol rows have the nonzero entries
\[
-U/b,\ U/e;\quad -W/c,\ W/f;\quad
U/b,\ -(U-Z)/a,\ -X/h,\ (X-Z)/k;\quad
W/c,\ -(W-Z)/d,\ -X/h,\ (X-Z)/k,
\]
in the designated cycle slots. These are time coefficients in ordinary dt coordinates; the Gram denominator is \(\prod T\) times the reduced conductance Laplacian determinant \(\Delta\). The combined raw determinant (real row heat factors removed), with spatial columns first, vanishes unless **both** e and f are reflected. With both reflected it is
\[
-\frac{\sigma_a\sigma_d\,UW[X(1-z)-Z(1-x)]}{4\prod T}
\big[z(U-W)+\sigma_a u(W-Z)+\sigma_d w(Z-U)\big].
\]
The gates are identities before time integration or any profile averaging. They can be obtained by the two parallel row differences, then the remaining central minors. The accompanying checker independently expands all sixteen image alternatives at distinct rational times, with general symbolic potentials and positions. The a,d D image weights cancel the \(\sigma_a\sigma_d\) prefactor. The outer hol complementary incidence uses time indices e,f,a,d; their cycle minor is +, whereas the complementary original spatial minor (b,c,h,k) has determinant -, and its intervening time crossings are even. The edge-major and spatial/time crossings of the two directions are even. This hol orientation minus cancels the raw determinant minus. The real conversion \(2^4/\pi^2\) together with the slot factors thus gives **positive** prefactor \(4/\pi^2\) before folding the a,d heat exponentials.

Write \(p=g_b+g_e,\ q=g_c+g_f\) for the root-pair conductance totals. Their two relative fractions have beta shape (3/2,3/2) and mass \(\pi/8\) each. Each individual conductance has shape 3/2 in the scalar determinant: its converted time coefficient contributes one power of its conductance in either the paired log-time wedge or real time slot, and the extra inverse Gram product supplies the other original time weight. Equivalently the explicit factor \((\prod T)^{-2}\prod T^{-1/2}dT\) becomes \(\prod g^{1/2}dg\). Let
\[
K(s,\theta)=\theta(1-s)^2+(1-\theta)(1+s)^2,\qquad
V(s)=\mathbb E_{\mathrm{Beta}(3/2,3/2)}[1/K(s,\theta)] .
\]
The folded a,d scalar after summing the four signs is their positive Gaussian/cosh weight times
\[
\mathcal P=z(U-W)+(W-Z)u\tanh(2g_a u z)+(Z-U)w\tanh(2g_d w z).
\]
There is a factor four from the two cosh sums. Thus after the two root Beta factors, the net positive scalar prefactor is \(16(\pi/8)^2/\pi^2=1/4\), with conditional root exponent
\(e^{-pK(u,\theta)-qK(w,\psi)}\) under normalized independent beta fractions. This fixes the absolute outer orientation, including its sign relative to the \(-\pi/3\) low block.

## Uniform large-z density and its nonzero signed coefficient

Let \(\rho_{\rm out}(u,w,z,x)\) be the real outer density before multiplying the broad test profiles, after all its positive times are integrated. Uniformly for u,w in compact subsets of \(1<u<w\), and \(\tau=x/z\) in a compact subset of \((1,\infty)\),
\[
\boxed{\lim_{z\to+\infty}\frac{z^4}{\log z}\rho_{\rm out}(u,w,z,\tau z)
=\frac12\,C(\tau)\,[V(w)-V(u)]<0,}
\]
where
\[
C(\tau)=
\int_{a,d,h,k>0}
\frac{a^{5/2}d^{3/2}(hk)^{1/2}(\tau-k/(h+k))}
{(h+k)(a+d+\beta)^5}\,
e^{-a-d-h\tau^2-k(\tau-1)^2}\,da\,dd\,dh\,dk,\qquad
\beta=\frac{hk}{h+k}.
\]
Its integral is strictly positive; since \(s>1\), every \(K(s,\theta)\) is strictly increasing in s, giving the strict ordering \(V(w)<V(u)\).

Here are the actual boundary-layer bounds behind the limit. Put \(t_0=z^{-2}\) and let the original conductances on a,d,h,k be \(t_0a,t_0d,t_0h,t_0k\). Set \(\rho_p=p/(p+t_0a),\ \rho_q=q/(q+t_0d)\), \(r_x=k/(h+k)\), and \(\Lambda_t=a\rho_p+d\rho_q+\beta\). Solving the three passive-node equations with sole source 1 at z gives \(Z=(t_0\Lambda_t)^{-1},\ U=a/[(p+t_0a)\Lambda_t],\ W=d/[(q+t_0d)\Lambda_t],\ X=r_x/(t_0\Lambda_t)\). The determinant is \((p+t_0a)(q+t_0d)t_0^2(h+k)\Lambda_t\). Divide the density by \(t_0^2=z^{-4}\). Its integrand then has the following factors besides the root exponential/shape averages and the prefactor 1/4:
\[
\frac{\rho_p^2\rho_q^2(ad)^{3/2}(hk)^{1/2}}{(h+k)\Lambda_t^5}
\,[\,\tau-r_x+\sqrt{t_0}(r_x-1)\,]\,
\left[\frac a{p+t_0a}-\frac d{q+t_0d}+T_t\right]\,
\mathcal E_t ,
\]
where
\[
T_t=-\rho_q u\,\frac{\tanh(2au\sqrt{t_0})}{\sqrt{t_0}}
+\rho_p w\,\frac{\tanh(2dw\sqrt{t_0})}{\sqrt{t_0}},
\]
and \(\mathcal E_t\) consists of the two link Gaussian/cosh factors and the h,k exponentials. Thus \(|T_t|\le C(a+d)\), and \(\mathcal E_t\) is bounded by \(e^{-c(a+d+h+k)}\) for all sufficiently large z uniformly on the stated spatial compact sets. The latter uses \(\tau>1\), separated from 1, on both ear heat residuals. It tends to the displayed integrand exponential in C.

Weighted AM–GM gives \(\Lambda_t^{-5}\le C(a\rho_p)^{-2}(d\rho_q)^{-2}\beta^{-1}\). This cancels the small-\(p,q\) powers **exactly**; the remaining bound on the four heat conductances is \(C(ad hk)^{-1/2}e^{-c(a+d+h+k)}\). The leftover p and q root exponents have uniformly positive rates because u,w are separated from A and −A. Consequently the \(T_t\) term is uniformly O(1) before division by \(\log(1/t_0)\). For the first pole term \(a/(p+t_0a)\), at fixed \(a,d,h,k,q>0\) its logarithmic average is concentrated in the intermediate band \(t_0a\ll p\ll1\). Precisely, after division by \(\log(1/t_0)\), the integral of \(dp/(p+t_0a)\) against its remaining bounded factor converges to the value at \(p=0,\rho_p=1\): split off p≥δ, integrate on \(t_0^\gamma\le p\le\delta\) (mass tending to \(\gamma\)), and bound the lower segment by \(1-\gamma\), then let \(\gamma\uparrow1,\delta\downarrow0\). Pointwise convergence on that middle logarithmic band is uniform on compact other variables; the Laplace factor remains bounded at p=0. The full normalized p integral is bounded by \(C(1+|\log a|)\) against the root exponential, uniformly for small \(t_0\). The previous AM–GM bound thus justifies dominated convergence in the other variables **including their boundary corners**. The q pole is identical with a,d interchanged. The first pole drops the p rate and leaves \(V(w)\) after the independent q integral; the second leaves \(V(u)\) with a minus sign. At \(t_0=0\) the a,d factors are symmetric, giving the same positive C for both. Finally \(\log(1/t_0)=2\log z\), and the prefactor 1/4 gives the stated 1/2. This proves actual uniformity, not just a formal conductance-tail expansion.

## Concrete off-diagonal signed profiles

At dimensionless height one choose continuous nonnegative even tent profiles for u on \(2<|u|<3\), w on \(4<|w|<5\), and z on \(L<|z|<L+1\), and an odd tent profile for x with positive part on \(2L< x<2L+1\). At every sufficiently large finite L these four radii supports are disjoint and avoid the anchor; the large-z uniform density limit applies (x/z near 2). The outer density is strictly negative on their positive-support product. Its other orthants give the same negative contribution after inserting x's odd profile, by the checked rooted switch parities in the quotient (u,w,z even, x odd); in the original picture exactly these parities were compatible with the invariant BC assignment. Thus the weighted outer integral is strictly negative. The full normalized narrowing limit multiplies it by the oriented low block \(-\pi/3\), so it is strictly positive. Taking sufficiently small but positive common widths for v,x1,x2 preserves that sign by the absolute Gaussian narrowing estimate; exchanging just the two broad twin profiles reverses it exactly. Scaling positions by A gives the same finite-parameter existence for every positive anchor. We do not name an explicit minimal L or maximal width. The three narrow-neighbor construction differs from the earlier obstruction, where **all** v,z,x1,x2,x3 were narrowed and no proper prefix could survive.

This remains a theorem about an actual nonzero antisymmetric proper-prefix contribution and full normalized boundary period, not a local counterterm of the untwisted theory.

[Replay the 16 determinant gates and signed normalization](check_rank6_rooted_twin_nonzero_antisymmetric_prefix.py).
