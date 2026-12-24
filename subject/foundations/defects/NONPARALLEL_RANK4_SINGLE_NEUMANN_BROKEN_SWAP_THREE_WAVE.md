# Single-Neumann central edge with independently sourced z

Keep the assignment e=N and all eight other edges D of [the single neumann broken swap calculation](NONPARALLEL_RANK4_SINGLE_NEUMANN_BROKEN_SWAP.md). At height A>0 use bounded continuous odd profiles F,G at u,w; source z with \(\cos(kz)\) and leave x,y unsourced. Define \(R=Ak,\ d_\pm=A\mp w,\ D_\pm=d_\pm^2+h,\ \ell=3/2-s,\ m_\tau=(1-s)A+s\tau w\). Define
\[
T_D(k,s)=\sum_{\tau=\pm1}\frac{\tau d_\tau \cos(km_\tau)}{\sqrt{D_\tau}}e^{-|k|\sqrt{s(1-s)D_\tau}},\qquad
J_D(k,s)=\sum_{\tau=\pm1}\frac{\tau k\sin(km_\tau)}{2\sqrt{D_\tau}} e^{-|k|\sqrt{s(1-s)D_\tau}},
\]
\[
\mathcal T_A(G;k)=A\int_{\mathbb R}dw\int_0^\infty dh\int_0^1 ds\
\frac{G(w)}{(D_+D_-)^{3/2}}\left[h\ell T_D+\frac{h^2\ell^2}{2}J_D\right].
\]
These formulas use the same normalizations and even return transform U as before. The actual jointly exhausted removed result is
\[
\boxed{K=\pi^2F(A)\left[-G(A)\left(\tfrac49\cos R+\tfrac23 U(R)\right)+\tfrac23\mathcal T_A(G;k)\right].}
\]
The b and S1 groups retain their **exact 3:1 ratio**. Individually their coefficients are \((\pi^2/2)F(A)\mathcal T_A\) and \((\pi^2/6)F(A)\mathcal T_A\), respectively. The new coefficient is not a single z return factor: it includes its real split weight explicitly.

## Weighted outer contraction and orientation

Use exactly the same collapsed outer graph and gauge, c and a3 direct, with e image \(\sigma\) and z last-edge image \(\tau\). Let \(g=1/c+1/e+1/Z,\ \phi=-\ell/g\) and \(Z=a_3+d_3\). The hol rows are now retained in full:
\[
Zds+\phi(dZ/Z-dc/c),\qquad \phi(de/e-dc/c).
\]
The first row's base-time terms **cannot be dropped** when the z profile is nonconstant. The convolved weighted z real form has the same factor \(-\sqrt\pi\) as its unweighted version, times \(C_zP_Z(d_\tau)+K_z ds\), where \(C_z=e^{-k^2 Zs(1-s)/4}\cos(km_\tau)\) and \(K_z=-(kZ/4)D_Z(d_\tau)e^{-k^2Zs(1-s)/4}\sin(km_\tau)\). In the split-first chart and single w spatial slot, the determinant coefficient (before common \(D_c D_e\) and hol denominator) is
\[
\frac{A(1-\sigma)\phi}{4ce}
\left[C_z\,d_\tau D_Z(d_\tau)+\frac{2\phi K_z}{Z}\right].
\]
The same determinant without the base-time terms of the first hol row would lose the real-split term. The four image alternatives are verified symbolically by the checker. Only reflected e survives and its N coefficient is +. The z D weight is \(\tau\).

Normal, Gaussian, original time and spatial orientations are unchanged from the unweighted outer proof; the standalone outer prefactor is \(+4/\sqrt\pi\). In b, the normal remains \(-du\), and the two independent x/y return bubbles keep their old finite time/split integral \(\pi/4\) with the same orientation, so the corresponding prefactor is \(-4\sqrt\pi\). This is the origin of the exact factor \(-\pi\) relative to the standalone weighted quotient, prior to any z integrations. In S1 its localized direct low block contributes exactly \(-\pi/3\): w,z remain in the outer block and the outer hol currents touch only terminal u of the low block. In both cases the profile F fixes at A, and the z waveform is the *same* function of the uncollapsed z real coordinate in the two quotients. Thus the b/S1 ratio holds already on a common compact outer exhaustion with matched normalized inner integrals.

The power \(g^{-2}\) in the ordinary term gives Laplace weight h, and \(g^{-3}\) from the real split gives \(h^2/2\). Since \(\phi<0\) and \(2K_z/Z=-(k/2)D_Z e^{-\cdots}\sin(km_\tau)\), these terms have the same displayed sign after factoring \(-\pi/2\). The two central Gamma integrals and one Gaussian Laplace transform give
\[
Q_{\rm out}(G;k)=-(\pi/2)\,\mathcal T_A(G;k).
\]
At k=0 the real split disappears and \(\int_0^1\ell\,ds=1\), exactly recovering the odd density H_A and its sine transform from the previous result.

The e singleton remains zero by its preserved equal-label b/c parallel swap, also for the sourced z ear. The ear singletons still have equal forward parallel labels in their respective contracted graphs. The c singleton remains zero because the z independent return factors off and the u star density is even against odd F. The anchored cluster S4 and total collapse supply \(-4\pi^2F(A)G(A)\cos R/9\); in S2 and S3 the sourced z belongs to an outer return bubble, so the even split symmetry remains exact and supplies \(-2\pi^2F(A)G(A)U(R)/3\). The affine-ratio exhaustion applies for these bounded profiles and image weights, so this is a decomposition of the full simultaneous lower-chain limit, not an assumption about separately computed corners.

## An explicit quantitative benchmark with three independent nonzero frequencies

At A=1 (general A follows by scaling) put \(r=|R|\le1\). The following simple estimate is deliberately loose:
\[
|\mathcal T_A(G;k)-\mathcal T_A(G;0)|\le 30000\|G\|_\infty\sqrt r .
\]
To verify this, for \(|w|\le2\) at least one \(D_\tau\ge 1+h\), the other is at least h. Use \(|e^{-a}\cos b-1|\le a+|b|\) to bound the ordinary term difference by \(14r \sqrt{1+h}\) before its \(h\ell\) factor. After h integration this costs at most \(84\pi r\) per unit \(\|G\|_\infty\) including the interval of length four. The sine term satisfies \(|J_D|\le r/\sqrt h\) and contributes at most \(9r\), using \(\int(1+h)^{-3/2}dh=2\).

For \(|w|>2\) set \(W=w^2+h\), so \(W/4\le D_\tau\le 9W/4\). The ordinary difference is bounded by \(8\sqrt r\,W^{1/4}\) before its \(h\ell\) factor, from \(\min(2,4r\sqrt W)\le4\sqrt r\,W^{1/4}\) on each image. This gives \(768\sqrt r W^{-7/4}\) after denominator and h estimates. For the sine term first integrate in s, using
\[
\int_0^1 e^{-r\sqrt{s(1-s)W}/2}ds\le \min(1,32/(r^2W)).
\]
This follows by splitting at 1/2 and comparing to the integral of an exponential in \(\sqrt{s}\) on the positive half-line. The resulting \(\int |J_D|ds\le64\sqrt r\,W^{-3/4}\) gives \(4608\sqrt r W^{-7/4}\) after \(h^2\ell^2/2\) and the denominator. The integral of \(W^{-7/4}\) over the region is \(16/(3\sqrt2)<4\). These estimates justify absolute integration and the bound.

Choose F(u)=sin(pu), G(w)=sin(qw) with \(Ap=Aq=\pi/2\) and \(Ak=10^{-20}\). The previous norm bound gives \(K(0)\le-2\pi^2/9\). Since \(|U(R)-1|\le2r\) and \(|\cos R-1|\le r\), the explicit difference bound divided by \(\pi^2\) is at most \(16r/9+20000\sqrt r<1/9\). Thus this **specified** three-source period obeys \(K<-\pi^2/9\); no oscillatory numerical integration or unnamed near-axis point is needed.

Finally for bounded compactly supported odd G one may differentiate with respect to \(|k|\) from the right at zero. In the ordinary term the derivative of each damping multiplier cancels the denominator \(\sqrt{D_\tau}\); the signed sum of its residuals is \(-2w\). The split sine term is O(k²) on compact w support, including at anchor singularities (use bounded m and the already integrable \(h^2D_{\min}^{-2}D_{\max}^{-3/2}\) bound). The ordinary derivative is dominated by the same bounded-w \(h^{-1/2}/(1+h)\) estimate, with constants depending on support. Since \(\int_0^1\ell\sqrt{s(1-s)}ds=\pi/8\) and \(\int h(D_+D_-)^{-3/2}dh=1/[2\max(A,|w|)^2]\),
\[
\mathcal T_A(G;k)=\mathcal T_A(G;0)+|k|\frac{A\pi}{8}\int_{\mathbb R}\frac{w G(w)}{\max(A,|w|)^2}\,dw+o(|k|).
\]
This is a controlled cusp of the individual b and S1 groups, and its formula does not assert absolute differentiation for arbitrary bounded odd profiles. The entire result is for the specified boundary period and nonzero anchor, not a physical local counterterm.


In dimensionless \(|R|\), the **complete** z cusp coefficient for compactly supported odd G is therefore
\[
\pi^3 F(A)\left[\frac{G(A)}6+\frac1{12}
 \int_{\mathbb R}\frac{wG(w)}{\max(A,|w|)^2}\,dw\right].
\]
For example, any bounded odd continuously compact-supported G with \(G(A)>0\) and \(G(w)\ge0\) for w>0, and any compatible F with \(F(A)>0\), gives a strictly positive coefficient. Here both distinct newly contributing groups and the return bubbles contribute with the same sign to the cusp; the analytic cosine corner term does not contribute at this order.

