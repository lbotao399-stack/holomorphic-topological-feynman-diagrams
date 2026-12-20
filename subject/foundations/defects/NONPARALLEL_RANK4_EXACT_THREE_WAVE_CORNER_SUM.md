# Exact positive-anchor three-wave amplitude by oriented corner exhaustion

Use the nonparallel all-Dirichlet rank-four graph and original orders of TOTAL_COLLAPSE_AND_NONPARALLEL_RANK4_PERIOD.md:
\[
(b,a_1,d_1,a_2,d_2,c,e,a_3,d_3)=(ru,rx,xu,ry,yu,rw,uw,rz,zw).
\]
The fixed hol root is zero, \((\lambda_u,\lambda_w,\lambda_x,\lambda_y,\lambda_z)=(0,-3/2,1,1,1)\), real root height \(A>0\), and there are three compatible profiles \(\cos(pu),\cos(qw),\cos(rz)\); x,y remain unsourced. The letter r in a frequency argument is a momentum, not a vertex. In the jointly removed normalized inward lower chain, define \(P=Ap,Q=Aq,R=Ar\). Then
\[
\boxed{
K(A;p,q,r)=-\cos Q\left[
\frac{4\pi^2}{9}\cos P\cos R+
\left(\frac{2\pi^2}{3}\cos P+8\,\widehat V(P)\right)U(R)
\right]
}
\]
where \(\widehat V(P)=\int_{\mathbb R} V_1(u)\cos(Pu)\,du\) is also closed analytically:
\[
\widehat V(P)=\frac{\pi^2}{16}\left[\left(\frac43-\frac{\pi w}{4}\right)U(w)
+\frac{\pi}{4}\frac{w\cos w-\sin w}{w^2}\right],\quad w=|P|,\qquad
\widehat V(0)=\frac{\pi^2}{12}.
\]
The original positive radial density and the ear function are
\[
V_A(u)=\frac{A\pi^2}{16}\int_0^\infty
  \frac{s\,[(A-u)/\sqrt{(A-u)^2+s}-(A+u)/\sqrt{(A+u)^2+s}]^2}
  {[(A-u)^2+s]^{3/2}[(A+u)^2+s]^{3/2}}\,ds,\quad V_A(u)=A^{-1}V_1(u/A),
\]
\[
U(v)=\int_0^1 e^{-2|v|\sqrt{s(1-s)}}\cos((1-2s)v)\,ds
=\frac12\left(\cos w+\frac{\sin w}{w}+w[\operatorname{Si}(w)-\pi/2]\right),\quad w=|v|.
\]
The value of \(\sin w/w\) at zero is one, and \(\operatorname{Si}(w)=\int_0^w\sin(t)\,dt/t\). This is a full amplitude, no longer a separated-corner conjecture: the affine greedy ratio exhaustion proves that only the one-cluster groups listed below carry the limit, each with compact approximations and uniform discarded measure. No frequency resonance restriction is used. At \(A=0\) the independent ratio proof gives \(-16\pi^2/9\), also the continuous \(A\downarrow0\) value of this formula.

## Why all six ear-segment singleton groups vanish individually

Contract one of \(a_i,d_i\) on its isolated smooth lower facet, keeping the spectator times bounded away from zero to start. An orientation-preserving graph-tree switch can be chosen with this specific normal edge direct: for \(a_i\) use the original tree, for \(d_i\) replace the first ear edge by its second in that tree. The conjugate hol graph retains both original incidence directions, and the real signed channels are summed with their BC weights. The heat-normal contraction therefore merges the ear interior with the root on the \(a_i\) face, or with its junction on the \(d_i\) face, without changing the physical BC of the surviving edge. Explicitly in the alternative gauge with \(a_i\) direct and \(d_i\) image sign \(\sigma\), the first face gives \(x_i=A\) and residual \(A-\sigma v\) on \(d_i\); the second gives \(x_i=\sigma v\) by the normal \(x_i-\sigma v\), with fixed Jacobian sign independent of \(\sigma\), and survivor \(a_i\) also has residual \(A-\sigma v\). The remaining image weight is always \(\sigma\); here v is u or w as appropriate. Any ear cosine now evaluates to \(\cos(rA)\) or \(\cos(rv)\), respectively, independent of the parallel-line label.

The surviving ear segment is therefore a D edge directed from root to junction, physically indistinguishable from b (ears x,y) or c (ear z). The involution swapping these two parallel D edges fixes every vertex, projected source and divergence. It also preserves the physical image sum (one can change the tree gauge from one parallel line to the other). The hol and real one-edge factors are jointly of even degree, so permuting the two edges preserves the combined form by pullback, but reverses the top spectator-time orientation. The common inward normal orientation has no dependence on those two spectator labels. Hence each contracted singleton integral is exactly zero on any symmetric compact spectator exhaustion, with no dependence on equalities among p,q,r. The affine limit/exhaustion result lets us use these compact symmetric approximants for each grouped singleton contribution. This is **six individual zeros**, not their aggregate inferred from the total at \(p=q=r=0\).

Two central singleton groups also vanish by the same mechanism in the appropriate quotients. For b the contracted quotient contains c/e as parallel identical D edges to w, with unchanged ear z profile and spectator bubble factors. For e choose the spanning tree with b,e and the first edges of all ears direct; c is then an unrestricted D image. Collapse u=w on this tree normal, leaving b/c as parallel D edges, with junction source \(\cos(pu)\cos(qu)\). Both swaps are orientation reversing on the complete contracted outer time form, so the results vanish. In particular this e argument does not require midpoint averaging over the sourced z split. The first five-edge cluster \(S_1=(b,a_1,d_1,a_2,d_2)\) likewise has a c/e parallel D outer quotient and vanishes after complete quotient integration even with the z profile, while its local facet density need not vanish.

## Weighted return bubble, split symmetry, and signed group table

In a quotient where w has collapsed to the anchor, the z ear is a return path. The real weighted ear formula gives a time part
\[
-\sqrt\pi\,e^{-r^2 Zs(1-s)/4}\cos(rm)\,P_Z(A-\sigma A),\qquad
m=(1-s)A+s\sigma A.
\]
The extra split component in that convolution wedges out against the hol return-bubble \(ds\) slot. The direct term is zero; the reflected time residual is \(2A\) and \(\cos(rm)=\cos((1-2s)R)\). In the signed D reflected bubble the absolute Z integral at fixed s is
\[
\int_0^\infty F_Z(2A)e^{-r^2 Zs(1-s)/4}\,dZ
=\sqrt\pi e^{-2|R|\sqrt{s(1-s)}} .
\]
This is the standard one-variable Laplace Gaussian identity, valid also at the split endpoints. In particular it is absolutely dominated by the unmodulated bubble integral. The weight after Z integration is invariant under \(s\leftrightarrow1-s\), so an extra linear hol factor in s from the low effective interior source is averaged **exactly**, even though the general sourced-ear midpoint rule is false when the endpoints differ. The unweighted return-bubble normalization is therefore multiplied by precisely \(U(R)\), not by an approximate phase or by an additional orientation sign.

The signed contributing groups in the declared original ordering are:

| Collapsed group | Contribution |
|---|---|
| full comparable-times collapse | \(-\frac{\pi^2}{9}\cos P\cos Q\cos R\) |
| \(S_1=(b,a_1,d_1,a_2,d_2)\) | zero by outer c/e swap |
| \(S_2=(b,a_1,d_1,c,e)\) | \(-\frac{\pi^2}{3}\cos P\cos Q\,U(R)\) |
| \(S_3=(b,a_2,d_2,c,e)\) | \(-\frac{\pi^2}{3}\cos P\cos Q\,U(R)\) |
| \(S_4=(b,c,e,a_3,d_3)\) | \(-\frac{\pi^2}{3}\cos P\cos Q\cos R\) |
| b,e and all six ear-segment singletons | zero by the contracted parallel swaps |
| singleton c | \(-8\cos Q\,\widehat V(P)\,U(R)\) |

The first entry keeps the unique balanced representative at positive A. The three five-edge signs use the previous oriented low-corner table: low canonical orders brought first have inversion counts respectively 4, 8 and 17 for \(S_2,S_3,S_4\), the last including the swap of c before b. The two-bubble outer period at unit interior sources is \(-\pi\) in initial paired-edge order. The \(S_2,S_3\) effective low interior divergence at w is \(-3/2+s_z\), averaging to \(-1\) with the symmetric z weight; the \(S_4\) effective u divergence is \(s_x+s_y\), averaging to 1. These factors give the stated signs. For singleton c the exact signed outer normalization and star scalar are those of POSITIVE_ANCHOR_SINGLETON_MODELS_AND_OBSTRUCTION.md; only its independent z return bubble is modified, so the \(-8\) is unchanged. Its full cosine transform may be taken with u scaled by A since \(V_A=A^{-1}V_1(u/A)\). All surviving group integrals are absolutely convergent by the earlier bubble/star bounds, and adding the table after affine exhaustion gives the boxed expression. The zero groups use symmetric cutoffs, not subtraction from the already known zero mode.

## Elementary reduction of U and the genuine cusp

Set \(s=(1-\cos\theta)/2\), \(0\le\theta\le\pi\), and \(w=|v|\). Then
\[
U(v)=\frac12\operatorname{Re}\int_0^\pi\sin\theta\,e^{i w e^{i\theta}}\,d\theta
=\sum_{k=0}^{\infty}\frac{(-w^2)^k}{(2k)!(1-4k^2)}-\frac{\pi w}{4}.
\]
The absolutely convergent exponential series can be integrated termwise. The real integral for even \(n=2k\) has factor \(2/(1-n^2)\), and the imaginary integral for odd n vanishes except \(n=1\) with \(\pi/2\). For the even series split \(1/(1-n^2)\) into the half sum of \(1/(1+n)\) and \(1/(1-n)\). The first sum is \(\sin w/w\); the second is \(1+\int_0^1 (1-\cos(wt))t^{-2}dt=\cos w+w\operatorname{Si}(w)\), by integration by parts. This gives the exact closed formula and small-v expansion \(U(v)=1-\pi|v|/4+v^2/6+O(v^4)\).

For the star density, set \(s=u^2y\) at \(|u|>2A\). The coefficient is even in \(A/u\), and its first two derivatives have an integrable y bound uniformly for \(|A/u|\le1/2\). At \(A/u=0\), the dimensionless integral is \(4\int_0^\infty y/(1+y)^4dy=2/3\). Hence
\[
V_A(u)=\frac{A\pi^2}{24u^2}+O(A^3/u^4).
\]
Subtract \(\pi^2/[24(1+u^2)]\) in \(V_1\): its remaining second absolute moment is finite. The standard elementary cosine transform of this subtracted rational tail then gives
\[
\widehat V(P)=\frac{\pi^2}{12}-\frac{\pi^3}{24}|P|+O(P^2).
\]
The constant is the exact half-square scalar mass previously checked. In particular at P=Q=0 the actual independent-ear waveform is
\[
K(A;0,0,r)=-16\pi^2/9+(\pi^3/3)|Ar|+O((Ar)^4);
\]
its analytic quadratic term cancels. With R=0 the actual two-junction waveform is
\(\cos Q[-16\pi^2/9+(\pi^3/3)|P|+O(P^2)]\). Finally subtract both P and R axes from the full formula at fixed Q to obtain the genuine mixed cusp
\[
K(P,Q,R)-K(P,Q,0)-K(0,Q,R)+K(0,Q,0)
=-\frac{\pi^4}{12}\cos Q\,|P||R|
+O(P^2|R|+|P|R^2),
\]
where \(K(P,Q,R)\) here abbreviates the scaled arguments at the same positive A. These are true full Fourier-amplitude corner laws, not an extrapolation from a weighted tube or a local normal density. The first derivative at the independent ear origin need not exist, as witnessed when p=q=0. No physical counterterm is assigned.


## Analytic elimination of the star Fourier quadrature

One can first integrate the defining s variable. Let \(a=A-u,\ b=A+u\). After expanding the squared \(B_-\), the same-sign square terms integrate to
\[
\frac23 I,\qquad I=\int_0^\infty
\frac{s\,ds}{[(s+a^2)(s+b^2)]^{3/2}}
=\frac{2}{(|a|+|b|)^2}.
\]
The factor \(2/3\) follows by writing those two terms as \(2s g+(2/3)s^2g'\), \(g=[(s+a^2)(s+b^2)]^{-3/2}\), and integrating by parts. For the I value differentiate \((s\pm|ab|)/\sqrt{(s+a^2)(s+b^2)}\); the difference of their endpoint identities gives the claimed integral. If \(|a|=|b|\) or an endpoint vanishes the corresponding formula follows directly or by a dominated limit. The cross term contributes \(-2ab J\), where
\[
J=\int_0^\infty\frac{s\,ds}{(s+a^2)^2(s+b^2)^2}
=\frac{(a^2+b^2)\log(b^2/a^2)-2(b^2-a^2)}{(b^2-a^2)^3}.
\]
This identity follows by differentiating \(\log(B/A)/(B-A)=\int_0^\infty [(s+A)(s+B)]^{-1}ds\) in \(A=a^2,B=b^2\). The product \(abJ\) has its continuous zero at an endpoint a or b equal to zero.

At unit anchor this reduces to the elementary density
\[
V_1(u)=\frac{\pi^2}{16}\left[
\frac{m(u)}3-\frac{g(u)}8+\frac{h(u)}8\right],\quad
L(u)=\log\left|\frac{1+u}{1-u}\right|,\quad
m(u)=\frac1{\max(1,|u|)^2},\quad
g(u)=\frac{L(u)-2u}{u^3},\quad h(u)=uL(u)-2.
\]
All three real functions in the bracket are L1 (with removable origin values where applicable and integrable logs at \(\pm1\)). With Fourier convention \(e^{-iwu}\), \(L'=(u+1)^{-1}-(u-1)^{-1}\) in the principal-value sense, so \(\widehat L(w)=-2\pi i\sin w/w\) off zero for \(w>0\). Multiplication by u differentiates the Fourier transform as \(i\partial_w\); consequently \(\widehat h(w)=2\pi(w\cos w-\sin w)/w^2\) off zero. The apparent delta from differentiating the sign jump in \(\widehat L\) cancels the constant \(-2\); equivalently never use that differentiation at zero, since h is already L1 and its ordinary transform is continuous there with value zero.

For \(J(w)=\widehat{L/u}(w)\), the off-zero derivative is \(-i\widehat L(w)=-2\pi\sin w/w\), and \(J\to0\) at infinity by L1, hence \(J(w)=2\pi(\pi/2-\operatorname{Si}(w))\). The transform of \(g\) obeys \(\widehat g''=-J\) off zero, since \(u^2g=L/u-2\). Its right derivative at zero is \(2\pi\), by subtracting the even tail \(-2/(1+u^2)\), leaving a function with finite first moment; its zero value is zero by \(\int V_1=\pi^2/12,\ \int m=4,\ \widehat h(0)=0\). Integration gives
\[
\widehat g(w)=\pi[w^2(\operatorname{Si}(w)-\pi/2)+w\cos w+\sin w]=2\pi w U(w).
\]
An elementary integration by parts on \(|u|\ge1\) gives \(\widehat m(w)=2[\sin(w)/w+\cos w+w(\operatorname{Si}(w)-\pi/2)]=4U(w)\). Combining these three transforms is the displayed \(\widehat V\). Values at zero are the continuous L1 transforms, not assigned distributional constants.

The companion \(\texttt{check_nonparallel_rank4_closed_V_fourier.py}\) separately integrates the **original** radial heat formula (after a square-root radial substitution) and then its cosine transform, rather than using the elementary density inside the tested quadrature. It agrees at \(w=0,0.003,0.1,1,3,8\) to about \(4.4\times10^{-11}\) worst observed gap. This numerical replay is a check on the analytic closed form, not the proof of it.
