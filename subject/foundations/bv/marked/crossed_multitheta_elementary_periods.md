# Elementary exact crossed-master periods and the infinite crossed family

This is a continuation of [the selected-edge crossed-master calculation](crossed_multitheta_master_jet.md). Every compact expectation left in that note is elementary. With its sorted edge order \(04,05,14,15,23,24,25,34,35\), anti-\(d'\) normalization \(i\pi^{19/2}\), and root 5, the **three ordinary four-loop source coefficients** are
\[
[\lambda_0\lambda_1\lambda_2^2]=\frac{2\pi^2}{105}-\frac{62}{315},\qquad
[\lambda_0\lambda_1\lambda_2\lambda_3]=\frac{2\pi^2}{105}-\frac4{15},\qquad
[\lambda_0\lambda_1\lambda_4^2]=\frac2{21}.
\]
These fix the three crossed master directions of the exact four-loop quadratic system. The remaining freedom consists of two prism jets. The \(\pi^2=6\zeta(2)\) here is beyond the standard common phase/π normalization; it does not address irrationality of any odd zeta value.

## Exact evaluation of the compact expectations

Use \(a=\alpha(1-\alpha)\), \(b=\beta(1-\beta)\), \(c=(\alpha-\beta)^2\), \(S=\sqrt a+\sqrt b\), \(R=\sqrt a-\sqrt b\). Set \(h_1=t\cos^2\theta,h_2=t\sin^2\theta\), where \(\theta\) is uniform on \([0,\pi/2]\) and \(t\sim\mathrm{Beta}(1,3/2)\) is independent. Set \(L=\sqrt{S^2+ct}\). This realizes the same Dirichlet law as the crossed-master note. Let \(D=a/h_1+b/h_2+c\), \(W_{\rm mat}=a/h_1-b/h_2+b-a\), and \(\gamma=(2\alpha-1)(2\beta-1)\).

The rational angular integral after \(r=\tan\theta\) gives
\[
 F=E_\theta(1/D)=\frac{t}{L(S+L)},\qquad E_\theta\log D=-\log t+2\log(S+L).
\]
Indeed the quartic factors as \(a(r^2+u^2)(r^2+v^2)\) with \(u+v=L/\sqrt a, uv=\sqrt{b/a}\). The elementary rational integral of \(r^2/[(r^2+1)(r^2+u^2)(r^2+v^2)]\) is \(\pi/[2(1+u)(u+v)(v+1)]\) on the positive half-line. For the logarithm use \(E_\theta\log(\tan^2\theta+u^2)=2\log(1+u)\), obtained by differentiation and the value at \(u=1\).

Change \(\alpha=(1+\cos u)/2,\beta=(1+\cos v)/2\), and write \(M=(u+v)/2,N=|u-v|/2\). Set \(s=\sin N,c_N=\cos N\) and \(\ell=\sqrt{c_N^2+t s^2}\). Then \(S=\sin M\,c_N,\ L=\sin M\,\ell,\ R^2=\cos^2 M\,s^2\). The Jacobian after folding in \(N\) is \(\sin^2 M-s^2\), with \(N\le M\le\pi-N\). Put
\[
 U=\pi-2N,\quad W=U-2sc_N,\quad B=N-sc_N,\quad
 J_1=(1/2+s^2)U-3sc_N,\quad W_\gamma=U/2-sc_N(1+2c_N^2).
\]
The scalar \(t\) average uses \(t=1-r^2\) with density \(3r^2dr\); in particular
\(E_t(\ell^{-1})=3B/(2s^3)\) and \(E_t(\ell^{-3})=3(\tan N-N)/s^3\).
The four expectations consequently reduce to one-dimensional elementary integrals over \(0<N<\pi/2\):
\[
\begin{aligned}
E[1/D]&=\int W F_1\,dN,&
F_1&=s^{-2}-3c_NB/(2s^5),\\
E[(\alpha-\beta)^2/D^2]&=\int W F_2\,dN,&
F_2&=s^{-2}-15c_NB/(4s^5)+3c_NN/(2s^3),\\
E[\gamma/D]&=\int W_\gamma F_1\,dN,\\
E[W_{\rm mat}^2/D^2]&=\int\left[J_1(5/(2s^2)-1)+
\frac{3c_N B}{4s^5}\big(s^2W-5J_1\big)\right]dN.
\end{aligned}
\]
For the second line use \(-c\partial_c F=F-t\partial_tF\) before the \(t\) average. For the third, \(\gamma=\cos^2 M-s^2\) and the \(M\)-integration gives \(W_\gamma\). For the fourth, let \(X=a\partial_a-b\partial_b\); then
\[
E_\theta(W_{\rm mat}^2/D^2)=1-cF-X^2E_\theta\log D-2(b-a)XF-(b-a)^2\partial_cF.
\]
Here \(X^2E_\theta\log D=S(L^2-R^2)/(2L^3)\), \(XF=-tR/(2L^3)\), and \(\partial_cF=-t^2(S+2L)/(2L^3(S+L)^2)\). Substitute the sine variables above and integrate \(M\); specifically \(\int_N^{\pi-N}(\sin^2 M-s^2)\cot^2 M\,dM=J_1\). This gives the displayed fourth integrand. All these expectations are finite; manipulations can be done first on positive \(a,b,t\), and the compact integral domination in the crossed-master note allows the boundary limits.

For exact antiderivatives use
\[
F_1=\big[-\tfrac14\cot N+\tfrac38B/s^4\big]',\quad
F_2=\big[\tfrac{15}{16}B/s^4-\tfrac34N/s^2+\tfrac18\cot N\big]'.
\]
Each bracket has finite vanishing limit at zero, and \(W,W_\gamma\) vanish at \(\pi/2\). Integration by parts with \(W'=-4c_N^2\) and \(W_\gamma'=4c_N^2-8c_N^4\) gives the first three answers \(1/3, 3\pi^2/8-11/3, 3\pi^2/8-11/3\), respectively. For example, integrate \(c_N^2 B/s^4=B\cot^2 N\csc^2 N\) using \(-\cot^3 N/3\), and for the \(\gamma\) integral use the primitive \(-\cot^3 N/3+\cot N+N\) of \(\cot^4N\); the boundary \(B\cot^3 N\to2/3\) supplies the finite constant.

For the fourth, rewrite \(c_NB/s^5=\tfrac12s^{-2}-\tfrac14(B/s^4)'\) and \(c_NB/s^3=1-\tfrac12(B/s^2)'\). Work with lower cutoff \(\varepsilon\). Integration by parts using \(J_1'=2sc_NU-4c_N^2\) and \(W'=-4c_N^2\), followed by the same \(-\cot^3 N/3\) primitive, yields a regular bulk integral
\[
\int_0^{\pi/2}[-U-s^2U+(3/2)N-(7/4)sc_N]dN=-3\pi^2/16-3/8.
\]
The combined lower-bound term
\(-15J_1B/(16s^4)+5U\cot N/16\) tends to \(15/8\), since \(J_1=\pi/2-4N+O(N^2)\), \(B/s^4=2/(3N)+O(N)\). The \(B\cot^3N\) boundary adds \(5/6\). Thus the fourth expectation is \(7/3-3\pi^2/16\). The replay verifies the antiderivatives, boundary constants, and all four one-dimensional integrals independently at high precision.

Inserting these in the crossed-master Wick functions gives the normalized Taylor modes
\(D_\delta=4\pi^2/105-16/63\), \(D_l=4\pi^2/35-68/45\), \(D_d=4/21\).
The source coefficients in the opening display follow from \((D_l+D_d\pm D_\delta)/8\) or \(/4\), respectively, as derived in that note.

## Infinite family with an exact \(\zeta(2)\) contribution

Replace \(K_{2,4}\) by \(K_{2,m}\) and join two of its side sites by the extra edge, for any even \(m=2r+2\ge2\). Choose that extra edge as heat mark. Test all the \(m-2\) remaining side sites linearly and one of the three quadratic modes \(\delta^2,d^2,l^2\) on the distinguished core variables as before. Use natural edge order mark first, then the free ear pairs, then the root-endpoint pair of the two marked sites and the other-endpoint pair; labels within a pair follow the \(P(q)P(q-\delta)\), \(P(s)P(s-\delta)\) wedges of the crossed-master proof. The old sorted four-loop order differs from this natural order by an odd permutation.

The free ears now supply \((-4\pi)^{m-2}u_d^{2r}/|d|^{2r}\). For \(r\ge1\) the extra central scalar factor uses \(w^{r-1}dw/\Gamma(r)\); for \(r=0\) there is no extra Schwinger integration. In the \(w\) covariance update the real conditional moment is \((2r-1)!!(\rho\chi)^r\), and terms with two extra powers of the \(d\) Gaussian have the relative factor \((2r+1)\rho\chi\). The \(w\) change to \(\rho\) generates beta moments with arguments \(3/2,5/2,7/2\) against \(r\), after the common \(\rho^r\) real factor is included. Thus define
\[
K_0=\frac1{m-1},\quad K_1=\frac3{(m-1)(m+1)},\quad K_2=\frac{15}{(m-1)(m+1)(m+3)},\quad
B_*=K_0-(m-1)K_1,\quad C_*=-K_0+2K_1-K_2.
\]
The beta ratios are \((2r-1)!!\,2^{-r}\Gamma(j+3/2)/\Gamma(r+j+3/2)\) for \(j=0,1,2\), which also give the direct no-\(w\) coefficients at \(r=0\). The resulting three normalized Taylor evaluations (divide by \(i^{m+1}\pi^{2m+3/2}\)) in natural order are
\[
\frac43\!\left[\frac{B_*}{3}+C_*\left(\frac{3\pi^2}{8}-\frac{11}{3}\right)\right],\quad
-\frac{4K_2}{3},\quad
\frac43\!\left[K_0+B_*\left(\frac{3\pi^2}{8}-\frac{11}{3}\right)+C_*\left(\frac73-\frac{3\pi^2}{16}\right)\right]
\]
for \(\delta^2,d^2,l^2\), respectively. The cutoff-tail argument is unchanged: \((u_d/|d|)^{2r}\) is bounded, even, and has the same angular derivative order, and there are finitely many uniformly bounded free-ear moments. For every even \(m\ge4\), the coefficient of \(\pi^2\) in the first formula is \(C_*/2=-m(m-2)/[2(m-1)(m+1)(m+3)]\), nonzero. Hence this is an explicit infinite family of transcendental normalized signed local contacts (since \(\pi^2\) is transcendental), contrasting with the rational simple multitheta and triangle-ear families. The assertion is restricted to the specified jets; no arithmetic class for arbitrary mixed graphs is inferred.
