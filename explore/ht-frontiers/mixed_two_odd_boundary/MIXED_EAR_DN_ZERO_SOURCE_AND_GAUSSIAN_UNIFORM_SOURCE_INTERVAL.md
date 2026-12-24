# Actual zero-source positivity and an explicit uniform Gaussian source interval

For the original compensated equal-chord DN physical labels, in their established common orientation, fix an old exterior length \(x>0\) and use the original physical source \(F_\theta=1+a(1/2-\theta)\). For any nonzero even nonnegative \(H\in L^1(\mathbb R)\cap L^\infty(\mathbb R)\) with its odd anchored primitive \(h(p)=\int_0^p H(s)ds\), the full physical response at \(a=0\) is strictly positive at **every** observation ratio \(w>0\). This includes all admissible compact smooth profiles and the Gaussian considered below. For the explicit dimensionless physical Gaussian \(H(p)=e^{-p^2}\), the stronger uniform statement holds:
\[
\boxed{\quad xF_H(w;a)>0\quad \text{for all }w>0\text{ and }|a|\le10^{-21}.\quad}
\]
A sharper native radial bound below enlarges this to \(|a|\le10^{-10}\). Both intervals are conservative but explicit and contain nonzero physical sources on both sides. No assertion of its sharpness, or of positivity for all signed sources, is intended.

## Direct native normalization and zero-source sign

Write \(t\sim\Gamma(1/2,1)\), \(R\sim{\rm Beta}(1/2,5)\), \(L=tR\), \(v=t(1-R)\), \(b=wv\). The original phase factors are \(e^{-t(1+w^2)}\), the folded passive shape with its \(e^{2wv}\) extracted, and the fair active-ray pair with \(e^{2wL}\) extracted. Their common radial damping is therefore \(e^{-(1-w)^2t}\), and the minus ray has the retained factor \(e^{-4wL}\). The native prefactor \(8/189\), the normalized Gamma factor, and \(B(1/2,5)=256/315\) give \(5/(96\sqrt\pi)\). Indeed \(dt\,dR=dv\,dL/t\) and the native powers reduce exactly to \(v^4/[\sqrt L (v+L)^5]\). This agrees independently with \(db=w\,dv\) in MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md; no Wick argument or fair factor is removed.

Let \(\mathcal A=(96\sqrt\pi/5)xF_H\). Then
\[
\mathcal A(w,a)=\int_0^\infty\!\!\int_0^\infty
\frac{v^4}{\sqrt L(v+L)^5}\,
\mathcal B_w(wv)e^{-(1-w)^2(v+L)}
\left[D_w(L)-(v+L)P_w(L)\right]\,dv\,dL,
\]
where \(D_w\) includes the fair factor \(1/2\) and \(P_w=a\int F_\theta^3[(1-w)\bar h_L(\mu_+)+(1+w)e^{-4wL}\bar h_L(\mu_-)]d\theta\), with \(\mu_\pm=1-\theta\pm w\theta\) and Gaussian variance parameter \(d/L,\ d=\theta(1-\theta)\) in the \(e^{-Y^2}/\sqrt\pi\) convention. The shape is the **actual** original \(\mathcal B_w(b)=e^{-2b}[E_A\cosh(2bc_A)-E_M\{\Phi(wb/z)\cosh(2bc_M)\}]\), not an angular comparison proxy. MIXED_EAR_DN_ZERO_SHELL_EQUALITY_TWO_MOMENT.md proves strict ordering of every even active/mixed phase moment by a verified six-moment guard and an all-higher CDF comparison. Since the exact correlated \(\Phi(wb/z)\le1\), the entire shape is strictly positive for every positive \(w,b\), unaffected by the marker or source.

At \(a=0\) the primitive term vanishes exactly. For any allowed \(H\), its Gaussian convolution is strictly positive at every interior angle for every \(L>0\), since the Gaussian kernel is everywhere positive and \(H\) has nonzero positive mass. Thus \(D_w(L)>0\) and the full integrand is positive. Absolute finiteness follows from the bounds below with \(D_w\le\|H\|_\infty\) and no primitive. This deals directly with \(w=1\) where the common radial damping vanishes. It does not assume a transfer from a threshold atom.

## Uniform bounds for the exact shape and Gaussian perturbation

The actual native pin loss at scalar argument \(\beta=wb\) equals \(E[1-e^{-\beta XT}]\), where \(0<X<1\), \(E\sqrt X=256/525\), and \(T\sim{\rm BetaPrime}(3/2,1/2)\) independently in this scalar marginal. Its density is \((2/\pi)t^{1/2}/(1+t)^2\). The upper density bound \((2/\pi)t^{-3/2}\) gives pin loss \(\le4\sqrt\beta\). For \(0<\beta\le1\), restrict \(T\ge1/(\beta X)\); the density there is \(\ge t^{-3/2}/(2\pi)\), giving loss \(\ge (1-e^{-1})E\sqrt X\,\sqrt\beta/\pi>\sqrt\beta/20\). Monotonicity gives the corresponding \(\ge1/20\) for \(\beta\ge1\). The bare folded phase difference is nonnegative by the moment ordering, and is at most \(e^{-2b}(\cosh(2b)-1)\le2b\). Bounds on the folded mixed phases therefore imply
\[
\frac{e^{-4b}}{20}\min(1,\sqrt\beta)\le \mathcal B_w(b)
\le 2b+4\sqrt\beta,\qquad |\mathcal B_w(b)|\le2 .
\]
We used the weaker \(e^{-4b}\) lower, though the folded cosh is at least \(e^{-2b}\). For the middle-width tail, each active/mixed fair rate has CDF bounded by \(r^{3/2}\): for the active use both beta half densities dominated by \(q^{1/2}/B(3/2,7/2)\), and for the mixed use the already established \((7/25)r^2+(7/20)r^{5/2}\) at \(r\le1\) and the trivial bound above 1. Integrating each CDF against \(b e^{-br}\) gives the additional bound \(|\mathcal B_w(b)|\le4b^{-3/2}\), since the original \(|\Phi|\le1\). Hence for \(1/2\le w\le2\), \(\mathcal B_w(wv)\le12\min(\sqrt v,v^{-3/2})\).

For \(|a|\le1\) one has \(|F_\theta^4-1|\le7|a|\), \(|F_\theta^3|\le4\). The Gaussian convolutions are
\[
\bar H_L(\mu)=\sqrt{\frac{L}{L+d}}\, e^{-L\mu^2/(L+d)},\qquad
\bar h_L(\mu)=\frac{\sqrt\pi}{2}\operatorname{erf}\!\left(\mu\sqrt{\frac{L}{L+d}}\right).
\]
Thus \(\bar H_L\le1,\ |\bar h_L|<1\), and \(|D_w(a)-D_w(0)|\le7|a|\) without changing any phase.

## Quantitative physical bounds across the full ratio axis

Use \(\sigma(w)=w\) for \(w<1/2\), \(1\) for \(1/2\le w\le2\), and \(w^{-2}\) for \(w>2\). We prove the conservative uniform estimates
\[
\mathcal A(w,0) >10^{-17}\sigma(w),\qquad
|\mathcal A(w,a)-\mathcal A(w,0)|<10^4|a|\sigma(w) \quad(a\ne0,\ |a|\le1).
\]
The possible jumps of this auxiliary comparison scale do not concern continuity of the physical amplitude.

**Lower, \(w\le2\).** Restrict to \(1\le v,L\le2\). The radial factor is \(\ge1/2048\); damping is \(\ge e^{-4}\). Here \(b\le4\) and \(\beta=w^2v\), so the shape is \(\ge e^{-16}\min(w,1)/20\). The plus-ray Gaussian gives \(D_w(0)\ge e^{-4}/4\), as \(|\mu_+|\le2\) and \(d\le1/4\). The product is \(>\min(w,1)/(163840\cdot3^{24})\) using \(e<3\); \(\min(w,1)\ge\sigma(w)/2\) on this range.

**Upper, \(w<1/2\).** The shape is \(\le4w(v+\sqrt v)\); damping is \(\le e^{-t/4}\) for \(t=v+L\), and \(|P_w|\le8|a|\). In \(t,R\) variables \(v+\sqrt v\le t+\sqrt t\le2(1+t)\), \(7+8t\le8(1+t)\), and the \(R\) factor integrates to at most 2. Thus the difference is bounded by \(128w|a|\int_0^\infty t^{-1/2}(1+t)^2e^{-t/4}dt<10000w|a|\), using respectively the elementary bounds \(4,16,48\) for its three Gamma terms.

**Upper, \(1/2\le w\le2\).** Integrate the derivative radial weight in \(L\), giving \(v^{-1/2}B(1/2,9/2)<4v^{-1/2}\); the bound on the shape gives \(\int\mathcal B_w(wv)v^{-1/2}dv\le24\). This costs \(672|a|\). For the primitive, after absorbing \(t=v+L\), the factor \(v^4/(v+L)^4\le1\) and \(\int\mathcal B_w(wv)dv\le32\). The actual plus factor and its retained damping satisfy \(|1-w|\int L^{-1/2}e^{-(1-w)^2L}dL=\sqrt\pi<2\) for \(w\ne1\), with the plus term identically zero at equality. The minus ray retains \(e^{-4wL}\le e^{-2L}\), and \(1+w\le3\). These cost \(256|a|\) and \(768|a|\) respectively. This explicitly controls the true primitive at and across the physical equality cusp.

**Lower, \(w>2\).** Use \(\beta=wb=w^2v,\ u=w^2L\). In the normalized \(w^2\mathcal A\), the radial measure factor is \(\beta^4/[\sqrt u(\beta+u)^5]\) and the ear is \(wD_w-[(\beta+u)/w]P_w\), with exact damping \(e^{-(1-1/w)^2(\beta+u)}\). Restrict \(1\le\beta,u\le2\) and \(1/3\le\theta\le2/3\) for the plus Gaussian. Here \(b\le1\), shape \(\ge e^{-4}/20\), radial factor \(\ge1/2048\), and damping \(\ge e^{-4}\). In fact \(w\bar H_{u/w^2}(\mu_+)\ge e^{-9}\) because \(d\ge2/9,\ \mu_+/w\le1\), and its prefactor \(\sqrt u/\sqrt{u/w^2+d}\ge1\). Thus the fair angular lower \(wD_w(0)\ge e^{-9}/6\) gives \(w^2\mathcal A(w,0)>1/(245760\cdot3^{17})\).

**Upper, \(w>2\).** The Gaussian mass gives \(w\bar H_{u/w^2}(\mu)\le\sqrt{u/d}\), so the derivative ear difference after angle integration is at most \(28|a|\sqrt u\) using \(\int d^{-1/2}d\theta=\pi<4\). Also \(|P_w|/w\le8|a|\). The shape bound is \(\le8\min(1,\sqrt\beta)\), damping \(\le e^{-(\beta+u)/4}\). In the derivative term use \(\beta^4/(\beta+u)^5\le1/\beta\), costing at most \(28\cdot8\cdot(2+4)\cdot4\,|a|=5376|a|\). For the primitive \(\beta^4/(\beta+u)^4\le1\), costing at most \(8\cdot8\cdot4\cdot4\,|a|=1024|a|\). Hence the asserted wide upper.

The rational inequalities imply positivity at every \(w\) for \(|a|\le10^{-21}\) (perturbation \(<10^{-17}\sigma(w)\)). Run `node MIXED_EAR_DN_ZERO_SOURCE_AND_GAUSSIAN_UNIFORM_SOURCE_INTERVAL_REPLAY.js` for the exact scalar bounds and normalization comparison. This interval proof concerns a single fixed Gaussian and the exact full primitive with its own source and rail phases. It makes no claim about Gaussian markers with arbitrary scale, or the optimal interval on this Gaussian.


## A demonstrated failure outside the small Gaussian source interval

The same fixed Gaussian cannot be uniformly positive throughout the physically admissible signed source range. At the explicit reflected source \(a=-1\) its true response is positive for sufficiently small observation \(w>0\) and negative for all sufficiently large \(w\), hence has at least one actual positive-ratio zero.

For the small end use the same normalized \((v,L)\) kernel and divide by \(w\). Its physical pin phase has \(\beta=w^2v\); the exact scalar pin formula yields \(\mathcal B_w(wv)/w\to (4/\sqrt\pi)E\sqrt X\,\sqrt v>0\) at fixed \(v>0\). Indeed the bare phase difference is \(O(w^2v^2)\), the first pin loss is the stated square-root term, and the folded covariance factors tend uniformly to one at fixed \(v\); the scalar loss is nonnegative so the uniform phase factors dominate its error. The same \(4(v+\sqrt v)\) and Gaussian ear bounds used above give absolute domination relative to the original radial factor. At \(w=0\) in this leading integrand \(\mu_\pm=1-\theta\ge0\), \(D_0>0\), and \(P_0=2a\int F_\theta^3\bar h_L(1-\theta)d\theta<0\) at \(a=-1\). Its full leading coefficient is therefore strictly positive.

For the far end the signed leading quartic of MIXED_EAR_DN_CLOSED_FAR_SOURCE_AND_CORRECTION.md still applies to this Gaussian, even without compact support. Only its first correction was stated for compact support. For the leading term, write the scaled Gaussian derivative and primitive as threshold averages against the fixed \(H(p)dp\); their integrand limits at fixed interior angle, \((\beta,u,p)\) are unchanged for each finite \(p\). The derivative integrand is bounded by \(C\sqrt{u/d}\) before the threshold average and the primitive step by 1; thus finite mass alone supplies threshold domination. The identical scaled radial/angular envelope from the large-width bound above supplies the outer domination. At reflected magnitude \(b=1\) the exact integer far polynomial has value \(-57735\), so its leading coefficient is strictly negative. Continuity away from equality follows by direct Gaussian radial domination. For the plus primitive near equality put \(\delta=1-w\), and use \(|\delta|e^{-\delta^2(v+L)}\le\min(1,L^{-1/2})\). For \(L\le1\) integrate \(L^{-1/2}\). For \(L\ge1\),
\[
\int_1^\infty L^{-1}\min(1,(v/L)^4)\,dL\le\log_+v+\tfrac14 .
\]
This times the uniform middle shape bound is integrable in \(v\). The plus primitive therefore converges to zero by dominated convergence, and the derivative and minus primitive use their previous uniform integrable majorants. Hence the opposed genuine endpoint signs force an actual observed zero at this fixed source. This does not give its count or imply the tiny certified uniform interval is close to optimal.


## Stronger uniform interval by a native radial parallelogram

The explicit symmetric Gaussian interval improves to
\[
|a|\le10^{-10},\qquad xF_H(w;a)>0\quad\text{for every }w>0 .
\]
Keep the same rigorous perturbation constants \(8704,1696,6400\) from the preceding proof. The only change is a sharper lower bound in native radial coordinates, combining the pin's exact \(e^{-2b}\) factor with the radial damping before bounding. Because the bare folded phase comparison is independently positive and \(\cosh(2bc_M)\ge1\), the true shape satisfies \(\mathcal B_w(b)\ge e^{-2b}\min(1,\sqrt\beta)/20\), \(\beta=wb\).

For \(w\le2\), use the rectangular native box \(t=v+L\in[1/4,1/2]\), \(R=L/t\in[1/8,1/4]\). The \(t\)-weight integrates over this box to \(>\!2/5\), because \(\int_{1/4}^{1/2}t^{-1/2}dt=\sqrt2-1\). The \(R\)-weight integrates to \(>\!9/100\): use \((1-R)^4\ge(3/4)^4\), \(\int_{1/8}^{1/4}R^{-1/2}dR=1-1/\sqrt2>2/7\). Since \(v=t(1-R)\ge3/16\), the pin lower \(\min(1,w\sqrt v)/20\) is \(>(1/50)\min(w,1)\). Combined shape and radial damping is \(e^{-(w^2+1-2wR)t}\), with negative exponent magnitude at most \(9/4\). Restrict the plus Gaussian derivative to \(\theta\in[1/4,3/4]\). Then \(L\in[1/32,1/8]\), \(d\in[3/16,1/4]\), \(\mu_+\le7/4\), so its Gaussian prefactor is at least \(1/3\), and exponent magnitude at most \(49/40\). The Gaussian fair angular measure is \(1/4\). The combined exponent is \(<7/2\), and \(e^{7/2}<35\) (use \(e<11/4\) and \(\sqrt{11/4}<5/3\)). Thus the compact observation lower is
\[
\mathcal A(w,0)>\frac25\frac9{100}\frac1{50}\frac1{12}\frac1{35}\min(w,1)
=\frac3{1750000}\min(w,1).
\]

For \(w>2\) use the same native ratios but now with \(t_*=\beta+u\in[1/4,1/2]\), \(R=u/t_*\in[1/8,1/4]\), in the earlier wide formula for \(w^2\mathcal A\). The same \(t_*,R\) weight bounds apply. Now \(\beta\ge3/16\), giving the pin lower \(>1/50\). The combined damping is \(e^{-(1+w^{-2})t_*+2u/w}\), with negative exponent magnitude at most \(5/8\). On the same angular interval \(\mu_+/w\le7/8\), \(u\in[1/32,1/8]\); the scaled Gaussian prefactor \(\sqrt u/\sqrt{u/w^2+d}\) is at least \(1/3\) and its exponent magnitude is at most \(49/96\). Together the exponent is \(<5/4\), with \(e^{5/4}<4\). Hence \(w^2\mathcal A(w,0)>3/200000\).

The three lower coefficients are therefore \(3/1750000,\ 3/3500000,\ 3/200000\) for the respective comparison scales \(w,1,w^{-2}\). Each strictly beats its earlier perturbation coefficient times \(10^{-10}\). Run `node MIXED_EAR_DN_GAUSSIAN_STRONGER_UNIFORM_SOURCE_INTERVAL_REPLAY.js` for the rational box and perturbation guards. This is another deliberately conservative interval, not a claim that all intermediate sources up to the reflected far threshold are zero-free.
