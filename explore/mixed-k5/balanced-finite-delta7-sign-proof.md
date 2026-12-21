# Certified negative finite δ⁷ term at the canonical balanced radius

This proves the sign of the local finite \(\delta^7\) coefficient of the actual hyperbolic, moving- and site-weighted centered collision tube. It applies to both disk label orderings when the smaller-to-larger radius ratio \(\rho\ge17/20\), in particular to the exact balanced radius where the \(\delta^7\log(1/\delta)\) coefficient vanishes. It does not estimate the physical complement of the tube or modify the complete-period enclosure.

## 1. Elementary flat finite shape function

The local formula from the established balanced finite-part expansion is the sum \(\Gamma+{\cal X}+{\cal W}_2 U\). For its flat moving-plus-angular part, let \(T\) be the two center lengths summed, \(d\) the cross distance, \(L=T+d\), and \(\lambda=2d/L\). The exact simplification is
\[
 \Gamma(T,d)=L^3K(\lambda)-\frac{T(3d^2+2T^2)}{96}\log L .
\]
Writing \(x=\sqrt{1-\lambda}\), set \(Q=5x^4-2x^2+5\) and
\(P=5x^4+2x^3+2x^2+2x+5\). Then
\[
 768K=4(1+x^2)Q\log2-16x(1+x^4)\log(1+x)
 -(1-x)^2P\log(1-x^2)-(x^6+15x^4+51x^2+53).
\]
All endpoint products are continuous. In particular \(K(0)=\log2/24-5/32\) and \(K(1)=5\log2/192-53/768\).

An explicit algebra check from the regularized integral makes the simplification reproducible. Use \(a=\lambda\), \(h_1=-a^2(a+2)/16\), \(H=\operatorname{atanh}\sqrt{1-a}/\sqrt{1-a}\). The residual finite scalar \(D_a\) in the prior proof equals
\[
 \frac{5a^3}{96}+\frac{3a^2}{16}-\frac a2
  +(-h_1+(a-2)/2)\log a +(2h_1-a+2)\log2-2(1-a)H .
\]
To check this, set \(q=\sqrt{1+ax}\) in \(\int H_a(x)dx/x^2\), cut off at a positive \(x=\eta\), and use the decomposition of
\(a^4q/[(q-1)^2(q+1)^4(q^2+a-1)]\) into
\[
 -\frac{a^3}{4(q+1)^4}+\frac{a^3}{16(q-1)^2}
 -\frac{a^2(a+2)}{16(q-1)}
 -\frac{a^2}{2(q+1)^3}+\frac{a(a^2+4a-16)}{16(q+1)^2}
 -\frac{(a-2)q+2(1-a)}{q^2+a-1}
 +\frac{a^3+2a^2+16a-32}{16(q+1)}.
\]
At the lower endpoint \(q-1=a\eta/(q+1)\), subtract \(h_0(\eta^{-1}-1)-h_1\log\eta\) to obtain \(D_a\). In the \(\epsilon=zL\) Taylor variable define
\(v=a(1-a)/2,\ w=a(1-a)(1-2a)/12,\ j=1-a/4,\ c=1-a/2\), and \(p_2=1/2-3a/8+a^2/32\).
The finite cubic coefficient after splitting the \(\log(1/\epsilon)\) term is
\[
 K=F'w+F''v^2/2-F'v/2+F/6+G'v-G+H_3+p_2/2-c/48
             -j(F'v-F/2+G+c/4)+j^2F/2.
\]
Insert the proved elementary \(F\), rational residual \(B_a\) for \(G\), and the displayed \(D_a\) for \(H_3\). Collecting coefficients gives
\[
 K=\frac{(a-1)(a^2-2a+2)}{48}H
  -\frac{(a-2)(5a^2-8a+8)}{192}\log2
  +\frac{(a-2)(5a^2-8a+8)}{768}\log a
  +\frac{a^3-18a^2+84a-120}{768}.
\]
Writing \(a=1-x^2\) and \(H=[\log(1+x)-\frac12\log a]/x\) gives the displayed stable expression for \(K\). All these identities agree in the continuous limiting cases.

## 2. Exact radial integration and favorable sign reductions

Split the tangent disks by which radius is greater. Write \(r\) for the greater radius, \(t\in[0,1]\) for the smaller/greater ratio, and \(c_\theta=\cos\theta\) for their relative angle. The physical radii are \(rY,rV\), where \((Y,V)=(1,t)\) or \((t,1)\) according to which site is greater. Put
\[
 T_0=1+t,\quad d_0=\sqrt{(1-t)^2+2t(1-c_\theta)},\quad e=T_0+d_0,
 \quad a=2d_0/e,\quad x=\sqrt{1-a}.
\]
The radial upper endpoint \(R\) is \(\rho\) if the greater radius belongs to the smaller disk, and otherwise \(\min(1,\rho/t)\). Thus \(17/20\le R\le1\), \(2\le e\le4\). Exact integration of the shared \(r^6dr\) factor replaces \(\log(re)\) by
\(L_*=\log(eR)-1/7\), and multiplies the remaining coefficient by \(R^7/7\). Uniformly
\(0<L_*<5/4\), from the elementary inequalities
\(\log(17/10)\ge14/27>1/7\) and \(\log4<1.388\).

The finite integrand after that radial change, before its positive measure \(2\pi t R^7\,dt\,d\theta/7\), is
\[
 e^3K
 -\frac{T_0(3d_0^2+2T_0^2)}{96}L_*
 +{\cal X}_0+W\{eF-T_0L_*/2\},
 \qquad W=\frac{-835Y^2+29V^2+798t c_\theta}{2352}.
\]
The cross-distance curvature term \({\cal X}_0\le0\) by the fixed-\(T\) derivative formula, and the displayed logarithmic moving term is also nonpositive. The bracket multiplying \(W\) is negative, since \(F\le\log2-3/4<0\). Thus an upper bound for the entire integrand is
\[
 e^3 K_{\rm up}+\max(-W,0)(-eF_{\rm lo}+5T_0/8).
\]

For the exact rational upper and lower functions, set \(v=x/(2+x)\) and
\[
 L_-=2(v+v^3/3),\qquad L_+=L_-+\frac{2v^5}{5(1-v^2)} .
\]
These enclose \(\log(1+x)\) by the positive atanh series. With the checked rational \(.693<\log2<.694\), use
\[
\begin{split}
 K_{\rm up}
 &=\{4(1+x^2)Q(.694)-16x(1+x^4)L_-+
      x^2(1-x)P/(1+x)-(x^6+15x^4+51x^2+53)\}/768,\\
 F_{\rm lo}&=(1+x^2)(.693)-(3+x^2)/4-xL_+ .
\end{split}
\]
The inequality for \(K\) uses
\((1-x)^2[-\log(1-x^2)]\le x^2(1-x)/(1+x)\), including the endpoint by continuity; the lower \(F\) drops its nonnegative last logarithmic correction. In particular \(K\le-13/256\) analytically even without the cover, by using \(P\le16,\ \log2<.7\) and dropping its negative \(\log(1+x)\) term. For term-by-term signs, the \(y\)-diagonal site contribution is positive and the \(u\)-diagonal site contribution negative after radial integration; the cross-gradient contribution is nonnegative by angular reversed-distance monotonicity of \(U\), whose fixed-\(T\) derivative is \(-(T-d)R(a)/(2L)\le0\). Neither positive term is silently omitted in the final upper.

## 3. Exact directed finite cover and sign certificate

The companion Python replay bounds the rational expression in the last upper on the full box \((t,c_\theta)\in[0,1]\times[-1,1]\) for each label ordering separately. It uses integer intervals with scale \(10^{12}\); every product and reciprocal is rounded outwards by mathematical floor/ceiling, and every square root uses integer square root and upward correction. The only clamp is the verified geometric fact \(0\le a=2d_0/e\le1\). Dyadic/bisected children cover the parent including exact boundaries. There is no sampled quadrature, no generic transcendental floating point, and no interpolated bound. The exact rational log2 brackets are checked by its positive atanh series.

The replay certifies every leaf upper is at most \(-1/50\). Observed exact output:
larger \(y\), 268 leaves, depth 10, max scaled upper \(-20012341609\);
larger \(u\), 41 leaves, depth 8, max scaled upper \(-49328186891\).
Thus the exact finite local coefficient after dividing by \(128\sqrt\pi I_0\) obeys
\[
 C_7^{\rm fin}\le
  -\frac1{50}\frac{4\pi^2}{7}
       \sum_{\rm two\ sectors}\int_0^1 tR^7dt
 \le-\frac{2\pi^2\rho^7}{175}<0 .
\]
At the exact balanced radius the preceding \(\delta^7\log\) coefficient is zero, so this proves the surviving finite \(\delta^7\) term is strictly negative, while leaving all lower-order and overall period claims unchanged.

Replay: ht_mixed_K5_balanced_finite_delta7_sign_replay_20261221.py, SHA-256
5972ad626b275a08bb2ebaf713cd94a3354671522a367f9e8c913cd3ce184ff7.

