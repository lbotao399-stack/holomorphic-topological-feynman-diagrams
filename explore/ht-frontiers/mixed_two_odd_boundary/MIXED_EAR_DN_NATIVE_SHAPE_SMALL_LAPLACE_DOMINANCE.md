# Exact near-zero Laplace active dominance of the native old shape

Keep the exact active fair rate \(r=4Q\) or \(4(1-Q)\) and mixed fair rate \(v=4V\) or \(4(1-V)\), with the normalized original native laws. For every \(0<t\le1/10\) and every hypothetical nonnegative added mixed pin rate \(u\) (with any native correlation),
\[
E_A(t+r)^{-5}>E_M(t+v)^{-5}\ge
E_M[(t+v+u)^{-5}-10u(t+v+u)^{-6}].
\]
This gives a rigorous signed near-head contribution in the physical finite-ratio Laplace integral. It is neither a pointwise original shape sign before the Laplace transform nor a claim at arbitrary Laplace scale.

Use [the independent tilt coordinates](MIXED_EAR_DN_OLD_SHAPE_UNITY_TILT_FACTORIZATION.md), \(V=YU,\ U\) conditional uniform on \([U_L,H]\) with \(H=(1-j)p+j\), and independent \(Y\sim{\rm Beta}(7/2,3/2)\); the native measure is obtained by multiplying the tilted one by \(2U\). The conditional law \(U\) stochastically dominates the uniform law on \([0,H]\). Thus for \(z>0\), \(E_{\rm tilt}[U\,1_{U\le z/Y}\mid p,q,j,Y]\le z^2/(Y^2H)\), using both \(U\le z/Y\) on the event and the uniform upper bound for its probability. Convexity of the reciprocal gives \(E(1/H)\le E[(1-j)/p+j]=7/5\), using \(Ep^{-1}=2\) and \(Ej=3/5\). Since \(EY^{-2}=16/5\), the left fair CDF contribution obeys
\[
\tfrac12\Pr_N(4V\le x)\le \frac{7}{25}x^2.
\]
For the other fair ray let \(z=x/4\). For fixed \(p,q,j\), the affine slope \(H-U_L=p+jq(1-p)\ge p\), so \(\Pr_N(U\ge1-z)\le 2z E(1/p)=4z\). Independently \(V\ge1-z\) also requires \(Y\ge1-z\), whose probability is at most \(2 z^{3/2}/[3B(3/2,7/2)]\). Thus this fair CDF contributes at most a constant times the five-halves power; in exact form the coefficient is \(1/[24B(3/2,7/2)]\) multiplying \(x^{5/2}\), below \(7/20\) because \(B(3/2,7/2)=5\pi/128\). Beyond \(x=4\) the same coarse total bound trivially exceeds one. Hence the complete mixed fair CDF is bounded by \((7/25)x^2+(7/20)x^{5/2}\) for all \(x>0\).

Integrate that CDF against \(5(t+x)^{-6}\); the two elementary Beta bounds give
\[
E_M(t+v)^{-5}\le(7/150)t^{-3}+(21\pi/1024)t^{-5/2}.
\]
For the active fair rate in \(0<x\le1\), use just its \(4Q\) half. Its density dominates
\[
\frac{x^{1/2}(3/4)^3}{16B(3/2,7/2)}>\frac{21}{100}x^{1/2}.
\]
Consequently \(t^{7/2} E_A(t+r)^{-5}\) is at least \((21/100)\int_0^{1/t}s^{1/2}(1+s)^{-5}ds\). For \(t\le1/10\) this is greater than \((21/100)(B(3/2,7/2)-(2/7)10^{-7/2})>.025\). The corresponding scaled mixed upper is at most \((7/150)\sqrt{1/10}+(21\pi/1024)/10<.022\). These strict margins follow with elementary bounds on \(\pi,\sqrt{10}\). Finally the correlated Wick term is bounded above pointwise by the unpinned mixed inverse fifth because \(u\ge0\), regardless of \(V,z\) dependence. This proves the comparison.
