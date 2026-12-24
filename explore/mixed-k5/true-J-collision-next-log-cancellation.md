# Signed next collision logarithm and an exact physical cancellation

Canonical mixed \(K_5\), at the true elliptic factor \(J\). This result is local to a centered collision tube. In particular it does not compute the overall mixed physical period.

### Uniform second logarithm of the angular deficit

Use \(T=h_{xy}+h_{xu}\), \(d=h_{yu}\), \(L=T+d\); \(0\le d\le T\).
Set \(a=1-e^{-2d}\), \(b=1-e^{-L}\), \(\lambda=a/b\in[0,1]\), and \(c_\lambda=1-\lambda/2\). In the accepted representation of the true angular deficit, subtract \(c_\lambda\) times the elementary \(\lambda=0\) branch:
\[
 \frac{1-J}{b}
 =c_\lambda\left(\frac{\operatorname{atanh}\sqrt{1-b}}{(1-b)^{3/2}}
                   -\frac1{1-b}\right)
  +\frac12\int_0^\infty\frac{g_\lambda(x)}{x^2}(1+b/x)^{-3/2}\,dx ,
\]
where
\(g_\lambda=(1+\lambda x/2-\sqrt{1+\lambda x})/(1+x)\).
Rationalization gives
\[
 \frac{g_\lambda(x)}{x^2}
   =\frac{\lambda^2}{2(1+\sqrt{1+\lambda x})^2(1+x)}
   =\frac{\lambda^2}{8}+O(x)\quad (0\le x\le1)
\]
uniformly in \(\lambda\). Subtract the same integral with the kernel factor replaced by 1. On \(x\le b\) the difference contributes \(O(b)\); on \(x\ge1\) use \(|(1+b/x)^{-3/2}-1|\le 3b/(2x)\) and \(g_\lambda/x^2\le1/[8(1+x)]\) to get \(O(b)\). On \(b\le x\le1\), replace that kernel difference by \(-3b/(2x)\), with error \(O((b/x)^2)\), and replace \(g_\lambda/x^2\) by \(\lambda^2/8\) with error \(O(x)\). Both replacements cost \(O(b)\); the explicit middle integral, including its factor \(1/2\), contributes \(-3\lambda^2 b\log(1/b)/32\).

The first elementary branch follows from \(\operatorname{atanh}\sqrt{1-b}=\frac12\log(1/b)+\log(1+\sqrt{1-b})\). Combining the two gives the true physical angular expansion
\[
 1-J=b\left[\tfrac12 c_\lambda\log(1/b)+F(\lambda)\right]
     +b^2\left[\tfrac34 c_\lambda-\tfrac{3}{32}\lambda^2\right]\log(1/b)
     +O(b^2)
\]
uniformly over the complete physical shape family. For example the elementary \(m=1\) branch agrees by direct logarithmic expansion. Now \(b=L-\frac12L^2+O(L^3)\), \(a=2d-2d^2+O(d^3)\), and the previously established Lipschitz bound on \(F\) gives \(bF(\lambda)=LF(2d/L)+O(L^2)\). Thus in actual distances,
\[
 \boxed{
 1-J=\frac T2\log(1/L)+L F(2d/L)
         +\left(\frac{T^2}{2}+\frac{Td}{4}-\frac{d^2}{8}\right)\log(1/L)
         +O(L^2). }
\]
The error is uniform even on the repeated-site directions. The displayed second-log coefficient is positive for \(T>0\) since \(0\le d\le T\).

### Signed coefficient in the physical centered tube

For comparison the bare equal-disk tube has a positive subleading
\(\delta^6\log(1/\delta)\) coefficient
\[
 P_{\rm disk}
 =\int_{\mathbb D^2}
    \left(\frac{T_0^2}{2}+\frac{T_0 d_0}{4}
                          -\frac{d_0^2}{8}\right)dA\,dB,\quad
 T_0=|A|+|B|,\quad d_0=|A-B|.
\]
It lies between \(17\pi^2/18\) and \(85\pi^2/72\) since \(d_0\in[0,T_0]\) and the exact moment of \(T_0^2\) is \(17\pi^2/9\).

The signed physical correction is different. In canonical physical normalization the positive variable kernel is \(128\sqrt\pi\,W_{\text{sites}}e^{-T-d/2}J\). Form the difference between replacing this \(J\) by one and keeping its true value. After multiplication of the angular deficit by the moving factor, the quadratic logarithm becomes exactly
\[
 \left[\frac{T^2}{2}+\frac{Td}{4}-\frac{d^2}{8}\right]
             -(T+d/2)\frac T2=-\frac{d^2}{8}.
\]
The site factors add no \(\delta^6\log\) contribution on the pair of centered disks: their first normal-coordinate variation relative to the diagonal profile is linear in \((A,B)\), whereas \(T_0,d_0\) and both tangent disks are invariant under \((A,B)\mapsto(-A,-B)\). The integrated linear variation therefore vanishes. The remainder of that site variation is \(O(\delta^2)\) relatively, uniformly in the center for this canonical hyperbolic case: the anchor log-Poisson functions have bounded gradient and Hessian (the unit Busemann identity \(\nabla^2\beta=g-d\beta\otimes d\beta\) follows in upper-half-plane coordinates for the anchor at infinity and by isometry for the others). These bounds are inherited by their fixed finite exponent products. The product area first varies at \(O(\delta^2)\); hyperbolic cross distances differ from their tangent versions relatively by \(O(\delta^2)\), so neither alters this subleading logarithm. Terms without the large logarithm from changing \(\log(1/L)\) into \(\log(1/\delta)\) enter only \(O(\delta^6)\) after the already identified finite \(\delta^5\) term.

Thus with \(I_0=\int W_{\rm sites}(x,x,x)dA_x\), the prior positive and finite diagonal profile mass, the complete centered equal-disk physical defect has expansion
\[
 128\sqrt\pi\,I_0
 \left[\frac{2\pi^2}{3}\delta^5\log(1/\delta)
       +C_{\rm disk}\delta^5
       -\frac{\pi^2}{8}\delta^6\log(1/\delta)+O(\delta^6)\right].
\]
Here the exact negative coefficient uses \(\int_{\mathbb D^2}|A-B|^2dA\,dB=\pi^2\), from centered disk first and second moments. The same argument extends to the prior unequal disks, producing normalized physical next-log coefficient
\(-\pi^2(1+\rho^2)/16\) inside the factor \(128\sqrt\pi I_0\rho^2\delta^6\log(1/\delta)\), with the uniform anisotropic error \(O(\rho^2\delta^6)\). This exact cancellation concerns replacing only the true \(J\) by one, with the same physical profiles and moving factors on both integrals. No statement is made about the complementary physical shape region.

