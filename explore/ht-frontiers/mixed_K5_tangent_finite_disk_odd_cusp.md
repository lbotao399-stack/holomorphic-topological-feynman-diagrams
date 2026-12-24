# Equal tangent disks: exact first integrated odd finite angular cusp

Canonical mixed \(K_5\). Let \(A(T,d)=D(T,d)+C(T,d)\log T\) denote the **finite** part of the true moved angular deficit after the logarithm in local common scale has been subtracted. The branch of \(\log T\) is real on the physical positive ray. Consider only the equal Euclidean unit tangent disks:
\[
 {\cal A}_{\rm disk}(\delta)=
 \int_{\mathbb D^2} A(\delta T_0,\delta d_0)\,d^2X\,d^2Y,\quad
 T_0=|X|+|Y|,\quad d_0=|X-Y|.
\]
No hyperbolic volume, site profiles, or full-period shape integral is included.

Let \(\delta=(i\pi/2)(1-z)\), \(z\downarrow0\). The rigorous incoming-axis conclusion is
\[
 \boxed{\operatorname{Im}{\cal A}_{\rm disk}\big((i\pi/2)(1-z)\big)
     =P_3(z)-\frac{512\sqrt 2\,\pi^2\log\pi}{105}z^{7/2}
                     +o(z^{7/2}),}
\]
where \(P_3\) is an ordinary real cubic Taylor polynomial (not evaluated here).
Consequently the odd tangent finite angular part and the complete tangent finite angular function both have sharp radius \(\pi/2\). The conclusion does not determine a first cusp of the even finite part.

## 1. Uniform two-gap corner model on the incoming side

Write \(\alpha=(\pi/2)(1-z)\), \(t=\alpha T_0\), \(t_d=\alpha d_0\), and the two small nonnegative gaps
\[
 p=\pi-t,\qquad q=\pi-t_d,\qquad x=q-p .
\]
The corner is \(p,q\to0\), i.e. near diameter pairs in the two disks with \(0\le p\le q\). Denote the imaginary part of the exact odd moved logarithm at \(T=it,d=it_d\) by \(O_i\), so the odd multiplier is \(iO_i\). Its uniform leading joint expansion is
\[
 O_i=\frac1\pi\left[p\log(8/q)
         +\sqrt{q^2-p^2}\arccos(p/q)\right]
                +O(q^3(1+|\log q|)).
\]
A proof with uniform complex remainder is given below. Define
\[
 H(p,x)=p\log\frac1{p+x}
          +2\sqrt{x(2p+x)}\arctan\sqrt{\frac{x}{2p+x}}.
\]
The second term is equivalently \(2x\int_0^1(2p+x)/(2p+x(1+\ell^2))\,d\ell\), which avoids branch ambiguities when used in the small complex sector.
The exact even moved logarithm on the imaginary segment is real and equals
\(2Q(\sin^2(t_d/2))/\pi=2/\pi+O(q^2(1+|\log q|))\).
For the actual angular deficit, \(1-m=-2iq+O(q^2)\),
\(1-n=-i(p+q)+O(q^2)\), so the angular direction in its local integral is now \(2q/(p+q)\in[1,2]\), not the original small real-distance interval \([0,1]\). The convergent one-log split for that integral extends to a fixed complex neighborhood of \([1,2]\) (its inner square root has positive real parameter; the binomial growth in the outer sum remains uniformly geometric). The selected branch near the incoming corner gives
\[
 D_{\rm R}=\frac p2\log\frac1{p+q}
           +(p+q)F(2q/(p+q))+ i\pi p/4
         +O(q^2(1+|\log q|)).
\]
Here the same elementary finite function \(F\) is continued to \([1,2]\); its only nonreal-looking term is \(-r\operatorname{atanh}r\) with \(r=i\sqrt{\lambda-1}\), equal to \(+\sqrt{\lambda-1}\arctan\sqrt{\lambda-1}\), hence real there.

Combining \(D+C\log(it)\), with \(\log(it)=\log(\pi-p)+i\pi/2\), gives on the real incoming side
\[
 \operatorname{Im}A(it,it_d)
   =1+\pi p/4+(\log\pi/\pi)\{p\log8+H(p,x)\}
                    +O(q^2(1+|\log q|)).
\]
For comparison the degree-one nonanalytic terms cancel from its real part: substituting the same \(F\) in
\(p\log(1/(p+q))/2+(p+q)F-\pi O_i/2\) cancels both all logs and the arccos factor, leaving \(-p-q/2\) to this order. Thus a simple pointwise generic-ray Darboux substitution is not the correct joint-corner explanation.

## 2. Complex collar needed to integrate the remainder

For fixed shape \((X,Y)\) near the diameter corner and real \(z_0>0\) small, these expansions hold as holomorphic expressions on \(|z-z_0|\le c q_0\), for one absolute small \(c>0\), where \(q_0=q(z_0)\). The real/imaginary boundary functions above are complexified by the corresponding holomorphic expression and its conjugate-reflected expression in \(z\). Although \(p\) may pass slightly below zero in the collar, \(q\) and \(q+p\) stay in a fixed narrow positive sector with sizes comparable to \(q_0\), and \(q-p=(\pi/2)(1-z)(T_0-d_0)\) stays in the same narrow sector or vanishes identically. This is why the radius is controlled by \(q_0\), rather than by the potentially smaller real \(p\).

For explicit verification of the less immediate odd-log expansion, put
\[
 A_0=\sin(p/2),\quad D_0=\sin(q/2),\quad
 X_0=\sqrt{1-A_0^2},\quad \Delta=\sqrt{D_0^2-A_0^2}.
\]
The exact previous odd integral, on the incoming imaginary side, becomes
\[
 O_i=\Delta+\frac{2X_0 A_0}{\pi}(J_0+J_1),
\]
where
\[
 J_0=\operatorname{arcosh}(1/D_0)
       -\frac{\Delta}{A_0}
           \arctan\frac{A_0\sqrt{1-D_0^2}}{\Delta},
 \quad
 J_1=\int_{D_0}^1
   \big((1-w^2)^{-1/2}-1\big)
      \frac{\sqrt{w^2-D_0^2}}{w^2-A_0^2}\,dw .
\]
Continuous endpoint limits are used at \(A_0=0\) or \(\Delta=0\).
The first integral is obtained by \(w=D_0\cosh u\), then \(\tanh u\) in the residual term. For the second, a fixed continuation chart is \(w=\sqrt{D_0^2+(1-D_0^2)v^2}\) with \(0\le v\le1\). Its transformed integrand is
\[
 (1-D_0^2)^{3/2}
 \frac{v^2}{w[\Delta^2+(1-D_0^2)v^2]}
 \left[(1-D_0^2)^{-1/2}(1-v^2)^{-1/2}-1\right].
\]
Here \(\Delta^2=\sin((q+p)/2)\sin((q-p)/2)\) is in a fixed positive sector (or zero), so \(|w|\gtrsim q_0+v\) and the denominator in square brackets outside the final factor is bounded below by a constant times \(v^2\). Split at \(v=Lq_0\) with fixed sufficiently large \(L\). The small interval contributes \(O(q_0^2)\) using the final numerator \(O(v^2+q_0^2)\). In the remainder expand in \(D_0^2/v^2\) and \(\Delta^2/v^2\); relative errors away from the numerator are \(O(q_0^2/v^2)\), and the numerator difference is \(O(q_0^2(1-v^2)^{-1/2})\). Subtracting the \(D_0=A_0=0\) kernel thus costs only \(O(q_0^2(1+|\log q_0|))\). Its exact integral is
\(\int_0^1[(1-v^2)^{-1/2}-1]dv/v=\log2\).
In \(J_0\) replace \(\operatorname{arcosh}(1/D_0)\) by \(\log(2/D_0)+O(D_0^2)\); replacing the square-root factor in its atan costs \(O(|A_0|q_0^2)\) after its exterior \(\Delta\) multiplication, by integrating the atan derivative in a sector. Combining this with \(X_0=1+O(q_0^2)\) yields the leading expression
\((2/\pi)[A_0\log(4/D_0)+\Delta\arccos(A_0/D_0)]\).
Replacing \(A_0,D_0\) by \(p/2,q/2\) costs \(O(q_0^3(1+|\log q_0|))\); for the arccos product this follows also from the rational integral representation of \(H\) above, whose first derivatives there are bounded. This proves the asserted joint odd-log approximation and its complex collar control.

For \(D_{\rm R}\) in that same collar the angular branch is the principal integral continued from \(\Re\delta>0\), since \(a=1-m,b=1-n\) stay near the negative imaginary sector, rather than crossing the negative-real denominator/root cuts in the \(u\)-integral. The small-\(b\) uniform decomposition extends to the indicated neighborhood of its local \(\lambda\) interval, so its remainder is bounded by \(C q_0^2(1+|\log q_0|)\). These arguments justify the same bound for the full complexified imaginary-fin\-ite remainder above. Hence its fourth derivative in \(z\), by Cauchy on the \(c q_0\) disk, is bounded by \(C' q_0^{-2}(1+|\log q_0|)\).

## 3. Integrated leading fourth derivative and exact constant

Near the corner use radial deficits \(u=1-|X|\), \(v=1-|Y|\) and relative angular displacement \(w\) from \(\pi\). Then
\[
 p=\pi z+\tfrac\pi2(1-z)(u+v),\quad
 x=\tfrac\pi2(1-z)(T_0-d_0),\quad
 T_0-d_0=w^2/4+O(w^2(u+v+w^2)).
\]
Thus \(q_0\asymp z_0+u+v+w^2\). The shape density of \(u+v+w^2\) near zero is bounded by a constant times its \(3/2\) power, and the integrated fourth derivative of the preceding remainder stays bounded (the dominating shell integral is \(h^{-1/2}(1+|\log h|)\)). Away from the corner, the kernel is uniformly analytic around the first candidate point because \(T_0+d_0<4\) with a fixed gap. The linear analytic terms do not contribute to the fourth derivative.

From its rational formula,
\[
 \partial_p^4 H(p,x)
   =-\frac{2}{(p+x)^3}
         -96\int_0^1\frac{x}{[2p+x(1+\ell^2)]^4}\,d\ell .
\]
Every mixed derivative of total order four of \(H\) is \(O(q^{-3})\) on the same sector. Since \(p_z\to\pi\) at the corner and \(x_z=O(x)\), the terms involving \(x_z\) are bounded after integration by the same integrable \(q^{-2}\) shell estimate. The scale \(u=zU,\ v=zV,\ w=\sqrt z\,W\) leaves
\[
 P=p/z\longrightarrow\pi(1+(U+V)/2),\qquad
 X=x/z\longrightarrow\pi W^2/8 .
\]
The scaled leading derivative is dominated by \(C(1+U+V+W^2)^{-3}\), integrable over \(U,V\ge0,W\in\mathbb R\). The radial Jacobians tend to one, and the common absolute angle contributes \(2\pi\). Both pieces of the model integral have the same exact value:
\[
 \int_{U,V\ge0;\,W\in\mathbb R}\frac{2\,dU\,dV\,dW}{(P+X)^3}
  =\frac{8\sqrt2}{\pi^2},
 \quad
 \int_{U,V\ge0;\,W\in\mathbb R}
     96\int_0^1\frac{X\,d\ell}{[2P+X(1+\ell^2)]^4}
                  dU\,dV\,dW
  =\frac{8\sqrt2}{\pi^2}.
\]
For the first use \(S=U+V\) with density \(S\,dS\), then
\(\int_0^\infty S(A+S/2)^{-3}dS=2/A\).
For the second use \(\int_0^\infty S(A+S)^{-4}dS=1/(6A^2)\), then the elementary even integral of \(W^2/(2+cW^2)^2\), and finally
\(\int_0^1(1+\ell^2)^{-3/2}d\ell=1/\sqrt2\).
After multiplying by \(p_z^4\to\pi^4\), \(2\pi\) and \(\log\pi/\pi\), the fourth derivative is
\[
 -32\sqrt2\,\pi^2\log\pi\,z^{-1/2}+o(z^{-1/2}).
\]
Its singularity is integrable, so integrating four times gives the cubic polynomial and coefficient in the displayed result (fourth derivative of \(z^{7/2}\) is \((105/16)z^{-1/2}\)).

## Radius statement and limitations

There are no nearer fixed-shape singularities: the proved ray radius evaluated at actual \(T_0,d_0\) gives the first candidate \(|\delta|=2\pi/(T_0+d_0)\ge\pi/2\). Uniform boundedness on compact subdisks follows by contour continuation away from parameter collisions, uniformly for compact shape directions. At \(T_0\to0\) use the earlier uniform small-angle majorant. The apparent fixed degeneracies \(\kappa=0,1\) cause no failure of uniform bounds there: near \(\kappa=0\) the small branch point may be grouped with the integrable endpoint, where its square-root local integral is uniformly bounded, while near \(\kappa=1\) the pole/branch pair can be deformed together in a common small disk away from that endpoint. Closed residue contours avoid the two whole clusters; the remaining relative path for \(J\) is locally fixed away from them. Along any compact continuation path in the subdisk, finitely many such charts give the uniform bounds and the origin log is canceled by the finite-part definition. Thus the shape integral is holomorphic inside the disk. The nonzero incoming imaginary cusp gives its sharp outer obstruction and specifically the odd one; there is no assertion that the even finite integrated radius is also \(\pi/2\). In particular the simultaneous \(\kappa\to1\), radius-to-boundary transition was treated by the joint two-gap model, not by interchanging a nonuniform fixed-ray Darboux law with shape integration.

