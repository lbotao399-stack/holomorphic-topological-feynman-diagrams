# Sharp even finite tangent equal-disk cusp: the log π multiplier

Canonical mixed \(K_5\), the true angular finite part \(A=D+C\log T\) after the canonical moving exponential. Define the same Euclidean tangent equal-disk integral
\[
 {\cal A}_{\rm disk}(\delta)
 =\int_{\mathbb D^2}A(\delta T_0,\delta d_0)\,d^2X\,d^2Y,\quad
 T_0=|X|+|Y|,\ d_0=|X-Y| .
\]
Its even part is \(({\cal A}_{\rm disk}(\delta)+{\cal A}_{\rm disk}(-\delta))/2\), real on the incoming imaginary axis. This note establishes its first integrated cusp and the sharp Taylor radius. No hyperbolic weights, site profile, or complete physical period is included.

Let \(\delta=(i\pi/2)(1-z)\), \(z\downarrow0\). The precise claim is
\[
 \boxed{\operatorname{Re}{\cal A}_{\rm disk}((i\pi/2)(1-z))
       =P_4(z)+\frac{2^{17/2}\pi^3\log\pi}{945}\,z^{9/2}
                         +o(z^{9/2}),}
\]
where \(P_4\) is the regular degree-four Taylor polynomial (not evaluated). In particular its sharp Taylor radius is \(\pi/2\), despite cancellation of the generic fixed-ray first cusp in the even part. The joint approach to the saturated near-diameter corner creates this different integrated obstruction.

## 1. Exact identification of the first nonanalytic even corner term

Write \(\alpha=(\pi/2)(1-z)\), \(t=\alpha T_0\), \(t_d=\alpha d_0\), and the gaps
\(p=\pi-t,\ q=\pi-t_d\). In the incoming real corner \(0\le p\le q\ll1\).
Put \(T_s=-ip,\ d_s=-iq\), so the local \(a,b\) for this small complex pair are exactly the incoming \(a,b\) at \(T=it,d=it_d\): \(m=e^{2iq}, n=e^{i(p+q)}\). The principal angular integral is the same. The canonical moving factors differ by exactly \(i\), hence
\[
 D_{\rm R}(it,it_d)=i D_{\rm small}(T_s,d_s)
\]
as angular values on the incoming branch. This equality does not identify the two different finite-log subtractions; here it is used only for the actual deficit \(D\).

The previously verified moved expansion through the finite quadratic term is valid on this small complex sector:
\[
 D_{\rm small}=
 \tfrac12 T_s\log(1/L_s)+L_s F(\lambda)
  -\tfrac18 d_s^2\log(1/L_s)+L_s^2\Phi(\lambda)
       +O(L_s^3(1+|\log L_s|)),
\quad L_s=T_s+d_s,\quad \lambda=\frac{2d_s}{L_s}.
\]
The functions \(F,\Phi\), obtained by the explicit regularized angular integrals, continue analytically to a neighborhood of the real interval \(1\le\lambda=2q/(p+q)\le2\). This extension follows directly from the same positive-sector split and matched residual estimates: on this compact interval and a small complex neighborhood the inner \(\sqrt{w+\lambda}\) remains in its analytic branch; outer coefficient geometric estimates are uniform after taking the fixed split factor larger than \(|\lambda|\); all residuals and their parameter derivatives are uniformly bounded at this strictly positive range. The elementary formulas also make both \(F,\Phi\) real there. The small complex \(b\) argument lies near \(-\pi/2\), so the principal branch is connected without crossing the negative-real denominator/root cuts in the angular variable. The physical cone condition was used in the previous notes for real positivity and uniform bounds down to \(\lambda=0\), not as an algebraic restriction on these analytically continued coefficient identities.

Since \(L_s=-i(p+q)\), the logarithm is \(\log(1/(p+q))+i\pi/2\). It follows exactly that
\[
 \Re D_{\rm R}
 =\frac p2\log\frac1{p+q}+(p+q)F(2q/(p+q))
                   -\frac{\pi q^2}{16}+O(q^3(1+|\log q|)).
\]
In particular the quadratic \(\Phi\) part is purely imaginary, and the quadratic angular log contributes only the analytic term displayed.

On this imaginary approach write \(C=C_{\rm e}+iO_i\). The rigorously controlled odd-log corner expansion gives
\[
 O_i=\frac1\pi[p\log(8/q)+\sqrt{q^2-p^2}\arccos(p/q)]
                    +O(q^3(1+|\log q|)),
\]
with no degree-two term. The true even-log function is explicit:
\[
 C_{\rm e}=\frac2\pi Q(1-\sin^2(q/2))
     =\text{analytic in }q
           +\frac{q^2}{4\pi}\log q+O(q^4|\log q|).
\]
Since \(\log(it)=\log(\pi-p)+i\pi/2\), the real part of \(A\) is \(\Re D_{\rm R}+C_{\rm e}\log(\pi-p)-(\pi/2)O_i\). At degree one all mixed singularities cancel:
\[
 \frac p2\log\frac1{p+q}+(p+q)F(2q/(p+q))
       -\frac12[p\log(8/q)+\sqrt{q^2-p^2}\arccos(p/q)]
      =-p-\frac q2 .
\]
For a direct check, put \(h=\sqrt{(q-p)/(q+p)}\) in the elementary \(F\) formula. Its \(-r\operatorname{atanh}r\) term with \(r=ih\) becomes \(h\arctan h\) and cancels the arccos contribution. The logs combine using \(\lambda=2q/(p+q)\) and cancel as well. All the quantities admit the same continuous limit at \(p=q\).

Thus, after a polynomial through total degree two in the gaps \(p,q\), the **only** degree-two nonanalytic term of the true even finite function is
\[
 \frac{\log\pi}{4\pi}\,q^2\log q ,
\]
with remainder \(O(q^3(1+|\log q|))\). This is distinct from the odd joint corner model: here to leading singular order the even finite part is simply \(\log\pi\) times the even logarithmic multiplier.

## 2. Uniform remainder and relative integration

For rigor the expansions above hold in the same holomorphic collar as in the odd finite disk proof. At real \(z_0>0\) small, continue \(z\) with \(|z-z_0|\le c q_0\), \(q_0=q(z_0)\). Both \(q,p+q\) stay in a common narrow positive sector with norm comparable to \(q_0\), and \(q-p\) is a fixed nonnegative shape factor times \(1-z\). Therefore the angular residual analytic bounds above, and the proven exact odd \(J_0,J_1\) contour estimate, hold uniformly on that collar. Real parts are complexified by the holomorphic expression and its conjugate-reflected expression, so their remainder has the same bound on the collar. In particular its fifth \(z\) derivative is \(O(q_0^{-2}(1+|\log q_0|))\) by Cauchy.

Near the diameter corner, set \(u=1-|X|,\ v=1-|Y|\), and let \(w\) be the displacement of their relative angle from \(\pi\). Then
\[
 q=\pi z+\tfrac\pi2(1-z)(u+v)
                  +\tfrac\pi8(1-z)w^2
                  +O(w^2(u+v+w^2)).
\]
The actual variable \(q=\pi-(\pi/2)(1-z)d_0\) is affine in \(z\) for each shape, and \(q_z\to\pi\) at the corner. The shape measure is
\(2\pi(1-u)(1-v)\,du\,dv\,dw\). Its shell density for \(u+v+w^2\) is bounded by a constant times \(h^{3/2}\); thus the fifth derivative of the remainder has uniformly bounded integral, including \(z_0\to0\), via integrability of \(h^{-1/2}(1+|\log h|)\). Away from the diameter corner, the earlier noncolliding-shape continuation provides a uniform analytic gap around the candidate point, so that its contribution has bounded fifth derivative as well. An angular-gap polynomial through degree two evaluated at affine \(p,q\) contributes no fifth derivative. Thus only the \(q^2\log q\) term above determines the leading integrated cusp.

Since \(\frac{d^5}{dq^5}(q^2\log q)=4/q^3\), rescale \(u=zU,\ v=zV,\ w=\sqrt z W\) in that fifth derivative. The limiting integral is explicit:
\[
 \int_{U,V\ge0,\ W\in\mathbb R}
       \frac{dU\,dV\,dW}
       {[\pi(1+(U+V)/2+W^2/8)]^3}
   =\frac{4\sqrt2}{\pi^2}.
\]
Use \(S=U+V\) with density \(S\,dS\), then the elementary rational \(W\) integral. The integrable dominating kernel is a constant times \((1+U+V+W^2)^{-3}\). The prefactors \(q_z^5\to\pi^5\), the angular \(2\pi\), and \(4(\log\pi)/(4\pi)\), give
\[
 \frac{d^5}{dz^5}\Re{\cal A}_{\rm disk}((i\pi/2)(1-z))
    =8\sqrt2\pi^3\log\pi\,z^{-1/2}+o(z^{-1/2}).
\]
Integrating five times gives the boxed even finite cusp (the fifth derivative of \(z^{9/2}\) is \((945/32)z^{-1/2}\)). This exact coefficient is \(\log\pi\) times the independent tangent even angular-log cusp coefficient, as required by the corner identification.

The earlier finite disk proof gives holomorphic angular integration on \(|\delta|<\pi/2\) uniformly over shapes (including the repeated-site limits via clustered contours). The nonzero incoming even singularity now proves this radius is sharp for the integrated even part as well. No outgoing slit continuation or full Taylor coefficient transfer for this integrated even finite function is asserted here; the incoming cusp and radius are sufficient and avoid any extrapolation from a measure-zero fixed ray.

