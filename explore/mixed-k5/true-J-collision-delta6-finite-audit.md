# Independent residual audit and the positive physical finite δ⁶ coefficient

This is the canonical centered equal-disk physical collision tube for the true angular factor \(J\). It does not alter the global period enclosure.

## Exact angular finite coefficient

Put \(b=1-n\), \(\lambda=(1-m)/b\in[0,1]\), \(c=1-\lambda/2\).
After the exact elementary \(m=1\) subtraction the remaining integral in \((1-J)/b\) is
\[
 \frac12\int_0^\infty H_\lambda(x)(1+b/x)^{-3/2}\,dx,\qquad
 H_\lambda(x)=
 \frac{\lambda^2}{2(1+\sqrt{1+\lambda x})^2(1+x)},\quad
 h_0=H_\lambda(0)=\lambda^2/8 .
\]
For the next finite part define the convergent signed residual
\[
 B_\lambda=\int_0^\infty
 \left(H_\lambda(x)-\frac{h_0}{1+x}\right)\frac{dx}{x}\le0.
\]
It is continuous in \(\lambda\), uniformly dominated at both ends. The smooth subtraction has identical finite part to the step subtraction \(h_0{\bf1}_{x\le1}\), since their difference divided by \(x\) integrates to zero. If desired, its exact rational-integral form is
\[
 B_\lambda=-\frac{\lambda^3}{4}\int_1^\infty
 \frac{q(q+3)}{(q+1)^3(q^2+\lambda-1)}\,dq ,
\]
by \(q=\sqrt{1+\lambda x}\); use the positive-variable integral to define its continuous value at zero.

The exact constant from the boundary layer is
\[
 \lim_{R\to\infty}
 \left[\int_0^R\{(u/(1+u))^{3/2}-1\}\,du+\tfrac32\log R\right]
 =k_0=\frac52-3\log2.
\]
For an elementary check put \(t=\sqrt{u/(1+u)}\); an antiderivative is
\(2t+\tfrac32\log[(1-t)/(1+t)]-1/(1+t)\).
Subtracting its value at zero and using \((1-t)/(1+t)=1/(4R)+O(R^{-2})\) gives the constant. The truncation error after the displayed large-\(R\) expansion is \(O(1/R)\).

Write \(H_\lambda=h_0{\bf1}_{x\le1}+U_\lambda\). Uniformly, \(U_\lambda=O(x)\) at zero and \(O(1/x)\) at infinity. Replacing the difference kernel \((1+b/x)^{-3/2}-1\) against \(U_\lambda\) by \(-3b/(2x)\) makes error \(O(b^2(1+\log(1/b)))\): on \(0<x<b\) use \(O(x)(1+b/x)\), on \(b<x<1\) use \(O(x)(b/x)^2\), and on \(x>1\) use \(O((1/x)(b/x)^2)\). The step term, with \(u=x/b\), is integrated by the exact boundary-layer constant above. Combining it with the elementary branch yields
\[
 1-J=b\left[\frac c2\log(1/b)+F(\lambda)\right]
 +b^2\left[\left(\frac{3c}{4}-\frac{3\lambda^2}{32}\right)\log(1/b)
              +G(\lambda)\right]
 +O\big(b^3(1+\log(1/b))\big),
\]
where the remainder is uniform and
\[
 G(\lambda)=c\left(\frac32\log2-\frac54\right)
            +\frac{h_0 k_0}{2}-\frac34 B_\lambda .
\]
This independently recovers the exact second logarithm. Endpoint checks:
\(B_0=0\) and \(B_1=-(3\log2-7/4)/4\) (partial fractions of
\((q+3)/(q(q+1)^3)\) give \(3/q-3/(q+1)-3/(q+1)^2-2/(q+1)^3\)).
Thus \(G(0)=\tfrac32\log2-\tfrac54\), \(G(1)=\tfrac98\log2-\tfrac{51}{64}\).

## Physical finite coefficient and uniform strictly positive bound

Write \(T=h_{xy}+h_{xu}\), \(d=h_{yu}\), \(L=T+d\), and \(\ell=2d/L\in[0,1]\). Then \(b=L-L^2/2+O(L^3)\) and \(\lambda=\ell+\ell(1-\ell)L/2+O(L^2)\). In particular the linear expansion of \(F(\lambda)\) is uniform with \(o(L)\) remainder because \(F'\) is continuous on \([0,1]\), by the differentiated-integration envelope. Multiplying the angular deficit by the actual moving factor \(e^{-T-d/2}\) gives
\[
 e^{-T-d/2}(1-J)=
 \frac T2\log(1/L)+L F(\ell)
    -\frac{d^2}{8}\log(1/L)+L^2\Phi(\ell)+o(L^2),
\]
with true physical finite function
\[
 \Phi(\ell)=\frac{1-\ell/2}{4}+G(\ell)
          -\left(\frac32-\frac\ell4\right)F(\ell)
          +\frac{\ell(1-\ell)}2 F'(\ell).
\]
In converting the leading logarithm, the extra finite term is \(TL/4\) from
\(\log(1/b)=\log(1/L)+L/2+O(L^2)\). This yields the first term in \(\Phi\); the actual moving factor multiplies the leading finite \(LF\) by a relative \(-L(1-\ell/4)\), giving the displayed combination with the \(-F/2\) arising from \(bF\). Terms with coefficient continuous in \(\ell\) can be evaluated there rather than at \(\lambda\) at cost \(o(L^2)\). For endpoint checks, \(\Phi(0)=1/2\) and \(\Phi(1)=17/64-(\log2)/8\).

In fact \(\Phi\ge7/80\) uniformly. Use \(F'\ge0\), \(F(\ell)\le\log2-1+\ell/4\), \(B_\ell\le0\), and \(k_0>0\), to obtain
\[
 \Phi(\ell)\ge \tfrac12
      -\left(\tfrac12\log2+\tfrac18\right)\ell+\ell^2/16
      \ge \tfrac12-\tfrac{19}{40}\ell+\ell^2/16
      \ge 7/80.
\]
The middle inequality uses \(\log2<7/10\) and the last quadratic decreases on \([0,1]\).

To integrate on the two centered equal disks, set \(T_0=|A|+|B|\), \(d_0=|A-B|\), \(E=T_0+d_0\) for the tangent unit disks. The exact physical finite coefficient at \(\delta^6\), after factoring the overall \(128\sqrt\pi\,I_0\), is
\[
 C_6^{\rm phys}=\int_{\mathbb D^2}
         \left[E^2\Phi(2d_0/E)+\frac{d_0^2}{8}\log E\right]dA\,dB.
\]
In particular no new center mass other than the canonical diagonal profile integral \(I_0\) occurs. The relative first variation of the site profiles is odd under simultaneous reversal of tangent vectors, and integrates to zero against both first-order coefficients \(T_0/2\) and \(E F(2d_0/E)-(T_0/2)\log E\), which are even. The site-profile remainder is uniformly \(O(\delta^2)\) by hyperbolic bounded Busemann Hessians. Metric area and distance expansions similarly first affect the result at orders \(o(\delta^6)\). The full centered expansion therefore has exact coefficients through finite \(\delta^6\), and uniformly integrable \(o(\delta^6)\) error after factoring \(I_0\).

The logarithmic part of \(C_6^{\rm phys}\) is itself nonnegative: after writing \(r=\max(|A|,|B|)\), \(E=r e\), \(e\ge2\), the \(d_0^2\)-weighted radial measure is \(r^5dr\), with mean \(\log r=-1/6\). Thus the log term reduces to positive \(\log e-1/6\) against the remaining shape measure. Since \(\int E^2\ge\int T_0^2=17\pi^2/9\),
\[
 C_6^{\rm phys}>\frac{119\pi^2}{720}>0 .
\]
This positive finite term is compatible with the negative physical \(\delta^6\log(1/\delta)\) coefficient \(-\pi^2/8\); they precede different powers of the logarithm. No conclusion follows here about the physical shape integral outside the collision tube.

