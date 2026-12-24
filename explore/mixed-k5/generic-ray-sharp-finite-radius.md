# Sharp finite-part radius on every intermediate physical ray

Fix \(0<\kappa<1\), \(d=\kappa T\), and the canonical true moved angular deficit \(D(T)\) and logarithmic multiplier \(C(T)\). The finite part is \(A(T)=D(T)+C(T)\log T\) with logarithm real for \(T>0\). The exact Taylor radius at \(T=0\) is
\[
 R_\kappa=\frac{2\pi}{1+\kappa}.
\]
This is a local angular analyticity statement. It is not a claim about a complete physical period or about all-order relative integration.

The earlier physical-ray proof supplies holomorphic continuation throughout \(|T|<R_\kappa\), by the noncolliding branch/pole locations and local log cancellation at the origin. It remains to rule out cancellation at \(T_0=i R_\kappa\). Put \(a=1-e^{-2\kappa T}\), \(b=1-e^{-(1+\kappa)T}\). Approach \(T_0\) from the right on the branch reached within \(\Re T>0\). Then \(b\to0\), \(a\to a_0=1-e^{-4\pi i\kappa/(1+\kappa)}\), with \(a_0\ne0,1\). The three finite branch points \(0,-a,-1\) in the angular algebraic differential remain distinct near \(T_0\); only its moving pole \(-b\) collides with branch point 0.

## The actual angular cusp

The defining angular integral, with \(x=1-v^2\), is
\[
 J=\frac12\int_0^1
    \frac{\sqrt{x}\sqrt{a+(1-a)x}}
      {(b+(1-b)x)\sqrt{1-x}}\,dx .
\]
The chosen physical branch is single-valued on the positive \(x\)-contour for \(\Re T>0\). Near \(x=0\), subtract the constant \(\sqrt a\) of its smooth numerator factor after removing \(\sqrt x\). The elementary primitive of \(\sqrt x/(b+(1-b)x)\) on a short fixed interval gives the term \(-\pi\sqrt b\), while the subtracted term changes only by \(O(b)\). Thus for \(n=1-b,\ m=1-a\) the actual moved deficit
\(D=n\,m^{-1/4}(1-J)\) has nonzero square-root coefficient
\[
 D(T)=D(T_0)+D_1\sqrt b+O(b),\qquad
 D_1=\frac{\pi}{2}m_0^{-1/4}\sqrt{a_0}.
\]
The roots are the continued ones and the external moving factor's branch is fixed by the entire exponential in \(T\). The formula is enough along the indicated right-hand ray.

## The possible square-root coefficient of the log multiplier is quantized

The log multiplier is the closed contour period
\[
 C=-\frac{n m^{-1/4}}2\,\frac1{2\pi i}\oint_{\gamma(T)}
 \frac{\sqrt{u(u+a)}}{(1+u)^{3/2}(u+b)}\,du ,
\]
initially with the Laurent contour around the short cut and pole. On the double cover of the \(u\)-sphere, this is a closed transported cycle: the original contour encloses two branch points and so lifts closed. Near \(T_0\) this double cover remains a smooth family, because the branch points themselves do not collide. In a fixed-small local disk over \(u=0\), a smooth coordinate is \(w=\sqrt u\), in which the differential is exactly
\[
 \frac{2w^2\sqrt{a+w^2}}
      {(1+w^2)^{3/2}(w^2+b)}\,dw .
\]
Its only punctures in that disk for \(b\ne0\) are the two simple poles \(w=\pm\sqrt{-b}\). Their residues are the two opposite quantities
\(\pm\sqrt{-b}\sqrt{a-b}(1-b)^{-3/2}\), with a fixed local sheet choice.

For clarity, the topological step is local. Trivialize the smooth cover over a small parameter disk near \(T_0\), taking this small \(w\)-disk with its boundary as a marked chart. On a simply connected sector avoiding \(b=0\), the transported contour can be represented by a locally constant exterior homology cycle avoiding that \(w\)-disk, plus integer loops about the two punctures. To see this, the punctured \(w\)-disk retracts to its two puncture loops; after replacing local arcs of the cycle by arcs on the disk boundary, the difference in their relative homology consists exactly of such loops. An exterior representative can be kept uniformly away from all poles and branch collisions. Its period is holomorphic through \(T_0\) because the differential is holomorphic in the parameter on fixed local representatives there. If a sheet sign or the assignment of the two poles reverses, this only changes the sign of an integer loop coefficient. Hence near \(T_0\) the only nonanalytic term of \(C\) is an integer multiple of the normalized local residue. In terms of the same limiting branch as \(D_1\), its square-root coefficient is necessarily \(iN D_1/\pi\) for some integer \(N\). No value of \(N\) is needed to exclude cancellation.

The finite part's square-root coefficient is therefore
\[
 D_1\left[1+\frac{iN}{\pi}\log T_0\right].
\]
On the continued upper branch, \(\log T_0=\log R_\kappa+i\pi/2\) (another winding would only change its imaginary part). If \(N=0\) this is nonzero. Otherwise its imaginary part after division by \(D_1\) is \(N\log R_\kappa/\pi\ne0\), since \(R_\kappa>\pi>1\). Thus the subtraction cannot cancel the cusp. This proves the sharp radius for every fixed \(0<\kappa<1\).

The same numerical radius formula extends continuously to both endpoint rays, but the *singularity type* differs there: on \(d=0\) it is the elementary softened logarithm at \(2\pi i\), and for \(d=T\) the separate elliptic monodromy proof gives the softened logarithm at \(\pi i\). Those endpoints are not treated by the two-distinct-local-poles argument above, because \(a_0=0\) there.

