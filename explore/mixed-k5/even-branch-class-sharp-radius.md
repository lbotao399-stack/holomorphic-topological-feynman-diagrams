# Sharp even finite radius for every 1/3<κ<1

This extends the already audited half-slope argument to the full branch-coalescence class. It concerns only the finite physical angular function on a fixed ray \(d=\kappa T\).

Let \(A(T)=D(T)+C(T)\log T\), \(A_{\rm e}(T)=[A(T)+A(-T)]/2\), and \(1/3<\kappa<1\). After the first pole-branch collision at \(R=2\pi/(1+\kappa)\), its complete square-root germs cancel from the even part. Its next candidate collision is \(T_2=i\pi/\kappa\): the two branch points \(0,-a\) coalesce at \(a=1-m=0\), while \(b=1-n\ne0,1\) so the pole remains separated. The proven branch/pole classification gives analyticity of \(A_{\rm e}\) for \(|T|<\pi/\kappa\). We now identify its nonzero boundary term.

Write \(T=i\tau\), \(\sigma=\pi/\kappa-\tau\downarrow0\), and use the angular branches continued from the right half-plane. As in the half-slope proof write the even finite boundary value as
\(\Re(A_{\rm R}-A_*)\), where \(A_*\) is the continued half-power germ of the first collision; similarly the even log multiplier equals \(\Re(C_{\rm R}-C_*)\). These identities hold just beyond the first square-root point by opposite branch signs and then by analytic continuation on the open imaginary segment. At \(T_2\), both first germs are analytic: \(b(a-b)\ne0\) and log \(T\) has a regular branch there.

On the approach, \(m=e^{2i\kappa\sigma}\), \(a=-2i\kappa\sigma+O(\sigma^2)\), \(m^{-1/4}\to i\), and
\(n\to e^{-i\psi}\) with \(\psi=\pi(1+\kappa)/\kappa\in(2\pi,4\pi)\).
The actual \(D_{\rm R}\) has leading endpoint log
\(-n m^{-1/4}a^2\log a/(16b)\), by the elementary local primitive of the angular \(\sqrt{u(u+a)}\) differential proved for the half-ray. Its coefficient relative to \(\sigma^2\log\sigma\) is
\[
 D_2=\frac{\kappa^2}{8}\big(\cot(\psi/2)-i\big),
\]
using \(n/(1-n)=-1/2-(i/2)\cot(\psi/2)\). This coefficient is nonzero and has fixed negative imaginary part.

The closed log period \(C_{\rm R}\) has the same possible local neck logarithm. Every neck traversal contributes a real signed multiple of the elementary \(a^2/(8b)\log a\) coefficient; exterior arcs are holomorphic and short-cut loops contain no log. This is precisely the local sheet/arc argument of the half-ray proof, independent of the phases of \(a,b\). The closed-period multiplier introduces the purely imaginary ratio from \(1/(2\pi i)\) relative to the actual \(D\) half-line. Consequently \(C\)'s leading coefficient has the form \(i\gamma D_2/\pi\) for a real constant \(\gamma\) (it can be viewed as an oriented neck traversal count in the chosen normalization; no prior value is needed).

The exact even log multiplier determines it without a global monodromy computation:
\[
 C_{\rm e}(i\kappa\tau)=\frac2\pi Q(\sin^2(\kappa\tau/2)).
\]
Here \(1-\sin^2(\kappa\tau/2)=\kappa^2\sigma^2/4+O(\sigma^4)\) and
\(Q(1-s)=\text{holomorphic}+(s/4)\log s+O(s^2\log s)\).
Thus its real leading coefficient is \(\kappa^2/(4\pi)\). Since the first cusp correction is analytic at the second point, the real part of \(i\gamma D_2/\pi\) equals this value, forcing \(\gamma=2\).

Finally the factor combining the logarithms of \(D+C\log T\) at \(T_2\) is
\[
 1+(2i/\pi)\log(i\pi/\kappa)=(2i/\pi)\log(\pi/\kappa).
\]
Taking the real part with the explicit \(D_2\) gives a nonzero leading term of the even finite boundary value:
\[
 \boxed{\frac{\kappa^2\log(\pi/\kappa)}{4\pi}\,
        \sigma^2\log\sigma.}
\]
The first half-power correction is analytic there and cannot affect it. This proves sharp Taylor radius \(\pi/\kappa\) for every \(1/3<\kappa<1\), recovering \(2\pi\) and \((\log2\pi)/(16\pi)\) at \(\kappa=1/2\). The other candidate classes \(\kappa=1/3\) and \(0<\kappa<1/3\) are not settled here.

