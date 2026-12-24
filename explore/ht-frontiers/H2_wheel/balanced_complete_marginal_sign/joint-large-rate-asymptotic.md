# Exact joint large-conductance asymptotic of the complete split fibre
For the same projected phase-stripped physical Q/8 wheel, use \(G_3=1\) and let \((a,b)=(\alpha\lambda,\beta\lambda)\), \(\alpha,\beta>0\). The full two-spoke and three-split reduced Euler fibre satisfies
\[
 F(\alpha\lambda,\beta\lambda)
 =-\frac{512\pi}{496125}(\alpha\beta)^{5/2}\lambda^5+o(\lambda^5).
\]
The limit is uniform for \((\alpha,\beta)\) in a compact subset of the positive quadrant. Thus every bounded-ratio joint large-rate cone is eventually strictly negative in the **whole** split fibre, not merely in a separately filtered patch. This is a different outer face from the one-rate cubic tail \(a\) fixed, \(b\to\infty\). No uniformity as \(\alpha/\beta\to0,\infty\) is asserted here.

## Sector powers and uniform domination
Label star exponents \(u=(m_x,m_y,m_z)=(e_1,e_0,e_4)\), \(v=(n_x,n_y,n_z)=(e_2,e_7,e_6)\), totals \(M,N\), and integrated spoke exponents \(k=e_3,l=e_5\). The angular Euler coefficient divided by \(\lambda^{k+l}\) tends uniformly to \(\alpha^k\beta^l B(3/2+k,6-k)B(3/2+l,6-l)\), since \(T\sim\alpha\beta\lambda^2, B\sim\beta\lambda,C\sim\alpha\lambda\) and the Euler cross-ratio tends to zero. In the \(x,y\) bulk the nominal exponent is \(E=m_z+n_z-4\). There are four \((x,y)\) quadrants distinguished by the halves of their unit intervals.

- In \(x,y\le1/2\), write \(x=zU/(\alpha\lambda)\), \(y=zV/(\beta\lambda)\). Then \(S_1=z^2(U+V+UV)\) exactly, while the companion \(S_2\) compares uniformly to \(\alpha\beta\lambda^2\). The prefactor power is \(5-M+n_z\), and the bright z power is \(M-4\). To bound the truncated quadrant integral split \(U,V\) at one. If the first denominator exponent \(\nu=21/2-M>0\), the bounds \(U+V+UV\ge\max(U,V)\), \(\ge U(1+V)\) on \(U\ge1\), and \(\ge UV\) when both are large, give growth powers \(g_x=[M-m_x-9/2]_+\), \(g_y=[M-m_y-9/2]_+\). If \(\nu<0\), use \(U+V+UV\le(1+U)(1+V)\) to obtain the same growth powers. Thus the support upper exponent is \(5-M+n_z+g_x+g_y\). The corresponding z power \(M-4-g_x-g_y\) is nonnegative: with both growth exponents active it is \(5-m_z\), with one active it is the corresponding \(m_i+1/2\), and with none it is \(M-4\). The other same-star quadrant is reflected.
- In the mixed quadrant \(x\le1/2,y\ge1/2\), one has positive comparisons \(S_1\asymp\alpha\beta\lambda^2 y(x+z/(\alpha\lambda))\) and \(S_2\asymp\alpha\beta\lambda^2(1-x)((1-y)+(1-z)/(\beta\lambda))\), uniformly on compact \(\alpha,\beta\). The separate bright and dark edge layers can increase \(E\) by at most \([9/2-m_y-m_z]_+\) and \([9/2-n_x-n_z]_+\), respectively. This follows by splitting each 1D integral at its tiny shift. Their losses in z endpoint power preserve integrability: each affected net z or \(1-z\) exponent is at least \(1/2\). For a nonpositive denominator exponent one just uses the corresponding upper positive comparison and there is no extra growth. Exchange \(x,y\) to obtain the last quadrant.

The exact physical quotient support inventory gives maximum exponent 5, attained in exactly 162 rows, all strictly negative and with total coefficient −4608. Each attains it in a unique same-star double-layer quadrant, with that star total 4 and the opposite exponent \(n_z=4\) (or reflected). The other quadrant exponents are all strictly less. Every positive Q row has maximum exponent at most **3**, allowing no hidden same-order positive term.

## Leading layer coefficient
For these leading rows \(\nu=13/2\), \(g_x=g_y=0\), and the quadrant \(U,V\) is integrable on all of \(\mathbb R_+^2\) by the same uniform bounds. The active monomial powers \(U^iV^j\), \(i=5-m_x,j=5-m_y\), integrate to
\[
 B(j+1,13/2-j-1)\,B(i+j+2-13/2,13/2-i-1).
\]
The residual z factor is \(1-z\), since \(M=4,n_z=4\), so its integral is exactly \(1/2\). This leading calculation is justified by dominated convergence in the scaled layer: companion factors compare uniformly to their bright-quadrant limits and the \(U,V\) upper is integrable. Angular and companion shape factors give \(\alpha^{k+4-n_x-\nu'}\beta^{l+4-n_y-\nu'}\), \(\nu'=21/2-N\); both exponents sum to 5. The exact replay groups all 162 rows, yielding only power pair \((5/2,5/2)\) with rational \(\pi\)-coefficient \(-512/496125\). Other quadrants and nonleading rows vanish by their strict exponent gaps. The phase-stripped normalized physical Q/8 ordinary chart factor \(ab/[8T^{9/2}(BC)^{3/2}]\) accordingly gives a \(\lambda^{-5}\) tail coefficient \(-64\pi(\alpha\beta)^{-5/2}/496125\), with no extra amplitude conventions restored.

Replay: joint-large-rate-asymptotic-replay.py. The support and leading exact coefficient hard run exited 0; the saved script additionally asserts the final mono-power identity.
