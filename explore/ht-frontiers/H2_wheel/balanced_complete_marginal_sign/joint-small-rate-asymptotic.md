# Negative complete split fibre on the opposite joint-small-rate outer face
For the fixed projected physical Q/8 wheel (fixed exterior phase stripped), set \(G_3=1\) and \((a,b)=(\alpha\varepsilon,\beta\varepsilon)\) with \(\alpha,\beta>0\). As \(\varepsilon\to0+\), its **unfiltered** complete split density in reduced Euler units obeys
\[
 F(a,b)=\varepsilon^2 L_{\rm small}(\alpha,\beta)+o(\varepsilon^2),\qquad
 L_{\rm small}(\alpha,\beta)<0.
\]
The asymptotic is uniform on compact positive \((\alpha,\beta)\) sets; the strict sign of the leading coefficient holds for every positive ratio, but bounds when the ratio itself tends to 0 or infinity are not part of this theorem. This is the corner opposite the previously proved joint-large \(\lambda^5\) face.

## True endpoint and angular powers
Write \(u=(m_x,m_y,m_z)\), \(v=(n_x,n_y,n_z)\), \(M,N\), and the opposite-spoke powers \(k,l\) as in the exterior one-rate proof. Set \(A=\alpha\beta xy\), \(h=\alpha x+\beta y\), with reflected \(A',h'\). The two star factors are \(\varepsilon(z h+\varepsilon A)\) and \(\varepsilon((1-z)h'+\varepsilon A')\). Their bulk combined power after the split numerator is \(\varepsilon^{m_z+n_z-1}\). If \(m_x+m_y\le4\), the actual lower z-endpoint \(z=\varepsilon(A/h)Z\) lowers this power by \(9/2-m_x-m_y\); exchange factors in the reflected half. The uniform first-layer \(Z\) integral is controlled by its positive beta kernel. Its remaining bright \(x,y\) monomial factor is \((\alpha x)^{m_y+1/2}(\beta y)^{m_x+1/2}/h^{6-m_z}\), whose radial power is \(M-5>-2\). The companion power near \(x,y\to1\) is \(n_z-1/2>-2\). For a bulk half, use \(z h+\varepsilon A\ge zh\) for nonnegative inverse exponent, and its bounded positive comparison when that exponent is negative. Thus the whole \(x,y\) domination and the z-endpoint alternatives are valid uniformly on compact parameters, not just at fixed interior x,y.

Meanwhile \(T=ab+a+b\sim(\alpha+\beta)\varepsilon\) and the angular Euler cross ratio \(q=1/(BC)\) tends to 1. The angular power is \(\varepsilon^{\min(k+l,9/2)}\). For \(k+l\le4\), dominated Euler integration gives exactly the leading angular coefficient
\[
(\alpha+\beta)^{k+l}\frac{\Gamma(3/2+k)\Gamma(3/2+l)\Gamma(9/2-k-l)}{\Gamma(15/2)}.
\]
For \(k+l\ge5\), scale the Euler endpoint by \(1-q\) to bound its hypergeometric growth by the corresponding convergent beta majorant. The explicit two-spoke power supplies the remaining \(\varepsilon^{9/2}\). No equality/log case occurs since \(k+l\) is integral.

## Leading polynomial sign after exact z integration
The exact Q support inventory using the minimum bulk/layer power finds 832 leading rows of order \(\varepsilon^2\), all truly bulk in both z halves and with \(k+l\in\{0,1,2,3\}\). There are 176 individually positive leading physical source coefficients; no branchwise negativity is assumed. Integrate z in each leading row, giving \(B(m_x+m_y-9/2,n_x+n_y-9/2)\) exactly. Both it and the leading angular coefficient are rational multiples of \(\pi\) (the latter after removing its displayed \((\alpha+\beta)^{k+l}\)). In the remaining \(x,y\) density, pull out the common denominator \(h^{21/2}(h')^{21/2}>0\). The two star residual powers \(h^M(h')^N\) give an ordinary numerator polynomial homogeneous of shape degree 23; the whole ratio is shape degree 2.

Normalize \(\alpha+\beta=1\), retaining shape split \(r=\alpha/(\alpha+\beta)\). Exactly group all leading rows in the three factorized Bernstein pairs \((r,1-r),(x,1-x),(y,1-y)\), first retaining every signed term. Before degree elevation there are 1,415 distinct active monomials, 32 still positive. Exact binomial degree elevation to the common multidegree \((23,23,23)\) leaves 7,384 nonzero coefficients, **all strictly negative**. Thus the remaining complete two-split integral is strictly negative for any shape ratio, despite its original positive source rows. This certifies the sign of the joint-small leading coefficient everywhere, with strict eventual complete-split negativity on each compact ratio cone. No numerical sign sampling or unverified analytic independence is used.

On the unit weak diagonal \(\alpha=\beta=1\), further exact triangle integration at fixed \(x+y\), followed by the elementary half-power recurrence of the unit cubic tail calculation, gives
\[
 L_{\rm small}(1,1)=-\frac{23461}{103950}\pi^2+\frac{997}{27720}\pi^3
 \in(-1.112323924151,-1.112323924150).
\]
The ordinary normalized physical chart multiplier \(ab/[8T^{9/2}(BC)^{3/2}]\) converts this reduced \(\varepsilon^2\) tail to order \(\varepsilon^{-1/2}\) along a fixed ray; the two-dimensional radial Jacobian supplies the extra \(\varepsilon\), so the face is locally integrable. 

Replays: joint-small-rate-asymptotic-replay.py and joint-small-rate-asymptotic-unit-ray-replay.py; both exact calculations exited 0. No full period sign inferred.
