# Exact negative weak-edge limit for every surviving outer rate
The phase-stripped projected physical Q/8 wheel with \(G_3=1\) has a finite reduced complete-split limit when \(a\to0^+\) at fixed \(b>0\). This limit is **strictly negative for every positive b**, with uniform convergence on compact positive \(b\) intervals. Thus each compact interval of surviving rates has a weak-\(a\) sleeve of strictly negative **complete**, not filtered, split density. Reflection exchanges \(a,b\). A finite common sleeve width over the entire half-line \(b>0\) is not asserted.

## Dominant regions and exact coefficients
The two star quadratics in this degeneration are \(S_1=b yz+a x(by+z)\) and its complement. In the ordinary \(y,z\) bulk, the power in \(a\) is \(10-m_x-n_x\). On the same-star small \(y,z\) quadrant use \(y=(ax/b)Y,\ z=axZ\), giving \(S_1=(ax)^2(Y+Z+YZ)\) and the layer power \(M+1-n_x\). Growth of its scaled quadrant at infinity can subtract \([M-m_y-9/2]_++[M-m_z-9/2]_+\); the remaining small \(x\) exponent is nonnegative because this sum is at most \(M-4\). The opposite double corner is reflected. In a mixed quadrant the single-endpoint enhancements from the ordinary bulk are at most \([9/2-m_x-m_z]_++[9/2-n_x-n_y]_+\) or its exchange. These follow by splitting the two small variables at their shifts \(ax/b\) and \(a(1-x)\); the resulting \(x,1-x\) powers are nonnegative in the enhanced branch. The positive shape factors comparing \(S_1,S_2\) to these normal forms are compact-uniform in \(b\).

The exact Q support yields no exponent below zero and precisely 478 leading terms. There are 188 bulk rows \(m_x=n_x=5\), whose \(y,z\) integrals are ordinary products of two half-integer Beta factors; the free x integral is one. The remaining 290 rows are one of the two true double-star layers \(M=4,n_x=5\), or reflected. Their scaled quadrant beta kernels converge absolutely, and the surviving x power is likewise zero. For all other rows the preceding strict positive power bounds give uniform vanishing. For leading rows these same comparisons give positive integrable dominators after scaling, justifying the limit rather than imposing a direct regular trace. The opposite two-spoke angular factor is ordinary continuous at \(T=b>0,BC=1+b\) on every compact range. The 56 positive physical leading source rows are fully retained in the following exact cancellation.

Write \(\Phi(b)=\sqrt b\arctan(1/\sqrt b)\) and let
\[
 P(b)=157500b^6+683385b^5+1172139b^4+994426b^3+422018b^2+77773b+3159,
 \qquad Q(b)=52500b^3+35295b^2+5798b-1053.
\]
Using the exact terminal Euler angular polynomials and the preceding bulk/layer Beta factors, the two separate contributions to the weak limit are
\[
 \frac{\pi^2 b^{3/2}}{180180(1+b)^{5/2}}
      \left[-bP(b)+3(1+b)^4Q(b)\Phi(b)\right],
\qquad
 \frac{128\pi b^3}{19845\sqrt{1+b}}
      \left[-(21b^2+35b+12)+21(1+b)^2\Phi(b)\right].
\]
Both are negative independently; one need not compare \(\pi\) and mixed angle channels against each other.

## Exact Stieltjes sign without sampling in b
With \(d\mu(x)=dx/(2\sqrt x)\) on \([0,1]\), \(\Phi(b)=1-\int x/(b+x)\,d\mu(x)\). The monic quadratic \(p_2\) orthogonal to \(1,x\) for \(d\nu=x\,d\mu\) gives the lower Stieltjes approximant obtained by integrating \([p_2(-b)-p_2(x)]/[(b+x)p_2(-b)]\). The error is exactly \(\int p_2(x)^2/[(b+x)p_2(-b)^2]\,d\nu>0\); this follows by the orthogonality of \(p_2\) to a divided difference of degree one. Thus
\[
 \Phi(b)<\frac{945b^2+735b+64}{15(63b^2+70b+15)}.
\]
Clearing the positive denominator against the layer bracket gives the strict gap \(756b^2+2352b+1356\). If \(Q(b)\le0\), the bulk bracket is already strictly negative; otherwise the same upper after clearing gives the strict gap \(3400704b^5+12746112b^4+17014848b^3+10287552b^2+2728128b+202176\). All coefficients are positive. No numerical extraction of a \(\pi\) or angle relation is used.

Replay: one-weak-edge-all-surviving-rates-replay.py; exact polynomial normalization and both Stieltjes gaps passed exit 0. This is the full weak-rate **limit** and its compact-uniform eventual sign, not a full total-wheel sign or a fixed finite sleeve on unbounded b.
