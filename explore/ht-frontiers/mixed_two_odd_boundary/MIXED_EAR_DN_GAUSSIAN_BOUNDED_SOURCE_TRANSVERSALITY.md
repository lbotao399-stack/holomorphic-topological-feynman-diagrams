# Gaussian reflected bounded-root curves are transverse to source

For the original compensated Gaussian DN labels, fixed \(H(p)=e^{-p^2}\), reflected source magnitude \(b=-a\), and every observation \(w\ge1\), the exact actual quotient
\[
b\longmapsto xF_H(w;-b)/b
\]
is strictly decreasing on \(0<b\le3/4\), with strictly negative derivative. This is a source derivative at fixed observation, not an observation derivative. In particular there can be at most one reflected **source** zero in this entire physical subrange at each fixed \(w\ge1\), and every such zero is simple in the source coordinate.

Pair \(\theta_h=1/2+x\), \(\theta_\ell=1/2-x\) for \(0<x<1/2\), at fixed genuine radial \(L\), so \(d\) is equal on the pair and the reflected physical factors are \(F_h=1+bx,\ F_\ell=1-bx\). In the plus derivative ray the means are positive and increasing in \(\theta\) at \(w\ge1\), so its Gaussian factor at \(\theta_h\) is no greater than at \(\theta_\ell\). In the minus ray the means are decreasing with \(\theta\) and sum to \(1-w\le0\) on the pair. Therefore the greater-\(\theta\) mean is nonpositive and has absolute value no smaller than the lower-angle one. Its Gaussian factor is again no larger. The common phase \(e^{-4wL}\) retains that order. Thus in the paired derivative ear the two positive weights \(H_h\le H_\ell\) are independent of \(b\). Their logarithmic derivative ratio is maximized at equal weights: it is the weighted mean of \(4x/F_h>0\) and \(-4x/F_\ell<0\), weighted by \(F_h^4H_h\) and \(F_\ell^4H_\ell\). At equal weights it equals
\[
\frac{12b x^2+4b^3x^4}{1+6b^2x^2+b^4x^4}<\frac1b .
\]
For the strict inequality multiply through: \(6b^2x^2+3b^4x^4<1\) on \(b\le3/4,\ x\le1/2\), directly at the largest endpoints. Hence \(\partial_b(D_w/b)<0\) after the positive paired angle integration.

Let \(I_\pm\) denote the primitive Gaussian angular convolution weighted by \(F_\theta^3\) before the corresponding scalar multipliers and ray damping. On the plus pair the primitive is nonnegative and no smaller at high angle (odd increasing smoothed primitive, equal variance, ordered positive means), so
\(\partial_b I_+\ge0\): its paired derivative is \(3x[F_h^2h_h-F_\ell^2h_\ell]\). On the minus pair \(h_h\le h_\ell\) and \(h_h\le0\); if \(h_\ell\le0\), attaching the larger \(F_h^2\) preserves the order, and if \(h_\ell>0\) it is immediate. Hence \(\partial_b I_-\le0\). Since the original primitive at reflected source is
\[
P_w/b=-[(1-w)I_++(1+w)e^{-4wL}I_-],
\]
we have \(\partial_b(P_w/b)\ge0\) for every \(w\ge1\). The full signed ear is \(D_w-tP_w\) with \(t>0\), and the actual exterior native folded shape and all other weights are strictly positive and source-independent. The two inequalities therefore give the strict full source derivative when integrated, justified by finite polynomial source dependence and the existing radial bounds (also at equality).

## Finite exceptional source magnitudes in the certified bounded bracket

Let \(I=[.5647,.5649]\). MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS.md gives positive value at \(w=1\) and negative at \(w=3/2\) throughout this fixed collar. Its actual zero set in \(I\times[1,3/2]\) is compact, avoids the horizontal edges, and every zero is simple in the **source** coordinate by the above theorem. The Gaussian response is jointly real analytic in source and observation on \(w>1\): the source is a degree-four polynomial, and the complex Gaussian radial justification is in MIXED_EAR_DN_GAUSSIAN_EQUALITY_SOURCE_AND_FIRST_BOUNDED_BIFURCATION.md. Locally its zero set is an analytic graph \(b=\beta(w)\), including at the vertical edges after allowing a slightly larger source domain. This is not a claim that the graph exists on a single connected interval or is monotone in \(w\).

Only finitely many source values in \(I\) can have a multiple observation zero within this bounded bracket. Otherwise there are infinitely many critical points of these analytic source graphs in the compact zero set. One accumulates at a zero, where the single local analytic graph supplied by source transversality has an accumulation of derivative zeros, hence is constant. But that would make the fixed-source response vanish on an open interval of observation, and thus identically on \(w>1\), contradiction to its strict sign at \(3/2\). Thus, outside a finite exceptional set of source magnitudes, all of the bounded observation roots are simple, and their total number is odd by the certified endpoint signs. No assertion is made that the specific algebraic \(b_\infty\) avoids the exceptional set, or that the number is one. This result is independent of the escaping simple branch at large \(w\).


The source-transversality inequality in the first section holds more generally for any even nonnegative nonzero integrable bounded derivative that is nonincreasing on its positive half-axis, with the same anchored primitive. For each fixed Gaussian convolution variance the smoothed derivative remains even and nonincreasing in the absolute mean: apply layer-cake to \(H\), whose superlevel sets are centered intervals, and differentiate the Gaussian mass of each translated interval (its derivative at nonnegative mean is nonpositive by paired endpoint densities). The primitive is still odd and increasing. Thus the same paired proof applies, and strictness follows from the derivative-ear ratio \(<1/b\), even if the convolution order itself is only weak. The bounded observation-root finiteness and exception statements here remain scoped to the fixed Gaussian with its proved analytic continuation and endpoint signs.
