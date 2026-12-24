# Sharper 1D height convolutions for the complete finite-K upper

Keep the published all-span Busemann transfer and attenuated high-kappa stratification. The canonical anchor/site matrix has columns \(x,y,u\) and rows \(A_0,A_3,A_5\):
\((3,3,1),(1,2,4),(2,2,2)\). Equivalently, the three site rows are \(x=(3,1,2),\,y=(3,2,2),\,u=(1,4,2)\). The site log-Lipschitz constants before transfer are therefore \(3,7/2,7/2\), not \(7/2,7/2,3\).

The remaining finite K estimate improves by replacing its two height Gaussian convolutions with the elementary bounds
\[
 J_{xy}\le 2a\big[\log(4/a)-1+2a\big],
 \quad a=\sqrt{\pi/N}\le1,\qquad
 J_{\rm oth}\le\frac{3\sqrt\pi}{\sqrt N}
     +\frac{9/2+5\ell+\ell^2/2}{N},
 \quad \ell=\log(\sqrt N/2)\ge0.
\]
Take minima with the earlier elementary bounds and with the unweighted values \(4/3,14/9\). This produces certified physical bounds of 5.045841046 at K=1024, 2.678331194 at K=2048, 1.426435010 at K=4096, and 0.636409965 at K=10000. K=100 is still poor and not claimed as an improvement there.

For \(xy\) do not discard the \(t^{1/2}\) factor in the ordered-height change of variables. The earlier \(s\) Gaussian integral is at most \(\min(1,a/(1-t))\). Its contribution on \(t>1-a\) is at most \(2a\); elsewhere direct integration gives \(4a[\operatorname{arctanh}\sqrt{1-a}-\sqrt{1-a}]\). Use \(\sqrt{1-a}\ge1-a\) and \(\operatorname{arctanh}\sqrt{1-a}\le\frac12\log(4/a)\) to conclude.

For \(xu,yu\), consider signed height difference \(d=r-s\) in the positive double integral with density \(r^{1/2}s^{-1/2}(1/2+\log(1/r))e^{-Nd^2/4}\). For \(d\le0\) the inner coefficient is at most \(3/2\). For \(d>0\), the constant term of \(\sqrt{1+d/s}\) also gives at most \(3/2\). On \(s<d\), the excess is at most \(\sqrt{d/s}\) and its log multiplier at most \(1/2+\log(1/d)\). On \(s\ge d\), the excess is at most \(d/(2s)\) and its log multiplier at most \(1/2+\log(1/s)\). Extending the two positive subintegrals proves the excess bound
\[
 d\left(1+\tfrac94\log(1/d)+\tfrac14\log^2(1/d)\right).
\]
For the Gaussian integrating this excess set \(v=\sqrt N\,d/2\); the nonnegative log on the actual domain is at most \(\ell+(-\log v)_+\). Use \(\int_0^\infty ve^{-v^2}dv=1/2\), and for the remaining two log moments bound \(e^{-v^2}\le1\) on \(v\le1\): both \(\int_0^1 v(-\log v)dv\) and \(\int_0^1 v\log^2 v\,dv\) equal \(1/4\). This gives the displayed rational polynomial in \(\ell\). The checker additionally replays the valid simpler Cauchy bound \(3\sqrt\pi/\sqrt N+5\sqrt2\,\pi^{1/4}N^{-3/4}\), based on \(\sqrt{1+d/s}-1\le\sqrt{d/s}\) everywhere.

[Complete cutoff theorem](K5_MIXED_CYCLE_COMPLETE_FINITE_CUTOFF_BOUND.md) · [Directed arithmetic replay](k5_mixed_cycle_sharper_height_replay.cjs).
