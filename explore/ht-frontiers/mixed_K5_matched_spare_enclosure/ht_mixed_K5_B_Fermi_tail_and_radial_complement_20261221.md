# Actual B: sharpened entire Fermi exterior and smooth radial complement

Canonical mixed scalar 2244343341 with half edge yu and
\(B=\iint e^{-d}d\nu\,d\nu\), \(d\nu=(2/\pi)(P_0P_3)^{3/2}P_5dA\).
First result improves the complete B interval using the frozen
fine compact value. Second result is a small matched method test,
not a replacement for that fine interval or a K5 period update.

## Exact Fermi exterior charge

In Fermi coordinates \(v,q\), put \(x=\tanh v\).
Exact marginals are \(d\nu(q)=e^{-|q|}dq/8\),
\(d\nu(x)=\arccos(x)dx/(4\pi)\), mass \(1/4\).
Metric \(dv^2+\cosh^2v\,dq^2\) implies \(d\ge|v-v'|\) and
\(d\ge|q-q'|\) independently. The frozen compact replay integrates all
sign pieces with \(|x|\le1-\delta,\ |q|\le Q=\log(1/\delta)\).
Sum the site unions per variable; possible overlaps are upper bounded,
never subtracted.

The x tail one-site mass \(|x|>1-\delta\) equals \(\delta/4\) by
\(\arccos x+\arccos(-x)=\pi\).
Use \(e^{-d}\le e^{-|v|}e^{|v'|}\) and
\(e^{-|v|}\le\sqrt{\delta/(2-\delta)}\) on the tail.
The exact marginal gives \(\int e^{|v'|}d\nu=(1+\pi/2)/4\):
pair x and -x over \(x\ge0\) and substitute \(x=\cos\theta\) in
\(\int_0^1\sqrt{(1+x)/(1-x)}dx\). The two x sites charge at most
\(T_x=\delta\sqrt{\delta/(2-\delta)}(1+\pi/2)/8\).
For fixed q the convolution is
\(\int_\mathbb R e^{-|q'|-|q-q'|}dq'=(1+|q|)e^{-|q|}\)
by splitting at 0 and q. Include both signed q endpoints and both
site choices, giving \(T_q=\delta^2(2Q+3)/64\).

At \(K=12,\delta=2^{-12}\) unchanged fine compact receipt
ht_mixed_K5_mode0_spare_leading_B_Fermi_moment_pair_20261221.cpp
compiled g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off, args 64 8 4 12,
established compact [.013467778404685276,.013580021328330201].
Apply \(T_x+T_q\) instead of old \(\delta/4\): the standalone
exact Python replay gives
\[
 \boxed{.013467778404685252 < B < .013580906495024018.}
\]
The tail upper \(8.85166693817\,10^{-7}\), compared to old
\(6.103515625\,10^{-5}\), reduces certified complete width
from about .00017328 to .00011313 (~35%).
Replay python3 ht_mixed_K5_B_exact_Fermi_tail_20261221.py,
SHA 140ef1936e407ed0a23bd1dc514da8759d831bacff2b2dfcaa9db8a053494c08,
stdlib only. Square roots rounded by integer isqrt; log2 bound
verified by atanh series; pi upper is the outward decimal from
the frozen source. No compact rerun required for this improvement.

## Boundary-free exact positive radial partition

Let \(H=\cosh d\), \(f(H)=e^{-\operatorname{acosh}(H)}\), \(s>0\).
The positive inverse-power H expansion gives a positive Laplace
representation on \(H>1\). Split
\[
 g(H)=3f(H+s)-3f(H+2s)+f(H+3s),\qquad k(H)=f(H)-g(H).
\]
The multipliers on the same Laplace measure are \(1-(1-e^{-st})^3\)
and \((1-e^{-st})^3\). Thus both kernels are nonnegative, decreasing,
convex, and \(g\le f\); shifted g is analytic through the distance
diagonal. This is a weighted positive partition of unity, not a
hard distance boundary or overlapping addition of two physical uppers.

Use the earlier exact radial L² energy identity. Write
\(M_0=\int_1^\infty k(H)dH,\quad M_1=\int_1^\infty(H-1)k(H)dH\).
From \(d^2\le2(H-1)\) and \(\int\rho^2=15/(1024\pi)\):
\[
 (15/512)M_0-(15/32)M_1\le \iint k\,d\nu d\nu\le(15/512)M_0.
\]
On three finite chambers in \(u=H-1\), [0,s],[s,2s],[2s,3s],
the weights against f(1+u) for \(M_0\) are 1,−2,1.
For \(M_1\) they are u, 3s−2u, u−3s. Shift each primitive:
the common exterior cancels by \(\sum c_j=\sum j c_j=0\),
where \(c=(1,-3,3,-1)\). To justify the cutoff ends directly,
the extra upper-boundary intervals for \(M_0\) are O(1/H);
for \(M_1\) the leading integrand \((H-1)f(H)\) has a common
finite limit, whose correction cancels by \(\sum j c_j=0\),
and the residual tends to zero. Both full radial moments
converge by the third difference and inverse-power decay.
Replay python3 ht_mixed_K5_B_radial_shift_mass_20261221.py 6 2048
uses exact signed dyadic weights and monotone algebraic endpoints
from isqrt, with the zero at 1.5s exactly aligned. SHA
c760ff338377e7c91204bc1bb5fa35c72854719426429ab03f4504f907610092.
Shift 1/64 gives batch [.000008275185531883,.000015432239754123],
and 1/256 gives [.000001692479526753,.000001948272046187].

## Small cold comparator on the exact partition

Source ht_mixed_K5_B_radial_smooth_pair_pilot_20261221.cpp
SHA 917e63bc51e49470f58ca3a563bf3efcff2d2a69dc80d339d6f6494b9d0a9997.
Compile g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off, compare args
16 4 2 8 0 (unshifted) and 16 4 2 8 6 (shift 1/64). Both EXIT0.
Same exact signed q masks, site moments and mean H enclosures.
Use monotonicity of g for endpoint ranges and convexity for
same mean Jensen and secants. Exterior charge applies to g≤f;
the independently batched k adds precisely by the exact partition.

Unshifted global interval
[.013293830956735874,.014156928925352604].
Shifted global g interval
[.013283666910353428,.014103078538774856];
add k for outward B [ .01329194209588, .01411851077854 ].
Their intersection [.01329383095673,.01411851077854] is about 4.45%
narrower than the unshifted pilot. The much finer full incumbent
above instead combines unchanged fine compact and new tail; the
smooth complement has only been cold-tested at this small resolution.
Printed 'global B' refers to g when the shift is positive, and only
the separately enclosed k addition certifies B. No period update.
