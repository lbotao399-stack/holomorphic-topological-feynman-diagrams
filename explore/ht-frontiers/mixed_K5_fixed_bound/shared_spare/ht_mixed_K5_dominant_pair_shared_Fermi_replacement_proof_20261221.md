# Shared-spare Fermi replacement on the dominant fixed mixed K5 compact block

Canonical fixed real physical P+Q, Schwinger input 2244343341.
The selected old compact block is the audited maximum: x and y radial
indices 64..79, signed NTT relative offset x-index minus y-index 0..31.
The direct argument is 64 64 -31, since the direct relative coordinate
counts y-index minus x-index. Its old charged upper 0.0048082691521090177
was independently exported with all old CRT receipts intact. Do not
sum a direct block against an unrelated compact upper by subtracting
the old block's rounded upper: the separately recertified untouched
sum skips exactly this block in positive accumulation.

## Retain the exact shared spare instead of bounding its two suppliers separately

Use the exact algebraic balancing of site weights already checked in the
quartic archive, with kept powers (9/8,9/8,1) and spare (5/4,5/4,1).
Writing Fermi coordinates along the opposite anchor side as \(s,v\),
\(r=\operatorname{sech}v\), \(p=e^{-s}\), the leftover two moving factors
are exactly
\[
 F_x=e^{-h_{xu}}(p_u/p_x)(r_u/r_x)^{1/4},\qquad
 F_y=\{e^{-h_{yu}}(p_u/p_y)\}^{1/2}(r_y/r_u)^{1/4}.
\]
Both lie in [0,1] by the unit Busemann inequalities. Importantly,
each directed spare cell contributes the actual common-spare upper
\(F_{x,\rm up}F_{y,\rm up}J_{\rm up}\) times its certified mass, then
sum these products. The previous Hölder step instead factorized
two separate spare integrals through fractional powers. No such
Hölder separation is used here.

The two exact Fermi geometry variables of a kept polar cell are
\[
 p=\sqrt{(\cosh\rho-\sinh\rho\cos\theta)/
             (\cosh\rho+\sinh\rho\cos\theta)},\quad
 e^v=\sqrt{1+(\sinh\rho\sin\theta)^2}+\sinh\rho\sin\theta .
\]
Interval conversion gives r by reciprocal square-root. These
relations follow from upper-half-plane coordinates, or by the
hyperboloid components. For two such sites use
\[
 \cosh h=\cosh(v_j-v_u)+
           [\cosh(s_j-s_u)-1]/(r_jr_u).
\]
Positive ratio gaps produce outward lower/upper cosh bounds and
hence bounds on \(e^{-h}\). For the correlated factor
\(q e^{-h}\), \(q=p_u/p_j\), use the independently audited scalar
envelope \(H_-(q)=B+A((q+q^{-1})/2-1)\) with \(A,B\ge1\)
lower coefficients. The code maximizes
\(q/(H_-+\sqrt{H_-^2-1})\) on its ratio interval.
For q<=1 this increases. On q>=1, writing G=A-B, the derivative
changes sign at most once; when G>0 it is governed by
\(A^2+G^2-1-2AG\cosh(\log q)\). At an interior maximizer the
value is \(1/(A-G/q_*)\); the existing directed implementation
covers all ambiguous intervals conservatively. Thus the geometric
correlation retained here is exact except for visible interval maxima.
Multiply by the outward r-ratio powers and cap at one using the
proved Busemann bound.

## Genuine cell weights and complete endpoint treatment

The kept angular membership is still the exact 1024 fine-cell offset
block; actual positive mass products of fine bins are grouped into
coarser absolute-sector pairs only for bounding x-u and y-u. The
x-y relative support of each group is independently kept within its
fine-index support plus one offset width each side. Kept profile
mass bounds use the certified midpoint in \(w=\cosh\rho,\theta\)
intersected with pointwise range; the physical denominator lower
\(w-\sinh\rho c\ge e^{-\rho}\) is enforced for all divisions.

The spare balanced Fermi quadrature splits into the two signs of
s and v. In the folded positive coordinates \(\theta,\psi\in[0,\pi/2]\),
\(r=\cos\theta,\ \sinh |s|=r\tan\psi\), the exact joint density
on one branch is the positive basic density
\(\sqrt r/(2\pi\sqrt2)\) times
\((1\pm\sin\theta/\cosh s)/2\); the two s signs have identical
weights. This is the normalized positive folded law used by
the accepted spare tables. The new replay bisects only the last
base bin repeatedly in each coordinate, down to one step on the
8192 full-angle grid, and retains all the resulting positive
subcells. The still removed θ strip is bounded by
\(\delta_\theta^{3/2}/(3\sqrt2)\), and the still removed uniform
ψ strip by \(.425(2/\pi)\delta_\psi\), using the existing total
balanced spare mass bound below .424. Their union may be
overcounted but not missed. On it use \(F_xF_y\le1\) and
the certified monotone upper \(J\le j(e^{-h_{xy}})\).
No tiny conditional spare contribution is assigned zero.

## Two increasingly sharp actual competitors

1. Dyadic Fermi endpoint replay
   ht_mixed_K5_dominant_pair_shared_Fermi_dyadic_tail_replay_20261221.cpp
   SHA-256 5552a8727bc03e89a0595af9c47a453bc6ca4da0d4489be75456dfd747288d67.
   With args 64 64 -31 4 128 64 64, EXIT0 in 49.17 s:
   interior .0047271012317946183, analytic spare exterior
   .0000087255257352166732, block upper .0047358267575298438.
   This is already below the old block's .0048082691521090177.
2. Joint real elliptic-modulus replay, same physical/mass geometry:
   write \(Q=e^{-h_{xy}}e^{-h_{xu}},Y=e^{-h_{yu}}\), with
   \(Q\le Y\) in every physical triangle. \(J(QY,Y^2)\)
   increases with Q at fixed Y, and at fixed Q the derivative
   of the integrand in Y has the sign of \(Q-Y\).
   Thus on an enclosing (Q,Y) rectangle within the triangle,
   the exact upper is attained at
   \(Q_*=\min(Q_{\rm hi},Y_{\rm hi}),\
   Y_*=\max(Y_{\rm lo},Q_*)\).
   Apply the same quartic polynomial J upper at this single
   achievable modulus pair, now using \(N=n_*=Q_*Y_*\) itself
   in the positive residual coefficient. This is sharper than
   letting the modulus penalty see the independent far yu
   value while its resolvent sees the nearest one. Source
   ht_mixed_K5_dominant_pair_shared_Fermi_jointJ_replay_20261221.cpp,
   SHA-256 511e6ef51cad8aabc4f0474615f73d306a6195506d54d460c9462e815336c018.

Compile all sources with g++ -O3 -std=c++17 -fno-fast-math.
The underlying remainder is fixed, real, positive; these upper
enclosures do not claim a period evaluation or carry any result
from the complex deformed-tube line.
