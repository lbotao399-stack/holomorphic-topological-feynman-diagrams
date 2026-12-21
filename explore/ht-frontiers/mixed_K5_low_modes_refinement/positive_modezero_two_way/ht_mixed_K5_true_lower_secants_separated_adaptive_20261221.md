# Adaptive positive secants for exact true mode-zero on the same spare support

For each fixed retained pair take any finite disjoint partition of a true
spare region. On a cell C define a=∫_C A, b=∫_C B as in the published
modezero Hölder representation. Let 0<L≤A/B≤U throughout the cell.
The slope m=(U^(2/3)−L^(2/3))/(U−L) and intercept n=L^(2/3)−mL
are both positive (when L=U use a tangent arrangement).
Concavity of t^(2/3) sandwiches the true contribution:
  m a + n b ≤ ∫_C A^(2/3)B^(1/3) ≤ a^(2/3)b^(1/3).
So independent directed lower a,b,m,n can be multiplied and added
positively, whereas the upper uses independent outward a,b moments.
No signed interval sum is fed as a lower and no rounded upper is
subtracted. Endpoint slopes evaluate stably without cancellation:
with l=cuberoot(L), u=cuberoot(U),
 m=(u+l)/(u²+ul+l²), n=l²u²/(u²+ul+l²).
The exact bracket improves under inclusion-refining ratio bounds and
refining the spare cells. If endpoint moments are exact, the gap is at
most b L^(2/3)(U/L−1)²/36, by the ordinary second-derivative chord
error; equivalently relative gap ≤(U/L−1)²/36. This gives a rigorous
priority by a cell's positive mass upper times its oscillation penalty.

## Sharper ratio oscillation for separated geometry

Writing distances h_xu,h_yu and retained separation d_xy, the angular
law of cosines at u gives away from coincidences
 ||∇h_xu−∇h_yu||²
 = 2(cosh d_xy−cosh(h_xu−h_yu))/(sinh h_xu sinh h_yu).
Thus replace the universal first-term log-ratio gradient bound 3 by
 (3/2) min(2, 2sinh(d_xy/2)/sqrt(sinh h_xu sinh h_yu)).
Also ∇(log P0+log P3) has length 2|sin θ| in Fermi: the
sum is 2log(cos θ)−log 4 in the metric sec²θ(ds²+dθ²).
For j(m) the published |∂_m log j|≤1/4 gives a local log-ratio
last-term bound (3/2)e^(−2h_yu). Therefore usable pair-aware
local log(A/B) gradient bound is the sum of that first term,
(9/8)|sin θ|, and (3/2)e^(−2h_yu). Outside separated support
use the existing globally valid 45/8 bound. On a genuine cell use
the supremum over the particular connecting paths, not two endpoints.

## Tested separated subdomain and practical subdivision rule

On the already signed nonzero positive ψ slice
 |theta|≤pi/4, 3pi/8≤psi≤7pi/16, positive longitudinal orientation,
and the two earlier real outer boxes of Cartesian halfwidth 1/144,
one may use log-ratio gradient bound 3. Indeed cosθ tan(3pi/8)>
17/10 implies exp(s)>11/3 for spare, whereas both retained
exp(s_i)<6/5 from |p_x|<1/6. Since ds² is dominated by the physical
metric, exp(h_iu)>3 and sinh(h_iu)>4/3. Cauchy or the hemisphere law
gives cosh(d_xy)≤(1+1/36+4/9)/(3/5)=265/108; hence
sinh(d_xy/2)<7/8. The three upper contributions are
 63/32, 27/32, and 1/6, whose sum is less than 3.
All inequalities have exact rational slack (the basic trig
values are algebraic bounds by half-angle).
At fixed ψ, the metric line element per dθ is ≤2.
At fixed θ, per dψ it is
 sec²ψ/sqrt(1+cos²θ tan²ψ)
 ≤1/(cosθ sinψ cosψ)<9.
Here cosθ>7/10, sinψ>9/10, cosψ>19/100.
Thus in this actual subdomain a cell earns certified oscillation
 ℓ≤6 Δθ + 27 Δψ, with rational angular endpoint enclosure if desired.
Allocate bisections in the dimension with maximal contribution to ℓ;
choose the next cell with largest upper-mass times error budget.
The recipe applies uniformly to both outer boxes and no envelopes
for the rest of S or any boundary strips are silently reused.

## Full physical lower on this owned finite support only

The independent conditional fixture at the exact reference pair gives
I(center)>.0019293610230116500854 on this whole positive signed slice.
Its variation bound 3d_x+(5/2)d_y<11/120 across the enlarged outer
boxes gives I>7/4000 uniformly (multiply by 1−11/120).
Thus the true physical normalized contribution of this actual
owned subset is >192(1/40)^2(7/4000) 72^(-4)
=7/895795200000, approximately 7.81e−12. This uses exact normalized
K_xy=(π/4)e^(-h_xy) already present in I and the external normalized
phase factor 128sqrt(π)>192, as independently controlled in v3;
each balanced retained density >1/40. It is a direct lower for this
subset, not a claimed independent addend to the incumbent B64 total.

At whole-mask level, subtraction of a proved slack requires that the
old upper dominate the integral of the exact *same parent Hölder
supplier* and that the refined cells remain within one parent
stratum and an identical owned outer region. Cell-wise positive
lower contributions can be added to an incumbent lower only after
its B64 mask and prior child overlap are checked on the exact same
geometry, or after same-support lower replacement with a proved
nonnegative difference. This fixture alone does not establish
either whole-recomposition premise.

## Why the specific theta16 main dominates the parent exact Hölder sum

This is stronger than inferring domination from the final numerical
period bound. Audit the source of the theta16 positive main only.
Its coarse Fermi tables bound the separate x and y true parent
moments on full folded Fermi strata (for y they may drop j≤1).
Its independent restricted Fermi tables bound the same respective
moments on S (retaining optional positive j majorants); complete
stratum mass at the fallback rows is valid since both attenuations
are ≤1. Taking minima per moment in a covered retained cell
therefore still bounds the exact S-parent moments. Positive
directed roots take these bounds to the exponents 2/3 and 1/3
separately. Before the modulus contraction the rounded rows are
these positive per-site ceilings times the retained-density
angular/radial carrier. The scalar parent objective to which they
apply is therefore H(S_c), not just I(S_c).

The rest of the proof is monotone in that product: exact CRT
sums of rounded nonnegative rows, nonnegative interval-endpoint
weights for exact angle-difference tent pieces, directed decreasing
distance through K_xy=(pi/4)e^(−h_xy), and independent positive
annular density integration bounds (the archived A_{13/4}² factor).
No extra joint j correction enters this mode=0 kernel; correction
modes/rim/direct blocks are distinct positive addends. Consequently
the theta16 main is a certified bound for the total of exact
H(S_c) over its actual retained ownership. Hence conditional parent
Hölder slack on disjoint subsets of that same ownership can be
subtracted analytically from this positive addend, with no need to
replay the global convolution. Conservatively round the corrected
sum outward and do not move the occupancy masks. We have not
announced such a numerically negligible whole update.

The full retained macro pair (32,32), i.e. both fine radial indices
in [32,48), is eligible for such a certificate at every azimuth:
the old/new masks in the contraction only begin at radius index
48 for the first two groups; the explicit supplemental extra
mask does not include (32,32), which is checked from the pinned
source's literal argv. A safe larger method is to certify a
finite Cartesian-box subdivision wholly inside this actual open
macro, with one central fixture or directed all-box separate
moments per box. At box faces or annular seams, measure-zero
overlap is harmless; all positive-volume x/y pieces must be
disjoint. Restrict each ψ event to one of its genuine parent
strata and maintain both theta and longitudinal signs. For a
mixed ownership across other macros use the real radial plus
azimuth-offset masks, not radial indices alone. For a certified
lower relative slack sampled at one reference pair, use proven
probability variation or a valid interval cover; finite sampling
alone is insufficient.
