# Frozen upper-moderate DN sign bridge (not executed)

Target λ=[1,2], h=[1,2], equivalently p=[1,4], strict J<0. Fixed
16x16 start, adaptive rational bisection depth 8 and 8192 visits.
Any terminal nonpass stops; one 20+1s process /512MiB only after Go.
Check SHA256SUMS, capture fresh logs using:
 (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
No theorem for 4<p<729, no publication.

Saved moderate log parse (no physics rerun): exactly 64 sorted
contiguous closed intervals on h=1 from λ=1 to 2, each J−; largest
upper J endpoint −3864890018621/2^48. Combined with the early
increasing strip and moderate J/DJ cover, exactly one critical
point occurs in 0<p<=1, a strict simple maximum there. Further
critical points at p>1 were not excluded by that audit.

Upper-moderate method: degree 80 erfc series, split parity. For
h≤2, first omitted envelopes bounded respectively by
  2*82*(81/2)^3*2^81/40!, 83*41^3*2^82/41!.
The two-step ratio is ((n+3)/(n+1))*((n+2)/n)^3*8/(n+2), decreasing
from n=81 and <1/8. Thus sum is bounded by 8/7 times their sum,
below 10^−12 for all four center quantities. Use Machin's exact
pi identity with alternating arctan series to control coefficient
c=2/sqrt(pi), directing every remaining operation.

To avoid interval dependency from evaluating the alternating h
series on a whole cell, use midpoint evaluations and exact first
variation d/dh=2D/h. For h≥1, d²/dh²=(4D²−2D)/h². For scalar
D^n A, the unsigned bound for n≥1 is Fubini(n)=Σ_k S(n,k) k!,
using |D^n exp(-y)|≤Σ S(n,k)y^k exp(-y)≤Σ S(n,k)k!. Explicit
n=1,2,3,4 give 1,3,13,75. Therefore the h-second derivative
bounds for H,G,DG are 14,58,326 times the exact modal mass; these
give analytic Taylor remainders w²/2 for halfwidth w. The omitted
linked tail (j>=13) enters only after the full retained modal boxes
are computed and has the same global physical envelope as before.

## Precision correction (not run)
This capsule uses 192 binary fixed-point bits. Each derivative coefficient
is assembled as an exact Fraction, including its full (n/2)^k factor,
before rounding; odd coefficients still carry the common interval c.
The Machin enclosure is rigorous but not guaranteed 192-bit narrow.
Its actual lo/hi are propagated directed, never rounded to a point.
Tail et is formed and checked as a Fraction before outward rounding in
iv(-et,et); precision cannot silently drop it. The linked tail is
treated equivalently. No analytic tail assumptions are changed.

The first implementation's 48-bit quantization and early rounding of
small coefficients introduced potentially large outward enclosure widths
under multiplication by h^n, n<=80. This accounts for a loss of
resolution, not unsound bounds: all 48-bit operations and parameter errors
were rounded outward. The original first unresolved receipt is included
unchanged. No conclusion from that straddle is imported into this run.
