# One interior diagnostic at tau=1/2: directed two-circle trapezoid

Use exactly the template, anchor labels, signed rows and pinned k=1 true-side
beta intervals in KAK_DOUBLE_PARSEVAL.md and the axial receipt. Define F
to be the original signed A−E two-angle integrand, stripping the common
positive folded/phase constants and dividing the mark weights by pi as in
KAK_DOUBLE_PARSEVAL.md. In particular the exact Poisson numerator, with
the site powers, is retained in F. No numerical normalization or sign
prediction is used. Test only tau=1/2 with (N_z,N_w)=(1024,512).

## Separate annuli; no joint annular approximation necessary

For each row analytically continue the paired denominator factors
L(z,w) and L^#(1/z,1/w), where # means conjugate coefficients, not
conjugate the variables. Use the holomorphic powers anchored on the real
torus: on either separate annulus the continued factor relative to its
real-torus value is 1+e, |e|<1, with continuous logarithm. This gives a
single-valued continuation of the paired powers (the log ratios have
zero winding, and relative ratios on each radial segment agree with
analytic continuation). Equivalently the individual factors have zero
winding by their affine factorizations and roots outside the disks.

For outer z with w on its unit circle, the factorization is
L=(1+tau a w)(1-conj(xi)z B_tau(a w)). The template satisfies |a|<751/1000,
so |B_(1/2)(a w)|<91/100 by the disk Mobius radius bound. On the annulus
17^-1*16 <= |z| <= 17/16, the relative change for each of the two paired
factors is <= (1/16)(91/9)=91/144<2/3, comparing at the same real angle.
The numerator is unchanged. Since the total denominator exponent is
20, the modulus of each continued row is bounded by 3^20 times the
real positive row.

For internal w with z on its unit circle use
L=(1-conj(xi)z*tau)+aw(tau-conj(xi)z). On |z|=1 the multiplier ratio
has modulus one before |a| because |tau-conj(xi)z|=|1-conj(xi)z*tau|.
On 8/9 <= |w| <= 9/8 the denominator relative changes are <=
(1/8)(751/249)=751/1992<2/5 for both factors. The modulus of each row is
therefore bounded by (5/3)^20 times the real positive row.

At the real sample both angles merely orient the boosted real
configuration of radius <91/100. Each normalized physical Poisson
factor is bounded by (1+.91)/(2(1-.91))<11. All mark beta upper bounds
are <1, and the sum of absolute signed weights is six. Thus convenient
annulus bounds on |F| are M_z=6*11^10*3^20 and
M_w=6*11^10*(5/3)^20. No near-cancellation is credited to these bounds.

If |f|<=M on both boundary circles R and 1/R, its Laurent coefficients
satisfy |c_l|<=M R^(-|l|), and its N-point normalized trapezoid differs
from c_0 by at most E=2M/(R^N-1) by exact geometric summation. Apply
the two inequalities only at real values of the other angle. If A is
exact averaging and T trapezoid averaging, expand
T_z T_w-A_z A_w=(T_z-A_z)T_w+A_z(T_w-A_w). Each outside averaging operator
preserves a uniform absolute bound. The final absolute alias debit is
the following exact rational number (never presuppose its floating
approximation in the certificate):

    E_total = 12*11^10*3^20/((17/16)^1024-1)
            + 12*11^10*(5/3)^20/((9/8)^512-1).

## Directed finite arithmetic design (not run)

1. Use fixed dyadic outward-rounded real intervals (start/freeze 96
   fractional bits) and complex pairs. Construct roots-of-unity
   intervals by positive half-angle square roots from i, iteratively
   halving to the 1024th root. Square roots via integer isqrt with an
   outward upper increment, using symmetry to generate one quadrant
   and rotate exactly; form the 512th set by even powers.
2. At each sample compute the nine positive Poisson factors via exact
   normalized disk formula, with positive denominator lower guards.
   All row exponents are integer multiples of one quarter: precompute
   each positive fourth root by two directed square roots and the small
   integer powers, then multiply the required factors. An optimization
   without changing the enclosure is to reuse each mark's un-tilted
   product and all six required signed monomials, still by directed
   positive operations. Sum all actual signed rows with the same fixed
   true side weights and use the original row signs, not absolute rows.
3. Directed dyadic integer totals permit streaming; no 2D table is
   needed. Divide each endpoint sum by 1024*512 in its direction, then
   widen by E_total. Check unit-root construction encloses the anchors,
   positive denominator guards, and exact zero-mode of the constant
   and of z,w separately in a smoke test. On the frozen diagnostic
   report strict sign only if the complete interval excludes zero;
   no additional tau or precision retry is part of this design.

The arithmetic count is 524288 samples and about 4.7 million anchor
factors (9 per sample). If compiled with directed fixed-precision
integer arithmetic this is one bounded streaming calculation; budget
estimate 120 seconds / 256 MiB, not benchmarked. Pure Python Fraction
at every sample is not proposed. Pairing conjugate points for the
labelled reflection symmetry may further reduce samples but is not
required and must not be assumed in the first implementation. Runtime
and final interval width remain unverified. No execution, sign claim,
whole-Haar inference or publication.
