# Exact Busemann transfer cut-rate ceilings and canonical optimum

Companion to the ordered-height graph compact-tail theorem and
the independent actual rim asymptotics. This is an optimization
statement within independent angular/height cut majorants, not
an obstruction to sharper direct angular integration.

On a positive damped pair ij, transfer real ideal-anchor powers
t_{ij,a}=-t_{ji,a} by writing the factor ratio between its
two sites. For each anchor |log P_a(i)-log P_a(j)|<=h_ij, so the
total damping spend is at most the sum of absolute transfers.
If the sum is <=a_ij, the residual nonnegative pair damping is
a'_ij=a_ij-sum_a |t_ij,a|. Only the transfer divergence changes
a site's anchor exponents s_ia and total S_i. Write
(β'_i\le S'_i-1) and
(β'_i\le S'_i-2s'_{ia}) for each anchor (critical angular logarithm
can be handled by arbitrarily small strict loss when necessary).
Then all nonnegative damping and cut constraints and the objective
maximize (λ\) with (γ'(A)\geλ) for marked cuts are a finite rational
linear program for rational exponents. Use positive and negative
parts as explicit variables for each transfer. Unmarked cuts must
remain strictly positive for the total envelope; a rational floor
may be imposed or strict postchecked.

There is a simple exact ceiling requiring no optimization:
for any nonempty cut A and any fixed common anchor a,
[
 \gamma'(A)\le
 \sum_{i\in A}(S_i-2s_{ia})+\sum_{ij\text{ crosses }A} a_{ij}.
]
Indeed the difference between original and transformed first sum
depends only on the transfers across the cut. The signed coefficient
of a crossing anchor transfer is either +1 or -1; its upper
contribution is at most its absolute damping spend, canceled by
the same reduction in a'. The analogous S_i-1 ceiling is immediate:
all coefficients of crossing transfers then equal +1 or -1
depending on orientation. No assumption on signs of resulting
anchor powers is needed for the height theorem.

For real canonical K5 at 2244343341 the original site powers are
x=(3/2,1/2,1), y=(3/2,1,1), u=(1/2,2,1), and pair damping rates
(1,1,1/2) on (xy,xu,yu). The exact ceilings give:
* gamma'({x})<=2 and gamma'({y})<=2, using anchor 0.
* gamma'({x,y})<=2, using anchor 0 simultaneously on both vertices.
* gamma'({u})<=1, using anchor 3.
The old nonnegative transfers realize the balanced site powers:
on xu move 3/8 of anchor0 from x to u and 5/8 of anchor3 from u to x;
on yu move 3/8 of anchor0 from y to u and 1/8 of anchor3 from u to y.
These consume the full 1 and 1/2 on xu and yu, leaving rate 1 on xy.
Then beta_x=beta_y=beta_u=1 and the four ceiling cuts are attained exactly.

Thus for the marked retained set x,y the best obtainable power within
this method is 2. Moreover any feasible transfer attaining the power
must still have both rates of nested prefixes x and xy equal to 2
(and similarly y then xy). In the ordered-height positive majorant
these repeated active rates force at least one logarithm. No alternative
single Poisson/Busemann transfer can remove that logarithm while
retaining exponent 2. For the spare terminal the best power is 1.
The independent physical rim asymptotics actually show the same
powers/log in the canonical integrand and have explicit positive
leading coefficients; they do not rely on this optimization.
