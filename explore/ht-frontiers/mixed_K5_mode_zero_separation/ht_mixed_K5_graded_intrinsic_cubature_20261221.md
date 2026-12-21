# Graded intrinsic cubature with high-order positive nodes for physical K5

Scope: true scalar projected mode zero of 2244343341, ordinary
xy and xu, half yu, with its fixed-real positive measure. This
is an explicit polynomial upper on the number of ideal certified
outer evaluations, not a completed numerical or archive replay.
The zero-mode angular evaluations and the angular precision and
integer arithmetic costs are not included in this count.

Use the balanced profiles and exact radial marginal from the
independent rim proof; use the intrinsic chart family and the
uniform complex radius \(c\min(1,d)\) for minimum pair distance
\(d\) from the hyperbolic compact proof. The proof of that radius
works for independent complex perturbations of each of the six
chart coordinates of common magnitude bounded by the radius:
only a uniform bound on each local site displacement was used.
The prefactor and both bound-preserving transfers are unchanged.

## Height-dependent positive collision cover

Fix a height floor \(\epsilon\), let \(a\in(0,1/4)\), and choose
\(0<\beta<1/4\), say \(1/8\). For each ordered site height \(s\)
define
\[
 b(s)=a(\epsilon/s)^\beta,\qquad \epsilon\le s\le1.
\]
For a selected pair \(i,j\), charge the set
\(h_{ij}<C b(R_i)\), with any fixed \(C>0\); restrict both sites
to the height-truncated domain. Independently of the other sites,
the ball estimate of the preceding proof gives
\[
 \int_\epsilon^1 O\!\left(b(s)^2/s\right)\,ds
 \le O\!\left(a^2/(2\beta)\right).
\]
Indeed the radius is uniformly small, the conditional balanced density
is bounded by a constant times \(1/s\) on this ball, the area
is \(O(b(s)^2)\), and the conditioning-site height marginal is
at most \(ds\). The physical normalization, third-site mass,
damping and transferred factors can be charged as constants.
A fixed enlargement of the conditional radius merely multiplies
the constant. The three selected pair tails use positive union
bounds (no subtraction or independence assumption). Low-height
rim charges remain \(O(\epsilon)\) with explicit constants in the
independent rim proof. This grading removes the uniform intrinsic
collision logarithm without assuming a smaller margin at the rim.

## Disjoint recursive rule

Truncate by \(\rho\le L\) with integer \(L\) giving
\(\operatorname{sech}L\asymp\epsilon\), with the profile based on
the actual floor. Take the five exact central charts plus the
radially rescaled annulus rectangles from the preceding proof.
Their metric upper and lower distortion constants are universal on
their respective coordinate grids, and box areas are comparable to
the square of coordinate width. In all chart products begin with
three site rectangles of comparable coordinate widths, and
recursively bisect all six coordinates of a visited product cube.
Write \(h\) for maximal coordinate half-width, comparable
uniformly at each level to the global dyadic scale.

At each triple cube choose a nearest pair at its center. Use \(d\)
for the nearest distance and \(s\) for the height of its endpoint
with smaller fixed site index. If \(d\ge B h\), accept, where \(B\)
is a sufficiently large fixed constant for the analytic radius.
If \(d<Bh\) and \(h\le c_2 b(s)\), reject, with a fixed \(c_2>0\).
Otherwise refine into its 64 children.
Changes of intrinsic distances are \(O(h)\) within one cube.
Also \(\log R\) is 1-Lipschitz, hence \(b(R)\) changes by at most a
uniform constant factor in each parent/child. It follows that every
rejected cube lies in the positive collision cover just proved,
with enlarged fixed \(C\); every accepted cube has complex
polydisk radius at least \(12h\) if \(B\) is chosen large enough
(and initial chart rectangles subdivided a fixed number of times).
The rule uses the actual minimum pair; no claim that pair stays
nearest through a cube is needed. Comparisons can use enclosures:
accept only from a lower bound \(d\ge B h\); for the other branches
use a certified fallback if a threshold is straddled, using two
overlapping guard constants and evaluating distances/heights to
sufficient absolute/relative precision. This only modifies fixed
\(B,c_2,C\). Since \(b(s)\ge a\epsilon^\beta>0\), the recursion ends.
Accepted and rejected leaves are disjoint except boundaries.

## Certified high-order cubature on each accepted cell

Let \(f\) be the full normalized Cartesian chart integrand with
\(f(0)=1\) at its center, positive on the real cube; all physical
Jacobians and site factors are included. On the polydisk of radius
\(12h\), \(f\) has a universal bound \(M\), with a positive
universal lower bound on the real cube by enlarging \(B\) if needed.
The latter follows directly by the same ratio estimates used in
the complex-radius proof: each actual angular denominator or
positive site factor changes by at most a fixed small relative
amount, and the positive angular integral preserves ratio bounds.

By multivariate Cauchy the total-degree-\(m\) Taylor tail on the real
cube is bounded by
\(M\sum_{k>m}\binom{k+5}{5}\,12^{-k}\le C_3\,2^{-m}\).
The inequality follows by majorizing with \(2^{-k}\) times
the convergent series \(\sum_k \binom{k+5}{5}6^{-k}\).
Tensor positive Gauss-Legendre with at most \(m+1\) points per axis
has total normalized weight one and integrates that polynomial
exactly. The true cube mean differs from the exact quadrature
value by at most twice the tail bound (the true and quadrature
positive means each have operator norm one). Restore volume and
the center amplitude. The sum of these prefactors is bounded by a
uniform constant times the true total physical mass by the
positive lower ratio, so total analytic error is \(O(2^{-m})\).
Algebraic nodes and weights can be enclosed and the required real
kernel values evaluated to prescribed accuracy on compact accepted
cells; this finite theorem separates that cost from the number
of outer evaluation locations. In particular it does not use
sampled cancellation or evaluate a signed tail outside its domain.

## Count of visited leaves; height shell reweighting

Set \(A=\epsilon^{-1}\), comparable to the hyperbolic area of the
truncated disk. Coarsest site charts number \(O(A)\) and need
\(O(A^3)\) initial products. At scale \(h\), all visited finer
triple cells came from a parent with one near pair,
\(d_{\rm parent}<O(h)\); that pair's centers are still within
\(O(h)\) for the children. The parent also satisfied
\(h\gtrsim b(s)\) for the endpoint height of this selected pair,
up to universal constants from comparable coordinate widths
and the height Lipschitz bound. Keep the parent's witness pair
for the count, whether or not it is nearest for the child.

For a height shell \(s\asymp r\) (geometric shell widths fixed),
site centers number \(O(r^{-1}h^{-2})\). This follows from
annulus area and disjoint comparable-area boxes, enlarging the
shell by \(O(h)\) near a chart boundary. For each endpoint, the
number of scale-\(h\) partner cells within \(O(h)\) is \(O(1)\):
all comparable-area disjoint partner boxes sit in a single
intrinsic ball of area \(O(h^2)\), also across chart seams.
The third site contributes \(O(Ah^{-2})\).
Thus the shell's finer count over all permitted levels is
\(O(A r^{-1} b(r)^{-4})\), since the dyadic sum of \(h^{-4}\)
for \(h\gtrsim b(r)\) is dominated by its last term. Sum over the
three possible pair witnesses, and sum the heights:
\[
 O\!\left(Aa^{-4}\epsilon^{-4\beta}
          \sum_{r\asymp 1,\,1/2,\ldots,\epsilon}r^{4\beta-1}\right)
       = O(A\epsilon^{-1}a^{-4}).
\]
The last equality is where \(\beta<1/4\) matters; it gives a
dominated geometric sum at the rim, rather than a logarithm.

For absolute tolerance \(\tau\downarrow0\), choose
\(\epsilon\asymp\tau\), \(a\asymp\sqrt{\tau}\), and
\(m\asymp1+\log(1/\tau)\) after sufficiently conservative constants
in the separate remainder budgets. The visited cubes number
\(O(\tau^{-4})\) including the coarsest ones, and the certified
outer locations number
\[
             O\!\left(\tau^{-4}(1+\log(1/\tau))^6\right).
\]
This is below the previous uniform intrinsic exponent 15/2.
It is not near-linear; initial \(A^3\) products and near-pair
disjoint product growth are explicit. It leaves open a cheaper
method that integrates the spare before forming the triple
product or obtains a sharper analytic contribution from the
physical spare rim. No whole-period endpoint, exact period,
all-mode extension, or practical wall-clock estimate is claimed.
