# Cold audit and asynchronous improvement of intrinsic K5 mode-zero count

Same canonical fixed-real 2244343341 projected scalar mode zero,
ordinary xy/xu and half yu. This audits the \(\tau^{-4}\) cube count
and gives a separate \(\tau^{-3}\) product-cell bound. No replay,
all-mode conclusion, arithmetic-runtime estimate, or archive endpoint.

## Cold audit of simultaneous bisection

Use coarsest uniform-comparable chart widths. For the five exact
central charts metric constants are finite and nonzero, including
their seams; away from the center, rescaled annuli have both width
and area Jacobian bounded above and below independently of height.
Hence a site box at common scale \(h\) has area comparable to \(h^2\);
the disjoint chart convention ensures boxes remain disjoint except
boundaries. A shell of height \(R\asymp r\) with fixed ratio bounds
has area \(O(r^{-1})\). A box with center in that shell lies in a
uniformly enlarged shell since \(\log R\) is 1-Lipschitz; counting
by area remains safe across seams. The ball search counts \(O(1)\)
partner centers at distance \(O(h)\), by putting their disjoint
boxes inside an \(O(h)\) ball. The third arbitrary site has
\(O(\epsilon^{-1}h^{-2})\) options. Retain each parent's offending
edge when counting all children, so no assumption about a child's
nearest edge enters. Counting each witness separately is a finite
factor three. Don't assume parent and child heights identical:
the height ratio is bounded universally and thus so is the cutoff
ratio. The earlier order \(O(A^3)+O(A\epsilon^{-1}a^{-4})\),
\(A=\epsilon^{-1}\), follows. This remains valid if final cells
failing the comparison are rejected with positive buffered charges,
not silently dropped.

## Asynchronous rule

Use the same coarsest product chart rectangles and site cut
\(b(s)=a(\epsilon/s)^\beta\), now with \(0<\beta<1/4\)
(as previously, up to \(1/2\) would suffice for the new count).
Let \(h_i\) be the maximal coordinate half-width of the current
site box, comparable to its smaller half-width with fixed chart
constants. Test all three pairs. An offending pair is one with
\(d_{ij}<B\max(h_i,h_j)\); take any certified offending pair,
not necessarily the nearest. If none offends, accept. For an
offending pair let \(i\) be the endpoint with larger width (fixed
tie break). If \(h_i\le c b(R_i)\), reject; otherwise bisect both
coordinate axes of site i alone, creating four children. Overlap
guards and certified interval comparisons can use two separated
thresholds, changing only constants. Coarsest site widths are
bounded above and below by absolute positive constants, and
may be reduced by a fixed amount before starting.
Every site scale is bounded below by a fixed multiple of
\(a\epsilon^\beta\), so the process ends. A rejected leaf lies in
\(d_{ij}<C b(R_i)\) for all its points; the previously proved
radius-dependent collision cover costs \(O(a^2)\). Heights of
the two ordered site choices are not silently identified: one
can charge the six ordered events, or use bounded height ratio
on the intrinsic small-distance cover.

On an accepted product box the angular ratio proof works on a
complex polydisk with site radii \(12h_i\): for edge \(ij\)
the sum of the site displacements is \(O(\max(h_i,h_j))\),
which is small compared with its own \(d_{ij}\) (and uniformly
small for distant pairs after the coarsest subdivision).
Thus the positive high-order tensor Gauss certificate remains
valid, including the unequal axis widths. No evaluation
approximation has been substituted for the true kernels.

## Volume bound on terminal leaves

At any point \(p\) of a leaf, define \(d_i(p)=\min_{j\ne i}d_{ij}(p)\).
There is a uniform \(c_*>0\) such that
\[
 h_i\ge c_*\max\{b(R_i(p)),\min(1,d_i(p))\}.
\]
If i was never split its initial scale supplies the bound.
Otherwise examine **its last split**. It was split as the larger
endpoint of some offending pair \(i,j\). At that ancestor the
pair center distance and both endpoint coordinate widths were
bounded by constants times the ancestor \(h_i\). Every later
point of the leaf in both endpoints remains in those ancestor
site boxes, so its pair distance is at most a constant times
that ancestor \(h_i=2h_i^{\rm leaf}\). The split was allowed only
because its width exceeded a fixed multiple of the threshold
in the ancestor, and thresholds at the leaf points differ by
at most a uniform constant factor (Lipschitz logarithmic height).
This proves the asserted two lower bounds, including rejected
leaves and in the presence of later splits of the other sites.
Consequently each leaf contributes at most a universal constant
times the integral over itself of
\(\prod_i\max(b(R_i),\min(1,d_i))^{-2}\) against product
hyperbolic area: the product of \(h_i^{-2}\) integrates to a
comparable constant on that leaf and is pointwise bounded by
the displayed density. Leaves are disjoint even if the split
choices differ. All internal visited nodes branch into four;
their number is controlled by leaves plus the initial products.

Let \(A=\epsilon^{-1}\), which bounds truncated area up to a constant.
The part where minimum pair distance is \(\ge 1/2\) contributes
\(O(A^3)\). On the other part designate a nearest pair \(x,y\)
(one of three, ties arbitrary) and write \(r=d_{xy}<1/2\).
Their factors in the density are at most
\(C\max(b(R_x),r)^{-4}\), since \(b(R_x)\) and \(b(R_y)\) are
comparable for distances \(\le1/2\) and each nearest distance
equals \(r\). For the third site set \(t=\min(d_{xu},d_{yu})\ge r\).
Dropping its cutoff floor, the integral of its factor is at most
\(C(A+1+\log(1/r))\): partition by the nearest of x and y and
integrate polar areas \(2\pi\sinh t\,dt\) from \(r\) to 1 with
weight \(t^{-2}\), and use unit weight outside. Now integrate y
over its polar disk around x (enlarging beyond the cutoff rims
only in this conditional integral). Since \(\sinh r\le C r\)
on this disk, the x-fixed bound is
\[
 C\int_0^{1/2}\frac{r(A+1+\log(1/r))}{\max(b(R_x),r)^4}\,dr
 \le C' b(R_x)^{-2}\{A+1+\log(1/b(R_x))\}.
\]
The elementary inequality follows by splitting at \(b\): below it
integrate \(r(1+\log(1/r))\), and above it \(r^{-3}(1+\log(1/r))\).
The x-area height marginal is \(2\pi\,ds/s^2\); hence
\(\int b(R_x)^{-2}dA\le C a^{-2}/\epsilon\) because \(2\beta<1\).
Also \(\log(1/b(R_x))\le\log(1/a)+\beta\log(1/\epsilon)\).
Therefore total visited product cells have bound
\[
 O\!\left(A^3+A a^{-2}
       \{A+1+\log(1/a)+\log(1/\epsilon)\}\right).
\]
At the earlier tolerance choices \(\epsilon\asymp\tau\) and
\(a\asymp\sqrt{\tau}\), this is \(O(\tau^{-3})\), with
\(O(\tau^{-3}(1+\log(1/\tau))^6)\) outer Gauss locations.
Counts reflect accepted and rejected leaves and therefore all
visits, not a hypothetical optimal mesh. Collision and rim
omissions are separately positively charged, same as before.
The initial count itself is cubic at this common height floor,
so a further improvement needs a different treatment of the
far three-site product or a sharper effective spare tail.
