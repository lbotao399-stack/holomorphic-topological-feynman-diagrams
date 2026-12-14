# Internal check of the integrated marked sum and loop separation

We checked the [nonplanar pricing code](../../explore/five-d-cs-costello/order-six/cartan/primal_prices.py),
including its [initial elimination](../../explore/five-d-cs-costello/order-six/cartan/primal_prices.hpp).
Inverting the twelve lengths replaces five cotree edges by seven
tree edges. In the logarithmic measure the powers become $q-\alpha_i$
with sum $7q$ at $q=15/2$. The average incident sum is $7q/4$.
At equality $S=2q$, the initial gamma ratio cancels the three
incident gamma factors in the prefactor, leaving precisely the
three opposite powers. For $q<S<2q$ the strict split conditions,
direction of rounding and normalization agree with the later
seven-vertex estimate. The primal graph substitution affects the
upper estimate. The Gaussian lower estimate retains the original
cotree list. The additional zero column for rank power six on
cores 0 and 2 follows from the marked numerator calculation.

The [independent script](2026-12-14-nonplanar.py) reads the three
price receipts directly. Across all eleven orbits it compares row
counts and hashes with the merged inputs and verifies zero misses.
It uses a different proof from
[intersecting triples of planes](../../explore/five-d-cs-costello/order-six/cartan/marked_prices.md).
If a measured vector $v_i$ has lower and upper bounds $l_i,h_i$,
write a desired vector as $v=\sum_{i=1}^3 a_i v_i$. This gives
the upper bound $\sum_i\max(a_i l_i,a_i h_i)$ by linearity.
Enumerate all independent triples and keep the smallest such
bound for each orbit. The script reconstructs each chosen
linear combination as an integer identity. No completeness
claim for this search is needed.

This gives $Q(0)\ge47015590$ and $Q(9)\ge84675$ on orbit $0:8$,
so that orbit contributes positively for $0<n\le3$. For all
149 marked placements together the certificate at $s=1831/50$ is
$$
   Q(s)\le-1328220,\qquad Q'(s)\le-169010556,\qquad
      [s^2]Q\le-3889089.
$$
Here the marked integral before its common fold factor is
$\pi n^2 Q(n^2)/10^{12}$. Expanding at this $s$ proves strict
negativity of the sum and all its derivatives through six on the
stated half-line.

## The two loop signs

The [loop split](../../explore/five-d-cs-costello/order-six/cartan/loop_split.py)
identifies the twelve marked disks with cut classes $0,1,2,6$.
We recomputed the signed upper numerator on the 75 other disks
from three raw price tables. The common denominator there is
$512\cdot2^{112}\pi^3$. Adding the eight positive cuts uses the
lower endpoint for $\pi$ in their denominator. The negative
terms use the upper endpoint. The successive upper integers
after multiplying by $10^{20}$ are

| Disk count | Included last | Upper |
|---:|---|---:|
|83|Eight positive cuts|$-94999668482$|
|84|1055|$-211825540678$|
|85|1385, exact|$-3242268140723$|
|97|Twelve marked disks|$-42646983458738$|

The last row uses the unrounded bound on the sixth power.
In $T_6(1)$ the marked coefficient is divided by $10^{12}\pi^2$.
The additional factor $1/6$ belongs to the later conversion to
the sixth Taylor coefficient. Applying the two explicit conversions
gives upper integers $-11386915688863925$ and $-2564668495919732$
at orders six and seven in the same units. These signs are separate
from the exact negative subtraction carried by disk 1385.

The simultaneous sum, loop split and
[seventh-order bound](../../explore/five-d-cs-costello/order-six/cartan/loop_seven.py)
replays match their receipts. At $t=147/250$ the last calculation
uses the two checked color and volume digests and the updated
absolute sixth-order bounds in all tree products. The sufficient
integer thresholds for the complete sixth and seventh orders are
respectively 1470 and 12343. This review checked the pricing
algorithm and recombined its receipts without repeating the
40,687,618 individual nonplanar price computations.

From the repository root the independent check is

~~~sh
python3 -B notes/reviews/2026-12-14-nonplanar.py | cmp - notes/reviews/2026-12-14-nonplanar.json
~~~
