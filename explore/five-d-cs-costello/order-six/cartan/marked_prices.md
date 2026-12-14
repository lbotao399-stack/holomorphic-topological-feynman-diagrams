# Simultaneous rank bounds after the five-loop integrations

Combine the [cube](rank_prices.json), [triangle](triangle_prices.json)
and [nonplanar](primal_prices.json) prices. Keep the normalization
of the marked part of [the folded equation](fold.md#five-loops-with-a-distinguished-square-root).
Write each integrated contribution as
$$
 \frac{\pi n^2}{10^{12}}Q(n^2),\qquad Q(s)=q_2+s q_4+s^2 q_6 ,
$$
before the overall $1/(6\pi^3)$. The subscripts on the coefficients
refer to powers of rank. Use the same convention for sums of
contributions.

## Simultaneous directional constraints

For each distinguished-edge orbit take the full list of directions
from its price file. Use all four nonnegative sums in each row,
the lower estimates of the positive and negative parts followed
by the upper estimates in the same order. Thus a row $(a,b,c,d)$
with direction $v$ constrains the three coefficients by
$$
 a-d\ \le\
 \frac{14370048000\cdot2^{112}}{10^{12}}
        v\cdot(q_2,q_4,q_6)
 \ \le\ c-b .
$$
On both nonplanar cores include the equality $q_6=0$.
These inequalities give a compact polytope, since the positive
coordinate directions are included, and the integrated triple
belongs to it. Each linear extremum is attained where three
independent bounds are tight. Indeed if the tight normals fail
to span, a small displacement perpendicular to them is feasible
in both directions. At a maximizing point it preserves the
objective, so extend it to another tight bound. The argument
includes the case of a lower-dimensional polytope.

The [calculation](marked_prices.py) intersects triples of boundary
planes by the exact adjugate formula and rejects any point violating
any constraint. It then evaluates each new direction at all these
vertices for each orbit, sums the intervals and rounds outward
once. No independence of graph periods is needed.
The [receipt](marked_prices.json) uses the strings of core numbers
for sums, and a core number followed by an edge number for
individual orbit counts. The directions $(1,s,s^2)$ and $(0,1,2s)$
give $Q(s)$ and $Q'(s)$.

If $q_6<0$ throughout, a test with both upper bounds strictly
negative stays successful as $s$ increases. The code brackets this
condition by doubling and bisects on the hundredth grid.
On a successful half-line $s\ge s_0$ the negative bounds for
$Q(s_0),Q'(s_0),q_6$ imply
$$
   n^2Q(n^2)= n^2 Q(s_0)+n^2(n^2-s_0)Q'(s_0)+n^2(n^2-s_0)^2q_6
$$
has strictly negative value and strictly negative derivatives of
all orders through six for $n\ge\sqrt{s_0}$. Each factor on the
right other than its scalar coefficient has nonnegative derivatives
there, and the three terms cover every order through six strictly.
This also applies to the planar subtotal.

## Planar controls

In the same units, the simultaneous intervals imply

| Cores | $s_0$ | Upper $Q(s_0)$ | Upper $Q'(s_0)$ | Upper $q_6$ |
|---|---:|---:|---:|---:|
| 3 | $1941/100$ | −636358 | −106916046 | −3156426 |
| 1, 3 | $2001/100$ | −883698 | −126354119 | −3889089 |

These bounds refine [the direct interpolations](triangle_prices.md).
The calculations refer only to the integrated marked contributions.
The unmarked and six-loop terms are separate.


## All 149 placements

The eleven orbits together satisfy
$$
\begin{aligned}
 -1391105934&\le q_2\le3622807750,\\
 -416795663&\le q_4\le124343535,\\
 -10565197&\le q_6\le-3889089.
\end{aligned}
$$
At $s_0=1831/50$, direct evaluation on the same vertices gives
$$
 Q(s_0)\le-1328220,\qquad Q'(s_0)\le-169010556 .
$$
Thus for $w\ge0$
$$
 \boxed{Q(1831/50+w)\le-1328220-169010556 w-3889089 w^2 } .
$$
The full integrated marked sum and all six derivatives with
respect to rank are strictly negative for $n^2\ge1831/50$
and $n>0$. In particular this holds at all integer ranks
$n\ge7$. The endpoint controls
$$
 -27139987499\le Q(36)\le110658188,\qquad
 -43894219542\le Q(49)\le-2908973342
$$
leave the sign at rank six open.

Reproduction from the three price receipts takes no further integrations.

~~~sh
python3 -B marked_prices.py | cmp - marked_prices.json
~~~
