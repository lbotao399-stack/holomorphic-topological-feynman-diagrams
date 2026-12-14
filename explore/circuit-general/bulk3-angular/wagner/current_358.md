# All 48 first currents on Wagner graph 358 at denominator eight

Use the [unit directions and signs](../README.md#current-and-orientation-conventions).
The [receipt](current_358.json) contains all 16 rows of three
coefficients. This is an exact first-current evaluation at the **same
denominator power eight** as the [bare calculation](358.json).
The ingredient that keeps this power fixed is a shifted scalar
integral with a genuine edge deletion at the endpoint.

## The free entry and its transfer

The full [conservation and symmetry system](../../five-loop-completion/current_relations.py)
has rank 46. In edge-major order the free slots are 41 and 47.
Both use injection at 10 and withdrawal at 11. The second measures
the direct flow on $10\to11$, so its integral is $3K/8$ by the
[chain law](../chain_omissions.md), where $K$ is the bare integral.
The first measures $6\to7$. Denote its integral by $A$.

On the path $3,10,11,5$ write $z$ for the fraction of its resistance
in the middle segment. The reduced source is $z$ times an injection
at 3 with withdrawal at 5. The other chain $2,8,9,4$ sees no source
in this direction. The middle fraction is independent of the total
path resistance and the remaining lengths in the signed kernel.
Indeed in the chain law the three omission probabilities normalized
by their sum have Dirichlet parameters $(1,5,1)$, independently of
that sum. They are precisely the three resistance fractions. Hence
$z$ can be replaced by $5/7$.

Use the two stars at 0 and 6 as in the [bare table](more.md).
At 6, potential elimination equates the flow into 7 to the sum of
flows $2\to7$ and $5\to7$ in the new triangle. These two edges
are private. Neither was present before the move. The other star
does not involve them. With $R_{ij}$ the effective resistance
between $i,j$ in the final six-vertex graph, and $t_{ij}$ the
individual edge resistance, the required multiplier is
$$
 \frac5{14}\left(
    \frac{R_{25}+R_{37}-R_{23}-R_{57}}{t_{27}}+
    \frac{R_{37}-R_{35}-R_{57}}{t_{57}}\right).
$$
For the proof write the voltage difference under a unit dipole as
a bilinear form in the inverse grounded Laplacian and polarize.
This gives $(R_{ad}+R_{bc}-R_{ac}-R_{bd})/2$ between $a,b$
under injection at $c$ and withdrawal at $d$, including coincidences.
Here all seven required pairs are terminal edges.

## Integrating one resistance without raising the level

Write $q$ for the denominator power, $U$ for the tree complement
polynomial, and $a_i$ for scalar powers in the measure
$\prod_i t_i^{a_i-1}/U^q$ on a positive projective chart. Assume
$0<a_i<q$ are integers. For a non-bridge edge $y$ with distinct
endpoints write $U=P+t_y Q$ and $R_y=t_y P/U$. This expression follows
from the weighted tree formula for a dipole along $y$. Hold all
other variables fixed and set the scale on another edge.

For the multiplier $R_y/t_x$ use the following three rules.
All multipliers in the right column are relative to the same
unnormalized projective measure on the specified graph.

| Condition | Change | Multiplier |
|---|---|---:|
| $x=y$ | no change | $(q-a_y)/q$ |
| $x\ne y$, $a_y<q-1$ | $a_x\mapsto a_x-1$, $a_y\mapsto a_y+1$ | $(q-1-a_y)/q$ |
| $x\ne y$, $a_y=q-1$ | $a_x\mapsto a_x-1$, delete edge $y$ | $1/q$ |

Indeed for distinct edges, after removing $1/t_x$ the integral in
$t_y$ is
$$
 \int_0^\infty \frac{t_y^{a_y}P\,dt_y}{(P+t_y Q)^{q+1}}
 =P^{a_y+1-q}Q^{-a_y-1}\mathrm B(a_y+1,q-a_y).
$$
If $a_y<q-1$, comparison with the corresponding ordinary scalar
integral uses $\mathrm B(a_y+1,q-a_y-1)$. At equality the result
is $Q^{-q}/q$, and $Q$ is the Kirchhoff polynomial of the deletion.
For equal edges decrease $a_y$ by one in the **power of the
integrand** on the left, retaining $q+1$ in the denominator. The
result has beta factor $\mathrm B(a_y,q+1-a_y)$, proving the
first line.

The split into seven terms requires separate convergence. For graph
358 every distinct-edge row has $a_x\ge2$, so all resulting powers
are positive. The program checks the strict pair and triple cuts
in the [completed position graph](README.md#position-integral-and-four-anchors)
for all shifted shapes. This suffices for all collision clusters of
the seven vertices, by considering the smaller side and including
infinity. The positive one-variable identities above then prove
integrability of the seven terms separately. No regularized
subtraction is used.

## Arithmetic and replay

The [calculation](current_358.py) takes the 25,800 archived terms
and the seven shifts to 180,600 rows. There are 33,063 edge deletions,
including every term on the $35$ shift. They count with the same
position normalization on the surviving edges. The 103,124 different
position shapes give 100,383 nonzero coefficients after collection.
Use the same three finite anchors $1,2,7$, isolated vertex 4 and
linked pair $3,5$ throughout, even when their link disappears. The
[spectator equations](cascade.md) and [inverse equations](inverse.md)
eliminate all interior terms. Of 534,228 terminal rows, 130,284 use
paths and 403,944 use products. There are 97,170 collected path pairs.

The 31,904 plane rows give
$$
 A=-\frac{5457154944707}{219013326766080000}
   -\frac{2463685447}{84495882240000}\zeta(3)
   -\frac{3889}{651974400}\zeta(3)^2
   +\frac{338713}{5120962560}\zeta(5).
$$
Back substitution and direct checking of all 303 equations from
the original incidence and eight graph symmetries give rank two of
the resulting formal period rows. The 48 entries have 20 positive,
23 negative and five zero signs, certified with the
[Euler bounds](../direct.py). For any further powers of the
$10\to11$ dipole in the same direction, the response on $6\to7$
is zero on every tree containing $10\to11$. The chain formula
therefore gives the exact moments
$$
 \int y_{13}^{2}(y_{15}^{2})^m\,dK
       =\frac{(3)_m}{(9)_m} A ,
 \qquad m=0,1,2,\ldots ,
$$
where $dK$ denotes the original signed measure.

The [independent calculation](../../../../notes/reviews/2026-12-13-current358.md)
checks the seven shifts directly in position powers and sums both
real integration sectors separately. Run here with fresh directories
for the bare input and the marked calculation.

~~~sh
set -e
export SV_WMAX=9
bare=$(mktemp -d)
archive=$(mktemp -d)
python3 -B scalar.py "$bare" 358
source="$bare/358.scalar.json"
python3 -B current_358.py "$source" --archive "$archive" | cmp - current_358.json
cd ../../../../notes/reviews
python3 -B 2026-12-13-current358.py "$archive" "$source" | cmp - 2026-12-13-current358.json
~~~

After the terminal or plane preparation checkpoint pass the same
arguments and add `--resume reduced` or `--resume prepared` respectively.
