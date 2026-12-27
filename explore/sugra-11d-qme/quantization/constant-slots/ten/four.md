# Four strict vectors in the two-wave calculation

The first two exceptional rows of [normal transport](transport.md)
have tensor $\Lambda^2E^*$ and determinant exponent ten. Use
$\Lambda^2E^*=E\otimes\det(E)^{-1}$ and the
[frame computation](two-waves.md) at determinant exponent eleven.
The two frozen $W$ have Taylor orders $p,q$. Write $s$ for
the sum of the Taylor orders minus one per field on the four
strict arguments and any active $W$. In the frame, the first
test covector has degree one and the frozen waves supply two
dual polarizations. Consequently
$$
             p+q=34-s .
$$

In the absence of an active $W$ the [strict list](../normal/five.md)
allows only $(10,-2,-2)$, of weight $s=6$. At the frame the
first weight coordinate is at least ten. Thus it must equal ten
and both other coordinates equal $-2$. The two polarizations
are then forced by divergence, giving $p=q=14$. The quadratic
action on the first frozen wave has rank one on this single
column, already enough to exclude a closed lift.

For one active $W$ the possible highest weights are
$(10,-2,-3),(11,-2,-3),(12,-2,-3)$. Keep this argument
as a labelled final slot of arbitrary Taylor order, including
zero and one. In a merge with strict slot $i$, counted from
zero, the bracket stays in this last position, with sign
$(-1)^{i+1}$. The frame change acts on this slot by ordinary
pushforward. Only a strict slot may be removed to act on a
frozen wave. These rules use the adjoint coefficient complex
also when the Taylor orders of the active $W$ and a strict
argument coincide.

The [two-wave replay](two_waves.py) gives the following nonzero
frame dimensions of the preserving cohomology in degree four.
All other Taylor pairs have zero dimension in these rows.
$$
       \begin{array}{c|rrrr|r}
           &q=12&q=13&q=14&q=15&\text{total}\\\hline
        s=5&0&0&1&1&2\\
        s=6&0&2&4&2&8\\
        s=7&2&6&6&2&16
       \end{array}
$$
The two columns at $s=5$ admit corrections at $s=6$. For each
column solve the preserving equation with right side the
quadratic action. Subtract the quadratic action on that solution
from the cubic action on the column. Include the quadratic
images of all eight independent degree-four classes at $s=6$,
since these are the freedom in the correction modulo boundaries.
The projections to degree five at $s=7$ give
$$
       \begin{array}{c|rrrr}
         \text{output }q&12&13&14&15\\\hline
         \text{rows}&30&37&37&30\\
         \text{cumulative rank}&3&8&10&10
       \end{array}
$$
Hence neither level contributes. At $s=7$ the direct quadratic
action into $s=8$ suffices. Keep only output with first
weight coordinate at least eleven. On those rows the result is
$$
       \begin{array}{c|rrrrr}
         \text{output }q&11&12&13&14&15\\\hline
         \text{rows}&31&49&55&49&31\\
         \text{cumulative rank}&2&8&14&16&16
       \end{array}
$$
This projection retains full rank on all sixteen columns.
The comparison of the finite frame equations with the polynomial
complex, including the characteristic-zero rank argument, is
in the [frame computation](two-waves.md). This excludes both
degree-four rows with the full action of the frozen waves.
