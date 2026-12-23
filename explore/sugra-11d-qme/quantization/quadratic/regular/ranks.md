# Order seven on the regular transverse-rank-three frame

In the [absolute bound](frame.md) take $T=11$, $d=23$ and $h=0$, the component without a group generator. The scalar first differential leaves dimension **at most 167**, all at exterior count seven. This is an upper bound on a space of coefficients, independent of the value of the physical obstruction in that space.

## Finite ranges

Use the [quotient by the translations](pairs.md) and its notation. Equation (9) gives $M=(17+n)/4$, so $n=3,7,11,15,\ldots$. At pole one the form cost (sum of both indices) is at least $2L+1$, counting the extracted $l$ when present. At higher pole $p$ it is at least $3L+2p\ge2L+1$, since $L+p\ge0$. Thus for the exterior letters
$$
 \sum(i+2j)\le T+n+2M-1,\qquad
 -M\le L\le (T+n-1)/2,\qquad
 2p\le T+n+3M\quad(p>1).
$$
At $n=19$ the lowest costs of the required seventeen distinct nontranslation letters have sum
$$
      1+4\cdot2+4\cdot3+6\cdot4+2\cdot5=55>47 .
$$
Further letters cost at least five each, against growth $3/2$ per letter on the right. Hence only the first four counts occur. Even in the neighboring spaces used in the matrices one may stop at pole $40$, by the displayed bounds with the same $M$.

## The certificates

Here and below the ranks are **lower bounds** from reduction modulo $251$. The scalar differential is rational, with all divisions in these ranges by units at this prime. A nonzero minor after reduction gives a nonzero minor in characteristic zero. Consecutive differentials compose to zero by the two quotient constructions. The excess of the middle dimension over the sum of the ranks therefore bounds the cohomology dimension from above. A positive excess alone does not prove a surviving class.

|Exterior count|Middle dimension|Incoming|Outgoing|Upper bound|
|---:|---:|---:|---:|---:|
|3|2029|109|1920|0|
|7|1186398|604664|581567|167|
|11|317066|287617|29449|0|
|15|5|5|0|0|

The entire incoming space at count three has dimension $109$. Thus the neighboring count two with $h=1$ has zero kernel in the normalized complex. At count seven the leading dimensions by signed count $L$ are as follows.

|$L$|Middle dimension|Incoming|Outgoing|Upper bound|
|---:|---:|---:|---:|---:|
|$-3$|706|706|0|0|
|$-2$|5928|5661|267|0|
|$-1$|21260|18003|3257|0|
|0|50528|38315|12213|0|
|1|97634|63574|34059|1|
|2|163756|93602|70125|29|
|3|246782|126594|120094|94|
|4|273043|128971|144030|42|
|5|202570|85424|117145|1|
|6|100966|37309|63657|0|
|7|22131|6314|15817|0|
|8|1094|191|903|0|

## Rank computation and checks

The [enumerator](regular.cpp) chooses distinct exterior letters at increasing cost, then partitions the remaining two index sums among the commuting factors in nondecreasing order. For count seven the command with arguments `11 7 0` without rank options lists every signed count in the full range, with the three columns of (1) contributing $152102,787582,246714$, respectively. All nonempty middle grades lie in the displayed table.

On a diagonal block $(L,-p,b)$ the program builds both consecutive matrices and checks their product exactly. Apply [sparse elimination](pivot.hpp) simultaneously to the incoming matrix and the transpose of the outgoing matrix. Every time a pivot row in the middle space is chosen, it is excluded from the other elimination. The two sets of pivot rows are disjoint and each selected square minor is invertible. Their same-side unions are still invertible for the actual matrices by triangularity.

The [full differential](nonlinear.hpp) uses (2) and (4)–(8) of the quotient calculation. The substitutions that decrease $p$ are kept as auxiliary rows in a directed acyclic graph, reversing the arrows for the transpose. No contribution can return after exceeding the upper signed-count bound. The [transfer](transfer.hpp) computes the effect of clearing the selected rows of each side on every unused middle coordinate. For such a coordinate take the corresponding unit covector on the unused rows and set its value to zero on the opposite pivots. Determine its values on its own pivots uniquely by requiring it to vanish on the selected columns. This uses the recorded triangular factors, going through blocks in descending order on the incoming side and ascending order on the transposed side. Evaluate the resulting covectors on the columns, checking zero on all selected columns. These evaluations are the remaining coordinates after subtracting the selected columns.

To keep only a lower bound, make fixed linear combinations of the remaining columns. With $k$ unused coordinates the code takes $k+64$ combinations and adds each input column to five of them with specified modular multipliers. The same combinations are used across all batches of coordinates. The final elimination uses increasing order on the incoming side and decreasing order on the transposed side. Projection can only decrease the span available.

The leading rank at a signed count can be used independently on either side as in [the overlapping interval argument](../../mixed-normal.md#overlapping-signed-intervals). Indeed, for an incoming combination vanishing on the unused coordinates below a given grade, the only possible earlier coordinates would be opposite pivots. At the earliest such grade, pairing with the corresponding transposed selected columns gives zero by composition. The invertible opposite minor then forces all those coordinates to vanish. The same proof with order reversed works on the other side. At a common grade the two leading spaces are orthogonal since their representatives can pair only at that grade. Extending a column combination outside its computed interval introduces no earlier term by triangularity. We can therefore take the largest lower bound at each grade on each side over all runs, including runs using different intervals.

## Replay

Run `bash test_stage.sh` for the [small cases](test_stage.log), including the [radial tests](radial.md). The [independent coefficient comparison](coefficients.py) checks all $1414$ nonzero contributions through Taylor order six against [the scalar lift recursion](../../odd/regular.py), split into $1130$ internal and $73,211$ translation contributions. Run `bash test_all.sh` for the [count-seven matrices](test_all.log). Only standard Python and a C++20 compiler are needed. Diagnostics on standard error give timing and peak memory.

The matrix arguments are $T,n,h$, the two inclusive signed-count limits, the two inclusive pole limits, `0 1` for both types of prefix with the torus omitted, the direction, and the batch width. Direction $0$ retains both matrices, $1$ transfers only incoming and $-1$ only the outgoing transpose. The initial diagonal elimination always uses both. For a general excess $E$ use $h=E-4T+5$. Omitting direction and width lists dimensions only.

A batch of products of residues is reduced after at most $32000$ products, with $32000\cdot250^2+250<2^{32}$. The checked unused dimension is below $32000$ as well. In a two-direction transfer the code additionally checks five bilinear evaluations of the full composition. Those are implementation checks. The proof of zero composition uses the scalar quotient.
