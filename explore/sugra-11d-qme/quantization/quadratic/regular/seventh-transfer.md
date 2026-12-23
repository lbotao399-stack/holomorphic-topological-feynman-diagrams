# Two successive reductions in the regular scalar complex

Use the [translation quotient](pairs.md) with the torus omitted. The two [ordinary transfer matrices](ranks.md#rank-computation-and-checks) have the same middle rows. The [additional reduction](seventh.cpp) first clears smaller blocks before measuring the ranks on a whole interval. All ranks are lower bounds over the rationals from minors modulo $251$.

## The smaller blocks

In addition to $(L,-p,b)$, keep the multiset of the second indices of all commuting letters, counting the extracted $l$ in $xF_1 lG$. At fixed $(L,-p,b)$ the ordinary scalar action on a commuting letter that remains in this grade is
$$
         Y_{i,j}\longrightarrow A_{v,0}Y_{i+1-v,j},
                \qquad 2\le v\le i+1 .
$$
The term involving $D_{v,0}$ increases $b$. Of the terms carrying the first prefix to the second, only the variation of $D_{i,j}$ into $A_{i+1,j}$ preserves $b$. It restores the same extracted $l$. These facts follow from (2) and (6) of the translation quotient. Consequently different multisets in this grade do not interact.

Within one multiset, order first by
$$
            -\sum_{Y_{i,j}}\max(0,i-c)
$$
for a fixed integer $c\ge0$, then by the number of exterior letters with strictly positive second index. The first quantity cannot drop by the displayed variation. For the second, a two-letter replacement splits an exterior second index into two nonnegative parts. A tangent replacement preserves that index. The program also permits omitting the multiset or the final count. A block can be split into consecutive pieces after the sparse elimination.

## The residual minors

On each smallest diagonal the ordinary two matrices are composed and checked to give zero. The [sparse elimination](pivot.hpp) selects disjoint pivot rows for the incoming matrix and the transpose of the outgoing matrix. It may stop at a prescribed operation count. Only invertibility of the selected minors is needed, so an unprocessed entry at the same grade is allowed.

For one direction let $M$ denote its matrix of columns with middle rows. Write $P,Q$ for its own and the opposite pivot rows, $F$ for the unused rows, and $J$ for its own selected columns. For row data $x_F$ set $x_Q=0$ and solve
$$
       M_{P,J}^{\mathsf T}x_P=-M_{F,J}^{\mathsf T}x_F .
$$
The remaining evaluations $M^{\mathsf T}x$ are the transpose of the residual matrix applied to $x_F$. This is ordinary column subtraction by the selected columns. It applies also when $M$ includes several consecutive smaller grades. The selected square matrix stays invertible by triangularity.

At fixed $(L,-p,b)$ and fixed multiset, take the unused rows after the first elimination as $F$. For $m=|F|$, combine endpoint columns into $m+64$ columns, using the same five fixed coefficients and positions per column across all batches. Select square minors of these residual columns. Omit the incoming selected rows when choosing outgoing pivots. The option to omit them already when forming the outgoing combinations gives the same lower-bound argument. The [panel elimination](seventh-border.hpp) saves the row permutation and the two triangular factors of each selected square matrix.

To impose these additional equations on the full interval, [visit the blocks](seventh-nested.hpp) in reverse order for incoming and forward order for outgoing. With the new pivot values initially zero, solve the first set of equations in the current block. Evaluate the selected combinations of the second set. Their dependence on the new pivot values is exactly the saved residual minor, since all earlier data in this traversal are fixed. Solve with the negative of the evaluation as right side. Recompute the first solution in the block with these pivot values, and check the second equations vanish. The auxiliary substitutions strictly decrease pole, hence do not enter a diagonal residual minor. The final evaluation checks the original selected columns as well.

One last projection and elimination on the remaining free rows gives further lower bounds. A linear combination can only reduce the available span. After clearing its own pivots an incoming column can pair with a similarly cleared outgoing column only on the unused rows. This pairing is zero by composition. This also gives the [leading rank argument](ranks.md#rank-computation-and-checks) for the reported signed grades. For overlapping signed intervals use all poles. For pole intervals at a single signed grade use their leading ranks there, and restrict $b$ only at one signed grade and one pole.

## Checks and arguments

Run `bash seventh-test.sh` to compare the panel factors and solutions on 100 rectangular matrices and to compare a flat transfer with three nested transfers, including early stopping, on a [common interval](seventh-test.log). Each panel product has at most $192$ terms bounded by $250^2$ with an optional added residue. The sums are exact integers in binary64. The batches of sparse sums reduce after at most $32000$ products, below the unsigned 32-bit bound. The code uses Accelerate on macOS. Elsewhere it has a C++ fallback and accepts CBLAS when compiled with `-DMIXED_PANEL_CBLAS` and the corresponding library.

The first five arguments to `seventh` are $T,n,h,L_{\min},L_{\max}$ in the notation of (9) of the quotient. Optional arguments in order are the pole limits, direction ($0$ both, $1$ incoming, $-1$ outgoing), batch width, nested reduction flag, sparse operation limit, $c$, positive-index flag, multiset flag, lower and upper $b$, optional block size and shorter outgoing projection flag. Their defaults are `1 40 0 192 1 60000000 0 1 1 0 20 0 0`. Block size zero keeps each multiset intact. A positive size starts a new block before adding a diagonal that would exceed the limit. No diagonal is split.
