# Rank transfer one signed length at a time

Take the [two reductions](seventh-transfer.md) on one signed length $L$, including all poles. Apply the same procedure once more to the residual matrix on this entire length. At the third step keep the pole substitutions, since they can preserve $L$. This produces [a solver](seventh-length.hpp) for the selected square minors, including the ones from all three steps. Their invertibility follows at each step by the Schur complement. As before, all arithmetic for the rank bounds is modulo $251$.

## Coupling the lengths

Write $M$ for the incoming matrix or the transpose of the outgoing matrix, with the middle words as rows. For a fixed direction give the selected rows of the opposite direction value zero. Write $F_L$ for the rows still unpaired at $L$ after the three local reductions. Work in decreasing $L$ for incoming and increasing $L$ for the transpose. Suppose $x$ gives the values already assigned to the rows in the visited lengths. The contribution to the current equations from those values is
$$
              b=M_{\mathrm{visited},L}^{\mathsf T}x
$$
where the columns are the endpoint words at $L$. There is no contribution from lengths still to come. Assign arbitrary values to $F_L$ and solve the selected equations at $L$ with this added term. Concretely, for current selected middle rows $P$ and selected columns $J$, the equation is
$$
     M_{P,J}^{\mathsf T}x_P
       =-b_J-M_{F_L,J}^{\mathsf T}x_{F_L}.
$$
For a selected combination of columns take the same combination of the right hand sides. In the [code](seventh-nested.hpp) the array `force` supplies $b$ in the triangular solve and in every residual evaluation. The [transfer](transfer.hpp) uses the normalized differential of the [translation quotient](pairs.md). For incoming, the current sources pair only with the previously retained middle words. Missing words have value zero. For outgoing, only the endpoint words of the current length are needed when applying the differential to those retained middle words. Intermediate pole substitutions are allowed at every length up to the target. In the incoming evaluation a branch with no retained successor is dropped, and a single successor is substituted with its coefficient. These simplifications terminate by pole decrease.

## The ranks on overlapping intervals

After each step keep a basis of the kernel of all the column combinations imposed so far. Suppose it has $k$ columns, and write $m=k+|F_L|$. Append the coordinate vectors of $F_L$. Apply the above solve to these $m$ inputs, then form $m+64$ fixed combinations of the current endpoint evaluations. The new kernel is the kernel of this rectangular matrix. The [elimination](seventh-kernel.hpp) checks its basis by multiplication. The [saved arrays](seventh-transport.hpp) hold the middle values of the basis, omitting words whose entire row is zero.

To check the assignment of a rank to a particular $L$, keep free variables in the order in which the lengths were visited, and pivot from the last free variable to the first. Each earlier equation has zero in every newly appended variable by triangularity. Substitution of a prior pivot expresses it using only variables earlier than that pivot. On a new equation this is precisely elimination by the earlier rows. Thus a new pivot reports the leading length of an actual combination of endpoint columns, in increasing $L$ for incoming and decreasing $L$ for outgoing. The uncompressed selected minor equations give the same triangular elimination before these last projections. Every projection uses actual columns, so taking the largest rank in each direction at each length is justified by the [orthogonality argument](ranks.md#rank-computation-and-checks). The two directions can use different intervals. A nonzero final upper bound need not be an actual class.

The change of basis on the stored arrays uses blocks of at most $192$ products in binary64. With $m<2400$ the sum before reduction is at most $250+2399\cdot250^2<2^{32}$, including the unmodified free coordinate. Each temporary file contains only the current arrays or their images under this change of basis and closes automatically.

## Replay

Compile [seventh-stream.cpp](seventh-stream.cpp) as a C++20 program with the same matrix library as [seventh.cpp](seventh.cpp). The arguments are $T,n,h$, the two inclusive signed limits, the local batch width, the sparse operation limit, the transported batch width, direction and local block limit. Direction $1$ means incoming and $-1$ means outgoing. Omitting the last three arguments selects incoming, with the local width and unsplit groups. Giving just the transported width selects outgoing with block limit $7500$. The line `before` reports the length, old kernel dimension, new local free dimension and number of retained words. The line `carried` reports the length, combined dimension, additional rank, new kernel dimension and new retained word count. Read the last occurrence of each `level` line.

The ordinary interval program also accepts reduction mode $2$ to use the third step followed by one projection over the whole interval. When just one direction is selected in this mode, the other is still used locally. Only its terms preserving signed length can enter those local minors. The [test](seventh-stream-test.py) compares the complete leading rank profiles of the flat, nested, third-step and two separately transported calculations. It also varies the transported batch width from five to seventeen and checks equality of the entire output. With the compiled programs run `python3 -IB seventh-stream-test.py ./seventh ./seventh-stream | cmp - seventh-stream-test.log` for the [four profiles](seventh-stream-test.log).
