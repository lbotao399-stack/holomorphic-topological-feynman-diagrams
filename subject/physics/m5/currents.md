# Recovering the four-current coefficients

Use the [bracket and polarizations](ward/REVIEW.md#bulk-bracket) on conserving waves. In [currents.txt](currents.txt) the first two lines specify three-input contractions. The other 57 lines specify a basis of four-input contractions followed by the two coefficient columns $P,Q$.

## Reading a line

The first field is the ordered string of types $X,A,O$, for vectors, traceless matrices and odd one-forms with doublet coefficients. Number the incoming momenta from zero. Append the odd covectors to that list, in slot order. The second field gives one digit per vector, specifying the covector evaluated on it. A dash means no evaluations. Each triple in the third field gives the ordered arguments of one volume determinant. Multiply these factors.

For no odd inputs, multiply also by $\operatorname{tr}(AA')$ on each successive pair of currents. For two odd inputs with spinors $u,v$ use $\epsilon(u,A_1\cdots A_k v)$, where $k$ is the number of currents and the empty product is the identity. For four odd inputs use $\epsilon(u_1,u_2)\epsilon(u_3,u_4)$. Here $\epsilon$ is the determinant in the ordered doublet frame. Sum over all permutations within each type, with the product of the two permutation signs in $X,A$. There is no factorial divisor. General orders follow by super-antisymmetry.

For example, `AAAA - 012 12 0` on four diagonal currents with eigenvalues $1,-1$ and momenta $e^1,e^2,e^3,-e^1-e^2-e^3$ gives $12\cdot 24\cdot 2^2=1152$ in $P$. In the three-input rows the last two fields are unused. With $q,r$ the odd momenta and $\alpha,\beta$ their covectors, `AOO` gives twice
$$
 \det(\alpha,q,r)\det(\beta,q,r)\epsilon(u,Av).
$$
For `XOO` the multiplier of the determinant product is $(q-r)(x)\epsilon(u,v)$ for vector coefficient $x$. These two contractions span the incoming space. The audit uses the undoubled `AOO` contraction and twice the Lie bracket.

## Recovering the columns

The first seven integers of each [frame row](ward/frame.in) are the three type counts and four polarization indices. Its remaining columns, in order, are the two lifts of $16n^2$ and $4(c_2n-c_1c_3)$ with the [even polarization convention](README.md), followed by the doubled differentials of $XOO,AOO$. They are constructed without the word table by [jacobi.py](ward/jacobi.py).

[words.py](words.py) evaluates only the first three fields of the 57 lines on the 1,021 frame rows. The matrix has rank 57. Solve simultaneously for all four frame columns in this basis. Eliminate the last pair of independent boundary coordinates in descending order, indices 56 and 53 starting from zero among the four-input words. Multiply the resulting lifts by three to clear denominators. The [solution](words.log) recovers every stored integer. The two columns in the frame are thus given by right multiplication by
$$
 \begin{pmatrix}
 3&0\\0&3\\12&3\\-24&-6
 \end{pmatrix}.
$$
In particular the free linear combination $P-4Q$ is independent of the two boundary corrections in this change of representatives.

## Five inputs

[ward.cpp](ward.cpp) computes the differential of these two words directly. The first three momenta are the ordered basis, the fourth ranges over nonnegative integer triples of sum at most $3+x+o/2$, the fifth follows from conservation. Here $x,o$ count vector and odd slots before taking the bracket. This is the total polynomial degree by Euler weight. The grid determines the polynomial by the triangular binomial basis. Spin weight and multilinearity reduce the check to 357,984 components. [Both sums vanish](ward.log), including at singular four-input frames. [The other calculation](ward/REVIEW.md) uses a second grid chosen to avoid singular minors, and proves the rank and exhaustiveness statements.

Run `bash replay.sh` for both constructions, with signed overflow traps in the two C++ checks.
