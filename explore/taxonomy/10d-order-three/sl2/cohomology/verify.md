# Independent dimension and rank replay

Run `python -B verify.py` here with Python 3.10 or later, SymPy and
G++ with C++17. The script compiles [verify.cpp](verify.cpp) in a
temporary directory. Its only data input is [witnesses.json](witnesses.json).
It recomputes every entry from the colours, waves and minor products.
The stored values and determinants are read only for comparison.

## Dimension

The [cochain space](README.md) uses the permutation representation
modulo constants on momentum labels. On cycle multiplicities $m_k$
the trace of the $j$th power is
$p_j=-1+\sum_{k\mid j}k m_k$.
Starting at $h_0=1$, compute the complete symmetric functions by
$j h_j=\sum_{i=1}^j p_i h_{j-i}$. This recursion follows by a
logarithmic derivative of the reciprocal characteristic product
$\prod_a(1-\lambda_a t)^{-1}$ over the eigenvalues.
The ordinary Jacobi–Trudi determinant
$\det(h_{3+j-i})_{i,j=1}^5$, with negative indices zero, gives the
momentum character at determinant weight three.

In the colour calculation a spin $k$ has weights $-k$ through $k$.
Thus the length-$k$ cycle trace has virtual character equal to spin
$k$ minus spin $k-1$ plus spin zero. Multiply these characters by
the integer-spin tensor rule, which for spins $u,v$ includes each
spin from $|u-v|$ through $u+v$ once. Take the spin-zero coefficient.
The alternating character average gives dimensions
$1,1,3,16,22,12,9$ at arities six through twelve.

## Differential

For each pair $i<j$ with nonzero bracket keep the bracket at slot $i$
and delete $j$. Moving the bracket from the initial position to $i$
changes the differential sign from $(-1)^{i+j}$ to $(-1)^j$.
Visit all permutations of the undeleted slots, retaining those with
nonzero colour tensor. This gives 331,776 and 1,555,200 nonzero
colour assignments at arities nine and ten.

Only original minors in increasing slot order are tabulated. A minor
using the bracket is the sum of two original minors. The second
replaces $i$ by $j$ and incurs one additional minus for each selected
index strictly between them. The maximum absolute original minors are
38 and 42. For maximum $M$ and arity $n$ the code checks
$(2M)^3 n! \binom{n+1}{2}<2^{62}$ before signed accumulation.

All 169 and 81 matrix entries agree separately with the receipt.
Both integer determinants agree and are nonzero. The rank bounds
$13+9=22$ exhaust the degree-ten dimension. This check uses no
coefficients of the bare obstruction.
