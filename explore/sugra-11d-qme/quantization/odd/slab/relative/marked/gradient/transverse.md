# The scalar test with one transverse vector

Continue the [horizontal test](README.md) on the same three equations. In [sector 010](../bracket/) the [incoming](../bracket/m5/incoming.log) and [outgoing](../bracket/m5/pure10.log) scalar ranks leave
$$
                     33117-13488-19539=90 .
$$
The total gradient gives 87 more pivots. Integration gives three.

## The first momentum component

Use the retained 170 rows from the pure scalar bracket at nine slots. Adjoin their gradients to the four-index test of $b_8J_1-\partial_1S$. The sign can be absorbed in the scalar columns. For each scalar monomial raise the excess of one momentum slot by one and multiply by its first momentum component. Sum over all nine slots before restoring the target assignment. The [literal comparison](transverse.cpp) instead lowers each allowed target excess and evaluates the original scalar expression. The two calculations agree on 222 tests with 121 nonzero values, including 32 nonzero terms on the transverse slot.

Retain the ordinary four-index columns first. In each [rank block](transverse.log) round the ordinary width up to the next multiple of the 160-column panel width and fill the padding with zeros. Thus adjoining the scalar columns leaves the ordinary pivots and their retained rows unchanged. For the remaining kernel rows record the coordinates in the original 170 scalar rows, together with the correction in the preceding current columns. Both contributions enter the next block. Each surviving row then vanishes on every preceding test.

The ordinary ranks are $8180$ on horizontal probes and $74538$ on the next probes. The [surviving scalar matrix](surviving.log) has 83 independent rows. The increment $170-83=87$ is additional to the ordinary ranks. Its computation uses only the given modular columns and requires no lifting of a modular kernel to a rational kernel.

## Integration on one transverse slot

Use eight horizontal waves of momenta $q_i$ and polarizations $(-(q_i)_2,(q_i)_1,0,0,0)$. In the last scalar slot use a vector $U$ with third component one and fourth and fifth components zero. Set
$$
 p_U=-\sum_{\substack{1\le i\le 8\\\text{horizontal slots}}}q_i
$$
and correct one horizontal component of $U$ so that $p_U(U)=0$. Scale the first three horizontal waves by replacing their momenta with $t_iq_i$. Take the coefficient of $t_1^3 t_2^3 t_3^3$. We choose a horizontal component of $p_U$ invertible at $t=0$. Thus the correction is regular there. Strictness forces these three excesses to be one, so only the value of $p_U$ at zero enters the evaluation of the last slot.

The horizontal calculation has already charged 231 dimensions for scalar boundaries. This cost suffices for the horizontal part of the source on both sets of probes together. Indeed the 2398 independent horizontal projections used there have lifts by actual divergences and strict boundaries, whose brackets vanish on every balanced test. Choose a complement of dimension $2629-2398=231$. It remains to bound the contribution from eight-slot scalar sources vanishing on horizontal waves.

For such a source $f$ use the ordered columns with at least one three-vector exterior product. At one transverse argument its horizontal correction drops out. Denote by $Ef$ the coefficient obtained by moving all derivatives off the last argument, substituting its negative total momentum as above. This is a four-index coefficient of excess sixteen on seven strict slots, tested with the undifferentiated vector in the third direction. It vanishes when this vector is horizontal.

On the horizontal inputs the identity needed for the boundary bound is
$$
                           E(b_8f)=b_7(Ef).
$$
To see this, first use the unrestricted bracket on all inputs of $f$. Terms with an order-one omitted argument sum to the infinitesimal traceless linear action on the scalar invariant and vanish. The order-zero terms act by the sum of all other momenta on the remaining expression, hence vanish by momentum balance and transversality. Both omitted arguments cannot have order at most one in a single fusion, by strictness of $f$.

A bracket of two horizontal inputs now commutes with the substitution for $p_U$ since it conserves their total momentum. A bracket of a horizontal vector $X_i$ with $U$ contributes only $p_U(X_i)$ times the vertical component. Its horizontal part drops out. In this term the momentum of the fused argument is $p_U+q_i$ and $p_U(X_i)=(p_U+q_i)(X_i)$. Both are independent of the momentum of the omitted slot before inserting its polarization. This term has Taylor order zero in $X_i$. Projecting to strict horizontal orders removes it, proving the identity. On the left all horizontal orders were already strict before substitution.

## Dimension and boundary bounds

At $h=7,8$ consider four-index coefficients on horizontal inputs that vanish when the undifferentiated test vector is also horizontal. The restriction with this test vector in the third direction will be called the vertical restriction.

Take the [four-index basis test](../bracket/) in the ordinary sector and all sectors above 010. In the latter sectors a column vanishes on horizontal inputs for every test vector. Either an exterior product uses at least three ghosts or one of two products contains only ghosts. In sector 010 retain just the three-vector products without the test vector. The [additional basis test](exterior.cpp) gives $16564$ and $81278$ independent such columns. All these columns remain independent by the ordered block test. Subtracting them and the ordinary sector from the full dimensions bounds the vertical restriction by
$$
\begin{array}{c|r|r|r|r|r}
 h&\text{full}&000&\text{above }010&010\text{ without test vector}&
 \text{vertical}\\\hline
 7&57262&3928&33835&16564&2935\\
 8&465380&11594&361196&81278&11312 .
\end{array}
$$

For the reverse bound take two of the horizontal polarizations in a three-vector exterior product with the test vector. Pair this product with three momenta. The evaluation gives the product of a two-row momentum determinant and a three-row momentum determinant on the first coordinates. Use three further five-row determinants and pair every unused horizontal polarization with a momentum. Alternate the ghosts at the prescribed excesses. The [vertical calculation](vertical.cpp) attains both bounds by independent columns modulo seventeen. Its two input tables [without](exterior.table) and [with](vertical.table) the test vector in the exterior product prescribe trial sizes only.

Consequently one may express the strict bracket in these bases separately on each target profile. The interpolation matrices have full column rank modulo seventeen, so the rational solutions have denominators prime to seventeen. This verifies that the coordinates used in the balanced evaluation reduce the actual bracket.

On the seven-slot source the three scaled slots require at least one excess equal to one before splitting a slot. This leaves 2851 coordinates. The projected image from six slots has rank at least 271. Its contribution to the balanced test vanishes by $b_7b_6=0$. Hence the additional boundary cost is at most $2851-271=2580$.

## Combined bound

Append the seven-slot vertical boundaries as auxiliary columns supported on the new balanced tests. They contain the possible additional contributions from eight-slot scalar boundaries by the identity above. The [balanced rank](vertical.log) on 2656 probes is 2580 on these auxiliary columns and 2583 after adjoining the 83 surviving scalar rows. The four-index corrections do not enter integration. Taking the joint rank lower bound modulo seventeen first and deducting the auxiliary dimension over the rationals gives
$$
              33117-13488-19539-87-(2583-2580)=0 .
$$
The earlier cost of 231 is deducted once in the horizontal test. Scalar columns in higher sectors vanish throughout the probes used here, and the later ordinary four-index rows still embed with scalar part zero. Thus those tests can proceed without any scalar columns in sectors 000 or 010. This bound concerns the simultaneous equations after the pure-vector change.

Run [the replay](transverse.py) with Python 3, C++20 and BLAS. The default rebuilds the scalar rows in a temporary directory, checks the gradient and surviving matrix, and repeats the exterior and vertical tests.

~~~sh
python3 -IB transverse.py --check
python3 -IB transverse.py
~~~

The first command checks stored arithmetic and the rank of the surviving matrix. Individual calculations accept the option --only with exterior, literal, gradient or vertical. A matching native scalar archive can be passed with --archive.
