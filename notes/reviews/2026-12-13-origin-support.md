# Review of the weight-fifteen calculation at the origin

The [support calculation](../../explore/sugra-11d-qme/curvature-coupling/even-weights/support/README.md)
uses a dual coefficient on each positive jet monomial. I checked
the filtration, redid the dimension calculation by an independent
finite sum, and tested the differential with a second prime and
new basis choices.

## Which coefficient and which differential

The Pfaffian resolution on ten variables has last free term
shifted by five. The top negative Laurent degree on punctured
ten-space starts at $-10$. After the three steps of the resolution
this gives sheaf degree $9-3=6$ and twist $5-10-b=-5-b$
on the dual of degree-$b$ polynomials on the cone. The principal
weight of this coefficient is $5+b$. Multiplication by a coordinate
of the two-form goes from the dual at $b$ to the dual at $b-1$.
This is differentiation under the factorial pairing of a polynomial
with its dual, so no extra division by $b$ occurs.

Filter by the degree excluding linear vector slots. The differential
of a linear slot is either the linear bracket or a constant two-form
times a first derivative of a two-form. The latter raises the
filtration by two. The degree-one part in the filtration is the
bracket of the positive nonlinear inputs and that with **one**
constant form. Its square on the invariant relative row is zero
by the spectral sequence. The constant form cannot contribute twice
to one bracket there because the quadratic Pfaffians annihilate
the dual module. At each fixed twist the positive-input brackets
alone also square to zero.

## An exact character integral at eleven roots of unity

Reverse the torus signs so a lower index is standard. At relative
degree $q$, coefficient index $b$ and $x$ vector slots, there are
$m=q+5+b$ nonlinear inputs. Their costs in auxiliary degree $q+15$
are $2j-1$ per vector and $2j$ per two-form of Taylor order $j$.
The vector costs are at least three. After tensoring with the dual
coefficient module the total torus size is $5h$ for $h=(7+q-x)/2$.
For the multiplicity in question, multiply that character by
$\det^{-h}$ and the Weyl factor $\prod_{i\ne j}(1-z_i/z_j)$.
The answer is its constant term divided by $5!$.

Every Laurent exponent is bounded **below** by $-10$. In fact each
upper vector index costs at most one unit and the dual of the
two-row rectangle contributes at worst $-b$ per direction, since
a column has distinct entries. Including the determinant and the
four negative Weyl contributions, the magnitude of a negative
exponent is bounded by
$$
 x+b+h+4=m+\frac{x-q+5}{2}\le10,\qquad 2m+x\le q+15.
$$
Thus averaging over eleventh roots in all five variables is exact.
A surviving frequency is nonnegative in each coordinate, and
their sum is zero. Repeated roots contribute zero by the Weyl
factor. Permutations cancel the $5!$, and simultaneous rotation
has orbits of length eleven. There is one member with product one
in each orbit because five is invertible modulo eleven. This
leaves $\binom{11}{5}/11=42$ evaluations, each with prefactor
$11^{-4}$. The determinant is one at these representatives.

The [replay](2026-12-13-origin-support.py) works in the integral
group ring $\mathbb Z[z]/(z^{11}-1)$. A multiplicity $s$ of a root
contributes $\binom{s}{k}$ or $\binom{s+k-1}{k}$ choices at
occupation $k$ in an exterior or symmetric power respectively.
I used these choices directly, including for the jet characters.
Each sum has equal coefficients in residues one through ten,
which contribute minus one copy at a primitive root. All 139
candidate profiles give 75 nonempty ones, agreeing entry by entry
with the support table. Their dimensions sum to 1,448.

## Check of the sparse evaluator

For the proposed coefficient polynomial, symmetrizing the second
list of labels is already invariant under permutation of the first
list. Each Pfaffian derivative antisymmetrizes four selected labels
including two in the first list, so the result is zero identically.
This verifies membership in the dual. Evaluation at the coordinate
bivector keeps only opposite labels in each pair. Choosing the two
positions removed by a derivative accounts for the two multiplicities
in the code, with a minus sign for reversed order. The remaining
matching count is a product of the two factorials.

For vector monomial $u_i z^\alpha$, the compensator in another
direction $j$ replaces its coefficient by $\alpha_j+1$ and adds
$-\alpha_i u_j z^{\alpha-e_i+e_j}$. Their divergence cancels.
The other samples differentiate one-form monomials and therefore
obey closedness. Multiplication by the monomial factorials converts
Taylor coefficients to derivative tensors. The mixed bracket has
one transport term and the two changes of covector slots, exactly
the Lie derivative. For odd vector variables in positions $i<j$
starting from zero, putting these two first takes $i+j-1$ exchanges.
The minus sign of the commutator gives $(-1)^{i+j}$. One vector
in the mixed term gives $(-1)^{i+1}$. Two form variables commute,
and the two orders cancel the one-half in their quadratic term.
The same rules apply to the coefficient derivative. Each remaining
transposition between distinct vector orders contributes another
minus sign. No assertion of genericity of the tests is required,
since independent evaluated images already lower-bound rank.

## Isolating the constant-form contribution

I reused the support matrix evaluator with prime $1,000,003$,
seed $20,261,213$ and the independently generated profile table.
The replay includes its consecutive-map composition check and
inserts extra eliminations on the submatrices preserving $b$.
These latter ranks sum to $131,269,217,87,17,2$ at $b=0,\ldots,5$,
respectively. Their total is 723. Before the constant-form terms
are included, the sole unaccounted dimensions are
$$
 (b,q)=(4,-3),\qquad (b,q)=(3,-2),
$$
one each. These are actual characteristic-zero cohomology dimensions
for the fixed-$b$ differential. In each of the two columns the
Euler characteristic has absolute value one, while the modular
lower bounds leave room for only one class.

The full ranks total 724. The only increase over the sums preserving
$b$ is from $44+38=82$ to $83$ into degree $-2$. Consecutive maps
account for each full dimension. Thus the differential lowering
$b$ by one is an isomorphism between those two one-dimensional
cohomology groups. It must be nonzero since they are the only
groups remaining and there is no other possible differential.
In particular dropping the constant-form action from the calculation
would leave an incorrect support group.

This confirms the acyclicity used in the [central product proof](../../explore/sugra-11d-qme/curvature-coupling/even-weights/cone.md).
The matrix replay shares the original contraction implementation.
The character integral and the calculation of the two fixed-twist
classes are additional checks. [Receipt](2026-12-13-origin-support.json)

~~~sh
python -B 2026-12-13-origin-support.py | cmp - 2026-12-13-origin-support.json
~~~
