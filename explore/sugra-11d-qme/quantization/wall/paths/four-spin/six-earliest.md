# The two lowest ordinary six-spinor rows

Assume the [free comparison](six-transport.md) on the reduced
six-spinor coefficient $Y'$ at nine. Its transport equation at
vector counts two and four is homogeneous. The rows at one
and three are removable by simultaneous boundaries. This
uses only the free equation at these counts.

Put $Q=[\Psi,\Psi]/2$, $F=\partial A$, and write
$T_i=[Q,Q,Q,F^i]_{i+3}$ for the symmetric trace with $i$ entries
$F$. The other possible mark is $E_2 B_3$, a product of the
[ordinary two- and one-bracket marks](six-reduced.md). Let
$s,r$ count the old currents $D,C_4$. At $h=1,3$ one has
$$
                  i+2s+4r=16-h,
$$
using $i=5$ also for the product. Transfer derivatives off
the whole $T_i$ or off the whole $E_2$ by parts. Write $L$
for the space of spatial derivatives. The passive point tensors
are then
$$
          \Lambda^i L,\qquad
          \Lambda^2 L\otimes\operatorname{Sym}^k L
                              \otimes\Lambda^3 L ,
$$
respectively, where $k$ is the unrestricted Taylor order of
$B_3$. The free momentum eliminates all translation relations.
The undifferentiated tensor has just the Jacobian action at
the point. Filter by $k$, then by the total Taylor order on
$C_4$. Nonlinear transport lowers these orders. Keep the full
action on the two-form jets.

Use strict vector degree $j=1$ at $h=1$, and $j=3,0$ at
$h=3$ for the absolute and positive linear terms. In width
nine the [passive test](passive.md) confines the middle to
the quadratic row. For a complementary type $\mu$ of that row
remove one potential box and one nonempty horizontal strip
per $D$ and call the remaining type $u$. Remove a column of
height three and a nonempty horizontal strip per $C_4$ from
$u$. Require the result to occur in the displayed tensor.
These removals use products containing the current symbols,
so their order between the different current factors may be
chosen freely. In the second tensor $k\le9+j$ since it is
a strip inside $\mu$. This procedure leaves no target with
$s=0$.

Use the [successive current calculation](labelled/) on
$(s,(9-u_5,\ldots,9-u_1))$ with every $D$ distinguished.
The [replay](six-earliest.py) checks the last remaining
multiplicity on every target, including those terminating
before the longest ones. The [sums](six-earliest.log) over
all tested intermediate highest multiplicities are
$$
\begin{array}{cc|r|rrrr}
 h&j&\text{targets}&\text{middle}&\text{incoming}&\text{outgoing}&
          \text{continued}\\\hline
 1&1&436&2922&158&2711&53\\
 3&3&308&50361&5045&44956&360\\
 3&0&42&33&0&32&1
\end{array}
$$
Every terminal multiplicity is zero. The original quadratic
products are reconstructed over the rationals before reduction.
The split tensor projections and rank inequalities of the
[labelled comparison](labelled/#ranks) therefore give
characteristic-zero vanishing. Average the primitive over the
labels. The finite Taylor filtrations give the result on the
free terms with all derivatives restored.

On evaluating those primitives, the abelian gauge part
vanishes by covariance of each whole mark and invariance of
each old current. Subtract the full wall differential at
nine, with the [induced changes](../../twelve.md#the-actual-identity-and-simultaneous-changes)
at ten through twelve. The additional bracket substitution
has eight spinors. Only the six-to-four hexagon affects the
four-spinor coefficient at ten. No change reaches the
two-spinor coefficient at eleven or the pure coefficient at
twelve by the [valence bounds](../../twelve.md#vector-counts-and-internal-spinors).
The inhomogeneous equation at six vectors is unchanged.

~~~sh
for p in 1009 1013
do
  python3 -IB six-earliest.py "$p" | cmp - six-earliest.log
done
~~~
