# All eigenvalues and shape transitions of the bare Cartan contact

The [bare six-loop calculation](../../explore/five-d-cs-costello/order-six/cartan/rank.md)
passes the independent sign check below. Here is a full classification
on symmetric pairs of real traceless diagonal matrices with the trace
metric. All three eigenspaces can be followed as the momentum changes.

## Three eigenvalues

Retain $A,B,H_i,Q,S,x,y,z,h$ and the primed coefficients from the
[sign calculation](../../explore/five-d-cs-costello/order-six/cartan/rank.md#sign-of-each-matching).
The Cartan space is the hyperplane perpendicular to the all-ones
vector in $\mathbb R^N$. A symmetric pair is therefore a real
symmetric matrix $T$ of size $N$ with zero row sums. The quadratic
form on it is exactly
$$
 6AS\sum_i T_{ii}^2+H_1(\operatorname{tr} T)^2+
 (3BS-H_1)\operatorname{tr}(T^2).
$$
Indeed the mutually commuting single traces all give the pointwise
diagonal contraction. The first pairing gives the square of the
trace, while both remaining pairings give the squared norm.
With four identical colors this gives the sign of $S$ because all
six nonzero common-column coefficients are positive.

Write $P=(U-V)(U-W)$, so $S=(W-V)P$. The following entries each
give an eigenvalue **divided by $W-V$**. When $W=V$ the entire
form vanishes.

| Subspace | Dimension | Divided eigenvalue |
|---|---:|---|
| Identity in the Cartan metric | $1$ | $(N-2)Q+(3B+6A(N-1)/N)P$ |
| Trace-free pairs orthogonal to the zero-diagonal pairs | $N-1$ for $N\ge3$ | $(3B+6A(N-2)/N)P-Q$ |
| Zero diagonal | $N(N-3)/2$ for $N\ge3$ | $3BP-Q$ |

For $N=2$ only the identity remains. To prove the table, take the
map from symmetric pairs to their diagonal vectors. In any trace
orthonormal basis of the Cartan space the matrix of the map followed
after its adjoint has entries
$$
 (\delta_{ij}-1/N)^2=(1-2/N)\delta_{ij}+1/N^2.
$$
Indeed the sum of products of the two basis entries at $i,j$ is
$\delta_{ij}-1/N$ by adjoining the constant unit vector. Squaring
this inner product gives the displayed entry. Thus the squared
singular values on the constant and trace-free diagonal vectors
are $(N-1)/N$ and $(N-2)/N$. The constant vector goes under the
adjoint to a multiple of the Cartan identity, whose squared norm
is $N-1$. This yields all three eigenvalues and their multiplicities.

## Shape tests

Assume $V<W$. Swapping these two reverses all signs. The squared
forms may range freely over the nonnegative octant. For given square
roots $a,b,c$ take momentum determinants
$([01],[02],[12])=((b-c)/2,(a+c)/2,(b-a)/2)$.
If the first determinant is nonzero, the vectors in the
[construction of the momenta](../../explore/five-d-cs-costello/order-six/cartan/rank.md#the-trace-eigenvalue)
realize them. One may also relabel a nonzero determinant into first
position. Three zero determinants are realized by zero momenta.

For the **identity**, size two gives the sign of $P$, and at every
size at least five the divided eigenvalue is positive. For sizes
three and four use
$$
 s=\frac{V+W}2,\quad \delta=\frac{W-V}{W+V},\quad
 u=U/s,\quad u_0=y'/x',\quad
 \delta_*^2=\frac{4z'+h'-(y')^2/x'}{h'} .
$$
The divided eigenvalue over $s^2$ is
$$
       x'(u-u_0)^2+h'(\delta_*^2-\delta^2).
$$
Here $x',h'>0$, $0<u_0<1$ and $0<\delta_*^2<1$. Positivity at
$\delta=0$ follows from $Q>0$ and $P\ge0$. The upper bound follows
from $(y')^2>4x'z'$. There is a double zero when $\delta=\delta_*$
and two distinct roots for $\delta>\delta_*$. The latter are
$u_0\pm\sqrt{h'(\delta^2-\delta_*^2)/x'}$, with negative sign
between the roots. Both roots are positive since at $u=0$ the value
is $4z'+h'(1-\delta^2)>0$. A nonpositive identity eigenvalue at
either size requires $V<U<W$ by the first row of the table.

For each of the other rows write $k$ for the coefficient of $P$ in
the divided eigenvalue. Then $k>x$. As a polynomial in $U$ the
eigenvalue divided by $W-V$ has positive leading term and is strictly
negative throughout $[V,W]$, since $Q>0$. There are two distinct
real roots. Exactly one lies above $W$. The other is less than $V$.
The sign is positive outside the two roots and negative inside.
For the smaller root to be positive one needs and suffices that
$$
              (k-h)VW>z(V+W)^2 .
$$
Equality puts that root at zero. When $k=3B$ this inequality is
impossible, since $k<4z+h$ for $N\ge3$. When $k=3B+6A(N-2)/N$,
the strict inequality is attainable **exactly at $N=3$ and all
$N\ge7$**, by taking $V,W$ sufficiently close and positive. This
uses the strict inequality $k>4z+h$ exactly at these sizes and
$4VW\le(V+W)^2$. Sizes four through six have $k<4z+h$.

## Independent certificates

The [replay](2026-12-13-cartan-rank.py) starts with the
[separated rational table](../../explore/five-d-cs-costello/order-six/cartan/resolve.json).
For the differential it uses $[02]^6+[13]^6-[03]^6-[12]^6$.
It extracts the four coefficients of $Q$ and the identity polynomial
directly from the undivided sextics in $a,b,c$, then checks the
polynomial identities, including the cyclic sum. For a separate
interval proof use $\pi/4=\arctan(1/2)+\arctan(1/3)$ by the addition
formula, with 56 and 57 alternating terms. If the resulting interval
for $\pi^2$ is $[l,r]$, any quadratic $f$ in $\pi^2$ is bounded
below there by the minimum of
$$
 f(l),\quad f(l)+(r-l)f'(l)/2,\quad f(r).
$$
Their weighted average with weights $(1-t)^2,2t(1-t),t^2$ equals
$f(l+t(r-l))$.

The [receipt](2026-12-13-cartan-rank.json) gives positive lower
bounds scaled by $10^{18}$ and rounded down. It checks all six
common coefficients and the coefficients of $x,y,z,h,4xz-y^2$
in $N-2$, then their primed versions in $N-5$. At three and four
it checks $y',x'-y',(y')^2-4x'z'$ and the two signed original
examples before dividing by $W-V$. It checks $3B-x,4z+h-3B$
in $N-3$, and for the middle row checks $k-4z-h$ at three, its
negative at four through six, then its coefficients in $N-7$.
Finally at sizes two through eight the script builds all symmetric
pairs of $e_i-e_N$, computes their actual Gram matrices and verifies
the joint eigenvalues of the diagonal and trace contractions.

These results concern commuting colors. The three remaining cubic
coefficients disappear on that entire sector, so no additional
cubic value is inferred. Run from this directory.

~~~sh
python3 -B 2026-12-13-cartan-rank.py | cmp - 2026-12-13-cartan-rank.json
~~~
