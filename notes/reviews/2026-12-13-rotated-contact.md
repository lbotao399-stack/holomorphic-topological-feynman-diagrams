# Recovering the full tangent jet test from rotated triangles

Use the relative quantum ring, commuting regular background,
character $\chi$ and variation $L_D$ of
[the comparison test](../../explore/twisted-holography-N4/annular-handle/unmarked/comparison-map.md).
I checked the single-axis formula there, including the graded
sign, with the convention that $Z_S$ is the coefficient after
moving $\theta^S$ to the left. In particular $Z_{23}=-\beta_1$.
I also checked the [two-position formula](../../explore/twisted-holography-N4/annular-handle/unmarked/quantum-conditions.md).
There $v=r_1,w=1-r_2$ puts the ghost on the earlier of the two
ordered points, the three derivative placements cancel by
alternation in two dimensions, and the Pauli trace test gives
$-1/2$ in the surviving order. These statements concern the
marked comparison and its necessary product identities. They
do not derive an unmarked bulk amplitude.

We give a sharp finite-order bound and a **single** variation
detecting every first variation in the adjacent diagonal color
directions on all mixed tangent jets at once. In the latter
statement detection means nonzero pairing with some second
class. No choice of algebra generators for the full quantum
cohomology is required.

## The rotated contact

Take a nonzero real row $u=(u_1,u_2)$ and a second row $v$ with
$\det(u,v)=1$. Use $x'=u_1 x+u_2 y$, $y'=v_1 x+v_2 y$ in the
ghost test in place of $x,y$. Denote the resulting variation by
$L_{D,u}$ and its bilinear form by $B_{D,u}$, as defined in
equation (2) of the linked test. The order $D$ is positive and
even. The change of tangent variables preserves the wedge, so
the same quantum boundary argument applies. If one also wants
vanishing on representatives from bounded-weight fields for
$D>w$, assume covariance for the rotated tests, for example under
the two-dimensional special unitary group. It suffices to rotate
the first axis onto $u/|u|$ by a real rotation and rescale the
variation by $|u|^D$. The rank conclusions alone need no such
hypothesis on a field assignment.

For an index pair $\alpha=(i,j)$ let $|\alpha|=i+j$,
$u^\alpha=u_1^i u_2^j$. Write $U_{S,\alpha,a}$ for the ordinary
jet variation of a cycle representative along $t_3$ in neighboring
colors $a,a+1$, changing only $\partial_x^i\partial_y^j Z_S$.
Keep the order convention of [equation (3)](../../explore/twisted-holography-N4/annular-handle/unmarked/comparison-map.md).
Then
$$
 B_{D,u}(U,V)=
 -\frac{2\hbar g^2 D!}{(D+2)32\pi^2}
 \sum_{a,S}\varepsilon(S,S^c)
 \sum_{|\alpha|+|\beta|=D}
 (-1)^{|\alpha|}u^{\alpha+\beta}
 U_{S,\alpha,a}V_{S^c,\beta,a}.                                  \tag{1}
$$
Indeed on ordinary jets the transfer gives the powers of $u$
by the chain rule. The wedge uses the only $y'$ variation, so
all additional derivatives must act in $x'$. At the two endpoints
$P,Q$ the product of the exterior profiles is $(Q-P)^{D+1}$
in the specified coefficient. The two spin placements give
$-2(D+1)(Q-P)^D$. Each path order contributes the moment
$1/((D+1)(D+2))$. The two variational signs are
$(-1)^{|S|}\varepsilon(S,S^c)$ and
$(-1)^{|S^c|}\varepsilon(S^c,S)$. Ordering the final odd
monomial leaves $-\varepsilon(S,S^c)$. This reproduces (1)
including the sign on the scalar and partner test.

The variation with $(S,\alpha)=(\varnothing,0)$ is absent.
Every other variation can be populated separately on a cycle by
taking the mixed derivative of the corresponding single graviton
in the linked proof. For a nonempty ghost jet choose either axis
represented in the jet for the initial first derivative of $C$.
The remaining derivatives are ordinary translations. At a constant
background a single surviving jet gets all the derivatives.
The $N-1$ consecutive differences are independent by the same
Vandermonde calculation. Subtracting the value at the background
gives elements of $\ker\chi$.

## Sharp rank for a fixed number of orientations

Fix $D=2n$ and allow at most $k$ orientations, including repetitions.
Among all scalar linear combinations of these tests and the tests
of lower positive even orders in the same orientations, the maximum
bilinear rank is
$$
             \big(8h(2n+2-h)-2\big)(N-1),
                \qquad h=\min(k,n+1),\qquad k\ge1.              \tag{2}
$$

At degree $i$ and fixed color and support, the readings are
evaluations of a homogeneous polynomial in two variables at $k$
points, so use at most $m_i=\min(k,i+1)$ coordinates. No two
degrees greater than $n$ pair with each other or with degree $n$.
Consequently the rank per color is at most twice the dimension
below $n$, plus the middle dimension. This gives
$2(8\sum_{i<n}m_i-1)+8m_n$, equal to the factor in (2).
The subtraction accounts for the undifferentiated ghost.

Choose the $k$ rows $(1,j)$ for $1\le j\le k$ and add just
the top-order forms. The block at $i,2n-i$ has entries
$\sum_{j=1}^k j^{a+b}$ for $0\le a\le i,0\le b\le 2n-i$,
up to an overall nonzero scalar and the complement permutation.
For $i\le n$ the leading $m_i$ square submatrix is positive
definite by Vandermonde. Thus every available rank is attained.
The missing undifferentiated ghost removes precisely a row
and its partner contribution. This proves (2) including the
effect of all possible lower-order additions. In particular
$n+1$ orientations attain the unrestricted order bound, and
no smaller number does.

## A single form with the common radical

For each even $D>w$ replace $u^\alpha$ in the homogeneous
order-$D$ test by its uniform probability moment on $[-1,1]^2$,
then sum over these $D$. Equivalently apply this averaging to
the rotated $L_{D,u}$ first and form the bilinear test as in
the linked equation (2). Each order uses polynomial moments,
hence also a finite linear combination by interpolation.
The sum acts coefficientwise on polynomial jets with Laurent
series bounded below. Each coefficient involves finitely many
jet orders, so this defines a single linear variation on
cohomology.

Its bilinear radical is exactly the simultaneous vanishing of
**all** $U_{S,\alpha,a}$, without an order bound. To see this,
suppose one family of coefficients is nonzero and take its first
nonzero Laurent order, fixed support and color. Form the nonzero
polynomial
$$
                 p(z)=\sum_\alpha(-1)^{|\alpha|}
                                U_{S,\alpha,a} z^\alpha
$$
at that order. Choose the other class with only the complementary
color and support varied and polynomial of variations
$(z_1^2+z_2^2)^M\overline p(z)$, conjugating coefficients,
where $2M>w$ and $M>0$. This uses only allowed mixed jets.
All pairs have total degree above the cutoff. Odd total degrees
drop out by symmetry. Since
$$
          \frac{D!}{D+2}=
              \int_0^\infty\!\int_0^1 (xt)^D e^{-x}t\,dt\,dx,
$$
the resulting coefficient up to a nonzero common scalar equals
$$
 \frac14\int_{[-1,1]^2}\!
       \int_0^\infty\!\int_0^1
        |xtu|^{2M}|p(xtu)|^2 e^{-x}t\,dt\,dx\,du>0.
$$
Positivity follows from a nonzero polynomial on a box with
interior. The reverse implication follows directly from (1).

In particular **each individual mixed jet variation descends
through every quantum boundary**. Indeed such a boundary lies
in the radical, by well-definedness of the averaged form.
Products of two elements in $\ker\chi$ also lie in the radical
by the biderivation property. Thus the quotient
$\ker\chi/(\ker\chi)^2$ has all the indicated independent
linear functionals. This does not assert they exhaust its dual.

## Checks

The [exact replay](2026-12-13-rotated-contact.py) tests 13,420
mixed displacement coefficients using five determinant-one
frames, the finite rank formula in 33 cases through $D=12$
including mixed lower orders, and the box moment calculation
through degree 12 with the complementary test shifted by six.

~~~sh
python3 -B 2026-12-13-rotated-contact.py | cmp - 2026-12-13-rotated-contact.json
~~~
