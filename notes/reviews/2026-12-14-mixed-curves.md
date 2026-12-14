# Direct mixed curve checks and the three-loop scalar

I checked the [mixed Gaussian convention](../../explore/line-defects/curve-chain/mixed.md),
[all-graph argument and substitution](../../explore/line-defects/curve-chain/mixed_all.md)
and [complete bipartite example](../../explore/line-defects/curve-chain/mixed_cubic.md).
These concern one ordered scalar graph at a time.
The common mark is a tangent mark at an internal vertex,
and the endpoints have the same real coordinate. My
[direct test](2026-12-14-mixed-curves.py) keeps all $3E$ rows of
the original matrices through every Wick evaluation.

## Exterior and Gaussian checks

The inserted vector is $(2\bar Z,x)$ in the ordered three
coordinates, the Gaussian has real variance $t/2$ and the
two complex source shifts have coefficient $t$. The heat
identity fixes $1/(2\pi^{5/2})$ per edge since the real
dilation contributes one to the divergence and each complex
one contributes two. After integrating $n$ internal vertices,
the number of complex insertions is $2q-p$ by exterior count,
where $q=E-n$ and $p$ is one in relative motion and zero
in common motion. Hence the remaining common factor with
undoubled complex rows is $2^{2q-p-E}\pi^{-5q/2}$, or
$2^{-q}\pi^{-5q/2}$.

At fixed times the script forms $B$ from the internal columns
of the incidence, $b$ from the last terminal and
$L=B^t t^{-1}B$. For the two complex coordinates the three
inserted entries in each edge column come from
$$
 t^{-1}(b-BL^{-1}B^tt^{-1}b)+t^{-1}BL^{-1}g,\qquad
 t^{-1}BL^{-1}g',\qquad t^{-1}Bv .
$$
Here $g$ and $g'$ label the tangent and normal test derivatives
and $v$ is the real position vector. The other columns are
the literal three incidence columns per internal vertex, in
vertex order, with the normal endpoint column appended when
$p=1$. The first $E$ columns are the inserted vectors, one
per edge supported on its own three rows. Moving all of these
columns first has even sign because each crosses two remaining
rows per earlier edge. This determinant test uses neither
cycle incidence nor the list of nonzero complementary minors.

The $q-p$ normal sources are each selected once by averaging
over their two signs with weight the product of the signs.
Total normal degree is $q-p$, so no other term can enter.
The tangent linear coefficient is recovered at $\pm1$ for
$q=2$ and $\pm1,\pm2$ for $q=4$ by odd interpolation. Possible
constant terms in the one tangent test vanish by the
endpoint-power argument below. For the real rows decompose
$L^{-1}/2=\sum_j d_jv_jv_j^t$ by positive pivots. A homogeneous
quadratic uses $\sum_j d_j P(v_j)$. A quartic uses
$$
 \sum_j 3d_j^2P(v_j)+
 \sum_{j<k}d_jd_k\left[
  \tfrac12(P(v_j+v_k)+P(v_j-v_k))-P(v_j)-P(v_k)\right].
$$
This follows by extracting the two even exponents on the
two-coordinate planes, since all other mixed Gaussian
moments of that degree vanish.

The [receipt](2026-12-14-mixed-curves.json) tests three resistance
vectors per graph, altogether 17,058 exact determinants. At unit
times the results before the common factor, exponential and
$U^{-5/2}$ are as follows. $U$ is the grounded tree polynomial
and $U_0$ uses one ground only.

| graph | motion | $U$ | $U_0$ | Gaussian coefficient |
|---|---|---:|---:|---:|
| one loop | relative | 8 | 4 | $1/16$ |
| one loop | common | 12 | 4 | $-1/24$ |
| substituted | relative | 138 | 66 | $35/292008$ |
| substituted | common | 204 | 66 | $-35/943296$ |
| complete bipartite core | relative | 168 | 64 | $1/18522$ |
| complete bipartite core | common | 232 | 64 | $-1/48778$ |

In particular the last two give $+1024,-1024$ after
multiplication by $4U^3$. I checked the polynomial proof
behind the general times. The rank-one part of the grounded
kernel cannot survive two real pairings when three tangent
row sums have been used. The real row of the endpoint path
then consumes the fourth such sum. Source corrections in
that direction vanish. Thus after removing $U^{-3}$ all
possible remaining variable denominators divide powers of
both coprime tree polynomials, and degree seven follows
from scaling. This justifies recovery from the derivatives
of order seven by the finite differences in the original
proof. Reversing the new path gives source $-1$ on the
new edge and no old component, since all old cycle columns
there are zero. Its insertion contributes the positive
tangent-real pair, which crosses the former relative normal
slot with one transposition. This accounts for the second
sign. The two independent tail integrals are
$\int_0^\infty (a+bu)^{-3/2}du=2/(b\sqrt a)$ and
$\int_0^\infty u(a+bu)^{-5/2}du=4/(3b^2\sqrt a)$.
With the stated powers of $U_0$ these give the signed ratio
$-3(k+3)/2$ of the two pole coefficients.

## Integration without the series join

For the first graph let $a,b$ be the two path lengths and $w$
the sum of all tail times. Use the differentiated edge on
the second path. The fixed-time coefficient including $k$
tangent derivatives, at unit separation, is
$(2p-1)(-a)^k/(2 U^{1+k})$ with $U=ab+w(a+b)$.
Its sign follows independently from the two paths.
With one internal gradient $g$ and mean vector $z$ each
path supplies the covector $[g,z,\cdot]$. Their product
has the factor $z_{\rm real}$ times the inserted two-form.
Moving the first covector past three slots on the second
path reverses sign. In the incoming join the two centred
real entries at conductance fractions $u,1-u$ differ
by $Y/\sqrt{u(1-u)}$ and the additional real factor is
$-\sqrt u\,Y$, with variance $1/2$. This reverses the
sign again. The final outgoing linear coefficient is
$[e_2,e_1,e_0]=-1$.

For a direct integration take $s=a+b$, $x=a/s$,
$\rho=sx(1-x)+w$. Thus $U=s\rho$.
The path splits give $ab$, and the tail split gives
$w^{1-p}$. After including $U^{-5/2}$ and positive measures,
the scale integrand apart from sign and $1/(8\pi^5)$ is
$$
 x^{k+1}(1-x)\rho^{-k-7/2}e^{-|h|^2/\rho}
       s^{-1/2}(\rho-sx(1-x))^{1-p}\,ds\,dx\,d\rho .
$$
The $s$ integral from zero to $\rho/(x(1-x))$ gives
$2\sqrt{\rho}/\sqrt{x(1-x)}$ or
$4\rho^{3/2}/(3\sqrt{x(1-x)})$ respectively. Restoring
the endpoint power $\bar h^{k+1+p}$, the remaining integrals
give
$$
  \frac{(-1)^k(k+1)!\,\mathrm B(3/2,k+3/2)}{4\pi^5 h^{k+2}},
 \qquad
 -\frac{(-1)^k k!\,\mathrm B(3/2,k+3/2)}{6\pi^5 h^{k+1}} .
$$

For the three-loop substitution put $A,B$ for the grounded
and ordinary tree polynomials of the inserted seven edges.
The two-loop fixed-time identity supplies the form of a
single edge of resistance $r=A/B$ differentiated twice,
with its coefficient in the normal-real component determined
by the two endpoint directions. In particular the full
three-loop raw coefficient at unit separation is
$$
               (2p-1)\frac{AB a^2}{4U^3}.
$$
This is also checked directly in the original eleven or
twelve edges above. To see the measure conversion, write
$U=B\,U_{\rm parent}(r)$ by eliminating the four new internal
vertices in the grounded determinant. The factor
$AB B^{-11/2}=r B^{-7/2}$ multiplies the twice-differentiated
parent coefficient. At new times $\lambda t_i$ with
$\sum t_i=1$ one has
$r=\lambda A(t)/B(t)$ and $B(\lambda t)=\lambda^2B(t)$.
Thus this factor times the seven-edge measure is exactly
$dr\,B(t)^{-7/2}dt$. The extra normalization and determinant
factor give $1/(8\pi^5)$. Splitting the two length-three
branches of the theta and fixing the remaining branch to one
by homogeneity yields the following independent mass evaluation,
$$
 \frac14\int_0^\infty\int_0^\infty
       \frac{a^2b^2}{(ab+a+b)^{7/2}}\,da\,db
 =\frac{\mathrm B(3,1/2)}4
      \int_0^\infty\frac{b^{3/2}}{(1+b)^3}\,db
 =\frac{\pi}{10}.
$$
Here $a,b$ denote the theta branch lengths only in this
display. This gives $1/(80\pi^4)$ times the parent integral
with $k=2$. Since $\mathrm B(3/2,7/2)=5\pi/128$ the two
answers are exactly
$$
                 \frac{3}{4096\pi^8 h^4},\qquad
                -\frac1{6144\pi^8 h^3}.
$$
For higher orders the two branch splits have moments
$2/((j+1)(j+2))$ and $2/(j+2)$. The reciprocal branch change
has Jacobian $abc/(ab+bc+ca)^3$, giving normalized mixing
weight $\mathrm B(1/2,3)$ and the moment sum in the
substitution proof. The replay compares that sum to the
telescoping expression through order 27. The replacement
adds four vertices, an even number of internal slots in
total, so no extra sign enters at iteration.

## Order bound and convergence

In a two-terminal series construction every internal joining
vertex must use at least one complex derivative or real
fluctuation. Otherwise its two residual forms have a common
annihilating internal vector. Real fluctuations survive in
even count at the join, so they cost at least one additional
degree per pair. The power $q/2+k$ before relative motion
follows as stated for these graphs. In general, on factoring
the internal columns one may take the unit current as first
remaining row and ordinary cycles as the others. The real
covariance restricted to distinct edges is minus half the
grounded cycle operator. Pairing the first real row in
the odd-column expression therefore requires a repeated
tangent row sum if every tangent slot took its mean. This
removes that term and gives at most $q-1+k$ powers of the
endpoint difference. For multiple real axes the repeated
real factors are identical even exterior elements. Their
square is the determinant of an odd-matrix square, zero
because its positive power traces vanish by cyclic
exchange. These checks use fixed real endpoints.

For the sorted resistance sectors in the all-graph proof,
let $i$ index a prefix, $k_i$ be its cycle count with
terminals identified, and $a_i$ indicate connection.
Each real pair wholly in the prefix can cost one inverse
ratio power. Every crossing pair can be oriented with its
larger time outside. The available complex differential
columns give at most $i-H k_i+p a_i$ real insertions.
Consequently with $\beta_i=i-(H+1)k_i+p a_i$ the
logarithmic-measure exponent after scale integration is
at least $\beta_i/2$. Equality to zero requires a fully
saturated connecting prefix with all pairs there internal.
At that face the outside mean vanishes, all internal-source
response outside vanishes, and the outside real covariance
is that of the contracted graph. At fixed outside Gaussian
position its edge differences, together with the complex
source shifts, annihilate its top internal differential by
dilation. This is a cancellation after summing pairings at
each endpoint degree. In squared sector variables the
numerator therefore vanishes on each face with a threatened
zero exponent. Polynomial divisibility by the product of
those variables proves convergence on intersections too.
This verifies the absolute statement after the Gaussian,
including the decay in scale from the vanishing of the
degree-zero mean term. It does not require integrating each
individual signed Wick term absolutely.

~~~sh
python3 -B 2026-12-14-mixed-curves.py | cmp - 2026-12-14-mixed-curves.json
~~~
