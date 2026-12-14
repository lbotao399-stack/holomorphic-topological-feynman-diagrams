# Two chains and the strongest possible correlation

For the direct dipole currents on [graph zero](simultaneous.md#all-four-individual-powers-on-graph-zero),
the maximum absolute Pearson correlation between any two nonconstant
square-integrable real functions of the two currents is **$1/735$**.
Centered linear functions attain the bound. The general result below
is local in the exterior resistances. At that level increasing functions
of the two currents have nonpositive covariance. Integration against a
signed exterior weight preserves the polynomial identities but requires
a separate sign test for any inequality.

## Exterior circuit

Use the [chain hypotheses and measure](chain_omissions.md#setting-and-theorem)
with two chains of lengths $L,M\le H$ on disjoint vertices, one unit
segment dipole on each in two of the $H$ source directions. Assume the
exterior obtained by removing both chains and their internal vertices
is connected. Fix all exterior resistances and take one as the scale.
Write $n$ for the loop number and set
$$
 q=n+H,\qquad \alpha=n+L-1,\qquad\beta=n+M-1 .
$$
The [single chain proof](chain_omissions.md#proof-by-coordinates-on-the-current-volume)
applied in turn to each chain says that the original density times the
Kirchhoff polynomial to power $q$ depends on these segments only through
the two dipole resistances to power $n-1$ each. Indeed after dividing by
those two powers the product is separately constant in both lists.

Let $S,T$ be the total chain resistances. Write $f,g$ for their fractions
on the chosen dipole segments. The share simplices are independent of one
another and of the totals, with Dirichlet parameters $n$ on each dipole
and one elsewhere. Thus $f,g$ have beta parameters $(n,L-1),(n,M-1)$,
using a unit constant for a zero second parameter.

Compute the exterior impedance matrix
$\bigl(\begin{smallmatrix}U&C\\C&V\end{smallmatrix}\bigr)$
by testing the two end-to-end unit dipoles against the inverse grounded
exterior Laplacian. The columns are independent, so $D=UV-C^2>0$.
The Kirchhoff polynomial is the exterior one times
$$
 D+VS+UT+ST=(S+U)(T+V)-C^2.
$$
Indeed, suppress the chains by series reduction, add the two conductances
$1/S,1/T$ by the determinant lemma and multiply by $ST$ to convert from
the tree to the complement convention. Put
$$
 \delta=C^2/(UV),\quad x=VS/D,\quad y=UT/D,\qquad
 Z=1+x+y+(1-\delta)xy .
$$
With the exterior factor removed, the positive conditional density is
a constant times $x^{\alpha-1}y^{\beta-1} Z^{-q}\,dx\,dy$.
If the exterior factor is zero this still defines the same auxiliary law.

Let $\eta,\theta$ be the probabilities that the first and second chains
respectively lose a segment in the weighted spanning tree. The
[direct and cross currents](simultaneous.md#two-dipoles) satisfy
$$
\begin{aligned}
 \eta&=x(1+(1-\delta)y)/Z,&
 \theta&=y(1+(1-\delta)x)/Z,\\
 a&=1-f\eta,& b&=1-g\theta,\\
 l&=g C T/(D Z),& r&=f C S/(D Z).
\end{aligned}
$$
For instance, series elimination sends fractions $f,g$ of the dipoles
to the end-to-end sources. The total chain currents are obtained by
solving the two by two system with exterior impedance plus
$\operatorname{diag}(S,T)$ on the left and exterior impedance times
$\operatorname{diag}(f,g)$ on the right. Lift the direct readings by
$1-f,1-g$ respectively. The omission probabilities also follow by
logarithmic differentiation of the complement polynomial.

## An affine conditional law

Put $v=y/(1+y)$ and $h(v)=\delta v(1-v)/(1-\delta v)$. Substitution gives
$$
 \theta=v-\eta h(v),\qquad lr=fg\eta(1-\eta)h(v).
$$
The change from $x$ to $\eta$ at fixed $v$ has
$x=\eta/((1-\eta)(1-\delta v))$. Hence $\eta$ has beta parameters
$(\alpha,q-\alpha)$ and is independent of $v$, whose density on $(0,1)$
is
$$
 \frac{v^{\beta-1}(1-v)^{q-\beta-1}}{(1-\delta v)^\alpha I_0},
 \qquad
 I_k=\delta^k\int_0^1
 \frac{v^{\beta+k-1}(1-v)^{q-\beta+k-1}}
 {(1-\delta v)^{\alpha+k}}\,dv.
$$
All these integrals are finite since $0\le\delta<1$. In particular
$\mathbb E[h(v)^k]=I_k/I_0$.

The triple $(f\eta,(1-f)\eta,1-\eta)$ has Dirichlet parameters
$(n,L-1,q-\alpha)$ by the beta change of variables. Thus
$a=1-f\eta$ has beta parameters $(H,n)$, while $P=(1-\eta)/a$
is independent of $a$ with beta parameters $(q-\alpha,L-1)$.
This yields the exact coupling
$$
 b=1-g(v-h(v))-R a,\qquad R=g h(v)P .
 \tag{1}
$$
The three factors $g,v,P$ are independent of one another and of $a$.
All are sampled at the same fixed exterior. Since $0\le h(v)\le v<1$,
the conditional average of any bounded increasing function of $b$
decreases weakly with $a$. Taking its covariance with an increasing
function of $a$ proves the sign claim by averaging the product of
differences on two independent copies.

## All polynomial modes

Let $J_k$ be the degree-$k$ monic polynomial orthogonal to all lower
powers in the beta law with parameters $(H,n)$. These are the monic
shifted Jacobi polynomials. Both marginals have this law by exchanging
the chains. By (1) the conditional mean of $J_k(b)$ is a polynomial
in $a$ of degree at most $k$, with leading coefficient
$$
 \lambda_k=(-1)^k\mathbb E[R^k]
 =(-1)^k\frac{(n)_k(q-\alpha)_k}{(\beta)_k(H)_k}\frac{I_k}{I_0}.
$$
As usual $(t)_k=\prod_{j=0}^{k-1}(t+j)$. Pairing against a lower power
of $a$ gives zero because the reverse conditional expectation also
preserves degree. Thus $\mathbb E[J_k(b)\mid a]=\lambda_k J_k(a)$.
For every $k\ge1$, $|\lambda_k|\le\mathbb E[R]$, with equality at
$k=1$. Polynomials are dense in this beta space by continuous
approximation on $[0,1]$. Expanding centered functions in its orthogonal
basis and applying Cauchy–Schwarz proves the maximal correlation claim
with bound $\mathbb E[R]$ at each exterior.

One can evaluate $I_k$ in elementary functions for these integer powers.
For $\delta>0$, substituting $z=1-\delta v$ gives
$$
 I_k=\delta^{1-q-k}\int_{1-\delta}^1
 z^{-\alpha-k}(1-z)^{\beta+k-1}(z-1+\delta)^{q-\beta+k-1}\,dz.
$$
After expansion every term integrates to a difference of powers or
$-\log(1-\delta)$. At $\delta=0$ only $I_0$ survives and equals the
ordinary beta integral with parameters $(\beta,q-\beta)$.

## Removing the exterior variables

Using the product formula for $lr$ above and evaluating the three
independent beta integrals gives
$$
 \lambda_k=(-1)^k\frac{(q)_{2k}}{(n)_k(H)_k}
                 \mathbb E[(lr)^k].
$$
Both sides can be integrated against the exterior marginal. For a signed
kernel this gives, with $K$ the original oriented integral,
$$
 K[J_j(a)J_k(b)]
 =\mathbf1_{j=k}\,(-1)^k
 \frac{(q)_{2k}\lVert J_k\rVert^2}{(n)_k(H)_k}\, K[(lr)^k].
$$
The norm is taken in the normalized beta law. This identity uses no
division by a signed period.

For graph zero the reduced density has fixed negative sign on the
product of simplices. Normalizing by its negative total therefore gives
a probability measure on positive projective lengths. The marginal
law of $a$ is constant across exteriors, so (1) and independence of its
coefficients from $a$ survive taking the mixture. Substituting $i=j=k$
in the [cross integral](../../../notes/reviews/2026-12-13-dipole-determinant.md)
gives the complete slope law
$$
 \mathbb E[R^k]=
 \frac{(1)_k^2(2)_k^2(3)_k}{(5)_k(6)_k^2(7)_k^2}.
$$
These are the moments of a product of five independent beta variables
with parameters $(1,4),(1,5),(2,4),(2,5),(3,4)$.
Equality of the laws follows by polynomial approximation on $[0,1]$.
At $k=1$ the bound is $12/(5\cdot6^2\cdot7^2)=1/735$.

## Exact checks

The [verifier](coupling.py) uses three length lists per graph on all
22 eligible census rows. Each of the 66 grounded solves checks both
direct and both cross currents, the cross product and the density
after removing its two dipole powers. The [receipt](coupling.json)
stores conditional integrals as coefficient pairs of $1,\log(1-\delta)$.
For six choices of lengths and dimensions the code integrates powers of
$f\eta$ and $g\theta$ before orthogonalizing up to degree seven. Replacing
each current by its complement changes the leading sign in both modes
and leaves the diagonal unchanged. The graph zero calculation uses the
original nine share blocks through bidegree $(12,12)$.

~~~sh
python3 -B coupling.py | cmp - coupling.json
~~~
