# Arbitrary polynomial dependence along the separation

Keep the two transverse orders $z,z^2$ and multiply either
by any polynomial $h(w)$. All other inputs are as in the
[ordered graphs](kernels.md). We show agreement with the
coproduct on these tests including the terms regular in the
separation. The spatial integrals are still heat moments.
All evaluations at shifted points below are holomorphic Taylor
evaluations with fixed barred coordinates.

Use $p,r$ for the $w$ coordinates of the two leaves on the
first line and $q$ for the leaf on the second, **including**
the displacement $\tilde w$ in $q$. Their colour matrices
are $x,x',y$ respectively. For any polynomial $f$ set
$$
 M_f(p,r)=\int_0^1 f((1-s)p+sr)\,ds .
$$
The same average is used on rational functions regular on the
formal segment. In the algebra extend $T_{m,n}(X)$ by
linearity in $w^n$ to $T_m\lbrack f\rbrack(X)$, using the physical identity
input of [the colour calculation](coproduct.md).

## Single-line bracket

In the bracket of $T_1\lbrack f\rbrack(X)$ with $T_0\lbrack g\rbrack(Y)$ the classical
term is $T_1\lbrack fg\rbrack([X,Y])$. The length-one correction has polynomial
$fg'$ and colour determined by $J_1(X,Y,\cdot)$ using the trace
pairing. The length-two term evaluated on the two distinct leaves,
with **both** assignments, is
$$
 \begin{aligned}
 &\epsilon_1\frac{M_f(p,r)g(p)-M_{fg}(p,r)}{p-r}
       \operatorname{tr}([x,Y][x',X])\\
 &\qquad+\epsilon_1\frac{M_{fg}(p,r)-M_f(p,r)g(r)}{p-r}
       \operatorname{tr}([x,X][x',Y]).                            \tag{1}
 \end{aligned}
$$
Both ratios are polynomials. Indeed, in [the heat jump](jump.md)
put $p_s=(1-s)p+s r$ on the $w$ axis. The test $z f(w)$ at
the first vertex and $g(w)$ at the second gives
$$
 \int_{0<a<b<1} f(p_a)g'(p_b)\,da\,db
 =\frac{M_{fg}(p,r)-M_f(p,r)g(r)}{p-r}.
$$
The transpose gives the second trace of (1), since
$-\operatorname{tr}(x[X,[Y,x']])=\operatorname{tr}([x,X][x',Y])$.
Exchanging the vertices gives the first term. The two assignments
of the output leaves restore the polarization factor. The
derivative vertex gives $fg'$ by its determinant.

Here is an independent derivation in the algebra.
Work first on the original GRZ matrix inputs. In their
[(2.21) and (2.23)](https://arxiv.org/abs/2309.16929v3) let $x_i$
be the position at site $i$, $X_i$ the matrix at that site,
$\partial_i$ its position derivative and $\Omega_{ij}$ the
interchange of the two colour factors. For $N$ sites,
$$
 \begin{aligned}
 \rho_N T_1\lbrack f\rbrack(X)
 &=
 \epsilon_2\sum_{\substack{1\le i\le N\\\mathrm{sites}}}
 \big(f(x_i)\partial_i+f'(x_i)/2\big)X_i\\
 &\quad+
 \epsilon_1\sum_{\substack{1\le i<j\le N\\\mathrm{site\ pairs}}}
 \frac{M_f(x_i,x_j)}{x_i-x_j}(X_i-X_j)\Omega_{ij}.
 \end{aligned}
$$
For a power of degree $m$ move the permutation past the
powers to its right in the Dunkl operator. It then acts on
the spherical projector as the identity. The $m+1$ placements
give the average of $x_i^l x_j^{m-l}$, equal to $M_f$ by
the beta integral. The derivative part gives the ordinary
symmetric ordering.

Commute with multiplication by $g(x_i)Y_i$ summed over sites.
After subtracting $\rho_N T_1\lbrack fg\rbrack([X,Y])$, the first line
leaves $\epsilon_2 fg'\{X,Y\}/2$ on a single site.
On a pair, the second line before commutation pairs to
$-\epsilon_1 M_f(p,r)\operatorname{tr}(X[x,x'])/(p-r)$.
The right commutator replaces $x$ by $g(p)[Y,x]$ and $x'$
by $g(r)[Y,x']$, one at a time. Subtracting the pair part
of the classical term gives (1).

Recovering the symmetrized product also introduces a same-site
contribution. At $p=r$ both ratios of (1) are $fg'/2$.
The sum of the two colour tensors is
$$
 (2X\otimes Y+2Y\otimes X-\{X,Y\}\otimes1-1\otimes\{X,Y\})\Omega
$$
for the inverse trace tensor $\Omega$. Multiplication maps
$(X\otimes Y)\Omega$ to $\operatorname{tr}(Y)X$.
Including the factor $1/2$ from polarization, the excess
single-site term is
$$
 \frac{\epsilon_1 fg'}4
 \left(2\operatorname{tr}(Y)X+2\operatorname{tr}(X)Y
        -2\operatorname{tr}(XY)1-K\{X,Y\}\right).
$$
Subtract it from the first line. This is exactly the matrix
of [(1) in the colour calculation](coproduct.md) times $fg'$.
Joint injectivity in GRZ Corollary 1, the physical scalar
identification and [ordered freeness](regular.md) prove the
bracket including the commutative limits.

## Algebraic coproduct

Write $F(s)=(q-s)^{-2}$ and take $f'=h$. The individual line
terms just evaluate the polynomial on the shifted lines.
In the mixed terms use
$$
 \Delta T_1\lbrack h\rbrack(X)=\tfrac12[\Delta t_{2,0},\Delta T_0\lbrack f\rbrack(X)],
 \qquad
 \Delta T_2\lbrack h\rbrack(X)=\tfrac12[\Delta t_{2,0},\Delta T_1\lbrack f\rbrack(X)].
$$
The first formula gives the coefficient
$\epsilon_1 M_h(p,q)/(q-p)$ of $\operatorname{tr}(X[x,y])$.
For the second, let $x_z,y_z$ denote the first transverse
modes at the two leaves. The bilinear coefficients are

| Colour | Coefficient |
|---|---|
| $\operatorname{tr}(X[x_z,y])$ | $2\epsilon_1 F(p)(M_f(p,q)-f(p))$ |
| $\operatorname{tr}(X[x,y_z])$ | $2\epsilon_1 F(p)(f(q)-M_f(p,q))$ |
| $J_1(X,x,y)$ | $-2\epsilon_1 F(p)M_h(p,q)$ |

For the first row differentiate $M_f(p,q)/(q-p)$ in $p$
and subtract $f(p)F(p)$. For the second differentiate in $q$
and add $f(q)F(p)$. The last row follows from the $fg'$ term
of the bracket, since
$(f(p)\partial_p+f(q)\partial_q)F(p)=-2M_h(p,q)F(p)$.

For the ordered colour $\operatorname{tr}(X[[x,y],x'])$ the
coefficient divided by $\epsilon_1^2$ is
$$
 \frac{M_f(p,r)F(p)-M_{fF}(p,r)}{p-r}
 - F(p)\frac{M_f(r,q)}{q-r}.                                      \tag{2}
$$
Indeed the first term is (1) on the first line applied to the
kernel $F$. The commutator of the two mixed parts contracts the
two opposite-line inputs, giving the second term. Exchange the
two first-line leaves for the full polarization. For two leaves
on the other line exchange the roles of the lines and keep the
actual polynomial arguments. A constant added to $f$ drops out
by $M_F(p,r)=1/((q-p)(q-r))$.

## Direct heat calculation

In the [single vertex](kernels.md) the additional polynomial
is evaluated at $(1-t)p+tq$. The first transverse result follows
by averaging it. At second order the factors for the two
transverse modes are $2(1-t)$ and $2t$. Integrate by parts using
$f'=h$ to obtain the first two rows. In the derivative vertex
the extra terms containing $h'$ cancel by $(1-t)t-t(1-t)=0$.
This gives the third row.

In the tree, contraction of $h(w')$ with the two possible
barred $w$ numerators in (5) of the graph calculation gives
zero in the sum. If $C$ is the inverse grounded matrix, their
common derivative multiplies
$-C_{21}^2 C_{22}+C_{22}C_{21}^2=0$. Only the mean remains.
Write $s=r+\theta(p-r)$ and use $\xi$ for the precision
fraction called $p$ in that calculation. The output mean is
$r+\rho((1-\xi)s+\xi q-r)$. Thus the extra multiplier in
the $\theta$ integral is
$$
 \int_0^1\!\int_0^1
 2\rho\,h(r+\rho((1-\xi)s+\xi q-r))\,d\xi\,d\rho
 =2\,\frac{M_f(r,q)-M_f(r,s)}{q-s}.
$$
All means are convex combinations before formal displacement.
The same moment bounds apply coefficient by coefficient.
The tree therefore gives
$$
 -\frac1{(p-r)^2}\int_r^p
 (s-r)\big(M_f(r,q)-M_f(r,s)\big) F'(s)\,ds .
$$
Differentiate the two factors preceding $F'$ together to
obtain $M_f(r,q)-f(s)$. Integration by parts gives (2), including
its continuous value at $p=r$. This proves the comparison for
every polynomial $h$. For $h=1$ it gives the
[previous coefficient](kernels.md#two-ordered-vertices).

[Moment tests](moments.py) · [Jacobi, finite matrices and independent
cubic expansion](sites.py) · [replay](sites.log).
