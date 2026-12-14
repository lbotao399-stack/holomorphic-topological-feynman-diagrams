# Orthogonality with arbitrary powers of the cross currents

Use the two direct currents $a,b$ and the two cross currents $l,r$
of the [determinant formula](../../explore/circuit-general/bulk3-angular/simultaneous.md#two-dipoles).
Take
$$
 W=l^i r^j (ab-lr)^d,\quad
 p=n+H+i+j+d,\quad u=H+i+d,\quad v=H+j+d .
$$
One can multiply $W$ by any product of maximal minors of the dipole
current matrix in that formula, including minors with more dipole
columns than the two used here. In that case increase $p$ by their
number, $u$ by the number containing the first selected edge as a
row, and $v$ by the number containing the second. Indeed in the
simultaneous determinant identity one may leave all conductances
except these two unchanged. The transformation of the two by two
submatrix is unchanged, and each extra minor transforms by its row
factors divided by the same determinant. The
[inversion proof](2026-12-13-dipole-determinant.md) therefore applies
with the adjusted parameters.

Write $P_h^{u,p}$ for the monic degree-$h$ orthogonal polynomial
in the beta probability law with parameters $(u,p-u)$. Then
$$
 \boxed{\displaystyle
 K\!\left[W P_h^{u,p}(a)P_k^{v,p}(b)\right]
 =\mathbf1_{h=k}\frac{(-1)^h h!}{(p+h-1)_h}K[W(lr)^h].}
$$
This formula works for signed periods, even when $K[W]=0$. The two
orthogonal polynomial families can be different. It requires neither
a disjointness assumption on two chains nor a factorization into them.

To prove it, put $w(x)=x^{u-1}(1-x)^{p-u-1}$ for $0<x<1$. The expression
$$
 P_h^{u,p}(x)=
 \frac{(-1)^h}{(p+h-1)_h\,w(x)}
 \frac{d^h}{dx^h}\big[x^h(1-x)^h w(x)\big]
$$
is a monic polynomial by the product rule and comparison of highest
powers. Integrating against $x^m w(x)$ moves all derivatives to
$x^m$ with zero boundary terms and gives zero for $m<h$.
For $m\ge h$, division by the result at $m=h$ yields the coefficient
of $P_h^{u,p}$ in $x^m$, namely
$$
 \binom mh \frac{(u+h)_{m-h}}{(p+2h)_{m-h}} .
$$
The analogous expansion for $b^k$ and the boxed diagonal rule yield
exactly the inverted moments of every monomial. Uniqueness follows
because the monic changes of basis are invertible in every finite
degree. This also proves the formula after conditioning on any fixed
exterior that leaves the two rescalings free and the integrals finite.

## Independent evaluation of the fixed exterior coefficients

For the [conditional law](../../explore/circuit-general/bulk3-angular/coupling.md)
one can verify the coefficients of both $1$ and $\log(1-\delta)$
without substituting the Euler variable. For integers $0<A,B<Q$
expand the denominator in the integral
$$
 \int_0^1 t^{B-1}(1-t)^{Q-B-1}(1-\delta t)^{-A}\,dt .
$$
The coefficient of $\delta^j$ is
$$
 \frac{(Q-B-1)!}{(A-1)!}\frac{(j+1)_{A-1}}{(j+B)_{Q-B}} .
$$
Here $A=\alpha+k$, $B=\beta+k$ and $Q=q+2k$ in the notation
of that law. The coefficients follow by integrating the convergent
binomial series termwise for $0\le\delta<1$. For $\delta>0$
take partial fractions in $j$, leaving a polynomial of degree at
most $A+B-Q-1$ if nonzero. Expand the polynomial by forward
differences and sum with
$$
 \sum_{j\ge0}\binom{j}{h}\delta^j=\frac{\delta^h}{(1-\delta)^{h+1}},
 \quad
 \sum_{j\ge0}\frac{\delta^j}{j+s}
 =\frac{-\log(1-\delta)-\sum_{j=1}^{s-1}\delta^j/j}{\delta^s}.
$$
At $\delta=0$ keep only the constant coefficient. The verification
integrates $(lr)^k$ by the independent beta factors and this series,
then uses the boxed rule and the monic norm from integration by parts.

The [verification](2026-12-13-weighted-jacobi.py) also computes the
exterior impedances as sums over separating two-component forests,
divided by the tree sum. A forest contributes its complement weight
times the product of the two signed endpoint differences of a component
indicator. Indeed adding a test edge gives the resistance between
its endpoints by the determinant lemma, with separating forests as
the coefficient of its conductance. Polarization gives the products
of indicator differences. The 22 impedance matrices, all 66 original
cycle solutions and both conditional coefficients for each chart
agree. Six parameter choices also agree through degree seven.
On graph zero the six weights in the [receipt](2026-12-13-weighted-jacobi.json)
give $6\cdot9^2=486$ exact polynomial tests using the original share
integrals. The direct cross moments give the stated slope moments
through degree twelve.

~~~sh
python3 -B 2026-12-13-weighted-jacobi.py | cmp - 2026-12-13-weighted-jacobi.json
~~~
