# Sharp scalar tests for the closed angular source

This checks the [closed measurement](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-cycle.md) and refines its [formal moment tests](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-moments.md). All statements about polynomial degree of the probes below are at complex points.

In three normals, **one fixed polynomial** together with affine probes suffices at every rank. The least possible degree of that polynomial, uniformly in the rank, is **three**. A nondegenerate quadratic works at ranks through **five** and first fails at six. For genuine finite punctures we also give examples attaining the [finite Taylor gap](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-support.md) for every number of points and every order at total rank one.

## Scope of the scalar measurement

On annular support integration by parts transfers each normal derivative of the angular form to the test with the opposite sign. The derivative of the cutoff gives the barred derivative of a compactly supported form in the punctured space. The two tangent vector generators and the three normal ones of the test occur in volume order, and the tangent form has even degree. The sign therefore gives $M_\alpha$ on the monomial $w^\alpha$ in the conventions of the closed calculation. The flux differential of a constant normal vector removes its corresponding dipole. At level zero a regular vector field has at most one derivative on the flux in the bracket, and multiplication by holomorphic coefficients cannot increase its pole order. This confirms the use of fixed flux and centered moments at order two and above. The test extracts a coefficient in that sector, with no assumption that it is itself closed in the twisted complex.

Each tangent rotation has total weight $-2$ on the three specified slots, forcing $2g-2+b=-2$ with genus $g$ and $b$ additional flux flags. This leaves only the polarized cubic. For the separate Hamiltonian test the tangent barred generators must both belong to the compact test by the simultaneous contraction argument. Translation invariance on that test selects its integral, so its weight at most $-1$ in each tangent direction excludes positive genus. In the primary tree calculation the two inputs at a terminal vertex either wedge to zero or have product with zero divergence. These checks use the homogeneous operations of the punctured space. In particular they impose no prescription for contact terms on the omitted defect.

For the full scheme of moments, the signed permutation expression $H_N$ in the linked note gives the linear functional on symmetrized tensors divided by $N!$. Its insertion formula at $N+1$ implies multiplication by each power sum, and the distinct-label tensors obtained from the same formula span the invariant ring. This proof is valid over nonreduced commutative complex algebras as well. Below we examine which smaller families of scalar responses detect the complex points.

## One additional cubic suffices

Let $\Lambda$ be a complex linear functional on polynomials in $w_1,w_2,w_3$, with $\Lambda(1)=N$ a positive integer. Suppose
$$
       D_f(t)=\exp\Lambda\log(1+tf)
$$
is polynomial of degree at most $N$ for every $f=s\cdot w+uP(w)$, with $s$ a triple of scalars and $u$ a scalar. Constants may also be added by the change of variable $t/(1+ct)$ for constant $c$. Work locally on an open set of parameter space where the distinct roots $g$ of $y^N D_f(-1/y)$ separate, with multiplicities $m_g$. Their power sums give the identity
$$
 E(z)=\Lambda(\exp(zf))=\sum_g m_g e^{zg}.
$$
All series can be used formally. Every root is algebraic, homogeneous of degree one, and bounded in absolute value by a constant times the norm of the parameter vector. The latter follows from the monic homogeneous polynomial on the compact unit sphere.

Take $P=w_1^2+w_2^d$ for any $d\ge3$. Direct differentiation gives
$$
 \partial_u E=z^{-1}\partial_{s_1}^2 E+z^{1-d}\partial_{s_2}^d E .
$$
Separate each exponential after clearing powers of $z$. Indeed for each other root $h$ a sufficiently high power of $\partial_z-h$ kills its polynomial multiple while acting invertibly on polynomial multiples of $e^{zg}$. In the equation for each root, after cancelling $e^{zg}$, the coefficient at $z^{2-d}$ is solely $\partial_{s_2}^d g$. Thus $g$ is locally polynomial in $s_2$. This polynomial identity extends along the whole line by substituting the polynomial into its monic equation. The linear growth bound forces degree at most one. The last term above then contributes just $z(\partial_{s_2}g)^d$. The constant and linear terms give
$$
 \partial_{s_1}^2g=0,\qquad
 \partial_u g=(\partial_{s_1}g)^2+(\partial_{s_2}g)^d .
$$
Being separately affine in $s_1,s_2$, the root is jointly affine by the same growth bound on lines. The two slopes are independent of $u$ by the displayed equation. Degree-zero homogeneity leaves them constant since only $s_3$ remains. Integrating in $u$ and using homogeneity once more gives precisely
$$
            g=a_1s_1+a_2s_2+a_3s_3+u(a_1^2+a_2^d)
$$
for three constants. All roots are therefore evaluations. Setting $u=0$ in the power sums and comparing coefficients gives $\Lambda$ as a sum of $N$ evaluations with the indicated multiplicities.

The same argument works in any number of variables by using distinct powers at least two on all but one of them in a single polynomial. Eliminate the largest power first, whose lowest exponent of $z$ is unique, then continue until all tested variables have affine dependence. The converse in every dimension is immediate from a product of $N$ linear factors.

## A nondegenerate quadratic first fails at six

A quadratic of rank at most two fails already at two colors by the two-plane example in the [moment calculation](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-moments.md#one-quadratic-direction-can-fail). We prove the sharp lower bound for a nondegenerate one. Make a linear change to
$Q(w)=w_1w_3-w_2^2$, writing $Q(w)=w^{\mathsf T}G w$ with $G$ its symmetric coefficient matrix. Take $P=Q$ above. Separating exponentials gives
$$
           Q(\partial_s)g=0,\qquad g_u=Q(\nabla_s g).             \tag{1}
$$

**Restriction to $u=0$.** The distinct roots are still distinct and regular at $u=0$ for generic $s$. Here are details to handle a possible collapse. The discriminant and coefficient denominators of the square-free polynomial over the rational function field can be kept nonvanishing on a small polydisc in $s$ times a punctured disc in $u$, after removing their powers of $u$. This follows by choosing $s$ where their first nonzero coefficients do not vanish. A circuit of the puncture permutes finitely many branches. The cover $u=v^{N!}$ therefore makes every branch single-valued. The monic equation bounds the roots there, so their Laurent series in $v$ have no negative powers and have holomorphic coefficients in $s$. In powers of $u$ the second identity of (1) now determines every positive coefficient from lower ones. In particular all nonintegral powers vanish and the initial root function determines the entire branch. Distinct branches have different initial functions and hence distinct generic initial values.

Write $g_0=g(s,0)$, $\Gamma=\nabla_s g_0$, and $H$ for its Hessian. Differentiating the first identity of (1) in $u$ and using the second gives
$$
      \operatorname{tr}(GH)=\operatorname{tr}((GH)^2)=0,
      \qquad Hs=0 .
$$
Indeed the third derivatives occur only through the gradient of the first equation. The final identity is Euler homogeneity. The operator $GH$ is self-adjoint for the bilinear form $G^{-1}$. For generic $s$ the orthogonal complement of $s$ is a nondegenerate plane, carrying an operator with vanishing trace and trace of the square. Its determinant vanishes, so $H$ has rank at most one.

If all Hessians vanish, the linear roots already give $N$ evaluations by polarization of the affine moments. Otherwise choose a root of Hessian rank one. As $H$ is symmetric of rank one, its column line is null for $Q$ by the trace identity. On the chart where its first coordinate is nonzero we have
$$
       d\Gamma_2=z\,d\Gamma_1,\qquad
       d\Gamma_3=z^2\,d\Gamma_1,\qquad
       s_1+s_2z+s_3z^2=0 .                                     \tag{2}
$$
The missing chart, where the null direction is always the third axis, is impossible for generic $s$ by $Hs=0$. The function $z$ cannot be constant for the same reason.

Put $K=\mathbb C(\Gamma_1,\Gamma_2,\Gamma_3)$. This field has transcendence degree one since the differential rank is one. Indeed algebraically independent functions can be extended to a transcendence basis and their partial derivations extended over the finite separable extension, forcing their differentials to be independent. In particular $K$ is finite over $\mathbb C(\Gamma_1)$, and differentiating the minimal polynomial of $\Gamma_2$ over that field shows that $z\in K$. Write $e=[K:\mathbb C(z)]$. Differentiation of the minimal polynomial of $g_0$ gives $\Gamma_i\in\mathbb C(s,g_0)$, and Euler's identity gives $g_0=s\cdot\Gamma$. Hence
$$
    \mathbb C(s,g_0)=K(s_2,s_3),\qquad
    [\mathbb C(s,g_0):\mathbb C(s)]=2e .
$$
In fact $s_2,s_3$ are algebraically independent over $K$ by transcendence degree. Adjoining them preserves the degree $e$, and the equation for $z$ in (2) is irreducible over $\mathbb C(s)$ because its discriminant $s_2^2-4s_1s_3$ is nonsquare.

**Excluding degrees one and two over the null direction.** Put
$$
   A=\Gamma_2-z\Gamma_1,\qquad B=\Gamma_3-z^2\Gamma_1 .
$$
Then $g_0=s_2 A+s_3 B$. Substituting $s_1=-s_2 z-s_3 z^2$ in the monic equation of $g_0$ and specializing $(s_2,s_3)$ to the two unit vectors shows $A,B$ integral over $\mathbb C[z]$. We use the original characteristic polynomial so all coefficients are polynomial. Swapping indices 1 and 3 gives $A-B/z$ and $-B/z^2$ integral over $\mathbb C[1/z]$. Thus $B$ grows at most quadratically at infinity, $A$ at most linearly, and $A-B/z$ is bounded on every branch. With prime denoting differentiation in $z$, (2) yields
$$
                       A'=-\Gamma_1,\qquad B'=2z A'.
$$
For $e=1$ the integral rational $A$ is affine, contradicting nonconstant $\Gamma_1$.

For $e=2$ write $K=\mathbb C(z,\sqrt R)$ with $R$ square-free, nonconstant and polynomial. Write $A=a+b\sqrt R$, $B=c+d\sqrt R$. All four coefficients are polynomials. Indeed taking the trace gives the rational parts integral, and the squares of the remaining parts are polynomial, excluding denominator factors by square-freeness. Growth of both conjugates gives $a$ affine and $b$ a nonzero constant, so $\deg R\le2$. The boundedness of $A-B/z$ then gives $d=bz+d_0$ for a constant $d_0$. Comparing radical terms in $B'=2z A'$ gives
$$
                         2bR=(bz-d_0)R'.
$$
This excludes degree one by leading terms and degree two because every simple root would be $d_0/b$. Thus $e\ge3$ and the original characteristic polynomial has degree at least six.

The [sextic construction](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-moments.md#a-nondegenerate-quadratic-at-six-colors) attains the bound. Its derivative curve has entries $(p^2,pq,q^2)/r^2$ for $p=z^2,q=2z^3+1,r=z^4-z$, giving the claimed null tangent and a nonzero critical-value Hessian. The power-sum differential recurrence follows by the chain rule and propagates the coefficients of the quadratic parameter from the affine data. The [independent replay](2026-12-13-bulk-cycle.py) checks the recurrence through power eight and recovers the sextic at three specializations by multiplication on the quotient by the critical numerator. In particular the first specialization has zero quadratic parameter and six distinct values. Thus one fixed quadratic can never serve uniformly at all ranks, proving optimality of the cubic above.

## Finite punctures and a sharp gap at every support size

For actual smooth closed forms off a finite support, the [local test](../../explore/twisted-holography-N4/annular-handle/unmarked/bulk-support.md) has a stronger input than abstract moments. Uniform convergence on arbitrarily small linking spheres gives entire local logarithmic tails. At each separated affine zero, monodromy first makes the local weight integral. Exponentiating the tail then gives a zero-free entire function meromorphic at infinity, hence constant. In the integrable case the cutoff estimate is bounded by the annular absolute mass times a nonnegative power of the radius, so even the first derivatives disappear. The local Laurent classes determine the global class by the cover with small polydiscs and the punctured space. This comparison keeps the locations of the representatives fixed.

Suppose there are $s$ distinct points with order bound $d$ and put $K=s(d+1)$. For rank $N$ the consecutive tests through degree $N+K-1$ in the linked proof suffice. In fact $D'/D=A/B$ where $B$ has degree $K$ and $A$ has leading coefficient $N$ times the leading coefficient of $B$ at degree $K-1$. For the truncation $P$ through degree $N$ the leading terms of $BP'-AP$ cancel, giving degree at most $N+K-2$. The proposed gap annihilates all these coefficients, proving the equality by the differential equation.

Here is a sharpness construction at $N=1$ for **each** $s,d$ with $K\ge2$. Take the points at distinct nonzero coordinates $c_i$ on a line, and a further distinct nonzero coordinate $c$. For the coordinate probe put
$$
  B=\prod_i(1+c_i t)^{d+1},\quad P=1+ct,\quad
  \lambda=c B(-1/c)(-c)^{K-1},\qquad
  A=(cB-\lambda t^{K-1})/P .
$$
The choice of $\lambda\ne0$ makes $A$ a polynomial. The proper fraction $A/B$ has leading behavior $1/t$ at infinity. Its unique partial fractions are realized by point masses and local angular derivatives through order $d$. Indeed at each $c_i$ the functions
$$
 \frac{c_i}{1+c_i t},\qquad
 \frac{(-1)^{j-1}t^{j-1}}{(1+c_i t)^{j+1}}\quad(1\le j\le d)
$$
have distinct exact pole orders and span all the required partial fractions there. Take the corresponding moments along the line, with zero transverse derivatives. Only the mass terms contribute to the coefficient of $1/t$, so the masses sum to one. This example allows general complex local moments as in the analytic test.

The solution $D(0)=1$ has $BP'-AP=\lambda t^{K-1}$. Hence $D-P$ first has coefficient $-\lambda/K$ at degree $K$. Every affine probe restricts on the line to a shift and a scale. Replacing $D$ by $(1+bt)D(at/(1+bt))$ preserves the gap and preserves nonvanishing in degree $K$ when $a\ne0$. This includes translation to centered data. Thus even using all affine probes, the first $K-2$ omitted coefficients cannot suffice. The [receipt](2026-12-13-bulk-cycle.json) checks all 24 such examples with $s\le5,d\le4$ using exact coefficient division.

~~~sh
python3 -B 2026-12-13-bulk-cycle.py | cmp - 2026-12-13-bulk-cycle.json
~~~
