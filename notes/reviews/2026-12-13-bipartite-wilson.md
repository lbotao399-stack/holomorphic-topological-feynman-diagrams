# Checking the bipartite Wilson coefficient

I verified the [bipartite reduction](../../explore/line-defects/4d-cs-crossing/chambers/bipartite/README.md)
with both internal poles retained. The [calculation](2026-12-13-bipartite-wilson.py)
uses the 3,972 signed monomials and solves for each rational pole
tower as in the [opposite-square review](2026-12-13-square-opposite.md).
The two pole parts exchange exactly under the star interchange.
The first two exterior coordinates also exchange exactly with the
two pairs of inverted variables. This checks the two different
symmetries behind (2). There are 1,656 divisions and 45 reversed
terminal evaluations in the [receipt](2026-12-13-bipartite-wilson.json).

Indeed the determinant product is $X^{-5}(Y/X)^{-7/2}$. Including
the inverse Jacobian gives $D^{-10}(LM)^2$. The contribution of
the internal $w$ integral before normalizing $u,v,U,V$ carries
$R^{1+h+i-2m-2n}$. After normalizing all four this becomes
$R^{5-m-n}$. The remaining Jacobians give
$2\lambda Q^2$, $2D^2/x$, $2/y^3$, $PQs$, with another
factor two for restricting the rectangle. The latter restriction
uses reciprocal $\lambda$ together with its measure. The star
exchange alone does not justify it. The bound at either star corner
is integrable since in the only case with additional radial loss
the final radial exponent is $5-d-f-h\ge0$ or $5-e-g-i\ge0$,
and the remaining angular exponents are nonnegative.

For positive data $C=y^{-2}-x^2$ and
$C/\delta=(1-x^2y^2)/((\lambda+1/\lambda)xy)$.
Since $xy<1$, the arctangent identity uses its positive branch.
The internal $t$ letters have normalized limit $-\lambda^2$
apart from the endpoints, and the extra $s$ letters have limit
$1+1/\lambda^2$. At $\lambda=0$ these limits give a cluster at
zero for $t$ and, in the reciprocal integrand, a cluster at one
for $s$. Both distances scale by $\lambda^2$ with limiting
letter $-1$. The other collision at $x=0$ on scale $\lambda$
has the imaginary pair. All three reductions retain only fourth
roots and zero. The branch, scale and weight counts in (2) agree.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-bipartite-wilson.py | cmp - 2026-12-13-bipartite-wilson.json
~~~
