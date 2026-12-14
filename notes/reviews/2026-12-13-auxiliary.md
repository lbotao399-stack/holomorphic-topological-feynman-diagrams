# Mixed twistor box under the overlap map

This calculation checks the [unrestricted mixed
box](../../explore/physics/anomalies/ks-exchange/minimal.md)
and its transformation under the [twistor
transition](../../explore/twistor-type-i/twistor/README.md).
Use the defining trace convention, contract the two open labels
by the gauge metric and work at order $\lambda^2$ with no
spectator. Put $V=z^2u$, $W=z^2v$, $A=zX$, $B=zY$.
These are two ordinary vectors and two ordinary scalar labels.
Here $d$ is the holomorphic exterior differential on the chart.

## Simplex coefficient

Use the three free incoming momenta as a basis. The fourth is
minus their sum. Consider the six cyclic orders starting with
the first vector. In one order write $P_i$ for the level just
before the vertex of label $i$, obtained by adding all preceding
momenta, and $L_j$ for the level just after the $j$th vertex.
For a vector at momentum $k_i$ the four values of its covector
factor at the vertices of the length simplex are
$2L_j-2P_i-k_i$. The last term retains the divergence.
If the two resulting three-by-four matrices are $D,E$, the
mean of their product is $D(I+\mathbf1\mathbf1^t)E^t/20$ by
uniform simplex second moments. The graph weight $1/48$ on
24 orders becomes $1/12$ on six. After multiplying by
$H^2 C_A=3/2$ the sole nonzero entry is $-1/4$ at row two,
column one. Restoring $N$ and the determinant gives the box
density
$$
               -\frac N4 B\,\operatorname{tr}
                   (dM_V\wedge dM_W)\wedge dA ,
       \qquad M_V=\partial V ,
$$
with the vector index on the left and the $B$ label
undifferentiated. Polynomiality extends the free-basis test
to dependent momenta.

## All orders in the active derivatives

Let $y$ be the column of source coordinates and $J=DP$ the
Jacobian of $P(z,x_1,x_2)=(-1/z,x_1/z,x_2/z)$. Write
$\ell=dz/z$, $f_V=\ell(V)$ and
$\delta_V=\operatorname{div}V-2f_V=z^2\operatorname{div}u$.
The pullback of the target matrix obeys
$$
 J^{-1} M'_{V'} J=M_V-f_V I-V\otimes\ell,
 \qquad J^{-1}dJ=-\ell I-dy\otimes\ell .
$$
In tensor products use the row of coefficients of a one-form
on the right. Differentiate the first identity and add the
commutator with $J^{-1}dJ$. Cancellation of the $dV$ terms gives
$$
             J^{-1}dM'_{V'}J=dM_V-df_V I-dy\otimes\partial f_V .
$$
In the trace wedge, a Hessian contracted with $dy$ gives zero
by symmetry. The two correction matrices contribute
$(3+1+1-1)df_V\wedge df_W$. Thus the transformed box minus
the source box is exactly
$$
 \boxed{\displaystyle
 \frac N4 B\left(df_V\wedge d\delta_W+
                         d\delta_V\wedge df_W\right)\wedge dA .}
$$
In particular the **whole** defect is zero on the divergence
constraint. Off that constraint it factors through the image
of the scalar variation, since $z^2\phi$ varies by $\delta_V$
in the slot of $V$, and likewise for $W$.

At the source point $(1,0,0)$ use exponential waves with
momenta $s k,s l,s p,-s(k+l+p)$ in that order. After removing
$N/4$, the coefficient of $s^4$ is
$$
          \det(k,l,p)\big(V^z l(W)+k(V)W^z\big).
$$
For $k,l,p$ the coordinate covectors and $V,W$ the first and
second coordinate vectors, the full difference is $s^4-s^3$.
Because the fourth slot is undifferentiated, its variational
coefficient detects the integrated class modulo total derivatives.
The discrepancy therefore cannot vanish in the unrestricted
class. This check concerns strict covariance of the specified
chart contacts. It does not exclude changing the prescription
or adding overlap homotopies.

The [program](2026-12-13-auxiliary.py) computes the six simplex
orders, differentiates the transformed vector Jacobian at a
general source point, and at the displayed point independently
substitutes the inverse chart in both exponential waves before
differentiating. It checks both the degree-four coefficient and
the complete factorization against the resulting polynomial.
The [receipt](2026-12-13-auxiliary.json) lists the numbers of
monomials in the independent momentum and vector entries and
the axis witness in ascending powers of $s$.

~~~sh
python3 -B 2026-12-13-auxiliary.py | cmp - 2026-12-13-auxiliary.json
~~~
