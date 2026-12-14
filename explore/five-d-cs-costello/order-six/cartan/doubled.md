# Eleven integrations on two disjoint expanded stars

The two [six-loop sums](fold.md) on core **62** have
**three-dimensional formulas**. Use one triangle as before and
exchange the second triangle for a star. At fixed total lengths
on that star we obtain a three-variable box whose integration
reduces to conics on its faces. The remaining radial split
uses a cubic with a single shape parameter.

## The second triangle

Use the first triangle $0,7,8$ with exterior terminals $2,3,9$.
The remaining nine edges form a star with centre $4$ in parallel
with an expanded star. The latter has internal triangle $6,5,1$
in the corresponding terminal order. Put $D(s)=s_1s_2+s_2s_3+s_3s_1$.
Replace this internal triangle by a star with positive arms
$s_i$. Then
$$
  \text{side opposite }i=D(s)/s_i,\qquad
  \text{sum of sides}=D(s)^2/(s_1s_2s_3).
$$
The inverse multiplies the two sides meeting each vertex and
divides by the sum of all sides. The absolute Jacobian from arms
to sides is $D(s)^3/(s_1s_2s_3)^2$. Write $b_i$ for the length
after adding the outgoing edge to $s_i$. Thus
$0<s_i<b_i$ independently. Completing the square in the internal
triangle cycle current gives the sum of sides as pivot, and
the residual energy is exactly that of the star. At the
[sharp pole](poles.md) the combined Jacobian and pivot therefore
give
$$
                   (s_1s_2s_3)^{11/2}D(s)^{-12}.
 \tag{1}
$$

We can work with individual monomials by the
[dilation argument](direct.md#two-separate-ratio-integrations).
Let $e_i$ be their powers of the three sides and $e=\sum e_i$.
Then $0\le e_i\le6$ and $e\ge5$. The upper bounds follow by
scaling one side to infinity. At simultaneous collapse of all
three, the pivot vanishes to order one and the remaining
determinant is positive, so the radial exponent is
$2+e-15/2>-1$. After expanding the outgoing factors
$(b_i-s_i)^{f_i}$, each box integral has the form
$$
  \int_{0<s_i<b_i} D(s)^{e-12}
            \prod_i s_i^{11/2-e_i+j_i}\,d^3s,
  \qquad 0\le j_i\le f_i .
 \tag{2}
$$
It converges termwise. An individual exponent is at least
$-1/2$. When two arms approach zero with the third positive,
the radial exponent is $e_k+j_i+j_j$ for the remaining
index $k$. For all three it is $e+\sum j_i-11/2$.
Partitioning by the order of the arms makes these tests
sufficient since $D(s)$ is between the product of the two
largest arms and three times that product.

## Faces and a scalar test

The integral (2) has homogeneity $e+\sum j_i-9/2>0$ in the
three upper bounds. Divide the sum of the upper face integrals,
each multiplied by its corresponding $b_i$, by this homogeneity.
This is (2) by radial integration on the three regions with
prescribed largest $s_i/b_i$.

On each face put $s_i=a^2,s_j=b^2$ for the two moving arms and
$s_k=c>0$. The polynomial in the denominator is
$$
                (b^2+c)a^2+cb^2 .
$$
The differential in $a$ is even rational. Its primitive is
rational plus a multiple of
$\arctan(a\sqrt{b^2+c}/(b\sqrt c))$, over the field with
$\sqrt{b^2+c}$ adjoined. The latter curve is rational in
$b+\sqrt{b^2+c}$. Thus the face needs at most two successive
logarithmic integrations on rational curves. Under algebraic
variation of the three $b_i$ it needs at most two successive
meromorphic differentials by the [moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants).

For a separate positive test of the face operation,
$$
 \int_{(0,1)^3}\frac{\sqrt{s_1s_2s_3}}{D(s)}\,d^3s
       =\frac{24}{5}\big(1+\pi-3\sqrt2\arctan\sqrt2\big).
$$
Indeed the homogeneity is $5/2$ and the three equal faces
give $4a^2b^2/(a^2+b^2+a^2b^2)$ on the unit square.
After removing the four and integrating in $a$ one has
$$
      \frac{b^2}{1+b^2}
     -\frac{b^3}{(1+b^2)^{3/2}}\arctan\frac{\sqrt{1+b^2}}b .
$$
With $c=\sqrt{1+b^2}$ the second term before subtraction
has primitive
$(c+1/c)\arctan(c/b)-\arctan b+(3/\sqrt2)\arctan(\sqrt2 b)$.

## Conductance rays and a fixed cubic

After merging the second star, use the [parallel conductance
chart](parallel.md#scale-at-fixed-terminal-response) for the
two stars on terminals $2,3,9$. Let $G$ be the total conductances
in order of opposite terminals, $j$ those from the merged star,
and $G-j$ those from the simple star. Then
$$
 b=j/D(j),\qquad
 \text{simple star lengths}=(G-j)/D(G-j).
$$
The six-length Jacobian is $[D(j)D(G-j)]^{-3}$ and the residual
cycle determinant is $D(G)/(D(j)D(G-j))$. The factor left after
(1) for these six lengths is
$$
                  \frac{[D(j)D(G-j)]^{9/2}}{D(G)^{15/2}} .
$$
The first triangle has response arms $G/D(G)$.
Use the [six-length rule](six_lengths.md) with
[residue cancellation](periods.md#which-logarithms-survive)
at that response.

Set
$$
 G=(x,y,1),\qquad R=(r,t,1),\qquad j=\lambda R,\qquad
      0<\lambda<\min(x/r,y/t,1).
$$
All four ratios are positive. The absolute radial factor
on $G_3=1$ is one, and $d^3j=\lambda^2\,dr\,dt\,d\lambda$.
Write $f=\sum f_i$ and let $m$ be the total power on the simple
star. Including the omitted outgoing powers of $b$ in (2),
the merged star factor scales as $\lambda^{9/2-e-f}$ because
$b=R/(\lambda D(R))$. Thus the remaining split differential
up to factors independent of $\lambda$ is
$$
  \lambda^{31/2-e-f}\,
             D(G-\lambda R)^{9/2-m}
             \prod_i(G_i-\lambda R_i)^{m_i}\,d\lambda ,
       \qquad \sum_i m_i=m .
 \tag{3}
$$
In particular it is a rational multiple of
$d\lambda/\sqrt{\lambda D(G-\lambda R)}$ with poles only
at branch points. For almost every fixed $G,R$ it converges
at the upper end since just one conductance vanishes there.
At the lower end the original positive monomial uses the same
homogeneity with a strictly positive box integral. Absolute
convergence therefore forces $e+f\le16$, which also gives
termwise convergence of (3).

Introduce the shape
$$
  k=\frac{D(G+R)-D(G)-D(R)}{\sqrt{D(G)D(R)}} ,
       \qquad \lambda=\sqrt{D(G)/D(R)}\,v .
$$
Then $D(G-\lambda R)=D(G)(1-kv+v^2)$. Trade $y$ for $k$
at fixed $x,r,t$. The inverse requires at most a quadratic
in $y$ by squaring once. Retain every positive solution
satisfying the unsquared equation and include the factor
$1/|\partial_y k|$ on each branch. The [test values](doubled.json)
prove generic nonzero derivative and $k^2\ne4$. The curve
$$
                        Y^2=v(1-kv+v^2)
$$
is fixed while integrating $x$. Reduce (3) by the
[fixed cubic rule](tenth.md#last-transport-and-checks).
Only $dv/Y,v\,dv/Y$ and exact forms remain because there
are no nonbranch poles. Moving the endpoints therefore needs
at most one successive meromorphic differential in $x$.

At fixed $r,t,k$ the second star box is already constant
after the homogeneity extraction. The first six-length answer
varies by at most two differentials in $x$, using rationalization
and the moving-letter rule. Thus including the last integration
in $x$ requires at most four successive differentials, apart
from fixed initial data and the independent box. The three
remaining variables are $r,t,k$. Split at branch collisions,
critical values and changes of the minimizing endpoint in (3).
Use [common cutoffs](ninth.md#paths-convergence-and-checks)
for all terms at singular boundaries. The positive changes of
variables and absolute convergence justify the combined limits
almost everywhere.

The [replay](doubled.py) checks the star identities, face
primitives and the normalized cubic. On 27 positive settings
of the nine-edge network it reconstructs the original sides,
compares the response and cycle determinant with a grounded
network, and verifies the inverse shape equation.

~~~sh
python3 -B doubled.py | cmp - doubled.json
~~~
