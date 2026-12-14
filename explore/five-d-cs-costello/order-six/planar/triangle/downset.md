# Sharp comparison of two row moments

The [signed path calculation](paths.md) uses a maximum on a region of
allowed outgoing shares. With two or more free threshold rows, one
also encounters the integral over this region. We compare the square
of that integral with a **single integral with doubled exponents**.

## Two shares

Let $X,Y,Z$ be strictly positive vectors of the same finite length.
Use componentwise inequalities and real $a,b>0$. Define
$$
 \Lambda(a,b)=\int_{A,B\ge0,\ AX+BY\le Z} d(A^a)\,d(B^b),
 \qquad L(a,b)=\frac{\Gamma(a+1)\Gamma(b+1)}{\Gamma(a+b+1)} .
$$
Here $L$ is the same integral for $A+B\le1$. Then
$$
 \boxed{\frac{\Lambda(a,b)^2}{\Lambda(2a,2b)}
             \le\frac{L(a,b)^2}{L(2a,2b)}.}                 \tag{1}
$$
Equality holds exactly for the positive quadrant cut off by a
single line, including redundant constraints. In particular for
$a=1/2$ the right side equals
$$
 \frac{\pi}2\,\frac{\Gamma(b+1)^2}{\Gamma(b+1/2)\Gamma(b+3/2)}
 <\frac{\pi}2
$$
by strict Cauchy–Schwarz in the gamma integral.

**Proof in arbitrary dimension.** For a nonempty list of positive
exponents $q_i$ use the gauge
$$
 n(z)=\max_c\frac{\sum_i z_i X_{ic}}{Z_c}
$$
with all data strictly positive. Define $\Lambda(q)$ by integrating
$\prod_i d(z_i^{q_i})$ on $z\ge0,\ n(z)\le1$, and let
$L(q)=\prod_i\Gamma(q_i+1)/\Gamma(1+\sum_i q_i)$ be the answer
for $n(z)=\sum_i z_i$. Then for **any** two such lists of the same
length, including lists with different ratios,
$$
 \frac{\Lambda(q)\Lambda(r)}{L(q)L(r)}
 \le \frac{\Lambda(q+r)}{L(q+r)} .                            \tag{3}
$$
Indeed a dilation by $s$ multiplies the integral by $s^{\sum_i q_i}$,
so integrating $e^{-s}$ over $s\ge n(z)$ gives
$$
 \frac{\Lambda(q)}{L(q)}
 =\int_{z\ge0} e^{-n(z)}
          \prod_i\frac{z_i^{q_i-1}\,dz_i}{\Gamma(q_i)} .
$$
Multiply this formula for $q,r$ with independent variables $z,w$.
Subadditivity gives $e^{-n(z)-n(w)}\le e^{-n(z+w)}$.
At fixed $z_i+w_i$ integrate over $z_i$ using the beta integral.
This gives (3). Equality requires additivity on all pairs by
continuity and positivity of the measure in the open orthant.
By homogeneity this is precisely linearity there. Taking two
coordinates and $r=q$ proves (1). The argument also applies to
any continuous positive homogeneous subadditive gauge, strictly
positive away from the origin.

There is a useful version of (3) when one averages many products.
For any finite list of powers, the constants combine into
$\prod L(q)/L(\sum q)$, with only one region of integration left.
This retains the common constraints even when some incident
multiplicities are distinct. For instance if two integrands on
the same row use different edge exponents, the resulting row
parameters in (2) are the sums on the individual edges.

## Integrating many rows

Let $Y_i$ be independent uniform barycentric points of a triangle,
one per center. Include any number of additional independent uniform
points $X_l$ as targets with no outgoing edges. For every center
$i$ assign strictly positive exponents $q_{ij}$ to its outgoing
edges. Use shares $P_{ij}$ towards centers, $A_{il}$ towards
additional points, and write $s_i$ for the sum of the shares and
$d_i$ for the sum of the exponents. Missing edges have zero share
and are omitted from all products. Write $D_i$ for the region
$$
       P_{ij},A_{il}\ge0,\qquad
       \sum_j P_{ij}Y_j+\sum_l A_{il} X_l\le Y_i .
$$
Use $z_{ij}$ to designate either kind of share in the following formula.
Then
$$
 \mathbb E\prod_i \int_{D_i}\prod_j d(z_{ij}^{q_{ij}})
 =\left(\prod_i\frac{2\prod_j\Gamma(1+q_{ij})}{\Gamma(d_i+3)}\right)
    \mathbb E_{\rm rows}\det(I-P)^{-2}.                     \tag{2}
$$
The expectation on the right uses independent Dirichlet rows with
the indicated exponents as parameters and an extra parameter three
for the slack. The identity holds for nonnegative integrals even
before proving finiteness.

**Proof.** Summing barycentric coordinates gives $s_i\le1$.
For fixed shares with all $s_i<1$, change variables to
$$
 Y_i-\sum_j P_{ij}Y_j-\sum_l A_{il}X_l=(1-s_i)U_i .
$$
The inverse exists by the convergent geometric series for $(I-P)^{-1}$
and takes every list of triangle points $U_i$ to triangle points
$Y_i$, since its coefficients on all $U_i,X_l$ are nonnegative and
sum to one in each row. In two independent coordinates the inverse
Jacobian is $\det(I-P)^{-2}\prod_i(1-s_i)^2$. The $X_l$ are unchanged.
Tonelli's theorem and the Dirichlet integral give (2).

For a row with any number of targets the maximum of
$\prod_j z_{ij}^{q_{ij}}$ is at most its row integral in (2).
Indeed a feasible box from the origin to the maximizer has precisely
that integral. Thus (2) also bounds products involving maxima, or
squares of integrals with half the exponents on any two-target
rows upon including the factors (1).

For real powers see the [entropy argument](holder_rows.md), and
for simultaneous signed derivatives see the [variation bound](variation.md).
The [mixed-exponent tests](variation.md#exact-tests) include 2,016
strict cases of (3).
