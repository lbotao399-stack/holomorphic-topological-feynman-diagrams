# A tenth integration from two shared terminals

The two [ordered sums](fold.md) on core **58** have
**four-dimensional formulas**. This completes the same
dimension bound on all twenty triangular sums, together with
the [five split cores](tenth.md), the [parallel stars](parallel.md)
and the [three stars](three_stars.md).

Here the second star shares two of its neighbours with the
response terminals. Use one variable $\lambda$ common to the
terminal response and the metric of a four-edge tree. Removing
the same entry from both inverse metrics makes an entire elliptic
calculation independent of $\lambda$, apart from algebraic
endpoints and scalar coefficients. This allows a final integration
**with varying response**.

## A four-edge tree

Delete the first triangle $3,5,6$ and its incident edges.
In the [response calculation](fiber.md#the-second-star) choose
the second star centred at **2** with neighbours $4,7,9$.
Use terminals $4,7,1$ in this order for the metric $H$.
The six remaining lengths are
$$
  y=T_{19},\qquad z=T_{09},\qquad u=T_{18},\qquad v=T_{48},
       \qquad t=T_{08},\qquad r=T_{07}.
$$
The last four form a tree. Write
$$
 R=\begin{pmatrix}u+v&u\\u&u+t+r\end{pmatrix},\qquad
 L=\binom{u}{u+t}.
$$
Introduce
$$
 \lambda=\frac1{u+v},\qquad \sigma=\lambda u,\qquad
 W=r+t+u(1-\sigma),\qquad \rho=1-\frac rW .
$$
The inverse, absolute Jacobian and domain are
$$
 \begin{aligned}
 u&=\frac{\sigma}{\lambda},&
 v&=\frac{1-\sigma}{\lambda},&
 t&=W\rho-\frac{\sigma(1-\sigma)}{\lambda},&
 r&=W(1-\rho),\\
 \left|\frac{\partial(u,v,t,r)}
 {\partial(\sigma,W,\rho,\lambda)}\right|&=W\lambda^{-3},&
 0&<\sigma,\rho<1,\qquad W,\lambda>0,\qquad
 W\rho\lambda>\sigma(1-\sigma).
 \end{aligned}
$$
For $F=(-\sigma,1)^{\mathsf T}$ one has
$$
 R^{-1}=\operatorname{diag}(\lambda,0)+FF^{\mathsf T}/W,\quad
 n=R^{-1}L=\binom{\sigma(1-\rho)}{\rho},\quad
 u+t-L^{\mathsf T}n=W\rho(1-\rho).
$$
Now write
$$
 H^{-1}=B+\operatorname{diag}(\lambda,0),\qquad
 G=(H^{-1}-R^{-1})^{-1}=(B-FF^{\mathsf T}/W)^{-1}.
 \tag{1}
$$
In particular $G$ is independent of $\lambda$. We use the
three independent entries of $B$ instead of $H$, giving absolute
Jacobian $(\det H)^3$ by inversion of a symmetric two by two
matrix. Use $-B_{12}=1$ as projective section. This entry is
the positive terminal conductance between $4$ and $7$ and
scales inversely with lengths, so the absolute radial factor
is one.

## The inverse star and the two determinants

Let $\mathbf 1=(1,1)^{\mathsf T}$ and put
$$
  d=Gn,\qquad c=W\rho(1-\rho)-n^{\mathsf T}Gn,\qquad
  A=y+z+c,\qquad
  C=z+(1-\sigma)(1-\rho)y+W\rho(1-\rho).
$$
For the three recovered star lengths $s$ opposite the neighbours
$4,7,9$, respectively, the symmetric form $T(s)$ and the two
determinants from the [inverse star formula](fiber.md#the-second-star)
are
$$
 \boxed{\displaystyle
 T(s)=G-y\mathbf 1\mathbf 1^{\mathsf T}
             +\frac{(d-y\mathbf 1)(d-y\mathbf 1)^{\mathsf T}}{A},
 \qquad
 \alpha=\det(R-H)\,A,\qquad |\beta|=\det R\, C.}
 \tag{2}
$$
Here $T(s)$ has diagonal $s_1+s_3,s_2+s_3$ and off-diagonal
$s_3$. Thus the recovered lengths are independent of $\lambda$.

For a derivation, let $a$ be the two terminal currents from
$4,7$ into $1$, and $b$ the two neighbour currents from $4,7$
into $9$. Let $j$ flow on edge $0$ to $9$. In the tree set
$q=a+b$. The original energy minus the prescribed terminal
energy is
$$
 q^{\mathsf T}Rq-2j L^{\mathsf T}q+(u+t)j^2
       +y(\mathbf 1^{\mathsf T}b-j)^2+zj^2-a^{\mathsf T}Ha .
$$
At $b=0$ its determinant in $(a,j)$ is $\alpha$. The mixed
matrix between $(a,j)$ and $(b,j)$ before terminal subtraction is
$$
      \begin{pmatrix}R&-L\\
       -L^{\mathsf T}-y\mathbf 1^{\mathsf T}&u+t+y+z\end{pmatrix}.
$$
Its determinant is $\det R\, C$ by the tree identities. This
also proves $\beta\ne0$ throughout the positive domain. The
current $j$ is a unit cycle coordinate since it is free on
an edge off the tree after adjoining $y$.

The original response implies positivity of the form with
$b=0$ by the Schur complement proof of the inverse star formula.
In particular $R-H$ and $G$ are positive definite. Eliminate $q$
at fixed $b,j$ by $(R-H)q=jL-Hb$. This gives
$$
     A j^2+2j(d-y\mathbf 1)^{\mathsf T}b
                       -b^{\mathsf T}(G-y\mathbf 1\mathbf 1^{\mathsf T})b
$$
using $G=H+H(R-H)^{-1}H$ and $L=Rn$.
The remaining pivot is $A$, and eliminating $j$ gives the
negative of the recovered form in (2). Conversely require
$H$ with positive terminal arms, $G$ positive definite, $A>0$,
all three $s_i>0$, $y,z>0$ and the stated tree inequalities.
Then $R-H$ is positive definite by (1), so the inverse star
theorem recovers the required response. These are exact image
conditions.

In the measure with $U_0^{-15/2}$, where $U_0$ is the nine-edge
cycle determinant, the coefficient is
$$
 \frac{\alpha^{9/2}}{|\beta|^{12}}\,
     (\det H)^3 W\lambda^{-3}
   =\boxed{\displaystyle
     \lambda^{9/2}(\det H)^{15/2}
       \frac{A^{9/2}}{C^{12}W^{13/2}(\det G)^{9/2}}}.
 \tag{3}
$$
Indeed $\det R=W/\lambda$ and
$\det(R-H)=\det R\det H/\det G$. The remaining length
dependence is polynomial by the [sharp bound](poles.md).
Every exterior length is a polynomial in $\lambda^{-1}$ with
coefficients independent of $\lambda$ at fixed $B,\sigma,W,\rho,y,z$.

## Three integrations on a fixed family

For the first two of these integrations use $A,C$ instead of
$y,z$. The absolute determinant is $1-(1-\sigma)(1-\rho)>0$.
All positivity inequalities are affine in $C$ at fixed $A$
except possibly the one for $s_3$. In fact
$$
           A s_3=(G_{12}-y)A+(d_1-y)(d_2-y).
$$
Its discriminant in $y$ at fixed $A$ is
$$
           A^2-2(2G_{12}-d_1-d_2)A+(d_1-d_2)^2.
$$
The other two products $A s_i$ have no quadratic term because
the leading terms in the diagonal and off-diagonal entries cancel.
Integrate in $C$ using the [Laurent rule](fiber.md#the-two-primitives),
removing logarithms by parts in $A$. Write $h=d_1-d_2$ and
trade $\rho$ for
$$
                  k=(2G_{12}-d_1-d_2)/|h|.
$$
At fixed $B,\sigma,W$ this ratio is fractional linear in $\rho$
on each sign of $h$. Retain the valid inverse on each sign
with the factor $1/|\partial_\rho k|$. Nonzero $h$ and derivative
and $k^2\ne1$ hold generically by the exact controls below.

Now $A=|h|v_0^2$ gives the fixed quartic
$$
                   Y^2=v_0^4-2kv_0^2+1 .
$$
Use the [moving pole formula](ninth.md#transporting-the-poles)
for the integration in $W$ at fixed $B,\sigma,k$. The poles,
limits in $A,C$, and coefficients after pulling out the powers
of $\lambda$ and the first factor in (3), depend only on
$B,\sigma,k,W$. In particular every needed integral in $W$
uses the **same algebraic cover as $\lambda$ varies**, with
at most three successive meromorphic differentials. This
statement pertains to dependence on $\lambda$. Different
summands may use different fixed covers.

The $W$ intervals still include the moving restriction
$$
                   W\rho(W)\lambda>\sigma(1-\sigma).
$$
Their endpoints are algebraic in $\lambda$. Split at the fixed
critical values of the cover and at moving collisions. Choose
fixed regular base points on the regular $W$ intervals before
imposing this last restriction, continuing on the corresponding
branch. The integral between two moving endpoints uses differences
of primitives there. For a word $\int \omega\,I$ with fixed
meromorphic form $\omega$ and shorter word $I$, variation of
its endpoint gives the pullback of $\omega$ times $I$. Thus
the weight in $\lambda$ remains at most three. This step also
applies to differences of base-point choices by the usual
subdivision of ordered integration domains. The formulas for
the primitives do not require the tree inequality at a base
point. It constrains only the final interval.

## Moving the first response

For fixed $B,\lambda$ the normalized determinant of the six
original triangle lengths depends on $H$ alone. The [six-length
rule](six_lengths.md) with the [residue cancellation](periods.md#which-logarithms-survive)
gives, after extracting the common $\pi$, words of at most two
meromorphic differentials on rational curves, with algebraic data
in $H$. Use the [moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants)
as $\lambda$ varies. Namely, rationalize each curve, use partial
fractions and take the integration interval to a fixed one.
Differentiation of $ds/(s-p)$ with moving $p$ gives
$-d_s(p'/(s-p))$. Integrating this inside an ordered integral
leaves terms with shorter words at endpoints and adjacent faces.
Thus the varying triangle factors are words of length at most two
in $\lambda$ on algebraic covers.

For clarity, the triangle rule is applied to the resulting
**polynomial** in the six triangle lengths at fixed $H$. No
separate integrability of the original triangle monomials is
needed. Absolute convergence and [finite interpolation](fiber.md#the-two-primitives)
allow their coefficients to be integrated in the three preceding
directions. The integrated polynomial lies in the finite span of
the original polynomials at that response. All primitive and
constant-term operations in the triangle calculation are linear
on this span. Algebraic coefficients in the triangle rule can be
kept linear in the input polynomial coefficients by the displayed
reductions there.

Finally integrate $\lambda$ on its admissible intervals at
fixed $B,\sigma,k$, including the factors in (3). By interleaving
the two sets of words, the last integration requires at most
**six** successive meromorphic differentials on a common finite
algebraic cover. The four remaining variables are
$B_{11},B_{22},\sigma,k$ on $-B_{12}=1$.

Use the [shared cutoff rule](ninth.md#paths-convergence-and-checks)
throughout. At fixed $W$ the polynomial coefficients in
$\lambda^{-1}$ can also be extracted by interpolation at regular
$\lambda$ satisfying the strict tree inequality. At variable
$W$ use common cutoff distances before taking constant terms
with the scalar coefficients restored. Endpoint expansions of
the fixed words have fractional powers and logarithms by local
meromorphic integration, giving the same endpoint variation
rule on truncated paths and then on constant terms. Cancellations
at the combined endpoints follow from absolute convergence almost
everywhere in the remaining parameters.

## Exact checks

At the one-based lengths in the [census](../census/receipt_10.json)
the [replay](shared.py) obtains
$$
 (\sigma,W,\rho,\lambda)=(5/19,127/19,108/127,1/19),\quad
 \alpha=109443/2992,\quad |\beta|=573,\quad U_0=8976,
$$
and
$$
       k=-57657/158339,\qquad
       \partial_\rho k=-8743269280762/1429060618497 .
$$
The values are on the unscaled test point. Uniform rescaling
preserves $\rho,k$. The [receipt](shared.json) includes 27
checks varying $\lambda,W,\rho$ separately. These recover the
response from a grounded network, compare the two original
routing determinants, verify (3) and the fractional inverse,
and test independence from $\lambda$ across each triple.

~~~sh
python3 -B shared.py | cmp - shared.json
~~~
