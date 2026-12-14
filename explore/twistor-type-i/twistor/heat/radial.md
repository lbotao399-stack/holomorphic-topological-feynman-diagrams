# A radial propagator and the exact gauge bubble

Use the [open heat prescription](README.md) on $\mathbb P^3$ with
volume normalized to probability as in the [character formula](spectrum.md).
A gauge input is represented physically by the ordinary form
$\alpha=F X$, where $F=Z_0 Z_1$ and $X$ is the smooth regular
field in $\mathcal O(-2)$. The two open lines carry that regular
bundle. We strip off the colour and string factors.

For the propagator $P_{A,B}=h\int_A^B e^{-t\Delta}dt$ take
$0<A<B\le\infty$. In the ordered plane $0,1$ put
$$
 R=\begin{pmatrix}c&-s\\s&c\end{pmatrix},\qquad
 c=\sqrt{x},\qquad s=\sqrt{1-x},\qquad 0<x<1,
$$
acting identically in the other two coordinates. Any two distinct
nonorthogonal lines admit frames $g,gR$ with $g\in SU(4)$, the
lines being the first columns. Use the tangent frames of
[spectrum](spectrum.md#casimir-calculation-with-the-regular-bundles).
In these frames the kernel from $gR$ to $g$ in degrees $q+1\to q$,
for $q=0,1,2$, equals
$$
 \boxed{ -s c^b B_b(x;A,B)\,\iota_1 },\qquad
 b=\begin{cases}0&q=1,\\1&q=0,2.\end{cases}                         \tag{1}
$$
Here $\iota_1$ contracts the first antiholomorphic direction,
and the reverse kernel is the negative of (1) in the same frames.
Write $J_{b,m}=P_m^{(3,b)}(2x-1)$ for the shifted Jacobi polynomial,
$\nu_b(m)=2(m+2+b/2)^2-b/2$ and
$$
 \begin{aligned}
 v_0(m)&=(m+1)(m+3)/3,&v_1(m)&=(m+4)(2m+5)/6,\\
 B_b(x;A,B)&=\sum_{m=0}^{\infty}
       v_b(m)J_{b,m}(x)\big(e^{-A\nu_b(m)}-e^{-B\nu_b(m)}\big).
 \end{aligned}                                                        \tag{2}
$$
For the uncut propagator $P_{0,\infty}$ the corresponding kernels
away from coincidence use
$$
    H_0(x)=\frac{1+x}{6(1-x)^3},\qquad
    H_1(x)=\frac{1}{3(1-x)^3}                                           \tag{3}
$$
in place of $B_0,B_1$. These functions are independent of any
short-distance subtraction. Their use in a **pair** of lines,
including the limit across the diagonal, is justified in the
[short-time proof](radial_uv.md).

## Proof of the propagator

Take the stabilizer $K$ at $[e_0]$, with elements
$\operatorname{diag}(d,U)$ for $U\in U(3)$, $d=(\det U)^{-1}$.
In degree $q$ the fibre type is $d^{2-q}\Lambda^q U$.
On restriction the diagram $\lambda=(u,v,w,0)$ contributes
$d^{|\lambda|-|\mu|}S_\mu U$ once for every
$u\ge\mu_1\ge v\ge\mu_2\ge w\ge\mu_3\ge0$.
Indeed the Schur character is a sum over semistandard tableaux.
Removing the boxes with the largest letter removes a horizontal
strip, equivalent to these inequalities, and conversely the
boxes of this strip have a unique filling by that letter.
Choose the largest letter for the one-dimensional factor.
Consequently the fibre occurs precisely for
$\mu_i=j+\mathbf1_{i\le q}$ with $|\lambda|=4j+2$ and
$j\ge0$. Solving the inequalities gives the following pairs.
In each row $m\ge0$ ranges independently. For $q=0$ one has
$v=w=j$. For $q=1$ one has $w=j$, $v=j$ or $j+1$.
For $q=2$ one has $v=j+1$, $w=j$ or $j+1$, and for $q=3$
$v=w=j+1$. The case $v=w=j+1$ requires $j\ge1$.

| degrees | Dynkin labels | eigenvalue | dimension in either degree |
|---|---|---|---|
| $0,1$ | $(m+2,0,m)$ | $\nu_1(m)$ | $(m+1)(m+2)(m+3)(m+4)(2m+5)/12$ |
| $1,2$ | $(m,1,m)$ | $\nu_0(m)$ | $(m+1)^2(m+2)(m+3)^2/3$ |
| $2,3$ | $(m,0,m+2)$ | $\nu_1(m)$ | $(m+1)(m+2)(m+3)(m+4)(2m+5)/12$ |

These dimensions and eigenvalues follow from the Weyl formulas
and the shift by three in the open Laplacian. Each pair is linked
by an isomorphism $\bar D$, since the eigenvalue is positive,
the multiplicities are one and the adjacent copies are absent.
The coefficient before the endpoint exponentials is the inverse
of this isomorphism, by $\{\bar D,h\}=\Delta$.

To find that coefficient set $g=I$. The common stabilizer of the
two lines acts by $\operatorname{diag}(d,d,V)$ with $V\in U(2)$,
$d^2\det V=1$. The first antiholomorphic covector is fixed and the
others carry $V/d$ whose image is $U(2)$. The line factors agree.
Thus the only common irreducible factor of input and output has
$q$ transverse covectors, and the kernel is a scalar times
$\iota_1$. Reversing the ordered pair by left translation gives
the same formula at angle $-\arcsin s$. Changing $s$ to $-s$
is conjugation by a diagonal sign reversing direction one and
one transverse direction. Equivariance changes the coefficient
by a minus sign. Changing $(c,s)$ to $(-c,-s)$ multiplies the
input frame on the right by $\operatorname{diag}(-1,-1,1,1)$.
Its effect on the surviving input is $(-1)^q$.

Every matrix entry is a polynomial in $c,s$ of degree at most
the sum of the three Dynkin labels. Indeed the representation
occurs in the tensor product of fundamental exterior powers with
those multiplicities by taking a product of highest-weight vectors.
Each exterior power of the plane rotation has entries of degree
at most one. A horizontal derivative at the output changes only
the fixed linear factors acting on the matrix coefficient.
Hence by the two parities the coefficient is $s c^b$ times
a polynomial in $x$ of degree at most $m$.

Distinct $m$ give Hilbert–Schmidt orthogonal kernels by the
spectral splitting. For independent probability lines the
overlap $x$ has density $3(1-x)^2$ by the
[simplex law](modes.md#open-edge). The squared Hilbert–Schmidt
norm of $\iota_1$ is $\binom2q$. Thus the nonzero polynomials
are orthogonal for weight $w_b=x^b(1-x)^3$ and equal to multiples
of $J_{b,m}$. To fix the multiple let the coefficient before
$s c^b J_{b,m}$ be $k$. With the input fixed at the origin,
vary the output in affine coordinates $z$. The linear part of
the kernel is
$-k J_{b,m}(1)\sum_i\bar z_i\iota_i$ by the reverse sign and
unitary covariance. The output differential at zero is therefore
$-(q+1)k J_{b,m}(1)I$ on degree $q+1$. It must equal the
diagonal of the kernel acting as identity on the given copy,
a scalar by fibre irreducibility and with trace the dimension in
the table by homogeneity. Using $J_{b,m}(1)=\binom{m+3}3$ gives
$k=-v_b(m)$. This proves (1) and (2).

For (3) the Rodrigues formula is
$$
 w_b J_{b,m}=\frac{(-1)^m}{m!}
       \frac{d^m}{dx^m}\left[x^{m+b}(1-x)^{m+3}\right].
$$
Its squared norm for $J_{b,m}$ is
$h_{0,m}=1/(2m+4)$ or $h_{1,m}=(m+1)/[(m+4)(2m+5)]$,
by integrating against the leading term of $J_{b,m}$.
Integration by parts gives
$$
 \int_0^1\frac{w_b J_{b,m}}{(1-x)^3}\,dx
      =\frac{\binom{m+2}2}{m+b+1},\qquad
 \int_0^1\frac{w_0 J_{0,m}}{(1-x)^2}\,dx=\frac1{m+2}.
$$
Thus $\int w_b H_b J_{b,m}=h_{b,m}v_b(m)$. The proposed
kernel (1) with $H_b$ is locally integrable, since its singularity
has order five in real dimension six. Its integrals in each slot
are uniformly bounded in norm, hence it acts boundedly on $L^2$
by Cauchy–Schwarz. Equivariance and multiplicity one imply that
its matrix on each pair is a scalar multiple of the inverse above,
and all other entries vanish. Pairing against that inverse
kernel gives precisely the displayed moment, so the multiple
is one. This identifies the whole distribution with $P_{0,\infty}$.

## Two-point functional

Let $\alpha,\beta$ be any smooth physical gauge one-forms of
type $(0,1)$ on the compactification, and $M_\alpha,M_\beta$
their exterior multiplications on the left. The argument applies
even to arbitrary smooth test forms with no divisor constraint.
Write $\alpha_1(g)$ for evaluation in the first antiholomorphic
direction of the frame at $[g e_0]$, and similarly for $\beta$.
Use probability Haar measure for
$$
 C(x)=-\frac{\mathbb E_g[\alpha_1(g)\beta_1(gR)]}{1-x}.
$$
The numerator is smooth and even in $s$ by simultaneous reflection
of both first directions, using Haar invariance. It is also
unchanged by $(c,s)\mapsto(-c,-s)$, so it is smooth in $x$ on
the closed interval. At $s=0$ it vanishes by rotating the first
direction through all phases while keeping the line fixed.
Consequently $C$ is smooth. Finite representation inputs give a
polynomial by the same rotation argument as above.

For the unshifted trace, even minus odd, we obtain
$$
 \begin{aligned}
 W(A,B)&=\operatorname{Str}(M_\alpha P_{A,B}M_\beta P_{A,B})\\
 &=6\sum_{b=0,1}(-1)^b\int_0^1 w_b(x)(1-x)C(x)B_b(x;A,B)^2\,dx .
 \end{aligned}                                                          \tag{4}
$$
Indeed both contractions kill every term in the trace except
the first components of both multipliers. These give the product
of those components times $\binom2q$ in degree $q+1$. Include
the reverse minus sign, the trace sign $(-1)^{q+1}$ and the overlap
density to get (4). If the two external Dolbeault degrees sum to
two but one is zero, the two contractions across the scalar
multiply to zero. Thus only the pair of one-forms contributes.
The same proof allows distinct intervals by multiplying their
two distinct $B_b$ factors.

For $\alpha=\beta=\bar D f$ write
$T(x)=\mathbb E_g[f(g e_0)f(gR e_0)]$ on lines.
For unit representatives horizontal antiholomorphic variations in
the two chosen directions differentiate the squared overlap to
$sc,-sc$ and its mixed derivative to $-s^2$. This gives
$C=(xT')'$. For the [polygon test](polygons.md) $f=p_0p_1$,
$T$ has degree at most two by rotation. The simplex moments give
$T(1)=1/210$, $\int 3(1-x)^2 T=1/400$ and
$T'(1)=\int|\bar D f|^2/3=1/210$. For the last equality of
derivatives apply $\bar D^\dagger\bar D$ to the second input at
coincidence. In affine coordinates $x=(1+|z|^2)^{-1}$ gives
$3T'(1)$, and integration by parts gives the norm integral.
It follows that
$$
        T(x)=\frac{11(1+x^2)+2x}{5040},\qquad
        C(x)=\frac{22x+1}{2520}.                                        \tag{5}
$$
The leading coefficient of $e^{-16A}$ at $B=\infty$ is $1/450$,
from $6\int (1-x)^4 C$. This agrees with the independent
[lowest representation calculation](polygons.md#first-spectral-term).
The full series involves just three separations $|m-m'|=0,1,2$
by orthogonality in (4), since $(1-x)C$ has degree two.
