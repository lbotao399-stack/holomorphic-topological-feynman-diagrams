# Why the two-trace solution stops at nine dimensions

**[P+C]** Take $H=2m>0$ holomorphic directions and one real direction,
the ordinary cubic Chern–Simons interaction, and $\mathfrak{gl}_N$ with
metric $\operatorname{tr}$, $N\ge3$. Consider the $SL_H$-invariant
order-$\hbar$ coupling $J_1$ of arity $H+1$ with one holomorphic
derivative in each direction, as in the [D8 equation](../../../physics/d8/roots/README.md).
Allow every invariant polynomial with **at most two traces**. The local
quantum master equation through order $\hbar^2$ has a solution in this
family exactly for

$$
H=2,\ 4,\qquad 2H+1=5,\ 9.
$$

At each of these dimensions the two choices of coefficient polynomial
are

$$
\frac{\pm1}{2^{H+1}\pi^H(H+1)!}
\sum_{\substack{0\le q\le m\\\mathrm{trace\ splittings}}}
(-1)^q\binom{H+1}{q}
\operatorname{tr}X^q\,\operatorname{tr}X^{H+1-q}.
$$

The degree-zero trace is $N$. For $H=2$ the cubic is
$N\operatorname{tr}X^3-3\operatorname{tr}X\operatorname{tr}X^2$.
On $X=Y+u\mathbf1$ with $\operatorname{tr}Y=0$ it is
$N\operatorname{tr}Y^3-2N^2u^3$. The traceless part gives coefficient
$\pm N/(16\pi^2)$ of $\mathbf F[\mathrm D_1]$ in the
[five-dimensional convention](../../../../papers/unified/sections/s15_five.tex)
because the polarized trace has $3!=6$ permutations and
$\mathrm D_1$ uses $\operatorname{tr}(X_0\{X_1,X_2\})$.
For $H=4$ the three terms agree independently with the
[type IIA phase](../../../physics/d8/roots/phase.md).
The result for $H\ge6$ concerns the indicated gauge theory and
trace count. It imposes no spacetime interpretation in string theory.

## Reduction to binary forms

Factor $1/(2^{H+1}\pi^H(H+1)!)$ out of the interaction. In its remaining
polynomial $\mathscr P$ denote the coefficient of
$\operatorname{tr}X^q\operatorname{tr}X^{H+1-q}$ by $c_q$,
$0\le q\le m$. Polarization of the density
$\varepsilon^{i_1\ldots i_H}
\mathscr P(\mathbf A,\partial_{i_1}\mathbf A,\ldots,
\partial_{i_H}\mathbf A)$ gives $(H+1)!$ times the momentum determinant
times the symmetric tensor. Here the indices label coordinates, with
$\varepsilon^{1\ldots H}=1$. This is a cocycle by invariance and the
derivation rule for the bracket.

On the test with diagonal matrices $x,y$ and opposite momentum bases,
let $u_i=(x_i,y_i)$ and $[u_i,u_j]=x_i y_j-y_i x_j$.
Use the binary pairing determined by
$\langle u^H,v^H\rangle=[u,v]^H$ and polarization.
For three eigenvalue labels $i,j,k$ set
$\xi=[u_j,u_k]$, $\eta=[u_k,u_i]$, $\zeta=[u_i,u_j]$.
By the [heat sign](README.md) and
[ordered-root formula](../../../physics/d8/roots/cartan.md),
the bare coefficient is $-1/(2^{2H+2}\pi^{2H})$ times the sum of
$(\xi+\eta+\zeta)^H$ on unordered distinct triples.
In the half-bracket the two factorials cancel the ones in the
coefficient squared. The opposite wave pairs give the binary pairing.
The tree has the same common negative factor. Thus the equation reads

$$
0=\sum_{\substack{i<j<k\\\mathrm{eigenvalue\ triples}}}
(\xi+\eta+\zeta)^H+
\frac{1}{2}\sum_{\substack{1\le i\le N\\\mathrm{trace\ metric}}}
\left\langle
\frac{(\nabla\mathscr P)_i}{H+1},
\frac{(\nabla\mathscr P)_i}{H+1}
\right\rangle .
$$

The gradient is taken in the trace metric and evaluated on the diagonal
binary forms. Necessity follows from the commuting cycle. For sufficiency,
the first-jet argument of [the D8 calculation](../../../physics/d8/roots/stacks.md)
works with $H$ symbols. The unique $SL_H$-singlet Young diagram of
size $2H$ is $(2^H)$, with transpose $(H,H)$. The plane tests span
the dual of this last representation. Graded commutators of first jets
are exact inside invariant words, and antisymmetrization on the defining
colour space injects their quotient into diagonal words. Both bare and
tree densities are made entirely of first jets, so the test suffices.

## Comparing coefficients before the rank sum

Expand the contribution of label $j$ to $(\nabla\mathscr P)_i/(H+1)$
as a polynomial in $u_i,u_j$. Denote the coefficient of
$u_i^s u_j^{H-s}$ divided by $(-1)^s\binom Hs$ by $w_s$.
Differentiating both traces gives

$$
w_H=c_0,\qquad
w_{H-q}=\frac{(-1)^q c_q}{\binom{H+1}q}=-w_{q-1},
\qquad 1\le q\le m .
$$

The cross pairing follows by extracting coefficients in the two scalar
variables $z,v$ from

$$
[u_i+z u_j,u_i+v u_k]^H=(zv\xi-v\eta-z\zeta)^H .
$$

The coefficient of $\xi^r\eta^s\zeta^t$, divided by the multinomial
coefficient, is $w_s w_t$. Cyclically averaging the three choices of
contracted label, the residual is

$$
\frac{1}{6}
\sum_{\substack{1\le i,j,k\le N\\ \mathrm{ordered\ labels}}}
\ \sum_{\substack{r+s+t=H\\ \mathrm{multinomial\ terms}}}
\frac{H!}{r!s!t!}\xi^r\eta^s\zeta^t
(1+w_rw_s+w_sw_t+w_tw_r).
$$

Repeated labels are included. Terms with at least two distinct minors
on a distinct triple have positive degree on all three labels. They
cannot cancel against a different triple or a repeated-label term.
The minors take arbitrary values for $\zeta\ne0$, by choosing the
first two vectors independent and solving for the third. Permuting
the labels preserves the symmetrized expression since $H$ is even.
All these coefficients therefore vanish individually. This removes
the same coefficients on repeated labels as well. The remaining
single-minor sum is a nonzero multiple of
$N\sum_{\substack{i<j\\\mathrm{eigenvalue\ pairs}}}[u_i,u_j]^H$.
Consequently

$$
1+w_rw_s+w_sw_t+w_tw_r=0\qquad(r+s+t=H).
$$

## The dimension restriction

The triples $(0,1,H-1)$ and $(0,0,H)$ imply
$w_0^2=1$ and $w_H=-w_0$. For $1\le s\le m$ the triples
$(0,s,H-s)$ then give

$$
0=1+w_0 w_s-w_s w_{s-1}-w_0 w_{s-1}
=(w_0-w_{s-1})(w_0+w_s).
$$

At $s=m$ this is $(w_0-w_{m-1})^2=0$. Descending in $s$ forces
$w_s=w_0$ for $s<m$, hence $w_s=-w_0$ for $s\ge m$.
This proves the claimed coefficient list as a necessary condition.
With these signs the residual coefficient in parentheses is four
when all three exponents are less than $m$, and zero otherwise.
Three exponents at least $m$ cannot sum to $2m$.

For $m=1,2$ no triple strictly below $m$ sums to $2m$. For every
$m\ge3$ the triple $(2,m-1,m-1)$ does. At $H=6$ the entire residual
after removing the common heat factor is

$$
\boxed{\displaystyle
4\frac{6!}{2!^3}
\sum_{\substack{i<j<k\\\mathrm{eigenvalue\ triples}}}
\xi^2\eta^2\zeta^2=
360\sum_{\substack{i<j<k\\\mathrm{eigenvalue\ triples}}}
[u_j,u_k]^2[u_k,u_i]^2[u_i,u_j]^2 .}
$$

On $(1,0),(0,1),(-1,-1)$ and zero otherwise this is $360$.
Thus the polynomial selected by the two-label equations first fails
on three independent eigenvalue labels.

An additional check comes from shifting the centre.
Differentiation of the displayed trace sum with the positive branch
before its common prefactor gives a telescoping sum,

$$
\left.\frac{d}{du}\mathscr P(X+u\mathbf1)\right|_{u=0}
=(-1)^m(H+1)\binom Hm(\operatorname{tr}X^m)^2 .
$$

The [replay](verify_unitary.py) checks the differentiated polynomial
and the residual directly at five eigenvalues for $H=2,4,\ldots,12$,
and the cyclic coefficients through $H=64$. Run
`python subject/foundations/bv/heat/verify_unitary.py` with SymPy.
See [unitary.log](unitary.log).
