# Counting vacua when one node is abelian

**[P+C]** At $k>0$, $h\ge0$ and generic fugacities the
[Bethe equations](complement.md) of
$U(1)_{k+h}\times U(n)_{-k}$ have

$$
 \boxed{\displaystyle
 \sum_{\substack{0\le j\le2\\\mathrm{pole\ colours}}}
 \binom2j\binom{k}{n-j}|k+h-jk| }
\tag{1}
$$

regular solutions modulo permutations, taking out-of-range
binomial coefficients to be zero. A pole colour here means
a root approaching one of the two matter poles in the
degeneration below. Counting the equations directly **at**
the degeneration can miss entire branches.

## Deformation

Use the fugacities $a,b,c,d$ and polynomials $D,N$ of
[the two-node calculation](complement.md) with a single
first-node variable $x$. Start at $\xi_1=\xi_2=1$.
Multiplying the first-node equation by all the second-node
equations leaves

$$
 x^{k+h}=\prod_{i=1}^n v_i^k,\qquad
 Q(v_i)=v_i^k N(v_i)-D(v_i)=0.
\tag{2}
$$

Fix real $1<a<b$ and deform $c+d$ to $a+b$ with
$cd=ab$. Then $Q$ becomes $(v^k-1)(v-a x)(v-b x)$.
At a finite nonzero limit of $x$, choose $n-j$ roots of
unity and a subset $I$ of $j$ labels in $\{a,b\}$. The
remaining equation is

$$
 x^{k+h-jk}=\prod_{\alpha\in I}\alpha^k.
\tag{3}
$$

For $j=0$ the solutions have modulus one. For $j=1$
either $h=0$ and no solution exists or $|x|>1$. For $j=2$
and $h=k$ there is again no solution. When $h>k$ the
modulus exceeds one and when $h<k$ it is
$(ab)^{-k/(k-h)}$, strictly below $1/b$.
Thus none of the chosen solutions has a repeated root in
the full polynomial. A limiting collision at $|x|=1/a$
or $1/b$ cannot add a solution. All limiting roots of
modulus one contribute one to (2), even with multiplicity,
and there is then at most one other, simple, pole colour.
The $j=0,1$ modulus tests exclude both possibilities.

No $x$ can escape. For $x$ tending to zero the polynomial
has $k$ roots tending to the distinct $k$th roots of unity
and two small roots with $v/x$ tending to $a,b$. The latter
follow by substituting $v=x t$ and dividing $Q$ by $x^2$.
For $x$ tending to infinity there are $k$ bounded roots
tending to the same roots of unity by dividing $Q$ by
$x^2$ at fixed $v$. The other two have $v/x$ tending to
$a,b$ by dividing $Q(x t)$ by $x^{k+2}$.
In both cases (2) forces $k+h-jk=0$ and the right side
of (3) to be one. These conditions are incompatible.

Every solution of (3) is simple after solving for the
individual colours, with reduced logarithmic derivative
$k+h-jk\ne0$. Each extends uniquely by the implicit function
theorem. For nearby noncoincident fugacity pairs no root
has $D=N=0$. The same argument works for small changes in
the other fugacities including both topological sources,
as the noncollision and escape exclusions are strict.
This gives (1) on an open set. The equations with poles and
diagonals removed are algebraic and their generically finite
projection has constant degree on a dense Zariski open set.
Its intersection with the open set just obtained fixes that
degree. Complementation replaces $n$ by $2+k-n$ and $j$ by
$2-j$, giving the same count with dual levels $(h-k,k)$.

## A finite contribution from every pole branch

In the [thirty-vacuum example](twist.md) $k=4,h=1,n=2$.
Equation (1) gives $30+8+3=41$.
For $v,w$ the two colours, let
$T(v)=v(D'(v)-v^4N'(v))$, differentiating at fixed $x$.
Add the two second-node rows of the logarithmic Jacobian
to the first, then multiply the respective second-node
rows by $D(v),D(w)$. The result is

$$
 \begin{pmatrix}
 5&-4&-4\\
 -T(v)&T(v)-4D(v)&0\\
 -T(w)&0&T(w)-4D(w)
 \end{pmatrix}.
\tag{4}
$$

The factors $D(v)D(w)$ are supplied by the inverse $A$
determinants. The shifted handle at $e_2=1/2,e_1=0$ is

$$
 \mathcal H_e=
 \frac{\det\text{(4)}}{P x^2 (vw)^2(4vw-(v+w)^2)} .
\tag{5}
$$

At a root of unity away from poles $T$ tends to zero.
At a pole $v=a x$ one has $D(v)=0$ and
$T(v)=a x^2(1-v^4)(a-b)$ in the limit.
In particular (4) keeps a nonzero row even though the
inverse matter determinant vanishes.

For one pole, (3) gives $x=a^4$ and $v=a^5$.
The limit of (5) and the sum over the other colour are

$$
 \mathcal H_e=
 \frac{4(a-b)(1-a^{20})(w-a^4 b)}
      {ab\,a^9 w^2(w-a^5)},\qquad
 \sum_{\substack{w^4=1\\\mathrm{regular\ colours}}}\mathcal H_e
     =\frac{16(a-b)^2}{ab}.
$$

Exchange $a,b$ for the other pole. For two poles $x^3=P^{-4}$
and

$$
 \mathcal H_e=-3\,\frac{(1-a^4x^4)(1-b^4x^4)}{(P x^2)^2},
 \qquad
 \sum_{\substack{x^3=P^{-4}\\\mathrm{two\ pole\ branches}}}
     \mathcal H_e=\frac{9(a^4+b^4)}{P^2}.
$$

At $a=2,b=3$ the genus-two result continued from generic
fugacities is therefore

$$
 \boxed{\displaystyle -2900+\frac{16}{3}+\frac{97}{4}
                   =-\frac{34445}{12}.}
$$

Here $-2900$ is precisely the sum on the regular roots
which remain after cancelling the common matter factors.
The [character calculation](characters.md) uses generic
nonreciprocal roots and gives the same continuation.
The statement concerns the regular Bethe sum, with no
extra contribution assigned to a singular contour.

Run `python subject/physics/abjm/branches.py` with SymPy.
[Checks](branches.py) · [Results through genus seven](branches.log)
