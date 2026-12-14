# Smaller integer charges for the distinct-path test

Use the [permutation calculation](2026-12-13-distinct.md) on the
parallel paths with $n\ge2$ and $H\ge2n-2$. The cyclically chosen
magnitudes there can be set to **any** common value
$L\ge 2\sqrt n$, keeping all other magnitudes equal to one.
In particular $\lceil2\sqrt n\rceil$ suffices for integral charges.
The matrix on distinct paths is invertible even if each normalized
unfavored squared magnitude independently decreases to any
positive number. The one favored path per color can be any fixed
permutation avoiding the forbidden pairs. This proves the same
matching criterion at first possible length $n$.

## Summing the assignment bound

Divide (1) there by $L^{2n}$. In every column the favored map
contributes on its matching row exactly
$$
 A=\mathbb E\prod_j(1-u_j).
$$
To dominate that term take absolute values inside the expectation
for all assignments. The factorial weight is at most one by
$(H)_{2m}\ge(H)_2^m$. Bound every unfavored weight by $1/l$
where $l=4n$, even the forbidden ones. All slots now sum separately.
For a matched row slot with path $j$, the sum is
$1-c u_j$, where $c=1-(n-1)/l$. For a mismatched slot it is
$1/l+b u_j$, where $b=1+(n-3)/l$. Indeed the value before
assignment weighting is $1-u_j$ on the specified path and $u_j$
on all other paths.

Let $D_d$ be the number of derangements on $d$ symbols. There are
$\binom nd D_d$ rows with $d$ mismatches, so the full absolute
column sum is bounded by
$$
 S=\sum_{d=0}^n\binom nd D_d\,
 \mathbb E\left[\prod_{j=1}^d (1/l+b u_j)
           \prod_{j=d+1}^n(1-c u_j)\right].                  \tag{1}
$$
The singled-out diagonal term occurs once with **no** slack in
this majorant. Thus $S<2A$ makes the remaining column norm smaller
than $A$ and proves invertibility after permuting rows.

For $2\le n<40$, write $H=2n-2+x$. Form the univariate polynomial
$$
 T(t)=2(l-lt)^n-\sum_{d=0}^n\binom nd D_d
        (1+(l+n-3)t)^d(l-(l-n+1)t)^{n-d}.
$$
Every monomial uses distinct simplex slots, whose joint first
moment at $j$ slots is $1/(H+n)_j$. Thus
$$
 l^n(H+n)_n (2A-S)=
 \sum_{j=0}^n [t^j]T(t)\,(3n-2+x+j)_{n-j}.
$$
All coefficients in $x$ on the right are strictly positive
in this range, checked with integer polynomial arithmetic in
the [replay](2026-12-13-distinct-bound.py).

## Uniform estimate for the remaining sizes

Set $z=n/(H+n)$ and $v=n/l+bz$. For $n\ge40$ we have
$z\le20/59$ and
$$
 v\le\frac14+\frac{5n-3}{4(3n-2)}<\frac{167}{250}.
$$
Discarding all matched factors and replacing each joint moment by
the product of its first moments bounds (1) by
$$
 G(v)=\sum_{d\ge0}\frac{D_d}{d!}v^d
      =\frac{\exp(-v)}{1-v},
$$
using inclusion and exclusion for derangements. Also
$A\ge1-z\ge39/59$. For $z\le1/4$ we have $v\le9/16$, and
$G(9/16)\le298955/229376<78/59$ by the fourth Taylor upper bound
for $\exp(-v)$ on the nonnegative ray.

For $z\ge1/4$ retain two more terms. Expand the mismatched factors
and suppose $a\le d$ of their $u$'s are used. Dividing by their
joint moment, the remaining expectation of the matched product
is at most
$$
 1-\frac{c(n-d)}{H+n+a}
  +\frac{c^2\binom{n-d}{2}}{(H+n+a)_2}
 \le 1-cz+\frac{(cz)^2}{2}+\frac{z(1+z)d}{n}.
$$
The first inequality is the two-term inclusion-exclusion upper
bound for the product of complements. The second follows by
subtracting the fraction in the linear term from $cz$.
Since $3/16\le cz<1$, summation and
$vG'(v)=v^2 G(v)/(1-v)$ give
$$
 S\le G(v)\left(1-\frac3{16}+\frac9{512}
             +\frac{z(1+z)v^2}{n(1-v)}\right)
 \le\frac{752823833425311658703}{575534616000000000000}
 <\frac{78}{59}.
$$
The last step uses the same fourth Taylor bound at $167/250$,
monotonicity of $G$, and $z\le20/59$. These rational inequalities
and all finite coefficient minima are in the [receipt](2026-12-13-distinct-bound.json).

## Original unit-pair checks

I also checked the unscaled argument. With $u$ the long-path
weights, the inverse of $I-u{\bf1}^{\mathsf T}$ is
$I+u{\bf1}^{\mathsf T}/u_0$. Multiplication on the left by
$({\bf1}{\bf1}^{\mathsf T}/(n-1)-I)\operatorname{diag}(1/d_i)$
gives the stated diagonal inverse formula. Only exponent patterns
$(1,\ldots,1)$ and permutations of $(2,0,1,\ldots,1)$ occur in
the signed fixed-point trace. Their weights give (3), whose bracket
after clearing denominators takes value $2(n-1)$ at $H=-1$.
Thus it cannot vanish at any allowed integer. For the general
cycle transfer, the two-state matrix has determinant $xy(1-z)$,
so the trace recurrence used in the code agrees with the direct
membership count. The forced assignment occupancy list, character
alternant shifts, common polynomial degree and final integer
positivity checks are consistent with the displayed matrix.

~~~sh
python3 -B 2026-12-13-distinct-bound.py | cmp - 2026-12-13-distinct-bound.json
~~~
