# A lower bound on poles of the absolute two-exterior image

Work on the map-rank-four open at weight $5T$, $T>0$ odd, degree $T+12$. Use the [regular and punctured frames](mixed-gluing.md) and the [scalar differential](mixed-moment.md). The [rotational test](mixed-tower.md) removes the two-exterior component of the relative image. Here we allow **absolute** classes, including positive frame degree $h$. Only $h=0,12,16$ can contribute to the two-exterior component, by the congruence in the [grading table](mixed-support.md).

Let $C$ be the regular scalar complex, $a=h_{0,2}$, $b=h_{0,3}$ and $x=c_{2,0}$. A two-exterior class in the kernel of restriction to the punctured frame comes from the one-exterior cohomology of $C[a^{-1}]/C$ at
$$
 \sum S=5T,\qquad \sum e=4T-3+h .
$$
Indeed the regular, punctured and quotient complexes form a short exact sequence. The frame generator can be held fixed here. The invariant transgression comparison for the [frame cohomology](mixed-support.md#the-frame-cohomology) works in both frames and is natural on restriction, using the same connection. The scalar differential raises exterior count by one. The comparison with the punctured coordinates also preserves this count as checked in the [rotational test](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex).

For a nonzero quotient class choose a representative with minimal highest pole $m$. The following are necessary conditions. There is a positive integer $L$ such that
$$
 L\le\left\lfloor m+\frac32-\frac{5h}{8}\right\rfloor,
 \qquad J=\frac{T+3h/2-3+2L-2m}{2}\ge0 .
$$
For each distinct positive rational number $d/k$ with $k\ge1$ and $1\le d\le k+1$, assign the minimum, over such presentations, of
$$
 k-1+\mathbf1_{m>1,\ d=1}.
$$
Then $J$ is at most the sum of the $L$ smallest assigned integers. For $m>1$ there is also the upper bound $2m\le 3T+2h-3$. For example the largest $T$ passing these lower-pole inequalities at $h=0$ for $m=1,2,3,4,5,6$ is respectively $3,5,9,13,17,23$. At $h=12$ a pole of at least nine is necessary. At $h=16$ a pole of at least twelve is necessary.

These tests do not assert the survival of a class at an allowed pole. A quotient class may itself come from the punctured complex.

## Leading coefficient

The differential of $a$ is $6xb-(24/5)c_{3,0}a^2$. Thus the coefficient of $a^{-m-1}$ forces the leading term to be
$$
 a^{-m} x f
$$
with $f$ a polynomial in the other commuting coordinates. For $m>1$, subtracting the differential of a multiple of $a^{1-m}$ removes all terms of $f$ divisible by $b$. The remaining polynomial is nonzero by minimality. For $m=1$ no such removal is made.

In the coefficient of $a^{-m}$ set $a=0$ in all regular differential coefficients, also setting $b=0$ if $m>1$. For $m>1$ the pole-raising term from level $m-1$ then vanishes. At $m=1$ it was absent. Moreover $Dx$ is divisible by $a$ by the scalar bracket, since $Dx=-(36/5)a x c_{3,0}$. Thus $f$ is killed by each non-$x$ field after these substitutions. Its lowest commuting degree $L$ is positive because the required excess of $f$ is $4T+h$. In this degree the equations use only the linear action on the commuting coordinates, as all vector variations vanish at the scalar origin.

The degrees of this homogeneous component give
$$
 \sum r=2m+T+3-h,\qquad \sum j=J.
$$
For $m>1$ every remaining letter has $S\le 2e$, with equality only at $h_{0,4}$. Comparing the required $5T+3+2m$ to $2(4T+h)$ gives the upper bound on $m$. At equality the entire leading polynomial is a multiple of $h_{0,4}^{T+h/4}$.

## Two bounds from the linear action

First the field $c_{3,0}$ acts by a nonzero shift
$$
 h_{j,r}\longmapsto \text{constant}\ h_{j-1,r+2}\qquad (j\ge1).
$$
It has no missing target after the removal of $a,b$. At fixed $2j+r$ each finite chain can be scaled to an $\mathfrak{sl}_2$ raising operator. The weights, increasing by two in a step and centered at zero, are
$$
 \frac{r-2-2j-\mathbf1_{r\ \mathrm{odd}}}{2}.
$$
A killed vector in a symmetric power has only nonnegative such total weights, since finite-dimensional $\mathfrak{sl}_2$ representations split into irreducibles. Hence $\sum r-2L-2J\ge0$, giving the stated bound on $L$.

Next polarize the degree-$L$ polynomial in $L$ independent slots. For the bare field $c_{d+1,k+1-d}$ the [linear action](mixed-three.md#the-even-action-on-the-odd-quotient) on a slot is
$$
 (j,r)\longmapsto (j-k,r+d)
$$
with nonzero coefficient if $j\ge k$. The target cannot be $a$. When $m>1$ the target $b$ is deleted, possible only for $d=1$, $j=k$, $r=2$. Choose any $L$ distinct slopes $\lambda_i=d_i/k_i$ as above. Among the nonzero ordered coefficients of the polarized polynomial choose one maximizing
$$
 \sum_{i=1}^{L}\left(2\lambda_i r_i+\lambda_i^2 j_i\right).
$$
For field $i$ the increase upon acting on slot $l$ is
$$
 2\lambda_l d_i-\lambda_l^2 k_i
   = k_i\big(\lambda_i^2-(\lambda_l-\lambda_i)^2\big).
$$
This is strictly largest for $l=i$. If that action on the maximizing coefficient were nonzero, no other slot could cancel its output. In the same slot the input is uniquely recovered by reversing the shift. Consequently $j_i\le k_i-1+\mathbf1_{m>1,\ d_i=1}$ simultaneously for all $i$. Sum these inequalities and use the $L$ cheapest distinct slopes. This proves the second bound.

[Replay](mixed-poles.py) computes the pole bounds and checks the coefficient shifts against the independent moment implementation.
