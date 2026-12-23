# Absolute two-exterior vanishing by one Laurent column

At weight $5T$ and degree $T+12$ the absolute kernel on the [map-rank-four open](mixed-gluing.md) has zero component in the following two-exterior tests, where $h$ is the frame degree:
$$
 \begin{array}{c|c}
 h&T\\\hline
 0&1,3,5,7,9,11\\
 12,\ 16&1,3,5,7 .
 \end{array}
$$
The $h=0$ entries at $T=3,5,7,9$ follow from the stronger [regular calculation](mixed-regular.md). This gives all possible frame degrees in exterior count two through $T=7$. It neither eliminates the higher exterior counts nor removes any lower map rank. For the relative image all the two-exterior tests already vanish [at every order](mixed-tower.md).

## Elimination of the other exterior columns

In the [moment coordinates](mixed-regular.md#the-finite-differential) write
$$
 A=b_{0,2},\qquad B=b_{0,3},\qquad x=c_{2,0},\qquad
 DA=7xB+6c_{3,0}A^2,\quad Dx=9A x c_{3,0}.
$$
The variables $A,B$ are nonzero constant multiples of $h_{0,2},h_{0,3}$ respectively. Work modulo regular powers of $A$, at exterior count one, excess $4T-3+h$ and scaling $5T$. By the [period calculation](mixed-period.md) the required absolute dimension equals that of this quotient cohomology minus one at $h=0$, and equals the quotient dimension at $h=12,16$.

Normalize the entire $x$ column. For a coefficient of $xA^{-p}$ with $p>1$, eliminate every term divisible by $B$ by subtracting the differential of the corresponding scalar multiple of $A^{1-p}$. This works from the largest pole down. No nonzero exact has this normalization, since the highest pole of a scalar primitive gives a nonzero $xB$ at one higher level. The normalized $x$ column determines the entire cocycle. Indeed projecting the differential to rows $x c$ with $c\ne x$, the coefficient $c A^{1-p}M$ for a commuting monomial $M$ contributes
$$
 -7(p-1)x c A^{-p} B M
$$
at its only raised pole. These terms are independent. Every such coefficient is forced by the equations at level $p$. In particular a cocycle with zero $x$ column vanishes. We need only a necessary system, so equations outside these projected rows may be ignored.

At pole $p$ the new normalized input monomials $x A^{-p} M$ satisfy
$$
 \sum_{b_{j,r}\in M}(2j+r-2)=2T+h/2,\qquad
 \sum_{b_{j,r}\in M}r=T+3+2p-h .
$$
There is no $A$ in $M$, and for $p>1$ no $B$. Both sums include multiplicities. In addition to the new inputs retain a basis of the solutions from higher poles, with their residual equations at $p$ and below. Impose all projected rows free of $B$ at $p$ and compute the kernel. For each remaining vector eliminate all $B$-containing rows at $p$ by adding the unique correction at $p-1$ given by the displayed coefficient. Carry the new residual equations to the next level. At $p=1$ impose all rows, since no correction is available.

It suffices to stop at any lower pole bound from [the absolute pole inequalities](mixed-poles.md). Indeed a normalized representative vanishing in every retained $x$ column has no higher terms in any column by the same independent raised-pole equations. If it were nonzero, no exact could reduce its highest pole because its highest $x$ coefficient is normalized. Thus the omitted lower levels cannot contain an independent quotient class.

## Rank checks

For cutoff $s>1$ discard terms at level $p$ with more than $2(p-s)$ copies of $B$. A subsequent correction removes one $B$ by the raised-pole formula, and differentiating its remaining product removes at most one more. It lowers the level by at least one. Such terms therefore cannot reach any imposed row. In generating the moment formulas one can similarly discard monomials with
$$
 2\#A+\#B>2(p-s).
$$
A power of $A$ lowers the level by one and products use only nonnegative powers. For $P^n$ at $q^j y^r$ this cost is at least $4n-4j-r$, since $\sum(4-4j_i-r_i)=4n-4j-r$ in the triangular inversion and each summand is at most the cost of the letter. At cutoff one the full terms are kept.

All ranks use $\mathbb F_{1009}$. The denominators in the moment recursions and raised-pole elimination are units as checked by modular inversion. The steps compute the nullity of the simultaneous retained linear system by eliminating unit pivots. It bounds the rational nullity above. In particular no lifting of a chosen modular kernel basis to characteristic zero is assumed.

| $T$ | $h$ | Lowest pole tested | New normalized inputs in total | Quotient dimension bound |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 1 | 1 |
| 1 | 12 | 1 | 45 | 0 |
| 3 | 12 | 1 | 282 | 0 |
| 5 | 12 | 10 | 1,020 | 0 |
| 7 | 12 | 11 | 4,658 | 0 |
| 1 | 16 | 1 | 114 | 0 |
| 3 | 16 | 13 | 335 | 0 |
| 5 | 16 | 13 | 2,207 | 0 |
| 7 | 16 | 14 | 9,624 | 0 |
| 11 | 0 | 4 | 9,624 | 1 |

At $T=11,h=0$ the retained dimensions of the projected solutions from pole fifteen down to four are
$$
 1,\ 3,\ 9,\ 23,\ 54,\ 114,\ 207,\ 300,\ 271,\ 1,\ 1,\ 1 .
$$
The full period supplies the unique quotient class, so the contribution to the absolute group is zero.

[Generator](mixed-laurent.py), [modular elimination](mixed-laurent.cpp), [replay](mixed-laurent.sh), [output](mixed-laurent.log). Each level lists the pole, new inputs, inherited parameters, tested rows, correction rows and remaining dimension. Use Python 3.10 or later and a C++20 compiler.

~~~sh
bash mixed-laurent.sh | cmp - mixed-laurent.log
~~~
