# Uniform descent in principal weight and arity

Use the [balanced strict polynomial modules and the two-sided complex](tate.md#1-the-coefficient-complex)
with nonzero coupling, including vanishing slot momenta. Work in
characteristic zero and impose graded permutation symmetry. Write
$N$ for the starting arity, $s$ for a nonnegative integer and $n=N+s$
for the actual arity. The five-dimensional covector space is $W$,
with determinant character $\Delta$. The principal weight $5D$ specifies
the character $\Delta^{-D/2}$ as in the [weight calculation](../../../../../notes/reviews/2026-12-13-constant-tate.md).

**Theorem.** For every $N\ge8$, $D\ge2$ integral, and every $s\ge0$,
$$
 H^{-s}(\mathcal T(A_{N+s}))_{\Delta^{-D/2}}^{\mathfrak S_{N+s}}=0 .
$$
At $N=7$ the argument below leaves two possible triples
$(D,s,n)=(3,2,9),(8,7,14)$. The [shear calculation](tower/shear.md)
proves vanishing also in these two cases.

In particular a closed invariant with $N\ge7$ admits all the
[successive polynomial lifts](tate.md#6-all-successive-polynomial-lifts)
at any principal weight $5D\ge10$. The differential of a
lift at one step is a cycle for the next by anticommutation. The
displayed vanishing then gives its preimage with the required character
and symmetry. These are statements at each finite stage, leaving
exactness under the nonlinear charge as a separate question.

## Rank at least two

We use the [rank-two homology computation](tate.md#2-homology-along-rank-two)
and its [arbitrary-arity version](../../../../../notes/reviews/2026-12-13-constant-tate.md#local-calculation-and-overlap).
At index $-i$ it gives the product of the $n$ planar slot ideals
tensored with
$(\det P)^{n-2+i}\Delta^{(1-i)/2}$, where $P$ is the image plane.
In the alternating description the sign comes from the odd vacuum
in every slot. At base degree $a$ and fiber degree $b$ the total
degree and normal weight equations are
$$
 a+b=i-s,\qquad a=3(i-1-D)/2,\qquad 0\le a\le6 .
$$
Hence $i=D+1+2j$, $a=3j$, $b=D+1-j-s$ with $j=0,1,2$.
For $b>0$ the [single-axis estimate on the rank drop](../../../../../notes/reviews/2026-12-13-constant-tate.md#removing-the-upper-weight-cutoff)
is independent of the actual positive degree. The lower bound
$n-7+(i+1+D)/2$ after twisting is positive, excluding invariants.

When $b=0$, sections extend over the entire affine planar fiber
by depth at least $n-2$. Write $d$ for the polynomial degree.
The central weight and the relation $s=D+1-j$ give
$$
 d=2(n-2+i)+5(1-i+D)/2
   =2n+2D-2-j=4n-2N-4+j.
$$
Lift a homogeneous element of the product ideal to $n$ independent
two-vectors, using at least one variable in each slot. Alternating
the lift gives the prescribed alternating element after restriction
to balanced vectors. Every surviving alternant uses $n$ distinct
nonconstant monomials. Its degree is at least
$$
 4n-\big(2\cdot3+3\cdot2+4\cdot1\big)=4n-16.
$$
Indeed there are just $2,3,4$ monomials of degrees $1,2,3$, respectively.
Equality needs every one of those nine, then only monomials of degree
four, so $9\le n\le14$. This excludes $N\ge8$. At $N=7$ equality and
$j=2$ are necessary.

In this last case $a=6$, and the top exterior power of
$\operatorname{Hom}(P,W/P)$ is a determinant character. A trivial
$\operatorname{SL}(P)$ constituent is therefore necessary. The nine
lower monomials already give a determinant character. The remaining
test is for an invariant in
$\Lambda^{n-9}\operatorname{Sym}^4 P^*$. Its diagonal weights in
$\operatorname{Sym}^4P^*$ are $4,2,0,-2,-4$. The invariant
multiplicity is the multiplicity of weight zero minus that of
weight two, by the irreducible characters of $\operatorname{SL}_2$.
Taking subsets gives

| Exterior degree | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Weight zero | 1 | 1 | 2 | 2 | 1 | 1 |
| Weight two | 0 | 1 | 2 | 2 | 1 | 0 |

Restriction to balanced tuples gives a quotient, so cannot create
further constituents. The two necessary cases are $n=9,14$ as stated.
At these two degrees the full determinant really survives restriction
to the balanced plane. The [exact evaluations](uniform.json) use
$(x,x^{l+1})$ for $1\le x<n$, the last point fixed by conservation,
and all nonconstant monomials through degree $l=3,4$, respectively.
This checks the limit of the alternating-degree argument. The
[separate vanishing proof](tower/shear.md) uses the stabilizer
of a decomposable auxiliary form on the dual complex.

## The remaining supports

Use the [rank-one normal bundle resolution](tate.md#5-supports-of-rank-one-and-zero).
At position $-i$ let $u$ be the slot resolution index, $k$ the
additional normal pole degree and $l$ its symmetric-power resolution
index. Then
$$
 i+u+l=4(n-2)+s+a+b,\qquad u\le3n,\quad
 l\le\min(k,4),\quad 0\le a\le4,\quad b=0,n-2.
$$
In particular $i\ge n+s-12$. For $b=n-2$ the central weight is at least
$$
 n/2+1/2+k-a+i/2-s\ge N+s/2-19/2>-5D/2.
$$
At $b=0$ and $i\le0$ the normal weight is at least $n-8>-2D$.
For $i\ge1$ let $r$ count the purely normal factors of the symmetric
operator power as in [the axis test](tate.md#6-all-successive-polynomial-lifts).
The normal weight lower bound $k+l-3-s+r$ forces
$s\ge2D-3$ and $r\le s+3-2D$. The $i-1-r$ other normal indices
are symmetric, so test a pure power on one axis. Its weight is at
least
$$
 n/2-3+(i-1-2r)/2\ \ge\
 N+s/2+2D-25/2 .
$$
This exceeds $-D/2$ throughout the indicated range except for the
borderline lower bound at $(N,D,s)=(7,2,1)$. There $r=0$ and
$i\ge1$ give the stronger bound $8/2-3=1$.

Finally at the origin $i+u=5(n-1)+s$ and the central weight is at least
$n/2-9/2-s+i/2\ge3N/2+s-7>-5D/2$. Localization excludes both
supports. This completes the proof.

The [replay](uniform.py) checks the exterior powers by simultaneous
raising and lowering matrices, evaluates the two determinant witnesses
and independently enumerates the weight tests through $N=22,D=64,s=64$.

~~~sh
python3 -B uniform.py | cmp - uniform.json
~~~
