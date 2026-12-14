# Uniform lifting with constant-vector insertion zero

Use the [translation-relative symbols](translation.md) and the
[uniform weight convention](uniform.md). The coupling is nonzero.
Each vector carries at least one derivative, and each potential
appears by its field strength. Further derivatives of that field
strength are optional. Let $N$ be the starting arity, $s$ the
nonnegative step number, $n=N+s$ the arity at this step, and
$\Delta$ the determinant character of the five-dimensional
covector space $W$.

**Theorem.** For every $N\ge8$ and integral $D\ge2$ one has
$$
 H^{-s}(\mathcal T(A'_{N+s}))_{\Delta^{-D/2}}^{\mathfrak S_{N+s}}=0 .
$$
For $N=7$ the same conclusion holds except possibly at
$(D,s)=(3,2),(8,7)$. The [seven-input comparison](tower/translation_seven.md#both-exceptional-horizontal-groups-have-dimension-one)
proves that both groups have dimension one in the two-sided complex.
The next differential from the ordinary bracket is injective on them.

Thus the [successive lifts](tate.md#6-all-successive-polynomial-lifts)
of a closed invariant of principal weight $5D$ may preserve vanishing
on every constant vector throughout this range. This follows by the
insertion identity and exactness of character and permutation
invariants at each step. It gives no assertion about taking an
infinite sum of the lifts or finding a primitive under $Q_g$.

## Rank two and the number of zero slots

Use the [rank-two filtration](translation.md#rank-two-with-zero-slots).
The balanced tensor and its simultaneous kernel agree also at the
origin because the resolution depth bound $n-5$ is at least two.
Write $z$ for the number of selected torsion slots, $n'=n-z$,
$P$ for the momentum plane and $M=W/P$. A selected slot contributes
$C=M\otimes(\det M)^{-1}\Delta^{1/2}$. The other slots contribute
the product of the squared planar ideals $I_j^2$ with alternating
symmetry. At index $-i$, after twisting to test invariants and
including base degree $a$, the total representation factor is
$$
 (\det P)^{n'-2+i}\Delta^{(1-i+D)/2}
       \otimes\operatorname{Sym}^z C
       \otimes\Lambda^a(P^*\otimes M).                        \tag{1}
$$
On the fiber all coordinates are in $P$.

Up to determinants, the $\operatorname{GL}(M)$ factor needed
in the exterior power is dual to $\operatorname{Sym}^z M$.
Its highest weight must be $(k,k,k-z)$ with $0\le z\le k\le2$:
it is polynomial and each normal index occurs at most twice.
Comparing determinant twists and using total degree $-s$ gives
$$
 a=3k-z,\qquad i=D+1+2k-z,\qquad b=D+1-k-s,
$$
where $b$ is the fiber cohomology degree. In particular $n'\ge5$.

### Positive fiber degree

Here the argument must allow unbounded $D$, so a depth bound
alone would not suffice. For $b>0$, use local cohomology on the
rank drop in the affine space of two-by-$(n'-1)$ matrices, in
degree $b+1$. Resolve the product of squared ideals by the tensor
of their one-step resolutions, as in the [fixed-weight calculation](translation.md#character-exclusion-on-rank-two).
The length $n'$ is less than $2(n'-1)$. Stratify the rank drop
by the zero matrix and the rank-one loci with specified zero slots.
The [base weight test](tate.md#3-weight-and-depth-tools) will
be applied first to the plane and then to a line inside that plane.

At rank one let $r\le n'-2$ further slots vanish and choose the
torus scaling $P/L$ while fixing the image line $L\subset P$.
The other ideals are units here and only the $r$ vanishing
slot factors need resolving. Each such factor costs at most two
on the axis, because its generator and relation spaces are
$\operatorname{Sym}^2 P^*$ and $P^*\otimes\det P^*$.
The normal determinant contributes $n'-2$ from variations
transverse to $L$, and the extra $r$ normal constraints within
$L$ contribute zero. Higher normal powers have nonnegative
weights. The nonzero fiber entries in $L$ and their inverses
are fixed. The base cochains for the choice of $L$ add
nonnegative weight. In (1) the exterior power costs at most
$\min(3,a)$ on the chosen axis. In total the lower bound is
$$
 \begin{aligned}
 n'-2-2r+n'-2+i+(1-i+D+z)/2-\min(3,a)
 &\ge D+1+k-\min(3,a)>0.
 \end{aligned}
$$
For $k=0$ one uses $a=0$, and for $k\ge1$ one uses $D\ge2$.

At the zero matrix scale both directions of $P$. Inverse
coordinate monomials contribute at least $2(n'-1)$ and each
squared ideal resolution costs at most three. Including (1)
the weight is at least
$$
 2(n'-1)-3n'+2(n'-2+i)+1-i+D+z-a
 = n'-4+2D-k+z>0 .
$$
These exclusions on all strata prove the required vanishing
for every $b>0$.

### Degree zero on the fiber

Here $s=D+1-k$. Sections of the product of squared ideals
extend to the affine fiber by the depth bound $n'-2$. Its
homogeneous polynomial degree $d$ must satisfy
$$
 d=2(n'-2+i)+5(1-i+D)/2+z/2
   =4n'-2N-4+k+3z .
$$
An alternating lift before balancing uses distinct monomials
of degree at least two in every slot. The three quadratic and
four cubic monomials give a maximum saving of ten compared
to degree four per slot. Thus $d\ge4n'-10$ and
$2N\le6+k+3z\le14$. This eliminates $N\ge8$.

For $N=7$ equality forces $k=z=2$, $a=4$, and $7\le n'\le12$.
The factor in $\Lambda^4(P^*\otimes M)$ with normal highest
weight $(2,2,0)$ is trivial under $\operatorname{SL}(P)$.
Indeed its highest-weight space fills the two copies of each
of the first two normal axes, giving $(\det P^*)^2$.
All quadratic and cubic monomials are used, also yielding only
determinants. The needed $\operatorname{SL}(P)$ invariant in
$\Lambda^{n'-7}\operatorname{Sym}^4 P^*$ exists only for
$n'=7,12$ by the [quartic character test](uniform.md#rank-at-least-two).
These give the two exceptional pairs stated above.

## Lower supports

Use [derived restriction at a fixed rank-one stratum](translation.md#rank-one-by-the-pole-filtration).
Here $z$ denotes the actual number of zero slots and $v=n-z\ge2$.
The fiber over the image line is affine. A slot resolution index
$u$ after restriction satisfies $u\le4z$, since every nonzero slot
is locally free. The codimension is $4(n-2)+z$ and at base degree
$a$ we need
$$
 i+u=4(n-2)+z+a+s,\qquad i\ge n-2+s.
$$
Only negative complex positions occur. Six free exterior actions
on a nonzero slot leave a symmetric power of copies of a single
normal vector. Test a pure power on one chosen axis as in the
fixed-weight proof. The lower bound on this axis is
$$
 v/2-3+(i-1)/2\ \ge\ (n+s-7)/2\ > -D/2.
$$
At the origin $i+u=5(n-1)+s$ and $u\le4n$. The central weight
is bounded below by
$$
 5(n-1)-u-5-(i-1)/2\ge N/2-7>-5D/2.
$$
Localization now proves the theorem.

## Checks

The [script](translation_uniform.py) extracts the determinant
constituents of (1) directly from torus characters. Multiply the
symmetric and exterior weight counts by the alternating determinant
with exponents $(2,1,0)$ and take the coefficient of
$(k+2,k+1,k)$. This extracts multiplicity of the determinant
power $k$ while retaining the two-dimensional special-linear
character. The [receipt](translation_uniform.json) also checks
all degree tests for $7\le N\le22$, $2\le D\le64$, $0\le s\le64$.
Both surviving alternating polynomials are nonzero on balanced
planar tuples. For degrees two through $l$, $l=3,4$, use the
points $(x,x^{l+2}+1)$ for $1\le x<n'$ and the negative of
their sum. The nonzero determinants check exactly the limitation
of this alternating-degree argument.

~~~sh
python3 -B translation_uniform.py | cmp - translation_uniform.json
~~~
