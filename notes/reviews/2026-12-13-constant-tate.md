# Audit and extension of the polynomial constant-form lift

The [ten-slot calculation](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/tate.md)
passes, including at zero momenta. In fact the degree-zero statement
holds for **every number of slots $n\ge5$ and every principal weight
$5D$ with integral $D\ge2$**. Thus, in the notation of that proof,
$$
 H^0(\mathcal T)_{\Delta^{-D/2}}=0,\qquad
 2d-2n-m=5D ,
$$
where $m$ is the number of potential slots and $d$ counts momenta.
Each polynomial constant-form invariant of this weight is a product
of the ten operators on a polynomial seed of principal weight $5D-10$.
As in the ten-slot statement, the coupling must be nonzero.
This is a statement about the simultaneous linear kernel. It does
not give a primitive for the nonlinear charge.

## Local calculation and overlap

At a nonzero momentum $p$, only the two-forms modulo $p\wedge W$
act. The single-slot Clifford pairing is perfect on that quotient.
With three independent momenta the intersection of the three omitted
spaces is zero. With just the first two independent the intersection
is the line $\det P$ for $P=\langle p_1,p_2\rangle$. Thus nine dual
operators can be chosen using only the first two slots. They
anticommute with the residual operator $d_0$ of the line
$E_0=\det P\,\Delta^{-1/2}$. The duals remain compatible with $d_0$
after making them isotropic using the diagonal operators, which
anticommute by conservation. These splittings over the chart do
not use any of the other slots being locally free.

At rank two, a third slot indexed by zero has nonzero planar component
after a suitable choice, since two independent vectors alone cannot
balance. For a free slot $j$ with $p_j=(a,b,q)$, $q$ normal,
the odd cycle condition is $q\wedge c_N=0$. The Koszul relations
on the three independent normal entries give $c_N=\lambda q$.
Subtract $\lambda p_j$. The planar remainder is a boundary exactly
when $c\wedge(a,b)$ lies in $(q)$, since this is the condition for
completing its rotated pair to a vector in $\ker p_j$. For an even
cycle the planar output is a multiple of $p_j$. The multiple must
vanish because $q$ is a nonzero vector of indeterminates. The normal
kernel is again Koszul. Thus the surviving module is $(a,b)\det P$
over $q=0$. This keeps the two generators at a zero slot. Computing
on specialized wave spaces first would miss this distinction.

For the dependent slot, modulo $p_0\wedge W$ one has
$e^1\wedge e^2=-q_0\wedge e^2/a_0$. The sign reverses once more
on inserting $q_0=-\sum_{j\ge3}q_j$. With the notation of the source,
$[d_{\rm free},K_{jl}H_l]=q_{jl}H_l$ and $[H_l,Z]=0$, so the stated
finite conjugation is exact. An operator $K_{jl}$ has two normal
indices. Its output on an odd slot is even, and its output on an
even slot is normal. Neither survives the planar coefficient test.
Thus that test realizes the conjugated homology map even on slots
with vanishing planar entries. Tensor products of the free tests
are exact over the disjoint coordinates before localization.

On this homology the nine free exterior actions divide the remaining
rank $8^3$ by $2^9$. For the line generator in (3) of the source,
three normal potential tests on $0,1,2$ force exactly one operator
there per slot. Interchanging two assignments changes the operator
sign, hence the coefficient is a determinant. The three factors
$c_j\wedge p_j$ for those slots can be units. The other $n-3$
factors generate the full product ideal. Surjectivity and the
torsion-free rank-one calculation identify the actual module,
including at simultaneous zero slots.

For clarity, (3) need initially be invariant only modulo $d_0$.
The free splitting lifts it to a joint cycle differing by a
$d_0$-boundary, zero on restriction to the rank-two locus with
every momentum nonzero. There the vacuum factors contribute
$(\det P)^n$ and the three normal operators contribute
$(\det(W/P))^2\Delta^{-3/2}$. For negative degree $-i$, $i\ge1$,
passing from coinvariants to invariants replaces
$\det E\otimes E_0^{i-1}$ by $E_0^i$, since the isomorphism
uses $\det(E/E_0)$. This comparison is canonical on that same
dense locus. Torsion-freeness gives agreement of the chart maps
everywhere. The cohomology sheaf in degree $-i$, $i\ge0$, on the
open set of rank at least two is consequently supported on the
reduced rank-two locus and equals
$$
 \left(\prod I_j\right)(\det P)^{n-2+i}\Delta^{(1-i)/2}.
 \tag{1}
$$

## Base degrees and zero slots

For an independent sign check of the base degree, let a homogeneous
bundle be associated to a finite-dimensional stabilizer module on
a Grassmannian. Twist to test the trivial representation. The compact
unitary group, with its determinant cover if needed, acts transitively.
An invariant Dolbeault class has an invariant representative by compact
averaging. Its value at the base point lies in the fiber times the
$a$th exterior power of the antiholomorphic cotangent space, which
as a unitary stabilizer representation is
$\Lambda^a\operatorname{Hom}(P,W/P)$. Thus the torus scaling the
quotient contributes **plus** $a$, and the full scalar contributes
zero. Equivalently the algebraic coinduction argument in the source
uses exactly this representation of the block diagonal group.
One can test finite-dimensional submodules, since rational modules
are their filtered unions and finite affine Čech covers commute
with those unions.

On the affine balanced space the slot free resolutions tensor to
a resolution. Off the origin a nonzero dependent slot is locally
free and all other slots have independent variables. At the origin
the length is at most $3n<5(n-1)$. In a bounded free complex of
length $r$ in dimension $d>r$ with higher homology supported only
at the origin, local cohomology of its free terms starts in total
degree $d-r$. A positive homology module in homological degree $j$
would survive in total degree $-j$, since outgoing maps would land
in positive local degrees of still higher point-supported homology.
This proves exactness and depth at least $d-r$ for degree zero.
The same argument applies to the product of planar ideals with
length $n$ and dimension $2(n-1)$. The tensor maps onto the product,
with point-supported kernel necessarily zero.

For the ten-slot weight the source's depth calculation checks directly.
At a rank-one point with $z$ zero slots in the planar fiber the
codimension is at least $8+z$ and the local resolution length is at
most $z$. At the origin the depth is at least $18-10=8$.
Thus fiber cohomology vanishes in degrees one through six. The only
possible triples of complex index, base degree and fiber degree are
$(6,0,6),(8,3,5),(10,6,4)$, all excluded.

## Removing the upper weight cutoff

Here is a second proof on rank two that works even when the needed
fiber degrees exceed that depth bound. Twist (1) by $\Delta^{D/2}$.
With base degree $a$ and fiber degree $b$ one needs
$$
 i=a+b,\qquad a=3(i-1-D)/2,\qquad 0\le a\le6 .
$$
Thus $i=D+1,D+3,D+5$ and $b=D+1,D,D-1$, all positive. On the
fixed-plane fiber these cohomology groups are local cohomology in
degree $b+1$ supported on the rank drop in the affine two-by-$(n-1)$
space. For the required base invariant they must pair with
$$
 (\det P)^{n-2+i}\Delta^{(1-i+D)/2}
       \otimes \Lambda^a\operatorname{Hom}(P,W/P).
 \tag{2}
$$

Resolve the product of ideals there as above. Each generator or
relation space is $P^*$ or $\det P^*$, so each has weight at least
$-1$ on a torus scaling just one axis of $P$. At rank one use the
torus fixing the image line $L\subset P$ and scaling $P/L$. The
normal bundle has rank $n-2$ and weight one in each direction,
as follows by restricting variations to the kernel of the matrix.
Local cohomology of a free term therefore has weight at least
$n-2$ before coefficient factors, by the normal determinant and
its symmetric powers. All fiber coordinates in $L$ are fixed, and
the base degree on the line Grassmannian adds a nonnegative weight.
At the origin the corresponding lower bound is $n-1$, from the
strictly negative coordinate powers in the inverse monomials.
The exterior power in (2) costs at most three on this axis since
$W/P$ has dimension three. Including (2) and all $n$ ideal factors,
the total weight is at least
$$
 (n-2)-n+n-2+i+(1-i+D)/2-3
 = n-7+(i+1+D)/2 \ \ge\ n-6+D>0.
$$
In this display the final inequality follows from $i\ge D+1$.
No invariant survives. This also checks the role of the
zero-slot ideals beyond the range of the depth argument.

## Remaining supports

For rank one in the original five-row space put $c=4(n-2)$.
The normal bundle is the quotient of $\operatorname{Hom}(\mathbb
C^{n-1},W/P)$ by $\operatorname{Hom}(P,W/P)$ as in (5) of the source.
The determinant has normal weight $c$ but central weight $4(n-1)$.
Resolving symmetric pole degree $k$ at resolution index $l$ adds
$k$ to the first and $k-l$ to the second, $0\le l\le\min(k,4)$.
This resolution matters since the quotient itself varies over the
punctured affine fiber.

Let $j\le3n$ be the slot resolution index. Total degree zero needs
$i+j+l=c+a+b$, $0\le a\le4$, $b=0,n-2$, so $i\ge n-12$.
For $b=0$, $i\ge1$, the total normal weight is at least
$c+k-i-3-j+a=k+l-3$. For $i\le0$ the operator factor has
nonnegative normal weight, giving at least $c-3n=n-8$.
Both exceed the required $-2D$. For $b=n-2$ the fiber adds at
least $n-1$ to the central weight. The slot resolution contributes
at least $n/2-j$ and the operator term at least $-5-(i-1)/2$.
Thus the total central weight is bounded below by
$$
 4(n-1)+k-l+n-1+n/2-j-5-(i-1)/2
 = n/2+1/2+k-a+i/2\ \ge\ n-19/2>-5D/2.
$$
At the origin $i+j=5(n-1)$ gives central weight at least
$n/2-9/2+i/2\ge3n/2-7$, again excluding the target.
Localization proves the asserted extension. Exactness of taking
the character in characteristic zero allows the seed to have the
specified weight, and graded permutation averaging preserves any
required slot symmetry.

## Shifted indices

I also checked Section 6 of the source for $n=10+s$ in degree $-s$
at $D=5$. The extra sign in (1) comes from the $n$ odd vacuum slots.
For fiber degree zero the forced polynomial degree is $2n+11-i/2$.
The minimum alternating cost of the fourteen distinct nonconstant
planar monomials of smallest degree is $2+6+12+20=40$.
The next two cost five each. These exceed the three required degrees
$34,37,40$ at $n=14,15,16$, respectively. Alternation on the
unbalanced variables descends since momentum summation and the
product ideal are permutation equivariant.

At rank one the preceding normal weight estimate loses $s$. To
reach $-10$ with $s\ge7$, at most $r=s-7$ of the $i-1$ symmetric
factors can be purely normal. The other factors have a common
symmetric power of the four-dimensional normal representation.
An invariant contraction, if nonzero, must be nonzero on some
pure power in that representation, since these span. Rotate that
power onto one axis. The axis sees at least
$$
 (n-2)-1+\frac{i-1-2r}{2}-\frac n2
 \ \ge\ \frac n2+\frac52
$$
using $i\ge2s-2$. This excludes its required character $-5/2$.
The bound uses antisymmetry within each slot resolution, where a
fixed dual direction can occur only once. Nonzero top fiber degree
and the origin are excluded by the central weights in Section 6.
For the recursive lifts the charge commutes with the determinant
of ten odd actions and anticommutes with each subsequent single
action. This proves the successive cycle conditions without
interchanging infinite series.
