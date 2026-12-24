# The three-row Clifford generators

At determinant twelve their effective gauge degree is $25+k+e+q_c$.
Here $k=8-m$ for Clifford degree $2m$, $e$ is the excess length of
the paths over one letter each, and $q_c$ is the current degree.
For $h$ vector arguments the middle term has
$$
                k=u=2-h-e-q_c .
$$
Keep $l_0=8-(m-l)$ fixed, where $l$ is relative momentum order.
Thus $l_0$ is odd, $l_0\ge3$, and $l=l_0-k$.
We use the insertion first, then the linear joining.
The only vector types needed at $h=1,2$ are on the quadratic row.
At $h=0,q_c=2$ the current is tested on its constant term by
[straightening](../spin-eleven/first.md#the-remaining-currents).

## The generator arrows

Put $\alpha=(a,b,c)$, $a\ge b\ge c\ge0$, $t=a+b+c$.
The [three-row formula](../spin-eleven/third.md) gives the transposed
endpoint diagram and the full resolution degree
$$
 \lambda_k=(19+a,19+b,19+c,3+2k,3^c,2^{b-c},1^{a-b}),
                  \qquad 6+t .
$$
For $0\le k\le3$ the same Koszul summand calculation applies with
$r=2k$. In the notation of that calculation
$$
 \sigma^\top=(3+a,3+b,3+c,3^{c+1},2^{b-c},1^{a-b}),
 \qquad \theta^\top=(16,16,16,r).
$$
Indeed the first three columns already force the diagonal rank and the
three full columns of the Cauchy term. Removing them leaves the exterior
$r$-minor at degree $r$. In particular $\lambda_k=\sigma^\top+\theta^\top$,
the highest sum after sign transposition. The fresh insertion is nonzero
on generators. Contraction from the orthogonal volume by $r$ labels is
multiplication by the $r$-minor on the determinant cube. The coupling
argument with row blocks $16,16,16,r$ in the cited calculation gives
nonzero projection. Factor this contraction into pairs on alternating
fresh labels. The intermediate three-row diagrams have the same first
three rows by containment and their fixed total, and all additions must
be in row four. Equivalently each step multiplies the Cauchy highest
minor by two more labels and projects to the next minor. The transposed
highest sums preserve this nonzero component.

We also need the linear covers at fixed $k$. The linear part of a
minimal resolution on Tor is the single exterior-slot coproduct in the
Gram Koszul complex. Indeed take the connecting morphism for the
residue field lifted modulo the square of the positive Gram ideal.
On a minimal resolution this reads its linear entries, and on the
Koszul resolution of the residue field this removes one exterior slot
and records it in the cotangent space. After transposition the first
factor is an exterior power of the exterior square. Its highest vector
is the exterior product of the pairs of basis labels
$$
              (i,j),\qquad 1\le i\le3,\quad i<j\le4+\alpha_i .
$$
Replacing a label by a smaller one gives zero, and the weight is
$\sigma^\top$. At every cover deleting the last pair of the shortened
row gives the corresponding highest vector in the smaller power with
nonzero coefficient. Tensor with the same Cauchy highest vector.
Both highest sums occur just once in their Koszul groups and survive
on Tor. This proves nonvanishing of each required linear cover.

## A complex with all insertion columns

Let $R$ first be an ordinary space of sufficiently large dimension,
$Z$ a line and $M$ the open path algebra on $R\oplus Z$, with the
[transposed endpoint signs](../determinant.md#the-two-colour-spaces).
Use cochains of the abelian replacements $\operatorname{Hom}(R,Z)$.
Select total $Z$ weight $2k$ and $R$ type
$$
             \nu=(20+a,20+b,20+c,3^c,2^{b-c},1^{a-b}).
$$
In cochain degree $A$ the physical $Z$ count is $2k+A$.
Tensor with the symmetric momentum power of degree $l_0-k$ and add
the insertion $D$ replacing one relative momentum by the corresponding
exterior $Z,Z$ singleton. Use total degree $d=k+A-3$. Allow every
integer $k$, with negative physical counts or momentum degrees giving
zero. The complexes are finite at fixed derivative weight. Indeed
the momentum and all open path counts are bounded by that weight,
and the selected $R$ type bounds $A$.

On a fixed endpoint diagram $\lambda$ the [last-label formula](../spin-eleven/second.md#simultaneous-resolution-of-the-last-label)
requires
$$
 \lambda_{A+1}=2k+A,\qquad
 \nu=(\lambda_1+1,\ldots,\lambda_A+1,\lambda_{A+2},\ldots).
 \tag{1}
$$
For each $k$ there is at most one value of $A$, by the strict order of
the shifted entries. At $k\ge0$ in degrees through three only $A=3$
can occur. Indeed $A>3$ would give $\nu_4\ge2k+A+1>3$ and for
$A<3$ one needs $2k+A\ge20$. Thus in the subcomplex $k\ge0$ the
cohomology in degrees zero through two is exactly the cohomology of
the generator insertion. The cochains give the nonzero Pieri map by
the extremal tensor with the first three row labels in the exterior
cochain, as in the [two-row proof](../spin-eleven/second.md#the-two-differentials).
Normalize these maps successively in $k$ at each $\alpha$.

There is a compatible map between the complexes for a cover of $\alpha$.
Extract an exterior pair of **old physical** $R$ positions, zero on a
$Z$ position, and project the remaining total $R$ type to $\nu'$ for
the shortened diagram. Contract the resulting Pieri factor on the
multiplicity spaces. This commutes with the last replacements since
replacing a removed position by $Z$ gives zero. It commutes with $D$
since the two new positions both carry $Z$. Specialize the operation
to joining two distinct paths with their alternating spatial words,
using the total complex signs.

For a cover of $a$ or $b$ at fixed $c$, on each pair of columns used
below this map on (1) is a nonzero Pieri extraction before path
specialization. To see it, order the labels by the first $A$ ordinary
directions, $Z$, then the remaining directions. Use the tensor of
the highest column wedges for $\lambda$ and the exterior cochain of
the first $A$ labels. It is harmonic. The deleted boxes are in
different columns and different rows, one above and one strictly
below row $A+1$. Extract their bottom positions in the two column
wedges. The coefficient against the shortened highest tensor with
the same exterior cochain is nonzero. Exchanging the extracted
labels cannot preserve both shortened column contents. The resulting
pairing with a harmonic tensor therefore survives on cohomology.
The statement applies on $A=3$ and also on $A=3+c$ when the
distinguished row has width two.

## Why the full complex is acyclic in the needed degrees

The assertion here is $H^d=0$ for $d=u-1,u$, also on the neighboring
path lengths used for the joining. By multilinear specialization we
may test the $R$ type on the superspace with three even directions $U$
and three odd directions $W$. The type $\nu$ contains the ordinary
$U,W$ highest block of weights $(20+a,20+b,20+c)$ and $\alpha$.
All functors before specialization are polynomial in $R$, and the
permutation summand calculation is exact. It suffices to kill this
block. Replacing the even cochains by complementary chains leaves
$K=\operatorname{Hom}(U,Z)$ chains of degree $n$, and odd
$\operatorname{Hom}(W,Z)$ cochains of degree $j$.
The selected $U$ type after removing the determinant is
$\mu=(19+a,19+b,19+c)$. The physical last count and degree are
$$
                 z=3+2k+j-n,\qquad d=k+j-n .
$$

Take $D$ first. Its contracting homotopy returns a $Z,Z$ singleton to a
momentum. The anticommutator counts those singletons plus the momentum
degree. Thus only $k=l_0$ without $Z,Z$ singletons remains. Both
replacement actions descend to this quotient. Now
$$
                   n=k+j-d\ge1,\qquad n\le3.
$$
We show that the $K$ homology vanishes here before taking the odd
cochain differential.

Put $T=U\oplus Z$, and on the projective space of lines in $T$ write
$L=\mathcal O(-1)$ for the tautological line and $Q=T/L$.
The stabilizer of $Z$ has unipotent radical $K$. For a coefficient
module $F$ on the quotient, the dual of the indicated chain
multiplicity is the $GL(T)$-invariant part of
$$
 H^n\bigl(\mathbb P(T), F^*\otimes S_\mu Q\otimes L^{z+n}\bigr).
 \tag{2}
$$
Here bundles are formed from the stabilizer representations.
Indeed the dual chains are the cochains with $F^*$ and the testing
Levi representation. Taking Levi invariants gives stabilizer
cohomology by complete reducibility. Equivalently induce to $GL(T)$
and take invariants there. The derived induction is bundle cohomology,
as follows by descent along $GL(T)\to\mathbb P(T)$ with affine fibres.
This proves (2), including the last weight of the chain generators.

Only the even-even singletons fail to extend to $GL(T)$ modules.
At singleton multiplicity $p$ their factor is $\Lambda^p B$, with
$$
 B=(\operatorname{Sym}^2T/L^2)\otimes E,\qquad
             \dim E=5,\quad \operatorname{rank} B=45 .
$$
Dualizing replaces it by $\Lambda^{45-p}B$ times $(\det B)^{-1}$.
Up to constant bundles this inverse determinant is $L^{10}$.
Also $S_\mu Q=(\det Q)^{19}S_\alpha Q$, with $\det Q$ constant
times $L^{-1}$. Resolve the exterior power of $B$ by exterior powers
of the constant bundle $\operatorname{Sym}^2 T\otimes E$ and symmetric
powers of its kernel $L^2\otimes E$. In resolution degree $r$ it
suffices to kill
$$
 H^i(\mathbb P^3,S_\alpha Q\otimes L^{\,z+n-9+2r}),
       \qquad i=n+r\le3 .
$$
The exponent is $2i+2d-j-6\le2i-2$.
For $i=1,2$ it is at most $i$, and the same bound suffices at $i=3$.
Indeed $S_\alpha Q$ is a summand of a tensor power of $Q$.
Tensoring the tautological resolutions gives in resolution degree
$v$ a sum of $L^v$, and $H^{i+v}(L^{i+v})=0$ for $i+v>0$,
also for smaller exponents.

The only remaining exponent is four at $i=3$, forcing $d=2,j=0$.
In the middle and its joining neighbors $t>0$ here. In fact $h=q_c=0$,
$k=n+2\le5$, and the spatial count is $t=30-l_0-e$.
Serre duality reduces the last term to $H^0(S_\alpha Q^*)$.
It vanishes since a constant covariant tensor annihilating every
tautological line in each position is zero. This proves (2) vanishes,
and hence proves the assertion for the full complex.

## Negative columns and the connecting map

The connecting map from the quotient $k<0$ at degree $u-1$ to the
positive subcomplex at degree $u$ is now an isomorphism, natural
for extraction of old positions. Use (1) first on the negative
quotient. Put $j=A-3$ and $z=2k+A$. Then $j\ge0$ and
$z=0,1,2$. Indeed if $A=3$ then $z\le1$, and for $A>3$ the row
$\nu_A$ has length at most three. Equivalently, in the three-column
tail of $\nu$ insert the row of length $z$, shortening the preceding
rows by one. The number of tail rows strictly longer than $z$ is $j$.
At $d=u-1$ the complete list is

| $z$ | $k$ | $j$ | Condition | Tail of $\lambda$ below row three, in column lengths |
|---:|---:|---:|---|---|
| 0 | $-2-u$ | $2u+1$ | $a=j$ | $(b,c)$ |
| 1 | $-1-u$ | $2u$ | $b=j$ | $(a+1,c)$ |
| 2 | $-u$ | $2u-1$ | $c=j$ | $(a+1,b+1)$ |

The top three lengths are $19+a,19+b,19+c$.
For $z=0$ the bound $t\le3(2u+1)\le15$ contradicts the spatial
count. Without currents that count is $t=30-h-l_0-e$, since a
quadratic vector uses six boxes in the potential convention.
Here $l_0+2+u\le12+h$. With the one constant current subtract
two more boxes at $u=h=e=0$. The exclusion holds also one step to
either side in path excess at fixed $u,h$ when $u>0$.

For $z=1$ use three even and two odd colours. There are six exterior
columns from the even-even singletons and three commuting strips
from the first odd colour paired with each even one. Each of the
$c$ occurrences of the second odd colour can add at most one
further singleton column. The remaining odd-odd singleton on the
first colour is zero. The longer paths add at most $e$ columns.
The three commuting strips and relative momentum cannot fill a new
column of height five. Counting the vector potential column and
its two momentum boxes separately, we would need
$$
                        6+c+e+3h\ge12+h .
$$
But $c\le2u$, $h+e+u=2$ without currents, and the inequality
fails also at $e+1$ for $u=1,2$. The constant current adds at
most two columns in the case $h=e=u=0$.

The last row of the table can occur only at $u=1,2$.
At fixed $\alpha$ there is no later negative column by (1).
An incoming term from $z=1$ one degree earlier requires
$b=2u-2<c$, and one from $z=0$ requires $a=2u-1$,
again too small. Hence the indicated $z=2$ multiplicity is exactly
the degree-$u-1$ cohomology of the negative quotient. This also holds
on the incoming and outgoing path lengths for joining at fixed $c$.

## The cap on the negative multiplicity

Set $m'=8+u$. The surviving diagram is
$$
 (19+a,19+b,2m'+2,2^{b+1},1^{a-b}).
$$
It occurs in the [second-family last-label calculation](../spin-eleven/second.md#simultaneous-resolution-of-the-last-label)
at $\ell=17$ and last cochain degree two, with the two tail
parameters $a+1,b+1$. Its relative strip is $l_0+u$.
Keep this strip and $m'$ fixed, with **no** insertion in this
second-family calculation. Its middle degree is
$$
                         17+m'+e=27-h .
$$
The [Pfaffian test](second.md) on the full complex of replacements,
symmetric lowerings and joining gives zero in this degree for every
$\ell\ge17$. The function [third](second.py) allows all strips of
the prescribed parity. At $(h,m')=(0,9),(0,10),(1,9)$ there are
$85,84,456$ spectator partitions including the trace strip and no
surviving profiles.

Here the last-label cohomology need not be concentrated in degree two.
Take it first, then the symmetric lowering homology, at fixed path
excess. The latter has only chain degree zero by freeness. Last
degrees above two are excluded by the hook condition. In last degree
two use the [endpoint sequence](../endpoint.md#taking-a-quotient-before-the-joining-map).
On this row the first differential is the projected joining.
There is no higher incoming differential. An outgoing differential
of length $r=2,3$ would need last degree $4-r$ and excess
$e_\ell+r$, where $e_\ell=27-h-\ell-m'$.

To exclude these targets, take either highest character $y=\ell,\ell+1$
in the endpoint sequence at the target. For last degree one, (1) with
two heads and total last weight $2m'$ gives
$$
      \lambda=(y+1+p,2m'+1,y+2+v,2^v,1^{p-v}),
               \qquad v\le 2m'-1-y .
$$
Thus $v\le0$ at $m'=9$ and $v\le2$ at $m'=10$.
The width estimate above now gives $6+v+e_\ell+2+3h<12+h$.
In last degree zero the first row is $2m'$, the next two are
$y+2+p,y+2+v$, and the tail has column lengths $p,v$.
This requires $m'=10$ and $v\le p\le1$, again giving
$6+v+e_\ell+3+3h<12+h$. Consequently the degree-two row already
has zero middle cohomology after joining on the symmetric-lowering
quotient. The endpoint sequence gives the same conclusion on the
highest part, descending from larger $\ell$ since the preceding
excess for the next character is $e_\ell-1$.

Finally compare the three joining maps. At fixed $c$ only the
$a,b$ covers remain. The negative-column operation from old positions
is nonzero on each Pieri line before specializing to paths, by the
column-wedge check above. The second-family highest contraction is a
multiple of this line, so its rank is a lower bound. Indeed for
adjacent levels of $a+b$ the graph of covers is a forest, each
$b$ meeting only $b,b-1$ on the next level. Nonzero factors can be
absorbed by independent row and column rescalings. Zero factors
cannot increase a rank, by the same rescaling followed by a limit.

Transport the old-position operation by the connecting isomorphism.
On the positive side it agrees with the genuine cap up to a nonzero
factor per cover, constant in $k$ once insertions are matched.
Compare the old contracted positions in the square with one
insertion. Both operations commute there with total signs, and
the composite is nonzero on tensors since adjoining the pair on
all fresh labels is injective on the irreducible source. Thus the
same forest argument applies on insertion cohomology. Covers
changing $c$ enter later by filtration in $c$. This proves vanishing
on the entire third family at the required gauge degree.
