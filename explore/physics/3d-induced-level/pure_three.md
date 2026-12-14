# Relative degree three at every count above three

Keep the [neutral conventions](pure_bound.md) at zero bare level,
and assume $uv(u^2-v^2)\ne0$. At each count $a\ge4$ write $n=J-a$.
The classical relative dimension $\dim H^3(Q_0)_{a,J}$ is
$$
 \begin{cases}
 0,& n<4,\\
 1,\ 4,\ 10,\ 17,\ 24,&n=4,5,6,7,8\ \text{respectively},\\
 6n-24+\mathbf1_{(2u+v)(u+2v)=0}(n-8),& n\ge9 .
 \end{cases}                                                  \tag{1}
$$
Thus besides the equal-square exceptions, opposite charges of
magnitudes in ratio two have an extra family already in the
classical complex. This calculation concerns the page before
the two-loop map.

## Reduction to two scalar poles

By the [two-scalar localization](pure_bound.md#localizing-the-two-scalar-constants)
the group equals $H^1(L_a,D)$ for $a\ge4$. Here $D=Q_0$, and
$L_a$ retains precisely the Laurent terms with both
$p_i=\phi_{i,0}$ to strictly negative powers. Write
$D=\delta+G$, where $\delta$ acts only on $B$ and replaces it
by $-\sum_iq_i\phi_i\psi_i$, while $G$ is the gauge action
creating one positive ghost. In particular $\delta^2=G^2=0$
and $\delta G+G\delta=0$.

First compute the cohomology of $\delta$ on terms without ghosts.
For bookkeeping introduce a commuting variable $t$ for $n$.
From [the double-pole kernel](pure_bound.md#the-double-pole-kernel)
degree zero is freely generated under $\partial$ by
$B^a W/(p_1p_2)$ for all bilinear expressions $W$ in one
positive scalar jet of each species. Inserting a fixed list of
positive ghosts gives the corresponding version with spectators.
On such expressions with spectator ghosts we can put the
derivatives $\partial$ **outside** the whole word, including
its ghosts. This is a basis by the same highest-degree argument
in the $B$ slots. Map
$\phi_{1,r}\phi_{2,s}$ to $rs\,T_1^{r-1}T_2^{s-1}$.
The coefficient operators of the new ghosts on this space are
$$
 \frac{u\partial_{T_1}^j+v\partial_{T_2}^j}{j!},\qquad j\ge1.
$$
Their finite-spin dual is the Koszul complex on the polynomials
$uX^j+vY^j$. The first two are a regular sequence since
$uv(u+v)\ne0$ and the quotient has series $1+t$. All later
generators are in the ideal, so subtracting multiples of the
first two from them gives zero generators by an invertible
homogeneous triangular basis change. This is a finite operation
in every spin. Thus the contribution to $H^1(L_a,D)$ from the
one-ghost part of degree-zero $\delta$ cohomology has series
$$
 \frac{t^2}{1-t}(1+t)\frac{t^3}{1-t}.                        \tag{2}
$$
Here $t^2$ accounts for the two positive scalar jets and $1/(1-t)$
for overall differentiation. The corresponding two-ghost group
starts at $2+3+4=9$ in derivative degree.

Filtering by ghost count, the only remaining contribution in
total degree one is the kernel of $G$ on the one-partner
$\delta$ cohomology. Its only possible obstruction lands in that
two-ghost group. In particular it lifts automatically below
degree nine. We determine the kernel and construct explicit lifts
in all higher degrees.

## Classifying the one-partner terms

As in [the earlier symbol calculation](pure_bound.md#the-double-pole-kernel)
replace $p_i^{-1-b}$ by $x_i^b/b!$, and use $a$ ordered momentum
slots $z_j$, averaging over slots. A $B_k$ has symbol $z_j^k$.
Represent a partner $\psi_{i,k}$ in its slot by a marked letter
with symbol $z_j^k/q_i$ so that $\delta$ on an unmarked slot
uses, up to the common minus sign, the operators
$$
 D_{j,i}=\partial_{x_i}+\sum_{r\ge1}\frac{\phi_{i,r}}{r!}
                                         \partial_{z_j}^r.
$$
In this convention the tensor with one marked position has
coefficients $F_{j,i}$ covariant under permutations of all slots.
The overall normalization from averaging has no effect on the
following classification. The cycle equations and the two
components' curl are
$$
 D_{k,l}F_{j,i}=D_{j,i}F_{k,l}\quad (j\ne k),\qquad
 C_j=D_{j,1}F_{j,2}-D_{j,2}F_{j,1}.                            \tag{3}
$$
The equations follow by exchanging the two odd marks. All
operators commute. Thus the curl vanishes for boundaries, and
$D_{k,l}C_j=0$ for every $k\ne j$ on cycles.

We claim that curl detects these classes, and that they are
spanned by overall derivatives of
$$
 \frac{B^{a-1}}{p_1p_2}\,\psi_{i,b} W_i,                       \tag{4}
$$
where $W_i$ has two positive scalar jets of species $i$ and
one of the other species. To prove this, use the highest total
polynomial degree in $x_i,z_j$ with scalar coefficients held
fixed. The leading differential is
$d_{j,i}=\partial_{x_i}+\lambda_i\partial_{z_j}$ where
$\lambda_i=\phi_{i,1}$. For this paragraph $F,C$ denote the
leading coefficient tensors, with $C$ computed using $d$.
At fixed mark $j$, the equations $d_{k,l}C_j=0$ for other
positions imply that $C_j$ is a polynomial in
$$
 \zeta=z_j,\qquad Z=\sum_k z_k-\lambda_1x_1-\lambda_2x_2.
$$
Indeed the differences kill dependence on the individual free
slots, and the remaining two derivatives become translations
in $x_1,x_2$ at fixed $Z$. Moreover
$$
 C_j+C_k=(\partial_{z_j}-\partial_{z_k})
  \big(\lambda_1(F_{j,2}-F_{k,2})
                 -\lambda_2(F_{j,1}-F_{k,1})\big).
$$
With any three distinct slots this shows every $C_j$ lies in
the ideal $(\lambda_1,\lambda_2)$. This holds coefficientwise
in $\zeta,Z$, by setting $x_i=0$ and using a free slot for
$Z-\zeta$. Split the coefficients between the two generators of
the ideal and integrate in $\zeta$ at fixed $Z$. On functions of
$\zeta,Z$, $d_{j,i}=\lambda_i\partial_\zeta$ and all free-slot
operators vanish. This realizes the required leading curl by
derivatives of (4). Multiplication by $Z$ is exactly the
highest-degree action of $\partial$, including differentiation
of the two poles. The split respects the two flavour counts.
The full words (4) and their derivatives are $\delta$-cycles.

After subtraction suppose that the leading curl is zero.
Then all pairs of $d$ derivatives, including those in the same
slot, obey the compatibility equations. The expression inside
the parentheses in the last display is antisymmetric in $j,k$
and constant along their difference, so it too is zero.
After inverting $\lambda_1$, a basis of the derivative directions
is all $d_{j,1}$ together with $d_{1,2}$, and
$$
 d_{j,2}-d_{1,2}=(\lambda_2/\lambda_1)(d_{j,1}-d_{1,1}).
$$
The vanishing parentheses give exactly the corresponding relations
on $F$. The ordinary polynomial primitive in these independent
directions, at fixed $Z$, therefore solves
$d_{j,i}H=F_{j,i}$. Normalize it to zero along $x_1=x_2=0$,
$z_j=Z/a$ for every $j$. This fixes the primitive uniquely and
makes it symmetric in the slots. Repeating with $\lambda_2$
inverted gives the same answer in the common localization.
The two variables are relatively prime, so the primitive was
polynomial from the start. Its homogeneous part one degree
higher than $F$ suffices. These operations preserve the desired
grading by taking the corresponding homogeneous components.

Subtract its full $\delta$-boundary and descend in degree.
This proves spanning. If the original full curl vanished,
each leading step required only a boundary, proving injectivity.

## The five-variable quotient

Scale the charges to $(1,b)$, $b=v/u$. In the curl of (4) put
$X_1,X_2$ on the two scalar slots of the first species,
$Y_1,Y_2$ on the other two, with the same convention
$\phi_{i,r}\mapsto r X^{r-1}$ or $rY^{r-1}$, symmetrizing each
pair. Keep $\zeta$ on the marked slot. The new scalar from (3)
changes a power $\zeta^k$, when its variable is $X$, to
$$
 \sum_{r=1}^k r\binom kr X^{r-1}\zeta^{k-r}
                     =k(\zeta+X)^{k-1},
$$
and likewise for $Y$. The simple poles kill the $\partial_{x_i}$
term. A polynomial in the curl of degree $m$ has derivative
degree $m+4$. Derivatives of these expressions are independent
of the undifferentiated ones by the leading powers of $Z$
above. More precisely the full curl of a derivative is the
derivative of its curl, since $D_{j,i}$ intertwines $\partial$
on the two slots: the commutator of its positive derivative
terms with multiplication by $z_j$ cancels the shift of the
scalar coefficients, including the pole term. Thus zero relations
at a fixed derivative order are exactly the simple-pole curl
relations. One may also use injectivity of (3) before
differentiating a zero relation.

Dualize by differentiation at zero, using the same names for
the polynomial variables on the dual. Before symmetrizing,
the annihilator of polynomials in $\zeta+X_1$ and the three
other scalar variables is the ideal $(\zeta-X_1)$.
In the symmetric part an annihilator must satisfy this condition
for both $X_i$ and both $Y_i$. The four distinct linear factors
are relatively prime in pairs. Thus their product
$$
 M=\prod_i(\zeta-X_i)(\zeta-Y_i)
$$
generates the annihilator there. On the curl the positive gauge
actions, after multiplication by the respective factorials, are
dual to
$$
 h_j=\sum_i (X_i^j+bY_i^j)-(1+b)\zeta^j,\qquad j\ge1 .
$$
Indeed on an expression merged at $\zeta+X_i$ the scalar charge
$1$ and marked charge $-(1+b)$ combine into the original partner
charge $-b$. The other merger gives $-1$. This checks the
action on the spanning expressions, including the constant
partner jets which have zero curl. Overall derivatives commute
with the actions with ghosts included, and the leading $Z$
argument applies equally with any spectator ghosts.
Consequently the series of the kernel of $G$ on this row is
$t^4/(1-t)$ times the Hilbert series of the separately symmetric
ring on these five variables modulo $M,h_1,h_2,\ldots$.

Set $z=\zeta$, $w=Y_1+Y_2-z$ and $q=Y_1Y_2$.
The first two power sums give
$$
 X_1+X_2=z-bw,\qquad X_1X_2=b(b+1)w^2/2-bq .
$$
Each variable satisfies the common monic polynomial of degree
five with these five roots, so the power sums past degree five
follow from the preceding ones. Expanding the third power sum
gives
$$
 wq=(b+2)w^3/6+w^2 z/2 .
$$
Use this relation on the fourth and $M$. After division by nonzero
scalars their equations become
$$
 \begin{aligned}
 -12q^2+(b+1)(b+2)w^4+(2b+4)w^3z&=0,\\
 -12q^2+(b+1)(b+2)w^4+(b+5)w^3z&=0 .
 \end{aligned}
$$
Since $b\ne1$ these imply $w^3 z=0$ and
$q^2=(b+1)(b+2)w^4/12$. Computing $wq^2$ in the two orders
now gives $(b+2)(2b+1)w^5=0$. The fifth power sum is redundant
by substitution. Thus monomials remaining after reduction are
among
$$
 z^j,\quad w z^j,\quad w^2 z^j,\quad q z^j\quad (j\ge0),
 \qquad w^3,\quad w^4,\quad
 \big\{w^k:k\ge5\big\}\ \text{if }(b+2)(2b+1)=0.
$$
The rules decrease lexicographic order with $q>w>z$. They also
give independence. In the overlap of $wq$ and $q^2$ the difference
reduces to $(b+2)(2b+1)w^5/36$ up to sign, and all other
non-coprime overlaps reduce to multiples of $w^3z$ or, when
present, $w^5$. Hence the dimensions in degrees $m=0,1,2,3,4$
are $1,2,4,5,5$ and at every larger degree they are
$4+\mathbf1_{(b+2)(2b+1)=0}$.

## Constructing the lifts in all higher degrees

It remains to rule out a differential from this kernel to two
ghosts. By (2) only $m\ge5$ needs checking. Define the
degree-zero closed poles at count $a-1$
$$
 A_i=B^{a-1}W_i/(p_1p_2),\qquad
 W_0=\phi_{1,1}\phi_{2,1},\qquad
 W_1=b\phi_{1,2}\phi_{2,1}-\phi_{1,1}\phi_{2,2},
$$
now using $i=0,1$ to distinguish the two solutions.
Multiply them by derivatives of either of the ordinary cycles
$$
 M_1=\phi_1\psi_1,\qquad
 H=(\partial\phi_1)\psi_1+(\partial\phi_2)\psi_2-B c_1.
$$
Indeed $D((\partial\phi_i)\psi_i)=q_i c_1\phi_i\psi_i$ and
$D(Bc_1)=c_1\sum q_i\phi_i\psi_i$. The products with ordinary
polynomials are well-defined on the double-pole quotient.
Use derivative orders $m+2-i$ on $M_1$ and $m+1-i$ on $H$.

To check independence set $S=X_1+Y_1+\zeta$, $V=Y_1-bX_1$,
$W=bX_2-Y_2$ and average over the two permutations of each
species. Before averaging, the four curls span
$$
 S^m,\qquad V S^{m-1},\qquad W S^{m-1},\qquad WV S^{m-2}.
$$
For example a full scalar series at parameter $s$ on a simple
pole gives $s e^{sX_1}$ while its derivative gives
$(1+sX_1)e^{sX_1}$. In (3) the second scalar from the first
species' partner gives $s e^{sY_1}$, and the partner itself
$e^{s\zeta}$. Thus the $M_1$ curl has factor $-s^2e^{sS}$,
and the $H$ curl has
$s((1-b)+sV)e^{sS}/b$, with a common nonzero slot normalization.
The two choices of $A_i$ contribute respectively $1$ and $2W$.
After averaging, the coefficients of
$X_1^k X_2\zeta^{m-k-1}$ for $k=2,3$ isolate the last two
terms, with respective last-to-third ratios $-bk/(m-1)$.
The first two are distinguished by $\zeta^m$ and
$X_1\zeta^{m-1}$. This proves four independent lifts.

At $b=-2$ take full scalar series
$\phi_i(s)=\sum_{j\ge0}s^j\phi_{i,j}/j!$, including constant
terms. Then $P(s)=\phi_1(s)^2\phi_2(s)$ is gauge invariant.
A fifth lift is the coefficient of $s^{m+3}$ in
$$
 \frac{B^{a-1}P(s)\psi_{1,1}}{p_1p_2}
             +\frac{B^a P(s)c_1}{a p_1^2p_2}.
$$
In the first term $DB$ loses a pole, and
$D\psi_{1,1}=-c_1\psi_1$ is canceled by the first-species part
of $D B^a$ in the second term. The other species loses a pole.
The curl is a nonzero multiple of the average of
$(X_1+X_2+Y_1)^m$. It contains $X_1^2 X_2^{m-2}$ which occurs
in none of the first four. Exchanging the two species covers
$b=-1/2$ after common rescaling.

These lifts and all their derivatives cover the upper bound.
No differential can enter the one-partner row in total degree
one. Adding its series to (2) gives (1).

## Checks

The [replay](pure_three.py) checks the symbolic elimination over
$\mathbb Q(b)$ and the leading monomials at both exceptional ratios
and three other ratios. It also computes both consecutive classical
ranks directly on the ordinary-jet complex, with $30\,910$ columns
over all tests, including $(a,J)=(4,13)$ with dimensions $30$ for
$(1,2)$ and $31$ for $(1,-2)$. The [receipt](pure_three.json)
contains the two input dimensions and ranks in order $R=2,3$.

~~~sh
python3 -B pure_three.py | cmp - pure_three.json
~~~

The [two-loop continuation](pure_three_d2.md) bounds the next page.
An [independent check](../../../notes/reviews/2026-12-13-pure-three.md)
covers both arguments, including the two resonant charge ratios.
