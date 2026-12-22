# A discriminant coordinate for the fourth obstruction on mixed pencils

Use the [mixed slice](../SLICE.md), the [top metric projection](../TRANSPORT.md#the-remaining-dimension-over-the-rationals) and the ordinary degree and weights of the [first-jet filtration](../README.md#the-filtration). Work over the rationals at $d=17$, principal weight $25$, $h=b+j=2$, $M=9$. In a denominator $a,b,c$ denote the quadratic coefficients of $H$, as in the slice. Write its cubic part as

$$
 P=A y^3+B y^2t+C yt^2+D t^3,\qquad
 (A,B,C,D)=(h_{3,0},h_{2,1},h_{1,2},h_{0,3}).
$$

The one-dimensional [supported group on the mixed orbit](../TRANSFER.md) has the following generator **in the top metric quotient**:

$$
 H_{0,1}^*\,
 \frac{\left(B^2 C^2-4AC^3-4B^3D-27A^2D^2+18ABCD\right)^2}{abc}
 = H_{0,1}^*\,\frac{\operatorname{Disc}(P)^2}{abc}.
$$

Here $H_{0,1}^*$ is the exterior coordinate of the horizontal Hamiltonian $R^2/2$. In the projection the coefficient of all five ideal ghosts is paired by the determinant times the inverse metric on two-forms. In particular $(dy\wedge dt)^2$ pairs to one. We give an explicit linear test on a closed projected cochain. The [supported crossing calculation](CROSSING.md) proves that restriction across the unmixed rank-two orbit has rank one on the action page at this weight.

## Removing the shear component

Let $K$ be the number of scalar exterior ghosts including $S,V$. It is $0,1,2$ in degrees $16,17,18$ of the top metric quotient. By the [character equations](../TRANSPORT.md#characters-and-coefficient-matrices) the metric root has $(X,Z)=(0,-6)$. After extracting $1/(abc)$ the required weights are $(10,11)$. The reflection condition holds on the metric row. Put $v=3X/2+Z$ as there. The following are the contributions to $v-2M$ from the [mixed weights](../TWO-MIXED.md):

| Letter | $M$ | $v-2M$ |
|---|---:|---:|
| $B_{l,m}$, $l+m\ge3$ | $l+m-2$ | $1$ |
| extra inverse quadratic | $0$ | $-1$ |
| $H_{p,q}$ | $p+2q-1$ | $1-p-q$ |
| $T_{r,l}$ including $S=T_{0,1}$ | $2r+l-1$ | $-r$ |
| $V_p$ including $V=V_1$ | $p-1$ | $-p$ |

The target is $15+11-18=8$. All ghost entries are nonpositive, so at least eight positive potential factors occur. There are at most nine. At total ghost cost zero the three possible factor lists are seven cubics and a quartic, nine cubics and one extra pole, or nine cubics alone. The last requires $V$. At cost one there must be eight cubics, no extra pole, and the positive ghost must be $H_{0,1}$ or $T_{0,2}$. At $K=2$ the other ghost is always $S$.

For a coefficient of $y^lt^m$ use charge $m-l$, with opposite sign on inverse factors. On a coefficient of degree $k$ and $t$ exponent $i$ the shear $S$ acts by replacing $i$ by $i+1$ with multiplier $-(i+1)$, omitting $i=k$. This follows from $\delta_S H=-yH_t$. On the extra poles indexed by $a,b,c$ it sends the $c$ pole to twice the $b$ pole, the $b$ pole to the $a$ pole, and the $a$ pole to zero. These rules follow from $\delta_S(a,b,c)=(-b,-2c,0)$ by differentiating the entire Laurent monomial. They raise charge by two. The $X=10$ equation gives the charges in this table. In each row the right space adds $S^*$ to the ghost list.

| Ghosts before adding $S^*$ | Factors | Charges | Dimensions | Rank of $S$ |
|---|---|---|---|---:|
| none | seven cubics, one quartic | $-1,1$ | $49,49$ | 49 |
| none | nine cubics, one extra pole | $-1,1$ | $45,45$ | 45 |
| $H_{0,1}$ | eight cubics | $0,2$ | $13,12$ | 12 |
| $T_{0,2}$ | eight cubics | $2,4$ | $12,12$ | 12 |
| $V$ | nine cubics | $-3,-1$ | $15,15$ | 15 |

The multiplicities can be read by choosing nondecreasing lists of cubic exponents in $\{0,1,2,3\}$. All the ranks follow also from the weight strings of $\mathfrak{sl}_2$ on binary forms and their duals. The raising map is injective from a negative charge and surjective to a positive charge. In particular the first two rows give an isomorphism of dimension $49+45=94$.

For a closed one-ghost cochain $F$ subtract the boundary of the unique zero-ghost cochain $f$ satisfying $S f=F(S)$. Call the result $G$. For any other ghost $X$, closure gives

$$
 S G(X)=G([S,X]),\qquad G(S)=0.
$$

The brackets with $S$ have zero horizontal Hamiltonian by the [lift bracket](../SLICE.md#the-scalar-lifts). Also $[S,T_{0,2}]=0$ since their vertical Hamiltonians are $-y^2/2,-y^3/3$. Thus $G(T_{0,2})=0$. The bracket $[S,V]$ has only vertical terms, with the ideal part omitted. Its possible $S,T$ components already evaluate to zero. Hence $G(V)=0$. The remaining condition is $S G(H_{0,1})=0$. Conversely these equations suffice since every two-ghost target contains $S$. The kernel at charge zero has dimension $13-12=1$.

On $(A,B,C,D)$ the shear gives $(-B,-2C,-3D,0)$. Applied to the five terms of the discriminant it gives respectively

$$
 -4BC^3-6B^2CD,\quad
 4BC^3+36AC^2D,\quad
 24B^2CD,\quad 54ABD^2,\quad
 -18B^2CD-36AC^2D-54ABD^2.
$$

Their sum is zero. The square has $B^4 C^4$ coefficient one, so spans the kernel. No nonzero cochain in this gauge is a boundary, by injectivity in the first two rows. This gives a direct calculation of the top quotient. Passing from the quotient to the supported group uses the kernel and higher-arrow arguments of [TRANSPORT](../TRANSPORT.md) and [TRANSFER](../TRANSFER.md).

## Extracting the coordinate

In the mixed lift for $H_{0,1}$ one has $U=-y^2t$ and

$$
 \delta H=-y(zy+H)+(z+H_y)y^2-2ytH_t
          =-yH+y^2H_y-2ytH_t.
$$

On a quartic coefficient of $t$ exponent $i$ this gives the cubic of the same exponent with multiplier $2-3i$, interpreted as zero for $i=4$. On a cubic it gives the quadratic of the same exponent with multiplier $1-3i$, interpreted as zero for $i=3$. Quadratics act only by canceling the matching extra pole. The action on the quadratic parameters themselves is zero. Consequently the coordinate is

$$
 [B^4C^4]\;abc\left(F(H_{0,1})-\delta_{H_{0,1}} S^{-1} F(S)\right).
$$

Multiplication by $abc$ here means reading the coefficient of $a^{-1}b^{-1}c^{-1}$ before passing to the Laurent quotient. The inverse is only on the two indicated finite spaces. The test accepts the projected $S$ and $H_{0,1}$ rows, with the scalar ghost placed first. It assumes closure of the complete projected cochain. It cannot check the omitted rows.

Run `python3 -IB discriminant.py | cmp - discriminant.log`. The replay uses exact fractions, checks the five ranks and annihilation of all 94 boundary columns by the test, and returns one on the displayed representative. The callable `detect` uses the ordinary monomial coefficients specified at the top of the script.

## Crossing in the projected complex

Use the [adapted frame](../CROSSING.md#adapted-frames) before fixing $l=(1,0)$. Here $H$ includes $z(l_y y+l_t t)$ and $P$ is its pure $w=(y,t)$ cubic at $z=0$. First evaluate the angular coefficients at zero on Koszul cycles. Keep the coefficient of all four doublets, contract by $E=-H_t\partial_y+H_y\partial_t$ and pair the two horizontal forms by the top metric. Set terms with translations or with a $dz$ form to zero in this projection.

This projection intertwines the action differentials up to the sign of contraction. For the exterior variables the argument is the [insertion calculation](../CROSSING.md#projection-at-the-last-possible-weight). In particular the doublet bracket contributes a second insertion of $E$, which vanishes. Transport has image containing a $dz$ factor. On horizontal forms modulo $dz$ the doublet and $E$ matrices preserve the horizontal Hessian, the linear vertical shears $z\partial_w$ act trivially, and positive vector fields have zero linear part. The scalar parameter actions preserve the quadratic coefficients in this frame. These facts make the metric pairing equivariant. This checks the additional coefficient terms at $h=2$.

The target of this projection in degree seventeen has **exactly one invariant cochain**. Indeed there are $2M+d-33+2h=6$ vector ghosts at $j=0$, hence one after the five insertions. The pair $(dy\wedge dt)^2$ has $(X,Z)=(0,0)$ in the adapted weights of [CROSSING](../CROSSING.md#weights-and-the-angular-variables). The metric pairing gives the same weights on all other inputs by complementary minors. Use the shifted doublet count $i=6$ there. With $n_H,n_T$ the counts of remaining horizontal and vertical tests, $n_B$ the potential count including $l$, and $r$ total pole order, the equations become

$$
 n_H+n_T=1,\qquad \sum p=-1+n_H,\qquad
 r=n_B-\sum_H q-4\ge3.
$$

Thus $n_H=1$ and every $z$ exponent is zero. The ghost is $H_{0,q}$ with $q\ge1$. Each potential costs at least one, giving

$$
 7+q\le n_B\le 9-(2q-1)=10-2q.
$$

It follows that $q=1$, $r=3$, with exactly eight pure cubics. The invariant line is the charge-zero shear kernel just calculated. The simultaneous reflection preserves the square, and the metric row has the required reflection sign. At degree sixteen the projected scalar has no ghost and $\sum p=-1$, so there are no incoming projected boundaries.

The [supported lift](CROSSING.md) gives a preimage before this projection, with all translation transport and angular support conditions imposed on the action page. The calculation does not establish survival of that preimage under higher arrows on the unmixed frame, extension across all pencils, survival after lowering $h$, or a nonzero value of the physical fourth residual.
