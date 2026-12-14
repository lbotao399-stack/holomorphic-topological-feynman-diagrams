# Eight integrations on cores 52, 53 and 54

These three cores account for **247 placements and seven scalar
sums** in the [ordered split](fold.md). Each now has a
six-dimensional formula. Keep the five lengths and normalization
in the [adjacent rule](adjacent.md). The three exterior integrations
start with the [shared pair](adjacent7.md#a-shared-pair-in-two-stars).
The next two use a fixed elliptic curve on cores 52 and 54,
and a second split followed by the fixed-shape transport on core
53. This improves the dimension count without making a new rank
claim.

## Radicals left by the first split

In the two triangles let the conductance triples be $(a,b,z)$
and $(c,d,G-z)$ in the notation of the shared pair. Remove the
two stars and combine the shared entries to $G$. Write $V_0$
for the product of the four untouched lengths times the two
remaining internal pivots in this merged network. All changes
after this split will use rational absolute Jacobians on each
regular branch. In particular the original untouched lengths
are the reciprocals of their conductances, contributing the
inverse squares when using conductance variables.

Put $l=ab/(a+b)$ and $m=cd/(c+d)$. Up to rational multipliers,
the $z$ integral with measure $J V^{-15/2}$ in the shared-pair rule
is a sum of the following types, for $j=0,1$,
$$
  \sqrt{D_j},\qquad \sqrt Q\,\theta_j,
$$
$$
 \begin{aligned}
 Q&=V_0(a+b)(c+d),\\
 D_0&=V_0 ab\big(G(c+d)+cd\big),\\
 D_1&=V_0 cd\big(G(a+b)+ab\big),\\
 \theta_0&=\arctan\sqrt{l/(G+m)},&
 \theta_1&=\arctan\sqrt{(G+l)/m}.
 \end{aligned}                                                    \tag{1}
$$
Indeed (2) of that rule supplies the angles. Every rational
primitive multiplied by the square root of the quadratic there
uses its endpoint value, giving $D_j$ after the outside factor
$V_0^{-15/2}$. For either angle the square of the tangent divided
by $Q D_j$ is a rational square. Consequently differentiating
$\theta_j$ along **any** direction in the remaining parameters
gives a rational multiple of $1/\sqrt{Q D_j}$.

## Cores 52 and 54, two remaining centers

Here and below all vertex numbers start at zero. The two internal
vertices of the merged network are $U,V$, distinct from the
four terminals $r,l',p,q$. The edge $rl'$ is direct. There is
one further direct edge, $rq$ or $pq$. The other seven edges are
$Ur,Vl',Up,Vp,Uq,Vq,UV$.

| Core | $U,V$ | $r,l',p,q$ | Additional direct edge | $a,b,c,d,G$ in edge order |
|---:|---|---|---|---|
| 52 | 6, 5 | 9, 2, 4, 8 | $rq$ | $Ur,rq,UV,Vq,Uq$ |
| 54 | 5, 1 | 2, 9, 8, 3 | $pq$ | $Vq,UV,pq,Up,Uq$ |

Temporarily exclude the two direct edges. Eliminating $U,V$
gives conductances $s,R,t,L,I,S$ on pairs
$rl',rp,rq,l'p,l'q,pq$ respectively. Write $E$ for the direct
conductance at $rl'$ so its total is $E+s$. Let $F$ be the total
on the other direct pair. Thus the added conductance is $F-t$
on 52 and $F-S$ on 54. The six totals together are the fixed
terminal data.

Use a final coordinate $x$ equal to the conductance $Ur$ minus
$s+R+t$. This $x$ is local to the exterior chart. Put
$$
 \begin{aligned}
 P&=x+s+R+t,& N&=Sx-Rt, & X&=Lx-Rs,& Y&=Ix-st,\\
 M&=RI-Ss,& A&=Lt-Ss,& Z&=sP+Y,\\
 W&=LIx+Ss^2-s(RI+Lt)+(s+L+I)N,&
 B&=Is+It+Ss+st .
 \end{aligned}
$$
The seven conductances in the order above are
$$
 \boxed{\displaystyle
       P,\quad W/N,\quad PM/Y,\quad W/Y,\quad PA/X,\quad W/X,
                  \quad PWs/(XY).}                               \tag{2}
$$

**Inversion.** Let $K$ be the internal Laplacian block, $P'$ the
conductance $Vl'$ and $y=P'-s-L-I$. Define
$$
   C=\operatorname{diag}(P,P')K^{-1}\operatorname{diag}(P,P').
$$
By elimination its entries are $x,s,s,y$ in row order. The two
columns of conductances from the centers to $p,q$ are
$\operatorname{diag}(P,P')C^{-1}$ applied to $(R,L)$ and
$(t,I)$ respectively. Hence
$$
 S(xy-s^2)=LIx+Rty-s(RI+Lt),\qquad
 y=W/N-s-L-I,\qquad xy-s^2=XY/N.
$$
This gives (2), including the central conductance from $K$.
Conversely the positive entries of (2) and positive direct
conductances recover the response by the same equations.
Exclude zero denominators. Use the absolute determinant of the
derivative of (2) with respect to $x,s,R,t,L,I,S$, alongside
the four reciprocal derivatives and the inverse stars already
described. The two direct entries contribute translations. All
these factors are rational up to sign. The displayed inverse and
the nonzero [tests](adjacent8.json) justify the charts off
proper algebraic subsets. On each regular piece retain exactly
the positive domain.

### A quartic and two conics

Let $J=P+b$ on 52, $J=cY+PM$ on 54. This letter denotes an
affine factor in this paragraph. Taking the internal determinant
$P^2 W^2/(NXY)$ times the four untouched lengths gives
$$
       V_0=\frac{PY}{EMX}\quad\text{on 52},\qquad
       V_0=\frac{P}{EX}\quad\text{on 54}.
$$
From (1) and $AZ+sW=XB$ the radicals simplify as follows. The
table gives exact entries for $Q$ and factors for $D_0,D_1$ up
to rational squares in $x$.

| Core | $Q$ | $D_0$ up to squares | $D_1$ up to squares |
|---:|---|---|---|
| 52 | $PWZJ/(EMX^2)$ | $P bWB/(ME)$ | $P s(AJ+bX)/(ME)$ |
| 54 | $PWZJ/(EX^2Y^2)$ | $P s(AJ+cMX)/E$ | $P cMWB/E$ |

In particular $Q$ requires just the square root of a quartic.
Each $D_j$ requires a polynomial root of degree at most two,
even though the two $D_j$ need not rationalize together.

Fix the six terminal conductances. With scale included there
remain $x,s$ and one coordinate, $t$ on 52 or $S$ on 54.
Let $\alpha,\beta,\gamma,\delta$ be the four roots in $x$ of
$P,W,Z,J$ respectively. Trade the last coordinate for
$$
 k=\frac{(\delta-\alpha)(\gamma-\beta)}
         {(\delta-\beta)(\gamma-\alpha)} .
$$
Each root is a ratio of affine functions of the traded variable,
so clearing denominators gives degree at most four. At lengths
equal to the one-based edge numbers, the
[replay](adjacent8.py) verifies four distinct roots and nonzero
shape derivative on each core. Include the reciprocal absolute
derivative in this change. Retain every admissible algebraic
branch of the solution in $s$. Split the $s$ intervals at
critical values and changes of the $x$ domain, which is determined
by rational inequalities on each branch. At fixed $k$ use
$$
        u=\frac{(x-\alpha)(\gamma-\beta)}
                 {(x-\beta)(\gamma-\alpha)},\qquad
        Y_0^2=u(u-1)(u-k).
$$
This takes the quartic to a fixed cubic up to rational factors
in $u$ and algebraic factors in $s$. The two other roots remain
conic roots up to rational squares, by fractional linearity.

### Angle transport on the fixed cubic

Integrate in $x$ at fixed $s$. The terms $\sqrt{D_j}$ are
elementary by rationalization. For a term with $\theta_j$,
reduce its multiplier as a rational differential times $1/Y_0$.
Use [the cubic reduction](tenth.md#last-transport-and-checks)
to subtract derivatives of $Y_0$ times rational functions.
After integration by parts only a conic integral remains from
these derivatives, because
$Y_0\,\partial_u\theta_j$ is rational times $1/\sqrt{D_j}$.
In these statements rational multipliers in $u$ can have
algebraic coefficients in $s$.

The remaining integrals are of $\theta_j$ against
$$
  \frac{du}{Y_0},\quad\frac{u\,du}{Y_0},\quad
  \nu_b=\frac{Y_0(b)\,du}{(u-b)Y_0(u)} .
$$
Differentiate in $s$ at fixed $u$ along the chosen branch,
including both moving boundaries. Terms differentiating the angle
again require just a conic, since $(\partial_s\theta_j)/Y_0$
is rational times $1/\sqrt{D_j}$. For moving simple poles use
$$
 \partial_b\nu_b
 =d_u\left(\frac{-Y_0(u)}{(u-b)Y_0(b)}\right)
    +\frac{(u-b)\,du}{2Y_0(b)Y_0(u)} .
$$
Integrating the derivative by parts leaves only conic integrals
and boundaries as above. The other term uses the first two
angle integrals. Thus those first two have derivatives consisting
of algebraic terms and single logarithms. The normalized pole
integrals have derivatives using in addition the first two
integrals. Initial values at a regular point use a meromorphic
differential against the logarithmic expression of the angle
on a finite cover, of length at most two. It follows that the
last $s$ integration uses at most four successive meromorphic
differentials on algebraic curves. The remaining data are $k$
and the five independent ratios of terminal conductances.

## Core 53, a second split

The merged centers are 6 and 5. Here $a,b,c,d,G$ are on the
edges $69,89,64,84,68$ in that order, writing an edge by its
two endpoints. The four untouched lengths are on $25,29,45,56$.
Let $E$ be the conductance on $29$. Eliminate 5 to give
conductances $F,H,P-c$ on $24,26,46$ respectively, where
$0<c<P$. In particular the total on $46$ is $P$.
Put
$$
 \Sigma=a+G+P+H,\qquad Z=\frac{FH}{F+H},\qquad
 \Delta=(F+H)(P+Z-c).
$$
Now $V_0=\Sigma/(E\Delta)$ by the inverse star formula.
Use the same inverse star factor $\Delta^{-3}$ for the Jacobian
of the three lengths incident to 5 and $E^{-2}$ for the remaining
length.

In (1) the three square classes in $c$ are
$$
 \begin{aligned}
 Q&:\quad(P+Z-c)(c+d),\\
 D_0&:\quad(P+Z-c)(G(c+d)+cd),\\
 D_1&:\quad(P+Z-c)c .
 \end{aligned}
$$
Coefficients independent of $c$ are suppressed here. Each angle
uses only $\sqrt Q,\sqrt{D_j}$ and they share the factor
$P+Z-c$. Dividing both roots by this factor gives square roots
of affine functions in $1/(P+Z-c)$, hence a conic. Thus the
$c$ integration needs at most logarithmic words of length two
with algebraic letters, by partial fractions on this conic.

To choose the last exterior direction write
$$
      F=Z(1+r),\qquad H=Z(1+r)/r,\qquad r>0 .
$$
The Jacobian is $Z(1+r)^2/r^2$. Hold $a,b,d,G,P,Z$ fixed.
Then **both earlier integrations are constant in $r,E$ apart
from algebraic multipliers**. Indeed the endpoints for $z,c$
are fixed. Every dependence on $r,E$ in (1) or its rational
multipliers separates since the only new denominators in the
lengths and outside factors are $E$ and $\Delta$, with the
$c$ factor $P+Z-c$ fixed. This follows also by expanding the
original polynomial in the three lengths at 5 before either
integration.

In physical terminal order $2,4,8,9$ the six conductances in
lexicographic order are
$$
  (F+HP/\Sigma,\ HG/\Sigma,\ E+Ha/\Sigma,\
             d+PG/\Sigma,\ Pa/\Sigma,\ b+Ga/\Sigma).
$$
Trade $E$ for the [physical shape](adjacent7.md#setup) $L$.
Writing the entries above as $g_{ij}$ starting at zero, one has
$$
 \partial_E L=
 -\frac{g_{12}(F g_{23}+bHP/\Sigma)}
        {(g_{01}g_{23}-g_{03}g_{12})^2}.
$$
This is strictly negative where defined. Solve for $E$ and
include $1/|\partial_E L|$, retaining $E>0$.
The normalized five-length data are now rational in $r$ with
fixed shape. Use [the two transported moments](seven5.md#transport-in-the-second-exterior-direction)
for the last $r$ integration, again of length at most four.
The remaining coordinates are $a,b,d,P,Z,L$ at $G=1$.

## Measure and checks

In every case fix the scale by a conductance of degree $-1$
which is held constant in the integrations. Absolute Jacobians
are used on each branch. Finite-dimensional interpolation of
the original polynomial as in the [fixed-response rule](seven5.md#the-first-exterior-integral)
justifies coefficient integration. On 52 and 54 the normalized
five-length determinant is independent of the three additional
coordinates, so one can use the five-length formula outside their
integrations. On 53 it is independent only of $z,c$ and the
remaining variation in $r$ is the fixed-shape calculation.
All interchanges for the combined expressions follow from
absolute convergence. At singular endpoints use the
[common cutoff rule](tenth.md#last-transport-and-checks)
including the motion of the truncated endpoints. The derivatives
are taken first at fixed cutoff distance, then their constant
terms retained after conversion back to a common physical
variable. Split at isolated collisions and merge identical
algebraic letters.

The [replay](adjacent8.py) checks the rational inverse, all six
square classes, the two quartic shape derivatives, and the
last Jacobian and shape identity on core 53. See the
[receipt](adjacent8.json).

~~~sh
python3 -B adjacent8.py | cmp - adjacent8.json
~~~
