# A tenth integration from three stars in a cycle

The three [ordered sums](fold.md) on core **51** have
**four-dimensional formulas**. Here all three residual stars
can be exchanged for triangles. Their overlapping conductances
give three independent splits on intervals. Two integrations
produce conics with moving poles. Crucially, at every such
pole the square root in the *next* variable still reduces to
the square root of a polynomial of degree at most two. This
permits two further integrations on the response fiber.

## The network and its measure

Delete vertices $3,4,5$ of the first triangle and their incident
edges. Index terminals $6,7,8$ by $1,2,3$. Each of the remaining
centres $2,0,1$ joins vertex $9$ and a pair of terminals,
respectively $12,23,13$. Use the [star exchange](parallel.md#scale-at-fixed-terminal-response)
on each. For the pair $ij$ let $e_{ij}=e_{ji}$ be the
conductance between the two terminals and $a_{ij},a_{ji}$
the two conductances from $i,j$ to $9$ supplied by that star.
Write $D(u)=u_1u_2+u_1u_3+u_2u_3$ and
$\Delta_{ij}=D(a_{ij},a_{ji},e_{ij})$. The three lengths in
the order of neighbours $i,j,9$ are
$(a_{ji},a_{ij},e_{ij})/\Delta_{ij}$.

Merge parallel edges and eliminate $9$. With $\{i,j,k\}=\{1,2,3\}$
the merged spokes and final terminal conductances are
$$
  t_i=a_{ij}+a_{ik},\qquad T=t_1+t_2+t_3,\qquad
  G_{ij}=e_{ij}+t_i t_j/T .
$$
The [response arms](fiber.md#the-second-star) are
$(G_{23},G_{13},G_{12})/D(G)$. Fix $G_{12}=1$ for scale,
with unit absolute radial factor because conductances scale
inversely with lengths. At fixed $G$ use $t_i>0$ subject to
$e_{ij}=G_{ij}-t_i t_j/T>0$ for all three pairs.

Put $b_i=t_i+e_{ij}+e_{ik}$ and
$$
        x=\frac{a_{21}+e_{12}}{b_2},\qquad
        y=\frac{a_{12}+e_{12}}{b_1},\qquad
        z=\frac{a_{31}+e_{13}}{b_3}.
$$
Each indicated $a_{ij}$ varies independently in $(0,t_i)$,
so the three intervals are explicit. Define
$$
 d=\frac{e_{12}^2}{b_1 b_2},\qquad
 f=\frac{e_{23}^2}{b_2 b_3},\qquad
 g=\frac{e_{13}^2}{b_1 b_3}.
$$
Then the three normalized star determinants are
$$
 A=\frac{\Delta_{12}}{b_1 b_2}=xy-d,\quad
 L=\frac{\Delta_{23}}{b_2 b_3}=(1-x)(1-z)-f,\quad
 B=\frac{\Delta_{13}}{b_1 b_3}=z(1-y)-g.
$$
All are positive in the open box.

As in the [parallel network](parallel.md#scale-at-fixed-terminal-response),
the star exchanges supply $\prod_{i<j}\Delta_{ij}^{-1}$
to the cycle determinant, then the pivot $T$ and the final
tree polynomial $D(G)$ give the remaining factors.
Each star Jacobian is $\Delta_{ij}^{-3}$. The shift from
$e$ to $G$ at fixed $t$ has unit Jacobian, and passing from
the six $a_{ij}$ to the three $t_i$ and three splits supplies
$b_1 b_2 b_3$ in the new measure. Thus for the nine remaining
edges the cycle determinant $U_0$ and the coefficient of
$U_0^{-15/2}$ times their measure in the new coordinates are
$$
 U_0=\frac{T D(G)}{\Delta_{12}\Delta_{23}\Delta_{13}},
 \qquad
 \boxed{\displaystyle
   \frac{(b_1 b_2 b_3)^{10}(ALB)^{9/2}}{(T D(G))^{15/2}}.}
$$
Use radial contraction as above. Besides this coefficient,
the [fixed-response calculation](fiber.md#the-two-primitives)
requires polynomial factors in lengths. For the three splits
we thus have rational functions divided by $\sqrt{ALB}$,
with split-dependent poles only along $A,L,B=0$.

## A conic transport rule

Here is the elementary reduction used twice below. For an
integration coordinate $r$ let $P_i$ be polynomials of degree
at most two in $r$ with algebraic coefficients in the exterior
parameters. Remove square factors, redefining the rational
multipliers accordingly. Suppose a finite ordered list of
functions $F_i$ has total differentials
$$
    dF_i=\sqrt{P_i}\sum_{j<i}\omega_{ij}\frac{F_j}{\sqrt{P_j}},
    \tag{1}
$$
where $\omega_{ij}$ are one-forms rational in $r$ over the
algebraic data. Constant functions may occur with different
polynomials. Consider
$$
                   \int R(r)\frac{F_i}{\sqrt{P_i}}\,dr
$$
over algebraic limits with $R$ rational in $r$.
Reduce $R/\sqrt{P_i}$ by subtracting derivatives of
$\sqrt{P_i}\,Q$ with $Q$ rational. Equivalently subtract
$P_i Q'+P_i' Q/2$ from $R$. At a simple root of $P_i$
this removes a pole of order $n\ge1$ using $Q=(r-p)^{-n}$
with multiplier $(1/2-n)P_i'(p)$. Elsewhere the multiplier
for order $n+1$ is $-nP_i(p)$. At infinity $Q=r^n$
has leading multiplier $(n+\deg(P_i)/2)$ times the leading
coefficient, in degree $n+\deg(P_i)-1$. These steps leave
only simple poles away from branch points and, in degree two,
a constant numerator. Integrate derivative terms by parts.
By (1) each new integral has lower index.

For $P=P_i$ the remaining normalized kernels are
$$
 h_p(r)=\frac{\sqrt{P(p)}}{(r-p)\sqrt{P(r)}},\qquad
 h_\infty(r)=\frac{\sqrt{[r^2]P}}{\sqrt{P(r)}}
          \quad(\deg P=2).
$$
Here $[r^2]P$ denotes the coefficient of $r^2$. For any
exterior derivative $\partial$, interpolate a polynomial $V$
of degree at most two taking the velocities of the two roots
of $P$ and of $p$ at these three points. A point at infinity
requires $V$ affine, including the missing second root in
degree one. For constant $P$ and finite $p$ take $V=\partial p$.
One has
$$
             \partial h_p+\partial_r(Vh_p)=0.
$$
For example, for two finite roots $u,v$ and a finite $p$,
twice the logarithmic derivative along $\partial+V\partial_r$
is
$$
 \sum_{w=u,v}
 \left(\frac{V(p)-V(w)}{p-w}
            -\frac{V(r)-V(w)}{r-w}\right)
    -2\frac{V(r)-V(p)}{r-p}=-2V'(r).
$$
The affine cases follow by the same cancellation.
For endpoints $l,b$ the derivative of the normalized integral is
$$
 \partial\!\int_l^b h_p F_i\,dr
 =\big[(\partial r-V(r))h_p(r)F_i(r)\big]_{l}^{b}
   +\int_l^b h_p(\partial+V\partial_r)F_i\,dr ,
 \tag{2}
$$
where $\partial r$ in the bracket is the endpoint velocity.
The last integral again has lower index. This gives a triangular
system with initial values at one regular setting. Each integration
adds at most one successive meromorphic differential to the
longest chain in (1), when only one exterior variable moves.
For several exterior parameters we need to track the radicals
of the resulting coefficients. We do that explicitly for $r=x$.

## First split and pole list

Integrate $y$ first. Put $X=xz-dz-gx=zA+xB$ and take
$$
 v=\sqrt{\frac{zA}{xB}},\qquad
 y=\frac{d/x+(1-g/z)v^2}{1+v^2},\qquad
 \frac{dy}{\sqrt{AB}}=\frac{2\,dv}{\sqrt{xz}(1+v^2)} .
$$
Indeed $A=Xv^2/(z(1+v^2))$, $B=X/(x(1+v^2))$.
The resulting rational differential in $v$ is even and
has poles only at zero, infinity and $\pm i$. As in the
[interior cut](parallel.md#one-interior-cut), its primitive
is an odd rational function plus a multiple of $\arctan v$.
At each endpoint $y$ this gives the two types
$$
    \frac{R_0}{\sqrt{C_0}},\qquad
    \frac{R_1\theta}{\sqrt{C_1}},\qquad
    C_0=ABL,\quad C_1=xzL,\quad
    \theta=\arctan\sqrt{\frac{zA}{xB}} .
$$
As functions of $x$, the rational multipliers $R_0,R_1$
have possible finite poles at $x=0,L=0,X=0$, with $A=0$
possible **only** for $R_0$. Indeed the angle coefficient
comes from the rational differential before evaluation at
the endpoints and depends on the split variables only through
rational operations with denominators $x,z,L,X$. At an endpoint
the odd rational function is $v$ times a rational function of
$v^2$ with poles only at $0,-1,\infty$, giving the stated
additional possibility.

With $\mathrm d$ the total differential, including endpoint
motion, one has
$$
 \mathrm d\theta=\frac{\sqrt{C_1}}{\sqrt{C_0}}\,
              \frac{AB}{2X}\,\mathrm d\log\frac{zA}{xB}.
 \tag{3}
$$
Thus (1) holds in $x$. Both $C_i$ are quadratic in $x$.
The affine roots of $A,L$ are rational in $z$. The reductions
for $C_1$ introduce no new poles away from its branch points.
The derivative (3) introduces at most the same poles and
$A=0$ for $C_0$. In particular the only normalized poles for
$C_0$ are among $0,p,\infty$, and for $C_1$ among $p,\infty$,
where
$$
             p=\frac{dz}{z-g},\qquad
             J=(1-z-f)(z-g)-dz(1-z).
$$
Here $dz$ in $p$ and $J$ means the product of $d$ and $z$.

## Why the third split is still conic

For an endpoint $c$ of the $x$ interval, let $L_c=L(c,z)$.
Associate the following new polynomials $P$ in $z$ to the
endpoint functions and normalized integrals produced by the
$x$ calculation. In the table $\int$ means the full $x$
interval, with the indicated $C_i$ used in $h_p$.

| Function | $P$ |
|---|---|
| $1$ at endpoint $c$ | $B L_c$ |
| $\theta(c)$ | $z L_c$ |
| $\int h_0\,dx$ for $C_0$ | $B(1-z-f)$ |
| $\int h_\infty\,dx$ for $C_0$ | $B(1-z)$ |
| $\int h_p\,dx$ for $C_0$ | $J$ |
| $\int h_\infty\theta\,dx$ for $C_1$ | $z(1-z)$ |
| $\int h_p\theta\,dx$ for $C_1$ | $J$ |

All polynomials have degree at most two. The last column records
the radical **up to squares** of rational functions of $z$
and scalar factors algebraic in exterior data. To verify it, at
the endpoints $A(c)$ and $c$ are independent of $z$. At zero
$C_0(0)=-dB(1-z-f)$. The leading coefficients are
$-yB(1-z)$ and $-z(1-z)$. At the only moving pole one has
$$
              C_0(p)=-\frac{dJB^2}{(z-g)^2},\qquad
              C_1(p)=\frac{dJz^2}{(z-g)^2}.
$$
These identities remove the potential fourth-degree radicals.

The entire $x$ integral is a sum of rational multiples of the
functions in the table divided by their associated $\sqrt P$.
For exact terms this follows from the endpoint factor
$\sqrt{C_i(c)}$. For simple poles it follows by dividing by
the normalizing numerator of $h$. Moreover, (1) holds again
in $z$ with these new polynomials. For $\theta(c)$ use (3).
For normalized integrals use (2). The endpoint terms have
precisely the ratio of the normalized pole radical to the
endpoint radical. For the integral term of (2) with $C_1$,
equation (3) cancels $\sqrt{C_1}$ and leaves the normalized
pole radical times an integral of type $C_0$. That integral
reduces as before. The coefficients of $V$ are rational in
$z$ since all $x$ roots and poles used in the interpolation
are rational in $z$. Hence the order in the table is triangular,
with longest differential chain two.

At the persistent corner $A(c)=0$ the endpoint $\theta(c)$
vanishes. In exact primitives the powers from $\sqrt{C_0}$
or from $\theta$ there are half-integral nonintegral, so these
endpoint products have zero constant term. For the normalized
$C_0$ integral the endpoint velocity agrees with $V(c)$ at the
root and the endpoint contribution vanishes. This justifies
omitting the corresponding rows when a vanishing factor would
otherwise have been divided out.

## Last two integrations

Integrate $z$ by the conic rule (1)–(2) with the table. Vary
$t_1$ at fixed $t_2,t_3,G$. Any new roots or poles needed to
apply the rule in $z$ are algebraic in $t_1$. Thus the result
uses at most three successive meromorphic differentials on a
finite algebraic cover in $t_1$. Including the $t_1$ integral,
with the factor $(T D(G))^{-15/2}$ and all remaining coefficients,
gives at most **four**. Take every interval with $t_1>0$
satisfying the three $e_{ij}>0$ constraints. The four remaining
variables are $t_2,t_3,G_{13},G_{23}$.

Use the [common endpoint prescription](ninth.md#paths-convergence-and-checks)
on each regular interval, taking constant terms in the same
coordinate after combining primitives. The same rule applies to
(2) on truncations of the interval. At persistent singularities
the endpoint terms use the local algebraic and logarithmic series
of lower functions in (1). These are obtained recursively by
integration of meromorphic differentials on a finite cover.
At a moving cutoff their constant terms again have triangular
derivatives by (1), evaluated at that cutoff and then expanded.
Only finitely many lower series coefficients are needed because
each pole has finite order. The positive variable changes and
absolute convergence guarantee cancellation of divergent terms
in combined limits for almost every remaining setting. As in
the response calculation one may interpolate in the six original
triangle lengths with their common normalized denominator removed
before using the [six-length formula](six_lengths.md) with its
[residue cancellation](periods.md#which-logarithms-survive).

The [replay](three_stars.py) recomputes the nine-edge response
and determinant from the one-based lengths, checks the conic
substitution, all six derivative directions of (3), the pole
radicals and the normalized transport.

~~~sh
python3 -B three_stars.py | cmp - three_stars.json
~~~
