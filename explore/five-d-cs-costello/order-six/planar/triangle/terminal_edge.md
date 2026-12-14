# Terminal star meeting one exterior corner

The [rectangle calculation](terminal_pair.md) evaluates the
seven integrations on a common slice and leaves two parameters
after iterated integration for each physical weight.

The placements $(22,5),(37,4),(49,6)$ in the [marked sign
calculation](marked_four.md) have both signs before integration.
On **each placement separately** the complete periods for the
unit insertion and $S_2$ are strictly positive. More precisely,
the sign is strict after two of the eleven integrations at
every interior choice of the other nine coordinates in the
chart below. We give algebraic evaluations of these two
integrations, and further reductions to four variables by elementary functions
and three variables by integrals on curves of genus at most one.
The magnitudes of the complete periods remain open.

## A current shift

Use the [octahedron chart](terminal31.md#a-rational-chart-with-rectangular-ranges)
with corners $A,B,C$ numbered $0,1,2$, mark $R=3$ and the
other interiors $Q,U,V$ numbered $4,5,6$. This time the star
at $R$ is inserted in $B,V,Q$. Cycling the corner labels and
renumbering gives the three stated disks. In the deleted graph
impose the normalization
$$
             G\begin{pmatrix}1-\eta\\0\\\eta\end{pmatrix}
                   =\begin{pmatrix}1\\a\\b\end{pmatrix}
$$
where $G$ is its grounded inverse and $\eta$ is the fraction
of the interior link weights on $V$ in [the deletion
chart](root_scale.md#removing-the-marked-vertex). Order the
values on $Q,V$ by requiring $b<1$. Interchanging $Q,V$ and
$A,C$ gives the other half with the same signed integral by
the reflection rule in the octahedron chart. The order tie
is null, and $0<a<1$ follows from harmonicity at $U$.

Keep $y,s,\lambda,u,v,z,x,t$ and the quantities
$$
 h=\frac{y}{1+y},\qquad
 l=1-h,\qquad p=\frac{a(1+y)}{1+ay},\qquad q=\frac{b(1+y)}{1+by},
 \qquad r=\frac{a(1-b)}{b(1-a)} .
$$
Now $a,b$ are independent, $0<t<\min(1,1/r)$ and $y>0$.
The other six parameters are independent in $(0,1)$. Put
$$
 \alpha=(1-x)rt,\quad \beta=xt,\quad \tau=1-\alpha-\beta,\quad
 d=1-b,\quad L=\frac{\lambda(1-x)}{1-\beta},\quad M=L\beta.
$$
Use the old deleted weights, except subtract $\eta/d$ from
$d_{QV}$. Use link weights $y(1-\eta)$ at $Q$, $y\eta$ at
$V$ and $y(1-s)/s$ at $B$. The only new range is
$$
  0<\eta<\frac{\lambda(1-x)(1-rt)}{\tau}<L .                  \tag{1}
$$
In fact the shift changes the three entries of the old
source by $(-\eta,0,\eta)$, leaving the weighted sum of the
exterior totals equal to one. Conversely restore the subtracted
edge weight to obtain the old source, with the two possible
orders of $a,b$. In either order the positive range of $d_{UV}$
is exactly the indicated range of $t$, since the two weights
to $Q$ have factors $1-t,1-rt$, respectively, after clearing
positive denominators. Bound (1) is the additional positivity
of the shifted $QV$ edge. The last inequality uses
$\tau-(1-rt)(1-xt)=rxt(1-t)>0$.

Use the old $I,J,Z,Y,U_0,V_0$ as in (2) of
[the two-corner chart](terminal31.md). Put
$$
 \rho=d+b/L,\quad D=1-\eta\rho,\quad P=1-\eta d,\qquad
 \chi=\eta(Y-V_0)/D.
$$
Both $D,P$ are positive since $\eta<L<1$.
Define
$$
 J'=J-\frac{b\chi}{\lambda(1-x)},\quad
 Y'=Y+d\chi,\quad U'=(1-\alpha)I+\alpha J',
 \quad V'=\beta I+(1-\beta)J' .
$$
In particular $\chi=\eta(Y'-V')$. The actual positions are
$$
 Y_R=sY+(1-s)B,\qquad Y_Q=lY'+hY_R,\qquad
 Y_U=pY_Q+(1-p)U',\qquad Y_V=qY_Q+(1-q)V'.                     \tag{2}
$$
To verify this, let $G_0$ be the inverse before shifting and
$z_*=G_0(e_Q-e_V)$. The rank-one inverse formula gives
$G=G_0+\eta z_*z_*^{\mathsf T}/(d D)$, since
$(e_Q-e_V)^{\mathsf T}z_*=d\rho$.
The difference of the unshifted deleted positions is $d(Y-V_0)$,
so their matrix changes by $z_*\chi^{\mathsf T}$. The three
entries of $z_*$ are
$$
 d,\qquad ad-\frac{a(1-b)t}{\lambda},\qquad
 bd-\frac{b(1-b)}L.
$$
This follows from the [inverse factorization](terminal31.md#curvature-on-the-fixed-position-fibre)
before adding root multipliers. It gives (2) by the deletion
rule.

## Fixed-position calculation

Write $W=Y_R$ and denote its total share at $Q,V$ in the
actual triangle $BQV$ by $s_0$. Let $\Gamma$ be the fraction
of this share at $V$. These are fixed on the position fibre.
Put
$$
 \sigma=1-\Gamma(1-q),\quad g_0=\Gamma/\sigma,\quad
 \bar d=1/(s_0\sigma)-h,\quad E_0=1-\eta hd .
$$
From the actual spokes,
$$
 \Gamma=\frac{\eta l}{(1-hq)E_0},\quad
 1-\Gamma=\frac{1-\eta}{E_0},\quad
 \sigma=P/E_0,\qquad \bar d=l/(sP).
$$
Use subscripts $A,B,C$ on positions for barycentric entries.
Define
$$
 \xi=\frac{Y_{U,B}-pY_{Q,B}}{Y_{V,B}-qY_{Q,B}}
     =\frac{1-p}{1-q}\frac\alpha{1-\beta},\quad
 j=\frac{Y_{Q,B}}{Y_{V,B}-qY_{Q,B}},\quad
 \omega=dp-\xi\,dq .
$$
Thus $d\xi=-j\omega$ on the fibre. Here and below work first
where the displayed denominators do not vanish. Set
$c=(1,p,q)^{\mathsf T}$ and use the determinant-one frame
$$
 E=\left(c,\ e_U,\ (0,\xi,1)^{\mathsf T}-g_0 c\right).
$$
The inverse $S$ of the original nonroot minor is
$E\operatorname{diag}(A_*,B_*,C_*)E^{\mathsf T}$ with
$$
 A_*=l^2/P,\qquad
 B_*=\frac{l q(1-p)^2}{(1-q)M}\frac{\alpha\tau}{(1-\beta)^2},
 \qquad C_*=\frac{l q(1-q)P}{L D}.
$$
Indeed divide the rows and columns of the just-computed $G$
by $1+y,1+ay,1+by$, respectively. The result follows by
multiplying by the inverse frame with rows
$((1-\Gamma)/\sigma,0,g_0),(-p+\xi q,1,-\xi),(-q,0,1)$.

Use (3) of [the curvature formula](terminal31.md#curvature-on-the-fixed-position-fibre)
with $g=y/s$. Here
$$
 E^{-1}dH=(dh+h g_0dq,h\omega,h\,dq)^{\mathsf T},\qquad
 E^{-1}dS E^{-\mathsf T}=
 \begin{pmatrix}
 dA_*+2A_*g_0dq&A_*\omega&A_*dq\\
 A_*\omega&dB_*&-C_*(j+g_0)\omega\\
 A_*dq&-C_*(j+g_0)\omega&dC_*-2C_*g_0dq
 \end{pmatrix}.
$$
These identities follow by differentiating $c$ and the last
frame column. Multiplying the latter matrix on both sides
of the inverse diagonal in the skew product, then wedging
with the three entries of $E^{-1}dH$, gives the scalar of the
parenthesis in that formula, in $dh\wedge dp\wedge dq$ order:
$$
 \frac{h^2}g+A_*+hA_*\partial_h\log\frac{A_*^2}{B_*C_*}
 +C_*(j+g_0)\left[
  (\partial_q+\xi\partial_p-hg_0\partial_h)\log\frac{B_*}{C_*}
                  +2g_0\right].                              \tag{3}
$$

For the derivatives use the two absent exterior edges.
Write $F=Y_U-pY_Q-\xi(Y_V-qY_Q)$, $K=Y_V-qY_Q$.
On the $A,C$ columns the first inverse frame row applied to
the positions minus $H W^{\mathsf T}$ gives $\bar d W$.
The nonroot force equations missing at $V,A$ and $Q,C$
therefore give
$$
 \xi F_A/B_*-K_A/C_*=g_0\bar d W_A/A_*,\quad
 (p-\xi q)F_C/B_*+q K_C/C_*=(1-\Gamma)\bar d W_C/(\sigma A_*).
$$
Both ratios $A_*/B_*,A_*/C_*$ depend on $h$ only through
a factor $\bar d$. Hence the first three terms of (3)
sum to $A_*(1-h/\bar d)$, using $h^2/g=hA_*/\bar d$.
Also
$$
 \frac{B_*}{C_*}=
 \frac{\xi F_A(1-\Gamma)W_C-(p-\xi q) F_C\Gamma W_A}
      {(1-\Gamma)W_C K_A+\Gamma W_A q K_C}.
$$
The numerator has zero derivative along $\partial_q+\xi\partial_p$.
Set
$$
 J_0=Y_A V_{0,C}-Y_C V_{0,A},\quad
 T=\frac{1-t}{(1-x)t},\qquad
 J_*=uV'_C+T(1-u)V'_A .
$$
Differentiating the denominator using
$(\partial_q+\xi\partial_p)K=-Y_Q$ gives
$$
 [\cdots]_{(3)}=
 \frac{(l+hsP)Y_A Y_C-\eta(1-\eta)ld J_0/D}
             {(1-q) M P J_*},\qquad
 j+g_0=\frac{lY_B+hP W_B}{P(1-q)(1-\beta)J'_B}.
$$
For example the denominator of $B_*/C_*$ above equals
$s(1-q)M P J_*/E_0$ and
$Y_C V'_A-Y_A V'_C=-P J_0/D$. These yield the two substitutions
directly.

## The position Jacobian

At fixed $h,p,q$ the position Jacobian up to one overall
orientation sign is
$$
 l^2(1-p)^2(1-q)^2\,
 \frac{s d J_0}{D^3}
 \frac{r t\tau J'_B L}{\lambda}(1-\lambda) J_* .           \tag{4}
$$
Here one keeps the signs of $J'_B,J_*$.

Indeed take $W,Y',U',V'$ first. This gives the first three
squares by (2). For $s,\eta$ at fixed $Y',U',V'$ use
$W=(1-s)B+s(Y'-d\eta(Y'-V'))$, giving $s d J_0/D$.
For the remaining six variables at fixed $\eta$ set
$$
 Y_0=Y'-\chi=(1-\lambda)Z+\lambda(xI+(1-x)J').
$$
Passing back from $Y_0$ to $Y'$ at fixed $V'$ costs
$(1-\eta)^{-2}$. To verify the other factors, let the two
coordinates of $J'$ vary freely and add one equation
$$
 F_*=\lambda(1-x)J'_A+
          \frac{b\eta}{1-\eta}(Y_{0,A}-V'_A)=0 .
$$
The change from $J'$ to $J$ is affine with scalar linear
part $D/(1-\eta)$ in both coordinates, since
$J=J'+b\eta(Y_0-V')/[(1-\eta)\lambda(1-x)]$. Inserting
the extra row $F_*=\lambda(1-x)J_A$ and taking the
determinant therefore requires division by
$\lambda(1-x)D^2/(1-\eta)^2$. The extended determinant
has four factors.

* $x,t$ to $\alpha,\beta$ gives $rt$.
* At fixed $\beta$, $u,J'_A,J'_B,\alpha$ to $U',V'$
  gives $(1-\beta)\tau J'_B$. One can fix $V'$ first
  and then use $U'=(1-\alpha/(1-\beta))I+
  \alpha V'/(1-\beta)$.
* At fixed $U',V'$ the ratio $\alpha/(1-\beta)$ is fixed,
  and $\lambda,\beta$ to $L,M$ gives $(1-x)L/(1-\beta)$.
* At fixed $U',V'$ take $Y_{0,A}$ first, with derivative
  $1-\lambda$ in $z$. Subtract the multiple of
  $Y_{0,A}-V'_A$ from $F_*$. The remaining two entries
  $Y_{0,C},\lambda(1-x)J'_A$ are
  $L V'_C+MT(1-u), L V'_A-Mu$, respectively.
  This gives the last factor $(1-\lambda)J_*$.

This proves (4). All identities can first be used on the
open nonsingular charts. After cancelling the possible
$J'_B,J_*$ denominators, the result is analytic on the
connected chart and the overall orientation is determined
by any nonzero direct test.

## A positive integral despite pointwise sign changes

For readability put $X=Y_A$, $Z_1=Y_B$, $Z_2=Y_C$, and set
$$
 \begin{aligned}
 D_*&=(1-\eta)u Z_2-\eta b T(1-u)X=L D J_*,\\
 E_*&=P V_{0,B}-\eta b Z_1/L=(1-\beta)D J'_B,\\
 R_*&=D X Z_2-\eta(1-\eta)d J_0 .
 \end{aligned}
$$
At fixed $a,b,\lambda,u,v,z,\eta,x,t$ the signed density in
ordinary coordinates, including $ds\,dy$, is
$$
 \begin{aligned}
 &\frac{(1-a)d^3(1-\lambda)t J_0}{2\pi^2 b(1-\beta)D^4}
      \sqrt{\frac{r x(1-x)\tau}{D}}\,
 \frac{s^{3/2} y^{-1/2}}{(1+y)^3(1+ay)^3(1+by)^3}\,
                         \mathcal P(s,y),\\
 \mathcal P(s,y)&=
 \frac1P\left[(1-syP)D_* E_*+
 \frac{b}{dM}(Z_1+y P W_B)
           \big(R_*+syP D X Z_2\big)\right].
 \end{aligned}                                                 \tag{5}
$$
To check this multiply (3) by (4) and the scalar of the
curvature formula. The square root there is
$$
 \sqrt{\det N/g}=
 \frac{\lambda}{l^{3/2}(1-p)q}
             \sqrt{\frac{s x(1-x)D}{h r\tau}}.
$$
Use also $dh\,dp\,dq=dy\,da\,db/[(1+ay)^2(1+by)^2]$.
The positive orientation in (5) is checked by the [original
pairing](terminal_edge.py), for example at
$(h,s,\lambda,u,v,z,\eta,x,t,p,q)=
(99,99,95,95,95,50,10,45,70,1,7)/100$
where the signed density is negative.

Here are the strict factors used in the integration.
First $J_0>0$ because
$$
 J_0=(1-\lambda) z V_{0,C}+
          \lambda (x-\beta) u(1-v)>0.
$$
Further, $Z_2=L(V_{0,C}+T\beta(1-u))$ and
$LD-\eta(1-\eta)d=P(L-\eta)>0$, so $R_*>0$.
Write
$$
 C_0=\frac{D_* E_*+b Z_1 R_* /(dM)}P .
$$
It has the following positive decomposition:
$$
 \begin{aligned}
 C_0={}&(1-\eta)u Z_2 V_{0,B}
   +\frac{b Z_1 X(L-\eta)V_{0,C}}{dM}\\
 &+b T(1-u) X
       \left(\frac{(L-\eta b)Z_1}{dL}-\eta V_{0,B}\right).
 \end{aligned}
$$
Expand the preceding identities to obtain this equality.
The last parenthesis is positive by $Z_1\ge L V_{0,B}$
and $L>\eta$. In particular
$$
 \mathcal P=(1-syP) C_0+
 \frac{b y}{dM}
 \left((W_B+s Z_1)R_*+sD X Z_2(Z_1+yP W_B)\right).             \tag{6}
$$
The second term is positive. In the first, $C_0$ is independent
of both $s$ and $y$.

For **any** insertion with values in $[1/9,1]$, integrate (6)
against the $s,y$ measure in (5). Normalize $s^{3/2}ds$
to have mass one, with mean $5/7$. On $0<y<1$ the weighted
first factor $1-syP$ is bounded below by $(1-y)/9$ after
the insertion. On $y>1$ it is bounded below by $-s(y-1)$
after the insertion. Replace the decreasing factor
$[(1+ay)(1+by)]^{-3}$ by its value at one on both intervals
for a lower bound. The two needed integrals of
$|1-y|y^{-1/2}(1+y)^{-3}$ are $1/2+\pi/8$ below one and
$1/2-\pi/8$ above one, by $y=\tan^2\theta$. Thus the lower
bound for the first term alone is a strictly positive multiple of
$$
       \frac19\left(\frac12+\frac\pi8\right)
       -\frac57\left(\frac12-\frac\pi8\right)
                       =\frac{13\pi-38}{126}>0.
$$
Both required insertions lie in this interval because the
nine positive areas sum to one. This proves the sign result.

## Remaining integrations

For either insertion, the $s$ integration only needs moments
$2/(5+2j)$ of powers $s^j$. For $y$ the rational part of (5)
has denominator $\prod_{d'\in\{1,a,b\}}(1+d'y)^3$ and
numerator degree at most two. For $S_2$ these bounds become
power five and degree eight, since each of the three nonroot
positions has affine numerator over its own multiplier $1+d'y$.
All vertex positions are affine in $s$ with varying parts
parallel to $Y-B$, so $S_2$ is at most quadratic in $s$.
Ordinary partial fractions in $y$ use
$$
 \int_0^\infty \frac{dy}{\sqrt y(1+d'y)^j}
       =\frac\pi{\sqrt{d'}}\frac{\binom{2j-2}{j-1}}{4^{j-1}}.
$$
Combine equal factors before splitting.

For the next five variables put $w=\eta/\lambda$ and
$L_0=L/\lambda$. Then $0<w<w_*=(1-x)(1-rt)/\tau$,
$D=1-w(b/L_0+d\lambda)$, and $d\eta$ at fixed $\lambda$
contributes $\lambda\,dw$. The coefficients after the two
integrations are polynomial in $u,v,z$, integrated by ordinary
moments $1/(j+1)$. The remaining $\lambda,w$ dependence
is polynomial times a half-odd integral power of $D$ in
each term. To see this, use (6) to remove $P$ as a denominator.
The ratios $\eta/L,(L-\eta)/M$ are polynomial in $w$ and
$Z_2,R_*$ each contains a factor of $\lambda$ cancelling
$1/M$. In (2), $\chi$ has a factor $\lambda$ over $D$.
These account for all possible denominators involving the
two variables. The same argument works with any fixed
polynomial in positions, increasing the degrees as needed.
All operations so far are absolutely convergent at fixed
$a,b,x,t$ since $D$ is bounded away from zero there, by
$w_*<L_0$ and $L_0<1$.

At fixed $w>0$, change from $\lambda$ to $D$ and integrate
powers at the endpoints
$$
            D_i(w)=1-w(b/L_0+i d),\qquad i=0,1 .
$$
Every term left is a Laurent polynomial in $w$ times a
half-odd power of one $D_i(w)$. Setting $z'=\sqrt{D_i(w)}$
thus gives rational functions of $z'$ with poles only at
$0,\pm1$. At $w=0$ use the constant term in a common cutoff.
It is obtained by the binomial and log expansions at $z'=1$,
and the combined limit exists by the preceding convergence.
This proves the four-variable reduction.

For one more integration fix $r,x,t$ and replace
$a$ by $rb/(1-b+rb)$, with Jacobian
$b(1-b)/(1-b+rb)^2$. The $b$ interval is $(0,1)$.
Every term, together with the arguments of all its logarithms,
now uses at most the three square roots
$$
           \sqrt b,\qquad \sqrt{1-b+rb},\qquad
                              \sqrt{D_i(w_*)}
$$
for **one** endpoint $i$. In fact the first two come from
the $y$ integral and the last from the $w$ endpoint.
The cutoff expansions at zero may introduce logs of the
rational slopes $b/L_0+i d$. For fixed $r,x,t$ all three
radicands are affine. The connected cover generated by their
roots has degree at most eight, ramifying at most at their
three finite zeros and infinity, each with index two.
The Riemann–Hurwitz formula gives genus at most one, also
in degenerate cases after dropping dependent square classes.
Each log is a constant plus an integral of $df/f$ from an
interior point. Integrating its algebraic multiplier therefore
uses meromorphic differentials and iterated integrals of
length at most two. Take the combined endpoint limits,
or their common constant terms obtained by integrating
Laurent series in a local coordinate. Existence for almost
every remaining triple follows by absolute convergence of
the original marked integral and Fubini. This leaves the
three real parameters $r,x,t$.

## Exact checks and the order of the pieces

The [program](terminal_edge.py) independently enumerates all
nonfacial triangles on the 68 disks, retaining only a single
separator. Deleting its three vertices and finding the
components disjoint from the exterior gives the strictly
enclosed mark choices. Thus in **outer-first order** the
nine marks on disks $9,48,51$ have piece sizes $1,3$, and
the seven on $13,22,29,36,37,47,49$ have piece sizes $3,1$.
The latter have respectively $2,1,2,2,1,0,1$ exterior
neighbors at the mark. This verifies the two corrected row
labels in [the four-interior census](marked_four.md). A
permutation test on all faces verifies the three disk
identifications used here.

At 41 rational points the [receipt](terminal_edge.json)
compares the positions and the signed density by three
calculations, using the original length determinant with
exact first derivatives, (3) with (4), and (5) with (6).
For a direct integration test take
$\lambda=u=v=z=x=1/2,\ \eta=1/8$. The two triples
$(a,b,t)$ are $(1/4,4/9,1/2)$ and $(4/9,1/4,1/4)$.
Rows of the form $[c_*,s_*,v_*]$ give the exact integrals
over $s,y$ on this chart for the unit and $S_2$ insertions
as $\sqrt{c_*}(s_*,v_*)/\pi$. For example the first
unit value is
$$
              \frac{2206107152793}{2755998414400000\pi}
                                      \sqrt{\frac{31}{352}}.
$$
The program interpolates the cleared polynomials in $s,y$,
checks a separate point, verifies the partial fractions over
the rationals and integrates as above.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_edge.py | cmp - terminal_edge.json
~~~
