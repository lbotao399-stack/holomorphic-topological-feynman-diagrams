# Two interior poles on class 800

In [the original one-corner convention](disk_map.md)
$$
                     \boxed{T[1552]<0,\qquad T[2123]>0}
$$
pointwise. The remaining member 1532
[changes sign](../planar/triangle/moving_sign.md).

## Transfer formulas

The exterior triangle has vertices $A,Z,W$. There are two
interior vertices $H,B$ each joined to all vertices of a chain
$A=P_0,P_1,P_2,P_3,Q=P_4$ with weights $x_i$ on consecutive
links. Add the four chords $QZ,QW,HW,BZ$. The order
$(A,P_1,P_2,P_3,Q,H,B,Z,W)$ is $(0,4,7,8,5,6,3,1,2)$ on
1552 and $(2,7,8,6,3,5,4,0,1)$ on 2123.

Write $U$ for the original grounded determinant, $X=\prod x_i$,
$N$ for the minor on $P_1,P_2,P_3$, and $m=X/\det N$.
Eliminating these three vertices leaves a grounded matrix
$M$ on $Q,H,B$ with determinant $\Delta$. Denote its effective
weights on $QH,QB,HB$ by $g_H,g_B,h$. The effective weights
towards $A$ are $m,H_0,B_0$, respectively. With $\alpha,\beta,\omega$
the three harmonic columns towards $A,Z,W$ define positive
$u,v,r,s$ by
$$
 M\alpha=(m,H_0,B_0)^t,\quad
 M\beta=\beta_H(u,0,s)^t,\quad
 M\omega=\omega_B(v,r,0)^t .
$$
The ratios used below are
$$
 \alpha/\alpha_Q=(1,\mu,\nu)^t,\quad
 \beta/\beta_H=(a,1,b)^t,\quad \omega/\omega_B=(c,d,1)^t.
$$
Define
$$
 J=1-bd,\qquad T=r+a v=s+c u,\qquad
 D=M_{QQ}sr+g_H sv+g_B ru .
$$
The equality for $T$ is symmetry of $M$. Taking the cross product
of the last two normalized columns gives
$$
 J\Delta=-D,\qquad
 q=\frac{g_H sr+M_{HH}sv-hru}{D},\quad
 z=\frac{g_B sr+M_{BB}ru-hsv}{D},\quad p=1-q-z,
$$
where $Q=p A+q H+z B$ in affine positions. In particular $J<0$.
The quantities $p,q,z$ are signed.

Use the following positive scalars
$$
 \begin{aligned}
 L&=sv(H_0/m+q)+ru(B_0/m+z),&
 G&=(B_0+m z)/\alpha_Q,\\
 R&=g_B(sv H_0+ru B_0)/m+M_{BB}ru-hsv,&
 F_Q&=srT(2srT-3JLh),\\
 F_H&=sv(\mu r+v)(3srT-2JLh)-J R G rT .
 \end{aligned}                                                     \tag{1}
$$
In fact $H_0 g_B>m h$ and $B_0 g_H>m h$ by
[the tridiagonal comparison](fan.md#motion-of-the-apex) applied
to the chain in the two directions. For instance the transfers
from $A$ to $H$ and from $Q$ to $B$ through the chain have product
at least $mh$ by the inequality for inverse entries there.
Both effective weights include positive direct terms.
These strict inequalities give $R>0$ directly, and
$H_0+m q,B_0+m z>0$ after multiplying by $D$.
Thus all of (1) is positive.

The signed multipliers in units of
$$
       \frac{3\beta_H^4\omega_B^4\alpha_Q X^2}{8\pi^3 U^{11/2}}
$$
are $-\beta_H u F_Q/\alpha_Q$ on 1552 ($Z$ moving away from $A$)
and $\omega_B r F_H/\beta_H$ on 2123 ($W$ moving away from $Z$).

## Three remaining coordinates

Use the ordinary stress construction in
[the three-terminal calculation](terminal.md#a-three-vertex-calculation).
Here we compute brackets in the fixed affine chart
$B=(0,0),H=(0,1),A=(1,0)$. Its area unit in the original
triangle coordinates has magnitude $|J|\beta_H\omega_B$ by
the cross product above. Write $P_i=(r_i,s_i)$, so $r_4=p$.
Take $E_i=[P_i,P_{i+1}]$ and $F_i=r_i-r_{i+1}-E_i$.
The ordinary columns before grounding are
$$
 R_i=(r_{i+1}e_{P_i}-r_i e_{P_{i+1}}+E_i e_H+F_i e_B)/
                                 (r_i r_{i+1}).
$$
Put $X_i=x_i r_i r_{i+1}$. After subtracting
$\sum X_i R_iR_i^t$ the remaining matrix in the interior is
supported on $Q,H,B$. It is
$$
 K=\begin{pmatrix}
 \mu e+\nu f&-e&-f\\
 -e&a e+b\tau&-\tau\\
 -f&-\tau&c f+d\tau
 \end{pmatrix},\qquad
 \tau=\sum_i\frac{x_i E_i F_i}{r_i r_{i+1}} .
$$
The missing edges $QA,HZ,BW$ give the three diagonal relations,
since the ordinary stresses contribute zero at these entries.
The missing $HB$ fixes $\tau$. As in the terminal calculation,
eliminating the ordinary chain gives
$$
 M=K+(m/p)nn^t,\qquad n=(1,-q,-z)^t,
$$
using the affine dependence on $A,Q,H,B$ with $A,Q$ entry $-m$.
Thus $K\beta=M\beta,\ K\omega=M\omega$. With
$\chi=Jp\Delta/m$ and $V=(-sr,sv,ru)^t$ we obtain
$$
 \begin{aligned}
 V&=J\operatorname{adj}(M)n=J\operatorname{adj}(K)n,
       &\chi&=-sr+(svH_0+ruB_0)/m,\\
 Jp\det K/m&=L,& \chi f&=R,\qquad J\chi\tau=srT+JLh .             \tag{2}
 \end{aligned}
$$
The first row follows by the cross product and by pairing with
$M\alpha$. The first two identities of the second row follow by
the determinant lemma and $f=g_B-mz/p$. For the last identity
the rank-one update gives
$$
 J\chi\operatorname{adj}(K)=J L\operatorname{adj}(M)+VV^t.
$$
Pair it on the left with $(-1,a,0)$ and on the right with the
first unit vector. The left adjugate entry is $-\tau s$ since
$(-1,a,0)^t=e_B\times(\beta/\beta_H)$, and the right one is
$-hs$. This gives (2).

## Derivative and normalization

At fixed positions use $x_i,e,f$ as independent weights.
The latter two differ from $QH,QB$ by ordinary stress terms.
The chain equations at $P_1,P_2,P_3$ solve for their respective
spokes, then the equations at $Q,H,B$ solve for the pairs
$(QZ,QW),(HA,HW),(BA,BZ)$. Their area determinants give the
Jacobian magnitude in the original triangle coordinates
$$
    (|J|\beta_H\omega_B)^3
       |r_1 r_2 r_3|\,\alpha_Q\beta_H\omega_B/U^2.                 \tag{3}
$$
Under motion of $Z$ away from $A$, the position columns
$\alpha,\beta$ have derivatives $\beta,-\beta$. Only the first
diagonal of $K$ changes, by $-\beta_H u/\alpha_Q$.
Under motion of $W$ away from $Z$ the derivatives of
$\beta,\omega$ are $\omega,-\omega$, changing only the second
diagonal by $-\omega_B r/\beta_H$.

For a transverse derivative $D'$ on the terminal block take
$P(g)=\det(K_e g,K_f g,D'g)$. Write $P_0=P(V)$ and $P_1$
for the Hessian at $V$ contracted against $\operatorname{adj}(K)/2$.
The two cases give

| Diagonal | $P_0$ | $P_1$ |
|---|---:|---:|
| $Q$ | $-(srT)^2$ | $-3\tau srT$ |
| $H$ | $s^2rv(\mu r+v)T$ | $fG rT+2\tau sv(\mu r+v)$ |

These [symbolic expansions](internal_pair.py) follow also by
factoring the two cubics as $x(a y-x)(c z'-x)$ and
$-y(\mu x-y)(c z'-x)$ for $g=(x,y,z')^t$.

For normalization take $R_i,e_Q,e_H$ as basis after grounding.
The sum of ordinary columns is $-n/p$, so the basis determinant
has magnitude $|z/(p r_1r_2r_3)|$. In the three terminal columns
one more factor $|p/z|$ comes from the missing ordinary coordinate
of $e_B$. The covariance formula
[for the constrained Gaussian](terminal.md#cubic-gaussian-moments)
now has $\gamma=-1/p$, $\Lambda=p\Delta/m$ and
$\sum 1/X_i=1/(mp)$ by the chain Wronskian. In (7) there,
$\gamma\Lambda=-U/X$ and the cubic numerator becomes
$$
              \frac{5P_0-J\chi P_1}{J^3}
$$
because its argument is $V/J$ and its Hessian has degree one.
By (2) the two numerators before dividing by $J^3$ are
$-F_Q,F_H$. With (3), ordinary derivative factors
$\prod_{i=1}^3 X_i/x_i$, radial division by $x_0$ and the
Pfaffian factor $1/(8\pi^3\sqrt U)$ this gives the magnitudes
stated above.

The continuous positive magnitudes in (1) extend across all
nongeneric sets. At unit weights the original signed densities
times $8\pi^3 U^{15/2}$ give $-1727400408$ and $2504584152$.
The [control table](internal_pair.json) includes two other exact
tests per disk and verifies the generic hypotheses.

~~~sh
python3 -B internal_pair.py | cmp - internal_pair.json
~~~
