# The two remaining fixed signs on class 1903

In the original one-corner convention
$$
                    \boxed{T[555]>0,\qquad T[575]<0}
$$
pointwise on all eighteen lengths. Together with [the first six
signs](patch.md) and [the sign-changing rays](../planar/triangle/moving_sign.md),
this classifies all twelve individual densities in classes 648
and 1903. Each class has four fixed signs and two sign-changing densities.

Use the notation of [the replacement calculation](patch.md) with
$j=3$, so $P=P_3$, $Q=C$. The chord labels in the vertex order
$(A,P_1,P_2,P,C,H,B,Z,W)$ are $(2,8,6,4,1,7,0,3,5)$ on 555
and $(2,8,7,5,0,6,1,3,4)$ on 575. In both formulas below
give the signed multiplier of the common positive factor
$$
               \frac{3m^2 r (L+5J)}{8\pi^3 U^{5/2}\psi S^2 X}.
$$
The notation $d_P=d_3,d_Q=d_4$ refers to planar brackets,
while $d$ alone is the negative weight of $ZW$.

## Disk 575, moving $B$ away from $C$

Write $\widehat u_i$ for the **original** weight from $P_i$ to
$B$. In the reduced fan use the harmonic coefficients
$A_i,C_i,B_i,G_i$ of [the positivity proof](patch.md#positivity-despite-the-missing-edge).
For $1\le i\le3$ let $f_+$ be $\beta$ plus the transfer from $B$
to $H$ through rim vertices strictly after $i$. Let $f_-$ be
that transfer through vertices strictly before $i$, without
$\beta$. Put $w_-=v_0$ plus the transfer from $A$ to $H$ through
vertices strictly before $i$. The multiplier is
$$
 -\sum_{i=1}^3\widehat u_i\left[
 i z\,\frac{A_i f_+}{m}
 +\frac{1-i z}{r}\left(
     \frac{h C_i}{m}w_- f_+
        + r_i\left(w_-\frac{B_i}{A_i}-f_-\right)\right)\right].    \tag{1}
$$
This is strictly negative. Indeed $0<3z<1$ and
$w_- B_i/A_i> f_-$ by the tridiagonal comparison in
[the apex calculation](fan.md#motion-of-the-apex) with the
chain reversed. The direct term $\beta$ lies on the other side
of this comparison.

Here is the reduction. The motion on $ZB$ may be offset by
increasing the weight of $ZQ$ by $u$ and decreasing that of $ZB$
by $u$. This holds all positions fixed without changing the
grounded metric, so gives zero. For the other three spokes let
$\chi$ be the indicator of ordinary links strictly before $i$,
i.e. indices $0,\ldots,i-1$. By the same telescoping as in
the fan, $R^{-1}e_{P_i}=(r_i/h)\eta-d_i(\eta-\chi)/(hk)$.
The fixed-position metric derivative per unit of $\widehat u_i$
in the frozen basis is therefore
$$
 \frac{h}{d_i}\left[
 \frac{d_i^2}{h^2 k^2}(\eta-\chi)(\eta-\chi)^t
 +\frac{r_i}{h}\left(\frac{1-r_i-s_i}{l}-\frac{r_i}{h}\right)
                       \eta\eta^t\right].
$$
Indeed the $P_i$ diagonal changes by $h/d_i$, its edge to $H$
by $r_i/d_i$ and the $H$ diagonal by $r_i(1-r_i-s_i)/(l d_i)$.

Denote the transverse contraction divided by its value on
$\eta\eta^t$ by $\mathcal R$. For distinct ordinary indices $a,b$
we have
$$
 \begin{aligned}
 \mathcal R(e_a e_a^t)&=-Y_a/X_a,\\
 \mathcal R(e_a e_b^t+e_b e_a^t)
   &=(Y_a+Y_b)z/\lambda-Y_a/X_b-Y_b/X_a.
 \end{aligned}
$$
The first follows by subtracting the fibre derivative. For the
second fix the third ordinary edge as section. Replacing the
$a$th column by its $\eta$ term gives
$-(Y_a/X_a)\mathbb E[\xi t_b^2P(y)]/
\mathbb E[\xi t_a t_bP(y)]$. The moment ratio is
$X_a(1/X_b-z/\lambda)$ by (4)–(5) of the replacement calculation.
Indeed the extra pairing of the two equal arguments contributes
$3\lambda(P_1-\lambda P_0)/(X_* X_b)$. Add the term with $a,b$
interchanged.

Summing these identities and (6) of that calculation gives
$$
 \mathcal R((\eta-\chi)(\eta-\chi)^t)
  =\left(X_*-\sum_{a<i}Y_a\right)
      \left(\frac{1-i z}{\lambda}
        -\sum_{a=i}^3\frac{(hk)^2}{x_a d_a d_{a+1}}\right).
$$
Here the last summand of the sum is the replaced link.
The first factor likewise equals the right-hand ordinary
fan sum plus $\beta/l$. Substituting gives precisely
[the reversed fan formula (10)](fan.md#motion-of-the-apex),
with interpolation parameter $1-i z$. Its first endpoint is
$A_i f_+/m$ and its second is the large parenthesis in (1)
divided by $r$. In the two partial-chain identities, the term
$\beta$ adds to $l$ times the right sum and to $lS$, hence to
$f_+$ in both identities. This proves the magnitude in (1).

## Disk 555, moving $Q=C$ away from $B$

Write $V,w,r_Z,s_Z$ for the original weights $HQ,WQ,PZ,QZ$.
Write $y_P,y_Q$ for the coefficients of $P,Q$ in the harmonic
extension to $W$ before eliminating the patch, keeping $B,H,P,Q$
as terminals. Put $\epsilon=v r_Z s_Z/(\psi x)$. The multiplier is
$$
 \boxed{\displaystyle
 V+w\,\frac{(2L+5J)\epsilon
        +\frac{\beta}{x v}(xE+d_P v y_P)(xE-d_Q v y_Q)}{L+5J}.} \tag{2}
$$
Both brackets are strictly positive. The second uses $d_Q=-h$.
For the first, $xE=m+h\sum_{i=1}^3 C_i v_i$ and $v_3\ge v y_P$.
Use $d_P=k A_3-h C_3$. Finally $2L+5J>J$.

To derive (2), take the affine expansion of $W$ on $P,Q,H$
to be $\rho_P P+\rho_Q Q+pH$. Set
$$
 \omega=\beta/g,\quad \rho=\omega/v,\quad
 A'=\rho_P E/d_Q-\rho_Q E/d_P,\qquad B'=\rho_P\rho_Q E^2/(d_Pd_Q).
$$
Eliminating $B$ in this expansion via the four-point dependence
$c$ gives
$$
 \rho_P=y_P-\rho d_Q/E,\qquad \rho_Q=y_Q+\rho d_P/E,\qquad
 p=av/\psi-\rho .
$$
Also $B'$ is the coefficient of $b$ in $k_0$, by the missing
$PQ$ entry.

Keep the ordinary rim weights and $a,b,d$ fixed. In the last
three coordinates write $e,e_W$ for unit columns one and three.
The frozen metric derivative is
$$
 \frac{-V+w(A'-p)}{l}\eta\eta^t+\frac{w}{g}T,\qquad
 T=A'ee^t+e e_W^t+e_W e^t .                                      \tag{3}
$$
For verification put $\delta=w/g$. At $Z$ decrease $s_Z$ by
$s_Z$ and increase $u$ by the same amount. At $W$ the weight
derivatives towards $H,P$ are $-\delta,-\delta d_Q/E$ by
equilibrium, with the third derivative fixed by $b$.
The $P$ diagonal then changes by
$-\delta d_Q[W,H]/(E d_P)$ by taking the bracket of the
linearized equation at $P$ with $H$. These entries give precisely
the block $T$ in (3), using $[W,H]=\rho_P d_P+\rho_Q d_Q$.
The hub-to-$P$ entry is
$\delta((A'-p)d_Q/E-\rho_P)$ by the same equation at $P$.
To recover the hub diagonal apply the affine coordinate for $B$
to the hub equation. With $z_P=1-r_3-s_3$ its value at $W$
is $\rho_P z_P+p l$, its derivative at $Q$ is $-1$, and
$l+z_P d_Q/E=-g$. These give the remaining coefficient in (3).

## The internal block contraction

For compactness put
$$
 H_0=k_0-dpn=\kappa+\omega,\quad
 t=d(an-dp)(bp-dn)=-\psi\omega,\quad
 Y=\frac{5\lambda\ell^2 t}{\det K},\qquad D_0=A'-p+\epsilon .
$$
Then
$$
 \mathcal R(T)=-\frac gl
    \left[D_0+\frac{\omega D_0+H_0(\rho+\epsilon)}{Y+H_0}\right].
                                                                    \tag{4}
$$
Here are details of the determinant evaluation. For a transverse
matrix supported in the block, there must be exactly one $\eta$
term from a block fibre column in order to span the missing
ordinary row. Moving it to the transverse slot contributes a
minus sign. Thus, in (5) of [the cubic calculation](patch.md#a-cubic-determinant-and-its-contraction),
replace $P(y)$ by $-(g/l)$ times
$$
 B_T(y)=\frac lg(\nabla Y_K)^t\operatorname{adj}(C(y))T y .
$$
Let $b_0$ be its value at $\operatorname{adj}(K)e$, and $b_1$
the contraction of its Hessian there with $\operatorname{adj}(K)/2$.
For the two matrices $ee^t$ and $e e_W^t+e_W e^t$, direct
[polynomial expansion](patch_end.py) gives
$$
 \begin{array}{c|cc}
    & b_0/t & b_1\\ \hline
 ee^t & H_0\psi & -H_0(H_0\psi-2t)\\
 e e_W^t+e_W e^t & R_0 & -(2H_0+\omega) R_0-aH_0\kappa v
 \end{array}
 \qquad R_0=-B'\psi v-d H_0(an-dp).
$$
For $T$ this implies $b_0/t=\det K\, D_0$ and
$b_1/\det K=H_0(A'-av/\psi)-(2H_0+\omega)D_0$.
For the first substitution use
$\psi y_P y_Q=a x-r_Z s_Z$, obtained by inverting $K_2$.
Consequently the ratio of the two cubic moments before the factor
$-g/l$ is
$$
 \frac{Y b_0/t-b_1}{\det K\,(Y+H_0)},
$$
which gives (4).

Finally $Y+H_0=\kappa(L+5J)/(xEF)$ and
$$
 D_0+H_0/v=
    \frac{\kappa}{v}
          \left(1+\frac{d_P v y_P}{xE}\right)
          \left(1-\frac{d_Q v y_Q}{xE}\right).
$$
Thus $l$ times the contraction of (3) is the negative of (2).
As before, all removable exceptional sets are handled by continuity
of the positive magnitudes. At unit weights the original Pfaffian
gives $17193441216$ and $-161889582576$ after multiplying the
densities by $8\pi^3 U^{15/2}$, fixing the signs of (2) and (1).
The [exact controls](patch_end.json) include three settings per disk.

~~~sh
python3 -B patch_end.py | cmp - patch_end.json
~~~
