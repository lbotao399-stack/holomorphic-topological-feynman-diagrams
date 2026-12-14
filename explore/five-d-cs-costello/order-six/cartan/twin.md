# The two chains of disk 1082

The [one-corner density](disk_map.md) satisfies
$$
                             T[1082]<0
$$
at every positive choice of lengths. The second chain gives
a cubic vector in two terminal coordinates. An integration by
parts removes the two chain denominators from its contraction.

## Transfers

Take the exterior $P,B_1,B_2=0,1,2$ in that order. Let
$Q=7,H=4$. Between $P$ and $Q$ the two paths have respective
intermediate vertices $(3,5),(6,8)$. Write $P_{i0}=P,P_{i3}=Q$
and use $P_{i1},P_{i2}$ for the intermediates on chain $i$.
The extra edges join $H$ to all six path vertices and $B_i$
to $P_{i1},P_{i2},Q$. The motion is $B_1$ away from $P$.

Write $x_{ij}$ for the weight on link $j$ from $P_{ij}$ to
$P_{i,j+1}$ and $X_i=x_{i0}x_{i1}x_{i2}$. Eliminating the
intermediate pair with grounded block $N_i$ gives transfers
$$
 PQ=m_i=X_i/\det N_i,\quad QB_i=b_i,\quad HB_i=g_i,\quad PH=v_i
$$
where $b_i$ includes the direct edge, $v_i$ excludes it. Use
$m=m_1+m_2$, and $u,v$ for the total $QH,PH$ weights including
the direct edges. Then $v b_i>m_i g_i$. In fact on removing the
direct $QB_i$ weight $t_{QB_i}$,
$$
 v_i(b_i-t_{QB_i})-m_i g_i
    =x_{i0}x_{i2}t_{H P_{i1}} t_{B_i P_{i2}}/\det N_i>0
$$
by the two by two inverse formula.

Use the terminal grounded matrix and determinant
$$
 M=\begin{pmatrix}m+b_1+b_2+u&-u\\-u&u+v+g_1+g_2\end{pmatrix},
 \quad D=M^{-1},\quad\Delta=\det M,\quad U=\Delta\det N_1\det N_2 .
$$
Let $(a,p)^t=D(m,v)^t$ be the harmonic column to $P$,
and $(d_i,l_i)^t=D(b_i,g_i)^t$ those to $B_i$.
For each $i$, let $j$ be the opposite index and put
$$
 k_i=\Delta l_j,\quad t_i=d_j/l_j,\qquad
 r_i=a-p t_i,\quad z_i=d_i-l_i t_i,\quad n_i=(1,-t_i)^t .
$$
In the chart $B_i=(0,0),P=(1,0),H=(0,1)$,
the position of $Q$ is $(r_i,t_i)$. Use
$$
 D n_i=(g_j,-b_j)^t/k_i,\quad w_i=g_j/k_i,\quad W_{ij}=n_i^t D n_j
$$
where $W_{ij}$ is defined also on the diagonal. These $W_{ij}$
are strictly positive, and
$$
 \Phi_i=m_i W_{ii}-r_i=(v b_j-m_j g_j+m_i t_i b_j)/k_i>0.
$$

## The density

Define the two positive moments
$$
 L=w_1\Phi_2+2m_2 W_{12} w_2,\qquad
 R=3(\Phi_1 L+2m_1 m_2 W_{12}^2 w_1).
$$
For chain one eliminate $P_{11}$ alone. Call the resulting
weights from $P_{12}$ towards $P,Q,B_1,H$ respectively
$e_0,f_0,u_0,v_0$, their sum $S_0$, and the $HB_1$ weight
$g_0$. Then $m_1=e_0 f_0/S_0$, $g_1=g_0+u_0v_0/S_0$.
Set $C=f_0/S_0$ and
$$
             (r,s,z)=(e_0+f_0r_1,v_0+f_0t_1,u_0+f_0z_1)/S_0.
$$
The answer in units of
$l_1^2 l_2^3 m_1 m_2/(8\pi^3 U^{5/2} X_1 X_2)$ is
$$
 \begin{aligned}
   -t_{B_1 P_{12}} I_2-t_{B_1 Q} I_3,\qquad
   I_2&=C g_0 R+(r g_0+m_1 s z/C)L,\\
   I_3&=g_1 R+2(r_1 g_1+m_1 t_1 z_1)L.                      \tag{1}
 \end{aligned}
$$
For $I_3$ use
$g_1W_{11}+t_1z_1=w_1(g_1+t_1 b_1)>0$. Thus the coefficient
of $L$ after expanding $R$ is $g_1\Phi_1+2m_1 w_1(g_1+t_1 b_1)>0$.
For $I_2$, since $k_1>u b_2> f_0v_0 b_2/S_0$ and
$k_1 z_1=b_1g_2-g_1b_2$ we have
$S_0 k_1 z>-f_0 g_0 b_2$. Consequently
$$
 S_0 k_1(3C g_0\Phi_1+r g_0+m_1 s z/C)
 >g_0\left[(2k_1\Phi_1+m_1g_2)f_0
               + e_0(k_1-f_0v_0 b_2/S_0)\right]>0.
$$
Both contributions in (1) are therefore strictly negative.

## Two terminal derivatives

Use the [ordinary stresses](quartic.md#why-the-two-null-columns-enter)
in each of the two local charts. Suppressing $i$ within a chain,
write $P_j=(r_j,s_j)$ and $z_j=1-r_j-s_j$ locally. With
$E_j=[P_j,P_{j+1}]$, $F_j=r_j-r_{j+1}-E_j$, write
$$
 \begin{aligned}
 R_j&=(r_{j+1}e_{P_j}-r_j e_{P_{j+1}}+E_j e_H+F_j e_{B_i})
                                    /(r_jr_{j+1}),\\
 Y_j&=x_j r_j r_{j+1},\qquad
 \tau_j=x_j E_j F_j/(r_j r_{j+1}).
 \end{aligned}
$$
Ground the exterior rows. The sum of the three $R_j$ then has
only terminal entries $-n_i/r_i$, in the original notation for
the end of chain $i$. Denote the **sum** of the three $\tau_j$
on that chain by $\sigma_i$.

Subtracting the six $Y_j R_j R_j^t$ from the grounded matrix
leaves only the following terminal block
$$
        K=M-\sum_i (m_i/r_i)n_i n_i^t.
$$
Indeed elimination in each ordinary block leaves just that
rank-one stress by its $PQ$ entry and the two affine equations.
The missing $PQ$ entry means that the $Q$ row of $K$ kills
$(a,p)^t$. The two missing $HB_i$ entries mean the $H$ row
pairs to $\sigma_i$ with $(d_i,l_i)^t$, since before grounding
the $HB_i$ entry of the ordinary stresses sums to $\sigma_i$.
Thus
$$
 K=\sigma_1 A_1+\sigma_2 A_2,\qquad
 A_i=\frac{1}{l_i(t_i-t_j)}
          \begin{pmatrix}p/a&-1\\-1&t_i\end{pmatrix}
                   \quad(j\ne i).                                \tag{2}
$$
Use generic weights first so the displayed charts and denominators
are regular. The six link weights are free at fixed positions.
Indeed each intermediate vertex determines its two spokes, then
$H$ determines the $HP,HQ$ weights and $Q$ determines $QB_1,QB_2$.
The determinants in these three steps have magnitudes
$l_j |r_{i\ell}|$ for intermediate $\ell$ on chain $i$ with
opposite index $j$, then $l_1 l_2 |t_1-t_2|$, then $a$.
The position Jacobian is their product divided by $U^2$.

## Gaussian contraction

Use the Gaussian with covariance inverse to the full grounded
matrix. Its terminal variables $\xi=(q,h)^t$ have covariance $D$.
Write $y_i=n_i^t\xi$. Conditional on $\xi$, the two chains are
independent. The ordinary evaluations of $R_j$ on the Gaussian
have sum $-y_i/r_i$, with reciprocal coefficients $B_j=1/Y_j$
summing to $1/(m_i r_i)$. The latter follows by the chain
cofactor as in [the single chain](quartic.md#six-gaussian-arguments).
Their means are $-m_i B_j y_i$ and covariance
$\operatorname{diag}(B)-m_i r_i B B^t$.
After removing one $B_j$ per argument, the conditional moments
of any two distinct evaluations and of all three are respectively
$$
   O_i=m_i^2 y_i^2-m_i r_i,\qquad
   C_i=-m_i^3 y_i^3+3m_i^2 r_i y_i.
$$

Use a radial section in chain one and first insert $A_1$
as the motion derivative. In the determinant each ordinary
derivative in $Y_j$ contributes $R_j$ times its evaluation
plus $(\tau_j/Y_j) A_i \xi$. The two first-chain derivatives
must both use $R_j$ to cover the two intermediate rows.
The three second-chain derivatives must use at least two
ordinary columns. Their two-row minors are the same up to
alternating signs because the ordinary columns sum to a
terminal vector. Thus their remaining terminal vector, after
the same reciprocal factors are removed, is
$$
             V=-n_2 C_2/r_2+\sigma_2 O_2 A_2\xi .
$$
Put $J=\det(V,A_1\xi)$, $d=a l_1(t_1-t_2)$. We claim
$$
             d\,\mathbb E J=m_1m_2 L,\qquad
             d\,\mathbb E(O_1J)=m_1^2m_2 R.                       \tag{3}
$$
To see this, use (2) to obtain
$$
 J=O_2\det(M\xi,A_1\xi)
   - O_2 m_1 y_1\det(n_1,A_1\xi)/r_1
   -2m_2^2 y_2\det(n_2,A_1\xi).
$$
Under expectation with multiplier $F=1$ or $O_1$, integrate
the $M\xi$ term by parts. Differentiating $A_1\xi$ gives zero
by symmetry, and differentiating $O_2$ cancels the last term.
Since $\det(n_1,A_1\xi)=-r_1 q/d$, this leaves
$$
 d\,\mathbb E(FJ)=
       \mathbb E\big[q O_2(m_1 y_1 F-r_1 \partial_{y_1}F)\big].
$$
Pairing $q$ with $y_i$ gives $w_i$, and pairing $y_i,y_j$
gives $W_{ij}$. For $F=O_1$ the parenthesis is
$m_1^2(m_1 y_1^3-3 r_1 y_1)$, yielding the two formulas (3).

## From the insertion to both spokes

The first spoke $B_1P_{11}$ can be compensated by a weight
change on $PP_{11}$. For the unit motion on $B_1P_{1j}$,
$j=2,3$, again use local chain-one subscripts. As in the
[chain correction](last_pole.md#the-chain-correction-on-551)
the insertion is
$$
 -r_j \chi\chi^t-(s_j z_j/r_j) A_1,\qquad
             \chi=\sum_{\ell<j} R_\ell=(-e_{P_j}+s_j e_H)/r_j .
$$
Indeed the row at $P_j$ gives the required force, and the
$H$ row pairs to zero with the other boundary column and to
$s_j z_j/r_j$ with the first before the correction.
Put $B_*=\sum_{\ell<j}B_\ell$, $\sigma_*=\sum_{\ell<j}\tau_\ell$.
Replacing $A_1$ by $\chi\chi^t$ changes $\mathbb E(O_1J)$ to
$$
          -\sigma_*\big(B_*\mathbb E(O_1J)+(j-1)\mathbb E J\big).
$$
For each diagonal term the ratio is $-\tau_\ell B_\ell$,
by subtracting the corresponding fibre derivative.
For each symmetric cross term use a radial section on the
third link. Inserting $R_\ell R_k^t$ forces the derivative on
$\ell$ to use its terminal part. The repeated evaluation at $k$
has moment $B_k^2 O_1+B_k$, contributing
$-\tau_\ell(B_k\mathbb E(O_1J)+\mathbb E J)$. Add the opposite
ordered pair on the same section. Each symmetric cross term
has a section-independent radial coefficient, since inserting
the metric itself in any other slot gives zero after Gaussian
pairing by symmetry.

The two prefix identities are
$$
 B_*=\frac{C_*}{m_1 r_j},\qquad
 \sigma_*=g_*+\frac{m_1 s_j z_j}{C_* r_j},
$$
where $(C_*,g_*)=(C,g_0)$ for the first two links and
$(1,g_1)$ for the full chain. They follow by eliminating the
prefix intermediates, with effective $P P_j$ weight $m_1/C_*$
and $HB_1$ weight $g_*$, and comparing the ordinary rank-one
stress on the remaining four vertices. Substitution now gives
$m_1m_2 I_j/d$ by (3).

Finally the two-row intermediate minors each have magnitude
$1/|r_{i1}r_{i2}|$. The $Y_j$ derivatives, reciprocal factors
and radial section give $1/(X_1 X_2)$. With the position
Jacobian, (3) and the Pfaffian factor $1/(8\pi^3\sqrt U)$
this gives (1) up to one common orientation. All generic
denominators have cancelled, so continuity applies at every
positive weight. At unit weights the original Pfaffian multiplied
by $8\pi^3 U^{15/2}$ is $-307961832000=-87523152000-220438680000$,
fixing the negative sign. The [replay](twin.py) compares three
settings with the [unreduced determinant](fan.py).

~~~sh
python3 -B twin.py | cmp - twin.json
~~~
