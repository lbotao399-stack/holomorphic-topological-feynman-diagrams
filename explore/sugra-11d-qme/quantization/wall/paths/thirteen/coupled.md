# The three differentiated equations through six

Use the [simultaneous lifts](../four-spin/simultaneous-seven.md)
and all spinor grades at the input to an order-one derivative.
Here the pure equation is projected to thirteen cyclic
Lie-degree-two factors. The new spinor equation is taken
modulo $m-l\ge7$, and the last equation uses the
[augmented differential](jacobi-triple.md#the-extra-high-term).
It is useful to work out the forcing of **all three**
equations without assuming a formal identity on the unknown
four-spinor lift at determinant eleven.

## Separation of the fourth coefficient

Use $H,J,K,L$ from the [source calculation](source.md).
Write $P_i,S_i$ for its pure and two-spinor outputs, here
setting any unlisted higher spinors to zero. Write
$S=S_1(0,-)$ and $B=P_1(0,-)$. Let $U$ be the **original**
low meromorphic preimage at ten with
$\mathbb D U=-\mathcal A+D_7$. Write
$$
 U^-=U_4-\mathcal L,\qquad u=U-U^-,\qquad
 a=\mathcal A+\mathbb D U^- .
$$
Here $\mathcal L$ is the [fifth tangent adjustment](../four-spin/ten-four-ordered.md).
Choose the initial pole representatives as in
[the source comparison](jacobi-triple.md#the-ordered-source-comparison).
Then $u$ starts at five, $a$ at six and
$\mathbb D u=-a+D_7$. Through six $a=a_6$, a shifted
gauge cycle. No finite residue is taken in this equation.
Use the notation
$$
 \begin{aligned}
 p&=P_1(J_{02})+P_2(H),&
 s&=S_1(J_{02})+S_2(H)-V_{\rm ct}+gU^-,\\
 p'&=P_2(J_{02})+P_3(H),&
 s'&=S_2(J_{02})+S_3(H)+O+\theta U^- .
 \end{aligned}                                                     \tag{1}
$$
As before $g$ is the full ordered contraction, and $c,\theta$
are the ordered third and second contacts, including the
finite residue. In particular $s$ uses the **full** previously
chosen lifts of $S_2(H)$ and $V_{\rm ct}$. The latter starts at
six. If a previously chosen term was given only modulo high
grades, choose a lift once and keep it on both sides of (1).

The matched equations give $dK_0=-p$ through seven. Define
$$
 \begin{aligned}
 P^{\rm old}&=dL_0+P_1(K_{02})+p',\\
 \rho&=d_S K_2+\beta K_0+s+gu .
 \end{aligned}                                                     \tag{2}
$$
The bulk term of the first equation is zero through seven
on the [common solution](../../thirteen.md). Thus $P^{\rm old}$
vanishes through six and has seventh term $P_7$.
Let $X$ consist of $\rho$ through six, **with no seventh
entry**. It is high by the old spinor equation. The seventh
term of $\rho$ in the quotient is $E_7$. In particular
through six,
$$
                S\rho=SX+A E_7 ,                                  \tag{3}
$$
where $A$ in (3) denotes just the lowering tree, with two
pure metric currents. All other terms have nonnegative
vector change. The tree preserves the high grades.

## A four-spinor input and its spinor partner

Let $Q$ be an ordered lift of the actual four-spinor term
at eleven, chosen as a finite principal part with zero
rational section. Such a lift exists by the
[point surjection](../four-spin/constrained.md#through-six).
Take $\widetilde A$ on shifted sections with **all** first
tree substitutions as in [the even map](jacobi-triple.md#the-even-map).
For any low meromorphic four-spinor term $b$ at determinant
eleven set
$$
 \begin{aligned}
 D&=\mathbb D Q+\widehat\beta K_2+\widetilde A u+b,\\
 V^{\rm new}&=(D,X),\\
 E^{\rm new}&=d_S L_2+\beta L_0+S_1(K_{02})
                       +G Q+s'+\theta u,\\
 P^{\rm new}&=d\widetilde H_{13}^{[0]}+P_1(L_{02})+P_2(K_{02})
           +P_3(J_{02})+cU^-+cu+P_4(H)+\Phi(R_{13}) .
 \end{aligned}                                                     \tag{4}
$$
There is no assumption on $b$ for the differentiated formulas.
In particular one can use zero in the formal comparison.
To impose physical evaluation zero on $D$ on the positive
spinors, take $b$ lifting the difference between
$(TJ+T_2H)^{[4]}$ in [the actual equation](source.md#actual-equations-and-support)
and the evaluated $\widetilde A u$ on that block. This
uses the signed bracket on the positive block of
$\widehat\beta K_2$. If the other chiralities of the
chosen lifts do not agree there is a separate issue of
zero evaluation on the whole ordered tensor. Cochain
surjectivity also allows lifting $-\operatorname{ev}(
\mathbb D Q+\widehat\beta K_2+\widetilde A u)$ on the whole
tensor whenever the terms are taken with finite poles and
regular rational sections. That choice alone gives no
independent formula on the lower coefficients.

Use $P,E,V$ for **operators** (2) of the
[Jacobi calculation](jacobi-triple.md#the-even-map), and
$\mathcal G,\mathbb D_V$ from its (1). Put
$$
 \begin{aligned}
 f={}&\beta p'+S_1(p,s)+d_S s'+\theta a+G b,\\
 v={}&\left(
       \widehat\beta s+\widetilde A a+\mathbb D b,\;
       \beta p+d_S s+g a
       \right) .
 \end{aligned}                                                     \tag{5}
$$
The second component of $v$ is high. Through six the
**complete differentiated system** is
$$
 \boxed{\begin{aligned}
 d\pi P^{\rm new}+\pi B E^{\rm new}
                  &=\pi P u-A\pi_{11}P_7,\\
 d_S E^{\rm new}+\mathcal G V^{\rm new}
                  &= E u+f-AE_7,\\
 \mathbb D_V V^{\rm new}
                  &= V u+v-(\widetilde A D_7,0).
 \end{aligned}}                                                    \tag{6}
$$
Here $\pi=\pi_{13}$. The old seventh terms occur only at
six. In particular, $v$ includes the shifted $\widetilde A a_6$
at **five**. The last term of $f$ contains no $G\widetilde A u$
since this term is in $Eu$.

For the first line, apply the [pure differentiated identity](variation.md),
the [two volume cancellations](dvol.md), the [extra-cut
identity](bridge.md) and the [odd-input identity](odd-input.md).
The [remaining pole term](channels.md) is zero after $\pi$.
The ordered Jacobi Hessian kills $U^-$ by the
[whole small pair test](ordered.md#the-jacobi-term-on-ordinary-pairings),
so the right side uses $u$ alone. This step uses the
chosen ordinary lifts at six. In the second line use the
[first differentiated identity](../four-spin/jacobi.md#the-differentiated-identity)
on the full pair:
$$
 d_S S_1(K_{02})=-\beta P_1(K_{02})
                  -S_1(dK_0,d_S K_2+\beta K_0)-G\widehat\beta K_2 .
$$
The sole pure residual term is $-\beta P^{\rm old}$, zero
through six. The remaining input to $S_1$ gives
$S_1(p,s)+Sgu-S\rho$. Now use (3), $d_SG=-G\mathbb D$
and
$$
 d_S(\theta u)=(\partial\theta)u+\theta a-\theta D_7 .
$$
The last term has no support through six. Adding
$GD+SX$ gives the second line of (6).

For the third line use
$\mathbb D\widehat\beta=-\widehat\beta d_S$,
$\widehat\beta\beta=0$ and (2). Directly,
$$
 \begin{aligned}
 \mathbb D D+\widehat\beta X
    &=(\widehat\beta g+\{\mathbb D,\widetilde A\})u
      +\widehat\beta s+\widetilde A a+\mathbb D b-\widetilde A D_7,\\
 d_S X&=xu+\beta p+d_S s+ga .
 \end{aligned}
$$
In the last line $gD_7$ starts at seven.
Both $d_S X$ and $xu$ are high, proving the assertion
about $v$. This derivation works without an all-grade
solution of the old equation. In particular it never
applies the quotient to the input of $S$.

Squaring (6) gives
$$
 \boxed{\quad
      \pi B f=\pi P a,\qquad
      d_S f+\mathcal G v=E a,\qquad
      \mathbb D_V v=V a .
 \quad}                                                           \tag{7}
$$
Indeed the old seventh residuals obey the
[three gauge equations](inflow.md#the-projected-identity).
Their terms cancel by $BA=-AB$ and
$G\widetilde A=-AG$ on the lowering tree at zero
explicit sites, with the old marked vector held separate.
All of $P,E,V$ have nonnegative vector change, so their
values on $D_7$ start after six. This proves (7).

## Removal of the fifth input

Use (4) and (5) of the [Jacobi comparison](jacobi-triple.md#the-ordered-source-comparison)
with $J^{\rm op},Z^{\rm op}$ on augmented coefficients and
$Y,R$ on the ordered input. They are constructed by gauge
degree, so below we specify when their use is justified.
For the **old** operators use only the constrained input
and the notation of [the inflow calculation](inflow.md).
One can choose the new operators on effective degree
eighteen by restriction from the new degree-nineteen
construction. The proof of the old-to-new comparison $N$
uses only their defining equations there, so applies to
this choice. Its identities on the old gauge cycles are
$$
 \begin{aligned}
 d_g^S N_0&=A J_0^{\rm old}-J_0^{\rm op}\widetilde A,\\
 Z_0^{\rm op}\widetilde A-A Z_0^{\rm old}&=\pi B_0 N_0 .
 \end{aligned}                                                     \tag{8}
$$
For these identities embed the shifted term as the first
component of the augmented term.

There is a canonical truncation by count that suffices to
use these operators, with no lower vanishing hypothesis.
First drop $GQ$ from $E^{\rm new}$ and $(\mathbb DQ,0)$
from $V^{\rm new}$ simultaneously. Equations (6) are
unchanged by exchange and anticommutation. Denote the
resulting entries by $E',V'$. Put
$$
 \begin{aligned}
 W&=\left[
 \left(\widehat\beta K_2+b,\;
                 d_S K_2+\beta K_0+s\right)\right]_{h\le4},\\
 V'&=W+\bar V,\qquad
 \bar f=f-\mathcal G W,\qquad
 \bar v=v-\mathbb D_V W .
 \end{aligned}                                                     \tag{8a}
$$
The high entry in $W$ is legitimate since $gu$ starts
at five. The fourth entry of $\bar V$ is just
$(\widetilde A u_5,0)$. It is a gauge cycle by the
zero-site gauge closure of the lowering tree and the
shifted fifth equation. There are no lower entries.
Thus (6) applies to $E',\bar V$ with $\bar f,\bar v$,
and (7) holds with bars as well. This separates **all**
possible entries of the lower residual without invoking
$J^{\rm op}$ on an unrestricted cochain of degree nineteen.
It does retain their effect through $\mathcal G W$ and
$\mathbb D_V W$. In particular the full $K_2$ through four
is still needed. Set
$$
 \begin{aligned}
 E^*&=E'+J^{\rm op}\bar V-Yu-AU_7-N_0D_7,\\
 P^*&=\pi P^{\rm new}-Z^{\rm op}\bar V-Ru-A M_6 .
 \end{aligned}                                                     \tag{9}
$$
Here $U_7$ is the ambient primitive of the old error and
$M_6$ is the old pure transport primitive as in the
[inflow](inflow.md#the-projected-identity). Then
$$
 \boxed{\begin{aligned}
 d_S E^*&=\bar f+J^{\rm op}\bar v-Y a,\\
 d P^*+\pi B E^*&=-Z^{\rm op}\bar v-Ra .
 \end{aligned}}                                                    \tag{10}
$$
In (6) the fourth component of $Vu$ is zero. Hence
$\bar v$ vanishes through four. At five $\bar v_5$
is an augmented gauge cycle by (7). Its effective skew
degree is nineteen, and $\bar v_6$ has degree eighteen.
The levels needed by the four operators are
$$
\begin{array}{c|c|c}
 \text{input}&\text{effective skew degrees}&
                         \text{highest explicit vector counts}\\\hline
 \bar V_{4,5,6}&19,18,17&2,1,0\\
 \bar v_{5,6}&19,18&1,0\\
 u_{5,6}&15,14&1,0\\
 a_6&15&0
\end{array}
$$
They all lie within the operator ranges. In particular the
spinor line of (10) holds **through six**. To check signs,
$d_S(J^{\rm op}\bar V)=\mathcal G \bar V
  +J^{\rm op}\mathbb D_V \bar V$, while
$d_S(Yu)=(E+J^{\rm op}V)u+Ya$ through six.
For the old errors the net term on differentiating
$E'+J^{\rm op}\bar V-Yu$ at six is
$-AE_7-J_0^{\rm op}\widetilde A D_7$, canceled by
$d_S(-AU_7-N_0D_7)$ using (8).
In the pure equation the corresponding seventh term before
$-A M_6$ is differentiated is
$$
 -A\pi_{11}(P_7-B_0U_7)
      +(Z_0^{\rm op}\widetilde A-\pi B_0 N_0)D_7
                         =-A d_X M_6 .
$$
This is precisely $d(-A M_6)$ with opposite sign, by the
commutator on closed metric currents. The $Y$ and $R$ terms
cancel by (5) there. This proves (10).

Thus the differentiated forcing in (10) has no unknown
$u_5,u_6,Q,L_2$ or $K_2$ at five or higher if $b$ is taken
on lower inputs. In
particular one can use $b=0$ for the operator forcing.
Changing $b$ by $w$ supported at five and above adds $G w$ to $f$ and
$(\mathbb D w,0)$ to $v$. The right sides of (10)
then change by
$$
 d_S J^{\rm op}(w,0),\qquad
       -d Z^{\rm op}(w,0)+\pi B J^{\rm op}(w,0),
$$
respectively, whenever $w$ is in the operator range.
These are exactly the changes in the left sides.

The [sign replay](coupled.py) expands both the raw
differentiation and the old corrections. It checks the
independent changes of $b$, the source signs and every
listed operator degree.

~~~sh
python3 -IB coupled.py | cmp - coupled.log
~~~
