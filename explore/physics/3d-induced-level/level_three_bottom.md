# Passing the last count in degree three

Use the [nonzero-level conventions](level_three.md) with charges
$(1,b)$, $b(b^2-1)\ne0$ and rescaled level $k\ne0$.
At spin $a+4$ and count $a$ the associated graded of the **full**
relative degree-three group has dimension one for
$$
 4\le a\le 8,\qquad
 a=9\quad\text{if }b\notin\{2,-2,1/2,-1/2\}.
$$
At zero bare level after the quantum differential the same pieces
vanish. This extends the [count comparison](level_three_lift.md#a-difference-between-the-count-filtrations)
by one count for every allowed charge ratio. It uses a correction at
count zero. The assertion compares the filtrations and makes no
inference about equality of the total dimensions.

## The obstruction at count zero

Write $Q=D+kC$ for the classical nonzero-level differential.
Let $L$ be the relative double-pole complex, $L_h$ its piece of
count $h$, and $L_{\ge4}$ the quotient discarding counts below
four. Lift a degree-one cycle $R$ on this quotient to its ordinary
sum of terms $\widetilde R$ in counts at least four.
As $Q$ drops count by at most one, $Q\widetilde R$ is supported
at count three. Ordinary differentiation in the variable $B_0$
commutes with $Q$. Thus
$$
 \omega(R)=\partial_{B_0}^{\,3} Q\widetilde R
$$
is closed of degree two at count zero. If its class there vanishes,
the candidate $\partial_{B_0}^{\,3}\widetilde R$ is made into a full
pole cycle by subtracting a primitive at count zero. This lowers the
spin by three. The obstruction map commutes with total differentiation
$\partial$, since $\partial_{B_0}$ does and $\partial$ preserves count.

Here is an exact description of the target. At count zero introduce
the positive logarithmic jets
$$
 u_j=\partial^j\log\phi_1,\qquad v_j=b^{-1}\partial^j\log\phi_2,
 \qquad j\ge1.
$$
These mean polynomials in the normalized jets
$\phi_{i,d}/p_i$, where $p_i=\phi_{i,0}$, by formal Taylor expansion.
No logarithm of a constant is needed. Each change of variables is
triangular and invertible. The gauge differential sends both $u_j$
and $v_j$ to $c_j$. In this count and neutral flavour the localized
algebra is
$$
 S=\mathbb C[u_j,v_j:j\ge1]\otimes\Lambda(c_j:j\ge1).
$$
Write $S_u,S_v$ for the subcomplexes using just one family of jets,
with the same positive ghosts. Then $L_0=S/(S_u+S_v)$ because terms
without a pole in one scalar constant use no jets of that species.
All three polynomial complexes have zero cohomology in positive
degrees. Indeed pair $u_j,c_j$ on $S_u$ and on $S$ with $v_j-u_j$
held fixed. On $S_v$ pair $v_j,c_j$ instead. Replacing each ghost
by its paired variable gives a contracting homotopy upon division
by the total paired degree.

For clarity the two short exact sequences are
$$
 0\longrightarrow S_u+S_v\longrightarrow S\longrightarrow L_0\longrightarrow0,
 \qquad
 0\longrightarrow\Lambda(c)\longrightarrow S_u\oplus S_v
 \longrightarrow S_u+S_v\longrightarrow0 .
$$
The last sequence uses the anti-diagonal and addition. The connecting
maps therefore identify $H^2(L_0)$ with the degree-four exterior
space $\Lambda^4(c)$ at every spin. Concretely differentiate a lift,
split the result into its $u$ and $v$ parts, then differentiate the
$u$ part. Terms depending only on ghosts can be assigned either way.
In this convention the contribution of $u_rv_s$ times any spectator
ghost pair is $c_rc_s$ times that pair. Only terms of total jet
polynomial degree two can contribute, as the result is independent
of the $u,v$ variables.

## Corrections with zero partner curl

Take the degree-three dual polynomial and the
[simple-pole lifts](level_three.md#the-two-rows-on-the-quotient)
$$
 P=-bX^3-3bX^2Y+3XY^2+Y^3,\qquad R_j=U_4(P)c_j,\qquad j\ge4.
$$
The operators $\partial_X^d+b\partial_Y^d$ kill $P$ for $d\ge2$.
The initial divided power $B_0^4/4!$ is the only term that can
produce the obstruction. Its contribution on poles is
$k c_1 W(P)c_j/(p_1p_2)$. The bilinear part in logarithmic jets is
obtained by multiplying $k c_1 c_j$ by
$$
 b\left(-\frac b4u_4v_1-\frac b2u_3v_2
                   +\frac12 u_2v_3+\frac14u_1v_4\right).
$$
The two terms touching index one vanish on passage to four ghosts.
The other two give
$$
 [\omega(R_j)] \longmapsto
 \frac{k b(1+b)}2\,c_1c_2c_3c_j.
 \tag{1}
$$
In particular the factor is nonzero under the standing assumptions.

These classes and their total derivatives span the target at every
spin through thirteen. There are no four-ghost words below spin ten.
Write $[i,j,l,h]=c_ic_jc_lc_h$ for the following short verification.
At spins ten and eleven use $[1,2,3,4]$ and $[1,2,3,5]$. At spin
twelve use $[1,2,3,6]$ and
$\partial[1,2,3,5]=[1,2,3,6]+[1,2,4,5]$.
At spin thirteen the three rows in the basis
$[1,2,3,7],[1,2,4,6],[1,3,4,5]$ are
$$
 \begin{pmatrix}1&0&0\\1&1&0\\1&2&1\end{pmatrix},
$$
from the word ending in seven, the derivative of the one ending
in six, and the second derivative of the one ending in five.
Consequently one can cancel the obstruction of any input in this
range by subtracting a linear combination of the $R_j$ and their
derivatives before lowering. These corrections have no partner
and thus do not change any partner curl.

## Detecting the top count

Let $e$ be the [nilpotence index](../../../notes/reviews/2026-12-13-level-three.md#a-different-linear-section)
of $h_1$ on the curl ring. It is eight at $b=\pm2,\pm1/2$ and
nine otherwise. For $4\le a\le e$ choose a functional on $N_{a-1}$
nonzero on $h_1^{a-1}$. By the [lift theorem](level_three_lift.md)
it gives a degree-one cycle on $L_{\ge4}$ of spin $a+7$.
Its partner curl at count $a+3$ pairs with $(-h_1/k)^{a-1}$ and
is nonzero. Remove higher counts by classical boundaries, using
the [vanishing below excess four](pure_three.md). Boundaries do
not change the partner curl at any count because their partner
part is a gradient. The corrections above have count at most seven
before lowering, and $a+3\ge7$.

The corrected input gives a full pole cycle of spin $a+4\le13$
and count at most $a$. Its top partner curl is still nonzero,
since lowering three times sends
$B_0^{a+2}/(a+2)!$ to $B_0^{a-1}/(a-1)!$ and commutes with
partner replacement. By the natural
[two-pole map](pure_bound.md#localizing-the-two-scalar-constants)
this yields an ordinary degree-three class. Restricting to the
quotient of counts at least four detects the top curl, since the
map there is a filtered isomorphism. The classical leading dimension
is one, proving exactness. The same classical line in the quantum
theory is hit from count $a+2$ by the
[injective two-loop map](pure_bound.md#detecting-every-source-with-at-least-five-counted-letters).

The [replay](level_three_bottom.py) uses the full logarithmic jet
polynomials and the two successive differentials. The
[receipt](level_three_bottom.json) includes spin fourteen, where
this correction family alone has rank four on five target words.
No conclusion at spin fourteen follows from that rank loss.

~~~sh
python3 -B level_three_bottom.py | cmp - level_three_bottom.json
~~~
