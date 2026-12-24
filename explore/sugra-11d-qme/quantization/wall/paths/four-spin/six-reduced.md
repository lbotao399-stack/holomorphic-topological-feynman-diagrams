# The remaining six-spinor source at determinant nine

Use the [common boundary](mark-removal.md) and the
[three further rows](high-mark.md). Write $P,Z,C,Y$ for the actual
ninth insertion on zero, two, four and six spinors. With $(i)$
denoting substitution of the spin metric in $i$ old metric currents
$D$, put
$$
 \begin{aligned}
 Z'&=Z-P^{(1)},&
 C'&=C-P^{(2)}-(Z')^{(1)},\\
 Y'&=Y-P^{(3)}-(Z')^{(2)}-(C')^{(1)} .
 \end{aligned}
$$
Write $d_S$ for abelian-spinor gauge variation and transport,
$\beta$ for skew substitution by $Q=[\Psi,\Psi]/2$, and
$\delta=\beta-\beta_D$ for the substitution away from the old
metric slots. Use the [symmetric traces](five-source.md) on
$F=\partial A$, the skew first jet. The marks $B_j,E_j$ have one
and two $Q$ entries respectively and $j$ entries $F$. The fourth
trace $C_4$ has only $F$ entries.

There is a common choice for the five [physical equations](../../../odd/through-nine.md)
at seventh order and the [full tenth pair](high-ten.md) such that
$$
 \begin{aligned}
       & P_{h<8}=Z_{h<7}=0,\qquad C(h)=0\quad(h<6),\\
       & (d_SY)_{h\le5}=0,\qquad
         (d_SY')_{h\le7}=-\delta C'(6).
 \end{aligned}                                                     \tag{1}
$$
Here $h$ counts vectors. The last right hand side has **only six**
vectors. Its four possible products, allowing derivatives on the
whole factors, are
$$
\begin{array}{c|c|c}
 \text{marks}&\text{number of }D&\text{number of }C_4\\\hline
 [Q,Q,Q,F]_4&5&0\\
 [Q,Q,Q,F,F,F]_6&4&0\\
 [Q,Q,Q,F]_4&3&1\\
 E_2 B_3&3&0
\end{array}                                                        \tag{2}
$$

## Actual equation and free right hand side

In the [free representatives](six-free.md) the reductions leave
$C'(7)=0$ and
$$
 C'(6)\in
 \operatorname{span}\big\{ E_2 D^5,\ E_4 D^4,\ E_2 C_4 D^3,\ B_3 B_3 D^3\big\}
$$
on unrestricted labelled jets.
The metric terms in $C$ through seven now reduce to $(Z'_7)^{(1)}$.
For the three replacement terms in $Y$ their abelian gauge variations
are respectively
$$
 -\beta_D P^{(2)},\qquad -\beta_D(Z')^{(1)},\qquad
 -\beta_D C' .
$$
Indeed every choice of the varied slot and the remaining spin
metric slots occurs once. Transport of the three terms gives
$0,-(\delta P)^{(2)},-(\delta Z')^{(1)}$ by the two free equations.
The nonmetric substitution commutes with each disjoint replacement.
Subtract these six contributions from $d_SY=-\beta C$ to give (1).
In particular the transport of $C'(6)$ has not been set to zero.

The [variation on three brackets](six-source.md#the-source-on-free-coefficients)
has
$$
 \begin{aligned}
 \delta E_2&=\tfrac23\partial[Q,Q,Q,F]_4,&
 \delta E_4&=\tfrac43\partial[Q,Q,Q,F,F,F]_6,\\
 \delta C_4&=4\partial B_3,&\delta B_3&=\tfrac32\partial E_2 .
 \end{aligned}
$$
Use the odd product rule on labelled factors before identifying
their arguments. This gives (2), with no assumption on momentum
within a product. Its transport differential is zero by
$d_X\delta C'(6)=-\delta d_XC'(6)=\delta^2 Z'_7=0$.
The last zero uses $\partial^2=0$ on each varied factor and the
odd cancellation between distinct factors. Its abelian gauge
differential is zero by covariance of each whole mark. Both
statements hold on the free expression before evaluating the
three brackets.

## The four-spinor equation at ten

In the tenth equation write $R$ for the six-to-four hexagon and $G$
for the four-to-two hexagon. The contribution of the three metric
terms subtracted from $Y$ can be kept in ordinary pairings. In
each marked pair the matrix is the spin metric or a single skew
action. A closed component in $R$ has at most six skew actions,
so its scalar trace gives the actual result. The
[exchange cancellation](six-contact.md#the-source-before-evaluation)
applies to all three terms, including the full jet of each mark.
On the remaining actual coefficient,
$$
 (d_S R(Y'))_{h\le7}=R(\delta C'(6))_{h\le7},\qquad
              G R(\delta C'(6))=0 .
$$
The right hand side has the ordinary lift just described, since
(2) again uses only individual bracket pairs. The last equality
holds formally. In particular the only contribution of $H_9$ to
$(TH_9)^{[4]}$ through four vectors is $R(Y)$.
At five retain also the [tree](../../inserted.md#three-operations)
replacing one vector of $C(6)$ by two skew metric currents.
The two-spinor term starts at seven and cannot contribute there.

For the simultaneous choice use the full changes
$-dU,-TU,-T_2U,-T_3U$ on the four actual wall orders for each
primitive $U$, with $d$ here the full exceptional differential.
No quadratic change in $U$ occurs through twelve. The lowest
pure and two-spinor terms removed at nine belong to the existing
[allowed input](next-projection.md). The change deletes complete
free rows, including their metric partners, from the
[two coupled projections](nine-joint.md). The earlier projected
identities apply with those input coefficients zero. In particular
one must use the new tenth defects including $-TU$ in the
[recomputation](matching.md#recomputing-the-lower-solution),
repeat the closed bulk changes there and use the resulting
twelfth coefficients. The odd tenth reduction and
[high Clifford correction](high-ten.md) apply on this choice,
since the eighth four-spinor row and ninth two-spinor row remain
in their allowed spaces and every lower mark still has just a
metric or one skew action per pair. The prescribed eighth-row
difference in the lowering tree remains part of that calculation.

This gives the reduced actual source. The homogeneous part of
$Y'$ through five still enters $R(Y')$. The ordinary lift of
$R(\delta C'(6))$ does not specify a lift of $R(Y')$.
