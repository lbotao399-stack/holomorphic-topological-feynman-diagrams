# Complementary roots with two dynamical nodes

**[P+C]** Consider the [twisted integrand](twist.md) with
ranks $r,n$, signed levels $(k+h,-k)$ and $k>0$.
A change of the second node gives
$r,n'=2r+k-n$ and levels $(h-k,k)$.
At regular Bethe roots the complement map preserves the
first-node equations as functions. The full contributions
at genus $g$ differ by one vacuum-independent sign, computed below.

Use the sign and source conventions of [the flux calculation](twist.md).
Take $a,b$ to be the two $A$ fugacities and $c,d$ the inverses
of the two $B$ fugacities, so $ab=cd=P$. Choose the doublet
square-root products to be $\sqrt P,1/\sqrt P$.
For a first-node holonomy $x_i$ and second-node variable $v$ put

$$
 D_i(v)=(v-a x_i)(v-b x_i),\qquad
 N_i(v)=(v-c x_i)(v-d x_i).
$$

The two doublet determinants before their exponents are
$\sqrt P x_i v/D_i(v)$ and $\sqrt P x_i v/N_i(v)$.
With topological fugacities $\xi_1,\xi_2$, the Bethe operators
on the first and second nodes are

$$
 \Pi_i=\xi_1 x_i^{k+h}\prod_{v\in S}\frac{N_i(v)}{D_i(v)},
 \qquad
 \Pi_v=\xi_2 v^{-k}\prod_{i=1}^r\frac{D_i(v)}{N_i(v)} ,
$$

where $S$ is the chosen set of $n$ second-node roots.
All operators must equal one. The second equation selects
distinct roots of the monic polynomial

$$
 Q(v)=v^k\prod_{i=1}^r N_i(v)-\xi_2\prod_{i=1}^r D_i(v) .
$$

Work where all $2r+k$ roots are simple, nonzero and off the
matter poles. Keep the first-node holonomies distinct as well.

## The spectator equations

Let $S'$ be the complement. On exchanging $(a,b)$ with
$(c,d)$, take

$$
 \xi_2'=\xi_2^{-1},\qquad \xi_1'=\xi_1\xi_2^2/P^k .
$$

Then $\Pi_v'$ is the inverse of $\Pi_v$. For the first node,

$$
 \prod_{Q(v)=0}\frac{N_i(v)}{D_i(v)}
 =\frac{Q(c x_i)Q(d x_i)}{Q(a x_i)Q(b x_i)}
 =\frac{\xi_2^2}{P^k x_i^{2k}} .
$$

In the last equality the factors involving each $x_j$ cancel
by $ab=cd$,

$$
 \prod_{\alpha\in\{c,d\}}\prod_{\beta\in\{a,b\}}
   (\alpha x_i-\beta x_j)
 =
 \prod_{\alpha\in\{a,b\}}\prod_{\beta\in\{c,d\}}
   (\alpha x_i-\beta x_j).
$$

It follows that $\Pi_i'(S')=\Pi_i(S)$ even before imposing
the first-node equations. The logarithmic derivative matrix
after solving for the second node is therefore identical.
It is the Schur complement in the full Jacobian. Write $J$
for its determinant divided by the first-node vector product
$\prod_{i\ne j}(1-x_i/x_j)$.

## The complete weight

Let $X=\prod_i x_i$ and $V_S=\prod_{v\in S}v$.
Put $m=g-1$, $\nu=\eta+m/2$ for the second shift in
[the centre sector](twist.md), and assume the four tests
$(k+h)\eta,r\eta,k\nu,n\nu\in\mathbb Z$. The dual tests
hold at the same $\eta$ since $(h-k)\eta=(k+h)\eta-2k\nu+km$
and $n'\nu=2r\eta+rm+k\nu-n\nu$.

At a second-node root the logarithmic derivative of $\Pi_v$
is $-vQ'(v)/(\xi_2\prod_i D_i(v))$. Multiplication by all
inverse $A$ factors for this colour gives

$$
 -\frac{Q'(v)}{\xi_2 P^{r/2} X v^{r-1}} .
$$

In the dual it gives $Q'(v)/(P^{r/2}X v^{r-1+k})$,
using the root equation. Moreover

$$
 \frac{\prod_{v\in S} Q'(v)}
      {\prod_{v,w\in S,\ v\ne w}(1-v/w)}
 =V_S^{n-1}\prod_{v\in S,\ w\in S'}(v-w) .
$$

Let $L=(n-r)m-k\nu$, an integer. The electric contribution
including the classical insertion (2) of [the twist](twist.md)
is therefore

$$
 \begin{aligned}
 Z(S)={}&
 J^m(-1)^{nm}(\xi_2 P^{r/2}X)^{-nm}
 \left(\prod_{v\in S,\ w\in S'}(v-w)\right)^m\\
 &\times \xi_1^{r\eta}X^{(k+h)\eta}
        \xi_2^{n\nu}V_S^L .
 \end{aligned}
$$

The dual power of $V_{S'}$ is $(n'-r-k)m+k\nu=-L$.
The powers of $\sqrt P$ are unambiguous since $rnm$ and
$rn'm$ are even under the four tests. Dividing the dual by
the electric expression leaves

$$
 (-1)^{n(n'-1)m}
 \left(\frac{\xi_2 P^r X^2}{V_S V_{S'}}\right)^L .
$$

The constant coefficient of $Q$ gives
$V_S V_{S'}=(-1)^{k+1}\xi_2 P^r X^2$. Hence

$$
 \boxed{\displaystyle
 Z'(S')=(-1)^{n(n'-1)m+(k+1)L} Z(S).}
$$

For instance at even $k,n$ and $\eta=0$, the sign is
$(-1)^{m(r+k/2)}$. This compares the two specified
localization conventions. Background contact terms in a
physical duality must be put in the same convention.
At a vanishing spectator level the formula compares the
equations only. No zero-level duality is assumed.

The [replay](complement.py) first checks the polynomial
cancellation and exponents over the rationals. It then
forms both **full** logarithmic Jacobians directly at split
points over seven prime fields, testing both node equations
and 763 signed weights including ranks up to four on the
first node. These are algebraic controls on the identities.

[Results](complement.log) · [Counting the roots](branches.md) ·
[Genus-two character](characters.md)
