# Pole bounds on the three coupled inputs

Use the [three equations](mixed-four.md) before restriction to the noncubes. Write $P$ for the total pole order in $f,\alpha,\beta,\rho$, excluding the rotation pole, and $L$ for [signed length](mixed-length.md). The three inputs admit **simultaneous changes by boundaries**, preserving the output $v$, with
$$
\begin{array}{c|c|c}
 T & P\text{ on }u_T,\quad -5\le L\le-3
   & P\text{ on }\gamma^2u_T,\quad -1\le L\le1\\ \hline
 7 &\le16&\le12\\
 9 &\le20&\le16\\
11 & &\le20
\end{array}
$$
For the output **class** one can also use $P\le20$ in the blank entry. Deleting the two lowest rotation poles of $u_{11}$ changes $v$ by the differential of their sum in $\ker\gamma^2$, up to sign. Through $L=-3$ the only part left is at $L=-3$, rotation pole three and vector grade zero. Higher lengths are unnecessary by the [difference argument](mixed-one.md#the-cutoff-for-the-joint-output).

## Why the inhomogeneous equations give these tests

Use $\partial=\partial_0+\epsilon\partial_1+\epsilon^2\partial_2$ modulo $\epsilon^3$ and put $Y=u_7+\epsilon u_9+\epsilon^2u_{11}$. Then
$$
             \partial Y=\epsilon^2v,\qquad
             \partial(\gamma^2Y)=0 .
$$
The operators preserve or increase length. In the [varied pair coordinates](mixed-four.md#the-letters-before-fixing-a-cubic) each coefficient is a derivation on regular letters before the Laurent rule. Thus it raises $P$ by at most one. Differentiating an exterior letter or a regular coefficient cannot raise $P$. The rotation curvature is closed in these same coordinates.

First normalize $u_7$ through the three stated lengths by the homogeneous calculation below. Use its primitive in the **full** differential, including the resulting changes of $u_9$ and $u_{11}$. Then $\partial_0u_9=-\partial_1u_7$ has no source above $P=17$ through these lengths. The calculation for $u_9$ only uses equations at $P\ge20$ and the immediately higher pole equations. Use its primitive in the full differential as well.

Next normalize $\gamma^2Y$ in the same order. Its ordinary degrees are now $D=T+12$. The first two leading pole blocks at each $T$ have dimensions $1,9$ and incoming ranks $1,9$ by the [replay](mixed-top.log). This gives $P\le12$ at $T=7$. The next equation has source only through $P=13$, giving $P\le16$ at $T=9$. The last source
$$
        -\partial_1(\gamma^2u_9)-\partial_2(\gamma^2u_7)
$$
therefore has $P\le17$. The [entire table through $P=18$](mixed-top.md) applies to $\gamma^2u_{11}$, including its bound of one at the first possible pole $P=20$. At $P=19,18$ the tabulated bounds require first reducing all higher poles to zero.

For each primitive used on $\gamma^2Y$, increase every rotation pole in it by two and use the resulting primitive on $Y$. Multiplication by $\gamma^2$ commutes with $\partial$, so this realizes exactly the desired change, preserving $v$ by $\partial^2=0$. The primitives on $\gamma^2Y$ start at length $-1$. Their lifts start at $-3$. The [length-preserving action](mixed-length.md#the-two-leading-pole-maps) on a lifted primitive with rotation pole three can give poles three and two. The latter term would be invisible after multiplication by $\gamma^2$.

To keep both bounds, in the first normalization put the highest retained pole ($16$ or $20$) in simple-rotation form at all three lengths. Thus $\gamma^2u_T$ starts at least one pole lower at $L=-1$. Its primitives at this length can be taken at most at this lower pole. Indeed the translation and leading rotation corrections at pole $P$ use primitives at $P-1$, and the remaining boundary uses a scalar at $P$ with the two translation duals. The differential of the lift raises $P$ by at most one. Later lengths cannot affect $L=-3$. At $T=9$ the changes from the lifted $T=7$ primitive likewise have pole at most $16$ at this length. This proves simultaneity of the bounds.

## The first three lengths at $D=T+8$

At the current highest pole use the [two translation residues](mixed-zero.md#the-pole-page) and the leading rotation equation. At each of the three lengths this reduces the top component to a simple rotation pole and one vector of grade $0,1,2$ respectively. The corrections are made in increasing length. The [pole argument](mixed-top.md#one-more-compatibility-equation) shows that higher length terms from the two earlier steps have no source above this same pole. In particular we can descend in $P$ jointly. At grades zero and one we retain $p=x(U)$ and $w=\chi(V)$, with $x(S)=0$ and $w$ independent of $F=D_f$. If these data vanish, the [grade-one elimination](mixed-lift.md#polynomial-elimination) and the [higher-grade bracket equation](mixed-length.md#the-next-pole-equation) remove the whole pole. The latter uses the correction from one pole lower.

For each of $T=7,9$ the [character](mixed-zero.md#the-finite-characters) gives, at $f$ pole $r$, Hessian derivative degree $s$ and regular factor count $k$,
$$
  s=P-3-r,\qquad k=P-4,\qquad
  \eta=2T+7-P-r,\qquad \omega=-r-3
$$
on $p$. Here $\eta$ and $\omega$ are the regular excess and shear weight on the regular coefficients and Hessian derivatives. The independent part of $w$ is in the weight $-1$ kernel of $S$ with $r=1$, $s=P-4$, $k=P-3$ and excess $2T+6-P$. Both spaces vanish above $P=2T+6$.

To solve for $w$, take $q_l=x(T_l)$ from the [adjacent equations](mixed-zero.md#the-pole-page). At $F=0$, $q_{i-1}$ is a lowest vector of weight $-i-3$. A particular solution to the shear equation is the sum over $i\ge3$ of
$$
 \sum_{j=0}^i c_j K_{i-j,j}R^{j+1}\big(q_{i-1}|_{F=0}\big),
 \qquad c_0=\frac{i(i+1)}{i+3},\qquad
 c_{j+1}=\frac{j+1}{(j+2)(i+2-j)}c_j .
$$
Here $R$ is the [raising operator](mixed-top.md#rank-calculation). Applying $S$ cancels consecutive terms and gives $i(i+1)K_{i,0}q_{i-1}|_{F=0}$. Add the independent kernel to this solution. A scalar primitive $\phi$ in $\ker S$ contributes the pair $(U\phi,(V\phi)|_{F=0})$ before subtracting the particular solution. It carries the two translation duals and the simple rotation pole. Its action is the coefficient action on the [Rees quotient](mixed-lift.md#the-binary-actions), since terms with a supported factor in the translation trace lower $P$. Discarding the second component of this boundary would generally change the rank.

Here are the two identical sets of bounds, ordered by decreasing $P$. The two dimensions preceding the incoming rank are those of $p$ and the independent part of $w$. After the incoming rank the entries are successive upper bounds.
$$
\begin{array}{c|r|r|r|r|r|r|r}
 2T+6-P&\ker S^2&\ker S\text{ on }w&\text{incoming}
        &\text{adjacent}&\text{grade one}&V_2&C_2\\ \hline
 0&2&0&2&0&0&0&0\\
 1&12&2&14&0&0&0&0\\
 2&57&7&62&0&0&0&0\\
 3&209&23&211&9&3&0&0\\
 4&689&76&674&35&9&4&3
\end{array}
$$
The [rank calculation](mixed-top.py) uses the two coordinates $p$ and $w$ minus its particular solution, reducing the incoming columns before the candidate columns. Their combined rank modulo $1000003$ reaches the full two-character dimension. Thus the retained columns span modulo boundaries over the rationals. The remaining tests are rational polynomial equations on their linear combinations, including both [grade-two tests](mixed-top.md). The generator lists at different weights are compared after division by common powers of $\Delta$. Equal reduced lists at the same $2T+6-P$ use the same linear equations. Each original character dimension is checked independently. Run `python3 -IB mixed-top.py | cmp - mixed-top.log` with Python FLINT.

## The leading length

At $P=16$ for $T=7$ and $P=20$ for $T=9$, **at most one coefficient of length $-5$ remains** modulo boundaries. To see this, keep the full space satisfying the tabulated necessary equations before dividing by the incoming columns. Its dimension is at most $674+3=677$, since the $674$ selected boundary columns and the $91$ other pivots span the original $765$ coordinates and the latter leave only three after the equations. Each boundary satisfies the tests because its two translation duals and simple rotation pole kill the pole-raising differential.

In the fibre $p=0$ the $76$ candidate columns on $w$ have independent restrictions modulo the prime. The same rational equations on this fibre have kernel dimension $45$. This is a kernel of the tabulated tests only. Its dimension is subtracted when projecting their solution space to $p$. The restrictions of the $U\phi$ alone have rank $631$ modulo the prime. Hence after projection the dimension modulo incoming boundaries is at most
$$
                          677-45-631=1 .
$$
The [recursion for $q_l$](mixed-zero.md#the-pole-page) recovers the whole first length at this pole from $p$. These are bounds at the first remaining pole. The lower poles retain the changes from all preceding reductions.

## Both rotation poles of the output

Use $[\gamma^j]$ for coefficient extraction, also on the regular derivation $\partial_0$. It fixes $\gamma$. A common primitive $b\in\ker\gamma^2$ on the noncubes must solve
$$
\begin{aligned}
 [\gamma^{-2}]v&=([\gamma^0]\partial_0)([\gamma^{-2}]b),\\
 [\gamma^{-1}]v&=([\gamma^0]\partial_0)([\gamma^{-1}]b)
                  +([\gamma^1]\partial_0)([\gamma^{-2}]b).
\end{aligned}
$$
These two equations together suffice, including the Čech differential on the chosen cover. The second uses the same double-pole primitive as the first. The input bounds determine the class only for triples obeying the full equations. Truncating their higher lengths need not give the coefficients of a closed $v$.

After the [overlap reductions](mixed-trace-three.md) at $k=3$, the first equation still requires testing the $66$ spanning coordinates of deviation degree $-1$ at rotation pole two. In the second equation the $335$ simple Hessian poles of degree zero and the single Hessian double pole of degree $-1$ include the induced changes. The pole bounds here do not set any of these output coordinates to zero.
