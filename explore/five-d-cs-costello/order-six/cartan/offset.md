# Moving one exterior corner onto the chain

On the original one-corner forms the following four signs are
strict on every positive length setting.
$$
                 \boxed{T[1102],T[1724]>0,\qquad
                               T[1601],T[1548]<0.}
$$
These cases again use the [quartic contraction](quartic.md).
This time one end of the chain is exterior. A third null
column replaces one of the two-coordinate factors.

## Graphs and transfers

Start with the graphs of [the previous calculation](quartic.md#the-common-matrix)
including the exterior triangle. On 1905 use the graph of 802,
on 647 the graph of 794. Keep the names $P,P_1,P_2,Q$ on the
chain and $J,L$ on the other two vertices. Change the exterior
face from $A,C,B$ to $A,P,B$, discarding the three edges of
the new exterior triangle. Thus $C$ is now interior.
The [exact check](offset.py) verifies the chord lists.

After eliminating $P_1,P_2$ the grounded matrix $M$ has order
$C,Q,J,L$. As before use $D=M^{-1}$, $\Delta=\det M$,
$U$ for the full grounded determinant, $X_*$ for the chain
weight product and $m=X_*/\det N$ for the transfer through
the two intermediate vertices. Here $N$ is their principal minor.
The effective weights are
$$
 CQ=c,\quad CL=e,\quad QJ=u,\quad QL=f,\quad JL=k,\quad CJ=0.
$$
Write $X,Y,Z$ for the harmonic columns towards $A,P,B$ respectively,
so for positive parameters
$$
 MX=(i,0,0,ai)^t,\quad MY=(0,m,y_J,y_L)^t,\quad
 MZ=(z_C,z_Q,g,0)^t.
$$
Define
$$
 b=\frac{a M_{CC}+e}{c},\quad
 \theta_E=\frac{M_{LL}+ae+bf}k,\quad
 \theta_B=\frac{a z_C+b z_Q}g,\quad
 w(\theta)=(-a,-b,\theta,1)^t .
$$
Let $w=w(\theta_E)$ on 1905 and $w=w(\theta_B)$ on 647.
Use $w'$ for the opposite choice and $n=Mw$, $n'=Mw'$.
Both columns have zero $C$ entry and annihilate $X$.
The $E$ column is zero at $L$ and the $B$ column annihilates $Z$.
The corresponding maximal minors of $(e_C,X,e_L)$ and
$(e_C,X,Z)$ are the entries of these columns, with alternating
signs and a common sign, times
$$
                  \rho_E=ick/\Delta,\qquad \rho_B=icg/\Delta .
$$
Write $\rho,\rho'$ in order of use. For a third null column set
$$
 b_*=\frac{M_{JJ} y_L+k y_J}{M_{JJ}m+uy_J},\quad
 v=(-a,-b_*,(k-u b_*)/M_{JJ},1)^t,\quad R=Mv.
$$
Then $R$ has zero $J$ entry and annihilates both $X,Y$. Its
minor factor for $(e_J,X,Y)$ is
$\rho_R=i(M_{JJ}m+u y_J)/\Delta$.
All three factors follow as before by transforming the columns
by $M$ and taking the cofactor at $L$.

## Positive Gaussian factors

Set
$$
 F=R^tw=R^tw',\quad E=w^tMw',\quad
 \Phi=w^t M w-n_Q n^tY/m.
$$
All are positive. Indeed $b>a$ and
$-n_Q=b M_{QQ}-ac+u\theta+f>0$. Thus
$$
 \Phi=\theta n_J+n_L-(\theta y_J+y_L)n_Q/m>0
$$
because $\theta n_J+n_L$ is the positive quadratic form on the
$J,L$ block at $(\theta,1)$ plus $(bu)\theta+ae+bf$.
To see $E>0$ use the $E$ choice on the left. Then
$n_J>0$, $n_C=n_L=0$ and $-bn_Q>0$.
Finally replace $\theta$ on the left by $(k-u b)/M_{JJ}$.
This leaves the pairing with $R$ unchanged since $R_J=0$.
Applying $M$ now gives zero $C,J$ entries. The other entries are
$$
 -b(M_{QQ}-u^2/M_{JJ})+ac-f-uk/M_{JJ}<0,\qquad
 M_{LL}-k^2/M_{JJ}+ae+b(f+ku/M_{JJ})>0 .
$$
Here $M_{QQ}-u^2/M_{JJ}>c$ by elimination of $J$.
Pair these two entries with $-b_*,1$ to get $F>0$.

Put $\lambda=1+aY_L/Y_C$, $\eta=a+Z_C/Z_L$. Take the following
three columns depending on the motion.

| Motion | First | Second | Third |
|---|---|---|---|
| $A$ away from $B$ | $(e_L-(Y_L/Y_C)e_C)/\lambda$ | $R/F$ | $e_L$ |
| $A$ away from $P$ | $((Z_C/Z_L)e_L-e_C)/\eta$ | $R/F$ | $-e_C/a$ |

All three pair to one with both $w,w'$. With metric $D$ both
products involving $R/F$ are $1/F$. The other product is strictly
positive as well. Its numerator up to positive factors in the two
rows is respectively
$$
 \begin{aligned}
 Y_C D_{LL}-Y_L D_{CL}&=c(m M_{JJ}+u y_J)/\Delta,\\
 Z_L D_{CC}-Z_C D_{CL}&=
       [z_Q(f M_{JJ}+ku)+g(k M_{QQ}+uf)]/\Delta
 \end{aligned}
$$
by complementary minors. Denote the sum of the three products by
$\Sigma$.

## The four densities

The common unit, using the corresponding $\Sigma$, is
$$
 \frac{Y_C Z_L\,\rho^2\rho'\rho_R\, m^2}
         {8\pi^3 U^{5/2} X_*}\,\big(6+(\Phi+2E)\Sigma\big).
$$
The signed multipliers are
$$
           ai\lambda F/Z_L\quad (1102,1724),\qquad
          -i a\eta F/Y_C\quad (1601,1548).
$$

Here are the modifications to [the four-terminal proof](quartic.md#why-the-two-null-columns-enter).
Use the same ordinary chain stresses with $V=B$ on 1905 and
$V=L$ on 647. Use the chart $V=(0,0), P=(1,0), J=(0,1)$.
The area unit is $\rho |n_Q|$ and $Q$ has first coordinate
$p=n^tY/n_Q$. Indeed $Q$ is an affine combination of $P,J,V$,
with $X,Z$ vanishing at $P$ and $Y_P=1$. The chain columns
sum to $-n/(p n_Q)$ since $P$ is now grounded.
Consequently the sum of inverse ordinary coefficients is
$1/(mp)$ as before, with
$$
          \gamma=-1/(p n_Q),\qquad \Xi= p n_Q^2/m.
$$
The remaining matrix supported on $C,Q,J,L$ is
$K=M-nn^t/\Xi$, using the chain's $P,Q$ entry $-m$
before grounding. Its $CJ$ entry vanishes.

At fixed positions choose three chain weights and the three
entries $K_{CL},K_{QJ},K_{QL}$, a unit triangular change from
the corresponding weights up to signs. Solve first for the
chain spokes at $P_1,P_2$, then at $J$ for its edge towards $P$
and its edge towards the other vertex of $\{B,L\}$.
The triangle area for this pair is $\rho' |n'_Q|$.
At $Q$ solve for its edges towards $C,B$, with area
$\rho_R |R_L|$. Finally solve at $C$ for $CA,CB$ and at $L$
for $LP,LA$ with areas $Y_C,Z_L$.

For the terminal columns use first the $CL$ variation. As before
its entries lie on $C,L$ and are
$(Y_L/Y_C)\xi_C-\xi_L$ and $(Z_C/Z_L)\xi_L-\xi_C$ for the terminal
Gaussian argument $\xi$. The $J$ row in the next variation is
$n'$ since its $C$ entry vanishes and the missing-edge conditions
are $JA$ and either $JB$ or $JL$. Take the third variation with
zero $J$ row. Its $Q$ row can be chosen equal to $R$, by the
missing $QA,QP$ edges. Replacing the two parameters by these
directions costs the divisor $|n'_Q R_L|$. In the four-column
determinant the resulting two row factors are exactly
$(n')^t\xi$ and $R^t\xi$.

For motion away from $B$ or $P$ use respectively the $L$ or $C$
diagonal change $-ai/Z_L$ or $-i/Y_C$, by the $LB$ or $CP$
equation. These changes leave the chain stresses fixed.
The determinant thus again uses the three columns in the table
and $(n')^t\xi$. The [six-argument pairing](quartic.md#six-gaussian-arguments)
gives $6+(\Phi+2E)\Sigma$. The scale factor
$\gamma^2 (mp)^2=m^2/n_Q^2$ cancels the $n_Q^2$ from the two
chain areas. The two divisors above cancel the other two minor
entries, giving exactly the displayed common unit.

All generic denominators have disappeared in the positive
formulas. Orient by unit weights and extend by continuity.
The [original Pfaffian check](offset.json) gives the densities
times $8\pi^3 U^{15/2}$ in order 1102, 1724, 1601, 1548 as
$$
              23696760750,\quad15847933110,\quad
                          -65334172500,\quad-41410027980 .
$$

~~~sh
python3 -B offset.py | cmp - offset.json
~~~
