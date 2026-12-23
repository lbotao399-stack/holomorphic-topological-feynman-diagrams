# The highest poles of the last mixed input

Take $T=11,D=23$ at exterior count three, as after multiplication by $\gamma^2$ in the [joint output test](mixed-one.md#the-cutoff-for-the-joint-output). The [first signed length](mixed-zero.md) is $-1$. For the full classical differential $\partial_0$, the first length can be taken with $P\le20$, where $P$ excludes the rotation pole. At $P=20$ at most **one** leading coefficient remains up to boundaries.

Here are upper bounds at the first nonzero pole after descending from the highest ones. The incoming column is a lower bound on boundary rank. The last four columns are successive dimensions left by the tests, with the incoming pivots removed. The [joint calculation](mixed-poles.md) specifies the range in which this table also applies to the inhomogeneous input.
$$
\begin{array}{c|r|r|r|r|r|r}
 P&\ker S^2&\text{incoming}&\text{adjacent}&\text{grade one}&V_2&C_2\\ \hline
22&1&1&0&0&0&0\\
21&9&9&0&0&0&0\\
20&38&33&3&2&1&1\\
19&142&125&7&3&3&3\\
18&478&385&48&25&19&18
\end{array}
$$
For example the last line concerns a class whose first length has already been reduced below $P=19$. The calculation imposes necessary conditions and does not assert that any remaining coefficient lifts.

## One more compatibility equation

Use the [grade-one equations](mixed-lift.md), writing $w=\chi(V)$ and $w_m=\chi(W_m)$. We use the same change of basis on $W_m$ as there. For $V_2$ keep the [normalized Hamiltonian](mixed-anchor.md#normalization-and-the-binary-anchor). At $\gamma=0$ its binary part is
$$
         z^2t-z I_y+\int_0^t \{H,I_y\}(y,v)\,dv ,
             \qquad I=\int_0^t H(y,v)\,dv.
$$
Here $H$ has just the regular coefficients. Put $H_0=H(y,0)$, primes for $y$ derivatives. For a polynomial $g(y)$ without constant term, let $T(g)$ denote the combination of $T_l$ with coefficients from $g$. The brackets needed are
$$
 \begin{aligned}
 [V,C_0]&=-4V_2,\\
 [V,W_0]&=T\big(-(H_0H_0')'\big),\\
 [C_0,W_0]&=T\big((H_0^2/2+3yH_0H_0')'\big),\\
 [S,V_2]&=\sum_{i\ge3}i(i-1)(i+1)K_{i,0}W_{i-2}
    -T\left(\left[y(H_0')^2+
                H_0\sum_{i\ge3}i(i+1)K_{i,0}y^{i-1}\right]'\right).
 \end{aligned}                                                     \tag{1}
$$
Indeed the first planar commutator has Hamiltonian $z^4$ and no binary constant at $t=0$. In the next two brackets the binary constants from the [compensated commutator](mixed-anchor.md#the-commutator) are
$$
 -z(zy+H_0)+H_0H'_0,\qquad
 \tfrac52(zy+H_0)^2-\tfrac12 H_0^2-3yH_0H'_0.
$$
These include the variation of $-yH_0$ in the constant of $W_0$. Drop the terms in $z,zy+H_0$ alone by binary normalization. For the last bracket the constant is $y(z^2-zH'_0+(H'_0)^2)$. Subtract $z(zy+H_0)$ and read the remaining terms linear in $z$ on the changed $W_m$. The pure $y$ remainder in each case contributes minus its derivative. No translation trace occurs on $V_2$. For the bracket with $\partial_t$ the binary constant has the same formula as for $S$ without the factor $y$, and its normalized pure $y$ term has degree at least four. The planar bracket with $\partial_y$ is zero.

At grade two let $v$ be the top coefficient on $V_2$ after normalization to the translation pair and simple rotation pole. Write
$$
 b_{XY}=X\chi(Y)-Y\chi(X)-x([X,Y])
               \qquad ((X,Y)=(V,W_0),(C_0,W_0)).
$$
For the pair $(V,C_0)$ put $b_{VC_0}=V\chi(C_0)-C_0w+4v$. The three equations have right sides $\ell(Y)y'(X)-\ell(X)y'(Y)$ with a common correction $y'$ from one lower pole. Thus
$$
 \begin{aligned}
  4 A v&=6 B b_{VW_0}+2F b_{C_0W_0}-A(V\chi(C_0)-C_0w),\\
  S v&=(x+\chi)([S,V_2]).
 \end{aligned}                                                     \tag{2}
$$
In the second line use $x(S)=0$ and $\ell(S)=\ell(V_2)=0$.

For clarity, one can normalize the first three lengths successively at the same upper pole $P$. At each new length a pole strictly above $P$ has no inhomogeneous source. The regular potential action at $\gamma=0$ cannot send regular jets into the supported linear or quadratic coefficients except for the two translations. For the first two grade increments this follows directly from (1) of the [grade-one calculation](mixed-lift.md#the-binary-actions) and the binary recursion, since a bracket with a regular $H$ followed by integration in $t$ increases binary degree by at least two. For terms using $\gamma$, the only potential actions needed from one length lower in this argument would raise pole order. In fact a coefficient $\gamma^u$ times $m$ regular potentials with a vector of grade $h$ has $m=h+1-2u$ by $e-E$, and effective weight at least $4h-5-6u$. The supported output requires weight at most $-5$. For $u=1$ this allows only $h=1,m=0$, the homogeneous pole term. For $u\ge2$ only $u=2,h=3,m=0$ remains. That term kills both simple and double rotation poles. At the initial length there is only a simple rotation pole and at the next at most a double. Thus the higher poles are removable by the homogeneous vanishing at [grade one](mixed-one.md) and [higher grades](mixed-length.md). At $P$ itself this same argument permits the leading Koszul normalization. The equations with two translations at $P$ then have only the stated correction from $P-1$, since a translation multiplier projects to zero. This justifies (2) without imposing a higher-pole vanishing assumption on the original cocycle.

## The planar equation at $F=0$

Let the grade-two coefficient be evaluated on $H_{3,0}$ and $H_{2,1}$ in the [plane Hamiltonian notation](mixed-anchor.md#normalization-and-the-binary-anchor). Their Hamiltonians are $z^3R$ and $z^2R^2/2$. All the fields in the next four brackets have zero binary integration constant at $t=0$. Thus their brackets there have no vertical component. The planar formula $G_{i,R}G_{j,z}-G_{i,z}G_{j,R}$ gives
$$
 [U,V_2]=-H_{3,0},\qquad [V,C_1]=H_{3,0},\qquad
 [U,H_{3,0}]=6H_{2,1},\qquad [V,C_2]=2H_{2,1}.
$$
The translation trace is zero on both new fields. The bracket with $\partial_y$ has no $\partial_y$ component by grade. For $\partial_t$ the binary constant is the $t$ derivative of the field's binary Hamiltonian at zero. With $H_0$ of order at least three in $y$, give $z$ weight two and $y,t$ weight one. For a gauge output of degree $n$ this derivative has weight at least $n-2$ by the [binary recursion](singular-transition.md#the-binary-gauge-action). Normalizing the powers of $z$ preserves this lower bound. Here $n=7,8$, excluding the weight-one constant of $\partial_t$.

Write $\psi$ for this grade-two coefficient, so $\psi(V_2)=v$. The first and third brackets involve no pole correction, since $\ell$ vanishes on both arguments. Thus
$$
\begin{aligned}
 \psi(H_{3,0})&=V_2p-Uv,\\
 6\psi(H_{2,1})&=U(V_2p-Uv)-H_{3,0}p .
\end{aligned}
$$
The last bracket has $\ell(C_2)=0$ and $\ell(V)=F$. Eliminating $\psi(H_{2,1})$ and taking the constant term in the independent derivative $F=D_f$ gives
$$
 \left[3\big(V\chi(C_2)-C_2w\big)
              -U(V_2p-Uv)+H_{3,0}p\right]_{F=0}=0 .                \tag{3}
$$
The replay uses $4V_2p=C_0(Vp)-V(C_0p)$ and $H_{3,0}p=V(C_1p)-C_1(Vp)$, including the action on $F$ before evaluating (3). This removes one further candidate at $P=18$.

## Rank calculation

Use the [Rees embedding](mixed-four.md#two-translations-on-all-cubics), writing the images of the derivative variables without their common parameter as
$$
 A=6bd-2c^2,\quad B=bc-9ad,\quad C=6ac-2b^2,\qquad
 \Delta=(B^2-AC)/3 .
$$
Omitting the common parameter is injective in each fixed Hessian derivative degree. That degree is determined by the $F$ exponent separately in each coefficient. For $p=x(U)$ one has $k=P$, $s=P-3-r$ and $\eta=23-P-r$ in [the finite character](mixed-zero.md#the-finite-characters). The incoming space has excess $\eta+1$. This bounds $P$ by 22 for $p$ and the largest potential degree by eight for the blocks in the table. In particular the recurrence for $q_l=x(T_l)$ stops at $l\le24-P$, since its excess is $\eta-l+2$.

Construct the columns as follows. The shear raising operator $R$ on coefficients satisfies $R K_{i,j}=-(i+1)K_{i+1,j-1}$ and $RF=0$. The letter $R$ here is an operator on binary forms. To couple two lowest vectors $f,g$ of weights $-l,-h$, use the sum of $c_t(R^t f)(R^{k-t}g)$ for $0\le t\le k\le\min(l,h)$, where
$$
 c_0=1,\qquad c_{t+1}=-c_t\frac{(k-t)(h-k+t+1)}{(t+1)(l-t)} .
$$
This is killed by $S$ by the lowering identity $S R^t f=t(l-t+1)R^{t-1}f$. Use this successively on regular jets of degrees four and higher and the cubic lowest vectors
$$
     d^u I^v J^j \Delta^z,\qquad
     I=c^2-3bd,\qquad J=2c^3-9bcd+27ad^2,\qquad j=0,1 .
$$
For $s$ Hessian derivatives and $k'$ regular cubic factors take total cubic degree $k'+2s$ with $u+j\le k'$. These products belong to the Rees image because $I=-A/2$, $J=-cA-3dB$ and $v+j+2z\ge s$. Raising preserves this image. For $\ker S^2$ include also one raise of lowest vectors two weights lower.

There is no need to assume completeness of a chosen generator list. The [replay](mixed-top.log) takes the incoming $U$ images first and then the candidate $p$ columns. It tests their values and the values of their shear derivatives at $b=d=1,c=0$, keeping $a$ and all higher jets free, modulo the prime $1000003$. The combined rank reaches the full independent character bound in every block. The incoming pivots therefore give genuine boundaries and the remaining pivots suffice over the rationals. Column elimination on the remaining tests is over the rationals. The common powers of $\Delta$ in the replay are removed to keep the polynomials short. All actions in these tests annihilate $\Delta$, which is relatively prime to $A,F$, so the necessary polynomial divisions are unchanged. The replay requires divisibility in the ambient polynomial ring only. This can enlarge the space of candidates.

For the inverse shear in the first lift, each $q_{i-1}$ at $F=0$ is a lowest vector of weight $-i-1$. Explicitly the contribution to $w$ from the corresponding summand in $Sw$ is
$$
 \sum_{j=0}^i \frac{(i-j)!}{(j+1)(i-1)!}\,
           K_{i-j,j}R^{j+1}\!\left(q_{i-1}\big|_{F=0}\right).
$$
Lowering telescopes and gives $i(i+1)K_{i,0}q_{i-1}|_{F=0}$. The remaining steps are the adjacent equations, [polynomial elimination](mixed-lift.md#polynomial-elimination), (2) and (3).

Run `python3 -IB mixed-top.py | cmp - mixed-top.log` with Python FLINT.
