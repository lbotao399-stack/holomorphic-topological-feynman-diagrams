# Translation transport on the mixed orbit

For the degree-seventeen supported group of the [mixed orbit](TWO-MIXED.md), the upper bounds for $h=b+j=0,1,2,3,4$ are
$$
 68,\quad 0,\quad 1,\quad 0,\quad 0 .
$$
The total bound is $69$. For $h=2$ there is exactly one dimension **on the action algebroid cohomology page**. The [next Koszul calculation](TRANSFER.md) rules out the remaining incoming differential. All these statements concern the associated graded at fixed $h$.

## The relative ideal

Use the [Koszul comparison and the scalar lifts](SLICE.md). Filter the action algebroid cochains by the number $K$ of scalar exterior tests, including $S,V$. The five shears $A_i,C_i,E$ together with the rotations form an ideal. Take its cochains relative to the rotations. The bracket of two doublets contributes only $E$ after projection, with the rotation curvature acting trivially on invariant cochains. The differential preserving $K$ consists of this relative ideal differential and the whole translation transport. The next differential is the scalar quotient differential on its cohomology. In particular the $-E$ component of $[S,V]$ increases $K$ by two and is absent from the quotient differential.

Here $a,b,c$ denote the quadratic coefficients of $H$ in [the slice](SLICE.md). Write $U=x^1+\mathrm i x^2$, $W=x^1-\mathrm i x^2$, so $s=UW/2$. Use the doublet fields
$$
 A_+=2(z+2ay+bt)\partial_W-U\partial_y,\qquad
 C_+=U\partial_t-2(by+2ct)\partial_W
$$
and exchange $U,W$ for $A_-,C_-$. These are the linear parts; all higher terms act trivially on the coefficient letters. The remaining linear fields are
$$
 E=-(by+2ct)\partial_y+(z+2ay+bt)\partial_t,\quad
 S=y\partial_t,\quad V=(z-2ay-bt)\partial_y+2at\partial_t .
$$
Take charge zero under $U\mapsto\lambda U$, $W\mapsto\lambda^{-1}W$. For reflection exchange $U,W$ with minus signs and change the sign of $t$. Projection by either reflection sign is equivalently the quotient imposing that sign, since two is invertible. In these bases
$$
 dE^*=-2(A_+^*\wedge C_-^*+A_-^*\wedge C_+^*).
$$
Use the negative transpose of the adjoint table in [the slice](SLICE.md) on the four other cochains, taking the $E$ action with a left exterior factor $E^*$.

In exterior degree $u$ of the five shears, take $h-j$ symmetric copies of the ten constant forms and $j$ exterior copies of the five translation directions. The fields act by Lie derivative on the forms and by commutator on the translations. With the exterior translations ordered after the ideal ghosts, the transport is the graded derivation sending
$$
\begin{array}{c|l}
 \partial_W & dz\wedge dU/2\\
 \partial_U & dz\wedge dW/2\\
 \partial_y & dz\wedge(2a\,dy+b\,dt)\\
 \partial_t & dz\wedge(b\,dy+2c\,dt)\\
 \partial_z & dz\wedge dy .
\end{array}
$$
These are the derivatives of the first form. Tensor throughout with the Laurent row $a^{-A-1}b^{-B-1}c^{-C-1}$ with $A,B,C\ge0$. To multiply by a quadratic coefficient, decrease the corresponding index by one, discarding a negative index.

## Characters and coefficient matrices

Let $g=u-2h-j$. Both terms in the ideal differential raise $g$ by one. For a coefficient weight $(X,Z)$ including the poles, put $t=X/2$, $v=Z+3t$ and write the reflection sign as $\sigma(-1)^t$, as in the [bracket calculation](BRACKETS.md). Here $t$ is a weight position. Charge zero implies $t$ integral. Each coefficient letter contributes at most two to $v$, each ideal ghost contributes at most zero and each inverse power contributes minus one. Thus $v\le 2h-3$. For each fixed $v$ only finitely many Laurent monomials occur.

In ordinary degree $d$ let $e$ be the positive excess and $k$ the number of positive vector tests. The total positive weight $M=(e+k)/2$ is preserved by the action algebroid differential. For flags $s',v'$ of $S,V$,
$$
 e=33-d+g+s'+v',\qquad k=K-s'-v',\qquad
 K=2M-(33-d)-g .
$$
Given positive weights $x,z$ the required coefficient character is
$$
 t=5-x/2-s'+v',\qquad v=5+3t+3s'-2v'-z,\qquad \sigma=(-1)^{15-v-M}.
$$
The positive character consequently bounds $v$ from below. The fixed-pole [scalar calculation](SLICE.md) leaves just
$$
 (h,M)=(1,8),(1,9),(1,10),(2,7),(2,8),(2,9),(3,8)
$$
at positive $h$ in the middle degree.

The replay reduces the finite action algebroid matrices modulo $1009$ **before** taking ideal cohomology. The linear tables use split rotation weights, and all denominators in the operations in these degrees are units at this prime. Ranks over characteristic zero dominate the reduced ranks. Subsequent filtrations can therefore all be computed over the residue field for upper bounds. This comparison does not require equality of the intermediate ranks over the two fields.

The ideal differential fixes $v,t,\sigma$. The replay tests its square and commutation with the two scalar actions on each used block. The action of $S$ lowers $t$ by one preserving $v,\sigma$. The action of $V$ increases $v,t$ by one and reverses $\sigma$. Multiplication by any normal variable increases $v$ by one and reverses $\sigma$. Filter the scalar complex by increasing lower bound on $v$. At fixed $v$ its coefficient action is therefore just $S$. To obtain its strings, let $r(i,j)$ be the rank on ideal cohomology of $S^{i-j}$ from position $i$ to $j$ for $i\ge j$. A string contributes one exactly when it contains that interval. Hence the multiplicity of the interval $[j,i]$ is
$$
 r(i,j)-r(i+1,j)-r(i,j-1)+r(i+1,j-1).
$$
This computes the Jordan chains with homogeneous generators, obtained by choosing homogeneous complements in the kernel filtration of $S$. The fixed-$v$ scalar action is then the one used in [the scalar replay](SLICE.md). Among $55$ blocks the only remaining upper bounds are $3$ at $(h,M,g)=(1,10,2)$ and $1$ at $(2,9,1)$.

For these two coefficient modules, compute the cohomology representatives by retaining the changes of basis during elimination. Dualize, starting at $t=0$, $\sigma=1$ and $v=-5,-6$ respectively. Apply the transposed multiplications by $a,b,c$ to this generator. The replay checks independence, equality for all multiplication orders and exhaustion in each weight. With $n=A+B+C$ the dual basis labelled by $(A,B,C)$ is at $v=v_{\rm top}-n$, $t=C-A$. The dimensions in successive $n$ are $1,3,6,10,15,21$ and $1,3$, respectively. The negative transposes of the scalar actions send the monomial $a^A b^B c^C$ to
$$
\begin{aligned}
 S:\ &-A a^{A-1}b^{B+1}c^C-2B a^A b^{B-1}c^{C+1},\\
 V:\ &[4(A+2)+2(B+1)-4(C+1)]a^{A+1}b^Bc^C
       +C a^A b^{B+2}c^{C-1}.
\end{aligned}
$$
Terms with zero coefficient are omitted. These identities are tested on every basis element for which the target depth is in range. The three adjacent characters are enumerated separately to check exhaustion. There is no other required coefficient cohomology at either end.

Use the full scalar matrices with these shifted Laurent modules. For $m$ positive form tests, $m-n$ ranges from $5$ to $8$ in the first case and from $8$ to $9$ in the second. The consecutive products vanish and the ranks give
$$
\begin{array}{c|rrr|rr|r}
 h & d=16& d=17&d=18 & \text{first rank}&\text{second rank}&\text{bound}\\ \hline
 1&18380&17563&6858&11638&5925&0\\
 2&94&134&39&94&39&1 .
\end{array}
$$

## The remaining dimension over the rationals

For $h=2$, $g=1$ is the largest possible ideal degree. It requires $u=5,j=0$. Project the algebroid complex to this degree modulo the image of the ideal differential. This is a chain map to the top ideal quotient with its scalar differential. Indeed all other terms either preserve $g$ or lower it. The top line of the five exterior ghosts is fixed by the infinitesimal ideal action, since the relative adjoint traces vanish.

The continuous dual of the Laurent row is the power series ring in $a,b,c$, paired by the coefficient of $a^{-1}b^{-1}c^{-1}$. The dual transport equations kill any pairing involving $dz\wedge dU,dz\wedge dW,dz\wedge dy$ and then $dz\wedge dt$ by injectivity of multiplication by $b$. The remaining dual coefficient is a symmetric bilinear pairing on horizontal two-forms. The ideal equations are invariance under the five horizontal linear fields and the rotation. Over the fraction field they span the orthogonal Lie algebra of
$$
 Q=\operatorname{diag}\left(1,1,\begin{pmatrix}2a&b\\ b&2c\end{pmatrix}\right)
$$
on $x^1,x^2,y,t$. The six fields preserve this matrix and are independent when $4ac-b^2\ne0$.

The invariant pairings are the coefficient of the oriented volume in a wedge product and $\det(Q)$ times the metric on two-forms induced by $Q^{-1}$. To see exhaustiveness, diagonalize over an algebraic closure. Even sign changes leave only pairings of equal or complementary coordinate pairs. Oriented signed permutations equate the six diagonal entries and give the alternating signs on the three complementary entries. These rotations are generated by plane rotations, so Lie invariance suffices. The same calculation works over the residue field because on fourth tensor powers all plane weights have absolute value at most four. The metric pairing has polynomial entries by the complementary minor identity. At the pairs
$$
 (dx^1\wedge dx^2,dy\wedge dt),\qquad (dy\wedge dt,dy\wedge dt)
$$
the two pairings give the identity matrix. Thus every invariant over the power series ring is their linear combination there, over both fields. The unit pivots identify the top quotient with two Laurent rows and make the projection split as a map of graded modules over the integers localized at $1009$.

The two roots have $(v,t,\sigma)=(-5,0,1),(-6,0,1)$ respectively. For $M=9$ the required sign keeps only the metric and all its normal translates. If $B$ is the horizontal linear matrix of $S$ or $V$, its parameter derivation $\delta$ obeys
$$
 \delta Q+B^{\mathsf T}Q+QB=0,\qquad \operatorname{tr}B=0 .
$$
The coefficient action on the metric cancels its parameter derivative. The remaining dual action on power series is $\delta+\operatorname{div}\delta$ by the Laurent pairing. The divergences are zero for $S$ and $6a$ for $V$. This proves the two displayed monomial formulas in characteristic zero. The ranks $94$ and $39$ saturate the outer dimensions, so the top quotient has exactly $134-94-39=1$ dimension in degree seventeen.

The kernel of projection has no degree-eighteen cohomology at $M=9$. Indeed it is degreewise split over the localized integers. On reducing this kernel first and then taking ideal cohomology, the top quotient disappears and the lower ideal groups are unchanged. The fixed-$v$ calculation above applies with $g\le0$. The three remaining blocks have middle dimensions $71,98,10$ and full rank on the side of smaller exterior count. This proves the vanishing over the residue field and hence over the rationals. The long exact sequence now gives a surjection in degree seventeen to the top quotient. Together with the upper bound this proves equality on the action algebroid page.

## Remaining arrows

In the [Koszul filtration](SLICE.md), after the three-degree support shift the filtration index in ordinary degree $d$ and principal weight $25$ is
$$
 d-25-3+K+u-j=2d+2M+2h-61 .
$$
The algebroid operator raises this by two. All subsequent arrows increase $M$. For $h=2$, degree eighteen has $e\le18$ and hence $k\le9$ because only five positive exterior letters have excess one and the rest cost at least three. Thus $M\le13$. The fixed-$v$ tests at $10\le M\le13$ leave zero in degree eighteen. At degree sixteen and $0\le M\le8$ the same tests leave at most five dimensions, all at $M=8,g=-2$. The [transfer calculation](TRANSFER.md) shows that the map from these sources to the one-dimensional target is zero. The calculation imposes no condition on the physical residual.

Run `python3 -IB transport.py | cmp - transport.log` with a C++20 compiler. The replay includes the bracket and nonlinear scalar calculations.
