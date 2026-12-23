# A common primitive for both rotation poles

In the [noncube scalar test](mixed-four.md) take the graded piece with exactly three higher factors, output weight $55$ and ordinary degree $20$. The count-three source with rotation poles $u\ge3$ and passive factor $1/(fh)$ has **dimension fourteen**. Its connecting map to the count-four group with rotation poles two and one vanishes **jointly**, allowing $1/(f^r h)$ with $1\le r\le3$ on the target.

In particular the primitive for the double rotation pole can be chosen so that its induced single-pole term is canceled as well. The result concerns the contribution from $\partial_0 u_{11}$ with the specified source. It leaves the deeper passive sources, changes induced by fewer higher factors, the higher-factor quotients and the two varied terms in the [input equation](mixed-four.md) to be tested.

## Detecting the source classes

The [source bound](mixed-rotation-source.md) removes the joint quotient at $u\ge5$ and leaves at most five classes at pole four and nine at pole three. Moreover the count-two group on each of these individual poles is zero. It equals $H^0(M)_m$ on $D(I)\cup D(J)$, since the omitted support contributes only at count four. The Taylor test there has full column rank on the regular words. Hence the count-two group is zero also on each successive quotient of these poles. In particular classes at pole three inject into the count-three group on the quotient $u\ge3$.

For a jet triple, let $v$ be the sum of the normalized weights of a word of polynomial kernel rows. A trace row at $J$ exponent $y-1$ has overlap factor $\Delta^7/(I^xJ^y)$ with $2x+3y=v+33-2u$ at the simple passive pole. After inverting $d$, express it in the [free basis](mixed-rotation-source.md#counting-the-overlap-source) with common factor $d^{-14}$. Its Laurent coefficient, up to the same nonzero scalar for this word, is
$$
               \frac{(J^2-4I^3)^7}{I^xJ^y}.
$$
A negative Laurent coordinate $I^{-a}J^{-b}$ has $a,b\ge1$ and $2a+3b=v-9-2u$. In that coordinate the trace row contributes
$$
         \binom{7}{j}(-4)^{7-j},
         \qquad y=b+2j,\quad x=a+3(7-j),\quad 0\le j\le7 ,
$$
and zero if these conditions fail. Thus a nonzero negative coefficient detects a nonzero overlap class, since it survives both affine restrictions even after the additional localization. A zero test on these coordinates alone would not suffice.

Use the [five rows at pole four](mixed-rotation-five.md#the-five-images) and the following nine at pole three, with the same zero-based indexing:
$$
\begin{array}{c|r@{\qquad}c|r@{\qquad}c|r}
 \text{degrees}&\text{row}&\text{degrees}&\text{row}&\text{degrees}&\text{row}\\\hline
 (5,5,18)&796 &(5,6,17)&1201 &(5,8,15)&1426\\
 (5,9,14)&1561 &(5,11,12)&1606 &(6,8,14)&1247\\
 (6,11,11)&931 &(8,8,12)&887 &(8,9,11)&1786
\end{array}
$$
After subtracting ordinary pivots each chosen combination has zero ordinary trace and a nonzero negative coefficient. The [calculation](mixed-rotation-joint.py) verifies the zero on every column over the rationals and the nonzero by reduction of the integer coefficients modulo $1000003$. Different triples have distinct coordinates. The five classes at pole four lift through pole three by the same elimination, now retaining all the lower terms. This reaches the full upper bound $9+5=14$.

## Mixed lifts of the binary rows

Work with the simple Hessian pole throughout. As in the [passive primitives](mixed-rotation-five.md#passive-primitives-at-pole-two), write $\bar f=f/d$ on the normalized cubic. At rotation pole $u$ and linear pole $r$ the degrees obey
$$
      n_1+n_2+n_3=39-2r-3u,\qquad N=21-2r-2u .
$$
Write $D_m^{(b,g)}$ for the coefficient of $\bar f^b\gamma^g$ in the degree-$m$ gauge outputs at $\widehat P_3+\bar f t$. Its output degree is $m-2b-3g$. In the [binary recursion](mixed-anchor.md#normalization-and-the-binary-anchor) at $z^s$ the additions to the ordinary bracket are
$$
      -\partial_y W_s^{(b-1,g)}
           +(s+1)W_{s+1}^{(b,g-1)} .
$$
Negative indices give zero. Use also the $\bar f$ coefficients of the plane Hamiltonian and of the vertical columns. The pure orders agree with the separate rotation and passive recursions.

Starting from a kernel row $x_{0,0}$ of degree $n$, take $m=n+2b+3g$ and solve at each positive order
$$
   x_{b,g}(D_m^{(0,0)})^{\mathsf T}
   =-\sum_{\substack{0\le i\le b,\ 0\le j\le g\\i+j>0}}
           x_{b-i,g-j}(D_m^{(i,j)})^{\mathsf T}.
$$
The sum takes the nonconstant gauge terms of the series product. On the source use $b=0$ and $0\le g\le3$. On the target use $0\le b\le2$ and $0\le g\le1$. The eight distinct pairs give distinct shifts $2b+3g$. Jet degrees never exceed $26$. Every normalized row has lost weight $2g$ relative to its initial weight. In a product use the scalar $d^{r-1}\Delta^7$ and sum the assignments of all three factors. A term ending at poles $r',u'$ has remaining power $d^{r'-1}$ and level increase $2(r-r'+u-u')$. This cancels exactly the weight loss in the normalized rows and scalar. The lifted trace is therefore regular over $d=0$ on the overlap and uses the same $J$ coefficient at every order.

## Keeping the same double-pole primitive

Let $A_{uv}$ include all passive terms of the trace from rotation pole $u$ to $v$. For each of the fourteen sources the rows $a_4,a_3$ already satisfy
$$
     a_4 A_{44}=0,\qquad a_4 A_{43}+a_3 A_{33}=0.
$$
We solve the two further equations
$$
 \begin{aligned}
      0&=a_4 A_{42}+a_3 A_{32}+a_2 A_{22},\\
      0&=a_4 A_{41}+a_3 A_{31}+a_2 A_{21}+a_1 A_{11}.
 \end{aligned}
$$
In particular the $a_2$ in the second equation is precisely the one used in the first. At rotation pole two the allowed deeper $f$ poles use the [nine double profiles and the triple profile](mixed-rotation-five.md#passive-primitives-at-pole-two). At rotation pole one the deeper profiles are their reachable targets by the preceding shifts.

Process decreasing $u$, then decreasing $r$. At each triple let $A$ consist of independent ordinary rows and let $B$ contain the incoming coefficients. Some ordinary rows are also appended to $B$ to supply possible kernel combinations. Solve on selected pivot columns of $A$ for an integer matrix $P$ and integer $d_0\ne0$, retaining on **all** columns the residual
$$
                       d_0 B-P A .
$$
Carry the identical combination to every later triple, with its denominator. The appended rows have zero residual on the current triple. Those introduced at poles four and three are the prescribed source rows. At poles two and one they supply free corrections, selected by the negative coefficients above. It is sufficient to use a subset of the available corrections.

For any remaining nonzero residuals, take pivots only among these free corrections. Express the other residual rows in their span by an exact solve, checking all columns. Subtract those pivot combinations on every later triple before dropping the pivot rows. Inductively the fourteen prescribed leading classes are unchanged and all previously processed columns remain zero. Modular pivots select minors only.

The [replay](mixed-rotation-joint.log) gives the following counts. A correction is eliminated when used as a pivot on the residual columns. Rows with no terms left can also be discarded.
$$
 \begin{array}{cc|r|r|r}
 u&r&\text{profiles}&\text{added}&\text{eliminated}\\\hline
 4&1&5&5&0\\
 3&1&17&9&0\\
 2&3&1&14&0\\
 2&2&9&45&5\\
 2&1&34&0&33\\
 1&3&3&55&0\\
 1&2&16&103&17\\
 1&1&46&0&36
 \end{array}
$$
The final residual is zero over the rationals on every support column for all fourteen prescribed classes. Their linear combinations give common primitives at rotation poles two and one for the entire simple passive source.

Run with Python FLINT via `python3 -IB mixed-rotation-joint.py | cmp - mixed-rotation-joint.log`.
