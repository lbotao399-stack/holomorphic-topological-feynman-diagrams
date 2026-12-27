# The dressed two-loop term at large real area

Order the four entries $(y,z,x,0)=(X+Y+Z,Y+Z,Z,0)$ with $X,Y,Z>0$. Write
$$
 L=X+2Y+Z,\qquad p=Y(X+Y+Z),\qquad q=(X+Y)(Y+Z).
$$
Scale the four momenta by $\sqrt R$ and multiply the [four-wave equation](all-orders.md#the-scalar-equation) by $4a^2 e^{-aRL}$. Use $a^2=6sd=\sigma_2/4>0$, $a>0$, and the [profile variable](packet-probe.md)
$$
 v=\frac{sVR^2}{6d^2}=-\frac{\sigma_3^2R^2}{16\sigma_2^2}
$$
at fixed $\sigma_2$. Thus $v$ is $u^2$ in the packet convention. Take the limit $R\to+\infty$ coefficientwise in $v$. The dressed two-loop and bare four-loop contributions at $v^2$ are both **negative** in this chamber.

## Surviving theta graphs

Use the [two theta shapes](theta.md#finite-moment-formula), with signed permutation $\chi$, determinant $D_\theta$, and six local areas $A_i$ before scaling. The positive loop factor $384s^3 V/\pi$ combines with $R^2$ from the determinant and $(2a)^{-4}$ from the six vertices after normalization to give $4v/\pi$. By the [endpoint limit](planar-rank.md#the-endpoint-mass), each vertex after removing $e^{aR|A_i|}/(2a)$ contributes
$$
 \operatorname{sgn}(A_i)\big(1-L_1 v A_i^2\big)
 \pmod {v^2},\qquad L_1=1/10,
$$
in the limit. The expansion is bounded at each fixed order on bounded areas.

The [joint spanning-tree average](planar-rank.md#four-hard-inputs) gives $\sum_i |A_i|\le L$. Indeed the six oriented polygon areas are $\pm L,\pm(X+Z),\pm(X-Z)$, with a unique maximizing word throughout this open chamber. For a choice $\epsilon_i=\pm1$, equality $\sum_i\epsilon_i A_i=L$ at any positive lengths requires every spanning tree to give that word, since all its weights are positive. This condition is independent of the particular gaps and lengths. Thus it suffices to enumerate all signs at $X=Y=Z=1$ and test $\sum_i\epsilon_i A_i=4$ as a **polynomial identity** in the conductances and ordered tails. A zero area at a maximizing assignment would allow either sign. The [enumeration](ray_theta.log) has at most one surviving sign choice per assignment. All other assignments vanish in the limit by dominated convergence with the finite theta measures. The same argument gives uniform convergence on compact subsets of the open chamber. It gives no uniform sign assertion as a gap vanishes.

Of the 24 assignments on each shape, none survives on $(2,2,3)$, and eight survive on $(1,3,3)$. For the latter, the weight before $\chi D_\theta\prod_i\epsilon_i$ is $1/(20\cdot4)$ in units of $\pi$. The two classes give the following normalized means.
$$
 \begin{array}{c|c|c|l}
 \text{representative}&\text{count}&\chi D_\theta\prod_i\epsilon_i
    &\displaystyle\mathbb E\sum_i A_i^2\\\hline
 (0,2,3,1)&4&q &475L^2/1134-71p/1134-169q/252\\
 (0,3,2,1)&4&-p&475L^2/1134-71q/1134-169p/252
 \end{array}
$$
For the [moment calculation](ray_theta.py), the determinant and each square have degree two in the gaps, since every area is linear in the three exterior determinants. At $Z=1$ integrate at $X,Y\in\{1,2,3\}$ with $X+Y\le4$ using the exact Dirichlet and ordered-tail moments. These six points determine each quadratic. A difference vanishing on the three points at $X=1$ is divisible by $X-1$, then the two points at $X=2$ force a factor $X-2$, and the last point kills the remaining constant. Homogeneity restores $Z$.

Consequently the two-loop terms of degrees one and two in $v$ are
$$
 \boxed{\displaystyle
 \frac{q-p}{5}v
 -\frac25(q-p)\left(\frac{95L^2}{4536}
                 -\frac{169(p+q)}{5040}\right)v^2.}
$$
Here $q-p=XZ>0$ and $0<p+q\le L^2/2$, since each product pairs positive numbers summing to $L$. The parenthesis is at least $379L^2/90720$.

## Four loops

Adding the binary term and using the [profile coefficients](planar-rank.md), the total at degree two from tree and two loops is
$$
 (q-p)\left[
 \left(4L_2-\frac{19}{2268}\right)L^2
 +\left(\frac{169}{12600}-2L_2-\frac1{100}\right)(p+q)\right],
 \qquad L_2=\frac{383723}{1701000}-\frac{130727\pi^2}{5806080}.
$$
Since $L_2>1/300$ and $4L^2-2(p+q)>0$, replacing $L_2$ by $1/300$ gives a strict lower bound. The coefficient of $p+q$ then equals $-41/12600$. Using $p+q\le L^2/2$, the result is strictly greater than $151(q-p)L^2/45360$. The bare four-loop term is its negative by the scalar equation. This determines the sum of four-loop integrals without determining their individual signs.

For each fixed shape, the [small-area two-loop sign](real-channels.md#all-real-shapes) is positive above its angular zero. Every such shape therefore has at least one positive area scale at which the full dressed two-loop term at degree two vanishes. The large-area result alone gives neither the number of such scales nor a sign at intermediate area for the four-loop sum.

~~~sh
python3 -IB ray_theta.py | cmp - ray_theta.log
~~~
