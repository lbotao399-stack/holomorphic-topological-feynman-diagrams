# The higher endpoint terms of the scalar calculation

At gauge degree $25$ and derivative weight $(10^5)$ the [endpoint sequence](../endpoint.md) for the no-cycle complex has
$$
 H^{25-\ell}(H_\ell,\Delta)=0\quad(\ell\ge18).
$$
Here $\ell$ is half the excess of even over odd endpoints, the exponent $25-\ell$ counts extra letters on open paths, and $\Delta$ is the mixed joining. In particular
$$
 H^8(H_{17},\Delta)\longrightarrow H^8(C_{17},\Delta)
$$
is injective on this type. This assertion precedes integration.

## The two possible marks

For the [exterior quotient](kostant.md) remove the top product of the fifteen even-even singletons. Write $m$ for the number omitted, $d$ for the skew doubleton degree and $b$ for the number of odd-odd singletons $\Theta$. The remaining determinant exponent is seven. The [complete list](profiles.log) for $\ell\ge18$ gives
$$
 \begin{array}{c|rrrr}
  \ell&25-\ell& b&m&d\\ \hline
  18&7&1&3&7\\
  18&7&2&2&7 .
 \end{array}
$$
There are no other marks in either row. For $b=2$ use the [left inverse of the joining](coupled.md#a-necessary-second-equation) with the two $\Theta$ slots as one exterior square. For $b=1$ keep the actual exterior projection. If $A$ is the leading coefficient and $Z$ the coefficient of the mixed doubleton in colour weight one, the latter equations are
$$
           \partial_0 A=0,\qquad
           \partial_0 Z+\chi^{i,1} e_i\wedge A=0.
$$
Here $\partial_0$ is the diagonal differential, $e_i$ a basis of first-jet directions, and $\chi^{i,1}$ the corresponding dual omission with highest traceless colour. The wedge acts only on the $\Theta$ slot. At the given cost the only other contribution to the second equation is the diagonal term displayed. A boundary in $A$ lifts to a simultaneous solution since exterior multiplication by an omission anticommutes with $\partial_0$.

## Ranks at both primes

The [frame test](../frame.md) uses the following word lengths and highest-weight incoming dimensions. All incoming spaces have slack zero except the missing space of slack minus one.
$$
 \begin{array}{c|cc|rr}
 b& A& Z&\text{incoming to }A&\text{incoming to }Z\\ \hline
 1&(1)&(2)&416-394&0\\
 2&(2)&(2,1)&436-405&294-230
 \end{array}
$$
Each first number in a difference is also the verified incoming rank on the whole weight. At both $1009$ and $997$ the [joint tests](scalar.log) give
$$
 \begin{aligned}
   11786+3440-15204&=22,\\
   14166+15749-29820&=31+64 .
 \end{aligned}
$$
The joint kernels are exhausted by the incoming spaces. Each leading coefficient can therefore be removed by its full boundary. The other terms at that cost have zero diagonal cohomology by the list, so the filtered calculation removes them as well. Iterating the exact sequence proves the claim. The [integrated calculation](integrated.md) treats the remaining endpoint term.

~~~sh
bash coupled.sh scalar | cmp - scalar.log
~~~
