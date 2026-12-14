# A lower bound using every edge in the product beta integral

Use the [monomial integral](riesz_mesh.md), with $m$ edge variables,
and allow $U$ to be any positive sum of square-free monomials,
all of degree $h$. Let $q>0$ and $0<a_i<q$, $\sum_i a_i=hq$.
For the graph integrals this strict upper limit on $a_i$ follows
from convergence by taking that conductance alone to infinity.
For every positive vector $c$ one has
$$
 \boxed{\displaystyle
 \int \frac{\prod_i t_i^{a_i-1}}{U(t)^q}\,d\Omega(t)
 \ \ge\ \frac{\prod_i c_i^{a_i}}{U(c)^q}
  \left(\prod_i \frac{\mathrm B(a_i,q-a_i)}
                {d_i^{a_i}(1-d_i)^{q-a_i}}\right)
    \sqrt{\frac{\sum_i 1/V_i}{2\pi\exp(1)}}\ ,}               \tag{1}
$$
where $d_i=a_i/q$, $\mathrm B(x,y)=\Gamma(x)\Gamma(y)/\Gamma(x+y)$,
and $V_i=(\log\Gamma)''(a_i)+(\log\Gamma)''(q-a_i)$.
Only the first factor depends on the conductances. The same
conductances that optimize the Dirichlet lower bound also optimize (1).

## Proof

Write $Y_i=\log t_i$. In these variables the integrand in ordinary
volume is $\exp(a^tY)U(\exp Y)^{-q}$, invariant under simultaneous
translation. For any weights $w_i$ summing to one and any probability
density $k$ on the line, integrate over **all** $Y_i$ and multiply
the integrand by $k(\sum_i w_iY_i)$. This gives exactly the original
integral. Indeed, using one $Y_i$ as the common translation and
the remaining differences as coordinates has Jacobian one, and the
translation integral of the new factor is one.

Make the substitutions
$$
 t_i=c_i\frac{1-d_i}{d_i}\frac{x_i}{1-x_i},\qquad 0<x_i<1 .
$$
With $U(t)=\sum_R U_R\prod_{i\in R}t_i$, set
$$
 W(x)=\sum_R U_R\prod_{i\in R} c_i\frac{x_i}{d_i}
                      \prod_{i\notin R}\frac{1-x_i}{1-d_i}.
$$
Then $U(t)=W(x)\prod_i(1-d_i)/(1-x_i)$ and
$dY_i=dx_i/(x_i(1-x_i))$. Taking independent $x_i$ of beta
shapes $(a_i,q-a_i)$ gives the exact answer
$$
 \prod_i\frac{c_i^{a_i}\mathrm B(a_i,q-a_i)}
               {d_i^{a_i}(1-d_i)^{q-a_i}}
       \ \mathbb E\left[k(Z)W(x)^{-q}\right],
             \qquad Z=\sum_i w_iY_i .
$$
Independence and the means $d_i$ imply $\mathbb E W=U(c)$.
The variance of $Y_i$ is $V_i$, by differentiating twice at
$s=0$ the logarithm of $\mathrm B(a_i+s,q-a_i-s)$.

Choose $k$ to be a normal density with the mean of $Z$ and its
variance $\sigma^2=\sum_i w_i^2 V_i$. Thus
$\mathbb E\log k(Z)=-\log(2\pi\exp(1)\sigma^2)/2$.
No distributional assumption on $Z$ is needed. The logarithm of
$W$ is integrable by its finite upper bound and any single term
as a lower bound. Jensen applied to the logarithm first on
$k(Z)W^{-q}$ and then on $W$ gives
$$
 \mathbb E[k(Z)W^{-q}]\ge
       (2\pi\exp(1)\sigma^2)^{-1/2}U(c)^{-q}.
$$
Finally $w_i=(1/V_i)/(\sum_j1/V_j)$ minimizes the variance by
Cauchy-Schwarz. This proves (1), with all $m$ beta factors retained.

## Sixth-order comparisons

Here $h=6$, $q=15/2$. The [program](beta_mesh.py) enumerates every
nondecreasing list of $m$ integers between 1 and 7 with sum 45.
It compares the constant in (1) with the Dirichlet constant
$$
 \frac{(45\cdot46\cdot47\cdot48\cdot49\cdot50)^{15/2}}{\Gamma(45)}
             \prod_i \frac{\Gamma(a_i)}{a_i^{a_i}} .
$$
The comparison is independent of the graph and $c$. The following
are lower bounds on their ratio over the indicated profiles.

| Edge count | Profiles | Ratio lower bound |
|---:|---:|---:|
| 15 | 882 | $203578746/10^8$ |
| 16 | 860 | $195833333/10^8$ |
| 17 | 818 | $188349370/10^8$ |

For positive integral $a_i$ the two starting trigamma values at
$1$ and $1/2$ sum to $2\pi^2/3$, by summing the reciprocal squares
on integers and half-integers. The recurrence subtracts $1/x^2$
when the argument increases from $x$ to $x+1$. The [receipt](beta_mesh.json)
records the extreme floors with witness profiles. On disk 1532,
for the [same integer conductances and monomial](riesz_mesh.md#a-sixth-order-check),
the resulting bound is
$$
               5923292572925577207528172 < 10^{42} I .
$$

~~~sh
python3 -B beta_mesh.py | cmp - beta_mesh.json
~~~
