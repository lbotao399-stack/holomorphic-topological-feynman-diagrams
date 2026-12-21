# Two reduced theta integrals at arbitrary order

Use the [eleven-to-five dimensional reduction](reduction.md) and the [cubic coefficient recursion](all-orders.md#recursion). The coefficient linear in $V=(\operatorname{tr}M^3)^2$ is determined at **every** order by the two theta topologies with path lengths $(1,3,3)$ and $(2,2,3)$. Here $d=-\operatorname{tr}M^2/2$. The coefficient of $d^{k-3}V$ in $c_k$ will be denoted by $b_k$. In particular $b_3,b_4,b_5$ determine all non-Moyal terms through order five. At higher orders this calculation leaves terms with at least two factors of $V$.

The earlier [abelian Poisson calculation](../../../../../deepen/moyal/abelian_poisson.py) gives $323/259459200$ times the entire tree polynomial at order three in its theta convention. Multiplying by the factor $384$ and passing to the cancelling action gives $-384\cdot323/259459200=-323/675675$, independently of the normal-jet computation.

## Finite moment formula

After extracting $V$ the only allowed loop number is two. All six vertices use the [Moyal multiplier](README.md#quadratic-normal-potential)
$$
 m(A)=\sum_{\substack{j\ge0\\\mathrm{orders}}}
 \frac{(6sd)^j A^{2j+1}}{(2j+1)!},\qquad s=\lambda g .
$$
Use the [theta convention](../../../../../code/htk/CONVENTIONS.md) at $H=2,T=1$. Each path $P=A,B,C$ of length $n_P$ has $n_P-1$ interior hard legs. The four-column determinant $D_\theta$ has columns $(p,0),(p,p),(0,p)$ on these paths respectively. Three columns on one path are dependent. Thus $n_P\le3$ and the two indicated shapes exhaust $n_A+n_B+n_C=7$.

For each of the $4!$ assignments of the four hard labels take the sign $\chi$ of the list in path order. At the two endpoints order flags by path and at each interior vertex use (incoming, outgoing, hard). The [flag sign](reduction.md) is $-\chi$. The product of the four interior area signs is positive when using $[y_{\rm in},p]$ in place of the determinant of the two internal momenta. The kernel sign is $(-1)^{n_B}$. In units of $\pi$ the signed result is consequently the first shape minus the second, with $\chi$ inside each sum. The magnitude of the scalar factor before automorphisms is
$$
 \frac{\prod_P\Gamma(7/2-n_P)}{2\pi\Gamma(7/2)\prod_P(n_P-1)!}
 =
 \begin{cases}1/20 &(1,3,3),\\1/30 &(2,2,3).\end{cases}
$$
The automorphism divisor is four in each case.

Let $w_P$ be the three conductance fractions and $u_i$ the resistance tail after the $i$th interior input on a path. With $m_P$ the resistance mean of the momentum prefixes, the initial current is
$$
 m_P=\sum_{\substack{i\\\mathrm{inputs\ on}\ P}}u_i p_i,\qquad
 \ell_P=w_P(m_A+m_B+m_C)-m_P .
$$
Update a current by adding its successive injected momenta. Use $[\ell_A,\ell_B]$ and its final-current counterpart for the two endpoint areas and $[y_{\rm in},p]$ for each interior area. For the rising factorial $(x)_j=x(x+1)\cdots(x+j-1)$ the normalized moments are
$$
 \begin{aligned}
 \mathbb E(w_A^i w_B^j)&=
 \frac{(7/2-n_A)_i(7/2-n_B)_j}{(7/2)_{i+j}},\\
 \mathbb E(u^i)&=\frac1{i+1} &&(n_P=2),\\
 \mathbb E(u^i v^j)&=\frac{2}{(j+1)(i+j+2)}
 &&(n_P=3,\ 1>u>v>0).
 \end{aligned}
$$
The three tail lists and the conductance vector are independent. This evaluates the polynomial $D_\theta\prod_i m(A_i)$ coefficientwise, where $A_i$ runs over the six areas. For example at $p_0=(1,0),p_1=(0,1),p_2=(2,3)$ the signed differences at degrees zero and one in $sd$ obey
$$
 \begin{aligned}
 8\left(\frac{371}{14025}-\frac{1483}{1093950}\right)&=\frac{1292}{6435},\\
 8\left(\frac{7301478641}{40738698000}
             -\frac{184367863}{20369349000}\right)&=\frac{66026123}{48498450}.
 \end{aligned}
$$
The eight is the polarized value $72/9$ of $(\det M)^2$ on the [six labelled insertions](../../third-order/constant-forms/planar-nine/theta.md). These reproduce the original sums over five shapes. The [replay](reduced.log) checks all seven recorded values from orders [three](../../third-order/constant-forms/planar-nine/theta.json), [four](marked.log) and [five](fifth.log).

## A coefficient formula without a six-vertex convolution

Now specialize to the [soft family](all-orders.md#recursion). At the vertex carrying $p_0$ the area is $\tau L$. The five other areas have the form $B_i+\tau C_i$. Indeed every current is affine in $\tau$ with its linear term along the same covector. Also $D_\theta=\tau D_1+\tau^2 D_2$, by the two varying columns. The soft site needs only the linear term of $m(\tau L)$.

At order $k\ge3$ take $j=k-3$, $n=2j+5$. For signs $\epsilon_i=\pm1$ at the five other sites put
$$
 Z=\sum_{\substack{i\\\mathrm{five\ sites}}}\epsilon_i B_i,
 \qquad Z'=\sum_{\substack{i\\\mathrm{five\ sites}}}\epsilon_i C_i .
$$
Opening the five hyperbolic sines into exponentials gives the coefficient of $\tau^3(sd)^j$ as
$$
 \frac{6^j L}{16\,n!}
 \sum_{\substack{\epsilon_1=1,\ \epsilon_2,\ldots,\epsilon_5=\pm1\\
                  \mathrm{sign\ choices}}}
 \left(\prod_i\epsilon_i\right)
 \left(D_2 Z^n+n D_1 Z^{n-1} Z'\right).                         \tag{1}
$$
Simultaneous reversal gives the factor two canceling one of the five binary denominators. At fixed soft site the six other permutations change all $B_i$ by a common sign. In [the code](reduced.py) the $Z^n$ term therefore loses the permutation sign, while the $Z^{n-1}$ term retains it.

Call the integral of (1), summed with the assignment and shape signs and scalar factors above, $L_j$. The [master equation](all-orders.md) gives
$$
 2k(2k+1)b_k=6b_{k-1}-384 L_{k-3},
 \qquad b_2=0,
$$
or equivalently the finite formula
$$
 \boxed{\displaystyle
 b_k=-\frac{384}{(2k+1)!}
 \sum_{\substack{3\le h\le k\\\mathrm{curvature\ orders}}}
 6^{k-h}(2h-1)!\,L_{h-3}.}
$$
For the first seven orders the result is

| $k$ | $384L_{k-3}$ | $b_k$ |
|---:|---:|---:|
| 3 | $646/32175$ | $-323/675675$ |
| 4 | $5832602/848722875$ | $-6200209/45831035250$ |
| 5 | $390911827/409933148625$ | $-19736083/1229799445875$ |
| 6 | $75342974677/1014584542846875$ | $-13310506579/12175014514162500$ |
| 7 | $6582131521417/1756659192926137500$ | $-97767466371161/1992051524778239925000$ |
| 8 | $810632612445407/6086824103489066437500$ | $-8833833130939/5618606864759138250000$ |
| 9 | $350828043496352417/99543921388460192518875000$ | $-4243004405093089/111986911562017716583734375$ |

Run `python3 -IB reduced.py | cmp - reduced.log` with python-flint. The [matrix ribbon calculation](triality.md) checks these numbers independently.
