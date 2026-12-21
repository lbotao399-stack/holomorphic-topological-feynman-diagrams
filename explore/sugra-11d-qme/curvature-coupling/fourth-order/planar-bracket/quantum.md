# Quantum M2 coefficients below maximal length

In the [symmetric Yangian basis](comparison.md) the ordered heat integrals and the single-M2 Weyl representation give
$$
 \boxed{\begin{aligned}
 [\sigma_3^3 t_{0,0}^2]\,[t_{9,0},t_{0,9}]&=\frac{6147}{50},\\
 [\sigma_3^4 t_{0,0}]\,[t_{13,0},t_{0,13}]&=\frac{74269156}{5775}.
 \end{aligned}}                                                   \tag{1}
$$
The linear term in the exponential bracket at $\sigma_3^4 z^{13}$ therefore has coefficient
$$
 \frac{74269156}{5775(13!)^2}
 =\frac{1428253}{4306349537538048000000}.
$$
Under the [triality dictionary](triality.md) this gives $1428253/1825268867296875$ multiplying $s^6V^2$ in the **symmetric line projection**. The [two-ghost identity](interval_all.md) gives the [bulk coefficient](projections.md) by adding the [fourth-order Wilson interval correction](interval_four.md).

## The first correction at every length

As in the [chamber calculation](highest.md), set $\sigma_3=h\eta$ and use rescaled generators $h\,t_{i,j}$. In this section $X,Y,Z$ are linear combinations of the rescaled generators. With $\operatorname{Sym}$ averaging word orders, write
$$
 \operatorname{Sym}^{-1}\frac{[X,Y]}{h}
 =\{X,Y\}+h^2\Omega(X,Y)+O(h^4).
$$
Reversing words and sending $h$ to $-h$ preserves the defining relations and fixes the rescaled generators. Hence odd powers vanish. At $\eta^{r+1}$ the term of length $r$ is precisely $\Omega$. All braces below are the [chamber integrals](highest.md), equivalently the [maximal interval trees](path-heat.md), extended by Leibniz.

Let $D_X$ and $Q_X$ be the coefficients of $1$ and $h^2$ in the adjoint action $[X,-]/h$ on symmetric symbols. Then $D_X=\{X,-\}$. The action $Q_X$ is the derivation extending $Y\mapsto\Omega(X,Y)$ **plus** the following operation $L_X$. On a formal exponential $e^Z$ expand $\{X,Z\}$ as a linear combination of products $A_1\cdots A_r$. For each product use the same coefficient and add to $L_X(e^Z)$
$$
 \frac{e^Z}{12}
 \sum_{\substack{i<j\\\mathrm{pairs\ in\ the\ product}}}
 \left(\{Z,A_i\}\{Z,A_j\}
       +\{A_i,\{A_j,Z\}\}+\{A_j,\{A_i,Z\}\}\right)
 \prod_{\ell\ne i,j}A_\ell .                                     \tag{2}
$$
Extracting the coefficient of distinct scalar sources in $Z$ gives the operation on any symmetric word.

To prove (2), commuting with a symmetrized word replaces one selected letter by its commutator, **keeping the entire replacement in one slot**. Compare this order average with a free permutation of all letters. In the symmetric symbol of an ordered product the terms of order $h^2$ come from the following choices, with all unchosen factors multiplied in:
$$
\begin{array}{ll}
 A,B,C\ \text{in this order}:&
 (\{A,\{B,C\}\}+\{C,\{B,A\}\})/6,\\
 (A,B),(C,D)\ \text{disjoint ordered pairs}:&
 \{A,B\}\{C,D\}/4 .
\end{array}                                                     \tag{3}
$$
Indeed take the multilinear part of the product of exponentials in the Baker–Campbell–Hausdorff expansion. The logarithm through two commutators gives the triple term, and squaring its single-commutator part gives the disjoint pairs. A single commutator divided by $h$ has no order-$h$ term. Grouping its nonlinear output in the exponential affects its averaged symbol first at order $h^2$ by reversal, hence contributes beyond (3).

With $A_i,A_j$ in the replacement and a spectator $Z$, the four equiprobable orders are $A_i A_j Z$, $A_j A_i Z$, $Z A_i A_j$, $Z A_j A_i$. In (3) these give the two nested brackets in (2). For two different spectators, the signs of their orders relative to the common slot have mean product $1/3$, since that slot is between them one time in three. This gives the product of brackets in (2), polarized over both assignments. All other choices average to zero by exchange symmetry.

For degrees at most three, $\Omega(X,Y)=0$ by the [cubic seed and rotations](comparison.md#which-algebra). For $n\ge4$ put $C=t_{3,0}$ and $U=t_{n-2,1}$ in the rescaled notation. The exact relation $[C,U]/h=3t_{n,0}$ implies
$$
 3\Omega(t_{n,0},Y)
 =D_C\Omega(U,Y)+L_C\{U,Y\}-Q_U\{C,Y\}.                          \tag{4}
$$
Indeed $Q_C(Y)=0$ and $Q_C=L_C$. Quadratic rotations determine the mixed modes. Thus (2)–(4) compute the first correction for all lengths from chamber moments alone. The [replay](quantum.py) also uses the distinct ordered recursion $[t_{n-1,0},t_{2,1}]/h=(n-1)t_{n,0}$ followed by (3). The two computations agree on 197 coefficients in 21 brackets.

For odd $d$ the central terms in $\Omega(t_{d,0},t_{0,d})$ have the following coefficients in increasing length $r$, multiplying $\sigma_2^{(d-5)/2-r}\eta^{r+1}t_{0,0}^r$.

| $d$ | $r=1$ | $r=2$ | $r=3$ | $r=4$ |
|---|---:|---:|---:|---:|
| 7 | $7/2$ | | | |
| 9 | $1098/5$ | $6147/50$ | | |
| 11 | $13398$ | $254188/21$ | $4040443/2100$ | |
| 13 | $6582069/7$ | $104110149/98$ | $207016888/735$ | $14414998/735$ |

## Single-brane determination

Take the [single-M2 representation, (2.4)–(2.6)](https://arxiv.org/pdf/2012.04118v1#page=17) with $\epsilon_1=h$. Then $\eta=h^2-\sigma_2$ by the cubic equation for $\epsilon_1$. The rescaled generators act by Weyl-symmetrized monomials in $h\partial_z,z$. At the origin of the Weyl symbol the bracket $[t_{d,0},t_{0,d}]/h$ for odd $d$ is
$$
 \frac{d!}{2^{d-1}} h^{d-1}.
$$
In particular the orders $h^2,h^4$ vanish there for $d\ge7$.

For a chamber word with momenta $k_i$ the symbol at the origin is the permutation average of
$$
 \exp\left(\frac h2
   \sum_{\substack{i<j\\\mathrm{ordered\ slots}}}[k_i,k_j]\right).
$$
By reversal the linear term is zero. Disjoint pair signs average independently. Two pair signs sharing their first letter have mean product $1/3$ as above. Since $\sum_{\mathrm{probes}\ i}k_i=p+q$, the coefficient of $h^2$ is
$$
 \frac1{24}\left(
 \sum_{\substack{i<j\\\mathrm{probe\ pairs}}}[k_i,k_j]^2
 +\sum_{\mathrm{probes}\ i}[k_i,p+q]^2\right).
$$
At degree nine the [central product](highest.md#central-coefficients-and-degenerations) differentiated in $\eta$ at $\eta=-\sigma_2$, $t_{0,0}=1$, gives $2835/4$ after removing $\sigma_2^3$. The three nonzero chamber phase terms at lengths $2,3,4$ give
$$
 -1701+\frac{143991}{140}-\frac{46521}{350}=-\frac{80541}{100}.
$$
Independently the [bulk soft integral](reduced.log) and [two interval integrals](endpoint.log) fix the linear entry by the [Stokes equality](endpoint-stokes.md),
$$
 (9!)^2\left(-\frac{b_4}{1536\cdot24}-R_{2,1}+R_{3,1}\right)
 =\frac{1098}{5}.
$$
The quadratic entry enters with a minus from $\eta^3$. Thus the first number in (1) is
$$
 \frac{2835}{4}-\frac{80541}{100}+\frac{1098}{5}=\frac{6147}{50}.
$$

For the order $h^{2g}$ symbol, a word of length $r$ at $\sigma_2^n$ has power $\eta^{r+2g-1}$, and the sum of its exponents of each variable is $d+1-2n-2r-6g$ by bidegree. The Weyl symbol at zero uses exactly this many contractions. At $d=13$, $g=2$ the only possibility is $r=1,n=0$. Therefore the order $h^4\sigma_2^4$ equation determines that entry entirely from the chamber and (4). In increasing numbers of Weyl contractions the known terms are
$$
\begin{aligned}
 g=0:&\quad \frac{2520375}4-\frac{199882514}{1155}-\frac{6415417801}{14700},\\
 g=1:&\quad \frac{408502601}{1470}-\frac{513753409}{1650}.
\end{aligned}
$$
Their sum is $-74269156/5775$. The replay computes these numbers by choosing the first letter of a symmetric word uniformly and multiplying its Weyl symbol by the remaining symbol using the [Moyal bidifferentials](comparison.md#equivariant-projections).

As a separate check, the degree-thirteen ordered calculation gives 17315 terms. For a word of length greater than one subtract its full permutation average, whose length-one projection vanishes. Resolve each difference by adjacent swaps and repeat on each commutator branch. Exactly four commutations contribute. Starting lengths three through five give
$$
 \frac{112818306339}{16035250}
 +\frac{232352706819}{41503000}
 +\frac{68446653229}{302379000}
 =\frac{74269156}{5775}.
$$

Run `python3 -ISB quantum.py | cmp - quantum.log` alongside `highest.py`, `reduced.log` and `endpoint.log`.
