# Three scalar exterior letters at every order

For every $T=2k-3$, $k\ge7$, the image of the global absolute group of weight $5T$ and degree $T+12$ supported at $F_0=0$ has **zero component of scalar exterior count three** in the regular mixed frame. This statement applies to arbitrary global classes. It needs no assumption on a seventh-order interaction.

## The regular complex

The only [frame degree](mixed-low.md) is $h=7$. Use the supported scalar calculation with $l$ regular and the torus ghost retained, as in the [three-square comparison](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient). The last translation residue has one exterior letter. Thus in the polynomial scalar complex $C$ with last constant coefficient $f$ we need
$$
 H^4(C[f^{-1}]/C)=0
 \quad\text{at}\quad
 S=5T,\quad P=0,\quad e+n=4T+6 ,
$$
where $n$ counts scalar vector letters and $e$ is excess before the last support shift. The group $H^4(C[f^{-1}])$ uses only absolute planar degrees three and four at weight $2T$ by [inverting the last constant](mixed-three-square.md#inverting-the-last-constant). Both vanish by [planar vanishing](planar-six.md) and the linear-field filtration. It remains to prove $H^5(C)=0$.

In the [ordinary scalar filtration](mixed-three-square.md#ordinary-scalar-cochains), let $L_Y$ count commuting letters, $b$ count vector letters of type $D$, $V$ be the sum of all first indices, $W$ the sum of second indices on commuting letters and $m$ the sum of second indices on vector letters. At $n=5$ the equations are
$$
    V=8-b,\qquad W=T-3+b,\qquad m-L_Y=(T+3)/2 .
$$
In particular $L_Y\ge1$, $m\ge8$. Filter by $L_Y$ and then by $b$. On the preserving piece the fields of the $z$ line act on each labelled commuting argument of second index $w$ by
$$
               g\partial_z+(1+w/2)g'
$$
for the test $g(z)\partial_z$. This follows by retaining the linear terms of [the scalar action](quadratic/regular/pairs.md#a-coefficient-formula-for-the-nonlinear-action) at vector second index zero. The positive ideal of [(3)](mixed-three-square.md#ordinary-scalar-cochains) acts trivially there. Use the whole ordered coefficient space, since the required symmetries are direct summands by averaging.

Take translation along $z$ first and filter its single surviving row by the number of other fields of the $z$ line, as in the same argument. This uses $L_Y\ge1$ to leave independent frequencies for the ideal. The remaining ideal degree $N$ is at most four, the frequency degree $d_z$ at most $8-b$. Degree zero is empty at $m>0$. The [one- and two-argument proof](mixed-three-square.md#one-and-two-ideal-arguments) applies without a frequency bound. The [three-argument proof](mixed-three-square.md#three-ideal-arguments-of-positive-frequency-degree) requires only $m\ge8$ and $d_z-m-4+b/2\ne0$, both satisfied. Thus it suffices to control the positive ideal in degree four.

## A moment calculation with the position zero included

Write $x$ for the polynomial variable corresponding to the ideal index. The $E$ part of [(3)](mixed-three-square.md#ordinary-scalar-cochains) consists of Hamiltonians divisible by $x^2$, the $B$ part is the abelian module of functions divisible by $x^{1/2}$ with integral further powers of $x$. The bracket and action are $F_x G_z-F_z G_x$. Indeed $E_i(p)$ corresponds to $x^{i+1}e^{pz}$ and $B_j(p)$ to $x^{j+1/2}e^{pz}$. The half power records the coefficient $j+1/2$.

Use the subalgebra of the $E$ part of $z$ degree at most one. Its abelian part and positive Witt part are respectively
$$
 A_\phi=\int_0^x t\phi(t)\,dt,\qquad
 W_g=-zg(x),\qquad g\in x^2\mathbb C[x].
$$
Then $[W_g,A_\phi]=A_{g\phi'+(g'+g/x)\phi}$. Filter by the number $a$ of arguments outside this subalgebra. The preserving complex is its cohomology with coefficients in the alternating dual of the $a$ quotient arguments. Take ordered coefficients for an upper bound, the first $b$ arguments of type $B$. The quotient inputs at a single position are
$$
  x^{\sigma_i}x^j\frac{z^{t_i+\alpha_i}}{(t_i+\alpha_i)!},
  \quad j,\alpha_i\ge0,\qquad
  (\sigma_i,t_i)=
     \begin{cases}(1/2,0)&i\le b,\\ (2,2)&i>b.\end{cases}
$$
Represent the dual by $x_i^{-j-1}u_i^{\alpha_i}$, discarding nonnegative powers in a position. The actions are
$$
 \begin{aligned}
 A_\phi&\longmapsto-\sum_i u_i x_i\phi(x_i),\\
 W_g&\longmapsto\sum_i
  \left(g(x_i)\partial_{x_i}
       +(1+t_i+u_i\partial_{u_i})g'(x_i)
       -\sigma_i\,g(x_i)/x_i\right).
 \end{aligned}
$$
These sums run over the quotient positions. The unit in the derivative coefficient comes from the residue pairing.

Use the [polynomial division and Čech replacement](origin/plane-witt.md#the-preserving-differential) with $P(t)=\prod_i(t-x_i)$. Take $s$ extra alternating arguments in the ideal $P(t)\mathbb C[t]$ of the $\phi$ variables. This ideal acts by zero. The number of such arguments gives the filtration there. A remaining argument in that ideal, written in its own position $y$, has dual action
$$
 g(y)\partial_y-\frac{g(y)}{y}
       -\sum_i\frac{g(y)-g(x_i)}{y-x_i}.
$$
The determinant dual of the $a$ remainder arguments subtracts
$$
 \sum_i\left(g'(x_i)+\frac{g(x_i)}{x_i}\right)
       +\sum_{i<j}\frac{g(x_i)-g(x_j)}{x_i-x_j}.
$$
The second sum runs over pairs of positions. This follows by computing the trace on the interpolation basis at distinct positions, then extending polynomially. The extra terms compared with the full-plane calculation come from $g/x$ in the action on $\phi$.

The regular sequence on the Čech resolution of the $a$ variables is now
$$
               \sum_i u_i x_i^j,\qquad 1\le j\le a.
$$
In fact an invertible triangular change has successive leading terms in lexicographic $u$ order
$$
                u_i x_i\prod_{p<i}(x_i-x_p),\qquad 1\le i\le a.
$$
Each is monic in fresh variables. The filtered Koszul proof of [separation of positions](origin/plane-witt.md#separating-the-positions) therefore applies. In particular the extra factor $x_i$ permits an identification with **zero**. The sequence remains regular on the localizations in the sense of having no lower Koszul cohomology, by exactness of localization.

Here is the full enumeration on a monomial $u^\alpha$.

* A position $i$ with $\alpha_i=0$ is a free root, with parent $p_i=i$. For $\alpha_i>0$ choose $0\le p_i<i$ and identify $x_i=x_{p_i}$, where $x_0=0$. The successive factors are taken in increasing order, so the multiplier is $\prod_{j=0}^{p_i-1}(x_i-x_j)$. Eliminate the positions in decreasing $i$. Let $c$ count the free roots.
* The remaining all-negative row of the position complex has degree $c$. Repeated positions have the same open and a position set to zero has empty open. The Koszul degree $a$ cancels the original Čech shift. With $q$ positive Witt arguments and $D$ equal to polynomial degree plus total positive Witt weight after duality, this gives
$$
 \begin{aligned}
 q&=N-a-c-s,\\
 |\alpha|&=d_z-N+2b+s,\\
 D&=m+b-\binom{a+1}{2}-as-c-s
                     +\sum_{\substack{1\le i\le a\\ p_i<i}}p_i .
 \end{aligned}                                                     \tag{1}
$$
Indeed the bracket preserves $d_z-N$. In the top Koszul row there are $a+s$ abelian arguments of $z$ degree zero, with the quotient slots contributing $2(a-b)+|\alpha|$ and each Witt argument contributing one. For the index, an original position of Laurent exponent $-j-1$ contributes $j+1$ in type $E$ and $j$ in type $B$. The $a$ remainders have indices $1,\ldots,a$ and each extra argument contributes $a$ plus its negative Laurent exponent taken with opposite sign. Each multiplier of position degree $p_i$ decreases the index by $p_i$. Finally each of the $c+s$ free Laurent positions contributes a unit on passage to polynomial degree. This proves (1).
* For the Witt action prior to identifications, each quotient position has the differential operator
$$
     g\partial_x+(t_i+\alpha_i)g'-(\sigma_i+1)g/x .
$$
Each extra position has $g\partial_y-g/y$. Subtract one divided difference of $g$ for every pair of original positions and every original-extra pair. For a nonroot $i$ add the divided differences for the pairs $(i,j)$ with $0\le j<p_i$ from its multiplier. The term at $j=0$ is $g(x_i)/x_i$. At equal arguments a divided difference means $g'$. At zero both $g'$ and $g/x$ vanish.

These operations use finite filtrations in each index and frequency degree. In the intermediate Čech complexes one can use products over the polynomial input tuples for the Witt differential as in the [position comparison](origin/plane-witt.md). The exponent $|\alpha|$ is fixed with the Koszul shifts, so the leading-term argument stays finite there as well.

## Uniform Witt rank certificates

For the resulting $c+s$ free variables write $A_i$ for one minus the coefficient of $g'$ in the cochain action after merging, $C_{ij}$ for the multiplicity of a subtracted divided difference between distinct free positions, and $B_i$ for the coefficient of $-g/x$ including pairs with zero, plus all incident $C_{ij}$. They enter the dual action exactly as in the [degree-eight calculation](origin/plane-eight.md#reduction-to-positive-witt-degree). For $g=x^{j+1}$ on a polynomial monomial of exponents $\nu$ the action is
$$
 \rho_j x^\nu=\sum_i (\nu_i+(j+1)A_i+B_i)x^{\nu+j\mathbf e_i}
      +\sum_{i<l} C_{il}\sum_{v=1}^{j-1}
          x^{\nu+v\mathbf e_i+(j-v)\mathbf e_l}.
$$
Here $\mathbf e_i$ increments one exponent. The sums run over free positions, their pairs and the internal splittings of $j$.

Take $N=4$, $0\le b\le4$, $0\le d_z\le8-b$. With zero positions, Goncharova's theorem gives only $D=q(3q\pm1)/2$. Four free positions require $a=0,s=4,q=0$, so all four are alternating. Their coefficients are $A_i=B_i=1$. By the [alternating argument](origin/plane-seven.md#alternating-tails) the only possible $D$ is six.

With one to three positions use the rational [bracket contraction](origin/plane-witt.md#translation-and-the-small-witt-calculation). Scaling every action $\rho_j$ by $2^j$ clears the half coefficients. Every transferred entry from Witt weight $k$ to $k'$ is then multiplied by $2^{k-k'}$, a change of basis. For a finite threshold $K$ restrict the complex to first exponent at least $D-K$. The quotient filtered by first exponent $l<D-K$ uses the other positions with the same coefficients and parameter $D-l>K$. Thus recursively it suffices to take $K$ at least the largest degree left by the computation on the remaining positions. For one position this is the larger Goncharova weight in degree $q$.

In the subcomplex use the [integer polynomial minors](origin/plane-eight.md#two-and-three-ordered-variables), choosing the first $K$ with sufficient ranks at the sample $D=30$ modulo $1009$. Each entry has degree at most the increase of the first exponent. The minor bound is the sum of these increases, independent of the matching of rows and columns. The [replay](mixed-positive-witt.py) takes exact determinants at consecutive integers up to this degree bound. At the recorded start the first value is nonzero and every successive forward difference there has the same weak sign. The Newton formula proves nonvanishing at every greater integer. The two minor sizes sum to the entire degree-$q$ dimension. Degrees smaller than the start use individual modular ranks. For instance the pure three-variable system at $q=1$ has $K=12$, dimensions $144=91+53$ and minor degree bounds $6,30$.

The [transcript](mixed-positive-witt.log) gives $102$ distinct position systems, or $684$ with $b,d_z,D-m$ included. After (1) just $72$ distinct triples $(m,b,d_z)$ with $m\ge11$ require an additional check, all with $m\le26$. Compute the two ordinary boundaries of the positive ideal on these triples by [(3)](mixed-three-square.md#ordinary-scalar-cochains). Use Taylor monomials $z^u,z^v$ in place of exponentials, giving bracket coefficients $(i+1)v-(j+\gamma)u$ at power $u+v-1$ with $\gamma=1,1/2$ respectively. The [exterior calculation](mixed-positive-witt.cpp) doubles each boundary to clear denominators and verifies the compositions vanish over the integers. At prime $1009$ both ranks sum to the entire middle dimension for every triple. For example $(26,0,4)$ gives $3040=452+2588$. This proves vanishing at all $m\ge11$ over the rationals.

## The small indices with the fields of the line

Use the same direct test for $m=8,9,10$ at every $b,d_z$ in range. The only pairs with a possible surviving group are
$$
             (m,b)=(8,0),(8,1),(9,0),(9,1),(10,0).
$$
For these pairs return to the preserving complex **before** taking translation and include the fields of the $z$ line. The Euler field $z\partial_z$ acts on the test words with total weight
$$
                 V+L_Y+W/2-m-n+b/2=0 .
$$
Use cochains relative to this field. The absolute cochains on the zero weight consist of the relative subcomplex and a quotient given by contraction into the relative complex one degree lower. This follows by Cartan insertion, with a splitting of graded spaces by the coordinate dual to the Euler field. Degree four of the relative complex vanishes. Indeed the translation argument still applies with the Euler field omitted, leaving positive line inputs with frequency powers at least two. The bracket with translation is projected off both the translation and the Euler field, so translation still acts by total frequency on these symbols. This leaves at most three ideal arguments, already treated above.

Compute relative degree five directly. For each pair choose $T\ge11$ odd with $L_Y=m-(T+3)/2\ge1$. Take every partition of $W=T-3+b$ into $L_Y$ positive second indices. Use ordered coefficients for each such choice. In the Taylor chains retain $E_0$ at every power except one, with its action on a commuting argument $z^v y^w$ given for $g=z^u$ by
$$
             \big(v+(1+w/2)u\big)z^{u+v-1}y^w .
$$
Project any Euler output of a bracket to zero. The two ranks from the [same calculation](mixed-positive-witt.log), again with integer zero compositions, are as follows. The number of partitions is the number of separate tests giving that row.
$$
\begin{array}{c|c|c|r|r|r|r}
 T&m&b&\text{partitions}&\text{middle}&\text{out}&\text{in}\\\hline
 11&8&0&1&1928&931&997\\
 11&8&1&1&7912&3091&4821\\
 11&9&0&4&6476&3004&3472\\
 11&9&1&4&24977&9292&15685\\
 11&10&0&5&19830&8791&11039\\
 13&9&0&1&3059&1353&1706\\
 13&9&1&1&12205&4380&7825\\
 13&10&0&5&9974&4266&5708\\
 15&10&0&1&4657&1900&2757
\end{array}
$$
Thus all $23$ relative tests vanish. This gives absolute vanishing in degree five on every filtered piece, hence $H^5(C)=0$. The support sequence and the [comparison near $l=1$](mixed-three-square.md#returning-to-the-mixed-representative) now give the claimed global restriction.

Run `python3 -IB mixed-positive-witt.py | cmp - mixed-positive-witt.log` with a C++20 compiler.
