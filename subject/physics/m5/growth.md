# Vacuum growth and generic charged characters

Use the [simple screened algebra](descent.md) with its common Heisenberg centre removed. Write $N=gn$, $M=gm$, $g=\gcd(N,M)$, $q=n+m$, $a=M/N$. For the vacuum let $H_{N,M}(x)$ count states of each conformal weight, with no central-charge shift, and let $v_j$ be its coefficient of $x^j$. At $N,M\ge2$,
$$
 \boxed{\begin{aligned}
 \lim_{\epsilon\downarrow0}\frac{6\epsilon}{\pi^2}
       \log H_{N,M}(e^{-\epsilon})
 &=g-1+\frac{g(n-1)(m-1)}{q}
   =\frac{NM-N-M+g^2}{N+M},\\
 \lim_{j\to\infty}\frac{\log v_j}{\sqrt j}
 &=2\pi\sqrt{\frac{NM-N-M+g^2}{6(N+M)}} .
 \end{aligned}}
$$
The first $g-1$ counts independent relative translations of primitive blocks. The rest is the contribution of $g$ copies of the coprime spectrum. The generic simple modules of each [ground-state component](common.md) have exact product characters. The vacuum at $g>1$ need not have the generic character.

## The primitive product

For a primitive block use the [root-lattice label](fusion.md) $\lambda$ of level $m$. With $n$ sheet coordinates $\lambda^i$ let
$$
 X=\{\lambda^i+n-i\pmod q:1\le i\le n\}.
$$
These residues are distinct. Count excitation energy from the lowest line. The character is
$$
 H_\lambda(x)=
 \prod_{\substack{1\le r<q\\\mathrm{residues}}}
 \prod_{\substack{k\ge0\\\mathrm{periods}}}
 (1-x^{r+kq})^{-\left(n-1-|X\cap(X+r)|\right)} .
$$
For $n=1$ use the trivial relative factor with character one. For $n>1$ the exponent in the denominator is nonnegative. A nonzero translation preserving $X$ would have order dividing both $n$ and $q$.

To derive the product, take the affine weight of shifted level $n/q$ with finite part $-(n/q)(\lambda+\rho)$ as in [the identification of the modules](fusion.md#identification-and-the-sheet-polynomial), where $\rho$ is the Weyl vector. For $i<j$ set
$$
 d_{ij}=\lambda^i-\lambda^j+j-i,\qquad 1\le d_{ij}<q.
$$
The shifted pairing at the root $e_i-e_j+l\delta$ is $j-i+(n/q)(l-d_{ij})$ with $\delta$ the imaginary root. Hence the positive integral real roots for this pair have loop powers $d_{ij}+kq$ and $q-d_{ij}+kq$ in the two orientations. The integral simple roots are the forward adjacent pairs at $d_{i,i+1}$ and the reverse outer pair at $q-d_{1n}$. All shifted simple pairings are one. This is principal admissible with finite antidominant label since no finite positive root pairs integrally.

Use the [Kac–Wakimoto character formula reproduced before Lemma 4.1](https://arxiv.org/abs/1612.09100v2) and [Arakawa, Theorem 7.7.1](https://arxiv.org/abs/math/0506056v4). The alternating integral Weyl numerator relative to its top is the affine Weyl denominator of this integral system, by the simple pairings just calculated. Minus reduction replaces each affine Verma by the principal Verma, with its top displaced by the loop degree in the numerator. Equivalently the squared-norm difference divided by $2n/q$ in Theorem 7.7.1 equals that degree by affine Weyl invariance. Thus every positive grade starts with $n-1$ bosonic factors from the principal Verma. At positive multiples of $q$ these cancel against the imaginary roots with multiplicity $n-1$. At each other residue $r$ the real roots cancel $|X\cap(X+r)|$ factors. This gives the displayed product.

This product respects rank exchange. By [transposition](exchange.md#first-appearance-of-each-sector) the new set is $-1-X^c$ modulo $q$, where $X^c$ is the residue complement. Its overlap with translation by $r$ is $q-2n+|X\cap(X+r)|$. Subtracting this from $m-1$ recovers every old exponent.

In the vacuum, $X$ consists of consecutive residues. The overlap is $\max(n-r,0)+\max(n-q+r,0)$. Subtracting from $n-1$ counts the pairs $i+j=r$ with $1\le i<n$ and $1\le j<m$. Thus
$$
 H_{n,m}(x)=
 \prod_{\substack{1\le i<n,\ 1\le j<m\\\mathrm{primitive\ pairs}}}
 \prod_{\substack{k\ge0\\\mathrm{periods}}}
 (1-x^{i+j+kq})^{-1}.
$$
For example $(2,3)$ gives the two residues $2,3$ modulo five.

## Splitting the stacks

Retain the common centre temporarily. Partition the sheets into $g$ consecutive blocks of size $n$. The ordinary monic Miura operator is the product of the $g$ block operators, with no contractions between blocks. Project each ordinary block to its [simple quotient](zhu.md). By [rank exchange](rank.md#why-a-single-relation-suffices) all fractional coefficients beyond drop $m$ vanish on that block. Thus the product of the fractional block operators is differential of order $gm=M$. The full membrane relation vanishes and the map from the [simple quotient](descent.md) into the block tensor product is injective since it preserves the vacuum.

Splitting off the common centre leaves $g-1$ Heisenberg oscillators and $g$ primitive relative factors. Their vacuum tensor has series
$$
 B(x)=H_{n,m}(x)^g\prod_{\substack{j\ge1\\\mathrm{oscillator\ grades}}}
 (1-x^j)^{1-g}.
$$
The embedding gives the coefficientwise bound $H_{N,M}\le B$. Indeed the stress tensor keeps the block relative parts and adds derivatives of the block centres to the free-boson stress tensor. This follows by separating the Weyl vector into the within-block vector and the block constants $n((g+1)/2-b)$ on block $b$. The derivative corrections to the conformal zero mode depend only on centre momenta, so excitation grades are unchanged.

## The generic module on each component

Independently choose a primitive simple module of label $\lambda_b$ on each block $b$. Add a common eigenvalue $u_b$ to the zero modes of the monic sheet currents $J_i/d$ there, with $\sum_{\substack{1\le b\le g\\\mathrm{blocks}}} u_b=0$. The [shifted roots](zhu.md) in that block, relative to the global mean, are the centred primitive roots translated by
$$
 t_b=a u_b + m\left(b-\frac{g+1}{2}\right).
$$
Indeed the rightward block count adds $-m(g-b)$ to the uncentred roots. The $t_b$ cover every choice of centres with zero sum. Outside a countable union of proper polynomial loci, the resulting module after common centre removal is simple and its excitation character is
$$
 \boxed{\displaystyle
 \prod_{\substack{j\ge1\\\mathrm{oscillator\ grades}}}
 (1-x^j)^{1-g}
 \prod_{\substack{1\le b\le g\\\mathrm{blocks}}} H_{\lambda_b}(x).}
$$

Here is the mode calculation. For each block let $V_{b,r}$ be its unshifted monic coefficient at $\partial^{n-r}$. Use the convention $V_{b,r}(z)=\sum_{\substack{l\in\mathbb Z\\\mathrm{mode\ indices}}}V_{b,r;l}z^{-l-r}$, so $V_{b,r;-D}$ raises grade by $D$. At $r=0$ only $V_{b,0;0}=1$ is nonzero. The centre shift conjugates the block differential operator by $z^{u_b}$ on the right and $z^{-u_b}$ on the left, by [common conjugation](radical.md). Let $V_s$ denote the full monic coefficients in this shifted module.

Apply the product to $z^P$ and extract the power $z^{P-N+D}$. For the falling factorial $(P)_{\underline k}$ the result is
$$
 \begin{aligned}
 &\sum_{\substack{0\le s\le N\\\mathrm{Miura\ orders}}}
   (P)_{\underline{N-s}} V_{s;-D}\\
 &=\sum_{\substack{0\le r_b\le n,\ D_b\in\mathbb Z\\
         \text{block modes of total grade }D}}
 \prod_{\substack{1\le b\le g\\\mathrm{block\ order}}}
 \left(P+u_b-n(g-b)+
       \sum_{\substack{c>b\\\mathrm{blocks\ to\ the\ right}}}D_c\right)_{\underline{n-r_b}}
 V_{b,r_b;-D_b}.
 \end{aligned}
$$
On every fixed input grade the sum is finite since each block's excitation energy stays nonnegative. Choose distinct $v_b$ of zero sum and $u_b=T v_b$. Fix a block $i$, take $P=-T v_i+n(g-i)+p$ and divide by $T^{N-n}$. The coefficient at $T^0$ after division is
$$
 \prod_{\substack{b\ne i\\\mathrm{other\ blocks}}}(v_b-v_i)^n
 \sum_{\substack{0\le r\le n\\\mathrm{Miura\ orders}}}
 (p)_{\underline{n-r}} V_{i,r;-D}.
$$
There are no positive powers of $T$ after division. Indeed the chosen block contributes no powers and every other block must have $r_b=0$, hence $D_b=0$, to reach $T^{N-n}$. Interpolating in $p$ extracts each block mode, for raising and lowering alike. The argument holds also for products of these rescaled operators between fixed grades.

In each grade, mode words of the block tensor algebra on the ground line span that grade. The grade dual is spanned by words returning to the ground line. For one block, a nonzero vector can be sent to the ground line by a linear combination of mode words by simplicity. Taking the required grade part suffices. For a tensor product, products of such functionals separate each multigrade and annihilate the other multigrades of the same total grade since at least one output grade would be negative. The interpolated words therefore have nonzero spanning and detection minors as polynomials in the momenta after clearing denominators. Taking all grades removes only countably many proper loci. Every nonzero submodule is graded by the conformal zero mode and is detected on the generating ground line, proving simplicity. Removing the common Heisenberg factor preserves both assertions by the tensor splitting.

## The missing creation modes

We prove the reverse bound
$$
 B(x)\le H_{N,M}(x)
 \prod_{\substack{2\le s\le N\\\mathrm{generator\ weights}}}
 \prod_{\substack{1\le j<s\\\mathrm{grades\ below\ }s}}
 (1-x^j)^{-1}
$$
coefficientwise. Use the generic module with all $\lambda_b=0$. It is generated by a one-dimensional lowest line and has series $B(x)$.

For a strong generator $A$ of weight $s$ write $A_{(i)}$ for its mode at $z^{-i-1}$. Order words on the ground line with $i<0$ first, then $0\le i<s-1$, then $i\ge s-1$, using a fixed order within each class. The last class acts by scalars or zero on the ground line. Swapping two modes costs only words of lower total generator weight. Indeed the commutator uses modes of $A_{(l)}A'$ with $l\ge0$, of weight $s+\mathrm{wt}(A')-l-1$. Expand that state in normal products of derivatives of strong generators. The generator weight sum, omitting derivative orders, has strictly decreased. All these mode expansions truncate on each vector.

For an ordered prefix of $h$ negative-index modes form the vacuum state
$$
 C=A^1_{(-r_1)}\cdots A^h_{(-r_h)}|0\rangle,\qquad r_i\ge1.
$$
Act by $C_{(-1)}$ on the remaining word. In its nested normal product each factor is $\partial^{r_i-1}A^i/(r_i-1)!$. The negative-index part of this derivative has only nonnegative powers of $z$, beginning with $A^i_{(-r_i)}$. Consequently the term using only negative-index modes at $z^0$ gives the original prefix exactly. Every other term has fewer than $h$ negative-index modes. Reordering those terms either retains the smaller count or lowers total generator weight by a commutator. Inducting first on total generator weight and then on the number of negative-index modes proves spanning by a single vacuum $(-1)$ action on ordered words of the middle class. For each strong generator of weight $s$ that class contributes one possible mode in each grade $1,\ldots,s-1$. This proves the bound, using the strong generating list $2,\ldots,N$ even if some entries are redundant.

## Growth and the lightest real charges

For a residue $1\le r\le q$, expanding the logarithm gives
$$
 \lim_{\epsilon\downarrow0}
 \epsilon\log\prod_{\substack{k\ge0\\\mathrm{periods}}}
 (1-e^{-(r+kq)\epsilon})^{-1}
 =\lim_{\epsilon\downarrow0}
 \sum_{\substack{l\ge1\\\mathrm{logarithmic\ series}}}
 \frac{\epsilon e^{-rl\epsilon}}{l(1-e^{-ql\epsilon})}
 =\frac{\pi^2}{6q}.
$$
Dominated convergence follows from boundedness of $y e^{-ry}/(1-e^{-qy})$ on $y>0$. The finite product in the reverse bound contributes zero to the scaled logarithm. The two bounds prove the first limit.

For the second, denote the limit of $\epsilon\log H_{N,M}(e^{-\epsilon})$ by $A>0$. The upper bound uses $v_j\le e^{\epsilon j}H_{N,M}(e^{-\epsilon})$ at $\epsilon=\sqrt{A/j}$. For the lower bound the coefficients are nondecreasing from grade one. Indeed translation $L_{-1}$ is injective there. On a vector $w$ of weight $j>0$ killed by $L_{-1}$ one has
$$
 L_{-1} L_1^r w=-r(2j-r+1)L_1^{r-1}w .
$$
Starting at $r=j+1$ with $L_1^{j+1}w=0$ gives $w=0$. In the probability distribution with weights $v_l e^{-\epsilon l}/H_{N,M}(e^{-\epsilon})$, the mass between $(1-\delta)A/\epsilon^2$ and $(1+\delta)A/\epsilon^2$ tends to one for each $0<\delta<1$. Indeed bounding the two tails by changing $\epsilon$ to $(1\pm\eta)\epsilon$ gives upper limits of $\epsilon$ times their logarithms bounded respectively by
$$
 A\eta\left(1-\delta-\frac{1}{1+\eta}\right),\qquad
 A\eta\left(\frac{1}{1-\eta}-1-\delta\right),
$$
both negative at $\eta=\delta/2$. Take $\epsilon=\sqrt{(1+\delta)A/j}$. For large $j$,
$$
 H_{N,M}(e^{-\epsilon})/2
 \le (j+1)v_j e^{-(1-\delta)A/\epsilon}.
$$
Letting $\delta$ decrease to zero proves the second limit.

Finally restrict the [shifted roots](zhu.md#directed-cycles-and-the-weights) to be real. The sum of squared deviations from their common mean is the sum of the within-block variances plus $n$ times the sum of the squares of the block centres. Its minimum is $g(n^2-1)/(12n)$, attained by equally spaced primitive roots in all blocks with every centre zero. Thus
$$
 \begin{aligned}
 h_{\min}^{\rm real}
 &=\frac{N^2+M^2-N^2M^2-g^2}{24(N+M)},\\
 c_L-24h_{\min}^{\rm real}
 &=\frac{NM-N-M+g^2}{N+M}.
 \end{aligned}
$$
This agrees with the calculated vacuum growth. The [integer segment condition](segments.md#lowest-weight-on-the-integer-lattice) adds exactly $g/(8q)$ to the minimum if $g$ is even and $n,m$ are odd, and zero otherwise. In the exceptional case the nearest allowed centres split equally between $1/(2n)$ and $-1/(2n)$. At $(6,10)$ one finds
$$
 c_L=-855/4,\qquad h_{\min}^{\rm real}=-289/32,\qquad
 h_{\min}^{\rm integer}=-9,\qquad
 c_L-24h_{\min}^{\rm integer}=9/4,
$$
whereas the vacuum growth exponent in the first limit is $3$.

## Checks

Run `python3 -IB growth.py | cmp - growth.log`. [The replay](growth.py) computes the affine alternating numerator separately from the residue products. For each permutation $\sigma$ and root-lattice translation $\beta$, the shifted coordinates in that sum are $\sigma\rho+n\beta-(n/q)(\lambda+\rho)$. An exact squared-norm cutoff retains all terms through grade 24. The [log](growth.log) records 1,775 verified coefficients at 71 primitive labels, 6,255 independent block-mode evaluations by finite differences and 418 rank pairs for the lattice gap and initial vacuum bounds. At $(4,6)$ the dimensions through the first null line are
$$
 \begin{aligned}
 \text{vacuum} &\quad 1,0,1,2,4,5,10,13,\\
 \text{generic translated vacuum blocks} &\quad 1,1,4,7,14,24,44,71 .
 \end{aligned}
$$

Independent AI calculation by Codex m5_sign_audit, 2026-12-20.
