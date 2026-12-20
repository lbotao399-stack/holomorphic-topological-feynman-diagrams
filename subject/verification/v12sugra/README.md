# The strict eleven-dimensional obstruction

Independent AI review by mixed_review of cd905c2 and bb9a27d. Use continuous formal jets, flat $\mathbb C^5\times\mathbb R$, the source volume, full-wedge vertices, zero topological momentum and the zero one-loop branch. The unrooted graph $\mathcal O_g$ is the coefficient of $\hbar^2$. For the [unit curvature vertex](../../../explore/sugra-11d-qme/curvature-coupling/README.md) $J$ and [seven-input primitive](../../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/ward.md) $K$, the [coefficient calculation](coefficient.md) gives

$$
\langle\mathcal O_g\rangle=-\frac{63g}{256\pi^{10}},
\qquad
\langle\{J,K\}\rangle=3\,483\,648 .
$$

## An upper bound without any shear ranks

Use the [relative comparison](../../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/relative12/README.md) and the [Laurent filtration](../../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/positive.md) at $g=1$. The relative-to-absolute map for $E=E(5|10)$ is an isomorphism at degree and principal weight fifteen. This uses the vanishing through relative degree twelve at weight fifteen. No vanishing at weight twenty is needed.

For $m$ positive jets, $s$ translations and Laurent degree $-10-b$, the cost is $5+2s-b$. Vectors of order $j\ge2$ have cost $2j-2$, forms of order $j\ge1$ have cost $2j-1$. The translation Koszul complex leaves $s=5$, with balanced spaces $C_{m,b}$ of cost $15-b$ and differential $D$ lowering $b$ by one. The ordinary degree is $m+5-b$. At fifteen, $m=10+b\le15-b$, leaving only $(10,0),(11,1),(12,2)$.

[weights.py](weights.py) uses the lower-index character $V$ and the two slot characters
$$
 \operatorname{Sym}^j V\otimes V^*-\operatorname{Sym}^{j-1}V,
 \qquad
 \operatorname{Sym}^{j+1} V\otimes V-\operatorname{Sym}^{j+2}V .
$$
Take exterior powers for repeated vectors and symmetric powers for forms. Multiply by $\Lambda^s V^*\otimes\operatorname{Sym}^b(\Lambda^2 V^*)$. With $w$ forms remove $(1+w-b)/2$ from each torus exponent. Multiply by $\prod_{i\ne j}(1-z_i/z_j)$ on the determinant-one torus. Every exponent exceeds $-19$ and the total is zero. Averaging on nineteenth roots leaves only equal residues. Since $5$ is invertible modulo $19$ they are all zero residues, so all exponents vanish. Unordered distinct roots remove the Weyl factor $5!$. The modulus $1000145906715444738077$ exceeds the largest ambient dimension $308549886860600$.

Before balancing, the $s=5,b=0$ dimensions at lengths ten and eleven are $17131,11634$. Alternating the six translation terms with positive sign at $s=5$ gives
$$
 (\dim C_{11,b})_{b=0}^4=(9957,16236,10553,3226,394),
 \qquad 9957-16236+10553-3226+394=1442 .
$$

Write $h_b$ for the homology dimension of this length-eleven row at $b$. The [combined minors](../../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/brackets/README.md) use both $D$ and the positive bracket from the previous length. They already include total derivatives, since $D_fD_h+D_hD_f=[p\wedge f\wedge h]$ on momentum $p$, and wedges of two constant forms span the four-forms. Passing to invariants is exact. At length ten the dimension left after the incoming bracket is at most $17131-16431$. At length eleven the image of $D$ before balancing has dimension $11634-h_0$. Hence the outgoing bracket rank at ten is at least $10891-(11634-h_0)$.

Let $h_{12,2}$ count the third possible contribution. Higher differentials can only reduce the dimension. Substituting $h_0=1442+h_1-h_2+h_3-h_4$ gives
$$
\begin{aligned}
 \dim H^{15}(E)_{15}
 &\le 17131-16431-10891+11634-h_0+h_1+h_{12,2}\\
 &=1+h_2-h_3+h_4+h_{12,2}.
\end{aligned}
$$
Thus only $h_2,h_4,h_{12,2}$ need upper bounds. The length-eleven $b=1$ term cancels. This argument uses neither the length-nine quotient nor the exact length-ten quotient.

The [recorded determinants](../../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/brackets/check.log) are $135,27$ modulo $251$. The replay here checks all $27322$ test jets and source words, including degree, divergence, closedness, torus weight, tensor contractions, compatible cost profiles and pivot permutations. It uses the two determinant residues as inputs to the proof. Recomputing them requires the separate full minor replay at the link above.

## Orbit calculation

Use the [punctured comparison and orbit reduction](../../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/orbit.md) only for $b>0$. In the dual complex the relevant degree $m-b<m$ misses both origin support groups. Away from a decomposable form, contraction by the nonzero square gives a homotopy. On the nonzero decomposable orbit use the plane $P$, normal quotient $N$ and shear space $U=\operatorname{Hom}(N,P)$. With $n$ planar factors of total cost $r$ in the planar grading, $u,c$ copies of $U,\mathfrak{sl}(N)$, exterior translation degree $j$ and stabilizer degree $a$, the allowed values obey
$$
 n+u+c=m,\qquad 2r+u+c+j-a=15-b,\qquad 3(r+j)+u-a=18 .
$$

[shear.py](shear.py) computes the exterior character on the planar $\operatorname{Sym}^{k+2}P$ of costs $k\ge1$. At $n\ge2$ take the coefficient at $r$, subtract the one at $r-1$ times $P$, then add the one at $r-2$. The lower bound $r\ge 2n-4$ follows from the four cubics. For $n=1$ the only terms are $r=1$, with $\operatorname{Sym}^3 P$ at $j=0$ and $\operatorname{Sym}^2 P$ at $j=1$. For $n=0$ keep $\Lambda^j P$ at $r=0$.

Tensor with $\operatorname{Sym}^u U\otimes\operatorname{Sym}^c\mathfrak{sl}(N)\otimes\Lambda^a U^*$. Extract the $GL_3$ determinant power $(a-u)/3$ by the six Weyl permutations and the $SL_2$ multiplicity by subtracting weight $d+2$ from weight $d$. For $(11,2),(11,3),(11,4),(12,2)$ all multiplicities vanish already on the Levi group. In particular the bound is one.

As a separate check, the seven nonzero blocks at $(11,1)$ are also hit by the shear differential. In matrix coordinates let $A$ be the traceless generator matrix, $x$ the two rows of $U$ and $\theta$ the exterior generator matrix for $U^*$. The differential, with its denominator cleared, is the coefficient of the odd parameter $\epsilon$ on the left in
$$
 A\longmapsto A+\epsilon\big(3\theta x-\operatorname{tr}(\theta x)I\big).
$$
In `WITNESSES`, the first list gives powers in $xA^k\theta$, the second the three powers in a determinant of excess rows $xA^k$ or columns $A^k\theta$. The third entry is an optional trace power. Convert the dual planar doublet to $(\theta_1,-\theta_0)$ and contract the listed pairs by the alternating tensor. Unpaired labels take the highest component. These are highest vectors by construction. At a single integer point eleven images give the seven required multiplicities $1,1,3,1,3,1,1$ modulo $1009$. The planar copies are spectators.

## Which classes are compared

Use the [translation isomorphism](../../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/tower/translation.md) at ten inputs. In $B'$ constant vectors insert to zero and all ten constant-form actions annihilate the symbol. Inserting a constant field strength in a primitive is a different operation. The [marked graph identity](../../foundations/bv/marked/README.md) with vanishing one-loop term supplies graph consistency. For the bracket, $Q_gJ=0$, $Q_gK=-\{J,J\}/2$ and Jacobi give closure. The momentum columns and [longitudinal Ward identity](../../../explore/sugra-11d-qme/collaboration/gamma_ward.md) for the graph, and the Euler derivative argument for the curvature vertices, give vanishing on both constant insertions. Commuting form insertion with $Q_g$ gives the ten actions.

The [nonzero pairing](coefficient.md) kills all incoming boundaries. Therefore at unit coupling
$$
 \dim H^{10}(B')_{25}
 =\dim H^{15}(E,\mathfrak{sl}_5)_{15}=\dim H^{15}(E)_{15}=1 .
$$

For general $g$, $Q_g=Q_0+gQ_1$ changes the form count $w$ by zero or two. In a nine-input primitive $B$ at unit coupling retain odd $w=1+2s$, multiply by $g^{s+1}$, $0\le s\le4$. The $Q_1$ term from $w-2$ has the same factor, as do the two terms of each Ward action at a common output count. The weight $2d-2n-w=25$ gives derivative order $d=22+s$ on the primitive, $23+s$ on its differential, including the derivative in each field strength. Thus
$$
 Q_gB=\mathcal O_g+\frac{g}{14155776\pi^{10}}\{J,K\}.
$$
This polynomial identity specializes at $g=0$. The dimension calculation used nonzero coupling.

The [density lift](../../../explore/sugra-11d-qme/curvature-coupling/third-order/comparison.md) filters by **all** fields including $\nu$ in $\rho=1-\nu$. The leading differential sends $\nu$ to $D_aX^a$ with $X^a=\mu^a/\rho$ and $D_a$ the total derivative. In one slot multiplication by momentum is injective with cokernel the positive-order vector coefficients modulo the momentum line. The closed-form slot stays unchanged. Each module has depth at least one at its own origin and is locally free elsewhere. At five or more independent slots the five total momenta are regular by the momentum lemma, so taking the strict quotient commutes with integration by the Koszul comparison. The restriction kernel is acyclic for the leading differential. Successive corrections increase the total field count and preserve the derivative bounds when $n$ counts $X,F$.

For the fixed lower vertices the nonzero pairing is necessary and the lifted equation sufficient for
$$
 \hbar^2\mathcal O_g+\lambda^3\{J,K\}=\hbar^2 Q_gB
 \quad\Longleftrightarrow\quad
 \lambda^3=\frac{g\hbar^2}{14155776\pi^{10}}.
$$
The interaction $I+\lambda J+\lambda^2 K-\hbar^2B$ therefore solves the local equation through weighted order six with degrees two for $\lambda$ and three for $\hbar$. The coefficients of $B$ are not tabulated. This calculation establishes no uniqueness of full primitives, untwisted transfer or higher-order cancellation.

## Replay

Python 3.12 or later and Clang C++17 suffice. Run in this directory.

~~~sh
sh replay.sh | cmp - replay.log
~~~

The scripts execute no production code. Inputs are the two minor files, the two primitive coefficient tables and the saved modular graph ledgers. The higher-form Ward solution, the Laurent and orbit reductions, the two large determinant evaluations and the individual Wick integrations are imported as indicated. [Output](replay.log)
