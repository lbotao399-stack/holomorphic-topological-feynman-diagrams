# Nonsymmetric long slots

Use the [first nonzero long-slot coefficient](README.md#the-first-number-of-nonsingletons), with long type $\mu=(a,b)$, $b>0$, $k=a+b$ and $n=q-12+k$. Write $G$ for the free Lie algebra on $U=J/[J,J]$.

## Passing to free generators of the derived ideal

In $U$-degree $t$, write $K_{\mu,t}$ and $D_{\mu,t}$ for the multilinear kernel and cokernel of
$$
                U\otimes S_\mu G\longrightarrow S_\mu G
$$
on $t$ distinct $U$ labels. These compute first and zeroth homology for the free Lie algebra $G$. Neither permutation module contains the trivial type. Indeed specialization to a one-dimensional $U$ kills the nonsymmetric slot functor already in both terms.

Filter by $U$-degree. The associated graded of $H_i(J;S_\mu J)$ is given for $i=1,0$ by applying $K_{\mu,t},D_{\mu,t}$ respectively to $U^{\otimes t}$. Here applying a permutation module means tensoring over the group algebra of permutations of its labels. This identification follows from a graded free lift of $U$ in $J$. The leading $V$-action is multiplication on each $U$ factor. By the [dimension shift](README.md#the-long-words), positive $V$-homology on each of these graded pieces is zero. Hence the filtered groups have the same vanishing, and taking $V$-coinvariants commutes with this associated graded. Hochschild–Serre for $J\subset L$ now gives
$$
 H_i(L;S_\mu J)= H_i(J;S_\mu J)_V,\qquad i=0,1 .
$$
In particular every first homology class can be represented by a cycle with actor in $J$.

To describe these coinvariants, use $p_i$ for the symmetric variable in the $i$th copy of $U\subset V\otimes\operatorname{Sym}V$. A letter $v$ in that symmetric factor is denoted $p_i(v)$. Embed $U^{\otimes t}$ in $(V\otimes\operatorname{Sym}V)^{\otimes t}$, and then impose $\sum_i p_i=0$, meaning $\sum_i p_i(v)=0$ for every $v$. This detects all the coinvariants used here. Indeed replace the $U$ factors one at a time by $V\otimes\operatorname{Sym}V$. At the first step the kernel on coinvariants comes from
$$
 H_1(V;\mathfrak m\otimes U^{\otimes(t-1)})=\Lambda^{2t}V
$$
by dimension shifting, where $\mathfrak m$ is the positive-degree ideal of $\operatorname{Sym}V$. This possible kernel lies in degree $2t$, where it is the unique exterior copy in $(\Lambda^2V)^{\otimes t}$ and has trivial slot type. Every subsequent step is injective since a free factor is present. The trivial type is absent from $K_{\mu,t}$ and $D_{\mu,t}$. Equivalently we may work with equivariant tensors on $t$ labelled factors by averaging.

Since $2t\le n$ and $q\le22$, we have $t-k\le\lfloor(10-k)/2\rfloor$. For $k\ge5$ this is at most two, so only symmetric or alternating slots are possible by the [excess-two argument](../sixteen/action.md#relative-degree-two-without-a-table). Neither is the nonsymmetric two-row type here. For $k=4$ the only additional test is $t=7$, and the [integer ranks](pencil.log) are $1190$ of $1190$ on $(2,2)$ and $1785$ of $1785$ on $(3,1)$. Thus it remains to consider
$$
      \mu=(1,1),\quad t=4,5,6,\qquad
      \mu=(2,1),\quad t=6.
$$

## The next position

Retain one more slot by removing it from the singleton factor of type $\nu=(6-b,6-a)$. In an allowed enlarged type $\eta$ the leading coefficient must map to zero in $H_0(L;S_\eta J)$ with the remaining singleton labels. Indeed the action on the part with $k+1$ long slots is a diagonal relation. The remaining contribution is the connecting map which brackets the actor into the selected singleton $v$ and inserts the result into the long slots. One may use the $J$-actor representative above. Concretely, in the Chevalley–Eilenberg complex the bracket into a singleton raises the number of long slots by one, so its induced map on homology is independent of the representative. The part of the differential preserving that number uses the adjoint action on $J$ and the trivial action on singleton labels.

There is no mixing with another long type at this $k$. The [symmetric projection](six.md#six-singleton-positions) has already vanished, and there is only one nonsymmetric two-row type at $k=2,3$. At leading $U$-degree the bracket with $v$ sends a generator $u_i$ to $-p_i(v)u_i$. Thus on $K_{\mu,t}$ the map is the sum, over actor labels $i$, of multiplication by $-p_i(v)$ followed by inserting $u_i$ in type $\eta$ and projecting to $D_{\eta,t}$. The filtration calculation above applies also to these nonsymmetric targets. No higher $U$-degree terms can affect this test on the first nonzero degree.

Here are the slot maps with their singleton transfers. Use row forms $A,B$ and write $[X,Y]$ in this paragraph for $A(X)B(Y)-A(Y)B(X)$. For $(1,1)$ the long and singleton factors have types $(1,1),(5,5)$. Moving a singleton into the long type $(2,1)$ leaves $(5,4)$. The map is nonzero already by replacing $Z$ by $Z+sX$ in $[X,Y][Z,W]^5$ and taking the linear coefficient. For $(2,1)$ the corresponding types are $(2,1),(5,4)$, with two possible transfers to
$$
             ((3,1),(5,3)),\qquad ((2,2),(4,4)).
$$
To see both are nonzero put $P=[X,Y][X,Z][Z,W]^4$, and write $E_{XY}$ for replacing one $Y$ by $X$ and summing. The first transfer gives $E_{XZ}P=4[X,Y][X,Z][X,W][Z,W]^3$. For the second use
$$
          (E_{YZ}-E_{XZ}E_{YX})P=6[X,Y]^2[Z,W]^4.
$$
Each is the unique indicated one-box coupling up to nonzero scale by Pieri. Consequently on the partner variables the $(5,5)$ test uses their full one-position extraction, as do the two $(5,4)$ tests jointly.

## Integer tests and polynomial degree

For a direction $c=(c_1,\ldots,c_t)$ with $\sum_i c_i=0$, replace $p_i$ by $p_i+c_i z$ with an additional symmetric variable $z$. For a coefficient polynomial take the highest power of $z$ after this substitution. On transferring a partner to $z$, the resulting term one degree higher uses the following map
$$
  K_{\mu,t}\longrightarrow D_{\eta,t},\qquad
     \sum_i u_i\otimes P_i\longmapsto
     \sum_i c_i\,\operatorname{pr}_{\eta}(u_i\otimes P_i) .
$$
The [calculation](pencil.py) proves injectivity in each row.

| $t$ | $\mu$ | $\eta$ | $c$ | Kernel dimension | Rank on the kernel |
|---:|---|---|---|---:|---:|
| 4 | $(1,1)$ | $(2,1)$ | $(-1,1,0,0)$ | 1 | 1 |
| 5 | $(1,1)$ | $(2,1)$ | $(-4,1,3,0,0)$ | 5 | 5 |
| 6 | $(1,1)$ | $(2,1)$ | $(-40,1,3,9,27,0)$ | 26 | 26 |
| 6 | $(2,1)$ | $(2,2)$ | $(-1,1,0,0,0,0)$ | 6 | 6 |
| 6 | $(2,1)$ | $(3,1)$ | $(-1,1,0,0,0,0)$ | 6 | 6 |

In the labelled realization the actor-weighted sum before substitution is equivariant. Its vanishing is therefore an identity of tensors before extracting this highest coefficient, even though the chosen direction itself need not be permutation invariant.

Write $h$ for the highest degree in $z$ on the input. The two-row polynomial with partner rows of length $5,5$ or $5,4$ must be killed by transferring one label from either row to $z$, by injectivity in the table. Indeed one-position extraction decomposes by the removable boxes of the partner shape, and every projection has been tested. The transfer from the first row alone is injective when $h<5$ by the two-row lowering argument. In the $(5,5)$ case a surviving coefficient would be highest in the three rows ordered as $z$ and the two partner rows, of weight $(h,5,5)$. It therefore forces third row at least five in the full ordinary letter type by branching.

For $(1,1)$ at twenty letters $n=10$ and $t=4,5$. The total symmetric degree is $n-t$ and each of the $t$ factors has degree at least one. Only two or three variables are shifted in the respective rows of the table. Thus $h\le10-2\cdot4+2=4$ or $h\le10-2\cdot5+3=3$. At twenty-one and twenty-two letters the third-row condition excludes the result instead. For $(2,1)$ we have $n\le13$, $t=6$ and $h\le13-2\cdot6+2=3$. This excludes all cases.

## Reproducing the ranks

The [program](pencil.py) uses right-nested words on each block of a set partition, with the largest label last. They form a basis by Jacobi and expansion in associative words ending with that label. In a bracket the word not containing the greatest label acts by its associative expansion, giving right-nested words in that basis. On distinct blocks use one two-row minor for $(1,1)$, two choices of a minor times an $A$ entry for $(2,1)$, two pairings of minors for $(2,2)$ and the three choices of a minor involving the first block for $(3,1)$. These give bases by the two-row determinant relations. Compute the adjoint action by bracketing into each factor in turn. For insertion into $(2,1)$ or $(3,1)$ multiply by $A(u_i)$. For $(2,2)$ replace the unpaired $A$ entry by its determinant with $u_i$. This is well-defined by the three-term minor identity.

With $d_\mu,d_\eta$ the action matrices and $M_c$ the insertion before quotient, the [integer rank test](pencil.log) is
$$
 \operatorname{rank}\begin{pmatrix}d_\mu&0\\M_c&d_\eta\end{pmatrix}
     =\dim\operatorname{dom}d_\mu+\operatorname{rank}d_\eta .
$$
All ranks are over the rationals using integer matrices.
