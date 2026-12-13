# The first quantum kernel at rank two

In the [gauged quantum complex](README.md) let $N$ be the physical rank and $k$ the number of auxiliary flavours. Write $r=k+1$ and $L=r(N+r)$. A letter of odd-coordinate weight $w$ and total holomorphic derivative count $p$ has level $2w+3p$. This is additive on chains, with endpoints and the loop parameter at level zero. Both differentials preserve level.

**Theorem.** At rank two the quantum Berezin map is a cohomology isomorphism below level $2L$ and a surjection at level $2L$. Its full kernel at that level consists of the rectangular classes in ghost number $1-r^2$, with their loop-parameter multiples. For one and two flavours the exact dimensions at fixed loop parameter are **126** and **2,288** at levels **16** and **30** respectively. This concerns the auxiliary classes killed by integration, distinct from the physical threshold state at level 24.

More generally, for every positive rank the first nonzero quantum kernel occurs at exactly $2L$. The full rectangle survives when $k\ge 2N-1$. We describe the possible quotient for other ranks below.

## From the auxiliary calculation to the quantum kernel

Let $K$ be the kernel of integration **on chains**. Integration is surjective by trace generation and the determinant vacuum. At levels below $2L$ all words have fewer than $L$ letters and the [finite filtered comparison](README.md#quantum-comparison-with-the-physical-complex) applies. At level $2L$, words of length $L$ consist entirely of the three even scalar letters. They form a subcomplex with differential $\Delta$ alone. Indeed the classical split is empty, two scalars cannot supply even the first fan's required odd degree, and the ghost-spoke correction needs top letters.

Filter $K$ first by increasing total odd weight and on each graded piece by decreasing physical letter number. The first differential on the resulting graded spaces is $\Delta$. Integration preserves these degrees before passing to cohomology, so taking the graded kernel amounts to the kernel on each degree. By the [auxiliary theorem, (26)–(28)](../determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range) the quotient of $K$ by its all-scalar length-$L$ subcomplex is acyclic. Thus inclusion of that subcomplex induces an isomorphism on cohomology.

In detail, let $V_\lambda$ be the symmetric group representation for the partition with $N+r$ rows of length $r$. Permuting polarized letters simultaneously permutes the two endpoint labels and the physical scalar slots. Taking these finite-group invariants over the rationals is exact. Consequently the answer for $H(K)$ is
$$
 W=\left(V_\lambda\otimes V_\lambda\otimes
                 (\mathbb Q^3)^{\otimes L}\right)^{S_L}
 \quad\text{in ghost number }1-r^2,
$$
extended by the coefficient ring. The one-scalar weight has multiplicity one by irreducibility. The [independent character sum](../../../../notes/reviews/2026-12-13-quantum-brane.md) calculates the dimensions above.

For the kernel **on cohomology** we must divide $W$ by the image of the connecting map from the physical complex. That map may be tested on the zero-jet component of a physical cycle. Indeed inside $K$ all terms with positive derivative count form an acyclic subcomplex by the same filtration, and setting positive jets to zero induces an isomorphism on $H(K)$. This specialization commutes with the differentials since positive-order terms always increase both derivative counts. The zero-jet calculation can be made separately in every power of the loop variable.

An incoming zero-jet component must have odd weight $L$ and ghost number $-r^2$. A word of length $\ell$ then has ghost number $\ell-L$, so
$$
 \ell=rN,\qquad w_1+w_2+w_3=L,\qquad w_i\le rN.
$$
The one-scalar class always survives. For $r>2N$ there is no incoming weight. At $r=2N$ every letter must be the top letter $b$. A conjugation-invariant polynomial in $b$ closed under $Q_0$ depends only on $\operatorname{tr} b$. In fact its directional derivative along every commutator is zero by the independent scalar and two-index letters in $Q_0 b$. Commutators span the traceless matrices. Hence it lifts to a free closed trace and the connecting map vanishes. This proves the general claims and treats all $k\ge3$ at rank two.

## All seven exceptional rank-two weights

At $N=2$ and $k=1,2$ we compute the entire space of physical cycles in the indicated degrees. For each weight let $A$ be the free trace span, $d$ its classical split, and $E$ evaluation on arbitrary two-by-two matrices with graded entries. The physical cochains are spanned by $EA$ by polarization and invariant index contraction. Because $Ed=Q_0E$, it suffices to show
$$
 \dim E(\ker d)=\operatorname{rank} E-\operatorname{rank}(Ed).
$$
Indeed lift the selected free cycle by multiplying by the normalized empty determinant vacuum. Its zero-jet differential vanishes. Any positive-jet discrepancy in computing a connecting class is in the acyclic part already identified.

| $k$ | Odd weights up to permutation | $\dim A$ | $\operatorname{rank}d$ | $\operatorname{rank}E$ | $\operatorname{rank}(Ed)$ | $\dim E(\ker d)$ |
|---:|:---|---:|---:|---:|---:|---:|
| 1 | (4,4,0) | 1 | 1 | 1 | 1 | 0 |
| 1 | (4,3,1) | 13 | 12 | 8 | 7 | 1 |
| 1 | (4,2,2) | 40 | 31 | 24 | 16 | 8 |
| 1 | (3,3,2) | 82 | 65 | 48 | 33 | 15 |
| 2 | (6,6,3) | 20 | 20 | 4 | 4 | 0 |
| 2 | (6,5,4) | 118 | 115 | 28 | 25 | 3 |
| 2 | (5,5,5) | 306 | 291 | 76 | 65 | 11 |

The [calculation](endpoint.py) enumerates all ordered multisets and all cuts into traces, then uses cyclic and graded permutation signs and rational elimination. It checks every free null vector before evaluating. Run `python3 -B endpoint.py` to verify the [exact table](endpoint.json). The [independent replay](../../../../notes/reviews/2026-12-13-quantum-endpoint.md) checks the lift by a different enumeration. Since every possible incoming cycle lifts, the connecting map is zero. Exactness now proves both the claimed kernel and surjectivity at the first failure level.
