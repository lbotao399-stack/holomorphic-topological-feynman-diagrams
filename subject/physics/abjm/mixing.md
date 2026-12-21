# All lengths from the two-loop ABJ(M) diagrams

Use the separated correlators of [Bianchi (2.1)–(2.12)](https://arxiv.org/pdf/2608.27701v1#page=4) in dimensional reduction and the same Feynman gauge. There is no finite redefinition of the composite operators. At protected dimension $n$, the operators are products of $p_j=\operatorname{Tr}((Y^1\bar Y_2)^j)$ indexed by partitions of $n$. The conjugate insertion interchanges the two flavor labels. Strip the factors of (2.12) so that $G^{(0)}$ is the free color pairing and $G^{(2)}$ its two-loop correction.

**The six entries of (4.27) and the last entry of (4.28) determine the correction at every length.** We use these [evaluated diagrams](https://arxiv.org/pdf/2608.27701v1#page=15) as input. The proof keeps their three master-integral combinations $A,B,C$ of (4.23)–(4.25) formal. It requires no conjecture about the transcendental weights of the integrals.

## Why there are only five operators

Remove the two insertions from a Wick contraction and keep their attached scalar ends as external legs. A connected component has equally many ends at both points. Indeed the flavor generator with diagonal $(1,-1,0,0)$ gives every left scalar charge $+1$ and every right scalar charge $-1$. Each component conserves this charge. The two gauge centers then give equal incoming and outgoing counts of each species. Vacuum components divide out.

Suppose there are $r$ ends at each point, $I$ internal propagators between the $V$ interaction vertices, and $\ell=I-V+1$ independent loops after removing the insertions. In the [single-trace action (3.20)–(3.24)](https://arxiv.org/pdf/0806.3498v4#page=10), with [unequal ranks allowed](https://arxiv.org/pdf/0807.4924v3#page=2), a vertex of valence $d_v$ costs $d_v/2-1$ powers of the inverse Chern–Simons level after allocating the gauge propagator factors to their ends. The same count holds for the ghost cubic. Hence
$$
 \sum_{\substack{v\\\text{interaction vertices}}}(d_v/2-1)
 = I+r-V=r-1+\ell.
$$
A disconnected pair of first-order corrections vanishes. The two-line graph is a single Chern–Simons exchange. Its pseudoscalar contraction has only the separation vector and the metric available after integration. The one-line scalar self-energy at this order has either the antisymmetric gauge contraction or a scaleless tadpole. The integrations factor in position space with the insertion points fixed. This agrees with [§§4.2–4.4](https://arxiv.org/pdf/2608.27701v1#page=10).

Every other scalar line is a free spectator. A component with $r$ ends on each side acts on the first insertion by $r$ matrix derivatives selecting its legs and $r$ multiplications reconstructing the outgoing legs for the free pairing. The derivatives act only on the insertion. Normal ordering, denoted by colons, means exactly this. The free Wick pairing with the other insertion assigns all outgoing and spectator legs. Labelling the chosen ends first and dividing by their permutation multiplicities gives coefficients independent of $n$ since the matrix derivatives already count all choices of ends. The spectator powers of the free propagator cancel those in (2.12).

At two loops $r\le3$. At $r=3$ the connected block is a tree. Every sewing of two different traces along a tree edge joins them into one trace, by the full unitary matrix propagator. This includes each ordering of the cubic commutator and both rectangular index lines of a bifundamental propagator. Thus the order-three symbol has **one trace**. At lower orders allow every product of traces.

For clarity, the matrix derivative $\partial_{Y^1}$ has the reverse rectangular type to $Y^1$. Its component with labels $\hat j,i$ is differentiation with respect to $(Y^1)^i{}_{\hat j}$. Use the reverse type also for $\partial_{\bar Y_2}$. Take highest derivative terms first, so matrix entries of a symbol commute while matrix multiplication retains its order. The two infinitesimal gauge generators on invariant polynomials give the substitutions
$$
 Y^1\partial_{Y^1}=\partial_{\bar Y_2}\bar Y_2,\qquad
 \bar Y_2\partial_{\bar Y_2}=\partial_{Y^1}Y^1
 \quad\text{in the highest symbol on invariants}.
$$
Indeed their differences, with derivatives ordered to the right, annihilate the insertion. In a contracted symbol put this generator at the far right. Every commutation needed to do so contracts a derivative with a field and lowers the order by one. The resulting terms are still invariant and preserve the two species counts. This argument also applies to a pair across the end of a trace by cyclicity of the symbol.

A trace alternates rectangular directions. The substitutions exchange an adjacent multiplication and derivative while respecting these directions. Thus a trace at fixed counts reduces to one word. A cyclic shift changes the starting gauge space. With three multiplications and three derivatives there is one single-trace possibility. At order two the trace lengths are four or two plus two. In the latter case the derivative counts split as one plus one or zero plus two. At order one only the Euler operator remains. All terms annihilate constants, so no constant operator is needed.

The following rows span the result. The permutation action is on the $n$ pairs in the trace contraction.

| Operator on the first insertion | Action |
|---|---|
| $:\operatorname{Tr}(Y^1\partial_{Y^1}):$ | $n$ |
| $:(\operatorname{Tr}(Y^1\partial_{Y^1}))^2:$ | $n(n-1)$ |
| $\tfrac12:\operatorname{Tr}((Y^1\partial_{Y^1})^2):$ | Sum of transpositions |
| $\tfrac13:\operatorname{Tr}((Y^1\partial_{Y^1})^3):$ | Sum of three-cycles |
| $p_1\operatorname{Tr}(\partial_{\bar Y_2}\partial_{Y^1})$ | Remove one contracted pair and multiply by $p_1$ |

An [independent normal-order enumeration](mixing_symbols.py) retains every lower-order contraction in the generator exchanges. It reduces the two order-one words, eight order-two products and eight single-trace order-three words to these five operators. Direct deletion of the chosen scalar slots and closure of both gauge index loops checks all [7,812 matrix entries](mixing_symbols.log) through dimension seven.

For the two permutation rows the derivatives choose distinct $Y^1$ slots and cyclically reconnect their unhatted indices. Each cycle is counted once for each starting slot. For the last row the derivative trace is the free adjoint of multiplication by $p_1$ by Wick contraction.

## Fixing the coefficients

Use $\sigma=N_1+N_2$, $\rho=N_1N_2$, $\Delta=N_1^2+N_2^2-2$ of (4.26) for the two gauge ranks $N_1,N_2$. Matrices act by rows on the ordered basis $p_3,p_2p_1,p_1^3$. The last three rows of the operator table give, respectively,
$$
 \begin{pmatrix}0&3&0\\2&0&1\\0&3&0\end{pmatrix},\qquad
 \begin{pmatrix}1&0&1\\0&2&0\\2&0&0\end{pmatrix},\qquad
 \begin{pmatrix}0&3\sigma&3\\0&\rho+4&2\sigma\\0&0&3(\rho+2)\end{pmatrix}.
$$
For example, cutting $p_3$ at a $Y^1$ and a $\bar Y_2$ gives three choices each of an unhatted loop, a hatted loop or two separate remaining traces. In $p_2p_1$ the cuts in different traces give four joined terms.

With the [tree metric (3.7)](https://arxiv.org/pdf/2608.27701v1#page=7), direct multiplication of the published matrix gives
$$
 G_3^{(2)}(G_3^{(0)})^{-1}
 =3(-\Delta A+2\rho B-2C)\mathbf1+
 2(B-C)\begin{pmatrix}
 0&0&-3\\
 2\sigma&-(\rho+4)&-\sigma\\
 0&3\sigma&-3(\rho+2)
 \end{pmatrix}.
$$
The entries $(3,1),(1,3),(2,1)$ successively fix the three-cycle, pair and transposition coefficients to $0,-2(B-C),2\sigma(B-C)$. The remaining scalar is linear in $n$ and $n(n-1)$. At $n=4$ subtract the known terms from the last diagonal in (4.28). With $\Omega=(\rho+1)^2-\sigma^2$,
$$
 \begin{aligned}
 G^{(0)}_{4;5,5}&=24\rho(\rho+1)(\rho+2)(\rho+3),\\
 G^{(0)}_{4;4,5}&=24\rho(\rho+2)(\rho+3)\sigma,\\
 G^{(2)}_{4;5,5}
 &=96\rho(\rho+2)(\rho+3)
 [- (\rho+1)\Delta A+3\Delta B+(2\Omega-\Delta) C],\\
 \frac{G^{(2)}_{4;5,5}
 -2(B-C)(6\sigma G^{(0)}_{4;4,5}-4(\rho+3)G^{(0)}_{4;5,5})}{G^{(0)}_{4;5,5}}
 &=4(-\Delta A+2\rho B-2C).
 \end{aligned}
$$
The coefficient of $n(n-1)$ is therefore zero. The full correction is the free pairing with
$$
 \boxed{\displaystyle
 n(-\Delta A+2\rho B-2C)\mathbf1
 +2(B-C)\left[
 \frac{\sigma}{2}:\operatorname{Tr}((Y^1\partial_{Y^1})^2):
 -p_1\operatorname{Tr}(\partial_{\bar Y_2}\partial_{Y^1})
 \right].}
$$
The other diagonal displayed in (4.28) follows with zero residual. [Symbolic reconstruction](mixing.py) · [Output](mixing.log)

## Finite ranks and the planar limit

For a partition $R$ let $c_R$ be its total box content and $F_R$ its Schur norm in (3.4). Each box in row $i$, column $j$ contributes $j-i$ to the content and $(N_1+j-i)(N_2+j-i)$ to the norm product. The sum of transpositions acts by $c_R$, by summing the Jucys–Murphy eigenvalues in a standard tableau. The Pieri rule for $p_1$ adds one box with coefficient one. Thus on a Schur polynomial $s_S$ the derivative trace removes one box with coefficient $F_S/F_T$ for the predecessor $T$. The matrix element in the free pairing is
$$
 \begin{aligned}
 G^{(2)}_{n;R,S}={}&\delta_{RS} F_R
 \left[n(-\Delta A+2\rho B-2C)+2\sigma(B-C)c_R\right]\\
 &-2(B-C)
 \sum_{\substack{T\vdash n-1\\ T\nearrow R,\ T\nearrow S\\
                  \text{common predecessors}}}
 F_R\,\frac{F_S}{F_T}.
 \end{aligned}
$$
Here $\delta_{RS}$ tests equality of the two partitions. The quotient denotes the single added box factor. Each term vanishes if either Schur polynomial is null, since the product is symmetric in $R,S$ and contains $F_R$. This extends the generic-rank calculation polynomially to all ranks, including rank one.

At the [physical values (6.11)](https://arxiv.org/pdf/2608.27701v1#page=19), $A=\zeta(2)$, $B=-\zeta(2)$, $C=0$, this is
$$
 \boxed{\displaystyle
 G^{(2)}_{n;R,S}=-\zeta(2)\delta_{RS}F_R
 [n(\sigma^2-2)+2\sigma c_R]
 +2\zeta(2)
 \sum_{\substack{T\vdash n-1\\T\nearrow R,\ T\nearrow S\\
                 \text{common predecessors}}}
 F_R\,\frac{F_S}{F_T}.}
$$
In particular the non-diagonal part can move only one box. No other mixing channel survives the two-loop sum. The matrix is a correction to the norm in the specified basis, with protected scaling dimensions.

For trace labels $\mu,\nu$ of size $n$, the term of highest total rank degree in the free contraction is $\delta_{\mu\nu}z_\mu\rho^n$, where $z_\mu$ counts permutations commuting with a permutation of type $\mu$. The transpositions gain only one rank degree from $\sigma$. Removing a pair gains two powers only when both indices close, precisely when cutting one whole $p_1$ trace. There are $m_1(\mu)$ such parts. Thus the degree $2n+2$ term is
$$
 \delta_{\mu\nu}z_\mu\rho^n
 \left[-n(N_1^2+N_2^2)A+2\rho\big((n-m_1(\mu))B+m_1(\mu)C\big)\right].
$$
This proves [(5.1)–(5.2)](https://arxiv.org/pdf/2608.27701v1#page=16) and [(6.1)–(6.13)](https://arxiv.org/pdf/2608.27701v1#page=17) given the finite diagram inputs.

## Independent contractions at dimension six

[Wick replay](mixing_wick.py) · [Output](mixing_wick.log). For each matrix entry, pair the $n$ fields of each species using permutations $\sigma_1,\sigma_2$ of the slots. Regard $\mu,\nu$ as representatives of the two trace types. Following the two index lines gives respectively the cycle counts of
$$
 \mu^{-1}\sigma_1^{-1}\nu^{-1}\sigma_2,\qquad \sigma_1^{-1}\sigma_2.
$$
Use them as the powers of $N_1,N_2$. Group identical terms by conjugacy. For the transposition operator exchange two slots before contracting. For the pair operator cut a pair on each side, count the index loops already closed, and freely contract the remaining fields. These three polynomial matrices agree entry by entry with a separate Schur calculation at all dimensions one through six. This checks the color derivation beyond the paper's dimension-five test. The dynamical input is unchanged.

For example, at ranks $(3,5)$ and trace labels $(3,2,1),(2,2,2)$,
$$
 \frac{G^{(2)}_{6;(3,2,1),(2,2,2)}}{\zeta(2)}
 =-6(8^2-2)\cdot2965248000
 -16\cdot45492710400+2\cdot223799500800
 =-1383356620800.
$$

~~~sh
python3 -IB mixing.py | cmp - mixing.log
python3 -IB mixing_wick.py | cmp - mixing_wick.log
python3 -IB mixing_symbols.py | cmp - mixing_symbols.log
~~~
