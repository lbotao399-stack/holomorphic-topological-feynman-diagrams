# Degree thirteen at principal weight twenty-five

Use the positive integrated complex $S$ of [the relative comparison](../STRONG.md) with unit coupling. Its differential $Q$ is the strict bracket on conserving waves. The [dimensions](../endpoint.md) at weight 35 and the [preceding rank](../SEVEN.md) give
$$
 23 \xrightarrow{\ 23\ }1090\xrightarrow{\ \operatorname{rank} Q\ }19163
 \qquad\text{at lengths }7,8,9 .
$$
The following integer minor has nonzero determinant modulo 251, so $\operatorname{rank}Q\ge1067$ in characteristic zero. Since $Q^2=0$, the upper bound is $1090-23=1067$. Thus for $E=E(5|10)$ and its linear subalgebra $\mathfrak h=\mathfrak{sl}_5$,
$$
 H^{13}(E,\mathfrak h)_{25}
 \cong H^8(S)_{35}=0,\qquad
 \dim H^{14}(E,\mathfrak h)_{25}\le19163-1067=18096 .
$$

## Columns

Use the volume, signs and unnormalized polarization of the [seven-slot calculation](../SEVEN.md). Number the eight slots from zero. For a mask $A$, $p_A$ lists the covectors at its set bits in increasing order. The vector polarization $u_i$ obeys $p_i(u_i)=0$. A potential polarization $\alpha_i$ represents $p_i\wedge\alpha_i$.

The first 933 [rows of masks and labels](one.txt) are of the form $A,B,C,f_0,\ldots,f_6$. Use the signed sum over permutations of the seven vector arguments in
$$
 \det(p_A)\det(p_B)\det(p_C,p_7,\alpha_7)
 \prod_{\substack{0\le i\le6\\\mathrm{vector\ slots}}}p_{f_i}(u_i).
$$
The final 134 [rows](seven.txt) have entries $7,H_3,\ldots,H_7,t,k$. Use the symmetric sum over the seven form arguments of
$$
 p_t(u_0)\det(p_1,\alpha_1,p_2,\alpha_2,p_k)
 \prod_{\substack{3\le j\le7\\\mathrm{single\ form\ determinants}}}
 \det(p_{H_j},\alpha_j).
$$
Each $H_j$ contains $j$. The code checks the mask sizes, labels and at least two powers of each momentum in every term. The two degrees in momenta are 21 and 24, hence both principal weights are 25,
$$
 2\cdot21-2\cdot8-1=2\cdot24-2\cdot8-7=25.
$$
Apply all ten constant-form actions $D_f$ once as in the [product map](../endpoint.md#fixed-positive-length). This gives columns in $S^8_{35}$ before applying $Q$. The rank argument requires no assertion that the seeds span.

## Rows

Each line of [waves.txt](waves.txt) begins with the form count one, followed by nine pairs of five-component inputs. The first eight pairs are $p_i,u_i$, the last $p_8,\alpha_8$. The [replay](verify.py) verifies conservation and transversality over the integers. This ensures the same evaluations are available in characteristic zero. Momentum conservation kills total derivatives, and replacing a potential by a longitudinal input gives zero.

For $0\le i<j<8$ move the collapsed bracket to the first slot with momentum $p_i+p_j$ and polarization
$$
 (-1)^{i+j-1}\big(p_i(u_j)u_i-p_j(u_i)u_j\big).
$$
For $j=8$ use a potential at $p_i+p_8$ with polarization
$$
 (-1)^i\big(\alpha_8(u_i)p_8-p_8(u_i)\alpha_8\big).
$$
Keep the other slots in order. The collapsed test is zero at zero fused momentum by the positive cutoffs. Next apply the ten actions to these tests, in lexicographic order of the two coordinate axes. For the coordinate two-form $f$ they send a vector $u$ to $-\iota_u f$ and a potential $\alpha$ at momentum $p$ to $(f\wedge p\wedge\alpha)^\sharp$ with the source inverse volume. Multiply by $-1$ for every preceding vector. Reversing the order of the ten actions gives the same common sign on every column, since they anticommute on conserving tests. Finish by summing the polarized seed over all the resulting test terms and over the initial collapsed pairs.

[The action](action.hpp) expands signed coordinate directions by multilinearity, adding all paths to each word of eight directions. It drops a word only if the remaining actions cannot reach the prescribed form count. [One form](one.cpp) uses a base-seven address for the choice of momentum at each vector, omitting its own. The momentum of the potential is moved to its sorted position in the four-covector minor with one sign per interchange. [Seven forms](seven.cpp) uses a base-five address for the five single potential directions. For the paired determinant its two degree-two blocks commute. Moving the last covector $p_k$ before the second polarization gives the minus sign in the cofactor. The seven choices of $t$ and six of $k$ give 42 entries per address.

Each step of the action has at most $8\cdot25$ elementary contributions per output word, of magnitude at most $250^2$. For a fixed potential direction in the first program each contraction address receives at most $5^7$ residues bounded by 250. After reduction, a fixed potential position adds at most $7!\,250^2$ per column. These bounds, including the preceding residue, are below $2^{31}$. In the second program the sum for each collapsed pair has magnitude at most $8!\,5^5\,250^2<2^{63}$. The four-covector products use signed 64-bit arithmetic, and the hash multiplication uses unsigned 32-bit arithmetic.

## Determinant

With the indicated ordering the leading 933 columns and rows give determinant 212 modulo 251. Subtracting their projection from the other columns leaves a square matrix of size 134 with determinant 209. Direct elimination of the [full matrix](verify.log) gives
$$
 \det=212\cdot209=132\pmod{251},\qquad \operatorname{rank}=1067 .
$$
The seven-form construction and a separate calculation of the projected determinant were supplied by Codex `bulk_four`. Run here with a C++17 compiler and Python 3 with `python-flint`. The default is three workers. Set `WORKERS=1` for serial evaluation.

```sh
bash replay.sh | cmp - verify.log
```
