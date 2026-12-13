# Integer series moments and partitioned five-spoke wheel integration

[compact_w5.py](compact_w5.py) supports precisely the two-star five-spoke
routes in [solve.py](solve.py). It checks the archived graph, source order,
cycle tree through the original polynomial digest, cubic edge set, unsourced
centers 0 and 6, both parallel pairs, and the final five-spoke wheel.
It recomputes the bare answer and all bare transfer counts before the
first current. A completed graph 83 replay reproduced every field of
the ordinary evaluator, including its 15 independent first-current
integrals and 48 reconstructed coefficients.

## Four independent segment moments

The original integer numerator has monomials with powers $p_e$ of the
sixteen resistances. Let $a_c=\sum_{e\in c}(p_e+1)$ for each suppressed
chain $c$, and let $R_c$ denote its total resistance. Each monomial
coefficient is multiplied by the product of all chain factors
$$
\frac{\prod_{e\in c}p_e!}{(a_c-1)!}
$$
and the exponent of $R_c$ becomes $a_c-1$. Call the resulting bare
polynomial $P$. Inserting the **fraction** of the resistance on segment
$e$ of chain $c$ adds the factor $(p_e+1)/a_c$. Call that polynomial
$P_e$. Since $\sum_{e\in c}P_e=P$, omitting the last segment of each
chain leaves exactly $16-12=4$ additional polynomials. Singleton chain
factors are one. If $m$ chains are nonsingletons, multiplying by
$(8!)^m$ clears every denominator because the bare powers satisfy
$1\le a_c<8$. Every integer division checks its remainder.

For the selected original edge $e$ and one canonical source direction,
write $f_k$ for the tree flow on any original edge $k$, $C_k$ for its
column in the cycle matrix and $s_k$ for the orientation of edge $k$
along its chain. The common chain column is $C_c=s_kC_k$ for each
$k\in c$. Put
$$
M=\sum_c R_c C_c C_c^{\mathsf T},\qquad U=\det M .
$$
The routine checks $M\operatorname{adj}(M)=U I$. It uses the exact
current numerator
$$
f_e U P-
\sum_c R_c\bigl(C_e^{\mathsf T}\operatorname{adj}(M)C_c\bigr)
\sum_{k\in c}s_k f_k P_k .
$$
Indeed the correction to the particular tree flow is obtained from
the cycle equations by solving with $M^{-1}$. Each segment resistance
in the correction supplies $R_c$ times its fraction. If $\ell$ is the
last edge of $c$, rewrite the inner sum as
$$
s_\ell f_\ell P+\sum_{k\in c,\ k\ne\ell}(s_k f_k-s_\ell f_\ell)P_k .
$$
This collects the small polynomial factors before multiplying by
$P,P_k$.

## Reducing memory

Place the exponents on edges $(1,4)$ and $(2,5)$ first in FLINT's
lexicographic order. Read one monomial and coefficient at a time by
index. Neither edge is removed or merged at either star. Powers on
both edges are therefore fixed throughout each homogeneous perimeter
division and parallel merger. Distinct pairs cannot contribute to
the same labelled terminal power vector. The script processes one
such block at a time, adding the resulting wheel integrals and counts.
Each parallel beta factor introduces one further common $(q-1)!$
as in [the graph 243 calculation](case243.md), with $q=8$ or $9$.
No monomial is discarded to meet a size threshold. Peak memory can
still depend on the size of the full current polynomial in FLINT.

With the [usual dependencies](requirements.txt), replay an existing
case or extend an archived bare record explicitly. The latter updates
the record only when all first-current integrals and relations pass.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B compact_w5.py 83
python -B compact_w5.py --write 104
```
