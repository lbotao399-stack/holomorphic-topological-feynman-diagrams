# The degree-nine scalar normal group at weight thirty

Let $\mathfrak s=\mathfrak{svect}_3$ with Taylor weight $j-1$ on an order-$j$ coefficient. Then
$$
                        H^i(\mathfrak s)_{30}=0
                              \qquad (0\le i\le9).                 \tag{1}
$$
At order twelve, $T=21$, normal index $R=10$ and vector count $h=2$, the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) has signed form count $21-2\cdot10-1=0$, Taylor weight $30$ and ordinary degree $33-(6+20-2)=9$. The [puncture bound](scalar-normal.md#the-puncture) identifies this supported normal group with (1). Thus every frame and plane component at this index and vector count vanishes on all invertible charts, including the [first distinct line at $N=6$](cyclic-line.md).

## Relative cochains

Apply the [three-translation calculation](scalar-normal.md#ordinary-cochains) relative to $\mathfrak{sl}_3$. If $m$ counts positive fields and $j$ translations, the positive part has Taylor weight $30+j$. At positive weight $u$ its single-slot character is the degree $u+1$ monomial character times the sum of inverse component characters, minus the degree-$u$ character by divergence. For $m$ slots take the exterior character. Extract the coefficient of $(10,10,10)$ with the Weyl alternating sum after adjoining the $j$ translations. The largest requested component of the positive character is thirteen. Each further slot lowers a component by at most one, so after $m$ slots the [integer recurrence](scalar-thirty.py) can discard exponents above $19-m$.

For $m\ge3$ only the three-translation row modulo total momentum survives. Its dimension is the alternating sum of the four character counts ending with a positive sign on the last one. The earlier rows $m<3$ have no invariants. The counts and the outgoing cochain ranks on the surviving row are

| $m$ | 0 translations | 1 | 2 | 3 | Integrated | Outgoing rank at least |
|---:|---:|---:|---:|---:|---:|---:|
| 0, 1, 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| 3 | 2 | 4 | 4 | 2 | 0 | 0 |
| 4 | 276 | 884 | 949 | 342 | 1 | 1 |
| 5 | 15412 | 53052 | 61346 | 23854 | 148 | 147 |
| 6 | 369197 | 1358273 | 1682705 | 702873 | 9244 | 9097 |

## The outgoing ranks

Use the [conserving-wave test](eight-pencil.md#scalar-normal-cohomology-at-weight-eighteen) with eleven three-momentum determinants. For momenta $p_i$ and polarizations $u_i$ take the alternating sum of a product of these determinants and the $m$ evaluations $p_{a_i}(u_i)$. Every momentum must occur at least twice, and the total degree is $m+33$. To test the differential on $m+1$ waves, use zero-based positions $i<j$. Replace the pair by the first slot
$$
        (p_i+p_j,\ p_j(u_i)u_j-p_i(u_j)u_i)
$$
with sign $(-1)^{i+j}$, preserving the order of the remaining slots, and sum. The momenta obey $\sum_i p_i=0$ and $p_i(u_i)=0$ slotwise. The modular choices lift integrally by taking the negative sum for the last momentum and cross products for each polarization.

The [evaluator](scalar-eighteen.cpp) uses the prime 17. Reject raw test lists with a zero polarization. For six inputs the sampler also varies the incidence counts on up to three chosen labels, keeping at least two occurrences of every momentum. Preliminary evaluations on $m$ waves only choose input symbols. The rank lower bounds come from the fused evaluations. Each of the two signs contributes at most eight to the exponent of the generator 3, and each nonzero factor contributes at most fifteen. Thus the first ten factors give at most $166$. Reduce this exponent modulo 16 while retaining $255$ for zero. The remaining seven factors give at most $120$ together with the retained exponent. Saturated byte addition therefore preserves every nonzero product. Each permutation sum is at most $720\cdot16$ and the remaining sum at most $21\cdot720\cdot16$. An elimination entry then adds at most $9264\cdot16^2$, within signed 32-bit range.

The [rank transcript](scalar-thirty.log) proves
$$
                  1+147=148,\qquad 147+9097=9244 .
$$
Since successive differentials compose to zero the relative complex is exact through $m=6$. The filtration taking the cohomology of the linear fields first gives the absolute assertion (1).

Run `python3 -IB scalar-thirty.py | cmp - scalar-thirty.log` in this directory.
