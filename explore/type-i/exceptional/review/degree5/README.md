# Independent fifth-order current maps

At weight 25 use the even two-form $R$, the odd four-form $M$, and the current differential $\delta R=0$, $\delta M=3\tau R\wedge R$ with $\tau\ne0$. The exchange projection requires even multiplicity of $R$. The two maps
$$
       R^2M^3\longrightarrow R^4M^2\longrightarrow R^6M
$$
have ranks $3,67$ after quotienting by total derivatives.

## Dimensions

Transpose the diagram of each derivative and form label. A closed $r$-form with $j$ derivatives contributes the hook $(r,1^j)$ and has parity $j+r/2-1$ modulo two. At a weight with $s$ nonzero coordinates its multiplicity is $\binom{s-1}{j}$. Use ordinary powers of each even weight space and exterior powers of each odd weight space. In the resolution of total momentum the exterior degree $h$ becomes a symmetric power after transposition. Pairing with it inside $(5^5)$ amounts to extracting $(5,5,5,5,5-h)$ by the Weyl denominator. Positive Koszul homology has weight at most five, so the integrated dimension is the alternating sum. The [character calculation](counts.py) gives the following [counts](counts.log).

| Length | Fields | Exterior degrees zero through five | Integrated |
|---|---|---|---:|
| 13 | $R^2M^3$ | $81,293,468,387,160,26$ | 3 |
| 14 | $R^4M^2$ | $890,2168,2380,1422,446,56$ | 70 |
| 15 | $R^6 M$ | $1879,3669,3158,1475,379,45$ | 227 |
| 15 | $M^5$ | $7,9,5,1,1,1$ | 2 |

The final row is separate from the images tested here.

## Exterior tensors

The [three sources](rows13.txt) and [67 further sources](rows14.txt) have a header giving the numbers $r,m$ of two- and four-forms. Each remaining line gives a mask and five consecutive lists of five covectors. Multiply their five determinants. Indices start at zero.

* The two slots of $R_i$ have labels $i,8+i$. In a common determinant insert the two-form as a wedge. If the slots lie in separate determinants, bit $i$ in the mask is set. Subtract the value with these two slots interchanged.
* The four slots of $M_j$ have consecutive labels $32+4j$ through $35+4j$ in the same determinant.
* Derivative momenta on $R_i,M_j$ have labels $16+i,16+r+j$. These labels stay fixed when antisymmetrizing the slots of a two-form.

Symmetrize the two-form inputs and alternate the four-form inputs by summing all assignments. Each expression has nine derivatives. In the last column of the length-fourteen list, $R_3$ occupies the final slot of the second determinant and the third slot of the third determinant. The subtraction in this column acts on the actual two-form slots.

For the differential, omit the common nonzero multiplier $3\tau$. Start the four-form list with the wedge of the last two new two-forms, with momentum the sum of their momenta. Permute the four-form list with sign. Permute all $r+2$ two-forms, including both orders of the pair used in the wedge. The sign of moving the varied slot to any position is the odd Leibniz sign. This gives 144 and 1440 ordered terms, respectively.

On an evaluation use $R_i=p_i\wedge v_i$ and $M_j=q_j\wedge a_j\wedge b_j\wedge c_j$ with momenta $p_i$ and $q_j$. The first momentum is minus the sum of the others. These are closed waves at zero total momentum. A nonzero evaluation therefore detects a genuine integrated class. Every test uses sixteen covectors. The [replay](check.py) expands all their five-minors by the last row, then uses linearity for each sum of momenta.

| Columns tested | Size | Determinant modulo 1031 |
|---|---:|---:|
| Differential of length 13 | 3 | 709 |
| Differential of length 14 | 67 | 99 |
| First images and the 67 length-fourteen sources together | 70 | 336 |

All entries are reductions of integers. The last test uses a fresh set of waves. Since $\delta^2=0$ the second map has rank at most $70-3=67$. The first two minors give equality in both ranks. Thus $H^{13}=H^{14}=0$ for these currents.

Run from this directory with NumPy and python-flint.

```sh
python3 -IB counts.py | cmp - counts.log
python3 -IB check.py | cmp - check.log
```
