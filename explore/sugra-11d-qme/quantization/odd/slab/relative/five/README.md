# Relative degree five

Use the [strict quadratic coefficient](../#ranks) after removal through degree six. Let $k$ be half the difference of the two potential momenta and $u,v$ their polarizations. With $q_i,v_i$ the momentum and polarization in vector slot $i$, impose $q_i(v_i)=0$. At derivative order $a_i+1$ on this slot the excess is $a_i\ge1$. The leading degree-five symbol is alternating in $u,v$, transverse to $k$ and has total vector excess thirteen.

## Dimensions on the filtration

Let $F_r$ be the symbols vanishing on tests with fewer than $r$ nonzero $k(v_i)$. The [slot resolution](../pairings.md) applies with $a=5$, $\mu=(1,1)$ in dimension five. Use $F_r/F_{r+1}$ for $r\le4$ and the whole subcomplex $F_5$ at the last level. The strict vector bracket $b$ preserves every $F_r$.

For $r\le4$ take $r$ scalar momentum slots with the other polarizations in $\ker k$. Use $z_k$ to count momentum powers in the $k$ direction. At excess $a_i$ and power $l$ put $j=a_i+1-l$. In the four remaining directions let $H_j$ be the symmetric power of degree $j$, zero for negative $j$. A distinguished slot has character $H_j$, an ordinary one $H_jH_1^*-H_{j-1}$. Alternate separately by excess and designation. Multiply by
$$
           (\Lambda^2 H_1)
           \sum_{\substack{0\le j\le4\\\text{shear exterior degrees}}}
                         (-z_k)^j\Lambda^j H_1^*
$$
and extract $z_k^{4-(5-r)}$ and the fourth determinant power in four directions. This is the parabolic Weyl formula for the [quotient bundle](../pairings.md#the-bound-and-the-last-generators), with alternating potential pair and remaining $k$-degree $5-r$. It gives zero at $r=0$. The [order-nineteen grid](../four/#dimensions) remains exact, with least exponent at least $-9-4>4-19$ and total degree fixed. The [calculation](primary.py) tests every profile in these four quotients against the trial table and subtracts them from the [five-variable character](../dimensions.py) at each original profile. This subtraction is essential at $r=5$.

| $r$ | $h=7$ | $h=8$ | $h=9$ |
|---:|---:|---:|---:|
| 1 | 73711 | 189543 | 270123 |
| 2 | 104300 | 399143 | 786377 |
| 3 | 40512 | 222459 | 593769 |
| 4 | 4980 | 39513 | 145263 |
| 5 | 3 | 171 | 1972 |
| Total | 223506 | 850829 | 1797504 |

Here $h$ counts vector slots. For instance the [last five middle profiles](primary.log) give $1+13+36+97+24=171$.

## Removing the ambiguity at the two highest counts

The [two rank witnesses](high/) are lower bounds for $b$ entering and leaving degree eight on the respective complexes. The sums exhaust the dimensions,
$$
                  3+168=171,\qquad 4747+34766=39513.
$$
The first identity proves $H^8(F_5)=0$. The second proves $H^8(F_4/F_5)=0$. The exact sequence gives $H^8(F_4)=0$, hence an injection
$$
                H^8(F_1)\longrightarrow H^8(F_1/F_4).
$$
Thus the supported high counts have no independent closed contribution. Terms forced by the lower counts must still be kept.

For an actual representative take a linear section from the image of the degree-eight cycles in $F_1/F_4$ back to cycles in $F_1$. This is a splitting of finite-dimensional vector spaces, obtainable by ordered elimination on the closed equations. Subtract the section of the projection of the actual cycle from that cycle. The difference is closed in $F_4$. Solve first modulo $F_5$ and then on $F_5$ for its primitive. Subtract the whole $b$-boundary, retaining the forced terms specified by the section. If the projected cycle is a boundary, lift its primitive first and the remaining closed term in $F_4$ is removed by the same two steps.

Lift each primitive to both transverse potentials by the [relative symbol formula](../#relative-symbols). Add the lifts to $Z_2$ in the [power-seven generator](../#ranks) and keep the full changes to $A''_2,A''_4,Y''$. Lower relative degrees can change. The power-fourteen change starts at three field strengths, so $Y''_1$ remains fixed. A primitive on the remaining quotient is still required.

Run `python3 -IB primary.py | cmp - primary.log` and `python3 -IB high/replay.py | cmp - high/verify.log` from this directory.
