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

## Three pairings

The [three-pairing test](low/) gives the additional equality
$$
                  37597+184862=222459.
$$
Here the incoming and outgoing maps act on $F_3/F_4$. Since the bracket squares to zero and the sum of the lower bounds is the full dimension, the quotient is exact at eight slots. Using $H^8(F_4)=0$ above gives
$$
                  H^8(F_3)=0,\qquad
                  H^8(F_1)\hookrightarrow H^8(F_1/F_3).
$$
The total dimension removed from the independent leading test is $171+39513+222459=262143$.

For an actual representative take a linear section from the image of the degree-eight cycles in $F_1/F_3$ back to cycles in $F_1$. A fixed choice of pivots on the finite closed equations gives such a section. Subtract from the actual cycle the section applied to its projection. The difference is closed in $F_3$. Solve first modulo $F_4$, subtract the boundary of a lift of this primitive, and use the previous two tests in $F_4$. This retains every term forced by the lower counts. If the projected class vanishes, first lift a primitive of its projection and apply the same three steps to the remainder.

Lift each primitive to both transverse potentials by the [relative symbol formula](../#relative-symbols). Add the lifts to $Z_2$ in the [power-seven generator](../#ranks) and keep the full changes to $A''_2,A''_4,Y''$. Lower relative degrees can change. The power-fourteen change starts at three field strengths, so $Y''_1$ remains fixed. A primitive on the remaining quotient is still required.

## Two pairings

The [two-pairing block](low/#refining-the-outgoing-test) gives
$$
 \dim(F_2/F_3)^8=399143=92622+306521 .
$$
Thus $H^8(F_2/F_3)=0$. With $H^8(F_3)=0$ this gives $H^8(F_2)=0$. Together the four exact levels remove $262143+399143=661286$ independent coordinates from the test.

For the actual degree-five cycle choose a section of the projection to its one-pairing image on cycles, fixing pivots over the rationals. Its difference from that section is closed in $F_2$. Lift a primitive of the difference modulo $F_3$, subtract its bracket and apply the preceding three steps to the closed remainder. Lift the resulting sum by [formula (1)](../four/lift.md) with $d=5$ and include it in $Z_2$. This preserves the one-pairing projection with all forced higher terms. The [simultaneous change](../#ranks) includes $-d_2Z_2$ at four forms and both terms at power fourteen. The one-field-strength equation remains fixed.

## One pairing and the full primitive

The [joint bracket](low/#coupling-the-first-two-counts) has five ranks beyond the separate bounds. In the two-pairing block keep the larger distinguished excess at least three. Its diagonal outgoing rank is at most $121496-41033=80463$. In the presence of the one-pairing kernel the same rows give $80468$. Thus
$$
\begin{aligned}
 \dim H^8(F_1/F_3)
 &\le 189543+399143-60342-92622\\
 &\qquad{}-129196-306521-(80468-80463)=0.
\end{aligned}
$$
Since $H^8(F_3)=0$ and the zero-pairing quotient is empty, the full degree-five symbol is exact at eight vector slots. Equivalently, the [five normalized evaluations](low/detect.md) vanish on every cycle that lifts to both pairing counts.

For the changed physical coefficient solve the joint bracket for a seven-slot primitive modulo $F_3$. Lift it, subtract its bracket and solve the remainder successively at three, four and five pairings. On each image fix a rational right inverse by independent columns. Apply the [two-form lift](../four/lift.md) to the sum, with $d=5$. The denominator of (1) there is $4\cdot7=28$. Subtract the entire $d_0$ differential of that lift. The result is closed and has degree at most four in $k$. Include the lift in the [same generator](../#ranks), retaining its four-field-strength term and the full change at power fourteen.

Run `python3 -IB primary.py | cmp - primary.log` and `python3 -IB high/replay.py | cmp - high/verify.log` from this directory. For the three-pairing test use `python3 -IB low/replay.py --pair 7 3` and `python3 -IB low/replay.py --pair 8 3`.
For two pairings use the same two commands with final argument `2`.
For one pairing use `python3 -IB low/replay.py --pair 7 1` and `python3 -IB low/replay.py --joint`.
