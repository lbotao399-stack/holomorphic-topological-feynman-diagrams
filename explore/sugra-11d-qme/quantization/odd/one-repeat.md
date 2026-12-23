# Seven repeated-degree profiles

In the [remaining list](one-three.md), use the same cost notation and three-normal support. Six further profiles at length seven and one at length eight can be omitted from a leading representative:
$$
 \begin{array}{c|l}
 \sigma=7&1124,\ 1125,\ 1133,\ 1134,\ 2223,\ 11122\\
 \sigma=8&1144.
 \end{array}
$$
Each digit is the cost of one slot. The [remaining list](one-repeat.log) then has $5,14,9,5,2,1$ profiles in lengths seven through twelve.

## Fibre bounds

The two-field test on the node is needed only for $1125$. The two quartic spectators give weight at most six and the [sharper mixed ideal](one-block.md#a-sharper-node-test) gives at most two more units, with field sum $-2$. With four fields at the tangent centre the first two cost-one columns or all three cost-two columns are occupied. For four slots they kill the whole ideal of the three normal and six mixed parameters by their first-order entries. The bare weight is below ten except possibly for $1144$, where reaching ten requires no positive power. Its bare $W$ is nonpositive instead of six. The remaining four-field test at $11122$ is identical to the [ordinary quartic test at length six](one-sixth.md#two-and-four-fields), since its bare weight bound and mixed equations are unchanged. There are no five fields or curve-supported four fields.

At the cusp the triples use the [eight first variations](one-quintic.md#cusp-values) of $Z_{0,l}$, $2\le l\le5$. If one such degree is fully occupied, the variations remove every parameter, since all ordinary slots are at a degree where any further field repeats an existing one. At $2223$ a repeated cost-two field with no available nonrepeated $p=0$ field has bare weight at most five, and the symmetric relations allow at most one mixed factor. The same argument applies to the repeated quartic when the bare weight is at most seven. At $1125$ with $Z_{0,2},Z_{1,0},Z_{0,6}$ the bare maximum is eight. For $l=6$ the only lost mixed entry is $uv$ in the quadratic part, since $1+6(-1/6)=0$. This coefficient has $z$ weight one and its square is killed by the repeated cost-one relation. Thus this case also falls short.

Only $1124,1125,1134$ have a possible triple at the cusp. Each consists of three zero-power fields, an ordinary quartic, and a single low excess. The quartic has horizontal degree one or two by $z$ weight. Use the [regular cusp lifts](one-quintic.md#cusp-values), now with $8\le W\le10$. For horizontal degree two the same construction uses the second row of [the quartic table](one-marker.md#the-extra-transverse-test). In $F E^*+G T^*$ require $E(G)=T(F)$. For the $w^2$ test choose $G$ in the third rows with coefficients in $B,C$, which gives $4Bc_0+5Cb_0$. For $vw,uw$ take $-12F_{w^2}/13,3F_{vw}/2$ respectively, giving $-4A,5B$. The triangular system over the cusp field still leaves coefficient powers of $s$ at least $W-4\ge4$, all regular in the normal parameters. The other two duals see only $z$ components. Hence these lifts can be used independently of the transverse part.

For a transverse triple with a vertical field the usual linear rows remove nonneutral and neutral factors respectively. In $11122$ both cost-two letters are occupied and the extra ordinary quartics have their sole current already present. At $1125$ the only case of bare maximum eight has $z^5 S$ and $R_*\partial_z$ present in unrepeated degrees. At $2223$ the only such case has $z^3S$ and both cost-two fields. The cost-three field kills the nonneutral factors. Two neutral factors kill the repeated vertical quotient. One neutral factor could reach ten only with an ordinary quintic of $z$ weight four. Its linear vertical entry is zero since the vertical linear rows have weights zero and one. The symmetric relation with either active vertical test therefore kills that factor too. Lower bare weights in the enumeration are at most seven and allow at most one further mixed factor by the same symmetric relations.

## A pair of nonneutral directions

For current triples the last pole inequality of [length six](one-sixth.md#three-fields) excludes all cases except $1134$ with two positive powers. In all other cases there is a nonrepeated zero-power current, and even the minimum $2d-14-2p+2-8+2f$ is greater than $-5$, where $d$ is total cost, $p$ total current power and $f$ the number of linear excesses. The two scaled neutral low rows of the quartic lifts have larger bounds.

In the exceptional case the currents are $zS,R_*S,zR_*S$ and the ordinary test is a quartic. Work over the transverse field with $c_0$ inverted, using the filtration by the two transverse and six mixed parameters. The only repeated degree is that of $zS$. At its linear step, after the reparametrization has been split, the two nonneutral tests in each horizontal degree $j=1,2,3$ are the first and second positions of the quartic table. Denote them by $F_j,G_j$. In the following table $X_j,Y_j$ are parameters, unrelated to the field notation.
$$
\begin{array}{c|cc|cc}
j& X_j&Y_j&T(F_j)&T(G_j)\\\hline
1&L&P&2c_0 P&-2L\\
2&A&B&4c_0 B&-4A\\
3&a_0&b_0&6c_0 b_0&-6a_0
\end{array}
$$
The remaining ordinary tests can be changed to have zero linear entry by using these six. Thus the repeated-slot relations kill all products of two nonneutral parameters. The terms with one such parameter are generated by that parameter times one of these six tests and satisfy
$$
                T(F)G+T(G)F=0 .
$$
Indeed a linear spectator multiplied by any nonneutral parameter vanishes in this calculation. Regular lifts of the six tests were constructed in the [quartic calculation](one-marker.md#the-extra-transverse-test), and may be multiplied by the extra parameter. The extra fields have distinct degrees and no ordinary slots remain there. All these products are genuine cycles.

Without a nonneutral parameter the bound is $2-2j+r+e$ for the first two test positions $r=0,1$, with $e$ the passive extra. A third position adds two instead of $r$ and uses the previous scaled lift for $j=1,2$. Hence only $j=4$ in the first two positions can occur, with passive rotation magnitude less than four. With one nonneutral parameter of index $k$, its $z$ weight is $3-k$ and additive number $-4+s$ where $s=0,1$ for $X_k,Y_k$. The bound becomes
$$
                      4-2(j+k)+r+s+e .
$$
The possible excess over this lower bound is even. Replace $X_kF_j$ by a multiple of $c_0Y_j G_k$ using the symmetric relation. This allows the $(r,s)=(0,0)$ terms to be discarded in the generator list, with the factor $c_0$ absorbed into their coefficient. At equal horizontal indices $X_jG_j$ and $Y_jF_j$ vanish. The remaining possibilities at additive number $-5$ are
$$
                     (j,k,r+s,e)=(2,3,1,0),\ (3,3,2,1)
$$
up to interchange. In the first case the two nonneutral spaces have transverse rotation weights $\pm2,\pm3$ and the passive factor is $zu$. In the second the pair is an alternating product of the two cubic directions, of rotation weight zero, and the passive factor is $zv$ with weights $\pm1$. Both exclude invariants. Here the parameter directions have the same rotation types as the corresponding active tests by the displayed linear action. As in the [quartic frame calculation](one-marker.md#the-extra-transverse-test), the estimates apply to spanning generators in each associated grade with regular lifts. They therefore suffice in the frame cokernel even if the modules have further relations.

## Smooth marked terms

With one field the generic remaining costs and ordinary maxima are
$$
 \begin{array}{c|c}
             114&12\\
             115,\ 223,\ 1112&13 .
 \end{array}
$$
Only $Y_1$ is needed. In $1125$ the two active species together give at most $-1+1+2+6<10$, using the two-active-slot calculation. For one active test use [the length-six marking](one-sixth.md#incoming-marked-tests) after interchanging its index if necessary. No active test without a mixed factor reaches the required weight. The one new double-active case is $223$ with both cost-two tests active. It requires two mixed factors of weight two, both active tests of weight one, and the spectator of weight five.

To handle this case take the raising operator $X=\sum x_i\partial_{u_i}$ of the [one-field calculation](one-sixth.md#the-generic-one-field-calculation). At mixed and active degrees $(2,2)$ the cokernel is spanned by the kernel at these same degrees. Indeed at weight zero every nontrivial irreducible $\mathfrak{sl}_2$ summand of even highest weight is hit from below, and the trivial summands are killed by $X$. One may use this before imposing the translation relation. The derivative identity of that calculation writes these kernel vectors as products of two minors $x_i u_j-x_j u_i$. Mark one test in the second minor by $R_*^2\ell$ and use antisymmetrization for its two terms. The first minor remains a preserving cycle. These are valid sources before imposing the translation relation. Multiplication by the mixed factors leaves only the zero-mixed replacement coefficient $11/17$, since the quotient has no mixed degree above two for two active tests. The same conclusion holds upon the translation quotient. A term retaining the mark of cost four and $z$ weight zero cannot occur in the displayed rows.

For the passive part mark one cost-one slot if present and otherwise one cost-two slot. One may choose horizontal degree one or two, since even with deficit two there are at least two eligible slots. The marks of cost three or four then have $z$ weights at most two or three. In the displayed rows a retained cost-three slot would need weight at least three, and a retained cost-four slot at least five. The same tests are compatible with the [earlier marked profiles](one-three.md#marked-sources), whose marked costs three and four have the same bounds and whose higher marks are absent here. In particular the sources for $1112$ may use an ordinary quartic as the marked test in the passive case, even when the highest degree loss is on the single quintic. Terms acting on a retained mixed coefficient or on a low residue have zero projection whenever they retain a mark. Thus the active sources, followed by the spectator sources, cover the required generic projections. The top local cohomology and frame argument of the earlier calculation applies unchanged.

Run `python3 -IB one-repeat.py | cmp - one-repeat.log` for the profiles, angular bounds and remaining list.
