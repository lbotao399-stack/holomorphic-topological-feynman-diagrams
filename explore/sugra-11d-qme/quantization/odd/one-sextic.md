# Two sextics and four currents

In the [length-seven calculation](one-five-slots.md) the profile $1233$ also drops out. Its quadratic excess is one and its linear excess zero. Thus at length seven the only profile still to test is $11123$. Here the distinction between first and zeroth normal order in the four-field equation is essential.

Use [the polynomial matrices](one-block.md), with $a=a_0,b=b_0,c=c_0$ and $I=(a,b,A,B,L,P)$. At the transverse component denote the fields by
$$
              T_i=Y_{0,i}\quad(i=1,2,3),\qquad T'_3=Y_{1,0},
                  \qquad Z_{1,0}.
$$
Use the word current for the four $T$ columns. All of them vanish modulo $I$. In the following projections the ordinary coefficients are always understood modulo the translation relation, with the corresponding ideal imposed on its coefficients.

## Projections and ranks

Project a three-field term to its values on every triple of currents modulo $I$, with a single remaining ordinary slot. This is zero on incoming boundaries. In the four-field equation project to
$$
 \begin{array}{c|c}
  \text{four currents}& \bmod I^2\\
  \text{three currents and one other field}&\bmod I .
 \end{array}
 \tag{1}
$$
Indeed inserting a current in a triple whose coefficients vanish modulo $I$ gives terms in $I^2$. Inserting any other field in such a triple gives terms in $I$. Starting with at most two currents, one can only reach the second projected row by inserting a current. Thus this is a map of the indicated quotients.

The [ranks](one-sextic.log) are obtained before imposing the translation relation. First use the full map to four fields, with $h=10,11$ and $W=8,9,10$ before the low excess. In either $h$ the codimensions of the images are $3,0,3$ in that order. They equal the dimensions of the four-current terms modulo $I$, so the full map fills the kernel of this latter projection. Next omit all three-current sources with coefficients nonzero modulo $I$, and also every source having a possibly nonzero cusp evaluation at zero mixed coefficients. The latter are at ordinary sextic rows $j=1,2$ with three zero-power fields, one of each cost. The codimension of the resulting image for $8\le W\le13$ is
$$
 \begin{array}{c|rr}
          & W\text{ even} &W\text{ odd}\\\hline
       h=10&10&28\\
       h=11&11&32.
 \end{array}
$$
This equals precisely the dimension of (1). For example, in the first row of (1) count the monomials in $c,C,J$ and their products with one generator of $I$. These extra first-order terms account for the seven additional dimensions at $h=10$ and eight at $h=11$. The [replay](one-sextic.py) verifies both sets of ranks at two primes.

Consequently any regular triple satisfying the projected equations has a regular cycle lift at the indicated weights. If the projected differential is a multiple of the translation relation, subtract the full relation times a lift of the multiple in degree four, and use the omitted-source rank on each remaining low coefficient. This is the [earlier lifting argument](one-block.md#top-maps) with (1) in place of the zeroth-order projection. Both quotients in (1) remain $c$-torsion-free with the translation relation, since the ideals and the relation are independent of $c$.

## Four fields and the cusp

There are no two fields at smooth or generic nodal points, and no five fields anywhere. On the cusp a four-field term has the full cost-one reparametrization and bare weight six, so the eight first entries of this column exclude it. On the transverse line a four-field term with a vertical field has both a zero-power current and the vertical field in occupied degrees. Their linear entries kill all parameters transverse to the line. Its bare weight is insufficient. For the four-current term the $T_1$ entries remove the six directions of $I$. Hence after inverting $c$ the four-current value modulo $I$ detects the entire four-field cohomology, by induction in the filtration by transverse and mixed parameters. All values lift there since this is the top cokernel.

For the zeroth local cohomology of $M^4$ at the origin, the first rank test gives the same detection in the required frame weights **before** inverting $c$. Again the translation relation is accounted for by subtracting a full lift of its projected multiple. The target is $c$-torsion-free. Thus this zeroth local cohomology is zero in the required weights. For $H^1_{\mathfrak m}(M^4)$ the required weights omit the frame letter, so $7\le W\le9$. The four currents have $z$ weight six and $W=-8$. A monomial $c^l C^m J^n$ on these currents needs
$$
                    m+2n=h-6\le5,\qquad 2l=W+8-2m-2n .
$$
Thus $l\ge0$ and every such value lifts regularly, removing the last pole in this degree.

For three fields at the cusp use the [single ordinary test](one-quintic.md#a-linear-calculation-with-one-ordinary-test). A positive-power field lowers the maximum bare weight to eight. At parameter degree one there are either three distinct assignments to the zero-power group, or the active ordinary slot is repeated at cost three with the cost-one reparametrization present. In the former case use the [degree-one exchange with three slots](one-more.md#the-repeated-quintics), and in the latter remove the factor by the nonrepeated field. With two positive-power fields the earlier degree-two argument suffices. The remaining triple consists of three zero-power fields and the sextic at $j=1,2$. Normalize the cusp generators by their $z$ components as in [the cusp calculation](one-quintic.md#cusp-values). The requisite powers of $s$ are at least $W-4\ge4$, hence regular. Prescribe the three reparametrization duals and their ordinary sextic test. This has zero transverse projection, so the omitted-source correction makes it a cycle without changing either set of values. This eliminates the cusp component independently.

## Transverse detection in degree three

Work after inversion of $c$. At first order the three zero-power current columns use the same six directions in $I$, with independent active entries in each column. The vertical column uses the two neutral directions, after the linear change described in [the quintic calculation](one-quintic.md#detection-on-the-transverse-component-with-a-repeated-quintic). The positive-power current has zero linear part.

Suppose the projections of a cycle on all triples of currents vanish. In its leading filtration term the all-current coefficients are in the ideal of the six directions, after subtraction of translation multiples. For the triple of zero-power currents, the ordinary sextic has its zero-power field present. The cost-one field therefore removes any such factor since the other cost-three field has zero linear part. For triples with $T'_3$ fixed, the remaining two currents have one test. If this test belongs to the zero-power active rows there are three distinct assignments of those rows to costs one, two and three. The equations on their sum are exactly the outgoing equations to four currents. Use the two- or higher-degree exchange, or its three-slot degree-one version just cited. If the ordinary test is passive or belongs to the neutral vertical group, remove its factor by an occupied zero-power field. This removal can create vertical terms, which are kept in the next step.

Only terms containing $Z_{1,0}$ remain. When the other currents have zero power, the two cost-three slots must now consist of one current and one ordinary test. The cost-one current removes the six directions, since any further zero-power cost-three letter repeats. A neutral factor is removed by the vertical column in the fully occupied cost-two degree. With $T'_3$ present the bare maximum is five, so the [degree-two calculation with the neutral letter](one-quintic.md#a-linear-calculation-with-one-ordinary-test) suffices. This proves the injection at leading order. Each boundary subtracted still projects to zero, giving the injection for the localized cohomology by the finite filtration.

## The last pole

For a triple write $d$ for the cost of the ordinary slot and $p=1$ if $T'_3$ is present or zero otherwise. The possibilities are
$$
                     (d,p)=(3,0),(3,1),(2,1),(1,1).
$$
Write $r=0,1,2$ for the position at horizontal degree $j$ in [the scalar complement](one-block.md#column-splitting). For a coefficient $c^l C^m J^n$ the equations are
$$
            m+2n=h-12+3p+j,\qquad
            2l=W+3+4p-(4-r)-2m-2n .
 \tag{2}
$$
With the frame letter $h=10,11$ and $8\le W\le10$. Negative powers occur only at $j=5,6$. In the third position the only possibility is the triple $T_1,T_2,T'_3$, $j=6$, $h=11,W=9$, coefficient $C^8/c$ and passive factor $zv$.

The third sextic tests $F_5,F_6$ have values $-31 C c^2/30,-c^3/5$ on $Z_{1,1}$ modulo $I$, and zero on $Z_{0,4}$. By direct substitution
$$
                         \frac{C^8}{c} F_6-\frac{6C^7}{31} F_5
$$
is a cycle of (1) on the indicated triple: the missing current $T_3$ has zero entries there even before reduction. Multiply by $c$ to apply the regular lifting test at $W=11$, then invert $c$. With passive factor $-zw/2$ this supplies a frame preimage of the only third-position pole. Indeed the stabilizer at $I=0$ is $S'=(u+2cw+Cz)\partial_v-2v\partial_w$, and the third monomial representatives are fixed modulo horizontal divergence-free variations as in [the repeated quintic](one-quintic.md#the-last-pole-in-the-repeated-quintic).

In the other two positions all negative-power terms separately satisfy (1). The reparametrization and vertical entries vanish modulo $I$ there. The missing zero-power current has no row of degree five or six. For the missing $T'_3$ the entries at those degrees are in $I^2$, checked by the polynomial columns. Subtract these Laurent terms in the projected equations. The remaining regular part is a projected cycle since the quotient in (1) is $c$-torsion-free. It lifts regularly. The two remaining positions at the lowest mixed degree have rotation weights of magnitude $j\ge5$ while the passive magnitude is at most two. The frame inverse at that degree still uses only these first two positions. Equation (2) with and without the frame shows that all Laurent terms needed lift after multiplication by powers of $c$ within $8\le W\le13$. Repeating the argument at larger mixed degree removes the frame cokernel. This proves the required vanishing for $H^1_{\mathfrak m}(M^3)$ after the frame action.

## Smooth source

The generic one-field profile has $Y_1$ and ordinary costs $133$, with no active slot. Their maximum weight is thirteen. Mark the quartic, whose horizontal degree $j$ is one, two or three. In the third case the insertion $zP_3\mapsto R_*P_3$ uses the cubic horizontal quotient modulo the radial class of $R_*$. In the target it is taken modulo the radial class of $R_*^2$. The map is still injective by [horizontal multiplication](one-cubic.md#linear-calculation-at-the-weighted-form). Indeed at $z$ exponents one and zero respectively the only additional Hamiltonian images are those radial classes. The coefficient is $1-6/15=3/5$. For the other two cases use the usual [marked coefficient](one-three.md#marked-sources). A retained cost-three mark has $z$ weight at most two, whereas in the required row both sextic spectators have weight at least three. It is also absent in the [earlier exclusions](one-five-slots.md#smooth-term). Conversely the earlier marks cannot be retained in this row. The same top local cohomology surjection now removes the last generic contribution.

Run `python3 -IB one-sextic.py | cmp - one-sextic.log` with [one-block.py](one-block.py).
