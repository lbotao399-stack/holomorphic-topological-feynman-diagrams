# Last three-slot terms and the upper signed lengths

After [length six](one-sixth.md), still at weight twenty and degree fifteen on the $s-d=-6$ tangent-conic support, every leading length can be represented without any of the following profiles.

* Three or fewer slots.
* At most one slot of cost greater than one.
* Four slots all of cost two.

In particular one needs only $7\le\sigma\le12$. The [enumeration](one-three.log) leaves respectively $11,15,9,5,2,1$ profiles at those leading lengths. This is a reduction of possible representatives. The $43$ profiles are neither basis elements nor a count of physical obstructions.

## Last three-slot tests

The only remaining length with three slots is seven. All costs sum to ten with no low excess. The only two-field profile at smooth and generic nodal cubics is $(2,3,5)$. The fields have $z$ weight $-2$ together, and the maximum spectator weight is five. The [node bound](one-depth.md#the-height-one-test) gives at most $-2+5+6=9$ including the mixed variables.

For the three-field contribution in this same profile use the [top cokernel](one-block.md#top-maps) at $h=10$ and $W=6$, including the frame letter in setting the required weight. The new slot has degree eight. For its additional Hamiltonian column $Z_{2,0}$ take $Zz=R^2$, $R=x^2/2+Q$, and write $g=Q_z$. The horizontal terms are
$$
 \begin{aligned}
 Zx&=x\left(-Qg+\tfrac14 Q_u\int g\,du-\tfrac14 x^2 g\right),\\
 Z_y&=-\left(\int\left(Qg+\tfrac14Q_u\int g\,du\right)du
                        +\tfrac14 x^2\int g\,du\right)\partial_u .
 \end{aligned}
$$
All antiderivatives have zero constant. Then $\operatorname{div}Z=0$ and
$$
                    ZR=Q^2 g-Q_u\int\left(Qg+\tfrac14Q_u\int g\,du\right)du .
$$
The scalar dimension is $164$, with $140$ pivots, $24$ remaining tests and five fields. At $c_0=0$ the map onto three fields has dimensions and ranks $3489,4121,4775,5461$ at $W=8,9,10,11$ respectively. At $a_0=b_0=c_0=0$ all weights $8$ through the maximum $32$ give total rank and dimension $4697$. The same induction by the weights four and three of $a_0,b_0$ as in the earlier test shows surjectivity modulo $c_0$ at every $W\ge8$. Each numerator of a nonzero pole in $c_0$ at the required weight is thus divisible again by $c_0$. This excludes $H^1_{\mathfrak m}(M^3)$ here.

In every other three-slot profile admitting a triple at the cusp, it contains a $Z_{0,l}$ with $2\le l\le5$. All slots are fields so its eight normal and mixed entries remove every factor transverse to the cusp, by [the cusp test](one-quintic.md#cusp-values). Bare weight ten requires three zero-power fields. Normalize by their $z$ components as there. In the parameter $s$ of that test the required coefficient has weight six, so it is a multiple of $s^6=-c_0^3/27$. The three $Z_{0,l}$ duals thus give a regular lift which vanishes on transverse current triples. No fourth field occurs. On the transverse line each triple has a zero-power current. Triples with a vertical field are eliminated by the mixed linear entries. For all-current triples the sum $p$ of powers is at most three. The [remaining-pole bound](one-fourth.md#the-remaining-pole) is $20-14-2p\ge0$, excluding the required $-5$.

## Marked sources

For the larger slot counts in the stated list, four fields at the tangent conic and three fields on either curve are impossible. There are no two fields over the smooth or generic nodal cubics. Thus in all the indicated cases it remains to hit the top local cohomology from generic one-field terms as in [the preceding calculation](one-sixth.md#the-generic-one-field-calculation).

For three slots the possible generic ordinary costs after taking $Y_1=R_*\partial_z$ are
$$
                    (1,7),\quad(2,6),\quad(3,5),\quad(4,4).
$$
The maximum ordinary weight is twelve. The only two-species active profile has the two active costs two and five with a spectator of cost three. The [two-active-slot bound](one-depth.md#smooth-fibres) still excludes it. For the repeated cost-two case $(2,6)$ the only possible active pair is $x_i u_j$ of weight three. Here $x_i$ is a mixed coefficient and $u_j$ an active test. Mark the active direction as [at length six](one-sixth.md#incoming-marked-tests) using the cost-four test on $R_*^2\ell$ with coefficient $11/17$. The same active test suffices for the profile with four cost-two slots, where the maximum ordinary weight again is twelve.

For ordinary spectator terms of the displayed pairs mark respectively the slot of cost $1,2,5,4$. Their horizontal degree $j$ is one or two since the weight deficit is at most one. The source costs are $3,4,7,6$. The marked $z$ weights are at most $2,3,6,5$, each strictly below any spectator weight in these costs in the displayed pairs. In particular retaining this slot cannot contribute to a different displayed pair. For four cost-two slots mark any spectator in the same way, giving source cost four.

For a profile with at most one cost greater than one, the only possible generic field is $Y_p=R_*^p\partial_z$ with $p=1$ or $2$. There is no active ordinary test, so only the zero mixed term is needed. All remaining ordinary slots have cost one. There are at most eight of them, and the required total $z$ weight of the ordinary slots is at least eleven. One quartic must therefore have $z$ weight at least two, so its horizontal degree is one or two. Mark such a slot. Its source cost is $3p$, a spectator cost.

For clarity, for either value of $p$ the marked replacement of $z^k P_j$ is $z^{k-1}R_*^p P_j$. The divergence correction to the varying field has divergence $-p R_*^{p-1} \partial_z(z^kP_j)$. Using the horizontal Euler field as in [the smooth replacement](one-cubic.md#removing-the-last-profile) gives coefficient
$$
             k\left(1-\frac{6p}{9+6(p-1)+2j}\right)
                     =\frac{k(3+2j)}{6p+3+2j}\ne0 .
$$
Multiplication by $R_*^p$ is injective on the chosen directions, as before. The remaining quartic-only targets have no marked slot. Nor can the other power of $Y$ give the same targets by differentiating the mark, since the cost of the outgoing ordinary slot would differ from one by three.

These removals may be made simultaneously at each leading length. For the sole shared length seven, a source for a three-slot term has two ordinary factors and no low excess. Its contribution to another indicated target must differentiate the mark, or retain it. The weight comparison above excludes a retained mark in a three-slot target. In the four-cost-two target it is absent. A target with all ordinary slots quartic cannot contain the mark either. Conversely a source for four cost-two slots has three ordinary factors of costs $4,2,2$. For a three-slot target the field would have to turn an ordinary factor into a low supported input. $Y_1$ costs two and none of these factors has cost less than two. In the remaining families with a single higher cost, a nonzero source at length seven has at least four ordinary quartic or marked factors. Acting on just one cannot leave only two ordinary tests. These sources still retain quartic factors and cannot produce the four-cost-two target. Contributions to the other, unexcluded profiles are allowed. As in [the top local cohomology argument](one-marker.md#smooth-one-field-terms), first cover the active submodule and then the spectator quotient. Product-rule defects retain the mark and vanish in the indicated generic projections. This proves the leading-profile exclusions claimed above.

The [replay](one-three.py) uses [the polynomial columns](one-block.py) and both primes. Run `python3 -IB one-three.py | cmp - one-three.log` here. In the remaining list the initial digits are the slot costs and the last two digits are the linear and quadratic excesses.
