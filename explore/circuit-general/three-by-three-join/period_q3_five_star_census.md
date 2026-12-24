# Complete q3 fixed-unit-edge five-star scalar census

Fix dimension six, hubs \(0,1,z\), and a fixed unit hub edge \(01\). Each of five leaves has position powers permuting \((2,1,1)\), so an allocation is a triple \((a,b,c)\) of numbers of heavy arms ending at hubs \(0,1,z\), respectively. Thus \(a+b+c=5\), \(a\le b\) after the symmetry of the fixed endpoints. There are twelve distinct allocations under this symmetry. Every row is strictly convergent by the induced cut test in period_q3_five_star_complete.md; the common projective normalization is \(1/\Gamma(3)=1/2\) times the normalized position integral, all leg Gamma factors being one.

The full ordinary coordinates of all twelve periods are reproduced by [period_q3_five_star_census_plane.py](period_q3_five_star_census_plane.py) and [period_q3_five_star_census_EDS.py](period_q3_five_star_census_EDS.py). The first computes the normalized exact plane reductions and the latter uses the ordinary branch-jump Mellin reduction plus table-free extended double shuffle through weight ten. When checking the data flow, compare every Q3-CELL row of the plane replay to the DATA literal in the EDS replay. No arithmetic table is needed. Each graph has zero rational residual and exactly one nonzero diagonal universal, \(B(4,1)\); the latter is evaluated from the same independently replayed square Mellin calculation used for the all-moving-heavy row. No weight eleven survives numerically or formally in the final ordinary coordinates.

The \(12\times10\) coordinate matrix has exact rank 8. Its lexicographic row order is the order printed by the replay; its ordered coordinate columns are \(\zeta(5,3),\,\zeta(2)^4,\,\zeta(3)^2,\,\zeta(3)\zeta(5),\,\zeta(3)\zeta(7),\,\zeta(3),\,\zeta(5)^2,\,\zeta(5),\,\zeta(7),\,\zeta(9)\). Using zero-based indices, the determinant in rows \((0,1,2,3,4,5,6,11)\) and columns \((0,2,3,4,5,7,8,9)\) is 44226. This is explicitly the rank of the exact EDS coordinate matrix; numerical independence statements would use an external numerical ordinary-MZV basis theorem. The four independent nullspace relations are exact identities of the full scalars:
\[
\begin{aligned}
G_{005}-4G_{014}-6G_{023}+2G_{032}+6G_{122}&=0,\\
-G_{005}-5G_{032}+5G_{131}&=0,\\
-5G_{041}-G_{050}+5G_{140}&=0,\\
11G_{005}-28G_{014}-48G_{023}+40G_{032}+10G_{041}-36G_{113}+30G_{221}&=0 .
\end{aligned}
\]

## Exact 243-term weighted sum
For each triple, multiply by \(5!/(a!b!c!)\) and double this coefficient when \(a\ne b\). The coefficients total \(3^5=243\), with positive integers exclusively. By the local simplex identity \(S_0+S_1+S_z=T\) at \(q=3\), the weighted sum is the complete pure master of the one-edge degree-lift family, \(\int F^5/(24s)\,d^2z/\pi\). Alternatively summing all twelve computed complete coordinates gives exactly
\[
 1890\zeta(3)\zeta(7)-2100\zeta(5)^2 .
\]
No lower weight remains; weights 3,5,6,7,8 and 9 canceled separately. The three rows with no heavy moving arms have nonzero weight ten proportional to this same direction; all others have weight at most nine. The orbit weights are positive, so this exact weight-ten combination is strictly positive. This is a graph-specific certificate and does not assert new irrationality of either odd zeta.

## Independent graph-space numerical check
The separate [period_q3_five_star_census_position.py](period_q3_five_star_census_position.py) uses only positive simplex terms in each star, integrating the moving-hub simplex coordinate analytically and then using direct quadrature. The arithmetic period enclosures in [period_q3_five_star_census_Holder.py](period_q3_five_star_census_Holder.py) use rational Hölder sums with width below \(10^{-23}\). For all twelve rows the n=48 direct quadrature is within \(3.4\times10^{-10}\) of the arithmetic midpoint; the numerical position replay uses no ordinary-period data. The allocation distinction is physically important: \(G_{005}=0.1037650255807674680\ldots\) and \(G_{050}=0.2067093419908494290\ldots\), so a value near 0.206709 cannot serve as an independent check of the moving-heavy allocation.


Independent cold replays reproduced all twelve exact plane-to-EDS cell lists, the rank minor, relations and the positive quadrature comparison.
