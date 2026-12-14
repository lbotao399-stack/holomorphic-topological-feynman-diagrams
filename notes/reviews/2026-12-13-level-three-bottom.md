# Independent internal check of the last count at nonzero level

Scope is [the count-zero argument](../../explore/physics/3d-induced-level/level_three_bottom.md),
using the already computed curl ring and the lift theorem. I checked
the last count separately and reran the [logarithmic jet calculation](../../explore/physics/3d-induced-level/level_three_bottom.py)
against its saved output.

With two positive logarithmic families $u,v$ the combinations
$u_j,v_j-u_j$ have gauge variation $c_j,0$. The ordinary
contraction replacing $c_j$ by $u_j$ computes the localized
cohomology in every positive degree. The one-family contractions
work the same way. Flavour zero at count zero ensures that
the two subspaces being divided out are exactly the two
one-family spaces. Their intersection consists of pure ghosts.
The successive connecting morphisms therefore identify the
obstruction with four ghosts. On $u_rv_s$ times a spectator pair
the first differential has an $u$-part $u_rc_s$ and the second
gives $c_rc_s$, with the spectator pair unchanged. Higher
polynomial degrees cannot contribute since both operations lower
the polynomial degree by one and the result must be constant
in $u,v$.

For the cubic coefficient polynomial
$P=-bX^3-3bX^2Y+3XY^2+Y^3$ the second derivatives in $X,Y$
are $-6b(X+Y)$ and $6(X+Y)$, and the respective third
derivatives are $-6b$ and $6$. Thus $P$ lies in the required
inverse system. Only the exponents $(1,2),(2,1)$ survive the
additional $c_1$ in the obstruction. Including the chart
denominators, gauge factor and ghost exchange gives
$$
 k b\left(\frac{3}{2\cdot3}-\frac{-3b}{3\cdot2}\right)
 =\frac{k b(1+b)}{2}.
$$
At spin thirteen the word $c_1c_3c_4c_5$ has coefficient one
in $\partial^2(c_1c_2c_3c_5)$, while the other terms are
$2c_1c_2c_4c_6+c_1c_2c_3c_7$. This verifies the final
unitriangular step. The same expansion to first order gives
the required second direction at spin twelve.

The threefold derivative in $B_0$ commutes with the classical
differential. Before lowering, the spill of a quotient lift has
only count three and the cancellations above add no partner
curl. Removing higher leading boundaries and solving the last
equation at count zero therefore preserves the desired leading
partner curl. The restriction back to counts at least four
detects it by the filtered comparison. This verifies the
survival through count eight for all stated ratios and through
count nine outside the four exceptional ratios, with the
discrepancy confined to the claim on the count filtration.
No further inference on total dimensions follows.

~~~sh
cd explore/physics/3d-induced-level
python3 -B level_three_bottom.py | cmp - level_three_bottom.json
~~~
