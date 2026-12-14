# Paper II, neutral comparison and the two triangular-spin arrows

I checked the [neutral supplement](../../papers/II_supercharges/supp_neutral.tex)
against the all-ghost calculation, the two-pole comparison, the
all-spin counting argument and the spin-nine and spin-ten matrices.
The comparison uses **two nonzero real charges of unequal magnitude**
and neutrality for each flavour. Its arbitrary-spin range is
$R=0,1,2$. At spins nine and ten the rank calculation includes
all higher degrees. No assertion of a complete series for all spins
is needed in the proof.

## Source and target

The [spectator argument](../../explore/physics/3d-induced-level/pure_all.md)
uses a right action by ghosts. Boundary subtraction at inserted power
$d$ works because the uninserted ghost slots have order at least $d+1$
on the extracted coefficient by alternation. The primitive only acts
on matter variables. In particular the second subtraction on the
repeated pair is legitimate after restricting to its first-order
kernel. The two derivative directions are interchanged or both
reversed by the slot symmetries, so their product commutes with
averaging. The residual slope has ghost powers at least three.
Extracting the power two in the reflected equation therefore kills
its left side and forces the residual primitive to be constant in
$x$. At opposite charges the operator on the difference coordinate
already vanishes. This proof of the two-loop zero uses two charged
species, without an unequal-square requirement.

The [localization argument](../../explore/physics/3d-induced-level/pure_bound.md)
requires an isomorphism in degree two for the source and injectivity
in degree three for the target at the endpoint $a=5$. The first
localized column starts at total degree $a+1$, which gives exactly
these bounds after lowering count by two for the target. In the
difference of two slots the first surviving factor is the first
scalar jet. Inverting it for the symbol calculation is harmless
because the space of Laurent monomials at the two scalar constants
is free over the polynomial ring of positive scalar jets. The two
leading coefficients of a putative primitive would require
$u^2=v^2$. Thus the extension to arbitrarily high count excludes
every source from count five onwards at the stated charges.

In the [second filtration](../../explore/physics/3d-induced-level/level_all.md)
the high-count obstruction uses the two-variable ring with
$x^2=-(v/u)y^2$ and $xy^2=y^3$. Cubing $ux+vy$ gives
$v(v^2-u^2)y^3$. This prevents two lifts of the linear generator
because a cubic lifting it would have third directional derivative
zero. All four-step lifts vanish by the top degree. At counts five
and six only the constant generator then needs the low-spin test.
The lowering operator preserves the relative complex since $Lc_1=0$.
In the low-count correction, the first difference identity for $b$
uses the repeated primitive divided by $u$, owing to $b=b_1/u$.

## Independent coefficient checks

The [replay](2026-12-13-paper2-neutral.py) uses the ordinary jet
order of the [direct lift](2026-12-13-d4lift.py). For charges
$(1,z)$ it checks each of the seven monomials of $Z_3$ separately,
including the factor $1/2$ relative to the displayed $W_1$.
It takes their two-loop values before adding them. The detector
outputs at $z=-4,-3,-2,-1,1,2,3,4$ are respectively
$$
 1530,\ 240,\ 15,\ 0,\ 0,\ 45,\ 480,\ 2550.
$$
These determine the polynomial since one power comes from the
input, two from the connecting operation, three from the vertices
and one from the detector. They give $z(z-1)(z+1)^2(z^2+1)/2$.
Other spectator ghosts make no sign change. This checks the
count-one target at spin ten.

I checked the specialization method of
[the classical ranks](../../explore/physics/3d-induced-level/level_ten.py).
Factoring out common column entries requires recording their zeros
together with the pivot zeros. A second elimination order permits
intersection of these two exceptional sets because either valid
elimination proves the rank. Field division at each remaining
irreducible finds actual losses only among $z=0,1,-1$ in the
required blocks.

As a separate control at $z=-3$, the replay enumerates monomials
directly by count, number of matter pairs and total jet order.
It verifies the stated zero-level ranks and then applies the full
classical differential at level one on the original words, keeping
the $B$ and ghost letters. The four outgoing ranks from $R=3$
through six are $(704,99,1,0)$ and $(1636,334,12,0)$ at spins nine
and ten. In degree four this gives
$803-704-99=0$ and $1971-1636-334=1$. At zero level the classical
degree-four lines at spin ten have counts $0,1,4$. The first two
are hit by the fourth and second differentials respectively. The
possible count-six source for the last one is consumed by the
two-loop image from count eight. The higher candidate sources
already vanish.

Finally simplifying the count-two series and adding the other
three counts agrees with the following split at spins five and six
and their even translates,
$$
 3t^3+7t^4+t^5\left(
   \frac{15+18t}{1-t^2}+\frac{9(1+t)t^2}{(1-t^2)^2}
 \right).
$$
The resulting dimensions in degree two are $33,36$. Together with
the Euler characteristics $-16,-48$, these give $46,82$ in degree
three. The [receipt](2026-12-13-paper2-neutral.json) gives the
raw dimensions and detector samples.

~~~sh
python3 -B 2026-12-13-paper2-neutral.py | cmp - 2026-12-13-paper2-neutral.json
~~~
