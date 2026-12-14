# Paper II, the charged lift and its first two derivatives

I checked the [spin-six section](../../papers/II_supercharges/sec3_charge.tex)
and [derivative argument](../../papers/II_supercharges/sec3_derivatives.tex)
in the relative sector of two chiral multiplets with both flavour
charges zero. The signs and the rank conclusions agree.

The [spin-six calculation](2026-12-13-d4lift.md) orders matter before
the ghosts. Changing to the paper order costs
$(-1)^{N_c N_\psi}$. In particular the first four fourth-order
entries in that order are $(1,-1,z^5,-z^5)/75$. The inversion
counts before reflection are 13 and 16 for the two matter
orientations on $B^3 U_i c_1$. The lift in the paper is $X+N_2y$,
with $y=-W$ modulo a closed correction in the independent calculation.
For charges $(1,2)$ the output is
$31/225-10249/900=-45/4$ times $c_1c_2c_3$.

The [minor replay](2026-12-13-paper2-derivatives.py) builds the
$59$ by $93$ classical matrix from its action on raw jets, using
the order change above. At $z=2$ it selects the first independent
columns and then the first independent rows of that restriction.
These [indices](2026-12-13-paper2-derivatives.json) stay fixed.
The determinant agrees with
$$
                 -1492992 z^{30}(z-1)(z+1)^2
$$
at all integers from $-26$ through $26$. The entries are affine, so
the degree is at most 52. This proves the polynomial identity.
The [separate specialization check](../../explore/physics/3d-induced-level/level_six.py)
reconstructs the remaining five minors and the cleared identities
on all columns. The correction and descent row have denominators
$180z^2$ and $60z$ after simplification. Hence the pivot loss at
$z=\pm1$ introduces no poles into the two witnesses.

At the graph level differentiating the contracted root slots sums
the incoming currents. Conservation makes this the sum of the
other vertex sources. The uncontracted root derivatives supply
the remaining Leibniz terms. This commutes with the ordered Wick
sign since the derivative is even. At zero flavour a rightmost
$c_0$ is a spectator, and moving it to the left past the output
$c_1c_2c_3$ costs a minus sign. For the first two derivatives of
the output every term differentiating $c_0$ repeats a ghost.
At the source, the component retaining $c_0$ is
$(\partial^j X)c_0$ and proves the nonvanishing of the second
absolute class independently of terms where that ghost is
differentiated.

For [the jet replay](../../explore/physics/3d-induced-level/derivatives.py)
I checked the localized eliminations. Clearing an entry $a$ by
a unit pivot $p$ scales the column by $p/\gcd(p,a)$, still a
unit. The paired Bézout transformation has determinant one.
The same transformations on the source columns preserve all
kernel witnesses under specialization. The 84 fan and 28 cycle
moments through degree six agree with the separate central-edge
Dirichlet calculation used for spin six.

The [full specializations](../../explore/physics/3d-induced-level/level_eight.md)
give the two real unequal-magnitude series
$3x+24x^2+5x^3$ and $3x+27x^2+20x^3$. At equal magnitudes
the minimum excess in units of $x^2+x^3$ is two at $z=1$ and
one at $z=-1$ for both spins. This uses the surviving
$\partial^jX$ line in the kernel and counts all possible
higher arrows together. It does not assume that every other
candidate is paired.

~~~sh
python3 -B 2026-12-13-paper2-derivatives.py | cmp - 2026-12-13-paper2-derivatives.json
~~~

I also checked the [all-spin argument](../../papers/II_supercharges/sec3_allspin.tex)
and [full proof](../../papers/II_supercharges/supp_ghost.tex) against the [independent calculation](2026-12-13-pure-ghost.md), including
the elimination of the scalar ambiguity by reflection, both current
distributions and the absolute lift with $c_0$ multiplied on the right
after differentiation.
