# The two highest primitive frame operations

Write $E=E(5|10)$ and $f=F_0$. In the [ambient frame map](mixed-frame-image.md#the-order-of-restriction) on $H^{T+12}_{f=0}(E)_{5T}$, $T=2k-3$, the following coefficients vanish on global support, before restricting the first jet.
$$
\begin{array}{c|c|c}
 k&\text{primitive degrees in the product}&
      \text{degree after projection}\\\hline
 9&7,9&11\\
 9&5,7,9&6\\
 10&5,7,9&8\\
 11&5,7,9&10
\end{array}
$$
In particular this removes every scalar exterior count in the indicated mixed frame degrees, including count six in degree sixteen at order nine and count five in degree twenty-one through order eleven, using also the [seventh](mixed-frame-image.md) and [eighth](eight-frame.md) order results.

## The simultaneous kernel

Denote extraction of a primitive group coefficient of degree $i$ by $\Delta_i$. By [composition of frame changes](origin/doubles.md#removing-the-larger-frame-degrees), these operations anticommute and each squares to zero. A coefficient $v$ of any product containing degrees seven and nine therefore satisfies
$$
                       \Delta_7v=\Delta_9v=0.
$$
Suppose the ordinary group in its output degree $d$ is zero. Then $v$ is the connecting image of a puncture class $u$ of degree $d-1$. If ordinary cohomology also vanishes in degrees $d-8,d-10$, the support sequence after either operation gives
$$
                       \Delta_7u=\Delta_9u=0.
$$
Indeed the connecting maps on those two puncture degrees are injective. The frame change intertwines the support sequence since it preserves the equations of the support by an invertible change of generators.

Filter as in the [absolute puncture calculation](origin/frame.md#keeping-a-planar-frame), by the number of planar letters other than the linear field. The frame action respects this filtration. On the associated page it acts by left translation on the bundle $P=SL_5/SL_3$ and leaves the relative planar cochain fixed. The only inhomogeneous shift of a planar field is on the linear slot. The two generators of $H^\bullet(P)$ pull back to primitive classes in degrees seven and nine on $SL_5$ by the [transgression comparison](origin/frame.md#lifting-both-frame-classes). Pullback is injective on their entire exterior algebra. The two operations on this page therefore contract the respective generators, and the page survives by the lifted transgressions. The first nonzero graded part of $u$ must be in the joint kernel, hence in frame degree zero. This would require
$$
            H^{d-1+T}(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}\ne0.
$$
For $T\ge15$ and $d\ge4$ this is impossible by the [upper degree bound](origin/frame.md#degree-bounds). This argument needs no vanishing of the other three planar groups on the puncture.

## Ordinary inputs

For $T=15,17,19$ ordinary cohomology vanishes through degree ten. The [short-degree argument](origin/toric.md#lower-global-groups-at-weight-fifty-five) applies verbatim. With $w$ form slots and at most four nontranslation slots the exponent $(T+w)/2$ exceeds $w$. After the five translations, five balanced momenta span at most four dimensions and $(T+2+w)/2>w$. A form slot is present by parity. The relative translation comparison thus gives the assertion, and taking the linear fields gives the absolute result. Negative ordinary degrees are empty.

At $T=15$ we need degree eleven as well. In the [six-slot test](frame-insertion.md#four-and-six-inputs), multiply each old fused coefficient by the sixth power of its own determinant. The sign on the orbit representatives is unchanged. The [replay](mixed-top-frame.py) gives modular lower bounds at $1009$ equal to the full dimensions.
$$
\begin{array}{c|c|r|r|r}
 w&(17+w)/2&\text{tests}&\text{rank}&\text{dimension}\\\hline
 1&9&47&39&39\\
 3&10&124&116&116\\
 5&11&37&29&29
\end{array}
$$
This proves ordinary vanishing in every degree needed for the simultaneous kernel above. At order nine one could also remove the triple by taking its pair first.

Run `python3 -IB mixed-top-frame.py | cmp - mixed-top-frame.log` with a C++17 compiler.
