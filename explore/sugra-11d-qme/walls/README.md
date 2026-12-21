# Two exceptional walls of twisted eleven-dimensional supergravity

The heat kernel and the interval action give independent normalization tests.

* The heat kernel of the [classical slab](half.md) assigns half the constrained gravitational hexagon to each endpoint. Adding the [gauge hexagon](../../type-i/gravity/) of one $E_8$ gives the Hořava–Witten polynomial on that end.
* With the [downstairs flux condition](physical.md), cancellation fixes the same ratio of the curvature coupling $\lambda$, the three-form cubic coupling $g$ and the loop parameter $\hbar$ as the [bulk two-loop class](../curvature-coupling/third-order/comparison.md).
* With the strict interval vertices, the [mixed hexagons](../../type-i/exceptional/measure.md) fix $\lambda/(g\rho^2)=-1/6$ before using a magnetic normalization. The [order-five equation](../../type-i/exceptional/order5.md) requires the gravitational quintic in this representative.
* [Interval propagation](slab.md) gives both the [heterotic relative sign](../../type-i/gravity/wick.md) and the coefficient of the [three-trivector interaction](../../type-i/exceptional/tree.md) required by open sewing. The [four-gauge terms](chains.md) end at seventeen trivectors. Their [six-gauge Ward identity](ward.md) holds at arbitrary momentum and any number of external trivectors.
* [K3 reduction](k3.md) separates the six-dimensional gauge and gravitational indices before imposing the instanton sum rule. The [localized instanton](estring.md) gives the rank-$Q$ E-string anomaly with normal curvature. The [five-dimensional weights](usp.md) and the [four-gons and tensor exchanges](ewheel.md) test the same coefficients in the indicated chambers.
* The [integral string charges](lattice.md) have two possible completions in 73 of the 196 K3 assignments before imposing the level-one heterotic string. The [two-dimensional wheels](worldsheet.md) give the local anomaly at both types of segment and the cross term at each junction.

## Per-wall polynomial

Take a common complex orientation at both ends of $[0,1]$. Let $a$ be one sixtieth of the quadratic gauge trace in the adjoint, $R$ the traceless holomorphic tangent curvature argument, $p=\operatorname{tr}R^2$ and $u=\operatorname{tr}R^4$. In the unscaled curvature arguments write $L=a-p/2$ and $c_4=(p^2-2u)/8$. The two contributions of [the six-vector test](../../type-i/gravity/README.md#six-conserved-waves) give
$$
               -\frac{248}{60480}+\frac12\,\frac{31}{3780}=0 .
$$
In particular the half is detectable independently of making a formal comparison of traces. The [full colour polynomial](physical.md) including gauge insertions is $15L(L^2-c_4)$. In the unpolarized heat convention the result is
$$
                   -\frac{\hbar}{48(2\pi i)^5}(L^3-Lc_4).
$$

## Inflow and the two-loop test

Use an outward orientation sign $s=-1,+1$ at the lower and upper ends respectively. Let $\rho_s$ be the coefficient of $L$ in the boundary value of $\partial\gamma$. For a descent preserving the field strength use the tangential primitive of $L$ in the [endpoint variation](slab.md#endpoint-action). The two source terms $g\gamma(\partial\gamma)^2/6$ and $\lambda\gamma c_4$ give the polynomial
$$
                       s\frac{g\rho_s^3}{6}L^3
                         +s\lambda\rho_s L c_4 .
$$
Indeed a potential shift by an exact form is a boundary derivative in each term. At this order one may place the undifferentiated argument of the quadratic primitive in any of the six slots by integrated differentiation of the product of two undifferentiated slots and the four other derivatives. Hence no further binomial factor enters. The explicit [endpoint identity](ward.md#an-endpoint-identity) also yields the $1/6$ in the gauge term.

The two independent coefficients require
$$
 s\frac{g\rho_s^3}{6}=\frac{\hbar}{48(2\pi i)^5},
 \qquad s\lambda\rho_s=-\frac{\hbar}{48(2\pi i)^5}.
$$
Eliminating the wall strength and comparing with the ten-input bulk detector gives
$$
 \boxed{\frac{\lambda^3}{g\hbar^2}
   =\frac{1}{14\,155\,776\,\pi^{10}}},\qquad
 3\,483\,648\,\lambda^3-\frac{63g\hbar^2}{256\pi^{10}}=0 .
$$
The detector comes from [five integrated bulk graphs and a local curvature bracket](../curvature-coupling/third-order/comparison.md#why-one-cycle-suffices). The wall equations use no values from the bulk graphs. The [oscillatory component conversion](physical.md#comparison-with-the-two-source-vertices) satisfies both wall equations separately.

The heat calculation imposes the linear Raghavendran–Saberi–Williams boundary conditions. The nonzero flux uses additional gauge and curvature sources. Only the stated endpoint projections and the strict tree transfer are tested here. Establishing a full interacting quantum boundary condition, including mixed bulk and boundary loops, remains open.

## Replay

Run `./replay.sh` with Python 3.10 or newer, SymPy, python-flint and a C++17 compiler. [Wall signs](physical.log) · [integrated profiles](transfer.log) · [sharp alternating identities](chain.log) · [direct open and closed insertions](ward.log) · [independent rational reconstruction](direct.log) · [K3 spectrum](k3.log) · [Thom powers](estring.log) · [signed weights](usp.log) · [even threefold currents](ewheel.log) · [integral completions](lattice.log) · [chiral fermions](worldsheet.log).
