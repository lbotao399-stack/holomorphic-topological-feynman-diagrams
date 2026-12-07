# Lifting the curvature cocycle through the density and divergence

In the flat, translation-invariant, full-wedge local potential theory, the [five-field curvature cocycle](README.md) has a classical lift to every field arity. At each power $g^s$ of the cubic coupling, its coefficients have $8+s$ holomorphic derivatives. The lift supplies zero to the measured order-$g\hbar^2$ obstruction for every overall coefficient of this deformation.

## The kernel of restriction

Use the source coordinates $\rho=1-\nu$, $X^a=\mu^a/\rho$ and $\beta'=\beta+X^a\gamma_a$. Write $F=\partial\gamma$ for the two-form field strength. The full tree differential satisfies

$$
Q\rho=-D_a(\rho X^a),\qquad
QX^a=-X^bD_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},\qquad
Q\gamma=\partial\beta'-\mathcal L_X\gamma .
$$

In $Q\beta'$ the terms are $-X^aD_a\beta'$ and the contraction of $\gamma$ with $g(F\wedge F)^\sharp/(2\rho)$. Restriction sets $\nu$ and $D_aX^a$, with every derivative, to zero. It commutes with $Q$. In particular $\partial(F\wedge F)=0$, so the remaining divergence of the $g$ term contains a derivative of $\rho$. The integer $w=\#\beta'+\#\gamma$ is preserved by the zero-coupling part and increased by two by the coefficient of $g$. [Full tree differential](../collaboration/cohomology_11d.md) · [Density and the cubic terms](../collaboration/current_complex/README.md#smooth-representatives-of-one-loop-counterterms-at-the-source-weights)

At fixed arity the linear differential has two pieces, $\nu\mapsto D_aX^a$ and $\gamma\mapsto\partial\beta'$. Consider the first piece alone. Polarize every field. For $w\ge1$ eliminate the momentum of one potential or $\beta'$ slot by conservation. All vector and density slot momenta are then independent polynomial variables. This step implements integration by parts.

For a vector slot of momentum $p_a$, a degree-$d$ coefficient $T_a(p)X^a$ has the polynomial homotopy

$$
h\big(T_a(p)X^a\big)=\frac{\nu}{d+4}\frac{\partial T_a}{\partial p_a},
\qquad h(f(p)\nu)=0.
$$

Indeed the linear density differential sends $f(p)\nu$ to $p_a f(p)X^a$. For $f$ homogeneous of degree $d-1$,

$$
\frac{\partial\big(p_a f(p)\big)}{\partial p_a}=(5+d-1)f(p).
$$

Subtracting $p_a(\partial T_b/\partial p_b)/(d+4)$ projects $T_a$ onto its trace-free part in the momentum derivative. Denote this projection by $P$ and set $P(f\nu)=0$. Then $dh+hd=1-P$ in this slot for the density differential $d$. The polynomial covectors vanishing on every transverse polarization $p_a u^a=0$ are precisely the multiples of $p_a$. For example $p_iT_j-p_jT_i=0$ on a generic frame extends polynomially, and coprimality of the independent coordinate variables gives $T_i=p_i f$ with polynomial $f$.

On an ordered tensor product of slots take $H=h_1+P_1h_2+\cdots+P_1\cdots P_{n-1}h_n$, with the usual graded tensor signs. Its anticommutator with $d$ telescopes to $1-P_1\cdots P_n$. Each independent momentum ring uses its own projection. The projected tensors form the tensor product of the single-slot quotient spaces, because the remaining potential coefficients are free polynomials at this stage. Thus $P_1\cdots P_n$ annihilates the kernel of restriction. All terms in $H$ land in that kernel. Averaging the homotopy over equivalent slots and choices of dependent potential restores polarization symmetry.

Let $d_\gamma$ be the linear potential differential $\gamma\mapsto\partial\beta'$ and $\delta=d+d_\gamma$. On the kernel, $\delta H+H\delta=1+d_\gamma H+H d_\gamma$. The last two terms raise the number of $\beta'$ letters by one. Their sum is nilpotent at fixed arity. Since $\delta^2=0$, $\delta$ commutes with this anticommutator, and

$$
h_{\rm lin}=H(1+d_\gamma H+H d_\gamma)^{-1},
\qquad \delta h_{\rm lin}+h_{\rm lin}\delta=1
$$

on the kernel. The inverse is a finite geometric series. No momentum is inverted. The hypothesis $w\ge1$ applies at every stage of the curvature lift.

## The recursive local potential

Use the three five-field polynomial symbols on unrestricted vectors as the initial extension. They are invariant under the exact potential shift even before imposing vector transversality. For the first and last symbols this follows respectively from the single determinant and the five-potential Ward test. In the middle symbol an exact marked slot vanishes either in its field strength or in a determinant by momentum conservation.

Suppose the action has been lifted through arity $n$; its error $e$ at arity $n+1$ restricts to zero. The nonlinear tree differential increases arity, so $Q^2=0$ gives $\delta e=0$. Add $-h_{\rm lin}e$ at arity $n+1$. Its linear variation is $-e$, and the correction restricts to zero. This constructs the lift in the formal field-degree completion. Two such lifts of the same representative differ by a $Q$ coboundary in the kernel, by the same recursion. The nonzero strict class therefore survives in the potential model.

The projector preserves total holomorphic derivative order. $H$ lowers it by one, $d_\gamma$ raises it by one, and $h_{\rm lin}$ lowers it by one. In $Q-\delta$ every zero-coupling insertion adds one derivative and every cubic-coupling insertion adds two. Starting with the five-field polynomials of orders $8,9,10$ proves the claimed order $8+s$ at $g^s$, even with arbitrarily many undifferentiated densities. The homotopy contracts only genuine vector and dual slots, so it preserves the determinant character.

## An explicit six-field coefficient

Take one vector with momentum $p$, polarization $u$, and five potentials. Keep their first four momenta independent and use conservation for the fifth. Let $R_a(p)u^a$ be the sum of the tree variations of the two five-field vertices at order $g^2$, with the common $g^2$ and characteristic-form factor removed. The [last Ward identity](README.md#closing-the-vertex-under-the-cubic-differential) gives

$$
R_a(p)u^a=0\quad\text{if }p_a u^a=0,\qquad
R_a(p)=p_a f(p),\qquad \deg_p f\le10 .
$$

The required six-field density coefficient is $-f(p)$. To evaluate it even at $p=0$, choose any frame coordinate $j$. Replace $p_j$ by each integer $1,\ldots,11$, restoring the dependent potential momentum each time. At node $k$ the value is $-R_j/k$. Interpolation through these eleven values returns the polynomial at the requested $p_j$. The denominator at a node is a fixed integer. All five coordinate choices give the same polynomial.

For the six conserving momenta in the [Ward table](README.md#closing-the-vertex-under-the-cubic-differential), take the formerly excluded longitudinal vector in direction 1. Give the five potentials dual-frame labels $1,1,1,2,3$. Their Lie-derivative contribution is $2$ and the two-form fusions give zero. The new six-field coefficient is exactly $-2$.

There is also a universal constant-density check. Test the remaining vector with the Euler field $X^a=z^i(e_i)^a$ in the flat coordinate frame $(e_i)^a$. Its constant divergence is five. In each middle-vertex determinant one can include the momentum of this vector, so the two-form fusion into that vertex differentiates the Euler vector at least twice and vanishes. The Lie derivative on five potentials with ten holomorphic derivatives supplies $5+10$ in addition to transport. Integration by parts of transport gives $-5$. Thus the dual Lie action gives $-(5+10-5)=-10$ times the five-potential coefficient. Since $Q\nu$ has linear term $D_aX^a$, the constant-density six-field coefficient equals twice the five-potential coefficient at every momentum and polarization. [Polynomial replay](density_lift.py) · [Exact values](density.json)

## Projection on the two-loop obstruction

At order $g^s$ the lift has $w=1+2s$ and determinant character $\det^{-(1+s)}$. Returning from $X,\beta'$ to $\mu,\beta$ preserves both counts. Single-insertion one-loop sewing has even $w$ as in the [edge count](README.md#the-eight-input-self-bracket-and-the-two-loop-detector). Two insertions in a local BV bracket have weight one only when both have $w=1$. Their product character is $\det^{-2}$, whereas the measured tensor has character $\det^{-3}$. A bracket with a source-weight genus-one counterterm, of even $w$, also has even output weight. The two-loop local coboundary from changing a representative pairs to zero on the closed detector. Consequently no coefficient multiplying this homogeneous curvature class cancels the measured $-63g/(256\pi^{10})$. Identifying the complete twisted image of the physical supersymmetric higher-derivative action would require its other component couplings. [Closed detector and normalization](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)

~~~sh
python3 density_lift.py --check
~~~
