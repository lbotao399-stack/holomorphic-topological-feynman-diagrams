# Which global interactions survive the scalar potential?

In the [ten-chart calculation](README.md) at $g\ne0$, allow
unrestricted Laurent cochains of the original potentials
$\beta,\gamma$, the vector $X$ and density $\nu$, still modulo
total derivatives. The map from the integrated field-strength
complex has the following effect.

| Total arity | Principal weight | Image |
|---:|---:|---|
| 5 | 5 | The [first curvature class](low.md) becomes exact. Every primitive uses the tenfold intersection. |
| 13 | 45 | The [fifth-order class](cohomology.md) remains nonzero. |

These statements concern the linearized equation at a fixed
order. In particular the first one does not eliminate the entire
nonlinear dependence on the curvature parameter. For the [nonlinear
classification](quantum.md) use differentiated vectors in the
coordinates $\beta',\gamma,X,\nu$.

## The scalar differential

In the [original potential variables](../../collaboration/cohomology_11d.md)
the additional variations are
$$
 Q_g\gamma_a=D_a\beta+X^b F_{ab},\qquad
 Q_g\beta=\kappa=\tfrac12 X^a X^b F_{ab}.
$$
The vector and form in $\kappa$ are their undifferentiated jets.
The potential $\gamma$ is even of arity one and weight $-3$.
The scalar $\beta$ is odd of arity two and weight $-5$.

Before integration split the potential jets into closed field
strengths and completely symmetric derivatives of $\gamma$,
including its constant term. This is the polynomial Poincaré
splitting. Replace each positive-order jet of $\beta$ by the
variation of the corresponding symmetric jet. This triangular
coordinate change has unit diagonal. The new pairs contract by
replacing a variation by its partner and dividing by pair count.
All remaining variations are independent of the pairs. Hence
only the exterior generator $\beta_0$ with differential $\kappa$
is added to absolute field strengths.

For total absolute arity $N$ and weight $W$, the kernel on
cohomology is therefore
$$
 \kappa\cdot(\mathbb H_{\rm abs}^{N-3})_{W+5}
 \ \subseteq\ (\mathbb H_{\rm abs}^{N})_W .
$$
Indeed the coefficient of $\beta_0$ in a primitive must be
closed, and any such coefficient gives its product with
$\kappa$ as a boundary. Use compatible simplex forms for these
products before integration.

## The first class is a central product

On the [orbit page](cohomology.md#the-orbit-and-the-planar-degrees)
write $M$ for the planar linear jet and $d$ for the total
differential on that page. By differentiating the vector
differential, in abstract planar slots
$$
 R^a{}_b=(dM-M^2)^a{}_b
      =-x^c(0)\partial_c\partial_b x^a(0).
$$
Thus $P=\operatorname{tr}(R^2)$ contains both planar translations.
On this page $\kappa$ is their area product. In particular
$$
 P^2=0,\qquad \kappa P=0 .
$$

Under a frame change $M$ transforms as a connection with curvature
$dM-M^2$. Use a base connection $B$ obtained by the barycentric
combination of the local flat connections on each simplex.
Its characteristic form is $C=\operatorname{tr}((dB-B^2)^2)$.
With $M_t=B+t(M-B)$ set
$$
 T=2\int_0^1\operatorname{tr}((M-B)(dM_t-M_t^2))\,dt .
$$
Writing $R_t=dM_t-M_t^2$, we have
$dR_t=M_t R_t-R_t M_t$ and
$\partial_t R_t=d(M-B)-M_t(M-B)-(M-B)M_t$.
Cyclicity gives
$$
 dT=\int_0^1\partial_t\operatorname{tr}(R_t^2)\,dt=P-C .
$$
The difference of connections and both curvatures transform by
conjugation. These traced expressions are global. They have
weight zero under compensated scaling, since chart frames at
constant rescaling differ on the right by the same constant
block change of basis.

On the orbit $U$, the class of $C$ is a nonzero multiple of
the second Chern class of the tautological plane. In the
two-by-three rectangle its vertical two-box partition is
independent modulo the sum of the two two-box partitions,
the hyperplane image. Also $H^8_{\rm dR}(U)=0$. Take a
weight-zero base seven-cochain $L$ with $dL=C^2$. Then
$$
 H=T(P+C)+L,\qquad
 dH=(P-C)(P+C)+C^2=P^2=0 .
$$

Multiplication by $\kappa$ kills $TP$. At base degree zero,
$$
 T\big|_{\rm fibre}
 =2\int_0^1\operatorname{tr}\big(M(tR+t(1-t)M^2)\big)\,dt
 =\operatorname{tr}(MR)+\tfrac13\operatorname{tr}(M^3).
$$
The first trace is killed by $\kappa$. Consequently the leading
base term of $\kappa H$ is at base degree four, planar degree five,
$$
 \tfrac13[C]\otimes[\kappa\operatorname{tr}(M^3)]\ne0 .
$$
The alternating cubic trace on $\operatorname{diag}(1,-1)$
and the two elementary off-diagonal matrices in upper then lower
order is $6$. At planar weight $-2$ only degrees two and five
exist in cohomology. No differential enters $(4,5)$, and the
only possible outgoing target $(8,2)$ has zero base cohomology.

For the earlier jet filtration the count excluding $f$ and
including overlap degree is $N+r/2$ on surviving terms at
planar weight $r=2W/5$. Thus no later count differential can
act. The two counts here are $7$ at $(N,W)=(7,0)$ and $9$
at $(10,-5)$. The cocycle $\kappa$ adds exactly two counted
letters. Hence $H$ lifts to an absolute class and multiplication
by $\kappa$ reaches the nonzero absolute curvature line.
Applying the scalar differential proves exactness in absolute
potentials.

## The fifth-order class is not a central product

Now $(N,W)=(18,35)$. A preimage by $\kappa$ requires
$(15,40)$. The planar weight is $16$ and the base and planar
degrees add to $15+16/2=23$. Since base degree is at most
thirteen we need at least ten planar inputs. Removing the
linear $\mathfrak{sl}_2$ factor of degree zero or three
leaves relative degree at least seven.

| Weight 16 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|
| Relative dimension | 835 | 719 | 363 | 110 | 21 | 1 |
| Outgoing chain rank | 389 | 446 | 273 | 90 | 20 | 1 |

The [raising calculation](verify/check_central.py) at
[251 and 1009](verify/check_central.log) uses degree six as
the last target. All displayed dimensions are exhausted by
adjacent ranks, and higher relative groups are empty.
The [quotient argument](planar.md#exterior-chains) therefore
gives zero over the rationals throughout this range.
This excludes a potential primitive before integration.

## Passing to integrated potentials

Here is a horizontal calculation valid for **every odd integrated
weight** $W$ in unrestricted potentials. A Koszul term of exterior
degree $i$ has jet weight $W-2i$. In the equivalent horizontal
form degree $h=5-i$ give each spatial one-form weight $-2$.
The resulting total weight is $W-10$.

Let $\delta$ be vertical de Rham differentiation on the jet
variables. The vertical letter $\delta\phi$ has the weight of
its jet $\phi$. Extend the spacetime derivative $d_H$ by
$\delta d_H+d_H\delta=0$. In positive vertical degree,
horizontal cohomology vanishes for $h<5$. Indeed polarize
the vertical slots. One vertical slot is free over its momentum
ring even with Laurent coefficients, since the underlying
potential jets are unrestricted. On polynomials in that
momentum the shift $p_i\mapsto p_i+D_i^{\rm other}$ conjugates
multiplication by momentum to the total derivative. Here
$D_i^{\rm other}$ acts on all other slots and coefficients.
The operators commute, and shifting back is the inverse.
These finite operations pass to graded slot symmetries and to
the completion by total density count including vertical slots.

A $d_H$-closed form $A_0$ in degree $h<5$ therefore extends to
a total cocycle by successively solving
$d_H A_{j+1}=-\delta A_j$. At horizontal degree zero the closed
next variation vanishes. The substitution
$\delta\phi\mapsto\delta\phi+d_H\phi$ conjugates $\delta$ to
$\delta+d_H$. In the resulting vertical complex the coefficient
weight at spatial degree $j$ is $W-10+2j\ne0$.
Insertion of the weighted jet Euler field divided by that
weight contracts the complex. Taking vertical degree zero
proves horizontal exactness of $A_0$.

This works on polynomials, Laurent intersections and the
all-negative quotient. In the last case the subspace with some
nonnegative exponent is preserved by multiplication by polynomial
jets and by coordinate differentiation, including differentiation
of a zero exponent.

Use the odd translation insertions $\mathcal I_i$ with
$\mathcal I_i X_0^a=(e_i)^a$ in the coordinate basis,
$\mathcal I_i\beta_\alpha=-\gamma_{i,\alpha}$ on derivative
multi-indices $\alpha$, and zero on the other generators.
They commute with total derivatives and anticommute with one
another. On the potentials one obtains
$$
 \begin{aligned}
 \{Q_g,\mathcal I_i\}\gamma_j
    &=-D_j\gamma_i+F_{ji}=-D_i\gamma_j,\\
 \{Q_g,\mathcal I_i\}\beta
    &=-D_i\beta-X^a F_{ia}+X^a F_{ia}=-D_i\beta .
 \end{aligned}
$$
Thus the [translation exponential](../README.md#1-the-two-gradings-and-the-descent)
splits the resolution into absolute summands. The five-label
summand acts by all five insertions in volume order. On field
strengths this is exactly the top projection already used.
Horizontal exactness proves injectivity of this summand after
integration. This proves both entries in the table.

## Why the last overlap cannot be dropped

The [two orders of the Čech and horizontal calculations](../puncture.md#1-total-derivatives-on-the-puncture)
leave just the polynomial row and the all-negative row in
degree nine, now also for integrated potentials. A primitive
of $J$ without the last row would reduce to a polynomial one.
On strict restriction project to potential count one. The
coupling term increases this count by two. Set
$\beta'=\beta+X^a\gamma_a=0$ since the count-preserving
differential has $Q_0\beta'=-X^aD_a\beta'$.
Only three vectors and one potential remain, excluded by the
[determinant evaluation](low.md#detecting-the-polynomial-class).

For the absolute weight-zero coefficient in degree seven the
strict ninth component is particularly simple. Its Laurent weight
is at least ten, so exactly five translations are necessary.
The other jets must be linear vectors. Its degree is $7-9=-2$,
requiring three linear jets in addition to the inverse product
of the ten coordinates and the five translations. The scalar
linear cohomology at degree three is the cubic trace.

Run `python3 -B verify/check_central.py | cmp - verify/check_central.log`.
The [independent replay](verify/check_central.log) includes
absolute planar weight zero and the weight-sixteen test.
