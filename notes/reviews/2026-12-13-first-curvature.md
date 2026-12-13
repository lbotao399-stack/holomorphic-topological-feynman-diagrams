# Audit of the physical first curvature correction

The [first-correction result](../../explore/sugra-11d-qme/curvature-coupling/superspace/README.md)
identifies the local class of the complete supersymmetric interaction
at order $\beta$ in the flat minimal twist. The quantifier over fields
is unrestricted. Here $\beta$ denotes the physical coefficient, with
the scalar field of the twisted model distinguished below.

## Scope of the physical test

The [original C4 row](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/fac8642/SCORE.md)
asks for a checked physical consequence, specifically the
$C\wedge X_8$ interpretation of the eleven-dimensional class. The
[pre-audit row](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/b45c14b/SCORE.md)
asks for the complete twisted image of the supersymmetric interaction.
The relevant physical term occurs at the **first** higher-derivative
order by [Haupt, Lukas and Stelle, (2.9)–(2.11)](https://arxiv.org/pdf/0810.2685#page=7).
One must keep fermions, gauge symmetries, antifields and arbitrary field
arity at that order to substitute the pure spinor ghost. The present
construction does this and gives a nonzero physical coefficient for
the previously calculated twisted class. Its consequence for the
conserving graph cycle is given below. This comparison does not need
a family of physical solutions of the master equation at all powers
of $\beta$. Such a family is not obtained here.

## Checking the hypotheses of the local comparison

I used the [flat criterion](../../explore/sugra-11d-qme/curvature-coupling/walker/local.md#theorem)
with the first-order change of the map set to zero.

1. The [spinor check](2026-12-13-spinor-orbit.md) verifies membership
   in the affine quadratic ideal and all the required higher Koszul
   vanishings. In the [stationary realization](../../explore/sugra-11d-qme/curvature-coupling/superspace/body.md)
   the variables $E,S$ replace the exterior and commuting variables
   of that calculation. Their change from $dx+b,u$ is triangular,
   with invertible frame. Thus testing for derivatives of the free
   supersymmetry parameter in the differential remains valid in the
   stationary quotient. In particular, for the asserted closed
   four-form, the least positive spinor degree $j$ in its differential
   would require a coefficient annihilated by multiplication by all
   eleven exterior generators. Its exterior degree $5-j$ excludes that
   possibility. At ghost degree one the total eleven-form equation
   then gives invariance modulo equations and total derivatives for
   arbitrary local parameters. The connection transgression has sign
   $C\wedge dT_7=dC\wedge T_7-d(C\wedge T_7)$ and adds no independent
   undifferentiated potential.
2. The [antifield construction](../../explore/sugra-11d-qme/curvature-coupling/superspace/lift.md)
   uses exactness on jet functions at positive resolution degrees.
   The residual equation at each positive degree has positive pure
   ghost number. Varying a free ghost removes the total divergence,
   so the jet calculation suffices. Multiplying back and summing
   recovers the residual up to the invertible number of ghost factors.
   At degree one the use of tensors in normal coordinates supplies the
   stronger naturality of the gravitino-antifield derivative required
   by the [variation test](2026-12-13-flat-variation.md). Higher
   antifield degrees cannot change that derivative at zero antifields.
   The largest negative ghost number per antifield is four in absolute
   value. At shifted field degree $n$ only original terms of degree at
   most $5n$ can therefore contribute. Both combined mass and residual
   rotation fix the vacuum ghost. The resulting physical cocycle is
   homogeneous of mass eight and charge zero after stripping $\beta$.
3. The [canonical splitting](../../explore/sugra-11d-qme/curvature-coupling/linear/trees.md)
   and the [interaction audit](2026-12-13-tree-rigidity.md) give a
   local intertwiner, preserving those gradings, the common volume,
   translations and $SU(5)$. On the split theory the summand with
   $m>0$ free complementary inputs contracts even in the presence
   of the full twisted interactions. Sum the free contractions on
   these inputs with tensor signs and divide by $m$. The twisted
   differential supercommutes with this operator since it acts only
   on the other variables. Translation commutation descends the
   contraction modulo total derivatives. This proves that restriction
   computes the full first-order class.
4. The [metric homotopy](../../explore/sugra-11d-qme/curvature-coupling/walker/gauge.md)
   preserves pullbacks of integrated cocycles in cohomology. It makes
   the linear mixed potential map pure three-form with a common
   conversion $a\ne0$, while the symmetric metric input has nonzero
   metric image. Only a morphism is needed after this step. The
   tangent pairing on cycles is unchanged, so the [cubic test](../../explore/sugra-11d-qme/curvature-coupling/walker/cubic.md)
   still fixes $g=-a^3$ in the pairing normalization. The
   [component classification](../../explore/sugra-11d-qme/curvature-coupling/even-weights/engineering.md)
   then applies at nonzero $g$. Its single possible class has coefficient
   $\lambda=a\beta/24$ by the flat criterion. This use of the three
   metric tests compares flat jet identities. No global twisted
   transfer on a compact space is invoked.

## Direct conjugation check

Use $r\ne0$ and let $R$ multiply the unshifted physical coordinate
of ghost number $j$ by $r^j$. Let $B$ multiply the twisted coordinate
by $r^{-j}$ with bottom grades $1,0,4,5$ for the vector, density,
potential and scalar, subtracting the exterior degree from each.
Each canonical pair has total grade $-1$ on both sides. Consequently
$R$ scales the physical pairing by $r^{-1}$ and $B$ scales the
twisted pairing by $r$. For a tree map $T$ this restores exactly the
original pairing for $R\circ T\circ B$ and sends the pure spinor
background to $r$ times itself.

Write $Q_{\rm ph}$ for the unshifted physical vector field and
$Q_g$ for the twisted one. The substitutions give the identities
\[
Q_{\rm ph}(Ry)=r\,R Q_{\rm ph}(y),\qquad
Q_g(Bx)=r^{-1}B Q_{r^{-6}g}(x).
\]
In the first identity the physical differential raises ghost number
by one. In the second the free component differential, divergence,
gradient and mixed terms all raise the coordinate grade by one.
The potential interaction raises it by seven, since the two potential
bottom grades sum to eight and the vector bottom grade is one.
The exterior degree is additive, and the density denominator does
not change this difference. The two factors cancel in the morphism
equation. This verifies the rescaled map as a chain map, including
its nonlinear terms.

Independently, in the [full-wedge lift](../../explore/sugra-11d-qme/curvature-coupling/density.md)
write $D$ for ordinary degree, counting vector and potential once,
scalar twice and density zero, and $w$ for the number of potentials
and scalars together. Every term has grade $D+3w-6$ by exterior
degree six. The curvature term at $g^s$ has $D=5$ and $w=1+2s$.
It scales by $r^{-2-6s}$, including all density insertions. Hence
\[
 (a,g,\lambda)\longmapsto (r^{-2}a,r^{-6}g,r^{-2}\lambda).
\]
The power for $a$ follows also from $\gamma^{1;1}$ of grade two
and the physical three-form of ghost number zero. Either choice of
$r^2=a$ gives the same normalization.

## Numerical consequence

With the physical action prefactor removed, (2.9)–(2.11) give
\[
 (2\pi)^4 X_8=\frac{\operatorname{tr}R^4}{192}
             -\frac{(\operatorname{tr}R^2)^2}{768},
 \qquad
 \beta^3=(2\pi)^{-6}\left(\frac{\kappa_{11}^2}{2\pi^2}\right)^2
         =\frac{\kappa_{11}^4}{256\pi^{10}}.
\]
Here $R$ inside the traces is the curvature. Matching the exponentials
with $\hbar=2\kappa_{11}^2/\sigma$ yields
\[
 \frac{\lambda^3}{g\hbar^2}
 =-\frac{\beta^3\sigma^2}{24^3\,4\kappa_{11}^4}
 =-\frac{\sigma^2}{1024\cdot24^3\pi^{10}}.
\]
At $\sigma=\mathrm i$ the [cubic bracket](../../explore/sugra-11d-qme/curvature-coupling/third-order/README.md)
therefore contributes
\[
 3\,483\,648\,\lambda^3
 =\frac{252\cdot24^3}{1024\cdot24^3}
   \frac{g\hbar^2}{\pi^{10}}
 =\frac{63g\hbar^2}{256\pi^{10}}.
\]
This cancels the unrooted graph value on the specified cycle.
The statement uses the previously constructed twisted second-order
primitive. It gives no independent physical interaction at order
$\beta^2$ or $\beta^3$, no quantum measure and no vanishing theorem
away from that cycle.

I reran the three superspace scripts and the tree, gauge, local and
calibration replays. All seven outputs agree byte for byte with their
receipts. The new implication is the physical realization and
normalization of the full mass-eight class. The prior metric, bracket
and graph calculations enter only as inputs to this implication.
