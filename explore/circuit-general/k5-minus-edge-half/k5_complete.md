# Complete \(K_5\) scalar table at the first half-integral pole

This note completes the **integer-index \(q=5/2\) lattice** on \(K_5\)
in the projective convention of [Paper I](../../../papers/I_circuits/sections/periods.tex).
It does not assert a two-channel upper bound at higher poles.
The edge order is lexicographic on \(0,1,2,3,4\).

Projective homogeneity forces \(\sum\alpha=15\), and convergence
forces \(0<\alpha_e<5/2\), by considering each single-edge
complement. Thus a candidate has five entries 1 and five entries
2. The strict subset inequalities
\(\sum_{e\in S}\alpha_e>q h(S)\) for every nonempty proper
edge subset are necessary and sufficient by ordered-sector power
counting. The replay tests all 252 candidates and all such
subsets; exactly 222 labels converge, in five automorphism orbits.

| Lex representative | Orbit size | Multiplicity in the \(01\)-boundary sum | Coefficient of \(\pi^5\) | Coefficient of \(\pi^7\) |
|---|---:|---:|---:|---:|
| 1111122222 | 30 | 9 | \(-5/3\) | \(7/36\) |
| 1112121222 | 60 | 18 | \(-1/6\) | \(1/24\) |
| 1112122221 | 60 | 18 | \(1\) | \(-1/12\) |
| 1112221212 | 60 | 24 | \(2/3\) | \(-1/18\) |
| 1122212211 | 12 | 6 | \(-8/3\) | \(5/18\) |

All five rows give strictly positive periods, as already follows
from \(49/5<\pi^2<10\). The determinant on rows 2 and 3 is
\(-1/36\), so the span is exactly \(\mathbb Q\pi^5+\mathbb Q\pi^7\).
This uses only the transcendence of \(\pi\), not odd-zeta
independence. By cotree shifts the same span is contained in the
higher half-integral lattices, where an upper bound remains open.

## Time-to-position normalization and a gauge check

Let \(d=2q=5\) and use \(\beta=q-\alpha\). The positive position
integral with two positions fixed unit distance apart and measure
\(d^dx/\pi^q\) at each integrated vertex is denoted \(J\).
The scalar normalization is
\[
I_q=\frac{\prod_e\Gamma(\beta_e)}{\Gamma(q)}\,J .
\tag{1}
\]
For a direct check, gamma-parametrize the position weights by
conductances \(u_e>0\). Integrating the free vertices gives
\(L_{II}(u)\), the principal Gaussian Laplacian, and the
effective conductance \(C_{\rm eff}(u)\) between the two fixed
vertices. Removing common scale gives
\(\int_0^\infty \rho^{q-1}e^{-\rho C_{\rm eff}}d\rho
=\Gamma(q)C_{\rm eff}^{-q}\).
The determinant identity
\(\det L_{II}\,C_{\rm eff}=\det L_{\rm ground}\)
follows from its scalar Schur complement. The latter is the
tree conductance polynomial; \(u_e=t_e^{-1}\) gives the cotree
polynomial and sends \(\beta_e\) to \(q-\beta_e=\alpha_e\).
Positive integrands justify this normalization by Tonelli.

There is also a gauge check that does not require all transformed
weights to be positive. On the relative configuration space
quotient by translations, the positive integrand including measure
is scale invariant because \(\sum_e\beta_e=(|V|-1)q\).
Any relative-coordinate anchoring has absolute Jacobian one.
Using the length of a chosen pair as radial scale factors the
measure as \(d\rho/\rho\) times the shape measure; a different
pair has length \(\rho\,F(\mathrm{shape})\), with \(0<F<\infty\)
away from null collision sets. Each radial integral over
\(1<\rho F<e\) has the same length one. Tonelli therefore proves
equality of the anchored values (including finiteness), and
rotation invariance fixes the unit direction. This permits
re-anchoring the positive integrand with the quadratic numerator
in row 1 without a gamma representation for that numerator.

For inversion choose one fixed vertex \(u\) at 0 and fix another
at a unit vector. At every integrated position use the genuine
change of variables \(x\mapsto x/|x|^2\) in integer dimension
5. Its absolute Jacobian is \(|x|^{-2d}\), and
\(|x'-y'|=|x-y|/(|x||y|)\) under simultaneous inversion.
In the resulting finite graph the edge from the new position of
old infinity (with label \(u\)) to \(i\) carries the deficit
\(\delta_i=d-\sum_{e\ni i}\beta_e\). Edges not meeting \(u\)
are unchanged. The weight on the fixed unit edge can also be
set to this deficit, as it contributes the factor one. The
total weight is unchanged since \(\sum\delta_i=d\).
This is an exact change of variables away from null sets,
not a dimensional continuation or a boundary integration by
parts. The new integrands are positive; in row 1 the only
negative weight is a squared-distance numerator.

## Perimeter moments

Use fixed terminals \(0,e,x\), distances \(1,u,v\), perimeter
\(S=1+u+v\), normalized sides \(X=2u/S,\ Y=2v/S,\ Z=2/S\),
and \(P=(1-X)(1-Y)(1-Z)\). Write \(J_{abc}\) for the moment
with integrand \(P/(X^aY^bZ^c)\) on the perimeter triangle,
with measure \(dX\,dY\). At \(q=5/2\), for a side monomial
\(u^p v^r S^t\), the angular factor including the fixed
normalization in (1) is \(2^{t+4}/[\sqrt\pi\,\Gamma(5/2)]\),
and the normalized side powers are
\(p+1,r+1,-p-r-t-9\).
The necessary values from [the elementary integrations](README.md#3-independent-elementary-evaluation-of-the-low-pole-values)
and [the uniqueness addendum](spoke.md) are
\[
J_{113}=\tfrac34-\tfrac38\zeta(2),\quad
J_{221}=\tfrac12-\tfrac14\zeta(2),\quad
J_{213}=-\tfrac18+\tfrac3{16}\zeta(2).
\]
The one additional moment is
\(J_{112}=-2+5\zeta(2)/4\). In fact expanding \(P\) and using
\(\int 1/(XYZ)=3\zeta(2)/2\) gives
\(J_{111}=5/2-3\zeta(2)/2\). To compute \(J_{012}\), fix
\(Z=w\), integrate \(Y\) from \(1-w\) to 1, and set \(x=1-w\).
The reduced integral is
\(\int_0^1 [x/(1-x)-x/2+x^2\log x/(1-x)^2]dx=2\zeta(2)-13/4\).
For example subtract the derivative of \(x^2\log x/(1-x)\);
its endpoint contribution is \(-1\).
Then \(2J_{112}=2J_{012}+J_{111}\) by \(X+Y+Z=2\).

## Four direct evaluations

**Row 1.** The deficits are \((-1,1,1,2,2)\). Invert at
vertex 3; the two independent integration vertices have star
powers \((1,1,2)\) and \((3/2,3/2,3/2)\) to terminals \(1,2,4\),
and are coupled only by \(|z-w|^2\). The terminal powers in the
order \((12,14,24)\) are \((3/2,1/2,1/2)\), with edge 12 fixed
at unit length. The ratio of the original gamma product to
the transformed product **over the positive edges only** is
\(\pi^2/2\). Never use \(\Gamma(-1)\).

For physical terminal vectors \(0,e,x\) with \(|e|=1\),
remove the star prefactors \(\pi^{3/2}\) and \(\pi\).
Both zero moments then equal \(T=1/(uvS)\). The squared-distance
moments to the three terminals are respectively
\[
Z=(1/(2v),\,1/(2u),\,1/S),\qquad
W=(1/(vS),\,1/(uS),\,1/S).
\]
They follow by lowering one star position power by one, using
the bubble when a power becomes zero, and keeping the original
gamma normalization. The needed individual moments converge
because each star weight sum exceeds \(q+1\); the singularities
at fixed terminals also remain integrable. First moments lie in
the plane of the terminal triangle by rotations/reflection, so
their two scalar products with \(e,x\) are
\[
(Z_0+T-Z_1,\ Z_0+u^2T-Z_2)/2
\]
and the same with \(W\). Contract them with the inverse Gram
matrix of \(e,x\), whose off-diagonal entry is
\((u^2-v^2+1)/2\). The squared-distance combination
\(T(Z_0+W_0)-2\langle z\rangle\cdot\langle w\rangle\),
with the indicated integrated first moments, simplifies
identically to \((S+2)/(uvS^3)\). The two direct nonunit
terminal edges contribute \(1/(uv)\). With the direct gamma product
\(\pi^{3/2}/2\), the positive-edge gamma ratio, and the angular factor, the integral is therefore
\((4\pi^5/3)(J_{113}+J_{112})\). This yields row 1.

**Row 2.** The deficits are \((0,0,1,2,2)\). Invert at
vertex 2. The new vertex is bivalent with weights 2 and 2 to
vertices 3 and 4; its 5d position bubble is \(\pi^{3/2}/2\)
and adds \(3/2\) to their connecting edge, making that weight 2.
The gamma ratio, including this bubble, is \(\pi^4/8\) relative
to the resulting \(K_4\) normalized position integral.
Use star vertex 0 and terminals \(1,3,4\). Their position
powers are the star \((3/2,3/2,1/2)\) and direct
\((1/2,3/2,2)\). The residual Laurent monomial is
\(u^{-3}v^{-4}S^{-1}\), so the perimeter moment is
\(J_{231}=J_{213}\), with the exponent of \(Z\) equal to \(-1\).
The \(K_4\) value is \((32\pi/3)J_{213}\), giving
\((4\pi^5/3)J_{213}\) for the original period.

**Rows 3 and 4.** The deficits are \((0,1,1,1,2)\) and
\((0,1,1,2,1)\), respectively. Invert about the deficit-two
vertex, and take the other nonzero-deficit vertices as the
three terminals. The independent stars have powers
\((1,1,1)\) and \((3/2,3/2,3/2)\) in row 3, or
\((1,1,1)\) and \((3/2,3/2,1/2)\) in row 4 (the terminals
in the latter case are \(1,2,4\)). The direct weights are
\((3/2,1/2,1/2)\) and \((1/2,3/2,3/2)\).
The positive-edge gamma ratio to the original graph is
\(\pi^2/2\) in both cases. The residual side monomials are
\(u^{-2}v^{-2}S^{-2}\) and \(u^{-3}v^{-3}S^{-2}\);
including angular and gamma constants gives
\((4\pi^5/3)J_{113}\) and \((4\pi^5/3)J_{221}\), respectively.

## Fifth orbit and replay

The fifth row is **not** a fifth direct position integral. It follows
from the independently evaluated [global boundary relation](boundary.md)
with upper sum \(4\pi^7/3\), and the marked-cotree multiplicities
\((9,18,18,24,6)\). Subtracting the first four rows leaves the fifth.
The weighted rational row sum is \((0,4/3)\).

Run `python3 explore/circuit-general/k5-minus-edge-half/k5_complete.py`.
The replay checks the Gaussian-normalization gamma ratios, the
polynomial distance numerator algebra, orthant-subset convergence
and all orbit counts, and uses the repository's independent
three-point moment reducer for the elementary moments. This
validates the scalar lattice, not the span of a specified
physical numerator family.
