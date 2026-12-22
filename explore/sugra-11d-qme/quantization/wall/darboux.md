# Straightening a common current

At determinant order seven let an integrated scalar operation have $s$ symmetric closed two-form arguments and $q-2s$ other scalar arguments. Count a two-form as two derivatives, so the total weight is $35$. Assume invariance under simultaneous divergence-free transport, with Lie derivative on the forms. The operation vanishes in all of the following cases, without any permutation hypothesis on the extra scalars.

| Currents $s$ | Total scalar count $q$ | Number of extra scalars |
|---:|---:|---:|
| 5 | 18 or 19 | 8 or 9 |
| 6 | 18 or 19 | 6 or 7 |
| 7 | 18 or 19 | 4 or 5 |

The form inputs may first be given as labelled pairs of scalar functions, each evaluated through $df\wedge dg$. Here $d$ denotes the holomorphic exterior derivative. Such wedges span the closed two-forms on formal jets by the Poincaré lemma, since a potential is a sum of coefficients times coordinate differentials. Transport commutes with this substitution. Polarization thus gives the identity for arbitrary closed forms. Set the forms equal to one $D$.

Integrate by parts off one extra scalar. As in the [quadratic shear test](straighten.md), its coefficient is now a pointwise natural scalar operation. On the dense locus where $D$ has rank four, it admits a volume-preserving Darboux chart. Indeed define the kernel vector by contracting the volume with it to give $D\wedge D/2$. Its flow preserves $D$ by closedness. Straighten this nonzero vector to $\partial_z$. Then $D$ is the pullback of a symplectic form on four transverse coordinates. Darboux coordinates $x_1,\ldots,x_4$ there give
$$
 D=dx_1\wedge dx_2+dx_3\wedge dx_4,\qquad
 \Omega=dx_1\wedge dx_2\wedge dx_3\wedge dx_4\wedge dz.
$$
Polynomial dependence on finitely many jets makes this restriction sufficient.

All derivatives on $D$ now vanish. There remain $35-2s$ derivatives on $m=q-2s-1$ scalar slots. Evaluate these on exponentials with horizontal momenta $u_i$ and vertical momenta $v_i$. Under $(x,z)\mapsto(tx,t^{-4}z)$, each constant form contributes $t^2$. Hence a monomial of vertical degree $k$ has total exponent $35-5k$, and $k=7$.

Allow every constant horizontal two-form by linear pullback, compensating the determinant on the vertical line. The polynomial dependence on that form lies in the symmetric $s$th power of the exterior square. Its shapes have paired rows $(s-j,s-j,j,j)$ for $0\le j\le\lfloor s/2\rfloor$, by the even-column decomposition. The horizontal scalar shapes are their complements in the rectangle $(7,7,7,7)$ by determinant covariance, namely
$$
 (7-j,7-j,7-s+j,7-s+j).
$$
The shears $z\mapsto z+h(x)$ fix every constant horizontal form. Their linear and quadratic equations impose the [two-column inequality](straighten.md#linear-and-quadratic-shears). But the minimum sum of the two column heights, attained for $j=0$, is respectively $8,6,4$ at $s=5,6,7$. The available slot dimension $m-1=q-2s-2$ is at most $7,5,3$. This proves vanishing after Euler variation, hence in the integrated symbol.
