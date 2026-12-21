# Actual six-loop affine infinity obstruction for the second-split primitive

This is a non-elementary moving-endpoint result, not a claim about the final definite period or whether classical/elliptic polylogarithms are arithmetically necessary. Use the same b=34 signed source fixture and matched outer effective triangles \(z_A=z_B=(3,5,7)\), fixing branch B's first star at \((1,2,5)\) and its second star at the complement. In A fix its third triangle split at c=3 and d=4, and let the first star be \((x,y,3)\), second star the complement. The physical first split x is closed over [0,3]. The full b-inclusive graph has its two radial scales already integrated exactly.

The analytic y dichotomy is established in second_split_elementary_dichotomy.md. The full log-weighted y expression has an elementary primitive only if its log coefficient differential's potentially nonzero affine infinity residue vanishes. This residue is proportional to the iterated x∞/y∞ Laurent residue of the pre-x complete scale signed integrand (any overall sign is irrelevant to nonvanishing).

## Exact modular calculation with two variables in one branch

Put \(w=1/x,\ z=1/y\). The star determinant factors in A are \(a=xy+3x+3y\), \(b=xy-9x-7y+47\), so \(D(w,z)=(w z)^2 ab=(1+3w+3z)(1-7w-9z+47wz)\) is a unit at both infinities. If \(\mathcal I(x,y)\) is the previous relative-scale Beta functional with fixed B and \(N=U_A^{14}\mathcal I\), the complete pre-x integrand is proportional to \(N(ab)^{25/2}dx\,dy\). The polynomial \(P(w,z)=D(w,z)^{28} N(1/w,1/z)\) is degree ≤56 in each variable by the per-leaf total degree bound. Thus the target is a nonzero algebraic constant times
\[
 [w^{26}z^{26}]P(w,z)D(w,z)^{-31/2}.
\]
This uses 57 nodes per variable (skipping the at most two vanishing w denominators on any chosen z line), with finite bivariate expansion to extract the coefficient. The actual signed residue is **936 mod 1013** in this normalization. No independent signs of partitions are used, and the known 11-node \(s\) Beta rule and exact five radial evaluations compute the full signed value at each node. This proves the rational expression is nonzero in characteristic zero. By Liouville's criterion established in the companion note, the y antiderivative of the signed x-closed physical fibre at the above fixed B shape is not elementary.

The branch-B first closed x integral is not performed in this fixture. The nonzero residue at one physical B position does imply nonzero non-elementary variation for an open set of moving B cutoffs, by differentiating the integrated residue against its upper B cutoff. It does not by itself imply that the full B closure cannot cancel; a separate shrinking-domain test addresses that below when available.

## Replay (Node.js)

Standalone [exact residue replay](verify_actual_affine_residue_1.cjs).

## Whole closed B first split: non-elementarity on positive shapes, via a controlled shrinking interval

Now replace both effective triangle totals by \((\epsilon,5,7)\), \(\epsilon>0\). Keep A's third pair (3,4), B's other first-star splits (2,5), so B first star is \((x_B,2,5)\) and second star \((\epsilon-x_B,3,2)\) with the **whole** B first split \(0\le x_B\le\epsilon\). Perform the complete A first split as well. The effective Z remains matched, so relative scales always use the validated rational Beta rule; \(\kappa_0=5+\epsilon\).

At the auxiliary boundary \(\epsilon=x_B=0\), neither B star determinant vanishes: the limiting splits are \((0,2,5)\), \((0,3,2)\), with Δ values 10 and 6, and the effective triangle retains its two edges (connected). The resulting two zero B physical times attach the two branch leaves to the same port and are a forest. Cycle Gaussian matrices have no zero mode supported on those edges. This boundary is not itself a physical positive-shape result; it is a regular limit useful for the following witness.

Let \(\rho(\epsilon,x_B)\) denote the affine A second-split infinity residue coefficient of the A log after the two complete scales and the A first split, keeping the integrand for the B first split. Suppress nonzero outer-only factors, including any chosen conversion from raw x shape coordinate to fractional shape coordinate. At the regular boundary the same exact bidegree-56 replay gives normalized \(\rho(0,0)=412\bmod1013\ne0\): use \(\Delta(z)=35,\ \kappa_0=5\), and \(D(w,z)=(1+3w+3z)(1-4w-9z+20wz)\) (this z denotes 1/y only in D). All other signed source, cycle, hafnian and radial normalization inputs are unchanged.

The residue is continuous in \((\epsilon,x_B)\) up to this boundary. To check, the normalized \(\bar a\bar b\) factors in the A double-infinity chart equal one at its origin and vary polynomially in \(\epsilon\); thus the finite coefficient extraction is continuous. The B raw times and denominators are rational analytic and finite at \((0,0)\); the positive effective triangle determinant stays nonzero. All relative-scale coefficients use the same exact Betas and a nonzero analytic normalization. Thus
\[
 \int_0^\epsilon \rho(\epsilon,x_B)\,dx_B
    = \epsilon\{\rho(0,0)+o(1)\}\ne0
\]
for every sufficiently small positive \(\epsilon\). This is a genuine complete B first split, not a movable-cutoff test. The threshold is not claimed numerically. All positive-coordinate shape Jacobians that were suppressed multiply by nonzero constants at each \(\epsilon>0\).

The A log monodromy condition also holds there. For every A width \(\epsilon>0\), its normalized \(K=u b_e+v a_e\) is a quadratic with negative leading coefficient and positive constant, hence two simple roots; neither can coincide with \(u=0,v=0,a_e=0,b_e=0\), as from the product relation and strict separation of the endpoint branch roots. On the cover one can flip the two endpoint square roots independently and exhibit the same log-ratio divisor. After closed B integration the log coefficient still has form rational in y over \(Z=\sqrt{uv}\), with constants enlarged by elementary B endpoint values, and finite poles only at \(u,v\). Therefore the nonzero closed affine infinity residue certifies, by the preceding Liouville theorem, **non-elementary A second-split moving-endpoint variation after both first split closures**, on an actual positive matched shape interval. The subsequent definite y integrations and final multidimensional period are not resolved.

## Boundary replay (Node.js)

Standalone [exact residue replay](verify_actual_affine_residue_2.cjs).
