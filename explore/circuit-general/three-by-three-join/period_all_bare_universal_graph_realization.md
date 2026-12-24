# Every bare Bloch–Wigner universal moment is a finite sum of actual scalar graph periods

For integer \(q\ge2\), let \(H_q(u,v,w)\) be the convergent position-space triangle with measure \(d^{2q}x/\pi^q\), powers \(u,v,w\) at the three hubs, and fixed hub geometry. The standard two-simplex formula immediately gives
\[
 u H_q(u+1,v,w)+v H_q(u,v+1,w)+w H_q(u,v,w+1)=H_{q-1}(u,v,w).
\]
Indeed all four Feynman-parameter integrals have denominator exponent \(u+v+w-q+1\); after multiplying by \(u,v,w\) respectively the Gamma prefactors agree and the three numerators differ by the factors \(\lambda_0,\lambda_1,\lambda_2\). Their sum is one. On the domain used below all integrals converge. Iterating from \(H_2(1,1,1)=F/s=:T\) gives
\[
 T=(q-2)!\sum_{a+b+c=q-2}H_q(1+a,1+b,1+c).
\]
The iteration coefficient is the number \((q-2)!/(a!b!c!)\) of orderings times the product \((1)_a(1)_b(1)_c=a!b!c!\) of successive raised exponents.

Take actual bare \(K_{3,2q}\). Independently at each of its \(2q\) labelled leaves choose one position-power triple \(\beta=(1+a,1+b,1+c)\) as above, and use scalar powers \(\alpha_e=q-\beta_e\). All choices are strict. Indeed \(\sum_e\beta_e=(q+1)2q=q(2q+2)\); for an induced proper subset with \(\ell\) leaves and \(h\) hubs, \(h=1\) gives weight at most \((q-1)\ell<q\ell\) if nontrivial, \(h=2\) gives at most \(q\ell<q(\ell+1)\), and \(h=3\) gives \((q+1)\ell<q(\ell+2)\) for \(\ell<2q\). Cases with no cross-edges are immediate. All \(\alpha_e,\beta_e\) lie in \(1,\ldots,q-1\).

For each assignment, let \(I_q(\alpha)\) be the positive cotree period with the repository normalization \(\frac{\prod_e\Gamma(\beta_e)}{\Gamma(q)}\) times the anchored position integral. Passing from the final \(2q\)-dimensional position integral to the plane supplies \((-1)^{q-1}\Gamma(q)s^{2q-2}/(2q-2)!\). Hence, on summing all labels, the factors \(\Gamma(\beta_e)\) are canceled by the imposed reciprocal weights and each triangle sum becomes \(T/(q-2)!\). With the usual definition \(\mathcal B_{a,0,0}=-\tfrac12\int F^{2a+2}s^{-2}d^2z/\pi\), this proves the exact all-\(q\) graph identity
\[
 \boxed{\displaystyle
 \mathcal B_{q-1,0,0}
 =(-1)^q\,\frac{(2q-2)!}{2}\,[(q-2)!]^{2q}
   \sum_{\text{labelled assignments on }K_{3,2q}}
       \frac{I_q(\alpha)}{\prod_e\Gamma(\beta_e)}.}
\]
The sum is finite, with no numerical independence premise and no ordinary residue to evaluate to obtain the identity. It also gives a positivity/arithmetic-sign check: the sum consists of strictly positive scalar periods.

For \(q=2\), this is exactly the bare \(K_{3,4}\) period \(P_{6,4}\). For \(q=3\), each \(\Gamma(\beta)=1\), so \(\mathcal B_{2,0,0}=-12\) times the sum of all \(3^6\) labelled bare \(K_{3,6}\) assignments. Grouping by the seven orbit types in the complete catalogue gives weights \((-36,-432,-1080,-1080,-720,-4320,-1080)\), independently matching exact seven-row inversion. For \(q=4\) it gives \(\mathcal B_{3,0,0}=92160\) times the Gamma-reciprocal weighted sum of all \(6^8\) labelled bare \(K_{3,8}\) assignments. This does not evaluate that unresolved weight-sixteen value in an ordinary basis. Similar rational graph sums exist for every later bare moment.

## Analytic generator for the logged universal moments

Fix two hubs \(0,1\) at unit distance. In the preceding sum of anchored **position** integrals (without the Gamma conversion) multiply the final separated triangle product by \(A^{-\delta}B^{-\eta}\), where \(A=|z|^2,B=|1-z|^2\) and \(\delta,\eta\) are small complex parameters. If desired as a homogeneous anchored expression, these are analytic hub powers on the two moving edges, with compensating \(-\delta-\eta\) on the fixed unit edge, whose length factor is identically one. This is not an assertion that nonzero signed exponents define ordinary positive integer scalar diagrams. The plane representation and triangle sum show uniform absolute convergence for small real parts of \(\delta,\eta\) in a neighborhood of zero: the same Bloch–Wigner powers dominate all generic real-axis, finite-hub and infinite tails even after arbitrarily many logarithmic derivatives. The finite summands are dominated by the same summed integral at absolute parameter bounds since the triangle factors are positive. Let \(J_q(\delta,\eta)\) be this finite sum. Then
\[
 \mathcal B_{q-1,i,j}
 =(-1)^q \,\frac{(2q-2)![(q-2)!]^{2q}}{2\Gamma(q)}
   \left[I_2(-\partial_\delta,-\partial_\eta)^i
         I_3(-\partial_\delta,-\partial_\eta)^j
         J_q(\delta,\eta)\right]_{\delta=\eta=0}.
\]
Thus the logarithmic quantities are explicit parametric Taylor coefficients of one family of anchored position periods. Unlike the bare identity this derivative statement alone does not isolate logged constants as rational sums of integer scalar graphs; exact separate finite graph reconstructions established for some lower logged moments remain additional results.


## Orbit compression and multinomial interpretation

The exact grouping replay `period_all_bare_universal_graph_orbits.py` gives 1, 7, and 242 hub/leaf orbit representatives at \(q=2,3,4\), respectively (label counts \(1,729,1679616\)). For \(q=4\) the two leaf types \((3,1,1)\) and \((2,2,1)\) each form a 3-element hub orbit. Burnside gives \(\frac16(1287+3\cdot55+2\cdot0)=242\), using two fixed labels and two transpositions for each hub transposition, and two 3-cycles for each hub 3-cycle. The sorted exact grouped-coefficient transcript SHA-256 is `c3054f294402503888fee76672167c0049b3118e4ab945eb0e1033eb3e258dfb` (as printed by the companion replay). Each orbit coefficient is determined by its leaf-multinomial factor, orbit size and \(\Gamma(3)=2\) for each leaf of type \((3,1,1)\).

Equivalently choose independently at each leaf \((a,b,c)\) from the equal-probability multinomial law of \(q-2\) trials. The reciprocal Gamma weights sum to \(3^{q-2}/(q-2)!\) at each leaf. The boxed identity is equivalently
\[
 \mathcal B_{q-1,0,0}=(-1)^q\,\frac{(2q-2)!}{2}\,3^{\,2q(q-2)}
 \mathbb E\big[I_q(\alpha)\big]
\]
for the resulting actual graph scalar periods. This isolates each bare universal moment by a positive average followed by one known sign and normalization, with no per-graph residue reduction required to obtain the identity.
