# Transport at a zero of the binary insertion

Consider the local two-species path calculation over the binary projective line. Use the three [orthogonal axes](tail.md#three-independent-momentum-directions) and the leading insertion
$$
                      \sum_{\substack{1\le i\le3\\\text{axes}}} F_i(z) X_i\cdot\partial_{p_i}
$$
where the sum runs over axes, the $X_i$ are exterior singleton columns, and the $p_i$ are commuting relative momenta. Take exterior first-jet words as the other open factors. The raw gauge count here is the number of letters including closed currents, before any sheaf cohomological shift. At determinant nine there is no degree-zero transport invariant on the resulting passive coefficient with raw gauge count eighteen or nineteen and **any** separated current layer. This includes the torsion at the roots.

## Local calculation

For each axis the sum of its momentum and singleton degrees is conserved. On any open set where $F_i$ is a unit, the reverse contraction $p_i\cdot\partial_{X_i}$ divided by $F_i$ and by that sum contracts every positive degree on the axis. Any two quadratics have no common zero. At a root of $F_i$ only that axis can survive, and the quadratic has a simple zero. After removing its unit write the local differential as $t\delta$, with $t$ a local parameter and $\delta=X_i\cdot\partial_{p_i}$.

In positive total degree the unscaled complex is split exact by the same reverse operation. The local modules are free over the parameter ring, so the cohomology is
$$
                \ker(t\delta)/\operatorname{im}(t\delta)
                   =\operatorname{im}(\delta)/t\operatorname{im}(\delta).
$$
Thus a class with $n$ singleton entries and $\ell$ momentum entries has $n\ge1$ and is a quotient of
$$
                \Lambda^{n-1}E\otimes\operatorname{Sym}^{\ell+1}E
$$
for the five-dimensional first-derivative space $E$. Equivalently its type is $(\ell+1,1^{n-1})$ by Pieri. Hence $\ell\le8$ at determinant nine. Specializing the differential at $t=0$ first would make it zero and lose the image condition. The degree-zero summand is free with neither singleton nor momentum. These calculations are local, so any line-bundle twist can change the multiplicity space but not the spatial bounds.

## Separated transport

Let $Q$ be the raw gauge count, $s,r$ the numbers of $D,C_4$ factors, and $q_c=2s+4r$. Keep the currents as a separate tensor factor as in [the plane calculation](plane.md#separating-the-active-factors). On the torsion term use one covector for the strip of size $\ell+1$. The number of passive spatial entries outside that strip is
$$
                          Q-q_c-1 .
$$
For the free term it is $Q-q_c$, with no strip. It suffices to test the whole displayed tensor products, since the finite-dimensional linear spatial representations are completely reducible. In particular this test remains valid after taking subquotients **on the passive factors**.

If only one kind of current occurs, put $D$ in constant rank-four form or straighten the volume-dual of $C_4$ on the respective open locus. All current derivatives in these coordinates vanish. Even allowing $\ell=8$ would require $45=Q+\ell\le27$. Polynomiality gives vanishing, including the case without a current.

If $s,r>0$, take $D$ constant and choose a symplectic two-plane in the common kernel of the strip covectors. Here there is at most one such covector. Use the fixed-volume coordinates and polarize the $r$ volume-dual divergence-free vector fields as in [the stabilizer equations](plane.md#stabilizer-equations). In a monomial let $d$ count the plane momentum entries on these fields and $a$ the plane vector components. The two directions require weight eighteen. Outside the vector jets the passive entries contribute at most $Q-q_c$, the constant forms at most $2s$ and the volumes at most $2r$. Consequently
$$
                    d-a\ge18-(Q-q_c)-2s-2r
                         =18-Q+2r\ge2r-1 .
$$
On the torsion component the first inequality improves by one. Since $s\ge1$ and $Q\le19$, $1\le r\le4$. The [finite stabilizer bound](plane.md#finite-bound) is $d-a\le2r-2$ for each of these four cases. This proves vanishing before imposing any spinor projection.

## Passing to subquotients

Here the separated-layer qualification matters. Multiplication by a new singleton and the cap on open ends act trivially on every pre-existing closed current. The same holds for their commutators. A newly closed trace increases the number of closed factors and is omitted on the associated layer. The linear page and subsequent differentials constructed entirely from these open operations therefore give passive spatial subquotients tensored with the whole current factor. This argument works with the entire graded current jet module at once, keeping its grading in the convolution with the passive spatial degree.

On that layer filter by passive spatial degree as in [the current resolution](plane.md#separating-the-active-factors). Nonlinear point transport lowers this degree on the passive factors, and the full Lie derivative remains on the current factor. Thus the leading transport test is exactly the preceding one. Taking cohomology on the projective line commutes with tensoring by the fixed current factor, and ordinary spatial projections are exact. No splitting of nonlinear transport on an arbitrary quotient of current jets is asserted.
