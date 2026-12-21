# Cold overlap audit and a cubic obstruction for the current cutoff architecture

Physical projected mode-zero moving contribution to fixed K5 label
2244343341, with ordinary xy/xu and half yu. This gives a bounded
complexity statement for the specified local product architecture,
not a lower bound on all possible algorithms or a new numerical endpoint.

## Nearest-pair overlap and exact radial comparison

On an accepted/rejected terminal product box the leaf-area proof
bounds its count by a constant times the integral of the positive
inverse-square three-site density. Partition by one designated nearest
pair, breaking ties by a fixed ordering. This is a measurable partition;
for an upper one may sum over the three designations even if ties
are retained more than once. Suppose xy is the designated pair, with
\(r=d(x,y)<1/2\). Then both incident minima at x,y are \(r\).
Also \(b(R_y)/b(R_x)\) lies between \(e^{-\beta/2}\) and
\(e^{\beta/2}\), since the height logarithm is 1-Lipschitz.
Thus their inverse-square factors jointly cost at most
\(e^\beta \max(b(R_x),r)^{-4}\).

For the third site \(u\), put \(t=\min(d(x,u),d(y,u))\ge r\).
Partition the part \(t<1\) by the nearer of x,y, taking either
tie convention. Enlarge each half to the full polar annulus
\(r\le t<1\) about its chosen center only *after* that partition.
With the positive floor dropped from the integrand, the third
site integral is bounded by
\[
 \mathcal A + 4\pi\int_r^1 \frac{\sinh t}{t^2}\,dt
 \le \mathcal A+ 4\pi\sinh(1)\log(1/r),
\]
where \(\mathcal A\) is truncated hyperbolic disk area. The two
polar annuli may overlap after enlargement, but there are exactly
two positive upper terms on a disjoint original partition. Triple
near-collision is therefore included in the log term, not counted
as a new inverse power. The final pair radial integral may be
sent to upper radius 1 using \(\sinh r\le r\sinh1\), and computed
with \(b=b(R_x)\le1/4\):
\[
 \int_0^1 \frac{r\,dr}{\max(b,r)^4}=b^{-2}-\tfrac12,\qquad
 \int_0^1 \frac{r\log(1/r)\,dr}{\max(b,r)^4}
   =b^{-2}\log(1/b)+\tfrac14 .
\]
These are exact, by splitting at \(b\); the \(b^{-2}/4\) matching
terms for the logarithm cancel. This supplies the earlier count
with no hidden overlap or shifted logarithmic power. The actual
remaining shell integral also has the exact expression for
\(p=1-2\beta>0\):
\[
 \int b(R_x)^{-2}\,dA_x
 = 2\pi a^{-2}\epsilon^{-1}\frac{1-\epsilon^p}{p},
\]
over \(\epsilon\le R_x\le1\).
Bounding \(\log(1/b)\) by its actual simple height supremum then
reproduces the displayed asynchronous \(O(\tau^{-3})\) count.

## Why cubic is unavoidable for this local product architecture

First, a positive lower on the *actual* spare tail is easy and avoids
equating a coarse upper charge with a necessary cutoff. Let \(R=R_u\)
and restrict \(0<R<\epsilon\le1/2\), with \(|\theta_u-\pi|\le R\).
For the two retained sites restrict \(|p_x|,|p_y|\le1/2\) in
projected Cartesian coordinates. The original physical measures in
hyperbolic variables are \((2/\pi)P_0^{a_i}P_3^{b_i}P_5dA\)
with exponent triples x=(3/2,1/2,1), y=(3/2,1,1),
u=(1/2,2,1). For each retained site \(R_i>1/2\) and every
Poisson kernel \(P_a\ge R_i/4>1/8\); the retained disk has
hyperbolic area \(2\pi(2/\sqrt3-1)>\pi/4\).
Hence the two retained masses together are at least
\((1/4)8^{-13/2}>2^{-22}\).

At the spare's selected ideal-3 sector,
\(1-\sqrt{1-R^2}\cos(\theta_u-\pi)\le(3/2)R^2\), so
\(P_3(u)\ge1/(3R)\); the remaining kernels are at least \(R/4\).
Its original measure on the angular strip is therefore at least
\((18\pi)^{-1}R^{-3/2}\,dR\).
Unlike using the balanced upper measure as a proxy, the full
original distance power supplies the compensating positive lower:
\[
 e^{-h_{xy}}\ge1/3,\qquad
 e^{-h_{xu}-h_{yu}/2}\ge(R/(2\sqrt3))^{3/2}.
\]
For the first use \(h_{xy}\le2\operatorname{arctanh}(1/2)=\log3\).
For the other two, \(\cosh h_{iu}\le e^{\rho_i}/R\le\sqrt3/R\),
and \(e^{-h}\ge1/(2\cosh h)\). The physical \(J_0\) is at least
\(2/3\), e.g. from its convergent nonpositive coefficients after
the constant term and exact endpoint \(J_0(1)=2/3\).
Putting the prefactor \(128\sqrt\pi\) back gives the simple fully
strict lower
\[
 \boxed{\text{actual moving mode-zero mass on }R_u<\epsilon
             \ \ge\ 2^{-27}\epsilon,\qquad 0<\epsilon\le1/2.}
\]
The dyadic constant follows by separately using prefactor \(128\),
retained mass \(2^{-22}\), retained-edge factor \(1/4\), \(J_0\ge1/2\),
spare damping constant \(1/8\), and strip coefficient \(1/64\).
No asymptotic matching is needed.

Thus a method that **omits** the entire common-height exterior
and charges it by an upper of total size at most tolerance
\(\tau\) must pick \(\epsilon=O(\tau)\). It cannot pick a larger
floor just by improving the upper of this positive omitted mass.
This necessity does not apply if the method supplies a directed
approximation of that mass with smaller *width* than the mass.

For that height-floor strategy the truncated disk area is
\(\mathcal A=2\pi(\epsilon^{-1}-1)\). For any fixed separation
threshold \(D>0\) the volume in the triple disk with at least
one pair distance \(\le D\) is at most
\(3\mathcal A^2\,2\pi(\cosh D-1)\). The remaining volume is
\(\Omega(\mathcal A^3)\). Take \(D\) bigger than the largest
normalized rejection threshold in the stated local architecture,
so none of this far set is charged as collision. Every accepted
product box has intrinsic volume bounded by an absolute constant,
as each site box has intrinsic diameter bounded by an absolute
constant. Consequently any such covering by separately visited
accepted product cells requires \(\Omega(\mathcal A^3)\) cells,
even disregarding chart seams, witness multiplicity and rounding.
With the mandatory common floor this gives \(\Omega(\tau^{-3})\).
Together with the asynchronous upper, this explains the optimal
cell exponent *inside this particular architecture*.
It does not rule out different height floors per site, an
analytically integrated positive tail (rather than omitting it),
or batching factored far kernels without separately visiting
product cells. These are concrete directions for improving on
the cubic exponent, not optional modifications within its proof.
