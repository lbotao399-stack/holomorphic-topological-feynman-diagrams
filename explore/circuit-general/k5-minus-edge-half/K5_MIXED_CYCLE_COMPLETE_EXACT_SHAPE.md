# A complete mixed-cycle K5 Schwinger scalar reduction

At \(q=5/2\), use doubled Schwinger exponents \(2\alpha=4222343343\) in lexicographic edge order \(01,02,03,04,12,13,14,23,24,34\). The four noninteger edges all have \(\alpha=3/2\) and form the four-cycle \(1-2-3-4-1\); the other powers are 1 or 2. This is the smallest odd pole permitting a nonzero parity-preserving fractional cycle on the half-step lattice: at N=3, strict individual powers force α to be either 1/2 or 1, and the total 9 forces exactly two half-integer powers. A fractional degree-even pattern with positive even edge count needs at least four edges. The result here is the entire original period, not a statement inferred from an elliptic or rational scale fiber.

The deficits are \((0,2,1,1,1)\). Since all α are positive and less than q, all triangles have sum at least 3, and every K4 has sum \(2N-d_i\ge8>3q\), every proper Schwinger cut is strict by the component-completion criterion. The total is \(3N=15\). The conformal inversion and position normalization apply to the mixed exponents without a parity assumption because both depend only on absolute scalar convergence and the balanced sum.

Send old vertex 1 to infinity, leave terminals 2,3,4, and integrate old vertex 0 and old infinity O. The link between the two moving points has power zero. Their ordinary position stars have, respectively, three exponents 3/2 and three exponents 1. The three terminal edges in order 23,24,34 have reciprocal powers β=(1,1/2,1). With ordinary terminal distances \(a,b,c\) and perimeter \(P=a+b+c\), the normalized moving star at 0 is \(8/(\sqrt\pi\,abcP)\), and the O star is \(\pi^{3/2}/P\). Both follow by inserting the three half-odd Bessel orders into the direct triple-\(K\) formula (the absolute orders are all 1/2, for each star). Including the terminal edges, the inverse ordinary-distance exponents are (3,2,3) and the additional perimeter power is 2. The original Schwinger-to-position normalization factor \(\prod_e\Gamma(\beta_e)/\Gamma(5/2)=\pi^{5/2}/6\), since three β are 1/2, three are 3/2, and four are 1. The terminal polar factor is \(4/\sqrt\pi\) in the shape variables after including \(P^{-2}\). Thus the projective scalar is \((16/3)\pi^3 J\), with
\[
 J=\int_{\substack{u+v+w=2\\0<u,v,w<1}}
       \frac{(1-u)(1-v)(1-w)}{u^2v^2w}\,du\,dv .
\]

To evaluate the entire remaining domain, put \(w=s,\ u=1-x,\ v=1-s+x\), \(0<x<s<1\), and \(\ell=\log(1-s)\). The x integral of \(x(s-x)/(u^2v^2)\) follows by writing \(x(s-x)=uv-(1-s)\). The needed integrals are
\[
 \int_0^s\frac{dx}{uv}=\frac{-2\ell}{2-s},\qquad
 \int_0^s\frac{dx}{u^2v^2}
     =\frac{2s/(1-s)-4\ell/(2-s)}{(2-s)^2}.
\]
Multiplying by \((1-s)/s\), the remaining one-dimensional integrand equals
\[
 -\frac2{2-s}+\frac2{(2-s)^2}
 +\ell\left[-\frac1{2s}+\frac3{2(2-s)}-\frac3{(2-s)^2}+\frac2{(2-s)^3}\right].
\]
Each displayed term is integrable on [0,1]. The elementary rational terms integrate to \(1-2\log2\). The integrals of \(\ell/s,\ell/(2-s),\ell/(2-s)^2,\ell/(2-s)^3\) are, in order, \(-\zeta(2),-\zeta(2)/2,-\log2,-(\log2)/2-1/4\); use \(z=1-s\) and integrate the last two by parts. All \(\log2\) cancel. Hence
\[
 J=\frac12-\frac{\zeta(2)}4,\qquad
 I_{5/2}(4222343343/2)=\frac83\pi^3-\frac29\pi^5 .
\]
Here the notation in the argument means the listed ten coordinate digits divided by two individually.

Independent floating quadrature directly in the two positive shape variables \(s,t=x/s\) gives \(0.08876648356884932\) with 256 Gauss–Legendre nodes per axis, at absolute discrepancy \(2.81\times10^{-10}\), decreasing at orders 32,64,128,256. The exact result is the elementary integral above, not a numerical recognition. This is a complete reduction for one balanced mixed pattern and does not prove that all mixed-index periods or any generic elliptic fiber reduce.

Separately, all 1,022 proper subsets were enumerated for strictness, and adaptive Cartesian shape integration agreed within 1.8e−14. Since π is transcendental, the nonzero π³ term also disproves extension of the [strict integer-index span](K5_ALL_ODD_POLES_SHARP_MINIMAL_WITNESSES.md) to this mixed sector unchanged.
