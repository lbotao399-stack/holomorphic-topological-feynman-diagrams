# First two logarithms of the protected fixed-source A7 ray

Let v=1/θ and F(v)=θ^(5/2)A7(θ). With y_j=(1+x_j)^(-1), define N(v,y)=v^6 U(x,1/v)∏y_j^6, a(v,y)=v a_raw(x,1/v)∏y_j, and d analogously. Then F(v)=-720·10^28 ∫_[0,1]^4 N/(a^(3/2)d^7) ∏sqrt(y_j) dy. Exact signed-layer transport checks the known canonical affine JSON SHA and compressed/decompressed private layer hashes; no path is hardcoded. The replayers accept AFFINE_JSON LAYER_MANIFEST_JSON and the exact U layer packet on stdin. The exact authenticated layer stream is supplied locally; it is not contained in this package.

The exact corner orders in N are at least three jointly in v,y (layer i active reverse orders 0,0,0,0,1,2,3). Write homogeneous parts N3,N4, a=a_*+a_lin+O((v+r)^2), d=D1+D2+O((v+r)^3) with r=Σy and D1=b0 v+Σb_j y_j. All b and a_* are strictly positive. The one missing d1 determinant vertex is the simultaneous y=0 vertex; no other boundary is singular. In a small fixed radial simplex r≤δ, the integrand before ∏sqrt(y) has homogeneous pieces
G3=a_*^(-3/2) N3 / D1^7,
G4=a_*^(-3/2)[(N4−(3/2)a_lin N3/a_*)/D1^7−7N3 D2/D1^8].
The remaining rational function is O((v+r)^(-2)), and its v derivatives j≤3 are O((v+r)^(-2-j)). This follows by expansion of positive denominators with a uniformly bounded-away-from-zero a and d,D1 comparable to v+r; derivatives lower degree by at most one. The third derivative becomes integrably bounded with radial weights of order r^5. The complement r≥δ is analytic near v=0. Therefore the integrated error contributes an ordinary quadratic Taylor polynomial plus O(v³).

Write y=rs, s in the unit simplex. The density from a homogeneous part generates r^(n−1)H(v/r,s), n=2 for G3 and n=3 for G4, since the product square-root weights and Jacobian provide r^5. Set r=v u. The integral on 0<u<1 is finite and O(v^n); for large u the uniformly convergent Taylor series in 1/u gives powers u^(n−1−j). Integration up to δ/v supplies v^n log(1/v) exactly for j=n. For G3 retain j≤3 (so the j=3 term is an ordinary v³ contribution); for G4 retain j≤3. Integrating the remaining large-u terms shows that no extra logarithm appears through order three. Hence F(v)=F0+vF1+L2 v²log(1/v)+C2 v²+L3 v³log(1/v)+O(v³). There is no v³log² term.

For a monomial c v^m y^e over D1^p in one of the above homogeneous pieces, take j=n−m≥0. Log angular integration is
c(-1)^j binom(p+j−1,j)b0^j × Γ(3/2)^4 / Γ(p+j) × ∏[(3/2)_{e_i} b_i^(-3/2−e_i)].
Here p+j=Σ(3/2+e_i), by homogeneous degree, so this is the exact simplex Dirichlet identity (derive by integrating a product Gamma density after separating common scale). The common positive factor before the overall −720·10^28 is π²/(16 a_*^(3/2)∏b_i^(3/2)); the rest is rational. In the second checker, N4 includes contributions from expanding (1−y)^active_power on the degree-three terms, not just bare reverse order four. The a and d terms use exact finite differences of multilinear vertex values, including the mixed v y contribution to D2.

Exact checker receipts:
- first log: [check-first-log.py](check-first-log.py), SHA e4d5ebc014d9f55a6bc6b7cb260452d4fba63059c044936896b313922478c09f; 502840 < L2/π² < 502841.
- second log: [check-second-log.py](check-second-log.py), SHA 19a9f54f47dae4ddce534ea33dac1d3dca87d13e4e5c6c9ad30350a0a1dcf95a; 1742006326 < −L3/π² < 1742006327.
Signs are exact rational checks, magnitudes compared by squaring positive quantities. Both logs are for the single protected (6,7) ray and this fixed source; they do not establish the full mid-band sign.
The checkers explicitly start every rising-factorial product with a `Fraction(1)`; this also keeps the empty product and every ensuing division exact. Both strict inequalities were replayed with these fully rational files.

For the all-order result see [the convergent logarithmic germ](CONVERGENT_LOG_GERM.md) and [the certified log-coefficient Taylor bound](LOG_COEFFICIENT_RADIUS.md).
