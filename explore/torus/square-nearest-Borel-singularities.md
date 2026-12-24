# Exact square Borel radius and four nearest radial singularities

Use u=ρ² and the normalized ordinary formal Borel series B(v)=Σ_{N≥0}(d_N/N!)v^N for D/ρ². Its exact convergence radius is R=π/√2. At each of the four points v=R z_*, z_*^4=−1, it has the nonzero radial first-order blowup
lim_{t↑1}(1−t)B(R t z_*)=z_*³[−√2 coshπ + sinhπ(z_*−z_*³)]/4.
Thus these four points are genuine nearest singularities; this does not claim meromorphic continuation there or exclude additional points on the same boundary circle.

Proof. For each sufficiently large N choose the unique odd J and t∈{0,1,2,3} such that N=2J+1+t, and define s_J=Re[(-1−i)i^J]=(-1)^((J−1)/2). In the null expansion of the divergence proof, surviving j=J−r have r even, and the u-index needed from A(u)p(u)^j+B(u)q(u)^j is t+2r. At fixed r its leading contribution as J→∞ is A(0)(8i)^j(-4j)^(t+2r)/(t+2r)!; q and derivative-of-A terms are lower. Denote M_J=4(2J+1)!·8^J·2^(−2J−1)π^(−2J−1)s_J. The same summation method gives
d_N/[M_J(-4J)^t] → F_t = Re Σ_{r≥0} [π(1−i)]^(2r)/(t+2r)!.
In taking the real part, odd r drop (and the phase s_J has extracted the imaginary-axis sign of the pole). For domination use [(2j+1)!/(2J+t+1)!]binom(2j+l−1,l)≤binom(t+2r,l)/(t+2r)! for 0≤l≤t+2r; this is the factorial bound from the divergence proof with 2r replaced by t+2r. Analytic prefactor bounds give a uniform C^(r+t+1)/(t+2r)! majorant after Borel normalization; the lattice angular sums are bounded and tend to 4 on the shortest shell. Thus convergence holds for all four classes, and in the t=2 class it explicitly exhibits cancellation at this leading growth scale.

Putting z=π(1−i) gives F_0=−coshπ, F_1=−sinhπ/(2π), F_2=0, F_3=sinhπ/(4π³), by cosh z, sinh z/z, (cosh z−1)/z², and (sinh z−z)/z³. It follows that R^N d_N/N! = s_J K_t+o(1), with
(K_0,K_1,K_2,K_3)=(−√2 coshπ, sinhπ,0,−sinhπ).
Boundedness gives convergence inside R, while any nonzero residue class gives exact upper bound R via the root test. Since J=2h+1, the leading normalized coefficients sum to z³(K_0+K_1 z+K_2 z²+K_3 z³)/(1+z⁴); finitely many initial terms are immaterial. The o(1) coefficient error contributes o((1−t)^−1 uniformly on each boundary ray by the elementary Abel bound splitting finite prefix and uniformly small tail. On z_*^4=−1, z_*−z_*³=±√2, so its numerator is nonzero by coshπ∓sinhπ=e^∓π. This proves the claimed radial residues and genuine singularities. No Borel-Laplace or continuation theorem is asserted.
