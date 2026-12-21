# Sign-definite full DD observable localized near equal real ratio

This uses the actual named uncut compensated DD core and the exact ratio cusp, not Gaussian inversion or a new conductance cutoff. It gives one positive old-terminal profile and one sign-calibrated exterior weight, with an explicit nonzero leading sign. The physical common exterior orientation is the same as in DD_UNCUT_GAUSSIAN_WIDTH_IDENTIFIABILITY.md.

Let μ be the full named signed measure in s=(x1/x0)², and put u=log|x1/x0|=(1/2)log s. Near u=0 its even part has a density
  G_even(u)=D(0)/4−(5/48)|u|+O(u²),
where D(v)=D(0)−(5/6)v+O(v²) is the folded ratio density from the cusp and quadratic remainder notes. Indeed v=tanh(|u|/2) and dv/d|u|=(1/2)sech²(|u|/2); the even part of the signed u measure is half the folded |u| density reflected onto each side. This computation does not require differentiability of the *odd* part or the sign of D(0).

Choose any allowed radius a>0 strictly inside the exterior support range. Fix an even smooth nonnegative old marker ψ supported in [−1/4,1/4], not identically zero; fix an even nonnegative unit-mass smooth outer bump ρ on the same interval; and take d=2. For ε>0 small, choose the single old-terminal profile
  F_ε(x1)=ψ(log(|x1|/a)/ε),
which is smooth and even, nonnegative, supported in two annuli around |x1|=a, and vanishes near x1=0. Set z=log(|x0|/a), and choose the fixed effective exterior signed *measure in z* for that ε to have density
  (1/ε)[ρ(z/ε)−ρ(z/ε−d)/2−ρ(z/ε+d)/2].
Its signed total mass is zero and it is even in z. In physical x0 include the ordinary Jacobian 1/|x0| and an even split between x0 signs; it is supported away from zero. It is realized by fixed nonnegative smooth exterior profiles f0,g for each ε via g−g(A)=4A W/f0 on its three annuli with f0>0 there and a sufficiently large common nonnegative baseline. These are legitimate real profiles in the already resolved physical exterior formula, not modifications of an old Schwinger-time cutoff.

With all time integrations uncut the exact resolved observable is
  K_ε=∫ dz W_ε(z)∫ ψ((u+z)/ε) dμ_u(u).
Since W_ε and ψ are even, the inner signed measure can be replaced by its even part. Insert the density on its support u=O(ε) and scale u=εv,z=εw. The constant D(0)/4 term cancels because W_ε has zero integral. The cusp gives
  K_ε=(5/48) ε² ∫∫ ρ(w) ψ(b) (d−|b−w|)_+ db dw + O(ε³).
Indeed the central-minus-two-translates action on |b−w| is |b−w|−(|b−w+d|+|b−w−d|)/2=−(d−|b−w|)_+. The O(ε³) error follows directly from the locally bounded quadratic remainder and the compact support of the two bumps. Since |b−w|≤1/2 and d=2, the coefficient is strictly positive, at least (5/32)∫ψ. Thus a physically realizable localized near-equal-ratio observable has a rigorously fixed nonzero sign at all sufficiently small ε; neither the unknown ratio-density constant nor O(0) enters.

This uses a localized even old-terminal marker, not the original family exp[−(x1/L)^2]. The engineered exterior sign contrast is essential to cancel the unknown smooth offset D(0); no sign is claimed for the original nonnegative effective tents or an arbitrary nonnegative localized exterior weight alone. It does not claim a lower bound on conditioning of Gaussian-only reconstruction. The cusp can be accessed directly with bounded smooth physical markers rather than an exponentially small Bernstein lower bound.

If one wants a uniformly bounded family of physical exterior profiles as ε→0, simply multiply the displayed effective exterior density by ε. On these annuli |x0| stays uniformly away from zero, so the physical x0 density is now uniformly bounded; f0 can be fixed and bounded below there and a single common baseline makes every g_ε nonnegative and uniformly bounded. The same exact sign then has the asymptotic ε³ times the displayed strictly positive coefficient, with O(ε⁴) error. Thus the conclusion is not reliant on diverging physical profile amplitudes; the ε² version corresponds to unit-mass normalization of each shrinking exterior annulus.
