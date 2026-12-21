# Sharper same-owner whole spectral tail, all k≥32

This replaces the previous .000580 absolute full spectral tail of the actual E=1344344331 minus A=2244343341 physical comparison in W/120 units by .0000782. Same included/omitted mode ownership; no support trimming, orthant-ramp assumption, or use of asymptotic sign. It does not change the finite prefix or establish a sign.

In the true normal chart rooted at x use P=h_xy,Q=h_xu,D=h_yu,L=P+Q+D. For the exact reflected score U=cosh(3Y/2)−cosh X cosh Y, one has |Y|≤D, |X|≤(P+Q)/2 and D≤L/2. Both positive quantities compared after subtracting one have exponential argument at most
 E=(P+Q)/2+D :
3|Y|/2≤3D/2≤E, and |X±Y|≤E. Their Taylor quadratic bounds are respectively (9/8)D²e^E and (X²+Y²)e^E/2. The second coefficient is at most 5L²/32, since the convex quadratic (L−D)²/8+D²/2 on [0,L/2] maximizes at an endpoint. The first is at most 9L²/32. Thus |U|≤(9/32)L²e^E.

The actual mode exterior is exp[−kL−P−Q−D/2]. Rooted profile ratio and simultaneous normal Jacobians together cost at most exp[(9/2)(P+Q)]. Multiplying with the score exponential gives exactly the improved upper envelope exp[−(k−4)L−(7/2)D]. The crucial beta bound is
 J_k(e^(−2D)) ≤ 2/[(2k+1)(2k+3)] + D/(2k+1).
The first is its exact collision value. The second follows using sqrt(v(v+(1−m)w²))≤v+(1−m)w²/2 with (1−m)/2≤D, then dropping the extra w² advantage. Retain Dbeta dependence: D exp(−7D/2)≤(L/2)/(1+7L/4), by e^(−x)≤1/(1+x) and monotonic x/(1+x). On L≥0 bound (1+7L/4)^(-1) by 1−7L/4+(7L/4)², the exact even geometric truncation.

Use the previously verified true-radial convex change r³dr≤L³dL and the same exact normalized tangent direction area/root-star prefactor 8√π/15. Its radial L² moments in this normalization are 20/b^6 and 120/b^7 for the constant and L parts respectively, where b=k−4. The successive extra L moments relative to the latter multiply by 7/b and 56/b². Thus the per-mode bound before multiplying (k+1)^5 and dividing by 120 is
 (9/32)(8√π/15)
 · [40/((2k+1)(2k+3)b⁶)
   +60/((2k+1)b⁷)·(1−(7·7/4)/b+56(7/4)²/b²)].
For the broad remainder k≥M, drop the e^(−7D/2) saving but keep D≤L/2, bound the two beta coefficients by 1/(2b²), L/(4b), and obtain 6√π b^(−8). Using (k+1)/b≤(M+1)/(M−4), the convex midpoint bound for Σ_(k≥M)b^(−3) gives the regular-unit error √π/40 ·[(M+1)/(M−4)]⁵/(M−9/2)². Exact Fraction summation for k=32,...,255 plus this remainder at M=256, and √π<1773/1000, proves .0000782. All widths, root centers and angular directions remain covered.

Independent normalization check: in the flat tangent chart use baseline length d=D and elliptical coordinates for the third site, as in the independent collision-slope note. The angular integration gives (π²/2) d³(2 cosh² μ−1) dd dμ, with L_tan=d(1+cosh μ). Hence ∫exp(−L_tan)=3π²∫₀∞ (2cosh² μ−1)/(1+cosh μ)^4 dμ. Substituting z=tanh(μ/2) gives the final integral (1/8)∫₀¹(1+5z²−5z⁴−z⁶)dz=4/21. The exact tangent radial direction area is therefore (4π²/7)/Γ(4)=2π²/21. Multiplying with 128√π times the exact root star 7/(960π²) gives 4√π/45. After radial integration Γ(6)=120 and Γ(7)=720 this agrees with the stated 8√π/15 × (20,120) convention.

Run `python3 replay.py` for the exact rational sum and remainder.
