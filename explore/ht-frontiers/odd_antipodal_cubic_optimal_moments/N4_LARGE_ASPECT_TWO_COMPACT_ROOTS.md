# Quantified near-unit-aspect compact roots and next powers

For every fixed q with 1−2^−84≤q<1, the actual N4 two-direct-pin triangle has a unique simple first-half zero in each of the two compact intervals w=cos(2θ) in [−.952,−.930] and [.630,.660]. Both have first surviving restored power ε^(3/2). No assertion is made about other roots at these large aspects. This is a different and explicit aspect regime from the two-root census near q=0. The root in the high bracket has c=cosθ∈[√.815,√.83], beyond the small-q high bracket. The q=1 sheet sign transition is treated separately in [the unit-aspect boundary proof](N4_UNIT_ASPECT_ANTIPODAL_BOUNDARY_AND_ROOT.md).

## Boundary scalar receipts

Use the original J normalization and write F=9J₅−J₃, G=−75J₇+66J₅−3J₃. The numerical receipts divide both by common positive 2√2π. The high boundary signs and derivative are in the cited note. The low signs have exact numerators over 2^96:
- F(−.952): [−195295353023237351295104174,−58686703543084896654713277].
- F(−.930): [48091639629489918865743061,145887354273594570476365955].
The strict lower derivative numerator on the full low bracket is 5326294613938481226361106767. At s=3, L=7, the two additional beta series start in degree 5 with −7/256 (positive angular ray) and in degree 4 with −35/128 (negative angular ray). The same p recursion and tail rule apply; for the higher degree also verify the ratio bound (j/(j+1))² by multiplication once j≥6. Combining their kernels gives G angular numerator −300P₇+132D P₅−3D²P₃, denominator D^(7/2). Exact directed G upper numerators are −12451287963733129934617810179 on the full low bracket and −49550873385284127956129557531 on the full high bracket. Thus in the original normalization both bracket endpoint |F| margins exceed 2^−11; |∂_w F| exceeds 1/2 throughout both brackets with their respective directions, and G<−1 on both.

## Explicit analytic transfer to 1−q≤2^−84

For real w_*∈[−.952,.75], use centered parameter disks |w−w_*|,|q−1|≤r=2^−12 and analytic θ(w)=(1/2) arccos w. Since |θ′|≤2 there, |θ−θ_*|≤2r and |θ|<1.501. Orient X along the near-antipodal chord normal toward the third pin, Y along the chord toward the direct pin. Set
δ=θ(q−1), η=sin(δ/2), d=cos(δ/2), a=sin[θ(q+3)/2], b=cos[θ(q+3)/2].
The endpoints of the chosen chord are (η,±d); the third direct pin is (a,b). Accordingly t=(X−η)/(a−η), h=bt and B=d(1−t), with vertical endpoints h±B. The weighted density is
(X−η)^1/2 · [(B+Y−h)/(B−Y+h)]^1/2 /[2d(a−η)^(3/2)].
For real q<1 this is the actual interior radial prescription. On the parameter disks, |η|<.001, |d−1|<.00001, |a−a_*|,|b−w_*|<.002 and |a−η|>.303, because a_*=√(1−w_*²)>.306 on the whole range.

Take the fixed physical X split at +1/32 (reflect X on the local piece as in the boundary proof), local Taylor X radius 1/16, vertical split ±1/4 and Y Taylor radius 1/2. On the complex local X disk, |t|<.21, |h|<.201 and |B−1|<.212, so B±(Y−h) stay in the right half-plane for |Y|≤1/2. The analytic density factor with (X−η)^1/2 removed is bounded by 20 there. In the vertical outer segments, affine interpolation from ±1/4 to h±B gives Re Y²≥1/16: the signed real part is ≥.25+.336t_segment and the imaginary part has modulus ≤.414t_segment. The moving endpoint factor after removing its fixed square-root power is uniformly bounded by 20; remaining integrals in that coordinate involve at worst (1−t_segment)^−1/2. Thus Re(X²+Y²)>1/20 in these two tails, and their total analytic coefficient bound is <2^23 for all L=3,5,7.

In the central vertical piece use the fixed beta pairing and Taylor estimates of the quantified skew open-endpoint proof: the finitely many powers |X|^(2j−L+1) have analytic coefficients bounded by 40·4^j, and for the analytic part and the coefficient of log|X| one can use 2^24 and 2^20, respectively, including both vertical tails. Indeed q_n≤(n+1)^3 for L≤7, the raw Y Taylor factors give ratio (a_y/b_y)^2=1/4, and the vertical tail X ratio is at most (b_x/a_y)^2=1/16. In the resonant pairing the regular part has at most polynomial growth (m+1)^3(2m+10), with ratio 4 b_x²=1/64. These geometric sums give the indicated ample bounds. The horizontal beta regularized value and log derivative vanish for α=3/2 as in the q=1 proof, so only its fixed tail contributes. The tail bounds are geometric in |η|/(1/32)<.032, and the X Taylor coefficient radius ratio is 1/2. For the negative powers use the largest base factor (1/32)^(3/2−6)=2^(45/2); the other analytic and log terms are bounded by the same elementary tail sums with z=0. These give local magnitude <2^38. This proves joint holomorphy on the two parameter disks and keeps the genuine radial scheme.

For the outer physical X part use X=1/32+(a−1/32)s, Y=h+B u, 0≤s≤1 and −1≤u≤1. Then |Im X|<.002, and S=1−t=(a−1/32)(1−s)/(a−η) differs from its real w_*,q=1 value by <.0041, as follows by subtracting those rational expressions. Thus |Im Y|<.011 using |b−w_*|<.002. The radial kernel has Re(X²+Y²)>2^−11. Under this Y change the endpoint ratio is the fixed integrable √[(1+u)/(1−u)], whose integral is π. Including all density and affine factors gives outer magnitude <2^46 for L≤7, since the radial magnitude is <2^39. Consequently |J_L|<2^47 and |F|,|G|<2^56 on both parameter disks. This purposely loose bound is valid on all the relevant compact w intervals simultaneously.

Use the Cauchy series in q at q=1 and its mixed w coefficient. For 1−q≤2^−84, normalized radius factor t=(1−q)/r≤2^−72. Thus the value changes of F and G are <2·2^56·2^−72=2^−15, and the change of ∂_wF is <2·2^56·2^−72/r=2^−3. These are strictly below the original-sign, derivative, and next-coefficient margins above. Therefore all four endpoint signs and both derivative orientations persist, forcing one and only one simple zero in each compact bracket, with G<0 and the first restored ε^(3/2) on both. The actual real q<1 slice remains in the no-antipodal origin-interior chamber.

## Exact standalone supplemental replays

ASCII LF, no final newline. Each supplied numerical run passed the reported bounds; guards were inserted afterward without changing arithmetic. The high F derivative checker is in the cited parent note.

### Low sign and derivative

SHA-256 `7b1dfe85dfb5b55ff2be314ee9470e216808f89beeb74109f49d2469caeef6c1`, 2660 bytes.

See [`check_N4_large_aspect_low_boundary_root.cjs`](check_N4_large_aspect_low_boundary_root.cjs).

### High next coefficient

SHA-256 `6f67b06d84644ae0c643f8269f906bce8be3a59e35479312385dee343faa6a37`, 2599 bytes.

See [`check_N4_large_aspect_high_next_power.cjs`](check_N4_large_aspect_high_next_power.cjs).

### Low next coefficient

SHA-256 `8990a022ade9648b82638e1b01a4cfa44564430bca1a586cb7e723d942efbed6`, 2481 bytes.

See [`check_N4_large_aspect_low_next_power.cjs`](check_N4_large_aspect_low_next_power.cjs).

Run the three adjacent Node checkers; each passed cold. These are exactly one root in each specified compact bracket, not a census of the whole ray.
