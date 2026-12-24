# Same physical mixed-ear gate: upgraded explicit onset 2^-120

The projective gate, full deleted box, both odd marks, old0/old1 bump family, and B=2^128 A are **unchanged** from the named theorem. For all 32 labels of MIXED_EAR_DN_ORIENTATION_AND_ALL_LABEL_GATE.md, one may use any 0<ε≤2^-120. The improvement is an analytic mass lower on the entire original box, a better retained active region, and smaller mixed absolute constants. No result here concerns uncut individual amplitudes.

## Closed active deleted density and exact box lower

Use the raw determinant basis of MIXED_EAR_ACTIVE_BOX_MASS_AND_NUMERIC_GATE.md with native reflected 01 of conductance a, other edges (02,03,12,13,23)=(b,c,d,e,f), and fix f=1. Put S=[[b+d+f,−f],[−f,c+e+f]], the passive 2×2 precision, and C the ordinary deleted effective conductance between old0 and old1. Write V0=0, V1=v, (V2,V3)=p and let h=(v−V2,v−V3). Then Sp=v(d,e), Sh=v(b,c), v=1/(a+C), and bv2+cv3=Cv.

For the active old reference, conditional Wick is independent of the active real endpoints, so it may be computed at x0=x1=0 against passive covariance (1/2)S^−1. From the real rows 01,02,03,12 eliminate dx; their signed incidence determinant has magnitude 2. The remaining two real rows can be taken as 23−03+02 and 13−12−23, after the corresponding time entries are kept. These residual rows carry, respectively, the b,c and d,e time columns. Eliminate the a-time column using the hol row 12 and subtract it from the hol row 13; the hol 23 row uses only b,c in the projective convention. The two resulting 2×2 determinants are, up to a common orientation, (bc/2)(x2 V3−x3 V2) and (de/2)[x2(V3−v)−x3(V2−v)]. The remaining a pivot is I01=av. The 2×2 identity J^T S^−1 J = S/det S for the quarter-turn J gives the absolute passive covariance pairing v² C/(2 det S). Hence the raw Wick magnitude is exactly
  a bcde C / [4 det S (a+C)^3].
The signed spatial determinant is 4a τ_del (change to x0+x1 and relative coordinates with Jacobian 2), τ_del=C det S, τ_o=(a+C)det S, and the hol cycle Gram det is τ_o/(abcdef). Restoring the two real time-slot factors and the same Gaussian normalizer as in the cold replay therefore yields the exact native density in log coordinates. Dividing it by the known active 1/9 volume and conditional a density 3a C³/(a+C)^4 gives the closed deleted probability density
  dν/d(log b log c log d log e)= 3(bcde)^(3/2) √f / [2π τ_del^(5/2)]    (f=1).
The earlier point calculation −81/10000 is an independent check of the raw formula; it is not needed for the full-box lower.

The log of this density is concave in (log b,log c,log d,log e), because the log of the positive spanning-tree polynomial is a log-sum-exp of affine functions. Its minimum on the whole box [1,2]^4 is thus attained at a vertex. Compare the squared density with π factors removed, using integer product (bcde)^3 and τ_del^5. The minimum is at exactly three 2's and one 1, with τ_del=32 and bcde=8, giving density 3/(512π). Since ln 2>2/3 from the positive series 2 artanh(1/3), and π<4, the whole box mass is >[3/(512·4)](2/3)^4>2^-12. There is no sub-box replacement.

## Improved active ray lower

Use ε≤1/64 and restrict q∈[ε,2ε], r∈[1/4,1/2], u∈[1/(8ε),1/(4ε)]. This is only a region used to lower bound the positive active contribution; the original gate and full ear/radial integrations are unchanged. The ratio band gives |1−w|≤√ε/4 and 31/32≤w≤33/32. Therefore
  u[q(1+w)²+(1−w)²+r(1−w)²] < 9/4,
and both 4u(1−q)w and 4urw exceed 2. Thus the linear-limit folded numerator exceeds 9/(16·11), using e^(9/4)<11 and 1−e^(−2)>3/4. The weight √q u^(-1/2)/[√r(1+q+r)^5] exceeds ε/5, and box volume is 1/32. The resulting normalized lower 9ε/28160 exceeds 2^-12 ε. Earlier uniform finite-B error <2^-55 ε gives a normalized active >2^-13 ε for ND. For DN, one needs only its positive sum and M1>1/2 on the same retained box; at u≥1/(8ε)≥8 and r≥1/4 the variance estimate of the DN proof still holds. Its normalized lower also exceeds 2^-13 ε directly. The native prefactor 1/(3π^(3/2))>2^-5 and full deleted mass >2^-12 show a physical active >2^-30 ε/|x0| before common outer factors.

## Smaller adverse envelope in the physical gauge

First make the shared mixed log-time formula projectively homogeneous. The displayed old mixed expression in the native a_ref=1 gauge is
  sqrt(a_ref) P K ∏_(five deleted) g_i^(3/2)/(2π sqrt(τ_del) τ_o^4)
times its signed normalized Gaussian bracket. The displayed expression has scale degree −3/2; the intrinsic log-time density has degree zero. In original g23=1 gauge its exact homogeneous restoration therefore multiplies the displayed expression by a_ref^(3/2). The projective log change has Jacobian ±1. It is also checked by the independent raw determinant replay at native a_ref=1/2,1,2. On our gate 1≤a_ref≤2, this factor costs <3. This clarification avoids treating a formula tied to the reflected-edge chart as if it already had degree zero in an arbitrary chart. Earlier conservative normalized C_D=2^56 had ample slack for this factor.

The ordinary tree polynomial τ_o is at least 8 because the strong original K4−01 with all weights one has eight spanning trees. The mixed τ_del≥1 and P≤16,K≤32 on the same box. Hence the restored bare log-time density is <2^4 b_weak^(3/2), using denominator 2π>4 and τ_o^4≥2^12, along with a_ref^1/2<2 and four strong factors product ≤64. The active box C≤2 by testing both passive potentials at one-half, so b_weak≤4ε. The previous log-volume bound gives total old mixed time <2^7 ε^(3/2).

Each unit strong signed matrix for the four reflected-edge representatives is >I/2 (exact leading principal minors of 2M−I are 3,9,21,13). All positive physical weights only improve it. Trace M≤24, so the two-endpoint marginal prefactor is <8 and Wick |1−κ X²|≤1+75u as before. Its smaller scale integral obeys
  ∫₀∞ u^(-1/2)(1+75u)e^(−u/2)du =76√(2π)<2^8.
The ear ≤2^3 and at most two folds times two back choices times two mixed copies costs 2^3. This proves uniform physical adverse <2^24 ε^(3/2)/|x0| in the same old Gaussian normalization as the active calculation. At ε≤2^-120 its ratio to the active lower is <2^54√ε≤2^-6. Every old0/old1 bump and exterior sign factor is common; signs of all 32 gated labels are therefore preserved. All powers are in physical relative time; the proof does not turn the required gate into a different observable.
