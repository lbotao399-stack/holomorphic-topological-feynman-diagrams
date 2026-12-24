# Explicit two-dimensional finite-jet inverse near the ordinary square

Let Q=κ diag(1,b), κ>0 and b∈[999/1000,1001/1000]. Write C0+C1 u+C2 u²+… for the formal D_Q/u in the fixed-source normalization. The two nonconstant coefficients **C1,C2 identify κ,b globally on this compact aspect interval**, uniformly in κ>0. In normalized shapes κ=1, write A_j(b)=C_j(diag(1,b)). Then A_1<−.821 and the exact ratio
`J(b)=A_2(b)/A_1(b)²`
has derivative strictly between 9/50 and 23/50 on the full interval, proved by exact rational interval arithmetic below. Scaling gives C_j(κ diag)=κ^j A_j, so J from observed coefficients recovers b and κ=C1/A1(b). For points in their known ratio range, |b_1−b_2|≤(50/9)|J_1−J_2|. This is direct finite-coefficient identification for a genuinely two-parameter, generally nonexceptional family, not a claim about extracting coefficients from noisy physical small-u values or about other Grams.

## Exact continuum and lattice reduction

Use s=|w|², J_m=s+m², J_±=s+(m±1)², and the fixed positive universal radial weights
`
I_(j,k)=Σ_{m≥1} m² ∫_0∞ s^(k+1)/[J_m^(3+j+k) J_- J_+] ds,quad j=1,2, 0≤k≤j.
`
The continuum part of A_j is π times the dot product of these weights with the following polynomials in b:
* j=1: [−1−3b, 1+6b].
* j=2: [1+4b+6b², −3(1+5b+10b²), 2(1+5b+15b²)].

For a direct check expand the product [J_m+2ρ (a·w)+(1+b)ρ²]^-1[J_m+2ρ (b_source·w)+bρ²]^-1 at orders ρ³ and ρ⁵, then include the numerator d·w. The needed circular moments of (d·w)(a·w)^i(b_source·w)^l follow by pairing d with one of the l copies of b_source (inner product −1), never with a (inner product 0); the remaining angular contraction uses q(a)=1+b, q(b_source)=a·b_source=b and the degree-2n normalization 1/(2^n n!). This reproduces the arrays, including the known ordinary square values.

Set R(b)=L[x²/(x²+b y²)] for the lattice angular functional normalized by L[constant]=−constant. Reflection in either coordinate makes the m1 first angular numerator (x²−2b y²)/(x²+b y²). Its corresponding next angular profile is [(2+3b)x²−(3+6b)b y²]/[2(x²+b y²)], from the exact paired Taylor coefficient. Thus the lattice parts of A_1,A_2 are exactly sqrt(b) times
`
L1=−(3R+2)/2,qquad L2=[(5+9b)R+3+6b]/2.
`
The other potential ρ⁶ correction is the degree-two homogeneous part of the leading profile, a genuine quadratic polynomial; its omitted-origin Poisson functional is zero. There are no additional lattice terms at these two orders.

## Exact rectangular angular lattice function

The heat/Mellin representation gives
`
R(b)=−1+π sqrt(b)/6−4π sqrt(b) Σ_{n≥1} n/(exp(2πn sqrt(b))−1).
`
To justify the matching of lattice regularizations, let h=x²/q_b with q_b=x²+b y². The difference of its Gaussian-cutoff lattice sum and continuum integral tends to the same angular functional L[h]: after scaling, the difference between Gaussian and a compact cutoff equal to one near the origin, multiplied by h, is smooth at zero (h q_b=x²), is Schwartz, and has zero omitted value. Its Poisson discrepancy tends to zero. The Gaussian difference also has a finite limit directly, since differentiating with respect to heat time inserts the smooth Gaussian polynomial x² and hence an exponentially small Poisson difference near time zero. The Mellin formula for Σ' h(k) q_b(k)^−s split at heat time one shows its value at s=0 is this limit (its continuum t^-1 term has only the pole at s=1 after multiplication by 1/Γ(s), while the constant term is picked out at zero).

For Z_b(s)=Σ' q_b(k)^−s, the weighted series is Z_b(s)+(b/s)∂_b Z_b(s). One-dimensional Gaussian Poisson summation gives Z_b(0)=−1 and
`
Z_b'(0)=−2log(2π)+π sqrt(b)/3−4 Σ_{n≥1}log(1−exp(−2πn sqrt(b))).
`
Indeed the horizontal zero slice gives 4ζ'(0); the zero dual term in the nonzero vertical slices gives 2 sqrt(π)Γ(−1/2) sqrt(b) ζ(−1)=π sqrt(b)/3. The other dual/vertical terms at the derivative give 4Σ e^(−2πℓn sqrt(b))/ℓ by the elementary integral of t^−3/2 exp(−b n²t−π²ℓ²/t). All nonzero dual term differentiations are locally normally convergent. Taking b∂_b yields R above. The square symmetry R(1)=−1/2 also follows directly by interchange of coordinates and L[1]=−1.

On the broader b∈[.99,1.01], q=exp(−2π sqrt(b))<1/400, since 2π sqrt(b)>6 and a finite Taylor lower sum gives exp(6)>400. The differentiated sums S1=Σ n q^n/(1−q^n) and S2=Σ n² q^n/(1−q^n)² satisfy S1≤q/(1−q)³ and S2≤q(1+q)/(1−q)⁵. Thus
`R'=π/(12sqrt(b))−2π S1/sqrt(b)+4π² S2`
lies strictly in (6/25,2/5), from 25/8<π<22/7 and .99<sqrt(b)<1.01. On the desired small aspect interval this bounds R in [−.5004,−.4996] from its exact value at b=1.

## Certified derivative interval

Split A_j′=d_j+e_j R′, with e_1=−3sqrt(b)/2, e_2=sqrt(b)(5+9b)/2 and d_j obtained by differentiating the continuum polynomial and the explicit scalar lattice factors at fixed R. Then the numerator of J′ is
`D+E R′,quad D=d_2 A_1−2 A_2 d_1,quad E=sqrt(b)[(5+9b)A_1/2+3A_2].`
The rational replay uses all five radial weights up to m=20, partial fractions with exact rational intervals for log and π, and a positive tail bound. For j,k, since J_-≥J_m/4 at m≥2, the omitted sum is at most
`4 (k+1)! (j+2)! /[(j+k+4)!(3+2j)20^(3+2j)]`
by the beta integral, with zero as lower tail bound. Plugging in the rigorous R,R′ and b intervals gives A_1 between −.826 and −.821, D between −.106 and −.0426, E between −.371 and −.244, and J′ between .1800532 and .4582918 (loose enclosing decimals). The exact assertions 9/50<J′<23/50 are enforced by Fraction comparisons. Thus strict near-square finite identifiability does not rely on an unbounded lattice numerical quadrature or on an inferred derivative from a sampled plot.


## Reproduction

[`verify_near_square_two_coefficients.py`](verify_near_square_two_coefficients.py) is a standalone exact Fraction replay. A separate cold run returned the strict listed intervals. This does not infer coefficients from finite-radius numerical measurements.
