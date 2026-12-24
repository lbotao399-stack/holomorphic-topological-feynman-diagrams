# Ordinary square Mellin reduction of the diagonal universal moments

Let F(z,b)=2(Li₂(z)−Li₂(b))+(log z+log b)(log(1−z)−log(1−b)), with b=z̄ on the plane and the coordinate branches chosen from opposite half-planes. Let X=log z+log b, Y=log(1−z)+log(1−b). For even m≥2 and any real rational-coefficient polynomial P, define
```
B(m,P)=−(1/2)∫ F^m P(X,Y)/(z−b)^2 d²z/π.
```
This includes every independent-star universal moment when P is the invariant I2^i I3^j.

## Half-plane Stokes and the only jump

On either half-plane take the holomorphic primitive at fixed b,
```
G(z,b)=∫_0^z F(t,b)^m P(log t+log b, log(1−t)+log(1−b))/(t−b)^2 dt,
```
along a path inside that same open half-plane from the tangential origin, so the opposite-half-plane b is not crossed. All fixed branch points are on its boundary; the integral converges at t=0 because its singularities are logarithmic there for fixed b. Setting b=z̄ afterwards gives ∂_zG=f, since ∂_z b=0. With d(G d b)=−2i·f d²z, summing upper and lower boundary contours multiplies their real-axis difference by −1/(2π i) for the normalized plane integral. The extra −1/2 defining B therefore makes the jump coefficient +1/(2π) times the upper imaginary part.

For real x<0 the t-path lies between x and 0; opposite imaginary parts of log t and log x cancel and Li₂ has no jump there. For 0<x<1 all letters are inside the real analytic region, so again no jump. For x>1, split the t-path at 1, with integrable logarithms. On 1<t<x the imaginary parts of X,Y cancel and those of F cancel identically: Li₂(t+i0) and Li₂(x−i0) contribute +2π(log t+log x), and the two log(1−coordinate) branches contribute −2π(log t+log x). On 0<t<1 the only changes are Y→Y₀+iπ and F→F₀+iπ(log x−log t). Lower branch is its conjugate. At real diagonal endpoints within any of the three open real intervals, the opposite sheets have F(t,t)=0, so the double pole in t at b is harmless for m≥2, including in the boundary limit.

The arc and tail argument is as follows. At infinity |z|=|b|=R, split a radial or bounded-turn path into t near the two fixed endpoints, 2≤|t|≤R/2, and |t|≥R/2. At fixed endpoints the integrable logarithms are uniformly bounded by a polynomial in log R times endpoint logs, while |t−b|≥cR. In the middle use F(t,b)=−F(1/t,1/b) and the small-input bound |F(ξ,η)|≤C(|ξ|+|η|)(1+|log ξ|+|log η|). For the final piece use that same bound if |t−b|≥R/4; otherwise t,b are in a common analytic neighborhood about a nonzero real point of size R, on opposite sheets, F(t,t)=0 and ∂_tF=X/(t−1)−Y/t=O((1+log R)/R²) because Y−X=O(1/R). These estimates imply G=O(R^−2 polylog R) uniformly on the outer arcs. At z near zero, scale |z|=|b|=ε, split |t|≤ε/2 and the remaining segment, and use F=O(ε(1+|log t|+|log ε|)); near t=b use the analytic division by t−b. The resulting ε^{m−1} polylog bound on G gives vanishing arcs. At z near one, use F(1−t,1−b)=−F(t,b) in the endpoint segment and keep the remaining part bounded by polylogs in ε; the arcs again vanish. The original area integrand is absolutely convergent across the diagonal and at the endpoints for m≥2; the boundary square integral below is also absolutely convergent. These bounds justify collapsing the upper/lower contour boundaries independently and using the branch limits. Opposite-sheet identities are the analytic continuations of the Bloch–Wigner Möbius identities.

## Square formula over the ordinary alphabet

For x>1 change x=1/u, so dx/(x−t)^2 becomes du/(1−tu)^2. Put l=log t, h=log u, L=log(1−t), M=log(1−u), and eta=iπ. Then the upper branch is exactly
```
X = l−h,
Y = L+M−h+eta,
F = 2Li₂(t)+2Li₂(u)−4ζ(2)+lh+(l−h)(L−M)−eta(l+h).
```
The moment is (1/2) times the square integral of the polynomial coefficient obtained by replacing each odd eta power eta^(2j+1) by (−6ζ(2))^j and deleting even eta powers, with kernel du dt/(1−tu)^2. The real inversion identity for Li₂ at x>1 yields the −4ζ(2) constant. Every factor has ordinary letters 0,1. Near (1,1), both Li₂(t)−ζ(2) and Li₂(u)−ζ(2) vanish to first order times logs, and l,h vanish linearly. Thus |F| is bounded by C[(1−t)+(1−u)] times a polynomial in endpoint logs; the double-pole kernel is integrable with F^m. Other edges have only integrable logs, including near (0,0). This establishes absolute integrability of the summed square integrand and normalized branch treatment. `period_universal_branch_jump_square_quadrature.py` implements independent direct square quadrature and reproduces both earlier controls and the previously unresolved B21/B30 numerical values.

## Finite ordinary MZV algorithm

Use ordinary positive-form HPL words: Li₂ is (0,1), log t is (0), and log(1−t) is minus (1). Shuffle all products in each square variable separately. Expand (1−tu)^−2 as Σ_{N≥1} N(tu)^{N−1}. With M_N(w)=∫₀¹t^{N−1}I_w(t)dt, integration by parts gives
```
M_N(empty)=1/N,
N M_N(0v)=I_{0v}(1)−M_N(v),
N M_N(1v)=Σ_{k=1}^N M_k(v).
```
The latter uses (t^N−1)/N as primitive: the boundary at one is zero and I_{1v}(0)=0. The endpoint I_{0v}(1) is finite, and trailing zeros are removed by the usual endpoint shuffle with log 1=0. Recursively each Mellin coefficient is a sum of products of ordinary MZVs times N^−p H_{N−1}(a), for strict nested harmonics H. Indeed the leading-one recurrence uses Σ_{k=1}^N k^−p H_{k−1}(a)=H_N(p,a)=H_{N−1}(p,a)+N^−p H_{N−1}(a). Multiplying the two Mellin sums stuffles the strict harmonic tails, and then summing the factor N produces descending words with outer index p+q−1.

Some individual expanded HPL monomials give outer index one before cancellation. Use finite N cutoff and the standard stuffle regularization polynomial in T=log cutoff + Euler’s constant. Its constant term is computed by setting ζ*(1)=0 and recursively stuffle-eliminating initial ones; convergent words are unchanged. The actual summed cutoff has a finite limit by the absolute square integrability just proved (expand finite kernel first and use monotone domination of its absolute product). Therefore the ordinary numerical regularization polynomial for the combined expression is constant, and its value at T=0 is the correct integral. This does not assume explicit MZV independence. Formally each resulting product has weight 2m+deg(P) for homogeneous P: the two Mellin transforms add one unit each and the kernel’s N factor removes one unit, while replacing the odd eta power and dividing by π removes one unit. Equivalently in the recurrence M_N(0v) increments the outer exponent by one and every leading-one step adds one strict harmonic weight; for the two grouped HPL weights a,b, multiplying N and summing gives a+b+1, and the eta/ζ2 constants supply the balance.

Thus this is a constructive same-weight ordinary MZV descent for all universal independent-star moments of the displayed type, not merely qualitative membership. `period_universal_branch_jump_mellin.py` is the finite rational algorithm; final exact table controls are recorded separately.

