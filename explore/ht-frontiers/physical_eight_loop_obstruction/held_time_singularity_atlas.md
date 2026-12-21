# Exact singularity atlas of the eight-loop held-time elliptic local system

Use the signed eight-loop monodromy reconstruction, with held time t = tau = t89, and its elliptic curve Y² = q = g L1. This note determines the geometric monodromy points and the apparent points of a canonical holomorphic-period scalar gauge. It is not a singularity enumeration for the original graph primitive or for the different scalar gauge using its physical differential.

Exact factorization by rank-one determinant interpolation gives q = K f1 f2 f3, K a nonzero rational constant, with fi = ai(t)w+bi(t):
```
f1 = (504511007000000*t + 1008516507000)*w - 503003000*t - 501
f2 = (126630380501250000*t + 630137385002000)*w + 126630505250750*t + 504385632501
f3 = (503508507001000000*t + 1007516512503000)*w - 1002501500000*t + 1004505501
```
Here g = 16000000000000000 f1 f2 and L1 = 2000000 f3. Write Dij = ai bj - aj bi. The following give D12, D13, D23 respectively up to nonzero rational factors:
```
(253008506000*t + 1008267009)*(252759008751500*t + 504510757001)
(99999800*t - 200901)*(252507256751500*t + 504509756001)
(252506755500500*t + 1007014509501)*(253009008251500*t + 504008504501)
```
The degree-nine polynomial a1 a2 a3 D12 D13 D23 is squarefree. Its nine roots are all finite genuine monodromy points, including the three at which one ri = -bi/ai meets the fixed fourth branch point at infinity. To see this also at those three, use s = 1/w and V = Ys²: V² = K s prod(ai+bi s), so the two branch points at s=0 meet with exactly linear separation and unit twist. At each root of Dij precisely two finite labeled branches meet with exactly linear separation and unit twist. In either case the local monodromy is a squared nontrivial Picard–Lefschetz transvection (up to integral basis/sign choice): a loop of the labeled separation braids twice, or the local nodal smoothing parameter is a unit times its square. At infinity all limiting branch points are distinct, but t^-3 q has smooth nonzero limit and Y normalization needs t^(3/2); monodromy is -I, since this deck involution changes the sign on both elliptic cycles. Thus infinity is also genuine, though j has no pole there. At every other parameter the family is smooth with trivial local monodromy. The bases e0,e1 may be meromorphic; this does not produce extra genuine singularities.

Canonical scalar gauge: λ = (r3-r1)/(r2-r1) = D13 a2/(D12 a3), degree 3. Under w=r1+(r2-r1)x, a holomorphic period p of dw/Y is h times a Legendre period, with h² = 1/(K a1a2a3(r2-r1)); the constant determination of h is immaterial. Put H=h'/h, P=(1-2λ)λ'/(λ(1-λ))-λ''/λ', and Q=-(λ')²/(4λ(1-λ)), where these primes differentiate t. The exact rational equation is
```
p'' + (P-2H) p' + (Q-PH+H²-H')p = 0.
```
It follows directly from the Legendre hypergeometric equation, or from the Euler beta expansion of its first period and the independent logarithmic period at λ=0. Here H=-(a3'/a3+D12'/D12)/2. As verified over Q, for reduced λ=N/M the polynomial N'M-NM' has degree four, simple roots, and no common root with a1 a2 a3 D12 D13 D23. These four roots are exactly the additional finite singularities of this scalar gauge: λ' has simple zero, giving a residue −1 in P, while h is locally single-valued analytic and nonzero and λ is ordinary. Pullback of two independent Legendre solutions has local vanishing orders 0 and 2 after taking linear combinations, with no log. This classifies them as apparent. Infinity was handled separately. For the physical cycle-period gauge, zeros of the cyclic determinant or poles of the meromorphic physical section at smooth fibres can add scalar poles with trivial local monodromy; this note does not enumerate those gauge-specific points. At the ten genuine points, the physical cyclic gauge has the same local-system monodromy.

## Exact replay
Run with the pinned graph incidence/cycle implementation on PYTHONPATH. No modular or floating evidence is needed for the exact factorizations/GCDs; the optional displayed root approximations are not used.

## Replay

With the repository's `code/` directory on `PYTHONPATH`, run `python held_time_singularity_atlas.py` from this directory (requires SymPy).
