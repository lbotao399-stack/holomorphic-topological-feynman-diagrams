# Exact regular-submodule obstructions for the pinned exponential connection

Parameters throughout: one active normalized z-arm source beta=1; holomorphic pins d=(1,2,3,0); only the last terminal is displaced in the real/topological direction. This concerns the physical branches of this pinned graph, not arbitrary sources or pins and not the double-scaled corner.

## 1. Regular submodules give bounded horizontal Plücker coordinates

Use the materialized exact E11 and its source in [the verified global chart](MIXED_FOUR_TERMINAL_EXPONENTIAL_GLOBAL11.md). Its element is a row v with covariant derivative v'+vG; write horizontal equations on transposed rows as u'=M u, M=−G^T. A rank k regular-singular differential submodule over C(h), where k=2 or 3, has a rank-one regular determinant submodule inside the exterior power. Here regular means regular singular at all points, with zero formal irregularity, not that entries of a chosen matrix gauge have only simple poles.

At each finite point local leading exponents of any zero-action Frobenius solution of u'=M u are integral, by the existing exact local selector identities in [the exact selector certificate](MIXED_FOUR_TERMINAL_EXPONENTIAL_ADJOINT_OBSTRUCTION.md). At ordinary points the lower bound is 0. It is 0 at all simple poles and h=0; it is −3 at h=−2,−3,−6. For a logarithmic Frobenius solution the verified block identity applies with p replaced by p+∂_log, acting on the finite polynomial log jets. If selector denominator d(p) is nonzero, d(p+∂_log) is invertible (upper-triangular with diagonal d(p)), so this also forces the leading log-polynomial vector to vanish. Thus the bound applies to Frobenius solutions with logs, not only to log-free ones. For multiple exponent classes, split the solution by exponents modulo Z.

Choose a local Frobenius fundamental set inside the regular submodule. Their exterior product has finite local monodromy determinant one because the individual exponents are integral, and has pole order at most 3k at each of the three negative points. Higher logarithmic terms cancel in its rank-one determinant. At infinity the same exact selector denominator is up to a nonzero constant
(p+1)^3(p+2)^4(p+3)^3(p+4)(48p+347)(5100p^3+64958p^2+234685p+256283).
Every complex root has real part greater than −10: the only non-immediate factor is the cubic Q, for which −Q(−z−10)=5100z³+88042z²+465525z+694767 is Hurwitz, since all coefficients are positive and 88042·465525−5100·694767=37442440350>0 (the elementary cubic Routh–Hurwitz criterion). In the t=1/h chart this bounds the determinant's pole at infinity by 10k. The bound remains valid after exterior cancellation, which can increase the order but cannot decrease the lowest real order of the products.

To construct the global horizontal determinant, take a nonzero rational generator w of the determinant submodule. Its scalar equation in this trivialization is f'=r(h)f with r rational. Since the determinant is regular, r has only simple finite poles and no polynomial part; an algebraic/rational gauge changes residues by integers only. Each finite monodromy multiplier is one by the local Frobenius test, so every residue is integral. The nonzero solution f is rational, and f w is a rational horizontal vector in the ambient exterior chart. Hence every regular rank-k submodule supplies a nonzero rational exterior solution with
D_k=(h+2)^(3k)(h+3)^(3k)(h+6)^(3k),   D_k f w polynomial of degree at most 19k.
This bounds a determinant of a **regular submodule** only, not every rational exterior horizontal vector: a determinant of irregular directions might involve cancellation of exponential actions, and the argument does not treat them.

## 2. Exact modular jet witnesses

At the chart-ordinary h=5 put t=h−5 and let Φ be the formal fundamental matrix in the eleven-dimensional adjoint chart, Φ'=MΦ, Φ(0)=I. Every candidates' initial exterior column w0 is nonzero (uniqueness), and its h-dependent exterior column is (∧^k Φ) w0. Necessary for the numerator degree ≤19k is
([t^(19k+1)] D_k(5+t)∧^k Φ(t)) w0=0.
For k=2 and k=3, this single respective 55×55 and 165×165 matrix is invertible over QQ. Proof: modulo p=65537 their pivot-order determinants are 18129 and 60910, respectively. All rational coefficients are defined at that prime as explicitly checked in the recursion for the chart. Thus any field extension of QQ, including C, has zero nullspace. This excludes both regular submodule ranks.

Compute Φ recursively only through K=19k+1, so all divided Taylor coefficients use integers ≤K invertible modulo p. Every exterior entry is a k×k minor. Multiply by D_k(5+t) and extract the coefficient by an exact discrete Fourier sum over the 256 powers of ω=3^256 mod65537, a primitive 256-th root. There is no cyclic alias: after truncating Φ to degree K the polynomial has degree ≤kK+9k<256. Truncating Φ first does not affect the wanted coefficient. The cubic replay also checks three entries by direct coefficient convolution without Fourier extraction. Modular pivots are only a certified nonzero rational determinant witness, never an assumption about modular horizontals or p-curvature rigidity.


## Reproduction

Run [the exterior-square check](check_mixed_exponential_regular_wedge2.py) and [the exterior-cube check](check_mixed_exponential_regular_wedge3.py) with the concatenated two literal packed matrix fragments linked in the global-chart note as positional argument 1. The decompressed matrix SHA-256 is `ac689a6ded63c72d390c0d27224a58c7b270e328978758e4008bb45a557c4a06`. A cold replay of both checks reproduced ranks 55 and 165 and pivot-order determinants 18129 and 60910. This note excludes regular submodules of ranks two and three in the indicated chart; it does not by itself determine the physical scalar minimal order.
