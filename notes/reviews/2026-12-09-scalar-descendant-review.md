# Independent scalar-descendant second-disk review

## Accepted mathematical scope

The complete formula in
[`descendant-second-disk/README.md`](../../explore/type-i/descendant-second-disk/README.md)
solves both stated second-disk Ward identities in the repository's calibrated
ordered-slot convention, for every positive scalar descendant level `s`,
every nonnegative polyvector descendant level `ell`, and every physical rank
`0 <= k <= 5`. The two incoming holomorphic momenta `q,r` remain independent.
The incoming linear-divergence term is present throughout.

This conclusion follows from the all-level cyclic-action calculation; it is
not an extrapolation of the finite archive. The even variation of the odd
universal open field is `delta A=s! phi A^(2s-1)/(2s)!`. The odd Leibniz sum
has value one, while the variation of `A^2` has coefficient two. Their
commutator is minus the original scalar first-disk operation. Varying every
slot of the other first-disk action, followed by its open derivative, gives
exactly all `m+2s-1` signed cyclic placements, with `m=k+2ell` and the
specified rank sign `(-1)^k`. The ordinary graded extension in the
Dolbeault directions uses the same product and Leibniz rule; the archive
itself records the full holomorphic symbols.

The Kodaira--Spencer correction is the complete first disk on the product
field of momentum `q+r`. Its differential contains `iota_q+iota_r`.
The incoming rank changes from `k` to `k-1`, reversing the correction sign.
The two `iota_r` terms therefore cancel exactly, leaving the stated
`(-1)^k iota_q` Schouten term. Neither linear term may be deleted before
this cancellation. The explicit unrestricted rank-one example checks this
point even though its Kodaira--Spencer second vertex itself vanishes.

The zero-arity boundary values `1/2` and `-1/2` are valid Hochschild
cocycles and have been retained. The homogeneous scalar-pair terms cannot
be independently discarded from the preceding rank-one chain equation.
The Type I cyclic and reversal conditions follow from the full signed
sum and from `2s-1 = 1 modulo 4` for odd `s`.

## Source and normalization checks

The primary BCOV interaction in Costello--Li
[equations (32)--(38)](https://arxiv.org/pdf/1905.09269#page=12)
has no positive descendant in its cubic sphere term. Its quadratic closed
coordinate change has the polarized cross term `u^(s+ell-1) phi mu`.
These facts agree with the two distinct displayed Ward identities. They
do not identify the two second-disk representatives without their product
correction.

The original cyclic first-disk construction is in
[Definition 3.1.3 and Lemma 3.2.1](https://arxiv.org/pdf/1505.06703#page=34).
The repository fixes the ordered operation `U_1(u phi)=phi/2`, hence action
coefficient `phi Tr(A^3)/6`. The introduction of that source displays
`phi Tr(A^3)/3`. The new README now states this normalization distinction
explicitly; no equality of these two raw action coefficients is credited.
The accepted theorem is in the fully specified repository convention.

## Independent exact replay

Both the direct construction and the independent verifier were replayed
read-only. The latter imports only the Python standard library, reconstructs
the first disk from exterior simplex integration, varies every original
action slot, and independently constructs the complete Hochschild and
Gerstenhaber expressions.

| Result | Exact count |
|---|---:|
| Archived cases | 37 |
| Nonzero ordered coefficients compared | 39,917 |
| Complete symbol identities checked | 220 = 74 Ward + 74 cyclic + 72 reversal |
| BCOV second-disk coefficients | 8,236 |
| Kodaira--Spencer second-disk coefficients | 12,084 |
| First-disk bracket coefficients | 8,885 |
| Closed-bracket coefficients | 2,794 |
| Incoming BCOV linear coefficients | 3,398 |
| Incoming Kodaira--Spencer linear coefficients | 4,520 |

The coefficient archive's decompressed SHA-256 is
`5307e0a2a9cbce7c3932dffadcaf8c632923e43f349cdb389e8d606043218f3d`.
The reproducible compressed archive's SHA-256 is
`f369328850507fd488121cca7408175fb64da1d68877a04aa1e5bb0b64d1d555`.
The independent controls detect omitted incoming divergence, omitted
coordinate correction, wrong cyclic sign and an altered non-cocycle
coefficient.

Replay from the repository root:

```sh
python explore/type-i/descendant-second-disk/calculate.py
python explore/type-i/descendant-second-disk/independent.py
```

## Credit boundary

This is new completion of the scalar-descendant local second-disk family,
including its off-shell chain term. A bounded increment of at most `1/8`
in B5 is justified. It does not close B5. No credit is assigned here for
pairs of two positive-rank descendants, constant top-field quantum
exchanges, the three-loop threefold exchange, or a complete untwisted
eleven-dimensional supersymmetric action. No bare higher-dimensional
supercharge calculation is credited a second time.
