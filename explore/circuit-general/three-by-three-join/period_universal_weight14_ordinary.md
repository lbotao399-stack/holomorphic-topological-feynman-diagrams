# Exact ordinary MZVs for the weight-fourteen universal moment

In the repository normalization `B21 = B_{2,1,0} = B(6,I2)` is the following exact expression in strictly descending tuple conventions:

```
 (427093085696/105) ζ(14)
 −5971968 ζ(2)^3 ζ(3)ζ(5)
 +(62705664/5) ζ(2)^2 ζ(3)ζ(7)
 +470292480 ζ(2)ζ(3)ζ(9)
 −819878436 ζ(11)ζ(3)
 +(15925248/35) ζ(2)^3 ζ(5,3)
 +79626240 ζ(2)ζ(5)ζ(7)
 +13271040 ζ(2)ζ(9,3)
 +8709120 ζ(3)^3ζ(5)
 +10450944 ζ(3)ζ(5,3,3)
 −2301371808 ζ(5)ζ(9)
 −1753781794 ζ(7)^2
 −354162688 ζ(11,3)
 +(287731712/3) ζ(9,5)
 +3981312 ζ(5,3,3,3).
```

The proof uses the half-plane Stokes jump expressed over an ordinary-alphabet square, then the exact Mellin–stuffle recurrence. It has 8,883 nonzero ordinary product monomials with SHA-256 `45e66bc0673c5da4949034c70ca8741638f15bf4f928fedd58839d1aa603d5f4`; flattening to 3,302 strictly convergent depth words gives digest `0ccbbffdc007c7b2e2112aa6a6d3d53506c60a5a994e14e9dc5ff3627565e103`. The complete ordinary BBV weight14 table compressed SHA-256 is `20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd`. All 15 entries above follow by exact rational change of ordinary coordinates. No depth-six alternating reduction or integer-relation fit is used. The new square proof has independent exact controls P64, B20, B11, B101 in their established ordinary BBV coordinates.

The exact rational Hölder interval is
```
−1089.5200388080823899244449089093285375
 < B21 <
−1089.5200388080823899244449089093285372.
```
This agrees with the independent direct radial Bloch–Wigner evaluation and with the separate two-variable branch-square quadrature. The two bounds are proved by rational finite sums at 1/2 and geometric tails, not PSLQ or a floating uncertainty estimate.

Under the external numerical Hoffman theorem used elsewhere in the repository, the ordinary weight14 Hoffman coordinates have rank 21, the span of all lower positive-weight products has rank 18, and adjoining this moment gives rank 19. Its direct certificate is the nonzero triple on the primitive BBV columns ζ(11,3), ζ(9,5), ζ(5,3,3,3), which vanish for all lower products. This is a new explicit arithmetic direction; not a proof of the external theorem.

Files: `period_universal_branch_jump_ordinary_theorem.md`; exact stdlib evaluator `period_universal_branch_jump_mellin.py`; `period_universal_weight14_ordinary_replay.py`; rigorous `period_universal_weight14_Holder_interval.py`.
