# Exact ordinary MZVs for the weight-sixteen universal moment

In the repository normalization `B30 = B_{3,0,0} = B(8,1)` is the following homogeneous ordinary expression. All multi-index zetas are in strictly descending summation convention.

```
 +(269919784280037408768/9008374375) ζ(2)^8
 +(81489494016/121) ζ(2)^5 ζ(3)^2
 +(67108995072/11) ζ(2)^4 ζ(3)ζ(5)
 +(150995238912/275) ζ(2)^4 ζ(5,3)
 +(1206613573632/77) ζ(2)^3 ζ(3)ζ(7)
 −(329267773440/77) ζ(2)^3 ζ(5)^2
 −(72668233728/77) ζ(2)^3 ζ(7,3)
 −5581135872 ζ(2)^2 ζ(3)ζ(9)
 −(8761076342784/55) ζ(2)^2 ζ(5)ζ(7)
 −21909749760 ζ(2)^2 ζ(9,3)
 −(6653326417920/11) ζ(2)ζ(3)ζ(11)
 −(33044579389440/11) ζ(2)ζ(5)ζ(9)
 −(20239987415040/11) ζ(2)ζ(7)^2
 −481670737920 ζ(2)ζ(11,3)
 +(1178011607040/11) ζ(2)ζ(9,5)
 +(48803683936608/55) ζ(3)ζ(13)
 +(38801088356256/11) ζ(5)ζ(11)
 +(409548675170880/121) ζ(7)ζ(9)
 +(5988297703680/11) ζ(13,3)
 −(7669867864320/121) ζ(11,5)
 −(16311214080/11) ζ(3)^3ζ(7)
 −(27962081280/11) ζ(3)^2ζ(5)^2
 +(6990520320/11) ζ(3)^2ζ(7,3)
 +(31668019200/11) ζ(3)ζ(7,3,3)
 −(183570333696/55) ζ(3)ζ(5,5,3)
 −(43178655744/11) ζ(5)ζ(5,3,3)
 −(115302113280/11) ζ(7,3,3,3)
 +(123666186240/11) ζ(5,5,3,3)
 +(48933642240/11) ζ(8,6,1,1)
 +585252864 ζ(3)ζ(5)ζ(5,3).
```

The proof is the half-plane branch jump followed by the ordinary square Mellin–stuffle recurrence, not a fit or an alternating high-depth table. An exact rational computation used 25,800 nonzero products and then 9,894 distinct descending ordinary words, canonical SHA-256 `13fb9885572551c0f8ed745936d66c85d21834b63d49207fd35a86465c377d95`, reproduced in a separate standalone word run. The complete ordinary BBV weight-16 table compressed SHA-256 is `f6679fdf99501e55f5c895c9a46f14d384a79d4c1cba82e2d2e276ff51ee0245` (1,610,416 bytes). The 30 coefficients above result from exact rational conversion. The same method reproduces the previously settled ordinary P64, B20, B11 and B101 controls without using any alternating data.

The completely rigorous rational half-point evaluation proves
```
8299.1516788515943264375687999900582738
 < B30 <
8299.1516788515943264375687999900586824 .
```
It agrees with the direct positive radial Bloch–Wigner quadrature, which is independent of the word expansion and table. In particular both previously unresolved new N=8 universal moments, B21 and B30, have now been evaluated in the ordinary algebra.

The weight-16 Hoffman space has dimension 37. The span of all lower positive products has exact rank 32, and adjoining this moment gives rank 33. The five displayed primitive BBV columns (13,3), (11,5), (7,3,3,3), (5,5,3,3), (8,6,1,1) are absent from the lower-product span, whereas all carry nonzero coefficients above. Numerical algebraic conclusions use the external numerical Hoffman theorem and Brown motivic polynomial structure, not a consequence of the finite rational reductions alone.

Files: `period_universal_branch_jump_ordinary_theorem.md`, `period_universal_branch_jump_mellin.py`, `period_universal_weight16_ordinary_replay.py`, and `period_universal_weight16_Holder_interval.py`.

